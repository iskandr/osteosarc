"""Portable, atomic, size-bounded fixture bundles and offline indexed export."""

from __future__ import annotations

import copy
import gzip
import json
import os
import tempfile
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit

from .cache import Cache, digest, file_lock, is_sha256, stable_id, write_json
from .errors import IntegrityError, SchemaError
from .fixtures import FixtureSelection, select_fixtures, validate_recipe
from .models import File, Region
from .reads import extract_reads
from .records import RECORD_ENCODING, read_records, record_multiset

DEFAULT_SIZE_BUDGET = 64 * 1024 * 1024


def safe_path(root, name):
    """Resolve a portable relative filename, refusing traversal and symlinks."""
    if (not isinstance(name, str) or not name or any(c in name for c in "\\:\x00")
            or any(p in ("", ".", "..") for p in name.split("/"))):
        raise IntegrityError(f"Unsafe relative fixture path: {name!r}")
    root = Path(root)
    path = root
    for part in name.split("/"):
        path = path / part
        if path.is_symlink():
            raise IntegrityError(f"Symlink in fixture path: {name}")
    return path


def verify_digest(path, expected, *, label=None):
    """Read a small pinned artifact and fail on changed bytes (also under -O)."""
    import hashlib
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise IntegrityError(f"Fixture checksum mismatch: {label or path}")
    return data


def verify_gzip_digests(path, compressed, uncompressed, *, label=None):
    """Check both a stored gzip artifact and its decompressed historical content."""
    import hashlib
    data = gzip.decompress(verify_digest(path, compressed, label=label))
    if hashlib.sha256(data).hexdigest() != uncompressed:
        raise IntegrityError(f"Uncompressed fixture checksum mismatch: {label or path}")
    return data


def verify_manifest_files(root, files, *, label=None):
    """Verify safe nested {relative filename: sha256} or {filename: metadata}."""
    for name, expected in files.items():
        path = safe_path(root, name)
        checksum = expected if isinstance(expected, str) else expected["sha256"]
        if not path.is_file():
            raise IntegrityError(f"Missing fixture file: {label or ''}/{name}")
        if isinstance(expected, dict) and path.stat().st_size != expected["size_bytes"]:
            raise IntegrityError(f"Fixture size mismatch: {name}")
        if digest(path) != checksum:
            raise IntegrityError(f"Fixture checksum mismatch: {label or ''}/{name}")


@contextmanager
def _publication(destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with file_lock(destination.parent / ("." + destination.name + ".lock")):
        if destination.exists() or destination.is_symlink():
            raise FileExistsError(destination)
        with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".bundle-") as temporary:
            work = Path(temporary)
            yield work
            os.rename(work, destination)


def portable_receipts(value):
    """Acquisition receipts as a bundle keeps them: without download times, which
    differ between otherwise identical builds. (Receipts already record local files
    by their place in the cache or their name, never by this machine's paths.)"""
    if isinstance(value, dict):
        return {key: portable_receipts(item) for key, item in value.items() if key != "retrieved_at"}
    if isinstance(value, list):
        return [portable_receipts(item) for item in value]
    return value


def compact_header(header, records):
    """Keep assembly-defining SQs, comments, RG identity and proven PG ancestry.

    If any selected record has no explicit PG, producer lineage is unresolved:
    preserve all PG entries rather than guessing which aligner produced it.
    Missing source RG/PG declarations stay missing. Original header is archived.
    """
    result = copy.deepcopy(header)
    groups = {r.read.get_tag("RG") for r in records if r.read.has_tag("RG")}
    result["RG"] = [r for r in result.get("RG", []) if r["ID"] in groups]
    if records and all(r.read.has_tag("PG") for r in records):
        programs = {r.read.get_tag("PG") for r in records}
        programs.update(row["PG"] for row in result["RG"] if "PG" in row)
        by_id = {row["ID"]: row for row in result.get("PG", [])}
        pending = list(programs)
        while pending:
            previous = by_id.get(pending.pop(), {}).get("PP")
            if previous and previous not in programs:
                programs.add(previous)
                pending.append(previous)
        result["PG"] = [row for row in result.get("PG", []) if row["ID"] in programs]
    return result


def _write_bam(path, header, records, counts):
    import pysam
    header = copy.deepcopy(header)
    header.setdefault("HD", {})["SO"] = "coordinate"
    header["HD"].pop("SS", None)
    header["HD"].pop("GO", None)
    by_id = {r.digest: r for r in records}
    if missing := Counter(counts) - Counter(r.digest for r in records):
        raise IntegrityError(f"Missing export record occurrences: {dict(missing)}")
    ordered = sorted(counts, key=lambda k: _record_order(by_id[k], len(header["SQ"])))
    path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for key in ordered:
            for _ in range(counts[key]):
                out.write(by_id[key].read)
    pysam.index(str(path))
    if record_multiset(path) != Counter(counts):
        raise IntegrityError("BAM export changed original record bytes/multiplicity")
    with pysam.AlignmentFile(path) as bam:
        return bam.header.to_dict()


def _record_order(record, reference_count):
    read = record.read
    return (read.reference_id if read.reference_id >= 0 else reference_count,
            read.reference_start, record.digest)


def _inventory(work):
    return {p.relative_to(work).as_posix(): dict(sha256=digest(p), size_bytes=p.stat().st_size)
            for p in sorted(work.rglob("*")) if p.is_file() and p != work / "manifest.json"}


def _finish(work, manifest, budget):
    manifest["files"] = _inventory(work)
    manifest["size_budget_bytes"] = budget
    manifest["total_size_bytes"] = sum(f["size_bytes"] for f in manifest["files"].values())
    write_json(work / "manifest.json", manifest)
    if manifest["total_size_bytes"] + (work / "manifest.json").stat().st_size > budget:
        raise IntegrityError(f"Fixture bundle exceeds {budget} byte size budget")
    verify_bundle(work)
    return manifest


def pack_bundle(selection, destination, *, header_policy="full", size_budget=DEFAULT_SIZE_BUDGET, parent=None):
    """Store shared records once per source; atomically publish a verified bundle.

    The manifest embeds the recipe digest, selected multiset, original header,
    acquisition receipts, scope, reasons, source license and toolchain. No source
    BAM or sibling repository is needed to verify, list or export it afterward.
    """
    import pysam
    if header_policy not in ("full", "compact"):
        raise ValueError("header_policy must be full or compact")
    from . import __version__
    with _publication(destination) as work:
        write_json(work / "recipe.json", selection.recipe)
        write_json(work / "acquisition.json", portable_receipts(selection.receipts))
        manifest_sources = {}
        manifest = dict(schema_version=1, kind="osteosarc-fixture-bundle", recipe_sha256=stable_id(selection.recipe),
                        record_encoding=RECORD_ENCODING, members=selection.members, sources=manifest_sources,
                        parent=parent, header_policy=header_policy, suitable_for_abundance=False,
                        toolchain=dict(osteosarc=__version__, pysam=pysam.__version__, samtools=pysam.__samtools_version__),
                        redistribution=selection.recipe.get("redistribution", {"license": "unresolved"}))
        for sid, header in sorted(selection.headers.items()):
            counts = Counter()
            for member in selection.members.values():
                if member["source"] == sid:
                    counts |= Counter(member["records"])
            stem = "sources/" + stable_id(sid)[:24]
            path = safe_path(work, stem + ".bam")
            header_path = safe_path(work, stem + ".header.json")
            records = selection.records[sid]
            chosen = [r for r in records if r.digest in counts]
            exported = compact_header(header, chosen) if header_policy == "compact" else header
            exported = _write_bam(path, exported, records, counts)
            write_json(header_path, header)
            manifest_sources[sid] = dict(identity=selection.recipe["sources"][sid], bam=stem + ".bam",
                index=stem + ".bam.bai", original_header=stem + ".header.json", header_sha256=stable_id(exported),
                records=dict(sorted(counts.items())), record_multiset_sha256=stable_id(dict(counts)),
                record_count=sum(counts.values()))
        return _finish(work, manifest, size_budget)


def _verify_index(path, index):
    import pysam
    try:
        with pysam.AlignmentFile(path, index_filename=str(index)) as bam:
            observed = Counter(r.to_string() for r in bam if r.reference_id >= 0)
            indexed = Counter(r.to_string() for contig in bam.references for r in bam.fetch(contig))
            if observed != indexed:
                raise IntegrityError(f"Index does not enumerate the stored mapped records: {index.name}")
    except (ValueError, OSError) as error:
        raise IntegrityError(f"Invalid fixture BAM/index {path.name}: {error}") from error


def _verified_counts(value, label):
    if not isinstance(value, dict) or any(
            not is_sha256(key)
            or type(count) is not int or count < 1 for key, count in value.items()):
        raise IntegrityError(f"Invalid record multiset: {label}")
    return Counter(value)


def _verify_member(name, member, declared, recipe):
    counts = _verified_counts(member.get("records"), name)
    if type(member.get("record_count")) is not int or member["record_count"] != sum(counts.values()):
        raise IntegrityError(f"Member record count differs: {name}")
    if member.get("source") != declared["source"] or member.get("target") != declared["target"]:
        raise IntegrityError(f"Member target/source differs: {name}")
    reasons = member.get("reasons")
    if (not isinstance(reasons, dict) or set(reasons) != set(counts)
            or any(not isinstance(values, list) or not values or any(not isinstance(v, str) or not v for v in values)
                   for values in reasons.values())):
        raise IntegrityError(f"Member reasons differ from records: {name}")
    kind, status = declared["policy"]["kind"], member.get("status")
    unavailable = ("unresolved" if recipe["targets"][declared["target"]]["kind"] == "unresolved"
                   else "omitted" if kind == "omitted" else None)
    if unavailable:
        if status != unavailable or counts:
            raise IntegrityError(f"Unavailable member status/records differ: {name}")
    elif (status not in ("selected", "empty", "truncated") or (status == "empty" and counts)
          or (status == "selected" and not counts) or (kind == "empty" and (status != "empty" or counts))):
        raise IntegrityError(f"Member status/records differ: {name}")
    return counts


def _folder(bundle, cache=None):
    """A bundle's folder: bundle is a published bundle's name (such as openvax-v2) or a path."""
    from .shared import bundle_folder
    return bundle_folder(bundle, cache=cache)


def verify_bundle(bundle, *, sha256=None, cache=None):
    """Verify bytes, recipe/membership, original record multiplicity and indexes offline.

    bundle is a folder, or a published bundle's name (such as openvax-v2), which is
    downloaded the first time. Pin ``sha256`` to the manifest hash when loading an
    externally supplied data version. Internal checks detect corruption; an
    unpinned manifest is not an authenticity signature. Verifying a folder needs
    neither SAMtools nor network.
    """
    import pysam
    root = _folder(bundle, cache)
    if sha256 and digest(root / "manifest.json") != sha256:
        raise IntegrityError("Pinned bundle manifest checksum mismatch")
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("schema_version") != 1 or manifest.get("kind") != "osteosarc-fixture-bundle":
        raise IntegrityError("Unsupported fixture bundle schema")
    files = manifest["files"]
    verify_manifest_files(root, files)
    actual = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file() or p.is_symlink()}
    if actual != set(files) | {"manifest.json"}:
        raise IntegrityError("Bundle contains unlisted or missing files")
    recipe = validate_recipe(json.loads(safe_path(root, "recipe.json").read_text()))
    if stable_id(recipe) != manifest["recipe_sha256"]:
        raise IntegrityError("Bundle recipe digest mismatch")
    if set(manifest["members"]) != set(recipe["members"]):
        raise IntegrityError("Bundle member set differs from recipe")
    for name, member in manifest["members"].items():
        _verify_member(name, member, recipe["members"][name], recipe)
    if manifest.get("record_encoding") != RECORD_ENCODING:
        raise IntegrityError("Unsupported record identity encoding")
    if manifest.get("header_policy") not in ("full", "compact"):
        raise IntegrityError("Unsupported header policy")
    total = sum(p.stat().st_size for p in root.rglob("*") if p.is_file())
    if total > manifest["size_budget_bytes"] or sum(f["size_bytes"] for f in files.values()) != manifest["total_size_bytes"]:
        raise IntegrityError("Bundle size budget or total differs")
    needed_sources = {m["source"] for m in manifest["members"].values() if m["status"] not in ("unresolved", "omitted")}
    if set(manifest["sources"]) != needed_sources:
        raise IntegrityError("Bundle source set differs from selected members")
    source_records = {}
    for sid, source in manifest["sources"].items():
        if source["identity"] != recipe["sources"][sid]:
            raise IntegrityError(f"Bundle source identity differs from recipe: {sid}")
        counts = _verified_counts(source["records"], sid)
        if type(source["record_count"]) is not int or sum(counts.values()) != source["record_count"] or stable_id(dict(counts)) != source["record_multiset_sha256"]:
            raise IntegrityError(f"Source multiset/count digest mismatch: {sid}")
        path, index = safe_path(root, source["bam"]), safe_path(root, source["index"])
        if record_multiset(path) != counts:
            raise IntegrityError(f"Source record multiset/multiplicity differs: {sid}")
        with pysam.AlignmentFile(path) as bam:
            exported_header = bam.header.to_dict()
            if "header_sha256" not in source:
                raise IntegrityError(f"Source {sid} comes from a bundle made by osteosarc 0.2 or earlier; "
                                     "make the bundle again with this osteosarc")
            if stable_id(exported_header) != source["header_sha256"]:
                raise IntegrityError(f"Exported header differs: {sid}")
        original = json.loads(safe_path(root, source["original_header"]).read_text())
        source_records[sid] = list(read_records(path))
        expected_header = (compact_header(original, source_records[sid]) if manifest["header_policy"] == "compact" else original)
        expected_header = copy.deepcopy(expected_header)
        expected_header.setdefault("HD", {})["SO"] = "coordinate"
        for key in ("SS", "GO"):
            expected_header["HD"].pop(key, None)
        # pysam omits empty header sections.
        expected_header = {k: v for k, v in expected_header.items() if v}
        if expected_header != exported_header:
            raise IntegrityError(f"Source header semantics differ: {sid}")
        union = Counter()
        for member in manifest["members"].values():
            if member["source"] == sid:
                union |= Counter(member["records"])
        if union != counts:
            raise IntegrityError(f"Shared source union differs from members: {sid}")
        _verify_index(path, index)
    for name, member in manifest["members"].items():
        declared = recipe["members"][name]
        if member["status"] in ("unresolved", "omitted"):
            continue
        if declared["policy"]["kind"] == "exact":
            expected = Counter(declared["policy"].get("records", {}))
            if declared["policy"].get("duplicate_policy") == "identical-record-once":
                expected = Counter(dict.fromkeys(expected, 1))
            if expected - Counter(member["records"]) or (not declared.get("context_regions") and not declared.get("retain_partners") and Counter(member["records"]) != expected):
                raise IntegrityError(f"Member differs from pinned exact recipe: {name}")
    return manifest


def list_bundle(bundle, *, cache=None):
    """Each member of a bundle (a published name such as openvax-v2, or a folder):
    its status, record counts and the reasons its records were kept."""
    return verify_bundle(bundle, cache=cache)["members"]


def subset_bundle(bundle, members, destination, *, recipe_id=None, cache=None,
                  size_budget=DEFAULT_SIZE_BUDGET):
    """Repack named members offline, preserving original headers and receipts.

    Members are exact names, including empty, omitted and unresolved members.
    Selection policies are not rerun: their recorded outcomes and reasons survive
    unchanged. Only referenced sources, targets and record occurrences are kept.
    The parent manifest checksum pins the provenance of this subset. A published
    bundle name is downloaded on first use; a local folder needs no cache/network.
    """
    if isinstance(members, (str, bytes)):
        raise TypeError("members must be an iterable of exact member names, not a string")
    names = sorted(set(members))
    root = _folder(bundle, cache)
    manifest = verify_bundle(root)
    if missing := set(names) - manifest["members"].keys():
        raise KeyError(f"Unknown bundle members: {sorted(missing)}")
    recipe = json.loads((root / "recipe.json").read_text())
    recipe["id"] = recipe_id if recipe_id is not None else recipe["id"] + "-subset-" + stable_id(names)[:12]
    recipe["members"] = {name: recipe["members"][name] for name in names}
    for section, field in (("sources", "source"), ("targets", "target")):
        needed = {m[field] for m in recipe["members"].values()}
        recipe[section] = {key: value for key, value in recipe[section].items() if key in needed}
    recipe = validate_recipe(recipe)
    selected = {name: copy.deepcopy(manifest["members"][name]) for name in names}
    active = {m["source"] for m in selected.values() if m["status"] not in ("omitted", "unresolved")}
    headers, records = {}, {}
    for sid in sorted(active):
        source = manifest["sources"][sid]
        headers[sid] = json.loads(safe_path(root, source["original_header"]).read_text())
        records[sid] = list(read_records(safe_path(root, source["bam"])))
    receipts = json.loads((root / "acquisition.json").read_text())
    selection = FixtureSelection(recipe, selected, headers, records,
                                 {sid: value for sid, value in receipts.items() if sid in recipe["sources"]})
    return pack_bundle(selection, destination, header_policy=manifest["header_policy"],
                       size_budget=size_budget,
                       parent=dict(manifest_sha256=digest(root / "manifest.json"),
                                   recipe_sha256=manifest["recipe_sha256"]))


def export_bundle(bundle, to, *, members=None, format="bam", cache=None):
    """Write a bundle's members into a folder, each as a file named after it.

    bundle is a published bundle's name (such as openvax-v2) or a folder. A BAM
    export (NAME.bam, with its index; a member already named x.bam is written as
    x.bam) holds exactly the member's records, repeats included. SAM text
    (NAME.sam or NAME.sam.gz) keeps every field but can't promise binary float
    and tag types. The folder may already exist: a file there that holds the same
    records is kept, and one that differs is an error, in which case nothing is
    written. Members without reads (unresolved or omitted) are skipped; empty
    members give valid empty files. Returns {member: path}. For one member in a
    test, bundle_file is simpler.
    """
    _check_format(format)
    root = _folder(bundle, cache)
    manifest = verify_bundle(root)
    return _write_members(root, manifest, members, to, format)


def _check_format(format):
    if format not in ("bam", "sam", "sam.gz"):
        raise ValueError(f"Export format must be bam, sam or sam.gz, not {format!r}")


def export_target(to, name, format):
    """Where a member is written: under its own name when it already ends in the format's extension."""
    return safe_path(Path(to), name if name.endswith("." + format) else f"{name}.{format}")


def _write_members(root, manifest, members, to, format, *, naming=None):
    """export_bundle's work, for a bundle already verified. naming gives each
    member's path in the folder (by default export_target's)."""
    import pysam
    _check_format(format)
    to = Path(to)
    names = sorted(set(manifest["members"] if members is None else members))
    if missing := set(names) - manifest["members"].keys():
        raise KeyError(f"Unknown bundle members: {sorted(missing)}")
    by_source, targets = {}, {}
    for name in names:
        member = manifest["members"][name]
        if member["status"] not in ("unresolved", "omitted"):
            by_source.setdefault(member["source"], []).append(name)
            # Checks every name before writing any.
            targets[name] = safe_path(to, naming(name)) if naming else export_target(to, name, format)
    by_target = {}
    for name, target in targets.items():
        if target in by_target:
            raise IntegrityError(f"Members {by_target[target]} and {name} would both be written to {target}; "
                                 "export them separately")
        by_target[target] = name
    to.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=to, prefix=".export-") as temporary:
        work, moves = Path(temporary), []
        for sid, group in sorted(by_source.items()):
            path = safe_path(root, manifest["sources"][sid]["bam"])
            records = list(read_records(path))
            with pysam.AlignmentFile(str(path)) as bam:
                header = bam.header.to_dict()
            for name in group:
                counts, target = manifest["members"][name]["records"], targets[name]
                made = safe_path(work, target.relative_to(to).as_posix())
                made.parent.mkdir(parents=True, exist_ok=True)
                if format == "bam":
                    _write_bam(made, header, records, counts)
                else:
                    by_id = {r.digest: r for r in records}
                    ordered = sorted(counts, key=lambda k: _record_order(by_id[k], len(header["SQ"])))
                    text = str(pysam.AlignmentHeader.from_dict(header))
                    text += "".join((by_id[key].read.to_string() + "\n") * counts[key] for key in ordered)
                    made.write_bytes(gzip.compress(text.encode(), mtime=0) if format == "sam.gz" else text.encode())
                index = (Path(str(made) + ".bai"), Path(str(target) + ".bai"))
                if not _same_export(made, target, format):
                    moves += [(made, target)] + ([index] if format == "bam" else [])
                elif format == "bam" and not index[1].exists():
                    moves.append(index)
        # Check every file before moving any, so a conflict leaves the folder as it was.
        for made, target in moves:
            if target.exists():
                raise FileExistsError(f"{target} already exists with different contents; "
                                      "move it, or choose another folder")
        for made, target in moves:
            target.parent.mkdir(parents=True, exist_ok=True)
            os.replace(made, target)
    return targets


def _same_export(made, target, format):
    """Whether target already holds made's records (compression and index bytes can differ)."""
    import pysam
    if not target.exists():
        return False
    if format == "sam":
        return target.read_bytes() == made.read_bytes()
    if format == "sam.gz":
        try:
            return gzip.decompress(target.read_bytes()) == gzip.decompress(made.read_bytes())
        except (OSError, EOFError):
            return False
    try:
        with pysam.AlignmentFile(str(target)) as old, pysam.AlignmentFile(str(made)) as new:
            if old.header.to_dict() != new.header.to_dict():
                return False
        return record_multiset(target) == record_multiset(made)
    except (OSError, ValueError):
        return False


def _active(recipe, sid):
    """A source's members that need reads."""
    return [m for m in recipe["members"].values() if m["source"] == sid
            and m["policy"]["kind"] != "omitted" and recipe["targets"][m["target"]]["kind"] != "unresolved"]


def sources_to_read(recipe):
    """The sources generate_bundle reads from their BAMs: those with members that need
    reads, and no archive."""
    return [sid for sid, source in recipe["sources"].items() if "archive" not in source and _active(recipe, sid)]


def generate_bundle(recipe, destination, *, sources=None, cache=None, dataset=None, **pack_options):
    """Acquire declared pinned archives or indexed windows, select and pack.

    Explicit ``sources`` take precedence and are checked against archive hashes.
    A source ``archive`` requires url/sha256/size_bytes; it is a bounded historical
    input, not permission to download the original full BAM. Otherwise, with a
    ``dataset``, each BAM is the one it lists under the source's identity, unchanged:
    any snapshot will do in which it is, when the identity pins the BAM's size and
    modification time, as make_bundle's do. Without one, the source's
    ``identity.url`` and ``index`` plus declared regions drive indexed acquisition.
    """
    recipe = validate_recipe(recipe)
    cache = cache if isinstance(cache, Cache) else dataset.cache if dataset is not None else Cache(cache)
    inputs = dict(sources or {})
    archive_receipts = {}
    for sid, source in recipe["sources"].items():
        active = _active(recipe, sid)
        if not active or sid in inputs:
            continue
        if "archive" in source:
            archive = source["archive"]
            receipt = cache.fetch(archive["url"], sha256=archive["sha256"], size=archive["size_bytes"],
                                  max_bytes=pack_options.get("size_budget", DEFAULT_SIZE_BUDGET))
            inputs[sid] = cache.path(receipt)
            archive_receipts[sid] = receipt.to_dict()
        else:
            regions = [Region(**r) for r in source.get("regions", [])]
            if not regions:
                regions = [Region(**r) for m in active for r in m.get("regions", []) + m.get("context_regions", [])]
            options = dict(source.get("acquisition", {}))
            if "filters" in options:
                from .reads import ReadFilter
                options["filters"] = ReadFilter(**options["filters"])
            if dataset is None:
                identity = source["identity"]
                if not identity.get("url"):
                    raise SchemaError(f"Source {sid} requires identity.url without a Dataset")
                url = identity["url"]
                if "://" in url and source.get("index") is None and not identity.get("index_urls"):
                    raise SchemaError(f"Source {sid} names no index for its BAM; pass dataset=, a snapshot "
                                      "that lists it")
                inferred_format = "cram" if Path(urlsplit(url).path).suffix.lower() == ".cram" else "bam"
                asset = File(id=identity.get("id", stable_id(url)), key=identity.get("key", url), url=url,
                              kind="alignment", format=identity.get("format", inferred_format),
                              size=identity.get("size"), modified=identity.get("modified"),
                              index_urls=tuple(identity.get("index_urls", ())))
                inputs[sid] = extract_reads(asset, regions, cache=cache,
                                            index=source.get("index"), snapshot_id=source.get("snapshot_id"), **options)
            else:
                identity = source["identity"]
                lookup = identity["key"] if "key" in identity else identity.get("url", identity.get("id"))
                asset = dataset.file(lookup)
                made_in = source.get("snapshot_id", dataset.id)
                if made_in != dataset.id and any(identity.get(key) is None for key in ("size", "modified")):
                    raise IntegrityError(f"Snapshot identity differs: source {sid} pins no size and modification "
                                         f"time, so only the snapshot it was made from ({str(made_in)[:12]}) can read it")
                changed = [key for key in ("id", "key", "url", "size", "modified")
                           if key in identity and getattr(asset, key) != identity[key]]
                if changed:
                    raise IntegrityError(f"Snapshot {dataset.name} lists another BAM for source {sid} than the "
                                         f"recipe pins (its {', '.join(changed)} changed); open a snapshot in "
                                         "which it's unchanged")
                if source.get("index") is not None:
                    options["index"] = source["index"]
                inputs[sid] = dataset.extract_reads(asset, regions, **options)
    selection = select_fixtures(recipe, inputs)
    for sid, receipt in archive_receipts.items():
        selection.receipts[sid]["archive_acquisition"] = receipt
    return pack_bundle(selection, destination, **pack_options)
