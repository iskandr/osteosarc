"""Reviewed, snapshot-pinned VCF variant-source inventory and normal-evidence relationships.

Joins stable file IDs and exact VCF ``#CHROM`` sample columns to reviewed
specimen/library IDs, biological normal groups, callers, reference-confidence
scope (gVCF vs variant-only), and processing/annotation/duplicate relationships.

Works both with an :class:`~osteosarc.Dataset` snapshot and directly on any
local VCF/VCF.gz collection or directory via :func:`scan_vcf_sources`.
Unreviewed sample columns remain explicitly ``unresolved``, and published
``File.claims`` and VCF header assertions are preserved verbatim rather than
deriving assignments from capitalization or filename/column substrings.
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from pathlib import Path, PurePosixPath
from typing import Any, cast

from .cache import stable_id
from .errors import IntegrityError, SchemaError
from .models import Collection, File, Files

REFERENCE_CONFIDENCE_SCOPES = ("gvcf", "variant_only", "unknown")
VARIANT_SCOPES = ("somatic", "germline", "sv", "cnv", "joint", "unknown")
RELATIONSHIP_TYPES = (
    "annotated_copy", "processing_copy", "reprocessed_normal_library",
    "redelivered_normal_draw", "gvcf_to_called_vcf", "subset_or_filtered_view",
)

_CALLER_PATTERNS = (
    ("dragen", re.compile(r"^##(?:DRAGENCommandLine|source=DRAGEN)\b", re.I)),
    ("mutect2", re.compile(r"^##(?:GATKCommandLine\.Mutect2|source=Mutect2|.*Mutect2)\b", re.I)),
    ("haplotypecaller", re.compile(r"^##(?:GATKCommandLine\.HaplotypeCaller|source=HaplotypeCaller)\b", re.I)),
    ("strelka", re.compile(r"^##(?:source=strelka|cmdline=.*strelka|content=strelka)", re.I)),
    ("manta", re.compile(r"^##(?:source=GenerateSVCandidates|cmdline=.*manta|source=Manta)", re.I)),
    ("deepvariant", re.compile(r"^##(?:DeepVariant_version|source=DeepVariant)\b", re.I)),
    ("sage", re.compile(r"^##(?:sageVersion|source=SAGE)\b", re.I)),
    ("purple", re.compile(r"^##(?:purpleVersion|source=PURPLE)\b", re.I)),
    ("esvee", re.compile(r"^##(?:esveeVersion|source=ESVEE)\b", re.I)),
    ("pindel", re.compile(r"^##source=pindel\b", re.I)),
    ("freebayes", re.compile(r"^##source=freeBayes\b", re.I)),
    ("varscan", re.compile(r"^##source=VarScan", re.I)),
    ("lofreq", re.compile(r"^##source=lofreq", re.I)),
    ("cnvkit", re.compile(r"^##source=CNVkit", re.I)),
    ("cegat", re.compile(r"^##source=CeGaT", re.I)),
)
_ANNOTATOR_PATTERNS = (
    ("VEP", re.compile(r"^##(?:VEP=|INFO=<ID=CSQ,)", re.I)),
    ("SnpEff", re.compile(r"^##(?:SnpEffVersion=|SnpEffCmd=|INFO=<ID=ANN,)", re.I)),
    ("PAVE", re.compile(r"^##(?:paveVersion=|INFO=<ID=PAVE_TI,)", re.I)),
    ("ANNOVAR", re.compile(r"^##(?:ANNOVAR|INFO=<ID=Func\.refGene,)", re.I)),
)
_GVCF_PATTERNS = (
    re.compile(r"^##ALT=<ID=NON_REF\b"),
    re.compile(r"^##GVCFBlock"),
    re.compile(r"^##(?:DRAGENCommandLine|GATKCommandLine)\b.*(?:--emit-ref-confidence|-ERC)\s*=?\s*(?:GVCF|BP_RESOLUTION)\b", re.I),
)
_VCF_FILE_RE = re.compile(r"\.(?:g?vcf|bcf)(?:\.(?:gz|bgz))?$", re.I)
_BCF_FILE_RE = re.compile(r"\.bcf(?:\.(?:gz|bgz))?$", re.I)
_RECORD_FIELDS = (
    "header_status", "caller", "variant_scope", "reference_confidence_scope",
    "is_annotated", "annotators", "sample_columns", "samples",
    "source_claims", "header_assertions", "content_sha256", "notes",
)


@dataclass(frozen=True)
class VcfHeaderSummary:
    """Header-only VCF facts without reading variant bodies or alignment files."""

    fileformat: str | None = None
    sample_columns: tuple[str, ...] = ()
    caller: str | None = None
    caller_evidence: tuple[str, ...] = ()
    reference_confidence_scope: str = "unknown"
    reference_confidence_evidence: tuple[str, ...] = ()
    variant_scope: str = "unknown"
    is_annotated: bool = False
    annotators: tuple[str, ...] = ()
    header_sample_assertions: dict = field(default_factory=dict)
    annotation_input_hints: tuple[str, ...] = ()


@dataclass(frozen=True)
class VcfSampleAssignment:
    """Mapping for one exact VCF ``#CHROM`` sample column."""

    column_index: int
    column_name: str
    assignment_status: str
    specimen_id: str | None = None
    library_id: str | None = None
    biological_normal_group: str | None = None
    tissue: str | None = None
    role_in_vcf: str = "unknown"
    provider: str | None = None
    assay: str | None = None
    basis: str = "unresolved"
    source_assertions: dict = field(default_factory=dict)
    notes: str = ""


@dataclass(frozen=True)
class ProcessingRelationship:
    """Explicit non-independence or derivation link between variant products."""

    relationship_type: str
    related_file_id: str | None = None
    related_key: str | None = None
    group_id: str | None = None
    independent_evidence: bool = False
    basis: str = "reviewed"
    evidence: tuple[str, ...] = ()
    notes: str = ""


@dataclass(frozen=True)
class VariantSourceRecord:
    """One VCF/BCF product in a snapshot-pinned variant-source inventory."""

    file_id: str
    key: str
    url: str
    format: str
    size: int | None = None
    modified: str | int | None = None
    index_urls: tuple[str, ...] = ()
    header_status: str = "uninspected"
    caller: str | None = None
    variant_scope: str = "unknown"
    reference_confidence_scope: str = "unknown"
    is_annotated: bool = False
    annotators: tuple[str, ...] = ()
    sample_columns: tuple[str, ...] = ()
    samples: tuple[VcfSampleAssignment, ...] = ()
    relationships: tuple[ProcessingRelationship, ...] = ()
    source_claims: tuple[dict, ...] = ()
    header_assertions: dict = field(default_factory=dict)
    content_sha256: str | None = None
    notes: str = ""

    @property
    def id(self):
        return self.file_id

    @property
    def normal_samples(self):
        """Sample columns explicitly resolved as normal/blood (including inside somatic VCFs)."""
        return tuple(s for s in self.samples if s.role_in_vcf == "normal" or s.tissue == "blood")

    @property
    def has_normal_column(self):
        return bool(self.normal_samples)

    @property
    def biological_normal_groups(self):
        return tuple(dict.fromkeys(s.biological_normal_group for s in self.samples if s.biological_normal_group))

    @property
    def unresolved_columns(self):
        return tuple(s.column_name for s in self.samples if s.assignment_status != "resolved")


class VariantSourceInventory(Collection):
    """Snapshot-pinned inventory of VCF/BCF products and reviewed sample assignments."""

    def __init__(self, items=(), *, snapshot_id, snapshot_name=None, reviewed_snapshot_id=None,
                 inventory_scope="reviewed_sample_columns_and_normal_groups",
                 biological_normal_groups=None, source=None):
        super().__init__(items, source=source)
        self.snapshot_id = snapshot_id
        self.snapshot_name = snapshot_name
        self.reviewed_snapshot_id = reviewed_snapshot_id
        self.inventory_scope = inventory_scope
        self.biological_normal_groups = copy.deepcopy(biological_normal_groups or {})

    def __getitem__(self, key):
        if isinstance(key, slice):
            return self._clone(self._items[key])
        if isinstance(key, str):
            matches = [item for item in self if key in (item.file_id, item.key, item.url)]
            if len(matches) != 1:
                raise KeyError(key)
            return matches[0]
        return self._items[key]

    def _clone(self, items):
        return VariantSourceInventory(
            items, snapshot_id=self.snapshot_id, snapshot_name=self.snapshot_name,
            reviewed_snapshot_id=self.reviewed_snapshot_id, inventory_scope=self.inventory_scope,
            biological_normal_groups=self.biological_normal_groups, source=self.source,
        )

    def where(self, predicate):
        return self._clone(item for item in self if predicate(item))

    def select(self, *, specimen=None, library=None, biological_normal_group=None,
               sample_column=None, caller=None, reference_confidence_scope=None,
               variant_scope=None, tissue=None, role=None, assignment_status=None,
               has_normal_column=None, is_annotated=None):
        """Filter variant sources by explicit reviewed metadata; exact string matching."""
        for label, value, allowed in (
            ("reference_confidence_scope", reference_confidence_scope, REFERENCE_CONFIDENCE_SCOPES),
            ("variant_scope", variant_scope, VARIANT_SCOPES),
        ):
            if value is not None and value not in allowed:
                raise ValueError(f"Unknown {label} {value!r}; choose from: {', '.join(allowed)}")

        rec_filters = [(a, v) for a, v in (
            ("caller", caller), ("reference_confidence_scope", reference_confidence_scope),
            ("variant_scope", variant_scope), ("has_normal_column", has_normal_column),
            ("is_annotated", is_annotated),
        ) if v is not None]
        sample_filters = [(a, v) for a, v in (
            ("specimen_id", specimen), ("library_id", library),
            ("biological_normal_group", biological_normal_group), ("column_name", sample_column),
            ("tissue", tissue), ("role_in_vcf", role), ("assignment_status", assignment_status),
        ) if v is not None]

        return self.where(
            lambda rec: not any(getattr(rec, a) != v for a, v in rec_filters)
            and (not sample_filters or any(all(getattr(s, a) == v for a, v in sample_filters) for s in rec.samples))
        )

    def normal_evidence_sources(self, *, specimen=None, biological_normal_group=None, caller=None,
                                reference_confidence_scope=None, include_somatic_with_normal=True,
                                include_annotated=True, include_processing_copies=True):
        """Return variant sources carrying at least one resolved normal column."""
        selected = self.select(
            specimen=specimen, biological_normal_group=biological_normal_group,
            caller=caller, reference_confidence_scope=reference_confidence_scope,
            has_normal_column=True,
        )
        return selected.where(
            lambda r: (include_somatic_with_normal or r.variant_scope != "somatic")
            and (include_annotated or (not r.is_annotated and not any(rel.relationship_type == "annotated_copy" for rel in r.relationships)))
            and (include_processing_copies or not any(rel.relationship_type == "processing_copy" for rel in r.relationships))
        )

    def coverage(self):
        """Summary counts for auditing completeness, callers, scopes, and normal groups."""
        return {
            "total_variant_files": len(self),
            "header_statuses": dict(sorted(Counter(r.header_status for r in self).items())),
            "callers": dict(sorted(Counter(r.caller or "unknown" for r in self).items())),
            "reference_confidence_scopes": dict(sorted(Counter(r.reference_confidence_scope for r in self).items())),
            "variant_scopes": dict(sorted(Counter(r.variant_scope for r in self).items())),
            "resolved_sample_columns": sum(1 for r in self for s in r.samples if s.assignment_status == "resolved"),
            "unresolved_sample_columns": sum(1 for r in self for s in r.samples if s.assignment_status != "resolved"),
            "normal_evidence_files": sum(1 for r in self if r.has_normal_column),
            "biological_normal_groups": sorted({g for r in self for g in r.biological_normal_groups}),
        }

    def to_dict(self):
        """Snapshot-pinned JSON-serializable inventory for downstream consumers (e.g. Isovar)."""
        return {
            "schema_version": 1, "snapshot_id": self.snapshot_id, "snapshot_name": self.snapshot_name,
            "reviewed_snapshot_id": self.reviewed_snapshot_id, "inventory_scope": self.inventory_scope,
            "coverage": self.coverage(), "biological_normal_groups": copy.deepcopy(self.biological_normal_groups),
            "sources": [asdict(item) for item in self],
        }


@lru_cache(maxsize=1)
def _default_assignments_data():
    return json.loads((Path(__file__).with_name("data") / "variant-source-assignments.json").read_text(encoding="utf-8"))


def load_reviewed_assignments(path=None):
    """Load a reviewed exact VCF sample-column assignment registry."""
    data = _default_assignments_data() if path is None else json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("schema_version") != 1:
        raise SchemaError(f"Unsupported variant-source assignments schema_version: {data.get('schema_version')!r}")
    return copy.deepcopy(data)


def load_variant_source_inventory(path):
    """Load and validate a snapshot-pinned reviewed variant-source inventory JSON file."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("schema_version") != 1:
        raise SchemaError("Unsupported reviewed variant-source inventory schema")
    if not data.get("snapshot_id"):
        raise SchemaError("Reviewed variant-source inventory requires a snapshot_id")
    if "sources" not in data and "reviewed_files" not in data:
        raise SchemaError("Reviewed variant-source inventory must include 'sources' or 'reviewed_files'")
    return data


class _PrefixStream(io.BufferedIOBase):
    """Prepend peeked bytes to a binary stream without requiring seek()."""

    def __init__(self, prefix, stream):
        self._prefix, self._stream = prefix, stream

    def readable(self):
        return True

    def read(self, size=-1):
        if not self._prefix:
            return self._stream.read(size)
        if size is None or size < 0:
            data, self._prefix = self._prefix + self._stream.read(), b""
            return data
        chunk, self._prefix = self._prefix[:size], self._prefix[size:]
        return chunk if len(chunk) >= size else chunk + self._stream.read(size - len(chunk))

    read1 = read


def _extract_header_lines(text_iter):
    lines = []
    for raw in text_iter:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if line.startswith("##"):
            lines.append(line)
        elif line.startswith("#CHROM"):
            lines.append(line)
            break
        else:
            break
    return tuple(lines)


def read_vcf_header_lines(source):
    """Read only header lines (``##...`` and ``#CHROM...``) from a path or text/binary stream."""
    if isinstance(source, (str, Path)):
        path = Path(source)
        with path.open("rb") as raw:
            compressed = raw.read(2) == b"\x1f\x8b"
        with (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
            return _extract_header_lines(handle)
    if isinstance(source, (io.BufferedIOBase, io.RawIOBase)) or "b" in getattr(source, "mode", ""):
        prefix = source.read(2)
        combined = _PrefixStream(prefix, source)
        binary = gzip.GzipFile(fileobj=combined, mode="rb") if prefix == b"\x1f\x8b" else combined
        wrapper = io.TextIOWrapper(cast(Any, binary), encoding="utf-8-sig", errors="replace")
        try:
            return _extract_header_lines(wrapper)
        finally:
            wrapper.detach()
            if binary is not combined:
                binary.close()
    return _extract_header_lines(source)


def _extract_kv(line):
    inner = line[line.find("<") + 1:line.rfind(">")] if "<" in line and ">" in line else ""
    return {
        m.group(1): m.group(2)[1:-1] if len(m.group(2)) >= 2 and m.group(2)[0] == m.group(2)[-1] == '"' else m.group(2)
        for m in re.finditer(r'([A-Za-z0-9_.-]+)=("[^"]*"|[^,]*)', inner)
    }


def parse_vcf_header(lines_or_text):
    """Parse VCF header lines without reading variant records or guessing sample identity."""
    raw_lines = lines_or_text.splitlines() if isinstance(lines_or_text, str) else list(lines_or_text)
    fileformat, sample_columns, has_chrom, caller = None, (), False, None
    caller_ev, annotators, hints, gvcf_ev, assertions = [], [], [], [], {}
    has_info_end = has_rgq = has_svtype = has_cnv = False

    for raw in raw_lines:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if not line.startswith("#"):
            break
        if line.startswith("#CHROM"):
            has_chrom = True
            fields = line.split("\t")
            sample_columns = tuple(fields[9:]) if len(fields) > 9 else ()
            break
        if line.startswith("##fileformat="):
            fileformat = line.split("=", 1)[1].strip()
        for name, pat in _CALLER_PATTERNS:
            if pat.search(line):
                caller = caller or name
                if line not in caller_ev:
                    caller_ev.append(line)
        for name, pat in _ANNOTATOR_PATTERNS:
            if pat.search(line) and name not in annotators:
                annotators.append(name)
        if line.startswith(("##VEP=", "##SnpEffCmd=")):
            for match in re.findall(r"([^\s\"']+\.(?:vcf|gvcf)(?:\.gz|\.bgz)?)", line, re.I):
                hint = PurePosixPath(match).name
                if hint not in hints:
                    hints.append(hint)
        for pat in _GVCF_PATTERNS:
            if pat.search(line) and line not in gvcf_ev:
                gvcf_ev.append(line)
        has_info_end |= line.startswith("##INFO=<ID=END,")
        has_rgq |= line.startswith(("##FORMAT=<ID=RGQ,", "##FORMAT=<ID=MIN_DP,"))
        has_svtype |= line.startswith(("##INFO=<ID=SVTYPE,", "##ALT=<ID=BND"))
        has_cnv |= line.startswith(("##ALT=<ID=CNV", "##source=CNVkit"))
        if line.startswith(("##tumor_sample=", "##normal_sample=")):
            key, val = line[2:].split("=", 1)
            assertions[key] = val.strip()
        elif line.startswith("##PEDIGREE="):
            assertions.setdefault("pedigree", []).append(_extract_kv(line))
        elif line.startswith("##SAMPLE="):
            parsed = _extract_kv(line)
            if "ID" in parsed:
                assertions.setdefault("samples", {})[parsed["ID"]] = parsed

    if gvcf_ev:
        ref_conf = "gvcf"
    elif has_info_end and has_rgq:
        ref_conf = "gvcf"
        gvcf_ev.append("INFO=END paired with FORMAT=RGQ/MIN_DP")
    else:
        ref_conf = "variant_only" if has_chrom else "unknown"

    variant_scope = _infer_variant_scope(caller, sample_columns, assertions, ref_conf, has_svtype, has_cnv)
    return VcfHeaderSummary(
        fileformat, sample_columns, caller, tuple(caller_ev), ref_conf, tuple(gvcf_ev),
        variant_scope, bool(annotators), tuple(annotators), assertions, tuple(hints),
    )


def _infer_variant_scope(caller, sample_columns, assertions, ref_conf, has_svtype, has_cnv):
    if caller in ("esvee", "manta") or (has_svtype and caller in ("purple", "dragen", "pindel")):
        return "sv"
    if caller == "cnvkit" or (has_cnv and not has_svtype):
        return "cnv"
    if ("tumor_sample" in assertions or "normal_sample" in assertions
            or caller in ("mutect2", "strelka", "sage")
            or any("Derived" in p and "Original" in p for p in assertions.get("pedigree", ()))):
        return "somatic"
    if ref_conf == "gvcf" or caller in ("haplotypecaller", "deepvariant"):
        return "germline"
    return "joint" if len(sample_columns) > 2 else "unknown"


def _assign_sample_columns(sample_columns, *, reviewed_columns, header_assertions, file_claims):
    """Join exact case-sensitive VCF sample columns to reviewed assignments without guessing."""
    out = []
    for idx, col in enumerate(sample_columns):
        assertions = {}
        for role in ("tumor_sample", "normal_sample"):
            if header_assertions.get(role) == col:
                assertions["header_role_assertion"] = role
        for ped in header_assertions.get("pedigree", ()):
            for key in ("Derived", "Original"):
                if ped.get(key) == col:
                    assertions["pedigree_role"] = key
        if col in header_assertions.get("samples", {}):
            assertions["header_sample_meta"] = dict(header_assertions["samples"][col])
        if file_claims:
            assertions["file_claims"] = list(file_claims)
        rev = reviewed_columns.get(col)
        if rev is not None:
            out.append(VcfSampleAssignment(
                idx, col, "resolved", rev.get("specimen_id"), rev.get("library_id"),
                rev.get("biological_normal_group"), rev.get("tissue"), rev.get("role_in_vcf", "unknown"),
                rev.get("provider"), rev.get("assay"), "reviewed", assertions, rev.get("notes", ""),
            ))
        else:
            out.append(VcfSampleAssignment(
                idx, col, "unresolved", source_assertions=assertions,
                notes="No reviewed sample-column assignment; source assertions preserved.",
            ))
    return tuple(out)


def _strip_vcf_extensions(name):
    base = re.sub(r"\.(?:g?vcf|bcf)(?:\.(?:gz|bgz))?$", "", name, flags=re.I)
    return re.sub(r"\.(?:vep|snpeff|annotated|ann|pave|filtered|pass)$", "", base, flags=re.I)


def _reviewed_file_lookup(reviewed_inventory, snapshot_id):
    if reviewed_inventory is None:
        return {}, None, None, {}
    inv_snap = reviewed_inventory.get("snapshot_id")
    if inv_snap and snapshot_id and inv_snap != snapshot_id:
        raise IntegrityError(f"Reviewed variant-source inventory is pinned to snapshot {inv_snap}, not {snapshot_id}")
    by_id = {e["file_id"]: e for e in reviewed_inventory.get("sources", ())}
    for fid, entry in reviewed_inventory.get("reviewed_files", {}).items():
        by_id[fid] = dict(entry, file_id=fid)
    return (by_id, inv_snap, reviewed_inventory.get("inventory_scope"),
            reviewed_inventory.get("biological_normal_groups", {}))


def _build_entry(file, *, reviewed, raw_header, digest_hex, reviewed_columns):
    claims = tuple(asdict(c) for c in file.claims)
    parsed = parse_vcf_header(raw_header) if raw_header is not None else None
    hints = parsed.annotation_input_hints if parsed else ()

    if reviewed is not None:
        if reviewed.get("key") and reviewed["key"] != file.key:
            raise IntegrityError(f"Reviewed inventory key mismatch for file ID {file.id}: {reviewed['key']!r} != {file.key!r}")
        cols = tuple(reviewed.get("sample_columns", ()))
        if parsed and cols and parsed.sample_columns and parsed.sample_columns != cols:
            raise IntegrityError(f"VCF header sample columns for {file.key} differ from reviewed inventory: {parsed.sample_columns!r} != {cols!r}")
        cols = cols or (parsed.sample_columns if parsed else ())
        assertions = dict(parsed.header_sample_assertions if parsed else reviewed.get("header_assertions", {}))
        def _sample_assignment(raw: dict[str, Any]) -> VcfSampleAssignment:
            fields: dict[str, Any] = {**raw, "source_assertions": dict(raw.get("source_assertions", {}))}
            return VcfSampleAssignment(**fields)

        samples = (
            tuple(_sample_assignment(s) for s in reviewed["samples"])
            if reviewed.get("samples")
            else _assign_sample_columns(cols, reviewed_columns=reviewed_columns, header_assertions=assertions, file_claims=claims)
        )
        rels = [ProcessingRelationship(
            r["relationship_type"], r.get("related_file_id"), r.get("related_key"), r.get("group_id"),
            r.get("independent_evidence", False), r.get("basis", "reviewed"), tuple(r.get("evidence", ())), r.get("notes", ""),
        ) for r in reviewed.get("relationships", ())]
        status, notes = "reviewed", reviewed.get("notes", "")
    elif parsed is not None:
        cols, assertions, rels, status, notes = parsed.sample_columns, parsed.header_sample_assertions, [], "inspected", ""
        samples = _assign_sample_columns(cols, reviewed_columns=reviewed_columns, header_assertions=assertions, file_claims=claims)
    else:
        cols, assertions, samples, rels = (), {}, (), []
        status, notes = "uninspected", "VCF header not inspected offline; sample columns remain uninspected."

    rev = reviewed or {}
    return dict(
        file=file, header_status=status,
        caller=rev.get("caller") or (parsed.caller if parsed else None),
        variant_scope=rev.get("variant_scope") or (parsed.variant_scope if parsed else "unknown"),
        reference_confidence_scope=rev.get("reference_confidence_scope") or (parsed.reference_confidence_scope if parsed else "unknown"),
        is_annotated=bool(rev.get("is_annotated", parsed.is_annotated if parsed else False)),
        annotators=tuple(rev.get("annotators", parsed.annotators if parsed else ())),
        sample_columns=cols, samples=samples, relationships=rels, source_claims=claims,
        header_assertions=assertions, content_sha256=digest_hex, notes=notes,
    ), hints


def build_variant_source_inventory(files, *, snapshot_id, snapshot_name=None, headers=None,
                                   content_digests=None, reviewed_inventory=None, assignments=None,
                                   local_paths=None, inventory_scope=None):
    """Build a snapshot-pinned :class:`VariantSourceInventory` from variant files."""
    base = load_reviewed_assignments() if assignments is None else copy.deepcopy(assignments)
    reviewed_columns = dict(base.get("sample_columns", {}))
    normal_groups = dict(base.get("biological_normal_groups", {}))
    scope = inventory_scope or base.get("inventory_scope", "reviewed_sample_columns_and_normal_groups")
    reviewed_snap = base.get("reference_snapshot_id")

    reviewed_files, inv_snap, inv_scope, inv_groups = _reviewed_file_lookup(reviewed_inventory, snapshot_id)
    reviewed_snap = inv_snap if inv_snap is not None else reviewed_snap
    scope = inv_scope if inv_scope is not None else scope
    normal_groups.update(inv_groups)
    if reviewed_inventory and "sample_columns" in reviewed_inventory:
        reviewed_columns.update(reviewed_inventory["sample_columns"])

    headers, content_digests, local_paths = headers or {}, content_digests or {}, local_paths or {}
    preliminary, hints_by_id = [], {}
    for file in files:
        if file.kind != "variants":
            continue
        reviewed = reviewed_files.get(file.id)
        raw_header = headers.get(file.id)
        if raw_header is None:
            raw_header = headers.get(file.key)
        if raw_header is None:
            local = local_paths.get(file.id) or local_paths.get(file.key)
            if local is not None and file.format == "vcf":
                raw_header = read_vcf_header_lines(local)
        digest_hex = content_digests.get(file.id) or content_digests.get(file.key) or (reviewed or {}).get("content_sha256")
        entry, hints = _build_entry(file, reviewed=reviewed, raw_header=raw_header,
                                    digest_hex=digest_hex, reviewed_columns=reviewed_columns)
        preliminary.append(entry)
        hints_by_id[file.id] = hints

    _derive_relationships(preliminary, normal_groups, hints_by_id)
    records = [
        VariantSourceRecord(
            file_id=e["file"].id, key=e["file"].key, url=e["file"].url, format=e["file"].format,
            size=e["file"].size, modified=e["file"].modified, index_urls=e["file"].index_urls,
            relationships=tuple(e["relationships"]), **{k: e[k] for k in _RECORD_FIELDS},
        )
        for e in preliminary
    ]
    return VariantSourceInventory(
        records, snapshot_id=snapshot_id, snapshot_name=snapshot_name,
        reviewed_snapshot_id=reviewed_snap, inventory_scope=scope,
        biological_normal_groups=normal_groups,
        source={"snapshot_id": snapshot_id, "reviewed_snapshot_id": reviewed_snap},
    )


def _sha256_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _iter_scan_targets(paths_or_entries, *, root=None, recursive=True):
    items = [paths_or_entries] if isinstance(paths_or_entries, (str, Path)) else list(paths_or_entries)
    resolved_root = Path(root).resolve() if root is not None else None
    seen, targets = set(), []

    def add_target(path, *, key=None, base_dir=None, file_id=None, url=None, claims=()):
        p = Path(path).resolve()
        if p in seen or not p.is_file():
            return
        seen.add(p)
        if key is None:
            anchor = resolved_root if (resolved_root and p.is_relative_to(resolved_root)) else base_dir
            key = p.relative_to(anchor).as_posix() if (anchor and p.is_relative_to(anchor)) else p.name
        targets.append((p, key, file_id, url, claims))

    for item in items:
        if isinstance(item, dict):
            add_target(item["path"], key=item.get("key"), file_id=item.get("file_id"),
                       url=item.get("url"), claims=tuple(item.get("claims", ())))
        elif isinstance(item, tuple) and len(item) == 2:
            add_target(item[1], key=item[0])
        else:
            p = Path(item)
            if p.is_dir():
                base = p.resolve()
                for child in sorted(base.glob("**/*" if recursive else "*")):
                    if child.is_file() and _VCF_FILE_RE.search(child.name):
                        add_target(child, base_dir=base)
            elif p.is_file():
                add_target(p)
            else:
                raise FileNotFoundError(f"VCF path does not exist: {item}")
    return targets


def scan_vcf_sources(paths_or_entries, *, assignments=None, snapshot_id=None, snapshot_name=None,
                     compute_digests=False, root=None, files=None, recursive=True):
    """Scan local VCF/VCF.gz/BCF files or directories (headers only) into a VariantSourceInventory.

    Works standalone on any cohort or directory without requiring an Osteosarc
    snapshot. Optionally computes SHA-256 content digests (for ``processing_copy``
    detection), applies exact reviewed ``assignments`` (dict or JSON path;
    otherwise leaves all sample columns explicitly ``unresolved``), and matches
    relative keys against ``files`` when pinning to an existing snapshot.
    """
    targets = _iter_scan_targets(paths_or_entries, root=root, recursive=recursive)
    existing_by_key = {f.key: f for f in files} if files else {}
    scanned_files, headers, digests = [], {}, {}

    for path, key, explicit_id, explicit_url, claims in targets:
        file_obj = existing_by_key.get(key)
        if file_obj is None:
            url = explicit_url or path.as_uri()
            fmt = "bcf" if _BCF_FILE_RE.search(path.name) else "vcf"
            indices = tuple(idx.as_uri() for ext in (".tbi", ".csi") if (idx := Path(str(path) + ext)).is_file())
            st = path.stat()
            file_obj = File(explicit_id or stable_id(url), key, url, "variants", fmt,
                            size=st.st_size, modified=int(st.st_mtime), index_urls=indices, claims=claims)
        scanned_files.append(file_obj)
        try:
            lines = read_vcf_header_lines(path)
        except (OSError, EOFError, gzip.BadGzipFile):
            lines = ()
        if lines:
            headers[file_obj.id] = lines
        if compute_digests:
            digests[file_obj.id] = _sha256_file(path)

    resolved_assignments = (
        load_reviewed_assignments(assignments) if isinstance(assignments, (str, Path))
        else ({} if assignments is None else assignments)
    )
    resolved_snap = snapshot_id or stable_id([
        {"key": f.key, "size": f.size, "sha256": digests.get(f.id)} for f in scanned_files
    ])
    return build_variant_source_inventory(
        Files(scanned_files), snapshot_id=resolved_snap, snapshot_name=snapshot_name,
        headers=headers, content_digests=digests, assignments=resolved_assignments,
        inventory_scope=resolved_assignments.get("inventory_scope", "scanned_vcf_headers"),
    )


def _add_relationship(entry, rel):
    key = (rel.relationship_type, rel.related_file_id, rel.group_id)
    if key not in {(r.relationship_type, r.related_file_id, r.group_id) for r in entry["relationships"]}:
        entry["relationships"].append(rel)


def _link_pair(a, b, rel_type, basis, note_ab, note_ba):
    _add_relationship(a, ProcessingRelationship(rel_type, b["file"].id, b["file"].key, basis=basis, notes=note_ab))
    _add_relationship(b, ProcessingRelationship(rel_type, a["file"].id, a["file"].key, basis=basis, notes=note_ba))


def _link_pairwise(group, *, relationship_type, basis, group_id=None, evidence=(), notes=""):
    if len(group) < 2:
        return
    for entry in group:
        for other in group:
            if other["file"].id != entry["file"].id:
                _add_relationship(entry, ProcessingRelationship(
                    relationship_type, other["file"].id, other["file"].key, group_id,
                    False, basis, evidence, notes,
                ))


def _derive_relationships(entries, normal_groups, hints_by_id):
    """Attach explicit processing-copy, annotated-copy, gVCF, and normal-group links."""
    by_digest, by_group, by_basename, by_run = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
    for entry in entries:
        if entry["content_sha256"]:
            by_digest[entry["content_sha256"]].append(entry)
        for sample in entry["samples"]:
            if sample.biological_normal_group:
                by_group[sample.biological_normal_group].append(entry)
        p = PurePosixPath(entry["file"].key)
        by_basename[p.name].append(entry)
        if entry["sample_columns"]:
            by_run[(str(p.parent), entry["caller"], entry["sample_columns"])].append(entry)

    # 1. Exact processing copies established by content SHA-256 digest.
    for digest_hex, group in by_digest.items():
        _link_pairwise(
            group, relationship_type="processing_copy", basis="content_digest",
            group_id=f"sha256:{digest_hex[:16]}", evidence=(f"sha256:{digest_hex}",),
            notes="Exact content copy (identical SHA-256); do not count as independent evidence.",
        )

    # 2. Annotated copies established by annotator header hints or same-run stem + caller + columns.
    for entry in entries:
        if not entry["is_annotated"]:
            continue
        fid, linked, ann = entry["file"].id, False, ", ".join(entry["annotators"]) or "annotated"
        for hint in hints_by_id.get(fid, ()):
            for cand in by_basename.get(hint, ()):
                if cand["file"].id != fid and not cand["is_annotated"]:
                    _link_pair(entry, cand, "annotated_copy", "header_provenance",
                               f"Annotated derivative ({ann}) of {cand['file'].key}; not independent evidence.",
                               f"Unannotated source of annotated copy {entry['file'].key} ({ann}).")
                    linked = True
        if not linked and entry["sample_columns"]:
            p = PurePosixPath(entry["file"].key)
            stem = _strip_vcf_extensions(p.name)
            for cand in by_run[(str(p.parent), entry["caller"], entry["sample_columns"])]:
                if (cand["file"].id != fid and not cand["is_annotated"]
                        and cand["reference_confidence_scope"] == entry["reference_confidence_scope"]
                        and _strip_vcf_extensions(PurePosixPath(cand["file"].key).name) == stem):
                    _link_pair(entry, cand, "annotated_copy", "header_provenance",
                               f"Annotated derivative ({ann}) of {cand['file'].key}; not independent evidence.",
                               f"Unannotated source of annotated copy {entry['file'].key} ({ann}).")

    # 3. Companion gVCF and variant-only VCF sharing run directory, caller, and exact sample columns.
    for peers in by_run.values():
        gvcfs = [e for e in peers if e["reference_confidence_scope"] == "gvcf"]
        called = [e for e in peers if e["reference_confidence_scope"] == "variant_only"]
        for g in gvcfs:
            for c in called:
                _link_pair(g, c, "gvcf_to_called_vcf", "header_provenance",
                           "Variant-only VCF companion sharing caller, run folder, and exact sample columns with this gVCF.",
                           "Reference-confidence gVCF companion sharing caller, run folder, and exact sample columns.")

    # 4. Non-independent normal specimen/draw/library reuse groups.
    for group_id, group_entries in by_group.items():
        unique = list({e["file"].id: e for e in group_entries}.values())
        meta = normal_groups.get(group_id, {})
        _link_pairwise(
            unique, relationship_type=meta.get("relationship_type", "reprocessed_normal_library"),
            basis="biological_normal_group", group_id=group_id, evidence=tuple(meta.get("evidence", ())),
            notes=meta.get("interpretation", f"Shares biological normal group {group_id}; not independent normal specimens."),
        )
