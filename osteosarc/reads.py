"""Indexed BAM/CRAM extraction and explicit, separate fixture downsampling."""

from __future__ import annotations

import gzip
import json
import os
import re
import struct
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import asdict, dataclass
from pathlib import Path
from threading import Event, Lock, Timer
from urllib.parse import urlsplit

from .cache import (
    ATTEMPTS,
    Cache,
    _check_inventory_time,
    digest,
    file_identity,
    file_lock,
    http_identity,
    share,
    stable_id,
    write_json,
)
from .errors import CoordinateError, IntegrityError, OfflineError, OsteosarcError, RecordLimitError
from .models import File, Region
from .read_receipts import query_names_asset, read_read_receipt, write_read_receipt
from .records import _read

ASSEMBLY_LENGTHS = {
    "GRCh38": {"1": 248956422, "2": 242193529, "3": 198295559, "X": 156040895},
    "GRCh37": {"1": 249250621, "2": 243199373, "3": 198022430, "X": 155270560},
}


def normalize_assembly(value):
    """Normalize known assembly family names; mitochondrial sequence still matters."""
    return {"hg38": "GRCh38", "GRCh38": "GRCh38", "hg19": "GRCh37",
            "hs37d5": "GRCh37", "GRCh37": "GRCh37", "b37": "GRCh37"}.get(value, value)


def assembly_from_header(header):
    """Require at least two distinguishing contigs and no conflicting lengths."""
    sequences = header.get("SQ", [])
    matches = []
    for assembly, expected in ASSEMBLY_LENGTHS.items():
        relevant = [(row["SN"].removeprefix("chr"), row["LN"]) for row in sequences
                    if row["SN"].removeprefix("chr") in expected]
        if len({name for name, _ in relevant}) >= 2 and all(
                length == expected[name] for name, length in relevant):
            matches.append(assembly)
    return matches[0] if len(matches) == 1 else None


def resolve_regions(regions, header):
    """Check assembly, aliases, bounds and mitochondrial length, then merge union.

    Exact contig matches win. Aliases are limited to chr prefixes and M/MT;
    multiple possible aliases are an error. Returns zero-based Region objects
    in header order so indexed extraction preserves coordinate sorting.
    """
    regions = tuple(regions)
    if not regions:
        raise CoordinateError("At least one region is required; refusing a whole-file query")
    observed = assembly_from_header(header)
    if observed is None:
        raise CoordinateError("Cannot establish GRCh37/GRCh38 from the alignment header")
    sequences = header.get("SQ", [])
    lengths = {row["SN"]: row["LN"] for row in sequences}
    if len(lengths) != len(sequences):
        raise CoordinateError("Duplicate contig names in alignment header")
    order = {name: i for i, name in enumerate(lengths)}
    resolved = []
    for region in regions:
        if region.assembly is not None and normalize_assembly(region.assembly) != observed:
            raise CoordinateError(f"Requested {region.assembly}; header establishes {observed}")
        canonical = region.contig.removeprefix("chr")
        aliases = {"M", "MT", "chrM", "chrMT"} if canonical in ("M", "MT") else {canonical, "chr" + canonical}
        candidates = {region.contig} if region.contig in lengths else aliases & lengths.keys()
        if len(candidates) != 1:
            raise CoordinateError(f"Missing or ambiguous contig {region.contig}: {sorted(candidates)}")
        contig = next(iter(candidates))
        if region.end > lengths[contig]:
            raise CoordinateError(f"Region extends beyond {contig}")
        expected_length = region.reference_length
        if canonical in ("M", "MT"):
            if observed == "GRCh37" and expected_length is None:
                raise CoordinateError("GRCh37 mitochondrial regions require an explicit reference_length")
            expected_length = expected_length or 16569
        if expected_length is not None and expected_length != lengths[contig]:
            raise CoordinateError(f"Reference length mismatch for {contig}")
        resolved.append(Region(contig, region.start, region.end, observed, expected_length))
    merged = []
    for region in sorted(resolved, key=lambda r: (order[r.contig], r.start, r.end)):
        if merged and merged[-1].contig == region.contig and region.start <= merged[-1].end:
            previous = merged[-1]
            merged[-1] = Region(region.contig, previous.start, max(previous.end, region.end),
                                observed, previous.reference_length or region.reference_length)
        else:
            merged.append(region)
    return tuple(merged)


@dataclass(frozen=True)
class ReadFilter:
    """Explicit acquisition filters; defaults preserve all overlapping records."""

    min_mapq: int = 0
    exclude_flags: int = 0
    require_flags: int = 0
    barcodes: tuple[str, ...] = ()
    barcode_tag: str = "CB"
    query_names: tuple[str, ...] = ()

    def __post_init__(self):
        # One barcode may be given as a string; never split it into characters.
        barcodes = (self.barcodes,) if isinstance(self.barcodes, str) else tuple(self.barcodes)
        object.__setattr__(self, "barcodes", barcodes)
        names = (self.query_names,) if isinstance(self.query_names, str) else tuple(self.query_names)
        if any(not isinstance(name, str) or not re.fullmatch(r"[!-?A-~]{1,254}", name) for name in names):
            raise ValueError("Invalid SAM query name")
        object.__setattr__(self, "query_names", tuple(sorted(set(names))))
        if not 0 <= self.min_mapq <= 255 or self.exclude_flags < 0 or self.require_flags < 0:
            raise ValueError("Invalid MAPQ or SAM flags")
        if len(self.barcode_tag) != 2 or not self.barcode_tag.isalnum():
            raise ValueError("barcode_tag must be a two-character SAM tag")
        if any(not value or "\n" in value or "\r" in value for value in self.barcodes):
            raise ValueError("Invalid barcode")


@dataclass(frozen=True)
class ReadSubset:
    path: Path
    index_path: Path
    receipt: dict

    @property
    def receipt_path(self):
        """On-disk provenance; use read_receipt_files to pin its shared assets."""
        return self.path.parent / "receipt.json"

    def open(self):
        """Return a pysam AlignmentFile context manager for this indexed subset."""
        import pysam
        return pysam.AlignmentFile(str(self.path), index_filename=str(self.index_path))


@dataclass(frozen=True)
class ReadCount:
    """Regional record count and its acquisition receipt; no read BAM is stored."""

    records: int
    receipt: dict


@dataclass(frozen=True)
class AlignmentInfo:
    """Original header and acquisition evidence; assembly can be unresolved."""

    path: Path
    header: dict
    receipt: dict

    @property
    def assembly(self):
        return assembly_from_header(self.header)


# The embedded command dispatcher shares file descriptors and option state.
_dispatch_lock = Lock()


def _view_worker(command):
    """Run the same bundled view in a killable process for streams and HTTP."""
    return [sys.executable, "-m", "osteosarc.view_worker", *command[2:]]


def _run(command, timeout):
    """Run local operations in-process. Never look up samtools on PATH."""
    import pysam
    if command[1] == "view" and any(arg.lower().startswith(("http://", "https://")) for arg in command[2:]):
        return subprocess.run(_view_worker(command), check=True, capture_output=True, timeout=timeout)

    start = time.monotonic()
    if timeout <= 0 or not _dispatch_lock.acquire(timeout=timeout):
        raise subprocess.TimeoutExpired(command, timeout)
    try:
        dispatch = {"view": pysam.samtools.view, "quickcheck": pysam.samtools.quickcheck,
                    "index": pysam.samtools.index}[command[1]]
        # With -o, pysam's default stdout capture would override the destination.
        output = dispatch(*command[2:], catch_stdout="-o" not in command) or b""
    except pysam.SamtoolsError as error:
        raise subprocess.CalledProcessError(1, command, stderr=str(error).encode()) from error
    finally:
        _dispatch_lock.release()
    if time.monotonic() - start > timeout:
        raise subprocess.TimeoutExpired(command, timeout)
    return subprocess.CompletedProcess(command, 0, output.encode() if isinstance(output, str) else output)


def _recorded(path, cache):
    """A local file as receipts and cache keys record it: its path within the cache
    (objects/sha256/<checksum>..., osteosarc/...), or else its file name. Its checksum
    is recorded beside it, so neither depends on where the cache or the file lives."""
    path = Path(path).resolve()
    try:
        return path.relative_to(cache.root).as_posix()
    except ValueError:
        return path.name


def _recorded_command(command, work, cache):
    """A command as receipts record it: files in the work folder by their names there,
    other local files as _recorded gives them (also after a samtools TAG: prefix)."""
    def record(arg):
        tag, rest = (arg[:3], arg[3:]) if re.fullmatch(r"[A-Za-z][A-Za-z0-9]:/.+", arg) else ("", arg)
        if rest.startswith(str(work) + os.sep):
            rest = Path(rest).relative_to(work).as_posix()
        elif rest.startswith("/"):
            rest = _recorded(rest, cache)
        return tag + rest
    return [record(arg) for arg in command]


def merge_spans(spans):
    """Overlapping or touching (contig, start, end) spans merged, sorted: the same bases, fewer spans."""
    merged = []
    for contig, start, end in sorted(spans):
        if merged and merged[-1][0] == contig and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([contig, start, end])
    return merged


def overlap_test(spans):
    """A test of whether contig, start, end overlaps any of these (contig, start, end) spans."""
    from bisect import bisect_left
    by_contig = {}
    for contig, start, end in merge_spans(spans):
        starts, ends = by_contig.setdefault(contig, ([], []))
        starts.append(start)
        ends.append(end)

    def overlaps(contig, start, end):
        starts, ends = by_contig.get(contig, ((), ()))
        last = bisect_left(starts, end) - 1  # the last span starting before end
        return last >= 0 and ends[last] > start
    return overlaps


def _add_mates(regional, mates, inside, output):
    """Write the regional records and, in coordinate order among them, the mates'
    records that don't overlap the regions inside tests for (the others are regional
    already); returns how many of those. Records are copied byte for byte (samtools
    merge would move their RG tags); records starting at one position may come in
    another order than the source's. With none to add, regional is output as it is."""
    import heapq

    import pysam
    with pysam.AlignmentFile(str(mates)) as second:  # where samtools takes a record to end: bam_endpos
        outside = [r for r in second
                   if not inside(r.reference_name, r.reference_start, r.reference_end or r.reference_start + 1)]
    if not outside:
        os.replace(regional, output)
        return 0
    with pysam.AlignmentFile(str(regional)) as first, pysam.AlignmentFile(str(output), "wb", template=first) as out:
        for read in heapq.merge(first, outside, key=lambda r: (r.reference_id, r.reference_start)):
            out.write(read)
    regional.unlink()
    return len(outside)


def _run_bounded(command, output, max_records, timeout):
    """Stop on overflow; with output=None count records without storing a BAM."""
    import pysam
    command = list(command)
    command[command.index("-o") + 1] = "-"
    expired = Event()
    with tempfile.TemporaryFile() as stderr:
        producer = _view_worker(command) if command[:2] == ["samtools", "view"] else command
        process = subprocess.Popen(producer, stdout=subprocess.PIPE, stderr=stderr)

        def expire():
            expired.set()
            process.kill()

        timer = Timer(timeout, expire)
        timer.daemon = True
        timer.start()
        try:
            # AlignmentFile can raise an unraisable seek error when a timeout
            # interrupts its constructor on a pipe. Read BAM framing forwards
            # only and copy stored blocks, preserving all original record bytes.
            with gzip.GzipFile(fileobj=process.stdout, mode="rb") as bam, \
                    (pysam.BGZFile(str(output), "wb", None) if output is not None else nullcontext()) as out:
                def write(value):
                    if out is not None:
                        out.write(value)

                def copy_integer():
                    value = _read(bam, 4)
                    write(value)
                    number, = struct.unpack("<i", value)
                    if number < 0:
                        raise IntegrityError("Negative BAM header length")
                    return number

                magic = _read(bam, 4)
                if magic != b"BAM\x01":
                    raise IntegrityError("Expected BAM output from samtools")
                write(magic)
                write(_read(bam, copy_integer()))
                for _ in range(copy_integer()):
                    write(_read(bam, copy_integer()))
                    copy_integer()
                count = 0
                while size := bam.read(4):
                    if len(size) != 4:
                        raise IntegrityError("Truncated BAM block size")
                    length, = struct.unpack("<i", size)
                    if length < 32:
                        raise IntegrityError("Invalid BAM core length")
                    block = _read(bam, length)
                    count += 1
                    if max_records is not None and count > max_records:
                        raise RecordLimitError("Acquisition exceeds record limit")
                    write(size)
                    write(block)
            returncode = process.wait()
            if returncode:
                stderr.seek(0)
                raise subprocess.CalledProcessError(returncode, command, stderr=stderr.read())
        except Exception as error:
            if not isinstance(error, (RecordLimitError, subprocess.CalledProcessError)):
                # Reap early command failures before choosing the error to report.
                # The timer still bounds a process blocked after malformed output.
                process.wait()
            if expired.is_set():
                stderr.seek(0)
                raise subprocess.TimeoutExpired(command, timeout, stderr=stderr.read()) from error
            if process.poll() not in (None, 0) and not isinstance(error, (RecordLimitError, subprocess.CalledProcessError)):
                stderr.seek(0)
                raise subprocess.CalledProcessError(process.returncode, command, stderr=stderr.read()) from error
            if isinstance(error, (EOFError, gzip.BadGzipFile)):
                raise IntegrityError("Truncated or invalid compressed BAM output") from error
            raise
        finally:
            timer.cancel()
            if process.poll() is None:
                process.kill()
            process.wait()
            if process.stdout is not None:
                process.stdout.close()
        if expired.is_set():
            stderr.seek(0)
            raise subprocess.TimeoutExpired(command, timeout, stderr=stderr.read())
    return (command, count) if output is None else command


def _samtools_version():
    import pysam
    return "samtools " + pysam.__samtools_version__


def _remote_identity(url, timeout, attempts=ATTEMPTS):
    return http_identity(url, timeout, attempts=attempts)


def require_samtools():
    """Check the embedded version before fetching a remote header or index."""
    import pysam
    version = re.match(r"(\d+)\.(\d+)", pysam.__samtools_version__)
    if not version or tuple(map(int, version.groups())) < (1, 21):
        raise OsteosarcError("Read extraction requires pysam with embedded SAMtools 1.21 or newer")


def _verified_receipt(directory, request):
    path = directory / "receipt.json"
    if not path.exists():
        return None
    receipt = read_read_receipt(path, directory.parent.parent)
    if receipt["request"] != request:
        raise IntegrityError("Request differs from its cached receipt")
    remote = receipt.get("remote_identity")
    if remote is not None:
        _check_inventory_time(request.get("source_modified"), remote.get("last-modified"),
                              source=request["source"])
    for filename, expected in receipt["files"].items():
        if (Path(filename).name != filename or not (directory / filename).is_file()
                or digest(directory / filename) != expected):
            raise IntegrityError(f"Cached derivative was modified: {filename}")
    return receipt


def _cached_subset(directory, request):
    receipt = _verified_receipt(directory, request)
    if receipt is None:
        return None
    return ReadSubset(directory / "reads.bam", directory / "reads.bam.bai", receipt)


def _cached_count(directory, request):
    receipt = _verified_receipt(directory, request)
    if receipt is None:
        return None
    if "count.json" not in receipt["files"]:
        raise IntegrityError("Cached regional count is missing from its receipt")
    try:
        count = json.loads((directory / "count.json").read_text())["records"]
    except (ValueError, KeyError, TypeError) as error:
        raise IntegrityError("Invalid cached regional count") from error
    if (type(count) is not int or count < 0
            or type(receipt.get("records")) is not int or count != receipt["records"]
            or (request.get("max_records") is not None and count > request["max_records"])):
        raise IntegrityError("Cached regional count differs from its receipt or limit")
    return ReadCount(count, receipt)


def _count_cached_subset(subset, request):
    """Verify legacy count metadata against the checksummed BAM's records."""
    import pysam
    receipt = subset.receipt
    if not {"reads.bam", "reads.bam.bai"} <= receipt["files"].keys():
        raise IntegrityError("Cached regional BAM or index is missing from its receipt")
    count = receipt.get("records")
    if (type(count) is not int or count < 0
            or (request.get("max_records") is not None and count > request["max_records"])):
        raise IntegrityError("Cached regional BAM count differs from its receipt or limit")
    with pysam.AlignmentFile(str(subset.path), "rb") as bam:
        actual = sum(1 for _ in bam)
    if actual != count:
        raise IntegrityError("Cached regional BAM count differs from its receipt or limit")
    return ReadCount(actual, receipt)


def _alignment_source(source):
    file = source if isinstance(source, File) else None
    location = file.url if file else str(Path(source).resolve()) if not urlsplit(str(source)).scheme else str(source)
    remote = urlsplit(location).scheme in ("https", "http")
    if urlsplit(location).scheme and not remote:
        raise ValueError("Source must be a local path or HTTP(S) URL")
    if file is not None and file.format not in ("bam", "cram"):
        raise ValueError("Alignment access requires a BAM or CRAM file")
    return file, location, remote


def inspect_alignment(source, *, cache=None, snapshot_id=None, timeout=600):
    """Inspect and cache a BAM/CRAM header without requiring an index.

    Accepts the same sources as extract_reads. Remote headers are pinned on
    first inspection for a snapshot, checked against inventory size and time, and reused
    offline. This establishes assembly from contig lengths, not viewer labels.
    Extraction rejects a remote object that changed since header inspection.
    """
    import pysam
    cache = cache if isinstance(cache, Cache) else Cache(cache)
    file, location, remote = _alignment_source(source)
    request = dict(schema_version=1, operation="inspect_alignment",
                   source=location if remote else _recorded(location, cache),
                   source_sha256=None if remote else cache.file_digest(location),
                   source_size=file.size if file else None,
                   source_modified=file.modified if file else None, snapshot_id=snapshot_id)
    directory = cache.workspace / "headers" / stable_id(request)
    with file_lock(cache.workspace / "locks" / (directory.name + ".lock")):
        receipt = _verified_receipt(directory, request)
        if receipt is None:
            if remote and cache.offline:
                raise OfflineError("Alignment header is not cached")
            require_samtools()
            before = _remote_identity(location, min(timeout, 60)) if remote else None
            if before and file and file.size is not None and before["content-length"] is not None:
                if int(before["content-length"]) != file.size:
                    raise IntegrityError("Remote alignment size differs from the pinned inventory")
            inventory_modification = _check_inventory_time(
                request["source_modified"], before.get("last-modified"), source=location) if before is not None else None
            identity = None if remote else file_identity(location)
            command = ["samtools", "view", "--no-PG", "-H", location]
            header_text = _run(command, timeout).stdout.decode()
            pysam.AlignmentHeader.from_text(header_text)
            after = _remote_identity(location, min(timeout, 60)) if remote else None
            if before != after or (not remote and file_identity(location) != identity):
                raise IntegrityError("Alignment changed during header inspection")
            directory.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=directory.parent, prefix=".header-") as temporary:
                work = Path(temporary)
                (work / "header.sam").write_text(header_text)
                receipt = dict(request=request, files={"header.sam": digest(work / "header.sam")},
                               inventory_modification=inventory_modification,
                               remote_identity=before, command=_recorded_command(command, work, cache),
                               samtools_version=_samtools_version(), pysam_version=pysam.__version__,
                               backend="pysam.samtools")
                write_json(work / "receipt.json", receipt)
                share(work)
                os.replace(work, directory)
        path = directory / "header.sam"
        return AlignmentInfo(path, pysam.AlignmentHeader.from_text(path.read_text()).to_dict(), receipt)


def extract_reads(source, regions, *, cache=None, index=None, filters=None, reference=None,
                  fetch_pairs=False, unplaced_mates=True, snapshot_id=None, timeout=600, recovery=None,
                  max_records=None):
    """Fetch the indexed union of regions, retaining original record multiplicity.

    source can be a File, local BAM/CRAM, or HTTP(S) alignment URL. An index
    must be listed, supplied explicitly, or exist next to a local alignment.
    Remote requests never fall back to whole-file scans. Uses pysam's embedded samtools -M -X;
    pysam validates the resulting BAM and creates its index. CRAM requires a
    local indexed reference FASTA, recorded by SHA256.

    The default retains only overlapping records. fetch_pairs=True additionally
    retrieves paired mates, not every supplementary alignment of each template.
    With unplaced_mates=False it leaves out mates that are unmapped and have no
    position of their own (as STAR writes them). They carry no alignment, and
    finding them means reading every unplaced read in the BAM, so leaving them out
    is quicker when the regions hold reads whose mates have none, as RNA-seq
    regions usually do; otherwise it's about a second slower, for a second read.
    Cached results are immutable snapshot derivatives; they are verified offline
    without rechecking the remote object. New requests check remote identity
    before and after extraction and retain that identity in their receipt.
    max_records stops acquisition on overflow, discards the partial output and
    raises RecordLimitError; asking again, even offline, raises it without reading.
    """
    return _read_regions(source, regions, cache=cache, index=index, filters=filters, reference=reference,
                         fetch_pairs=fetch_pairs, unplaced_mates=unplaced_mates, snapshot_id=snapshot_id,
                         timeout=timeout, recovery=recovery, max_records=max_records)


def count_reads(source, regions, *, cache=None, index=None, filters=None, reference=None,
                snapshot_id=None, timeout=600, max_records=None):
    """Count indexed regional records without retaining a BAM or fetching mates.

    Return a ReadCount with an acquisition receipt. Overlapping regions form a
    union; original duplicate records still count separately. The same reference,
    source-identity, filter, timeout and overflow checks as extract_reads apply.
    Successful counts and over-limit results are reusable offline. A matching
    verified extraction already in the cache can supply the count without I/O
    against the original alignment.
    """
    return _read_regions(source, regions, cache=cache, index=index, filters=filters, reference=reference,
                         snapshot_id=snapshot_id, timeout=timeout, max_records=max_records, count_only=True)


def _read_regions(source, regions, *, cache=None, index=None, filters=None, reference=None,
                  fetch_pairs=False, unplaced_mates=True, snapshot_id=None, timeout=600, recovery=None,
                  max_records=None, count_only=False):
    if max_records is not None and (type(max_records) is not int or max_records < 1):
        raise ValueError("max_records must be a positive integer")
    if recovery is not None:
        if max_records is not None:
            raise ValueError("Use RecoveryPolicy.max_records with recovery")
        if not unplaced_mates:
            raise ValueError("Recovery follows mates itself; unplaced_mates=False applies only to fetch_pairs")
        from .recovery import recover_reads
        return recover_reads(source, regions, policy=recovery, cache=cache, index=index,
                             filters=filters, reference=reference, fetch_pairs=fetch_pairs,
                             snapshot_id=snapshot_id, timeout=timeout)
    import pysam
    cache = cache if isinstance(cache, Cache) else Cache(cache)
    filters = filters or ReadFilter()
    regions = tuple(regions)
    if not regions or not all(isinstance(r, Region) for r in regions):
        raise CoordinateError("Provide a nonempty sequence of Region objects")
    file, location, remote = _alignment_source(source)
    if index is None:
        if file and file.index_urls:
            index = file.index_urls[0]
        elif not remote:
            suffix = Path(location).suffix.lower()
            candidates = [location + ".bai", str(Path(location).with_suffix(".bai")), location + ".csi"] if suffix == ".bam" else [location + ".crai", str(Path(location).with_suffix(".crai"))]
            index = next((p for p in candidates if Path(p).is_file()), None)
    if index is None:
        raise ValueError("No known index; full-alignment fallback is disabled")
    index = str(index)
    remote_index = urlsplit(index).scheme in ("http", "https")
    if not remote_index:
        index = str(Path(index).resolve())
    is_cram = (file.format if file else Path(urlsplit(location).path).suffix.lstrip(".")) == "cram"
    if is_cram and reference is None:
        raise CoordinateError("CRAM extraction requires an explicit local reference FASTA")
    reference = Path(reference).resolve() if reference is not None else None
    if reference is not None and not Path(str(reference) + ".fai").is_file():
        raise CoordinateError("Reference FASTA must already have a .fai index")
    local_identities = [file_identity(p) for p in ([] if remote else [location])
                        + ([] if remote_index else [index])]
    request = dict(schema_version=1, operation="count_reads" if count_only else "extract_reads",
                   source=location if remote else _recorded(location, cache),
                   source_sha256=None if remote else cache.file_digest(location),
                   source_size=file.size if file else None,
                   source_modified=file.modified if file else None,
                   index=index if remote_index or index is None else _recorded(index, cache),
                   index_sha256=None if remote_index else cache.file_digest(index),
                   snapshot_id=snapshot_id,
                   regions=sorted((asdict(r) for r in regions), key=lambda r: json.dumps(r, sort_keys=True)),
                   filters=asdict(filters), fetch_pairs=fetch_pairs,
                   # Only when set: requests for every mate keep the key they always had.
                   **({"unplaced_mates": False} if fetch_pairs and not unplaced_mates else {}),
                   reference_sha256=cache.file_digest(reference) if reference else None,
                   reference_index_sha256=cache.file_digest(str(reference) + ".fai") if reference else None)
    # JSON normalization makes tuples and serialized lists compare identically.
    if max_records is not None:
        request["max_records"] = max_records
    request = json.loads(json.dumps(request))
    cached_result = _cached_count if count_only else _cached_subset
    directory = cache.workspace / "derived" / stable_id(request)
    # Reads past max_records aren't kept, but that they were too many is, so asking
    # again (even offline) gets the same answer without reading them again.
    over_limit = directory.with_name(directory.name + ".over-limit.json")
    with file_lock(cache.workspace / "locks" / (directory.name + ".lock")):
        cached = cached_result(directory, request)
        if cached is not None:
            return cached
        if over_limit.exists() and read_read_receipt(over_limit, cache.workspace).get("request") == request:
            raise RecordLimitError("Acquisition exceeds record limit")
        if count_only:
            # Reuse completed depth probes made by older builders. Do not delete
            # or mutate their BAMs: they may serve other callers too.
            old_request = dict(request, operation="extract_reads")
            old_directory = directory.with_name(stable_id(old_request))
            with file_lock(cache.workspace / "locks" / (old_directory.name + ".lock")):
                old = _cached_subset(old_directory, old_request)
                if old is not None:
                    return _count_cached_subset(old, old_request)
                old_limit = old_directory.with_name(old_directory.name + ".over-limit.json")
                if old_limit.exists() and read_read_receipt(old_limit, cache.workspace).get("request") == old_request:
                    raise RecordLimitError("Acquisition exceeds record limit")
        if remote and cache.offline:
            raise OfflineError("Regional reads are not cached")
        require_samtools()
        directory.parent.mkdir(parents=True, exist_ok=True)
        # Opportunistically collect stale (>24h) interrupted staging dirs (#119).
        from .cache import sweep_staging_leftovers
        sweep_staging_leftovers(directory.parent)
        with tempfile.TemporaryDirectory(dir=directory.parent, prefix=".reads-") as temporary, \
                ThreadPoolExecutor(max_workers=1) as background:
            work = Path(temporary)
            # The remote object is checked before reading it (the request runs while the
            # header is found) and after.
            checking = background.submit(_remote_identity, location, min(timeout, 60)) if remote else None
            info = inspect_alignment(source, cache=cache, snapshot_id=snapshot_id, timeout=timeout)
            header_text = info.path.read_text()
            resolved = resolve_regions(regions, info.header)
            before = checking.result() if checking is not None else None
            if before and file and file.size is not None and before["content-length"] is not None:
                if int(before["content-length"]) != file.size:
                    raise IntegrityError("Remote alignment size differs from the pinned inventory")
            inventory_modification = _check_inventory_time(
                request["source_modified"], before.get("last-modified"), source=location) if before is not None else None
            if remote and before != info.receipt["remote_identity"]:
                raise IntegrityError("Remote alignment changed since header inspection; use a new snapshot")
            index_receipt = None
            if remote_index:
                index_receipt = cache.fetch(index, refresh=not cache.offline)
                local_index = cache.path(index_receipt)
            else:
                local_index = Path(index)
            deadline = time.monotonic() + timeout  # for every samtools run, however many
            bed = work / "regions.bed"
            bed.write_text("".join(f"{r.contig}\t{r.start}\t{r.end}\n" for r in resolved))
            output = work / "reads.bam"
            barcodes = names = None
            if filters.barcodes:
                barcodes = work / "barcodes.txt"
                barcodes.write_text("\n".join(sorted(set(filters.barcodes))) + "\n")
            if filters.query_names:
                names = query_names_asset(filters.query_names, cache.workspace)

            def left():
                return max(1, deadline - time.monotonic())

            def view(regions_bed, destination, *, name_list=None, pairs=False):
                """samtools view over these regions, with every filter; checks its output."""
                direct_count = count_only and max_records is None
                mode = "-c" if direct_count else "-u" if count_only else "-b"
                command = ["samtools", "view", "--no-PG", mode, "-M", "-X", "-L", str(regions_bed),
                           "-q", str(filters.min_mapq), "-F", str(filters.exclude_flags),
                           "-f", str(filters.require_flags)]
                if not direct_count:
                    command += ["-o", str(destination)]
                if reference:
                    command += ["-T", str(reference)]
                if pairs:
                    command += ["--fetch-pairs"]
                if barcodes:
                    command += ["-D", filters.barcode_tag + ":" + str(barcodes)]
                if name_list:
                    command += ["-N", str(name_list)]
                command += [location, str(local_index)]
                if direct_count:
                    return command, int(_run(command, left()).stdout)
                if count_only:
                    return _run_bounded(command, None, max_records, left())
                if max_records is None:
                    _run(command, left())
                else:
                    command = _run_bounded(command, destination, max_records, left())
                _run(["samtools", "quickcheck", "-v", str(destination)], min(left(), 60))
                return command

            def acquire():
                """Read the records. Returns the receipt's commands, and the number of
                records if it's known."""
                if count_only:
                    command, count = view(bed, output, name_list=names)
                    return dict(command=command), count
                if not fetch_pairs or unplaced_mates:
                    return dict(command=view(bed, output, name_list=names, pairs=fetch_pairs)), None
                # samtools --fetch-pairs reads the regions a second time, with the positions of
                # the mates it takes to lie outside them and all unplaced reads, keeping the
                # records of those mates' reads' names. This reads just the placed positions.
                command = view(bed, output, name_list=names)
                inside = overlap_test((r.contig, r.start, r.end) for r in resolved)
                templates, mates, count = set(), set(), 0
                with pysam.AlignmentFile(str(output)) as bam:
                    for count, read in enumerate(bam, 1):
                        if not read.is_paired:
                            continue
                        contig, position = read.next_reference_name, read.next_reference_start
                        if read.next_reference_id < 0 or position < 0:
                            templates.add(read.query_name)  # its mate, if any, has no position
                        elif not inside(contig, position, position):  # samtools: a mate starting
                            templates.add(read.query_name)  # at a region's start is outside it
                            mates.add((contig, position, position + 1))
                if not mates:  # nothing to read elsewhere
                    return dict(command=command), count
                regional = work / "regions.bam"
                os.replace(output, regional)
                (work / "templates.txt").write_text("\n".join(sorted(templates)) + "\n")
                (work / "mates.bed").write_text("".join(f"{c}\t{start}\t{end}\n" for c, start, end in merge_spans(mates)))
                mates_command = view(work / "mates.bed", work / "mates.bam", name_list=work / "templates.txt")
                count += _add_mates(regional, work / "mates.bam", inside, output)
                if max_records is not None and count > max_records:
                    raise RecordLimitError("Acquisition exceeds record limit")
                _run(["samtools", "quickcheck", "-v", str(output)], min(left(), 60))
                (work / "mates.bam").unlink()  # made again by mates_command
                return dict(command=[str(regional) if c == str(output) else c for c in command],
                            mates_command=mates_command), count

            try:
                commands, count = acquire()
            except RecordLimitError:
                try:  # remembered only if the remote object is still the one read
                    unchanged = not remote or _remote_identity(location, min(timeout, 60)) == before
                except OsteosarcError:
                    unchanged = False
                if unchanged:
                    write_read_receipt(over_limit, dict(request=request, max_records=max_records), cache.workspace)
                raise
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
                if remote:  # samtools may have failed because the object changed: say so if it did
                    try:  # once: this only says why the read failed
                        changed = _remote_identity(location, min(timeout, 60), attempts=1) != before
                    except OsteosarcError:
                        changed = False
                    if changed:
                        raise IntegrityError("Remote alignment changed during extraction") from error
                raise
            if count is None:
                with pysam.AlignmentFile(output) as bam:
                    count = sum(1 for _ in bam)
            if count_only:
                write_json(work / "count.json", dict(records=count))
            else:
                _run(["samtools", "index", str(output)], left())
            after = _remote_identity(location, min(timeout, 60)) if remote else None
            if before != after:
                raise IntegrityError("Remote alignment changed during extraction")
            if [file_identity(p) for p in ([] if remote else [location])
                    + ([] if remote_index else [index])] != local_identities:
                raise IntegrityError("Local alignment or index changed during extraction")
            (work / "header.sam").write_text(header_text)
            if count_only:
                scope = "regional_record_count"
            elif not fetch_pairs:
                scope = "regional_records"
            elif unplaced_mates:
                scope = "regional_records_and_paired_mates"
            else:
                scope = "regional_records_and_placed_mates"
            files = {name: digest(work / name) for name in ("count.json", "reads.bam", "reads.bam.bai", "header.sam", "regions.bed",
                                                            "mates.bed", "templates.txt") if (work / name).exists()}
            receipt = dict(request=request, files=files, records=count,
                           inventory_modification=inventory_modification,
                           resolved_regions=[asdict(r) for r in resolved],
                           remote_identity=before,
                           header_receipt=info.receipt,
                           index_receipt=index_receipt.to_dict() if index_receipt else None,
                           backend="pysam.samtools", samtools_version=_samtools_version(),
                           pysam_version=pysam.__version__,
                           # With placed mates only: the regions' records, and the mates'
                           # records outside the regions (by read name), in coordinate order.
                           # This follows samtools 1.21's --fetch-pairs (samtools_version).
                           **{name: _recorded_command(c, work, cache) for name, c in commands.items()},
                           scope=scope)
            write_read_receipt(work / "receipt.json", receipt, cache.workspace)
            # Only a complete directory becomes visible. No receipt means no cache hit.
            share(work)
            os.replace(work, directory)
        return cached_result(directory, request)
