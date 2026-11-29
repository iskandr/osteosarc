"""Reviewed, snapshot-pinned VCF variant-source inventory and normal-evidence relationships.

Joins stable file IDs and exact VCF ``#CHROM`` sample columns to reviewed
specimen/library IDs, biological normal groups, callers, reference-confidence
scope (gVCF vs variant-only), and processing/annotation/duplicate relationships.

Unreviewed sample columns remain explicitly unresolved, and published
``File.claims`` and VCF header assertions are preserved verbatim rather than
deriving assignments from capitalization or filename/column substrings such as
``_Normal_DNA``.
"""

from __future__ import annotations

import copy
import gzip
import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from pathlib import Path, PurePosixPath

from .errors import IntegrityError, SchemaError
from .models import Collection

REFERENCE_CONFIDENCE_SCOPES = ("gvcf", "variant_only", "unknown")
VARIANT_SCOPES = ("somatic", "germline", "sv", "cnv", "joint", "unknown")
RELATIONSHIP_TYPES = (
    "annotated_copy",
    "processing_copy",
    "reprocessed_normal_library",
    "redelivered_normal_draw",
    "gvcf_to_called_vcf",
    "subset_or_filtered_view",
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
        return tuple(dict.fromkeys(
            s.biological_normal_group for s in self.samples if s.biological_normal_group
        ))

    @property
    def unresolved_columns(self):
        return tuple(s.column_name for s in self.samples if s.assignment_status != "resolved")


class VariantSourceInventory(Collection):
    """Snapshot-pinned inventory of VCF/BCF products and reviewed sample assignments."""

    def __init__(
        self,
        items=(),
        *,
        snapshot_id,
        snapshot_name=None,
        reviewed_snapshot_id=None,
        inventory_scope="reviewed_sample_columns_and_normal_groups",
        biological_normal_groups=None,
        source=None,
    ):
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
            matches = [item for item in self if item.file_id == key or item.key == key or item.url == key]
            if len(matches) != 1:
                raise KeyError(key)
            return matches[0]
        return self._items[key]

    def _clone(self, items):
        return VariantSourceInventory(
            items,
            snapshot_id=self.snapshot_id,
            snapshot_name=self.snapshot_name,
            reviewed_snapshot_id=self.reviewed_snapshot_id,
            inventory_scope=self.inventory_scope,
            biological_normal_groups=self.biological_normal_groups,
            source=self.source,
        )

    def where(self, predicate):
        return self._clone(item for item in self if predicate(item))

    def select(
        self,
        *,
        specimen=None,
        library=None,
        biological_normal_group=None,
        sample_column=None,
        caller=None,
        reference_confidence_scope=None,
        variant_scope=None,
        tissue=None,
        role=None,
        assignment_status=None,
        has_normal_column=None,
        is_annotated=None,
    ):
        """Filter variant sources by explicit reviewed metadata; exact string matching."""
        if reference_confidence_scope is not None and reference_confidence_scope not in REFERENCE_CONFIDENCE_SCOPES:
            raise ValueError(
                f"Unknown reference_confidence_scope {reference_confidence_scope!r}; "
                f"choose from: {', '.join(REFERENCE_CONFIDENCE_SCOPES)}"
            )
        if variant_scope is not None and variant_scope not in VARIANT_SCOPES:
            raise ValueError(
                f"Unknown variant_scope {variant_scope!r}; "
                f"choose from: {', '.join(VARIANT_SCOPES)}"
            )

        def match(record):
            if caller is not None and record.caller != caller:
                return False
            if reference_confidence_scope is not None and record.reference_confidence_scope != reference_confidence_scope:
                return False
            if variant_scope is not None and record.variant_scope != variant_scope:
                return False
            if has_normal_column is not None and record.has_normal_column != has_normal_column:
                return False
            if is_annotated is not None and record.is_annotated != is_annotated:
                return False
            sample_filters = (
                specimen is not None
                or library is not None
                or biological_normal_group is not None
                or sample_column is not None
                or tissue is not None
                or role is not None
                or assignment_status is not None
            )
            if sample_filters:
                if not any(
                    (specimen is None or s.specimen_id == specimen)
                    and (library is None or s.library_id == library)
                    and (biological_normal_group is None or s.biological_normal_group == biological_normal_group)
                    and (sample_column is None or s.column_name == sample_column)
                    and (tissue is None or s.tissue == tissue)
                    and (role is None or s.role_in_vcf == role)
                    and (assignment_status is None or s.assignment_status == assignment_status)
                    for s in record.samples
                ):
                    return False
            return True

        return self.where(match)

    def normal_evidence_sources(
        self,
        *,
        specimen=None,
        biological_normal_group=None,
        caller=None,
        reference_confidence_scope=None,
        include_somatic_with_normal=True,
        include_annotated=True,
        include_processing_copies=True,
    ):
        """Return variant sources carrying at least one resolved normal column.

        Includes non-Strelka callers, reference-confidence gVCFs, somatic VCFs
        that also contain normal columns, annotated copies, and exact
        processing copies unless explicitly filtered out. Consumers should use
        ``biological_normal_groups`` and ``relationships`` to avoid treating
        re-deliveries, reprocessings, or copies as independent normal specimens.
        """
        selected = self.select(
            specimen=specimen,
            biological_normal_group=biological_normal_group,
            caller=caller,
            reference_confidence_scope=reference_confidence_scope,
            has_normal_column=True,
        )

        def keep(record):
            if not include_somatic_with_normal and record.variant_scope == "somatic":
                return False
            if not include_annotated and (
                record.is_annotated
                or any(r.relationship_type == "annotated_copy" for r in record.relationships)
            ):
                return False
            if not include_processing_copies and any(
                r.relationship_type == "processing_copy" for r in record.relationships
            ):
                return False
            return True

        return selected.where(keep)

    def coverage(self):
        """Summary counts for auditing completeness, callers, scopes, and normal groups."""
        callers = Counter(r.caller or "unknown" for r in self)
        scopes = Counter(r.reference_confidence_scope for r in self)
        variant_scopes = Counter(r.variant_scope for r in self)
        header_statuses = Counter(r.header_status for r in self)
        resolved_cols = sum(1 for r in self for s in r.samples if s.assignment_status == "resolved")
        unresolved_cols = sum(1 for r in self for s in r.samples if s.assignment_status != "resolved")
        normal_groups = sorted({g for r in self for g in r.biological_normal_groups})
        return {
            "total_variant_files": len(self),
            "header_statuses": dict(sorted(header_statuses.items())),
            "callers": dict(sorted(callers.items())),
            "reference_confidence_scopes": dict(sorted(scopes.items())),
            "variant_scopes": dict(sorted(variant_scopes.items())),
            "resolved_sample_columns": resolved_cols,
            "unresolved_sample_columns": unresolved_cols,
            "normal_evidence_files": sum(1 for r in self if r.has_normal_column),
            "biological_normal_groups": normal_groups,
        }

    def to_dict(self):
        """Snapshot-pinned JSON-serializable inventory for downstream consumers (e.g. Isovar)."""
        return {
            "schema_version": 1,
            "snapshot_id": self.snapshot_id,
            "snapshot_name": self.snapshot_name,
            "reviewed_snapshot_id": self.reviewed_snapshot_id,
            "inventory_scope": self.inventory_scope,
            "coverage": self.coverage(),
            "biological_normal_groups": copy.deepcopy(self.biological_normal_groups),
            "sources": [asdict(item) for item in self],
        }


@lru_cache(maxsize=1)
def _default_assignments_data():
    path = Path(__file__).with_name("data") / "variant-source-assignments.json"
    return json.loads(path.read_text(encoding="utf-8"))


def load_reviewed_assignments(path=None):
    """Load the reviewed exact VCF sample-column assignment registry."""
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


def read_vcf_header_lines(path):
    """Read only header lines (``##...`` and ``#CHROM...``) from a local VCF/VCF.gz."""
    path = Path(path)
    with path.open("rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    lines = []
    with opener(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                lines.append(line)
                continue
            if line.startswith("#CHROM"):
                lines.append(line)
                break
            break
    return tuple(lines)


def _extract_kv(line):
    """Extract ``ID`` and key=value attributes from a ``##SAMPLE=<...>`` header line."""
    inner = line[line.find("<") + 1:line.rfind(">")] if "<" in line and ">" in line else ""
    result = {}
    for match in re.finditer(r'([A-Za-z0-9_.-]+)=("[^"]*"|[^,]*)', inner):
        key, val = match.group(1), match.group(2)
        if len(val) >= 2 and val[0] == '"' and val[-1] == '"':
            val = val[1:-1]
        result[key] = val
    return result


def parse_vcf_header(lines_or_text):
    """Parse VCF header lines without reading variant records or guessing sample identity.

    Preserves exact ``#CHROM`` sample column names, explicit caller/annotator
    metadata, reference-confidence (gVCF vs variant-only) evidence, and header
    ``##tumor_sample`` / ``##normal_sample`` / ``##PEDIGREE`` / ``##SAMPLE``
    assertions verbatim.
    """
    if isinstance(lines_or_text, str):
        raw_lines = lines_or_text.splitlines()
    else:
        raw_lines = list(lines_or_text)

    fileformat = None
    sample_columns = ()
    has_chrom_line = False
    caller = None
    caller_evidence = []
    annotators = []
    annotation_input_hints = []
    gvcf_evidence = []
    has_info_end = False
    has_rgq_or_mindp = False
    has_svtype = False
    has_cnv_marker = False
    header_assertions = {}

    for raw in raw_lines:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if not line.startswith("#"):
            break
        if line.startswith("#CHROM"):
            has_chrom_line = True
            fields = line.split("\t")
            sample_columns = tuple(fields[9:]) if len(fields) > 9 else ()
            break
        if line.startswith("##fileformat="):
            fileformat = line.split("=", 1)[1].strip()
        for name, pattern in _CALLER_PATTERNS:
            if pattern.search(line):
                if caller is None:
                    caller = name
                if line not in caller_evidence:
                    caller_evidence.append(line)
        for name, pattern in _ANNOTATOR_PATTERNS:
            if pattern.search(line) and name not in annotators:
                annotators.append(name)
        if line.startswith("##VEP=") or line.startswith("##SnpEffCmd="):
            for match in re.findall(r"([^\s\"']+\.(?:vcf|gvcf)(?:\.gz|\.bgz)?)", line, re.I):
                hint = PurePosixPath(match).name
                if hint not in annotation_input_hints:
                    annotation_input_hints.append(hint)
        for pattern in _GVCF_PATTERNS:
            if pattern.search(line) and line not in gvcf_evidence:
                gvcf_evidence.append(line)
        if line.startswith("##INFO=<ID=END,"):
            has_info_end = True
        if line.startswith("##FORMAT=<ID=RGQ,") or line.startswith("##FORMAT=<ID=MIN_DP,"):
            has_rgq_or_mindp = True
        if line.startswith("##INFO=<ID=SVTYPE,") or line.startswith("##ALT=<ID=BND"):
            has_svtype = True
        if line.startswith("##ALT=<ID=CNV") or line.startswith("##source=CNVkit"):
            has_cnv_marker = True
        if line.startswith("##tumor_sample="):
            header_assertions["tumor_sample"] = line.split("=", 1)[1].strip()
        elif line.startswith("##normal_sample="):
            header_assertions["normal_sample"] = line.split("=", 1)[1].strip()
        elif line.startswith("##PEDIGREE="):
            header_assertions.setdefault("pedigree", []).append(_extract_kv(line))
        elif line.startswith("##SAMPLE="):
            parsed = _extract_kv(line)
            if "ID" in parsed:
                header_assertions.setdefault("samples", {})[parsed["ID"]] = parsed

    if gvcf_evidence:
        ref_conf = "gvcf"
    elif has_info_end and has_rgq_or_mindp:
        ref_conf = "gvcf"
        gvcf_evidence.append("INFO=END paired with FORMAT=RGQ/MIN_DP")
    elif has_chrom_line:
        ref_conf = "variant_only"
    else:
        ref_conf = "unknown"

    variant_scope = _infer_variant_scope(
        caller=caller,
        sample_columns=sample_columns,
        header_assertions=header_assertions,
        ref_conf=ref_conf,
        has_svtype=has_svtype,
        has_cnv_marker=has_cnv_marker,
    )

    return VcfHeaderSummary(
        fileformat=fileformat,
        sample_columns=sample_columns,
        caller=caller,
        caller_evidence=tuple(caller_evidence),
        reference_confidence_scope=ref_conf,
        reference_confidence_evidence=tuple(gvcf_evidence),
        variant_scope=variant_scope,
        is_annotated=bool(annotators),
        annotators=tuple(annotators),
        header_sample_assertions=header_assertions,
        annotation_input_hints=tuple(annotation_input_hints),
    )


def _infer_variant_scope(*, caller, sample_columns, header_assertions, ref_conf, has_svtype, has_cnv_marker):
    if caller in ("esvee", "manta") or (has_svtype and caller in ("purple", "dragen", "pindel")):
        return "sv"
    if caller == "cnvkit" or (has_cnv_marker and not has_svtype):
        return "cnv"
    if "tumor_sample" in header_assertions or "normal_sample" in header_assertions:
        return "somatic"
    if any("Derived" in p and "Original" in p for p in header_assertions.get("pedigree", ())):
        return "somatic"
    if caller in ("mutect2", "strelka", "sage"):
        return "somatic"
    if ref_conf == "gvcf" or caller in ("haplotypecaller", "deepvariant"):
        return "germline"
    if len(sample_columns) > 2:
        return "joint"
    return "unknown"


def _header_assertions_for_column(column_name, header_assertions):
    """Return raw VCF header assertions mentioning this exact column name."""
    found = {}
    if header_assertions.get("tumor_sample") == column_name:
        found["header_role_assertion"] = "tumor_sample"
    if header_assertions.get("normal_sample") == column_name:
        found["header_role_assertion"] = "normal_sample"
    for ped in header_assertions.get("pedigree", ()):
        if ped.get("Derived") == column_name:
            found["pedigree_role"] = "Derived"
        if ped.get("Original") == column_name:
            found["pedigree_role"] = "Original"
    if column_name in header_assertions.get("samples", {}):
        found["header_sample_meta"] = dict(header_assertions["samples"][column_name])
    return found


def _assign_sample_columns(sample_columns, *, reviewed_columns, header_assertions, file_claims):
    """Join exact VCF sample column names to reviewed assignments.

    Lookup is strictly exact-string and case-sensitive. Unlisted columns stay
    explicitly ``unresolved`` rather than guessing from capitalization or
    substrings like ``_Normal_DNA``.
    """
    assignments = []
    for idx, col in enumerate(sample_columns):
        assertions = _header_assertions_for_column(col, header_assertions)
        if file_claims:
            assertions["file_claims"] = list(file_claims)
        reviewed = reviewed_columns.get(col)
        if reviewed is not None:
            assignments.append(VcfSampleAssignment(
                column_index=idx,
                column_name=col,
                assignment_status="resolved",
                specimen_id=reviewed.get("specimen_id"),
                library_id=reviewed.get("library_id"),
                biological_normal_group=reviewed.get("biological_normal_group"),
                tissue=reviewed.get("tissue"),
                role_in_vcf=reviewed.get("role_in_vcf", "unknown"),
                provider=reviewed.get("provider"),
                assay=reviewed.get("assay"),
                basis="reviewed",
                source_assertions=assertions,
                notes=reviewed.get("notes", ""),
            ))
        else:
            # Preserve exact header role assertions in source_assertions,
            # while keeping assignment_status explicitly unresolved.
            assignments.append(VcfSampleAssignment(
                column_index=idx,
                column_name=col,
                assignment_status="unresolved",
                specimen_id=None,
                library_id=None,
                biological_normal_group=None,
                tissue=None,
                role_in_vcf="unknown",
                provider=None,
                assay=None,
                basis="unresolved",
                source_assertions=assertions,
                notes="No reviewed sample-column assignment; source assertions preserved.",
            ))
    return tuple(assignments)


def _strip_vcf_extensions(name):
    base = re.sub(r"\.(?:vcf|bcf)(?:\.(?:gz|bgz))?$", "", name, flags=re.I)
    base = re.sub(r"\.(?:vep|snpeff|annotated|ann|pave|filtered|pass)$", "", base, flags=re.I)
    return base


def _reviewed_file_lookup(reviewed_inventory, snapshot_id):
    if reviewed_inventory is None:
        return {}, None, None, {}
    inv_snap = reviewed_inventory.get("snapshot_id")
    if inv_snap and snapshot_id and inv_snap != snapshot_id:
        raise IntegrityError(
            f"Reviewed variant-source inventory is pinned to snapshot {inv_snap}, "
            f"not {snapshot_id}"
        )
    by_id = {}
    if "sources" in reviewed_inventory:
        for entry in reviewed_inventory["sources"]:
            by_id[entry["file_id"]] = entry
    for fid, entry in reviewed_inventory.get("reviewed_files", {}).items():
        by_id[fid] = dict(entry, file_id=fid)
    return (
        by_id,
        inv_snap,
        reviewed_inventory.get("inventory_scope"),
        reviewed_inventory.get("biological_normal_groups", {}),
    )


def build_variant_source_inventory(
    files,
    *,
    snapshot_id,
    snapshot_name=None,
    headers=None,
    content_digests=None,
    reviewed_inventory=None,
    assignments=None,
    local_paths=None,
):
    """Build a snapshot-pinned :class:`VariantSourceInventory` from variant files.

    Parameters
    ----------
    files:
        Sequence of :class:`~osteosarc.models.File` objects (typically
        ``dataset.files.select(kind="variants")``).
    snapshot_id:
        Pinned snapshot identifier.
    headers:
        Optional mapping ``{file_id_or_key: header_text_or_lines}`` for offline
        or pre-inspected VCF headers.
    content_digests:
        Optional mapping ``{file_id_or_key: sha256_hex}`` used to record exact
        processing copies without inferring from filenames.
    reviewed_inventory:
        Optional snapshot-pinned reviewed file-level inventory dict (must match
        ``snapshot_id``).
    assignments:
        Optional reviewed sample-column assignments dict; defaults to the
        packaged ``osteosarc/data/variant-source-assignments.json``.
    local_paths:
        Optional mapping ``{file_id_or_key: Path}`` of locally cached VCFs
        whose headers may be read offline without scanning variant bodies.
    """
    base_assignments = load_reviewed_assignments() if assignments is None else copy.deepcopy(assignments)
    reviewed_columns = dict(base_assignments.get("sample_columns", {}))
    normal_groups = dict(base_assignments.get("biological_normal_groups", {}))
    inventory_scope = base_assignments.get("inventory_scope", "reviewed_sample_columns_and_normal_groups")
    reviewed_snapshot_id = base_assignments.get("reference_snapshot_id")

    reviewed_files, inv_snap, inv_scope, inv_groups = _reviewed_file_lookup(reviewed_inventory, snapshot_id)
    if inv_snap is not None:
        reviewed_snapshot_id = inv_snap
    if inv_scope is not None:
        inventory_scope = inv_scope
    normal_groups.update(inv_groups)
    if reviewed_inventory and "sample_columns" in reviewed_inventory:
        reviewed_columns.update(reviewed_inventory["sample_columns"])

    headers = headers or {}
    content_digests = content_digests or {}
    local_paths = local_paths or {}

    preliminary = []
    header_hints_by_id = {}

    for file in files:
        if file.kind != "variants":
            continue
        claims = tuple(asdict(c) for c in file.claims)
        reviewed = reviewed_files.get(file.id)
        if reviewed is not None and reviewed.get("key") and reviewed["key"] != file.key:
            raise IntegrityError(
                f"Reviewed inventory key mismatch for file ID {file.id}: "
                f"{reviewed['key']!r} != {file.key!r}"
            )
        raw_header = headers.get(file.id)
        if raw_header is None:
            raw_header = headers.get(file.key)
        if raw_header is None:
            local = local_paths.get(file.id) or local_paths.get(file.key)
            if local is not None and file.format == "vcf":
                raw_header = read_vcf_header_lines(local)

        digest_hex = (
            content_digests.get(file.id)
            or content_digests.get(file.key)
            or (reviewed or {}).get("content_sha256")
        )

        if reviewed is not None:
            sample_columns = tuple(reviewed.get("sample_columns", ()))
            if raw_header is not None:
                parsed = parse_vcf_header(raw_header)
                if sample_columns and parsed.sample_columns and parsed.sample_columns != sample_columns:
                    raise IntegrityError(
                        f"VCF header sample columns for {file.key} differ from reviewed inventory: "
                        f"{parsed.sample_columns!r} != {sample_columns!r}"
                    )
                sample_columns = sample_columns or parsed.sample_columns
                header_assertions = dict(parsed.header_sample_assertions)
                header_hints_by_id[file.id] = parsed.annotation_input_hints
            else:
                parsed = None
                header_assertions = dict(reviewed.get("header_assertions", {}))
                header_hints_by_id[file.id] = ()

            if "samples" in reviewed and reviewed["samples"]:
                samples = tuple(
                    VcfSampleAssignment(**{
                        **s,
                        "source_assertions": dict(s.get("source_assertions", {})),
                    })
                    for s in reviewed["samples"]
                )
            else:
                samples = _assign_sample_columns(
                    sample_columns,
                    reviewed_columns=reviewed_columns,
                    header_assertions=header_assertions,
                    file_claims=claims,
                )
            explicit_rels = tuple(
                ProcessingRelationship(
                    relationship_type=r["relationship_type"],
                    related_file_id=r.get("related_file_id"),
                    related_key=r.get("related_key"),
                    group_id=r.get("group_id"),
                    independent_evidence=r.get("independent_evidence", False),
                    basis=r.get("basis", "reviewed"),
                    evidence=tuple(r.get("evidence", ())),
                    notes=r.get("notes", ""),
                )
                for r in reviewed.get("relationships", ())
            )
            preliminary.append(dict(
                file=file,
                header_status="reviewed",
                caller=reviewed.get("caller") or (parsed.caller if parsed else None),
                variant_scope=reviewed.get("variant_scope") or (parsed.variant_scope if parsed else "unknown"),
                reference_confidence_scope=reviewed.get("reference_confidence_scope")
                or (parsed.reference_confidence_scope if parsed else "unknown"),
                is_annotated=bool(reviewed.get("is_annotated", parsed.is_annotated if parsed else False)),
                annotators=tuple(reviewed.get("annotators", parsed.annotators if parsed else ())),
                sample_columns=sample_columns,
                samples=samples,
                relationships=list(explicit_rels),
                source_claims=claims,
                header_assertions=header_assertions,
                content_sha256=digest_hex,
                notes=reviewed.get("notes", ""),
            ))
        elif raw_header is not None:
            parsed = parse_vcf_header(raw_header)
            header_hints_by_id[file.id] = parsed.annotation_input_hints
            samples = _assign_sample_columns(
                parsed.sample_columns,
                reviewed_columns=reviewed_columns,
                header_assertions=parsed.header_sample_assertions,
                file_claims=claims,
            )
            preliminary.append(dict(
                file=file,
                header_status="inspected",
                caller=parsed.caller,
                variant_scope=parsed.variant_scope,
                reference_confidence_scope=parsed.reference_confidence_scope,
                is_annotated=parsed.is_annotated,
                annotators=parsed.annotators,
                sample_columns=parsed.sample_columns,
                samples=samples,
                relationships=[],
                source_claims=claims,
                header_assertions=parsed.header_sample_assertions,
                content_sha256=digest_hex,
                notes="",
            ))
        else:
            header_hints_by_id[file.id] = ()
            preliminary.append(dict(
                file=file,
                header_status="uninspected",
                caller=None,
                variant_scope="unknown",
                reference_confidence_scope="unknown",
                is_annotated=False,
                annotators=(),
                sample_columns=(),
                samples=(),
                relationships=[],
                source_claims=claims,
                header_assertions={},
                content_sha256=digest_hex,
                notes="VCF header not inspected offline; sample columns remain uninspected.",
            ))

    _derive_relationships(preliminary, normal_groups, header_hints_by_id)

    records = [
        VariantSourceRecord(
            file_id=entry["file"].id,
            key=entry["file"].key,
            url=entry["file"].url,
            format=entry["file"].format,
            size=entry["file"].size,
            modified=entry["file"].modified,
            index_urls=entry["file"].index_urls,
            header_status=entry["header_status"],
            caller=entry["caller"],
            variant_scope=entry["variant_scope"],
            reference_confidence_scope=entry["reference_confidence_scope"],
            is_annotated=entry["is_annotated"],
            annotators=entry["annotators"],
            sample_columns=entry["sample_columns"],
            samples=entry["samples"],
            relationships=tuple(entry["relationships"]),
            source_claims=entry["source_claims"],
            header_assertions=entry["header_assertions"],
            content_sha256=entry["content_sha256"],
            notes=entry["notes"],
        )
        for entry in preliminary
    ]

    return VariantSourceInventory(
        records,
        snapshot_id=snapshot_id,
        snapshot_name=snapshot_name,
        reviewed_snapshot_id=reviewed_snapshot_id,
        inventory_scope=inventory_scope,
        biological_normal_groups=normal_groups,
        source={"snapshot_id": snapshot_id, "reviewed_snapshot_id": reviewed_snapshot_id},
    )


def _add_relationship(entry, rel):
    key = (rel.relationship_type, rel.related_file_id, rel.group_id)
    existing = {(r.relationship_type, r.related_file_id, r.group_id) for r in entry["relationships"]}
    if key not in existing:
        entry["relationships"].append(rel)


def _derive_relationships(entries, normal_groups, header_hints_by_id):
    """Attach explicit processing-copy, annotated-copy, gVCF, and normal-group links."""
    by_digest = defaultdict(list)
    by_group = defaultdict(list)
    by_basename = defaultdict(list)
    for entry in entries:
        if entry["content_sha256"]:
            by_digest[entry["content_sha256"]].append(entry)
        for sample in entry["samples"]:
            if sample.biological_normal_group:
                by_group[sample.biological_normal_group].append(entry)
        by_basename[PurePosixPath(entry["file"].key).name].append(entry)

    # 1. Exact processing copies established by content SHA-256 digest.
    for digest_hex, group in by_digest.items():
        if len(group) < 2:
            continue
        for entry in group:
            for other in group:
                if other["file"].id == entry["file"].id:
                    continue
                _add_relationship(entry, ProcessingRelationship(
                    relationship_type="processing_copy",
                    related_file_id=other["file"].id,
                    related_key=other["file"].key,
                    group_id=f"sha256:{digest_hex[:16]}",
                    independent_evidence=False,
                    basis="content_digest",
                    evidence=(f"sha256:{digest_hex}",),
                    notes="Exact content copy (identical SHA-256); do not count as independent evidence.",
                ))

    # 2. Annotated copies established by annotator header hints or same-run stem + caller + columns.
    for entry in entries:
        if not entry["is_annotated"]:
            continue
        fid = entry["file"].id
        linked = False
        for hint_name in header_hints_by_id.get(fid, ()):
            for candidate in by_basename.get(hint_name, ()):
                if candidate["file"].id != fid and not candidate["is_annotated"]:
                    _link_annotated_pair(entry, candidate, basis="header_provenance")
                    linked = True
        if not linked and entry["sample_columns"]:
            parent_dir = str(PurePosixPath(entry["file"].key).parent)
            stem = _strip_vcf_extensions(PurePosixPath(entry["file"].key).name)
            for candidate in entries:
                if (
                    candidate["file"].id == fid
                    or candidate["is_annotated"]
                    or candidate["sample_columns"] != entry["sample_columns"]
                    or candidate["caller"] != entry["caller"]
                    or candidate["reference_confidence_scope"] != entry["reference_confidence_scope"]
                ):
                    continue
                cand_dir = str(PurePosixPath(candidate["file"].key).parent)
                cand_stem = _strip_vcf_extensions(PurePosixPath(candidate["file"].key).name)
                if cand_dir == parent_dir and cand_stem == stem:
                    _link_annotated_pair(entry, candidate, basis="header_provenance")

    # 3. Companion gVCF and variant-only VCF from same directory, caller, and exact sample columns.
    for entry in entries:
        if entry["reference_confidence_scope"] != "gvcf" or not entry["sample_columns"]:
            continue
        parent_dir = str(PurePosixPath(entry["file"].key).parent)
        for other in entries:
            if (
                other["file"].id == entry["file"].id
                or other["reference_confidence_scope"] != "variant_only"
                or other["sample_columns"] != entry["sample_columns"]
                or other["caller"] != entry["caller"]
                or str(PurePosixPath(other["file"].key).parent) != parent_dir
            ):
                continue
            _add_relationship(entry, ProcessingRelationship(
                relationship_type="gvcf_to_called_vcf",
                related_file_id=other["file"].id,
                related_key=other["file"].key,
                independent_evidence=False,
                basis="header_provenance",
                notes="Variant-only VCF companion sharing caller, run folder, and exact sample columns with this gVCF.",
            ))
            _add_relationship(other, ProcessingRelationship(
                relationship_type="gvcf_to_called_vcf",
                related_file_id=entry["file"].id,
                related_key=entry["file"].key,
                independent_evidence=False,
                basis="header_provenance",
                notes="Reference-confidence gVCF companion sharing caller, run folder, and exact sample columns.",
            ))

    # 4. Non-independent normal specimen/draw/library reuse groups.
    for group_id, group_entries in by_group.items():
        unique = list({e["file"].id: e for e in group_entries}.values())
        if len(unique) < 2:
            continue
        meta = normal_groups.get(group_id, {})
        rel_type = meta.get("relationship_type", "reprocessed_normal_library")
        note = meta.get(
            "interpretation",
            f"Shares biological normal group {group_id}; not independent normal specimens.",
        )
        evidence = tuple(meta.get("evidence", ()))
        for entry in unique:
            for other in unique:
                if other["file"].id == entry["file"].id:
                    continue
                _add_relationship(entry, ProcessingRelationship(
                    relationship_type=rel_type,
                    related_file_id=other["file"].id,
                    related_key=other["file"].key,
                    group_id=group_id,
                    independent_evidence=False,
                    basis="biological_normal_group",
                    evidence=evidence,
                    notes=note,
                ))


def _link_annotated_pair(annotated, source, *, basis):
    ann_names = ", ".join(annotated["annotators"]) or "annotated"
    _add_relationship(annotated, ProcessingRelationship(
        relationship_type="annotated_copy",
        related_file_id=source["file"].id,
        related_key=source["file"].key,
        independent_evidence=False,
        basis=basis,
        notes=f"Annotated derivative ({ann_names}) of {source['file'].key}; not independent evidence.",
    ))
    _add_relationship(source, ProcessingRelationship(
        relationship_type="annotated_copy",
        related_file_id=annotated["file"].id,
        related_key=annotated["file"].key,
        independent_evidence=False,
        basis=basis,
        notes=f"Unannotated source of annotated copy {annotated['file'].key} ({ann_names}).",
    ))
