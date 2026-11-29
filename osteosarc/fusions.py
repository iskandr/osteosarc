"""Long-read RNA fusion provenance reconciliation and comparison-availability semantics.

Reconciles CTAT-LR-FUSION sample labels (``T1_ont``, ``T2_ont``, ``T3_ont``)
with the specimen and library inventory while preserving raw source claims,
keeping collection institution distinct from sequencing/processing provider,
and distinguishing unavailable concordance comparisons (e.g. ``T3_ont``, which
has no T3 oncoanalyser bulk-RNA/DNA counterpart) from completed negative
comparisons.

Raw concordance table values are preserved unchanged for compatibility.
"""

from __future__ import annotations

import copy
import re
from dataclasses import asdict, dataclass, field

from .urls import SITE

CTAT_LR_FUSION_PAGE_URL = SITE + "ctat_lr_fusion/"
LR_FUSIONS_URL = SITE + "ctat_lr_fusion/tables/lr_fusions.tsv"
LR_FUSIONS_CONCORDANCE_URL = SITE + "ctat_lr_fusion/tables/lr_fusions_concordance.tsv"
SCRNASEQ_TIMELINE_URL = SITE + "scrnaseq/"

#: Pinned public CTAT-LR-FUSION tables documented in osteosarc#115 (retrieved 2026-10-08).
FUSION_TABLE_PINS = {
    "lr_fusions": {
        "url": LR_FUSIONS_URL,
        "sha256": "80a6680bad7a1279117f7ba132507017d532a07f56b29a74711e75a33d9e6006",
        "retrieved_date": "2026-10-08",
        "expected_rows": 96,
        "counts_by_sample": {"T1_ont": 21, "T2_ont": 51, "T3_ont": 24},
    },
    "rna_fusions": {
        "url": LR_FUSIONS_CONCORDANCE_URL,
        "sha256": "6b3859d7134d867fbe1a80500376e56fc8957ce04c86bfc0200e5b97c52cf3b2",
        "retrieved_date": "2026-10-08",
        "expected_rows": 96,
        "counts_by_sample": {"T1_ont": 21, "T2_ont": 51, "T3_ont": 24},
    },
}

_SHORT_READ_COLUMNS = ("has_short_read", "isofox_match")
_DNA_COLUMNS = ("linx_match", "dna_sv_pair_match")
_DNA_WINDOW_RE = re.compile(
    r"^(?:dna_.*match|.*dna.*window.*match|.*window.*match|purple_.*match|sv_.*window.*match)$",
    re.I,
)
_SHORT_READ_EXTRA_RE = re.compile(r"^(?:isofox_.*match|short_read_.*match|star_fusion_.*match)$", re.I)

_SAMPLE_SPECS = {
    "T1_ont": {
        "timepoint": "T1",
        "specimen_id": "T1_tumor",
        "default_collection_site": "UCLA",
        "default_collection_date": "2024-06-06",
        "default_tissue_source": "Recurrent tumor biopsy (CT-guided, T4-T5)",
        "processing_provider": "UCSF",
        "library_label": "T1 UCSF Tumor ONT 2024-06",
        "library_date": "2024-06",
        "long_read_calling_status": "complete",
        "filtered_call_count_pinned": 21,
        "total_long_reads_pinned": 47650957,
        "sample_metadata_status": "resolved",
        "library_to_specimen_linkage": "unresolved",
        "linkage_note": (
            "Linked to T1_tumor in the sample registry, but the source procedure for the UCSF "
            "scRNA/ONT/PacBio library is unconfirmed between the 2024-06-06 UCLA biopsy and a "
            "2024-05-10 UCSF biopsy; do not assign a precise clinical date to the library."
        ),
        "ctat_page_claim": {"label": "T1 UCLA (2024-06)", "date": "2024-06", "has_oncoanalyser_counterpart": True},
        "oncoanalyser_counterpart": "IPISRC044_T1_ucla",
    },
    "T2_ont": {
        "timepoint": "T2",
        "specimen_id": "T2_tumor",
        "default_collection_site": "UCLA",
        "default_collection_date": "2025-01-28",
        "default_tissue_source": "Tumor biopsy (CT-guided, T4-T5)",
        "processing_provider": "UCSF",
        "library_label": "T2 UCSF Tumor ONT 2025-01",
        "library_date": "2025-01",
        "long_read_calling_status": "complete",
        "filtered_call_count_pinned": 51,
        "total_long_reads_pinned": 89210881,
        "sample_metadata_status": "resolved",
        "library_to_specimen_linkage": "resolved",
        "linkage_note": "UCSF ONT library processed from the 2025-01-28 UCLA T2 biopsy specimen.",
        "ctat_page_claim": {"label": "T2 UCLA (2025-01)", "date": "2025-01", "has_oncoanalyser_counterpart": True},
        "oncoanalyser_counterpart": "IPISRC044_T2_ucla",
    },
    "T3_ont": {
        "timepoint": "T3",
        "specimen_id": "T3_tumor",
        "default_collection_site": "MSKCC",
        "default_collection_date": "2025-04-17",
        "default_tissue_source": "Tumor resection (Th4-Th5)",
        "processing_provider": "UCSF",
        "library_label": "T3 UCSF Tumor ONT 2025-04",
        "library_date": "2025-04",
        "long_read_calling_status": "complete",
        "filtered_call_count_pinned": 24,
        "total_long_reads_pinned": 62446125,
        "sample_metadata_status": "unresolved",
        "library_to_specimen_linkage": "unresolved",
        "linkage_note": (
            "Clinical T3 specimen is the 2025-04-17 MSKCC Th4-Th5 resection, whereas preserved BAM "
            "metadata labels the T3 ONT processing library as UCSF / April 2025. Collection "
            "institution and sequencing/processing provider are kept distinct; do not assign the "
            "precise clinical date (2025-04-17) to the library without a direct provenance link."
        ),
        "ctat_page_claim": {
            "label": "UCLA \u2014 pending mapping",
            "date": None,
            "has_oncoanalyser_counterpart": False,
        },
        "oncoanalyser_counterpart": None,
    },
}


@dataclass(frozen=True)
class ComparisonAvailability:
    """Whether a concordance comparison has assay-compatible, specimen-paired inputs."""

    comparison: str
    modality: str
    status: str
    assay_compatible: bool
    specimen_paired: bool
    counterpart: str | None = None
    missing_input_reason: str | None = None
    provenance: dict = field(default_factory=dict)


@dataclass(frozen=True)
class FusionSampleProvenance:
    """Reconciled provenance and comparison-input inventory for one CTAT-LR-FUSION sample."""

    fusion_sample: str
    timepoint: str | None
    specimen_id: str | None
    long_read_calling_status: str
    sample_metadata_status: str
    library_to_specimen_linkage: str
    collection_site: str | None = None
    collection_date: str | None = None
    tissue_source: str | None = None
    processing_provider: str | None = None
    library_label: str | None = None
    library_date: str | None = None
    usable_for_longitudinal_rna: bool = True
    source_claims: dict = field(default_factory=dict)
    inconsistencies: tuple[dict, ...] = ()
    input_inventory: dict = field(default_factory=dict)
    comparison_availability: dict = field(default_factory=dict)


@dataclass(frozen=True)
class ComparisonAssessment:
    """Interpreted status for one concordance column, preserving the raw value."""

    field: str
    modality: str
    raw_value: str | None
    availability: str
    outcome: str
    matched: bool | None
    missing_input_reason: str | None = None
    provenance: dict = field(default_factory=dict)


@dataclass(frozen=True)
class FusionCallRecord:
    """One long-read RNA fusion call with explicit calling, metadata, and comparison states."""

    sample: str
    fusion_name: str
    timepoint: str | None
    specimen_id: str | None
    long_read_calling_status: str
    sample_metadata_status: str
    library_to_specimen_linkage: str
    usable_for_longitudinal_rna: bool
    num_lr: int | None = None
    comparisons: dict = field(default_factory=dict)
    earlier_timepoint_dna_corroboration: tuple[dict, ...] = ()
    raw: dict = field(default_factory=dict)


@dataclass(frozen=True)
class FusionConcordanceReport:
    """Reconciled CTAT-LR-FUSION report preserving all calls and comparison availability."""

    samples: dict
    calls: tuple[FusionCallRecord, ...]
    diagnostics: tuple[dict, ...] = ()
    source: dict = field(default_factory=dict)

    def __len__(self):
        return len(self.calls)

    def __iter__(self):
        return iter(self.calls)

    def select(self, *, sample=None, timepoint=None, fusion=None):
        """Filter calls without dropping provenance or diagnostics."""
        filtered = tuple(
            call for call in self.calls
            if (sample is None or call.sample == sample)
            and (timepoint is None or call.timepoint == timepoint)
            and (fusion is None or call.fusion_name == fusion)
        )
        return FusionConcordanceReport(
            samples=self.samples,
            calls=filtered,
            diagnostics=self.diagnostics,
            source=self.source,
        )

    def longitudinal_summary(self, fusion_name, *, timepoints=("T1", "T2", "T3")):
        """Summarize longitudinal filtered-call presence for one fusion across timepoints.

        Absence of a filtered CTAT-LR-FUSION call (for example FTH1--FTL at T1
        and T3 when called at T2) is reported as ``no_filtered_call`` and never
        as measured zero expression.
        """
        by_tp = {tp: [] for tp in timepoints}
        for call in self.calls:
            if call.fusion_name == fusion_name and call.timepoint in by_tp:
                by_tp[call.timepoint].append(call)
        per_timepoint = {}
        for tp in timepoints:
            sample_key = f"{tp}_ont"
            prov = self.samples.get(sample_key)
            matching = by_tp[tp]
            if matching:
                per_timepoint[tp] = {
                    "status": "called",
                    "fusion_sample": sample_key,
                    "long_read_calling_status": prov.long_read_calling_status if prov else "complete",
                    "sample_metadata_status": prov.sample_metadata_status if prov else "unknown",
                    "call_count": len(matching),
                    "num_lr_values": [c.num_lr for c in matching],
                    "usable_for_longitudinal_rna": True,
                }
            else:
                per_timepoint[tp] = {
                    "status": "no_filtered_call",
                    "fusion_sample": sample_key,
                    "long_read_calling_status": prov.long_read_calling_status if prov else "unknown",
                    "sample_metadata_status": prov.sample_metadata_status if prov else "unknown",
                    "call_count": 0,
                    "measured_zero_expression": False,
                    "note": (
                        "No filtered CTAT-LR-FUSION call at this timepoint; absence from filtered "
                        "fusion calls does not establish measured zero expression or biological absence."
                    ),
                }
        return {
            "fusion_name": fusion_name,
            "timepoints": per_timepoint,
        }

    def to_dict(self):
        return {
            "schema_version": 1,
            "source": copy.deepcopy(self.source),
            "samples": {k: asdict(v) for k, v in self.samples.items()},
            "diagnostics": list(self.diagnostics),
            "call_count": len(self.calls),
            "calls": [asdict(c) for c in self.calls],
        }


def _inventory_inputs_for_sample(sample_id, timepoint, *, dataset=None, spec=None):
    """Inventory existing RNA and matched DNA inputs for a clinical tumor timepoint."""
    spec = spec or {}
    counterpart = spec.get("oncoanalyser_counterpart")

    has_bulk_short_read_rna = None
    has_matched_dna = None
    existing_short_read_rna_inputs = []
    existing_long_read_rna_inputs = []
    existing_matched_dna_inputs = []
    related_samples = []
    earlier_dna_timepoints = []

    if dataset is not None:
        try:
            samples = dataset.samples
        except Exception:
            samples = ()
        by_id = {s.id: s for s in samples}
        sample = by_id.get(sample_id) if sample_id else None
        if sample is not None:
            assays = set(sample.assays)
            has_bulk_short_read_rna = "rna-seq" in assays
            has_matched_dna = bool({"wgs", "wes"} & assays)
            for s in samples:
                if s.timepoint == timepoint and s.tissue == "tumor":
                    related_samples.append({
                        "sample_id": s.id,
                        "assays": list(s.assays),
                        "sequencing": [[a, p] for a, p in s.sequencing],
                        "providers": list(s.providers),
                        "bams": list(s.bams),
                    })
                    for assay, platform in s.sequencing:
                        if assay == "rna-seq":
                            existing_short_read_rna_inputs.append({
                                "sample_id": s.id,
                                "assay": "rna-seq",
                                "platform": platform or "illumina",
                                "bulk_isofox_compatible": True,
                            })
                        elif assay == "scrna-seq" and platform in ("ont", "pacbio"):
                            existing_long_read_rna_inputs.append({
                                "sample_id": s.id,
                                "assay": "scrna-seq",
                                "platform": platform,
                            })
                        elif assay in ("scrna-seq", "cite-seq"):
                            existing_short_read_rna_inputs.append({
                                "sample_id": s.id,
                                "assay": assay,
                                "platform": platform or "illumina",
                                "bulk_isofox_compatible": False,
                                "note": "Single-cell 10x library; not assay-compatible with bulk Isofox concordance.",
                            })
                        elif assay in ("wgs", "wes"):
                            existing_matched_dna_inputs.append({
                                "sample_id": s.id,
                                "assay": assay,
                                "platform": platform or "illumina",
                            })
            # Check which earlier tumor timepoints actually carry DNA assays.
            tp_order = {"T0": 0, "T1": 1, "T2": 2, "T3": 3}
            cur_rank = tp_order.get(timepoint)
            if cur_rank is not None:
                for s in samples:
                    rank = tp_order.get(s.timepoint)
                    if (
                        rank is not None
                        and rank < cur_rank
                        and s.tissue in ("tumor", "organoid")
                        and ({"wgs", "wes"} & set(s.assays))
                    ):
                        earlier_dna_timepoints.append(s.timepoint)
                earlier_dna_timepoints = sorted(set(earlier_dna_timepoints))

    # Fall back to reviewed inventory knowledge when snapshot lacks full sample rows.
    if has_bulk_short_read_rna is None:
        has_bulk_short_read_rna = counterpart is not None
    if has_matched_dna is None:
        has_matched_dna = counterpart is not None
    if timepoint == "T3" and not earlier_dna_timepoints:
        earlier_dna_timepoints = ["T0", "T1", "T2"]
    if timepoint == "T3" and not existing_long_read_rna_inputs:
        existing_long_read_rna_inputs = [{"sample_id": "T3_tumor", "assay": "scrna-seq", "platform": "ont"}]
    if timepoint == "T3" and not existing_short_read_rna_inputs:
        existing_short_read_rna_inputs = [
            {
                "sample_id": "T3_tumor",
                "assay": "scrna-seq",
                "platform": "illumina",
                "bulk_isofox_compatible": False,
                "note": "Single-cell 10x library; not assay-compatible with bulk Isofox concordance.",
            },
            {
                "sample_id": "T3_tumor_CD45neg",
                "assay": "scrna-seq",
                "platform": "illumina",
                "bulk_isofox_compatible": False,
                "note": "Sorted CD45-negative single-cell 10x fraction; not assay-compatible with bulk Isofox.",
            },
        ]

    return {
        "has_long_read_rna": True,
        "has_bulk_short_read_rna": bool(has_bulk_short_read_rna),
        "has_matched_timepoint_dna": bool(has_matched_dna),
        "has_oncoanalyser_counterpart": counterpart is not None,
        "oncoanalyser_counterpart": counterpart,
        "long_read_rna_inputs": existing_long_read_rna_inputs,
        "short_read_rna_inputs": existing_short_read_rna_inputs,
        "matched_dna_inputs": existing_matched_dna_inputs,
        "related_samples": related_samples,
        "earlier_timepoint_dna_available": earlier_dna_timepoints,
        "earlier_timepoint_dna_note": (
            "Earlier-timepoint DNA SV datasets exist only at "
            f"{', '.join(earlier_dna_timepoints)}; any DNA corroboration from those timepoints "
            "must remain labeled with its actual timepoint and never treated as matched T3 DNA."
            if timepoint == "T3" and earlier_dna_timepoints else None
        ),
    }


def _build_comparison_availability(fusion_sample, timepoint, inventory):
    """Build per-comparison availability records grounded in actual assay & pairing inventory."""
    counterpart = inventory["oncoanalyser_counterpart"]
    has_onco = inventory["has_oncoanalyser_counterpart"]
    has_bulk_rna = inventory["has_bulk_short_read_rna"]
    has_dna = inventory["has_matched_timepoint_dna"]

    short_read_available = bool(has_onco and has_bulk_rna)
    dna_available = bool(has_onco and has_dna)

    if short_read_available:
        sr_reason = None
    elif timepoint == "T3":
        sr_reason = (
            "No T3 oncoanalyser / bulk short-read RNA (Isofox) counterpart exists. "
            "T3 short-read RNA inputs are 10x single-cell scRNA-seq only, which is not "
            "assay-compatible with bulk short-read Isofox concordance."
        )
    else:
        sr_reason = f"No assay-compatible bulk short-read RNA / Isofox counterpart available for {fusion_sample}."

    if dna_available:
        dna_reason = None
    elif timepoint == "T3":
        dna_reason = (
            "No matched T3 tumor DNA (WGS/WES) or T3 oncoanalyser (LINX/PURPLE) counterpart exists. "
            "Do not interpret exported False DNA booleans as biological absence of DNA support; "
            "earlier-timepoint DNA corroboration (T0/T1/T2) must remain labeled with its actual timepoint."
        )
    else:
        dna_reason = f"No matched-timepoint DNA SV / oncoanalyser counterpart available for {fusion_sample}."

    prov_base = {
        "fusion_sample": fusion_sample,
        "timepoint": timepoint,
        "ctat_lr_fusion_page": CTAT_LR_FUSION_PAGE_URL,
        "concordance_table": LR_FUSIONS_CONCORDANCE_URL,
    }

    sr_status = "available" if short_read_available else "unavailable"
    dna_status = "available" if dna_available else "unavailable"

    return {
        "short_read_rna": ComparisonAvailability(
            comparison="short_read_rna",
            modality="short_read_rna",
            status=sr_status,
            assay_compatible=short_read_available,
            specimen_paired=short_read_available,
            counterpart=counterpart if short_read_available else None,
            missing_input_reason=sr_reason,
            provenance=dict(prov_base, fields=["has_short_read", "isofox_match"]),
        ),
        "isofox": ComparisonAvailability(
            comparison="isofox",
            modality="short_read_rna",
            status=sr_status,
            assay_compatible=short_read_available,
            specimen_paired=short_read_available,
            counterpart=counterpart if short_read_available else None,
            missing_input_reason=sr_reason,
            provenance=dict(prov_base, fields=["isofox_match"]),
        ),
        "linx": ComparisonAvailability(
            comparison="linx",
            modality="matched_dna",
            status=dna_status,
            assay_compatible=dna_available,
            specimen_paired=dna_available,
            counterpart=counterpart if dna_available else None,
            missing_input_reason=dna_reason,
            provenance=dict(prov_base, fields=["linx_match"]),
        ),
        "dna_sv_pair": ComparisonAvailability(
            comparison="dna_sv_pair",
            modality="matched_dna",
            status=dna_status,
            assay_compatible=dna_available,
            specimen_paired=dna_available,
            counterpart=counterpart if dna_available else None,
            missing_input_reason=dna_reason,
            provenance=dict(prov_base, fields=["dna_sv_pair_match"]),
        ),
        "dna_window": ComparisonAvailability(
            comparison="dna_window",
            modality="matched_dna",
            status=dna_status,
            assay_compatible=dna_available,
            specimen_paired=dna_available,
            counterpart=counterpart if dna_available else None,
            missing_input_reason=dna_reason,
            provenance=dict(prov_base, fields=["dna_window_*"]),
        ),
    }


def fusion_sample_provenance(dataset=None):
    """Reconcile ``T1_ont``, ``T2_ont``, and ``T3_ont`` with specimen and library metadata.

    Works offline with a :class:`~osteosarc.Dataset` snapshot (reading its
    specimen registry, timepoint summary, and curation state) or standalone
    using the reviewed provenance metadata. Collection institution is kept
    strictly distinct from sequencing/processing provider, and precise clinical
    dates are never copied onto individual processing libraries without a
    direct provenance link.
    """
    samples_by_id = {}
    if dataset is not None:
        try:
            samples_by_id = {s.id: s for s in dataset.samples}
        except Exception:
            samples_by_id = {}

    result = {}
    for fusion_sample, spec in _SAMPLE_SPECS.items():
        specimen_id = spec["specimen_id"]
        sample_obj = samples_by_id.get(specimen_id)
        collection_site = sample_obj.site if sample_obj and sample_obj.site else spec["default_collection_site"]
        collection_date = sample_obj.date if sample_obj and sample_obj.date else spec["default_collection_date"]
        tissue_source = (
            sample_obj.description if sample_obj and sample_obj.description else spec["default_tissue_source"]
        )

        source_claims = {
            "ctat_lr_fusion_page": dict(spec["ctat_page_claim"], url=CTAT_LR_FUSION_PAGE_URL),
            "specimen_registry": {
                "sample_id": specimen_id,
                "collection_site": collection_site,
                "collection_date": collection_date,
                "tissue_source": tissue_source,
                "disagreements": list(sample_obj.disagreements) if sample_obj else [],
                "corrections": list(sample_obj.corrections) if sample_obj else [],
            },
            "bam_metadata": {
                "library_label": spec["library_label"],
                "processing_provider": spec["processing_provider"],
                "library_date": spec["library_date"],
            },
        }

        inconsistencies = []
        if fusion_sample == "T3_ont":
            inconsistencies.append({
                "code": "ctat_page_placeholder_label",
                "severity": "warning",
                "source": CTAT_LR_FUSION_PAGE_URL,
                "published_label": "UCLA \u2014 pending mapping",
                "published_date": None,
                "clinical_specimen": {
                    "sample_id": specimen_id,
                    "collection_site": collection_site,
                    "collection_date": collection_date,
                    "tissue_source": tissue_source,
                },
                "processing_library": {
                    "library_label": spec["library_label"],
                    "processing_provider": spec["processing_provider"],
                    "library_date": spec["library_date"],
                },
                "message": (
                    "The CTAT-LR-FUSION page still labels T3_ont 'UCLA \u2014 pending mapping' with no date "
                    "even though T3 long-read fusion calling is complete (24 filtered calls / 62.4M long reads). "
                    f"Clinical T3 specimen ({specimen_id}) is the {collection_date} {collection_site} resection; "
                    f"preserved BAM metadata labels the ONT library {spec['processing_provider']} / {spec['library_date']}. "
                    "Exact library-to-specimen linkage remains unresolved."
                ),
            })
        if sample_obj and sample_obj.disagreements:
            inconsistencies.append({
                "code": "specimen_registry_disagreement",
                "severity": "warning",
                "sample_id": specimen_id,
                "disagreements": list(sample_obj.disagreements),
                "message": (
                    f"Uncorrected specimen metadata for {specimen_id} disagrees with timeline/summary sources."
                ),
            })
        if spec["library_to_specimen_linkage"] != "resolved":
            inconsistencies.append({
                "code": "unresolved_library_to_specimen_linkage",
                "severity": "info",
                "fusion_sample": fusion_sample,
                "specimen_id": specimen_id,
                "message": spec["linkage_note"],
            })

        inventory = _inventory_inputs_for_sample(
            specimen_id, spec["timepoint"], dataset=dataset, spec=spec,
        )
        availability = _build_comparison_availability(fusion_sample, spec["timepoint"], inventory)

        sample_metadata_status = spec["sample_metadata_status"]
        if sample_obj and sample_obj.disagreements:
            sample_metadata_status = "unresolved"

        result[fusion_sample] = FusionSampleProvenance(
            fusion_sample=fusion_sample,
            timepoint=spec["timepoint"],
            specimen_id=specimen_id,
            long_read_calling_status=spec["long_read_calling_status"],
            sample_metadata_status=sample_metadata_status,
            library_to_specimen_linkage=spec["library_to_specimen_linkage"],
            collection_site=collection_site,
            collection_date=collection_date,
            tissue_source=tissue_source,
            processing_provider=spec["processing_provider"],
            library_label=spec["library_label"],
            library_date=spec["library_date"],
            usable_for_longitudinal_rna=True,
            source_claims=source_claims,
            inconsistencies=tuple(inconsistencies),
            input_inventory=inventory,
            comparison_availability=availability,
        )

    return result


def _unknown_sample_provenance(sample_name):
    """Fallback provenance for an unrecognized fusion sample label without guessing."""
    unknown_avail = {
        "short_read_rna": ComparisonAvailability(
            comparison="short_read_rna",
            modality="short_read_rna",
            status="not_run",
            assay_compatible=False,
            specimen_paired=False,
            missing_input_reason=f"Sample {sample_name!r} has no reconciled comparison counterpart.",
        ),
        "matched_dna": ComparisonAvailability(
            comparison="matched_dna",
            modality="matched_dna",
            status="not_run",
            assay_compatible=False,
            specimen_paired=False,
            missing_input_reason=f"Sample {sample_name!r} has no reconciled matched-DNA counterpart.",
        ),
    }
    return FusionSampleProvenance(
        fusion_sample=sample_name,
        timepoint=None,
        specimen_id=None,
        long_read_calling_status="unknown",
        sample_metadata_status="unresolved",
        library_to_specimen_linkage="unresolved",
        usable_for_longitudinal_rna=True,
        inconsistencies=({
            "code": "unrecognized_fusion_sample",
            "severity": "warning",
            "fusion_sample": sample_name,
            "message": f"Fusion sample {sample_name!r} is not in the reconciled CTAT-LR-FUSION inventory.",
        },),
        input_inventory={},
        comparison_availability=unknown_avail,
    )


def _comparison_modality(column_name):
    if column_name in _SHORT_READ_COLUMNS or _SHORT_READ_EXTRA_RE.match(column_name):
        return "short_read_rna"
    if column_name in _DNA_COLUMNS or _DNA_WINDOW_RE.match(column_name):
        return "matched_dna"
    return None


def _availability_key(column_name, modality):
    if column_name == "isofox_match":
        return "isofox"
    if column_name == "has_short_read":
        return "short_read_rna"
    if column_name == "linx_match":
        return "linx"
    if column_name == "dna_sv_pair_match":
        return "dna_sv_pair"
    if modality == "matched_dna":
        return "dna_window"
    return "short_read_rna"


def _parse_bool_cell(value):
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "t", "1", "yes"):
        return True
    if text in ("false", "f", "0", "no"):
        return False
    return None


def _parse_int_cell(value):
    if value is None or isinstance(value, bool):
        return None
    text = str(value).strip()
    if re.fullmatch(r"\d+", text):
        return int(text)
    return None


def _assess_comparison(column_name, raw_value, sample_prov):
    modality = _comparison_modality(column_name)
    avail_key = _availability_key(column_name, modality)
    avail = (
        sample_prov.comparison_availability.get(avail_key)
        or sample_prov.comparison_availability.get(modality)
    )
    availability = avail.status if avail is not None else "unavailable"
    reason = avail.missing_input_reason if avail is not None else None
    provenance = dict(avail.provenance) if avail is not None else {"fusion_sample": sample_prov.fusion_sample}

    raw_text = "" if raw_value is None else str(raw_value)
    parsed = _parse_bool_cell(raw_value)

    if availability == "unavailable":
        return ComparisonAssessment(
            field=column_name,
            modality=modality,
            raw_value=raw_text,
            availability="unavailable",
            outcome="unavailable",
            matched=None,
            missing_input_reason=reason,
            provenance=provenance,
        )
    if availability == "not_run" or raw_text.strip() == "" or raw_text.strip().upper() in ("NA", "N/A", "NONE", "NULL"):
        return ComparisonAssessment(
            field=column_name,
            modality=modality,
            raw_value=raw_text,
            availability="not_run",
            outcome="not_run",
            matched=None,
            missing_input_reason=reason or f"Comparison {column_name!r} was not run or has no evaluated value.",
            provenance=provenance,
        )
    if parsed is True:
        return ComparisonAssessment(
            field=column_name,
            modality=modality,
            raw_value=raw_text,
            availability="available",
            outcome="matched",
            matched=True,
            missing_input_reason=None,
            provenance=provenance,
        )
    if parsed is False:
        return ComparisonAssessment(
            field=column_name,
            modality=modality,
            raw_value=raw_text,
            availability="available",
            outcome="no_match",
            matched=False,
            missing_input_reason=None,
            provenance=provenance,
        )
    return ComparisonAssessment(
        field=column_name,
        modality=modality,
        raw_value=raw_text,
        availability=availability,
        outcome="unknown",
        matched=None,
        missing_input_reason=f"Unrecognized comparison value {raw_text!r} in column {column_name!r}.",
        provenance=provenance,
    )


def _normalize_earlier_corroboration(entries, fusion_timepoint):
    """Ensure every cross-timepoint DNA corroboration record stays labeled with its actual timepoint."""
    normalized = []
    for entry in entries or ():
        tp = entry.get("timepoint")
        if not tp:
            raise ValueError("Earlier-timepoint DNA corroboration entries must declare their actual 'timepoint'")
        normalized.append({
            **dict(entry),
            "timepoint": tp,
            "matched_to_fusion_timepoint": tp == fusion_timepoint,
        })
    return tuple(normalized)


def interpret_rna_fusions(
    table,
    *,
    dataset=None,
    provenance=None,
    earlier_dna_corroboration=None,
):
    """Interpret CTAT-LR-FUSION concordance rows without mutating raw table values.

    Parameters
    ----------
    table:
        A :class:`~osteosarc.parsing.Table` (for example ``dataset.table("rna_fusions")``)
        or any sequence of row dictionaries.
    dataset:
        Optional :class:`~osteosarc.Dataset` used to reconcile specimen and
        assay availability dynamically against the snapshot.
    provenance:
        Optional pre-built mapping ``{sample_name: FusionSampleProvenance}``.
    earlier_dna_corroboration:
        Optional mapping ``{fusion_name: [corroboration_dict, ...]}`` or
        ``{(sample, fusion_name): [...]}``. Every entry must explicitly carry
        its actual ``timepoint`` (e.g. ``"T0"``, ``"T1"``, ``"T2"``) and is
        kept separate from matched-timepoint DNA concordance.
    """
    rows = list(table)
    columns = tuple(getattr(table, "columns", ())) or tuple(dict.fromkeys(k for r in rows for k in r))
    comparison_columns = tuple(c for c in columns if _comparison_modality(c) is not None)

    sample_map = dict(fusion_sample_provenance(dataset) if provenance is None else provenance)
    earlier_dna_corroboration = earlier_dna_corroboration or {}

    calls = []
    diagnostics = []
    seen_inconsistencies = set()

    for prov in sample_map.values():
        for diag in prov.inconsistencies:
            key = (diag.get("code"), diag.get("fusion_sample") or diag.get("sample_id"))
            if key not in seen_inconsistencies:
                seen_inconsistencies.add(key)
                diagnostics.append(diag)

    for row in rows:
        raw_row = dict(row)
        sample_name = raw_row.get("sample") or ""
        fusion_name = raw_row.get("fusion_name") or raw_row.get("fusion") or ""
        if sample_name not in sample_map:
            sample_map[sample_name] = _unknown_sample_provenance(sample_name)
            for diag in sample_map[sample_name].inconsistencies:
                key = (diag.get("code"), sample_name)
                if key not in seen_inconsistencies:
                    seen_inconsistencies.add(key)
                    diagnostics.append(diag)
        prov = sample_map[sample_name]

        assessments = {
            col: _assess_comparison(col, raw_row.get(col), prov)
            for col in comparison_columns
        }
        corroboration_raw = (
            earlier_dna_corroboration.get((sample_name, fusion_name))
            or earlier_dna_corroboration.get(fusion_name)
            or ()
        )
        corroboration = _normalize_earlier_corroboration(corroboration_raw, prov.timepoint)

        num_lr = _parse_int_cell(raw_row.get("num_lr") or raw_row.get("long_read_count") or raw_row.get("lr_count"))
        calls.append(FusionCallRecord(
            sample=sample_name,
            fusion_name=fusion_name,
            timepoint=prov.timepoint,
            specimen_id=prov.specimen_id,
            long_read_calling_status=prov.long_read_calling_status,
            sample_metadata_status=prov.sample_metadata_status,
            library_to_specimen_linkage=prov.library_to_specimen_linkage,
            usable_for_longitudinal_rna=prov.usable_for_longitudinal_rna,
            num_lr=num_lr,
            comparisons=assessments,
            earlier_timepoint_dna_corroboration=corroboration,
            raw=raw_row,
        ))

    source_meta = dict(getattr(table, "source", None) or {})
    if dataset is not None:
        source_meta.setdefault("snapshot_id", dataset.id)
        source_meta.setdefault("snapshot_name", dataset.name)
    source_meta.setdefault("comparison_columns", list(comparison_columns))
    source_meta.setdefault("table_pins", FUSION_TABLE_PINS)

    return FusionConcordanceReport(
        samples=sample_map,
        calls=tuple(calls),
        diagnostics=tuple(diagnostics),
        source=source_meta,
    )
