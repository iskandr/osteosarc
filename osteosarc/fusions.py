"""Long-read RNA fusion provenance reconciliation and comparison-availability semantics.

Reconciles long-read RNA fusion sample labels with specimen and library
inventories while preserving raw source claims, keeping collection institution
distinct from sequencing/processing provider, and distinguishing unavailable
concordance comparisons from completed negative comparisons.

Dataset-specific Osteosarc sample specs and table pins live in
``osteosarc/data/fusion-provenance.json``; callers can pass ``provenance_data``
or ``sample_specs`` to reconcile any other cohort or fusion dataset.
"""

from __future__ import annotations

import copy
import json
import re
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from pathlib import Path

from .errors import SchemaError
from .urls import SITE

CTAT_LR_FUSION_PAGE_URL = SITE + "ctat_lr_fusion/"
LR_FUSIONS_URL = SITE + "ctat_lr_fusion/tables/lr_fusions.tsv"
LR_FUSIONS_CONCORDANCE_URL = SITE + "ctat_lr_fusion/tables/lr_fusions_concordance.tsv"
SCRNASEQ_TIMELINE_URL = SITE + "scrnaseq/"

_SHORT_READ_COLUMNS = ("has_short_read", "isofox_match")
_DNA_COLUMNS = ("linx_match", "dna_sv_pair_match")
_DNA_WINDOW_RE = re.compile(
    r"^(?:dna_.*match|.*dna.*window.*match|.*window.*match|purple_.*match|sv_.*window.*match)$", re.I
)
_SHORT_READ_EXTRA_RE = re.compile(r"^(?:isofox_.*match|short_read_.*match|star_fusion_.*match)$", re.I)
_NUMERIC_TP_RE = re.compile(r"^([A-Za-z_ -]*?)(\d+)$")
_COMPARISON_SPECS = (
    ("short_read_rna", "short_read_rna", ["has_short_read", "isofox_match"]),
    ("isofox", "short_read_rna", ["isofox_match"]),
    ("linx", "matched_dna", ["linx_match"]),
    ("dna_sv_pair", "matched_dna", ["dna_sv_pair_match"]),
    ("dna_window", "matched_dna", ["dna_window_*"]),
)
_AVAILABILITY_KEYS = {
    "isofox_match": "isofox", "has_short_read": "short_read_rna",
    "linx_match": "linx", "dna_sv_pair_match": "dna_sv_pair",
}


@lru_cache(maxsize=1)
def _default_provenance_data():
    return json.loads((Path(__file__).with_name("data") / "fusion-provenance.json").read_text(encoding="utf-8"))


def load_fusion_provenance_data(path=None):
    """Load declarative fusion provenance metadata (defaults to packaged Osteosarc JSON)."""
    data = _default_provenance_data() if path is None else json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("schema_version") != 1:
        raise SchemaError(f"Unsupported fusion provenance schema_version: {data.get('schema_version')!r}")
    return copy.deepcopy(data)


#: Pinned public CTAT-LR-FUSION tables loaded from ``osteosarc/data/fusion-provenance.json``.
FUSION_TABLE_PINS = load_fusion_provenance_data()["table_pins"]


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
    """Reconciled provenance and comparison-input inventory for one fusion sample."""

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


def _natural_key(value):
    return tuple((0, int(p)) if p.isdigit() else (1, p.lower()) for p in re.split(r"(\d+)", str(value)))


def _numeric_tp(value):
    m = _NUMERIC_TP_RE.match(str(value or "").strip())
    return (m.group(1).lower(), int(m.group(2))) if m else None


def _is_earlier_timepoint(tp_a, tp_b, *, dates=None, order=None):
    if not tp_a or not tp_b or tp_a == tp_b:
        return False
    if order and tp_a in order and tp_b in order:
        return order[tp_a] < order[tp_b]
    if dates and dates.get(tp_a) and dates.get(tp_b):
        return dates[tp_a] < dates[tp_b]
    na, nb = _numeric_tp(tp_a), _numeric_tp(tp_b)
    return bool(na and nb and na[0] == nb[0] and na[1] < nb[1])


def _order_timepoints(timepoints, *, dates=None, order=None):
    unique = list(dict.fromkeys(tp for tp in timepoints if tp is not None))
    if not unique:
        return ()
    if order:
        return tuple(sorted([t for t in unique if t in order], key=order.__getitem__)
                     + [t for t in unique if t not in order])
    if dates and all(dates.get(tp) for tp in unique):
        return tuple(sorted(unique, key=lambda tp: (dates[tp], _natural_key(tp))))
    parsed = [_numeric_tp(tp) for tp in unique]
    if all(parsed) and len({p[0] for p in parsed}) == 1:
        return tuple(sorted(unique, key=lambda tp: _numeric_tp(tp)[1]))
    return tuple(unique)


@dataclass(frozen=True)
class FusionConcordanceReport:
    """Reconciled long-read RNA fusion report preserving all calls and comparison availability."""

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
            c for c in self.calls
            if (sample is None or c.sample == sample)
            and (timepoint is None or c.timepoint == timepoint)
            and (fusion is None or c.fusion_name == fusion)
        )
        return FusionConcordanceReport(self.samples, filtered, self.diagnostics, self.source)

    def longitudinal_summary(self, fusion_name, *, timepoints=None):
        """Summarize longitudinal filtered-call presence for one fusion across timepoints.

        Absence of a filtered long-read fusion call is reported as ``no_filtered_call``
        and never as measured zero expression.
        """
        tp_to_samples, tp_dates = defaultdict(list), {}
        for key, prov in self.samples.items():
            if prov.timepoint is not None:
                tp_to_samples[prov.timepoint].append(key)
                if prov.collection_date and prov.collection_date < tp_dates.get(prov.timepoint, "\uffff"):
                    tp_dates[prov.timepoint] = prov.collection_date

        resolved_tps = (
            _order_timepoints(list(tp_to_samples) + [c.timepoint for c in self.calls], dates=tp_dates)
            if timepoints is None else tuple(timepoints)
        )
        per_tp = {}
        for tp in resolved_tps:
            keys = tp_to_samples.get(tp, [])
            matching = [c for c in self.calls if c.fusion_name == fusion_name and c.timepoint == tp]
            primary = matching[0].sample if matching else (keys[0] if keys else None)
            prov = self.samples.get(primary) if primary else None
            entry = {
                "status": "called" if matching else "no_filtered_call",
                "fusion_sample": primary,
                "long_read_calling_status": prov.long_read_calling_status if prov else ("complete" if matching else "unknown"),
                "sample_metadata_status": prov.sample_metadata_status if prov else "unknown",
                "call_count": len(matching),
            }
            if matching:
                entry.update(num_lr_values=[c.num_lr for c in matching], usable_for_longitudinal_rna=True)
            else:
                entry.update(
                    measured_zero_expression=False,
                    note="No filtered long-read RNA fusion call at this timepoint; absence from filtered "
                         "fusion calls does not establish measured zero expression or biological absence.",
                )
            if len(keys) > 1:
                entry["fusion_samples"] = list(keys)
            per_tp[tp] = entry
        return {"fusion_name": fusion_name, "timepoints": per_tp}

    def to_dict(self):
        return {
            "schema_version": 1, "source": copy.deepcopy(self.source),
            "samples": {k: asdict(v) for k, v in self.samples.items()},
            "diagnostics": list(self.diagnostics), "call_count": len(self.calls),
            "calls": [asdict(c) for c in self.calls],
        }


def _inventory_inputs_for_sample(sample_id, timepoint, *, samples=(), spec=None,
                                 timepoint_dates=None, timepoint_order=None,
                                 peer_dna_timepoints=()):
    """Inventory existing RNA and matched DNA inputs for a tumor timepoint."""
    spec, fallback = spec or {}, (spec or {}).get("fallback_inventory") or {}
    has_explicit_cp = "oncoanalyser_counterpart" in spec or "counterpart" in spec
    counterpart = spec["oncoanalyser_counterpart"] if "oncoanalyser_counterpart" in spec else spec.get("counterpart")
    has_bulk_sr = spec.get("has_bulk_short_read_rna", fallback.get("has_bulk_short_read_rna"))
    has_dna = spec.get("has_matched_timepoint_dna", fallback.get("has_matched_timepoint_dna"))
    sr_inputs, lr_inputs, dna_inputs, related, earlier_dna = [], [], [], [], []

    sample = next((s for s in samples if sample_id and s.id == sample_id), None)
    if sample is not None:
        assays = set(sample.assays)
        has_bulk_sr, has_dna = "rna-seq" in assays, bool({"wgs", "wes"} & assays)
        for s in samples:
            if s.timepoint != timepoint or s.tissue != "tumor":
                continue
            related.append({"sample_id": s.id, "assays": list(s.assays),
                            "sequencing": [[a, p] for a, p in s.sequencing],
                            "providers": list(s.providers), "bams": list(s.bams)})
            for assay, platform in s.sequencing:
                plat = platform or "illumina"
                if assay == "rna-seq":
                    sr_inputs.append({"sample_id": s.id, "assay": "rna-seq", "platform": plat, "bulk_isofox_compatible": True})
                elif assay == "scrna-seq" and platform in ("ont", "pacbio"):
                    lr_inputs.append({"sample_id": s.id, "assay": "scrna-seq", "platform": platform})
                elif assay in ("scrna-seq", "cite-seq"):
                    sr_inputs.append({"sample_id": s.id, "assay": assay, "platform": plat, "bulk_isofox_compatible": False,
                                      "note": "Single-cell 10x library; not assay-compatible with bulk Isofox concordance."})
                elif assay in ("wgs", "wes"):
                    dna_inputs.append({"sample_id": s.id, "assay": assay, "platform": plat})
        earlier_dna = list(_order_timepoints(
            [s.timepoint for s in samples if s.tissue in ("tumor", "organoid") and ({"wgs", "wes"} & set(s.assays))
             and _is_earlier_timepoint(s.timepoint, timepoint, dates=timepoint_dates, order=timepoint_order)],
            dates=timepoint_dates, order=timepoint_order,
        ))

    if has_bulk_sr is None:
        has_bulk_sr = counterpart is not None if has_explicit_cp else any(
            x.get("bulk_isofox_compatible") for x in fallback.get("short_read_rna_inputs", ()))
    if has_dna is None:
        has_dna = counterpart is not None if has_explicit_cp else bool(fallback.get("matched_dna_inputs"))
    if not earlier_dna:
        earlier_dna = list(fallback.get("earlier_timepoint_dna_available", ())) or list(_order_timepoints(
            [tp for tp in peer_dna_timepoints
             if _is_earlier_timepoint(tp, timepoint, dates=timepoint_dates, order=timepoint_order)],
            dates=timepoint_dates, order=timepoint_order,
        ))
    lr_inputs = lr_inputs or copy.deepcopy(fallback.get("long_read_rna_inputs", []))
    sr_inputs = sr_inputs or copy.deepcopy(fallback.get("short_read_rna_inputs", []))
    dna_inputs = dna_inputs or copy.deepcopy(fallback.get("matched_dna_inputs", []))

    has_counterpart = counterpart is not None if has_explicit_cp else bool(has_bulk_sr or has_dna)
    earlier_note = (
        f"Earlier-timepoint DNA SV datasets exist only at {', '.join(earlier_dna)}; any DNA corroboration "
        f"from those timepoints must remain labeled with its actual timepoint and never treated as "
        f"matched {timepoint or sample_id or 'timepoint'} DNA."
        if (not has_dna and earlier_dna) else None
    )
    return {
        "has_long_read_rna": True, "has_bulk_short_read_rna": bool(has_bulk_sr),
        "has_matched_timepoint_dna": bool(has_dna), "has_oncoanalyser_counterpart": has_counterpart,
        "oncoanalyser_counterpart": counterpart, "long_read_rna_inputs": lr_inputs,
        "short_read_rna_inputs": sr_inputs, "matched_dna_inputs": dna_inputs,
        "related_samples": related, "earlier_timepoint_dna_available": earlier_dna,
        "earlier_timepoint_dna_note": earlier_note,
    }


def _build_comparison_availability(fusion_sample, timepoint, inv, *, page_url=None, concordance_url=None):
    """Build per-comparison availability records grounded in actual assay & pairing inventory."""
    counterpart, has_cp = inv["oncoanalyser_counterpart"], inv["has_oncoanalyser_counterpart"]
    sr_ok, dna_ok = bool(has_cp and inv["has_bulk_short_read_rna"]), bool(has_cp and inv["has_matched_timepoint_dna"])
    label = f"{fusion_sample} ({timepoint})" if timepoint else fusion_sample

    non_bulk = [x for x in inv.get("short_read_rna_inputs", ()) if not x.get("bulk_isofox_compatible")]
    if sr_ok:
        sr_reason = None
    elif non_bulk:
        assays = ", ".join(sorted({x.get("assay", "single-cell") for x in non_bulk}))
        sr_reason = (f"No bulk short-read RNA (Isofox) counterpart exists for {label}; available short-read "
                     f"RNA inputs ({assays}) are not assay-compatible with bulk Isofox concordance.")
    else:
        sr_reason = f"No assay-compatible bulk short-read RNA / Isofox counterpart available for {label}."

    earlier = inv.get("earlier_timepoint_dna_available") or []
    if dna_ok:
        dna_reason = None
    elif earlier:
        dna_reason = (f"No matched-timepoint tumor DNA (WGS/WES) or DNA SV counterpart exists for {label}. "
                      "Do not interpret exported False DNA booleans as biological absence of DNA support; "
                      f"earlier-timepoint DNA corroboration ({'/'.join(earlier)}) must remain labeled with its actual timepoint.")
    else:
        dna_reason = f"No matched-timepoint DNA SV counterpart available for {label}."

    prov_base = {"fusion_sample": fusion_sample, "timepoint": timepoint,
                 **({"ctat_lr_fusion_page": page_url} if page_url else {}),
                 **({"concordance_table": concordance_url} if concordance_url else {})}
    return {
        name: ComparisonAvailability(
            name, mod, "available" if ok else "unavailable", ok, ok,
            counterpart if ok else None, reason, dict(prov_base, fields=list(fields)),
        )
        for name, mod, fields in _COMPARISON_SPECS
        for ok, reason in ((sr_ok, sr_reason) if mod == "short_read_rna" else (dna_ok, dna_reason),)
    }


def _resolve_provenance_config(provenance_data=None, sample_specs=None):
    if provenance_data is None:
        cfg = {} if sample_specs is not None else load_fusion_provenance_data()
    elif isinstance(provenance_data, (str, Path)):
        cfg = load_fusion_provenance_data(provenance_data)
    else:
        cfg = copy.deepcopy(provenance_data)
    specs = copy.deepcopy(sample_specs) if sample_specs is not None else copy.deepcopy(cfg.get("samples", cfg))
    return specs, cfg


def fusion_sample_provenance(dataset=None, *, provenance_data=None, sample_specs=None):
    """Reconcile long-read RNA fusion samples with specimen and library metadata.

    Works offline with a :class:`~osteosarc.Dataset` snapshot, standalone using
    packaged ``osteosarc/data/fusion-provenance.json``, or for any external
    cohort by passing ``provenance_data`` (dict or JSON path) or ``sample_specs``.
    """
    specs, cfg = _resolve_provenance_config(provenance_data, sample_specs)
    page_url, concordance_url = cfg.get("page_url"), cfg.get("concordance_url")
    tp_order = {tp: i for i, tp in enumerate(cfg.get("timepoint_order", ()))} or None
    samples = ()
    if dataset is not None:
        try:
            samples = tuple(dataset.samples)
        except Exception:
            samples = ()
    samples_by_id = {s.id: s for s in samples}

    tp_dates = {}
    for s in samples:
        if s.timepoint and s.date and s.date < tp_dates.get(s.timepoint, "\uffff"):
            tp_dates[s.timepoint] = s.date
    for spec in specs.values():
        tp, dt = spec.get("timepoint"), spec.get("default_collection_date")
        if tp and dt and dt < tp_dates.get(tp, "\uffff"):
            tp_dates[tp] = dt

    peer_dna_tps = [
        sp.get("timepoint") for sp in specs.values()
        if sp.get("timepoint") and (
            sp.get("has_matched_timepoint_dna")
            or (sp.get("fallback_inventory") or {}).get("has_matched_timepoint_dna")
            or (sp.get("fallback_inventory") or {}).get("matched_dna_inputs")
            or (
                sp.get("has_matched_timepoint_dna") is None
                and (sp.get("oncoanalyser_counterpart") or sp.get("counterpart"))
            )
        )
    ]

    result = {}
    for fusion_sample, spec in specs.items():
        specimen_id = spec.get("specimen_id")
        obj = samples_by_id.get(specimen_id) if specimen_id else None
        site = obj.site if obj and obj.site else spec.get("default_collection_site")
        date = obj.date if obj and obj.date else spec.get("default_collection_date")
        tissue = obj.description if obj and obj.description else spec.get("default_tissue_source")
        calling = spec.get("long_read_calling_status", "complete")
        linkage = spec.get("library_to_specimen_linkage", "resolved")
        page_claim = spec.get("ctat_page_claim")

        clinical = {"sample_id": specimen_id, "collection_site": site, "collection_date": date, "tissue_source": tissue}
        library = {"library_label": spec.get("library_label"), "processing_provider": spec.get("processing_provider"),
                   "library_date": spec.get("library_date")}
        claims = {
            "specimen_registry": {**clinical, "disagreements": list(obj.disagreements) if obj else [],
                                  "corrections": list(obj.corrections) if obj else []},
            "bam_metadata": dict(library),
        }
        if page_claim is not None:
            claims["ctat_lr_fusion_page"] = {**page_claim, **({"url": page_url} if page_url else {})}

        inconsistencies = []
        if spec.get("page_claim_is_placeholder") or (page_claim and page_claim.get("is_placeholder")):
            pub_label = page_claim.get("label") if page_claim else None
            inconsistencies.append({
                "code": spec.get("page_claim_inconsistency_code", "ctat_page_placeholder_label"),
                "severity": "warning", "source": page_url, "published_label": pub_label,
                "published_date": page_claim.get("date") if page_claim else None,
                "clinical_specimen": dict(clinical), "processing_library": dict(library),
                "message": (f"Published page still labels {fusion_sample} {pub_label!r} even though "
                            f"long-read fusion calling status is {calling!r}. Clinical specimen ({specimen_id}) "
                            f"is {date or 'undated'} {site or 'unknown site'}; library metadata records "
                            f"{library['processing_provider'] or 'unknown provider'} / "
                            f"{library['library_date'] or 'undated'}."),
            })
        if obj and obj.disagreements:
            inconsistencies.append({
                "code": "specimen_registry_disagreement", "severity": "warning",
                "sample_id": specimen_id, "disagreements": list(obj.disagreements),
                "message": f"Uncorrected specimen metadata for {specimen_id} disagrees with timeline/summary sources.",
            })
        if linkage != "resolved":
            inconsistencies.append({
                "code": "unresolved_library_to_specimen_linkage", "severity": "info",
                "fusion_sample": fusion_sample, "specimen_id": specimen_id,
                "message": spec.get("linkage_note",
                                    f"Library-to-specimen linkage for {fusion_sample} ({specimen_id}) remains {linkage}."),
            })

        inv = _inventory_inputs_for_sample(specimen_id, spec.get("timepoint"), samples=samples, spec=spec,
                                           timepoint_dates=tp_dates, timepoint_order=tp_order,
                                           peer_dna_timepoints=peer_dna_tps)
        avail = _build_comparison_availability(fusion_sample, spec.get("timepoint"), inv,
                                               page_url=page_url, concordance_url=concordance_url)
        meta_status = "unresolved" if (obj and obj.disagreements) else spec.get("sample_metadata_status", "resolved")
        result[fusion_sample] = FusionSampleProvenance(
            fusion_sample=fusion_sample, timepoint=spec.get("timepoint"), specimen_id=specimen_id,
            long_read_calling_status=calling, sample_metadata_status=meta_status,
            library_to_specimen_linkage=linkage, collection_site=site, collection_date=date,
            tissue_source=tissue, processing_provider=library["processing_provider"],
            library_label=library["library_label"], library_date=library["library_date"],
            usable_for_longitudinal_rna=spec.get("usable_for_longitudinal_rna", True),
            source_claims=claims, inconsistencies=tuple(inconsistencies),
            input_inventory=inv, comparison_availability=avail,
        )
    return result


def _unknown_sample_provenance(sample_name):
    avail = {
        mod: ComparisonAvailability(mod, mod, "not_run", False, False,
                                    missing_input_reason=f"Sample {sample_name!r} has no reconciled {mod} counterpart.")
        for mod in ("short_read_rna", "matched_dna")
    }
    return FusionSampleProvenance(
        fusion_sample=sample_name, timepoint=None, specimen_id=None,
        long_read_calling_status="unknown", sample_metadata_status="unresolved",
        library_to_specimen_linkage="unresolved", usable_for_longitudinal_rna=True,
        inconsistencies=({"code": "unrecognized_fusion_sample", "severity": "warning",
                          "fusion_sample": sample_name,
                          "message": f"Fusion sample {sample_name!r} is not in the reconciled provenance inventory."},),
        comparison_availability=avail,
    )


def _comparison_modality(col):
    if col in _SHORT_READ_COLUMNS or _SHORT_READ_EXTRA_RE.match(col):
        return "short_read_rna"
    return "matched_dna" if (col in _DNA_COLUMNS or _DNA_WINDOW_RE.match(col)) else None


def _parse_bool_cell(value):
    if isinstance(value, bool) or value is None:
        return value
    text = str(value).strip().lower()
    return True if text in ("true", "t", "1", "yes") else (False if text in ("false", "f", "0", "no") else None)


def _parse_int_cell(value):
    if value is None or isinstance(value, bool):
        return None
    text = str(value).strip()
    return int(text) if re.fullmatch(r"\d+", text) else None


def _assess_comparison(col, raw_value, prov):
    mod = _comparison_modality(col)
    avail = (prov.comparison_availability.get(_AVAILABILITY_KEYS.get(col, "dna_window" if mod == "matched_dna" else "short_read_rna"))
             or prov.comparison_availability.get(mod))
    status, reason = (avail.status, avail.missing_input_reason) if avail else ("unavailable", None)
    meta = dict(avail.provenance) if avail else {"fusion_sample": prov.fusion_sample}
    raw_text, parsed = "" if raw_value is None else str(raw_value), _parse_bool_cell(raw_value)

    if status == "unavailable":
        state = ("unavailable", "unavailable", None, reason)
    elif status == "not_run" or raw_text.strip().upper() in ("", "NA", "N/A", "NONE", "NULL"):
        state = ("not_run", "not_run", None, reason or f"Comparison {col!r} was not run or has no evaluated value.")
    elif parsed is True:
        state = ("available", "matched", True, None)
    elif parsed is False:
        state = ("available", "no_match", False, None)
    else:
        state = (status, "unknown", None, f"Unrecognized comparison value {raw_text!r} in column {col!r}.")
    return ComparisonAssessment(col, mod, raw_text, *state, provenance=meta)


def _normalize_earlier_corroboration(entries, fusion_timepoint):
    out = []
    for entry in entries or ():
        tp = entry.get("timepoint")
        if not tp:
            raise ValueError("Earlier-timepoint DNA corroboration entries must declare their actual 'timepoint'")
        out.append({**dict(entry), "timepoint": tp, "matched_to_fusion_timepoint": tp == fusion_timepoint})
    return tuple(out)


def interpret_rna_fusions(table, *, dataset=None, provenance=None, provenance_data=None,
                          sample_specs=None, earlier_dna_corroboration=None):
    """Interpret long-read RNA fusion concordance rows without mutating raw table values.

    Accepts any :class:`~osteosarc.parsing.Table` or sequence of row dicts.
    Supply ``provenance``, ``provenance_data``, or ``sample_specs`` to reconcile
    arbitrary non-Osteosarc cohorts.
    """
    rows = list(table)
    columns = tuple(getattr(table, "columns", ())) or tuple(dict.fromkeys(k for r in rows for k in r))
    comp_cols = tuple(c for c in columns if _comparison_modality(c) is not None)
    sample_map = dict(
        fusion_sample_provenance(dataset, provenance_data=provenance_data, sample_specs=sample_specs)
        if provenance is None else provenance
    )
    earlier_map = earlier_dna_corroboration or {}
    calls, diagnostics, seen = [], [], set()

    def record_diags(items):
        for diag in items:
            key = (diag.get("code"), diag.get("fusion_sample") or diag.get("sample_id"))
            if key not in seen:
                seen.add(key)
                diagnostics.append(diag)

    for prov in sample_map.values():
        record_diags(prov.inconsistencies)

    for row in rows:
        raw = dict(row)
        sname, fname = raw.get("sample") or "", raw.get("fusion_name") or raw.get("fusion") or ""
        if sname not in sample_map:
            sample_map[sname] = _unknown_sample_provenance(sname)
            record_diags(sample_map[sname].inconsistencies)
        prov = sample_map[sname]
        corr = earlier_map.get((sname, fname)) or earlier_map.get(fname) or ()
        calls.append(FusionCallRecord(
            sample=sname, fusion_name=fname, timepoint=prov.timepoint, specimen_id=prov.specimen_id,
            long_read_calling_status=prov.long_read_calling_status,
            sample_metadata_status=prov.sample_metadata_status,
            library_to_specimen_linkage=prov.library_to_specimen_linkage,
            usable_for_longitudinal_rna=prov.usable_for_longitudinal_rna,
            num_lr=_parse_int_cell(raw.get("num_lr") or raw.get("long_read_count") or raw.get("lr_count")),
            comparisons={c: _assess_comparison(c, raw.get(c), prov) for c in comp_cols},
            earlier_timepoint_dna_corroboration=_normalize_earlier_corroboration(corr, prov.timepoint),
            raw=raw,
        ))

    source_meta = dict(getattr(table, "source", None) or {})
    if dataset is not None:
        source_meta.setdefault("snapshot_id", dataset.id)
        source_meta.setdefault("snapshot_name", dataset.name)
    source_meta.setdefault("comparison_columns", list(comp_cols))
    if provenance is None and sample_specs is None:
        pins = FUSION_TABLE_PINS if provenance_data is None else _resolve_provenance_config(provenance_data)[1].get("table_pins")
        if pins:
            source_meta.setdefault("table_pins", pins)
    return FusionConcordanceReport(sample_map, tuple(calls), tuple(diagnostics), source_meta)
