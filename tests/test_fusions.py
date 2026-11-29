"""Offline regression tests for T3 fusion provenance and comparison-availability semantics (#115)."""

from __future__ import annotations

import json

import pytest

from osteosarc import (
    Dataset,
    Table,
    fusion_sample_provenance,
    interpret_rna_fusions,
)
from osteosarc.catalog import TABLE_SOURCES
from osteosarc.cli import main

CONCORDANCE_COLUMNS = (
    "sample",
    "fusion_name",
    "left_gene",
    "right_gene",
    "num_lr",
    "lr_ffpm",
    "total_lr_reads",
    "has_short_read",
    "isofox_match",
    "isofox_junc_frags",
    "linx_match",
    "dna_sv_pair_match",
    "dna_sv_window_10kb_match",
    "dna_sv_window_100kb_match",
    "dna_min_dist_bp",
)


def _concordance_rows():
    return [
        # T3 concrete example from osteosarc#115: no T3 oncoanalyser counterpart,
        # so exported False booleans represent unavailable comparisons, NOT negatives.
        {
            "sample": "T3_ont",
            "fusion_name": "PTMA--CXCR4",
            "left_gene": "PTMA",
            "right_gene": "CXCR4",
            "num_lr": "30",
            "lr_ffpm": "0.48",
            "total_lr_reads": "62446125",
            "has_short_read": "False",
            "isofox_match": "False",
            "isofox_junc_frags": "",
            "linx_match": "False",
            "dna_sv_pair_match": "False",
            "dna_sv_window_10kb_match": "False",
            "dna_sv_window_100kb_match": "False",
            "dna_min_dist_bp": "",
        },
        # T2 concrete example: completed comparison with NO match (biological/assay negative).
        {
            "sample": "T2_ont",
            "fusion_name": "FTH1--FTL",
            "left_gene": "FTH1",
            "right_gene": "FTL",
            "num_lr": "45",
            "lr_ffpm": "0.504",
            "total_lr_reads": "89210881",
            "has_short_read": "True",
            "isofox_match": "False",
            "isofox_junc_frags": "0",
            "linx_match": "False",
            "dna_sv_pair_match": "False",
            "dna_sv_window_10kb_match": "False",
            "dna_sv_window_100kb_match": "False",
            "dna_min_dist_bp": "",
        },
        # T1 example: completed comparisons with matches, a no-match, and a not-run empty cell.
        {
            "sample": "T1_ont",
            "fusion_name": "MAF--ENSG00000261722",
            "left_gene": "MAF",
            "right_gene": "ENSG00000261722",
            "num_lr": "17",
            "lr_ffpm": "0.357",
            "total_lr_reads": "47650957",
            "has_short_read": "True",
            "isofox_match": "True",
            "isofox_junc_frags": "2",
            "linx_match": "False",
            "dna_sv_pair_match": "True",
            "dna_sv_window_10kb_match": "True",
            "dna_sv_window_100kb_match": "",
            "dna_min_dist_bp": "0",
        },
    ]


def _write_concordance_tsv(path, rows=None):
    rows = _concordance_rows() if rows is None else rows
    lines = ["\t".join(CONCORDANCE_COLUMNS)]
    for row in rows:
        lines.append("\t".join(str(row[c]) for c in CONCORDANCE_COLUMNS))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_t3_provenance_separates_collection_site_processing_provider_and_library_date(dataset):
    provenance = dataset.fusion_provenance()
    t3 = provenance["T3_ont"]

    assert t3.timepoint == "T3"
    assert t3.specimen_id == "T3_tumor"
    assert t3.long_read_calling_status == "complete"
    assert t3.sample_metadata_status == "unresolved"
    assert t3.library_to_specimen_linkage == "unresolved"
    assert t3.usable_for_longitudinal_rna is True

    # Clinical collection institution and date stay distinct from processing provider and library date.
    assert t3.collection_site == "MSKCC"
    assert t3.collection_date == "2025-04-17"
    assert t3.processing_provider == "UCSF"
    assert t3.library_date == "2025-04"
    assert t3.library_date != t3.collection_date

    # Source claims preserve the stale CTAT page placeholder verbatim and expose the inconsistency.
    page_claim = t3.source_claims["ctat_lr_fusion_page"]
    assert page_claim["label"] == "UCLA \u2014 pending mapping"
    assert page_claim["date"] is None
    assert page_claim["has_oncoanalyser_counterpart"] is False
    codes = {d["code"] for d in t3.inconsistencies}
    assert "ctat_page_placeholder_label" in codes
    assert "unresolved_library_to_specimen_linkage" in codes

    # Input inventory confirms T3 has ONT + 10x scRNA only, no bulk RNA and no matched T3 DNA.
    inv = t3.input_inventory
    assert inv["has_long_read_rna"] is True
    assert inv["has_bulk_short_read_rna"] is False
    assert inv["has_matched_timepoint_dna"] is False
    assert inv["has_oncoanalyser_counterpart"] is False
    assert any(not item["bulk_isofox_compatible"] for item in inv["short_read_rna_inputs"])
    assert inv["earlier_timepoint_dna_available"] == ["T1", "T2"] or "T2" in inv["earlier_timepoint_dna_available"]

    # Every T3 concordance comparison is explicitly unavailable with a missing-input reason.
    for comp in t3.comparison_availability.values():
        assert comp.status == "unavailable"
        assert comp.assay_compatible is False
        assert comp.specimen_paired is False
        assert comp.missing_input_reason

    # T1 and T2 have available oncoanalyser counterparts, while still keeping collection_site != processing_provider.
    t2 = provenance["T2_ont"]
    assert t2.collection_site == "UCLA"
    assert t2.processing_provider == "UCSF"
    assert t2.long_read_calling_status == "complete"
    assert t2.sample_metadata_status == "resolved"
    assert t2.comparison_availability["isofox"].status == "available"
    assert t2.comparison_availability["linx"].status == "available"


def test_curation_exposes_t3_fusion_page_inconsistency(dataset):
    report = {r["id"]: r for r in dataset.corrections}
    assert "ctat-lr-fusion-t3-metadata" in report
    entry = report["ctat-lr-fusion-t3-metadata"]
    assert entry["status"] == "applied"
    assert entry["action"] == "flag"
    assert "UCLA" in entry["summary"] and "pending mapping" in entry["summary"]
    assert "MSKCC" in entry["summary"] and "UCSF" in entry["summary"]
    assert "ctat-lr-fusion-t3-metadata" in dataset.samples["T3_tumor"].corrections


def test_unavailable_comparison_is_distinct_from_completed_no_match(dataset, tmp_path):
    table = Table(_concordance_rows(), columns=CONCORDANCE_COLUMNS)
    report = dataset.rna_fusions(table=table)
    assert len(report) == 3

    by_key = {(c.sample, c.fusion_name): c for c in report.calls}
    t3_ptma = by_key[("T3_ont", "PTMA--CXCR4")]
    t2_fth1 = by_key[("T2_ont", "FTH1--FTL")]
    t1_maf = by_key[("T1_ont", "MAF--ENSG00000261722")]

    # T3 call is retained and usable for longitudinal RNA analysis.
    assert t3_ptma.num_lr == 30
    assert t3_ptma.long_read_calling_status == "complete"
    assert t3_ptma.sample_metadata_status == "unresolved"
    assert t3_ptma.usable_for_longitudinal_rna is True

    # Raw values are preserved verbatim for compatibility.
    for col in ("has_short_read", "isofox_match", "linx_match", "dna_sv_pair_match",
                "dna_sv_window_10kb_match", "dna_sv_window_100kb_match"):
        assert t3_ptma.raw[col] == "False"
        assessment = t3_ptma.comparisons[col]
        assert assessment.raw_value == "False"
        assert assessment.availability == "unavailable"
        assert assessment.outcome == "unavailable"
        assert assessment.matched is None
        assert assessment.missing_input_reason

    # Completed negative comparisons on T2 produce a distinct state from unavailable T3 comparisons.
    for col in ("isofox_match", "linx_match", "dna_sv_pair_match",
                "dna_sv_window_10kb_match", "dna_sv_window_100kb_match"):
        assert t2_fth1.raw[col] == "False"
        assessment = t2_fth1.comparisons[col]
        assert assessment.raw_value == "False"
        assert assessment.availability == "available"
        assert assessment.outcome == "no_match"
        assert assessment.matched is False
        assert assessment.missing_input_reason is None

    # Matched vs no-match vs not-run on T1.
    assert t1_maf.comparisons["isofox_match"].outcome == "matched"
    assert t1_maf.comparisons["isofox_match"].matched is True
    assert t1_maf.comparisons["linx_match"].outcome == "no_match"
    assert t1_maf.comparisons["linx_match"].matched is False
    assert t1_maf.comparisons["dna_sv_window_100kb_match"].availability == "not_run"
    assert t1_maf.comparisons["dna_sv_window_100kb_match"].outcome == "not_run"
    assert t1_maf.comparisons["dna_sv_window_100kb_match"].matched is None


def test_earlier_timepoint_dna_corroboration_stays_labeled_and_separate(dataset):
    table = Table(_concordance_rows(), columns=CONCORDANCE_COLUMNS)
    report = dataset.rna_fusions(
        table=table,
        earlier_dna_corroboration={
            "PTMA--CXCR4": [{"timepoint": "T2", "specimen_id": "T2_tumor", "caller": "PURPLE"}],
        },
    )
    t3_ptma = report.select(sample="T3_ont", fusion="PTMA--CXCR4").calls[0]
    assert len(t3_ptma.earlier_timepoint_dna_corroboration) == 1
    corr = t3_ptma.earlier_timepoint_dna_corroboration[0]
    assert corr["timepoint"] == "T2"
    assert corr["matched_to_fusion_timepoint"] is False
    # Matched-timepoint DNA concordance for T3 remains unavailable.
    assert t3_ptma.comparisons["dna_sv_pair_match"].availability == "unavailable"
    assert t3_ptma.comparisons["dna_sv_pair_match"].matched is None

    with pytest.raises(ValueError, match="timepoint"):
        dataset.rna_fusions(
            table=table,
            earlier_dna_corroboration={"PTMA--CXCR4": [{"specimen_id": "T2_tumor"}]},
        )


def test_longitudinal_summary_distinguishes_no_filtered_call_from_zero_expression():
    table = Table(_concordance_rows(), columns=CONCORDANCE_COLUMNS)
    report = interpret_rna_fusions(table)
    summary = report.longitudinal_summary("FTH1--FTL")
    assert summary["timepoints"]["T2"]["status"] == "called"
    assert summary["timepoints"]["T2"]["num_lr_values"] == [45]
    for tp in ("T1", "T3"):
        entry = summary["timepoints"][tp]
        assert entry["status"] == "no_filtered_call"
        assert entry["measured_zero_expression"] is False
        assert "zero expression" in entry["note"]


def test_dataset_table_preserves_raw_values_and_cli_serializes_distinct_states(dataset, tmp_path, capsys):
    tsv_path = _write_concordance_tsv(tmp_path / "lr_fusions_concordance.tsv")
    dataset.cache.import_file(tsv_path, TABLE_SOURCES["rna_fusions"][0])

    # Dataset.table("rna_fusions") preserves raw strings verbatim for backwards compatibility.
    raw_table = dataset.table("rna_fusions")
    assert len(raw_table) == 3
    ptma_raw = raw_table.select(sample="T3_ont", fusion_name="PTMA--CXCR4").rows[0]
    assert ptma_raw["has_short_read"] == "False"
    assert ptma_raw["dna_sv_pair_match"] == "False"

    with pytest.raises(KeyError, match="Unknown site table"):
        dataset.table("not_a_table")

    # Serialized CLI output via cached rna_fusions table (100% offline).
    root = str(dataset.cache.root)
    assert main(["--cache", root, "--offline", "fusions", "--snapshot", "fixture", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["call_count"] == 3
    calls = {(c["sample"], c["fusion_name"]): c for c in payload["calls"]}

    t3 = calls[("T3_ont", "PTMA--CXCR4")]
    t2 = calls[("T2_ont", "FTH1--FTL")]
    assert t3["long_read_calling_status"] == "complete"
    assert t3["sample_metadata_status"] == "unresolved"
    assert t3["comparisons"]["dna_sv_pair_match"]["availability"] == "unavailable"
    assert t3["comparisons"]["dna_sv_pair_match"]["outcome"] == "unavailable"
    assert t3["comparisons"]["dna_sv_pair_match"]["matched"] is None
    assert t3["comparisons"]["dna_sv_pair_match"]["raw_value"] == "False"

    assert t2["comparisons"]["dna_sv_pair_match"]["availability"] == "available"
    assert t2["comparisons"]["dna_sv_pair_match"]["outcome"] == "no_match"
    assert t2["comparisons"]["dna_sv_pair_match"]["matched"] is False
    assert t2["comparisons"]["dna_sv_pair_match"]["raw_value"] == "False"

    # CLI --table option and text rendering work offline too.
    assert main(["--cache", root, "--offline", "fusions", "--snapshot", "fixture",
                 "--table", str(tsv_path), "--sample", "T3_ont"]) == 0
    out = capsys.readouterr().out
    assert "PTMA--CXCR4" in out
    assert "unavailable" in out
    assert "MSKCC" in out and "UCSF" in out

    # CLI --provenance-only --json works without needing any concordance table.
    assert main(["--cache", root, "--offline", "fusions", "--snapshot", "fixture",
                 "--provenance-only", "--json"]) == 0
    prov_payload = json.loads(capsys.readouterr().out)
    assert prov_payload["calls_loaded"] is False
    assert prov_payload["samples"]["T3_ont"]["collection_site"] == "MSKCC"
    assert prov_payload["samples"]["T3_ont"]["processing_provider"] == "UCSF"
    assert any(d["code"] == "ctat_page_placeholder_label" for d in prov_payload["diagnostics"])


def test_uncorrected_dataset_preserves_t3_specimen_disagreement(dataset):
    raw = Dataset.open("fixture", cache=dataset.cache, corrections=False)
    prov = fusion_sample_provenance(raw)["T3_ont"]
    assert prov.collection_site == "UCSF"  # raw uncorrected fixture value
    assert any(d["code"] == "specimen_registry_disagreement" for d in prov.inconsistencies)


def test_general_synthetic_cohort_without_osteosarc_assumptions(tmp_path):
    """Verify fusion reconciliation works on arbitrary non-Osteosarc cohorts and sample keys."""
    cohort_specs = {
        "P01_base_pb": {
            "timepoint": "Baseline",
            "specimen_id": "P01_baseline_tumor",
            "default_collection_site": "HospitalA",
            "default_collection_date": "2024-01-10",
            "processing_provider": "SeqCoreX",
            "library_label": "P01 Baseline PacBio",
            "library_date": "2024-01",
            "counterpart": "P01_base_paired",
        },
        "P01_relapse1_pb": {
            "timepoint": "Relapse_1",
            "specimen_id": "P01_rel1_tumor",
            "default_collection_site": "HospitalA",
            "default_collection_date": "2024-08-15",
            "processing_provider": "SeqCoreX",
            "library_label": "P01 Relapse 1 PacBio",
            "library_date": "2024-08",
            "counterpart": "P01_rel1_paired",
        },
        "P01_relapse2_pb": {
            "timepoint": "Relapse_2",
            "specimen_id": "P01_rel2_tumor",
            "default_collection_site": "HospitalB",
            "default_collection_date": "2025-02-01",
            "processing_provider": "SeqCoreY",
            "library_label": "P01 Relapse 2 PacBio",
            "library_date": "2025-02",
            "sample_metadata_status": "unresolved",
            "library_to_specimen_linkage": "unresolved",
            "ctat_page_claim": {"label": "HospitalA — pending", "date": None},
            "page_claim_is_placeholder": True,
            "counterpart": None,
            "fallback_inventory": {
                "short_read_rna_inputs": [
                    {"sample_id": "P01_rel2_tumor", "assay": "scrna-seq", "platform": "illumina",
                     "bulk_isofox_compatible": False},
                ],
            },
        },
    }
    prov_file = tmp_path / "cohort-fusions.json"
    prov_file.write_text(json.dumps({"schema_version": 1, "samples": cohort_specs}), encoding="utf-8")

    prov = fusion_sample_provenance(provenance_data=prov_file)
    rel2 = prov["P01_relapse2_pb"]
    assert rel2.collection_site == "HospitalB"
    assert rel2.processing_provider == "SeqCoreY"
    assert rel2.input_inventory["earlier_timepoint_dna_available"] == ["Baseline", "Relapse_1"]
    assert "Baseline, Relapse_1" in rel2.input_inventory["earlier_timepoint_dna_note"]
    assert rel2.comparison_availability["isofox"].status == "unavailable"
    assert "scrna-seq" in rel2.comparison_availability["isofox"].missing_input_reason
    assert rel2.comparison_availability["dna_sv_pair"].status == "unavailable"
    assert "Baseline/Relapse_1" in rel2.comparison_availability["dna_sv_pair"].missing_input_reason
    assert any(d["code"] == "ctat_page_placeholder_label" for d in rel2.inconsistencies)
    # Custom cohort does not inherit Osteosarc's website URLs.
    assert "ctat_lr_fusion_page" not in rel2.comparison_availability["isofox"].provenance

    rows = [
        {"sample": "P01_base_pb", "fusion_name": "KIF5B--RET", "num_lr": "12",
         "has_short_read": "True", "isofox_match": "True", "dna_sv_pair_match": "True"},
        {"sample": "P01_relapse1_pb", "fusion_name": "KIF5B--RET", "num_lr": "8",
         "has_short_read": "True", "isofox_match": "False", "dna_sv_pair_match": "False"},
        {"sample": "P01_relapse2_pb", "fusion_name": "EML4--ALK", "num_lr": "25",
         "has_short_read": "False", "isofox_match": "False", "dna_sv_pair_match": "False"},
    ]
    report = interpret_rna_fusions(rows, sample_specs=cohort_specs)
    assert "table_pins" not in report.source
    by_sample = {c.sample: c for c in report.calls}
    assert by_sample["P01_base_pb"].comparisons["isofox_match"].outcome == "matched"
    assert by_sample["P01_relapse1_pb"].comparisons["isofox_match"].outcome == "no_match"
    assert by_sample["P01_relapse2_pb"].comparisons["isofox_match"].outcome == "unavailable"
    assert by_sample["P01_relapse2_pb"].comparisons["dna_sv_pair_match"].matched is None

    summary = report.longitudinal_summary("EML4--ALK")
    assert list(summary["timepoints"]) == ["Baseline", "Relapse_1", "Relapse_2"]
    assert summary["timepoints"]["Baseline"]["fusion_sample"] == "P01_base_pb"
    assert summary["timepoints"]["Baseline"]["status"] == "no_filtered_call"
    assert summary["timepoints"]["Baseline"]["measured_zero_expression"] is False
    assert summary["timepoints"]["Relapse_2"]["fusion_sample"] == "P01_relapse2_pb"
    assert summary["timepoints"]["Relapse_2"]["status"] == "called"
    assert summary["timepoints"]["Relapse_2"]["num_lr_values"] == [25]


def test_natural_numeric_timepoint_ordering_handles_multi_digit_timepoints():
    specs = {
        "S_t10_pb": {"timepoint": "T10", "specimen_id": "S_t10", "has_bulk_short_read_rna": False,
                     "has_matched_timepoint_dna": False},
        "S_t1_pb": {"timepoint": "T1", "specimen_id": "S_t1", "has_bulk_short_read_rna": True,
                    "has_matched_timepoint_dna": True},
        "S_t4_pb": {"timepoint": "T4", "specimen_id": "S_t4", "has_bulk_short_read_rna": True,
                    "has_matched_timepoint_dna": True},
    }
    report = interpret_rna_fusions(
        [{"sample": "S_t4_pb", "fusion_name": "BCR--ABL1", "num_lr": "19", "isofox_match": "True"}],
        sample_specs=specs,
    )
    summary = report.longitudinal_summary("BCR--ABL1")
    assert list(summary["timepoints"]) == ["T1", "T4", "T10"]
    assert summary["timepoints"]["T4"]["fusion_sample"] == "S_t4_pb"
    assert summary["timepoints"]["T4"]["status"] == "called"
    assert report.samples["S_t10_pb"].input_inventory["earlier_timepoint_dna_available"] == ["T1", "T4"]
