"""Offline regression tests for snapshot-pinned VCF variant-source inventory (#120)."""

from __future__ import annotations

import gzip
import io
import json

import pytest

from osteosarc import (
    File,
    Files,
    IntegrityError,
    build_variant_source_inventory,
    load_reviewed_assignments,
    load_variant_source_inventory,
    parse_vcf_header,
    read_vcf_header_lines,
    scan_vcf_sources,
)
from osteosarc.cache import stable_id
from osteosarc.cli import main
from osteosarc.models import SampleClaim
from osteosarc.urls import BUCKET


def _vcf_file(key, *, claims=(), size=1024, modified=1780000000):
    url = BUCKET + key
    return File(stable_id(url), key, url, "variants", "vcf", size=size, modified=modified, claims=claims)


def _header(*meta_lines, samples=()):
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        cols.append("FORMAT")
        cols.extend(samples)
    return "\n".join(["##fileformat=VCFv4.2", *meta_lines, "\t".join(cols)]) + "\n"


def test_reviewed_assignments_cover_all_eight_documented_normal_columns():
    data = load_reviewed_assignments()
    assert data["schema_version"] == 1
    assert data["reference_snapshot_id"] == "2f1ad541f104b680ba0ee0652603216bc40c16b1486ab837a79dd4944d640084"
    cols = data["sample_columns"]
    expected = {
        "SG.WES.BG.2022_SG_WES_BG_2022_Normal_DNA": ("T0_blood", "bostongene-2023-01-27-draw"),
        "ss_normal_bg22": ("T0_blood", "bostongene-2023-01-27-draw"),
        "ss_normal_bg24": ("T0_blood", "bostongene-2023-01-27-draw"),
        "SG.WGS_SG.WGS.UCLA.2024.06.06.normal": ("T1_blood", "ucla-2024-06-06-normal-library"),
        "normal-ucla": ("T1_blood", "ucla-2024-06-06-normal-library"),
        "IPISRC044_normal_ucla": ("T1_blood", "ucla-2024-06-06-normal-library"),
        "SG.WGS.01_NP_WGS_Normal_DNA": ("blood_2024-06-11", "personalis-2024-06-11-normal-library"),
        "normal-personalis": ("blood_2024-06-11", "personalis-2024-06-11-normal-library"),
    }
    assert set(cols) == set(expected)
    for col, (specimen, group) in expected.items():
        assert cols[col]["specimen_id"] == specimen
        assert cols[col]["biological_normal_group"] == group
        assert cols[col]["role_in_vcf"] == "normal"


def test_exact_sample_columns_never_infer_from_capitalization_or_normal_dna_suffix():
    # Every one of these looks "normal-like" by naive heuristics or case-folding,
    # and MUST remain explicitly unresolved.
    f_trap = _vcf_file(
        "vendor/example/mystery_Normal_DNA.vcf.gz",
        claims=(SampleClaim("data_page", "example / normal", tissue="blood", provider="BostonGene"),),
    )
    headers = {
        f_trap.id: _header(
            "##source=Mutect2",
            "##normal_sample=FAKE_Normal_DNA",
            "##tumor_sample=FAKE_Tumor_DNA",
            samples=("FAKE_Normal_DNA", "SS_NORMAL_BG22", "normal_ucla", "FAKE_Tumor_DNA"),
        ),
    }
    inv = build_variant_source_inventory(Files([f_trap]), snapshot_id="snap-1", headers=headers)
    rec = inv[f_trap.id]

    assert rec.header_status == "inspected"
    assert rec.caller == "mutect2"
    assert rec.variant_scope == "somatic"
    assert rec.reference_confidence_scope == "variant_only"
    assert rec.sample_columns == ("FAKE_Normal_DNA", "SS_NORMAL_BG22", "normal_ucla", "FAKE_Tumor_DNA")
    assert all(s.assignment_status == "unresolved" for s in rec.samples)
    assert all(s.specimen_id is None and s.biological_normal_group is None for s in rec.samples)
    assert all(s.basis == "unresolved" for s in rec.samples)
    assert rec.has_normal_column is False
    # Source assertions (both VCF header assertions and published File.claims) are preserved.
    assert rec.samples[0].source_assertions["header_role_assertion"] == "normal_sample"
    assert rec.samples[3].source_assertions["header_role_assertion"] == "tumor_sample"
    assert rec.samples[0].source_assertions["file_claims"][0]["provider"] == "BostonGene"
    assert len(rec.source_claims) == 1


def test_inventory_covers_sample_variants_somatic_with_normal_gvcf_annotated_and_processing_copies():
    # 1. BostonGene 2022 & 2024 normal re-delivery (same 2023-01-27 blood draw, NOT independent!)
    bg22_strelka = _vcf_file("genomics/bg22/strelka.somatic.snvs.vcf.gz")
    bg22_mutect = _vcf_file("sarek22/mutect2/ss_tumor_vs_ss_normal_bg22.vcf.gz")
    bg24_mutect = _vcf_file("sarek24/mutect2/ss_tumor_vs_ss_normal_bg24.vcf.gz")
    bg24_annotated = _vcf_file("sarek24/mutect2/ss_tumor_vs_ss_normal_bg24.vep.vcf.gz")
    bg24_copy = _vcf_file("archive/copy/ss_tumor_vs_ss_normal_bg24.vcf.gz")

    # 2. UCLA 2024-06-06 normal reprocessed across DRAGEN gVCF, DRAGEN called VCF, and oncoanalyser SAGE somatic VCF
    ucla_gvcf = _vcf_file("kamil/basespace/ucla_T1/normal-ucla.hard-filtered.gvcf.gz")
    ucla_called = _vcf_file("kamil/basespace/ucla_T1/normal-ucla.hard-filtered.vcf.gz")
    ucla_sage_t2 = _vcf_file("kamil/oncoanalyser/IPISRC044_T2_ucla/sage/IPISRC044_T2.sage.somatic.vcf.gz")
    ucla_wgs_orig = _vcf_file("vendor/ucla/SG.WGS.UCLA.2024.06.06.normal.vcf.gz")

    # 3. Personalis normal across original WGS & DRAGEN somatic VCF
    pers_orig = _vcf_file("vendor/personalis/SG.WGS.01_NP_WGS_Normal_DNA.g.vcf.gz")
    pers_dragen = _vcf_file("kamil/basespace/personalis/normal-personalis_tumor-personalis-T0.somatic.vcf.gz")

    files = Files([
        bg22_strelka, bg22_mutect, bg24_mutect, bg24_annotated, bg24_copy,
        ucla_gvcf, ucla_called, ucla_sage_t2, ucla_wgs_orig,
        pers_orig, pers_dragen,
    ])

    headers = {
        bg22_strelka.id: _header(
            "##source=strelka",
            samples=("SG.WES.BG.2022_SG_WES_BG_2022_Normal_DNA", "SG.WES.BG.2022_Tumor_DNA"),
        ),
        bg22_mutect.id: _header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##normal_sample=ss_normal_bg22",
            "##tumor_sample=ss_tumor_bg22",
            samples=("ss_normal_bg22", "ss_tumor_bg22"),
        ),
        bg24_mutect.id: _header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##normal_sample=ss_normal_bg24",
            "##tumor_sample=ss_tumor_bg24",
            samples=("ss_normal_bg24", "ss_tumor_bg24"),
        ),
        bg24_annotated.id: _header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##VEP=v112 --input_file ss_tumor_vs_ss_normal_bg24.vcf.gz",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence\">",
            "##normal_sample=ss_normal_bg24",
            "##tumor_sample=ss_tumor_bg24",
            samples=("ss_normal_bg24", "ss_tumor_bg24"),
        ),
        bg24_copy.id: _header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##normal_sample=ss_normal_bg24",
            "##tumor_sample=ss_tumor_bg24",
            samples=("ss_normal_bg24", "ss_tumor_bg24"),
        ),
        ucla_gvcf.id: _header(
            "##DRAGENCommandLine=<ID=dragen,CommandLineOptions=\"--emit-ref-confidence GVCF\">",
            "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele\">",
            "##GVCFBlock0-1=minGQ=0(inclusive),maxGQ=1(exclusive)",
            samples=("normal-ucla",),
        ),
        ucla_called.id: _header(
            "##DRAGENCommandLine=<ID=dragen>",
            samples=("normal-ucla",),
        ),
        ucla_sage_t2.id: _header(
            "##sageVersion=3.4",
            "##INFO=<ID=PAVE_TI,Number=.,Type=String,Description=\"PAVE\">",
            samples=("IPISRC044_normal_ucla", "IPISRC044_tumor_T2_ucla"),
        ),
        ucla_wgs_orig.id: _header(
            "##GATKCommandLine.HaplotypeCaller=<ID=HaplotypeCaller>",
            samples=("SG.WGS_SG.WGS.UCLA.2024.06.06.normal",),
        ),
        pers_orig.id: _header(
            "##GATKCommandLine.HaplotypeCaller=<ID=HaplotypeCaller,CommandLineOptions=\"-ERC GVCF\">",
            "##ALT=<ID=NON_REF,Description=\"Non-ref\">",
            samples=("SG.WGS.01_NP_WGS_Normal_DNA",),
        ),
        pers_dragen.id: _header(
            "##DRAGENCommandLine=<ID=dragen>",
            "##normal_sample=normal-personalis",
            "##tumor_sample=tumor-personalis-T0",
            samples=("normal-personalis", "tumor-personalis-T0"),
        ),
    }

    copy_sha = "a" * 64
    inv = build_variant_source_inventory(
        files,
        snapshot_id="2f1ad541f104b680ba0ee0652603216bc40c16b1486ab837a79dd4944d640084",
        snapshot_name="2026-10-07",
        headers=headers,
        content_digests={bg24_mutect.id: copy_sha, bg24_copy.id: copy_sha},
    )

    # All 11 files carry resolved normal columns across Strelka, Mutect2, DRAGEN, SAGE, HaplotypeCaller.
    normal_sources = inv.normal_evidence_sources()
    assert len(normal_sources) == 11
    assert {r.caller for r in normal_sources} == {"strelka", "mutect2", "dragen", "sage", "haplotypecaller"}

    # gVCFs vs variant-only VCFs are explicitly distinguished.
    gvcfs = inv.select(reference_confidence_scope="gvcf")
    assert {r.file_id for r in gvcfs} == {ucla_gvcf.id, pers_orig.id}
    assert inv[ucla_called.id].reference_confidence_scope == "variant_only"
    assert any(
        rel.relationship_type == "gvcf_to_called_vcf" and rel.related_file_id == ucla_called.id
        for rel in inv[ucla_gvcf.id].relationships
    )

    # Somatic products containing normal columns are included by default and can be filtered.
    assert inv[bg22_mutect.id].variant_scope == "somatic"
    assert inv[ucla_sage_t2.id].variant_scope == "somatic"
    assert inv[pers_dragen.id].variant_scope == "somatic"
    assert inv[ucla_sage_t2.id].unresolved_columns == ("IPISRC044_tumor_T2_ucla",)
    germline_only_normals = inv.normal_evidence_sources(include_somatic_with_normal=False)
    assert ucla_gvcf.id in {r.file_id for r in germline_only_normals}
    assert bg22_mutect.id not in {r.file_id for r in germline_only_normals}

    # Annotated copies are explicitly flagged and linked to their unannotated source.
    ann = inv[bg24_annotated.id]
    assert ann.is_annotated is True
    assert ann.annotators == ("VEP",)
    assert any(
        rel.relationship_type == "annotated_copy"
        and rel.related_file_id == bg24_mutect.id
        and rel.independent_evidence is False
        for rel in ann.relationships
    )
    assert bg24_annotated.id not in {r.file_id for r in inv.normal_evidence_sources(include_annotated=False)}

    # Exact processing copies are linked by content digest and flagged non-independent.
    assert any(
        rel.relationship_type == "processing_copy"
        and rel.related_file_id == bg24_mutect.id
        and rel.independent_evidence is False
        for rel in inv[bg24_copy.id].relationships
    )
    assert bg24_copy.id not in {r.file_id for r in inv.normal_evidence_sources(include_processing_copies=False)}

    # BostonGene 2022 & 2024 normals share the same biological_normal_group (NOT independent specimens!).
    bg_group = inv.select(biological_normal_group="bostongene-2023-01-27-draw")
    assert {r.file_id for r in bg_group} == {
        bg22_strelka.id, bg22_mutect.id, bg24_mutect.id, bg24_annotated.id, bg24_copy.id,
    }
    assert any(
        rel.relationship_type == "redelivered_normal_draw"
        and rel.related_file_id == bg22_mutect.id
        and rel.independent_evidence is False
        for rel in inv[bg24_mutect.id].relationships
    )

    # UCLA normal products share the same reprocessed normal library group.
    ucla_group = inv.select(biological_normal_group="ucla-2024-06-06-normal-library")
    assert {r.file_id for r in ucla_group} == {ucla_gvcf.id, ucla_called.id, ucla_sage_t2.id, ucla_wgs_orig.id}
    assert any(
        rel.relationship_type == "reprocessed_normal_library"
        and rel.related_file_id == ucla_gvcf.id
        and rel.independent_evidence is False
        for rel in inv[ucla_sage_t2.id].relationships
    )

    # Coverage summary counts the 3 distinct biological normal groups rather than 11 independent normals.
    cov = inv.coverage()
    assert cov["total_variant_files"] == 11
    assert cov["normal_evidence_files"] == 11
    assert cov["biological_normal_groups"] == [
        "bostongene-2023-01-27-draw",
        "personalis-2024-06-11-normal-library",
        "ucla-2024-06-06-normal-library",
    ]


def test_snapshot_pinning_and_header_consistency_reject_mismatches():
    f = _vcf_file("kamil/basespace/ucla_T1/normal-ucla.gvcf.gz")
    reviewed = {
        "schema_version": 1,
        "snapshot_id": "expected-snap",
        "sources": [{
            "file_id": f.id,
            "key": f.key,
            "caller": "dragen",
            "reference_confidence_scope": "gvcf",
            "sample_columns": ["normal-ucla"],
        }],
    }
    inv = build_variant_source_inventory(Files([f]), snapshot_id="expected-snap", reviewed_inventory=reviewed)
    assert inv[f.id].header_status == "reviewed"
    assert inv[f.id].samples[0].specimen_id == "T1_blood"

    with pytest.raises(IntegrityError, match="pinned to snapshot"):
        build_variant_source_inventory(Files([f]), snapshot_id="other-snap", reviewed_inventory=reviewed)

    wrong_key = json.loads(json.dumps(reviewed))
    wrong_key["sources"][0]["key"] = "wrong/key.vcf.gz"
    with pytest.raises(IntegrityError, match="key mismatch"):
        build_variant_source_inventory(Files([f]), snapshot_id="expected-snap", reviewed_inventory=wrong_key)

    with pytest.raises(IntegrityError, match="differ from reviewed inventory"):
        build_variant_source_inventory(
            Files([f]),
            snapshot_id="expected-snap",
            reviewed_inventory=reviewed,
            headers={f.id: _header(samples=("different-sample",))},
        )


def test_read_vcf_header_lines_supports_plain_and_gzipped_vcfs_without_reading_body(tmp_path):
    content = _header("##source=strelka", samples=("ss_normal_bg22", "ss_tumor_bg22")) + "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    plain = tmp_path / "test.vcf"
    plain.write_text(content, encoding="utf-8")
    gz = tmp_path / "test.vcf.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as handle:
        handle.write(content)

    for path in (plain, gz):
        lines = read_vcf_header_lines(path)
        assert lines[-1].startswith("#CHROM\t")
        assert not any(line.startswith("chr1") for line in lines)
        parsed = parse_vcf_header(lines)
        assert parsed.caller == "strelka"
        assert parsed.sample_columns == ("ss_normal_bg22", "ss_tumor_bg22")


def test_dataset_and_cli_variant_sources_roundtrip(dataset, tmp_path, monkeypatch, capsys):
    vcf1 = _vcf_file("kamil/basespace/ucla_T1/normal-ucla.gvcf.gz")
    vcf2 = _vcf_file("sarek24/mutect2/ss_normal_bg24.vcf.gz")
    vcf3 = _vcf_file("vendor/other/unreviewed.vcf.gz")

    # Import a real local gzipped VCF into cache for vcf1 so Dataset.variant_sources reads its header offline.
    local_gvcf = tmp_path / "normal-ucla.gvcf.gz"
    with gzip.open(local_gvcf, "wt", encoding="utf-8") as handle:
        handle.write(_header(
            "##DRAGENCommandLine=<ID=dragen,CommandLineOptions=\"--emit-ref-confidence GVCF\">",
            "##ALT=<ID=NON_REF,Description=\"Non-ref\">",
            samples=("normal-ucla",),
        ))
    vcf1 = File(
        vcf1.id, vcf1.key, vcf1.url, "variants", "vcf",
        size=local_gvcf.stat().st_size, modified=vcf1.modified,
    )
    dataset.cache.import_file(local_gvcf, vcf1.url)

    augmented = Files([*dataset.files, vcf1, vcf2, vcf3], source=dataset.files.source)
    monkeypatch.setattr(dataset, "files", augmented)

    inv = dataset.variant_sources(
        headers={
            vcf2.id: _header(
                "##GATKCommandLine.Mutect2=<ID=Mutect2>",
                "##normal_sample=ss_normal_bg24",
                samples=("ss_normal_bg24", "ss_tumor_bg24"),
            ),
            vcf3.id: _header(samples=("UNREVIEWED_Normal_DNA",)),
        },
    )
    assert inv.snapshot_id == dataset.id
    assert inv[vcf1.id].header_status == "inspected"
    assert inv[vcf1.id].reference_confidence_scope == "gvcf"
    assert inv[vcf1.id].samples[0].specimen_id == "T1_blood"
    assert inv[vcf2.id].samples[0].specimen_id == "T0_blood"
    assert inv[vcf3.id].samples[0].assignment_status == "unresolved"

    # Write a snapshot-pinned inventory JSON and verify CLI consumes it cleanly.
    inv_path = tmp_path / "reviewed-inventory.json"
    inv_path.write_text(json.dumps(inv.to_dict(), indent=2), encoding="utf-8")

    # Patch Dataset.open in cli to return our monkeypatched dataset so CLI sees the 3 VCFs.
    monkeypatch.setattr("osteosarc.dataset.Dataset.open", lambda *a, **kw: dataset)
    root = str(dataset.cache.root)

    assert main(["--cache", root, "--offline", "variant-sources", "--inventory", str(inv_path),
                 "--normal-only", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["snapshot_id"] == dataset.id
    assert {s["file_id"] for s in payload["sources"]} == {vcf1.id, vcf2.id}

    assert main(["--cache", root, "--offline", "variant-sources", "--inventory", str(inv_path),
                 "--unresolved-only", "--json"]) == 0
    unresolved_payload = json.loads(capsys.readouterr().out)
    assert {s["file_id"] for s in unresolved_payload["sources"]} == {vcf2.id, vcf3.id}

    assert main(["--cache", root, "--offline", "variant-sources", "--inventory", str(inv_path)]) == 0
    text = capsys.readouterr().out
    assert "Variant sources (3 files" in text
    assert "bostongene-2023-01-27-draw" in text
    assert "ucla-2024-06-06-normal-library" in text


def test_read_vcf_header_lines_accepts_text_and_binary_streams():
    content = _header("##source=Mutect2", samples=("PAT_N", "PAT_T")) + "chr1\t10\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    text_stream = io.StringIO(content)
    plain_bytes = io.BytesIO(content.encode("utf-8"))
    gz_bytes = io.BytesIO(gzip.compress(content.encode("utf-8")))

    for stream in (text_stream, plain_bytes, gz_bytes):
        lines = read_vcf_header_lines(stream)
        assert lines[-1].startswith("#CHROM\t")
        assert not any(line.startswith("chr1") for line in lines)
        assert parse_vcf_header(lines).sample_columns == ("PAT_N", "PAT_T")
        assert not stream.closed


def test_scan_vcf_sources_directory_and_cli_write_inventory_roundtrip(dataset, tmp_path, monkeypatch, capsys):
    vcf_dir = tmp_path / "cohort_vcfs"
    (vcf_dir / "run1").mkdir(parents=True)
    (vcf_dir / "run2").mkdir(parents=True)
    (vcf_dir / "archive").mkdir(parents=True)
    (vcf_dir / "misc").mkdir(parents=True)

    # 1. Companion gVCF + called VCF (gzipped) with sibling .tbi index.
    gvcf_path = vcf_dir / "run1" / "pat01.hard-filtered.gvcf.gz"
    with gzip.open(gvcf_path, "wt", encoding="utf-8") as h:
        h.write(_header(
            '##DRAGENCommandLine=<ID=dragen,CommandLineOptions="--emit-ref-confidence GVCF">',
            "##ALT=<ID=NON_REF,Description=\"Non-ref\">",
            samples=("PAT01_NORMAL",),
        ) + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT\t0/0\n")
    called_path = vcf_dir / "run1" / "pat01.hard-filtered.vcf.gz"
    with gzip.open(called_path, "wt", encoding="utf-8") as h:
        h.write(_header("##DRAGENCommandLine=<ID=dragen>", samples=("PAT01_NORMAL",))
                + "chr1\t50\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n")
    (vcf_dir / "run1" / "pat01.hard-filtered.vcf.gz.tbi").write_bytes(b"fake-tbi")

    # 2. Plain somatic+normal VCF, VEP-annotated copy, and byte-identical processing copy.
    somatic_text = (
        _header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##normal_sample=PAT01_NORMAL",
            "##tumor_sample=PAT01_TUMOR",
            samples=("PAT01_NORMAL", "PAT01_TUMOR"),
        )
        + "chr7\t55249071\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    )
    somatic_path = vcf_dir / "run2" / "pat01_somatic.vcf"
    somatic_path.write_text(somatic_text, encoding="utf-8")
    copy_path = vcf_dir / "archive" / "pat01_somatic_copy.vcf"
    copy_path.write_text(somatic_text, encoding="utf-8")

    ann_path = vcf_dir / "run2" / "pat01_somatic.vep.vcf.gz"
    with gzip.open(ann_path, "wt", encoding="utf-8") as h:
        h.write(_header(
            "##GATKCommandLine.Mutect2=<ID=Mutect2>",
            "##VEP=v112 --input_file pat01_somatic.vcf",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence\">",
            "##normal_sample=PAT01_NORMAL",
            "##tumor_sample=PAT01_TUMOR",
            samples=("PAT01_NORMAL", "PAT01_TUMOR"),
        ))
    # Non-VCF file must be ignored.
    (vcf_dir / "misc" / "README.txt").write_text("ignore me\n", encoding="utf-8")

    # Standalone scan with NO assignments leaves every column explicitly unresolved.
    unassigned = scan_vcf_sources(vcf_dir, compute_digests=True)
    assert len(unassigned) == 5
    assert unassigned["run1/pat01.hard-filtered.vcf.gz"].index_urls
    assert unassigned["run1/pat01.hard-filtered.gvcf.gz"].reference_confidence_scope == "gvcf"
    assert unassigned.coverage()["resolved_sample_columns"] == 0
    assert unassigned.coverage()["unresolved_sample_columns"] == 8
    assert any(r.relationship_type == "gvcf_to_called_vcf" for r in unassigned["run1/pat01.hard-filtered.gvcf.gz"].relationships)
    assert any(r.relationship_type == "annotated_copy" for r in unassigned["run2/pat01_somatic.vep.vcf.gz"].relationships)
    assert any(r.relationship_type == "processing_copy" for r in unassigned["archive/pat01_somatic_copy.vcf"].relationships)

    # Custom cohort assignments resolve PAT01_NORMAL without touching Osteosarc's registry.
    custom_assignments = {
        "schema_version": 1,
        "inventory_scope": "cohort_reviewed_normals",
        "biological_normal_groups": {
            "pat01-blood-2025": {
                "specimen_id": "PAT01_blood",
                "relationship_type": "reprocessed_normal_library",
                "interpretation": "Single PAT01 germline draw shared across callers.",
            },
        },
        "sample_columns": {
            "PAT01_NORMAL": {
                "specimen_id": "PAT01_blood",
                "biological_normal_group": "pat01-blood-2025",
                "tissue": "blood",
                "role_in_vcf": "normal",
            },
        },
    }
    assignments_path = tmp_path / "cohort-assignments.json"
    assignments_path.write_text(json.dumps(custom_assignments), encoding="utf-8")

    # CLI --scan + --compute-digests + --assignments + --write-inventory works standalone (no snapshot!).
    out_inv = tmp_path / "scanned-inventory.json"
    empty_cache = str(tmp_path / "empty-cache")
    assert main([
        "--cache", empty_cache, "--offline", "variant-sources",
        "--scan", str(vcf_dir),
        "--compute-digests",
        "--assignments", str(assignments_path),
        "--write-inventory", str(out_inv),
        "--json",
    ]) == 0
    cli_payload = json.loads(capsys.readouterr().out)
    loaded = load_variant_source_inventory(out_inv)
    assert loaded == cli_payload
    assert loaded["coverage"]["total_variant_files"] == 5
    assert loaded["coverage"]["normal_evidence_files"] == 5
    assert loaded["coverage"]["biological_normal_groups"] == ["pat01-blood-2025"]
    assert loaded["coverage"]["resolved_sample_columns"] == 5
    assert loaded["coverage"]["unresolved_sample_columns"] == 3  # PAT01_TUMOR across 3 somatic VCFs

    # Snapshot-pinned scan matches keys to Dataset.files and round-trips through Dataset.variant_sources().
    mirror_file = _vcf_file("run1/pat01.hard-filtered.gvcf.gz")
    augmented = Files([*dataset.files, mirror_file], source=dataset.files.source)
    monkeypatch.setattr(dataset, "files", augmented)
    monkeypatch.setattr("osteosarc.dataset.Dataset.open", lambda *a, **kw: dataset)

    pinned_out = tmp_path / "pinned-inventory.json"
    assert main([
        "--cache", str(dataset.cache.root), "--offline", "variant-sources",
        "--snapshot", "fixture",
        "--scan", str(vcf_dir),
        "--assignments", str(assignments_path),
        "--write-inventory", str(pinned_out),
    ]) == 0
    capsys.readouterr()

    roundtrip = dataset.variant_sources(reviewed_inventory=pinned_out, assignments=custom_assignments)
    assert roundtrip.snapshot_id == dataset.id
    assert roundtrip[mirror_file.id].header_status == "reviewed"
    assert roundtrip[mirror_file.id].reference_confidence_scope == "gvcf"
    assert roundtrip[mirror_file.id].samples[0].specimen_id == "PAT01_blood"
