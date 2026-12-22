"""Independent SAMtools oracle. Invoked explicitly in the cli-parity job."""

import subprocess

import pysam
import pytest

from osteosarc import ReadFilter, Region, count_reads, extract_reads
from osteosarc.records import record_multiset

pytest_plugins = ("test_alignment_inventory_time", "test_reads")


def compare(tmp_path, source, index, region, *, flags=(), **options):
    # Supply the CLI arguments separately from the extraction receipt.
    bed = tmp_path / "oracle.bed"
    bed.write_text(f"{region.contig}\t{region.start}\t{region.end}\n")
    oracle = tmp_path / "oracle.bam"
    subprocess.run(["samtools", "view", "--no-PG", "-b", "-M", "-X", "-L", bed,
                    "-o", oracle, *flags, source, index], check=True, timeout=30)
    expected = record_multiset(oracle)
    assert expected
    for limit in (None, sum(expected.values())):
        kwargs = dict(cache=tmp_path / "cache", index=index, max_records=limit, timeout=30, **options)
        if not options.get("fetch_pairs"):
            assert count_reads(source, [region], **kwargs).records == sum(expected.values())
        result = extract_reads(source, [region], **kwargs)
        assert record_multiset(result.path) == expected
        with pysam.AlignmentFile(oracle) as original, result.open() as extracted:
            assert extracted.header.to_dict() == original.header.to_dict()
            assert extracted.has_index()


@pytest.mark.parametrize("filtered", [False, True])
def test_bam(bam, tmp_path, filtered):
    index = (tmp_path / "input.bam.bai").rename(tmp_path / "custom.bai")
    barcodes = tmp_path / "barcodes"
    barcodes.write_text("A\n")
    names = tmp_path / "names"
    names.write_text("repeated\nsecondary\n")
    flags = ("-q", "15", "-F", "256", "-N", names, "-D", f"CB:{barcodes}")
    filters = ReadFilter(min_mapq=15, exclude_flags=256, query_names=["repeated", "secondary"], barcodes="A")
    compare(tmp_path, bam, index, Region("chr1", 100, 160, "GRCh38"),
            flags=flags if filtered else (), filters=filters if filtered else None)


def test_cram(cram_pair, tmp_path):
    cram, reference = cram_pair
    compare(tmp_path, cram, str(cram) + ".crai", Region("decoy", 100, 140, "GRCh38"),
            flags=("-T", reference), reference=reference)


def test_mates(paired_bam, tmp_path):
    compare(tmp_path, paired_bam, str(paired_bam) + ".bai", Region("chr1", 100, 160, "GRCh38"),
            flags=("--fetch-pairs",), fetch_pairs=True)


def test_http(distant_reads, tmp_path):
    url, index, state, region = distant_reads
    compare(tmp_path, url, index, region)
    assert any(offset > 0 for offset in state["offsets"])
