"""Allele-balanced selection and required-record matching for the shared test data."""

import pytest

from osteosarc import IntegrityError, validate_recipe
from osteosarc.alleles import allele_window
from osteosarc.records import FixtureRecord
from osteosarc.shared import match_required, sam_span, select_allele_balanced, template_order

pysam = pytest.importorskip("pysam")

REFERENCE = "GATTACAGCTAAAAAGCGTCAGTCAGTTGACCATGGCATG"
HEADER = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="chr1", LN=1000)]))


def record(name, base, *, quality=30, start=2):
    read = pysam.AlignedSegment(HEADER)
    read.query_name, read.flag, read.reference_id, read.reference_start = name, 0, 0, start
    sequence = REFERENCE[start:7] + base + REFERENCE[8:start + 10]
    read.cigarstring, read.query_sequence = f"{len(sequence)}M", sequence
    read.query_qualities = pysam.qualitystring_to_array(chr(33 + quality) * len(sequence))
    return FixtureRecord(read, name + base)


def test_selection_is_balanced_capped_and_ordered_by_hash():
    window = allele_window("chr1", 8, "G", "T", REFERENCE, 0)
    templates = {}
    for i in range(30):
        templates[(None, f"alt{i}")] = [record(f"alt{i}", "T", quality=10 + i)]
        templates[(None, f"ref{i}")] = [record(f"ref{i}", "G")]
    templates[(None, "other")] = [record("other", "A")]
    templates[(None, "far")] = [record("far", "G", start=20)]  # doesn't reach the window
    chosen, seen = select_allele_balanced(templates, window, caps=dict(alt=3, ref=2), low_quality_alt=2)
    assert seen == dict(alt=30, ref=30, other=1, uncallable=0)
    by_class = {}
    for template, (name, reason) in chosen.items():
        by_class.setdefault(name, []).append((template, reason))
    hashed = sorted((t for t in templates if t[1].startswith("alt")), key=template_order)
    assert [t for t, why in by_class["alt"] if "hash" in why] == hashed[:3]
    # The two lowest-quality alt templates the hash order didn't already pick.
    low = sorted((t for t in hashed[3:]), key=lambda t: int(t[1][3:]))[:2]
    assert sorted(t for t, why in by_class["alt"] if "quality" in why) == sorted(low)
    assert len(by_class["ref"]) == 2 and len(by_class["other"]) == 1 and (None, "far") not in chosen


def test_required_records_match_by_sam_text_with_multiplicity():
    a, b = record("a", "T"), record("b", "G")
    duplicate = FixtureRecord(a.read, a.digest)
    counts = match_required([a, duplicate, b], [a.read.to_string()] * 2 + [b.read.to_string()])
    assert counts == {a.digest: 2, b.digest: 1}
    with pytest.raises(IntegrityError, match="required records"):
        match_required([a, b], [a.read.to_string()] * 2)
    assert sam_span(a.read.to_string()) == ("chr1", 2, 12)
    assert sam_span("q\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI") is None


def test_recipes_accept_library_fixture_targets():
    recipe = dict(schema_version=1, id="x", targets=dict(f=dict(kind="fixture", assembly="GRCh38",
                  reference=dict(source="library"), description="Isovar's six-locus fixture")),
                  sources=dict(s=dict(identity=dict(id="s"), assembly="GRCh38", sample=None, library=None,
                                      product=None)),
                  members=dict(m=dict(target="f", source="s", policy=dict(version=1, kind="exact", records={}))))
    validate_recipe(recipe)
    del recipe["targets"]["f"]["description"]
    with pytest.raises(Exception, match="description"):
        validate_recipe(recipe)


def test_fusion_templates_must_reach_every_breakend_window():
    from osteosarc.shared import select_breakend_templates
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="chr1", LN=10000), dict(SN="chr2", LN=10000)]))

    def aligned(name, contig, start, flag=0, cigar="10M"):
        read = pysam.AlignedSegment(header)
        read.query_name, read.flag, read.reference_id, read.reference_start = name, flag, contig, start
        read.cigarstring = cigar
        read.query_sequence = "A" * read.infer_query_length()
        return FixtureRecord(read, f"{name}{contig}{start}")
    templates = {
        (None, "split"): [aligned("split", 0, 100), aligned("split", 1, 500, flag=2048)],
        (None, "pair"): [aligned("pair", 0, 150, flag=65), aligned("pair", 1, 520, flag=129)],
        (None, "one-sided"): [aligned("one-sided", 0, 120)],
    }
    breakends = [("chr1", 150), ("chr2", 500)]
    chosen, joined = select_breakend_templates(templates, breakends, pad=100, cap=5)
    assert joined == 2 and set(chosen) == {(None, "split"), (None, "pair")}
    capped, _ = select_breakend_templates(templates, breakends, pad=100, cap=1)
    assert list(capped) == sorted([(None, "split"), (None, "pair")], key=template_order)[:1]

    # Breakends on one contig: reads that merely run across them, or are spliced from
    # an exon near one to an exon near the other, don't join them; a junction does.
    close = [("chr1", 1100), ("chr1", 1400)]
    ordinary = {
        (None, "spans"): [aligned("spans", 0, 1150, cigar="200M")],
        (None, "spliced"): [aligned("spliced", 0, 1150, cigar="5M200N5M")],
        (None, "intron-over-both"): [aligned("intron-over-both", 0, 900, cigar="5M700N5M")],
        (None, "deletion-elsewhere"): [aligned("deletion-elsewhere", 0, 1150, cigar="5M200D5M")],
        (None, "proper"): [aligned("proper", 0, 1100, flag=67), aligned("proper", 0, 1400, flag=131)],
    }
    junctions = {
        (None, "spliced-junction"): [aligned("spliced-junction", 0, 1050, cigar="50M300N50M")],
        (None, "deletion"): [aligned("deletion", 0, 1052, cigar="50M296D50M")],
        (None, "discordant"): [aligned("discordant", 0, 1100, flag=65), aligned("discordant", 0, 1400, flag=129)],
        (None, "supplementary"): [aligned("supplementary", 0, 1100), aligned("supplementary", 0, 1400, flag=2048)],
    }
    chosen, joined = select_breakend_templates({**ordinary, **junctions}, close, pad=100, cap=10)
    assert set(chosen) == set(junctions) and joined == 4


def test_required_reads_can_be_named_instead_of_listed():
    from osteosarc.shared import match_named, required_spans
    a, b = record("a", "T"), record("b", "G")
    assert match_named([a, b, FixtureRecord(a.read, a.digest)], {"a"}) == {a.digest: 2}
    with pytest.raises(IntegrityError, match="required reads"):
        match_named([b], {"a"})
    assert required_spans(dict(names=["a"], regions=[["chr1", 0, 50]])) == [("chr1", 0, 50)]
    assert required_spans(dict(sam=[a.read.to_string()])) == [("chr1", 2, 12)]


def test_required_files_need_sam_or_named_reads(tmp_path):
    import json

    from osteosarc.errors import SchemaError
    from osteosarc.shared import load_required
    path = tmp_path / "required.json"
    path.write_text(json.dumps(dict(consumer="x", subsets={"x/named": dict(source="s", names=["r"])})))
    with pytest.raises(SchemaError, match="names with regions"):
        load_required([path])


def test_the_record_index_finds_what_a_scan_would():
    from osteosarc.shared import RecordIndex
    records = [record(f"r{i}", "T", start=i) for i in range(0, 30, 3)]
    index = RecordIndex(records)
    for start, end in ((0, 5), (7, 9), (25, 40), (100, 200)):
        scanned = [r for r in records if r.read.reference_start < end and r.read.reference_end > start]
        assert index.overlapping("chr1", start, end) == scanned
    assert set(index.touching("chr1", 7, 9)) == {r.template for r in records if r.read.reference_start < 9}
    # Required lines match through the index as they do against the whole list.
    lines = [records[2].read.to_string(), records[5].read.to_string()]
    assert match_required(index, lines) == match_required(records, lines)


def test_every_shipped_spec_has_a_published_bundle():
    from osteosarc.cache import stable_id
    from osteosarc.shared import BUNDLES, published, read_json
    specs = sorted(BUNDLES.glob("*.spec.json"))
    assert specs
    for path in specs:
        name = path.name.removesuffix(".spec.json")
        spec = read_json(path)
        assert spec["id"] == name
        release = published(name)
        assert release["spec_sha256"] == stable_id(spec), f"rebuild {name}: its spec changed since its release"
        assert release["url"].endswith(f"/releases/download/{name}/{name}.tar.gz")
        assert len(release["sha256"]) == len(release["manifest_sha256"]) == 64 and release["size_bytes"] > 0


def test_member_names_must_be_file_names_and_unique():
    from osteosarc.shared import _add_member
    members = {}
    _add_member(members, "T2_rna.MAP2-chr2-209694768-historical", {})
    with pytest.raises(IntegrityError, match="share the name"):
        _add_member(members, "T2_rna.MAP2-chr2-209694768-historical", {})
    with pytest.raises(IntegrityError, match="Unsafe"):
        _add_member(members, "T2_rna.MAP2-chr2-209694768:historical", {})


def test_fixtures_kept_in_json_are_read_in_each_layout(tmp_path):
    import json

    from osteosarc import SchemaError
    from osteosarc.shared import _local_sam
    line = "r1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\tIIII"
    partner = "r1\t2048\tchr2\t9\t60\t4M\t*\t0\t0\tACGT\tIIII"
    (tmp_path / "f.json").write_text(json.dumps({
        "lines": [line, line], "single": line, "by_digest": {"a" * 64: line},
        # Isovar keeps each split read with its partner; field names don't matter.
        "pairs": [dict(sam=line, partner_sam=partner, read_id="r1"), dict(sam=line, partner_sam=None)],
        "lost_sam": [dict(sam=None, partner_sam=partner)],
        "records_by_digest": {"b" * 64: dict(sam=line, partner_sam=partner)},
        "other_field": [dict(read=line, id="r1")],
        "with_metadata": dict(version="1.0", source="https://example.test/x.bam", records=[line]),
        "joined": line + "\n" + partner + "\r\n", "a/b": [line], "numbers": [1, 2, None]}))
    keys = [("/lines", [line, line]), ("/single", [line]), ("/by_digest", [line]),
            ("/pairs", [line, partner, line]), ("/lost_sam", [partner]), ("/records_by_digest", [line, partner]),
            ("/other_field", [line]), ("/with_metadata", [line]), ("/joined", [line, partner]),
            ("/a~1b", [line]), ("/numbers", [])]
    for pointer, expected in keys + [("/pairs/0", [line, partner])]:
        assert _local_sam(dict(json="f.json", pointer=pointer), tmp_path) == expected, pointer
    whole = _local_sam(dict(json="f.json", pointer=""), tmp_path)
    assert whole == _local_sam(dict(json="f.json", pointer="/"), tmp_path) == _local_sam(dict(json="f.json"), tmp_path)
    assert whole == [x for _, expected in keys for x in expected]
    for pointer, where in [("/record", "/record"), ("/lines/2", "/lines/2"), ("/single/x", "/single/x"),
                           ("/a/b", "/a"), ("lines", None)]:
        with pytest.raises(SchemaError, match="nothing at " + where if where else "must start with"):
            _local_sam(dict(json="f.json", pointer=pointer), tmp_path)


def _dync1h1_bam(path, split=False):
    """A local BAM at DYNC1H1-chr14-101980529 (G>A): 3 alt and 2 ref reads, and reference context.
    With split, alt1 is split: part of it aligns on chr2 (a supplementary record, its SA tag);
    alt2's SA tag names only alignments to pass over."""
    position = 101980529
    start = position - 1 - 20
    reference = {i: "ACGT"[(i * 7) % 4] for i in range(start - 200, start + 260)}
    reference[position - 1] = "G"
    header = dict(HD={"VN": "1.6", "SO": "coordinate"},
                  SQ=[dict(SN="chr1", LN=248956422), dict(SN="chr2", LN=242193529), dict(SN="chr14", LN=107043718)])
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        if split:
            part = pysam.AlignedSegment(out.header)
            part.query_name, part.flag, part.reference_id, part.reference_start = "alt1", 2048, 1, 5000
            part.cigarstring, part.query_sequence = "40M", "ACGT" * 10
            part.query_qualities, part.mapping_quality = pysam.qualitystring_to_array("I" * 40), 60
            part.set_tag("SA", f"chr14,{start + 1},+,40M,60,0;")
            out.write(part)
            other = pysam.AlignedSegment(out.header)  # another read there, in no kept template
            other.query_name, other.flag, other.reference_id, other.reference_start = "other", 0, 1, 5000
            other.cigarstring, other.query_sequence = "40M", "ACGT" * 10
            other.query_qualities, other.mapping_quality = pysam.qualitystring_to_array("I" * 40), 60
            out.write(other)
        for name, base in [("alt1", "A"), ("alt2", "A"), ("alt3", "A"), ("ref1", "G"), ("ref2", "G")]:
            read = pysam.AlignedSegment(out.header)
            sequence = "".join(base if i == position - 1 else reference[i] for i in range(start, start + 40))
            read.query_name, read.flag, read.reference_id, read.reference_start = name, 0, 2, start
            read.cigarstring, read.query_sequence = "40M", sequence
            read.query_qualities = pysam.qualitystring_to_array("I" * 40)
            read.mapping_quality = 60
            if name == "alt1" and split:
                read.set_tag("SA", "chr2,5001,+,40M,60,0;")
            if name == "alt2" and split:  # mapping quality 0, a contig the BAM lacks, malformed
                read.set_tag("SA", "chr1,9001,+,40M,0,0;chrUn_x,10,+,40M,60,0;chr1,0,+,40M,60,0;")
            if name == "alt3":  # its mate didn't align and has no position, as STAR writes it
                read.flag, read.next_reference_id, read.next_reference_start = 1 | 8 | 64, -1, -1
            out.write(read)
        mate = pysam.AlignedSegment(out.header)
        mate.query_name, mate.flag, mate.reference_id, mate.reference_start = "alt3", 1 | 4 | 128, -1, -1
        mate.query_sequence, mate.query_qualities = "ACGT" * 10, pysam.qualitystring_to_array("I" * 40)
        out.write(mate)
    pysam.index(str(path))
    return lambda contig, lo, hi, assembly, **kwargs: "".join(reference.get(i, "N") for i in range(lo, hi))


def test_a_bundle_is_made_from_variants_and_files_and_read_back(dataset, tmp_path, monkeypatch):
    import json
    import shutil

    import osteosarc.shared as shared
    from osteosarc import bundle_file, extract_reads, inspect_alignment, list_bundle
    from osteosarc.records import record_multiset
    if shutil.which("samtools") is None:
        pytest.skip("samtools required")
    local = tmp_path / "rna.bam"
    monkeypatch.setattr(shared, "reference_sequence", _dync1h1_bam(local))
    # The snapshot's BAM, read from the local copy.
    monkeypatch.setattr(dataset, "inspect_alignment", lambda file, **kw: inspect_alignment(str(local), cache=dataset.cache))
    monkeypatch.setattr(dataset, "extract_reads", lambda file, regions, **kw: extract_reads(
        str(local), regions, cache=dataset.cache, fetch_pairs=kw.get("fetch_pairs", False),
        unplaced_mates=kw.get("unplaced_mates", True)))
    key = "rna-seq/reprocessed/BG003082/BG003082.Aligned.sortedByCoord.out.md.bam"
    folder = dataset.make_bundle(tmp_path / "dync1h1", variants=["DYNC1H1-chr14-101980529"], files=[key])
    # Mates with no position are left out, the slow part of reading a remote RNA-seq BAM.
    (source,) = json.loads((folder / "recipe.json").read_text())["sources"].values()
    assert source["acquisition"]["unplaced_mates"] is False
    # Any snapshot will do that lists the BAM unchanged, as its size and modification time pin it.
    from osteosarc import SchemaError, generate_bundle
    recipe = json.loads((folder / "recipe.json").read_text())
    for entry in recipe["sources"].values():
        entry["snapshot_id"] = "0" * 64
    again = generate_bundle(recipe, tmp_path / "again", dataset=dataset)
    assert again["members"] == json.loads((folder / "manifest.json").read_text())["members"]
    (entry,) = recipe["sources"].values()
    entry["identity"]["size"] += 1
    with pytest.raises(IntegrityError, match=r"another BAM for source .* \(its size changed\)"):
        generate_bundle(recipe, tmp_path / "changed", dataset=dataset)
    # Without them, only the snapshot it was made from will do.
    entry["identity"] = dict(key=key)
    with pytest.raises(IntegrityError, match="pins no size and modification time"):
        generate_bundle(recipe, tmp_path / "unpinned", dataset=dataset)
    entry["snapshot_id"] = None
    with pytest.raises(IntegrityError, match="pins no size and modification time"):
        generate_bundle(recipe, tmp_path / "unpinned", dataset=dataset)
    entry["snapshot_id"] = dataset.id
    generate_bundle(recipe, tmp_path / "pinned", dataset=dataset)
    # Without a snapshot, a BAM on the web needs its index named.
    entry["identity"] = dict(url=dataset.file(key).url)
    with pytest.raises(SchemaError, match="names no index"):
        generate_bundle(recipe, tmp_path / "direct")
    member = "BG003082.Aligned.sortedByCoord.out.md.DYNC1H1-chr14-101980529"
    assert list(list_bundle(folder)) == [member]
    # A test reads the member as a local, read-only BAM, exported once and then reused offline.
    bam = bundle_file(folder, member, cache=tmp_path / "cache")
    assert sum(record_multiset(bam).values()) == 5 and not bam.stat().st_mode & 0o222  # not alt3's mate
    every = dataset.make_bundle(tmp_path / "every", variants=["DYNC1H1-chr14-101980529"], files=[key],
                                unplaced_mates=True)
    assert sum(record_multiset(bundle_file(every, member, cache=tmp_path / "cache")).values()) == 6
    assert bundle_file(folder, member, cache=tmp_path / "cache", offline=True) == bam
    with pytest.raises(KeyError, match="did you mean"):
        bundle_file(folder, member[:-1], cache=tmp_path / "cache")
    with pytest.raises(FileExistsError, match="new folder"):
        dataset.make_bundle(folder, variants=["DYNC1H1-chr14-101980529"], files=[key])


def test_a_bundle_spec_says_what_it_needs(dataset):
    from osteosarc.shared import bundle_spec
    key = "rna-seq/reprocessed/BG003082/BG003082.Aligned.sortedByCoord.out.md.bam"
    spec = bundle_spec(dataset, "mine", variants=dataset.variants(ids=["DYNC1H1-chr14-101980529"]),
                       files=dataset.file(key), svs="SV0461", caps=dict(alt=3))
    assert spec["targets"]["ids"] == ["DYNC1H1-chr14-101980529"]
    assert spec["targets"]["structural"] == [dict(name="SV0461", label="sv", **{"from": {"sv_candidates": "SV0461"}})]
    assert spec["sources"] == dict(all_targets=[dataset.file(key).url], structural=[dataset.file(key).url],
                                   observed=False)
    assert spec["selection"]["caps"]["alt"] == 3 and spec["selection"]["caps"]["ref"] == 10
    assert spec["selection"]["unplaced_mates"] is False
    assert bundle_spec(dataset, "x", variants=["DYNC1H1-chr14-101980529"], files=[key],
                       unplaced_mates=True)["selection"]["unplaced_mates"] is True
    assert bundle_spec(dataset, "x", svs=["GABBR1-SLC29A1"], files=[key])["targets"]["structural"][0]["from"] == {
        "panel": "sv-regressions-v2", "id": "GABBR1-SLC29A1"}
    with pytest.raises(ValueError, match="did you mean DYNC1H1-chr14-101980529"):
        bundle_spec(dataset, "x", variants=["DYNC1H1-chr14-101980528"], files=[key])
    with pytest.raises(ValueError, match="No SV"):
        bundle_spec(dataset, "x", svs=["SV9999"], files=[key])
    with pytest.raises(ValueError, match="variants"):
        bundle_spec(dataset, "x", files=[key])
    with pytest.raises(ValueError, match="BAMs"):
        bundle_spec(dataset, "x", variants=["DYNC1H1-chr14-101980529"])


def test_the_cli_makes_a_bundle_from_a_sample_and_variants(dataset, tmp_path, monkeypatch, capsys):
    import json

    import osteosarc.cli as cli
    import osteosarc.shared as shared
    made, opened = {}, []

    def make_bundle(data, to, **kwargs):
        made.update(kwargs, to=to)
        raise shared.OfflineError("stop here")

    def open_snapshot(args, cache, online):
        opened.append(args.snapshot)
        return dataset
    monkeypatch.setattr(shared, "make_bundle", make_bundle)
    monkeypatch.setattr(cli, "open_snapshot", open_snapshot)
    # A sample ID stands for its indexed BAMs, and may come after an option.
    assert cli.main(["--offline", "test-data", "make", str(tmp_path / "b"), "--variant", "DYNC1H1-chr14-101980529",
                     "T2_tumor", "--sv", "SV0461"]) == 1
    assert "stop here" in capsys.readouterr().err
    assert made["variants"] == ["DYNC1H1-chr14-101980529"] and made["svs"] == ["SV0461"]
    assert [f.key for f in made["files"]] == ["rna-seq/reprocessed/SARC0277/SARC0277.Aligned.sortedByCoord.out.md.bam"]
    # Fast with no options; --unplaced-mates keeps mates with no position.
    assert made["unplaced_mates"] is False
    cli.main(["--offline", "test-data", "make", str(tmp_path / "b"), "--variant", "DYNC1H1-chr14-101980529",
              "T2_tumor", "--unplaced-mates"])
    assert made["unplaced_mates"] is True
    # A recipe's BAMs are found through --snapshot, else its own snapshot if it's here (by
    # ID), else the newest; a recipe that reads no BAM opens none.
    import osteosarc.bundles as bundles
    from osteosarc import Dataset

    def generate_bundle(recipe, output, **kwargs):
        raise shared.OfflineError("stop here")
    monkeypatch.setattr(bundles, "generate_bundle", generate_bundle)
    recipe = tmp_path / "recipe.json"

    def make(snapshot_id, policy=None, *options):
        recipe.write_text(json.dumps(dict(
            schema_version=1, id="x", snapshot=dict(name="2026-01-01", id=snapshot_id),
            targets=dict(t=dict(kind="fixture", assembly="GRCh38", reference={"source": "test"}, description="t")),
            sources=dict(rna=dict(identity=dict(key="x.bam"), assembly="GRCh38", sample=None, library=None,
                                  product=None)),
            members=dict(m=dict(target="t", source="rna", policy=policy or dict(version=1, kind="empty"))))))
        opened.clear()
        code = cli.main(["--offline", "--cache", str(dataset.cache.root), "test-data", "make",
                         str(tmp_path / "c"), "--recipe", str(recipe), *options])
        assert code == 1 and "stop here" in capsys.readouterr().err
        return opened
    assert make(dataset.id) == [dataset.id]
    assert make("a" * 64) == [None]
    assert make(None) == [None]
    (row,) = [row for row in Dataset.snapshots(cache=dataset.cache) if row["id"] == dataset.id]
    recipe.write_text(recipe.read_text().replace('"2026-01-01"', json.dumps(row["name"])))
    opened.clear()
    cli.main(["--offline", "--cache", str(dataset.cache.root), "test-data", "make", str(tmp_path / "c"),
              "--recipe", str(recipe)])
    assert opened == [dataset.id]  # a recipe with only a name: that snapshot, if it's here
    capsys.readouterr()
    # Opened by its full ID, not taken as a name or date.
    assert Dataset.open(name=dataset.id, cache=dataset.cache, offline=True).id == dataset.id
    assert make(dataset.id, None, "--snapshot", "other") == ["other"]
    assert make(dataset.id, dict(version=1, kind="omitted", reason="none here")) == []
    # A malformed recipe is reported, not a traceback.
    recipe.write_text(json.dumps(dict(schema_version=1, id="x", targets={}, sources={"rna": {"identity": None}},
                                      members={})))
    assert cli.main(["--offline", "test-data", "make", str(tmp_path / "c"), "--recipe", str(recipe)]) == 1
    assert "requires identity" in capsys.readouterr().err


def test_making_a_bundle_fails_early_and_clearly(dataset, tmp_path, monkeypatch):
    import shutil

    import osteosarc.shared as shared
    from osteosarc import inspect_alignment
    if shutil.which("samtools") is None:
        pytest.skip("samtools required")
    key = "rna-seq/reprocessed/BG003082/BG003082.Aligned.sortedByCoord.out.md.bam"
    # A BAM on another genome build can't hold reads for a GRCh38 variant: an error, before any reads.
    grch37 = tmp_path / "grch37.bam"
    header = dict(HD={"VN": "1.6"}, SQ=[dict(SN="1", LN=249250621), dict(SN="2", LN=243199373)])
    with pysam.AlignmentFile(str(grch37), "wb", header=header):
        pass
    pysam.index(str(grch37))
    monkeypatch.setattr(shared, "reference_sequence", _dync1h1_bam(tmp_path / "unused.bam"))
    monkeypatch.setattr(dataset, "inspect_alignment", lambda f, **kw: inspect_alignment(str(grch37), cache=dataset.cache))
    monkeypatch.setattr(dataset, "extract_reads", lambda *a, **kw: pytest.fail("streamed reads for nothing"))
    with pytest.warns(UserWarning, match="skip .*genome build"):
        with pytest.raises(ValueError, match="No BAM given can hold reads for DYNC1H1-chr14-101980529"):
            dataset.make_bundle(tmp_path / "b", variants=["DYNC1H1-chr14-101980529"], files=[key])
    assert not (tmp_path / "b").exists()
    with pytest.raises(ValueError, match="SV0021 has no two resolved breakends"):
        dataset.make_bundle(tmp_path / "b", svs=["SV0021"], files=[key])
    with pytest.raises(ValueError, match="Unknown caps"):
        dataset.make_bundle(tmp_path / "b", variants=["DYNC1H1-chr14-101980529"], files=[key], caps=dict(alts=3))
    with pytest.raises(ValueError, match="whole numbers"):
        dataset.make_bundle(tmp_path / "b", variants=["DYNC1H1-chr14-101980529"], files=[key], caps=dict(alt=-1))
    # A sample ID works in Python as on the command line.
    spec = shared.bundle_spec(dataset, "x", variants=["DYNC1H1-chr14-101980529"], files="T2_tumor")
    assert spec["sources"]["all_targets"] == [dataset.file(
        "rna-seq/reprocessed/SARC0277/SARC0277.Aligned.sortedByCoord.out.md.bam").url]


def test_selecting_from_windows_matches_selecting_from_every_record(tmp_path):
    import random

    from osteosarc import Region
    from osteosarc.alleles import AlleleWindow
    from osteosarc.records import read_records
    from osteosarc.shared import DEFAULT_CAPS, RecordIndex, _select_source, _source_index
    rng = random.Random(7)
    reference = {c: "".join(rng.choice("ACGT") for _ in range(20000)) for c in ("chr1", "chr2")}
    variant = 5000
    alt = next(b for b in "ACGT" if b != reference["chr1"][variant])
    header = dict(HD={"VN": "1.6", "SO": "unsorted"}, RG=[dict(ID="a"), dict(ID="b")],
                  SQ=[dict(SN="chr1", LN=20000), dict(SN="chr2", LN=20000)])
    unsorted = tmp_path / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        def add(name, flag, contig, start, mate=None, rg="a", copies=1, tags=(), cigar="50M"):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.flag = name, flag
            sequence = reference[contig][start:start + 50] if contig else "ACGT" * 12 + "AC"
            if contig == "chr1" and start <= variant < start + 50 and rng.random() < 0.4:
                sequence = sequence[:variant - start] + alt + sequence[variant - start + 1:]
            read.query_sequence = sequence
            read.query_qualities = pysam.qualitystring_to_array("".join(rng.choice("#5?I") for _ in range(50)))
            if contig:
                read.reference_id, read.reference_start = ("chr1", "chr2").index(contig), start
                read.cigarstring, read.mapping_quality = (cigar, 60) if not flag & 4 else (None, 0)
            if mate:
                read.next_reference_id, read.next_reference_start = ("chr1", "chr2").index(mate[0]), mate[1]
            read.set_tag("RG", rg)
            for tag, value in tags:
                read.set_tag(tag, value)
            for _ in range(copies):
                out.write(read)
        for i in range(300):  # pairs over the variant, some with mates far away or duplicated
            start = rng.randrange(4700, 5200)
            mate = rng.choice([("chr1", start + rng.randrange(100, 400)), ("chr1", 15000), ("chr2", 3000)])
            proper = mate[1] < 6000 and mate[0] == "chr1"
            add(f"v{i}", 1 | 64 | (2 if proper else 0), "chr1", start, mate, copies=1 + (i % 50 == 0))
            add(f"v{i}", 1 | 128 | (2 if proper else 0), *mate, mate=("chr1", start))
        add("v1", 0, "chr1", 5000, rg="b")  # the same name in another read group
        # Where the index and a fetch could disagree: at the window's edges, an unmapped
        # mate placed beside its read, soft clips alone, and a splice across the window.
        add("edge-before", 0, "chr1", variant - 51)
        add("edge-after", 0, "chr1", variant + 2)
        add("placed", 1 | 64 | 8, "chr1", variant - 10, ("chr1", variant - 10))
        add("placed", 1 | 128 | 4, "chr1", variant - 10, ("chr1", variant - 10))
        add("clipped", 0, "chr1", variant, cigar="50S")
        add("spliced", 0, "chr1", variant - 100, cigar="20M300N30M")
        for i in range(40):  # split and discordant reads joining chr1:12000 and chr2:8000
            start = rng.randrange(11600, 12300)
            add(f"s{i}", 1 | 64, "chr1", start, ("chr2", 8000 + i), tags=[("SA", "chr2,8001,+,50M,60,0;")] * (i % 2))
            add(f"s{i}", 1 | 128, "chr2", 8000 + i, mate=("chr1", start))
            if i % 3 == 0:
                add(f"s{i}", 64 | 2048, "chr2", 7900 + i)
        for i in range(500):  # elsewhere
            add(f"b{i}", 0, rng.choice(["chr1", "chr2"]), rng.randrange(0, 3000) if i % 2 else rng.randrange(16000, 19000))
        add("orphan", 4, None, -1)
    path = tmp_path / "source.bam"
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    everything = RecordIndex(read_records(path))
    near = [r for r in everything.records if r.read.query_name.startswith("b") and r.read.reference_name == "chr1"
            and r.read.reference_start < 3000][:6]
    far = next(r for r in everything.records if r.read.reference_name == "chr2" and r.read.reference_start == 3000)
    plan = dict(label="source", covered=["v"], sv_covered=["sv"], pad=1000,
                variant_regions={"v": Region("chr1", variant - 1, variant + 2, "GRCh38")},
                breakend_regions={"sv": [Region("chr1", 11000, 13000, "GRCh38"), Region("chr2", 7000, 9000, "GRCh38")]},
                mine={"lines": dict(sam=[r.read.to_string() for r in near[:3]] + [next(
                          r.read.to_string() for r in everything.records if r.read.query_name == "orphan")]),
                      "named": dict(names=[near[3].read.query_name], regions=[["chr1", 0, 3000]]),
                      # Pinned records needn't lie in their regions, spelled as they may be.
                      "pinned": dict(records={r.digest: 1 for r in near[4:] + [far]}, regions=[["1", 0, 3000]])})
    windows = {"v": AlleleWindow("chr1", variant, variant + 1, reference["chr1"][variant], alt)}

    def select(index):
        return _select_source(plan, index, windows, {}, DEFAULT_CAPS, 2, 25)
    members, fixtures, problems = select(everything)
    assert select(_source_index(path, plan, windows)) == (members, fixtures, problems)
    assert not problems and len(fixtures) == 3
    assert members["source.v"]["observed"]["alt"] > DEFAULT_CAPS["alt"]
    assert members["source.sv"]["observed"]["joined"] > 25
    assert len(_source_index(path, plan, windows).records) < len(everything.records) / 2


def test_kept_templates_keep_their_split_alignments_when_the_spec_asks(dataset, tmp_path, monkeypatch):
    import shutil

    import osteosarc.shared as shared
    from osteosarc import count_reads, extract_reads, generate_bundle, inspect_alignment
    from osteosarc.records import record_multiset
    from osteosarc.shared import build_shared_recipe, bundle_spec
    if shutil.which("samtools") is None:
        pytest.skip("samtools required")
    local = tmp_path / "rna.bam"
    monkeypatch.setattr(shared, "reference_sequence", _dync1h1_bam(local, split=True))
    monkeypatch.setattr(dataset, "inspect_alignment", lambda file, **kw: inspect_alignment(str(local), cache=dataset.cache))
    monkeypatch.setattr(dataset, "extract_reads", lambda file, regions, **kw: extract_reads(
        str(local), regions, cache=dataset.cache, fetch_pairs=kw.get("fetch_pairs", False),
        unplaced_mates=kw.get("unplaced_mates", True), max_records=kw.get("max_records")))
    monkeypatch.setattr(dataset, "count_reads", lambda file, regions, **kw: count_reads(
        str(local), regions, cache=dataset.cache, max_records=kw.get("max_records")))
    key = "rna-seq/reprocessed/BG003082/BG003082.Aligned.sortedByCoord.out.md.bam"
    spec = bundle_spec(dataset, "split", variants=["DYNC1H1-chr14-101980529"], files=[key])
    plain = build_shared_recipe(spec, dataset, required={}, log=lambda text: None)
    spec["selection"]["supplementary"] = True
    logged = []
    split = build_shared_recipe(spec, dataset, required={}, log=logged.append)
    with monkeypatch.context() as context:
        context.setattr(dataset, "count_reads", dataset.extract_reads)
        legacy = build_shared_recipe(spec, dataset, required={}, log=lambda text: None)
    assert split == legacy  # counting-only changes storage, not the frozen recipe
    (source,) = split["sources"].values()
    assert split["selection"]["supplementary"] and "supplementary" not in plain["selection"]
    # The region reaches the alignment's first base, which is enough to read it, so a rebuild reads it too.
    assert [r for r in source["regions"] if r["contig"] != "chr14"] == [
        dict(contig="chr2", start=5000, end=5001, assembly="GRCh38")]
    assert ("with split alignments in 1 more region; passed over 3 split alignments (1 malformed, "
            "1 on contigs this BAM lacks, 1 with mapping quality 0)") in "\n".join(logged)
    (before,), (after,) = plain["members"].values(), split["members"].values()
    assert len(after["policy"]["records"]) == len(before["policy"]["records"]) + 1
    folder = generate_bundle(split, tmp_path / "bundle", dataset=dataset)
    assert sum(record_multiset(tmp_path / "bundle" / folder["sources"][next(iter(folder["sources"]))]["bam"]).values()) \
        == sum(after["policy"]["records"].values())
    # A split alignment in a pileup is left out: reading it would cost more than it's worth.
    monkeypatch.setattr(shared, "SPLIT_DEPTH", 1)
    logged.clear()
    crowded = build_shared_recipe(spec, dataset, required={}, log=logged.append)
    assert crowded["sources"] == plain["sources"] and crowded["members"] == plain["members"]
    assert "left out 1 region of split alignments in a pileup" in "\n".join(logged)
    # A new spec may raise the cap without changing the behavior of published specs.
    spec["selection"]["split_depth"] = 1_000_000
    expanded = build_shared_recipe(spec, dataset, required={}, log=lambda text: None)
    assert expanded["members"] == split["members"] and expanded["sources"] == split["sources"]
    assert expanded["selection"]["split_depth"] == 1_000_000
    checkpoints = tmp_path / "selections"
    saved = build_shared_recipe(spec, dataset, required={}, log=lambda text: None, checkpoint=checkpoints)
    with monkeypatch.context() as context:
        context.setattr(dataset, "extract_reads", lambda *a, **kw: pytest.fail("repeated completed selection"))
        assert build_shared_recipe(spec, dataset, required={}, log=lambda text: None, checkpoint=checkpoints) == saved
    import json
    checkpoint_path, = checkpoints.glob("*.json")
    state = json.loads(checkpoint_path.read_text())
    state["result"]["records"] += 1
    checkpoint_path.write_text(json.dumps(state))
    with pytest.raises(IntegrityError, match="Invalid source-selection checkpoint"):
        build_shared_recipe(spec, dataset, required={}, log=lambda text: None, checkpoint=checkpoints)
    for value in (0, -1, True, 1.5, "1000000"):
        spec["selection"]["split_depth"] = value
        with pytest.raises(shared.SchemaError, match="positive integer"):
            build_shared_recipe(spec, dataset, required={}, log=lambda text: None)
    spec["selection"]["split_depth"] = 1_000_000
    spec["selection"]["split_regions"] = 0
    with pytest.raises(shared.SchemaError, match="split_regions"):
        build_shared_recipe(spec, dataset, required={}, log=lambda text: None)


def test_sv_targets_keep_their_retained_sides_and_inserted_sequence():
    from osteosarc.shared import BUNDLES, read_json, structural_targets
    targets, _, _ = structural_targets(read_json(BUNDLES / "openvax-v2.spec.json"))
    dlg5 = targets["DLG5-deletion"]
    assert [(e["position"], e["retained_side"]) for e in dlg5["breakends"]] == [(77850914, "left"), (77930460, "right")]
    assert dlg5["inserted_sequence"] == "CTTCTCTGAAATGATGCTTCTCCA"
    # From the spec, the SV panel and the SV candidates alike.
    for name in ("ATP5MG--KMT2A", "SV0055", "KLF15--PPIAP72"):
        assert all(e["retained_side"] in ("left", "right") for e in targets[name]["breakends"])


def test_a_source_keeps_mates_with_no_position_only_where_a_librarys_records_may_need_them():
    from osteosarc.shared import _needs_unplaced
    placed = "r1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t*"
    lost = "r1\t69\t*\t0\t0\t*\t=\t100\t0\tACGTACGTAC\t*"
    assert not _needs_unplaced(dict(sam=[placed]))
    assert _needs_unplaced(dict(sam=[placed, lost]))
    assert _needs_unplaced(dict(names=["r1"]))  # a named read's mate could be anywhere
    assert _needs_unplaced(dict(records={"a" * 64: 1}))  # unless its bundle said otherwise
    assert not _needs_unplaced(dict(records={"a" * 64: 1}, unplaced_mates=False))


def test_a_sam_line_that_covers_no_reference_bases_still_has_a_one_base_span():
    assert sam_span("r\t0\tchr1\t100\t60\t40S\t*\t0\t0\t" + "A" * 40 + "\t*") == ("chr1", 99, 100)
    assert sam_span("r\t0\tchr1\t100\t60\t*\t*\t0\t0\t*\t*") == ("chr1", 99, 100)
    assert sam_span("r\t0\tchr1\t100\t60\t5S10M2D3M\t*\t0\t0\t" + "A" * 18 + "\t*") == ("chr1", 99, 114)


def test_openvax_v3_release_record_matches_spec_digest():
    from osteosarc.cache import stable_id
    from osteosarc.shared import BUNDLES, published, read_json

    spec = read_json(BUNDLES / "openvax-v3.spec.json")
    release = published("openvax-v3")
    assert spec["id"] == "openvax-v3"
    assert release["spec_sha256"] == stable_id(spec)
    assert release["url"].endswith("/openvax-v3/openvax-v3.tar.gz")
    assert len(release["sha256"]) == 64 and len(release["manifest_sha256"]) == 64
