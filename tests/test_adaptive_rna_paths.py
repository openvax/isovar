"""Only actual original placements can move the ends of an RNA path."""

from pathlib import Path
from types import SimpleNamespace
import gzip
import json

import pysam
import pytest
from varcode import ExonBoundary, parse_symbolic_alt, transcript_product
from pyensembl import cached_release

from isovar import (ReadCollector, SVSearchBudget, assess_sv_rna_junction,
                    reconcile_sv_rna_hypotheses, reconstruct_cpx_rna)
from isovar.dna import reverse_complement_dna
from isovar.sample_manifest import PooledAlignmentFiles
from tests.test_cpx_rna import A, B, INTERNAL, Exon, LEFT, RIGHT, transcript
from tests.test_pooled_deletions import RecordingBam, deletion_pair, write_library
from tests.test_sv_rna import aligned, record, write_bam


def four_exons(strand="+"):
    contexts = []
    for name in ("tx1", "tx2"):
        tx = transcript(name, strand)
        chain = [Exon(21, 60), LEFT, RIGHT, Exon(701, 740)]
        tx.start, tx.end = 21, 740
        seq = A + "G"*22 + "C"*22 + A + B + "G"*22 + B + "C"*22
        tx.sequence = seq if strand == "+" else reverse_complement_dna(seq)
        tx.exon_intervals = chain if strand == "+" else chain[::-1]
        first, second, third, fourth = tx.exon_intervals

        def edge(exon, number, upstream):
            if upstream == (strand == "+"):
                return ExonBoundary(exon, number, exon.end, "left")
            return ExonBoundary(exon, number, exon.start, "right")

        contexts.append(SimpleNamespace(
            transcript=tx,
            upstream_boundaries=(edge(second, 2, True), edge(first, 1, True)),
            downstream_boundaries=(edge(third, 3, False), edge(fourth, 4, False))))
    return SimpleNamespace(sv_type="CPX", contig="1", start=205, end=254, junctions=(),
                           exon_contexts=lambda: contexts)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_move_either_anchor_retain_ordinary_cryptic_and_unknown_bases(tmp_path, strand):
    reads = [record("ordinary", "1", 122, "18M360N18M", A+B),
             record("down", "1", 122, "18M560N18M", A+B),
             record("unknown", "1", 122, "18M3I560N18M", A+"GCC"+B),
             record("up", "1", 42, "18M440N18M", A+B),
             record("cryptic", "1", 122, "18M160N30M170N18M", A+INTERNAL+B)]
    with pysam.AlignmentFile(write_bam(tmp_path / "paths.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, four_exons(strand), record_id="r1")
        assert result["acquisition"]["queries"] == 4  # identical models share intervals
        assert result["budget"]["read_groups"] == len(reads)
        assert len(result["paths"]) == 5
        paths = {p["spanning_fragment_ids"][0][1]: p for p in result["paths"]}
        assert set(paths) == {"ordinary", "down", "unknown", "up", "cryptic"}
        for name, path in paths.items():
            assert path["spanning_fragments"] == 1
            assert path["transcript_ids"] == ["tx1", "tx2"]
            pair = {"down": (2, 4), "unknown": (2, 4), "up": (1, 3)}.get(name, (2, 3))
            if strand == "-":
                pair = 5-pair[1], 5-pair[0]
            assert all((a["upstream_exon"], a["downstream_exon"]) == pair for a in path["anchors"])
        assert len(paths["cryptic"]["blocks"]) == 3
        assert paths["unknown"]["unplaced_intervals"] == [(18, 21)]
        assert paths["ordinary"]["reference_status"] == "exact_match"
        assert paths["unknown"]["sequence"] == (A+"GCC"+B if strand == "+" else reverse_complement_dna(A+"GCC"+B))
        assert paths["down"]["junctions"][0]["kinds"] == ["N"]
        assert reconstruct_cpx_rna(bam, four_exons(strand), max_queries=1)["status"] == "unassessed"
        limited = reconstruct_cpx_rna(bam, four_exons(strand), max_paths=1)
        assert limited["status"] == "flanks_connected" and limited["search_status"] == "unassessed"
        assert "path_limit" in limited["limitations"]
    replay = reconcile_sv_rna_hypotheses(json.loads(json.dumps(result)))
    assert replay["event_provenance"]["record_id"] == "r1"
    assert len(replay["observed_paths"]) == 5 and not replay["somatic_causation_proven"]
    assert all(len(row["fragment_ids"]) == 1 for row in replay["evidence"])
    for row in replay["evidence"]:
        assert row["compatible_hypothesis_ids"] == ["rna:" + row["path_ids"][0]]
    assert replay["budget"] == result["budget"]
    assert replay["search_status"] == "complete"


def test_overlap_extensions_move_anchor_without_fabricating_witnesses(tmp_path):
    reads = [record("a", "1", 122, "18M160N30M", A+INTERNAL),
             record("b", "1", 300, "30M370N18M", INTERNAL+B)]
    with pysam.AlignmentFile(write_bam(tmp_path / "assembly.bam", reads)) as bam:
        path, = reconstruct_cpx_rna(bam, four_exons())["paths"]
    assert path["spanning_fragment_ids"] == [] and path["spanning_fragments"] == 0
    assert path["assembly_fragment_ids"] == [["a", "a"], ["a", "b"]]
    assert path["sequence"] == A+INTERNAL+B
    assert path["anchors"][0]["downstream_exon"] == 4
    assert not path["protein_candidates"]


def test_unanticipated_partner_requires_actual_supplementary_alignment(tmp_path):
    placements = [("1", p, "+") for p in range(122, 140)] + [("2", p, "-") for p in range(500, 518)]
    records = aligned("split", A+B, placements)
    with pysam.AlignmentFile(write_bam(tmp_path / "hint.bam", records[:1])) as bam:
        assert not reconstruct_cpx_rna(bam, four_exons())["paths"]
    path_x = write_bam(tmp_path / "split_x.bam", records)
    path_y = write_bam(tmp_path / "split_y.bam", records)
    with pysam.AlignmentFile(path_x) as first, pysam.AlignmentFile(path_y) as second:
        pool = PooledAlignmentFiles("sample", [("x", first), ("y", second)])
        result = reconstruct_cpx_rna(pool, four_exons())
        assert len(result["acquisition"]["hop_queries"]) == 1
        product, = result["paths"]
    assert product["blocks"][-1][2:] == ("2", 500, 518, "-")
    assert product["spanning_fragments"] == 2
    assert product["spanning_fragment_ids"] == [[("x", "a"), "split"], [("y", "a"), "split"]]
    assert product["reference_status"] == "unassessed"
    replay = reconcile_sv_rna_hypotheses(json.loads(json.dumps(result)))
    assert len(replay["evidence"][0]["fragment_ids"]) == 2


@pytest.mark.parametrize("gap", ["D", "N"])
def test_equivalent_megabase_deletions_skip_the_interior(tmp_path, gap):
    span = 2_630_382
    literal, symbolic, sequence = deletion_pair(span)
    source = write_library(tmp_path / "long.bam", span, sequence, gap=gap, interior=2000)
    with pysam.AlignmentFile(source) as bam:
        recorded = RecordingBam(bam)
        a, b = [reconstruct_cpx_rna(recorded, v) for v in (literal, symbolic)]
    assert a["paths"] == b["paths"] and a["paths"]
    assert recorded.scanned <= 12
    assert all(end < 12000 or start > span - 12000 for _, start, end in recorded.queries)
    assert all(p["spanning_fragments"] == 3 for p in a["paths"])
    if gap == "N":
        assert all(j["relation"] == "splice_ambiguous_event_junction" for p in a["paths"] for j in p["junctions"])


def test_hypothetical_vps13b_exon_skip_from_observation_to_comparison(tmp_path):
    # Two synthetic reads against real GRCh38 exon coordinates. No claim of expression.
    variant = parse_symbolic_alt("8", 99034445, "N", "<DEL/INV>", {"END": 99034464}, genome=87)
    tx = cached_release(87).transcript_by_id("ENST00000357162")
    skipped = transcript_product(tx, skip_exons=[3])
    seq = skipped.cdna_sequence[234:282]
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="chr8", LN=145138636)]))
    records = []
    for name in ("one", "two"):
        read = pysam.AlignedSegment(header)
        read.query_name, read.reference_id, read.reference_start = name, 0, 99013935-24
        read.cigarstring = "24M82376N24M"
        read.query_sequence, read.query_qualities, read.mapping_quality = seq, [30]*48, 60
        records.append(read)
    with pysam.AlignmentFile(write_bam(tmp_path / "vps.bam", records, header)) as bam:
        result = reconstruct_cpx_rna(bam, variant, min_anchor_bases=24, record_id="7619")
    path, = result["paths"]
    assert path["spanning_fragments"] == 2 and path["sequence"] == seq
    assert any(a["transcript_id"] == tx.id and a["downstream_exon"] == 4 for a in path["anchors"])
    comparison = reconcile_sv_rna_hypotheses(result, products=[skipped], normals=[tx])
    observed, = comparison["product_comparison"]["paths"]
    assert observed["matches"][0]["intervals"] == [[234, 282]]
    reading = next(r for r in observed["readings"] if r["coding_start"] == 0)
    assert reading["difference"]["novel_junctions"] == (24,)
    assert not reading["difference"]["novel_residues"]
    assert sum(p["status"] == "novel" for p in reading["difference"]["peptides"]) == 7


def test_extension_deadline_keeps_direct_evidence_and_marks_search_incomplete(tmp_path, monkeypatch):
    from isovar import cpx_rna, sv_rna_collection

    now = 0
    extend = cpx_rna.extend_path_both_directions

    def late_extension(*args, **kwargs):
        nonlocal now
        now += 2
        return extend(*args, **kwargs)

    monkeypatch.setattr(sv_rna_collection, "monotonic", lambda: now)
    monkeypatch.setattr(cpx_rna, "extend_path_both_directions", late_extension)
    reads = [record("direct", "1", 122, "18M560N18M", A+B),
             record("seed", "1", 122, "18M160N30M", A+INTERNAL)]
    with pysam.AlignmentFile(write_bam(tmp_path / "timeout.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, four_exons(), timeout_seconds=1)
    assert result["status"] == "flanks_connected" and result["search_status"] == "unassessed"
    assert "timeout" in result["limitations"]
    path, = result["paths"]
    assert path["spanning_fragment_ids"] == [["a", "direct"]]
    assert path["reference_status"] == "unassessed" and not path["protein_candidates"]


def test_colo829_kinnex_keeps_four_original_witnesses_without_assigning_frame(tmp_path):
    data = Path(__file__).parent / "data" / "colo829_whole_run"
    source = data / "SMAFI23EHXSO.sv3-splice.bam"
    index = str(tmp_path / "reads.bai")
    pysam.index("-o", index, str(source))
    variant = parse_symbolic_alt("chr1", 224595102, "N", "<DEL>", {"END": 224598323},
                                 genome=87, convert_ucsc_contig_names=True)
    with pysam.AlignmentFile(source, index_filename=index) as bam:
        result = reconstruct_cpx_rna(
            bam, variant, read_collector=ReadCollector(use_soft_clipped_bases=True),
            record_id="COLO829_SOMATIC_SV3_DEL", sample_id="COLO829", source="SMAFI23EHXSO")
    path, = result["paths"]
    assert {name.split("/")[1] for _, name in path["spanning_fragment_ids"]} == {
        "36836605", "133366050", "159716678", "231344363"}
    assert not path["protein_candidates"] and path["event_linkage"] == "unresolved"

    # The regional Illumina realignment has different placements from the
    # full STAR CRAM. Assess only its own original alignments here.
    with gzip.open(data / "ensembl87_cnih3_models.json.gz") as f:
        models = json.load(f)["models"]
    with pysam.AlignmentFile(data / "SRR8615617.cnih3_source_candidates.grch38.bam") as bam:
        check = assess_sv_rna_junction(
            result, bam, models, source="regional", path_id=path["path_id"], junction_index=1,
            query_interval=(0, 55), budget=SVSearchBudget(flank=1000, max_scanned_records=5000),
            read_collector=ReadCollector(use_soft_clipped_bases=True))
    assert check["source"] == "regional" and check["path_source"] == "SMAFI23EHXSO"
    assert check["reference_match_ids"] == []
    assert check["clipped_fragments"] == 4 and check["quality_clipped_fragments"] == 3
    assert check["compatible_clip_fragments"] == 1
    witness, = [w for w in check["witnesses"] if w["compatible_clip"]]
    assert witness["query_name"] == "SRR8615617.101713327" and witness["soft_clipped_bases"] == 36
    assert check["exact_placement_fragments"] == check["both_anchor_fragments"] == 0


def test_kinnex_adaptive_sv3_one_scan_per_original_record(tmp_path):
    source = Path(__file__).parent / "data/colo829_whole_run/SMAFI23EHXSO.sv3-splice.bam"
    index = str(tmp_path / "subset.bai")
    pysam.index("-o", index, str(source))
    variant = parse_symbolic_alt("chr1", 224595102, "N", "<DEL>", {"END": 224598323},
                                 genome=87, convert_ucsc_contig_names=True)
    with pysam.AlignmentFile(source, index_filename=index) as bam:
        traced = RecordingBam(bam)
        result = reconstruct_cpx_rna(traced, variant, read_collector=ReadCollector(use_soft_clipped_bases=True),
                                     max_scanned_records=5, max_read_groups=5, max_query_bases=19034)
    assert result["search_status"] == "complete"
    assert result["acquisition"]["queries"] > 1
    assert len(traced.queries) == 1 and traced.scanned == result["budget"]["scanned_records"] == 5
    assert result["budget"]["read_groups"] == 5 and result["budget"]["query_bases"] == 19034
    joined, = result["paths"]
    assert joined["sequence"] == "ATTTGCCCTGTTGTCAGGCCTATAGTAGAACTTCTTTTGGAGTTGCTTCTTATGG"
    assert {name.split("/")[1] for _, name in joined["spanning_fragment_ids"]} == {
        "36836605", "133366050", "159716678", "231344363"}


@pytest.mark.parametrize("direct_name,other", [("aaa", "zzz"), ("zzz", "aaa")])
def test_direct_join_precedes_ordinary_splices_regardless_of_names(tmp_path, direct_name, other):
    literal, symbolic, sequence = deletion_pair(5000)
    reads = [record(f"{other}{i}", "1", 1000, "24M5100N21M", sequence) for i in range(8)]
    reads += [record(f"{direct_name}{i}", "1", 1000, "24M5000N21M", sequence) for i in range(2)]
    with pysam.AlignmentFile(write_bam(tmp_path / "competition.bam", reads)) as bam:
        for variant in (literal, symbolic):
            full = reconstruct_cpx_rna(bam, variant)
            assert full["search_status"] == "complete"
            assert sorted(p["spanning_fragments"] for p in full["paths"]) == [2, 8]
            for options, reason in [({"max_paths": 1}, "path_limit"),
                                    ({"max_query_bases": 90}, "query_base_limit"),
                                    ({"max_read_groups": 2}, "read_group_limit")]:
                result = reconstruct_cpx_rna(bam, variant, **options)
                assert result["status"] == "flanks_connected" and result["search_status"] == "unassessed"
                assert reason in result["limitations"]
                joined, = result["paths"]
                assert joined["spanning_fragment_ids"] == [["a", f"{direct_name}{i}"] for i in range(2)]
                assert joined["junctions"][0]["relation"] == "splice_ambiguous_event_junction"
                assert joined["event_linkage"] == "unresolved"
                if reason != "path_limit":
                    assert result["budget"]["query_bases"] == 90


@pytest.mark.parametrize("hint", ["mate", "SA"])
def test_unfinished_link_never_contributes_part_of_a_fragment(tmp_path, hint):
    _, variant, sequence = deletion_pair(5000)
    linked = record("linked", "1", 1000, "24M5000N21M", sequence, flag=65 if hint == "mate" else 0)
    if hint == "mate":
        linked.next_reference_id, linked.next_reference_start = 1, 4000
    else:
        linked.set_tag("SA", "2,4001,+,20M,60,0;")
    reads = [linked, record("linked", "1", 1000, "24M5000N21M", sequence, group="b")]
    reads += [record(f"noise{i}", "2", 4000, "20M", "A" * 20) for i in range(100)]
    with pysam.AlignmentFile(write_bam(tmp_path / "remote.bam", reads)) as bam:
        full = reconstruct_cpx_rna(bam, variant)
        assert full["paths"][0]["spanning_fragments"] == 2
        for cap in (dict(max_scanned_records=10), dict(max_queries=len(full["acquisition"]["region_queries"]))):
            result = reconstruct_cpx_rna(bam, variant, max_path_matches=10, **cap)
            assert result["acquisition"]["unassessed_link_fragments"] == 1
            assert not result["acquisition"]["hop_queries"][-1]["complete"]
            assert result["search_status"] == "unassessed"
            assert "path_matches_unassessed" in result["limitations"]
            joined, = result["paths"]
            assert joined["spanning_fragment_ids"] == [["b", "linked"]]
            assert "exact_matches" not in joined
        early = reconstruct_cpx_rna(bam, variant, max_scanned_records=1)
        assert early["status"] == "unassessed" and not early["paths"]


def test_dense_local_groups_follow_event_links_before_unrelated_targets(tmp_path):
    _, variant, sequence = deletion_pair(5000)
    direct = record("direct", "1", 1000, "24M5000N21M", sequence, flag=65)
    direct.next_reference_id, direct.next_reference_start = 1, 8000
    mate = record("direct", "2", 8000, "20M", "C" * 20, flag=129)
    mate.next_reference_id, mate.next_reference_start = 0, 1000
    unrelated = record("other", "1", 950, "20M", "C" * 20)
    unrelated.set_tag("SA", "2,2001,+,20M,60,0;")
    reads = [direct, mate, unrelated] + [record(f"noise{i}", "2", 2000, "20M", "A" * 20) for i in range(100)]
    with pysam.AlignmentFile(write_bam(tmp_path / "priority.bam", reads)) as bam:
        traced = RecordingBam(bam)
        result = reconstruct_cpx_rna(traced, variant, max_query_bases=45, max_scanned_records=5)
    assert result["search_status"] == "unassessed" and "query_base_limit" in result["limitations"]
    assert result["paths"][0]["spanning_fragment_ids"] == [["a", "direct"]]
    assert [(a, b) for c, a, b in traced.queries if c == "2"] == [(8000, 8001)]
    assert result["acquisition"]["unassessed_link_fragments"] == 1


def test_kinnex_direct_path_survives_budget_without_a_complete_match_table(tmp_path):
    source = Path(__file__).parent / "data/colo829_whole_run/SMAFI23EHXSO.sv3-splice.bam"
    index = str(tmp_path / "budget.bai")
    pysam.index("-o", index, str(source))
    variant = parse_symbolic_alt("chr1", 224595102, "N", "<DEL>", {"END": 224598323},
                                 genome=87, convert_ucsc_contig_names=True)
    with pysam.AlignmentFile(source, index_filename=index) as bam:
        result = reconstruct_cpx_rna(
            bam, variant, read_collector=ReadCollector(use_soft_clipped_bases=True),
            max_paths=1, max_query_bases=16749, max_path_matches=100)
    assert result["search_status"] == "unassessed" and result["status"] == "flanks_connected"
    assert set(result["limitations"]) == {"query_base_limit", "path_matches_unassessed"}
    assert result["budget"]["read_groups"] == 4 and result["budget"]["query_bases"] == 16749
    path, = result["paths"]
    assert {name.split("/")[1] for _, name in path["spanning_fragment_ids"]} == {
        "36836605", "133366050", "159716678", "231344363"}
    assert "exact_matches" not in path and path["event_linkage"] == "unresolved"
