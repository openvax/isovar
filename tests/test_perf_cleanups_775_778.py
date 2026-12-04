"""Regression and equivalence tests for clean perf wins (#775, #776, #777, #778)."""

from __future__ import annotations

from array import array
from unittest.mock import patch

import pysam
import pytest
from varcode import Variant

from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import allele_reads_from_locus_reads
from isovar.assembly import collapse_substrings, greedy_merge_helper
from isovar.protein_sequence_creator import ProteinSequenceCreator
from isovar.read_collector import ReadCollector
from isovar.variant_sequence import VariantSequence


def _write_test_bam(tmp_path, segments):
    bam_path = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        for spec in segments:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["name"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = 0
            seg.reference_start = spec["ref_start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec["cigar"]
            if spec.get("quals", True) is not None:
                seg.query_qualities = array("B", [35] * len(spec["seq"]))
            out.write(seg)
    sorted_bam = tmp_path / "reads.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam_path))
    pysam.index(str(sorted_bam))
    return sorted_bam


def test_compact_cigar_walk_matches_public_locus_reads_without_position_list(tmp_path):
    """#775: Direct CIGAR block walk produces identical AlleleReads to compact=False
    across SNV, deletion, insertion, splice-N, and soft-clip alignments."""
    bam_path = _write_test_bam(
        tmp_path,
        [
            # Plain SNV read
            {"name": "r_snv", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)]},
            # Soft-clipped read
            {"name": "r_clip", "seq": "TTACGTACGTACGTACGTAA", "ref_start": 100, "cigar": [(4, 2), (0, 16), (4, 2)]},
            # Spliced read skipping 105..115 (must be skipped for locus 108..109, kept for 102..103)
            {"name": "r_splice", "seq": "ACGTACGTAC", "ref_start": 100, "cigar": [(0, 5), (3, 10), (0, 5)]},
            # Insertion at base0=105
            {"name": "r_ins", "seq": "ACGTAGGGACGTACGT", "ref_start": 100, "cigar": [(0, 5), (1, 3), (0, 8)]},
            # Deletion spanning 105..107
            {"name": "r_del", "seq": "ACGTACGTACGT", "ref_start": 100, "cigar": [(0, 5), (2, 2), (0, 7)]},
        ],
    )
    collector = ReadCollector(use_soft_clipped_bases=False, merge_overlapping_fragments=False)
    with pysam.AlignmentFile(bam_path, "rb") as af:
        for start, end in [(102, 103), (105, 105), (105, 107), (108, 109)]:
            public = collector.collect_locus_reads_with_optional_compaction(
                af, "chr1", start, end, compact=False
            )
            compact = collector.collect_locus_reads_with_optional_compaction(
                af, "chr1", start, end, compact=True
            )
            assert allele_reads_from_locus_reads(compact) == allele_reads_from_locus_reads(public)

        # Verify compact path never invokes get_reference_positions on real CIGAR reads
        with patch.object(
            ReadCollector,
            "_build_reference_position_map",
            side_effect=AssertionError("should not build per-base position map on compact CIGAR path"),
        ):
            compact = collector.collect_locus_reads_with_optional_compaction(
                af, "chr1", 102, 103, compact=True
            )
            assert len(compact) == 5


def test_windowed_read_evidence_generator_batches_nearby_variants_and_preserves_errors(tmp_path):
    """#777: Nearby same-contig variants share one BAM fetch window while
    preserving exact order, identical ReadEvidence, and lazy error ordering."""
    bam_path = _write_test_bam(
        tmp_path,
        [
            {"name": "r1", "seq": "A" * 40, "ref_start": 100, "cigar": [(0, 40)]},
            {"name": "r2", "seq": "A" * 10 + "C" + "A" * 29, "ref_start": 100, "cigar": [(0, 40)]},
        ],
    )
    v1 = Variant(contig="chr1", start=111, ref="A", alt="C", genome="GRCh38")
    v2 = Variant(contig="chr1", start=120, ref="A", alt="G", genome="GRCh38")
    v3 = Variant(contig="chr1", start=130, ref="A", alt="T", genome="GRCh38")
    collector = ReadCollector(merge_overlapping_fragments=False)

    with pysam.AlignmentFile(bam_path, "rb") as af:
        expected = [(v, collector.read_evidence_for_variant(v, af)) for v in (v1, v2, v3)]

        fetch_calls = []
        orig_fetch = af.fetch

        class _CountingAlignmentFile:
            def __getattr__(self, item):
                return getattr(af, item)

            def fetch(self, *args, **kwargs):
                fetch_calls.append(args)
                return orig_fetch(*args, **kwargs)

        wrapped = _CountingAlignmentFile()
        batched = list(collector.read_evidence_generator([v1, v2, v3], wrapped))
        assert len(fetch_calls) == 1
        assert len(batched) == 3
        for (ev_v, ev_re), (b_v, b_re) in zip(expected, batched):
            assert b_v == ev_v
            assert b_re.alt_reads == ev_re.alt_reads
            assert b_re.ref_reads == ev_re.ref_reads
            assert b_re.other_reads == ev_re.other_reads

        # Verify unresolved contig on trailing variant still yields prior valid variants first
        v_bad = Variant(contig="chrUNMAPPED_ZZZ", start=10, ref="A", alt="T", genome="GRCh38")
        gen = collector.read_evidence_generator([v1, v2, v_bad], af)
        got1 = next(gen)
        got2 = next(gen)
        assert got1[0] == v1
        assert got2[0] == v2
        with pytest.raises(Exception):
            next(gen)


def test_collapse_substrings_and_deferred_greedy_merge_match_exact_semantics():
    """#776: collapse_substrings batches read absorption cleanly and
    VariantSequence.merge_overlap_size matches combine()."""
    r1 = AlleleRead(prefix="AAAACCCC", allele="T", suffix="GGGGTTTT", name="r1")
    r2 = AlleleRead(prefix="CCCC", allele="T", suffix="GGGG", name="r2")
    r3 = AlleleRead(prefix="CC", allele="T", suffix="GG", name="r3")
    r4 = AlleleRead(prefix="CCCC", allele="T", suffix="GGGGTTTTAAAA", name="r4")

    s_long = VariantSequence(prefix="AAAACCCC", alt="T", suffix="GGGGTTTT", reads={r1})
    s_mid = VariantSequence(prefix="CCCC", alt="T", suffix="GGGG", reads={r2})
    s_short = VariantSequence(prefix="CC", alt="T", suffix="GG", reads={r3})
    s_ext = VariantSequence(prefix="CCCC", alt="T", suffix="GGGGTTTTAAAA", reads={r4})

    collapsed = collapse_substrings([s_short, s_long, s_mid])
    assert len(collapsed) == 1
    assert collapsed[0].sequence == s_long.sequence
    assert collapsed[0].reads == frozenset({r1, r2, r3})

    # merge_overlap_size matches combine() length math
    combined = s_long.combine(s_ext, min_overlap_size=5)
    assert combined is not None
    expected_overlap = len(s_long) + len(s_ext) - len(combined)
    assert s_long.merge_overlap_size(s_ext, min_overlap_size=5) == expected_overlap
    assert s_long.merge_overlap_size(s_ext, min_overlap_size=expected_overlap + 1) is None

    merged, did_merge = greedy_merge_helper([s_long, s_ext], min_overlap_size=5)
    assert did_merge is True
    assert len(merged) == 1
    assert merged[0].sequence == "AAAACCCC" + "T" + "GGGGTTTTAAAA"
    assert merged[0].reads == frozenset({r1, r4})


def test_balanced_mode_deduplicates_redundant_flank_assembly_passes():
    """#778: Short reads clamped by larger flank budgets run assembly only once
    per distinct effective (prefix_len, suffix_len, min_overlap) tuple."""
    creator = ProteinSequenceCreator(
        protein_sequence_length=49,
        protein_sequence_preference="balanced",
        min_variant_sequence_coverage=1,
    )
    reads = [
        AlleleRead(prefix="A" * 20, allele="G", suffix="C" * 20, name="r1"),
        AlleleRead(prefix="A" * 18, allele="G", suffix="C" * 20, name="r2"),
    ]
    all_pairs = creator._flank_length_pairs(1)
    assert len(all_pairs) > 2
    effective = creator._effective_flank_length_pairs(reads, all_pairs)
    assert len(effective) == 1

    # Verify iterative_overlap_assembly is only called once instead of len(all_pairs) times
    with patch("isovar.protein_sequence_creator.iterative_overlap_assembly", wraps=__import__("isovar.assembly", fromlist=["iterative_overlap_assembly"]).iterative_overlap_assembly) as spy:
        seqs = creator._assemble_candidates_for_flanks(reads, all_pairs)
        assert spy.call_count == 1
        assert len(seqs) >= 1
