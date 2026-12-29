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
    collector = ReadCollector(soft_clips="none", merge_overlapping_fragments=False)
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


def test_record_deduplicator_and_sv_collection_avoid_eager_sam_record_id(tmp_path):
    """#1086: collect_sv_records deduplicates without eager sam_record_id hashing and handles collisions."""
    from isovar import sv_rna_collection
    from isovar.read_identity import sam_record_id
    from isovar.sv_rna_collection import RecordDeduplicator, SVSearchBudget, collect_sv_records

    bam_path = _write_test_bam(
        tmp_path,
        [
            {"name": "r1", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)]},
            {"name": "r2", "seq": "TGCATGCATGCATGCATGCA", "ref_start": 105, "cigar": [(0, 20)]},
            {"name": "r3", "seq": "GGGGGAAAAACCCCCTTTTT", "ref_start": 500, "cigar": [(0, 20)]},
            {"name": "r4", "seq": "AAAAACCCCCTTTTTGGGGG", "ref_start": 505, "cigar": [(0, 20)]},
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as af:
        budget = SVSearchBudget(1000, max_scanned_records=1000)
        with patch.object(
            sv_rna_collection,
            "sam_record_id",
            side_effect=AssertionError("collect_sv_records should not eagerly hash unique/duplicate records"),
        ):
            recs, audit = collect_sv_records(
                af,
                [("chr1", 90, 140), ("chr1", 100, 150)],
                [],
                max_records=100,
                budget=budget,
            )
        assert len(recs) == 2
        assert audit["records"] == 2
        assert budget.completed_search is not None
        assert len(budget.completed_search.record_objs) == 2
        assert budget.completed_search.record_ids_by_obj == {}

        # Interleaved fair cap across two distant breakpoint windows preserves records from both windows.
        from isovar.fusion import FusionBreakpoint

        capped, _ = collect_sv_records(
            af,
            [],
            [],
            max_records=2,
            breakpoints=[FusionBreakpoint("chr1", 110, "+"), FusionBreakpoint("chr1", 510, "+")],
            breakpoint_window=40,
            budget=SVSearchBudget(1000, max_scanned_records=1000),
        )
        assert len(capped) == 2
        assert {r.query_name for r in capped} == {"r1", "r3"}

        # Two genuinely distinct SAM records sharing (ref_id, ref_start, flag, qname) must both survive.
        seg_a = pysam.AlignedSegment(af.header)
        seg_a.query_name = "collide"
        seg_a.flag = 0
        seg_a.reference_id = 0
        seg_a.reference_start = 100
        seg_a.mapping_quality = 60
        seg_a.cigartuples = [(0, 10)]
        seg_a.query_sequence = "AAAAAAAAAA"
        seg_a.query_qualities = array("B", [35] * 10)

        seg_b = pysam.AlignedSegment(af.header)
        seg_b.query_name = "collide"
        seg_b.flag = 0
        seg_b.reference_id = 0
        seg_b.reference_start = 100
        seg_b.mapping_quality = 60
        seg_b.cigartuples = [(0, 10)]
        seg_b.query_sequence = "CCCCCCCCCC"
        seg_b.query_qualities = array("B", [35] * 10)

        dedup = RecordDeduplicator()
        assert dedup.add(seg_a) is True
        assert dedup.add(seg_a) is False
        assert dedup.add(seg_b) is True
        assert dedup.contains(seg_a) is True
        assert dedup.contains(seg_b) is True
        assert len(dedup) == 2
        ordered = list(dedup.values())
        assert [sam_record_id(r) for r in ordered] == sorted([sam_record_id(seg_a), sam_record_id(seg_b)])


def test_cigar_cache_reuses_locus_span_and_clip_reference_avoids_full_ref_positions(tmp_path):
    """#1087: cached CIGAR spans avoid repeated _query_pos_from_blocks and get_reference_positions."""
    from isovar import read_collector as rc_mod
    from isovar.clip_reference import contiguous_reference_span_for_query_interval

    # 20 reads with identical (ref_start, CIGAR) should only scan CIGAR once.
    bam_path = _write_test_bam(
        tmp_path,
        [
            {"name": f"r{i}", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)]}
            for i in range(20)
        ],
    )
    collector = ReadCollector(soft_clips="none", merge_overlapping_fragments=False)
    with pysam.AlignmentFile(bam_path, "rb") as af:
        with patch.object(
            rc_mod,
            "_query_pos_from_blocks",
            wraps=rc_mod._query_pos_from_blocks,
        ) as qpos_spy:
            compact = collector.collect_locus_reads_with_optional_compaction(
                af, "chr1", 105, 106, compact=True
            )
            assert len(compact) == 20
            # Computed once for the single cached (ref_start=100, cigar='20M') entry (2 calls: start & end).
            assert qpos_spy.call_count == 2

        with patch.object(
            ReadCollector,
            "_build_reference_position_map",
            side_effect=AssertionError("public CIGAR path should not build per-base position map"),
        ):
            public = collector.collect_locus_reads_with_optional_compaction(
                af, "chr1", 105, 106, compact=False
            )
            assert len(public) == 20
            assert public[0].reference_positions == list(range(100, 120))

        # allele_read_from_pysam_aligned_segment matches public LocusRead -> AlleleRead.
        first_seg = next(af.fetch("chr1", 105, 106))
        direct = collector.allele_read_from_pysam_aligned_segment(first_seg, 105, 106)
        from_pub = AlleleRead.from_locus_read(
            collector.locus_read_from_pysam_aligned_segment(first_seg, 105, 106)
        )
        assert direct == from_pub

    # contiguous_reference_span_for_query_interval matches exact reference-position slicing.
    cigar = [(4, 3), (7, 5), (8, 5), (1, 2), (0, 6), (2, 4), (0, 4), (3, 100), (0, 5)]
    # Query layout: [0,3)=S, [3,13)=ref[100,110), [13,15)=I, [15,21)=ref[110,116), [21,25)=ref[120,124), [25,30)=ref[224,229)
    assert contiguous_reference_span_for_query_interval(cigar, 100, 3, 13) == (100, 110)
    assert contiguous_reference_span_for_query_interval(cigar, 100, 5, 11) == (102, 108)
    assert contiguous_reference_span_for_query_interval(cigar, 100, 2, 10) is None  # spans soft clip
    assert contiguous_reference_span_for_query_interval(cigar, 100, 10, 17) is None  # spans insertion
    assert contiguous_reference_span_for_query_interval(cigar, 100, 15, 21) == (110, 116)
    assert contiguous_reference_span_for_query_interval(cigar, 100, 19, 23) is None  # spans deletion
    assert contiguous_reference_span_for_query_interval(cigar, 100, 21, 25) == (120, 124)
    assert contiguous_reference_span_for_query_interval(cigar, 100, 24, 27) is None  # spans splice skip
    assert contiguous_reference_span_for_query_interval(cigar, 100, 25, 30) == (224, 229)


def test_placement_uncertainty_single_nh_lookup(tmp_path):
    """#1083: NH tag is read once per alignment while preserving uncertainty reason codes."""
    from isovar.rna_reconstruction import placement_uncertainty

    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    bam_path = tmp_path / "nh.bam"
    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        r1 = pysam.AlignedSegment(out.header)
        r1.query_name = "u1"
        r1.flag = 0
        r1.reference_id = 0
        r1.reference_start = 10
        r1.mapping_quality = 255
        r1.cigartuples = [(0, 10)]
        r1.query_sequence = "A" * 10
        out.write(r1)

        r2 = pysam.AlignedSegment(out.header)
        r2.query_name = "u2"
        r2.flag = 0
        r2.reference_id = 0
        r2.reference_start = 20
        r2.mapping_quality = 255
        r2.cigartuples = [(0, 10)]
        r2.query_sequence = "C" * 10
        r2.set_tag("NH", 3)
        out.write(r2)

    with pysam.AlignmentFile(bam_path, "rb") as af:
        recs = list(af.fetch(until_eof=True))
    assert "mapping_quality_unavailable" in placement_uncertainty([recs[0]])
    r2_reasons = placement_uncertainty([recs[1]])
    assert "mapping_quality_unavailable" not in r2_reasons
    assert "unreported_NH_placements" in r2_reasons


def test_read_collector_compact_and_public_equivalence_across_read_edge_cases(tmp_path):
    """#1087: compact and public CIGAR paths agree across flags, CIGAR ops, QUALs, RGs, mates, and hooks."""
    import logging

    bam_path = tmp_path / "edge_cases.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    specs = [
        # Plain M and extended =/X CIGAR
        {"name": "r_plain", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)]},
        {"name": "r_eqx", "seq": "ACGTAGGTACGTACGTACGT", "ref_start": 100, "cigar": [(7, 5), (8, 1), (7, 14)]},
        # Hard-clipped supplementary (0x800): must be retained with is_primary=False, is_secondary=False
        {"name": "r_supp", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(5, 4), (0, 20), (5, 3)], "flag": 0x800},
        # Secondary (0x100), duplicate (0x400), QC-fail (0x200), low MAPQ (0)
        {"name": "r_sec", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "flag": 0x100},
        {"name": "r_dup", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "flag": 0x400},
        {"name": "r_qcfail", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "flag": 0x200},
        {"name": "r_lowmq", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "mapq": 0},
        # Missing QUAL (ONT/PacBio CCS without quals)
        {"name": "r_noqual", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "quals": None},
        # Soft-clipped flanks
        {"name": "r_clip", "seq": "GGGGACGTACGTACGTACGTCCCC", "ref_start": 100, "cigar": [(4, 4), (0, 16), (4, 4)]},
        # Spliced intron skip covering 105..115
        {"name": "r_splice", "seq": "ACGTACGTAC", "ref_start": 100, "cigar": [(0, 5), (3, 10), (0, 5)]},
        # Deletion spanning 105..108
        {"name": "r_del", "seq": "ACGTACGTACGTACGTA", "ref_start": 100, "cigar": [(0, 5), (2, 3), (0, 12)]},
        # Single insertion, adjacent insertions, and terminal insertion at 105 / 100
        {"name": "r_ins", "seq": "ACGTATTTTCGTACGTACGT", "ref_start": 100, "cigar": [(0, 5), (1, 4), (0, 11)]},
        {"name": "r_ins_adj", "seq": "ACGTAAAACCGTACGTACGT", "ref_start": 100, "cigar": [(0, 5), (1, 2), (1, 2), (0, 11)]},
        {"name": "r_ins_term", "seq": "GGGACGTACGTACGTACGTA", "ref_start": 105, "cigar": [(1, 3), (0, 17)]},
        # Padded CIGAR (P op)
        {"name": "r_pad", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 5), (6, 2), (0, 15)]},
        # Undeclared RG tag on read (not in BAM @RG header)
        {"name": "r_rg", "seq": "ACGTACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 20)], "rg": "undeclared_rg"},
        # Paired-end overlapping mates
        {"name": "r_pair", "seq": "ACGTACGTACGTACGT", "ref_start": 100, "cigar": [(0, 16)], "flag": 65},
        {"name": "r_pair", "seq": "ACGTACGTACGTACGT", "ref_start": 104, "cigar": [(0, 16)], "flag": 129},
    ]
    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        for spec in specs:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["name"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = 0
            seg.reference_start = spec["ref_start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec["cigar"]
            if spec.get("quals", True) is not None:
                seg.query_qualities = array("B", [30 + (i % 10) for i in range(len(spec["seq"]))])
            if "rg" in spec:
                seg.set_tag("RG", spec["rg"])
            out.write(seg)
    sorted_bam = tmp_path / "edge_cases.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam_path))
    pysam.index(str(sorted_bam))

    configs = [
        dict(min_mapping_quality=1, use_duplicate_reads=False, use_secondary_alignments=True,
             use_reads_without_base_qualities=True, soft_clips="none", merge_overlapping_fragments=True),
        dict(min_mapping_quality=0, use_duplicate_reads=True, use_secondary_alignments=False,
             use_reads_without_base_qualities=False, soft_clips="raw", merge_overlapping_fragments=False),
        dict(min_mapping_quality=1, use_duplicate_reads=False, use_secondary_alignments=True,
             use_reads_without_base_qualities=True, soft_clips="auto", merge_overlapping_fragments=True),
    ]
    loci = [(105, 106), (105, 108), (105, 105), (104, 107), (109, 110)]

    with pysam.AlignmentFile(sorted_bam, "rb") as af:
        # Verify reference_positions from our CIGAR path match pysam's ground truth on every single read.
        raw_rc = ReadCollector(
            min_mapping_quality=0, use_duplicate_reads=True, use_secondary_alignments=True,
            use_reads_without_base_qualities=True, soft_clips="raw", trim_adapters=False,
            trim_poly_a=False, merge_overlapping_fragments=False,
        )
        for seg in af.fetch("chr1", 99, 125):
            if seg.is_qcfail:
                continue
            lr = raw_rc.locus_read_from_pysam_aligned_segment(seg, 102, 103)
            if lr is not None:
                assert lr.reference_positions == seg.get_reference_positions(full_length=True)

        for cfg in configs:
            rc = ReadCollector(**cfg)
            for start, end in loci:
                pub = rc.collect_locus_reads_with_optional_compaction(af, "chr1", start, end, compact=False)
                comp = rc.collect_locus_reads_with_optional_compaction(af, "chr1", start, end, compact=True)
                pub_alleles = allele_reads_from_locus_reads(pub)
                comp_alleles = allele_reads_from_locus_reads(comp)
                assert comp_alleles == pub_alleles, (cfg, start, end)
                assert [a.source_allele_qualities for a in comp_alleles] == [
                    a.source_allele_qualities for a in pub_alleles
                ]
                assert [a.source_alignments for a in comp_alleles] == [
                    a.source_alignments for a in pub_alleles
                ]
                assert [a.splice_junctions for a in comp_alleles] == [
                    a.splice_junctions for a in pub_alleles
                ]
                # Undeclared RG tag must survive on r_rg in both modes.
                rg_alleles = [a for a in comp_alleles if a.name == "r_rg"]
                if rg_alleles:
                    assert rg_alleles[0].source_alignments[0][0][0] == "undeclared_rg"

        # Custom read_filter callback and subclassed alignment_filter_reason are never bypassed.
        seen_by_filter = []
        rc_filter = ReadCollector(
            read_filter=lambda r: (seen_by_filter.append(r.query_name) or True) and r.query_name == "r_plain",
            merge_overlapping_fragments=False,
        )
        filtered = rc_filter.collect_locus_reads_with_optional_compaction(af, "chr1", 102, 103, compact=True)
        assert [r.name for r in filtered] == ["r_plain"]
        assert "r_eqx" in seen_by_filter

        class CustomCollector(ReadCollector):
            def alignment_filter_reason(self, read):
                if read.query_name == "r_dup":
                    return None  # Explicitly admit duplicate read via subclass override.
                return "only_dup"

        custom = CustomCollector(use_duplicate_reads=False, merge_overlapping_fragments=False)
        admitted = custom.collect_locus_reads_with_optional_compaction(af, "chr1", 102, 103, compact=True)
        assert [r.name for r in admitted] == ["r_dup"]

        # DEBUG logging still yields identical results (bypassing fast no-log skip cleanly).
        isovar_logger = logging.getLogger("isovar.read_collector")
        old_level = isovar_logger.level
        try:
            isovar_logger.setLevel(logging.DEBUG)
            rc_dbg = ReadCollector(soft_clips="none", merge_overlapping_fragments=False)
            dbg_comp = rc_dbg.collect_locus_reads_with_optional_compaction(af, "chr1", 105, 106, compact=True)
            dbg_pub = rc_dbg.collect_locus_reads_with_optional_compaction(af, "chr1", 105, 106, compact=False)
            assert allele_reads_from_locus_reads(dbg_comp) == allele_reads_from_locus_reads(dbg_pub)
        finally:
            isovar_logger.setLevel(old_level)


def test_record_deduplicator_edge_cases_pooled_unmapped_tags_copy_and_filter():
    """#1086: RecordDeduplicator handles pooled libraries, unmapped reads, tag/seq collisions, copy, and filtering."""
    from isovar.read_identity import sam_record_id
    from isovar.sv_rna_collection import RecordDeduplicator, _LibraryRead

    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]})

    def make_seg(name="q1", ref_id=0, pos=100, flag=0, cigar=((0, 10),), seq="A" * 10, quals=35, rg=None, sa=None):
        s = pysam.AlignedSegment(header)
        s.query_name = name
        s.flag = flag
        s.reference_id = ref_id
        s.reference_start = pos
        s.mapping_quality = 60 if ref_id >= 0 else 0
        if cigar is not None:
            s.cigartuples = list(cigar)
        s.query_sequence = seq
        if quals is not None:
            s.query_qualities = array("B", [quals] * len(seq))
        if rg is not None:
            s.set_tag("RG", rg)
        if sa is not None:
            s.set_tag("SA", sa)
        return s

    # Same coordinates/qname/flag but differing in CIGAR, SEQ, QUAL, or tags must all stay distinct.
    s_base = make_seg(seq="AAAAAAAAAA", quals=35, rg="rg1")
    s_dup = make_seg(seq="AAAAAAAAAA", quals=35, rg="rg1")
    s_diff_cigar = make_seg(cigar=[(0, 5), (2, 1), (0, 5)], seq="AAAAAAAAAA", quals=35, rg="rg1")
    s_diff_qual = make_seg(seq="AAAAAAAAAA", quals=20, rg="rg1")
    s_diff_tag = make_seg(seq="AAAAAAAAAA", quals=35, rg="rg2")
    s_unmapped_1 = make_seg(name="u1", ref_id=-1, pos=-1, flag=4, cigar=None, seq="CCCCCCCCCC")
    s_unmapped_dup = make_seg(name="u1", ref_id=-1, pos=-1, flag=4, cigar=None, seq="CCCCCCCCCC")

    dedup = RecordDeduplicator()
    assert dedup.add(s_base) is True
    assert dedup.add(s_dup) is False
    assert dedup.add(s_diff_cigar) is True
    assert dedup.add(s_diff_qual) is True
    assert dedup.add(s_diff_tag) is True
    assert dedup.add(s_unmapped_1) is True
    assert dedup.add(s_unmapped_dup) is False
    assert len(dedup) == 5

    # Copy must not alias original bucket lists.
    clone = dedup.copy()
    s_extra = make_seg(seq="TTTTTTTTTT", quals=35, rg="rg1")
    assert clone.add(s_extra) is True
    assert len(clone) == 6
    assert len(dedup) == 5

    # Filter excluding one fragment out of a multi-record collision bucket preserves the rest.
    filtered = dedup.filter_excluding_fragments({("rg2", "q1"), ("", "u1")})
    assert len(filtered) == 3
    assert all(sam_record_id(r) != sam_record_id(s_diff_tag) for r in filtered.values())
    assert all(r.query_name != "u1" for r in filtered.values())

    # Pooled technical libraries keep identical SAM records from distinct library_id values separate.
    pooled = RecordDeduplicator()
    lib1 = _LibraryRead(s_base, "L1", "chr1")
    lib1_dup = _LibraryRead(s_dup, "L1", "chr1")
    lib2 = _LibraryRead(s_dup, "L2", "chr1")
    assert pooled.add(lib1) is True
    assert pooled.add(lib1_dup) is False
    assert pooled.add(lib2) is True
    assert len(pooled) == 2


def test_allele_quality_footprint_equivalence_across_blocks_and_boundaries():
    """#1087: AlleleQualityFootprint.from_alignment and from_alignment_blocks match on all allele types."""
    from isovar.base_quality import AlleleQualityFootprint

    sa = (("", "r1", 64), (0, 100, "2S8M2S", False))
    seq = "GGACGTACGTCC"
    ref_pos = [None, None, 100, 101, 102, 103, 104, 105, 106, 107, None, None]
    blocks = ((2, 10, 100, 108),)
    qual_variants = [
        None,
        bytes([10 + i for i in range(len(seq))]),
        array("B", [10 + i for i in range(len(seq))]),
        [10 + i for i in range(len(seq))],
    ]
    intervals = [
        (4, 5),    # 1-bp SNV
        (4, 7),    # 3-bp MNV / insertion
        (5, 5),    # interior deletion (both flanks mapped)
        (2, 2),    # deletion at left soft-clip boundary (left anchor None, right anchor 2)
        (10, 10),  # deletion at right soft-clip boundary (left anchor 9, right anchor None)
        (0, 0),    # start=0 boundary
        (12, 12),  # end=len(seq) boundary
    ]
    for quals in qual_variants:
        for interval in intervals:
            fp_pos = AlleleQualityFootprint.from_alignment(sa, seq, quals, ref_pos, interval)
            fp_blk = AlleleQualityFootprint.from_alignment_blocks(sa, seq, quals, blocks, interval)
            assert fp_blk == fp_pos, (type(quals), interval)
            assert isinstance(fp_blk, AlleleQualityFootprint)
            assert isinstance(fp_blk, tuple)


def test_contiguous_reference_span_matches_pysam_reference_positions_exhaustively():
    """#1087: contiguous_reference_span_for_query_interval matches pysam reference_positions on every sub-interval."""
    from isovar.clip_reference import contiguous_reference_span_for_query_interval

    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 5000}]})
    cigars = [
        [(0, 12)],
        [(5, 3), (4, 2), (7, 4), (8, 3), (6, 2), (0, 3), (4, 2), (5, 4)],
        [(4, 2), (0, 4), (1, 2), (0, 4), (2, 3), (0, 4), (3, 50), (0, 4)],
    ]
    for cigar in cigars:
        seg = pysam.AlignedSegment(header)
        seg.query_name = "c"
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = 100
        seg.cigartuples = cigar
        qlen = sum(n for op, n in cigar if op in (0, 1, 4, 7, 8))
        seg.query_sequence = "A" * qlen
        ref_positions = seg.get_reference_positions(full_length=True)
        for lo in range(qlen):
            for hi in range(lo + 1, qlen + 1):
                sub = ref_positions[lo:hi]
                expected = (
                    (sub[0], sub[-1] + 1)
                    if sub and sub[0] is not None and sub == list(range(sub[0], sub[0] + hi - lo))
                    else None
                )
                got = contiguous_reference_span_for_query_interval(cigar, 100, lo, hi)
                assert got == expected, (cigar, lo, hi, got, expected)
