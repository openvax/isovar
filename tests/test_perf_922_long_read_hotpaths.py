"""Regression tests for #922 long-read hot-path optimizations (exact equivalence & invariants)."""

import array
from pathlib import Path

import pysam
from pyensembl import ensembl_grch37
from varcode import Variant

from isovar import AlleleRead, ReadCollector, VariantSequence
from isovar.allele_read_helpers import (
    split_reads_into_ref_alt_other,
    trim_low_quality_flanks,
)
from isovar.germline_evidence import (
    discover_covered_germline_variants,
    germline_read_evidence,
)
from isovar.isovar_result import IsovarResult
from isovar.read_collector import _decode_cigar_once
from isovar.read_identity import partition_read_alignments
from isovar.read_merging import CompactLocusRead, merge_overlapping_locus_reads
import isovar.read_collector as rc_mod


def _write_bam(path: Path, header: dict, specs: list[dict]) -> Path:
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in specs:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["qname"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = spec.get("reference_id", 0)
            seg.reference_start = spec["start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec.get("cigartuples", [(0, len(spec["seq"]))])
            if "quals" in spec:
                seg.query_qualities = spec["quals"]
            else:
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def test_windowed_batch_skips_intron_reads_before_cigar_decoding(tmp_path, monkeypatch):
    tx = ensembl_grch37.transcript_by_id("ENST00000269305")
    cds = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    exon = [
        e for e in tx.exons
        if e.end - e.start >= 120 and e.start >= min(cds) and e.end <= max(cds)
    ][0]
    offset = sum(e.end - e.start + 1 for e in tx.exons[: tx.exons.index(exon)])
    ex_seq = tx.sequence[offset : offset + (exon.end - exon.start + 1)]
    comp = str.maketrans("ACGT", "TGCA")
    gseq = ex_seq.translate(comp)[::-1] if tx.strand == "-" else ex_seq
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}

    v1 = Variant(tx.contig, exon.start + 20, gseq[20], alt_map[gseq[20]], ensembl_grch37)
    v2 = Variant(tx.contig, exon.start + 50, gseq[50], alt_map[gseq[50]], ensembl_grch37)
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    start0 = exon.start - 1
    alt_seq = list(gseq)
    alt_seq[20] = v1.alt
    alt_seq[50] = v2.alt

    specs = [
        {"qname": "exonic_alt", "seq": "".join(alt_seq), "start": start0},
        {"qname": "exonic_ref", "seq": gseq, "start": start0},
    ]
    # Add 25 long intron-skipping reads crossing both variants via an N skip.
    for i in range(25):
        specs.append({
            "qname": f"intron_skip_{i}",
            "seq": "ACGT" * 20,
            "start": max(0, start0 - 200),
            "cigartuples": [(0, 40), (3, 1000), (0, 40)],
        })

    bam = _write_bam(tmp_path / "intron_skip.bam", header, specs)
    decoded_count = 0

    def counting_decode(*args, **kwargs):
        nonlocal decoded_count
        decoded_count += 1
        return _decode_cigar_once(*args, **kwargs)

    monkeypatch.setattr(rc_mod, "_decode_cigar_once", counting_decode)
    rc = ReadCollector()
    with pysam.AlignmentFile(str(bam)) as aln:
        windowed = list(rc.read_evidence_generator([v1, v2], aln))
        single = [(v, rc.read_evidence_for_variant(v, aln)) for v in (v1, v2)]

    assert windowed == single
    # The 2 identical-placement exonic reads decode CIGAR once (cached), and none
    # of the 25 intron-skip reads ever reach CIGAR decoding.
    assert decoded_count == 1
    alt_blocks = windowed[0][1].alt_reads[0].reference_blocks
    ref_blocks = windowed[0][1].ref_reads[0].reference_blocks
    assert alt_blocks is ref_blocks


def test_allele_read_array_qualities_spliced_junctions_and_hash_invariance():
    arr_q = array.array("B", [35, 30, 25, 40, 20, 35, 30])
    ba_q = bytearray(arr_q)
    b_q = bytes(arr_q)
    t_q = tuple(arr_q)

    reads = [
        AlleleRead("AAA", "G", "CCC", name="r1", quality_scores=q)
        for q in (arr_q, ba_q, b_q, t_q)
    ]
    for r in reads:
        assert r.quality_scores == t_q
        assert isinstance(r._quality_scores, bytes)
        assert r == reads[0]
        assert hash(r) == hash(reads[0])

    # Explicit _sequence matching prefix+allele+suffix must hash identically to _sequence=None.
    r_explicit = AlleleRead("AAA", "G", "CCC", name="r1")
    r_explicit.sequence = "AAAGCCC"
    assert r_explicit == reads[0]
    assert hash(r_explicit) == hash(reads[0])

    # Multi-block spliced CompactLocusRead with many indel blocks + 2 true splice junctions
    # + 1 dangling non-gap junction verifies binary-search splice junction filtering.
    blocks = tuple((i * 2, i * 2 + 2, 100 + i * 3, 102 + i * 3) for i in range(10))
    # Insert a true splice gap between block 9 (r_end=129) and block 10 (r_start=500)
    blocks = blocks + tuple((20 + i * 2, 22 + i * 2, 500 + i * 3, 502 + i * 3) for i in range(10))
    seq = "A" * 40
    lr = CompactLocusRead(
        name="long_spliced",
        sequence=seq,
        reference_blocks=blocks,
        quality_scores=array.array("B", [40] * 40),
        reference_base0_start_inclusive=100,
        reference_base0_end_exclusive=101,
        read_base0_start_inclusive=0,
        read_base0_end_exclusive=1,
        splice_junctions=((129, 500), (50, 99)),  # (50, 99) is not an observed block gap
    )
    ar = AlleleRead.from_locus_read(lr)
    assert ar is not None
    assert ar.reference_blocks == blocks
    assert ar.splice_junctions == ((129, 500),)
    assert ar.quality_scores == (40,) * 40


def test_trim_low_quality_flanks_bytes_matches_tuple_across_edge_cases():
    prefix = "ACGTACGTACGT"  # 12 bp
    allele = "G"
    suffix = "TTGGCCAATTGG"  # 12 bp
    blocks = ((0, 13, 100, 113), (13, 25, 200, 212))  # spliced across intron

    # Mix: clean reads, systematic Q=6 dip at genomic 204 (idx=17), stochastic Q=5 dip, and Q=2 B-tail
    q_clean = [35] * 25
    q_sys = [35] * 25
    q_sys[17] = 6
    q_stoch = [35] * 25
    q_stoch[20] = 5
    q_btail = [35] * 6 + [2] * 19

    def make_pair(quals_list, use_bytes: bool):
        out = []
        for i, q in enumerate(quals_list):
            ar = AlleleRead(
                prefix=prefix,
                allele=allele,
                suffix=suffix,
                name=f"r_{i}",
                reference_blocks=blocks,
                quality_scores=bytes(q) if use_bytes else tuple(q),
            )
            if not use_bytes:
                # Force tuple storage (e.g. non-bytes fallback with None sentinel-free path)
                ar._quality_scores = tuple(q)
            out.append(ar)
        return out

    q_cases = [q_sys, q_sys, q_sys, q_sys, q_clean, q_stoch, q_btail]
    out_bytes = trim_low_quality_flanks(make_pair(q_cases, True), min_flank_base_quality=10)
    out_tuple = trim_low_quality_flanks(make_pair(q_cases, False), min_flank_base_quality=10)

    assert len(out_bytes) == len(out_tuple) == 6
    for rb, rt in zip(out_bytes, out_tuple):
        assert rb == rt
        assert rb.quality_scores == rt.quality_scores
        assert rb.reference_blocks == rt.reference_blocks


def test_partition_split_and_single_end_merge_fast_paths():
    # Conflict-free reads -> single group
    sa1 = ((("rg", "q1", 0), (0, 10, "7M", False)),)
    sa2 = ((("rg", "q2", 0), (0, 10, "7M", False)),)
    sa1_alt_place = ((("rg", "q1", 0), (0, 20, "7M", False)),)

    r1 = AlleleRead("AAA", "G", "CCC", name="q1", source_alignments=sa1)
    r2 = AlleleRead("AAA", "G", "CCC", name="q2", source_alignments=sa2)
    r1_conflict = AlleleRead("AAA", "G", "CCC", name="q1", source_alignments=sa1_alt_place)

    assert partition_read_alignments([r1, r2]) == [{r1, r2}]
    groups = partition_read_alignments([r1, r2, r1_conflict])
    assert len(groups) == 2

    # split_reads_into_ref_alt_other: conflict-free vs competing allele + merged mate propagation
    r_ref = AlleleRead("AAA", "A", "CCC", name="q3", source_alignments=((("rg", "q3", 0), (0, 10, "7M", False)),))
    ref, alt, other = split_reads_into_ref_alt_other("A", "G", [r1, r2, r_ref])
    assert ref == [r_ref] and alt == [r1, r2] and other == []

    r1_ref_conflict = AlleleRead("AAA", "A", "CCC", name="q1", source_alignments=sa1_alt_place)
    r_merged = AlleleRead(
        "AAA",
        "G",
        "CCC",
        name="q1",
        source_alignments=(sa1[0], (("rg", "q1", 128), (0, 12, "7M", True))),
    )
    r_mate2 = AlleleRead(
        "AAA",
        "G",
        "CCC",
        name="q1",
        source_alignments=((("rg", "q1", 128), (0, 12, "7M", True)),),
    )
    ref2, alt2, other2 = split_reads_into_ref_alt_other(
        "A", "G", [r1, r1_ref_conflict, r_merged, r_mate2, r2]
    )
    assert ref2 == [] and alt2 == [r2] and set(other2) == {r1, r1_ref_conflict, r_merged, r_mate2}

    # Single-end reads skip mate grouping unchanged
    lr1 = CompactLocusRead("q1", "AAAGCCC", ((0, 7, 10, 17),), [40] * 7, 13, 14, 3, 4,
                           source_alignments=sa1, is_primary=True)
    lr2 = CompactLocusRead("q2", "AAAGCCC", ((0, 7, 10, 17),), [40] * 7, 13, 14, 3, 4,
                           source_alignments=sa2, is_primary=True)
    assert merge_overlapping_locus_reads([lr1, lr2]) == [lr1, lr2]


def test_germline_windowed_qname_filter_matches_unfiltered(tmp_path):
    ref_seq = "CATCGGATCCTAGGCTTACAGTCCGATTGCAGTCAGGATCC"
    somatic = Variant("1", 1011, ref_seq[10], "G", normalize_contig_names=False)
    germ1 = Variant("1", 1025, ref_seq[24], "A" if ref_seq[24] != "A" else "C", normalize_contig_names=False)
    germ2 = Variant("1", 1031, ref_seq[30], "C", normalize_contig_names=False)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 5000}]}

    alt_bases = list(ref_seq[:40])
    alt_bases[10] = somatic.alt
    alt_bases[24] = germ1.alt
    alt_bases[30] = germ2.alt
    ref_bases = list(ref_seq[:40])
    ref_bases[24] = germ1.alt

    specs = (
        [{"qname": f"som_alt_{i}", "seq": "".join(alt_bases), "start": 1000} for i in range(4)]
        + [{"qname": f"som_ref_{i}", "seq": "".join(ref_bases), "start": 1000} for i in range(20)]
    )
    bam = _write_bam(tmp_path / "germ.bam", header, specs)
    rc_drop = ReadCollector(soft_clip_policy="drop")
    rc_screened = ReadCollector(soft_clip_policy="screened")
    with pysam.AlignmentFile(str(bam)) as aln:
        res = [IsovarResult(variant=somatic, read_evidence=rc_drop.read_evidence_for_variant(somatic, aln), predicted_effect=None)]
        covered, _frags, qnames = discover_covered_germline_variants(res, [germ1, germ2], aln, rc_drop)
        assert covered == [[germ1, germ2]]
        assert qnames[germ1] == frozenset(f"som_alt_{i}" for i in range(4))

        ge_drop = germline_read_evidence(res, [germ1, germ2], aln, rc_drop)
        ge_screened = germline_read_evidence(res, [germ1, germ2], aln, rc_screened)
        assert ge_drop == ge_screened
        assert ge_drop[0][germ1].alt_read_names == {f"som_alt_{i}" for i in range(4)}
        assert ge_drop[0][germ2].alt_read_names == {f"som_alt_{i}" for i in range(4)}


def test_query_pos_from_blocks_binary_search_matches_linear_scan():
    from isovar.read_collector import _query_pos_from_blocks

    blocks = tuple((i * 10, i * 10 + 10, 1000 + i * 12, 1000 + i * 12 + 10) for i in range(25))

    def linear(ref_pos):
        for q0, _q1, r0, r1 in blocks:
            if r0 <= ref_pos < r1:
                return q0 + (ref_pos - r0)
            if ref_pos < r0:
                return None
        return None

    for pos in range(995, 1000 + 25 * 12 + 5):
        assert _query_pos_from_blocks(blocks, pos) == linear(pos)
    assert _query_pos_from_blocks((), 1000) is None


def test_transcript_compatibility_caches_repeated_local_paths():
    from types import SimpleNamespace
    import isovar.transcript_compatibility as tc

    t1 = SimpleNamespace(id="T1", exon_intervals=[(100, 150), (300, 350)])
    t2 = SimpleNamespace(id="T2", exon_intervals=[(100, 150), (400, 450)])
    blocks = ((0, 20, 130, 150), (20, 40, 299, 319))
    juncs = ((150, 299),)
    reads = [
        AlleleRead(
            prefix="A" * 10,
            allele="G",
            suffix="T" * 29,
            name=f"r{i}",
            reference_blocks=blocks,
            splice_junctions=juncs,
            source_alignments=((("", f"r{i}", 0), (0, 110, "20M170N20M", False)),),
        )
        for i in range(25)
    ]

    orig_compat = tc._compatible_with_path
    calls = 0

    def counting_compat(*args, **kwargs):
        nonlocal calls
        calls += 1
        return orig_compat(*args, **kwargs)

    tc._compatible_with_path = counting_compat
    try:
        out = tc.annotate_reads_with_transcript_compatibility(reads, [t1, t2])
    finally:
        tc._compatible_with_path = orig_compat

    # 25 reads share 1 identical local path -> only evaluated once per transcript (2 calls, not 50).
    assert calls == 2
    assert all(r.compatible_transcript_ids == frozenset({"T1"}) for r in out)


def test_allele_quality_footprint_snv_fast_path_matches_general_contract():
    from isovar.base_quality import AlleleQualityFootprint

    sa = (("", "r1", 0), (0, 100, "10M", False))
    seq = "ACGTACGTAC"
    quals = bytes([30 + i for i in range(len(seq))])
    blocks = ((0, 10, 100, 110),)

    snv_fp = AlleleQualityFootprint.from_alignment_blocks(sa, seq, quals, blocks, (4, 5))
    assert snv_fp is not None
    assert snv_fp.allele == "A"
    assert snv_fp.quality_indices == (4,)
    assert snv_fp.quality_scores == (34,)
    assert snv_fp.role == "allele_bases"

    snv_no_q = AlleleQualityFootprint.from_alignment_blocks(sa, seq, None, blocks, (4, 5))
    assert snv_no_q is not None
    assert snv_no_q.quality_scores == (None,)

    mnv_fp = AlleleQualityFootprint.from_alignment_blocks(sa, seq, quals, blocks, (4, 6))
    assert mnv_fp is not None
    assert mnv_fp.allele == "AC"
    assert mnv_fp.quality_indices == (4, 5)
    assert mnv_fp.quality_scores == (34, 35)

    del_fp = AlleleQualityFootprint.from_alignment_blocks(sa, seq, quals, blocks, (4, 4))
    assert del_fp is not None
    assert del_fp.allele == ""
    assert del_fp.quality_indices == (3, 4)
    assert del_fp.quality_scores == (33, 34)
    assert del_fp.role == "flanking_anchors"
