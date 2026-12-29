"""Regression tests for smart soft-clip screening & complex-variant clip rescue (#827)."""

from types import SimpleNamespace

import pysam
import pytest

from isovar import ReadCollector, SOFT_CLIP_MODES, screen_terminal_soft_clip
from isovar.cli.isovar_main import make_parser
from isovar.cli.rna_args import read_collector_from_args
from isovar.soft_clip_screening import (
    VariantClipTarget,
    resolve_soft_clipped_variant_interval,
)


def _write_indexed_bam(path, reads, contig="chr1", length=5000):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    records = []
    for spec in reads:
        seg = pysam.AlignedSegment()
        seg.query_name = spec["name"]
        seg.flag = spec.get("flag", 0)
        seg.reference_id = 0
        seg.reference_start = spec["ref_start"]
        seg.mapping_quality = spec.get("mapq", 60)
        seg.cigarstring = spec["cigar"]
        seg.query_sequence = spec["seq"]
        quals = spec.get("quals")
        if quals is not None:
            seg.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in quals))
        else:
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
        for tag, val in spec.get("tags", {}).items():
            seg.set_tag(tag, val)
        records.append(seg)
    records.sort(key=lambda r: (r.reference_start, r.query_name))
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for rec in records:
            out.write(rec)
    pysam.index(str(path))
    return path


def _fake_variant(contig, start_1based, ref, alt, *, upstream="", downstream="", strand="+"):
    """Minimal literal Variant-like object with a spliced transcript for unit testing."""
    # For an insertion (ref==""), start_1based is the 1-based anchor base BEFORE the
    # insertion (so upstream ends AT start_1based: [start_1based - len(upstream) + 1, start_1based]).
    # For a substitution/deletion (ref!=""), start_1based is the first affected base
    # (so upstream ends at start_1based - 1: [start_1based - len(upstream), start_1based - 1]).
    if ref:
        exon_start = start_1based - len(upstream)
        exon_end = start_1based + len(ref) - 1 + len(downstream)
    else:
        exon_start = start_1based - len(upstream) + 1
        exon_end = start_1based + len(downstream)
    cdna_plus = upstream + ref + downstream
    from isovar.dna import reverse_complement_dna

    cdna = cdna_plus if strand == "+" else reverse_complement_dna(cdna_plus)
    exon = SimpleNamespace(start=exon_start, end=exon_end, strand=strand)

    class _Tx:
        def __init__(self):
            self.id = "ENST000001"
            self.name = "GENE1-201"
            self.contig = contig
            self.strand = strand
            self.exons = [exon]
            self.sequence = cdna
            self.start = exon_start
            self.end = exon_end

        def spliced_offset(self, genomic_pos):
            if not (exon_start <= genomic_pos <= exon_end):
                raise ValueError("outside exon")
            if strand == "+":
                return genomic_pos - exon_start
            return exon_end - genomic_pos

    tx = _Tx()
    return SimpleNamespace(
        contig=contig,
        original_contig=contig,
        start=start_1based,
        original_start=start_1based,
        end=start_1based + max(len(ref) - 1, 0),
        ref=ref,
        original_ref=ref,
        alt=alt,
        original_alt=alt,
        genome=SimpleNamespace(reference_name="GRCh38"),
        transcripts=[tx] if (upstream or downstream) else [],
        is_snv=(len(ref) == 1 and len(alt) == 1),
        is_insertion=(len(ref) == 0 and len(alt) > 0),
        short_description=f"{contig}:{start_1based} {ref}>{alt}",
    )


def test_screen_terminal_soft_clip_strips_adapters_poly_a_and_low_q_but_keeps_biological():
    truseq_r1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    tso_5p = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    bio = "CGTACGTTAGCGTG"

    # 1. Pure TruSeq R1 adapter on right clip -> completely stripped
    seq = "ACGTACGTACGT" + truseq_r1
    assert screen_terminal_soft_clip(seq, [35] * len(seq), 12, len(seq), side="right") == (12, 12)

    # 2. Partial TruSeq adapter with 1 sequencing error on right clip -> stripped
    noisy_adapter = "AGATCGGACGAGCACACG"
    seq2 = "ACGTACGTACGT" + noisy_adapter
    assert screen_terminal_soft_clip(seq2, [35] * len(seq2), 12, len(seq2), side="right") == (12, 12)

    # 3. Biological clip followed by TruSeq adapter -> preserves ONLY biological sequence
    seq3 = "ACGTACGTACGT" + bio + truseq_r1[:15]
    lo, hi = screen_terminal_soft_clip(seq3, [35] * len(seq3), 12, len(seq3), side="right")
    assert seq3[lo:hi] == bio

    # 4. 10x/SMARTer TSO 5' primer on left clip -> stripped, preserving biological suffix
    seq4 = tso_5p + bio + "ACGTACGTACGT"
    lo, hi = screen_terminal_soft_clip(seq4, [35] * len(seq4), 0, len(tso_5p) + len(bio), side="left")
    assert seq4[lo:hi] == bio

    # 5. Poly-A tail before 3' adapter -> both stripped
    seq5 = "ACGTACGTACGT" + bio + "AAAAAAAAAAAA" + truseq_r1[:14]
    lo, hi = screen_terminal_soft_clip(seq5, [35] * len(seq5), 12, len(seq5), side="right")
    assert seq5[lo:hi] == bio

    # 6. Low-quality decay tail (Q < 10) -> stripped, high-Q core kept
    seq6 = "ACGTACGTACGT" + bio + "GCTAGCTA"
    quals6 = [35] * (12 + len(bio)) + [2] * 8
    lo, hi = screen_terminal_soft_clip(seq6, quals6, 12, len(seq6), side="right")
    assert seq6[lo:hi] == bio


def test_one_sided_soft_clip_rescues_large_insertion_and_complex_delins(tmp_path):
    # Reference flank around 1-based pos 1000 (0-based 999)
    left_ref = "GCTAGCATGCTAGCATGCTAGCATGCTAGC"  # 30 bp covering 0-based [970, 1000)
    right_ref = "TGACTGACTGACTGACTGACTGACTGACTG"  # 30 bp covering 0-based [1000, 1030)
    large_ins = "CCGGAATTCCGGTTAACCGGAATT"  # 24 bp insertion at 0-based 1000 (1-based after 1000)

    # Variant: insertion of 24 bp right after 1-based pos 1000 (base0_start=base0_end=1000)
    variant = _fake_variant(
        "chr1", 1000, "", large_ins, upstream=left_ref, downstream=right_ref
    )

    bam_path = _write_indexed_bam(
        tmp_path / "large_ins.bam",
        [
            # Read 1: aligned on left [970, 1000), right soft-clipped into the 24-bp insertion + 12 bp downstream ref
            {
                "name": "r_right_clip",
                "ref_start": 970,
                "cigar": f"30M{len(large_ins) + 12}S",
                "seq": left_ref + large_ins + right_ref[:12],
            },
            # Read 2: left soft-clipped across 12 bp upstream ref + 24-bp insertion, aligned on right [1000, 1030)
            {
                "name": "r_left_clip",
                "ref_start": 1000,
                "cigar": f"{12 + len(large_ins)}S30M",
                "seq": left_ref[-12:] + large_ins + right_ref,
            },
            # Read 3: aligned on left [970, 1000) with a TruSeq adapter right clip -> MUST NOT be rescued
            {
                "name": "r_adapter_clip",
                "ref_start": 970,
                "cigar": "30M25S",
                "seq": left_ref + "AGATCGGAAGAGCACACGTCTGAAC",
            },
            # Read 4: reference read spanning [970, 1030)
            {
                "name": "r_ref",
                "ref_start": 970,
                "cigar": "60M",
                "seq": left_ref + right_ref,
            },
        ],
    )

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        # Default auto soft_clips rescues BOTH one-sided clipped alt reads and rejects the adapter clip
        ev_auto = ReadCollector().read_evidence_for_variant(variant, bam)
        assert {r.name for r in ev_auto.alt_reads} == {"r_right_clip", "r_left_clip"}
        assert {r.name for r in ev_auto.ref_reads} == {"r_ref"}
        assert all(r.allele == large_ins for r in ev_auto.alt_reads)

        # Strict none mode misses both one-sided clipped alt reads
        ev_none = ReadCollector(soft_clips="none").read_evidence_for_variant(variant, bam)
        assert ev_none.alt_reads == []
        assert {r.name for r in ev_none.ref_reads} == {"r_ref"}


def test_one_sided_soft_clip_rescues_large_deletion_only_when_downstream_ref_matches(tmp_path):
    left_ref = "GCTAGCATGCTAGCATGCTAGCATGCTAGC"  # [970, 1000)
    deleted_ref = "ATGCATGCATGCATGCATGC"  # 20 bp deleted [1000, 1020)
    right_ref = "TGACTGACTGACTGACTGACTGACTGACTG"  # [1020, 1050)

    variant = _fake_variant(
        "chr1", 1001, deleted_ref, "", upstream=left_ref, downstream=right_ref
    )

    bam_path = _write_indexed_bam(
        tmp_path / "large_del.bam",
        [
            # True deletion read: aligned [970, 1000), right clip matches downstream ref [1020, 1035)
            {
                "name": "r_true_del",
                "ref_start": 970,
                "cigar": "30M15S",
                "seq": left_ref + right_ref[:15],
            },
            # False unrelated clip at same position: MUST NOT match deletion
            {
                "name": "r_bogus_clip",
                "ref_start": 970,
                "cigar": "30M15S",
                "seq": left_ref + "CCCCCCCCCCCCCCC",
            },
            # Reference read spanning the locus
            {
                "name": "r_ref",
                "ref_start": 970,
                "cigar": "80M",
                "seq": left_ref + deleted_ref + right_ref,
            },
        ],
    )

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        ev = ReadCollector().read_evidence_for_variant(variant, bam)
        assert [r.name for r in ev.alt_reads] == ["r_true_del"]
        assert ev.alt_reads[0].allele == ""
        assert ev.alt_reads[0].suffix == right_ref[:15]
        assert [r.name for r in ev.ref_reads] == ["r_ref"]


def test_anchor_locked_consensus_and_sa_split_clips_vs_singletons_and_adapters(tmp_path):
    # SNV at 1-based 1011 (0-based 1010): A -> G inside a 30-bp aligned exon [1000, 1030)
    exon = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"  # 30 bp with alt 'G' at offset 10
    bio_clip = "CGTTAACGGTTAACGGTT"  # 18 bp biological cryptic-splice/complex flank
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCC"  # 28 bp TruSeq adapter
    singleton_junk = "TGCGATCGATCGATCGAT"
    sa_clip = "CTAGCTAGCTAGCTAACG"

    variant = _fake_variant("chr1", 1011, "A", "G")

    bam_path = _write_indexed_bam(
        tmp_path / "consensus_clips.bam",
        [
            # Two independent fragments with identical biological clip at anchor 1030 -> RETAINED
            {"name": "frag1", "ref_start": 1000, "cigar": f"30M{len(bio_clip)}S", "seq": exon + bio_clip},
            {"name": "frag2", "ref_start": 1000, "cigar": f"30M{len(bio_clip)}S", "seq": exon + bio_clip},
            # Two independent fragments with identical TruSeq adapter clip at anchor 1030 -> STRIPPED!
            {"name": "adap1", "ref_start": 1000, "cigar": f"30M{len(truseq)}S", "seq": exon + truseq},
            {"name": "adap2", "ref_start": 1000, "cigar": f"30M{len(truseq)}S", "seq": exon + truseq},
            # Single fragment with unique random clip -> DROPPED by consensus!
            {"name": "sing1", "ref_start": 1000, "cigar": f"30M{len(singleton_junk)}S", "seq": exon + singleton_junk},
            # Two independent fragments with identical SA chimeric split tag -> RETAINED
            {
                "name": "split1",
                "ref_start": 1000,
                "cigar": f"30M{len(sa_clip)}S",
                "seq": exon + sa_clip,
                "tags": {"SA": "chr2,5000,+,30S18M,60,0;"},
            },
            {
                "name": "split2",
                "ref_start": 1000,
                "cigar": f"30M{len(sa_clip)}S",
                "seq": exon + sa_clip,
                "tags": {"SA": "chr2,5000,+,30S18M,60,0;"},
            },
            # Singleton SA template-switching / rRNA chimera artifact -> DROPPED
            {
                "name": "sa_singleton",
                "ref_start": 1000,
                "cigar": "30M18S",
                "seq": exon + "GCTAGCTAGCTAGCATGC",
                "tags": {"SA": "chrM,1709,+,24S18M,35,0;"},
            },
        ],
    )

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        reads = {r.name: r for r in ReadCollector().allele_reads_overlapping_variant(variant, bam)}
        assert reads["frag1"].suffix.endswith(bio_clip)
        assert reads["frag2"].suffix.endswith(bio_clip)
        assert not reads["adap1"].suffix.endswith(truseq)
        assert len(reads["adap1"].suffix) == 19  # only aligned suffix [11:30]
        assert len(reads["adap2"].suffix) == 19
        assert len(reads["sing1"].suffix) == 19  # singleton dropped
        assert reads["split1"].suffix.endswith(sa_clip)  # multi-fragment SA split retained
        assert reads["split2"].suffix.endswith(sa_clip)
        assert len(reads["sa_singleton"].suffix) == 19  # singleton SA artifact dropped


def test_soft_clips_and_trimming_api_and_cli_options(tmp_path):
    assert SOFT_CLIP_MODES == ("auto", "none", "raw")
    rc_default = ReadCollector()
    assert rc_default.soft_clips == "auto"
    assert rc_default.trim_adapters is True
    assert rc_default.trim_poly_a is True
    assert not hasattr(rc_default, "use_soft_clipped_bases")
    assert not hasattr(rc_default, "soft_clip_policy")
    assert not hasattr(rc_default, "rescue_annotated_splice_clips")
    params = rc_default.collection_parameters()
    assert params["soft_clips"] == "auto"
    assert params["trim_adapters"] is True
    assert params["trim_poly_a"] is True
    assert "use_soft_clipped_bases" not in params
    assert "soft_clip_policy" not in params

    rc_none = ReadCollector(soft_clips="none")
    assert rc_none.soft_clips == "none"
    assert rc_none.collection_parameters()["soft_clips"] == "none"

    rc_raw = ReadCollector(soft_clips="raw", trim_adapters=False, trim_poly_a=False)
    assert rc_raw.soft_clips == "raw"
    assert rc_raw.trim_adapters is False
    assert rc_raw.trim_poly_a is False
    assert rc_raw.collection_parameters()["soft_clips"] == "raw"

    with pytest.raises(TypeError):
        ReadCollector(use_soft_clipped_bases=True)
    with pytest.raises(TypeError):
        ReadCollector(soft_clip_policy="rescue")
    with pytest.raises(TypeError):
        ReadCollector(rescue_annotated_splice_clips=False)
    with pytest.raises(ValueError, match="Unsupported soft_clips"):
        ReadCollector(soft_clips="invalid")
    with pytest.raises(ValueError, match="Unsupported soft_clips"):
        ReadCollector(soft_clips="rescue")

    # Orthogonal behavior: raw + default trimming strips TruSeq adapters and poly-A while
    # keeping singleton / short biological clips; raw + trim_adapters=False + trim_poly_a=False
    # keeps completely untouched clips verbatim.
    exon = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCC"
    poly_a = "A" * 18
    short_stub = "CTAG"
    variant = _fake_variant("chr1", 1011, "A", "G")
    bam_path = _write_indexed_bam(
        tmp_path / "orthogonal.bam",
        [
            {"name": "r_adap", "ref_start": 1000, "cigar": f"30M{len(truseq)}S", "seq": exon + truseq},
            {"name": "r_polya", "ref_start": 1000, "cigar": f"30M{len(poly_a)}S", "seq": exon + poly_a},
            {"name": "r_stub", "ref_start": 1000, "cigar": f"30M{len(short_stub)}S", "seq": exon + short_stub},
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        raw_trimmed = {
            r.name: r
            for r in ReadCollector(soft_clips="raw").allele_reads_overlapping_variant(variant, bam)
        }
        assert len(raw_trimmed["r_adap"].suffix) == 19
        assert len(raw_trimmed["r_polya"].suffix) == 19
        assert raw_trimmed["r_stub"].suffix.endswith(short_stub)

        raw_untouched = {
            r.name: r
            for r in ReadCollector(
                soft_clips="raw", trim_adapters=False, trim_poly_a=False
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert raw_untouched["r_adap"].suffix.endswith(truseq)
        assert raw_untouched["r_polya"].suffix.endswith(poly_a)
        assert raw_untouched["r_stub"].suffix.endswith(short_stub)

        # Turning off only adapter trimming leaves adapters intact in raw mode while still trimming poly-A
        raw_no_adap = {
            r.name: r
            for r in ReadCollector(
                soft_clips="raw", trim_adapters=False, trim_poly_a=True
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert raw_no_adap["r_adap"].suffix.endswith(truseq)
        assert len(raw_no_adap["r_polya"].suffix) == 19

    parser = make_parser()
    rc_cli_default = read_collector_from_args(parser.parse_args(["--bam", "x.bam"]))
    assert rc_cli_default.soft_clips == "auto"
    assert rc_cli_default.trim_adapters is True
    assert rc_cli_default.trim_poly_a is True

    rc_cli_none = read_collector_from_args(parser.parse_args(["--bam", "x.bam", "--soft-clips", "none"]))
    assert rc_cli_none.soft_clips == "none"

    rc_cli_raw = read_collector_from_args(
        parser.parse_args(["--bam", "x.bam", "--soft-clips", "raw", "--no-trim-adapters", "--no-trim-poly-a"])
    )
    assert rc_cli_raw.soft_clips == "raw"
    assert rc_cli_raw.trim_adapters is False
    assert rc_cli_raw.trim_poly_a is False

    with pytest.raises(SystemExit):
        parser.parse_args(["--bam", "x.bam", "--soft-clip-policy", "rescue"])


def test_resolve_soft_clipped_variant_interval_handles_micro_overalignment():
    # Complex delins: 10 bp ref -> 12 bp alt whose first 2 bp match ref and get aligned as M before 10S clip
    target = VariantClipTarget(
        base0_start_inclusive=100,
        base0_end_exclusive=110,
        trimmed_alt="ATCGTTAACCGG",
        upstream_refs=("GCTAGCATGCTAGC",),
        downstream_refs=("TGACTGACTGACTG",),
    )
    seq = "GCTAGCATGCTAGC" + "ATCGTTAACCGG" + "TGACTG"
    # Aligner aligned 14 bp upstream + 2 bp of alt onto ref [86, 102), then soft-clipped the remaining 16 bp
    rescue = resolve_soft_clipped_variant_interval(
        sequence=seq,
        base_qualities=[35] * len(seq),
        reference_blocks=((0, 16, 86, 102),),
        query_alignment_start=0,
        query_alignment_end=16,
        view_start=0,
        view_end=len(seq),
        target=target,
    )
    assert rescue is not None
    assert seq[rescue.read_start : rescue.read_end] == "ATCGTTAACCGG"
    assert rescue.retained_end == len(seq)


def test_minus_strand_large_deletion_one_sided_clip_rescue(tmp_path):
    left_ref = "GCTAGCATGCTAGCATGCTAGCATGCTAGC"  # 0-based [970, 1000)
    deleted_ref = "ATGCATGCATGCATGCATGC"  # 20 bp deleted [1000, 1020)
    right_ref = "TGACTGACTGACTGACTGACTGACTGACTG"  # 0-based [1020, 1050)

    variant = _fake_variant(
        "chr1", 1001, deleted_ref, "", upstream=left_ref, downstream=right_ref, strand="-"
    )
    bam_path = _write_indexed_bam(
        tmp_path / "minus_del.bam",
        [
            {"name": "r_right", "ref_start": 970, "cigar": "30M15S", "seq": left_ref + right_ref[:15]},
            {"name": "r_left", "ref_start": 1020, "cigar": "15S30M", "seq": left_ref[-15:] + right_ref},
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        ev = ReadCollector().read_evidence_for_variant(variant, bam)
        assert {r.name for r in ev.alt_reads} == {"r_right", "r_left"}


def test_microhomology_overalignment_with_discordant_clip_not_rescued():
    # Regression for real osteosarc H1-2 15-bp deletion with 7-bp microhomology:
    # read aligns across the 7-bp repeat and then soft-clips discordant bases ("AGACA").
    # Because 0 bases inside the actual soft clip match downstream ref, it must NOT be rescued.
    left_ref = "TCTTGGGCGCCGCCTTCTTAGGCTTGACAA"
    right_ref = "CCTTGGGCTTCACAGCCTTAGCAGCACTTT"
    target = VariantClipTarget(
        base0_start_inclusive=100,
        base0_end_exclusive=115,
        trimmed_alt="",
        upstream_refs=(left_ref,),
        downstream_refs=(right_ref,),
    )
    seq_right = left_ref + "CCTTGGG" + "AGACA"
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=seq_right,
            base_qualities=[35] * len(seq_right),
            reference_blocks=((0, len(left_ref) + 7, 100 - len(left_ref), 107),),
            query_alignment_start=0,
            query_alignment_end=len(left_ref) + 7,
            view_start=0,
            view_end=len(seq_right),
            target=target,
        )
        is None
    )

    seq_left = "GAACT" + "CTTAGGCTTGACAA" + right_ref
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=seq_left,
            base_qualities=[35] * len(seq_left),
            reference_blocks=((5, len(seq_left), 101, 101 + len(seq_left) - 5),),
            query_alignment_start=5,
            query_alignment_end=len(seq_left),
            view_start=0,
            view_end=len(seq_left),
            target=target,
        )
        is None
    )


def test_consensus_soft_clip_preserves_paired_mate_merging(tmp_path):
    # Paired fragment whose mate 1 clips at a multi-fragment consensus boundary
    # while mate 2 aligns across that boundary must still merge into one fragment.
    exon_left = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"  # 30 bp [1000, 1030)
    exon_right = "CGTTAACGGTTAACGGTTACGTACGTACGT"  # 30 bp [1030, 1060)
    variant = _fake_variant("chr1", 1011, "A", "G")

    bam_path = _write_indexed_bam(
        tmp_path / "paired_clip_merge.bam",
        [
            {"name": "pair1", "flag": 99, "ref_start": 1000, "cigar": "30M10S", "seq": exon_left + exon_right[:10]},
            {"name": "pair1", "flag": 147, "ref_start": 1005, "cigar": "55M", "seq": exon_left[5:] + exon_right},
            {"name": "other1", "flag": 0, "ref_start": 1000, "cigar": "30M12S", "seq": exon_left + exon_right[:12]},
            {"name": "other2", "flag": 0, "ref_start": 1000, "cigar": "30M12S", "seq": exon_left + exon_right[:12]},
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        reads = ReadCollector().allele_reads_overlapping_variant(variant, bam)
        names = [r.name for r in reads]
        assert names.count("pair1") == 1  # mates merged cleanly into one fragment
        by_name = {r.name: r for r in reads}
        assert by_name["pair1"].suffix.endswith(exon_right)
        assert by_name["other1"].suffix.endswith(exon_right[:12])
        assert by_name["other2"].suffix.endswith(exon_right[:12])


@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("length", [8, 12, 24, 100])
def test_mixed_clip_preserves_sequence_next_to_a_tail(side, length):
    clip = "CGTAGG" + "A" * length if side == "right" else "T" * length + "CCTACG"
    lo, hi = screen_terminal_soft_clip(clip, None, 0, len(clip), side=side)
    assert (lo, hi) == ((0, 6) if side == "right" else (length, length + 6))


@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("length", [5, 6, 7])
def test_short_exact_poly_a_trimmed_only_when_whole_clip(side, length):
    # Whole-clip 5-7 bp pure A/T tails (e.g. COLO829 CNIH3 reads) are trimmed,
    # while 5-7 bp A/T edges on longer mixed biological clips are preserved.
    pure = "A" * length if side == "right" else "T" * length
    lo, hi = screen_terminal_soft_clip(pure, None, 0, len(pure), side=side)
    assert hi == lo

    mixed = "CGTAGGTCCTTCGC" + "A" * length if side == "right" else "A" * length + "TCCTTCATAAGACTTTGG"
    lo_m, hi_m = screen_terminal_soft_clip(mixed, None, 0, len(mixed), side=side)
    assert (lo_m, hi_m) == (0, len(mixed))


def test_dark_cycle_poly_g_and_rc_poly_c_tails_trimmed_when_low_quality_enabled():
    # Real COLO829 2-color NextSeq/NovaSeq dark-cycle poly-G / RC poly-C tails (>= 10 bp)
    right_g = "TCCAACTAGGGGGGGGGGG"
    lo, hi = screen_terminal_soft_clip(right_g, None, 0, len(right_g), side="right", trim_low_quality=True)
    assert right_g[lo:hi] == "TCCAACTA"
    # Single mismatch with only 2 G's behind it preserves "TCCAAGGC" rather than
    # bridging across the C into adjacent sequence; >=3 G's behind a single
    # miscall trims the noisy poly-G cleanly.
    real_colo_g = "TCCAAGGCGGGGGGGGGGG"
    lo_r, hi_r = screen_terminal_soft_clip(real_colo_g, None, 0, len(real_colo_g), side="right", trim_low_quality=True)
    assert real_colo_g[lo_r:hi_r] == "TCCAAGGC"
    noisy_g = "TCCAAGGGGCGGGGGGGGGGG"
    lo_n, hi_n = screen_terminal_soft_clip(noisy_g, None, 0, len(noisy_g), side="right", trim_low_quality=True)
    assert noisy_g[lo_n:hi_n] == "TCCAA"
    # Left untouched when trim_low_quality=False (soft_clips="raw")
    lo_raw, hi_raw = screen_terminal_soft_clip(right_g, None, 0, len(right_g), side="right", trim_low_quality=False)
    assert (lo_raw, hi_raw) == (0, len(right_g))

    left_c = "CCCCCCCCCCAGGCCCTCCCGAATCAGAAA"
    lo_c, hi_c = screen_terminal_soft_clip(left_c, None, 0, len(left_c), side="left", trim_low_quality=True)
    assert left_c[lo_c:hi_c] == "AGGCCCTCCCGAATCAGAAA"

    # Shorter (<10 bp) G/C edges are preserved
    short_g = "TCCAACTAGGGGGGGGG"  # 9 G's
    lo_s, hi_s = screen_terminal_soft_clip(short_g, None, 0, len(short_g), side="right", trim_low_quality=True)
    assert (lo_s, hi_s) == (0, len(short_g))


def test_ont_ligation_adapter_trimmed_from_soft_clip_including_behind_polya():
    # ONT ligation Y-adapter (and stacked VNP + ligation behind a poly-A tail)
    clip = "ACGTCGAT" + "TGTACTTCGTTCAGTTACGTATTGCT"
    lo, hi = screen_terminal_soft_clip(clip, None, 0, len(clip), side="right")
    assert clip[lo:hi] == "ACGTCGAT"

    stacked_polya_vnp_lsk = (
        "AAAAAAAAAAAAAAA"
        + "GAAGATAGAGCGACAGGCAAGT"
        + "AGCAATACGTAACTGAACGAAGTACA"
    )
    lo2, hi2 = screen_terminal_soft_clip(
        stacked_polya_vnp_lsk, None, 0, len(stacked_polya_vnp_lsk), side="right"
    )
    assert lo2 == hi2


def test_fuzzy_partial_and_stacked_adapters_preserve_biological_boundaries():
    """#1042: Pass 2 scores overlaps cleanly (no 1-2 bp biological over-trim) and loops stacked adapters."""
    bio = "ACGTCGATGCAT"
    cases = [
        # Stacked full ONT ligation + ONT SSP on left
        ("left", "TGTACTTCGTTCAGTTACGTATTGCT" + "TTTCTGTTGGTGCTGATATTGCT" + bio),
        # Stacked full ONT VNP RC + ONT ligation RC on right
        ("right", bio + "GAAGATAGAGCGACAGGCAAGT" + "AGCAATACGTAACTGAACGAAGTACA"),
        # Stacked partial ONT VNP RC (14 bp) + partial ONT ligation RC (14 bp) on right
        ("right", bio + "GAAGATAGAGCGAC" + "AGCAATACGTAACT"),
        # Stacked partial ONT ligation (12 bp) + partial ONT SSP (15 bp) on left
        ("left", "TTACGTATTGCT" + "GGTGCTGATATTGCT" + bio),
        # 1-mismatch partial TruSeq (14 bp) adjacent to biological bases on right and left
        ("right", bio + "AGATCGCAAGAGCA"),
        ("left", "TGCTCTTGCGATCT" + bio),
        # Full TruSeq with deleted boundary base (edit=1): must not consume adjacent bio base
        ("right", bio + "GATCGGAAGAGCACACGTCTGAACTCCAGTCA"),
        ("left", "TGACTGGAGTTCAGACGTGTGCTCTTCCGATC" + bio),
    ]
    for side, clip in cases:
        lo, hi = screen_terminal_soft_clip(clip, None, 0, len(clip), side=side)
        assert clip[lo:hi] == bio, f"side={side}, clip={clip!r}, got={clip[lo:hi]!r}"

    # Order-independent stacked trimming with custom extra_adapters (inner listed before outer)
    inner_custom = "CGTACGTTAGCGTA"
    outer_custom = "GCTATGCAGTCAGT"
    stacked_custom = bio + inner_custom + outer_custom
    lo_c, hi_c = screen_terminal_soft_clip(
        stacked_custom,
        None,
        0,
        len(stacked_custom),
        side="right",
        extra_adapters=(inner_custom, outer_custom),
    )
    assert stacked_custom[lo_c:hi_c] == bio


def test_soft_clips_auto_orthogonal_trim_adapters_and_trim_poly_a_on_bam(tmp_path):
    """#1040: soft_clips='auto' honors trim_adapters and trim_poly_a orthogonally on BAM reads."""
    exon = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"  # 30 bp [1000, 1030), variant at 1011
    bio_flank = "CGTTAACGGTTAAC"  # 14 bp multi-fragment biological flank
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCC"  # 28 bp TruSeq adapter
    poly_a = "A" * 18
    singleton = "TTGGCCAATTGGCC"
    low_q_flank = "GCTAGCTAGCTAGC"
    variant = _fake_variant("chr1", 1011, "A", "G")

    # Use distinct anchor coords so each multi-fragment group forms its own consensus clip:
    # - bio_flank anchored at 1030 (2 fragments)
    # - truseq anchored at 1029 (2 fragments)
    # - poly_a anchored at 1028 (2 fragments)
    # - singleton anchored at 1027 (1 fragment -> dropped in auto regardless of trim flags)
    # - low_q_flank anchored at 1026 (2 fragments with Q=2 -> dropped in auto regardless of trim flags)
    bam_path = _write_indexed_bam(
        tmp_path / "auto_orthogonal.bam",
        [
            {"name": "bio1", "ref_start": 1000, "cigar": f"30M{len(bio_flank)}S", "seq": exon + bio_flank},
            {"name": "bio2", "ref_start": 1000, "cigar": f"30M{len(bio_flank)}S", "seq": exon + bio_flank},
            {"name": "adap1", "ref_start": 1000, "cigar": f"29M{len(truseq)}S", "seq": exon[:29] + truseq},
            {"name": "adap2", "ref_start": 1000, "cigar": f"29M{len(truseq)}S", "seq": exon[:29] + truseq},
            {"name": "pa1", "ref_start": 1000, "cigar": f"28M{len(poly_a)}S", "seq": exon[:28] + poly_a},
            {"name": "pa2", "ref_start": 1000, "cigar": f"28M{len(poly_a)}S", "seq": exon[:28] + poly_a},
            {"name": "sing1", "ref_start": 1000, "cigar": f"27M{len(singleton)}S", "seq": exon[:27] + singleton},
            {
                "name": "lq1",
                "ref_start": 1000,
                "cigar": f"26M{len(low_q_flank)}S",
                "seq": exon[:26] + low_q_flank,
                "quals": [35] * 26 + [2] * len(low_q_flank),
            },
            {
                "name": "lq2",
                "ref_start": 1000,
                "cigar": f"26M{len(low_q_flank)}S",
                "seq": exon[:26] + low_q_flank,
                "quals": [35] * 26 + [2] * len(low_q_flank),
            },
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        # 1. Default auto (trim_adapters=True, trim_poly_a=True)
        dflt = {r.name: r for r in ReadCollector(soft_clips="auto").allele_reads_overlapping_variant(variant, bam)}
        assert dflt["bio1"].suffix.endswith(bio_flank)
        assert not dflt["adap1"].suffix.endswith(truseq)
        assert not dflt["pa1"].suffix.endswith(poly_a)
        assert not dflt["sing1"].suffix.endswith(singleton)
        assert not dflt["lq1"].suffix.endswith(low_q_flank)

        # 2. auto + trim_adapters=False: adapter consensus kept, poly-A/singleton/low-Q still dropped
        no_ad = {
            r.name: r
            for r in ReadCollector(
                soft_clips="auto", trim_adapters=False, trim_poly_a=True
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert no_ad["bio1"].suffix.endswith(bio_flank)
        assert no_ad["adap1"].suffix.endswith(truseq)
        assert not no_ad["pa1"].suffix.endswith(poly_a)
        assert not no_ad["sing1"].suffix.endswith(singleton)
        assert not no_ad["lq1"].suffix.endswith(low_q_flank)

        # 3. auto + trim_poly_a=False: poly-A consensus kept, adapter/singleton/low-Q still dropped
        no_pa = {
            r.name: r
            for r in ReadCollector(
                soft_clips="auto", trim_adapters=True, trim_poly_a=False
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert no_pa["bio1"].suffix.endswith(bio_flank)
        assert not no_pa["adap1"].suffix.endswith(truseq)
        assert no_pa["pa1"].suffix.endswith(poly_a)
        assert not no_pa["sing1"].suffix.endswith(singleton)
        assert not no_pa["lq1"].suffix.endswith(low_q_flank)

        # 4. auto + both False: adapter & poly-A consensus kept, singleton & low-Q still dropped
        neither = {
            r.name: r
            for r in ReadCollector(
                soft_clips="auto", trim_adapters=False, trim_poly_a=False
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert neither["bio1"].suffix.endswith(bio_flank)
        assert neither["adap1"].suffix.endswith(truseq)
        assert neither["pa1"].suffix.endswith(poly_a)
        assert not neither["sing1"].suffix.endswith(singleton)
        assert not neither["lq1"].suffix.endswith(low_q_flank)


def test_read_end_profile_auto_unknown_profile_still_trims_builtin_in_raw_mode(tmp_path):
    """#1041: read_end_profile='auto' resolving to UNKNOWN_PROFILE must not disable built-in raw trimming."""
    from isovar import ReadEndProfile

    exon = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"  # 30 bp [1000, 1030)
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCC"
    short_polya = "AAAAAA"  # 6 bp whole-clip pure poly-A
    long_polya = "A" * 18
    bio_stub = "CTAG"
    variant = _fake_variant("chr1", 1011, "A", "G")

    # Only 4 reads (<20) -> auto inference returns insufficient_sample / UNKNOWN_PROFILE.
    bam_path = _write_indexed_bam(
        tmp_path / "small_auto_raw.bam",
        [
            {"name": "r_adap", "ref_start": 1000, "cigar": f"30M{len(truseq)}S", "seq": exon + truseq},
            {"name": "r_pa6", "ref_start": 1000, "cigar": f"30M{len(short_polya)}S", "seq": exon + short_polya},
            {"name": "r_pa18", "ref_start": 1000, "cigar": f"30M{len(long_polya)}S", "seq": exon + long_polya},
            {"name": "r_stub", "ref_start": 1000, "cigar": f"30M{len(bio_stub)}S", "seq": exon + bio_stub},
        ],
    )
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        auto_raw = ReadCollector(soft_clips="raw", read_end_profile="auto")
        resolved = auto_raw.resolve_for_alignment(bam)
        assert resolved.adapter_inference_report is not None
        assert resolved.adapter_inference_report.groups[0].status == "insufficient_sample"
        assert resolved.read_end_profile.adapters == ()

        reads = {r.name: r for r in auto_raw.allele_reads_overlapping_variant(variant, bam)}
        assert len(reads["r_adap"].suffix) == 19
        assert len(reads["r_pa6"].suffix) == 19
        assert len(reads["r_pa18"].suffix) == 19
        assert reads["r_stub"].suffix.endswith(bio_stub)

        # Explicitly disabling trimming still leaves clips untouched even with read_end_profile="auto".
        untouched = {
            r.name: r
            for r in ReadCollector(
                soft_clips="raw",
                read_end_profile="auto",
                trim_adapters=False,
                trim_poly_a=False,
            ).allele_reads_overlapping_variant(variant, bam)
        }
        assert untouched["r_adap"].suffix.endswith(truseq)
        assert untouched["r_pa6"].suffix.endswith(short_polya)
        assert untouched["r_pa18"].suffix.endswith(long_polya)

        # An explicit empty ReadEndProfile remains authoritative (no fallback to built-in adapters).
        explicit_empty = ReadCollector(
            soft_clips="raw",
            read_end_profile=ReadEndProfile("explicit-empty", adapters=()),
        )
        assert explicit_empty.uses_builtin_raw_clip_screening() is False
        exp_reads = {r.name: r for r in explicit_empty.allele_reads_overlapping_variant(variant, bam)}
        assert exp_reads["r_adap"].suffix.endswith(truseq)
        assert exp_reads["r_pa6"].suffix.endswith(short_polya)
        assert len(exp_reads["r_pa18"].suffix) == 19  # 18 bp >= ReadEndProfile.min_poly_a_length=12


def test_lazy_clip_targets_skip_transcript_loading_until_soft_clip_occurs(tmp_path):
    """#1024: Default screened ReadCollector never touches variant.transcripts on zero-read or unclipped loci."""
    left_ref = "GCTAGCATGCTAGCATGCTAGCATGCTAGC"  # 0-based [970, 1000)
    deleted_ref = "ATGCATGCATGCATGCATGC"        # 20 bp deleted [1000, 1020)
    right_ref = "TGACTGACTGACTGACTGACTGACTGACTG"  # 0-based [1020, 1050)
    base_variant = _fake_variant(
        "chr1", 1001, deleted_ref, "", upstream=left_ref, downstream=right_ref, strand="+"
    )
    access_count = 0

    class _CountingVariant:
        def __init__(self, inner):
            self._inner = inner

        @property
        def transcripts(self):
            nonlocal access_count
            access_count += 1
            return self._inner.transcripts

        def __getattr__(self, name):
            return getattr(self._inner, name)

    counting_v = _CountingVariant(base_variant)
    rc = ReadCollector()  # default soft_clips="auto"

    # 1. Zero-read locus: both single-variant and windowed batch paths avoid .transcripts.
    empty_bam = _write_indexed_bam(tmp_path / "empty.bam", [])
    with pysam.AlignmentFile(empty_bam, "rb") as bam:
        ev = rc.read_evidence_for_variant(counting_v, bam)
        assert len(ev.alt_reads) == 0 and len(ev.ref_reads) == 0
        windowed = list(rc.read_evidence_generator([counting_v, counting_v], bam))
        assert len(windowed) == 2
    assert access_count == 0

    # 2. Unclipped reads only: still never loads .transcripts or cDNA sequences.
    unclipped_bam = _write_indexed_bam(
        tmp_path / "unclipped.bam",
        [{"name": "ref1", "ref_start": 970, "cigar": "80M", "seq": left_ref + deleted_ref + right_ref}],
    )
    with pysam.AlignmentFile(unclipped_bam, "rb") as bam:
        ev = rc.read_evidence_for_variant(counting_v, bam)
        assert {r.name for r in ev.ref_reads} == {"ref1"}
        windowed = list(rc.read_evidence_generator([counting_v, counting_v], bam))
        assert len(windowed[0][1].ref_reads) == 1
    assert access_count == 0

    # 3. Once a terminal soft-clipped read arrives, .transcripts IS lazily loaded and rescues the deletion.
    clipped_bam = _write_indexed_bam(
        tmp_path / "clipped.bam",
        [{"name": "clip1", "ref_start": 970, "cigar": "30M15S", "seq": left_ref + right_ref[:15]}],
    )
    with pysam.AlignmentFile(clipped_bam, "rb") as bam:
        ev = rc.read_evidence_for_variant(counting_v, bam)
        assert {r.name for r in ev.alt_reads} == {"clip1"}
    assert access_count > 0


def test_resolve_soft_clips_and_cli_default_help_consistency():
    """Public resolve_soft_clips validates modes and CLI parsers declare explicit defaults."""
    from isovar import resolve_soft_clips
    from isovar.cli import isovar_isoforms, isovar_variant_rna_paths, isovar_viral

    assert resolve_soft_clips() == "auto"
    assert resolve_soft_clips(default="none") == "none"
    assert resolve_soft_clips(soft_clips="none") == "none"
    assert resolve_soft_clips(soft_clips="raw") == "raw"
    assert resolve_soft_clips(soft_clips="auto") == "auto"

    with pytest.raises(ValueError, match="soft_clips"):
        resolve_soft_clips(soft_clips="bogus")
    with pytest.raises(ValueError, match="soft_clips"):
        resolve_soft_clips(default="bogus")

    # Subcommands defaulting to none must show (default: none) in --help and attach no shadow attrs.
    viral_parser = isovar_viral.make_parser()
    assert "(default: none)" in viral_parser.format_help()
    viral_args = viral_parser.parse_args(
        ["--bam", "x.bam", "--genome-fasta", "g.fa", "--sample-id", "S1", "--output-dir", "out"]
    )
    assert not hasattr(viral_args, "_default_soft_clip_policy")
    assert not hasattr(viral_args, "default_soft_clip_policy")
    assert not hasattr(viral_args, "use_soft_clipped_bases")
    assert not hasattr(viral_args, "soft_clip_policy")
    assert read_collector_from_args(viral_args).soft_clips == "none"

    isoform_parser = isovar_isoforms.make_parser()
    reconstruct_sub = next(
        a.choices["reconstruct"]
        for a in isoform_parser._actions
        if getattr(a, "choices", None) and "reconstruct" in a.choices
    )
    assert "(default: none)" in reconstruct_sub.format_help()
    iso_args = isoform_parser.parse_args(
        [
            "reconstruct",
            "--bam", "x.bam",
            "--gene", "PRAME",
            "--sample-id", "S1",
            "--genome-fasta", "g.fa",
            "--gtf", "g.gtf",
            "--annotation-version", "1",
            "--output-dir", "out",
        ]
    )
    assert not hasattr(iso_args, "soft_clip_policy")
    assert read_collector_from_args(iso_args).soft_clips == "none"

    vrp_parser = isovar_variant_rna_paths.make_parser()
    assert "(default: none)" in vrp_parser.format_help()
    vrp_args = vrp_parser.parse_args(
        ["--bam", "x.bam", "--input", "in.json", "--source", "lib1", "--output", "out.json"]
    )
    assert not hasattr(vrp_args, "soft_clip_policy")
    assert read_collector_from_args(vrp_args).soft_clips == "none"

    # Default main parser defaults to auto.
    main_args = make_parser().parse_args(["--vcf", "v.vcf", "--bam", "x.bam"])
    assert not hasattr(main_args, "soft_clip_policy")
    assert read_collector_from_args(main_args).soft_clips == "auto"


def test_homopolymer_tail_match_unifies_soft_clip_and_read_end_scanners():
    """#1043 / #1051: soft-clip screening and read-end inference share LLR + X-drop homopolymer_tail_match."""
    from isovar import LibraryCalibration, ReadEndProfile, homopolymer_tail_match, infer_read_ends
    from isovar.read_end_inference import poly_a_matches
    from isovar.soft_clip_screening import (
        DARK_CYCLE_GC_MIN_LLR_BITS,
        DEFAULT_TAIL_ERROR_RATE,
        FULL_READ_POLY_A_MIN_LLR_BITS,
        MAX_HOMOPOLYMER_ERROR_RATE,
        MIN_EXACT_TAIL_BASES,
        MIN_POLY_A_CLIP_LENGTH,
        SOFT_CLIP_POLY_A_MIN_LLR_BITS,
        dark_cycle_gc_tail_length,
        poly_a_tail_length,
    )

    # Case-insensitive normalization and fail-early parameter validation
    assert homopolymer_tail_match("aaaaaaaa", "a") == (8, 0)
    assert homopolymer_tail_match("aaaaaaaa", "a", min_length=8, max_error_rate=0.0, min_llr_bits=0.0) == (8, 0)
    for bad_kwargs in (
        dict(edge="AAAAAAAA", base="AA"),
        dict(edge="AAAAAAAA", base="A", error_rate=0.0),
        dict(edge="AAAAAAAA", base="A", error_rate=0.5),
        dict(edge="AAAAAAAA", base="A", background_freq=0.0),
        dict(edge="AAAAAAAA", base="A", background_freq=0.96, error_rate=0.05),
        dict(edge="AAAAAAAA", base="A", min_llr_bits=-1.0),
        dict(edge="AAAAAAAA", base="A", xdrop_bits=0.0),
        dict(edge="AAAAAAAA", base="A", min_whole_clip_exact_length=0),
        dict(edge="AAAAAAAA", base="A", min_length=0),
        dict(edge="AAAAAAAA", base="A", max_error_rate=1.0),
    ):
        with pytest.raises(ValueError):
            homopolymer_tail_match(**bad_kwargs)

    # Soft-clip A/T and dark-cycle G/C helpers delegate directly to LLR homopolymer_tail_match
    for seq in ("AAAAA", "AAAAAAAC", "AAAAAAAA", "AAAAAAAACAAA", "A" * 10 + "C" + "A" * 12):
        assert poly_a_tail_length(seq, "A") == homopolymer_tail_match(
            seq,
            "A",
            error_rate=DEFAULT_TAIL_ERROR_RATE,
            background_freq=0.25,
            min_llr_bits=SOFT_CLIP_POLY_A_MIN_LLR_BITS,
            min_whole_clip_exact_length=MIN_EXACT_TAIL_BASES,
        )[0]
    for seq in ("GGGGGGGGG", "GGGGGGGGGG", "GGGGGGGGGGCGG", "GGGGGGGGGGCGGG"):
        assert dark_cycle_gc_tail_length(seq, "G") == homopolymer_tail_match(
            seq,
            "G",
            error_rate=DEFAULT_TAIL_ERROR_RATE,
            background_freq=0.25,
            min_llr_bits=DARK_CYCLE_GC_MIN_LLR_BITS,
        )[0]

    # LLR monotonicity & inner-boundary guarantee: adding a mismatch never creates a tail
    # from a non-tail, and every returned tail length terminates strictly on `base`.
    for err in (0.02, 0.05, 0.10, 0.15):
        for k in range(1, 15):
            pure = "A" * k + "CGTACGTACG"
            noisy = "C" + "A" * k + "CGTACGTACG"
            pure_len, _ = homopolymer_tail_match(pure, "A", error_rate=err, min_llr_bits=FULL_READ_POLY_A_MIN_LLR_BITS)
            noisy_len, _ = homopolymer_tail_match(noisy, "A", error_rate=err, min_llr_bits=FULL_READ_POLY_A_MIN_LLR_BITS)
            if pure_len == 0:
                assert noisy_len == 0
            if pure_len > 0:
                assert pure[pure_len - 1] == "A"
            if noisy_len > 0:
                assert noisy[noisy_len - 1] == "A"

    # Preserves 1-2 biological bases behind a mismatch while trimming genuine noisy tails.
    preserved_clip = "CGTACGTCGA" + "C" + "A" * 20
    lo, hi = screen_terminal_soft_clip(preserved_clip, None, 0, len(preserved_clip), side="right")
    assert preserved_clip[lo:hi] == "CGTACGTCGA" + "C"

    for noisy_tail in ("AAAC" + "A" * 16, "A" * 12 + "C" + "A" * 10):
        lo_t, hi_t = screen_terminal_soft_clip(noisy_tail, None, 0, len(noisy_tail), side="right")
        assert lo_t == hi_t

    # Real ONT R9 / direct-RNA noisy tails are rescued under ONT calibration, while
    # strict Illumina calibration rejects them and aligned AT-rich exons stay untouched.
    ont_cal = LibraryCalibration(empirical_error_rate=0.10, background_at_fraction=0.46, median_read_length=900)
    illumina_cal = LibraryCalibration(empirical_error_rate=0.02, background_at_fraction=0.46, median_read_length=101)
    ont_r9_noisy_t = "TCATTTTCTTTTTTTTTATTTTTT" + "CGTACGTACGTACG"
    assert homopolymer_tail_match(
        ont_r9_noisy_t, "T", error_rate=ont_cal.empirical_error_rate,
        background_freq=ont_cal.background_freq("T"), min_llr_bits=FULL_READ_POLY_A_MIN_LLR_BITS
    ) == (24, 4)
    assert homopolymer_tail_match(
        ont_r9_noisy_t, "T", error_rate=illumina_cal.empirical_error_rate,
        background_freq=illumina_cal.background_freq("T"), min_llr_bits=FULL_READ_POLY_A_MIN_LLR_BITS
    ) == (0, 0)

    ont_r9_noisy_t_read = "TCATTTTCTTTTTTTTTATTTTTT" + "CGTACGTACGTACG"
    ont_profile = ReadEndProfile("ont-cal", calibration=ont_cal)
    illumina_profile = ReadEndProfile("illumina-cal", calibration=illumina_cal)
    assert infer_read_ends(ont_r9_noisy_t_read, profile=ont_profile, trim_poly_a=True).sequence == "CGTACGTACGTACG"
    assert infer_read_ends(ont_r9_noisy_t_read, profile=illumina_profile, trim_poly_a=True).sequence == ont_r9_noisy_t_read
    ont_drna_noisy_a = "CGTACGTACG" + "AAAAAAAAGAACAAAAAAAAAT"
    assert infer_read_ends(ont_drna_noisy_a, profile=ont_profile, trim_poly_a=True).sequence == "CGTACGTACG"

    # Aligned AT-rich exons never trigger false poly-A hits across calibrations or defaults.
    for exon_seq in ("CGTACGTCGAAAGAAAAA", "CGTACGTCGAGAAAAAA", "TTTTTCTTTCGTACGTCG"):
        assert infer_read_ends(exon_seq, trim_poly_a=True).sequence == exon_seq
        assert infer_read_ends(exon_seq, profile=ont_profile, trim_poly_a=True).sequence == exon_seq
        assert infer_read_ends(exon_seq, profile=illumina_profile, trim_poly_a=True).sequence == exon_seq

    # Explicit ReadEndProfile(min_poly_a_length, max_poly_a_error_rate) still honors explicit bounds.
    clip_with_8a = "CGTACGTC" + "A" * 8
    lo8, hi8 = screen_terminal_soft_clip(clip_with_8a, None, 0, len(clip_with_8a), side="right")
    assert clip_with_8a[lo8:hi8] == "CGTACGTC"

    relaxed_profile = ReadEndProfile(
        "clip-like",
        min_poly_a_length=MIN_POLY_A_CLIP_LENGTH,
        max_poly_a_error_rate=MAX_HOMOPOLYMER_ERROR_RATE,
    )
    matches = poly_a_matches(clip_with_8a, relaxed_profile)
    assert len(matches) == 1
    assert (matches[0].start, matches[0].end, matches[0].errors) == (8, 16, 0)
    assert infer_read_ends(clip_with_8a, profile=relaxed_profile, trim_poly_a=True).sequence == "CGTACGTC"


def test_dark_cycle_poly_g_is_strand_aware_and_gated_by_library_calibration():
    """#1051: 2-color dark-cycle poly-G targets only 3' sequencing ends and respects long-read calibration."""
    from pathlib import Path
    from isovar import LibraryCalibration, ReadCollector

    bio = "TCCAACTAGC"
    # Forward read (is_reverse=False): 3' sequencing end is BAM right clip -> only right G trimmed
    fwd_r_g = bio + "G" * 12
    lo, hi = screen_terminal_soft_clip(fwd_r_g, None, 0, len(fwd_r_g), side="right", is_reverse=False)
    assert fwd_r_g[lo:hi] == bio
    fwd_l_g = "G" * 12 + bio
    assert screen_terminal_soft_clip(fwd_l_g, None, 0, len(fwd_l_g), side="left", is_reverse=False) == (0, len(fwd_l_g))
    fwd_r_c = bio + "C" * 12
    assert screen_terminal_soft_clip(fwd_r_c, None, 0, len(fwd_r_c), side="right", is_reverse=False) == (0, len(fwd_r_c))
    fwd_l_c = "C" * 12 + bio
    assert screen_terminal_soft_clip(fwd_l_c, None, 0, len(fwd_l_c), side="left", is_reverse=False) == (0, len(fwd_l_c))

    # Reverse read (is_reverse=True): 3' sequencing end is BAM left clip (RC of G = C) -> only left C trimmed
    rev_l_c = "C" * 12 + bio
    lo, hi = screen_terminal_soft_clip(rev_l_c, None, 0, len(rev_l_c), side="left", is_reverse=True)
    assert rev_l_c[lo:hi] == bio
    rev_r_g = bio + "G" * 12
    assert screen_terminal_soft_clip(rev_r_g, None, 0, len(rev_r_g), side="right", is_reverse=True) == (0, len(rev_r_g))
    rev_l_g = "G" * 12 + bio
    assert screen_terminal_soft_clip(rev_l_g, None, 0, len(rev_l_g), side="left", is_reverse=True) == (0, len(rev_l_g))
    rev_r_c = bio + "C" * 12
    assert screen_terminal_soft_clip(rev_r_c, None, 0, len(rev_r_c), side="right", is_reverse=True) == (0, len(rev_r_c))

    # Calibrated long-read library disables 2-color poly-G trimming, preserving GC-rich 5' UTR clips
    long_cal = LibraryCalibration(median_read_length=1500, trim_dark_cycle_poly_g=False)
    assert screen_terminal_soft_clip(
        fwd_r_g, None, 0, len(fwd_r_g), side="right", is_reverse=False, calibration=long_cal
    ) == (0, len(fwd_r_g))
    assert screen_terminal_soft_clip(
        rev_l_c, None, 0, len(rev_l_c), side="left", is_reverse=True, calibration=long_cal
    ) == (0, len(rev_l_c))

    # Real Illumina TP53 proline-rich BAM (wlos0001) incurs zero false poly-G/C cuts under calibration
    wlos_bam = Path(__file__).parent / "data/wlos0001_tp53/wlos0001-tp53.bam"
    with pysam.AlignmentFile(wlos_bam, "rb") as bam:
        rc = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        assert rc.adapter_inference_report is not None
        assert rc.adapter_inference_report.calibration.trim_dark_cycle_poly_g is True
        for read in bam:
            if read.is_unmapped or not read.query_sequence:
                continue
            lo_b, hi_b = rc.screened_query_bounds(read)
            assert lo_b <= read.query_alignment_start <= read.query_alignment_end <= hi_b


def test_soft_clip_rescue_empty_flanks_microhomology_and_indel_adapter_1061(tmp_path):
    """#1061: Bound unverified flank tails, rescue microhomology-overaligned indels with truncated blocks, catch 1-bp indel partials."""
    from isovar.soft_clip_screening import (
        VariantClipTarget,
        normalize_adapter_sequences,
        resolve_soft_clipped_variant_interval,
        trim_adapter_from_clip,
    )

    # 1. Empty downstream_refs/upstream_refs must bound retained_end to q_var_end (never retain junk beyond ALT)
    #    and require >= MIN_CLIP_RESCUE_BASES of ALT inside the actual soft clip.
    anchor = "CGTACGTACGTA"  # 12 bp aligned [100, 112)
    alt = "GCTAGCTA"  # 8 bp
    junk = "TTTTCCCCGGGG"
    seq_right = anchor + alt + junk
    target_no_flanks = VariantClipTarget(
        base0_start_inclusive=112,
        base0_end_exclusive=112,
        trimmed_alt=alt,
        upstream_refs=(),
        downstream_refs=(),
    )
    rescued = resolve_soft_clipped_variant_interval(
        sequence=seq_right,
        base_qualities=[35] * len(seq_right),
        reference_blocks=((0, 12, 100, 112),),
        query_alignment_start=0,
        query_alignment_end=12,
        view_start=0,
        view_end=len(seq_right),
        target=target_no_flanks,
    )
    assert rescued is not None
    assert (rescued.read_start, rescued.read_end) == (12, 20)
    assert rescued.retained_end == 20  # unverified trailing junk dropped

    # If the aligner already aligned all of alt (0 bp in clip), empty downstream_refs must NOT rescue via trailing junk.
    not_rescued = resolve_soft_clipped_variant_interval(
        sequence=seq_right,
        base_qualities=[35] * len(seq_right),
        reference_blocks=((0, 20, 100, 120),),
        query_alignment_start=0,
        query_alignment_end=20,
        view_start=0,
        view_end=len(seq_right),
        target=target_no_flanks,
    )
    assert not_rescued is None

    # 2. Microhomology-overaligned insertion: aligner maps 3 bp past base0=1012 (microhomology 'GCT'), then soft-clips
    #    remaining 6 bp 'AGCTAC' of the 9 bp insertion 'GCTAGCTAC'. Both compact and LocusRead paths must rescue ALT
    #    and truncate reference_blocks/reference_positions before the inserted bases.
    variant = _fake_variant("chr1", 1012, "", "GCTAGCTAC")
    # ref prefix [1000, 1012) = 12 bp, over-aligned 3 bp [1012, 1015) = 'GCT', then soft-clipped 6 bp 'AGCTAC'
    read_seq = "ACGTACGTACGT" + "GCT" + "AGCTAC"
    bam_path = _write_indexed_bam(
        tmp_path / "microhom_ins.bam",
        [
            {
                "name": "mh1",
                "ref_start": 1000,
                "cigar": "15M6S",
                "seq": read_seq,
                "qual": [35] * len(read_seq),
            }
        ],
    )
    collector = ReadCollector(soft_clips="auto")
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        ev = collector.read_evidence_for_variant(variant, bam)
        assert len(ev.alt_reads) == 1
        assert len(ev.ref_reads) == 0
        alt_read = ev.alt_reads[0]
        assert alt_read.allele == "GCTAGCTAC"
        # Over-aligned [1012, 1015) must be truncated from reference_blocks
        assert alt_read.reference_blocks == ((0, 12, 1000, 1012),)
        bam.reset()
        seg = next(bam.fetch("chr1"))
        lr = collector.locus_read_from_pysam_aligned_segment(
            seg,
            1012,
            1012,
            trimmed_base1_start=1012,
            trimmed_ref="",
            trimmed_alt="GCTAGCTAC",
            variant_clip_target=VariantClipTarget(1012, 1012, "GCTAGCTAC", (), ()),
        )
        assert lr is not None
        assert lr.sequence[lr.read_base0_start_inclusive : lr.read_base0_end_exclusive] == "GCTAGCTAC"
        assert all(p is None for p in lr.reference_positions[12:])

    # 3. trim_adapter_from_clip catches 1-bp deletion inside a partial right-edge adapter (SHW)
    #    and ignores short (< 8 bp) extra_adapters.
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCC"
    # 12-bp partial prefix of truseq with 1-bp deletion at index 5 -> 11 bp in read
    del_partial = truseq[:5] + truseq[6:12]
    bio_flank = "GCTAGTCATG"
    lo, hi = trim_adapter_from_clip(bio_flank + del_partial, side="right", adapters=(truseq,))
    assert (bio_flank + del_partial)[lo:hi] == bio_flank
    norm_with_short = normalize_adapter_sequences(["ACGT"])
    assert "ACGT" not in norm_with_short


def test_resolve_soft_clipped_variant_interval_rejects_wt_homopolymer_truncation_1071():
    """#1071: Wild-type reads truncated inside a homopolymer/repeat must never be rescued as indels."""
    # Right-side insA at left edge of a 10-bp poly-A homopolymer followed by non-A flank.
    target_ins_a = VariantClipTarget(
        base0_start_inclusive=112,
        base0_end_exclusive=112,
        trimmed_alt="A",
        upstream_refs=("ACGTACGTACGT",),
        downstream_refs=("AAAAAAAAAA" + "GCGTACGTAC",),
        trimmed_ref="",
    )
    # Wild-type read aligns 12 bp anchor + 4 A's, soft-clips 4 more A's (8 A's total, no flank):
    # mut_match == wt_match == 8, so cannot distinguish mutant from wild-type.
    wt_truncated = "ACGTACGTACGT" + "AAAA" + "AAAA"
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=wt_truncated,
            base_qualities=[35] * len(wt_truncated),
            reference_blocks=((0, 16, 100, 116),),
            query_alignment_start=0,
            query_alignment_end=16,
            view_start=0,
            view_end=len(wt_truncated),
            target=target_ins_a,
        )
        is None
    )

    # Deletion delAA inside the same 10-A homopolymer: WT truncated read must also be rejected.
    target_del_aa = VariantClipTarget(
        base0_start_inclusive=112,
        base0_end_exclusive=114,
        trimmed_alt="",
        upstream_refs=("ACGTACGTACGT",),
        downstream_refs=("AAAAAAAA" + "GCGTACGTAC",),
        trimmed_ref="AA",
    )
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=wt_truncated,
            base_qualities=[35] * len(wt_truncated),
            reference_blocks=((0, 16, 100, 116),),
            query_alignment_start=0,
            query_alignment_end=16,
            view_start=0,
            view_end=len(wt_truncated),
            target=target_del_aa,
        )
        is None
    )

    # Right-side insG in 6-G homopolymer (B16 Klf6 pattern):
    # WT read (6 G's aligned + 'AGAA' clipped) is rejected; mutant (7 G's + 'AGA' clipped) is rescued.
    target_ins_g = VariantClipTarget(
        base0_start_inclusive=112,
        base0_end_exclusive=112,
        trimmed_alt="G",
        upstream_refs=("ATTCTAGCTC",),
        downstream_refs=("GGGGGGAGAAGAAGGAGG",),
        trimmed_ref="",
    )
    wt_6g = "ATTCATTCTAGC" + "GGGGGG" + "AGAA"
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=wt_6g,
            base_qualities=[35] * len(wt_6g),
            reference_blocks=((0, 18, 100, 118),),
            query_alignment_start=0,
            query_alignment_end=18,
            view_start=0,
            view_end=len(wt_6g),
            target=target_ins_g,
        )
        is None
    )
    mut_7g = "ATTCATTCTAGC" + "GGGGGG" + "GAGA"
    rescued = resolve_soft_clipped_variant_interval(
        sequence=mut_7g,
        base_qualities=[35] * len(mut_7g),
        reference_blocks=((0, 18, 100, 118),),
        query_alignment_start=0,
        query_alignment_end=18,
        view_start=0,
        view_end=len(mut_7g),
        target=target_ins_g,
    )
    assert rescued is not None
    assert (rescued.read_start, rescued.read_end) == (12, 13)
    assert mut_7g[rescued.read_start : rescued.read_end] == "G"

    # Symmetric left-side WT homopolymer truncation must also be rejected.
    target_left_ins_a = VariantClipTarget(
        base0_start_inclusive=112,
        base0_end_exclusive=112,
        trimmed_alt="A",
        upstream_refs=("GCGTACGTAC" + "AAAAAAAAAA",),
        downstream_refs=("ACGTACGTACGT",),
        trimmed_ref="",
    )
    wt_left = "AAAA" + "AAAA" + "ACGTACGTACGT"
    assert (
        resolve_soft_clipped_variant_interval(
            sequence=wt_left,
            base_qualities=[35] * len(wt_left),
            reference_blocks=((4, 20, 108, 124),),
            query_alignment_start=4,
            query_alignment_end=20,
            view_start=0,
            view_end=len(wt_left),
            target=target_left_ins_a,
        )
        is None
    )
