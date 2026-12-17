# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for openvax/isovar#823 (Biognosys COLO829/HCC1395 MS misses)."""

from types import SimpleNamespace

import pysam
import pytest
from varcode import Variant

from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import trim_low_quality_flanks
from isovar.assembly import iterative_overlap_assembly
from isovar.cli.protein_sequence_args import make_protein_sequences_arg_parser
from isovar.cli.translation_args import protein_sequence_creator_kwargs_from_args
from isovar.dna import reverse_complement_dna
from isovar.protein_sequence_creator import ProteinSequenceCreator
from isovar.read_collector import ReadCollector
from isovar.reference_context import ReferenceContext
from isovar.variant_orf_helpers import match_variant_sequence_to_reference_context
from isovar.variant_sequence import VariantSequence

from .test_translation_regressions import _context, _genomic_allele, _read


# ---------------------------------------------------------------------------
# 1. CDKN2A: High-depth assembly cap merges top-K sequences instead of bailing
# ---------------------------------------------------------------------------


def test_assembly_cap_merges_top_supported_sequences_instead_of_bailing():
    """#823 (CDKN2A): exceeding max_assembly_sequences merges top-K instead of skipping."""
    # Two overlapping high-support sequences that should merge into a long sequence.
    left_frag = VariantSequence(
        prefix="ACGTACGTACGT",
        alt="A",
        suffix="TTGGCCAA",
        reads={f"left_{i}" for i in range(25)},
    )
    right_frag = VariantSequence(
        prefix="GTACGT",
        alt="A",
        suffix="TTGGCCAAGGCCTTAA",
        reads={f"right_{i}" for i in range(20)},
    )
    # Five 1-read sequencing-error singletons pushing n_after_collapse > max_assembly_sequences=3.
    noise = [
        VariantSequence(
            prefix=f"CCC{base}GT",
            alt="A",
            suffix=f"GGG{base}AA",
            reads={f"noise_{idx}"},
        )
        for idx, base in enumerate(["A", "C", "G", "T", "N"])
    ]
    result = iterative_overlap_assembly(
        [left_frag, right_frag] + noise,
        min_overlap_size=6,
        max_assembly_sequences=3,
    )
    merged_seqs = [seq for seq in result if seq.prefix == "ACGTACGTACGT" and seq.suffix == "TTGGCCAAGGCCTTAA"]
    assert len(merged_seqs) == 1
    assert len(merged_seqs[0].reads) == 45
    # Overflow singletons are still retained unmerged.
    assert any(seq.prefix == "CCCNGT" for seq in result)


def test_assembly_cap_zero_still_skips_merge():
    """max_assembly_sequences=0 explicitly disables greedy merging."""
    left_frag = VariantSequence(prefix="ACGTACGTACGT", alt="A", suffix="TTGGCCAA", reads={"r1", "r2"})
    right_frag = VariantSequence(prefix="GTACGT", alt="A", suffix="TTGGCCAAGGCCTTAA", reads={"r3", "r4"})
    result = iterative_overlap_assembly(
        [left_frag, right_frag],
        min_overlap_size=6,
        max_assembly_sequences=0,
    )
    assert not any(seq.prefix == "ACGTACGTACGT" and seq.suffix == "TTGGCCAAGGCCTTAA" for seq in result)
    assert len(result) == 2


# ---------------------------------------------------------------------------
# 2. NOMO2: Exon-5'-boundary prefix anchoring when variant is <10 nt from edge
# ---------------------------------------------------------------------------


def _fake_transcript(tx_id, strand, exon_intervals, sequence):
    exons = [SimpleNamespace(start=a, end=b) for a, b in exon_intervals]
    return SimpleNamespace(
        id=tx_id,
        strand=strand,
        exon_intervals=tuple(exon_intervals),
        exons=tuple(exons),
        sequence=sequence,
        contig="16",
        genome=None,
    )


@pytest.mark.parametrize("strand", ["+", "-"])
def test_exon_5p_boundary_anchors_short_prefix_with_strong_downstream_suffix(strand):
    """#823 (NOMO2): variant 5 nt from exon 5' edge anchors reading frame when downstream matches."""
    # Variant sits 5 nt downstream of exon 5' boundary:
    # + strand: exon (100, 300), variant at 105 (5 nt from 100)
    # - strand: exon (100, 300), variant at 295 (5 nt from 300)
    var_pos = 105 if strand == "+" else 295
    variant = Variant("16", var_pos, _genomic_allele("C", strand), _genomic_allele("T", strand), "GRCh38")
    tx = _fake_transcript("ENST_EXON_EDGE", strand, [(100, 300)], "A" * 201)

    cdna_prefix_5 = "GCTAG"
    cdna_suffix_30 = "TTCATCGACTCCGAGCCCGCCCTGGTGCTG"
    ref_prefix_20 = "ACACACACACACACA" + cdna_prefix_5
    context = ReferenceContext(
        strand=strand,
        sequence_before_variant_locus=ref_prefix_20,
        sequence_at_variant_locus="C",
        sequence_after_variant_locus=cdna_suffix_30,
        offset_to_first_complete_codon=0,
        contains_start_codon=False,
        overlaps_start_codon=False,
        contains_five_prime_utr=False,
        amino_acids_before_variant="HTHTH",
        variant=variant,
        transcripts=[tx],
        translation_table=1,
    )

    read = _read(cdna_prefix_5, "T", cdna_suffix_30, "r1", strand)
    vseq = VariantSequence(read.prefix, read.allele, read.suffix, [read])
    orf = match_variant_sequence_to_reference_context(
        vseq,
        context,
        min_transcript_prefix_length=10,
        max_transcript_mismatches=2,
    )
    assert orf is not None
    assert orf.variant_cdna_interval_start == 5
    assert orf.num_mismatches_before_variant == 0
    assert orf.num_mismatches_after_variant == 0

    # Guardrail 1: mismatch in the short 5' exon prefix must still be rejected.
    bad_prefix_read = _read("ACTAG", "T", cdna_suffix_30, "r_bad_p", strand)
    assert match_variant_sequence_to_reference_context(
        VariantSequence(bad_prefix_read.prefix, bad_prefix_read.allele, bad_prefix_read.suffix, [bad_prefix_read]),
        context,
        min_transcript_prefix_length=10,
        max_transcript_mismatches=2,
    ) is None

    # Guardrail 2: mismatched/intronic downstream suffix must still be rejected.
    bad_suffix_read = _read(cdna_prefix_5, "T", "GGGGGGGGGG" + cdna_suffix_30[10:], "r_bad_s", strand)
    assert match_variant_sequence_to_reference_context(
        VariantSequence(bad_suffix_read.prefix, bad_suffix_read.allele, bad_suffix_read.suffix, [bad_suffix_read]),
        context,
        min_transcript_prefix_length=10,
        max_transcript_mismatches=2,
    ) is None

    # Guardrail 3: too-short combined context (< 20 nt) must still be rejected.
    short_suffix_read = _read(cdna_prefix_5, "T", cdna_suffix_30[:10], "r_short_s", strand)
    assert match_variant_sequence_to_reference_context(
        VariantSequence(short_suffix_read.prefix, short_suffix_read.allele, short_suffix_read.suffix, [short_suffix_read]),
        context,
        min_transcript_prefix_length=10,
        max_transcript_mismatches=2,
    ) is None

    # Guardrail 4: mid-exon variant (exon_5p_dist=50 >= 10) with a 5-nt read prefix is rejected.
    mid_variant = Variant("16", 150, _genomic_allele("C", strand), _genomic_allele("T", strand), "GRCh38")
    mid_context = ReferenceContext(
        strand=strand,
        sequence_before_variant_locus=ref_prefix_20,
        sequence_at_variant_locus="C",
        sequence_after_variant_locus=cdna_suffix_30,
        offset_to_first_complete_codon=0,
        contains_start_codon=False,
        overlaps_start_codon=False,
        contains_five_prime_utr=False,
        amino_acids_before_variant="HTHTH",
        variant=mid_variant,
        transcripts=[tx],
        translation_table=1,
    )
    assert match_variant_sequence_to_reference_context(
        vseq,
        mid_context,
        min_transcript_prefix_length=10,
        max_transcript_mismatches=2,
    ) is None


# ---------------------------------------------------------------------------
# 3. GALK2: Exon-splice-verified soft-clip rescue
# ---------------------------------------------------------------------------


def _write_bam(path, contig, contig_len, segments):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": contig_len}]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in segments:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["name"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = 0
            seg.reference_start = spec["ref_start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec["cigar"]
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            out.write(seg)
    pysam.sort("--no-PG", "-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def test_splice_verified_soft_clip_rescue_right_and_overaligned(tmp_path):
    """#823 (GALK2): rescue right soft clips matching the adjacent downstream exon."""
    # Exon 1: 1-based 101..150 (0-based [100, 150)), variant at 1-based 136 (G>T), 14 bp from donor.
    # Exon 2: 1-based 501..560 (0-based [500, 560)), sequence starts with GCCAAGTTGATAGAATTTAGTCCT.
    exon1_seq = "A" * 35 + "G" + "C" * 14  # 50 bp; index 35 is 1-based 136
    exon2_seq = "GCCAAGTTGATAGAATTTAGTCCTCTGAGGGCCATGGATCAACTGAAAGGCTTAGGGCCC"  # 60 bp
    assert len(exon1_seq) == 50 and len(exon2_seq) == 60

    tx = _fake_transcript("ENST_GALK2_SYN", "+", [(101, 150), (501, 560)], exon1_seq + exon2_seq)
    variant = Variant("chr15", 136, "G", "T", genome=None)
    # Attach synthetic transcript metadata directly on the variant for testing.
    class _VariantWithTx:
        def __init__(self, inner, transcripts):
            self._inner = inner
            self.transcripts = transcripts

        def __getattr__(self, name):
            return getattr(self._inner, name)

    wrapped_variant = _VariantWithTx(variant, [tx])

    alt_exon1 = "A" * 35 + "T" + "C" * 14  # 50 bp
    clip_good = exon2_seq[:24]  # 24 bp exact match to exon 2
    clip_noise = "TTTTAAAACCCCGGGGTTTTAAAA"  # 24 bp non-matching clip
    clip_short = exon2_seq[:4]  # < 6 bp seed

    bam_path = _write_bam(
        tmp_path / "galk2_clips.bam",
        "chr15",
        1000,
        [
            # Exact exon boundary (ref_end=150) + 24 bp matching right soft clip
            {"name": "r_exact", "ref_start": 100, "cigar": [(0, 50), (4, 24)], "seq": alt_exon1 + clip_good},
            # Over-aligned by 1 bp past donor (ref_end=151, base 'G' matches exon2[0]) + 23 bp clip
            {"name": "r_over1", "ref_start": 100, "cigar": [(0, 51), (4, 23)], "seq": alt_exon1 + clip_good},
            # Non-matching adapter/noise clip must NOT be rescued
            {"name": "r_noise", "ref_start": 100, "cigar": [(0, 50), (4, 24)], "seq": alt_exon1 + clip_noise},
            # Short (<6 bp) clip must NOT be rescued
            {"name": "r_short", "ref_start": 100, "cigar": [(0, 50), (4, 4)], "seq": alt_exon1 + clip_short},
        ],
    )

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        # Default compact path
        rc = ReadCollector()
        ev = rc.read_evidence_for_variant(wrapped_variant, bam)
        by_name = {r.name: r for r in ev.alt_reads}

        # r_exact and r_over1 both rescue all 24 bp of exon 2 with exact splice junction (150, 500)
        for name in ("r_exact", "r_over1"):
            r = by_name[name]
            assert r.suffix == "C" * 14 + clip_good
            assert (150, 500) in r.splice_junctions
            assert r.reference_blocks[-1][2:] == (500, 524)

        # r_noise and r_short stay strictly clipped at exon 1
        assert by_name["r_noise"].suffix == "C" * 14
        assert by_name["r_noise"].splice_junctions == ()
        assert by_name["r_short"].suffix == "C" * 14
        assert by_name["r_short"].splice_junctions == ()

        # Non-compact LocusRead path produces identical sequences and coordinates
        locus_reads = {r.name: r for r in rc.locus_reads_overlapping_variant(bam, wrapped_variant)}
        assert locus_reads["r_exact"].sequence == alt_exon1 + clip_good
        assert locus_reads["r_exact"].reference_positions[-24:] == list(range(500, 524))
        assert (150, 500) in locus_reads["r_exact"].splice_junctions
        assert locus_reads["r_over1"].sequence == alt_exon1 + clip_good
        assert locus_reads["r_over1"].reference_positions[-24:] == list(range(500, 524))

        # Disabling rescue restores strict clip exclusion and records setting
        rc_off = ReadCollector(rescue_annotated_splice_clips=False)
        assert rc_off.collection_parameters()["rescue_annotated_splice_clips"] is False
        ev_off = rc_off.read_evidence_for_variant(wrapped_variant, bam)
        off_by_name = {r.name: r for r in ev_off.alt_reads}
        assert off_by_name["r_exact"].suffix == "C" * 14
        assert off_by_name["r_exact"].splice_junctions == ()

        # Windowed read_evidence_generator batch path rescues identically
        second_variant = _VariantWithTx(Variant("chr15", 130, "A", "G", genome=None), [tx])
        batch_out = list(rc.read_evidence_generator([second_variant, wrapped_variant], bam))
        batch_by_name = {r.name: r for r in batch_out[1][1].alt_reads}
        assert batch_by_name["r_exact"].suffix == "C" * 14 + clip_good
        assert (150, 500) in batch_by_name["r_exact"].splice_junctions


def test_splice_verified_soft_clip_rescue_skips_ambiguous_isoform_ties(tmp_path):
    """When two distinct downstream exons tie identically on a clip, rescue refuses to guess."""
    exon1_seq = "A" * 35 + "G" + "C" * 14
    shared_prefix = "GCCAAGTTGATAGAATTTAGTCCT"
    tx_a = _fake_transcript("ENST_A", "+", [(101, 150), (501, 560)], exon1_seq + shared_prefix + "A" * 36)
    tx_b = _fake_transcript("ENST_B", "+", [(101, 150), (701, 760)], exon1_seq + shared_prefix + "T" * 36)

    class _VariantWithTx:
        def __init__(self, inner, transcripts):
            self._inner = inner
            self.transcripts = transcripts

        def __getattr__(self, name):
            return getattr(self._inner, name)

    wrapped = _VariantWithTx(Variant("chr15", 136, "G", "T", genome=None), [tx_a, tx_b])
    alt_exon1 = "A" * 35 + "T" + "C" * 14
    bam_path = _write_bam(
        tmp_path / "ambig_clips.bam",
        "chr15",
        1000,
        [{"name": "r_tie", "ref_start": 100, "cigar": [(0, 50), (4, 24)], "seq": alt_exon1 + shared_prefix}],
    )
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        ev = ReadCollector().read_evidence_for_variant(wrapped, bam)
        r, = ev.alt_reads
        assert r.suffix == "C" * 14
        assert r.splice_junctions == ()


def test_splice_verified_soft_clip_rescue_left_minus_strand(tmp_path):
    """Left soft clip rescue matches adjacent exon on negative strand without fabricating bases."""
    # Minus strand transcript: exons ordered 5'->3' in transcript (high to low genomic coords):
    # Exon 1 (upstream in tx, right in genome): 1-based 501..550 (0-based [500, 550))
    # Exon 2 (enclosing variant): 1-based 301..350 (0-based [300, 350)), variant at 1-based 315
    # Exon 3 (downstream in tx, left in genome): 1-based 101..150 (0-based [100, 150))
    ex1_genomic = "A" * 50
    ex2_genomic = "T" * 14 + "G" + "C" * 35  # 50 bp; index 14 is 1-based 315
    ex3_genomic = "ATGCGATCGATCGATCGATCGATCGATCGATCGATGCCAAGTTGATAGAA"  # 50 bp
    # Transcript sequence (5'->3' on minus strand) = rc(ex1) + rc(ex2) + rc(ex3)
    tx_seq = reverse_complement_dna(ex1_genomic) + reverse_complement_dna(ex2_genomic) + reverse_complement_dna(ex3_genomic)
    tx = _fake_transcript("ENST_MINUS_SYN", "-", [(501, 550), (301, 350), (101, 150)], tx_seq)

    class _VariantWithTx:
        def __init__(self, inner, transcripts):
            self._inner = inner
            self.transcripts = transcripts

        def __getattr__(self, name):
            return getattr(self._inner, name)

    wrapped = _VariantWithTx(Variant("chr7", 315, "G", "A", genome=None), [tx])
    alt_ex2 = "T" * 14 + "A" + "C" * 35
    left_clip = ex3_genomic[-20:]

    bam_path = _write_bam(
        tmp_path / "minus_left_clip.bam",
        "chr7",
        1000,
        [{"name": "r_left", "ref_start": 300, "cigar": [(4, 20), (0, 50)], "seq": left_clip + alt_ex2}],
    )
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        ev = ReadCollector().read_evidence_for_variant(wrapped, bam)
        r, = ev.alt_reads
        assert r.prefix == left_clip + "T" * 14
        assert (150, 300) in r.splice_junctions
        assert r.reference_blocks[0] == (0, 20, 130, 150)


# ---------------------------------------------------------------------------
# 4. EPHB4: Low-quality flanking base trimming preserves full consensus support
# ---------------------------------------------------------------------------


def test_trim_low_quality_flanks_preserves_allele_and_slices_blocks():
    """trim_low_quality_flanks trims outward from the variant and keeps reference_blocks aligned."""
    read = AlleleRead(
        prefix="ACGTACGT",  # len 8
        allele="G",         # len 1 (high quality)
        suffix="TTGGCCAA",  # len 8
        name="r1",
        reference_blocks=((0, 17, 100, 117),),
        quality_scores=(30, 30, 2, 30, 30, 30, 30, 30, 30, 30, 30, 30, 7, 30, 30, 30, 30),
    )
    trimmed, = trim_low_quality_flanks([read], min_flank_base_quality=10)
    # Prefix stops before Q=2 at index 2 -> keeps indices 3..8 ("TACGT", len 5)
    # Suffix stops before Q=7 at index 12 (suffix[3]) -> keeps suffix[:3] ("TTG", len 3)
    assert trimmed.prefix == "TACGT"
    assert trimmed.allele == "G"
    assert trimmed.suffix == "TTG"
    assert trimmed.quality_scores == (30, 30, 30, 30, 30, 30, 30, 30, 30)
    assert trimmed.reference_blocks == ((0, 9, 103, 112),)

    # Reads whose variant allele itself sits inside a dead terminal low-Q tail
    # (Mott inward trimming consumes the variant locus) are excluded from cDNA
    # assembly when clean variant-spanning reads exist, and retained untouched
    # when every read at the locus is low-Q.
    low_allele = AlleleRead(
        prefix="ACGT", allele="G", suffix="TTGG", name="r_low_allele", quality_scores=(0,) * 9
    )
    # Unmodified high-Q or missing-Q reads return exact original object
    hq = AlleleRead(prefix="ACGT", allele="G", suffix="TTGG", name="r2", quality_scores=(30,) * 9)
    noq = AlleleRead(prefix="ACGT", allele="G", suffix="TTGG", name="r3", quality_scores=None)
    out = trim_low_quality_flanks([hq, noq, low_allele], min_flank_base_quality=10)
    assert len(out) == 2 and out[0] is hq and out[1] is noq
    assert trim_low_quality_flanks([low_allele], min_flank_base_quality=10) == [low_allele]


def test_low_quality_flank_errors_do_not_truncate_balanced_49aa_protein(monkeypatch):
    """#823 (EPHB4): scattered Q2-Q7 3'-tail errors no longer drag 49-aa support below 0.85."""
    variant = Variant("7", 1000, "G", "A", "GRCh38")
    # 74 nt prefix + 1 nt alt + 74 nt suffix = 149 nt -> 49 aa protein
    ref_prefix = ("GCT" * 25)[:74]
    ref_suffix = ("ACG" * 25)[:74]
    context = _context(variant, "+", ref_prefix, ref_suffix)
    monkeypatch.setattr(
        "isovar.protein_sequence_creator.reference_contexts_for_variant",
        lambda *args, **kwargs: [context],
    )

    reads = []
    # 38 clean full-length high-Q reads (38/58 = 65.5% < 85%)
    for i in range(38):
        reads.append(AlleleRead(
            prefix=ref_prefix,
            allele="A",
            suffix=ref_suffix,
            name=f"clean_{i}",
            quality_scores=(35,) * 149,
        ))
    # 20 reads with a single Q2..Q7 non-synonymous Illumina error in the 3' suffix
    for i in range(20):
        # First base of codon (0-based 2, 5, 8, ... after variant's 2nd/3rd codon bases)
        err_pos = 20 + 3 * (i % 15)
        bad_base = "T" if ref_suffix[err_pos] != "T" else "C"
        noisy_suffix = ref_suffix[:err_pos] + bad_base + ref_suffix[err_pos + 1:]
        quals = [35] * 149
        quals[74 + 1 + err_pos] = 2 + (i % 6)  # Q=2..7
        reads.append(AlleleRead(
            prefix=ref_prefix,
            allele="A",
            suffix=noisy_suffix,
            name=f"noisy_{i}",
            quality_scores=tuple(quals),
        ))

    # Default (min_flank_base_quality=10) trims the Q2-Q7 tail errors so all 58 reads
    # support the full 49-aa protein in balanced mode!
    creator_default = ProteinSequenceCreator(protein_sequence_preference="balanced")
    prots_default = creator_default.protein_sequences_from_assessment(
        creator_default.assess_variant_reads(variant, reads)
    )
    assert len(prots_default[0].amino_acids) == 49
    assert prots_default[0].num_supporting_fragments == 58

    # Disabling flank quality trimming reproduces the old EPHB4 truncation (< 49 aa).
    creator_no_trim = ProteinSequenceCreator(
        protein_sequence_preference="balanced",
        min_flank_base_quality=0,
    )
    prots_no_trim = creator_no_trim.protein_sequences_from_assessment(
        creator_no_trim.assess_variant_reads(variant, reads)
    )
    assert len(prots_no_trim[0].amino_acids) < 49


def test_min_flank_base_quality_cli_round_trip():
    """--min-flank-base-quality matches ProteinSequenceCreator defaults and overrides cleanly."""
    parser = make_protein_sequences_arg_parser()
    default_args = parser.parse_args(["--bam", "x.bam", "--vcf", "x.vcf"])
    assert (
        ProteinSequenceCreator(**protein_sequence_creator_kwargs_from_args(default_args)).settings()
        == ProteinSequenceCreator().settings()
    )
    custom_args = parser.parse_args(["--bam", "x.bam", "--vcf", "x.vcf", "--min-flank-base-quality", "0"])
    assert protein_sequence_creator_kwargs_from_args(custom_args)["min_flank_base_quality"] == 0


def test_splice_clip_targets_skip_gtf_only_genome_without_transcript_fasta():
    """GTF-only pyensembl.Genome without transcript FASTAs must not crash ReadCollector (#831)."""
    from isovar.read_collector import _annotated_splice_clip_targets_for_variant

    class _TxNoFasta:
        exons = [SimpleNamespace(start=101, end=150), SimpleNamespace(start=501, end=560)]
        strand = "+"

        @property
        def sequence(self):
            raise ValueError("Missing transcript FASTA source")

    class _VariantWithTx:
        def __init__(self, inner, transcripts):
            self._inner = inner
            self.transcripts = transcripts

        def __getattr__(self, name):
            return getattr(self._inner, name)

    wrapped = _VariantWithTx(Variant("chr15", 136, "G", "T", genome=None), [_TxNoFasta()])
    assert _annotated_splice_clip_targets_for_variant(wrapped) is None


# ---------------------------------------------------------------------------
# 5. #834: Oscillating ONT direct-RNA dips & dangling post-indel trimback
# ---------------------------------------------------------------------------


def test_trim_low_quality_flanks_preserves_oscillating_ont_direct_rna_reads():
    """#834: pervasive interior Q5-Q9 pore-context dips must not amputate ONT direct-RNA flanks."""
    # Construct reads with 6 interior Q6-Q9 dips across +/-60 bp, surrounded by Q15-Q30 bases.
    prefix = "ACGT" * 15  # 60 bp
    suffix = "TGCA" * 15  # 60 bp
    quals = [22] * 121
    for pos in (10, 25, 40, 52, 65, 80, 95, 110):
        quals[pos] = 7
    reads = [
        AlleleRead(
            prefix=prefix,
            allele="G",
            suffix=suffix,
            name=f"drna_{i}",
            quality_scores=tuple(quals),
        )
        for i in range(3)
    ]
    out = trim_low_quality_flanks(reads, min_flank_base_quality=10)
    assert out == reads
    assert all(r.prefix == prefix and r.suffix == suffix for r in out)

    # Contrast: terminal read-end decay (never recovers outward) still trims cleanly!
    tail_quals = [35] * 61 + [35] * 40 + [8, 7, 6, 5, 4, 3, 2, 2, 2, 2] + [2] * 10
    decay_read = AlleleRead(
        prefix=prefix,
        allele="G",
        suffix=suffix,
        name="illumina_tail",
        quality_scores=tuple(tail_quals),
    )
    trimmed_decay, = trim_low_quality_flanks([decay_read], min_flank_base_quality=10)
    assert trimmed_decay.prefix == prefix
    assert trimmed_decay.suffix == suffix[:40]


def test_trim_low_quality_flanks_pulls_back_dangling_post_indel_homopolymer_tail():
    """#834: trimming right at a low-Q homopolymer indel must not leave a shifted block that poisons consensus."""
    # Clean read: continuous alignment across 20 bp prefix + 1 bp alt + 20 bp suffix.
    # Noisy read: 1-bp CIGAR deletion at suffix[10] followed by a 2-bp homopolymer block
    # and a Q5 base at suffix[12]. Slicing at suffix[12] would leave a shifted 2-bp block
    # (31, 33, 132, 134) that conflicts with the clean read's (31, 33, 131, 133).
    prefix = "ACGT" * 5
    suffix = "TGCA" * 2 + "AAAA" + "TGCA" * 2
    noisy_quals = [35] * 21 + [35] * 12 + [5, 5, 35, 35, 35, 35, 35, 35]
    noisy = AlleleRead(
        prefix=prefix,
        allele="G",
        suffix=suffix,
        name="noisy_indel",
        reference_blocks=((0, 31, 100, 131), (31, 41, 132, 142)),
        quality_scores=tuple(noisy_quals),
    )
    trimmed, = trim_low_quality_flanks([noisy], min_flank_base_quality=10)
    # Pulled back past the 1-bp deletion at query offset 31 -> suffix len 10, single clean block!
    assert len(trimmed.suffix) == 10
    assert trimmed.reference_blocks == ((0, 31, 100, 131),)

    # Real exon-exon intron (ref gap >= 20) is NEVER pulled back.
    spliced = AlleleRead(
        prefix=prefix,
        allele="G",
        suffix=suffix,
        name="spliced_read",
        reference_blocks=((0, 31, 100, 131), (31, 41, 1131, 1141)),
        quality_scores=tuple(noisy_quals),
    )
    trimmed_spliced, = trim_low_quality_flanks([spliced], min_flank_base_quality=10)
    assert len(trimmed_spliced.suffix) == 12
    assert trimmed_spliced.reference_blocks == ((0, 31, 100, 131), (31, 33, 1131, 1133))


def test_hcc1395_ont_direct_rna_preserves_ostc_prdx5_and_c8orf76_windows():
    """#834: default min_flank_base_quality=10 preserves OSTC (25 aa), PRDX5 (20 aa), and C8orf76 (25 aa)."""
    from pathlib import Path
    from isovar import run_isovar
    from .genomes_for_testing import grch38

    bam_path = Path(__file__).parent / "data" / "hcc1395_whole_run" / "SRR23456709.fixture.grch38.bam"
    variants = [
        Variant("4", 108650682, "C", "G", grch38),           # OSTC
        Variant("11", 64320895, "T", "C", grch38),           # PRDX5
        Variant("8", 123220221, "C", "CGGGCTAC", grch38),    # C8orf76 7-bp insertion
    ]
    results = run_isovar(
        variants=variants,
        alignment_file=str(bam_path),
        filter_thresholds={"min_ratio_alt_to_other_fragments": 0.0},
        nc_orf_catalog=None,
    )
    ostc, prdx5, c8orf76 = results
    assert ostc.top_protein_sequence is not None
    assert len(ostc.top_protein_sequence.amino_acids) >= 25
    assert ostc.top_protein_sequence.amino_acids == "METLYRVPLLVLECPNLKLKKPPWL"
    assert prdx5.top_protein_sequence is not None
    assert len(prdx5.top_protein_sequence.amino_acids) >= 20
    assert prdx5.top_protein_sequence.amino_acids == "VRLLADPTGALGKETDLLLD"
    assert c8orf76.top_protein_sequence is not None
    assert len(c8orf76.top_protein_sequence.amino_acids) >= 25
    assert c8orf76.top_protein_sequence.amino_acids == "HPEVKCVGSVARSPDCLGDCILRRI"
