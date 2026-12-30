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

"""Equivalence and regression tests for Round 3 Magnetar optimizations (#1107)."""

from types import SimpleNamespace

from varcode import Variant

from isovar.aligned_reference_prefix import aligned_reference_prefix
from isovar.allele_read import AlleleRead
from isovar.dna import reverse_complement_dna
from isovar.fusion import FusionReference
from isovar.protein_sequence import ProteinSequence
from isovar.sv_integration import build_bam_contig_resolver
from isovar.sv_rna_collection import _copy_acquisition_audit
from isovar.transcript_path_frames import TranscriptPathModel
from isovar.variant_sequence import (
    ReadSupportMask,
    VariantSequence,
    build_read_pool_delta_masks,
    build_read_pool_identity_summary,
)


class _PerBaseVariantSequence(VariantSequence):
    """Subclass overriding aligned_positions so aligned_reference_prefix takes the per-base path."""

    def aligned_positions(self):
        return super().aligned_positions()


def test_delta_masks_and_aligned_position_spans_match_frozenset_reads():
    """build_read_pool_delta_masks + aligned_position_spans match frozenset aligned_positions (#1107)."""
    # Pool spanning:
    # - shifted exon reads sharing the same abs_delta (contiguous overlap)
    # - multi-exon spliced read
    # - two reads with disconnected insertions at different offsets (non-contiguous delta=None)
    # - one read with shifted alignment creating a disputed offset
    r0 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r0",
        reference_blocks=((0, 17, 1000, 1017),),
    )
    r1 = AlleleRead(
        prefix="GTACGT", allele="T", suffix="GGCCAA", name="r1",
        reference_blocks=((0, 13, 1002, 1015),),
    )
    r2 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r2",
        reference_blocks=((0, 4, 500, 504), (4, 17, 1004, 1017)),  # spliced upstream exon
    )
    r3 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r3",
        reference_blocks=((0, 2, 1000, 1002), (3, 17, 1003, 1017)),  # 1-bp insertion at q=2
    )
    r4 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r4",
        reference_blocks=((0, 12, 1000, 1012), (14, 17, 1014, 1017)),  # 2-bp insertion at q=12..14
    )
    r5 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r5",
        reference_blocks=((0, 17, 1005, 1022),),  # shifted +5 bp -> disputed with r0
    )
    pool = (r0, r1, r2, r3, r4, r5)
    delta_masks = build_read_pool_delta_masks(pool)

    for subset_mask in (0b000011, 0b000100, 0b001000, 0b010000, 0b011000, 0b000101, 0b100001, 0b111111):
        subset_reads = [pool[i] for i in range(len(pool)) if subset_mask & (1 << i)]
        vs_mask = VariantSequence._from_validated(
            prefix="ACGTACGT",
            alt="T",
            suffix="GGCCAATT",
            reads=ReadSupportMask(pool, subset_mask, (), None, delta_masks),
            compatible_transcript_ids=None,
        )
        vs_fs = VariantSequence(
            prefix="ACGTACGT",
            alt="T",
            suffix="GGCCAATT",
            reads=subset_reads,
        )
        assert vs_mask.aligned_position_spans() == vs_fs.aligned_position_spans()
        assert vs_mask.aligned_positions() == vs_fs.aligned_positions()
        # Non-disputed subsets return self from filter_to_consensus_alignment without expanding positions
        _, has_disputes = vs_mask.aligned_position_spans()
        if not has_disputes:
            assert vs_mask.filter_to_consensus_alignment(reverse=False) is vs_mask
            assert vs_mask._aligned_positions_cache is not None  # already called above
            vs_fresh = VariantSequence._from_validated(
                prefix="ACGTACGT",
                alt="T",
                suffix="GGCCAATT",
                reads=ReadSupportMask(pool, subset_mask, (), None, delta_masks),
                compatible_transcript_ids=None,
            )
            assert vs_fresh.filter_to_consensus_alignment(reverse=False) is vs_fresh
            assert vs_fresh._aligned_positions_cache is None


def test_run_based_aligned_reference_prefix_matches_per_base_on_both_strands():
    """Run-based aligned_reference_prefix matches per-base scan across exons, clips, indels, and start codons (#1107)."""
    # + strand 2-exon transcript: exon 1 = [100, 108) (8 bp), exon 2 = [200, 212) (12 bp)
    # Variant at 1-based 207 (0-based [206, 207)) -> reference before variant = 8 + 6 = 14 bp
    # Start codon ATG at reference offset 6..9 spanning exon 1/exon 2 boundary (6,7 in ex1; 8 in ex2)!
    ref_plus_seq = "GGGGGGATGCCAAAG"[:14]  # len 14: ex1="GGGGGGAT", ex2="GCCAAA", start codon "ATG" at 6..9
    tx_plus = SimpleNamespace(exon_intervals=((101, 108), (201, 212)))
    var_plus = Variant(contig="1", start=207, ref="G", alt="A", genome="GRCh38")
    ctx_plus = SimpleNamespace(
        strand="+",
        variant=var_plus,
        transcripts=(tx_plus,),
        sequence_before_variant_locus=ref_plus_seq,
        offset_to_first_complete_codon=6,
        contains_start_codon=True,
    )

    plus_cases = [
        # Full exact 2-exon match with start codon across splice junction
        ("GGGGGGATGCCAAA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        # Leading soft clip (unmapped 0..2), then aligned ex1 + ex2
        ("TTGGGGATGCCAAA", ((2, 8, 102, 108), (8, 14, 200, 206))),
        # Single mismatch in exon 2
        ("GGGGGGATGCCATA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        # Insertion inside start codon (breaks contiguity -> None)
        ("GGGGGGATTGCCAAA", ((0, 8, 100, 108), (9, 15, 200, 206))),
        # Mutated start codon (TTG instead of ATG -> None)
        ("GGGGGGTTGCCAAA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        # Intronic aligned bases before exon 1 (ignored before q_start), then ex1 + ex2
        ("CCGGGGGGATGCCAAA", ((0, 10, 98, 108), (10, 16, 200, 206))),
        # Interior unmapped gap after q_start (must return None)
        ("GGGGGGATGCCAAA", ((0, 8, 100, 108),)),
        # Starts after start codon (exon 2 only)
        ("GCCAAA", ((0, 6, 200, 206),)),
    ]
    for prefix, blocks in plus_cases:
        read = AlleleRead(prefix=prefix, allele="A", suffix="TTTT", name="r", reference_blocks=blocks)
        vs_fast = VariantSequence(prefix=prefix, alt="A", suffix="TTTT", reads=[read])
        vs_slow = _PerBaseVariantSequence(prefix=prefix, alt="A", suffix="TTTT", reads=[read])
        assert aligned_reference_prefix(vs_fast, ctx_plus) == aligned_reference_prefix(vs_slow, ctx_plus)

    # - strand 2-exon transcript: exon 1 (genomically right) = [300, 308), exon 2 (genomically left) = [150, 162)
    # Variant at 1-based 156 (0-based [155, 156)) -> upstream on - strand is [156, 162) (6 bp) + [300, 308) (8 bp) = 14 bp
    ref_minus_seq = "GGGGGGATGCCAAA"  # transcript 5'->3'
    tx_minus = SimpleNamespace(exon_intervals=((151, 162), (301, 308)))
    var_minus = Variant(contig="1", start=156, ref="C", alt="T", genome="GRCh38")
    ctx_minus = SimpleNamespace(
        strand="-",
        variant=var_minus,
        transcripts=(tx_minus,),
        sequence_before_variant_locus=ref_minus_seq,
        offset_to_first_complete_codon=6,
        contains_start_codon=True,
    )
    # On - strand, variant_sequence.suffix is RC of transcript prefix, placed after prefix+alt (offset 5..).
    rc_exact = reverse_complement_dna(ref_minus_seq)  # len 14: [0..6) on [156, 162), [6..14) on [300, 308)
    rc_mut = reverse_complement_dna("GGGGGGATGCCATA")
    minus_cases = [
        # Exact 2-exon match
        (rc_exact, ((5, 11, 156, 162), (11, 19, 300, 308))),
        # Trailing soft clip on genomic right (= leading soft clip on transcript 5')
        (rc_exact[:12] + "GG", ((5, 11, 156, 162), (11, 17, 300, 306))),
        # Mismatch inside exon 2
        (rc_mut, ((5, 11, 156, 162), (11, 19, 300, 308))),
        # Insertion between genomic bases 158 and 159 (inside exon 2, after start codon)
        (rc_exact[:3] + "A" + rc_exact[3:], ((5, 8, 156, 159), (9, 12, 159, 162), (12, 20, 300, 308))),
        # Unmapped gap right next to variant (trailing unmapped in transcript prefix -> None)
        (rc_exact, ((11, 19, 300, 308),)),
    ]
    for suffix, blocks in minus_cases:
        read = AlleleRead(prefix="AAAA", allele="T", suffix=suffix, name="rm", reference_blocks=blocks)
        vs_fast = VariantSequence(prefix="AAAA", alt="T", suffix=suffix, reads=[read])
        vs_slow = _PerBaseVariantSequence(prefix="AAAA", alt="T", suffix=suffix, reads=[read])
        assert aligned_reference_prefix(vs_fast, ctx_minus) == aligned_reference_prefix(vs_slow, ctx_minus)


def test_read_pool_identity_summary_and_protein_sequence_bitmask_counts():
    """O(1) bitmask segment/fragment counts match exact set-based counting on all read types (#1107)."""
    # Mix of:
    # - unpaired single-segment read (r0)
    # - merged primary pair: 2 segments, 1 fragment (r1)
    # - unmerged R1 and R2 sharing 1 fragment (r2, r3)
    # - supplementary/duplicate sharing a segment key with r0 (r4)
    r0 = AlleleRead("AA", "T", "GG", name="f0", source_alignments=((("RG1", "f0", 0), (0, 100, "5M", False)),))
    r1 = AlleleRead(
        "AA", "T", "GG", name="f1",
        source_alignments=(
            (("RG1", "f1", 64), (0, 100, "5M", False)),
            (("RG1", "f1", 128), (0, 100, "5M", True)),
        ),
    )
    r2 = AlleleRead("AA", "T", "GG", name="f2", source_alignments=((("RG1", "f2", 64), (0, 100, "5M", False)),))
    r3 = AlleleRead("AA", "T", "GG", name="f2", source_alignments=((("RG1", "f2", 128), (0, 100, "5M", True)),))
    r4 = AlleleRead("AA", "T", "GG", name="f0", source_alignments=((("RG1", "f0", 0), (0, 100, "5M", False)),))
    pool = (r0, r1, r2, r3, r4)
    summary = build_read_pool_identity_summary(pool)
    assert summary.has_legacy is False

    # Verify EVERY non-empty subset (2^5 - 1 = 31 combinations) against exact set union!
    for mask in range(1, 1 << len(pool)):
        got_reads, got_frags = summary.counts_for_mask(mask)
        subset = [pool[i] for i in range(len(pool)) if mask & (1 << i)]
        segs = {k for r in subset for k, _ in r.source_alignments}
        frags = {k[:2] for k in segs}
        assert (got_reads, got_frags) == (len(segs), len(frags))

    # Exercise ProteinSequence._ensure_support_counts across multiple overlapping ReadSupportMasks
    mask_a = ReadSupportMask(pool, 0b00111, (), summary)  # r0, r1, r2
    mask_b = ReadSupportMask(pool, 0b11010, (), summary)  # r1, r3, r4
    t_a = SimpleNamespace(untrimmed_variant_sequence=SimpleNamespace(read_support=mask_a), reads=frozenset())
    t_b = SimpleNamespace(untrimmed_variant_sequence=SimpleNamespace(read_support=mask_b), reads=frozenset())
    ps = ProteinSequence(
        amino_acids="MAAAA",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=3,
        ends_with_stop_codon=False,
        frameshift=False,
        translations=[t_a, t_b],
    )
    assert ps.num_supporting_reads == 5  # f0:0, f1:64, f1:128, f2:64, f2:128
    assert ps.num_supporting_fragments == 3  # f0, f1, f2
    # Confirm _supporting_reads_cache was never materialized!
    assert ps._supporting_reads_cache is None

    # Legacy reads without source_alignments cleanly set has_legacy=True and fall back
    r_leg = AlleleRead("AA", "T", "GG", name="legacy1")
    leg_summary = build_read_pool_identity_summary((r0, r_leg))
    assert leg_summary.has_legacy is True


def test_sv_resolver_junctions_and_audit_copy_caching():
    """Verify BAM ContigResolver caching, TranscriptPathModel.junctions isolation, and audit copy (#1107)."""
    genome = SimpleNamespace(reference_name="GRCh38")
    bam_a = SimpleNamespace(references=("chr1", "chr2"))
    bam_b = SimpleNamespace(references=("chr1", "chr2"))
    r_a = build_bam_contig_resolver(bam_a, genome)
    r_b = build_bam_contig_resolver(bam_b, genome)
    assert r_a is not None and r_a is r_b

    ref = FusionReference(
        "TJ", "GRCh38", "test", "chr1", "+", ((100, 106), (200, 206)),
        "ATGGCTGCTTAA", cds_start=0, cds_end=12,
    )
    m1 = TranscriptPathModel(ref)
    m2 = TranscriptPathModel(ref)
    j1 = m1.junctions()
    assert j1 == {(("chr1", 105, "+"), ("chr1", 200, "+")), (("chr1", 200, "-"), ("chr1", 105, "-"))}
    j1.clear()
    # Mutating returned set must never corrupt cached junctions
    assert len(m2.junctions()) == 2

    audit = {
        "searched_regions": [["chr1", 100, 200]],
        "breakpoint_windows": [["chr1", 50, 250]],
        "region_queries": [{"contig": "chr1", "start": 100, "end": 200, "complete": True}],
        "hop_queries": [{"contig": "chr2", "start": 10, "end": 20, "fragments": 3}],
        "queries": 2,
        "records": 5,
        "limitations": ["record_limit"],
        "scope": "breakpoint_windows",
        "genome_wide_competing_placements_assessed": False,
    }
    copied = _copy_acquisition_audit(audit)
    assert copied == audit
    copied["searched_regions"][0][1] = 999
    copied["region_queries"][0]["complete"] = False
    copied["limitations"].append("extra")
    assert audit["searched_regions"][0][1] == 100
    assert audit["region_queries"][0]["complete"] is True
    assert audit["limitations"] == ["record_limit"]
