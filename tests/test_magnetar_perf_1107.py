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

"""Equivalence and regression tests for Round 3 Magnetar optimizations and cleanup (#1107)."""

from dataclasses import asdict
import pickle
from types import SimpleNamespace

import pytest
from varcode import Variant

from isovar.aligned_reference_prefix import (
    AlignedPrefixRun,
    PrefixAlignment,
    SplicedCoordinates,
    aligned_reference_prefix,
    extract_prefix_alignment,
)
from isovar.allele_read import AlleleRead
from isovar.dna import reverse_complement_dna
from isovar.fusion import FusionReference
from isovar.locus_read import LocusRead
from isovar.protein_sequence import ProteinSequence
from isovar.read_merging import merge_locus_read_pair
from isovar.soft_clip_screening import (
    AdapterOverlapBand,
    AdapterSeedChunk,
    PreparedAdapter,
    prepare_adapter_entries,
)
from isovar.sv_integration import build_bam_contig_resolver
from isovar.sv_rna_collection import clone_json_value
from isovar.transcript_path_frames import TranscriptPathModel
from isovar.variant_sequence import (
    ContiguousDeltaSpans,
    DisjointDeltaSpans,
    ReadPoolIdentityIndex,
    ReadPoolIndex,
    ReadSupportMask,
    VariantSequence,
)


class _PerBaseVariantSequence(VariantSequence):
    """Subclass overriding aligned_positions so aligned_reference_prefix builds runs from positions."""

    def aligned_positions(self):
        return super().aligned_positions()


class _NonMonotonicVariantSequence(VariantSequence):
    """Subclass emitting non-monotonic genomic coordinates in the upstream prefix."""

    def aligned_positions(self):
        return ((105,), (104,), (103,), (102,), (101,), (100,)) + ((),) * (len(self) - 6)


def test_read_pool_index_and_aligned_position_spans_match_frozenset_reads():
    """ReadPoolIndex + aligned_position_spans match frozenset aligned_positions (#1107)."""
    # Pool spanning:
    # - shifted exon reads sharing the same genomic_delta (ContiguousDeltaSpans)
    # - multi-exon spliced read
    # - two reads with disconnected insertions at different offsets (DisjointDeltaSpans)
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
        reference_blocks=((0, 4, 500, 504), (4, 17, 1004, 1017)),
    )
    r3 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r3",
        reference_blocks=((0, 2, 1000, 1002), (3, 17, 1003, 1017)),
    )
    r4 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r4",
        reference_blocks=((0, 12, 1000, 1012), (14, 17, 1014, 1017)),
    )
    r5 = AlleleRead(
        prefix="ACGTACGT", allele="T", suffix="GGCCAATT", name="r5",
        reference_blocks=((0, 17, 1005, 1022),),
    )
    pool = (r0, r1, r2, r3, r4, r5)
    pool_index = ReadPoolIndex.from_pool(pool)
    assert any(isinstance(e, ContiguousDeltaSpans) for e in pool_index.delta_spans)
    assert any(isinstance(e, DisjointDeltaSpans) for e in pool_index.delta_spans)

    for subset_mask in (0b000011, 0b000100, 0b001000, 0b010000, 0b011000, 0b000101, 0b100001, 0b111111):
        subset_reads = [pool[i] for i in range(len(pool)) if subset_mask & (1 << i)]
        vs_mask = VariantSequence._from_validated(
            prefix="ACGTACGT",
            alt="T",
            suffix="GGCCAATT",
            reads=ReadSupportMask(pool, subset_mask, pool_index),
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
                reads=ReadSupportMask(pool, subset_mask, pool_index),
                compatible_transcript_ids=None,
            )
            assert vs_fresh.filter_to_consensus_alignment(reverse=False) is vs_fresh
            assert vs_fresh._aligned_positions_cache is None


def test_run_based_aligned_reference_prefix_matches_per_base_on_both_strands():
    """Canonical aligned_reference_prefix matches per-base extraction across both strands (#1107)."""
    # + strand 2-exon transcript: exon 1 = [100, 108) (8 bp), exon 2 = [200, 212) (12 bp)
    # Variant at 1-based 207 (0-based [206, 207)) -> reference before variant = 8 + 6 = 14 bp
    # Start codon ATG at reference offset 6..9 spanning exon 1/exon 2 boundary (6,7 in ex1; 8 in ex2)!
    ref_plus_seq = "GGGGGGATGCCAAAG"[:14]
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
        ("GGGGGGATGCCAAA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        ("TTGGGGATGCCAAA", ((2, 8, 102, 108), (8, 14, 200, 206))),
        ("GGGGGGATGCCATA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        ("GGGGGGATTGCCAAA", ((0, 8, 100, 108), (9, 15, 200, 206))),
        ("GGGGGGTTGCCAAA", ((0, 8, 100, 108), (8, 14, 200, 206))),
        ("CCGGGGGGATGCCAAA", ((0, 10, 98, 108), (10, 16, 200, 206))),
        ("GGGGGGATGCCAAA", ((0, 8, 100, 108),)),
        ("GCCAAA", ((0, 6, 200, 206),)),
    ]
    for prefix, blocks in plus_cases:
        read = AlleleRead(prefix=prefix, allele="A", suffix="TTTT", name="r", reference_blocks=blocks)
        vs_fast = VariantSequence(prefix=prefix, alt="A", suffix="TTTT", reads=[read])
        vs_slow = _PerBaseVariantSequence(prefix=prefix, alt="A", suffix="TTTT", reads=[read])
        align_fast = extract_prefix_alignment(vs_fast, reverse=False)
        align_slow = extract_prefix_alignment(vs_slow, reverse=False)
        assert isinstance(align_fast, PrefixAlignment)
        assert align_fast == align_slow
        assert aligned_reference_prefix(vs_fast, ctx_plus) == aligned_reference_prefix(vs_slow, ctx_plus)

    # Suffix-only dispute on + strand still resolves the undisputed upstream prefix cleanly.
    r_ok = AlleleRead(
        prefix="GCCAAA", allele="A", suffix="TTTT", name="r1",
        reference_blocks=((0, 11, 200, 211),),
    )
    r_suffix_dispute = AlleleRead(
        prefix="GCCAAA", allele="A", suffix="TTTT", name="r2",
        reference_blocks=((0, 7, 200, 207), (7, 11, 300, 304)),
    )
    vs_suffix_dispute = VariantSequence(
        prefix="GCCAAA", alt="A", suffix="TTTT", reads=[r_ok, r_suffix_dispute]
    )
    assert aligned_reference_prefix(vs_suffix_dispute, ctx_plus) == ("GCCAAA", "GCCAAA", 1, 0)

    # Non-monotonic custom aligned_positions returns None.
    vs_nonmono = _NonMonotonicVariantSequence(
        prefix="GCCAAA", alt="A", suffix="TTTT", reads=[r_ok]
    )
    assert aligned_reference_prefix(vs_nonmono, ctx_plus) is None

    # - strand 2-exon transcript: exon 1 = [300, 308), exon 2 = [150, 162)
    ref_minus_seq = "GGGGGGATGCCAAA"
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
    rc_exact = reverse_complement_dna(ref_minus_seq)
    rc_mut = reverse_complement_dna("GGGGGGATGCCATA")
    minus_cases = [
        (rc_exact, ((5, 11, 156, 162), (11, 19, 300, 308))),
        (rc_exact[:12] + "GG", ((5, 11, 156, 162), (11, 17, 300, 306))),
        (rc_mut, ((5, 11, 156, 162), (11, 19, 300, 308))),
        (rc_exact[:3] + "A" + rc_exact[3:], ((5, 8, 156, 159), (9, 12, 159, 162), (12, 20, 300, 308))),
        (rc_exact, ((11, 19, 300, 308),)),
    ]
    for suffix, blocks in minus_cases:
        read = AlleleRead(prefix="AAAA", allele="T", suffix=suffix, name="rm", reference_blocks=blocks)
        vs_fast = VariantSequence(prefix="AAAA", alt="T", suffix=suffix, reads=[read])
        vs_slow = _PerBaseVariantSequence(prefix="AAAA", alt="T", suffix=suffix, reads=[read])
        align_fast = extract_prefix_alignment(vs_fast, reverse=True)
        align_slow = extract_prefix_alignment(vs_slow, reverse=True)
        assert isinstance(align_fast, PrefixAlignment)
        assert align_fast == align_slow
        assert aligned_reference_prefix(vs_fast, ctx_minus) == aligned_reference_prefix(vs_slow, ctx_minus)

    # SplicedCoordinates.overlap_genomic_run yields transcript-order segments on both strands.
    sc_plus = SplicedCoordinates(tx_plus, reverse=False)
    assert list(sc_plus.overlap_genomic_run(98, 205)) == [(2, 0, 8), (102, 8, 5)]
    sc_minus = SplicedCoordinates(tx_minus, reverse=True)
    assert list(sc_minus.overlap_genomic_run(156, 308)) == [(0, 0, 8), (146, 8, 6)]
    assert AlignedPrefixRun(0, 8, 100, 108).genomic_end == 108


def test_read_pool_identity_index_and_retagged_protein_sequence_bitmask_counts():
    """O(1) bitmask counts match set-based counting and survive ReadSupportMask.with_pool (#1107)."""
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
    pool_index = ReadPoolIndex.from_pool(pool)
    assert pool_index.identity.has_legacy_reads is False

    # Verify EVERY non-empty subset (2^5 - 1 = 31 combinations) against exact set union!
    for mask in range(1, 1 << len(pool)):
        got_reads, got_frags = pool_index.counts_for_mask(mask)
        subset = [pool[i] for i in range(len(pool)) if mask & (1 << i)]
        segs = {k for r in subset for k, _ in r.source_alignments}
        frags = {k[:2] for k in segs}
        assert (got_reads, got_frags) == (len(segs), len(frags))

    # Exercise ProteinSequence._ensure_support_counts across retagged pools sharing one pool_index!
    tagged_pool_a = tuple(r.with_compatible_transcript_ids(frozenset({"T1"})) for r in pool)
    tagged_pool_b = tuple(r.with_compatible_transcript_ids(frozenset({"T2"})) for r in pool)
    mask_a = ReadSupportMask(pool, 0b00111, pool_index).with_pool(tagged_pool_a)
    mask_b = ReadSupportMask(pool, 0b11010, pool_index).with_pool(tagged_pool_b)
    assert mask_a.pool_index is pool_index
    assert mask_b.pool_index is pool_index
    assert ReadSupportMask.combined_support_counts((mask_a, mask_b)) == (5, 3)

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
    assert ps.num_supporting_reads == 5
    assert ps.num_supporting_fragments == 3
    # Confirm _supporting_reads_cache was never materialized!
    assert ps._supporting_reads_cache is None

    # Legacy reads without source_alignments cleanly set has_legacy_reads=True and return None
    r_leg = AlleleRead("AA", "T", "GG", name="legacy1")
    leg_index = ReadPoolIdentityIndex.from_pool((r0, r_leg))
    assert leg_index.has_legacy_reads is True
    assert ReadPoolIndex.from_pool((r0, r_leg)).counts_for_mask(0b11) is None


def test_sv_resolver_fusion_reference_and_json_clone():
    """Verify BAM ContigResolver caching, FusionReference.junctions/with_contig, and clone_json_value (#1107)."""
    genome = SimpleNamespace(reference_name="GRCh38")
    bam_a = SimpleNamespace(references=("chr1", "chr2"))
    bam_b = SimpleNamespace(references=("chr1", "chr2"))
    r_a = build_bam_contig_resolver(bam_a, genome)
    r_b = build_bam_contig_resolver(bam_b, genome)
    assert r_a is not None and r_a is r_b

    ref = FusionReference(
        "TJ", "GRCh38", "test", "1", "+", ((100, 106), (200, 206)),
        "ATGGCTGCTTAA", cds_start=0, cds_end=12,
    )
    expected_1 = frozenset({(("1", 105, "+"), ("1", 200, "+")), (("1", 200, "-"), ("1", 105, "-"))})
    assert ref.junctions == expected_1
    assert ref.with_contig("1") is ref

    adapted = ref.with_contig("chr1")
    assert adapted.contig == "chr1"
    assert adapted.junctions == frozenset({
        (("chr1", 105, "+"), ("chr1", 200, "+")),
        (("chr1", 200, "-"), ("chr1", 105, "-")),
    })
    assert adapted == FusionReference(
        "TJ", "GRCh38", "test", "chr1", "+", ((100, 106), (200, 206)),
        "ATGGCTGCTTAA", cds_start=0, cds_end=12,
    )
    assert hash(adapted) == hash(FusionReference(
        "TJ", "GRCh38", "test", "chr1", "+", ((100, 106), (200, 206)),
        "ATGGCTGCTTAA", cds_start=0, cds_end=12,
    ))
    # @cached_property junctions must not pollute dataclasses.asdict or break pickle
    assert "junctions" not in asdict(adapted)
    unpickled = pickle.loads(pickle.dumps(adapted))
    assert unpickled == adapted and unpickled.junctions == adapted.junctions

    with pytest.raises(ValueError):
        ref.with_contig("")

    m1 = TranscriptPathModel(adapted)
    m2 = TranscriptPathModel(adapted)
    j1 = m1.junctions()
    assert len(j1) == 2
    j1.clear()
    assert len(m2.junctions()) == 2

    # clone_json_value isolates arbitrary nested structures without hardcoded key lists.
    audit = {
        "searched_regions": [["chr1", 100, 200]],
        "breakpoint_windows": [["chr1", 50, 250]],
        "region_queries": [{"contig": "chr1", "start": 100, "end": 200, "complete": True}],
        "hop_queries": [{"contig": "chr2", "start": 10, "end": 20, "fragments": 3}],
        "future_nested_field": [{"nested_list": [[1, 2], {"inner": [3]}]}],
        "queries": 2,
        "records": 5,
        "limitations": ["record_limit"],
        "scope": "breakpoint_windows",
        "genome_wide_competing_placements_assessed": False,
    }
    copied = clone_json_value(audit)
    assert copied == audit
    copied["searched_regions"][0][1] = 999
    copied["region_queries"][0]["complete"] = False
    copied["limitations"].append("extra")
    copied["future_nested_field"][0]["nested_list"][0].append(99)
    copied["future_nested_field"][0]["nested_list"][1]["inner"].append(4)
    assert audit["searched_regions"][0][1] == 100
    assert audit["region_queries"][0]["complete"] is True
    assert audit["limitations"] == ["record_limit"]
    assert audit["future_nested_field"][0]["nested_list"] == [[1, 2], {"inner": [3]}]


def test_merge_locus_read_pair_handles_unsorted_and_duplicate_custom_tokens():
    """Single two-pointer merge normalizes unsorted/duplicate tokens from custom tokenizers."""
    r1 = LocusRead(
        name="frag1",
        sequence="ACG",
        reference_positions=[10, 11, 12],
        quality_scores=[30, 30, 30],
        reference_base0_start_inclusive=11,
        reference_base0_end_exclusive=12,
        read_base0_start_inclusive=1,
        read_base0_end_exclusive=2,
        is_primary=True,
        source_alignments=((("RG1", "frag1", 64), (0, 10, "3M", False)),),
    )
    r2 = LocusRead(
        name="frag1",
        sequence="CGT",
        reference_positions=[11, 12, 13],
        quality_scores=[25, 35, 30],
        reference_base0_start_inclusive=11,
        reference_base0_end_exclusive=12,
        read_base0_start_inclusive=0,
        read_base0_end_exclusive=1,
        is_primary=True,
        source_alignments=((("RG1", "frag1", 128), (0, 11, "3M", True)),),
    )

    def unsorted_tokenizer(read):
        tokens = [
            ((2 * rp, 0), rp, base, qual)
            for rp, base, qual in zip(read.reference_positions, read.sequence, read.quality_scores)
        ]
        index_to_key = {idx: tok[0] for idx, tok in enumerate(tokens)}
        return list(reversed(tokens)), index_to_key

    merged = merge_locus_read_pair(r1, r2, tokenize=unsorted_tokenizer)
    assert merged is not None
    assert merged.sequence == "ACGT"
    assert merged.quality_scores == [30, 30, 35, 30]
    assert merged.read_base0_start_inclusive == 1
    assert merged.read_base0_end_exclusive == 2

    def dup_conflict_tokenizer(read):
        tokens, idx_map = unsorted_tokenizer(read)
        # Duplicate key at pos 11 with equal quality and conflicting base -> must return None
        tokens.append(((22, 0), 11, "T", 30))
        return tokens, idx_map

    assert merge_locus_read_pair(r1, r2, tokenize=dup_conflict_tokenizer) is None


def test_prepare_adapter_entries_returns_typed_dataclasses():
    """prepare_adapter_entries exposes typed PreparedAdapter/AdapterOverlapBand/AdapterSeedChunk."""
    entries = prepare_adapter_entries(("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",), 0.15)
    assert len(entries) == 1
    entry = entries[0]
    assert isinstance(entry, PreparedAdapter)
    assert entry.sequence == "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    assert entry.exact_seed == entry.sequence[:8]
    assert entry.overlap_bands
    assert all(isinstance(b, AdapterOverlapBand) for b in entry.overlap_bands)
    assert all(
        isinstance(c, AdapterSeedChunk)
        for b in entry.overlap_bands
        for c in b.seed_chunks
    )


def test_aligned_position_spans_handles_tied_int_and_none_deltas_1115():
    """Regression test for #1115: tied (lo, hi) between int and None deltas must not crash sort."""
    # Read A aligns bases [0, 3) to [1000, 1003), inserts bases [3, 6) (delta=None), and
    # aligns bases [6, 11) to [1003, 1008).
    # Read B aligns bases [0, 3) to [1000, 1003), aligns bases [3, 6) across a splice/shift
    # to [2003, 2006) (delta=2000), and aligns bases [6, 11) to [1003, 1008).
    # Both produce an exact tied span (lo=3, hi=6) with deltas None vs 2000!
    read_ins = AlleleRead(
        prefix="ACGT",
        allele="A",
        suffix="GCTTAG",
        name="r_ins",
        reference_blocks=((0, 3, 1000, 1003), (6, 11, 1003, 1008)),
    )
    read_shift = AlleleRead(
        prefix="ACGT",
        allele="A",
        suffix="GCTTAG",
        name="r_shift",
        reference_blocks=((0, 3, 1000, 1003), (3, 6, 2003, 2006), (6, 11, 1003, 1008)),
    )
    # Include 6 reads agreeing with read_ins (6/7 = 85.7% >= default 17/20 consensus threshold)
    # so filter_to_consensus_alignment resolves cleanly to the insertion consensus.
    ins_reads = tuple(
        AlleleRead(
            prefix="ACGT",
            allele="A",
            suffix="GCTTAG",
            name=f"r_ins_{i}",
            reference_blocks=((0, 3, 1000, 1003), (6, 11, 1003, 1008)),
        )
        for i in range(6)
    )
    pool = ins_reads + (read_shift,)
    pool_index = ReadPoolIndex.from_pool(pool)
    full_mask = (1 << len(pool)) - 1

    vs_direct = VariantSequence(prefix="ACGT", alt="A", suffix="GCTTAG", reads=pool)
    vs_masked = VariantSequence._from_validated(
        prefix="ACGT",
        alt="A",
        suffix="GCTTAG",
        reads=ReadSupportMask(pool, full_mask, pool_index),
        compatible_transcript_ids=None,
    )

    for vs in (vs_direct, vs_masked):
        assert vs.aligned_position_spans() == (None, True)
        positions = vs.aligned_positions()
        assert positions[3:6] == ((2003, None), (2004, None), (2005, None))
        for reverse in (False, True):
            filtered = vs.filter_to_consensus_alignment(reverse=reverse)
            assert filtered is not None
            assert filtered.sequence == vs.sequence
            assert filtered.aligned_position_spans() == (
                ((0, 3, 1000), (3, 6, None), (6, 11, 997)),
                False,
            )

    # Ambiguous 1-vs-1 dispute returns None cleanly from filter_to_consensus_alignment without crashing.
    vs_ambig = VariantSequence(prefix="ACGT", alt="A", suffix="GCTTAG", reads=[read_ins, read_shift])
    assert vs_ambig.aligned_position_spans() == (None, True)
    assert vs_ambig.filter_to_consensus_alignment(reverse=False) is None

    # Non-overlapping insertion (delta=None) and flanking reference blocks (int deltas) stay undisputed.
    vs_clean = VariantSequence(prefix="ACGT", alt="A", suffix="GCTTAG", reads=[read_ins])
    assert vs_clean.aligned_position_spans() == (
        ((0, 3, 1000), (3, 6, None), (6, 11, 997)),
        False,
    )
