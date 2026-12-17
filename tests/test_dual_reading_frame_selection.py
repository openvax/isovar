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

"""Regression tests for dual-/multi-reading-frame protein ranking and retention (CDKN2A)."""

from itertools import permutations
from types import SimpleNamespace

import pytest
from varcode import Variant

from isovar.allele_read import AlleleRead
from isovar.isovar_result import IsovarResult
from isovar.protein_sequence import ProteinSequence
from isovar.protein_sequence_creator import ProteinSequenceCreator
from isovar.protein_sequence_helpers import (
    distinct_reading_frame_protein_sequences,
    protein_reading_frame_keys,
    sort_protein_sequences,
)
from isovar.read_evidence import ReadEvidence
from isovar.translation import Translation
from isovar.translation_key import TranslationKey
from isovar.variant_orf import VariantORF
from isovar.variant_sequence import VariantSequence

from .genomes_for_testing import grch38
from .test_protein_sequences import _reads


def _framed_protein(
    amino_acids,
    *,
    support,
    strand="-",
    phase=1,
    mutation_start=None,
    mutation_end=None,
    contains_mutation=True,
    transcript_ids=("TX1",),
    translation_table=1,
    is_sv=False,
):
    if mutation_start is None:
        mutation_start = len(amino_acids) // 2
    if mutation_end is None:
        mutation_end = len(amino_acids)
    variant_sequence = VariantSequence(
        prefix="AAA",
        alt="C",
        suffix="TTT",
        reads=_reads(f"{strand}_{phase}_{amino_acids[:6]}", support),
    )
    variant_orf = VariantORF(
        cdna_sequence="AAACTT",
        offset_to_first_complete_codon=0,
        variant_cdna_interval_start=3 + phase,
        variant_cdna_interval_end=4 + phase,
        reference_cdna_sequence_before_variant="AAA",
        reference_cdna_sequence_after_variant="TTT",
        num_mismatches_before_variant=0,
        num_mismatches_after_variant=0,
    )
    ref_context = SimpleNamespace(
        strand=strand,
        sequence_before_variant_locus="A" * (30 + phase),
        offset_to_first_complete_codon=0,
        translation_table=translation_table,
        transcripts=[SimpleNamespace(id=tid, name=tid) for tid in transcript_ids],
    )
    translation = Translation(
        amino_acids=amino_acids,
        contains_mutation=contains_mutation,
        mutation_start_idx=mutation_start,
        mutation_end_idx=mutation_end,
        ends_with_stop_codon=False,
        frameshift=True,
        untrimmed_variant_sequence=variant_sequence,
        reference_context=ref_context,
        variant_orf=variant_orf,
    )
    if is_sv:
        translation = SimpleNamespace(
            **{
                slot: getattr(translation, slot)
                for slot in (*TranslationKey.__slots__, *Translation.__slots__)
            },
            is_sv_translation=True,
            reads=translation.reads,
            num_mismatches_before_variant=0,
            num_mismatches_after_variant=0,
        )
    return ProteinSequence.from_translations([translation])


def test_second_reading_frame_is_ranked_second_not_buried_behind_ladder_substrings():
    """Frame 1's shorter context-ladder windows must not bury Frame 2 at rank #8."""
    # Simulate 7 ladder lengths of Frame 1 (p14ARF-like, 520 frags) vs Frame 2 (p16-like, 440 frags,
    # 440/520 = 0.846 < 0.85 global budget).
    frame1_full = "QPLPRRPGHDDGQRPSGGAAAAPRRSPTAPTPPLSPDPCTTLPGRASWT"  # 49 aa
    frame1_ladder = [
        _framed_protein(
            frame1_full[24 - (length // 2) : 24 - (length // 2) + length],
            support=520,
            phase=2,
            mutation_start=length // 2,
            mutation_end=length,
            transcript_ids=("ENST_ARF1", "ENST_ARF2"),
        )
        for length in (49, 45, 41, 37, 33, 29, 25)
    ]
    frame2_full = "VMMMGSARVAELLLLHGGAQLRRPRHSHPTRARRCPGGLPGH"  # 42 aa
    frame2_ladder = [
        _framed_protein(
            frame2_full[:length],
            support=440,
            phase=1,
            mutation_start=17,
            mutation_end=length,
            transcript_ids=("ENST_P16_1", "ENST_P16_2", "ENST_P16_3"),
        )
        for length in (42, 40, 38, 36)
    ]

    candidates = frame1_ladder + frame2_ladder
    ranked = sort_protein_sequences(candidates, preference="balanced", peptide_length=25)
    assert len(ranked) == len(candidates)
    # #1 is Frame 1's best representative (49 aa), #2 is Frame 2's best representative (42 aa)
    assert ranked[0].amino_acids == frame1_full
    assert ranked[1].amino_acids == frame2_full
    assert distinct_reading_frame_protein_sequences(ranked) == ranked[:2]


@pytest.mark.parametrize("preference", ["balanced", "context", "support"])
def test_dual_frame_ranking_is_permutation_invariant(preference):
    f1_long = _framed_protein("Q" * 49, support=500, phase=2, mutation_start=24, mutation_end=49)
    f1_short = _framed_protein("Q" * 33, support=500, phase=2, mutation_start=16, mutation_end=33)
    f2_long = _framed_protein("A" * 42, support=440, phase=1, mutation_start=17, mutation_end=42)
    f2_short = _framed_protein("A" * 30, support=440, phase=1, mutation_start=15, mutation_end=30)

    orders = list(permutations([f1_long, f1_short, f2_long, f2_short]))
    expected = [p.amino_acids for p in sort_protein_sequences(orders[0], preference=preference)]
    for order in orders[1:]:
        assert [p.amino_acids for p in sort_protein_sequences(order, preference=preference)] == expected
    assert set(expected[:2]) == {f1_long.amino_acids, f2_long.amino_acids}


def test_transcript_consensus_breaks_exact_context_and_support_ties():
    """At K=12 where both CDKN2A frames tie on 23 aa / 12 windows / 440 frags,
    broader annotated transcript consensus breaks ties instead of lexicographic amino-acid order."""
    p14 = _framed_protein(
        "RPSGGAAAAPRRSPTAPTPPLSP",
        support=440,
        phase=2,
        mutation_start=11,
        mutation_end=23,
        transcript_ids=("ENST_ARF1", "ENST_ARF2"),
    )
    p16 = _framed_protein(
        "ARVAELLLLHGGAQLRRPRHSHP",
        support=440,
        phase=1,
        mutation_start=11,
        mutation_end=23,
        transcript_ids=("ENST_P16_1", "ENST_P16_2", "ENST_P16_3", "ENST_P16_4"),
    )
    for order in ([p14, p16], [p16, p14]):
        ranked = sort_protein_sequences(order, preference="balanced", peptide_length=12)
        assert [p.amino_acids for p in ranked] == [p16.amino_acids, p14.amino_acids]


def test_silent_second_reading_frame_is_not_promoted_or_retained():
    """A synonymous second reading frame must not displace mutant candidates or be retained."""
    mutant_f1 = _framed_protein("M" * 49, support=100, phase=1, mutation_start=24, mutation_end=25, contains_mutation=True)
    mutant_f1_short = _framed_protein("M" * 33, support=100, phase=1, mutation_start=16, mutation_end=17, contains_mutation=True)
    silent_f2 = _framed_protein("S" * 49, support=500, phase=2, mutation_start=0, mutation_end=0, contains_mutation=False)

    ranked = sort_protein_sequences([silent_f2, mutant_f1_short, mutant_f1])
    assert ranked[0] is mutant_f1
    assert ranked[-1] is silent_f2
    assert distinct_reading_frame_protein_sequences(ranked) == [mutant_f1]


def test_opposite_strand_overlapping_coding_frames_are_distinct():
    plus = _framed_protein("P" * 49, support=200, strand="+", phase=0, mutation_start=24, mutation_end=49)
    plus_short = _framed_protein("P" * 33, support=200, strand="+", phase=0, mutation_start=16, mutation_end=33)
    minus = _framed_protein("M" * 42, support=150, strand="-", phase=0, mutation_start=17, mutation_end=42)

    ranked = sort_protein_sequences([plus, plus_short, minus])
    assert [p.amino_acids for p in ranked[:2]] == [plus.amino_acids, minus.amino_acids]
    assert distinct_reading_frame_protein_sequences(ranked) == [plus, minus]


def test_sv_and_metadata_free_translations_preserve_single_top_representative():
    sv1 = _framed_protein("A" * 40, support=50, phase=1, is_sv=True)
    sv2 = _framed_protein("B" * 35, support=40, phase=2, is_sv=True)
    assert protein_reading_frame_keys(sv1) == frozenset()
    assert distinct_reading_frame_protein_sequences([sv1, sv2]) == [sv1]
    assert distinct_reading_frame_protein_sequences([]) == []


def test_upstream_rna_indel_on_single_reference_frame_does_not_create_fake_second_frame():
    """A noisy read with an upstream 1-bp indel shifting variant_cdna_interval_start
    on a single-frame reference transcript must stay in that transcript's single frame."""
    clean = _framed_protein("M" * 49, support=12, strand="+", phase=1, mutation_start=24, mutation_end=25)
    noisy = _framed_protein("X" * 30, support=1, strand="+", phase=1, mutation_start=15, mutation_end=16)
    # Simulate an upstream 1-bp deletion in the noisy read shifting VariantORF phase.
    noisy.translations[0].variant_orf.variant_cdna_interval_start += 1
    assert protein_reading_frame_keys(clean) == protein_reading_frame_keys(noisy)
    ranked = sort_protein_sequences([noisy, clean])
    assert distinct_reading_frame_protein_sequences(ranked) == [clean]


def _make_cdkn2a_full_length_reads(tx_id, n_reads, *, name_prefix):
    tx = grch38.transcript_by_id(tx_id)
    exons = sorted(tx.exons, key=lambda exon: exon.start)
    del_start, del_end = 21971154, 21971156
    comp = str.maketrans("ACGT", "TGCA")
    genomic_seq = tx.sequence.translate(comp)[::-1]
    blocks = [(exon.start - 1, exon.end) for exon in exons]
    offset = 0
    del_idx = None
    for block_start, block_end in blocks:
        if block_start <= del_start < block_end:
            del_idx = offset + (del_start - block_start)
            break
        offset += block_end - block_start
    assert del_idx is not None and genomic_seq[del_idx : del_idx + 2] == "CG"
    prefix = genomic_seq[:del_idx]
    suffix = genomic_seq[del_idx + 2 :]
    junctions = tuple((blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1))
    ref_blocks = []
    qpos = 0
    for block_start, block_end in blocks:
        if block_start <= del_start < block_end:
            left_len = del_start - block_start
            ref_blocks.append((qpos, qpos + left_len, block_start, del_start))
            qpos += left_len
            right_len = block_end - del_end
            ref_blocks.append((qpos, qpos + right_len, del_end, block_end))
            qpos += right_len
        else:
            block_len = block_end - block_start
            ref_blocks.append((qpos, qpos + block_len, block_start, block_end))
            qpos += block_len
    return [
        AlleleRead(
            prefix=prefix,
            allele="",
            suffix=suffix,
            name=f"{name_prefix}_{i}",
            reference_blocks=tuple(ref_blocks),
            splice_junctions=junctions,
        )
        for i in range(n_reads)
    ]


@pytest.mark.parametrize(
    "read_specs",
    [
        [("ENST00000579755", 20)],
        [("ENST00000579755", 25), ("ENST00000498628", 20)],
        [("ENST00000579755", 20), ("ENST00000304494", 20)],
    ],
)
def test_cdkn2a_p_a68fs_retains_both_p14arf_and_p16ink4a_frames_by_default(read_specs):
    """COLO829 CDKN2A p.A68fs: both p14ARF and p16INK4a (AELLLLHGGAQL/AELLLLHGGA)
    must appear in the top two ranked sequences under default settings."""
    variant = Variant("9", 21971155, "CG", "", grch38)
    reads = []
    for tx_id, count in read_specs:
        reads.extend(_make_cdkn2a_full_length_reads(tx_id, count, name_prefix=tx_id))
    evidence = ReadEvidence(
        alt_reads=reads,
        ref_reads=[],
        other_reads=[],
        trimmed_base1_start=21971155,
        trimmed_ref="CG",
        trimmed_alt="",
    )

    # Default K=25 (Isovar / Vaxrank)
    default_proteins = ProteinSequenceCreator().sorted_protein_sequences_for_variant(variant, evidence)
    assert len(default_proteins) == 2
    assert any("AELLLLHGGAQL" in p.amino_acids and "AELLLLHGGA" in p.amino_acids for p in default_proteins)
    assert any("QPLPRRPG" in p.amino_acids or "HDDGQRPS" in p.amino_acids for p in default_proteins)
    frames = [protein_reading_frame_keys(p) for p in default_proteins]
    assert len(set(frames)) == 2

    # Uncapped mode places the exact same two distinct reading frames at #1 and #2,
    # and IsovarResult.distinct_reading_frame_protein_sequences extracts just those two.
    uncapped = ProteinSequenceCreator(max_protein_sequences_per_variant=0).sorted_protein_sequences_for_variant(
        variant, evidence
    )
    assert len(uncapped) > 2
    assert uncapped[:2] == default_proteins
    result = IsovarResult(variant=variant, read_evidence=evidence, predicted_effect=None, sorted_protein_sequences=uncapped)
    assert result.distinct_reading_frame_protein_sequences == default_proteins

    # Explicit cap of 2 keeps the 2 distinct reading frames; cap of 3 adds #3.
    capped_2 = ProteinSequenceCreator(max_protein_sequences_per_variant=2).sorted_protein_sequences_for_variant(
        variant, evidence
    )
    capped_3 = ProteinSequenceCreator(max_protein_sequences_per_variant=3).sorted_protein_sequences_for_variant(
        variant, evidence
    )
    assert capped_2 == default_proteins
    assert len(capped_3) == 3 and capped_3[:2] == default_proteins


def test_cdkn2a_p_a68fs_peptide_length_12_ranks_p16ink4a_first_and_keeps_both_frames():
    """At K=12 (Topiary 8-12mer mode), p16INK4a and p14ARF tie on 23 aa / 12 windows;
    p16INK4a ranks #1 by broader transcript consensus and both frames are kept."""
    variant = Variant("9", 21971155, "CG", "", grch38)
    reads = _make_cdkn2a_full_length_reads("ENST00000579755", 20, name_prefix="arf")
    evidence = ReadEvidence(
        alt_reads=reads,
        ref_reads=[],
        other_reads=[],
        trimmed_base1_start=21971155,
        trimmed_ref="CG",
        trimmed_alt="",
    )
    proteins = ProteinSequenceCreator(protein_context_peptide_length=12).sorted_protein_sequences_for_variant(
        variant, evidence
    )
    assert len(proteins) == 2
    assert "AELLLLHGGAQL" in proteins[0].amino_acids
    assert "RPSGGAAAAPRRSPTAPTPPLSP" == proteins[1].amino_acids
