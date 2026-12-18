"""Regression coverage for #522's filtering and RNA/prediction comparisons."""
from types import SimpleNamespace

import pytest
from varcode import (
    EffectCandidate, GermlineContext, MutantTranscript,
    RNAEvidence, Variant, apply_rna_evidence_to_effects, iter_candidate_paths,
    make_rna_outcome,
)
from varcode.effects import EffectCollection, MutationEffect, StructuralVariantEffect
from varcode.effects import Intronic, Substitution, Unresolved
from varcode.effect_hypotheses import (
    ClassifiedOutcome, EffectHypothesis, RealizedTranscriptProduct,
)
try:
    from varcode.effect_hypotheses import RealizedEffectCandidate
except ImportError:
    RealizedEffectCandidate = None

from isovar.effect_prediction import (
    effect_in_coding_sequence, effect_outcomes, has_mutant_protein_sequence,
    predicted_effects_for_variant, reference_coding_transcripts_for_variant,
    top_varcode_effect, effect_protein_comparisons,
)
from isovar.default_parameters import DEFAULT_FILTER_FLAGS
from isovar.filtering import evaluate_boolean_filters
from isovar.isovar_result import IsovarResult
from isovar.read_evidence import ReadEvidence


class Outcomes(StructuralVariantEffect):
    def __init__(self, *effects):
        super().__init__(None, None, primary_effects=())
        self.candidates = tuple(EffectCandidate(e, source="fixture") for e in effects)


def prediction(sequence="MACDEFG", offset=2, aa_alt="C", coding=True):
    effect = MutationEffect(variant=None)
    effect.mutant_protein_sequence = sequence
    effect.aa_mutation_start_offset = offset
    effect.aa_alt = aa_alt
    effect._original_protein_sequence = "MAYDEFG"
    effect.modifies_coding_sequence = coding
    return effect


def result(effect, protein="ACD"):
    sequence = SimpleNamespace(amino_acids=protein, mutation_start_idx=1, mutation_end_idx=2)
    return IsovarResult(variant=None, read_evidence=None, predicted_effect=effect,
                        sorted_protein_sequences=[] if protein is None else [sequence])


def test_real_scp2_splice_alternatives_survive_filters_and_reference_selection():
    variant = Variant("1", 53513530, "A", "C", genome=75)
    scope = {"ENST00000371514"}
    effects = predicted_effects_for_variant(
        variant, transcript_id_whitelist=scope, only_coding_effects=True,
        require_mutant_protein_sequence=True)
    effect, = effects
    assert isinstance(effect, Substitution)
    assert effect.short_description == "p.D490A"
    assert effect.mutant_protein_sequence is not None
    assert len({e.mutant_protein_sequence for e in effect_outcomes(effect)
                if e.mutant_protein_sequence is not None}) >= 2
    assert len(effect.candidates) >= 3
    assert any(e.mutant_protein_sequence is None for e in effect_outcomes(effect))
    assert {t.id for t in reference_coding_transcripts_for_variant(variant, scope)} == scope
    assert isinstance(top_varcode_effect(variant, scope), Substitution)
    assert reference_coding_transcripts_for_variant(variant, set()) == []
    r = IsovarResult(variant=variant, predicted_effect=effect,
                     read_evidence=ReadEvidence.from_variant_and_allele_reads(variant, []))
    record = r.to_record()
    assert record["predicted_effect_class"] == "Substitution"
    assert record["predicted_effect"] == "p.D490A"
    assert record["has_mutant_protein_sequence_from_predicted_effect"] is True
    assert record["predicted_effect_mutant_protein_sequence"] == effect.mutant_protein_sequence
    assert record["has_protein_changing_predicted_effect"] is True
    assert record["protein_sequence_matches_predicted_mutation_effect"] is None


def test_real_intronic_primary_keeps_alternative_and_candidate_aware_default_filter():
    variant = Variant("7", 117531117, "A", "C", genome=87)
    scope = {"ENST00000003084"}
    effect, = predicted_effects_for_variant(
        variant, transcript_id_whitelist=scope, only_coding_effects=True,
        require_mutant_protein_sequence=True)
    assert isinstance(effect, Intronic)
    assert effect.modifies_coding_sequence is False
    assert any(e.modifies_protein_sequence is True for e in effect_outcomes(effect))
    assert {t.id for t in reference_coding_transcripts_for_variant(variant, scope)} == scope
    r = result(effect, protein=None)
    assert r.predicted_effect_modifies_protein_sequence is False
    assert r.has_protein_changing_predicted_effect is True
    assert "has_protein_changing_predicted_effect" in DEFAULT_FILTER_FLAGS
    assert evaluate_boolean_filters(r, ["has_protein_changing_predicted_effect"]) == {
        "has_protein_changing_predicted_effect": True}
    assert effect.candidates[0].effect is effect


def _make_realized_candidate(effect, outcomes):
    if RealizedEffectCandidate is not None:
        return RealizedEffectCandidate(effect, outcomes, (), None, None, 0)
    return EffectCandidate(
        effect=effect,
        source="varcode.transcript_model",
        outcomes=outcomes,
        ordinal_key=(),
        probability=None,
        phase_mass=None,
        first_enumeration_index=0,
    )


def _attach_realized(effect, candidates):
    if RealizedEffectCandidate is not None:
        effect.realized_candidates = candidates
    else:
        effect.candidates = candidates


def realized(effect, baseline, *, phase="unknown", mutant="MACDEFG", start=None):
    outcome = ClassifiedOutcome(
        EffectHypothesis(evidence={"phase": phase}), effect,
        RealizedTranscriptProduct(None, None, baseline),
        RealizedTranscriptProduct(None, None, mutant, start_codon_present=start))
    return _make_realized_candidate(effect, (outcome,))


def test_shared_effect_retains_distinct_patient_baselines_in_protein_windows():
    effect = prediction()
    cis = realized(effect, "MAWDEFG", phase="cis")
    trans = realized(effect, "MAYDEFG", phase="trans")
    _attach_realized(effect, (cis, trans))
    assert list(effect_outcomes(effect)) == [effect]
    assert list(effect_protein_comparisons(effect)) == [
        (effect, "MAWDEFG", "MACDEFG"), (effect, "MAYDEFG", "MACDEFG")]
    r = result(effect)
    assert r.trimmed_reference_protein_sequence is None
    assert r.trimmed_predicted_mutant_protein_sequence == "ACD"
    assert r.protein_sequence_matches_predicted_mutation_effect is True
    attached = effect.realized_candidates if RealizedEffectCandidate is not None else effect.candidates
    assert attached[0] is cis
    assert trans.outcomes[0].hypothesis.evidence == {"phase": "trans"}


def test_realized_products_do_not_fall_back_to_effect_reference_or_infer_start():
    effect = prediction()
    _attach_realized(effect, (realized(effect, None, start=False),))
    assert list(effect_protein_comparisons(effect)) == [(effect, None, None)]
    assert not has_mutant_protein_sequence(effect)
    assert result(effect).trimmed_reference_protein_sequence is None
    assert result(effect).protein_sequence_matches_predicted_mutation_effect is None


def test_real_patient_hypotheses_and_partial_rna_keep_unavailable_baseline():
    variant = Variant("7", 117531115, "G", "A", genome=87)
    transcript = variant.genome.transcript_by_id("ENST00000003084")
    germline = Variant("7", 117531113, "A", "C", genome=87)
    predicted = variant.effect_on_transcript(
        transcript, germline=GermlineContext.from_variants([germline]))
    original_candidates = predicted.candidates
    assert {state for c in original_candidates
            for _, state in c.phase} == {"cis", "trans"}
    observed = Unresolved(variant, transcript, "observed_rna")
    observed.mutant_transcript = MutantTranscript.from_sequence(
        "ATGGCTTAA", reference_transcript=transcript, mutant_protein_sequence="MA",
        annotator_name="reads", evidence={"sequence_status": "junction_fragment"})
    observations = RNAEvidence([make_rna_outcome(
        observed, source="reads", transcript_model_id="partial", read_count=7)])
    effects = EffectCollection([predicted])
    apply_rna_evidence_to_effects(effects, observations)
    effect = effects[0]
    comparisons = list(effect_protein_comparisons(effect))
    partial = next(row for row in comparisons if row[2] == "MA")
    assert partial[1] is None
    assert partial[0].mutant_transcript.cdna_sequence == "ATGGCTTAA"
    assert partial[0].modifies_protein_sequence is None
    paths = list(iter_candidate_paths(effect))
    candidate = next(path[-1] for terminal, path in paths if terminal is partial[0])
    assert candidate.evidence["rna_observation"]["read_count"] == 7
    assert partial[0].original_protein_sequence is None
    assert len(comparisons) >= len(original_candidates) + 1
    assert has_mutant_protein_sequence(effect)
    assert result(effect).trimmed_reference_protein_sequence is None


@pytest.mark.parametrize("statuses, expected", [
    ((False, False), False), ((False, None), None), ((False, True, None), True)])
def test_aggregate_protein_change_does_not_relabel_selected_comparison(statuses, expected):
    effects = [prediction() for _ in statuses]
    for effect, status in zip(effects, statuses):
        effect.modifies_protein_sequence = status
    selected = effects[0]
    selected.candidates = tuple(EffectCandidate(e) for e in effects)
    r = result(selected)
    assert r.predicted_effect_modifies_protein_sequence is statuses[0]
    assert r.has_protein_changing_predicted_effect is expected


@pytest.mark.parametrize("coding, expected", [(True, True), (False, False), (None, True)])
def test_coding_filter_keeps_uncertainty(coding, expected):
    assert effect_in_coding_sequence(prediction(coding=coding)) is expected
    assert effect_in_coding_sequence(Outcomes(prediction(coding=False),
                                              prediction(coding=coding))) is expected


def test_filters_preserve_whole_nested_set_and_provenance():
    coding = prediction()
    coding.transcript = SimpleNamespace(id="coding", complete=True, is_protein_coding=True)
    effect = Outcomes(prediction(sequence=None, coding=False), Outcomes(coding))
    effect.transcript = coding.transcript
    effect.variant = Variant("1", 1, "A", "C", genome=75)
    original = EffectCollection([effect])
    variant = SimpleNamespace(effects=lambda **kwargs: original)
    filtered = predicted_effects_for_variant(
        variant, only_coding_transcripts=True, only_coding_effects=True,
        require_mutant_protein_sequence=True)
    assert list(filtered) == [effect]
    assert filtered[0] is effect
    assert filtered[0].candidates[1].source == "fixture"
    assert len(effect.candidates) == 2


def test_self_candidates_nested_sets_and_cycles_terminate():
    effect = Outcomes()
    effect.mutant_protein_sequence = "M"
    effect.candidates = (EffectCandidate(effect), EffectCandidate(Outcomes(prediction())))
    assert list(effect_outcomes(effect))[0] is effect
    assert len(list(effect_outcomes(effect))) == 2
    assert has_mutant_protein_sequence(effect)
    cycle = Outcomes(effect)
    effect.candidates = (EffectCandidate(cycle),)
    assert list(effect_outcomes(effect)) == [None]


@pytest.mark.parametrize("sequence, expected", [(None, False), ("", True), ("M", True)])
def test_known_candidate_sequence_availability(sequence, expected):
    effect = Outcomes(prediction(sequence=sequence))
    assert has_mutant_protein_sequence(effect) is expected
    assert result(effect).has_mutant_protein_sequence_from_predicted_effect is expected


def test_match_uses_second_candidate_and_its_own_offset():
    effect = Outcomes(prediction(sequence="MAYDEFG"),
                      prediction(sequence="MMMACDEFG", offset=4),
                      prediction(sequence=None))
    r = result(effect)
    assert r.predicted_effect is effect
    assert r.trimmed_predicted_mutant_protein_sequence is None
    assert r.num_amino_acid_mismatches_from_predicted_effect == 0
    assert r.protein_sequence_matches_predicted_mutation_effect is True


@pytest.mark.parametrize("include_unknown, expected", [(False, False), (True, None)])
def test_nonmatch_is_not_negative_when_an_outcome_is_unresolved(include_unknown, expected):
    effects = [prediction(sequence="MAYDEFG"), prediction(sequence="MAWDEFG")]
    if include_unknown:
        effects.append(prediction(sequence=None))
    r = result(Outcomes(*effects))
    assert r.num_amino_acid_mismatches_from_predicted_effect == 1
    assert r.protein_sequence_matches_predicted_mutation_effect is expected


@pytest.mark.parametrize("effect", [None, Outcomes(), Outcomes(prediction(sequence=None)),
                                  Outcomes(prediction(offset=None))])
def test_no_comparable_candidate_is_unknown(effect):
    r = result(effect)
    assert r.trimmed_predicted_mutant_protein_sequence is None
    assert r.num_amino_acid_mismatches_from_predicted_effect is None
    assert r.protein_sequence_matches_predicted_mutation_effect is None


def test_scalar_windows_require_agreement_and_keep_single_effect_behavior():
    for effect in [prediction(), Outcomes(prediction(), prediction())]:
        r = result(effect)
        assert r.trimmed_predicted_mutant_protein_sequence == "ACD"
        assert r.trimmed_reference_protein_sequence == "AYD"
        assert r.protein_sequence_matches_predicted_mutation_effect is True
    assert result(Outcomes(prediction(), prediction(offset=3))).trimmed_reference_protein_sequence is None
    r = result(prediction(), protein=None)
    assert r.trimmed_predicted_mutant_protein_sequence is None
    assert r.protein_sequence_matches_predicted_mutation_effect is None


def test_ttc3_rna_interval_and_cdna_survive_unresolved_dna_splice_alternatives():
    from isovar.allele_read import AlleleRead
    from isovar.protein_sequence_creator import ProteinSequenceCreator
    from isovar.reference_context_helpers import reference_contexts_for_variant

    variant = Variant("21", 37140673, "G", "A", genome=87)
    ids = {"ENST00000354749", "ENST00000355666", "ENST00000399017", "ENST00000540756"}
    context, = reference_contexts_for_variant(variant, context_size=36)
    assert {t.id for t in context.transcripts} == ids
    assert all(t.complete for t in context.transcripts)
    # Construct reads on the annotated splice path. The original BAM for #81
    # is unavailable. Both sequences are in positive genomic orientation.
    prefix = "ACTGTGGAATTGGAAAAGTATATTTGAAAAAAAACA"
    suffix = "ATTTCTAGAAGCTCTCAATCACTTTGAGAAAGCAAG"
    reads = [AlleleRead(prefix, "A", suffix, name) for name in ("r1", "r2", "r3")]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, reads)
    proteins = ProteinSequenceCreator().sorted_protein_sequences_for_variant(variant, evidence)
    effect = top_varcode_effect(variant)
    assert any(e is None or e.aa_mutation_start_offset is None for e in effect_outcomes(effect))
    r = IsovarResult(variant, evidence, effect, proteins)
    record = r.to_record()
    assert record["protein_sequence"] == "CGIGKVYLKKNKFLEALNHFEKA"
    assert (record["protein_sequence_mutation_start_idx"], record["protein_sequence_mutation_end_idx"]) == (11, 12)
    assert set(r.top_protein_sequence.transcript_ids) == ids
    assert r.top_protein_sequence.cdna_sequences == {prefix + "A" + suffix}
    assert record["predicted_effect_aa_mutation_start_offset"] == effect.aa_mutation_start_offset
    assert record["predicted_mutant_protein_start_idx"] is None
    assert record["predicted_mutant_protein_end_idx"] is None


def test_reference_start_loss_position_does_not_place_an_unknown_mutant_protein():
    from varcode.effects import StartLoss

    variant = Variant("21", 37140673, "G", "A", genome=87)
    transcript = variant.genome.transcript_by_id("ENST00000354749")
    # Construct a real start loss at the annotated initiation codon.
    start_loss = Variant("21", min(transcript.start_codon_positions), "A", "G", genome=87)
    effect = start_loss.effect_on_transcript(transcript)
    assert isinstance(effect, StartLoss)
    assert result(effect).predicted_mutant_protein_interval is None


@pytest.mark.parametrize("interval", [(0, 1), (2, 2)])
def test_dna_consensus_requires_both_the_product_and_the_interval(interval):
    start, end = interval
    first = prediction(offset=start)
    first.aa_mutation_end_offset = end
    second = prediction(offset=start)
    second.aa_mutation_end_offset = end
    assert result(Outcomes(first, second)).predicted_mutant_protein_interval == interval
    second.mutant_protein_sequence = "MAYDEFG"
    assert result(Outcomes(first, second)).predicted_mutant_protein_interval is None


def test_predicted_mutant_protein_interval_across_varcode_effect_classes():
    from varcode.effects import (
        ComplexSubstitution, Deletion, FrameShift, FrameShiftTruncation,
        Insertion, PrematureStop, Silent, StartLoss, StopLoss,
    )

    variant = Variant("21", 37140673, "G", "A", genome=87)
    transcript = variant.genome.transcript_by_id("ENST00000354749")
    prot = transcript.protein_sequence
    alt_aa = "A" if prot[10] != "A" else "G"
    cases = [
        (Substitution(variant, transcript, 10, prot[10], alt_aa), (10, 11)),
        (ComplexSubstitution(variant, transcript, 10, prot[10:12], "GGG"), (10, 13)),
        (Insertion(variant, transcript, 10, "GGG"), (10, 13)),
        (Deletion(variant, transcript, 10, prot[10:12]), (10, 10)),
        (FrameShift(variant, transcript, 10, "ABCD"), (10, 14)),
        (FrameShiftTruncation(variant, transcript, 10, prot[10]), (10, 10)),
        (PrematureStop(variant, transcript, 10, prot[10], ""), (10, 10)),
        (StopLoss(variant, transcript, prot[-1], "XYZ"), (len(prot) - 1, len(prot) + 2)),
        (StartLoss(variant, transcript), None),
        (Silent(variant, transcript, 10, prot[10]), None),
        (Intronic(variant, transcript, transcript.exons[0], 50), None),
        (None, None),
    ]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, [])
    for effect, expected in cases:
        r = IsovarResult(variant, evidence, effect, [])
        assert r.predicted_mutant_protein_interval == expected
        record = r.to_record()
        if expected is None:
            assert record["predicted_mutant_protein_start_idx"] is None
            assert record["predicted_mutant_protein_end_idx"] is None
        else:
            assert (
                record["predicted_mutant_protein_start_idx"],
                record["predicted_mutant_protein_end_idx"],
            ) == expected
        if effect is None:
            assert record["predicted_effect"] is None
            assert record["predicted_effect_class"] is None


def test_predicted_mutant_protein_interval_for_germline_phased_and_bounds():
    # Real upstream 3bp germline deletion shifts the patient mutant protein in cis
    # (p.A106T vs p.A107T in trans), so an unphased call has no consensus interval.
    transcript = Variant("7", 117531115, "G", "A", genome=87).genome.transcript_by_id(
        "ENST00000003084"
    )
    exon = next(e for e in transcript.exons if e.start <= 117531050 <= e.end)
    p_del, p_snv = exon.start + 15, exon.start + 45
    ref3 = transcript.sequence[transcript.spliced_offset(p_del):transcript.spliced_offset(p_del) + 3]
    ref1 = transcript.sequence[transcript.spliced_offset(p_snv)]
    alt1 = "A" if ref1 != "A" else "C"
    g_del = Variant("7", p_del, ref3, "", genome=87)
    v_snv = Variant("7", p_snv, ref1, alt1, genome=87)
    unphased = v_snv.effect_on_transcript(transcript, germline=GermlineContext.from_variants([g_del]))
    assert result(unphased).predicted_mutant_protein_interval is None

    # Concordant realized outcomes (differing patient baselines, identical mutant product
    # and interval) report the shared interval; empty realized outcomes return None.
    shared = prediction(offset=2)
    shared.aa_mutation_end_offset = 3
    _attach_realized(
        shared,
        (
            realized(shared, "MAWDEFG", phase="cis"),
            realized(shared, "MAYDEFG", phase="trans"),
        ),
    )
    assert result(shared).predicted_mutant_protein_interval == (2, 3)

    if RealizedEffectCandidate is not None:
        empty_realized = prediction(offset=2)
        empty_realized.aa_mutation_end_offset = 3
        _attach_realized(empty_realized, (_make_realized_candidate(empty_realized, ()),))
        assert result(empty_realized).predicted_mutant_protein_interval is None

    # Out-of-bounds or inverted intervals are rejected as unavailable.
    for start, end in ((-1, 1), (3, 2), (2, 99)):
        bad = prediction(offset=start)
        bad.aa_mutation_end_offset = end
        assert result(bad).predicted_mutant_protein_interval is None
