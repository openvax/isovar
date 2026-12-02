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

from dataclasses import dataclass

import pytest

from varcode import ReadPhaseResolver, apply_phase_resolver_to_effects, iter_candidate_paths, load_vcf

from isovar import IsovarMutantTranscript, IsovarReadPhasing, run_isovar

from .testing_helpers import data_path


class IsovarReadEvidence(IsovarReadPhasing, IsovarMutantTranscript):
    pass


@pytest.fixture(scope="module")
def b16_results():
    return run_isovar(
        variants=data_path("data/b16.f10/b16.vcf"),
        alignment_file=data_path("data/b16.f10/b16.combined.sorted.bam"))


@pytest.fixture(scope="module")
def result_and_transcript(b16_results):
    result = next(
        isovar_result
        for isovar_result in b16_results
        if isovar_result.has_mutant_protein_sequence_from_rna
    )
    transcript = result.top_protein_sequence.transcripts[0]
    return b16_results, result, transcript


def test_composed_isovar_source_initializes_both_provider_indexes(
        result_and_transcript):
    results, result, transcript = result_and_transcript
    source = IsovarReadEvidence(results)

    assert source.has_evidence(result.variant)
    assert source.mutant_transcript(result.variant, transcript) is not None


def test_isovar_mutant_transcript_exposes_observed_transcript(result_and_transcript):
    results, result, transcript = result_and_transcript
    source = IsovarMutantTranscript(results)

    mutant_transcript = source.mutant_transcript(result.variant, transcript)
    assert mutant_transcript is not None
    assert mutant_transcript.reference_transcript.id == transcript.id
    assert mutant_transcript.cdna_sequence in result.top_protein_sequence.cdna_sequences
    assert mutant_transcript.mutant_protein_sequence == result.top_protein_sequence.amino_acids
    assert mutant_transcript.annotator_name == "isovar"
    assert len(mutant_transcript.edits) >= 1
    assert any(
        edit.source_variant is not None and
        edit.source_variant == result.variant
        for edit in mutant_transcript.edits
    )


def test_read_phase_resolver_applies_isovar_mutant_transcript(result_and_transcript):
    results, result, transcript = result_and_transcript
    source = IsovarReadEvidence(results)
    resolver = ReadPhaseResolver(source)

    @dataclass
    class DummyEffect(object):
        variant: object
        transcript: object
        mutant_transcript: object = None

    effect = DummyEffect(variant=result.variant, transcript=transcript)
    effects = [effect]

    resolved_effects = apply_phase_resolver_to_effects(effects, resolver)
    assert resolved_effects == effects
    assert effect.mutant_transcript is not None
    assert effect.mutant_transcript.reference_transcript.id == transcript.id
    assert resolver.phased_partners(result.variant, transcript) == source.partners_in_cis(result.variant)


def test_b16_effects_accept_composed_isovar_source(result_and_transcript):
    results, result, transcript = result_and_transcript
    source = IsovarReadEvidence(results)
    resolver = ReadPhaseResolver(source)
    tumor = load_vcf(data_path("data/b16.f10/b16.vcf"))

    effects = tumor.effects(phase_resolver=resolver)
    matching_effects = [
        effect
        for effect in effects
        if (
            getattr(effect, "variant", None) == result.variant and
            getattr(getattr(effect, "transcript", None), "id", None) == transcript.id
        )
    ]
    assert matching_effects
    observed_candidates = [
        (candidate, path)
        for effect in matching_effects
        for candidate, path in iter_candidate_paths(effect)
        if candidate is not None and candidate.mutant_transcript is not None
        and candidate.mutant_protein_sequence == result.top_protein_sequence.amino_acids
    ]
    assert observed_candidates
    for candidate, path in observed_candidates:
        model = candidate.mutant_transcript
        assert model.reference_transcript.id == transcript.id
        assert model.cdna_sequence in result.top_protein_sequence.cdna_sequences
        # A supplied window does not replace the complete DNA prediction or
        # establish a complete patient baseline. Varcode retains it explicitly.
        assert candidate.original_protein_sequence is None
        assert candidate.modifies_protein_sequence is None
        assert "rna_observation" in path[-1].evidence


def test_isovar_mutant_transcript_stamps_protein_completeness(result_and_transcript):
    """#762: IsovarMutantTranscript explicitly stamps evidence['protein_completeness']."""
    from types import SimpleNamespace

    from isovar.translation_helpers import translation_protein_completeness

    results, result, transcript = result_and_transcript
    source = IsovarMutantTranscript(results)
    mt = source.mutant_transcript(result.variant, transcript)
    assert mt is not None
    completeness = mt.evidence["protein_completeness"]
    assert completeness in {"start_to_stop", "partial_start", "partial_end", "partial_both"}
    # On varcode >= 13.8 / 14.x, MutantTranscript.protein_completeness resolves from evidence.
    if hasattr(mt, "protein_completeness"):
        assert str(mt.protein_completeness) == completeness

    # Verify all five boundary states explicitly.
    def _mock_translation(amino_acids, *, contains_start, matched_before, full_before, offset, stop):
        return SimpleNamespace(
            amino_acids=amino_acids,
            ends_with_stop_codon=stop,
            reference_context=SimpleNamespace(
                contains_start_codon=contains_start,
                sequence_before_variant_locus="A" * full_before,
                offset_to_first_complete_codon=offset,
            ),
            variant_orf=SimpleNamespace(
                reference_cdna_sequence_before_variant="A" * matched_before,
            ),
        )

    assert translation_protein_completeness(
        _mock_translation("MAC", contains_start=True, matched_before=9, full_before=9, offset=0, stop=True)
    ) == "start_to_stop"
    assert translation_protein_completeness(
        _mock_translation("MAC", contains_start=True, matched_before=9, full_before=9, offset=0, stop=False)
    ) == "partial_end"
    assert translation_protein_completeness(
        _mock_translation("MAC", contains_start=False, matched_before=6, full_before=9, offset=0, stop=True)
    ) == "partial_start"
    assert translation_protein_completeness(
        _mock_translation("MAC", contains_start=False, matched_before=6, full_before=9, offset=0, stop=False)
    ) == "partial_both"
    # Even if reference_context contains the start codon, a shorter RNA prefix that
    # stops after the start codon is partial at the N-terminus.
    assert translation_protein_completeness(
        _mock_translation("MAC", contains_start=True, matched_before=3, full_before=9, offset=0, stop=False)
    ) == "partial_both"
    assert translation_protein_completeness(
        _mock_translation("", contains_start=True, matched_before=9, full_before=9, offset=0, stop=False)
    ) == "unknown"
