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

from isovar.effect_prediction import (
    predicted_effects_for_variant,
    top_varcode_effect,
    reference_coding_transcripts_for_variant
)
from varcode import Variant
from varcode.effects import Intergenic
from .genomes_for_testing import grch38
from isovar.reference_context_helpers import reference_contexts_for_variant
from types import SimpleNamespace

# intergenic variant from error log of using Isovar 1.0.0
intergenic_variant = Variant('1', 30256419, 'G', 'T', 'GRCh37')


def test_top_effect_outside_of_gene():
    top_effect = top_varcode_effect(intergenic_variant)
    assert top_effect is not None
    assert isinstance(top_effect, Intergenic)


def test_reference_coding_transcripts_outside_of_gene():
    transcripts = \
        reference_coding_transcripts_for_variant(
            intergenic_variant)
    assert len(transcripts) == 0


def test_empty_transcript_whitelist_excludes_transcriptless_effects():
    assert len(predicted_effects_for_variant(intergenic_variant, transcript_id_whitelist=set())) == 0
    assert len(predicted_effects_for_variant(intergenic_variant, transcript_id_whitelist=None)) > 0


def test_empty_transcript_whitelist_does_not_broaden_reference_scope():
    variant = Variant("14", 101980529, "G", "A", genome=grch38)
    unrestricted = reference_contexts_for_variant(variant, context_size=30)
    assert unrestricted
    assert reference_contexts_for_variant(variant, context_size=30, transcript_id_whitelist=set()) == []
    tid = unrestricted[0].transcripts[0].id
    restricted = reference_contexts_for_variant(variant, context_size=30, transcript_id_whitelist={tid})
    assert restricted
    assert {t.id for c in restricted for t in c.transcripts} == {tid}


def test_nonexonic_splice_transcript_has_no_rna_reference_context(monkeypatch):
    """A retained splice effect need not provide an exonic RNA translation path."""
    variant = Variant("X", 100, "C", "T", genome=None)

    def no_exonic_offset(_position):
        raise ValueError("position is outside this transcript's exons")

    transcript = SimpleNamespace(
        name="splice-only", sequence="ATGAAA", strand="-",
        contains_start_codon=True, contains_stop_codon=True,
        protein_sequence="MK", spliced_offset=no_exonic_offset)
    monkeypatch.setattr(
        "isovar.reference_context_helpers.reference_coding_transcripts_for_variant",
        lambda **_kwargs: [transcript])

    assert reference_contexts_for_variant(variant, context_size=3) == []


def test_refine_germline_singleton_effect_catches_cross_transcript_priority_shift():
    """#977: Germline phasing re-evaluates all overlapping transcripts (CDKN2A p16 -> p14ARF PrematureStop)."""
    from varcode import VariantCollection
    from varcode.effects import PrematureStop
    from varcode.germline import GermlineContext
    from varcode.phasing import MolecularPhaseResolver
    from isovar.effect_prediction import refine_germline_singleton_effect

    class _AlwaysCisSource:
        def has_evidence(self, variant):
            return True

        def in_cis(self, v1, v2, transcript=None):
            return True

        def partners_in_cis(self, variant):
            return ()

    somatic = Variant("9", 21971015, "A", "T", grch38)
    germline = Variant("9", 21971017, "G", "A", grch38)
    germline_ctx = GermlineContext.from_variants([germline])
    resolver = MolecularPhaseResolver(_AlwaysCisSource())

    pre_top = VariantCollection([somatic]).effects().top_priority_effect()
    assert not isinstance(pre_top, PrematureStop)
    expected_top = VariantCollection([somatic]).effects(
        germline=germline_ctx,
        phase_resolver=resolver,
        collapse_cis=True,
    ).top_priority_effect()
    assert isinstance(expected_top, PrematureStop)
    assert expected_top.transcript.id == "ENST00000579755"

    dummy_result = SimpleNamespace(variant=somatic, predicted_effect=pre_top)
    refined = refine_germline_singleton_effect(
        dummy_result,
        germline=germline_ctx,
        resolver=resolver,
    )
    assert isinstance(refined, PrematureStop)
    assert refined.transcript.id == expected_top.transcript.id
    assert refined.short_description == expected_top.short_description

    # Multi-transcript whitelist also catches the cross-transcript shift.
    refined_multi = refine_germline_singleton_effect(
        dummy_result,
        transcript_id_whitelist={pre_top.transcript.id, "ENST00000579755"},
        germline=germline_ctx,
        resolver=resolver,
    )
    assert isinstance(refined_multi, PrematureStop)
    assert refined_multi.transcript.id == "ENST00000579755"
