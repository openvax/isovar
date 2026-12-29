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


def test_mixed_whitelist_cis_cluster_preserves_fallback_transcript():
    """#1021: Mixed-whitelist cis cluster preserves non-whitelisted fallback transcript for non-whitelisted partner."""
    from varcode import VariantCollection
    from varcode.effects import Intergenic
    from varcode.phasing import MolecularPhaseResolver
    from isovar.effect_prediction import refine_somatic_cluster_effects, top_varcode_effect

    # CDKN2A: v1 overlaps both ENST00000304494 (p16) and ENST00000579755 (p14ARF);
    # pick a second variant v2 on ENST00000579755 (exon 1beta) that does NOT overlap ENST00000304494.
    t_whitelisted = grch38.transcript_by_id("ENST00000304494")
    t_fallback = grch38.transcript_by_id("ENST00000579755")
    v1 = Variant("9", 21971015, "A", "T", grch38)
    assert t_whitelisted.id in {t.id for t in v1.transcripts}
    assert t_fallback.id in {t.id for t in v1.transcripts}

    # Find an exonic position unique to t_fallback (outside t_whitelisted).
    fb_exon = next(
        ex for ex in t_fallback.exons
        if ex.end < t_whitelisted.start or ex.start > t_whitelisted.end
    )
    v2_pos = (fb_exon.start + fb_exon.end) // 2
    ref_base = t_fallback.sequence[0]
    # Use genomic position directly via varcode Variant with reference base matching t_fallback exon.
    # On '-' strand, determine base from transcript sequence offset.
    offset = 0
    for ex in t_fallback.exons:
        if ex == fb_exon:
            break
        offset += ex.end - ex.start + 1
    ex_offset = (fb_exon.end - v2_pos) if t_fallback.strand == "-" else (v2_pos - fb_exon.start)
    tx_base = t_fallback.sequence[offset + ex_offset]
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    ref_base = comp[tx_base] if t_fallback.strand == "-" else tx_base
    alt_base = "G" if ref_base != "G" else "A"
    v2 = Variant("9", v2_pos, ref_base, alt_base, grch38)
    assert t_whitelisted.id not in {t.id for t in v2.transcripts}
    assert t_fallback.id in {t.id for t in v2.transcripts}

    wl = {t_whitelisted.id}
    pre_v1 = top_varcode_effect(v1, transcript_id_whitelist=wl)
    pre_v2 = top_varcode_effect(v2, transcript_id_whitelist=wl)
    assert pre_v1.transcript.id == t_whitelisted.id
    assert pre_v2.transcript is not None and pre_v2.transcript.id != t_whitelisted.id

    class _CisPairSource:
        def has_evidence(self, variant):
            return variant in (v1, v2)

        def in_cis(self, a, b, transcript=None):
            return {a, b} == {v1, v2}

        def partners_in_cis(self, variant):
            return (v2,) if variant == v1 else (v1,) if variant == v2 else ()

    r1 = SimpleNamespace(variant=v1, predicted_effect=pre_v1)
    r2 = SimpleNamespace(variant=v2, predicted_effect=pre_v2)
    refined = refine_somatic_cluster_effects(
        [r1, r2],
        transcript_id_whitelist=wl,
        resolver=MolecularPhaseResolver(_CisPairSource()),
    )
    assert refined[v1].transcript.id == t_whitelisted.id
    # v2 MUST retain its coding/transcript fallback effect rather than being stripped to Intergenic!
    assert not isinstance(refined[v2], Intergenic)
    assert refined[v2].transcript is not None
    expected_v2 = VariantCollection([v1, v2]).effects(
        phase_resolver=MolecularPhaseResolver(_CisPairSource()),
        collapse_cis=True,
    )
    assert refined[v2].transcript.id in {
        e.transcript.id for e in expected_v2 if getattr(e, "transcript", None) is not None
    }


def test_plan_phasing_refinement_skips_undecided_germline_singletons_and_avoids_set_materialization(monkeypatch):
    """#1023: Undecided germline singletons are skipped and GermlineContext is queried via variants_in_window."""
    from varcode import VariantCollection
    from varcode.germline import GermlineContext
    import isovar.effect_prediction as ep
    from isovar.effect_prediction import (
        plan_phasing_refinement_tasks,
        refine_germline_singleton_effect,
    )
    from isovar.read_evidence import ReadEvidence
    from isovar.allele_read import AlleleRead

    v_som = Variant("9", 21971015, "A", "T", grch38)
    v_germ = Variant("9", 21971017, "G", "A", grch38)

    class _NoIterGermlineContext(GermlineContext):
        def __iter__(self):
            raise AssertionError("plan_phasing_refinement_tasks must not materialize set(germline)")

    gctx = _NoIterGermlineContext.from_variants([v_germ])
    pre_eff = VariantCollection([v_som]).effects(germline=gctx).top_priority_effect()

    # Single covering fragment < min_shared_fragments_for_phasing=2 -> in_cis is None -> skipped!
    one_read_som = AlleleRead(
        prefix="AAA", allele="T", suffix="GGG", name="r1",
        source_alignments=((("RG1", "r1", 0), (0, 100, "7M", False)),),
    )
    one_read_germ = AlleleRead(
        prefix="AAA", allele="A", suffix="GGG", name="r1",
        source_alignments=((("RG1", "r1", 0), (0, 100, "7M", False)),),
    )
    undecided = SimpleNamespace(
        variant=v_som,
        predicted_effect=pre_eff,
        alt_reads=(one_read_som,),
        ref_reads=(),
        other_reads=(),
        num_alt_fragments=1,
        phased_variants_in_supporting_reads=set(),
        co_somatic_variants_in_top_protein_sequence=set(),
        germline_read_evidence={
            v_germ: ReadEvidence(v_germ.start, v_germ.ref, v_germ.alt, [], [one_read_germ], [])
        },
        germline_variants_in_top_protein_sequence=set(),
        phasing_settings={"min_shared_fragments_for_phasing": 2},
    )
    clusters, singletons = plan_phasing_refinement_tasks([undecided], germline=gctx)
    assert clusters == []
    assert singletons == []

    # With 2 shared fragments (in_cis=True), it IS scheduled without iterating GermlineContext.
    r2_som = AlleleRead(
        prefix="AAA", allele="T", suffix="GGG", name="r2",
        source_alignments=((("RG1", "r2", 0), (0, 100, "7M", False)),),
    )
    r2_germ = AlleleRead(
        prefix="AAA", allele="A", suffix="GGG", name="r2",
        source_alignments=((("RG1", "r2", 0), (0, 100, "7M", False)),),
    )
    decided = SimpleNamespace(
        **{
            **vars(undecided),
            "alt_reads": (one_read_som, r2_som),
            "num_alt_fragments": 2,
            "germline_read_evidence": {
                v_germ: ReadEvidence(v_germ.start, v_germ.ref, v_germ.alt, [], [one_read_germ, r2_germ], [])
            },
        }
    )
    clusters2, singletons2 = plan_phasing_refinement_tasks([decided], germline=gctx)
    assert clusters2 == []
    assert len(singletons2) == 1

    # Single-transcript variant with transcript_id_whitelist=None uses refine() fast path.
    single_tx = grch38.transcript_by_id("ENST00000579755")
    refine_calls = []

    class _SingleTxVariant:
        transcripts = (single_tx,)

    class _SingleTxEffect:
        reference_transcript = single_tx
        transcript = single_tx

        def refine(self, *, phase_resolver=None, germline=None):
            refine_calls.append((phase_resolver, germline))
            return "refined_fast_path"

    monkeypatch.setattr(
        ep.VariantCollection,
        "effects",
        lambda *a, **kw: (_ for _ in ()).throw(AssertionError("should use single-transcript refine()")),
    )
    res_single = SimpleNamespace(variant=_SingleTxVariant(), predicted_effect=_SingleTxEffect())
    refined_single = refine_germline_singleton_effect(
        res_single,
        transcript_id_whitelist=None,
        germline=gctx,
        resolver=SimpleNamespace(in_cis=lambda *a, **kw: True, has_evidence=lambda *a: True, phased_partners=lambda *a: ()),
    )
    assert refined_single == "refined_fast_path"
    assert len(refine_calls) == 1


def test_top_varcode_effect_calls_varcode_once_with_whitelist_fallback_1062(monkeypatch):
    """#1062: top_varcode_effect calls predicted_effects_for_variant once even when whitelist misses."""
    import isovar.effect_prediction as ep

    calls = []
    orig = ep.predicted_effects_for_variant

    def spy(*args, **kwargs):
        calls.append(kwargs.get("transcript_id_whitelist"))
        return orig(*args, **kwargs)

    monkeypatch.setattr(ep, "predicted_effects_for_variant", spy)
    effect = ep.top_varcode_effect(intergenic_variant, transcript_id_whitelist={"ENST_DOES_NOT_EXIST"})
    assert isinstance(effect, Intergenic)
    assert calls == [None]


def test_plan_phasing_refinement_includes_trans_phased_overlapping_germline_1062():
    """#1062: Under germline_overlap='keep', non-clustered alt-read variants trans-phased with overlapping somatic/germline are scheduled."""
    from varcode.germline import GermlineContext
    from isovar.allele_read import AlleleRead
    from isovar.effect_prediction import plan_phasing_refinement_tasks

    v_som = Variant("9", 21971015, "A", "T", grch38)
    v_overlap = Variant("9", 21971017, "G", "A", grch38)
    gctx = GermlineContext.from_variants([v_overlap])
    tx = grch38.transcript_by_id("ENST00000579755")

    # Fragments f1/f2 carry v_som ALT + v_overlap REF; f3/f4 carry v_som REF + v_overlap ALT (trans!).
    def _rd(allele, name):
        return AlleleRead(
            prefix="AAA", allele=allele, suffix="GGG", name=name,
            source_alignments=((("RG1", name, 0), (0, 100, "7M", False)),),
        )

    res_som = SimpleNamespace(
        variant=v_som,
        predicted_effect=SimpleNamespace(transcript=tx),
        alt_reads=(_rd("T", "f1"), _rd("T", "f2")),
        ref_reads=(_rd("A", "f3"), _rd("A", "f4")),
        other_reads=(),
        num_alt_fragments=2,
        phased_variants_in_supporting_reads=frozenset(),
        co_somatic_variants_in_top_protein_sequence=frozenset(),
        germline_read_evidence={},  # v_overlap excluded via shared overlap set in main.py
        germline_variants_in_top_protein_sequence=frozenset(),
        phasing_settings=None,
    )
    res_overlap = SimpleNamespace(
        variant=v_overlap,
        predicted_effect=SimpleNamespace(transcript=tx),
        alt_reads=(_rd("A", "f3"), _rd("A", "f4")),
        ref_reads=(_rd("G", "f1"), _rd("G", "f2")),
        other_reads=(),
        num_alt_fragments=2,
        phased_variants_in_supporting_reads=frozenset(),
        co_somatic_variants_in_top_protein_sequence=frozenset(),
        germline_read_evidence={},
        germline_variants_in_top_protein_sequence=frozenset(),
        phasing_settings=None,
    )
    clusters, singletons = plan_phasing_refinement_tasks([res_som, res_overlap], germline=gctx)
    assert clusters == []
    assert any(res.variant == v_som and [r.variant for r in ctx] == [v_overlap] for res, ctx in singletons)
