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

"""Varcode effect-prediction wrappers and coding transcript selection helpers."""

from collections.abc import Iterator

from varcode import (
    DEFAULT_RAISE_ON_ERROR,
    MolecularPhaseResolver,
    MutationEffect,
    Variant,
    VariantCollection,
    iter_candidate_effects,
    iter_candidate_paths,
)
from varcode.effects import (
    ComplexSubstitution,
    Deletion,
    FrameShift,
    Insertion,
)
from varcode.structural_variant import StructuralVariant
from varcode import effect_hypotheses as _effect_hypotheses

from .logging import get_logger
from .read_phasing import IsovarReadPhasing

RealizedEffectCandidate = getattr(_effect_hypotheses, "RealizedEffectCandidate", None)

logger = get_logger(__name__)


def variant_effect_summary(variant, effects):
    """Describe DNA-predicted coding consequences independently of RNA support.

    Categories follow the selected annotation effect. Unresolved alternatives
    are not promoted to a coding indel from the genomic length difference alone.
    Literal SNVs retain their allele category even when they affect splicing.
    """
    top = effects.top_priority_effect() if effects else None
    delta = len(variant.original_alt) - len(variant.original_ref)
    category = ("SNV" if len(variant.original_ref) == len(variant.original_alt) == 1 else
                "Frameshift" if isinstance(top, FrameShift) else
                "In-frame indel" if delta and delta % 3 == 0 and
                isinstance(top, (Insertion, Deletion, ComplexSubstitution)) else "Other non-SNV")
    return dict(category=category, top_effect_type=type(top).__name__ if top is not None else None,
                reference_coding_effect=any(
                    outcome is not None and outcome.modifies_coding_sequence is True
                    for effect in effects for outcome in effect_outcomes(effect)))


def effect_in_coding_sequence(effect: MutationEffect | None) -> bool:
    """Keep potentially coding effects, including unresolved alternatives.

    The selected effect's own flag remains unchanged. Ordinary Varcode results
    and legacy outcome sets both retain all candidate comparisons.
    """
    if effect is None:
        return False
    return effect.modifies_coding_sequence is not False or any(
        candidate is None or candidate.modifies_coding_sequence is not False
        for candidate in iter_candidate_effects(effect))


def effect_outcomes(effect: MutationEffect | None) -> Iterator[MutationEffect | None]:
    """Yield terminal candidate effects once by identity, retaining unknowns.

    This compatibility name uses Varcode's shared traversal. For evidence or
    patient-baseline comparisons use ``iter_candidate_paths`` instead, since
    distinct provenance paths may lead to the same effect.
    """
    yield from iter_candidate_effects(effect)


def effect_protein_comparisons(
        effect: MutationEffect | None,
) -> Iterator[tuple[MutationEffect | None, str | None, str | None]]:
    """Yield each comparison's effect, baseline protein and mutant protein.

    Realized outcomes retain their own patient products, including separate
    phase/baseline hypotheses which share a terminal effect. Legacy and bare
    effects use their standard sequence accessors. Unavailable products stay
    ``None``; an empty string is a known empty protein. The original candidate
    graph, evidence and ordering are never modified.
    """
    for terminal, path in iter_candidate_paths(effect):
        candidate = path[-1] if path else None
        is_realized = (
            candidate is not None
            and (
                (RealizedEffectCandidate is not None and isinstance(candidate, RealizedEffectCandidate))
                or getattr(candidate, "has_enumerated_outcomes", False)
                or bool(getattr(candidate, "outcomes", ()))
            )
        )
        if terminal is not None and is_realized:
            if not candidate.outcomes:
                yield None, None, None
            for outcome in candidate.outcomes:
                yield (
                    outcome.effect,
                    outcome.baseline.to_mutant_transcript().mutant_protein_sequence,
                    outcome.mutant.to_mutant_transcript().mutant_protein_sequence)
        else:
            yield (terminal, getattr(terminal, "original_protein_sequence", None),
                   getattr(terminal, "mutant_protein_sequence", None))


def has_mutant_protein_sequence(effect: MutationEffect | None) -> bool:
    """Whether at least one outcome has a known protein (possibly empty)."""
    return any(mutant is not None for _, _, mutant in effect_protein_comparisons(effect))

def predicted_effects_for_variant(
        variant,
        transcript_id_whitelist=None,
        only_coding_transcripts=False,
        only_coding_effects=False,
        require_mutant_protein_sequence=False,
        germline=None,
        *,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        precomputed_effects=None):
    """
    For a given variant, return its set of predicted effects. Optionally
    filter to transcripts where this variant results in a non-synonymous
    change to the protein sequence.

    Parameters
    ----------
    variant : varcode.Variant

    transcript_id_whitelist : set
        Filter effect predictions to only include these transcripts

    only_coding_transcripts : bool
        If True, then only return effects on protein coding transcripts

    only_coding_effects : bool
        If True, retain effects which can change coding sequence, including
        silent changes, potential splice consequences and unresolved effects.
        Outcome sets are retained intact.

    require_mutant_protein_sequence : bool
        Drop effects without any known candidate protein sequence. Retained
        sets can still contain unresolved alternatives.

    germline : varcode.GermlineContext or None
        Optional patient germline context passed through to
        ``variant.effects(..., germline=germline)`` so predicted outcomes
        include cis/trans germline hypotheses.

    extra_orfs : optional
        Optional Varcode extra-ORF catalog or evidence selection.

    annotator : str or varcode.EffectAnnotator or None, optional
        Optional Varcode annotator override.

    raise_on_error : bool or None, optional
        Varcode error handling policy (default ``varcode.DEFAULT_RAISE_ON_ERROR``:
        missing contigs yield ``Failure`` while reference mismatches and other
        annotation errors propagate; ``False`` retains all failures; ``True``
        raises on every error).

    precomputed_effects : varcode.EffectCollection or None, optional
        Optional pre-selection ``EffectCollection`` from which to slice
        ``variant`` without recomputing DNA effects.

    Returns a varcode.EffectCollection object
    """
    if precomputed_effects is not None:
        effects = precomputed_effects.effects_for_variant(variant)
    elif isinstance(variant, (Variant, StructuralVariant)):
        effects = VariantCollection([variant]).effects(
            raise_on_error=raise_on_error,
            germline=germline,
            extra_orfs=extra_orfs,
            annotator=annotator,
        )
    else:
        effect_kwargs: dict[str, object] = {
            "raise_on_error": False if raise_on_error is None else raise_on_error
        }
        if germline is not None:
            effect_kwargs["germline"] = germline
        if extra_orfs is not None:
            effect_kwargs["extra_orfs"] = extra_orfs
        if annotator is not None:
            effect_kwargs["annotator"] = annotator
        effects = variant.effects(**effect_kwargs)
    n_total_effects = len(effects)
    logger.debug("Predicted total %d effects for variant %s", n_total_effects, variant)

    # effects filtered by allowed transcripts
    effects_filtered_by_transcript = []

    for effect in effects:
        transcript = getattr(effect, 'transcript', None)
        transcript_is_coding = (
            transcript is not None and
            transcript.is_protein_coding and
            transcript.complete)
        if only_coding_transcripts and not transcript_is_coding:
            continue
        if transcript_id_whitelist is not None:
            if transcript is None:
                continue
            if transcript.id not in transcript_id_whitelist:
                logger.debug(
                    "Skipping transcript %s for variant %s because it's not in whitelist",
                    transcript.name,
                    variant)
                continue
        effects_filtered_by_transcript.append(effect)

    effects = effects.clone_with_new_elements(effects_filtered_by_transcript)
    logger.debug(
        "Keeping %d/%d effects which have associated coding transcripts for %s: %s",
        len(effects),
        n_total_effects,
        variant,
        effects)

    if only_coding_effects:
        effects = effects.clone_with_new_elements([
            e for e in effects if effect_in_coding_sequence(e)
        ])
        logger.debug(
            "Keeping %d/%d effects in coding sequence for %s: %s",
            len(effects),
            n_total_effects,
            variant,
            effects)

    if require_mutant_protein_sequence:
        effects_with_mut_sequence = [
            effect
            for effect in effects
            if has_mutant_protein_sequence(effect)
        ]
        logger.debug(
            "Keeping %d effects with predictable AA sequences for %s: %s",
            len(effects_with_mut_sequence),
            variant,
            effects_with_mut_sequence)
        effects = effects.clone_with_new_elements(effects_with_mut_sequence)
    return effects


def top_varcode_effect(
        variant,
        transcript_id_whitelist=None,
        germline=None,
        *,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        precomputed_effects=None):
    """
    Find the best predicted effect for the given variant. If we have a
    transcript whitelist (based on filtering bulk expression) then use
    it to eliminate some of the effect predictions. When ``germline``
    (a ``varcode.GermlineContext``) is supplied, predicted outcomes include
    cis/trans patient germline hypotheses.
    Returns subclass of varcode.MutationEffect
    """
    effects = predicted_effects_for_variant(
        variant,
        transcript_id_whitelist=transcript_id_whitelist,
        germline=germline,
        extra_orfs=extra_orfs,
        annotator=annotator,
        raise_on_error=raise_on_error,
        precomputed_effects=precomputed_effects)
    if len(effects) == 0 and transcript_id_whitelist is not None:
        # if everything got filtered due to the transcript whitelist,
        # we still need to return some kind of "top" effect so look
        # at those which got filtered out by expression
        effects = predicted_effects_for_variant(
            variant,
            transcript_id_whitelist=None,
            germline=germline,
            extra_orfs=extra_orfs,
            annotator=annotator,
            raise_on_error=raise_on_error,
            precomputed_effects=precomputed_effects)
    if len(effects) == 0:
        raise ValueError(
            "Could not determine top effect prediction for %s" % variant)
    return effects.top_priority_effect()


def reference_coding_transcripts_for_variant(
        variant,
        transcript_id_whitelist=None,
        *,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        precomputed_effects=None):
    """
    For a given variant, find all the transcripts which overlap the
    variant and for which it can affect the coding sequence, including
    unresolved splice outcomes and synonymous changes.

    Parameters
    ----------
    variant : varcode.Variant

    transcript_id_whitelist : set or None

    raise_on_error : bool or None, optional
        Varcode error handling policy forwarded to
        :func:`predicted_effects_for_variant`.

    precomputed_effects : varcode.EffectCollection or None, optional
        Optional pre-selection ``EffectCollection`` reused without recomputing.
    """
    predicted_effects = predicted_effects_for_variant(
        variant=variant,
        transcript_id_whitelist=transcript_id_whitelist,
        only_coding_transcripts=True,
        only_coding_effects=True,
        require_mutant_protein_sequence=False,
        raise_on_error=raise_on_error,
        precomputed_effects=precomputed_effects)
    return [
        effect.transcript
        for effect in predicted_effects
        if getattr(effect.transcript, "orf_id", None) is None
    ]


def _filter_effects_by_transcript_whitelist(effects, transcript_id_whitelist):
    if transcript_id_whitelist is None:
        return effects
    filtered = [
        effect
        for effect in effects
        if getattr(effect, "transcript", None) is not None
        and effect.transcript.id in transcript_id_whitelist
    ]
    return effects.clone_with_new_elements(filtered) if filtered else effects


def _select_top_effect_for_variant(variant, effects, transcript_id_whitelist=None):
    selected = effects.effects_for_variant(variant)
    if not selected:
        return None
    collection = _filter_effects_by_transcript_whitelist(
        selected,
        transcript_id_whitelist,
    )
    return collection.top_priority_effect()


def _top_phased_effect_for_variant(variant, effects, transcript_id_whitelist=None):
    """Select the top effect for ``variant`` after collapsing cis haplotypes.

    Delegates cis-haplotype deduplication to Varcode's
    :meth:`EffectCollection.collapse_cis_haplotypes` (idempotent, keyed per
    ``(transcript_id, orf_id)``, and fail-closed on ``Failure`` / ``Unresolved``
    joint haplotypes rather than falling back to single-variant ghosts).
    """
    collapsed = effects.collapse_cis_haplotypes()
    return _select_top_effect_for_variant(
        variant,
        collapsed,
        transcript_id_whitelist=transcript_id_whitelist,
    )


def _connected_phased_clusters(results):
    """Partition eligible results into cis-phased somatic clusters and germline-phased singletons."""
    # Identify variants with any somatic/germline phasing evidence BEFORE reading
    # ``predicted_effect`` so deferred zero-alt-read results are never materialized.
    candidate_variants = set()
    somatic_partners_by_variant = {}
    germline_flagged = set()
    for r in results:
        partners = (
            set(getattr(r, "phased_variants_in_supporting_reads", ()))
            | set(r.co_somatic_variants_in_top_protein_sequence)
        )
        partners.discard(r.variant)
        if partners:
            somatic_partners_by_variant[r.variant] = partners
            candidate_variants.add(r.variant)
            candidate_variants.update(partners)
        if (
            bool(getattr(r, "germline_read_evidence", None))
            or bool(r.germline_variants_in_top_protein_sequence)
        ):
            germline_flagged.add(r.variant)
            candidate_variants.add(r.variant)

    if not candidate_variants:
        return [], []

    eligible = {
        r.variant: r
        for r in results
        if r.variant in candidate_variants
        and r.predicted_effect is not None
        and getattr(r.predicted_effect, "transcript", None) is not None
    }
    adjacency = {variant: set() for variant in eligible}
    for variant in eligible:
        for partner in somatic_partners_by_variant.get(variant, ()):
            if partner in eligible and partner != variant:
                adjacency[variant].add(partner)
                adjacency[partner].add(variant)

    visited = set()
    somatic_clusters = []
    in_somatic_cluster = set()
    for result in results:
        variant = result.variant
        if variant not in eligible or variant in visited or not adjacency[variant]:
            continue
        component = []
        stack = [variant]
        visited.add(variant)
        while stack:
            current = stack.pop()
            component.append(current)
            for neighbor in adjacency[current]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    stack.append(neighbor)
        somatic_clusters.append(component)
        in_somatic_cluster.update(component)

    germline_singletons = [
        result.variant
        for result in results
        if result.variant in eligible
        and result.variant not in in_somatic_cluster
        and result.variant in germline_flagged
    ]
    return somatic_clusters, germline_singletons


def refine_predicted_effects_with_phasing(
        results,
        transcript_id_whitelist=None,
        germline=None,
        *,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR):
    """Re-evaluate ``predicted_effect`` for phased somatic clusters and germline-phased loci.

    Uses Varcode's ``MolecularPhaseResolver(IsovarReadPhasing(results))`` so:

    * Cis co-somatic clusters (same-codon MNVs, multi-codon haplotypes, and
      frameshift-rescuing indel pairs) receive their joint haplotype effect.
    * Germline-phased loci resolve cis/trans ambiguity against RNA read phase.
    * Variants with no phasing evidence are returned unchanged.

    Returns
    -------
    dict[varcode.Variant, varcode.MutationEffect]
        Mapping from each refined variant to its updated top predicted effect.
    """
    somatic_clusters, germline_singletons = _connected_phased_clusters(results)
    if not somatic_clusters and (germline is None or not germline_singletons):
        return {}

    resolver = MolecularPhaseResolver(IsovarReadPhasing(results))
    by_variant = {r.variant: r for r in results}
    refined = {}
    shared_kwargs = {}
    if extra_orfs is not None:
        shared_kwargs["extra_orfs"] = extra_orfs
    if annotator is not None:
        shared_kwargs["annotator"] = annotator

    for cluster in somatic_clusters:
        # Preserve input ordering within each cluster for deterministic ranking.
        ordered = [r.variant for r in results if r.variant in set(cluster)]
        use_filter = (
            transcript_id_whitelist is not None
            and any(
                getattr(by_variant[v].predicted_effect, "transcript", None) is not None
                and by_variant[v].predicted_effect.transcript.id in transcript_id_whitelist
                for v in ordered
            )
        )
        transcript_filter = (
            (lambda t, wl=transcript_id_whitelist: t.id in wl)
            if use_filter
            else None
        )
        effects = VariantCollection(ordered).effects(
            raise_on_error=raise_on_error,
            phase_resolver=resolver,
            germline=germline,
            transcript_filter=transcript_filter,
            collapse_cis=True,
            **shared_kwargs,
        )
        for variant in ordered:
            top = _select_top_effect_for_variant(
                variant,
                effects,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            if top is not None:
                refined[variant] = top

    if germline is not None:
        for variant in germline_singletons:
            predicted_effect = by_variant[variant].predicted_effect
            reference_transcript = getattr(predicted_effect, "reference_transcript", None)
            if reference_transcript is not None and extra_orfs is None and annotator is None:
                refine_fn = getattr(predicted_effect, "refine", None)
                if callable(refine_fn):
                    refined[variant] = refine_fn(
                        phase_resolver=resolver,
                        germline=germline,
                    )
                else:
                    refined[variant] = variant.effect_on_transcript(
                        reference_transcript,
                        phase_resolver=resolver,
                        germline=germline,
                    )
            else:
                use_filter = (
                    transcript_id_whitelist is not None
                    and getattr(predicted_effect, "transcript", None) is not None
                    and predicted_effect.transcript.id in transcript_id_whitelist
                )
                transcript_filter = (
                    (lambda t, wl=transcript_id_whitelist: t.id in wl)
                    if use_filter
                    else None
                )
                effects = VariantCollection([variant]).effects(
                    raise_on_error=raise_on_error,
                    phase_resolver=resolver,
                    germline=germline,
                    transcript_filter=transcript_filter,
                    collapse_cis=True,
                    **shared_kwargs,
                )
                top = _select_top_effect_for_variant(
                    variant,
                    effects,
                    transcript_id_whitelist=transcript_id_whitelist,
                )
                if top is not None:
                    refined[variant] = top
    return refined
