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

from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from typing import Any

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
    # Predict once without whitelist and filter in memory so intergenic or
    # non-whitelisted variants do not run Varcode twice (#1062).
    all_effects = predicted_effects_for_variant(
        variant,
        transcript_id_whitelist=None,
        germline=germline,
        extra_orfs=extra_orfs,
        annotator=annotator,
        raise_on_error=raise_on_error,
        precomputed_effects=precomputed_effects)
    effects = _filter_effects_by_transcript_whitelist(
        all_effects,
        transcript_id_whitelist,
    )
    if len(effects) == 0:
        raise ValueError(
            "Could not determine top effect prediction for %s" % variant)
    return effects.top_priority_effect()


def reference_coding_transcripts_for_variant(
        variant,
        transcript_id_whitelist=None,
        *,
        annotator=None,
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

    annotator : str or varcode.EffectAnnotator or None, optional
        Optional Varcode annotator override forwarded to
        :func:`predicted_effects_for_variant`.

    raise_on_error : bool or None, optional
        Varcode error handling policy forwarded to
        :func:`predicted_effects_for_variant`.

    precomputed_effects : varcode.EffectCollection or None, optional
        Optional pre-selection ``EffectCollection`` reused without recomputing.
    """
    if transcript_id_whitelist is not None and not transcript_id_whitelist:
        return []
    predicted_effects = predicted_effects_for_variant(
        variant=variant,
        transcript_id_whitelist=transcript_id_whitelist,
        only_coding_transcripts=True,
        only_coding_effects=True,
        require_mutant_protein_sequence=False,
        annotator=annotator,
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


def has_literal_refinement_edit(result) -> bool:
    """Return True when ``result`` carries a literal edit eligible for Varcode haplotype refinement."""
    if not getattr(result.variant, "is_structural", False):
        return True
    sv_res = getattr(result, "sv_rna_result", None)
    return isinstance(sv_res, Mapping) and sv_res.get("resolution_mode") == "literal_alt_assembly"


def _connected_phased_clusters(results):
    """Partition eligible results into cis-phased somatic clusters and germline-phased singletons."""
    # Identify variants with any somatic/germline phasing evidence BEFORE reading
    # ``predicted_effect`` so deferred zero-alt-read results are never materialized.
    candidate_variants = set()
    somatic_partners_by_variant = {}
    germline_flagged = set()
    for r in results:
        if not has_literal_refinement_edit(r):
            continue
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
        and has_literal_refinement_edit(r)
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


@dataclass(frozen=True, slots=True)
class PhasingTaskResult:
    """Minimal picklable slice of an ``IsovarResult`` for worker phasing refinement (#1023)."""

    variant: Any
    predicted_effect: Any
    alt_reads: tuple[Any, ...]
    ref_reads: tuple[Any, ...]
    other_reads: tuple[Any, ...]
    num_alt_fragments: int
    phased_variants_in_supporting_reads: frozenset[Any]
    germline_read_evidence: Mapping[Any, Any]
    germline_variants_in_top_protein_sequence: frozenset[Any]
    phasing_settings: Mapping[str, Any] | None

    @classmethod
    def from_result(cls, result) -> "PhasingTaskResult":
        return cls(
            variant=result.variant,
            predicted_effect=result.predicted_effect,
            alt_reads=tuple(getattr(result, "alt_reads", ()) or ()),
            ref_reads=tuple(getattr(result, "ref_reads", ()) or ()),
            other_reads=tuple(getattr(result, "other_reads", ()) or ()),
            num_alt_fragments=int(getattr(result, "num_alt_fragments", 0)),
            phased_variants_in_supporting_reads=frozenset(
                getattr(result, "phased_variants_in_supporting_reads", ()) or ()
            ),
            germline_read_evidence=dict(getattr(result, "germline_read_evidence", None) or {}),
            germline_variants_in_top_protein_sequence=frozenset(
                getattr(result, "germline_variants_in_top_protein_sequence", ()) or ()
            ),
            phasing_settings=getattr(result, "phasing_settings", None),
        )


def _variant_in_germline(variant, germline, germline_set=None) -> bool:
    """Check exact membership of ``variant`` in ``germline`` without full-set materialization."""
    if germline_set is not None:
        return variant in germline_set
    return variant in germline.variants_in_window(variant.contig, variant.start, variant.start)


def plan_phasing_refinement_tasks(results, *, germline=None, read_phasing=None):
    """Partition phasing refinement into independent somatic-cluster and germline-singleton tasks.

    Undecided germline singletons where ``IsovarReadPhasing.in_cis`` returns
    ``None`` for every covered/overlapping germline variant are omitted so
    multi-transcript Varcode re-annotation is never wasted on no-op loci (#1023).

    Returns
    -------
    tuple[list[tuple[list[IsovarResult], tuple[IsovarResult, ...]]], list[tuple[IsovarResult, tuple[IsovarResult, ...]]]]
        ``(somatic_cluster_tasks, germline_singleton_tasks)``, where each task
        carries its target result(s) plus any extra same-contig somatic results
        that also appear in ``germline`` (for ``germline_overlap="keep"``
        parity with a full-cohort ``IsovarReadPhasing`` resolver).
    """
    somatic_clusters, germline_singletons = _connected_phased_clusters(results)
    if not somatic_clusters and germline is None:
        return [], []
    by_variant = {r.variant: r for r in results}
    order_index = {r.variant: idx for idx, r in enumerate(results)}
    overlapping_by_contig: dict = {}
    if germline is not None:
        germline_set = (
            None
            if hasattr(germline, "variants_in_window")
            else (germline if isinstance(germline, (set, frozenset)) else set(germline))
        )
        for r in results:
            if has_literal_refinement_edit(r) and _variant_in_germline(
                r.variant, germline, germline_set
            ):
                overlapping_by_contig.setdefault(r.variant.contig, []).append(r)

    if not somatic_clusters and not germline_singletons and not overlapping_by_contig:
        return [], []

    cluster_tasks = []
    in_somatic_cluster = set()
    for cluster in somatic_clusters:
        cluster_set = set(cluster)
        in_somatic_cluster.update(cluster_set)
        cluster_results = [
            by_variant[v] for v in sorted(cluster, key=order_index.__getitem__)
        ]
        contigs = {r.variant.contig for r in cluster_results}
        context = tuple(
            r
            for contig in contigs
            for r in overlapping_by_contig.get(contig, ())
            if r.variant not in cluster_set
        )
        cluster_tasks.append((cluster_results, context))

    singleton_candidates = list(germline_singletons)
    if germline is not None and overlapping_by_contig:
        seen_singletons = set(singleton_candidates)
        # Under germline_overlap="keep", overlapping somatic/germline variants
        # are excluded from germline_read_evidence; check non-clustered alt-read
        # variants on those contigs for trans-phasing against them (#1062).
        for r in results:
            if (
                has_literal_refinement_edit(r)
                and r.variant not in in_somatic_cluster
                and r.variant not in seen_singletons
                and r.variant.contig in overlapping_by_contig
                and getattr(r, "alt_reads", None)
                and any(ctx.variant != r.variant for ctx in overlapping_by_contig[r.variant.contig])
                and r.predicted_effect is not None
                and getattr(r.predicted_effect, "transcript", None) is not None
            ):
                singleton_candidates.append(r.variant)
                seen_singletons.add(r.variant)

    singleton_tasks = []
    if germline is not None and singleton_candidates:
        phasing = read_phasing if read_phasing is not None else IsovarReadPhasing(results)
        for v in singleton_candidates:
            res = by_variant[v]
            context = tuple(
                r
                for r in overlapping_by_contig.get(v.contig, ())
                if r.variant != v
            )
            candidate_germlines = set(getattr(res, "germline_read_evidence", None) or ())
            candidate_germlines.update(
                getattr(res, "germline_variants_in_top_protein_sequence", ()) or ()
            )
            candidate_germlines.update(r.variant for r in context)
            if any(phasing.in_cis(v, g) is not None for g in candidate_germlines):
                singleton_tasks.append((res, context))
    return cluster_tasks, singleton_tasks


def _can_refine_single_transcript(
    variant,
    predicted_effect,
    *,
    transcript_id_whitelist=None,
    extra_orfs=None,
    annotator=None,
) -> bool:
    """Return True when only ``predicted_effect.reference_transcript`` can be top-ranked."""
    reference_transcript = getattr(predicted_effect, "reference_transcript", None)
    if reference_transcript is None or extra_orfs is not None or annotator is not None:
        return False
    ref_tid = getattr(reference_transcript, "id", None)
    if ref_tid is None:
        return False
    if transcript_id_whitelist is not None:
        return len(transcript_id_whitelist) == 1 and ref_tid in transcript_id_whitelist
    try:
        overlapping = getattr(variant, "transcripts", None)
    except Exception:
        return False
    return (
        overlapping is not None
        and len(overlapping) == 1
        and getattr(overlapping[0], "id", None) == ref_tid
    )


def _refine_single_transcript_effect(variant, predicted_effect, *, phase_resolver, germline):
    """Fast-path germline refinement on one unambiguously scoped transcript."""
    refine_fn = getattr(predicted_effect, "refine", None)
    if callable(refine_fn):
        return refine_fn(
            phase_resolver=phase_resolver,
            germline=germline,
        )
    return variant.effect_on_transcript(
        predicted_effect.reference_transcript,
        phase_resolver=phase_resolver,
        germline=germline,
    )


def refine_somatic_cluster_effects(
        cluster_results,
        *,
        transcript_id_whitelist=None,
        germline=None,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        resolver=None,
        context_results=()):
    """Re-evaluate predicted effects for one connected cis-phased somatic cluster."""
    ordered = [r.variant for r in cluster_results]
    by_variant = {r.variant: r for r in cluster_results}
    phase_resolver = (
        resolver
        if resolver is not None
        else MolecularPhaseResolver(IsovarReadPhasing((*cluster_results, *context_results)))
    )
    shared_kwargs = {}
    if extra_orfs is not None:
        shared_kwargs["extra_orfs"] = extra_orfs
    if annotator is not None:
        shared_kwargs["annotator"] = annotator

    # Only restrict Varcode evaluation via transcript_filter when every variant
    # in the cluster is covered by the whitelist; in mixed clusters, omitting
    # transcript_filter preserves non-whitelisted fallback transcripts needed by
    # cis-phased partners while _select_top_effect_for_variant still prefers the
    # whitelist per variant (#1021).
    use_filter = (
        transcript_id_whitelist is not None
        and all(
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
        phase_resolver=phase_resolver,
        germline=germline,
        transcript_filter=transcript_filter,
        collapse_cis=True,
        **shared_kwargs,
    )
    refined = {}
    for variant in ordered:
        top = _select_top_effect_for_variant(
            variant,
            effects,
            transcript_id_whitelist=transcript_id_whitelist,
        )
        if top is not None:
            refined[variant] = top
    return refined


def refine_germline_singleton_effect(
        result,
        *,
        transcript_id_whitelist=None,
        germline=None,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        resolver=None,
        context_results=()):
    """Re-evaluate predicted effect for one somatic variant with germline phasing evidence."""
    variant = result.variant
    predicted_effect = result.predicted_effect
    phase_resolver = (
        resolver
        if resolver is not None
        else MolecularPhaseResolver(IsovarReadPhasing((result, *context_results)))
    )
    if _can_refine_single_transcript(
        variant,
        predicted_effect,
        transcript_id_whitelist=transcript_id_whitelist,
        extra_orfs=extra_orfs,
        annotator=annotator,
    ):
        return _refine_single_transcript_effect(
            variant,
            predicted_effect,
            phase_resolver=phase_resolver,
            germline=germline,
        )

    shared_kwargs = {}
    if extra_orfs is not None:
        shared_kwargs["extra_orfs"] = extra_orfs
    if annotator is not None:
        shared_kwargs["annotator"] = annotator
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
        phase_resolver=phase_resolver,
        germline=germline,
        transcript_filter=transcript_filter,
        collapse_cis=True,
        **shared_kwargs,
    )
    return _select_top_effect_for_variant(
        variant,
        effects,
        transcript_id_whitelist=transcript_id_whitelist,
    )


def refine_germline_singleton_batch(
        singleton_results,
        *,
        transcript_id_whitelist=None,
        germline=None,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        resolver=None,
        context_results=()):
    """Re-evaluate a batch of germline-phased singletons, grouping multi-transcript calls (#1023)."""
    if not singleton_results:
        return {}
    phase_resolver = (
        resolver
        if resolver is not None
        else MolecularPhaseResolver(IsovarReadPhasing((*singleton_results, *context_results)))
    )
    refined = {}
    filtered_batch = []
    unfiltered_batch = []

    for result in singleton_results:
        variant = result.variant
        predicted_effect = result.predicted_effect
        if _can_refine_single_transcript(
            variant,
            predicted_effect,
            transcript_id_whitelist=transcript_id_whitelist,
            extra_orfs=extra_orfs,
            annotator=annotator,
        ):
            top = _refine_single_transcript_effect(
                variant,
                predicted_effect,
                phase_resolver=phase_resolver,
                germline=germline,
            )
            if top is not None:
                refined[variant] = top
            continue
        use_filter = (
            transcript_id_whitelist is not None
            and getattr(predicted_effect, "transcript", None) is not None
            and predicted_effect.transcript.id in transcript_id_whitelist
        )
        if use_filter:
            filtered_batch.append(variant)
        else:
            unfiltered_batch.append(variant)

    shared_kwargs = {}
    if extra_orfs is not None:
        shared_kwargs["extra_orfs"] = extra_orfs
    if annotator is not None:
        shared_kwargs["annotator"] = annotator

    for variants_batch, apply_filter in (
        (filtered_batch, True),
        (unfiltered_batch, False),
    ):
        if not variants_batch:
            continue
        transcript_filter = (
            (lambda t, wl=transcript_id_whitelist: t.id in wl)
            if apply_filter and transcript_id_whitelist is not None
            else None
        )
        effects = VariantCollection(variants_batch).effects(
            raise_on_error=raise_on_error,
            phase_resolver=phase_resolver,
            germline=germline,
            transcript_filter=transcript_filter,
            collapse_cis=True,
            **shared_kwargs,
        )
        for variant in variants_batch:
            top = _select_top_effect_for_variant(
                variant,
                effects,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            if top is not None:
                refined[variant] = top
    return refined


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
    read_phasing = IsovarReadPhasing(results) if results else None
    cluster_tasks, singleton_tasks = plan_phasing_refinement_tasks(
        results,
        germline=germline,
        read_phasing=read_phasing,
    )
    if not cluster_tasks and not singleton_tasks:
        return {}

    assert read_phasing is not None
    resolver = MolecularPhaseResolver(read_phasing)
    refined = {}
    for cluster_results, _context in cluster_tasks:
        refined.update(
            refine_somatic_cluster_effects(
                cluster_results,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline,
                extra_orfs=extra_orfs,
                annotator=annotator,
                raise_on_error=raise_on_error,
                resolver=resolver,
            )
        )

    if singleton_tasks:
        refined.update(
            refine_germline_singleton_batch(
                [result for result, _context in singleton_tasks],
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline,
                extra_orfs=extra_orfs,
                annotator=annotator,
                raise_on_error=raise_on_error,
                resolver=resolver,
            )
        )
    return refined
