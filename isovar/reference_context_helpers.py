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

"""Construct and deduplicate ReferenceContext objects for coding transcripts overlapping a variant."""

from collections import defaultdict

from varcode import DEFAULT_RAISE_ON_ERROR
from varcode.circular_origin import transcript_locus_sort_key

from .default_parameters import REFERENCE_CONTEXT_SIZE

from .effect_prediction import reference_coding_transcripts_for_variant
from .reference_context import ReferenceContext
from .reference_coding_sequence_key import ReferenceCodingSequenceKey
from .variant_helpers import require_literal_variant


def reference_contexts_and_exclusions_for_variant(
        variant,
        context_size=REFERENCE_CONTEXT_SIZE,
        transcript_id_whitelist=None,
        *,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        precomputed_effects=None,
        coding_transcript_ids=None):
    """Build ReferenceContext objects and structured per-transcript exclusions.

    Parameters
    ----------
    variant : varcode.Variant
        Literal somatic or germline variant.
    context_size : int, optional
        Maximum nucleotides to include before and after the variant locus.
    transcript_id_whitelist : set, optional
        If provided, restrict evaluation to transcripts with these IDs.
    annotator : str or varcode.EffectAnnotator or None, optional
        Optional Varcode annotator override forwarded to
        :func:`reference_coding_transcripts_for_variant`.
    raise_on_error : bool or None, optional
        Varcode error handling policy forwarded to
        :func:`reference_coding_transcripts_for_variant`.
    precomputed_effects : varcode.EffectCollection or None, optional
        Optional pre-selection ``EffectCollection`` reused without recomputing.
    coding_transcript_ids : iterable of str or None, optional
        Pre-resolved coding transcript IDs to load directly from
        ``variant.genome`` without recomputing Varcode effects (used by
        parallel workers to honor custom ``dna_annotation`` / ``annotator``).

    Returns
    -------
    tuple of (list[ReferenceContext], list[ExcludedReferenceContext])
        Sorted coding reference contexts and structured diagnostics explaining
        every overlapping coding transcript that did not yield a context (such
        as ``spans_splice_junction``, ``reference_sequence_mismatch``, or
        ``no_exonic_reference_bases``).
    """
    require_literal_variant(variant)
    if coding_transcript_ids is not None:
        overlapping_transcripts = [
            variant.genome.transcript_by_id(transcript_id)
            for transcript_id in coding_transcript_ids
            if transcript_id_whitelist is None or transcript_id in transcript_id_whitelist
        ]
    else:
        overlapping_transcripts = reference_coding_transcripts_for_variant(
            variant=variant,
            transcript_id_whitelist=transcript_id_whitelist,
            annotator=annotator,
            raise_on_error=raise_on_error,
            precomputed_effects=precomputed_effects)

    sequence_groups = defaultdict(list)
    exclusions = []

    for transcript in overlapping_transcripts:
        key, exclusion = ReferenceCodingSequenceKey.from_variant_and_transcript_with_reason(
            variant=variant,
            transcript=transcript,
            context_size=context_size)
        if key is not None:
            sequence_groups[key].append(transcript)
        elif exclusion is not None:
            exclusions.append(exclusion)

    reference_contexts = [
        ReferenceContext.from_reference_coding_sequence_key(
            key,
            variant,
            sorted(
                matching_transcripts,
                key=lambda t: (transcript_locus_sort_key(t), getattr(t, "name", "") or ""),
            ),
        )
        for (key, matching_transcripts) in sequence_groups.items()
    ]
    reference_contexts.sort(
        key=ReferenceContext.sort_key_decreasing_max_length_transcript_cds)
    return reference_contexts, exclusions


def reference_contexts_for_variant(
        variant,
        context_size=REFERENCE_CONTEXT_SIZE,
        transcript_id_whitelist=None,
        *,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
        precomputed_effects=None,
        coding_transcript_ids=None):
    """
    variant : varcode.Variant

    context_size : int
        Max of nucleotides to include to the left and right of the variant
        in the context sequence.

    transcript_id_whitelist : set, optional
        If given, then only consider transcripts whose IDs are in this set.

    annotator : str or varcode.EffectAnnotator or None, optional
        Optional Varcode annotator override.

    raise_on_error : bool or None, optional
        Varcode error handling policy.

    precomputed_effects : varcode.EffectCollection or None, optional
        Optional pre-selection ``EffectCollection`` reused without recomputing.

    coding_transcript_ids : iterable of str or None, optional
        Pre-resolved coding transcript IDs to load directly without recomputing
        Varcode effects.

    Returns list of ReferenceContext objects, sorted by maximum length of
    coding sequence of any supporting transcripts.
    """
    reference_contexts, _ = reference_contexts_and_exclusions_for_variant(
        variant=variant,
        context_size=context_size,
        transcript_id_whitelist=transcript_id_whitelist,
        annotator=annotator,
        raise_on_error=raise_on_error,
        precomputed_effects=precomputed_effects,
        coding_transcript_ids=coding_transcript_ids)
    return reference_contexts


def reference_contexts_generator(
        variants,
        context_size=REFERENCE_CONTEXT_SIZE,
        transcript_id_whitelist=None):
    """
    Extract a set of reference contexts for each variant in the collection.

    Parameters
    ----------
    variants : varcode.VariantCollection

    context_size : int
        Max of nucleotides to include to the left and right of the variant
        in the context sequence.

    transcript_id_whitelist : set, optional
        If given, then only consider transcripts whose IDs are in this set.

    Generate a series of (Variant, [ReferenceContext]) pairs, where the
    to list of ReferenceContext objects for each variant is sorted by
    max coding sequence length of any transcript.
    """
    for variant in variants:
        reference_contexts = reference_contexts_for_variant(
            variant=variant,
            context_size=context_size,
            transcript_id_whitelist=transcript_id_whitelist)
        yield variant, reference_contexts
