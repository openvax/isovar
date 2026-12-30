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

"""Match assembled variant cDNA sequences against reference transcript reading frames."""

from .logging import get_logger
from .variant_helpers import base0_interval_for_variant
from .variant_orf import VariantORF

logger = get_logger(__name__)


def exon_5p_distance_for_context(reference_context):
    """Return distance (nt) from the variant to its enclosing exon's 5' boundary.

    Returns ``None`` if no annotated transcript exon encloses the variant or
    if transcript exon metadata is unavailable.
    """
    cached = getattr(reference_context, "_exon_5p_dist_cache", None)
    if isinstance(cached, tuple):
        return cached[0]
    transcripts = getattr(reference_context, "transcripts", None)
    variant = getattr(reference_context, "variant", None)
    dist_result = None
    if transcripts and variant is not None:
        try:
            g_start, g_end = base0_interval_for_variant(variant)
        except Exception:
            g_start = g_end = None
        if g_start is not None and g_end is not None:
            reverse = reference_context.strand == "-"
            distances = []
            for transcript in transcripts:
                exon_intervals = getattr(transcript, "exon_intervals", None)
                if not exon_intervals:
                    continue
                for start_1, end_1 in exon_intervals:
                    ex_start = start_1 - 1
                    ex_end = end_1
                    if ex_start <= g_start and g_end <= ex_end:
                        dist = (ex_end - g_end) if reverse else (g_start - ex_start)
                        if dist >= 0:
                            distances.append(dist)
                        break
            if distances:
                dist_result = min(distances)
    try:
        reference_context._exon_5p_dist_cache = (dist_result,)
    except AttributeError:
        pass
    return dist_result


def match_variant_sequence_to_reference_context(
        variant_sequence,
        reference_context,
        min_transcript_prefix_length,
        max_transcript_mismatches,
        count_mismatches_after_variant=False,
        max_trimming_attempts=2):
    """
    Iteratively trim low-coverage subsequences of a variant sequence
    until it either matches the given reference context or there
    are too few nucleotides left in the variant sequence.

    Parameters
    ----------
    variant_sequence : VariantSequence
        Assembled sequence from RNA reads, will need to be to be reverse
        complemented if matching against a reference transcript on the
        negative strand.

    reference_context : ReferenceContext
        Sequence of reference transcript before the variant and associated
        metadata.

    min_transcript_prefix_length : int
        Minimum shared prefix length after RNA and reference context are
        normalized to the same length in transcript orientation.

    max_transcript_mismatches : int
        Maximum number of nucleotide differences between reference transcript
        sequence and the variant sequence.

    count_mismatches_after_variant : bool
        Set to true if the number of mismatches after the variant locus should
        count toward the total max_transcript_mismatches, which by default
        only counts mismatches before the variant locus.

    max_trimming_attempts : int
        How many times do we try trimming the VariantSequence to higher
        levels of coverage before giving up?

    Returns VariantORF or None
    """
    exon_5p_dist = exon_5p_distance_for_context(reference_context)
    min_combined_anchor = max(2 * min_transcript_prefix_length, 20)

    # if we can't get the variant sequence to match this reference
    # context then keep trimming it by coverage until either
    for i in range(max_trimming_attempts + 1):
        # check the reverse-complemented prefix if the reference context is
        # on the negative strand since variant sequence is aligned to
        # genomic DNA (positive strand)
        if reference_context.strand == "-":
            variant_prefix_length = len(variant_sequence.suffix)
            variant_suffix_length = len(variant_sequence.prefix)
        else:
            variant_prefix_length = len(variant_sequence.prefix)
            variant_suffix_length = len(variant_sequence.suffix)
        # VariantORF trims both prefixes to their common length. Checking only
        # the RNA length would let short reference contexts bypass the minimum.
        shared_prefix_length = min(
            variant_prefix_length,
            len(reference_context.sequence_before_variant_locus))
        shared_suffix_length = min(
            variant_suffix_length,
            len(reference_context.sequence_after_variant_locus))
        exon_boundary_anchored = False
        if shared_prefix_length < min_transcript_prefix_length:
            # When the variant lies within < min_transcript_prefix_length nt of
            # an annotated exon 5' splice acceptor, unspliced reads terminate at
            # the exon edge with shared_prefix_length == exon_5p_dist. Allow
            # frame anchoring if at least 1 exact 5' exon base reaches the
            # boundary and combined 5'+3' reference context is strong (#823).
            if (exon_5p_dist is not None
                    and 0 < exon_5p_dist < min_transcript_prefix_length
                    and shared_prefix_length >= exon_5p_dist
                    and shared_prefix_length + shared_suffix_length >= min_combined_anchor):
                exon_boundary_anchored = True
            else:
                logger.debug(
                    "Shared RNA/reference prefix length %d shorter than min allowed %d (iter=%d)",
                    shared_prefix_length,
                    min_transcript_prefix_length,
                    i + 1)
                return None

        variant_orf = \
            VariantORF.from_variant_sequence_and_reference_context(
                variant_sequence=variant_sequence,
                reference_context=reference_context)

        if variant_orf is None:
            return None

        actual_shared_prefix = min(
            variant_orf.variant_cdna_interval_start,
            len(variant_orf.reference_cdna_sequence_before_variant))
        if actual_shared_prefix < min_transcript_prefix_length:
            actual_shared_suffix = min(
                len(variant_orf.cdna_sequence) - variant_orf.variant_cdna_interval_end,
                len(variant_orf.reference_cdna_sequence_after_variant))
            if not (
                exon_boundary_anchored
                and exon_5p_dist is not None
                and actual_shared_prefix >= exon_5p_dist
                and actual_shared_prefix + actual_shared_suffix >= min_combined_anchor
                and variant_orf.num_mismatches_before_variant == 0
                and variant_orf.num_mismatches_after_variant <= max_transcript_mismatches
            ):
                return None

        n_mismatch_before_variant = (
            variant_orf.num_mismatches_before_variant)
        n_mismatch_after_variant = (
            variant_orf.num_mismatches_after_variant)

        logger.debug(
            "Iter #%d/%d: %s (len=%d)",
            i + 1,
            max_trimming_attempts + 1,
            variant_orf,
            len(variant_orf.cdna_sequence))

        total_mismatches = n_mismatch_before_variant
        if count_mismatches_after_variant:
            total_mismatches += n_mismatch_after_variant
        if total_mismatches <= max_transcript_mismatches:
            # if we got a variant sequence + reading frame with sufficiently
            # few mismatches then call it a day
            return variant_orf

        logger.info(
            ("Too many mismatches (%d) between variant sequence %s and "
             "reference context %s (attempt=%d/%d)"),
            n_mismatch_before_variant,
            variant_sequence,
            reference_context,
            i + 1,
            max_trimming_attempts + 1)
        # if portions of the sequence are supported by only 1 read
        # then try trimming to 2 to see if the better supported
        # subsequence can be better matched against the reference
        current_min_coverage = variant_sequence.min_coverage()
        logger.info(
            "Trimming to subsequence covered by at least %d reads",
            current_min_coverage + 1)
        variant_sequence = variant_sequence.trim_by_coverage(
            current_min_coverage + 1)
    return None
