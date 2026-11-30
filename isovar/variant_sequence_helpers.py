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

"""
Helper functions for constructing and filtering VariantSequence objects
from reads overlapping a variant locus.
"""

from collections import defaultdict

from .allele_read_helpers import group_unique_sequences
from .assembly import merge_identical_sequences
from .logging import get_logger
from .read_identity import partition_read_alignments
from .shared_read_support import SharedReadSupportIndex
from .variant_sequence import VariantSequence

logger = get_logger(__name__)

_FlankIndex = SharedReadSupportIndex.flank_index_class


def _group_unique_sequences_and_transcript_paths(
        allele_reads,
        max_prefix_size=None,
        max_suffix_size=None):
    """Group identical cDNA observations without merging transcript paths."""
    sequence_groups = group_unique_sequences(
        allele_reads,
        max_prefix_size=max_prefix_size,
        max_suffix_size=max_suffix_size)
    groups = defaultdict(set)
    for (prefix, alt, suffix), reads in sequence_groups.items():
        for read in reads:
            groups[
                prefix,
                alt,
                suffix,
                read.compatible_transcript_ids,
            ].add(read)
    return groups


def initial_variant_sequences_from_reads(
        variant_reads,
        max_nucleotides_before_variant=None,
        max_nucleotides_after_variant=None):
    """
    Get all unique sequences from reads spanning a variant locus. This will
    include partial sequences due to reads starting in the middle of the
    sequence around a variant.

    Parameters
    ----------
    variant_reads : list of AlleleRead objects

    max_nucleotides_before_variant : int or None

    max_nucleotides_after_variant : int or None

    Returns
    -------
    list of VariantSequence
    """
    unique_sequence_groups = _group_unique_sequences_and_transcript_paths(
        variant_reads,
        max_prefix_size=max_nucleotides_before_variant,
        max_suffix_size=max_nucleotides_after_variant)

    return [
        VariantSequence(
            prefix=prefix,
            alt=alt,
            suffix=suffix,
            reads=compatible_reads)
        for ((prefix, alt, suffix, _compatible_transcript_ids), reads)
        in unique_sequence_groups.items()
        for compatible_reads in partition_read_alignments(reads)
    ]


def _variant_sequences_with_shared_read_support(variant_sequences, read_groups):
    """Assign compatible original reads to each retained candidate.

    Compatibility is checked against the reads themselves, not transitively
    through other candidates: a short core can match two conflicting longer
    branches without either branch supporting the other. Overhangs outside a
    candidate are irrelevant, and coverage still uses each read's real bounds.
    No sequence is extended or invented here. Reads may support more than one
    alternative; downstream aggregation deduplicates them by set union.
    ``read_groups`` is the canonical partition from ``group_unique_sequences``.
    """
    variant_sequences = list(variant_sequences)
    if not variant_sequences:
        return []
    max_prefix = max(len(s.prefix) for s in variant_sequences)
    max_suffix = max(len(s.suffix) for s in variant_sequences)
    extra_reads = [read for seq in variant_sequences for read in seq.reads]
    index = SharedReadSupportIndex(
        read_groups, max_prefix=max_prefix, max_suffix=max_suffix, extra_reads=extra_reads
    )
    return index.support_sequences(variant_sequences)


def trim_variant_sequences(
        variant_sequences,
        min_variant_sequence_coverage,
        *,
        support_index=None,
        preserve_candidate_transcript_ids=False):
    """
    Trim VariantSequences to desired coverage and combine exact duplicates.

    Contained but non-identical candidates remain separate because reference
    compatibility is not known at this stage. Reconcile their compatible read
    support before applying the coverage threshold, including when overlap
    assembly is disabled.

    Parameters
    ----------
    variant_sequences : list of VariantSequence

    min_variant_sequence_coverage : int

    support_index : SharedReadSupportIndex, optional
        Prebuilt read-support index covering all candidate flanks. When omitted,
        one is built from the unique reads present in ``variant_sequences`` and
        reused across both pre-trim and post-trim support passes.

    preserve_candidate_transcript_ids : bool, optional
        When True, preserve each candidate's ``compatible_transcript_ids``
        (used when multiple disjoint transcript read groups share one index
        over the original read pool).

    Returns list of VariantSequence
    """
    variant_sequences = [sequence for sequence in variant_sequences if len(sequence) > 0]
    n_total = len(variant_sequences)
    if not variant_sequences:
        logger.debug(
            "Kept 0/%d variant sequences after read coverage trimming to >=%dx",
            n_total,
            min_variant_sequence_coverage)
        return []
    if support_index is None:
        reads = {read for sequence in variant_sequences for read in sequence.reads}
        # Compare once per distinct read sequence, rather than once per fragment
        # or per appearance in the retained assembly history. Keep this original
        # pool even when some of its candidates are discarded below.
        read_groups = group_unique_sequences(reads)
        max_prefix = max(len(s.prefix) for s in variant_sequences)
        max_suffix = max(len(s.suffix) for s in variant_sequences)
        support_index = SharedReadSupportIndex(
            read_groups, max_prefix=max_prefix, max_suffix=max_suffix
        )
    if not support_index.conflicting_segments:
        trimmed_variant_sequences = support_index.trim_and_support_no_conflicts(
            variant_sequences,
            min_variant_sequence_coverage,
            preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
        )
        logger.debug(
            "Kept %d/%d variant sequences after read coverage trimming to >=%dx",
            len(trimmed_variant_sequences),
            n_total,
            min_variant_sequence_coverage)
        return trimmed_variant_sequences

    variant_sequences = merge_identical_sequences(variant_sequences)
    variant_sequences = support_index.support_sequences(
        variant_sequences,
        preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
    )
    # when no base of a sequence has sufficient coverage, trim_by_coverage
    # returns an empty sequence which still carries every one of the original
    # reads. Those sequences are useless downstream and their read counts are
    # actively misleading when comparing candidates by support, so drop them
    # here rather than relying on a later validity check to sweep them up.
    trimmed_variant_sequences = []
    untrimmed_ids = set()
    for variant_sequence in variant_sequences:
        trimmed = variant_sequence.trim_by_coverage(min_variant_sequence_coverage)
        if len(trimmed) > 0:
            if len(trimmed) == len(variant_sequence):
                untrimmed_ids.add(id(trimmed))
            trimmed_variant_sequences.append(trimmed)
    trimmed_variant_sequences = merge_identical_sequences(
        trimmed_variant_sequences)
    # Removing low-coverage overhangs can make previously conflicting reads
    # compatible. Recount only shortened or newly merged candidates against the
    # original pool without repeating work for untrimmed candidates.
    recount_positions = [
        idx
        for idx, seq in enumerate(trimmed_variant_sequences)
        if id(seq) not in untrimmed_ids
    ]
    if recount_positions:
        recounted = support_index.support_sequences(
            [trimmed_variant_sequences[idx] for idx in recount_positions],
            preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
        )
        for idx, seq in zip(recount_positions, recounted):
            trimmed_variant_sequences[idx] = seq
    n_after_trimming = len(trimmed_variant_sequences)
    logger.debug(
        "Kept %d/%d variant sequences after read coverage trimming to >=%dx",
        n_after_trimming,
        n_total,
        min_variant_sequence_coverage)
    return trimmed_variant_sequences
