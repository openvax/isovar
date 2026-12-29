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

"""Internal support module for compact locus-read storage and paired-mate merging.

Used internally by :mod:`isovar.read_collector`; not part of the stable public
API.
"""

from collections import defaultdict

from .allele_read import AlleleRead
from .locus_read import LocusRead
from .read_identity import read_fragment_key, source_read_ids


class CompactLocusRead:
    """Internal locus read with aligned blocks instead of per-base positions."""

    __slots__ = [
        "name",
        "sequence",
        "reference_blocks",
        "quality_scores",
        "source_read_count",
        "reference_base0_start_inclusive",
        "reference_base0_end_exclusive",
        "read_base0_start_inclusive",
        "read_base0_end_exclusive",
        "splice_junctions",
        "source_alignments",
        "is_primary",
        "is_secondary",
        "source_alignment_paths",
        "source_read_views",
        "source_allele_qualities",
    ]

    def __init__(
            self,
            name,
            sequence,
            reference_blocks,
            quality_scores,
            reference_base0_start_inclusive,
            reference_base0_end_exclusive,
            read_base0_start_inclusive,
            read_base0_end_exclusive,
            source_read_count=1,
            splice_junctions=(),
            source_alignments=(),
            is_primary=False,
            is_secondary=None,
            source_alignment_paths=(),
            source_read_views=(),
            source_allele_qualities=()):
        self.name = name
        self.sequence = sequence
        self.reference_blocks = tuple(reference_blocks)
        self.quality_scores = quality_scores
        self.source_read_count = source_read_count
        self.reference_base0_start_inclusive = reference_base0_start_inclusive
        self.reference_base0_end_exclusive = reference_base0_end_exclusive
        self.read_base0_start_inclusive = read_base0_start_inclusive
        self.read_base0_end_exclusive = read_base0_end_exclusive
        self.splice_junctions = tuple(splice_junctions)
        self.source_alignments = tuple(source_alignments)
        self.is_primary = is_primary
        self.is_secondary = is_secondary
        self.source_alignment_paths = tuple(source_alignment_paths)
        self.source_read_views = tuple(source_read_views)
        self.source_allele_qualities = tuple(source_allele_qualities)

    @classmethod
    def from_locus_read(cls, read):
        return cls(
            name=read.name,
            sequence=read.sequence,
            reference_blocks=AlleleRead._reference_blocks(read.reference_positions),
            quality_scores=read.quality_scores,
            reference_base0_start_inclusive=read.reference_base0_start_inclusive,
            reference_base0_end_exclusive=read.reference_base0_end_exclusive,
            read_base0_start_inclusive=read.read_base0_start_inclusive,
            read_base0_end_exclusive=read.read_base0_end_exclusive,
            source_read_count=read.source_read_count,
            splice_junctions=read.splice_junctions,
            source_alignments=read.source_alignments,
            is_primary=read.is_primary,
            is_secondary=getattr(read, "is_secondary", None),
            source_alignment_paths=read.source_alignment_paths,
            source_read_views=read.source_read_views,
            source_allele_qualities=getattr(read, "source_allele_qualities", ()),
        )


def locus_read_sort_key(locus_read):
    """Order locus reads deterministically by aligned genomic span and length."""
    if isinstance(locus_read, CompactLocusRead):
        if locus_read.reference_blocks:
            return (
                locus_read.reference_blocks[0][2],
                locus_read.reference_blocks[-1][3] - 1,
                len(locus_read.sequence),
            )
        return (float("inf"), float("inf"), len(locus_read.sequence))
    mapped_reference_positions = [
        ref_pos for ref_pos in locus_read.reference_positions if ref_pos is not None
    ]
    if mapped_reference_positions:
        return (
            mapped_reference_positions[0],
            mapped_reference_positions[-1],
            len(locus_read.sequence),
        )
    return (float("inf"), float("inf"), len(locus_read.sequence))


def base_tokens_from_compact_locus_read(locus_read):
    """Tokenize aligned blocks without reconstructing a coordinate list.

    Token keys use ``(anchor, kind, offset)`` so aligned bases (``kind=0`` at
    ``2 * ref_pos``), left soft clips before the first aligned base
    (``kind=0`` with negative anchor-relative offsets), internal insertions
    (``kind=1``), and right soft clips after the last aligned base (``kind=2``)
    occupy disjoint namespaces and never collide across adjacent mates (#1061).
    """
    sequence = locus_read.sequence
    quality_scores = locus_read.quality_scores
    tokens = []
    index_to_key = {}
    query_position = 0
    previous_reference_position = None

    for query_start, query_end, reference_start, reference_end in (
            locus_read.reference_blocks):
        if query_position < query_start:
            if previous_reference_position is None:
                anchor = 2 * reference_start - 1
                clip_len = query_start - query_position
                for offset, index in enumerate(range(query_position, query_start)):
                    key = (anchor, 0, offset - clip_len)
                    tokens.append((
                        key, None, sequence[index], quality_scores[index]))
                    index_to_key[index] = key
            else:
                anchor = 2 * previous_reference_position + 1
                for offset, index in enumerate(range(query_position, query_start)):
                    key = (anchor, 1, offset)
                    tokens.append((
                        key, None, sequence[index], quality_scores[index]))
                    index_to_key[index] = key

        for index, reference_position in zip(
                range(query_start, query_end),
                range(reference_start, reference_end)):
            key = (2 * reference_position, 0, 0)
            tokens.append((
                key,
                reference_position,
                sequence[index],
                quality_scores[index],
            ))
            index_to_key[index] = key
        query_position = query_end
        previous_reference_position = reference_end - 1

    if query_position < len(sequence):
        if previous_reference_position is None:
            return None, None
        anchor = 2 * previous_reference_position + 1
        for offset, index in enumerate(range(query_position, len(sequence))):
            key = (anchor, 2, offset)
            tokens.append((key, None, sequence[index], quality_scores[index]))
            index_to_key[index] = key
    return tokens, index_to_key


def base_tokens_from_locus_read(locus_read):
    """Build ordered per-base alignment tokens and index mapping for a locus read."""
    if isinstance(locus_read, CompactLocusRead):
        return base_tokens_from_compact_locus_read(locus_read)

    sequence = locus_read.sequence
    reference_positions = locus_read.reference_positions
    quality_scores = list(locus_read.quality_scores)
    index_to_key = {}
    tokens = []

    i = 0
    n = len(sequence)
    while i < n:
        reference_position = reference_positions[i]
        if reference_position is not None:
            key = (2 * reference_position, 0, 0)
            tokens.append((key, reference_position, sequence[i], quality_scores[i]))
            index_to_key[i] = key
            i += 1
            continue

        j = i
        while j < n and reference_positions[j] is None:
            j += 1

        previous_reference_position = None
        for k in range(i - 1, -1, -1):
            if reference_positions[k] is not None:
                previous_reference_position = reference_positions[k]
                break

        next_reference_position = None
        for k in range(j, n):
            if reference_positions[k] is not None:
                next_reference_position = reference_positions[k]
                break

        if previous_reference_position is None:
            if next_reference_position is None:
                return None, None
            anchor = 2 * next_reference_position - 1
            clip_len = j - i
            for offset, k in enumerate(range(i, j)):
                key = (anchor, 0, offset - clip_len)
                tokens.append((key, None, sequence[k], quality_scores[k]))
                index_to_key[k] = key
        else:
            anchor = 2 * previous_reference_position + 1
            kind = 2 if next_reference_position is None else 1
            for offset, k in enumerate(range(i, j)):
                key = (anchor, kind, offset)
                tokens.append((key, None, sequence[k], quality_scores[k]))
                index_to_key[k] = key
        i = j

    return tokens, index_to_key


def translate_read_interval(locus_read, index_to_key, merged_index_by_key):
    """Map a read's local variant query interval into merged token coordinates."""
    start = locus_read.read_base0_start_inclusive
    end = locus_read.read_base0_end_exclusive

    if start is None or end is None:
        return None

    if start < end:
        merged_indices = [
            merged_index_by_key[index_to_key[i]]
            for i in range(start, end)
        ]
        return min(merged_indices), max(merged_indices) + 1

    seq_len = len(locus_read.sequence)
    if seq_len == 0:
        boundary = 0
    elif start < seq_len:
        boundary = merged_index_by_key[index_to_key[start]]
    else:
        boundary = merged_index_by_key[index_to_key[seq_len - 1]] + 1
    return boundary, boundary


def merge_locus_read_pair(
        first,
        second,
        *,
        tokenize=base_tokens_from_locus_read,
        translate_interval=translate_read_interval):
    """Conservatively merge two overlapping primary mates from the same fragment."""
    # QNAME alone also identifies secondary/supplementary placements of
    # ONE segment. Only complementary primary mates can be collapsed.
    first_ids, second_ids = source_read_ids(first), source_read_ids(second)
    if not (first.is_primary and second.is_primary
            and len(first_ids) == len(second_ids) == 1):
        return None
    first_id, second_id = next(iter(first_ids)), next(iter(second_ids))
    if first_id[:2] != second_id[:2] or {first_id[2], second_id[2]} != {64, 128}:
        return None
    if (
        first.name != second.name
        or first.reference_base0_start_inclusive != second.reference_base0_start_inclusive
        or first.reference_base0_end_exclusive != second.reference_base0_end_exclusive
    ):
        return None

    first_tokens, first_index_to_key = tokenize(first)
    second_tokens, second_index_to_key = tokenize(second)
    if first_tokens is None or second_tokens is None:
        return None

    first_keys = {key for key, _, _, _ in first_tokens}
    second_keys = {key for key, _, _, _ in second_tokens}
    first_aligned_keys = {key for key, ref_pos, _, _ in first_tokens if ref_pos is not None}
    second_aligned_keys = {key for key, ref_pos, _, _ in second_tokens if ref_pos is not None}
    if not (first_aligned_keys & second_aligned_keys):
        return None

    # Both reads must describe the same alignment path where they overlap.
    # Unioning discordant paths can fill a deletion or invent an insertion.
    overlap_start = max(min(first_keys), min(second_keys))
    overlap_end = min(max(first_keys), max(second_keys))
    if any(overlap_start <= key <= overlap_end for key in first_keys ^ second_keys):
        return None
    # A splice skip and a deletion can omit exactly the same base tokens.
    for start, end in set(first.splice_junctions) ^ set(second.splice_junctions):
        if overlap_start[0] <= 2 * (start - 1) and 2 * end <= overlap_end[0]:
            return None

    merged_tokens = {}
    for token in first_tokens + second_tokens:
        key, reference_position, base, quality_score = token
        existing = merged_tokens.get(key)
        if existing is None:
            merged_tokens[key] = token
            continue

        _, existing_reference_position, existing_base, existing_quality_score = existing
        if existing_reference_position != reference_position:
            return None

        if base == existing_base:
            merged_tokens[key] = (
                key,
                reference_position,
                base,
                (quality_score if existing_quality_score is None else
                 existing_quality_score if quality_score is None else
                 max(existing_quality_score, quality_score)),
            )
        elif quality_score is None or existing_quality_score is None:
            return None
        elif quality_score > existing_quality_score:
            merged_tokens[key] = token
        elif quality_score == existing_quality_score:
            return None

    merged_sequence = []
    merged_reference_positions = []
    merged_quality_scores = []
    merged_index_by_key = {}

    for merged_index, key in enumerate(sorted(merged_tokens)):
        _, reference_position, base, quality_score = merged_tokens[key]
        merged_sequence.append(base)
        merged_reference_positions.append(reference_position)
        merged_quality_scores.append(quality_score)
        merged_index_by_key[key] = merged_index

    translated_intervals = [
        translated_interval
        for translated_interval in [
            translate_interval(first, first_index_to_key, merged_index_by_key),
            translate_interval(second, second_index_to_key, merged_index_by_key),
        ]
        if translated_interval is not None
    ]
    if not translated_intervals:
        return None

    non_empty_intervals = [
        interval for interval in translated_intervals if interval[0] != interval[1]
    ]
    if non_empty_intervals:
        read_base0_start_inclusive = min(start for start, _ in non_empty_intervals)
        read_base0_end_exclusive = max(end for _, end in non_empty_intervals)
    elif len(set(translated_intervals)) > 1:
        return None
    else:
        read_base0_start_inclusive = read_base0_end_exclusive = translated_intervals[0][0]

    read_kwargs = dict(
        name=first.name,
        sequence="".join(merged_sequence),
        quality_scores=merged_quality_scores,
        reference_base0_start_inclusive=first.reference_base0_start_inclusive,
        reference_base0_end_exclusive=first.reference_base0_end_exclusive,
        read_base0_start_inclusive=read_base0_start_inclusive,
        read_base0_end_exclusive=read_base0_end_exclusive,
        source_read_count=first.source_read_count + second.source_read_count,
        splice_junctions=tuple(sorted(set(
            first.splice_junctions + second.splice_junctions))),
        source_alignments=tuple(sorted(first.source_alignments + second.source_alignments)),
        source_alignment_paths=tuple(sorted(first.source_alignment_paths + second.source_alignment_paths)),
        source_read_views=first.source_read_views + second.source_read_views,
        source_allele_qualities=(getattr(first, "source_allele_qualities", ())
                                 + getattr(second, "source_allele_qualities", ())),
        is_primary=True,
        is_secondary=False,
    )
    if isinstance(first, CompactLocusRead) and isinstance(second, CompactLocusRead):
        return CompactLocusRead(
            reference_blocks=AlleleRead._reference_blocks(
                merged_reference_positions),
            **read_kwargs,
        )
    return LocusRead(
        reference_positions=merged_reference_positions,
        **read_kwargs,
    )


def merge_overlapping_locus_reads(
        reads,
        *,
        sort_key=locus_read_sort_key,
        merge_pair=merge_locus_read_pair):
    """Merge overlapping paired-end mates sharing a scoped fragment identity."""
    reads_list = list(reads)
    if len(reads_list) <= 1:
        return reads_list
    if merge_pair is merge_locus_read_pair:
        has_r1 = False
        has_r2 = False
        for read in reads_list:
            if not getattr(read, "is_primary", False):
                continue
            sa = getattr(read, "source_alignments", ())
            if len(sa) == 1:
                mate_bits = sa[0][0][2]
                if mate_bits == 64:
                    has_r1 = True
                    if has_r2:
                        break
                elif mate_bits == 128:
                    has_r2 = True
                    if has_r1:
                        break
        if not (has_r1 and has_r2):
            return reads_list

    grouped_reads = defaultdict(list)
    for read in reads_list:
        grouped_reads[read_fragment_key(read)].append(read)

    merged_reads = []
    for grouped_read_list in grouped_reads.values():
        if len(grouped_read_list) == 1:
            merged_reads.extend(grouped_read_list)
            continue
        pending_reads = sorted(grouped_read_list, key=sort_key)
        changed = True
        while changed and len(pending_reads) > 1:
            changed = False
            next_round = []
            used = [False] * len(pending_reads)
            for i, read in enumerate(pending_reads):
                if used[i]:
                    continue
                merged_read = read
                for j in range(i + 1, len(pending_reads)):
                    if used[j]:
                        continue
                    candidate = merge_pair(merged_read, pending_reads[j])
                    if candidate is None:
                        continue
                    merged_read = candidate
                    used[j] = True
                    changed = True
                used[i] = True
                next_round.append(merged_read)
            pending_reads = sorted(next_round, key=sort_key)
        merged_reads.extend(pending_reads)
    return merged_reads
