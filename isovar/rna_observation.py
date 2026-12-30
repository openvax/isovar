"""Original RNA observations and lazy indexing, independent of antigen category."""

from __future__ import annotations

from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass
from functools import cached_property
from hashlib import sha256
from heapq import merge
from itertools import chain, combinations, islice, repeat
from types import SimpleNamespace
from typing import NamedTuple, Sequence

import numpy as np

from .cell_umi import CellUmiEvidence
from .chimeric_alignment import (
    compatible_phasing_alignments,
    source_alignment_paths_from_pysam,
)
from .dna import reverse_complement_dna
from .read_end_inference import ReadSequenceView, uncovered_intervals
from .read_identity import sam_record_id, segment_identity, source_alignments_from_pysam
from .read_lineage import ReadLineage
from .soft_clip_screening import MIN_CLIP_CONSENSUS_BASES, is_poly_at_tail
from .rna_path_geometry import (
    PathPositions,
    PlacementIndex,
    next_position,
    overlap_offsets,
    path_breaks,
    position_runs,
)

_RECORD_BIN = 1024  # Genomic bin width of the unbuilt-record index.


_MIN_INTRON = 21  # Shorter CIGAR N gaps are deletions (STAR's alignIntronMin default).


_MAX_SEGMENT_PATHS = 64  # Alternative supplementary groupings per segment.


@dataclass(frozen=True, eq=False)
class RnaObservation:
    """One original segment's observed path and one placement/orientation choice.

    Parameters
    ----------
    key : str
        Stable observation-choice identifier ending in + or - for reciprocal
        views. It differs between placements but is never a new read identity.
    identity : tuple[str, str, int]
        Read group, QNAME and mate bits, scoped to the owning original library.
    records : tuple[str, ...]
        sam_record_id digests of the actual contributing alignment records.
    sequence : str
        Eligible observed bases in this path orientation.
    positions : tuple
        One (contig, zero-based base, strand) or None per observed base.
    breaks : tuple
        (i, j, kind) for consecutive placed bases which are not genomic
        neighbours. Kind retains CIGAR N/D or split-record evidence.
    reverse_complement : bool
        Reverse-complement view of the processed input-read orientation;
        does not establish the biological RNA strand.
    query_interval : tuple[int, int]
        Half-open interval in the original segment's sequencing coordinates,
        unchanged between reciprocal orientation views.
    missing_qualities, secondary : bool
        Whether any contributing record lacks QUAL or is secondary.
    qualities : tuple, optional
        Per-base quality values in path orientation; None marks missing quality.
    minimum_mapping_quality : int or None, optional
        Lowest contributing MAPQ other than unavailable 255.
    mapping_quality_255 : bool, optional
        Whether any contributing record reports unavailable MAPQ 255.

    Notes
    -----
    Alternative placements and reciprocal views retain the same original
    identity. Technical barriers can split eligible query intervals; they do
    not create independent reads or invent sequence across removed bases.
    """

    key: str
    identity: tuple
    records: tuple
    sequence: str
    positions: tuple
    breaks: tuple
    reverse_complement: bool
    query_interval: tuple
    missing_qualities: bool
    secondary: bool
    qualities: tuple = ()
    # Lowest MAPQ other than 255, and whether any record reported 255.
    minimum_mapping_quality: object = None
    mapping_quality_255: bool = False

    @property
    def fragment(self):
        return self.identity[:2]

    @cached_property
    def comparison_key(self):
        return self.sequence, self.positions


def _ineligible(read, collector):
    """The ReadCollector filters, applied to each record separately."""
    return collector.alignment_filter_reason(read)


def segment_links(group):
    """Find reciprocal SA links, parsing each alignment only once per segment."""
    if len(group) < 2:
        return set()
    placements = defaultdict(set)
    observations = {}
    for i, read in enumerate(group):
        source = source_alignments_from_pysam(read, read.query_name)
        for segment, placement in source:
            placements[segment].add(placement)
        # Alternative placements still constrain reciprocal matches, even
        # when they have no usable SA declaration of their own.
        if not read.has_tag("SA"):
            continue
        # The phasing check needs just the middle aligned query base.
        # Walk CIGAR blocks without allocating a tuple for every match.
        blocks = list(_aligned_blocks(read))
        middle = sum(block[2] for block in blocks) // 2
        for start, _, length, _, _ in blocks:
            if middle < length:
                q = start + middle
                paths = source_alignment_paths_from_pysam(read, source, (q, q + 1))
                if paths:
                    observations[i] = SimpleNamespace(source_alignments=source, source_alignment_paths=paths)
                break
            middle -= length
    return {
        (i, j)
        for (i, first), (j, second) in combinations(observations.items(), 2)
        if first.source_alignments != second.source_alignments
        and compatible_phasing_alignments(dict(first.source_alignments), first, second, placements)
    }


def _segment_groupings(group, reasons):
    """Maximal sets of mutually linked records; alternatives are never unioned."""
    links = segment_links(group)
    if not links:
        if len(group) > _MAX_SEGMENT_PATHS:
            reasons["segment_grouping_limit"] += 1
        return [(read,) for read in group]
    subsets = {frozenset([i]) for i in range(len(group))}
    for i in range(len(group)):
        for subset in sorted(subsets, key=sorted):
            if i not in subset and all(tuple(sorted((i, j))) in links for j in subset):
                subsets.add(subset | {i})
        if len(subsets) > _MAX_SEGMENT_PATHS:
            reasons["segment_grouping_limit"] += 1
            break
    maximal = [s for s in subsets if not any(s < other for other in subsets)]
    return [tuple(group[i] for i in sorted(s)) for s in sorted(maximal, key=sorted)]


def _record_placements(read, view, intern):
    """Actual CIGAR placements and gap kinds, in original sequencing coordinates."""
    length = read.infer_read_length()
    hard = read.cigartuples[0][1] if read.cigartuples[0][0] == 5 else 0
    start, end = view.sequenced_interval(0, len(view.sequence))
    strand = "-" if read.is_reverse else "+"

    def original(q):
        return length - 1 - hard - q if read.is_reverse else hard + q

    placements, kinds, previous = {}, {}, None
    for q, r, n, gap, _ in _aligned_blocks(read):
        for k in range(n):
            if start <= original(q + k) < end:
                position = (read.reference_name, r + k, strand)
                placements[original(q + k)] = intern.setdefault(position, position)
        if previous is not None and gap is not None:
            kinds[tuple(sorted((original(previous), original(q))))] = _gap_kind(*gap)
        previous = q + n - 1
    return placements, kinds


def _run_positions(contig, low, high, strand, intern, cache=None, *, reverse=False):
    """Return interned ``(contig, base, strand)`` tuples for one contiguous block."""
    if isinstance(cache, ObservationGeometryCache):
        pool = cache.coord_pool.get((contig, strand))
        if pool is None:
            pool = {}
            cache.coord_pool[(contig, strand)] = pool
        coords = range(high - 1, low - 1, -1) if reverse else range(low, high)
        result = []
        append = result.append
        pool_get = pool.get
        intern_setdefault = intern.setdefault
        for base in coords:
            pos = pool_get(base)
            if pos is None:
                raw = (contig, base, strand)
                pos = intern_setdefault(raw, raw)
                pool[base] = pos
            append(pos)
        return result
    coords = range(high - 1, low - 1, -1) if reverse else range(low, high)
    intern_setdefault = intern.setdefault
    return [intern_setdefault(p, p) for p in zip(repeat(contig), coords, repeat(strand))]


def _single_record_geometry(read, view, clip_mode, intern, cache=None):
    """Construct single-record geometry by CIGAR runs without per-base dictionaries."""
    blocks = list(_aligned_blocks(read))
    visible = [(max(q, view.start), min(q + n, view.end), r - q)
               for q, r, n, _, _ in blocks if max(q, view.start) < min(q + n, view.end)]
    if not visible:
        return None
    aligned_start, aligned_end = visible[0][0], visible[-1][1]
    if clip_mode == "raw":
        first, last = view.start, view.end
    elif clip_mode == "auto":
        first = view.start if (aligned_start - view.start) >= MIN_CLIP_CONSENSUS_BASES else aligned_start
        last = view.end if (view.end - aligned_end) >= MIN_CLIP_CONSENSUS_BASES else aligned_end
    else:
        first, last = aligned_start, aligned_end
    lo, hi = view.sequenced_interval(first - view.start, last - view.start)
    contig, strand = read.reference_name, '-' if read.is_reverse else '+'
    positions, runs = [None] * (last - first), []
    if read.is_reverse:
        for a, b, shift in visible:
            start, end = last - b, last - a
            positions[start:end] = _run_positions(
                contig, a + shift, b + shift, strand, intern, cache, reverse=True,
            )
            runs.append((start, end, contig, a + shift, b + shift, strand))
    else:
        for a, b, shift in visible:
            start, end = a - first, b - first
            positions[start:end] = _run_positions(
                contig, a + shift, b + shift, strand, intern, cache, reverse=False,
            )
            runs.append((start, end, contig, a + shift, b + shift, strand))
    runs.sort()
    merged = []
    for run in runs:
        if (merged and merged[-1][1] == run[0]
                and (merged[-1][3] == run[4] if read.is_reverse else merged[-1][4] == run[3])):
            previous = merged[-1]
            merged[-1] = (previous[0], run[1], contig, min(previous[3], run[3]), max(previous[4], run[4]), strand)
        else:
            merged.append(run)
    kinds, previous = {}, None
    for q, _, n, gap, _ in blocks:
        if previous is not None and gap is not None:
            pair = (last - 1 - q, last - 1 - previous) if read.is_reverse else (previous - first, q - first)
            kinds[pair] = _gap_kind(*gap)
        previous = q + n - 1
    positions = PathPositions(positions, merged)
    breaks = tuple((a[1] - 1, b[0], kinds.get((a[1] - 1, b[0]), 'gap')) for a, b in zip(merged, merged[1:])
                   if positions[b[0]] != next_position(positions[a[1] - 1]))
    return positions, breaks, (lo, hi)


class ObservationGeometryCache(OrderedDict):
    """Bound transient geometry reuse without sharing biological witnesses.

    Notes
    -----
    The LRU cache holds at most 8192 entries and 2,000,000 cached placement
    bases. Original sequence, quality and source identities are retained on
    each observation; equal geometry never merges independent parents.
    """

    def __init__(self):
        super().__init__()
        self.bases = 0
        self.coord_pool: dict[tuple[str, str], dict[int, tuple[str, int, str]]] = {}

    def get(self, key, default=None):
        if key not in self:
            return default
        self.move_to_end(key)
        return self[key]

    def __setitem__(self, key, value):
        if key in self:
            self.bases -= self._size(self[key])
        self.bases += self._size(value)
        super().__setitem__(key, value)
        self.move_to_end(key)
        while len(self) > 8192 or self.bases > 2_000_000:
            _, previous = self.popitem(last=False)
            self.bases -= self._size(previous)

    @staticmethod
    def _size(value):
        # Mirrors retain both coordinate tuples to protect against ID reuse.
        return len(value[1]) + (len(value[0]) if len(value) == 2 else 0)


def _cache_geometry(cache, key, value):
    """Bound transient reuse independently of input size and retained witnesses."""
    if cache is not None:
        if not isinstance(cache, ObservationGeometryCache) and len(cache) >= 128:
            cache.pop(next(iter(cache)))
        cache[key] = value


class _SegmentPath(NamedTuple):
    """One contiguous original-query interval with observed geometry and QUAL."""

    sequence: str
    positions: PathPositions
    breaks: tuple[tuple[int, int, str], ...]
    query_interval: tuple[int, int]
    qualities: tuple[int | None, ...]


def admits_soft_clips(collector) -> bool:
    """Whether ``collector`` admits terminal soft-clipped bases (``"auto"`` or ``"raw"``)."""
    return collector.soft_clips != "none"


def _alignment_view(read, collector) -> ReadSequenceView:
    """Build a full ``ReadSequenceView`` when enabled, or a lightweight raw view."""
    if collector.sequence_views_enabled:
        return collector.read_sequence_view(read)
    sequence = read.query_sequence
    if sequence is None:
        raise ValueError("Cannot annotate unavailable SEQ")
    cigar = read.cigartuples or ()
    hard_clips = (
        cigar[0][1] if cigar and cigar[0][0] == 5 else 0,
        cigar[-1][1] if cigar and cigar[-1][0] == 5 else 0,
    )
    qualities = None if read.query_qualities is None else tuple(read.query_qualities)
    return ReadSequenceView(
        sequence,
        qualities,
        0,
        len(sequence),
        reverse=read.is_reverse,
        hard_clips=hard_clips,
    )


def _segment_path(records, collector, intern, cache=None, views=None):
    """Join one segment's linked records by original query offset.

    Returns (sequence, positions, breaks, query interval, qualities), where each
    base's quality is the lowest any record reports, or a rejection reason.
    """
    if views is None:
        views = [_alignment_view(read, collector) for read in records]
    clip_mode = collector.soft_clips
    key = (clip_mode, tuple(
        (read.reference_name, read.reference_start, read.is_reverse, read.cigarstring,
         view.sequence if len(records) > 1 else None,
         view.sequenced_interval(0, len(view.sequence))) for read, view in zip(records, views)))
    if len(records) == 1:
        read, view = records[0], views[0]
        start, end = view.sequenced_interval(0, len(view.sequence))
        geometry = cache.get(key) if cache is not None else None
        if geometry is None:
            built = _single_record_geometry(read, view, clip_mode, intern, cache)
            if built is None:
                return 'no_unique_placement'
            geometry = (None, *built)
            _cache_geometry(cache, key, geometry)
        lo, hi = geometry[3]
        sequence = (reverse_complement_dna(view.sequence) if read.is_reverse else view.sequence).upper()
        sequence = sequence[lo - start:hi - start]
        if set(sequence) - set('ACGT'):
            return 'ambiguous_bases'
        qualities = view.qualities
        if qualities is None:
            qualities = (None,) * (hi - lo)
        else:
            qualities = (qualities[::-1] if read.is_reverse else qualities)[lo - start:hi - start]
        return _SegmentPath(sequence, *geometry[1:], tuple(qualities))
    if cache is not None and key in cache:
        geometry = cache[key]
        lo, hi = geometry[3]
        # Only geometry is shared. Quality gates still see this read's original
        # qualities (including unknown values), never a representative's QUAL.
        qualities = [None] * (hi - lo)
        for read, view in zip(records, views):
            if view.qualities is None:
                continue
            start, _ = view.sequenced_interval(0, len(view.sequence))
            values = view.qualities[::-1] if read.is_reverse else view.qualities
            for q in range(max(lo, start), min(hi, start + len(values))):
                value = values[q - start]
                previous = qualities[q - lo]
                qualities[q - lo] = value if previous is None else min(previous, value)
        return _SegmentPath(*geometry, tuple(qualities))
    bases, placements, sources, kinds = {}, defaultdict(set), defaultdict(set), {}
    quality_votes = defaultdict(list)
    for index, (read, view) in enumerate(zip(records, views)):
        start, _ = view.sequenced_interval(0, len(view.sequence))
        sequence = (reverse_complement_dna(view.sequence) if read.is_reverse else view.sequence).upper()
        for q, base in enumerate(sequence, start):
            if bases.setdefault(q, base) != base:
                return "conflicting_segment_sequence"
        if view.qualities is not None:
            qualities = view.qualities[::-1] if read.is_reverse else view.qualities
            for q, quality in enumerate(qualities, start):
                quality_votes[q].append(quality)
        mapping, gaps = _record_placements(read, view, intern)
        for q, position in mapping.items():
            placements[q].add(position)
            sources[q].add(index)
        kinds.update(gaps)
    # Bases two pieces place differently (junction homology) have no single
    # observed placement; they stay in the sequence, unplaced.
    unique = {q: next(iter(p)) for q, p in placements.items() if len(p) == 1}
    if not unique:
        return "no_unique_placement"
    placed_lo, placed_hi = min(unique), max(unique) + 1
    if clip_mode == "raw":
        lo, hi = min(bases), max(bases) + 1
    elif clip_mode == "auto":
        raw_lo, raw_hi = min(bases), max(bases) + 1
        lo = raw_lo if (placed_lo - raw_lo) >= MIN_CLIP_CONSENSUS_BASES else placed_lo
        hi = raw_hi if (raw_hi - placed_hi) >= MIN_CLIP_CONSENSUS_BASES else placed_hi
    else:
        lo, hi = placed_lo, placed_hi
    if any(q not in bases for q in range(lo, hi)):
        return "unavailable_query_bases"
    sequence = "".join(bases[q] for q in range(lo, hi))
    if set(sequence) - set("ACGT"):
        return "ambiguous_bases"
    positions = PathPositions(unique.get(q) for q in range(lo, hi))
    breaks = tuple(
        (i, j, kinds.get((i + lo, j + lo), "split" if sources[i + lo].isdisjoint(sources[j + lo]) else "gap"))
        for i, j in path_breaks(positions))
    qualities = tuple(min(quality_votes[q]) if quality_votes[q] else None for q in range(lo, hi))
    _cache_geometry(cache, key, (sequence, positions, breaks, (lo, hi)))
    return _SegmentPath(sequence, positions, breaks, (lo, hi), qualities)


def _eligible_segment_parts(built: _SegmentPath, views: Sequence[ReadSequenceView]) -> list[_SegmentPath]:
    """Slice observed geometry at technical barriers without inventing molecules."""
    sequence, positions, breaks, (lo, hi), qualities = built
    barriers = []
    for view in views:
        for start, end in view.barrier_intervals:
            start, end = max(start, view.start), min(end, view.end)
            if start < end:
                barriers.append(view.sequenced_interval(start - view.start, end - view.start))
    if not barriers:
        return [built]
    parts = []
    for start, end in uncovered_intervals(lo, hi, barriers):
        left, right = start - lo, end - lo
        local_positions = PathPositions(positions[left:right])
        if not any(position is not None for position in local_positions):
            continue
        local_breaks = tuple((a - left, b - left, kind) for a, b, kind in breaks
                             if left <= a < b < right)
        parts.append(_SegmentPath(sequence[left:right], local_positions, local_breaks,
                                  (start, end), qualities[left:right]))
    return parts


def _oriented_observations(
    part: _SegmentPath,
    identity,
    members,
    intern,
    cache,
    split: bool,
    record_id_fn=sam_record_id,
) -> list[RnaObservation]:
    """Represent both strands of one eligible interval with unchanged identity."""
    observations = []
    sequence, positions, breaks, interval, qualities = part
    mapqs = [r.mapping_quality for r in members]
    record_ids = tuple(sorted(record_id_fn(r) for r in members))
    # Identical SAM records in different technical libraries are distinct
    # observations of the same sequence. Their payload digests stay intact.
    scope = identity[0][0] + ":" if isinstance(identity[0], tuple) else ""
    key = sha256((scope + "".join(record_ids)).encode()).hexdigest()[:24]
    if split:
        key += ":%d-%d" % interval
    missing_qualities = any(r.query_qualities is None for r in members)
    secondary = any(r.is_secondary for r in members)
    minimum_mapping_quality = min((q for q in mapqs if q != 255), default=None)
    mapping_quality_255 = 255 in mapqs
    n = len(sequence)
    observations.append(RnaObservation(
        key + "+", sequence=sequence, positions=positions, breaks=breaks,
        reverse_complement=False, qualities=qualities,
        identity=identity, records=record_ids, query_interval=interval,
        missing_qualities=missing_qualities, secondary=secondary,
        minimum_mapping_quality=minimum_mapping_quality,
        mapping_quality_255=mapping_quality_255))
    mirror_key = ('mirror', id(positions), breaks)
    mirror = cache.get(mirror_key) if cache is not None else None
    if mirror is None:
        original_positions = positions
        orig_runs = position_runs(original_positions)
        rev_runs = [
            (n - b, n - a, contig, low, high, '-' if strand == '+' else '+')
            for a, b, contig, low, high, strand in reversed(orig_runs)
        ]
        rev_pos = [None] * n
        for r_start, r_end, contig, low, high, rev_strand in rev_runs:
            rev_pos[r_start:r_end] = _run_positions(
                contig, low, high, rev_strand, intern, cache, reverse=(rev_strand == '-'),
            )
        positions = PathPositions(rev_pos, rev_runs)
        # Hold the original tuple so its id cannot be recycled while cached.
        _cache_geometry(cache, mirror_key, (original_positions, positions))
    else:
        positions = mirror[1]
    sequence = reverse_complement_dna(sequence)
    observations.append(RnaObservation(
        key + "-", sequence=sequence, positions=positions, reverse_complement=True,
        qualities=qualities[::-1],
        breaks=tuple(sorted((n - 1 - j, n - 1 - i, kind) for i, j, kind in breaks)),
        identity=identity, records=record_ids, query_interval=interval,
        missing_qualities=missing_qualities, secondary=secondary,
        minimum_mapping_quality=minimum_mapping_quality,
        mapping_quality_255=mapping_quality_255))
    return observations


def build_segment_observations(
    identity,
    records,
    collector,
    reasons,
    intern,
    cache=None,
    *,
    record_id_fn=sam_record_id,
):
    """Build original-segment observation alternatives in both orientations.

    Parameters
    ----------
    identity : tuple[str, str, int]
        (read group, QNAME, mate bits), as returned by segment_identity.
    records : sequence of pysam.AlignedSegment
        Actual alignment records for that one segment; SA declarations alone
        do not supply sequence. Conflicting placements remain alternatives.
    collector : ReadCollector
        Explicit read/end policy, applied to original alignments. Under
        ``soft_clips == "auto"``, terminal soft clips are retained after
        enabled adapter/poly(A/T)/low-quality screening and short-stub trimming;
        ``"raw"`` keeps terminal clips without length/low-Q gating (still
        applying enabled adapter/poly(A/T) trimming); ``"none"`` excludes clips.
    reasons : mutable counter
        Receives explicit rejection/limitation counts; not RNA-support counts.
    intern : mutable mapping
        Batch-local placement tuple interner; may be cleared between batches.
    cache : ObservationGeometryCache, optional
        Batch-local geometry reuse. Does not cache read metadata or count reads.

    Returns
    -------
    list of RnaObservation
        Eligible linked-record alternatives and reciprocal orientation views.
        Both views have the same original segment identity; technical barriers
        produce separate eligible intervals, never synthetic spanning reads.
    """
    clip_mode = collector.soft_clips
    screen_clips = (
        clip_mode == "auto"
        or (clip_mode == "raw" and collector.uses_builtin_raw_clip_screening())
    )
    observations = []
    ordered_records = records if len(records) <= 1 else sorted(records, key=record_id_fn)
    for members in _segment_groupings(ordered_records, reasons):
        if len(records) > 1 and len(members) == 1 and members[0].has_tag("SA"):
            reasons["SA_declared_piece_not_linked"] += 1
        views = [_alignment_view(read, collector) for read in members]
        if screen_clips:
            for i, (read, view) in enumerate(zip(members, views)):
                if clip_mode == "raw" and not collector.uses_builtin_raw_clip_screening(read):
                    continue
                lo, hi = collector.screened_query_bounds(read)
                if lo > view.start or hi < view.end:
                    removed = (
                        view.original_sequence[view.start:lo].upper(),
                        view.original_sequence[hi:view.end][::-1].upper(),
                    )
                    tail = any(is_poly_at_tail(part) for part in removed)
                    reasons["poly_a_or_t_clip_screened" if tail else "terminal_soft_clip_screened"] += 1
                    # Exclude only this placement's overhang. A reciprocal
                    # record can still supply aligned bases at those offsets.
                    views[i] = view._replace(start=max(lo, view.start), end=min(hi, view.end))
        built = _segment_path(members, collector, intern, cache, views)
        if isinstance(built, str):
            reasons[built] += 1
            continue
        parts = _eligible_segment_parts(built, views)
        if len(parts) != 1 or (parts and parts[0][3] != built[3]):
            reasons['internal_technical_join_not_spanning_evidence'] += 1
        for part in parts:
            observations.extend(_oriented_observations(
                part, identity, members, intern, cache,
                split=part.query_interval != built.query_interval,
                record_id_fn=record_id_fn,
            ))
    return observations


def _gap_kind(spliced, length):
    """A reference gap between aligned bases: N only for a plausible intron."""
    return "N" if spliced and length >= _MIN_INTRON else "D"


def _aligned_blocks(read):
    """(query offset, reference start, length, preceding gap, inserted bases) per aligned block.

    Query offsets index the stored SEQ. The preceding gap is ``(spliced,
    reference length)`` of the D/N operations since the previous block, or
    ``None``; inserted bases are the I operations since then.
    """
    q, r, gap, inserted = 0, read.reference_start, None, 0
    for operation, n in read.cigartuples:
        if operation in (0, 7, 8):
            yield q, r, n, gap, inserted
            q, r, gap, inserted = q + n, r + n, None, 0
        elif operation in (1, 4):
            q += n
            inserted += n if operation == 1 else 0
        elif operation in (2, 3):
            spliced, size = gap or (False, 0)
            gap, r = (spliced or operation == 3, size + n), r + n


def _runs_agree(path_runs, oriented_blocks, offset):
    """Compare path runs against aligned read blocks in O(#exons) without base loops."""
    i = 0
    j = 0
    n_path = len(path_runs)
    n_obs = len(oriented_blocks)
    while i < n_path and j < n_obs:
        p0, p1, pc, pl, ph, ps = path_runs[i]
        q0, q1, qc, ql, qh, qs = oriented_blocks[j]
        o0 = q0 + offset
        o1 = q1 + offset
        if p1 <= o0:
            i += 1
            continue
        if o1 <= p0:
            j += 1
            continue
        left = p0 if p0 >= o0 else o0
        if pc != qc or ps != qs:
            return False
        if ps == "+":
            if pl + (left - p0) != ql + (left - o0):
                return False
        else:
            if ph - 1 - (left - p0) != qh - 1 - (left - o0):
                return False
        if p1 <= o1:
            i += 1
        if o1 <= p1:
            j += 1
    return True


def can_extend_alignment(
    read,
    sequence,
    positions,
    window_runs,
    start,
    *,
    clip_mode: str = "raw",
    clip_trim_active: bool = False,
    path_runs=None,
    read_screen_info=None,
):
    """Screen a single record on its aligned core before allocating per-base observations.

    SAM stores SEQ in alignment orientation. Try both directions regardless of
    sequencing strand. Because terminal soft-clip trimming (adapters, poly-A/T,
    short-stub, low-Q) never alters aligned-core bases or coordinates, checking
    block placements and aligned-core sequence agreement is sound across all
    ``soft_clips`` modes (``"auto"``, ``"raw"``, ``"none"``). Surviving reads
    still pass through the ordinary observation builder and assembly checks.
    """
    if read_screen_info is not None:
        bases, length, blocks, rev_blocks, aligned_start, aligned_end = read_screen_info
        if blocks is None:
            return True
    else:
        bases = read.query_sequence
        if not bases or bases.strip("ACGT"):
            return True  # Preserve the normal rejection diagnostics.
        length = len(bases)
        blocks = [(q, q + n, read.reference_name, r, r + n, "+") for q, r, n, _, _ in _aligned_blocks(read)]
        if not blocks or blocks[0][0] > read.query_alignment_start or blocks[-1][1] < read.query_alignment_end:
            return True  # Terminal insertions may independently support a breakpoint.
        rev_blocks = None
        aligned_start = blocks[0][0]
        aligned_end = blocks[-1][1]
    n_seq = len(sequence)
    if path_runs is None:
        path_runs = position_runs(positions)
    check_full_untrimmed = clip_mode == "raw" and not clip_trim_active
    single_window_run = len(window_runs) == 1
    if single_window_run:
        w_start, _, w_contig, w_low, w_high, w_strand = window_runs[0]
        strands = (w_strand,)
    else:
        w_start = w_low = w_high = 0
        w_contig = w_strand = ""
        strands = {run[-1] for run in window_runs}

    for strand in strands:
        if strand == "+":
            oriented = blocks
            core_lo, core_hi = aligned_start, aligned_end
        else:
            oriented = (
                rev_blocks
                if rev_blocks is not None
                else [
                    (length - b, length - a, c, lo, hi, "-")
                    for a, b, c, lo, hi, _ in reversed(blocks)
                ]
            )
            core_lo, core_hi = length - aligned_end, length - aligned_start
        if clip_mode == "none":
            min_obs_lo, max_obs_hi = core_lo, core_hi
        elif clip_mode == "auto":
            min_obs_lo = 0 if core_lo >= MIN_CLIP_CONSENSUS_BASES else core_lo
            max_obs_hi = length if (length - core_hi) >= MIN_CLIP_CONSENSUS_BASES else core_hi
        else:
            min_obs_lo, max_obs_hi = 0, length
        seq_lo, seq_hi = (0, length) if check_full_untrimmed else (core_lo, core_hi)

        if single_window_run:
            # Fast single-run path avoids allocating a set in overlap_offsets (~100k+ calls).
            if not oriented:
                continue
            is_plus = strand == "+"
            if is_plus:
                if oriented[0][2] != w_contig or oriented[-1][4] <= w_low or oriented[0][3] >= w_high:
                    continue
            else:
                if oriented[0][2] != w_contig or oriented[0][4] <= w_low or oriented[-1][3] >= w_high:
                    continue
            seen_first = None
            seen_more = None
            for other, _, other_contig, other_low, other_high, other_strand in oriented:
                if other_strand != strand or other_contig != w_contig or other_low >= w_high or w_low >= other_high:
                    continue
                if is_plus:
                    shared = w_low if w_low > other_low else other_low
                    offset = start + (w_start + shared - w_low) - (other + shared - other_low)
                else:
                    shared = (w_high if w_high < other_high else other_high) - 1
                    offset = start + (w_start + w_high - 1 - shared) - (other + other_high - 1 - shared)
                if seen_first is None:
                    seen_first = offset
                elif offset == seen_first:
                    continue
                else:
                    if seen_more is None:
                        seen_more = {seen_first, offset}
                    elif offset in seen_more:
                        continue
                    else:
                        seen_more.add(offset)
                if offset + min_obs_lo > start or n_seq - offset >= max_obs_hi:
                    continue
                if not _runs_agree(path_runs, oriented, offset):
                    continue
                ov_lo = offset + seq_lo
                if ov_lo < 0:
                    ov_lo = 0
                ov_hi = offset + seq_hi
                if ov_hi > n_seq:
                    ov_hi = n_seq
                if ov_lo >= ov_hi:
                    return True
                if is_plus:
                    if bases[ov_lo - offset:ov_hi - offset] == sequence[ov_lo:ov_hi]:
                        return True
                else:
                    win_lo = start if start > ov_lo else ov_lo
                    if win_lo < ov_hi:
                        r_lo = length - (ov_hi - offset)
                        r_hi = length - (win_lo - offset)
                        if reverse_complement_dna(bases[r_lo:r_hi]) != sequence[win_lo:ov_hi]:
                            continue
                    if ov_lo < win_lo:
                        r_lo = length - (win_lo - offset)
                        r_hi = length - (ov_lo - offset)
                        if reverse_complement_dna(bases[r_lo:r_hi]) != sequence[ov_lo:win_lo]:
                            continue
                    return True
            continue

        for _, offset in overlap_offsets(window_runs, start, None, oriented):
            if offset + min_obs_lo > start or n_seq - offset >= max_obs_hi:
                continue
            if not _runs_agree(path_runs, oriented, offset):
                continue
            ov_lo = offset + seq_lo
            if ov_lo < 0:
                ov_lo = 0
            ov_hi = offset + seq_hi
            if ov_hi > n_seq:
                ov_hi = n_seq
            if ov_lo >= ov_hi:
                return True
            if strand == "+":
                if bases[ov_lo - offset:ov_hi - offset] == sequence[ov_lo:ov_hi]:
                    return True
            else:
                # Test the short terminal overlap window first before RC-ing a long core.
                win_lo = start if start > ov_lo else ov_lo
                if win_lo < ov_hi:
                    r_lo = length - (ov_hi - offset)
                    r_hi = length - (win_lo - offset)
                    if reverse_complement_dna(bases[r_lo:r_hi]) != sequence[win_lo:ov_hi]:
                        continue
                if ov_lo < win_lo:
                    r_lo = length - (win_lo - offset)
                    r_hi = length - (ov_lo - offset)
                    if reverse_complement_dna(bases[r_lo:r_hi]) != sequence[ov_lo:win_lo]:
                        continue
                return True
    return False


def prepare_alignment_screen_info(read):
    """Precompute immutable aligned-core block geometry once per read for ``can_extend_alignment``."""
    bases = read.query_sequence
    if not bases or bases.strip("ACGT"):
        return (bases, 0, None, None, 0, 0)
    length = len(bases)
    blocks = [(q, q + n, read.reference_name, r, r + n, "+") for q, r, n, _, _ in _aligned_blocks(read)]
    if not blocks or blocks[0][0] > read.query_alignment_start or blocks[-1][1] < read.query_alignment_end:
        return (bases, length, None, None, 0, 0)
    rev_blocks = [
        (length - b, length - a, c, lo, hi, "-")
        for a, b, c, lo, hi, _ in reversed(blocks)
    ]
    return (bases, length, blocks, rev_blocks, blocks[0][0], blocks[-1][1])


def alignment_gaps(read, collector=None):
    """Yield observed CIGAR joins after the configured sequence policy.

    Parameters
    ----------
    read : pysam.AlignedSegment
        One actual alignment record.
    collector : ReadCollector
        Explicit read/end policy, applied to original alignments.

    Returns
    -------
    iterator of tuple
        (left_placement, right_placement, kind, inserted_bases), retaining
        only policy-visible flanks. This does not establish SV event linkage.
    """
    gaps, last, previous_query = [], None, None
    view = (collector.read_sequence_view(read) if collector is not None
            and collector.sequence_views_enabled
            and (collector.trim_adapters or collector.trim_poly_a) else None)
    for q, r, n, gap, inserted in _aligned_blocks(read):
        eligible = view is None or (previous_query is not None and view.contains_usable_interval(previous_query, q + 1))
        if last is not None and gap is not None and eligible:
            gaps.append(((read.reference_name, last, "+"), (read.reference_name, r, "+"), _gap_kind(*gap),
                         read.query_sequence[q - inserted:q].upper() if inserted else ''))
        last, previous_query = r + n - 1, q + n - 1
    return gaps


def alignment_insertions(read, collector=None):
    """Return observed CIGAR pure-insertion joins (no reference gap, ``inserted > 0``).

    Parameters
    ----------
    read : pysam.AlignedSegment
        One actual alignment record.
    collector : ReadCollector, optional
        Explicit read/end policy, applied to original alignments.

    Returns
    -------
    list of tuple
        ``(left_placement, right_placement, "I", inserted_bases)`` for aligned
        blocks separated only by inserted query bases without a reference gap.
    """
    insertions, last, previous_query = [], None, None
    view = (collector.read_sequence_view(read) if collector is not None
            and collector.sequence_views_enabled
            and (collector.trim_adapters or collector.trim_poly_a) else None)
    for q, r, n, gap, inserted in _aligned_blocks(read):
        eligible = view is None or (previous_query is not None and view.contains_usable_interval(previous_query, q + 1))
        if last is not None and gap is None and inserted > 0 and r == last + 1 and eligible:
            insertions.append((
                (read.reference_name, last, "+"),
                (read.reference_name, r, "+"),
                "I",
                read.query_sequence[q - inserted:q].upper(),
            ))
        last, previous_query = r + n - 1, q + n - 1
    return insertions


class ObservationChoices(dict):
    """Original observation membership with cached fragment/placement summaries.

    Notes
    -----
    Keys identify observation alternatives. fragments deduplicates original
    RG/QNAME templates; choices preserves an original segment placement choice.
    Construct a fresh mapping before reading its cached summaries.
    """

    @cached_property
    def fragments(self):
        return {o.fragment for o in self.values()}

    @cached_property
    def choices(self):
        choices = {}
        for o in self.values():
            if o.identity not in choices or o.key < choices[o.identity]:
                choices[o.identity] = o.key
        return choices


def group_observation_choices(extenders):
    """Share overlap geometry while retaining every original member.

    Parameters
    ----------
    extenders : iterable of tuple
        (RnaObservation, relative_path_offset) overlap candidates.

    Returns
    -------
    list of tuple
        (representative, offset, ObservationChoices). A representative shares
        matching work only; fragment votes still come from all original members.
    """
    groups = {}
    for observation, offset in extenders:
        key = observation.comparison_key, offset
        if key not in groups:
            groups[key] = (observation, offset, ObservationChoices())
        groups[key][2][observation.key] = observation
    return list(groups.values())


class ObservationIndex(PlacementIndex[str]):
    """Index a frozen collection of original observation alternatives.

    Parameters
    ----------
    observations : iterable of RnaObservation
        Original observations, including reciprocal views needed for two-ended
        extension. Distinct original parents keep distinct keys.

    Notes
    -----
    grouped_overlapping returns geometric groups with their original members.
    The index is tied to this collection; do not mutate observation geometry.
    """

    def __init__(self, observations):
        self.observations = {o.key: o for o in observations}
        super().__init__({key: o.positions for key, o in self.observations.items()})
        self.windows = {}
        self._geom_ids: dict[tuple, int] = {}
        self._geom_id_by_obj: dict[int, int] = {}
        self.obs_group_keys: dict[str, tuple[str, int]] = {}
        for o in self.observations.values():
            pos_id = id(o.positions)
            gid = self._geom_id_by_obj.get(pos_id)
            if gid is None:
                gid = self._geom_ids.get(o.positions)
                if gid is None:
                    gid = len(self._geom_ids)
                    self._geom_ids[o.positions] = gid
                self._geom_id_by_obj[pos_id] = gid
            self.obs_group_keys[o.key] = (o.sequence, gid)

    def grouped_overlapping(self, positions, lo, hi, *, sequence=None):
        window = positions[lo:hi]
        if window not in self.windows:
            self.windows[window] = group_observation_choices(
                (self.observations[key], offset) for key, offset in self.overlapping(window, 0, len(window)))
        return [(o, lo + offset, members) for o, offset, members in self.windows[window]]


class RnaObservationStore:
    """Lazily build original observations only when path extension needs them.

    Parameters
    ----------
    records : iterable of pysam.AlignedSegment
        Original alignment payloads; alternatives remain attached to segments.
    collector : ReadCollector
        Explicit read/end policy, applied to original alignments.
    cap : int
        Maximum overlapping original segments built for one extension query.
        limited records when a query reaches this discovery bound.
    header : dict
        Original SAM header for read-group and lineage interpretation.
    sample_id, source : str
        Explicit evidence scope, kept separate across original libraries.
    geometry_cache : ObservationGeometryCache, optional
        Transient geometry cache owned by the caller or this store.
    prebuilt : mapping, optional
        Segment identities to already-built observations from these records.

    Notes
    -----
    This store owns discovery routing and metadata, not SV classification.
    A discovery cap cannot be interpreted as a complete-input support count.
    """

    def __init__(
        self,
        records,
        collector,
        cap,
        header,
        sample_id,
        source,
        *,
        geometry_cache=None,
        prebuilt=None,
        sequence_overlaps: bool = False,
        lineage=None,
        cell_umi=None,
    ):
        self.collector, self.cap, self.limited = collector, cap, False
        self.sequence_overlaps = bool(sequence_overlaps)
        self.groups, self.excluded, self.reasons = defaultdict(list), Counter(), Counter()
        self.extent, self.bins = defaultdict(dict), defaultdict(list)
        self.built, self.observations, self.joins, self.runs = {}, {}, defaultdict(list), {}
        self.intern, self.windows, self.geometry_runs = {}, {}, {}
        self._geom_ids: dict[tuple, int] = {}
        self._geom_id_by_obj: dict[int, int] = {}
        self.obs_group_keys: dict[str, tuple[str, int]] = {}
        self.geometry_cache = ObservationGeometryCache() if geometry_cache is None else geometry_cache
        for read in records:
            reason = _ineligible(read, collector)
            if reason:
                self.excluded[reason] += 1
                continue
            identity = segment_identity(read)
            self.groups[identity].append(read)
            contig = read.reference_name
            for start, end in read.get_blocks():
                for b in range(start // _RECORD_BIN, (end - 1) // _RECORD_BIN + 1):
                    self.bins[contig, b].append((start, end, identity))
            low, high = self.extent[identity].get(contig, (read.reference_start, read.reference_end))
            self.extent[identity][contig] = (min(low, read.reference_start), max(high, read.reference_end))
        self.placement_groups = None
        self.lineage = ReadLineage(self.groups, header) if lineage is None else lineage
        self.cell_umi = (
            CellUmiEvidence(self.groups, header, sample_id, source,
                            headers_by_library=header.get("headers_by_library"))
            if cell_umi is None else cell_umi
        )
        if prebuilt is not None:
            for identity, observations in prebuilt.items():
                self._register(identity, observations)

    @property
    def admits_soft_clips(self) -> bool:
        """Whether soft-clipped bases are retained in observations built by this store."""
        return admits_soft_clips(self.collector)

    def _register(self, identity, observations):
        self.built[identity] = observations
        geom_ids = self._geom_ids
        geom_id_by_obj = self._geom_id_by_obj
        obs_group_keys = self.obs_group_keys
        for o in observations:
            self.observations[o.key] = o
            pos_id = id(o.positions)
            gid = geom_id_by_obj.get(pos_id)
            if gid is None:
                gid = geom_ids.get(o.positions)
                if gid is None:
                    gid = len(geom_ids)
                    geom_ids[o.positions] = gid
                geom_id_by_obj[pos_id] = gid
            obs_group_keys[o.key] = (o.sequence, gid)
            for i, j, kind in o.breaks:
                self.joins[o.positions[i], o.positions[j]].append((o, i, j, kind))

    def build(self, identity):
        if identity not in self.built:
            self._register(
                identity,
                build_segment_observations(
                    identity,
                    self.groups[identity],
                    self.collector,
                    self.reasons,
                    self.intern,
                    self.geometry_cache,
                ),
            )
        return self.built[identity]

    def observation_runs(self, observation):
        if observation.key not in self.runs:
            if observation.positions not in self.geometry_runs:
                self.geometry_runs[observation.positions] = position_runs(observation.positions)
            self.runs[observation.key] = self.geometry_runs[observation.positions]
        return self.runs[observation.key]

    def _index_placement_groups(self):
        """Bin identical block/extent geometry once, retaining sorted original IDs."""
        blocks = defaultdict(set)
        for (contig, _), entries in self.bins.items():
            for start, end, identity in entries:
                blocks[identity].add((contig, start, end))
        grouped = {}
        placement_groups, intervals_by_contig = [], defaultdict(list)
        self.placement_groups = placement_groups
        for identity, intervals in blocks.items():
            key = tuple(sorted(intervals)), tuple(sorted(self.extent[identity].items()))
            if key not in grouped:
                group_id = len(placement_groups)
                grouped[key] = group_id
                placement_groups.append(([], self.extent[identity]))
                for contig, start, end in intervals:
                    intervals_by_contig[contig].append((start, end, group_id))
            placement_groups[grouped[key]][0].append(identity)
        for members, _ in placement_groups:
            members.sort()
        self.placement_intervals = {contig: np.asarray(intervals, dtype=np.int64).T
                                    for contig, intervals in intervals_by_contig.items()}
        self.placement_counts = np.asarray([len(members) for members, _ in placement_groups], dtype=np.int64)
        self.placement_extents = {}
        self.placement_first_rank = np.empty(len(placement_groups), dtype=np.int64)
        for rank, group in enumerate(sorted(range(len(placement_groups)),
                                             key=lambda g: placement_groups[g][0][0])):
            self.placement_first_rank[group] = rank
        self.bins.clear()


    def overlapping(self, positions, lo, hi):
        """(key, path offset) of observations sharing a placed base in positions[lo:hi].

        Forked branches re-query shared windows; results are memoized.
        """
        return {(o.key, offset) for _, offset, members in self.grouped_overlapping(positions, lo, hi)
                for o in members.values()}

    def grouped_overlapping(self, positions, lo, hi, *, sequence=None):
        window = positions[lo:hi]
        if window not in self.windows:
            runs = position_runs(window)
            self.windows[window] = self.build_overlap_groups(runs, self.overlap_candidates(runs))
        return [(o, lo + offset, members) for o, offset, members in self.windows[window]]

    def build_overlap_groups(self, runs, candidates):
        """Group surviving observations by sequence, placement and window-relative offset."""
        built = self.built
        runs_by_key = self.runs
        obs_group_keys = self.obs_group_keys
        groups = {}
        offsets_by_runs_id: dict[int, tuple[int, ...]] = {}
        single_query_run = len(runs) == 1
        if single_query_run:
            q_start, _, q_contig, q_low, q_high, q_strand = runs[0]
            q_is_plus = q_strand == "+"
        else:
            q_start = q_low = q_high = 0
            q_contig = q_strand = ""
            q_is_plus = False

        for identity in candidates:
            obs_tuple = built.get(identity)
            if obs_tuple is None:
                obs_tuple = self.build(identity)
            for o in obs_tuple:
                o_runs = runs_by_key.get(o.key)
                if o_runs is None:
                    o_runs = self.observation_runs(o)
                runs_id = id(o_runs)
                offsets = offsets_by_runs_id.get(runs_id)
                if offsets is None:
                    if single_query_run:
                        found_offsets = None
                        first_offset = None
                        for other_start, _, other_contig, other_low, other_high, other_strand in o_runs:
                            if (
                                other_strand != q_strand
                                or other_contig != q_contig
                                or other_low >= q_high
                                or q_low >= other_high
                            ):
                                continue
                            if q_is_plus:
                                shared = q_low if q_low > other_low else other_low
                                offset = (q_start + shared - q_low) - (other_start + shared - other_low)
                            else:
                                shared = (q_high if q_high < other_high else other_high) - 1
                                offset = (q_start + q_high - 1 - shared) - (other_start + other_high - 1 - shared)
                            if first_offset is None:
                                first_offset = offset
                            elif offset != first_offset:
                                if found_offsets is None:
                                    found_offsets = {first_offset, offset}
                                else:
                                    found_offsets.add(offset)
                        if first_offset is None:
                            offsets = ()
                        elif found_offsets is None:
                            offsets = (first_offset,)
                        else:
                            offsets = tuple(found_offsets)
                    else:
                        found_offsets = None
                        first_offset = None
                        for q_s, _, q_c, q_l, q_h, q_st in runs:
                            q_p = q_st == "+"
                            for other_start, _, other_contig, other_low, other_high, other_strand in o_runs:
                                if (
                                    other_strand != q_st
                                    or other_contig != q_c
                                    or other_low >= q_h
                                    or q_l >= other_high
                                ):
                                    continue
                                if q_p:
                                    shared = q_l if q_l > other_low else other_low
                                    offset = (q_s + shared - q_l) - (other_start + shared - other_low)
                                else:
                                    shared = (q_h if q_h < other_high else other_high) - 1
                                    offset = (q_s + q_h - 1 - shared) - (other_start + other_high - 1 - shared)
                                if first_offset is None:
                                    first_offset = offset
                                elif offset != first_offset:
                                    if found_offsets is None:
                                        found_offsets = {first_offset, offset}
                                    else:
                                        found_offsets.add(offset)
                        if first_offset is None:
                            offsets = ()
                        elif found_offsets is None:
                            offsets = (first_offset,)
                        else:
                            offsets = tuple(found_offsets)
                    offsets_by_runs_id[runs_id] = offsets
                if not offsets:
                    continue
                o_key = o.key
                comp_key = obs_group_keys[o_key]
                for offset in offsets:
                    gkey = (comp_key, offset)
                    entry = groups.get(gkey)
                    if entry is None:
                        members = ObservationChoices()
                        members[o_key] = o
                        groups[gkey] = (o, offset, members)
                    else:
                        entry[2][o_key] = o
        return list(groups.values())

    def overlap_candidates(self, runs):
        """Rank original segments by placed overlap and reach before any sequence checks."""
        if self.placement_groups is None:
            self._index_placement_groups()
        placement_groups = self.placement_groups
        assert placement_groups is not None
        coverage = np.zeros(len(placement_groups), dtype=np.int64)
        for _, _, contig, low, high, _ in runs:
            blocks = self.placement_intervals.get(contig)
            if blocks is not None:
                starts, ends, groups = blocks
                overlap = np.minimum(ends, high) - np.maximum(starts, low)
                hits = overlap > 0
                # Integer accumulation preserves overlapping alternate blocks;
                # this is exactly the original per-segment coverage score.
                np.add.at(coverage, groups[hits], overlap[hits])
        covered = np.flatnonzero(coverage)
        count = self.placement_counts[covered].sum()
        if count > self.cap:
            # Extenders must overlap the whole window (``min_overlap``): prefer
            # segments covering most of it (e.g. both sides of a junction),
            # then those reaching furthest beyond it.
            self.limited = True
            _, _, contig, _, _, strand = runs[-1]

            if contig not in self.placement_extents:
                infinity = np.iinfo(np.int64).max
                self.placement_extents[contig] = np.asarray(
                    [extent.get(contig, (infinity, -infinity)) for _, extent in placement_groups],
                    dtype=np.int64).T
            lows, highs = self.placement_extents[contig]
            reach = highs if strand == '+' else -lows
            ordered = covered[np.lexsort((-reach[covered], -coverage[covered]))]
            scores, reaches = coverage[ordered], reach[ordered]
            boundaries = np.flatnonzero((scores[1:] != scores[:-1]) | (reaches[1:] != reaches[:-1])) + 1
            candidates = []
            start = 0
            for end in chain(boundaries, [len(ordered)]):
                tied, start = ordered[start:end], end
                remaining = self.cap - len(candidates)
                if len(tied) > remaining:
                    # A group whose smallest ID trails `remaining` other group
                    # minima cannot contribute to the first `remaining` IDs.
                    chosen = np.argpartition(self.placement_first_rank[tied], remaining - 1)[:remaining]
                    tied = tied[chosen]
                candidates.extend(islice(merge(*(placement_groups[g][0] for g in tied)), remaining))
                if len(candidates) == self.cap:
                    break
        else:
            candidates = [identity for g in covered for identity in placement_groups[g][0]]
        return candidates
