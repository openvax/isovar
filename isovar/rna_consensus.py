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

"""Unified read-length-agnostic RNA splice-graph tiling, consensus, and matching (#1111).

Represents 75–300 nt short reads, 5′-truncated ONT direct RNA reads, 3′-truncated
ONT cDNA / PacBio reads, full-length long reads, and mixed short+long pools
through one coordinate/splice-compatible columnar model:

1. Explicit SAM-spec ``CIGAR N`` vs ``D`` evidence via ``RnaObservation.breaks``.
2. Splice-compatible tiling DAG over overlapping exon components (combining
   overlapping partial reads such as A–B + B–C into maximal splice chains while
   never bridging uncovered zero-depth gaps and never fabricating end-to-end
   whole-path witnesses).
3. Unambiguous recruitment of 5′- and 3′-truncated partial sub-chains while
   keeping shared-exon reads honestly ambiguous across incompatible isoforms.
4. Vectorized ``(L, 5)`` columnar voting enforcing at most one independent vote
   per fragment across overlapping mates and alternative placements, plus
   unlinked-site phasing guards that never invent cis-linked chimeras.
5. O(#exons) run-projected compatibility matching via :class:`CandidateMatchIndex`.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import repeat
from typing import Any, Sequence

import numpy as np

from .rna_observation import RnaObservation
from .rna_path_geometry import (
    PathPositions,
    Position,
    merge_intervals,
    position_runs,
    prune_contained_paths,
)

MIN_INTRON_GAP = 20
MAX_INTRA_EXON_DELETION = 500
DEFAULT_TILING_MIN_OVERLAP = 15

IntronSpan = tuple[int, int, tuple[Any, ...]]
PositionRun = tuple[int, int, str, int, int, str]
BreakEntry = tuple[int, int, str]

# Column order 0..4 matches exact tie-breaking order (a != "-", a):
# "-" (False, "-") < "A" < "C" < "G" < "T".
CODE_DEL = 0
CODE_A = 1
CODE_C = 2
CODE_G = 3
CODE_T = 4
CODE_OTHER = 255
CODE_TO_ALLELE = ("-", "A", "C", "G", "T")

_ASCII_TO_CODE = np.full(256, CODE_OTHER, dtype=np.uint8)
_ASCII_TO_CODE[ord("A")] = CODE_A
_ASCII_TO_CODE[ord("C")] = CODE_C
_ASCII_TO_CODE[ord("G")] = CODE_G
_ASCII_TO_CODE[ord("T")] = CODE_T

_CODE_TO_ASCII = np.frombuffer(b"-ACGT", dtype=np.uint8)
_NON_COLLINEAR_TAGS = frozenset(("chimeric", "noncollinear", "deletion"))


def ensure_path_positions(positions: Sequence[Position | None]) -> PathPositions:
    """Return ``positions`` as a :class:`PathPositions`, reusing cached runs when present."""
    return positions if isinstance(positions, PathPositions) else PathPositions(positions)


def count_string_mismatches(a: str, b: str) -> int:
    """Count character mismatches between equal-length ASCII strings."""
    if a == b:
        return 0
    if len(a) < 32:
        return sum(1 for x, y in zip(a, b) if x != y)
    arr_a = np.frombuffer(a.encode("latin1"), dtype=np.uint8)
    arr_b = np.frombuffer(b.encode("latin1"), dtype=np.uint8)
    return int(np.count_nonzero(arr_a != arr_b))


def shared_interval_bases(
    intervals_a: Sequence[tuple[int, int]],
    intervals_b: Sequence[tuple[int, int]],
) -> int:
    """Return the exact number of bases shared by two sorted disjoint interval lists."""
    i = 0
    j = 0
    na = len(intervals_a)
    nb = len(intervals_b)
    shared = 0
    while i < na and j < nb:
        lo_a, hi_a = intervals_a[i]
        lo_b, hi_b = intervals_b[j]
        lo = lo_a if lo_a > lo_b else lo_b
        hi = hi_a if hi_a < hi_b else hi_b
        if lo < hi:
            shared += hi - lo
        if hi_a <= hi_b:
            i += 1
        else:
            j += 1
    return shared


def intervals_contained(
    inner: Sequence[tuple[int, int]],
    outer: Sequence[tuple[int, int]],
) -> bool:
    """Return True if every base in sorted disjoint ``inner`` is covered by ``outer``."""
    j = 0
    no = len(outer)
    for lo_i, hi_i in inner:
        while j < no and outer[j][1] <= lo_i:
            j += 1
        if j >= no or outer[j][0] > lo_i or outer[j][1] < hi_i:
            return False
    return True


@dataclass(frozen=True, slots=True)
class BackboneRun:
    """One contiguous genomic interval occupying ``backbone[b_start:b_end]``."""

    b_start: int
    b_end: int
    contig: str
    low: int
    high: int
    strand: str
    slot: int


@dataclass(frozen=True, slots=True)
class ClusterBackbone:
    """Run-indexed genomic backbone for a splice-compatible observation component."""

    length: int
    runs: tuple[BackboneRun, ...]
    slotted: bool
    run_b_starts: tuple[int, ...]
    runs_by_key: dict[tuple[int, str, str], tuple[tuple[int, ...], tuple[BackboneRun, ...]]]

    def project_run(
        self,
        slot: int,
        contig: str,
        low: int,
        high: int,
        strand: str,
    ) -> tuple[int, int] | None:
        """Project a contiguous genomic run onto ``[b0, b1)`` in O(log #exons)."""
        bucket = self.runs_by_key.get((slot, contig, strand))
        if bucket is None:
            return None
        lows, runs = bucket
        idx = bisect_right(lows, low) - 1
        if idx < 0:
            return None
        run = runs[idx]
        if high > run.high:
            return None
        span = high - low
        if strand == "+":
            b0 = run.b_start + (low - run.low)
        else:
            b0 = run.b_start + (run.high - high)
        return b0, b0 + span

    def position_at(self, b_idx: int) -> Position:
        """Materialize the genomic ``Position`` at backbone offset ``b_idx``."""
        r_idx = bisect_right(self.run_b_starts, b_idx) - 1
        run = self.runs[r_idx]
        offset = b_idx - run.b_start
        base = (run.low + offset) if run.strand == "+" else (run.high - 1 - offset)
        return (run.contig, base, run.strand)


@dataclass(frozen=True, slots=True)
class ProjectedObservation:
    """Compact run-projected observation mapped onto a :class:`ClusterBackbone`."""

    fid: int
    lo: int
    hi: int
    run_slices: tuple[tuple[int, int, int, int], ...]  # (q0, q1, b0, b1)
    run_b_starts: tuple[int, ...]
    monotonic: bool
    seq_codes: np.ndarray  # uint8, shape (len(obs.sequence),)
    qual_weights: np.ndarray | None  # int32, shape (len(obs.sequence),), or None -> constant 20
    extra_bases: tuple[tuple[int, str, int], ...]
    del_spans: tuple[tuple[int, int], ...]
    insertions: dict[int, str]
    gap_bridges: tuple[tuple[int, int], ...]
    cross_bridges: tuple[tuple[int, int], ...]
    sequence: str

    def allele_at(self, b_idx: int) -> str | None:
        """Return observed allele (base or ``"-"``) at backbone offset ``b_idx``, else ``None``."""
        if b_idx < self.lo or b_idx > self.hi:
            return None
        if self.monotonic:
            r_idx = bisect_right(self.run_b_starts, b_idx) - 1
            if r_idx >= 0:
                q0, _q1, b0, b1 = self.run_slices[r_idx]
                if b0 <= b_idx < b1:
                    return self.sequence[q0 + (b_idx - b0)]
        else:
            found: str | None = None
            for q0, _q1, b0, b1 in self.run_slices:
                if b0 <= b_idx < b1:
                    found = self.sequence[q0 + (b_idx - b0)]
            if found is not None:
                return found
        for d0, d1 in self.del_spans:
            if d0 <= b_idx < d1:
                return "-"
        return None

    def has_non_del_base_at(self, b_idx: int) -> bool:
        """Return True if this observation has a placed non-deletion base at ``b_idx``."""
        if b_idx < self.lo or b_idx > self.hi:
            return False
        if self.monotonic:
            r_idx = bisect_right(self.run_b_starts, b_idx) - 1
            if r_idx >= 0:
                _q0, _q1, b0, b1 = self.run_slices[r_idx]
                return b0 <= b_idx < b1
            return False
        return any(b0 <= b_idx < b1 for _q0, _q1, b0, b1 in self.run_slices)


@dataclass(frozen=True, slots=True)
class CandidateMatchIndex:
    """Reusable O(#exons) run index for edit-tolerant candidate matching."""

    runs: tuple[PositionRun, ...]
    runs_by_cs: dict[tuple[str, str], tuple[tuple[int, ...], tuple[int, ...], tuple[PositionRun, ...]]]
    intron_spans: tuple[IntronSpan, ...]
    introns: frozenset[tuple[Any, ...]]
    has_duplicates: bool
    pos_map: dict[Position, int] | None = None

    @classmethod
    def from_positions(
        cls,
        positions: Sequence[Position | None],
        *,
        breaks: Sequence[BreakEntry] = (),
        min_intron_gap: int = MIN_INTRON_GAP,
        intron_spans: Sequence[IntronSpan] | None = None,
        introns: set[tuple[Any, ...]] | frozenset[tuple[Any, ...]] | None = None,
        pos_map: dict[Position, int] | None = None,
    ) -> CandidateMatchIndex:
        """Build a reusable run-based match index from ``positions``."""
        path_pos = ensure_path_positions(positions)
        runs = tuple(position_runs(path_pos))
        grouped: dict[tuple[str, str], list[PositionRun]] = defaultdict(list)
        for run in runs:
            grouped[(run[2], run[5])].append(run)
        runs_by_cs: dict[
            tuple[str, str], tuple[tuple[int, ...], tuple[int, ...], tuple[PositionRun, ...]]
        ] = {}
        has_duplicates = False
        for cs, cs_runs in grouped.items():
            cs_runs.sort(key=lambda r: (r[3], r[4]))
            lows: list[int] = []
            max_highs: list[int] = []
            cur_max = -1
            prev_high = -1
            for run in cs_runs:
                low, high = run[3], run[4]
                if low < prev_high:
                    has_duplicates = True
                if high > prev_high:
                    prev_high = high
                if high > cur_max:
                    cur_max = high
                lows.append(low)
                max_highs.append(cur_max)
            runs_by_cs[cs] = (tuple(lows), tuple(max_highs), tuple(cs_runs))
        spans = (
            observation_intron_spans(path_pos, breaks=breaks, min_intron_gap=min_intron_gap)
            if intron_spans is None
            else tuple(intron_spans)
        )
        intron_set = (
            frozenset(j for _qa, _qb, j in spans) if introns is None else frozenset(introns)
        )
        resolved_pos_map = pos_map
        if has_duplicates and resolved_pos_map is None:
            resolved_pos_map = {p: i for i, p in enumerate(path_pos) if p is not None}
        return cls(
            runs=runs,
            runs_by_cs=runs_by_cs,
            intron_spans=spans,
            introns=intron_set,
            has_duplicates=has_duplicates,
            pos_map=resolved_pos_map,
        )


@dataclass(frozen=True, slots=True)
class SpliceComponent:
    """One coordinate-overlapping cluster of observations sharing an exact splice chain."""

    comp_id: int
    contig: str
    strand: str
    chain: tuple[tuple[Any, ...], ...]
    intron_set: frozenset[tuple[Any, ...]]
    collinear: bool
    observations: tuple[RnaObservation, ...]
    distinct_fragments: int
    g_lo: int
    g_hi: int
    exon_intervals: tuple[tuple[int, int], ...]
    placed_length: int


@dataclass(frozen=True, slots=True)
class TiledSpliceGroup:
    """Maximal splice-compatible component group ready for columnar consensus polishing."""

    contig: str
    strand: str
    chain: tuple[tuple[Any, ...], ...]
    observations: tuple[RnaObservation, ...]
    distinct_fragments: int
    sort_key: tuple[Any, ...]


@dataclass(frozen=True, slots=True)
class PolishedIsoformPath:
    """Consensus path emitted from a splice-compatible haplotype group with fragment support."""

    sequence: str
    positions: PathPositions
    base_support: tuple[int, ...]
    deletion_support: dict[Position, int]
    cluster_fragments: int
    gap_bridge_support: dict[tuple[Position, Position], int] = field(default_factory=dict)


def observation_intron_spans(
    positions: Sequence[Position | None],
    *,
    breaks: Sequence[BreakEntry] = (),
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[IntronSpan, ...]:
    """Return ordered ``(prev_q_last, next_q_first, junction)`` intron/structural spans.

    Follows explicit SAM ``CIGAR N`` vs ``D`` evidence from ``breaks`` when
    present:

    - ``kind == "N"`` is always an intron splice junction.
    - ``kind == "D"`` up to ``MAX_INTRA_EXON_DELETION`` (500 bp) is an
      intra-exon deletion rather than a splice junction, while larger ``D``
      gaps emit a structural ``("deletion", ...)`` span.
    - When ``breaks`` does not specify ``"N"`` or ``"D"`` (for example,
      annotated reference transcript models or synthetic paths without
      explicit breaks), gaps ``>= min_intron_gap`` (default 20 bp) are treated
      as splice junctions.
    """
    runs = position_runs(positions)
    break_kinds = {(i, j): kind for i, j, kind in breaks} if breaks else None
    spans: list[IntronSpan] = []
    for prev_run, next_run in zip(runs, runs[1:]):
        _q0_a, q1_a, contig_a, low_a, high_a, strand_a = prev_run
        q0_b, _q1_b, contig_b, low_b, high_b, strand_b = next_run
        prev_q_last = q1_a - 1
        next_q_first = q0_b
        if (contig_a, strand_a) != (contig_b, strand_b):
            end_a = high_a if strand_a == "+" else low_a
            start_b = low_b if strand_b == "+" else high_b
            spans.append(
                (
                    prev_q_last,
                    next_q_first,
                    ("chimeric", contig_a, end_a, strand_a, contig_b, start_b, strand_b),
                )
            )
            continue

        if strand_a == "+":
            gap = low_b - high_a
            intron_lo, intron_hi = high_a, low_b
        else:
            gap = low_a - high_b
            intron_lo, intron_hi = high_b, low_a

        if gap < 0:
            if strand_a == "+":
                spans.append(
                    (prev_q_last, next_q_first, ("noncollinear", contig_a, high_a, low_b, "+"))
                )
            else:
                spans.append(
                    (prev_q_last, next_q_first, ("noncollinear", contig_a, low_a, high_b, "-"))
                )
            continue

        kind = None if break_kinds is None else break_kinds.get((prev_q_last, next_q_first))
        if kind == "N":
            if gap > 0:
                spans.append((prev_q_last, next_q_first, (contig_a, intron_lo, intron_hi, strand_a)))
        elif kind == "D":
            if gap > MAX_INTRA_EXON_DELETION:
                spans.append(
                    (
                        prev_q_last,
                        next_q_first,
                        ("deletion", contig_a, intron_lo, intron_hi, strand_a),
                    )
                )
        elif gap >= min_intron_gap:
            spans.append((prev_q_last, next_q_first, (contig_a, intron_lo, intron_hi, strand_a)))
    return tuple(spans)


def observation_splice_chain(
    positions: Sequence[Position | None],
    *,
    breaks: Sequence[BreakEntry] = (),
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[tuple[Any, ...], ...]:
    """Return the ordered intron / structural junction chain of ``positions``."""
    return tuple(
        junction
        for _qa, _qb, junction in observation_intron_spans(
            positions, breaks=breaks, min_intron_gap=min_intron_gap
        )
    )


def observation_contig_strand(positions: Sequence[Position | None]) -> tuple[str, str] | None:
    """Return ``(contig, strand)`` of the first placed coordinate in ``positions``."""
    runs = position_runs(positions)
    if not runs:
        return None
    return runs[0][2], runs[0][5]


def split_overlapping_components(
    cluster_obs: Sequence[RnaObservation],
) -> list[list[RnaObservation]]:
    """Partition observations sharing a splice chain into coordinate-overlapping components.

    Uses an O(#runs log #runs) interval sweep over cached ``position_runs`` so
    disjoint read piles never bridge across uncovered zero-depth gaps.
    """
    n = len(cluster_obs)
    if n <= 1:
        return [list(cluster_obs)] if n == 1 else []

    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    by_cs: dict[tuple[str, str], list[tuple[int, int, int]]] = defaultdict(list)
    for idx, obs in enumerate(cluster_obs):
        for _q0, _q1, contig, low, high, strand in position_runs(obs.positions):
            by_cs[(contig, strand)].append((low, high, idx))

    for intervals in by_cs.values():
        intervals.sort()
        active_high = -1
        active_owner = -1
        for low, high, idx in intervals:
            if low < active_high:
                union(active_owner, idx)
                if high > active_high:
                    active_high = high
                    active_owner = idx
            else:
                active_high = high
                active_owner = idx

    grouped: dict[int, list[RnaObservation]] = defaultdict(list)
    for idx, obs in enumerate(cluster_obs):
        grouped[find(idx)].append(obs)
    return list(grouped.values())


def are_splice_compatible(
    chain_a: Sequence[tuple[Any, ...]],
    introns_a: frozenset[tuple[Any, ...]],
    g_lo_a: int,
    g_hi_a: int,
    chain_b: Sequence[tuple[Any, ...]],
    introns_b: frozenset[tuple[Any, ...]],
    g_lo_b: int,
    g_hi_b: int,
) -> bool:
    """Check mutual collinear splice compatibility over the shared genomic span.

    Every intron of ``A`` overlapping ``[g_lo_b, g_hi_b)`` must appear in
    ``introns_b``, and symmetrically every intron of ``B`` overlapping
    ``[g_lo_a, g_hi_a)`` must appear in ``introns_a``. Intron retention,
    exon skipping, and alternative 5′/3′ splice sites fail this test cleanly.
    """
    for j in chain_a:
        if j[1] < g_hi_b and j[2] > g_lo_b and j not in introns_b:
            return False
    for j in chain_b:
        if j[1] < g_hi_a and j[2] > g_lo_a and j not in introns_a:
            return False
    return True


def _order_collinear_chain(
    introns: set[tuple[Any, ...]] | frozenset[tuple[Any, ...]],
    strand: str,
) -> tuple[tuple[Any, ...], ...]:
    """Order collinear intron tuples ``(contig, lo, hi, strand)`` in transcript orientation."""
    if strand == "+":
        return tuple(sorted(introns, key=lambda j: (j[1], j[2])))
    return tuple(sorted(introns, key=lambda j: (-j[2], -j[1])))


def tile_splice_components(
    observations: Sequence[RnaObservation],
    *,
    min_overlap: int = DEFAULT_TILING_MIN_OVERLAP,
    min_intron_gap: int = MIN_INTRON_GAP,
    max_tiled_groups: int = 1024,
    notes: set[str] | None = None,
) -> list[TiledSpliceGroup]:
    """Build maximal splice-compatible tiled groups and recruit partial sub-chains.

    Parameters
    ----------
    observations : sequence of RnaObservation
        Target-oriented read observations of any length (75 bp to 20 kb+).
    min_overlap : int, optional
        Minimum shared exonic bases required to tile two distinct overlapping
        splice components into a longer chain (clipped by the shorter
        component's placed length; never bridges zero-depth gaps).
    min_intron_gap : int, optional
        Minimum unannotated gap treated as an intron when ``obs.breaks`` does
        not supply explicit SAM ``N``/``D`` labels (default 20).
    max_tiled_groups : int, optional
        Upper bound on enumerated maximal tiled paths per ``(contig, strand)``
        partition to prevent combinatorial blowup at complex loci.
    notes : set of str, optional
        Receives ``"path_limit"`` if the tiling budget is hit.

    Returns
    -------
    list of TiledSpliceGroup
        Ranked maximal splice-compatible observation groups ready for
        consensus polishing and haplotype phasing.
    """
    by_chain: dict[tuple[Any, ...], list[RnaObservation]] = defaultdict(list)
    for obs in observations:
        cs = observation_contig_strand(obs.positions)
        if cs is None:
            continue
        chain = observation_splice_chain(
            obs.positions, breaks=obs.breaks, min_intron_gap=min_intron_gap
        )
        by_chain[(cs[0], cs[1], chain)].append(obs)

    collinear_by_cs: dict[tuple[str, str], list[SpliceComponent]] = defaultdict(list)
    standalone_groups: list[TiledSpliceGroup] = []
    comp_id_counter = 0

    for (contig, strand, chain), chain_obs in by_chain.items():
        collinear = not any(j and j[0] in _NON_COLLINEAR_TAGS for j in chain)
        intron_set = frozenset(chain)
        for comp_idx, comp_obs in enumerate(split_overlapping_components(chain_obs)):
            distinct_frags = len({o.identity[:2] for o in comp_obs})
            if not collinear:
                standalone_groups.append(
                    TiledSpliceGroup(
                        contig=contig,
                        strand=strand,
                        chain=chain,
                        observations=tuple(comp_obs),
                        distinct_fragments=distinct_frags,
                        sort_key=(contig, strand, chain, comp_idx),
                    )
                )
                continue
            raw_intervals: list[tuple[int, int]] = []
            for o in comp_obs:
                for _q0, _q1, _c, low, high, _s in position_runs(o.positions):
                    raw_intervals.append((low, high))
            exons = tuple(merge_intervals(raw_intervals))
            if not exons:
                continue
            g_lo = exons[0][0]
            g_hi = exons[-1][1]
            placed_len = sum(hi - lo for lo, hi in exons)
            collinear_by_cs[(contig, strand)].append(
                SpliceComponent(
                    comp_id=comp_id_counter,
                    contig=contig,
                    strand=strand,
                    chain=chain,
                    intron_set=intron_set,
                    collinear=True,
                    observations=tuple(comp_obs),
                    distinct_fragments=distinct_frags,
                    g_lo=g_lo,
                    g_hi=g_hi,
                    exon_intervals=exons,
                    placed_length=placed_len,
                )
            )
            comp_id_counter += 1

    tiled_groups: list[TiledSpliceGroup] = list(standalone_groups)

    for (contig, strand), comps in collinear_by_cs.items():
        if len(comps) == 1:
            c = comps[0]
            tiled_groups.append(
                TiledSpliceGroup(
                    contig=contig,
                    strand=strand,
                    chain=c.chain,
                    observations=c.observations,
                    distinct_fragments=c.distinct_fragments,
                    sort_key=(contig, strand, c.chain, c.g_lo, c.g_hi),
                )
            )
            continue

        # Order components in transcript direction so edges form a strict DAG.
        if strand == "+":
            comps.sort(key=lambda c: (c.g_lo, c.g_hi, c.comp_id))
        else:
            comps.sort(key=lambda c: (-c.g_hi, -c.g_lo, c.comp_id))

        n = len(comps)
        adj: list[list[int]] = [[] for _ in range(n)]
        in_degree = [0] * n

        for i in range(n):
            u = comps[i]
            for j in range(i + 1, n):
                v = comps[j]
                if strand == "+":
                    if v.g_lo >= u.g_hi:
                        break  # Sorted by g_lo; no later component can overlap u.
                    if not (u.g_lo < v.g_lo and u.g_hi < v.g_hi):
                        continue
                else:
                    if v.g_hi <= u.g_lo:
                        break  # Sorted by descending g_hi; no later component can overlap u.
                    if not (u.g_hi > v.g_hi and u.g_lo > v.g_lo):
                        continue
                if not are_splice_compatible(
                    u.chain, u.intron_set, u.g_lo, u.g_hi,
                    v.chain, v.intron_set, v.g_lo, v.g_hi,
                ):
                    continue
                need = max(1, min(min_overlap, u.placed_length, v.placed_length))
                if shared_interval_bases(u.exon_intervals, v.exon_intervals) >= need:
                    adj[i].append(j)

        # Lossless transitive reduction: if u -> w and w -> v, then u -> v is
        # redundant because w lies strictly inside [u, v] and shares u | v introns.
        reachable: list[set[int]] = [set() for _ in range(n)]
        for i in range(n - 1, -1, -1):
            rset: set[int] = set()
            for nxt in adj[i]:
                rset.add(nxt)
                rset.update(reachable[nxt])
            reachable[i] = rset

        reduced_adj: list[list[int]] = [[] for _ in range(n)]
        for i in range(n):
            via_mid: set[int] = set()
            for nxt in adj[i]:
                via_mid.update(reachable[nxt])
            for nxt in adj[i]:
                if nxt not in via_mid:
                    reduced_adj[i].append(nxt)
                    in_degree[nxt] += 1

        # Enumerate maximal DAG paths from sources, deduplicating by (chain, g_lo, g_hi).
        raw_structures: dict[
            tuple[tuple[Any, ...], int, int],
            tuple[tuple[tuple[Any, ...], ...], frozenset[tuple[Any, ...]], int, int, tuple[tuple[int, int], ...], set[int]],
        ] = {}
        hit_limit = False

        def _record_path(node_ids: list[int]) -> None:
            nonlocal hit_limit
            union_introns: set[tuple[Any, ...]] = set()
            all_exons: list[tuple[int, int]] = []
            for nid in node_ids:
                c = comps[nid]
                union_introns.update(c.intron_set)
                all_exons.extend(c.exon_intervals)
            merged_exons = tuple(merge_intervals(all_exons))
            g_lo = merged_exons[0][0]
            g_hi = merged_exons[-1][1]
            ordered_chain = _order_collinear_chain(union_introns, strand)
            key = (ordered_chain, g_lo, g_hi)
            prev = raw_structures.get(key)
            if prev is not None:
                prev[5].update(node_ids)
                return
            if len(raw_structures) >= max_tiled_groups:
                hit_limit = True
                return
            raw_structures[key] = (
                ordered_chain,
                frozenset(union_introns),
                g_lo,
                g_hi,
                merged_exons,
                set(node_ids),
            )

        for start in range(n):
            if in_degree[start] != 0:
                continue
            if hit_limit:
                break
            c0 = comps[start]
            stack: list[tuple[list[int], set[tuple[Any, ...]], int, int]] = [
                ([start], set(c0.intron_set), c0.g_lo, c0.g_hi)
            ]
            while stack:
                if hit_limit:
                    break
                path_ids, p_introns, p_lo, p_hi = stack.pop()
                last = path_ids[-1]
                extended = False
                for nxt in reduced_adj[last]:
                    v = comps[nxt]
                    p_frozen = frozenset(p_introns)
                    if are_splice_compatible(
                        tuple(p_introns), p_frozen, p_lo, p_hi,
                        v.chain, v.intron_set, v.g_lo, v.g_hi,
                    ):
                        extended = True
                        stack.append(
                            (
                                path_ids + [nxt],
                                p_introns | v.intron_set,
                                p_lo if p_lo < v.g_lo else v.g_lo,
                                p_hi if p_hi > v.g_hi else v.g_hi,
                            )
                        )
                if not extended:
                    _record_path(path_ids)

        if hit_limit and notes is not None:
            notes.add("path_limit")

        # Subsume strictly contained splice structures (e.g. 5′- or 3′-truncated
        # sub-chains whose span and exons lie wholly inside a compatible super-chain).
        struct_list = list(raw_structures.values())
        struct_placed = [sum(hi - lo for lo, hi in s[4]) for s in struct_list]
        maximal_structs = []
        for idx_a, s_a in enumerate(struct_list):
            chain_a, introns_a, lo_a, hi_a, exons_a, _nodes_a = s_a
            placed_a = struct_placed[idx_a]
            subsumed = False
            for idx_b, s_b in enumerate(struct_list):
                if idx_a == idx_b:
                    continue
                chain_b, introns_b, lo_b, hi_b, exons_b, _nodes_b = s_b
                if lo_b > lo_a or hi_b < hi_a:
                    continue
                if struct_placed[idx_b] <= placed_a and len(chain_b) <= len(chain_a):
                    continue
                if not introns_a.issubset(introns_b):
                    continue
                if not are_splice_compatible(
                    chain_a, introns_a, lo_a, hi_a,
                    chain_b, introns_b, lo_b, hi_b,
                ):
                    continue
                if intervals_contained(exons_a, exons_b):
                    subsumed = True
                    break
            if not subsumed:
                maximal_structs.append(s_a)

        # Recruit each exact component into compatible maximal structures:
        # - Required core nodes of a tiled structure always join their structure(s).
        # - Unambiguous sub-chains (compatible with exactly 1 maximal structure) are
        #   recruited directly into that structure to boost polishing depth.
        # - Ambiguous non-core partial reads (compatible with >= 2 maximal structures)
        #   remain standalone so shared-exon reads stay ambiguous in support and
        #   unlinked partial alleles are never cloned onto multiple isoforms.
        recruited_nodes: list[set[int]] = [set(s[5]) for s in maximal_structs]
        ambiguous_partials: list[int] = []

        for cid_idx, comp in enumerate(comps):
            core_targets = [
                m_idx for m_idx, s in enumerate(maximal_structs) if cid_idx in s[5]
            ]
            if core_targets:
                continue
            compat_targets = [
                m_idx
                for m_idx, (m_chain, m_introns, m_lo, m_hi, m_exons, _m_nodes) in enumerate(
                    maximal_structs
                )
                if m_lo < comp.g_hi
                and comp.g_lo < m_hi
                and are_splice_compatible(
                    comp.chain, comp.intron_set, comp.g_lo, comp.g_hi,
                    m_chain, m_introns, m_lo, m_hi,
                )
                and shared_interval_bases(comp.exon_intervals, m_exons) >= 1
            ]
            if len(compat_targets) == 1:
                recruited_nodes[compat_targets[0]].add(cid_idx)
            else:
                ambiguous_partials.append(cid_idx)

        for m_idx, (m_chain, _m_introns, m_lo, m_hi, _m_exons, _core) in enumerate(maximal_structs):
            obs_list: list[RnaObservation] = []
            seen_keys: set[str] = set()
            for nid in sorted(recruited_nodes[m_idx]):
                for o in comps[nid].observations:
                    if o.key not in seen_keys:
                        seen_keys.add(o.key)
                        obs_list.append(o)
            distinct_frags = len({o.identity[:2] for o in obs_list})
            tiled_groups.append(
                TiledSpliceGroup(
                    contig=contig,
                    strand=strand,
                    chain=m_chain,
                    observations=tuple(obs_list),
                    distinct_fragments=distinct_frags,
                    sort_key=(contig, strand, m_chain, m_lo, m_hi),
                )
            )

        for cid_idx in ambiguous_partials:
            comp = comps[cid_idx]
            tiled_groups.append(
                TiledSpliceGroup(
                    contig=contig,
                    strand=strand,
                    chain=comp.chain,
                    observations=comp.observations,
                    distinct_fragments=comp.distinct_fragments,
                    sort_key=(contig, strand, comp.chain, comp.g_lo, comp.g_hi),
                )
            )

    tiled_groups.sort(key=lambda g: (-g.distinct_fragments, g.sort_key))
    return tiled_groups


def _append_merged_slot_runs(
    slot: int,
    intervals_by_cs: dict[tuple[str, str], list[tuple[int, int]]],
    sort_strand: str,
    backbone_runs: list[BackboneRun],
    runs_by_key: dict[tuple[int, str, str], list[BackboneRun]],
    cursor: int,
) -> int:
    """Merge intervals per ``(contig, strand)`` and append ordered ``BackboneRun``s."""
    merged_runs: list[tuple[str, int, int, str]] = []
    for (contig, strand), intervals in intervals_by_cs.items():
        for low, high in merge_intervals(intervals):
            merged_runs.append((contig, low, high, strand))
    if sort_strand == "+":
        merged_runs.sort(key=lambda r: (r[0], r[1], r[3]))
    else:
        merged_runs.sort(key=lambda r: (r[0], -r[2], r[3]))

    for contig, low, high, strand in merged_runs:
        span = high - low
        run = BackboneRun(
            b_start=cursor,
            b_end=cursor + span,
            contig=contig,
            low=low,
            high=high,
            strand=strand,
            slot=slot,
        )
        backbone_runs.append(run)
        runs_by_key[(slot, contig, strand)].append(run)
        cursor += span
    return cursor


def build_cluster_backbone(
    cluster_obs: Sequence[RnaObservation],
    chain: tuple[tuple[Any, ...], ...],
    primary_strand: str,
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> ClusterBackbone:
    """Build a run-indexed genomic backbone respecting chimeric/inverted segment order."""
    needs_slots = any(j and j[0] in _NON_COLLINEAR_TAGS for j in chain)
    backbone_runs: list[BackboneRun] = []
    runs_by_key_lists: dict[tuple[int, str, str], list[BackboneRun]] = defaultdict(list)
    cursor = 0

    if not needs_slots:
        intervals_by_cs: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
        for obs in cluster_obs:
            for _q0, _q1, contig, low, high, strand in position_runs(obs.positions):
                intervals_by_cs[(contig, strand)].append((low, high))
        cursor = _append_merged_slot_runs(
            0, intervals_by_cs, primary_strand, backbone_runs, runs_by_key_lists, cursor
        )
    else:
        n_slots = len(chain) + 1
        slot_intervals: list[dict[tuple[str, str], list[tuple[int, int]]]] = [
            defaultdict(list) for _ in range(n_slots)
        ]
        slot_strands: list[str | None] = [None] * n_slots
        for obs in cluster_obs:
            spans = observation_intron_spans(
                obs.positions, breaks=obs.breaks, min_intron_gap=min_intron_gap
            )
            obs_runs = position_runs(obs.positions)
            slot = 0
            span_idx = 0
            n_spans = len(spans)
            for q0, _q1, contig, low, high, strand in obs_runs:
                while span_idx < n_spans and q0 >= spans[span_idx][1]:
                    slot += 1
                    span_idx += 1
                if slot < n_slots:
                    slot_intervals[slot][(contig, strand)].append((low, high))
                    if slot_strands[slot] is None:
                        slot_strands[slot] = strand
        for slot, intervals_by_cs in enumerate(slot_intervals):
            if not intervals_by_cs:
                continue
            sort_strand = slot_strands[slot] or primary_strand
            cursor = _append_merged_slot_runs(
                slot, intervals_by_cs, sort_strand, backbone_runs, runs_by_key_lists, cursor
            )

    indexed_by_key: dict[tuple[int, str, str], tuple[tuple[int, ...], tuple[BackboneRun, ...]]] = {}
    for key, rlist in runs_by_key_lists.items():
        rlist.sort(key=lambda r: r.low)
        indexed_by_key[key] = (tuple(r.low for r in rlist), tuple(rlist))

    runs_tuple = tuple(backbone_runs)
    return ClusterBackbone(
        length=cursor,
        runs=runs_tuple,
        slotted=needs_slots,
        run_b_starts=tuple(r.b_start for r in runs_tuple),
        runs_by_key=indexed_by_key,
    )


def encode_qualities(qualities: tuple[Any, ...], length: int) -> np.ndarray | None:
    """Encode per-base Phred qualities as an ``int32`` array clamped to ``>= 1``, or ``None`` if absent."""
    if not qualities:
        return None
    if len(qualities) >= length:
        try:
            arr = np.asarray(qualities[:length], dtype=np.int32)
            np.maximum(arr, 1, out=arr)
            return arr
        except (TypeError, ValueError):
            pass
    out = np.full(length, 20, dtype=np.int32)
    limit = min(length, len(qualities))
    for i in range(limit):
        q = qualities[i]
        if q is not None:
            v = int(q)
            out[i] = v if v >= 1 else 1
    return out


def _subtract_intervals(
    lo: int, hi: int, blocked: Sequence[tuple[int, int]]
) -> list[tuple[int, int]]:
    """Return half-open sub-intervals of ``[lo, hi)`` not covered by sorted ``blocked`` spans."""
    result: list[tuple[int, int]] = []
    cursor = lo
    for b0, b1 in blocked:
        if b1 <= cursor:
            continue
        if b0 >= hi:
            break
        if b0 > cursor:
            result.append((cursor, b0))
        if b1 > cursor:
            cursor = b1
    if cursor < hi:
        result.append((cursor, hi))
    return result


def project_observation(
    obs: RnaObservation,
    fid: int,
    backbone: ClusterBackbone,
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> ProjectedObservation | None:
    """Project an ``RnaObservation`` onto ``backbone`` in O(#exons), honoring SAM ``N`` vs ``D`` breaks."""
    obs_runs = position_runs(obs.positions)
    if not obs_runs:
        return None

    spans = (
        observation_intron_spans(obs.positions, breaks=obs.breaks, min_intron_gap=min_intron_gap)
        if backbone.slotted
        else ()
    )
    break_kinds = {(i, j): kind for i, j, kind in obs.breaks} if obs.breaks else None
    slot = 0
    span_idx = 0
    n_spans = len(spans)

    projected: list[tuple[int, int, int, int, str, int, int, str]] = []
    for q0, q1, contig, low, high, strand in obs_runs:
        if backbone.slotted:
            while span_idx < n_spans and q0 >= spans[span_idx][1]:
                slot += 1
                span_idx += 1
        mapped = backbone.project_run(slot, contig, low, high, strand)
        if mapped is None:
            continue
        b0, b1 = mapped
        projected.append((q0, q1, b0, b1, contig, low, high, strand))

    if not projected:
        return None

    seq = obs.sequence
    seq_codes = _ASCII_TO_CODE[np.frombuffer(seq.encode("latin1"), dtype=np.uint8)]
    qual_weights = encode_qualities(obs.qualities, len(seq))

    run_slices: list[tuple[int, int, int, int]] = []
    min_idx = projected[0][2]
    max_idx = projected[0][3] - 1
    monotonic = True
    prev_b1 = -1
    extra_bases: list[tuple[int, str, int]] = []
    has_any_other = bool(np.any(seq_codes == CODE_OTHER))

    for q0, q1, b0, b1, _c, _lo, _hi, _s in projected:
        run_slices.append((q0, q1, b0, b1))
        if b0 < min_idx:
            min_idx = b0
        if b1 - 1 > max_idx:
            max_idx = b1 - 1
        if b0 < prev_b1:
            monotonic = False
        prev_b1 = b1
        if has_any_other:
            other_rel = np.flatnonzero(seq_codes[q0:q1] == CODE_OTHER)
            for rel in other_rel:
                q_pos = q0 + int(rel)
                w = 20 if qual_weights is None else int(qual_weights[q_pos])
                extra_bases.append((b0 + int(rel), seq[q_pos], w))

    covered_sorted = (
        None if monotonic else merge_intervals((b0, b1) for _q0, _q1, b0, b1 in run_slices)
    )

    insertions: dict[int, str] = {}
    gap_bridges: list[tuple[int, int]] = []
    cross_bridges: list[tuple[int, int]] = []
    del_spans: list[tuple[int, int]] = []

    for prev_r, next_r in zip(projected, projected[1:]):
        _q0_a, q1_a, _b0_a, b1_a, c_a, lo_a, hi_a, s_a = prev_r
        q0_b, _q1_b, b0_b, _b1_b, c_b, lo_b, hi_b, s_b = next_r
        q_a = q1_a - 1
        idx_a = b1_a - 1
        q_b = q0_b
        idx_b = b0_b
        if idx_b <= idx_a:
            continue
        cross_bridges.append((idx_a, idx_b))
        if q_b > q_a + 1:
            insertions[idx_a] = seq[q_a + 1 : q_b]
        if c_a != c_b or s_a != s_b:
            continue
        genomic_gap = (lo_b - hi_a) if s_a == "+" else (lo_a - hi_b)
        if genomic_gap < 0:
            continue
        kind = None if break_kinds is None else break_kinds.get((q_a, q_b))
        if kind == "N":
            continue
        if kind == "D":
            if genomic_gap > MAX_INTRA_EXON_DELETION:
                continue
        elif genomic_gap >= min_intron_gap:
            continue
        if genomic_gap > 0:
            gap_bridges.append((idx_a, idx_b))
        if idx_b > idx_a + 1:
            if covered_sorted is None:
                del_spans.append((idx_a + 1, idx_b))
            else:
                del_spans.extend(_subtract_intervals(idx_a + 1, idx_b, covered_sorted))

    return ProjectedObservation(
        fid=fid,
        lo=min_idx,
        hi=max_idx,
        run_slices=tuple(run_slices),
        run_b_starts=tuple(r[2] for r in run_slices),
        monotonic=monotonic,
        seq_codes=seq_codes,
        qual_weights=qual_weights,
        extra_bases=tuple(extra_bases),
        del_spans=tuple(del_spans),
        insertions=insertions,
        gap_bridges=tuple(gap_bridges),
        cross_bridges=tuple(cross_bridges),
        sequence=seq,
    )


@dataclass(slots=True)
class ColumnarVotes:
    """Vectorized per-position fragment counts, quality sums, and sparse indels."""

    counts: np.ndarray  # int32, shape (L, 5)
    quals: np.ndarray  # int64, shape (L, 5)
    covering: np.ndarray  # int32, shape (L,)
    non_del_covering: np.ndarray  # int32, shape (L,)
    bridge_diff: np.ndarray  # int32, shape (L + 1,)
    ins_frags: dict[int, dict[str, set[int]]]
    gap_frags: dict[tuple[int, int], set[int]]
    extra_frags: dict[int, dict[str, set[int]]]
    extra_quals: dict[int, Counter[str]]


def _expand_runs(
    run_slices: Sequence[tuple[int, int, int, int]],
) -> tuple[np.ndarray, np.ndarray]:
    """Expand ``(q0, q1, b0, b1)`` run slices into flat ``(q_idx, b_idx)`` arrays in C."""
    if len(run_slices) == 1:
        q0, q1, b0, b1 = run_slices[0]
        return np.arange(q0, q1, dtype=np.intp), np.arange(b0, b1, dtype=np.intp)
    arr = np.asarray(run_slices, dtype=np.intp)
    q_starts = arr[:, 0]
    b_starts = arr[:, 2]
    lens = arr[:, 1] - q_starts
    ends = np.cumsum(lens)
    total = int(ends[-1])
    base = np.arange(total, dtype=np.intp)
    starts_in_flat = ends - lens
    q_idx = base + np.repeat(q_starts - starts_in_flat, lens)
    b_idx = base + np.repeat(b_starts - starts_in_flat, lens)
    return q_idx, b_idx


def _expand_spans(spans: Sequence[tuple[int, int]]) -> np.ndarray:
    """Expand half-open ``(d0, d1)`` spans into one flat ``intp`` index array in C."""
    if len(spans) == 1:
        d0, d1 = spans[0]
        return np.arange(d0, d1, dtype=np.intp)
    arr = np.asarray(spans, dtype=np.intp)
    d_starts = arr[:, 0]
    lens = arr[:, 1] - d_starts
    ends = np.cumsum(lens)
    total = int(ends[-1])
    base = np.arange(total, dtype=np.intp)
    return base + np.repeat(d_starts - (ends - lens), lens)


def accumulate_cluster_votes(
    members: Sequence[ProjectedObservation],
    backbone_len: int,
    *,
    need_bridges: bool = False,
    need_gaps: bool = False,
) -> ColumnarVotes:
    """Accumulate per-fragment votes and Phred weights into ``(L, 5)`` NumPy arrays.

    Enforces strict per-fragment independence: overlapping paired-end mates or
    alternative placements belonging to the same fragment contribute at most
    one allele vote and one (maximum) quality weight per backbone position.
    When two observations of the same fragment disagree at a site, the higher-
    quality call wins; exact quality ties cast zero votes at that site.
    """
    counts = np.zeros((backbone_len, 5), dtype=np.int32)
    quals = np.zeros((backbone_len, 5), dtype=np.int64)
    covering = np.zeros(backbone_len, dtype=np.int32)
    non_del_covering = np.zeros(backbone_len, dtype=np.int32)
    bridge_diff = (
        np.zeros(backbone_len + 1, dtype=np.int32)
        if need_bridges
        else np.empty(0, dtype=np.int32)
    )
    ins_frags: dict[int, dict[str, set[int]]] = {}
    gap_frags: dict[tuple[int, int], set[int]] = {}
    extra_frags: dict[int, dict[str, set[int]]] = {}
    extra_quals: dict[int, Counter[str]] = {}

    frag_obs_count = Counter(m.fid for m in members)
    multi_by_fid: dict[int, list[ProjectedObservation]] = defaultdict(list)

    flat_len = backbone_len * 5
    key_chunks: list[np.ndarray] = []
    qual_chunks: list[np.ndarray] = []
    extra_cov_chunks: list[np.ndarray] = []
    buffered_bases = 0
    bridge_inc: list[int] = []
    bridge_dec: list[int] = []

    def _flush_chunks() -> None:
        nonlocal buffered_bases
        if not key_chunks:
            return
        all_keys = key_chunks[0] if len(key_chunks) == 1 else np.concatenate(key_chunks)
        all_quals = qual_chunks[0] if len(qual_chunks) == 1 else np.concatenate(qual_chunks)
        u_counts = (
            np.bincount(all_keys, minlength=flat_len).astype(np.int32).reshape(backbone_len, 5)
        )
        u_quals = (
            np.bincount(all_keys, weights=all_quals, minlength=flat_len)
            .astype(np.int64)
            .reshape(backbone_len, 5)
        )
        counts[...] += u_counts
        quals[...] += u_quals
        non_del_u = u_counts[:, 1:5].sum(axis=1, dtype=np.int32)
        non_del_covering[...] += non_del_u
        covering[...] += non_del_u + u_counts[:, 0]
        key_chunks.clear()
        qual_chunks.clear()
        buffered_bases = 0

    def _record_extra(b_pos: int, ch: str, w: int, fid_val: int) -> None:
        emap = extra_frags.get(b_pos)
        if emap is None:
            extra_frags[b_pos] = {ch: {fid_val}}
        else:
            fset = emap.get(ch)
            if fset is None:
                emap[ch] = {fid_val}
            else:
                fset.add(fid_val)
        eq = extra_quals.get(b_pos)
        if eq is None:
            extra_quals[b_pos] = Counter({ch: w})
        else:
            eq[ch] += w

    for m in members:
        fid = m.fid
        if m.insertions:
            for idx, ins_seq in m.insertions.items():
                imap = ins_frags.get(idx)
                if imap is None:
                    ins_frags[idx] = {ins_seq: {fid}}
                else:
                    fset = imap.get(ins_seq)
                    if fset is None:
                        imap[ins_seq] = {fid}
                    else:
                        fset.add(fid)
        if need_gaps and m.gap_bridges:
            for pair in m.gap_bridges:
                gset = gap_frags.get(pair)
                if gset is None:
                    gap_frags[pair] = {fid}
                else:
                    gset.add(fid)
        if need_bridges:
            for _q0, _q1, b0, b1 in m.run_slices:
                if b1 - b0 > 1:
                    bridge_inc.append(b0)
                    bridge_dec.append(b1 - 1)
            for idx_a, idx_b in m.cross_bridges:
                bridge_inc.append(idx_a)
                bridge_dec.append(idx_b)

        if frag_obs_count[fid] > 1 or not m.monotonic:
            multi_by_fid[fid].append(m)
            continue

        q_idx, b_idx = _expand_runs(m.run_slices)
        c = m.seq_codes[q_idx]
        qw = m.qual_weights
        if m.extra_bases:
            valid = c != CODE_OTHER
            extra_cov_chunks.append(b_idx[~valid])
            q_idx, b_idx, c = q_idx[valid], b_idx[valid], c[valid]
            for b_pos, ch, w in m.extra_bases:
                _record_extra(b_pos, ch, w, fid)
        key_chunks.append(b_idx * 5 + c)
        qual_chunks.append(
            np.full(b_idx.size, 20, dtype=np.int32) if qw is None else qw[q_idx]
        )
        buffered_bases += b_idx.size
        if m.del_spans:
            d_idx = _expand_spans(m.del_spans)
            key_chunks.append(d_idx * 5)
            qual_chunks.append(np.full(d_idx.size, 10, dtype=np.int32))
            buffered_bases += d_idx.size
        if buffered_bases >= 65536:
            _flush_chunks()

    if need_bridges and bridge_inc:
        np.add.at(bridge_diff, np.asarray(bridge_inc, dtype=np.intp), 1)
        np.add.at(bridge_diff, np.asarray(bridge_dec, dtype=np.intp), -1)

    _flush_chunks()
    if extra_cov_chunks:
        all_ext = (
            extra_cov_chunks[0]
            if len(extra_cov_chunks) == 1
            else np.concatenate(extra_cov_chunks)
        )
        ext_counts = np.bincount(all_ext, minlength=backbone_len).astype(np.int32)
        covering += ext_counts
        non_del_covering += ext_counts

    # Multi-observation fragments (overlapping mates or alternative placements):
    # each fragment contributes at most ONE allele vote and ONE max quality weight per site.
    for fid, f_members in multi_by_fid.items():
        f_lo = min(m.lo for m in f_members)
        f_hi = max(m.hi for m in f_members) + 1
        span = f_hi - f_lo
        frag_qual = np.zeros((span, 5), dtype=np.int32)
        frag_extra: dict[int, dict[str, int]] = {}
        for m in f_members:
            codes = m.seq_codes
            qw = m.qual_weights
            if m.monotonic:
                q_idx, b_idx = _expand_runs(m.run_slices)
                c = codes[q_idx]
                if m.extra_bases:
                    valid = c != CODE_OTHER
                    q_idx, b_idx, c = q_idx[valid], b_idx[valid], c[valid]
                    for b_pos, ch, w in m.extra_bases:
                        ed = frag_extra.setdefault(b_pos, {})
                        if w > ed.get(ch, 0):
                            ed[ch] = w
                q_vals = np.full(b_idx.size, 20, dtype=np.int32) if qw is None else qw[q_idx]
                rel = b_idx - f_lo
                np.maximum.at(frag_qual, (rel, c), q_vals)
            else:
                obs_bmap: dict[int, tuple[int, str, int]] = {}
                for q0, q1, b0, b1 in m.run_slices:
                    for k in range(q1 - q0):
                        q_pos = q0 + k
                        b_pos = b0 + k
                        w = 20 if qw is None else int(qw[q_pos])
                        obs_bmap[b_pos] = (int(codes[q_pos]), m.sequence[q_pos], w)
                for b_pos, (code, ch, w) in obs_bmap.items():
                    if code != CODE_OTHER:
                        rel_i = b_pos - f_lo
                        if w > frag_qual[rel_i, code]:
                            frag_qual[rel_i, code] = w
                    else:
                        ed = frag_extra.setdefault(b_pos, {})
                        if w > ed.get(ch, 0):
                            ed[ch] = w
            if m.del_spans:
                d_idx = _expand_spans(m.del_spans)
                rel_d = d_idx - f_lo
                frag_qual[rel_d, CODE_DEL] = np.maximum(frag_qual[rel_d, CODE_DEL], 10)

        # Resolve per-position winner for this fragment: unique max-quality allele wins;
        # exact quality ties across discordant mates/placements cast zero votes.
        max_q = frag_qual.max(axis=1)
        is_max = (frag_qual == max_q[:, None]) & (max_q[:, None] > 0)
        n_winners = is_max.sum(axis=1)
        unambiguous = n_winners == 1

        if frag_extra:
            # Handle the rare sites where this fragment also observed a non-ACGT char.
            for b_pos, ed in frag_extra.items():
                rel_i = b_pos - f_lo
                unambiguous[rel_i] = False
                best_q = int(max_q[rel_i])
                winners_std = (
                    [k for k in range(5) if int(frag_qual[rel_i, k]) == best_q]
                    if best_q > 0
                    else []
                )
                ext_max_q = max(ed.values())
                if ext_max_q > best_q:
                    ext_winners = [ch for ch, w in ed.items() if w == ext_max_q]
                    if len(ext_winners) == 1:
                        _record_extra(b_pos, ext_winners[0], ext_max_q, fid)
                        covering[b_pos] += 1
                        non_del_covering[b_pos] += 1
                elif best_q > ext_max_q and len(winners_std) == 1:
                    k_win = winners_std[0]
                    counts[b_pos, k_win] += 1
                    quals[b_pos, k_win] += best_q
                    covering[b_pos] += 1
                    if k_win != CODE_DEL:
                        non_del_covering[b_pos] += 1

        win_rows = np.flatnonzero(unambiguous)
        if win_rows.size:
            win_cols = np.argmax(frag_qual[win_rows], axis=1)
            abs_rows = win_rows + f_lo
            counts[abs_rows, win_cols] += 1
            quals[abs_rows, win_cols] += max_q[win_rows]
            covering[abs_rows] += 1
            non_del_covering[abs_rows] += (win_cols != CODE_DEL)

    return ColumnarVotes(
        counts=counts,
        quals=quals,
        covering=covering,
        non_del_covering=non_del_covering,
        bridge_diff=bridge_diff,
        ins_frags=ins_frags,
        gap_frags=gap_frags,
        extra_frags=extra_frags,
        extra_quals=extra_quals,
    )


def _haplotype_sig_sort_key(sig: tuple[str | None, ...]) -> tuple[tuple[bool, str], ...]:
    """Total ordering over partial haplotype signatures containing ``None``."""
    return tuple((val is None, "" if val is None else val) for val in sig)


def _append_out_run(
    out_runs: list[PositionRun],
    q_start: int,
    q_end: int,
    contig: str,
    low: int,
    high: int,
    strand: str,
) -> None:
    """Append or coalesce a contiguous genomic run onto ``out_runs``."""
    if out_runs and out_runs[-1][1] == q_start:
        prev = out_runs[-1]
        if prev[2] == contig and prev[5] == strand:
            if strand == "+" and prev[4] == low:
                out_runs[-1] = (prev[0], q_end, contig, prev[3], high, strand)
                return
            if strand == "-" and prev[3] == high:
                out_runs[-1] = (prev[0], q_end, contig, low, prev[4], strand)
                return
    out_runs.append((q_start, q_end, contig, low, high, strand))


def partition_phased_haplotypes(
    projected: Sequence[ProjectedObservation],
    segregating_sites: Sequence[tuple[str, int, set[str]]],
    *,
    min_allele_support: int,
) -> list[list[ProjectedObservation]]:
    """Separate reads into phased haplotype groups without fabricating unlinked cis links.

    Supported complete signatures (spanning every segregating site) form phased
    haplotypes. Any supported partial signature (``>= min_allele_support``
    fragments) that is NOT compatibly subsumed by an existing haplotype is
    promoted as its own unphased partial group instead of hijacking or fusing
    with an unrelated haplotype.
    """
    full_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
    partial_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
    read_sigs: list[tuple[str | None, ...]] = []

    for m in projected:
        sig_parts: list[str | None] = []
        for kind, idx, valid in segregating_sites:
            if kind == "base":
                val = m.allele_at(idx)
            else:
                if idx in m.insertions:
                    val = m.insertions[idx]
                elif m.hi > idx and m.allele_at(idx) is not None:
                    val = ""
                else:
                    val = None
            sig_parts.append(val if val in valid else None)
        sig = tuple(sig_parts)
        read_sigs.append(sig)
        if None not in sig:
            full_frags[sig].add(m.fid)
        elif any(v is not None for v in sig):
            partial_frags[sig].add(m.fid)

    haplotypes: list[tuple[str | None, ...]] = sorted(
        (sig for sig, fset in full_frags.items() if len(fset) >= min_allele_support),
        key=lambda s: (-len(full_frags[s]), _haplotype_sig_sort_key(s)),
    )

    # Promote supported partial signatures that cannot be explained cleanly by
    # any already-selected haplotype (preserving unlinked segregating sites as
    # unphased partials rather than fabricating cis combinations).
    candidate_partials = sorted(
        (sig for sig, fset in partial_frags.items() if len(fset) >= min_allele_support),
        key=lambda s: (
            -sum(v is not None for v in s),
            -len(partial_frags[s]),
            _haplotype_sig_sort_key(s),
        ),
    )
    for psig in candidate_partials:
        subsumed = any(
            all(h[k] == val for k, val in enumerate(psig) if val is not None)
            for h in haplotypes
        )
        if not subsumed:
            haplotypes.append(psig)

    if not haplotypes:
        return [list(projected)]

    buckets: dict[tuple[str | None, ...], list[ProjectedObservation]] = {h: [] for h in haplotypes}
    for m, sig in zip(projected, read_sigs):
        scored = []
        for h in haplotypes:
            mismatches = 0
            matches = 0
            for a, b in zip(sig, h):
                if a is None or b is None:
                    continue
                if a == b:
                    matches += 1
                else:
                    mismatches += 1
            scored.append((mismatches, -matches, _haplotype_sig_sort_key(h), h))
        scored.sort()
        best_mm, best_neg_m, _, _ = scored[0]
        if best_mm > 0 and (-best_neg_m) <= best_mm:
            # Do not let a discordant read with no net matching phased sites
            # contaminate an incompatible haplotype.
            continue
        for mm, neg_m, _, h in scored:
            if mm == best_mm and neg_m == best_neg_m:
                buckets[h].append(m)

    return [buckets[h] for h in haplotypes if buckets[h]]


def polish_haplotype_cluster(
    members: Sequence[ProjectedObservation],
    backbone: ClusterBackbone,
    *,
    min_allele_support: int,
    precomputed_votes: ColumnarVotes | None = None,
) -> list[PolishedIsoformPath]:
    """Build contiguous polished consensus path(s) over observed positions of ``members``.

    Uses vectorized ``(L, 5)`` NumPy voting and never stitches across zero-depth
    gaps lacking any directly bridging read.
    """
    if not members:
        return []
    cluster_frags = len({m.fid for m in members})
    votes = (
        accumulate_cluster_votes(
            members,
            backbone.length,
            need_bridges=True,
            need_gaps=True,
        )
        if precomputed_votes is None
        else precomputed_votes
    )
    covered_indices = np.flatnonzero(votes.covering > 0)
    if covered_indices.size == 0:
        return []

    counts = votes.counts
    quals = votes.quals
    best_k = np.zeros(backbone.length, dtype=np.uint8)
    best_c = counts[:, 0].copy()
    best_q = quals[:, 0].copy()
    for k in (1, 2, 3, 4):
        ck = counts[:, k]
        qk = quals[:, k]
        better = (ck > best_c) | ((ck == best_c) & (qk >= best_q))
        best_k = np.where(better, k, best_k)
        best_c = np.where(better, ck, best_c)
        best_q = np.where(better, qk, best_q)

    extra_override: dict[int, tuple[str, int]] = {}
    for idx, amap in votes.extra_frags.items():
        cur_allele = CODE_TO_ALLELE[int(best_k[idx])]
        cur_key = (int(best_c[idx]), int(best_q[idx]), cur_allele != "-", cur_allele)
        best_extra: tuple[str, int] | None = None
        for ch, fset in amap.items():
            cand_c = len(fset)
            cand_q = votes.extra_quals[idx][ch]
            cand_key = (cand_c, cand_q, ch != "-", ch)
            if cand_key > cur_key:
                cur_key = cand_key
                best_extra = (ch, cand_c)
        if best_extra is not None:
            extra_override[idx] = best_extra

    bridged = np.cumsum(votes.bridge_diff[:-1]) > 0
    if covered_indices.size == 1:
        seg_ranges = [(int(covered_indices[0]), int(covered_indices[0]) + 1)]
    else:
        prev_idx = covered_indices[:-1]
        next_idx = covered_indices[1:]
        split_mask = (next_idx != prev_idx + 1) | (~bridged[prev_idx])
        split_pts = np.flatnonzero(split_mask) + 1
        starts = np.concatenate(([0], split_pts))
        ends = np.concatenate((split_pts, [covered_indices.size]))
        seg_ranges = [
            (int(covered_indices[int(s)]), int(covered_indices[int(e) - 1]) + 1)
            for s, e in zip(starts, ends)
        ]

    winning_insertions: dict[int, tuple[str, int]] = {}
    if votes.ins_frags:
        min_ins_req = min(min_allele_support, max(1, cluster_frags))
        for idx, icounts in votes.ins_frags.items():
            if best_k[idx] == CODE_DEL and idx not in extra_override:
                continue
            best_ins = max(icounts.keys(), key=lambda s: (len(icounts[s]), -len(s), s))
            ins_sup = len(icounts[best_ins])
            if ins_sup < min_ins_req:
                continue
            all_ins_fids = set().union(*icounts.values())
            max_possible_no_ins = int(votes.non_del_covering[idx]) - len(all_ins_fids)
            if ins_sup > max_possible_no_ins:
                winning_insertions[idx] = (best_ins, ins_sup)
                continue
            covering_at_idx = {
                m.fid for m in members if m.hi > idx and m.has_non_del_base_at(idx)
            }
            no_ins_sup = len(covering_at_idx - all_ins_fids)
            if ins_sup > no_ins_sup:
                winning_insertions[idx] = (best_ins, ins_sup)

    results: list[PolishedIsoformPath] = []
    for seg_lo, seg_hi in seg_ranges:
        seq_chunks: list[str] = []
        pos_list: list[Position | None] = []
        out_runs: list[PositionRun] = []
        support_list: list[int] = []
        deletion_support: dict[Position, int] = {}
        emitted_b_indices: set[int] = set()
        seg_pos_set: set[Position] = set()

        def _emit_clean_run_slice(run_obj: BackboneRun, lo_i: int, hi_i: int) -> None:
            if lo_i >= hi_i:
                return
            q_out = len(pos_list)
            span = hi_i - lo_i
            c_contig = run_obj.contig
            c_strand = run_obj.strand
            seq_chunks.append(_CODE_TO_ASCII[best_k[lo_i:hi_i]].tobytes().decode("ascii"))
            support_list.extend(best_c[lo_i:hi_i].tolist())
            if c_strand == "+":
                g_lo = run_obj.low + (lo_i - run_obj.b_start)
                g_hi = g_lo + span
                coords = range(g_lo, g_hi)
            else:
                g_hi = run_obj.high - (lo_i - run_obj.b_start)
                g_lo = g_hi - span
                coords = range(g_hi - 1, g_lo - 1, -1)
            new_positions = list(zip(repeat(c_contig), coords, repeat(c_strand)))
            pos_list.extend(new_positions)
            _append_out_run(out_runs, q_out, q_out + span, c_contig, g_lo, g_hi, c_strand)
            if backbone.slotted and votes.gap_frags:
                seg_pos_set.update(new_positions)
            elif votes.gap_frags:
                emitted_b_indices.update(range(lo_i, hi_i))

        r_start = max(0, bisect_right(backbone.run_b_starts, seg_lo) - 1)
        for r_idx in range(r_start, len(backbone.runs)):
            run = backbone.runs[r_idx]
            if run.b_start >= seg_hi:
                break
            s0 = seg_lo if seg_lo > run.b_start else run.b_start
            s1 = seg_hi if seg_hi < run.b_end else run.b_end
            if s0 >= s1:
                continue

            slice_codes = best_k[s0:s1]
            del_rel = np.flatnonzero(slice_codes == CODE_DEL)
            special_set: set[int] = set()
            if del_rel.size:
                special_set.update((s0 + int(x)) for x in del_rel)
            if winning_insertions:
                for ins_idx in winning_insertions:
                    if s0 <= ins_idx < s1:
                        special_set.add(ins_idx)
            if extra_override:
                for ext_idx in extra_override:
                    if s0 <= ext_idx < s1:
                        special_set.add(ext_idx)

            if not special_set:
                _emit_clean_run_slice(run, s0, s1)
            else:
                contig = run.contig
                strand = run.strand
                cursor = s0
                for b_idx in sorted(special_set):
                    if b_idx > cursor:
                        _emit_clean_run_slice(run, cursor, b_idx)
                    offset = b_idx - run.b_start
                    base_coord = (run.low + offset) if strand == "+" else (run.high - 1 - offset)
                    pos = (contig, base_coord, strand)
                    ext = extra_override.get(b_idx)
                    if ext is not None:
                        ch, sup = ext
                    else:
                        code = int(best_k[b_idx])
                        if code == CODE_DEL:
                            deletion_support[pos] = int(counts[b_idx, CODE_DEL])
                            cursor = b_idx + 1
                            continue
                        ch, sup = CODE_TO_ALLELE[code], int(best_c[b_idx])
                    q_out = len(pos_list)
                    seq_chunks.append(ch)
                    pos_list.append(pos)
                    support_list.append(sup)
                    _append_out_run(
                        out_runs, q_out, q_out + 1, contig, base_coord, base_coord + 1, strand
                    )
                    if backbone.slotted and votes.gap_frags:
                        seg_pos_set.add(pos)
                    elif votes.gap_frags:
                        emitted_b_indices.add(b_idx)
                    win_ins = winning_insertions.get(b_idx)
                    if win_ins is not None:
                        ins_seq, ins_sup = win_ins
                        seq_chunks.append(ins_seq)
                        ins_len = len(ins_seq)
                        pos_list.extend([None] * ins_len)
                        support_list.extend([ins_sup] * ins_len)
                    cursor = b_idx + 1
                if cursor < s1:
                    _emit_clean_run_slice(run, cursor, s1)

        seg_gap_support: dict[tuple[Position, Position], int] = {}
        if votes.gap_frags:
            if backbone.slotted:
                for (idx_a, idx_b), fids in votes.gap_frags.items():
                    pos_a = backbone.position_at(idx_a)
                    pos_b = backbone.position_at(idx_b)
                    if pos_a in seg_pos_set and pos_b in seg_pos_set:
                        seg_gap_support[(pos_a, pos_b)] = len(fids)
            else:
                for (idx_a, idx_b), fids in votes.gap_frags.items():
                    if idx_a in emitted_b_indices and idx_b in emitted_b_indices:
                        seg_gap_support[
                            (backbone.position_at(idx_a), backbone.position_at(idx_b))
                        ] = len(fids)

        if seq_chunks:
            results.append(
                PolishedIsoformPath(
                    sequence="".join(seq_chunks),
                    positions=PathPositions(pos_list, out_runs),
                    base_support=tuple(support_list),
                    deletion_support=deletion_support,
                    cluster_fragments=cluster_frags,
                    gap_bridge_support=seg_gap_support,
                )
            )
    return results


def shared_run_blocks(
    query_positions: Sequence[Position | None],
    candidate_index: CandidateMatchIndex,
    *,
    query_runs: Sequence[PositionRun] | None = None,
) -> list[tuple[int, int, int, int]]:
    """Intersect query and candidate placed runs in O(#exons) returning ``(oq0, oq1, cq0, cq1)``."""
    if candidate_index.has_duplicates and candidate_index.pos_map is not None:
        pos_map = candidate_index.pos_map
        blocks: list[tuple[int, int, int, int]] = []
        for q, pos in enumerate(query_positions):
            if pos is None:
                continue
            c_idx = pos_map.get(pos)
            if c_idx is None:
                continue
            if blocks and blocks[-1][1] == q and blocks[-1][3] == c_idx:
                prev = blocks[-1]
                blocks[-1] = (prev[0], q + 1, prev[2], c_idx + 1)
            else:
                blocks.append((q, q + 1, c_idx, c_idx + 1))
        return blocks

    q_runs = position_runs(query_positions) if query_runs is None else query_runs
    blocks = []
    runs_by_cs = candidate_index.runs_by_cs
    for q0, _q1, contig, q_low, q_high, strand in q_runs:
        bucket = runs_by_cs.get((contig, strand))
        if bucket is None:
            continue
        lows, max_highs, c_runs = bucket
        start = bisect_right(max_highs, q_low)
        end = bisect_left(lows, q_high)
        if start >= end:
            continue
        if strand == "+":
            for i in range(start, end):
                c0, _c1, _cc, c_low, c_high, _cs = c_runs[i]
                ov_lo = q_low if q_low > c_low else c_low
                ov_hi = q_high if q_high < c_high else c_high
                if ov_lo < ov_hi:
                    span = ov_hi - ov_lo
                    oq0 = q0 + (ov_lo - q_low)
                    cq0 = c0 + (ov_lo - c_low)
                    blocks.append((oq0, oq0 + span, cq0, cq0 + span))
        else:
            for i in range(end - 1, start - 1, -1):
                c0, _c1, _cc, c_low, c_high, _cs = c_runs[i]
                ov_lo = q_low if q_low > c_low else c_low
                ov_hi = q_high if q_high < c_high else c_high
                if ov_lo < ov_hi:
                    span = ov_hi - ov_lo
                    oq0 = q0 + (q_high - ov_hi)
                    cq0 = c0 + (c_high - ov_hi)
                    blocks.append((oq0, oq0 + span, cq0, cq0 + span))
    return blocks


def has_supported_difference(
    polished: PolishedIsoformPath,
    competitor_sequence: str,
    competitor_positions: Sequence[Position | None],
    competitor_match_index: CandidateMatchIndex,
    min_allele_support: int,
) -> bool:
    """Return True if at least one difference from ``competitor`` has >= ``min_allele_support`` fragments."""
    shared_blocks = shared_run_blocks(polished.positions, competitor_match_index)
    if not shared_blocks:
        return True

    first_pq = shared_blocks[0][0]
    last_pq_excl = shared_blocks[-1][1]
    base_support = polished.base_support
    for q in range(first_pq):
        if base_support[q] >= min_allele_support:
            return True
    for q in range(last_pq_excl, len(polished.sequence)):
        if base_support[q] >= min_allele_support:
            return True

    p_seq = polished.sequence
    for pq0, pq1, cq0, cq1 in shared_blocks:
        if p_seq[pq0:pq1] == competitor_sequence[cq0:cq1]:
            continue
        for k in range(pq1 - pq0):
            if p_seq[pq0 + k] != competitor_sequence[cq0 + k]:
                if base_support[pq0 + k] >= min_allele_support:
                    return True

    p_pos = polished.positions
    for (_pq0_a, pq1_a, _cq0_a, cq1_a), (pq0_b, _pq1_b, cq0_b, _cq1_b) in zip(
        shared_blocks, shared_blocks[1:]
    ):
        if pq1_a == pq0_b and cq1_a == cq0_b:
            continue
        if p_seq[pq1_a:pq0_b] == competitor_sequence[cq1_a:cq0_b] and (
            tuple(p_pos[pq1_a:pq0_b]) == tuple(competitor_positions[cq1_a:cq0_b])
        ):
            continue
        for q in range(pq1_a, pq0_b):
            if base_support[q] >= min_allele_support:
                return True
        pos_a = p_pos[pq1_a - 1]
        pos_b = p_pos[pq0_b]
        if (
            pos_a is not None
            and pos_b is not None
            and polished.gap_bridge_support.get((pos_a, pos_b), 0) >= min_allele_support
        ):
            return True
        for c_pos in competitor_positions[cq1_a:cq0_b]:
            if c_pos is not None and polished.deletion_support.get(c_pos, 0) >= min_allele_support:
                return True
    return False


def assemble_consensus_rna_paths(
    observations: Sequence[RnaObservation],
    *,
    max_paths: int = 256,
    min_overlap: int = DEFAULT_TILING_MIN_OVERLAP,
    min_allele_support: int = 2,
    min_allele_fraction: float = 0.20,
    min_intron_gap: int = MIN_INTRON_GAP,
    reference_paths: Sequence[tuple[str, Sequence[Position | None]]] = (),
    max_error_rate: float = 0.05,
) -> tuple[list[tuple[str, PathPositions]], set[str]]:
    """Assemble maximal splice-compatible RNA paths with columnar consensus and phasing.

    Handles short reads, 5′/3′-truncated long reads, full-length long reads, and
    hybrid pools uniformly through one splice-compatible tiling DAG and columnar
    voting engine.

    Parameters
    ----------
    observations : sequence of RnaObservation
        Target-oriented read observations.
    max_paths : int, optional
        Maximum number of polished paths retained (default 256).
    min_overlap : int, optional
        Minimum shared exonic bases required to tile two distinct overlapping
        splice components (clipped by the shorter component's placed length;
        default 15).
    min_allele_support : int, optional
        Minimum distinct fragments required to call a segregating allele or
        phased haplotype site (default 2).
    min_allele_fraction : float, optional
        Minimum fraction of fragments covering a position required for an
        allele to be treated as segregating rather than sequencing error
        (default 0.20).
    min_intron_gap : int, optional
        Minimum genomic gap treated as a splice junction when explicit SAM
        ``N``/``D`` break labels are absent (default 20 bp).
    reference_paths : sequence of (sequence, positions), optional
        Known reference transcript paths used to suppress uncorroborated
        single-read error hypotheses.
    max_error_rate : float, optional
        Edit-rate tolerance used when filtering uncorroborated error hypotheses
        against reference or polished competitors (default 0.05).

    Returns
    -------
    tuple[list[tuple[str, PathPositions]], set[str]]
        Deduplicated maximal polished ``(sequence, PathPositions)`` paths and
        limitation notes.
    """
    if max_paths < 1:
        raise ValueError("max_paths must be a positive integer")
    if min_overlap < 1:
        raise ValueError("min_overlap must be a positive integer")
    if min_allele_support < 1:
        raise ValueError("min_allele_support must be a positive integer")
    if not 0.0 < min_allele_fraction <= 0.5:
        raise ValueError("min_allele_fraction must be in (0, 0.5]")
    if (
        isinstance(max_error_rate, bool)
        or not isinstance(max_error_rate, (int, float))
        or not 0.0 <= float(max_error_rate) < 0.5
    ):
        raise ValueError("max_error_rate must be in [0.0, 0.5)")

    notes: set[str] = set()
    tiled_groups = tile_splice_components(
        observations,
        min_overlap=min_overlap,
        min_intron_gap=min_intron_gap,
        max_tiled_groups=max(max_paths * 4, 256),
        notes=notes,
    )

    polished_by_key: dict[tuple[str, PathPositions], PolishedIsoformPath] = {}
    for group in tiled_groups:
        if len(polished_by_key) >= max_paths:
            notes.add("path_limit")
            break
        cluster_obs = group.observations
        if group.distinct_fragments == 1:
            longest = max(cluster_obs, key=lambda o: (len(o.sequence), o.sequence))
            longest_pos = ensure_path_positions(longest.positions)
            key = (longest.sequence, longest_pos)
            if key not in polished_by_key:
                polished_by_key[key] = PolishedIsoformPath(
                    sequence=longest.sequence,
                    positions=longest_pos,
                    base_support=(1,) * len(longest.sequence),
                    deletion_support={},
                    cluster_fragments=1,
                    gap_bridge_support={},
                )
            continue

        frag_to_id: dict[tuple[str, str], int] = {}
        for obs in cluster_obs:
            frag = obs.identity[:2]
            if frag not in frag_to_id:
                frag_to_id[frag] = len(frag_to_id)

        backbone = build_cluster_backbone(
            cluster_obs, group.chain, group.strand, min_intron_gap=min_intron_gap
        )

        projected: list[ProjectedObservation] = []
        for obs in cluster_obs:
            fid = frag_to_id[obs.identity[:2]]
            proj = project_observation(obs, fid, backbone, min_intron_gap=min_intron_gap)
            if proj is not None:
                projected.append(proj)

        if not projected:
            continue

        votes = accumulate_cluster_votes(
            projected, backbone.length, need_bridges=True, need_gaps=True
        )
        segregating_sites: list[tuple[str, int, set[str]]] = []

        min_cov = 2 * min_allele_support
        eligible = votes.covering >= min_cov
        if np.any(eligible):
            thresh = votes.covering[:, None] * min_allele_fraction - 1e-12
            sup_mask = (votes.counts >= min_allele_support) & (votes.counts >= thresh)
            cand_indices = set(
                np.flatnonzero(eligible & (sup_mask.sum(axis=1) >= 2)).tolist()
            )
            if votes.extra_frags:
                for idx in votes.extra_frags:
                    if int(votes.covering[idx]) >= min_cov:
                        cand_indices.add(idx)
            for idx in sorted(cand_indices):
                cov = int(votes.covering[idx])
                supported: set[str] = set()
                row_counts = votes.counts[idx]
                for code in range(5):
                    c_val = int(row_counts[code])
                    if c_val >= min_allele_support and c_val / cov >= min_allele_fraction:
                        supported.add(CODE_TO_ALLELE[code])
                if idx in votes.extra_frags:
                    for ch, fset in votes.extra_frags[idx].items():
                        c_val = len(fset)
                        if c_val >= min_allele_support and c_val / cov >= min_allele_fraction:
                            supported.add(ch)
                if len(supported) >= 2:
                    segregating_sites.append(("base", idx, supported))

        if votes.ins_frags:
            for idx, imap in sorted(votes.ins_frags.items()):
                inserted = set().union(*imap.values())
                cov_non_del = int(votes.non_del_covering[idx])
                cov = cov_non_del if cov_non_del >= len(inserted) else len(inserted)
                if cov < min_cov:
                    continue
                no_ins_count = cov - len(inserted)
                supported = {
                    s
                    for s, fset in imap.items()
                    if len(fset) >= min_allele_support and len(fset) / cov >= min_allele_fraction
                }
                if (
                    no_ins_count >= min_allele_support
                    and no_ins_count / cov >= min_allele_fraction
                ):
                    supported.add("")
                if len(supported) >= 2:
                    segregating_sites.append(("ins", idx, supported))

        if not segregating_sites:
            haplotype_groups: list[list[ProjectedObservation]] = [projected]
        else:
            haplotype_groups = partition_phased_haplotypes(
                projected, segregating_sites, min_allele_support=min_allele_support
            )

        for hap_group in haplotype_groups:
            group_votes = votes if hap_group is projected else None
            for polished in polish_haplotype_cluster(
                hap_group,
                backbone,
                min_allele_support=min_allele_support,
                precomputed_votes=group_votes,
            ):
                key = (polished.sequence, polished.positions)
                if len(polished_by_key) >= max_paths and key not in polished_by_key:
                    notes.add("path_limit")
                    break
                prev = polished_by_key.get(key)
                if prev is None or polished.cluster_fragments > prev.cluster_fragments:
                    polished_by_key[key] = polished

    kept_paths = list(polished_by_key.keys())
    if float(max_error_rate) > 0.0 and kept_paths:
        competitors_by_cs: dict[
            tuple[str, str], list[tuple[str, PathPositions, CandidateMatchIndex, int | None]]
        ] = defaultdict(list)
        for c_seq, c_pos in reference_paths:
            c_path_pos = ensure_path_positions(c_pos)
            cs = observation_contig_strand(c_path_pos)
            if cs is None:
                continue
            competitors_by_cs[cs].append(
                (
                    c_seq,
                    c_path_pos,
                    CandidateMatchIndex.from_positions(c_path_pos, min_intron_gap=min_intron_gap),
                    None,
                )
            )
        for p in polished_by_key.values():
            if p.cluster_fragments < min_allele_support:
                continue
            cs = observation_contig_strand(p.positions)
            if cs is None:
                continue
            competitors_by_cs[cs].append(
                (
                    p.sequence,
                    p.positions,
                    CandidateMatchIndex.from_positions(p.positions, min_intron_gap=min_intron_gap),
                    p.cluster_fragments,
                )
            )
        if competitors_by_cs:
            filtered: list[tuple[str, PathPositions]] = []
            for key in kept_paths:
                polished = polished_by_key[key]
                cs = observation_contig_strand(polished.positions)
                cands = competitors_by_cs.get(cs, ()) if cs is not None else ()
                q_spans = observation_intron_spans(
                    polished.positions, min_intron_gap=min_intron_gap
                )
                absorbed = False
                for c_seq, c_pos, c_match_idx, c_frags in cands:
                    if c_seq == polished.sequence and c_pos == polished.positions:
                        continue
                    if c_frags is not None and c_frags <= polished.cluster_fragments:
                        continue
                    match = consensus_path_match(
                        c_seq,
                        c_pos,
                        polished.sequence,
                        polished.positions,
                        max_error_rate=float(max_error_rate),
                        min_intron_gap=min_intron_gap,
                        candidate_match_index=c_match_idx,
                        query_intron_spans=q_spans,
                    )
                    if match is None or not match[4] or match[2] == 0:
                        continue
                    if not has_supported_difference(
                        polished, c_seq, c_pos, c_match_idx, min_allele_support
                    ):
                        absorbed = True
                        break
                if not absorbed:
                    filtered.append(key)
            kept_paths = filtered

    maximal = prune_contained_paths(kept_paths)
    return maximal, notes


def consensus_path_match(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    query_sequence: str,
    query_positions: Sequence[Position | None],
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    query_breaks: Sequence[BreakEntry] = (),
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
    candidate_match_index: CandidateMatchIndex | None = None,
) -> tuple[int, int, int, int, bool] | None:
    """Compare an RNA sequence path against a candidate isoform path in O(#exons).

    Requires splice-junction compatibility over their jointly covered span
    (honoring explicit SAM ``N`` vs ``D`` evidence via ``query_breaks`` when
    supplied) and rejects structural divergence at exon boundaries.

    Returns ``(cand_lo, cand_hi, edits, aligned_bases, contained)`` if the
    query matches within ``max_error_rate``, else ``None``.
    """
    if max_error_rate < 0.0:
        raise ValueError("max_error_rate must be nonnegative")

    cand_match = (
        CandidateMatchIndex.from_positions(
            candidate_positions,
            min_intron_gap=min_intron_gap,
            intron_spans=candidate_intron_spans,
            introns=candidate_introns,
            pos_map=candidate_index,
        )
        if candidate_match_index is None
        else candidate_match_index
    )

    q_spans = (
        observation_intron_spans(
            query_positions, breaks=query_breaks, min_intron_gap=min_intron_gap
        )
        if query_intron_spans is None
        else query_intron_spans
    )
    cand_all_introns = cand_match.introns
    if any(j not in cand_all_introns for _qa, _qb, j in q_spans):
        return None

    q_runs = position_runs(query_positions)
    if not q_runs:
        return None
    if not cand_match.has_duplicates and not any(
        (r[2], r[5]) in cand_match.runs_by_cs for r in q_runs
    ):
        return None

    shared_blocks = shared_run_blocks(query_positions, cand_match, query_runs=q_runs)
    if not shared_blocks:
        return None

    for prev_b, next_b in zip(shared_blocks, shared_blocks[1:]):
        if next_b[2] < prev_b[3]:
            return None

    first_obs_q = shared_blocks[0][0]
    cand_lo = shared_blocks[0][2]
    last_obs_q = shared_blocks[-1][1] - 1
    cand_hi = shared_blocks[-1][3]

    left_overhang_placed = 0
    right_overhang_placed = 0
    last_obs_excl = last_obs_q + 1
    for r0, r1, *_ in q_runs:
        if r0 < first_obs_q:
            left_overhang_placed += (r1 if r1 < first_obs_q else first_obs_q) - r0
        if r1 > last_obs_excl:
            right_overhang_placed += r1 - (r0 if r0 > last_obs_excl else last_obs_excl)
    c_runs = cand_match.runs
    if left_overhang_placed > 0 and c_runs and c_runs[0][0] < cand_lo:
        return None
    if right_overhang_placed > 0 and c_runs and c_runs[-1][1] > cand_hi:
        return None

    c_spans = cand_match.intron_spans
    obs_sub_introns = {
        j for qa, qb, j in q_spans if qa >= first_obs_q and qb <= last_obs_q
    }
    cand_sub_introns = {
        j for qa, qb, j in c_spans if qa >= cand_lo and qb < cand_hi
    }
    if obs_sub_introns != cand_sub_introns:
        # Allow an explicit SAM CIGAR D deletion (min_intron_gap <= gap <= MAX_INTRA_EXON_DELETION)
        # in query_breaks to match an identical genomic gap in a candidate lacking breaks.
        if not query_breaks or not obs_sub_introns.issubset(cand_sub_introns):
            return None
        missing = cand_sub_introns - obs_sub_introns
        if any(
            not j or isinstance(j[0], str) and j[0] in _NON_COLLINEAR_TAGS
            or (j[2] - j[1]) > MAX_INTRA_EXON_DELETION
            for j in missing
        ):
            return None
        obs_sub_dels: set[tuple[Any, ...]] = set()
        for qa, qb, kind in query_breaks:
            if kind != "D" or qa < first_obs_q or qb > last_obs_q:
                continue
            pos_a = query_positions[qa]
            pos_b = query_positions[qb]
            if pos_a is None or pos_b is None or pos_a[0] != pos_b[0] or pos_a[2] != pos_b[2]:
                continue
            if pos_a[2] == "+":
                gap = pos_b[1] - pos_a[1] - 1
                if min_intron_gap <= gap <= MAX_INTRA_EXON_DELETION:
                    obs_sub_dels.add((pos_a[0], pos_a[1] + 1, pos_b[1], "+"))
            else:
                gap = pos_a[1] - pos_b[1] - 1
                if min_intron_gap <= gap <= MAX_INTRA_EXON_DELETION:
                    obs_sub_dels.add((pos_a[0], pos_b[1] + 1, pos_a[1], "-"))
        if not missing.issubset(obs_sub_dels):
            return None

    edits = 0
    shared_placed = 0
    for oq0, oq1, cq0, cq1 in shared_blocks:
        shared_placed += oq1 - oq0
        edits += count_string_mismatches(query_sequence[oq0:oq1], candidate_sequence[cq0:cq1])

    indel_bases = 0
    for (_oq0_a, oq1_a, _cq0_a, cq1_a), (oq0_b, _oq1_b, cq0_b, _cq1_b) in zip(
        shared_blocks, shared_blocks[1:]
    ):
        obs_between = oq0_b - oq1_a
        cand_between = cq0_b - cq1_a
        if obs_between == 0 and cand_between == 0:
            continue
        if obs_between == cand_between:
            edits += count_string_mismatches(
                query_sequence[oq1_a:oq0_b], candidate_sequence[cq1_a:cq0_b]
            )
            shared_placed += obs_between
        else:
            indel_bases += abs(obs_between - cand_between) + min(obs_between, cand_between)

    overhang_placed = left_overhang_placed + right_overhang_placed
    total_overhang = first_obs_q + (len(query_sequence) - 1 - last_obs_q)
    unplaced_overhang = total_overhang - overhang_placed
    contained = overhang_placed == 0 and unplaced_overhang == 0
    if not contained:
        if overhang_placed == 0 and unplaced_overhang <= max(
            2, int(len(query_sequence) * max_error_rate)
        ):
            indel_bases += unplaced_overhang
            contained = True

    total_edits = edits + indel_bases
    aligned_bases = shared_placed + indel_bases
    if aligned_bases == 0 or total_edits / aligned_bases > max_error_rate + 1e-12:
        return None
    return cand_lo, cand_hi, total_edits, aligned_bases, contained


def consensus_observation_match(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    observation: RnaObservation,
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
    candidate_match_index: CandidateMatchIndex | None = None,
) -> tuple[int, int, int, int, bool] | None:
    """Compare an :class:`RnaObservation` against a candidate isoform path."""
    return consensus_path_match(
        candidate_sequence,
        candidate_positions,
        observation.sequence,
        observation.positions,
        max_error_rate=max_error_rate,
        min_intron_gap=min_intron_gap,
        query_breaks=observation.breaks,
        candidate_index=candidate_index,
        candidate_introns=candidate_introns,
        candidate_intron_spans=candidate_intron_spans,
        query_intron_spans=query_intron_spans,
        candidate_match_index=candidate_match_index,
    )


# Top-level compatibility names retained on isovar.__init__.
assemble_error_tolerant_isoforms = assemble_consensus_rna_paths
error_tolerant_path_match = consensus_path_match
error_tolerant_observation_match = consensus_observation_match
