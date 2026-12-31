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
from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import repeat
from math import lgamma, log, log10
from typing import Any, Sequence

import numpy as np

from .read_end_profiles import LibraryCalibration
from .rna_observation import RnaObservation
from .rna_path_geometry import (
    PathPositions,
    Position,
    merge_intervals,
    next_position,
    position_runs,
    prune_contained_paths,
)

MIN_INTRON_GAP = 20
MAX_INTRA_EXON_DELETION = 500
DEFAULT_TILING_MIN_OVERLAP = 15
DEFAULT_MISSING_QUAL_ERROR_RATE = 0.01  # Phred Q20 fallback when QUAL & calibration are absent
DEFAULT_DELETION_ERROR_RATE = 0.02
MIN_CALIBRATED_BASE_ERROR_RATE = 0.0005
MAX_CALIBRATED_BASE_ERROR_RATE = 0.35
DEFAULT_RARE_ALLELE_PHRED_THRESHOLD = 3.5  # P_err <= 3.2e-4 even under 100% single-channel systematic error

_LN10 = log(10.0)
_PHRED_ERROR_LUT = np.clip(
    10.0 ** (-np.arange(94, dtype=np.float64) / 10.0),
    MIN_CALIBRATED_BASE_ERROR_RATE,
    MAX_CALIBRATED_BASE_ERROR_RATE,
)
_PHRED_LLR_LUT = np.log10((1.0 - _PHRED_ERROR_LUT) / (_PHRED_ERROR_LUT / 3.0))
_PHRED_ALT_NLOG10_LUT = -np.log10(_PHRED_ERROR_LUT)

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


def _clamp_error_rate(rate: float) -> float:
    if rate < MIN_CALIBRATED_BASE_ERROR_RATE:
        return MIN_CALIBRATED_BASE_ERROR_RATE
    if rate > MAX_CALIBRATED_BASE_ERROR_RATE:
        return MAX_CALIBRATED_BASE_ERROR_RATE
    return rate


def _base_llr(error_rate: float) -> float:
    p = _clamp_error_rate(error_rate)
    return log10((1.0 - p) / (p / 3.0))


def _alt_nlog10_err(error_rate: float) -> float:
    p = _clamp_error_rate(error_rate)
    return -log10(p)


def _calibration_weight_luts(
    calibration: LibraryCalibration | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
    """Return 94-entry ``(p_lut, llr_lut, alt_err_lut, missing_p, missing_llr, missing_alt)``."""
    if calibration is None:
        mp = DEFAULT_MISSING_QUAL_ERROR_RATE
        return (
            _PHRED_ERROR_LUT,
            _PHRED_LLR_LUT,
            _PHRED_ALT_NLOG10_LUT,
            mp,
            _base_llr(mp),
            _alt_nlog10_err(mp),
        )
    p_rg = _clamp_error_rate(calibration.effective_base_error_rate)
    independent_cal = calibration.error_rate_source not in ("base_quality", "default")
    if independent_cal:
        p_lut = np.maximum(_PHRED_ERROR_LUT, p_rg)
        llr_lut = np.log10((1.0 - p_lut) / (p_lut / 3.0))
        alt_lut = -np.log10(p_lut)
    else:
        p_lut = _PHRED_ERROR_LUT
        llr_lut = _PHRED_LLR_LUT
        alt_lut = _PHRED_ALT_NLOG10_LUT
    return p_lut, llr_lut, alt_lut, p_rg, _base_llr(p_rg), _alt_nlog10_err(p_rg)


def observation_read_group(obs: RnaObservation) -> str | None:
    """Extract the read-group identifier from ``obs.identity`` (plain or pooled)."""
    if not obs.identity:
        return None
    rg = obs.identity[0]
    if isinstance(rg, tuple):
        return str(rg[1]) if len(rg) >= 2 else str(rg[0])
    return str(rg) if rg is not None else None


def resolve_observation_calibration(
    obs: RnaObservation,
    calibration_by_read_group: Mapping[str, LibraryCalibration] | None = None,
    default_calibration: LibraryCalibration | None = None,
) -> LibraryCalibration | None:
    """Look up the per-read-group :class:`LibraryCalibration` for ``obs`` with explicit fallback."""
    if calibration_by_read_group:
        raw_rg = obs.identity[0] if obs.identity else None
        if raw_rg is not None and raw_rg in calibration_by_read_group:
            return calibration_by_read_group[raw_rg]
        rg = observation_read_group(obs)
        if rg is not None and rg in calibration_by_read_group:
            return calibration_by_read_group[rg]
    return default_calibration


def parse_max_error_rate(value: float | str | None) -> float | None:
    """Validate and normalize ``max_error_rate`` to ``None`` (auto) or a float in ``[0.0, 0.5)``.

    - ``0.0`` selects strict exact mode (zero error collapsing; exact support).
    - ``"auto"`` or ``None`` selects per-read-group calibrated consensus and
      edit-bounded support attribution.
    - A float in ``(0.0, 0.5)`` selects explicit error-tolerant consensus and
      support matching up to that edit rate.
    """
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError("max_error_rate must be 'auto', None, or a float in [0.0, 0.5)")
    if isinstance(value, str):
        text = value.strip().lower()
        if text == "auto":
            return None
        try:
            numeric = float(text)
        except ValueError as exc:
            raise ValueError(
                f"max_error_rate must be 'auto' or a float in [0.0, 0.5), got {value!r}"
            ) from exc
    elif isinstance(value, (int, float)):
        numeric = float(value)
    else:
        raise ValueError(
            f"max_error_rate must be 'auto', None, or a float in [0.0, 0.5), got {value!r}"
        )
    if not 0.0 <= numeric < 0.5:
        raise ValueError(f"max_error_rate must be in [0.0, 0.5), got {numeric!r}")
    return numeric


def calibrated_max_error_rate(
    calibration: LibraryCalibration | None,
    *,
    fallback: float = 0.05,
) -> float:
    """Derive a per-read-group alignment edit tolerance from empirical calibration.

    Scales smoothly from tight Illumina tolerance (~0.01 at 0.1% aligned error)
    through PacBio HiFi/Kinnex (~0.025–0.05) to ONT R10/R9 (~0.08–0.20),
    returning ``fallback`` when no calibration is available.
    """
    if calibration is None:
        return float(fallback)
    p = calibration.effective_base_error_rate
    return round(min(0.20, max(0.01, 2.5 * p)), 4)


def calibrated_base_error_rates(
    qualities: tuple[Any, ...],
    length: int,
    calibration: LibraryCalibration | None = None,
) -> np.ndarray:
    """Compute per-base calibrated error probabilities without double-counting Phred scores.

    Responsibilities are kept strictly separate:

    - When ``calibration`` comes from an alignment-edit source (``nm_tag``,
      ``star_nm_tag``, or ``cigar_ops``), its empirical aligned error rate
      ``p_rg`` anchors per-base Phred error rates via ``max(p_phred, p_rg)`` so
      overconfident base qualities on noisy platforms cannot masquerade as
      ultra-low-error bases while genuinely low-Q bases are still downweighted.
    - When ``calibration.error_rate_source == "base_quality"``, calibration was
      already inferred from Phred qualities, so present per-base qualities use
      ``p_phred`` directly (zero double-counting) and ``p_rg`` is used only
      where per-base quality is missing.
    - Missing qualities fall back explicitly to ``p_rg`` when calibrated, else
      ``DEFAULT_MISSING_QUAL_ERROR_RATE`` (0.01, Q20-equivalent).
    """
    if calibration is not None:
        p_rg = _clamp_error_rate(calibration.effective_base_error_rate)
        independent_cal = calibration.error_rate_source not in ("base_quality", "default")
        missing_p = p_rg
    else:
        p_rg = DEFAULT_MISSING_QUAL_ERROR_RATE
        independent_cal = False
        missing_p = DEFAULT_MISSING_QUAL_ERROR_RATE

    if not qualities:
        return np.full(length, missing_p, dtype=np.float64)

    p_arr: np.ndarray | None = None
    if len(qualities) >= length:
        try:
            q_arr = np.asarray(qualities[:length], dtype=np.int32)
            np.clip(q_arr, 0, 93, out=q_arr)
            p_arr = _PHRED_ERROR_LUT[q_arr].copy()
        except (TypeError, ValueError):
            p_arr = None

    if p_arr is None:
        p_arr = np.full(length, missing_p, dtype=np.float64)
        limit = min(length, len(qualities))
        for i in range(limit):
            q = qualities[i]
            if q is not None:
                qi = int(q)
                if qi < 0:
                    qi = 0
                elif qi > 93:
                    qi = 93
                p_arr[i] = _PHRED_ERROR_LUT[qi]

    if independent_cal:
        np.maximum(p_arr, p_rg, out=p_arr)
    return p_arr


def is_calibrated_rare_allele(
    alt_count: int,
    covering_count: int,
    alt_nlog10_err_sum: float,
    *,
    min_allele_support: int = 2,
    phred_threshold: float | None = DEFAULT_RARE_ALLELE_PHRED_THRESHOLD,
) -> bool:
    """Test whether ``alt_count`` low-frequency fragments decisively reject sequencing error.

    Uses the worst-case single-channel binomial error tail upper bound in log10
    space (conservative against systematic context/transition errors that
    concentrate on one substitution channel):
    ``evidence_phred = sum_i(-log10(p_i)) - log10(C(covering_count, alt_count))``.
    Requires at least ``min_allele_support`` independent fragments so one isolated
    read never invents an uncorroborated allele.
    """
    if (
        phred_threshold is None
        or alt_count < min_allele_support
        or covering_count <= alt_count
    ):
        return False
    log10_comb = (
        lgamma(covering_count + 1)
        - lgamma(alt_count + 1)
        - lgamma(covering_count - alt_count + 1)
    ) / _LN10
    return (alt_nlog10_err_sum - log10_comb) >= phred_threshold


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

    obs_key: str
    fid: int
    read_group: str | None
    lo: int
    hi: int
    run_slices: tuple[tuple[int, int, int, int], ...]  # (q0, q1, b0, b1)
    run_b_starts: tuple[int, ...]
    monotonic: bool
    seq_codes: np.ndarray  # uint8, shape (len(obs.sequence),)
    llr_weights: np.ndarray  # float64, shape (len(obs.sequence),): log10((1-p)/(p/3))
    alt_nlog10_errs: np.ndarray  # float64, shape (len(obs.sequence),): -log10(p/3)
    extra_bases: tuple[tuple[int, str, float, float], ...]  # (b_idx, ch, llr, alt_nlog10)
    del_spans: tuple[tuple[int, int, float, float], ...]  # (d0, d1, del_llr, del_alt_nlog10)
    insertions: dict[int, tuple[str, float, float]]  # b_idx -> (ins_seq, cal_nlog10, raw_nlog10)
    gap_bridges: tuple[tuple[int, int], ...]
    cross_bridges: tuple[tuple[int, int], ...]
    sequence: str
    left_clip: str = ""
    right_clip: str = ""
    break_kinds: tuple[tuple[int, int, str], ...] = ()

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
        for d0, d1, _llr, _err in self.del_spans:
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

    def flank_raw_nlog10_at(self, b_idx: int) -> float:
        """Return raw Phred ``-log10(p_err)`` confidence across the ``(b_idx, b_idx+1)`` junction."""
        if self.monotonic:
            r_idx = bisect_right(self.run_b_starts, b_idx) - 1
            if r_idx >= 0:
                q0, q1, b0, b1 = self.run_slices[r_idx]
                if b0 <= b_idx < b1:
                    q_a = q0 + (b_idx - b0)
                    if b_idx + 1 < b1:
                        return 0.5 * (
                            float(self.alt_nlog10_errs[q_a])
                            + float(self.alt_nlog10_errs[q_a + 1])
                        )
                    if r_idx + 1 < len(self.run_slices):
                        q_b = self.run_slices[r_idx + 1][0]
                        return 0.5 * (
                            float(self.alt_nlog10_errs[q_a])
                            + float(self.alt_nlog10_errs[q_b])
                        )
                    return float(self.alt_nlog10_errs[q_a])
            return 0.0
        for q0, q1, b0, b1 in self.run_slices:
            if b0 <= b_idx < b1:
                q_a = q0 + (b_idx - b0)
                if b_idx + 1 < b1:
                    return 0.5 * (
                        float(self.alt_nlog10_errs[q_a])
                        + float(self.alt_nlog10_errs[q_a + 1])
                    )
                return float(self.alt_nlog10_errs[q_a])
        return 0.0


@dataclass(frozen=True, slots=True)
class ConsensusPathMatch:
    """Scored alignment of an RNA path or observation against a candidate isoform path.

    Separates overall bounding span (``cand_lo``, ``cand_hi``) and edit
    compatibility from ``covered_blocks`` (the candidate half-open intervals
    where the query actually observed aligned bases, excluding deleted
    candidate positions; #1127).
    """

    cand_lo: int
    cand_hi: int
    edits: int
    aligned_bases: int
    contained: bool
    covered_blocks: tuple[tuple[int, int], ...]


@dataclass(frozen=True, slots=True)
class CandidateMatchIndex:
    """Reusable O(#exons) run index for edit-tolerant candidate matching."""

    runs: tuple[PositionRun, ...]
    runs_by_cs: dict[tuple[str, str], tuple[tuple[int, ...], tuple[int, ...], tuple[PositionRun, ...]]]
    intron_spans: tuple[IntronSpan, ...]
    introns: frozenset[tuple[Any, ...]]
    has_duplicates: bool
    pos_map: dict[Position, int] | None = None
    explicit_break_introns: frozenset[tuple[Any, ...]] = frozenset()

    @classmethod
    def from_positions(
        cls,
        positions: Sequence[Position | None],
        *,
        breaks: Sequence[BreakEntry] | None = None,
        min_intron_gap: int = MIN_INTRON_GAP,
        intron_spans: Sequence[IntronSpan] | None = None,
        introns: set[tuple[Any, ...]] | frozenset[tuple[Any, ...]] | None = None,
        pos_map: dict[Position, int] | None = None,
    ) -> CandidateMatchIndex:
        """Build a reusable run-based match index from ``positions``."""
        path_pos = ensure_path_positions(positions)
        resolved_breaks = path_pos.breaks if breaks is None else tuple(breaks)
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
            observation_intron_spans(
                path_pos, breaks=resolved_breaks, min_intron_gap=min_intron_gap
            )
            if intron_spans is None
            else tuple(intron_spans)
        )
        intron_set = (
            frozenset(j for _qa, _qb, j in spans) if introns is None else frozenset(introns)
        )
        explicit_n_pairs = {(i, j) for i, j, kind in resolved_breaks if kind == "N"}
        explicit_break_introns = frozenset(
            j for qa, qb, j in spans if (qa, qb) in explicit_n_pairs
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
            explicit_break_introns=explicit_break_introns,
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
    sole_segment_id: tuple[Any, ...] | None = None


@dataclass(frozen=True, slots=True)
class TiledSpliceGroup:
    """Maximal splice-compatible component group ready for columnar consensus polishing."""

    contig: str
    strand: str
    chain: tuple[tuple[Any, ...], ...]
    observations: tuple[RnaObservation, ...]
    distinct_fragments: int
    sort_key: tuple[Any, ...]
    shared_core_keys: frozenset[str] = frozenset()


@dataclass(frozen=True, slots=True)
class PolishedIsoformPath:
    """Consensus path emitted from a splice-compatible haplotype group with fragment support."""

    sequence: str
    positions: PathPositions
    base_support: tuple[int, ...]
    deletion_support: dict[Position, int]
    cluster_fragments: int
    gap_bridge_support: dict[tuple[Position, Position], int] = field(default_factory=dict)
    read_groups: frozenset[str | None] = frozenset()


def observation_intron_spans(
    positions: Sequence[Position | None],
    *,
    breaks: Sequence[BreakEntry] | None = None,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[IntronSpan, ...]:
    """Return ordered ``(prev_q_last, next_q_first, junction)`` intron/structural spans.

    Follows explicit SAM ``CIGAR N`` vs ``D`` evidence from ``breaks`` when
    present (inheriting ``positions.breaks`` when ``breaks is None`` and
    ``positions`` is a :class:`PathPositions`):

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
    resolved_breaks = (
        positions.breaks
        if breaks is None and isinstance(positions, PathPositions)
        else (breaks or ())
    )
    break_kinds = {(i, j): kind for i, j, kind in resolved_breaks} if resolved_breaks else None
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
    breaks: Sequence[BreakEntry] | None = None,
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


def _same_segment_alt_placement(obs_a: RnaObservation, obs_b: RnaObservation) -> bool:
    """Return True if two observations are distinct-span placements of the same segment."""
    if obs_a.identity != obs_b.identity or obs_a.key[:-1] == obs_b.key[:-1]:
        return False
    return tuple(
        (r[2], r[3], r[4], r[5]) for r in position_runs(obs_a.positions)
    ) != tuple((r[2], r[3], r[4], r[5]) for r in position_runs(obs_b.positions))


def split_overlapping_components(
    cluster_obs: Sequence[RnaObservation],
    *,
    min_overlap: int = 1,
    notes: set[str] | None = None,
) -> list[list[RnaObservation]]:
    """Partition observations sharing a splice chain into overlap-connected components.

    Enforces ``min_overlap`` (clipped by the shorter observation's placed length)
    so incidental 1–3 bp overlaps never bridge unrelated piles when a stricter
    overlap is requested, and never merges distinct alternative placements of
    the same segment directly with each other (recording
    ``"incompatible_segment_placements_retained_as_alternatives"`` in ``notes``).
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

    obs_exons_by_cs: list[dict[tuple[str, str], tuple[tuple[int, int], ...]]] = []
    obs_placed_len: list[int] = []
    collinear_all = True
    single_cs: tuple[str, str] | None = None

    for obs in cluster_obs:
        by_cs_raw: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
        for _q0, _q1, contig, low, high, strand in position_runs(obs.positions):
            by_cs_raw[(contig, strand)].append((low, high))
        merged_map = {cs: tuple(merge_intervals(iv)) for cs, iv in by_cs_raw.items()}
        obs_exons_by_cs.append(merged_map)
        obs_placed_len.append(
            sum(hi - lo for ivs in merged_map.values() for lo, hi in ivs)
        )
        if len(merged_map) != 1:
            collinear_all = False
        else:
            cs_only = next(iter(merged_map))
            if single_cs is None:
                single_cs = cs_only
            elif single_cs != cs_only:
                collinear_all = False

    if collinear_all and single_cs is not None:
        # Collinear fast path: O(n log n) sweep keeping at most 2 distinct-segment
        # max-g_hi representatives per active component root so deep piles stay linear.
        exons_list = [m[single_cs] for m in obs_exons_by_cs]
        g_bounds = [(ivs[0][0], ivs[-1][1]) for ivs in exons_list]
        order = sorted(range(n), key=lambda idx: (g_bounds[idx][0], g_bounds[idx][1], idx))
        # root -> list of up to 2 representative indices (distinct obs.identity) sorted by -g_hi
        active_reps: dict[int, list[int]] = {}
        active_max_hi: dict[int, int] = {}

        def _merge_reps(reps_a: Sequence[int], reps_b: Sequence[int]) -> list[int]:
            combined = sorted(set(reps_a) | set(reps_b), key=lambda idx: (-g_bounds[idx][1], idx))
            kept: list[int] = []
            seen_seg: set[tuple[Any, ...]] = set()
            for idx in combined:
                seg = cluster_obs[idx].identity
                if seg in seen_seg:
                    continue
                seen_seg.add(seg)
                kept.append(idx)
                if len(kept) == 2:
                    break
            return kept

        for cur in order:
            cur_lo, cur_hi = g_bounds[cur]
            cur_exons = exons_list[cur]
            cur_len = obs_placed_len[cur]
            cur_obs = cluster_obs[cur]

            expired = [r for r, max_hi in active_max_hi.items() if max_hi <= cur_lo]
            for r in expired:
                del active_reps[r]
                del active_max_hi[r]

            matched_roots: list[int] = []
            for r, reps in list(active_reps.items()):
                for rep in reps:
                    if g_bounds[rep][1] <= cur_lo:
                        continue
                    need = max(1, min(min_overlap, cur_len, obs_placed_len[rep]))
                    if (min(g_bounds[rep][1], cur_hi) - cur_lo) < need:
                        continue
                    if shared_interval_bases(cur_exons, exons_list[rep]) < need:
                        continue
                    if _same_segment_alt_placement(cur_obs, cluster_obs[rep]):
                        if notes is not None:
                            notes.add("incompatible_segment_placements_retained_as_alternatives")
                        continue
                    matched_roots.append(r)
                    break

            if not matched_roots:
                active_reps[cur] = [cur]
                active_max_hi[cur] = cur_hi
            else:
                target = matched_roots[0]
                merged_rep_list: list[int] = [cur]
                for r in matched_roots:
                    merged_rep_list.extend(active_reps.pop(r))
                    active_max_hi.pop(r, None)
                    union(target, r)
                union(target, cur)
                new_root = find(cur)
                reps_final = _merge_reps(merged_rep_list, ())
                active_reps[new_root] = reps_final
                active_max_hi[new_root] = g_bounds[reps_final[0]][1]
    else:
        # Multi-contig / chimeric fallback: pair any observations overlapping on a shared (contig, strand).
        by_cs: dict[tuple[str, str], list[tuple[int, int, int]]] = defaultdict(list)
        for idx, merged_map in enumerate(obs_exons_by_cs):
            for cs, ivs in merged_map.items():
                by_cs[cs].append((ivs[0][0], ivs[-1][1], idx))
        candidate_pairs: set[tuple[int, int]] = set()
        for intervals in by_cs.values():
            intervals.sort()
            active_list: list[tuple[int, int]] = []  # (high, idx)
            for low, high, idx in intervals:
                active_list = [(h, i) for h, i in active_list if h > low]
                for _h, other in active_list:
                    a, b = (other, idx) if other < idx else (idx, other)
                    candidate_pairs.add((a, b))
                active_list.append((high, idx))
        for a, b in candidate_pairs:
            if find(a) == find(b):
                continue
            need = max(1, min(min_overlap, obs_placed_len[a], obs_placed_len[b]))
            shared = 0
            map_a = obs_exons_by_cs[a]
            map_b = obs_exons_by_cs[b]
            for cs, ivs_a in map_a.items():
                ivs_b = map_b.get(cs)
                if ivs_b is not None:
                    shared += shared_interval_bases(ivs_a, ivs_b)
                    if shared >= need:
                        break
            if shared < need:
                continue
            if _same_segment_alt_placement(cluster_obs[a], cluster_obs[b]):
                if notes is not None:
                    notes.add("incompatible_segment_placements_retained_as_alternatives")
                continue
            union(a, b)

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
    obs_records: list[tuple[RnaObservation, str, str, tuple[tuple[Any, ...], ...], bool]] = []
    locus_introns_raw: dict[tuple[str, str], set[tuple[Any, ...]]] = defaultdict(set)
    for obs in observations:
        cs = observation_contig_strand(obs.positions)
        if cs is None:
            continue
        chain = observation_splice_chain(
            obs.positions, breaks=obs.breaks, min_intron_gap=min_intron_gap
        )
        collinear = not any(j and j[0] in _NON_COLLINEAR_TAGS for j in chain)
        obs_records.append((obs, cs[0], cs[1], chain, collinear))
        if collinear and chain:
            locus_introns_raw[cs].update(chain)

    # Index observed introns per (contig, strand) so exon reads strictly outside
    # an intron stay in separate splice-graph nodes from intron-retaining reads
    # that physically span across that splice junction.
    locus_intron_index: dict[
        tuple[str, str], tuple[tuple[int, ...], tuple[int, ...], tuple[tuple[Any, ...], ...]]
    ] = {}
    for cs, iset in locus_introns_raw.items():
        ordered = tuple(sorted(iset, key=lambda j: (j[1], j[2])))
        los: list[int] = []
        max_his: list[int] = []
        cur_max = -1
        for j in ordered:
            los.append(j[1])
            if j[2] > cur_max:
                cur_max = j[2]
            max_his.append(cur_max)
        locus_intron_index[cs] = (tuple(los), tuple(max_his), ordered)

    by_chain: dict[tuple[Any, ...], list[RnaObservation]] = defaultdict(list)
    for obs, contig, strand, chain, collinear in obs_records:
        crossed: tuple[tuple[Any, ...], ...] = ()
        if collinear:
            idx_entry = locus_intron_index.get((contig, strand))
            if idx_entry is not None:
                obs_runs = position_runs(obs.positions)
                g_lo = min(r[3] for r in obs_runs)
                g_hi = max(r[4] for r in obs_runs)
                idx_los, idx_max_his, ordered_introns = idx_entry
                start = bisect_right(idx_max_his, g_lo)
                end = bisect_left(idx_los, g_hi)
                if start < end:
                    obs_intron_set = frozenset(chain)
                    crossed = tuple(
                        j
                        for j in ordered_introns[start:end]
                        if j not in obs_intron_set and j[1] < g_hi and j[2] > g_lo
                    )
        by_chain[(contig, strand, chain, crossed)].append(obs)

    collinear_by_cs: dict[tuple[str, str], list[SpliceComponent]] = defaultdict(list)
    standalone_groups: list[TiledSpliceGroup] = []
    comp_id_counter = 0

    for (contig, strand, chain, _crossed), chain_obs in by_chain.items():
        collinear = not any(j and j[0] in _NON_COLLINEAR_TAGS for j in chain)
        intron_set = frozenset(chain)
        for comp_idx, comp_obs in enumerate(
            split_overlapping_components(chain_obs, min_overlap=min_overlap, notes=notes)
        ):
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
            seg_ids = {o.identity for o in comp_obs}
            sole_seg = next(iter(seg_ids)) if len(seg_ids) == 1 else None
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
                    sole_segment_id=sole_seg,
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
                    if u.sole_segment_id is not None and u.sole_segment_id == v.sole_segment_id:
                        if notes is not None:
                            notes.add("incompatible_segment_placements_retained_as_alternatives")
                        continue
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
        struct_sole_seg: list[tuple[Any, ...] | None] = []
        for s in maximal_structs:
            s_segs = {o.identity for nid in s[5] for o in comps[nid].observations}
            struct_sole_seg.append(next(iter(s_segs)) if len(s_segs) == 1 else None)
        ambiguous_partials: list[int] = []

        for cid_idx, comp in enumerate(comps):
            core_targets = [
                m_idx for m_idx, s in enumerate(maximal_structs) if cid_idx in s[5]
            ]
            if core_targets:
                continue
            need_recruit = max(1, min(min_overlap, comp.placed_length))
            compat_targets = [
                m_idx
                for m_idx, (m_chain, m_introns, m_lo, m_hi, m_exons, _m_nodes) in enumerate(
                    maximal_structs
                )
                if m_lo < comp.g_hi
                and comp.g_lo < m_hi
                and not (
                    comp.sole_segment_id is not None
                    and comp.sole_segment_id == struct_sole_seg[m_idx]
                )
                and are_splice_compatible(
                    comp.chain, comp.intron_set, comp.g_lo, comp.g_hi,
                    m_chain, m_introns, m_lo, m_hi,
                )
                and shared_interval_bases(comp.exon_intervals, m_exons) >= need_recruit
            ]
            if len(compat_targets) == 1:
                recruited_nodes[compat_targets[0]].add(cid_idx)
            else:
                ambiguous_partials.append(cid_idx)

        core_usage = Counter(nid for s in maximal_structs for nid in s[5])
        shared_core_nodes = {nid for nid, cnt in core_usage.items() if cnt >= 2}

        for m_idx, (m_chain, _m_introns, m_lo, m_hi, _m_exons, _core) in enumerate(maximal_structs):
            obs_list: list[RnaObservation] = []
            seen_keys: set[str] = set()
            shared_keys: set[str] = set()
            for nid in sorted(recruited_nodes[m_idx]):
                is_shared_core = nid in shared_core_nodes
                for o in comps[nid].observations:
                    if is_shared_core:
                        shared_keys.add(o.key)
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
                    shared_core_keys=frozenset(shared_keys),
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
    calibration: LibraryCalibration | None = None,
    weight_luts: tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float] | None = None,
) -> ProjectedObservation | None:
    """Project an ``RnaObservation`` onto ``backbone`` in O(#exons) with calibrated error weights."""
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
    seq_len = len(seq)
    seq_codes = _ASCII_TO_CODE[np.frombuffer(seq.encode("latin1"), dtype=np.uint8)]
    p_lut, llr_lut, alt_lut, missing_p, missing_llr, missing_alt = (
        _calibration_weight_luts(calibration) if weight_luts is None else weight_luts
    )
    quals = obs.qualities
    if not quals:
        p_err = np.full(seq_len, missing_p, dtype=np.float64)
        llr_weights = np.full(seq_len, missing_llr, dtype=np.float64)
        alt_nlog10_errs = np.full(seq_len, missing_alt, dtype=np.float64)
    else:
        q_arr: np.ndarray | None = None
        if len(quals) >= seq_len:
            try:
                q_arr = np.asarray(quals[:seq_len], dtype=np.int32)
            except (TypeError, ValueError):
                q_arr = None
        if q_arr is not None:
            np.clip(q_arr, 0, 93, out=q_arr)
            p_err = p_lut[q_arr]
            llr_weights = llr_lut[q_arr]
            alt_nlog10_errs = alt_lut[q_arr]
        else:
            p_err = calibrated_base_error_rates(quals, seq_len, calibration=calibration)
            llr_weights = np.log10((1.0 - p_err) / (p_err / 3.0))
            alt_nlog10_errs = -np.log10(p_err)

    cal_indel_floor = (
        DEFAULT_DELETION_ERROR_RATE
        if calibration is None
        else max(DEFAULT_DELETION_ERROR_RATE, _clamp_error_rate(calibration.effective_base_error_rate))
    )

    run_slices: list[tuple[int, int, int, int]] = []
    min_idx = projected[0][2]
    max_idx = projected[0][3] - 1
    monotonic = True
    prev_b1 = -1
    extra_bases: list[tuple[int, str, float, float]] = []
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
                extra_bases.append(
                    (
                        b0 + int(rel),
                        seq[q_pos],
                        float(llr_weights[q_pos]),
                        float(alt_nlog10_errs[q_pos]),
                    )
                )

    covered_sorted = (
        None if monotonic else merge_intervals((b0, b1) for _q0, _q1, b0, b1 in run_slices)
    )

    insertions: dict[int, tuple[str, float, float]] = {}
    gap_bridges: list[tuple[int, int]] = []
    cross_bridges: list[tuple[int, int]] = []
    del_spans: list[tuple[int, int, float, float]] = []
    obs_break_kinds: list[tuple[int, int, str]] = []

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
        kind = None if break_kinds is None else break_kinds.get((q_a, q_b))
        if kind is not None:
            obs_break_kinds.append((idx_a, idx_b, kind))
        if q_b > q_a + 1:
            ins_seq = seq[q_a + 1 : q_b]
            raw_ins_p = _clamp_error_rate(
                float(p_err[q_a + 1])
                if q_b == q_a + 2
                else float(p_err[q_a + 1 : q_b].mean())
            )
            ins_p = _clamp_error_rate(max(raw_ins_p, cal_indel_floor * 0.5))
            insertions[idx_a] = (ins_seq, -log10(ins_p), -log10(raw_ins_p))
        if c_a != c_b or s_a != s_b:
            continue
        genomic_gap = (lo_b - hi_a) if s_a == "+" else (lo_a - hi_b)
        if genomic_gap < 0:
            continue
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
            flank_p = max(float(p_err[q_a]), float(p_err[q_b]), cal_indel_floor)
            del_p = _clamp_error_rate(flank_p)
            del_llr = _base_llr(del_p)
            del_alt_err = _alt_nlog10_err(del_p)
            if covered_sorted is None:
                del_spans.append((idx_a + 1, idx_b, del_llr, del_alt_err))
            else:
                for sub_lo, sub_hi in _subtract_intervals(idx_a + 1, idx_b, covered_sorted):
                    del_spans.append((sub_lo, sub_hi, del_llr, del_alt_err))

    first_q0 = projected[0][0]
    last_q1 = projected[-1][1]
    left_clip = (
        seq[:first_q0]
        if first_q0 > 0 and all(p is None for p in obs.positions[:first_q0])
        else ""
    )
    right_clip = (
        seq[last_q1:]
        if last_q1 < seq_len and all(p is None for p in obs.positions[last_q1:])
        else ""
    )

    return ProjectedObservation(
        obs_key=obs.key,
        fid=fid,
        read_group=observation_read_group(obs),
        lo=min_idx,
        hi=max_idx,
        run_slices=tuple(run_slices),
        run_b_starts=tuple(r[2] for r in run_slices),
        monotonic=monotonic,
        seq_codes=seq_codes,
        llr_weights=llr_weights,
        alt_nlog10_errs=alt_nlog10_errs,
        extra_bases=tuple(extra_bases),
        del_spans=tuple(del_spans),
        insertions=insertions,
        gap_bridges=tuple(gap_bridges),
        cross_bridges=tuple(cross_bridges),
        sequence=seq,
        left_clip=left_clip,
        right_clip=right_clip,
        break_kinds=tuple(obs_break_kinds),
    )


@dataclass(frozen=True, slots=True)
class FragmentSiteResolution:
    """Per-fragment resolved base and insertion calls for multi-observation fragments (#1121)."""

    f_lo: int
    win_codes: np.ndarray  # int8, shape (span,), -1 for abstained/uncovered, 0..4 for winning code
    extra_resolved: dict[int, str]
    ins_resolved: dict[int, str | None]  # idx -> winning ins_seq, "" for no-ins, None for tie
    span_right: np.ndarray  # bool_, shape (span,)

    def allele_at(self, b_idx: int) -> str | None:
        if b_idx < self.f_lo or b_idx >= self.f_lo + self.win_codes.size:
            return None
        extra = self.extra_resolved.get(b_idx)
        if extra is not None:
            return extra
        code = int(self.win_codes[b_idx - self.f_lo])
        return None if code < 0 else CODE_TO_ALLELE[code]

    def insertion_at(self, b_idx: int) -> str | None:
        if b_idx in self.ins_resolved:
            return self.ins_resolved[b_idx]
        if self.f_lo <= b_idx < self.f_lo + self.span_right.size and bool(
            self.span_right[b_idx - self.f_lo]
        ):
            return ""
        return None


@dataclass(frozen=True, slots=True)
class PhasedHaplotypeGroup:
    """One phased or explicitly unphased subset of observations ready for polishing."""

    members: tuple[ProjectedObservation, ...]
    masked_base_indices: frozenset[int] = frozenset()
    masked_ins_indices: frozenset[int] = frozenset()


@dataclass(slots=True)
class ColumnarVotes:
    """Vectorized per-position fragment counts, calibrated LLR scores, and sparse indels."""

    counts: np.ndarray  # int32, shape (L, 5)
    llr_scores: np.ndarray  # float64, shape (L, 5)
    alt_nlog10_errs: np.ndarray  # float64, shape (L, 5)
    covering: np.ndarray  # int32, shape (L,)
    non_del_covering: np.ndarray  # int32, shape (L,)
    span_right_covering: np.ndarray  # int32, shape (L,): distinct frags spanning (idx, idx+1)
    bridge_diff: np.ndarray  # int32, shape (L + 1,)
    ins_frags: dict[int, dict[str, dict[int, float]]]  # idx -> ins_seq -> {fid: max_nlog10_err}
    gap_frags: dict[tuple[int, int], set[int]]
    extra_frags: dict[int, dict[str, set[int]]]
    extra_llrs: dict[int, dict[str, float]]
    extra_alt_errs: dict[int, dict[str, float]]
    multi_frag_resolutions: dict[int, FragmentSiteResolution] = field(default_factory=dict)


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


def _expand_del_spans(
    spans: Sequence[tuple[int, int, float, float]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Expand deletion spans ``(d0, d1, llr, alt_err)`` into flat index and weight arrays."""
    if len(spans) == 1:
        d0, d1, llr, alt_err = spans[0]
        n = d1 - d0
        if n == 1:
            return (
                np.array([d0], dtype=np.intp),
                np.array([llr], dtype=np.float64),
                np.array([alt_err], dtype=np.float64),
            )
        return (
            np.arange(d0, d1, dtype=np.intp),
            np.full(n, llr, dtype=np.float64),
            np.full(n, alt_err, dtype=np.float64),
        )
    arr = np.asarray(spans, dtype=np.float64)
    starts = arr[:, 0].astype(np.intp)
    lens = arr[:, 1].astype(np.intp) - starts
    llrs = arr[:, 2]
    errs = arr[:, 3]
    if np.all(lens == 1):
        return starts, llrs, errs
    ends = np.cumsum(lens)
    total = int(ends[-1])
    base = np.arange(total, dtype=np.intp)
    starts_in_flat = ends - lens
    idx = base + np.repeat(starts - starts_in_flat, lens)
    return idx, np.repeat(llrs, lens), np.repeat(errs, lens)


def accumulate_cluster_votes(
    members: Sequence[ProjectedObservation],
    backbone_len: int,
    *,
    need_bridges: bool = False,
    need_gaps: bool = False,
) -> ColumnarVotes:
    """Accumulate per-fragment votes and calibrated Bayesian LLR weights into ``(L, 5)`` arrays.

    Enforces strict per-fragment independence: overlapping paired-end mates or
    alternative placements belonging to the same fragment contribute at most
    one allele vote and one (maximum-confidence) LLR weight per backbone
    position. When two observations of the same fragment disagree at a site,
    the higher-confidence call wins; exact ties cast zero votes at that site.
    """
    counts = np.zeros((backbone_len, 5), dtype=np.int32)
    llr_scores = np.zeros((backbone_len, 5), dtype=np.float64)
    alt_nlog10_errs = np.zeros((backbone_len, 5), dtype=np.float64)
    covering = np.zeros(backbone_len, dtype=np.int32)
    non_del_covering = np.zeros(backbone_len, dtype=np.int32)
    bridge_diff = (
        np.zeros(backbone_len + 1, dtype=np.int32)
        if need_bridges
        else np.empty(0, dtype=np.int32)
    )
    ins_frags: dict[int, dict[str, dict[int, float]]] = {}
    gap_frags: dict[tuple[int, int], set[int]] = {}
    extra_frags: dict[int, dict[str, set[int]]] = {}
    extra_llrs: dict[int, dict[str, float]] = {}
    extra_alt_errs: dict[int, dict[str, float]] = {}

    frag_obs_count = Counter(m.fid for m in members)
    multi_by_fid: dict[int, list[ProjectedObservation]] = defaultdict(list)

    flat_len = backbone_len * 5
    key_chunks: list[np.ndarray] = []
    llr_chunks: list[np.ndarray] = []
    err_chunks: list[np.ndarray] = []
    extra_cov_chunks: list[np.ndarray] = []
    buffered_bases = 0
    bridge_inc: list[int] = []
    bridge_dec: list[int] = []
    single_end_his: list[int] = []

    def _flush_chunks() -> None:
        nonlocal buffered_bases
        if not key_chunks:
            return
        all_keys = key_chunks[0] if len(key_chunks) == 1 else np.concatenate(key_chunks)
        all_llrs = llr_chunks[0] if len(llr_chunks) == 1 else np.concatenate(llr_chunks)
        all_errs = err_chunks[0] if len(err_chunks) == 1 else np.concatenate(err_chunks)
        u_counts = (
            np.bincount(all_keys, minlength=flat_len).astype(np.int32).reshape(backbone_len, 5)
        )
        u_llrs = (
            np.bincount(all_keys, weights=all_llrs, minlength=flat_len).reshape(backbone_len, 5)
        )
        u_errs = (
            np.bincount(all_keys, weights=all_errs, minlength=flat_len).reshape(backbone_len, 5)
        )
        counts[...] += u_counts
        llr_scores[...] += u_llrs
        alt_nlog10_errs[...] += u_errs
        non_del_u = u_counts[:, 1:5].sum(axis=1, dtype=np.int32)
        non_del_covering[...] += non_del_u
        covering[...] += non_del_u + u_counts[:, 0]
        key_chunks.clear()
        llr_chunks.clear()
        err_chunks.clear()
        buffered_bases = 0

    def _record_extra(b_pos: int, ch: str, llr_w: float, alt_e: float, fid_val: int) -> None:
        emap = extra_frags.get(b_pos)
        if emap is None:
            extra_frags[b_pos] = {ch: {fid_val}}
        else:
            fset = emap.get(ch)
            if fset is None:
                emap[ch] = {fid_val}
            else:
                fset.add(fid_val)
        el = extra_llrs.get(b_pos)
        if el is None:
            extra_llrs[b_pos] = {ch: llr_w}
        else:
            el[ch] = el.get(ch, 0.0) + llr_w
        ee = extra_alt_errs.get(b_pos)
        if ee is None:
            extra_alt_errs[b_pos] = {ch: alt_e}
        else:
            ee[ch] = ee.get(ch, 0.0) + alt_e

    for m in members:
        fid = m.fid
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

        if m.insertions:
            for idx, (ins_seq, cal_err, _raw_err) in m.insertions.items():
                imap = ins_frags.get(idx)
                if imap is None:
                    ins_frags[idx] = {ins_seq: {fid: cal_err}}
                else:
                    fmap = imap.get(ins_seq)
                    if fmap is None:
                        imap[ins_seq] = {fid: cal_err}
                    elif cal_err > fmap.get(fid, -1.0):
                        fmap[fid] = cal_err

        single_end_his.append(m.hi)
        q_idx, b_idx = _expand_runs(m.run_slices)
        c = m.seq_codes[q_idx]
        if m.extra_bases:
            valid = c != CODE_OTHER
            extra_cov_chunks.append(b_idx[~valid])
            q_idx, b_idx, c = q_idx[valid], b_idx[valid], c[valid]
            for b_pos, ch, llr_w, alt_e in m.extra_bases:
                _record_extra(b_pos, ch, llr_w, alt_e, fid)
        key_chunks.append(b_idx * 5 + c)
        llr_chunks.append(m.llr_weights[q_idx])
        err_chunks.append(m.alt_nlog10_errs[q_idx])
        buffered_bases += b_idx.size
        if m.del_spans:
            d_idx, d_llr, d_err = _expand_del_spans(m.del_spans)
            key_chunks.append(d_idx * 5)
            llr_chunks.append(d_llr)
            err_chunks.append(d_err)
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

    # For single-observation monotonic fragments, every non-deleted base except
    # the rightmost placed base m.hi physically spans across (idx, idx+1) (#1126).
    span_right_covering = non_del_covering.copy()
    if single_end_his:
        end_counts = np.bincount(
            np.asarray(single_end_his, dtype=np.intp), minlength=backbone_len
        ).astype(np.int32)
        span_right_covering -= end_counts

    # Multi-observation fragments (overlapping mates or alternative placements):
    # each fragment contributes at most ONE allele vote and ONE max confidence weight per site
    # for both base calls and insertions (#1121).
    multi_frag_resolutions: dict[int, FragmentSiteResolution] = {}
    for fid, f_members in multi_by_fid.items():
        f_lo = min(m.lo for m in f_members)
        f_hi = max(m.hi for m in f_members) + 1
        span = f_hi - f_lo
        frag_llr = np.zeros((span, 5), dtype=np.float64)
        frag_err = np.zeros((span, 5), dtype=np.float64)
        frag_span_right = np.zeros(span, dtype=np.bool_)
        frag_extra: dict[int, dict[str, tuple[float, float]]] = {}
        for m in f_members:
            codes = m.seq_codes
            if m.monotonic:
                q_idx, b_idx = _expand_runs(m.run_slices)
                span_mask = b_idx < m.hi
                if np.any(span_mask):
                    frag_span_right[b_idx[span_mask] - f_lo] = True
                c = codes[q_idx]
                if m.extra_bases:
                    valid = c != CODE_OTHER
                    q_idx, b_idx, c = q_idx[valid], b_idx[valid], c[valid]
                    for b_pos, ch, llr_w, alt_e in m.extra_bases:
                        ed = frag_extra.setdefault(b_pos, {})
                        prev = ed.get(ch)
                        if prev is None or llr_w > prev[0]:
                            ed[ch] = (llr_w, alt_e)
                rel = b_idx - f_lo
                np.maximum.at(frag_llr, (rel, c), m.llr_weights[q_idx])
                np.maximum.at(frag_err, (rel, c), m.alt_nlog10_errs[q_idx])
            else:
                obs_bmap: dict[int, tuple[int, str, float, float]] = {}
                for q0, q1, b0, b1 in m.run_slices:
                    for k in range(q1 - q0):
                        q_pos = q0 + k
                        b_pos = b0 + k
                        obs_bmap[b_pos] = (
                            int(codes[q_pos]),
                            m.sequence[q_pos],
                            float(m.llr_weights[q_pos]),
                            float(m.alt_nlog10_errs[q_pos]),
                        )
                for b_pos, (code, ch, llr_w, alt_e) in obs_bmap.items():
                    if b_pos < m.hi:
                        frag_span_right[b_pos - f_lo] = True
                    if code != CODE_OTHER:
                        rel_i = b_pos - f_lo
                        if llr_w > frag_llr[rel_i, code]:
                            frag_llr[rel_i, code] = llr_w
                        if alt_e > frag_err[rel_i, code]:
                            frag_err[rel_i, code] = alt_e
                    else:
                        ed = frag_extra.setdefault(b_pos, {})
                        prev = ed.get(ch)
                        if prev is None or llr_w > prev[0]:
                            ed[ch] = (llr_w, alt_e)
            if m.del_spans:
                d_idx, d_llr, d_err = _expand_del_spans(m.del_spans)
                rel_d = d_idx - f_lo
                frag_llr[rel_d, CODE_DEL] = np.maximum(frag_llr[rel_d, CODE_DEL], d_llr)
                frag_err[rel_d, CODE_DEL] = np.maximum(frag_err[rel_d, CODE_DEL], d_err)

        rounded_llr = np.round(frag_llr, 6)
        max_llr = rounded_llr.max(axis=1)
        is_max = (rounded_llr == max_llr[:, None]) & (max_llr[:, None] > 0.0)
        n_winners = is_max.sum(axis=1)
        unambiguous = np.asarray(n_winners == 1, dtype=np.bool_)

        win_codes_arr = np.full(span, -1, dtype=np.int8)
        extra_resolved: dict[int, str] = {}
        if frag_extra:
            for b_pos, ed in frag_extra.items():
                rel_i = b_pos - f_lo
                unambiguous[rel_i] = False
                best_l = float(max_llr[rel_i])
                winners_std = (
                    [k for k in range(5) if float(rounded_llr[rel_i, k]) == best_l]
                    if best_l > 0.0
                    else []
                )
                ext_max_l = max(round(v[0], 6) for v in ed.values())
                if ext_max_l > best_l:
                    ext_winners = [ch for ch, v in ed.items() if round(v[0], 6) == ext_max_l]
                    if len(ext_winners) == 1:
                        ch_win = ext_winners[0]
                        _record_extra(b_pos, ch_win, ed[ch_win][0], ed[ch_win][1], fid)
                        covering[b_pos] += 1
                        non_del_covering[b_pos] += 1
                        extra_resolved[b_pos] = ch_win
                elif best_l > ext_max_l and len(winners_std) == 1:
                    k_win = winners_std[0]
                    counts[b_pos, k_win] += 1
                    llr_scores[b_pos, k_win] += frag_llr[rel_i, k_win]
                    alt_nlog10_errs[b_pos, k_win] += frag_err[rel_i, k_win]
                    covering[b_pos] += 1
                    if k_win != CODE_DEL:
                        non_del_covering[b_pos] += 1
                    win_codes_arr[rel_i] = k_win

        win_rows = np.flatnonzero(unambiguous)
        if win_rows.size:
            win_cols = np.argmax(rounded_llr[win_rows], axis=1)
            abs_rows = win_rows + f_lo
            counts[abs_rows, win_cols] += 1
            llr_scores[abs_rows, win_cols] += frag_llr[win_rows, win_cols]
            alt_nlog10_errs[abs_rows, win_cols] += frag_err[win_rows, win_cols]
            covering[abs_rows] += 1
            non_del_covering[abs_rows] += (win_cols != CODE_DEL)
            win_codes_arr[win_rows] = win_cols.astype(np.int8)

        # Resolve per-fragment insertions across mates/placements identically to base calls (#1121):
        # highest raw confidence wins; exact ties between conflicting sequences (or ins vs no-ins)
        # abstain and cast zero votes (and do not increment span_right_covering as a negative).
        ins_resolved: dict[int, str | None] = {}
        ins_sites = {idx for m in f_members for idx in m.insertions}
        for idx in ins_sites:
            cand_raw: dict[str, float] = {}
            cand_cal: dict[str, float] = {}
            for m in f_members:
                if idx in m.insertions:
                    ins_seq, cal_e, raw_e = m.insertions[idx]
                    if raw_e > cand_raw.get(ins_seq, -1.0):
                        cand_raw[ins_seq] = raw_e
                    if cal_e > cand_cal.get(ins_seq, -1.0):
                        cand_cal[ins_seq] = cal_e
                elif m.hi > idx and m.has_non_del_base_at(idx):
                    no_ins_raw = m.flank_raw_nlog10_at(idx)
                    if no_ins_raw > cand_raw.get("", -1.0):
                        cand_raw[""] = no_ins_raw
            if not cand_raw:
                continue
            rounded_ins = {s: round(v, 6) for s, v in cand_raw.items()}
            best_ins_r = max(rounded_ins.values())
            ins_winners = [s for s, r in rounded_ins.items() if r == best_ins_r]
            if len(ins_winners) == 1:
                win_ins = ins_winners[0]
                ins_resolved[idx] = win_ins
                if win_ins != "":
                    cal_w = cand_cal[win_ins]
                    imap = ins_frags.get(idx)
                    if imap is None:
                        ins_frags[idx] = {win_ins: {fid: cal_w}}
                    else:
                        fmap = imap.get(win_ins)
                        if fmap is None:
                            imap[win_ins] = {fid: cal_w}
                        elif cal_w > fmap.get(fid, -1.0):
                            fmap[fid] = cal_w
            else:
                ins_resolved[idx] = None
                if f_lo <= idx < f_hi:
                    frag_span_right[idx - f_lo] = False

        # Count this fragment once at each position where an observation spanned
        # across (idx, idx+1) and deletion did not win or tie for top confidence.
        del_blocks = (rounded_llr[:, CODE_DEL] > 0.0) & (rounded_llr[:, CODE_DEL] == max_llr)
        if frag_extra:
            for b_pos, ed in frag_extra.items():
                rel_i = b_pos - f_lo
                if del_blocks[rel_i] and max(round(v[0], 6) for v in ed.values()) > float(max_llr[rel_i]):
                    del_blocks[rel_i] = False
        effective_span_right = frag_span_right & ~del_blocks
        span_right_covering[f_lo:f_hi] += effective_span_right
        multi_frag_resolutions[fid] = FragmentSiteResolution(
            f_lo=f_lo,
            win_codes=win_codes_arr,
            extra_resolved=extra_resolved,
            ins_resolved=ins_resolved,
            span_right=effective_span_right,
        )

    return ColumnarVotes(
        counts=counts,
        llr_scores=llr_scores,
        alt_nlog10_errs=alt_nlog10_errs,
        covering=covering,
        non_del_covering=non_del_covering,
        span_right_covering=span_right_covering,
        bridge_diff=bridge_diff,
        ins_frags=ins_frags,
        gap_frags=gap_frags,
        extra_frags=extra_frags,
        extra_llrs=extra_llrs,
        extra_alt_errs=extra_alt_errs,
        multi_frag_resolutions=multi_frag_resolutions,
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


def _expand_marginal_sub_signatures(
    seed_site: int,
    seed_allele: str,
    seed_fids: set[int],
    frag_sigs: Mapping[int, tuple[str | None, ...]],
    n_sites: int,
    min_allele_support: int,
    max_results: int = 64,
) -> list[tuple[str | None, ...]]:
    """Expand maximal supported sub-signatures containing ``(seed_site, seed_allele)`` (#1122, #1129)."""
    results: list[tuple[str | None, ...]] = []
    seen_subs: set[tuple[tuple[int, str], ...]] = set()
    stack: list[tuple[dict[int, str], set[int]]] = [({seed_site: seed_allele}, set(seed_fids))]

    while stack and len(results) < max_results:
        sub, cur_fids = stack.pop()
        changed = True
        while changed:
            changed = False
            for j in range(n_sites):
                if j in sub:
                    continue
                by_val: dict[str, set[int]] = defaultdict(set)
                for fid in cur_fids:
                    v = frag_sigs[fid][j]
                    if v is not None:
                        by_val[v].add(fid)
                if len(by_val) == 1:
                    only_v, v_fids = next(iter(by_val.items()))
                    if len(v_fids) >= min_allele_support:
                        sub = dict(sub)
                        sub[j] = only_v
                        cur_fids = v_fids
                        changed = True

        sub_key = tuple(sorted(sub.items()))
        if sub_key in seen_subs:
            continue
        seen_subs.add(sub_key)

        best_j = -1
        best_max_c = 0
        best_branches: list[tuple[str, set[int]]] = []
        for j in range(n_sites):
            if j in sub:
                continue
            by_val = defaultdict(set)
            for fid in cur_fids:
                v = frag_sigs[fid][j]
                if v is not None:
                    by_val[v].add(fid)
            supported_vals = [
                (v, fset) for v, fset in sorted(by_val.items()) if len(fset) >= min_allele_support
            ]
            if supported_vals:
                max_c = max(len(fset) for _, fset in supported_vals)
                if max_c > best_max_c:
                    best_max_c = max_c
                    best_j = j
                    best_branches = supported_vals

        if best_j >= 0:
            for v, fset in reversed(best_branches):
                next_sub = dict(sub)
                next_sub[best_j] = v
                stack.append((next_sub, fset))
        else:
            results.append(tuple(sub.get(i) for i in range(n_sites)))
    return results


def _detect_conflicting_phase_sites(
    frag_sigs: Mapping[int, tuple[str | None, ...]],
    segregating_sites: Sequence[tuple[str, int, set[str]]],
    votes: ColumnarVotes | None,
    min_allele_support: int,
    max_sites: int = 32,
) -> set[int]:
    """Identify segregating sites with real mutually-exclusive phase structure (#1129).

    When no complete signature reaches ``min_allele_support`` (e.g. a few
    phased SNPs mixed with a third variable site or dozens of noisy long-read
    error positions), detects site pairs ``(i, j)`` where either:

    - the independent-site majority pair ``(maj[i], maj[j])`` has zero
      supporting spanning fragments while at least two other pairs each have
      ``>= min_allele_support`` fragments, or
    - two allele-disjoint pairs ``(a1, b1)`` and ``(a2, b2)`` each have
      ``>= min_allele_support`` fragments while both recombinants ``(a1, b2)``
      and ``(a2, b1)`` have zero spanning fragments.

    Uncorrelated random long-read error sites have strongly supported
    ``(Ref, Ref)`` majority pairs and return an empty set so noisy single-isoform
    clusters polish cleanly without shattering.
    """
    n_sites = len(segregating_sites)
    if n_sites < 2:
        return set()

    # Determine the independent-site consensus allele (matching polish_haplotype_cluster)
    # and minor-allele support per site to bound pairwise checks on long noisy clusters.
    site_counts: list[dict[str, int]] = []
    maj_alleles: list[str | None] = []
    minor_support: list[tuple[int, int]] = []
    for k, (kind, idx, _valid) in enumerate(segregating_sites):
        ac: dict[str, int] = defaultdict(int)
        for sig in frag_sigs.values():
            v = sig[k]
            if v is not None:
                ac[v] += 1
        site_counts.append(ac)
        if len(ac) < 2:
            maj_alleles.append(next(iter(ac), None))
            continue
        counts_sorted = sorted(ac.values(), reverse=True)
        if counts_sorted[1] < min_allele_support:
            maj_alleles.append(max(ac, key=lambda a: (ac[a], a != "-", a)))
            continue
        minor_support.append((counts_sorted[1], k))
        if votes is not None and kind == "base":
            def _base_key(a: str) -> tuple[float, int, bool, str]:
                if a in ("-", "A", "C", "G", "T"):
                    code = CODE_TO_ALLELE.index(a)
                    return (
                        round(float(votes.llr_scores[idx, code]), 6),
                        int(votes.counts[idx, code]),
                        a != "-",
                        a,
                    )
                return (
                    round(float(votes.extra_llrs.get(idx, {}).get(a, 0.0)), 6),
                    ac[a],
                    True,
                    a,
                )
            maj_alleles.append(max(ac, key=_base_key))
        else:
            maj_alleles.append(max(ac, key=lambda a: (ac[a], a != "-", a)))

    if len(minor_support) < 2:
        return set()
    minor_support.sort(key=lambda item: (-item[0], item[1]))
    cand_sites = sorted(k for _, k in minor_support[:max_sites])

    phase_sites: set[int] = set()
    for pos_a in range(len(cand_sites)):
        i = cand_sites[pos_a]
        maj_i = maj_alleles[i]
        for pos_b in range(pos_a + 1, len(cand_sites)):
            j = cand_sites[pos_b]
            maj_j = maj_alleles[j]
            pair_counts: dict[tuple[str, str], int] = defaultdict(int)
            for sig in frag_sigs.values():
                va, vb = sig[i], sig[j]
                if va is not None and vb is not None:
                    pair_counts[(va, vb)] += 1
            supported_pairs = [
                pair for pair, cnt in pair_counts.items() if cnt >= min_allele_support
            ]
            if len(supported_pairs) < 2:
                continue
            if maj_i is not None and maj_j is not None and pair_counts.get((maj_i, maj_j), 0) == 0:
                phase_sites.add(i)
                phase_sites.add(j)
                continue
            for p_idx, (a1, b1) in enumerate(supported_pairs):
                for a2, b2 in supported_pairs[p_idx + 1 :]:
                    if (
                        a1 != a2
                        and b1 != b2
                        and pair_counts.get((a1, b2), 0) == 0
                        and pair_counts.get((a2, b1), 0) == 0
                    ):
                        phase_sites.add(i)
                        phase_sites.add(j)
                        break
                if i in phase_sites and j in phase_sites:
                    break
    return phase_sites


def partition_phased_haplotypes(
    projected: Sequence[ProjectedObservation],
    segregating_sites: Sequence[tuple[str, int, set[str]]],
    *,
    min_allele_support: int,
    votes: ColumnarVotes | None = None,
    shared_core_keys: frozenset[str] = frozenset(),
    notes: set[str] | None = None,
) -> list[PhasedHaplotypeGroup]:
    """Separate fragments into phased haplotype groups without fabricating unlinked cis links.

    Enforces four evidence-integrity invariants:

    1. **Per-fragment resolved signatures (#1121)**: overlapping mates or
       alternative placements belonging to one fragment yield ONE resolved
       signature from ``votes.multi_frag_resolutions`` (tied/abstained calls
       become ``None``) and are always assigned together so canceling calls
       remain together during polishing.
    2. **Supported sub-signatures & rescued alleles (#1122, #1129)**: when full
       signatures split a supported allele among unassigned fragments, or when
       no full signature survives while spanning reads show mutually-exclusive
       phase structure contradicting the independent-site majority, maximal
       supported sub-signatures are promoted, unresolved sites are masked during
       polishing, and ``"unresolved_haplotype_phase"`` is recorded in ``notes``.
    3. **Shared-core splice-fork guard (#1123)**: alleles observed exclusively
       in ``shared_core_keys`` with zero branch-linking fragments are kept as
       unphased stem partials rather than cloned onto every downstream splice arm.
    """
    obs_by_fid: dict[int, list[ProjectedObservation]] = {}
    for m in projected:
        obs_by_fid.setdefault(m.fid, []).append(m)
    fid_order = list(obs_by_fid.keys())

    multi_res = votes.multi_frag_resolutions if votes is not None else {}
    n_sites = len(segregating_sites)
    full_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
    partial_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
    frag_sigs: dict[int, tuple[str | None, ...]] = {}
    site_allele_fids: dict[tuple[int, str], set[int]] = defaultdict(set)

    for fid in fid_order:
        f_members = obs_by_fid[fid]
        res = multi_res.get(fid)
        sig_parts: list[str | None] = []
        for k, (kind, idx, valid) in enumerate(segregating_sites):
            val: str | None
            if kind == "base":
                val = res.allele_at(idx) if res is not None else f_members[0].allele_at(idx)
            elif kind == "left_clip":
                clips = {m.left_clip for m in f_members if m.lo == idx}
                val = next(iter(clips)) if len(clips) == 1 else None
            elif kind == "right_clip":
                clips = {m.right_clip for m in f_members if m.hi == idx}
                val = next(iter(clips)) if len(clips) == 1 else None
            else:
                if res is not None:
                    val = res.insertion_at(idx)
                else:
                    m0 = f_members[0]
                    if idx in m0.insertions:
                        val = m0.insertions[idx][0]
                    elif m0.hi > idx and m0.has_non_del_base_at(idx):
                        val = ""
                    else:
                        val = None
            resolved_v = val if val in valid else None
            sig_parts.append(resolved_v)
            if resolved_v is not None:
                site_allele_fids[(k, resolved_v)].add(fid)
        sig = tuple(sig_parts)
        frag_sigs[fid] = sig
        if None not in sig:
            full_frags[sig].add(fid)
        elif any(v is not None for v in sig):
            partial_frags[sig].add(fid)

    primary_haplotypes: list[tuple[str | None, ...]] = sorted(
        (sig for sig, fset in full_frags.items() if len(fset) >= min_allele_support),
        key=lambda s: (-len(full_frags[s]), _haplotype_sig_sort_key(s)),
    )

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
            for h in primary_haplotypes
        )
        if not subsumed:
            primary_haplotypes.append(psig)

    buckets: dict[tuple[str | None, ...], list[ProjectedObservation]] = {
        h: [] for h in primary_haplotypes
    }
    bucket_fids: dict[tuple[str | None, ...], set[int]] = {
        h: set() for h in primary_haplotypes
    }
    assigned_fids: set[int] = set()

    if primary_haplotypes:
        hap_items = [(_haplotype_sig_sort_key(h), h) for h in primary_haplotypes]
        for fid in fid_order:
            sig = frag_sigs[fid]
            f_members = obs_by_fid[fid]
            has_any_called = any(v is not None for v in sig)
            scored = []
            for h_key, h in hap_items:
                mismatches = 0
                matches = 0
                for a, b in zip(sig, h):
                    if a is None or b is None:
                        continue
                    if a == b:
                        matches += 1
                    else:
                        mismatches += 1
                scored.append((mismatches, -matches, h_key, h))
            scored.sort()
            best_mm, best_neg_m, _, _ = scored[0]
            if best_mm > 0 and (-best_neg_m) <= best_mm:
                continue
            if has_any_called and (-best_neg_m) == 0:
                continue
            assigned_fids.add(fid)
            for mm, neg_m, _, h in scored:
                if mm == best_mm and neg_m == best_neg_m:
                    buckets[h].extend(f_members)
                    bucket_fids[h].add(fid)

    haplotypes: list[tuple[str | None, ...]] = list(primary_haplotypes)
    promoted_marginal: list[tuple[tuple[str | None, ...], set[int]]] = []

    if primary_haplotypes:
        # #1122: Check whether any supported site-level allele was left stranded
        # among unassigned fragments (never stealing noisy reads already assigned
        # cleanly to a primary haplotype with strictly more matches than mismatches).
        unassigned_fids = [fid for fid in fid_order if fid not in assigned_fids]
        if len(unassigned_fids) >= min_allele_support:
            unassigned_site_fids: dict[tuple[int, str], set[int]] = defaultdict(set)
            for fid in unassigned_fids:
                sig = frag_sigs[fid]
                for k, v in enumerate(sig):
                    if v is not None:
                        unassigned_site_fids[(k, v)].add(fid)
            uncovered = sorted(
                (
                    (k, val)
                    for (k, val), fset in unassigned_site_fids.items()
                    if len(fset) >= min_allele_support
                    and not any(h[k] == val for h in haplotypes)
                ),
                key=lambda kv: (-len(unassigned_site_fids[kv]), kv[0], kv[1]),
            )
            if uncovered:
                if notes is not None:
                    notes.add("unresolved_haplotype_phase")
                unassigned_sigs = {fid: frag_sigs[fid] for fid in unassigned_fids}
                for k0, v0 in uncovered:
                    if any(h[k0] == v0 for h in haplotypes):
                        continue
                    for msig in _expand_marginal_sub_signatures(
                        k0,
                        v0,
                        unassigned_site_fids[(k0, v0)],
                        unassigned_sigs,
                        n_sites,
                        min_allele_support,
                    ):
                        subsumed = any(
                            all(h[k] == val for k, val in enumerate(msig) if val is not None)
                            for h in haplotypes
                        )
                        if not subsumed:
                            haplotypes.append(msig)
                            mfids = {
                                fid
                                for fid in unassigned_fids
                                if all(
                                    frag_sigs[fid][k] == val
                                    for k, val in enumerate(msig)
                                    if val is not None
                                )
                            }
                            promoted_marginal.append((msig, mfids))
    else:
        # #1129: No complete or observed partial signature reached min_allele_support.
        # Check for real mutually-exclusive phase structure (or a contradicted majority
        # pair) before falling back to single-cluster consensus.
        phase_sites = _detect_conflicting_phase_sites(
            frag_sigs, segregating_sites, votes, min_allele_support
        )
        if not phase_sites:
            return [PhasedHaplotypeGroup(members=tuple(projected))]

        if notes is not None:
            notes.add("unresolved_haplotype_phase")
        # Project fragments onto the conflicting phase sites to recover supported
        # sub-signatures (e.g. AC and CA in ["ACA", "ACC", "CAA", "CAC"]).
        phase_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
        for fid in fid_order:
            sig = frag_sigs[fid]
            psig = tuple(sig[k] if k in phase_sites else None for k in range(n_sites))
            if any(v is not None for v in psig):
                phase_frags[psig].add(fid)
        for psig in sorted(
            (s for s, fset in phase_frags.items() if len(fset) >= min_allele_support),
            key=lambda s: (-len(phase_frags[s]), _haplotype_sig_sort_key(s)),
        ):
            haplotypes.append(psig)
            promoted_marginal.append((psig, set(phase_frags[psig])))

        # Also preserve site-level alleles on remaining non-phase sites that are
        # unresolved inside the phase buckets (split below min_allele_support).
        for k in range(n_sites):
            if k in phase_sites:
                continue
            for val in sorted(segregating_sites[k][2]):
                fset = site_allele_fids.get((k, val), set())
                if len(fset) < min_allele_support:
                    continue
                if any(
                    len(mfids & fset) >= min_allele_support for _, mfids in promoted_marginal
                ):
                    continue
                msig = tuple(val if i == k else None for i in range(n_sites))
                haplotypes.append(msig)
                promoted_marginal.append((msig, set(fset)))

        if not haplotypes:
            return [PhasedHaplotypeGroup(members=tuple(projected))]

    for msig, mfids in promoted_marginal:
        buckets[msig] = [m for fid in fid_order if fid in mfids for m in obs_by_fid[fid]]
        bucket_fids[msig] = set(mfids)

    # Guard against cloning unlinked shared-core stem/tail alleles onto every
    # downstream splice branch (#1123).
    raw_groups: list[tuple[tuple[str | None, ...] | None, list[ProjectedObservation]]] = [
        (h, buckets[h]) for h in haplotypes if buckets.get(h)
    ]
    if shared_core_keys:
        branch_obs = [m for m in projected if m.obs_key not in shared_core_keys]
        branch_fids = {m.fid for m in branch_obs}
        shared_only_fids = {
            m.fid for m in projected if m.obs_key in shared_core_keys
        } - branch_fids
        if branch_fids and shared_only_fids:
            branch_alleles = [
                {
                    frag_sigs[fid][k]
                    for fid in branch_fids
                    if frag_sigs[fid][k] is not None
                }
                for k in range(n_sites)
            ]
            shared_only_alleles = [
                {
                    frag_sigs[fid][k]
                    for fid in shared_only_fids
                    if frag_sigs[fid][k] is not None
                }
                for k in range(n_sites)
            ]
            guarded_groups: list[
                tuple[tuple[str | None, ...] | None, list[ProjectedObservation]]
            ] = []
            any_kept_branch = False
            for h, members_h in raw_groups:
                has_unlinked_shared_allele = h is not None and any(
                    val is not None
                    and val not in branch_alleles[k]
                    and val in shared_only_alleles[k]
                    for k, val in enumerate(h)
                )
                if has_unlinked_shared_allele:
                    restricted = [
                        m
                        for m in members_h
                        if m.obs_key in shared_core_keys
                    ]
                    if restricted:
                        guarded_groups.append((h, restricted))
                    if notes is not None:
                        notes.add("unresolved_haplotype_phase")
                else:
                    if any(m.obs_key not in shared_core_keys for m in members_h):
                        any_kept_branch = True
                    guarded_groups.append((h, members_h))
            if not any_kept_branch and branch_obs:
                guarded_groups.append((None, branch_obs))
            raw_groups = guarded_groups

    # Compute unresolved-site masks per group so polishing never fabricates a
    # contradicted cis allele across an unphased segregating site (#1122, #1129).
    final_groups: list[PhasedHaplotypeGroup] = []
    for h, members_h in raw_groups:
        masked_bases: set[int] = set()
        masked_ins: set[int] = set()
        if h is not None and None in h:
            g_fids = {m.fid for m in members_h}
            for k, (kind, idx, _valid) in enumerate(segregating_sites):
                if h[k] is not None:
                    continue
                val_fids: dict[str, set[int]] = defaultdict(set)
                for fid in g_fids:
                    v = frag_sigs[fid][k]
                    if v is not None:
                        val_fids[v].add(fid)
                if len(val_fids) >= 2 and max(len(fs) for fs in val_fids.values()) < min_allele_support:
                    if kind == "base":
                        masked_bases.add(idx)
                    elif kind == "ins":
                        masked_ins.add(idx)
                    if notes is not None:
                        notes.add("unresolved_haplotype_phase")
        final_groups.append(
            PhasedHaplotypeGroup(
                members=tuple(members_h),
                masked_base_indices=frozenset(masked_bases),
                masked_ins_indices=frozenset(masked_ins),
            )
        )
    return final_groups


def polish_haplotype_cluster(
    members: Sequence[ProjectedObservation],
    backbone: ClusterBackbone,
    *,
    min_allele_support: int,
    precomputed_votes: ColumnarVotes | None = None,
    masked_base_indices: frozenset[int] = frozenset(),
    masked_ins_indices: frozenset[int] = frozenset(),
) -> list[PolishedIsoformPath]:
    """Build contiguous polished consensus path(s) over observed positions of ``members``.

    Uses vectorized ``(L, 5)`` NumPy voting and never stitches across zero-depth
    gaps lacking any directly bridging read or across explicitly masked
    unresolved phasing sites (``masked_base_indices``, ``masked_ins_indices``).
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
    if masked_base_indices:
        cov_mask = votes.covering > 0
        for m_idx in masked_base_indices:
            if 0 <= m_idx < backbone.length:
                cov_mask[m_idx] = False
        covered_indices = np.flatnonzero(cov_mask)
    else:
        covered_indices = np.flatnonzero(votes.covering > 0)
    if covered_indices.size == 0:
        return []

    counts = votes.counts
    rounded_llrs = np.where(counts > 0, np.round(votes.llr_scores, 6), -1.0)
    best_k = np.zeros(backbone.length, dtype=np.uint8)
    best_s = rounded_llrs[:, 0].copy()
    best_c = counts[:, 0].copy()
    for k in (1, 2, 3, 4):
        sk = rounded_llrs[:, k]
        ck = counts[:, k]
        better = (sk > best_s) | ((sk == best_s) & (ck >= best_c))
        best_k = np.where(better, k, best_k)
        best_s = np.where(better, sk, best_s)
        best_c = np.where(better, ck, best_c)

    extra_override: dict[int, tuple[str, int]] = {}
    for idx, amap in votes.extra_frags.items():
        cur_allele = CODE_TO_ALLELE[int(best_k[idx])]
        cur_key = (float(best_s[idx]), int(best_c[idx]), cur_allele != "-", cur_allele)
        best_extra: tuple[str, int] | None = None
        for ch, fset in amap.items():
            cand_c = len(fset)
            cand_s = round(votes.extra_llrs[idx][ch], 6)
            cand_key = (cand_s, cand_c, ch != "-", ch)
            if cand_key > cur_key:
                cur_key = cand_key
                best_extra = (ch, cand_c)
        if best_extra is not None:
            extra_override[idx] = best_extra

    bridged = np.cumsum(votes.bridge_diff[:-1]) > 0
    if masked_ins_indices:
        for m_idx in masked_ins_indices:
            if 0 <= m_idx < bridged.size:
                bridged[m_idx] = False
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
            if idx in masked_ins_indices:
                continue
            if best_k[idx] == CODE_DEL and idx not in extra_override:
                continue
            best_ins = max(
                icounts.keys(),
                key=lambda s: (len(icounts[s]), round(sum(icounts[s].values()), 6), -len(s), s),
            )
            ins_sup = len(icounts[best_ins])
            if ins_sup < min_ins_req:
                continue
            all_ins_fids = set().union(*(fmap.keys() for fmap in icounts.values()))
            span_cov = int(votes.span_right_covering[idx])
            no_ins_sup = max(0, span_cov - len(all_ins_fids))
            if ins_sup > no_ins_sup:
                winning_insertions[idx] = (best_ins, ins_sup)

    break_kind_votes: dict[tuple[Position, Position], dict[str, set[int]]] = defaultdict(
        lambda: defaultdict(set)
    )
    for m in members:
        if m.break_kinds:
            for idx_a, idx_b, bkind in m.break_kinds:
                break_kind_votes[
                    (backbone.position_at(idx_a), backbone.position_at(idx_b))
                ][bkind].add(m.fid)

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
            # Preserve eligible terminal soft-clipped bases (when soft_clips != "none")
            # supported by members anchored at seg_lo / seg_hi - 1 without inventing coordinates (#1133).
            min_clip_req = min(min_allele_support, max(1, cluster_frags))
            left_by_clip: dict[str, set[int]] = defaultdict(set)
            right_by_clip: dict[str, set[int]] = defaultdict(set)
            for m in members:
                if m.lo == seg_lo:
                    left_by_clip[m.left_clip].add(m.fid)
                if m.hi == seg_hi - 1:
                    right_by_clip[m.right_clip].add(m.fid)

            left_nonempty = {c: fids for c, fids in left_by_clip.items() if c}
            if left_nonempty:
                best_lc = max(left_nonempty, key=lambda c: (len(left_nonempty[c]), len(c), c))
                lc_sup = len(left_nonempty[best_lc])
                no_lc_sup = len(left_by_clip.get("", set()) - left_nonempty[best_lc])
                if lc_sup >= min_clip_req and lc_sup > no_lc_sup:
                    lc_len = len(best_lc)
                    seq_chunks.insert(0, best_lc)
                    pos_list[:0] = [None] * lc_len
                    support_list[:0] = [lc_sup] * lc_len
                    out_runs = [
                        (q0 + lc_len, q1 + lc_len, c, lo_r, hi_r, s)
                        for q0, q1, c, lo_r, hi_r, s in out_runs
                    ]

            right_nonempty = {c: fids for c, fids in right_by_clip.items() if c}
            if right_nonempty:
                best_rc = max(right_nonempty, key=lambda c: (len(right_nonempty[c]), len(c), c))
                rc_sup = len(right_nonempty[best_rc])
                no_rc_sup = len(right_by_clip.get("", set()) - right_nonempty[best_rc])
                if rc_sup >= min_clip_req and rc_sup > no_rc_sup:
                    rc_len = len(best_rc)
                    seq_chunks.append(best_rc)
                    pos_list.extend([None] * rc_len)
                    support_list.extend([rc_sup] * rc_len)

            out_breaks: list[BreakEntry] = []
            for r_a, r_b in zip(out_runs, out_runs[1:]):
                qa = r_a[1] - 1
                qb = r_b[0]
                pos_a = pos_list[qa]
                pos_b = pos_list[qb]
                if pos_a is None or pos_b is None or pos_b == next_position(pos_a):
                    continue
                kv = break_kind_votes.get((pos_a, pos_b))
                if kv:
                    chosen_kind = max(
                        kv, key=lambda k: (len(kv[k]), k == "N", k == "D", k)
                    )
                    out_breaks.append((qa, qb, chosen_kind))
                elif (
                    pos_a[0] == pos_b[0]
                    and pos_a[2] == pos_b[2]
                    and deletion_support
                    and any(
                        d_pos[0] == pos_a[0]
                        and d_pos[2] == pos_a[2]
                        and (
                            (pos_a[1] < d_pos[1] < pos_b[1])
                            if pos_a[2] == "+"
                            else (pos_b[1] < d_pos[1] < pos_a[1])
                        )
                        for d_pos in deletion_support
                    )
                ):
                    out_breaks.append((qa, qb, "D"))

            results.append(
                PolishedIsoformPath(
                    sequence="".join(seq_chunks),
                    positions=PathPositions(pos_list, out_runs, tuple(out_breaks)),
                    base_support=tuple(support_list),
                    deletion_support=deletion_support,
                    cluster_fragments=cluster_frags,
                    gap_bridge_support=seg_gap_support,
                    read_groups=frozenset(m.read_group for m in members),
                )
            )
    return results


def shared_run_blocks(
    query_positions: Sequence[Position | None],
    candidate_index: CandidateMatchIndex,
    *,
    query_runs: Sequence[PositionRun] | None = None,
) -> list[tuple[int, int, int, int]]:
    """Intersect query and candidate placed runs in O(#exons) returning ``(oq0, oq1, cq0, cq1)``.

    For tandem-duplicated candidates (``candidate_index.has_duplicates``), finds
    the highest-coverage strictly monotonic chain of run overlaps across copies
    so both single-copy and repeat-boundary-spanning queries resolve cleanly (#1131).
    """
    q_runs = position_runs(query_positions) if query_runs is None else query_runs
    runs_by_cs = candidate_index.runs_by_cs

    if candidate_index.has_duplicates:
        raw_hits: list[tuple[int, int, int, int]] = []
        for q0, _q1, contig, q_low, q_high, strand in q_runs:
            bucket = runs_by_cs.get((contig, strand))
            if bucket is None:
                continue
            lows, max_highs, c_runs = bucket
            start = bisect_right(max_highs, q_low)
            end = bisect_left(lows, q_high)
            for i in range(start, end):
                c0, _c1, _cc, c_low, c_high, _cs = c_runs[i]
                ov_lo = q_low if q_low > c_low else c_low
                ov_hi = q_high if q_high < c_high else c_high
                if ov_lo < ov_hi:
                    span = ov_hi - ov_lo
                    if strand == "+":
                        oq0 = q0 + (ov_lo - q_low)
                        cq0 = c0 + (ov_lo - c_low)
                    else:
                        oq0 = q0 + (q_high - ov_hi)
                        cq0 = c0 + (c_high - ov_hi)
                    raw_hits.append((oq0, oq0 + span, cq0, cq0 + span))
        if not raw_hits:
            return []
        raw_hits.sort(key=lambda b: (b[0], b[2], -(b[1] - b[0])))
        n_hits = len(raw_hits)
        # DP for maximum-coverage monotonic chain (breaking ties by later copy offset
        # to keep single-copy tie-breaking deterministic).
        dp_cov = [b[1] - b[0] for b in raw_hits]
        dp_neg_gaps = [0] * n_hits
        dp_last_c = [b[2] for b in raw_hits]
        parent = [-1] * n_hits
        for i in range(n_hits):
            oq0_i, oq1_i, cq0_i, _cq1_i = raw_hits[i]
            span_i = oq1_i - oq0_i
            best_score = (dp_cov[i], dp_neg_gaps[i], dp_last_c[i])
            best_prev = -1
            for j in range(i):
                _oq0_j, oq1_j, _cq0_j, cq1_j = raw_hits[j]
                if oq1_j <= oq0_i and cq1_j <= cq0_i:
                    gap_pen = abs((oq0_i - oq1_j) - (cq0_i - cq1_j))
                    cand_score = (
                        dp_cov[j] + span_i,
                        dp_neg_gaps[j] - gap_pen,
                        cq0_i,
                    )
                    if cand_score > best_score:
                        best_score = cand_score
                        best_prev = j
            dp_cov[i], dp_neg_gaps[i], dp_last_c[i] = best_score
            parent[i] = best_prev
        best_end = max(range(n_hits), key=lambda i: (dp_cov[i], dp_neg_gaps[i], dp_last_c[i]))
        chain: list[tuple[int, int, int, int]] = []
        cur = best_end
        while cur >= 0:
            chain.append(raw_hits[cur])
            cur = parent[cur]
        chain.reverse()
        # Reject if an intermediate query run was dropped between matched endpoints
        # due to out-of-order placement.
        first_q = chain[0][0]
        last_q = chain[-1][1]
        matched_q = sum(b[1] - b[0] for b in chain)
        placed_between = 0
        for r0, r1, *_ in q_runs:
            lo_r = r0 if r0 > first_q else first_q
            hi_r = r1 if r1 < last_q else last_q
            if lo_r < hi_r:
                placed_between += hi_r - lo_r
        if matched_q < placed_between:
            # Verify whether unmatched placed bases are genuinely absent from candidate
            # (allowed) vs present out-of-order (rejected by emitting raw non-monotonic order).
            unmatched_in_cand = False
            matched_intervals = [(b[0], b[1]) for b in chain]
            for r0, r1, contig, q_low, q_high, strand in q_runs:
                if r1 <= first_q or r0 >= last_q:
                    continue
                if shared_interval_bases([(max(r0, first_q), min(r1, last_q))], matched_intervals) < (
                    min(r1, last_q) - max(r0, first_q)
                ):
                    if (contig, strand) in runs_by_cs:
                        lows, max_highs, _c_runs = runs_by_cs[(contig, strand)]
                        if bisect_right(max_highs, q_low) < bisect_left(lows, q_high):
                            unmatched_in_cand = True
                            break
            if unmatched_in_cand:
                return []
        return chain

    blocks: list[tuple[int, int, int, int]] = []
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


def _expand_segment_placement_choices(
    group: TiledSpliceGroup,
    *,
    min_overlap: int,
    max_choices: int,
    notes: set[str],
) -> list[TiledSpliceGroup]:
    """Enforce at most one placement choice per original segment across a group (#1124).

    When a group contains an original segment with multiple distinct placements
    (for example, primary and secondary alignments bridged through an independent
    central read), branches into consistent single-placement sub-groups and
    re-splits by ``min_overlap`` so one segment can never extend itself across
    incompatible placements.
    """
    by_seg: dict[tuple[Any, ...], dict[str, list[RnaObservation]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for obs in group.observations:
        by_seg[obs.identity][obs.key[:-1]].append(obs)

    def _has_distinct_spans(placements: Mapping[str, list[RnaObservation]]) -> bool:
        spans = {
            tuple((r[2], r[3], r[4], r[5]) for o in obs_list for r in position_runs(o.positions))
            for obs_list in placements.values()
        }
        return len(spans) > 1

    multi_segs = [
        (seg_id, sorted(placements.items()))
        for seg_id, placements in sorted(by_seg.items())
        if len(placements) > 1 and _has_distinct_spans(placements)
    ]
    if not multi_segs:
        return [group]

    notes.add("incompatible_segment_placements_retained_as_alternatives")
    multi_seg_ids = {seg_id for seg_id, _ in multi_segs}
    fixed_obs = [
        obs
        for seg_id, placements in by_seg.items()
        if seg_id not in multi_seg_ids
        for obs_list in placements.values()
        for obs in obs_list
    ]

    combos: list[list[RnaObservation]] = [fixed_obs]
    for _seg_id, placement_items in multi_segs:
        next_combos: list[list[RnaObservation]] = []
        for base_list in combos:
            for _pkey, p_obs in placement_items:
                if len(next_combos) >= max_choices:
                    notes.add("path_limit")
                    break
                next_combos.append(base_list + p_obs)
            if len(next_combos) >= max_choices:
                break
        combos = next_combos

    expanded: list[TiledSpliceGroup] = []
    seen_obs_keys: set[frozenset[str]] = set()
    for c_idx, obs_choice in enumerate(combos):
        for comp_idx, comp_obs in enumerate(
            split_overlapping_components(obs_choice, min_overlap=min_overlap, notes=notes)
        ):
            key_set = frozenset(o.key for o in comp_obs)
            if key_set in seen_obs_keys:
                continue
            seen_obs_keys.add(key_set)
            expanded.append(
                TiledSpliceGroup(
                    contig=group.contig,
                    strand=group.strand,
                    chain=group.chain,
                    observations=tuple(comp_obs),
                    distinct_fragments=len({o.identity[:2] for o in comp_obs}),
                    sort_key=(group.sort_key, c_idx, comp_idx),
                    shared_core_keys=group.shared_core_keys & key_set,
                )
            )
    return expanded


def assemble_consensus_rna_paths(
    observations: Sequence[RnaObservation],
    *,
    max_paths: int = 256,
    min_overlap: int = DEFAULT_TILING_MIN_OVERLAP,
    min_allele_support: int = 2,
    min_allele_fraction: float = 0.20,
    min_intron_gap: int = MIN_INTRON_GAP,
    reference_paths: Sequence[tuple[str, Sequence[Position | None]]] = (),
    max_error_rate: float | str | None = 0.05,
    calibration_by_read_group: Mapping[str, LibraryCalibration] | None = None,
    default_calibration: LibraryCalibration | None = None,
    rare_allele_phred_threshold: float | None = DEFAULT_RARE_ALLELE_PHRED_THRESHOLD,
    seed_observations: Sequence[RnaObservation] | None = None,
) -> tuple[list[tuple[str, PathPositions]], set[str]]:
    """Assemble maximal splice-compatible RNA paths with calibrated quality-aware consensus.

    Handles short reads, 5′/3′-truncated long reads, full-length long reads, and
    hybrid pools uniformly through one splice-compatible tiling DAG and columnar
    Bayesian voting engine.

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
        allele to be treated as segregating via the fraction gate (default 0.20).
    min_intron_gap : int, optional
        Minimum genomic gap treated as a splice junction when explicit SAM
        ``N``/``D`` break labels are absent (default 20 bp).
    reference_paths : sequence of (sequence, positions), optional
        Known reference transcript paths used to suppress uncorroborated
        single-read error hypotheses when ``max_error_rate > 0``.
    max_error_rate : float or None, optional
        Edit-rate tolerance used when filtering uncorroborated error hypotheses
        against competitors (default 0.05). Setting ``0.0`` preserves exact
        observed sequence differences verbatim without error collapsing; setting
        ``None`` derives a calibrated tolerance from ``default_calibration``.
    calibration_by_read_group : mapping of str to LibraryCalibration, optional
        Per-read-group empirical calibrations (for example, distinct short-read
        and long-read groups in a hybrid library).
    default_calibration : LibraryCalibration, optional
        Fallback library calibration when a read group has no dedicated entry.
    rare_allele_phred_threshold : float or None, optional
        Minimum calibrated single-channel binomial evidence (-log10 worst-case
        error tail upper bound, default ``3.5`` => ``P_err <= 3.2e-4`` even
        under 100% single-channel systematic error) allowing a low-frequency
        allele with ``>= min_allele_support`` independent high-quality
        fragments to remain segregating even below ``min_allele_fraction``.
        Set ``None`` to disable rare-allele rescue beyond
        ``min_allele_fraction``.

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
    parsed_rate = parse_max_error_rate(max_error_rate)
    if parsed_rate is None:
        effective_max_error_rate = calibrated_max_error_rate(default_calibration)
    else:
        effective_max_error_rate = parsed_rate
    if rare_allele_phred_threshold is not None and (
        isinstance(rare_allele_phred_threshold, bool)
        or not isinstance(rare_allele_phred_threshold, (int, float))
        or float(rare_allele_phred_threshold) <= 0.0
    ):
        raise ValueError("rare_allele_phred_threshold must be None or positive")
    exact_preservation = effective_max_error_rate == 0.0

    seed_keys: frozenset[str] | None = None
    if seed_observations is not None:
        if not seed_observations:
            return [], set()
        seed_keys = frozenset(o.key for o in seed_observations)
        merged_obs: dict[str, RnaObservation] = {o.key: o for o in observations}
        for s_obs in seed_observations:
            merged_obs.setdefault(s_obs.key, s_obs)
        effective_observations: Sequence[RnaObservation] = tuple(merged_obs.values())
    else:
        effective_observations = observations

    notes: set[str] = set()
    tiled_groups = tile_splice_components(
        effective_observations,
        min_overlap=min_overlap,
        min_intron_gap=min_intron_gap,
        max_tiled_groups=max(max_paths * 4, 256),
        notes=notes,
    )

    lut_cache: dict[
        LibraryCalibration | None,
        tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float],
    ] = {None: _calibration_weight_luts(None)}

    def _luts_for(
        cal: LibraryCalibration | None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
        cached = lut_cache.get(cal)
        if cached is None:
            cached = _calibration_weight_luts(cal)
            lut_cache[cal] = cached
        return cached

    polished_by_key: dict[tuple[str, PathPositions], PolishedIsoformPath] = {}
    expanded_groups: list[TiledSpliceGroup] = []
    for raw_group in tiled_groups:
        expanded_groups.extend(
            _expand_segment_placement_choices(
                raw_group,
                min_overlap=min_overlap,
                max_choices=max(max_paths * 2, 64),
                notes=notes,
            )
        )

    for group in expanded_groups:
        cluster_obs = group.observations
        if seed_keys is not None and not any(o.key in seed_keys for o in cluster_obs):
            continue
        if len(polished_by_key) >= max_paths:
            notes.add("path_limit")
            break
        if len(cluster_obs) == 1:
            sole = cluster_obs[0]
            sole_breaks = tuple(sole.breaks)
            sole_pos = (
                sole.positions
                if isinstance(sole.positions, PathPositions) and sole.positions.breaks == sole_breaks
                else PathPositions(sole.positions, position_runs(sole.positions), sole_breaks)
            )
            key = (sole.sequence, sole_pos)
            if key not in polished_by_key:
                polished_by_key[key] = PolishedIsoformPath(
                    sequence=sole.sequence,
                    positions=sole_pos,
                    base_support=(1,) * len(sole.sequence),
                    deletion_support={},
                    cluster_fragments=1,
                    gap_bridge_support={},
                    read_groups=frozenset((observation_read_group(sole),)),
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
            obs_cal = resolve_observation_calibration(
                obs, calibration_by_read_group, default_calibration
            )
            proj = project_observation(
                obs,
                fid,
                backbone,
                min_intron_gap=min_intron_gap,
                calibration=obs_cal,
                weight_luts=_luts_for(obs_cal),
            )
            if proj is not None:
                projected.append(proj)

        if not projected:
            continue

        votes = accumulate_cluster_votes(
            projected, backbone.length, need_bridges=True, need_gaps=True
        )
        segregating_sites: list[tuple[str, int, set[str]]] = []

        seg_min_support = 1 if exact_preservation else min_allele_support
        min_cov = 2 if exact_preservation else (2 * min_allele_support)
        eligible = votes.covering >= min_cov
        if np.any(eligible):
            sup_mask = votes.counts >= seg_min_support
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
                row_errs = votes.alt_nlog10_errs[idx]
                for code in range(5):
                    c_val = int(row_counts[code])
                    if c_val < seg_min_support:
                        continue
                    if (
                        exact_preservation
                        or c_val / cov >= min_allele_fraction
                        or is_calibrated_rare_allele(
                            c_val,
                            cov,
                            float(row_errs[code]),
                            min_allele_support=min_allele_support,
                            phred_threshold=rare_allele_phred_threshold,
                        )
                    ):
                        supported.add(CODE_TO_ALLELE[code])
                if idx in votes.extra_frags:
                    for ch, fset in votes.extra_frags[idx].items():
                        c_val = len(fset)
                        if c_val < seg_min_support:
                            continue
                        if (
                            exact_preservation
                            or c_val / cov >= min_allele_fraction
                            or is_calibrated_rare_allele(
                                c_val,
                                cov,
                                float(votes.extra_alt_errs[idx][ch]),
                                min_allele_support=min_allele_support,
                                phred_threshold=rare_allele_phred_threshold,
                            )
                        ):
                            supported.add(ch)
                if len(supported) >= 2:
                    segregating_sites.append(("base", idx, supported))

        if votes.ins_frags:
            for idx, imap in sorted(votes.ins_frags.items()):
                inserted = set().union(*(fmap.keys() for fmap in imap.values()))
                cov_spanning = int(votes.span_right_covering[idx])
                cov = cov_spanning if cov_spanning >= len(inserted) else len(inserted)
                if cov < min_cov:
                    continue
                no_ins_count = cov - len(inserted)
                supported = set()
                for s, fmap in imap.items():
                    c_val = len(fmap)
                    if c_val < seg_min_support:
                        continue
                    if (
                        exact_preservation
                        or c_val / cov >= min_allele_fraction
                        or is_calibrated_rare_allele(
                            c_val,
                            cov,
                            sum(fmap.values()),
                            min_allele_support=min_allele_support,
                            phred_threshold=rare_allele_phred_threshold,
                        )
                    ):
                        supported.add(s)
                if no_ins_count >= seg_min_support and (
                    exact_preservation or no_ins_count / cov >= min_allele_fraction
                ):
                    supported.add("")
                if len(supported) >= 2:
                    segregating_sites.append(("ins", idx, supported))

        if exact_preservation:
            left_clips_by_idx: dict[int, set[str]] = defaultdict(set)
            right_clips_by_idx: dict[int, set[str]] = defaultdict(set)
            for m in projected:
                if m.left_clip:
                    left_clips_by_idx[m.lo].add(m.left_clip)
                if m.right_clip:
                    right_clips_by_idx[m.hi].add(m.right_clip)
            for idx, clips in sorted(left_clips_by_idx.items()):
                all_at_lo = {m.left_clip for m in projected if m.lo == idx}
                if len(all_at_lo) >= 2:
                    segregating_sites.append(("left_clip", idx, all_at_lo))
            for idx, clips in sorted(right_clips_by_idx.items()):
                all_at_hi = {m.right_clip for m in projected if m.hi == idx}
                if len(all_at_hi) >= 2:
                    segregating_sites.append(("right_clip", idx, all_at_hi))

        if not segregating_sites:
            haplotype_groups: list[PhasedHaplotypeGroup] = [
                PhasedHaplotypeGroup(members=tuple(projected))
            ]
            reuse_votes = True
        else:
            haplotype_groups = partition_phased_haplotypes(
                projected,
                segregating_sites,
                min_allele_support=seg_min_support,
                votes=votes,
                shared_core_keys=group.shared_core_keys,
                notes=notes,
            )
            reuse_votes = False

        for hap in haplotype_groups:
            hap_group = hap.members
            if seed_keys is not None and not any(m.obs_key in seed_keys for m in hap_group):
                continue
            group_votes = (
                votes
                if reuse_votes
                and not hap.masked_base_indices
                and not hap.masked_ins_indices
                else None
            )
            for polished in polish_haplotype_cluster(
                hap_group,
                backbone,
                min_allele_support=seg_min_support,
                precomputed_votes=group_votes,
                masked_base_indices=hap.masked_base_indices,
                masked_ins_indices=hap.masked_ins_indices,
            ):
                key = (polished.sequence, polished.positions)
                if len(polished_by_key) >= max_paths and key not in polished_by_key:
                    notes.add("path_limit")
                    break
                prev = polished_by_key.get(key)
                if prev is None or polished.cluster_fragments > prev.cluster_fragments:
                    polished_by_key[key] = polished

    kept_paths = list(polished_by_key.keys())
    if effective_max_error_rate > 0.0 and kept_paths:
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
                # For auto calibration (#1119), only absorb a path if EVERY supporting
                # read group's own calibrated tolerance can account for it during support.
                if parsed_rate is None:
                    rg_tols = [
                        calibrated_max_error_rate(
                            calibration_by_read_group.get(rg, default_calibration)
                            if (calibration_by_read_group and rg is not None)
                            else default_calibration
                        )
                        for rg in (polished.read_groups or (None,))
                    ]
                    path_err_rate = min(rg_tols)
                else:
                    path_err_rate = effective_max_error_rate
                if path_err_rate <= 0.0:
                    filtered.append(key)
                    continue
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
                        max_error_rate=path_err_rate,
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


def match_consensus_path(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    query_sequence: str,
    query_positions: Sequence[Position | None],
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    query_breaks: Sequence[BreakEntry] | None = None,
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
    candidate_match_index: CandidateMatchIndex | None = None,
) -> ConsensusPathMatch | None:
    """Compare an RNA sequence path against a candidate isoform path in O(#exons).

    Requires splice-junction compatibility over their jointly covered span
    (honoring explicit SAM ``N`` vs ``D`` evidence via ``query_breaks`` and
    candidate :attr:`PathPositions.breaks` when present) and rejects structural
    divergence at exon boundaries.

    Returns a :class:`ConsensusPathMatch` carrying both the bounding interval
    and the actually observed ``covered_blocks`` (excluding deleted candidate
    positions; #1127), or ``None`` if the query exceeds ``max_error_rate``.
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

    resolved_q_breaks = (
        query_positions.breaks
        if query_breaks is None and isinstance(query_positions, PathPositions)
        else (query_breaks or ())
    )
    q_spans = (
        observation_intron_spans(
            query_positions, breaks=resolved_q_breaks, min_intron_gap=min_intron_gap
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
        # in query_breaks to match an identical genomic gap ONLY when the candidate lacked
        # an explicit SAM "N" break at that junction (#1118, #1128).
        if not resolved_q_breaks or not obs_sub_introns.issubset(cand_sub_introns):
            return None
        missing = cand_sub_introns - obs_sub_introns
        if missing & cand_match.explicit_break_introns:
            return None
        if any(
            not j or isinstance(j[0], str) and j[0] in _NON_COLLINEAR_TAGS
            or (j[2] - j[1]) > MAX_INTRA_EXON_DELETION
            for j in missing
        ):
            return None
        obs_sub_dels: set[tuple[Any, ...]] = set()
        for qa, qb, kind in resolved_q_breaks:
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
    raw_covered: list[tuple[int, int]] = []
    for oq0, oq1, cq0, cq1 in shared_blocks:
        shared_placed += oq1 - oq0
        edits += count_string_mismatches(query_sequence[oq0:oq1], candidate_sequence[cq0:cq1])
        raw_covered.append((cq0, cq1))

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
            raw_covered.append((cq1_a, cq0_b))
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
    return ConsensusPathMatch(
        cand_lo=cand_lo,
        cand_hi=cand_hi,
        edits=total_edits,
        aligned_bases=aligned_bases,
        contained=contained,
        covered_blocks=tuple(merge_intervals(raw_covered)),
    )


def match_consensus_observation(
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
) -> ConsensusPathMatch | None:
    """Compare an :class:`RnaObservation` against a candidate path, retaining observed blocks."""
    return match_consensus_path(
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


def consensus_path_match(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    query_sequence: str,
    query_positions: Sequence[Position | None],
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    query_breaks: Sequence[BreakEntry] | None = None,
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
    candidate_match_index: CandidateMatchIndex | None = None,
) -> tuple[int, int, int, int, bool] | None:
    """Compare an RNA sequence path against a candidate isoform path in O(#exons).

    Returns ``(cand_lo, cand_hi, edits, aligned_bases, contained)`` if the
    query matches within ``max_error_rate``, else ``None``.
    """
    matched = match_consensus_path(
        candidate_sequence,
        candidate_positions,
        query_sequence,
        query_positions,
        max_error_rate=max_error_rate,
        min_intron_gap=min_intron_gap,
        query_breaks=query_breaks,
        candidate_index=candidate_index,
        candidate_introns=candidate_introns,
        candidate_intron_spans=candidate_intron_spans,
        query_intron_spans=query_intron_spans,
        candidate_match_index=candidate_match_index,
    )
    if matched is None:
        return None
    return (
        matched.cand_lo,
        matched.cand_hi,
        matched.edits,
        matched.aligned_bases,
        matched.contained,
    )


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
    matched = match_consensus_observation(
        candidate_sequence,
        candidate_positions,
        observation,
        max_error_rate=max_error_rate,
        min_intron_gap=min_intron_gap,
        candidate_index=candidate_index,
        candidate_introns=candidate_introns,
        candidate_intron_spans=candidate_intron_spans,
        query_intron_spans=query_intron_spans,
        candidate_match_index=candidate_match_index,
    )
    if matched is None:
        return None
    return (
        matched.cand_lo,
        matched.cand_hi,
        matched.edits,
        matched.aligned_bases,
        matched.contained,
    )
