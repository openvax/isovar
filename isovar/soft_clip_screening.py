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

"""Distinguish technical soft clips from biological/mutational soft clips (#827).

Technical terminal soft clips (library adapters/primers, poly-A/T tails,
low-quality read-end decay, and singleton discordant junk) are stripped, while
biological soft clips are rescued:

1. One-sided complex-variant / large-indel clips whose screened sequence
   matches the nominated ``ALT`` allele (plus flanking spliced reference when
   needed or available).
2. Anchor-locked multi-fragment consensus clips where >=2 independent fragments
   clip at the exact same genomic coordinate and agree on the clipped sequence
   (including multi-fragment split/chimeric junctions).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import math
import re
from typing import Any, Sequence

try:
    import edlib as _edlib  # ty: ignore[import-not-found]
except ImportError:
    _edlib = None

from .adapter_profile_inference import BUILTIN_ADAPTER_CATALOGUE
from .default_parameters import (
    SOFT_CLIP_MODES as SOFT_CLIP_MODES,
    SOFT_CLIPS,
)
from .dna import reverse_complement_dna
from .read_end_profiles import LibraryCalibration
from .variant_helpers import (
    NoExonicReferenceBases,
    interbase_range_affected_by_variant_on_transcript,
    trim_variant,
)

MIN_CLIP_ANCHOR_BASES = 6
MIN_CLIP_RESCUE_BASES = 3
MIN_CLIP_CONSENSUS_BASES = 6
MIN_CLIP_CONSENSUS_FRAGMENTS = 2
MIN_CLIP_BASE_QUALITY = 10
MIN_EXACT_TAIL_BASES = 5
MIN_POLY_A_CLIP_LENGTH = 8
MIN_POLY_GC_DARK_CYCLE_LENGTH = 10
MAX_HOMOPOLYMER_ERROR_RATE = 0.15
MAX_HOMOPOLYMER_FRACTION = 0.85
DEFAULT_TAIL_ERROR_RATE = 0.05
SOFT_CLIP_POLY_A_MIN_LLR_BITS = 15.0
DARK_CYCLE_GC_MIN_LLR_BITS = 19.0
FULL_READ_POLY_A_MIN_LLR_BITS = 21.5
MIN_ADAPTER_EXACT_EDGE = 8
MIN_ADAPTER_FUZZY_OVERLAP = 10
MAX_ADAPTER_ERROR_RATE = 0.15
_FLANK_REF_WINDOW = 60


@lru_cache(maxsize=1)
def _builtin_adapter_sequences() -> tuple[str, ...]:
    """Unique forward + reverse-complement adapter/primer sequences from the built-in catalogue."""
    seen: dict[str, None] = {}
    for adapter in BUILTIN_ADAPTER_CATALOGUE:
        seq = adapter.sequence.upper()
        seen.setdefault(seq, None)
        seen.setdefault(reverse_complement_dna(seq), None)
    return tuple(seen)


def resolve_soft_clips(
    soft_clips: str | None = None,
    *,
    default: str = SOFT_CLIPS,
) -> str:
    """Validate and resolve a ``soft_clips`` mode string.

    Parameters
    ----------
    soft_clips : str or None, optional
        Explicit mode: ``"auto"`` (use biological/mutational soft clips with
        consensus/length gating), ``"none"`` (strictly aligned bases only), or
        ``"raw"`` (keep terminal soft clips without consensus/length gating).
    default : str, optional
        Mode used when ``soft_clips`` is ``None``.

    Returns
    -------
    str
        Validated mode name from :data:`SOFT_CLIP_MODES`.
    """
    if default not in SOFT_CLIP_MODES:
        raise ValueError(
            f"Unsupported default soft_clips {default!r}; expected one of {SOFT_CLIP_MODES}"
        )
    if soft_clips is None:
        return default
    if soft_clips not in SOFT_CLIP_MODES:
        raise ValueError(
            f"Unsupported soft_clips {soft_clips!r}; expected one of {SOFT_CLIP_MODES}"
        )
    return soft_clips


@lru_cache(maxsize=256)
def _normalize_adapter_sequences_cached(extra_adapters: tuple[str, ...]) -> tuple[str, ...]:
    base = _builtin_adapter_sequences()
    if not extra_adapters:
        return base
    seen: dict[str, None] = {seq: None for seq in base}
    for raw in extra_adapters:
        seq = raw.upper()
        if len(seq) >= MIN_ADAPTER_EXACT_EDGE:
            seen.setdefault(seq, None)
            seen.setdefault(reverse_complement_dna(seq), None)
    return tuple(seen)


def normalize_adapter_sequences(extra_adapters: Sequence[str] = ()) -> tuple[str, ...]:
    """Return deduplicated uppercase forward + RC adapter sequences including built-in catalogue."""
    if not extra_adapters:
        return _builtin_adapter_sequences()
    return _normalize_adapter_sequences_cached(tuple(extra_adapters))


@lru_cache(maxsize=256)
def _reversed_adapter_sequences(adapters: tuple[str, ...]) -> tuple[str, ...]:
    """Return cached reversed adapter strings for left-edge clip trimming."""
    return tuple(adapter[::-1] for adapter in adapters)


def is_low_complexity_homopolymer(seq: str) -> bool:
    """Return True if ``seq`` is empty or >= 85% a single homopolymer nucleotide."""
    if not seq:
        return True
    if len(seq) >= MIN_POLY_A_CLIP_LENGTH:
        max_count = max(seq.count("A"), seq.count("C"), seq.count("G"), seq.count("T"))
        if max_count / len(seq) >= MAX_HOMOPOLYMER_FRACTION:
            return True
    return False


@dataclass(frozen=True, slots=True)
class HomopolymerScoringParams:
    """Precomputed LLR + X-drop scoring constants for one ``(error_rate, background_freq)``."""

    s_match: float
    s_mismatch: float
    default_xdrop: float
    leading_probe_len: int


@lru_cache(maxsize=64)
def homopolymer_scoring_params(
    error_rate: float,
    background_freq: float,
) -> HomopolymerScoringParams:
    """Compute and cache LLR + X-drop scoring constants."""
    s_match = math.log2((1.0 - error_rate) / background_freq)
    s_mismatch = math.log2(error_rate / (1.0 - background_freq))
    default_xdrop = max(8.0, 2.2 * abs(s_mismatch))
    # Any edge lacking ``base`` in its first ``leading_probe_len`` positions is
    # mathematically guaranteed to X-drop before recording any match.
    leading_probe_len = int(math.floor(default_xdrop / (-s_mismatch))) + 2
    return HomopolymerScoringParams(
        s_match=s_match,
        s_mismatch=s_mismatch,
        default_xdrop=default_xdrop,
        leading_probe_len=leading_probe_len,
    )


def scan_homopolymer_tail_upper(
    edge_u: str,
    base_u: str,
    *,
    s_match: float,
    s_mismatch: float,
    min_bits: float,
    xdrop: float,
    min_whole_clip_exact_length: int | None = None,
    min_length: int | None = None,
    max_err: float | None = None,
) -> tuple[int, int, bool]:
    """Core LLR + X-drop scan on already-validated uppercase ``edge_u`` and ``base_u``.

    Returns ``(tail_length, errors, stopped_by_xdrop)``.
    """
    n = len(edge_u)
    if n == 0:
        return 0, 0, True
    if (
        min_whole_clip_exact_length is not None
        and n >= min_whole_clip_exact_length
        and edge_u[0] == base_u
        and edge_u.count(base_u) == n
    ):
        return n, 0, False

    if max_err == 0.0:
        run = 0
        while run < n and edge_u[run] == base_u:
            run += 1
        if (
            run > 0
            and (min_length is None or run >= min_length)
            and run * s_match >= min_bits - 1e-12
        ):
            return run, 0, run < n
        return 0, 0, run < n

    leading_probe = int(math.floor(xdrop / (-s_mismatch))) + 2
    if n >= leading_probe and base_u not in edge_u[:leading_probe]:
        return 0, 0, True

    score = 0.0
    peak = 0.0
    errors = 0
    best_len = 0
    best_err = 0
    best_score = -math.inf
    stopped_by_xdrop = False

    for length, observed in enumerate(edge_u, 1):
        is_match = observed == base_u
        if is_match:
            score += s_match
            if score > peak:
                peak = score
        else:
            score += s_mismatch
            errors += 1
            if peak - score > xdrop:
                stopped_by_xdrop = True
                break
        if (
            is_match
            and score >= min_bits - 1e-12
            and (min_length is None or length >= min_length)
            and (max_err is None or errors <= length * max_err + 1e-12)
            and score > best_score
        ):
            best_score = score
            best_len = length
            best_err = errors

    return best_len, best_err, stopped_by_xdrop


def homopolymer_tail_match(
    edge: str,
    base: str,
    *,
    error_rate: float = DEFAULT_TAIL_ERROR_RATE,
    background_freq: float = 0.25,
    min_llr_bits: float = SOFT_CLIP_POLY_A_MIN_LLR_BITS,
    xdrop_bits: float | None = None,
    min_whole_clip_exact_length: int | None = None,
    min_length: int | None = None,
    max_error_rate: float | None = None,
) -> tuple[int, int]:
    """Measure a terminal homopolymer run from outer edge toward the anchor.

    Shared log-likelihood ratio (LLR) + X-drop scanner used by soft-clip
    screening (:func:`poly_a_tail_length`, :func:`dark_cycle_gc_tail_length`)
    and read-end inference (:func:`isovar.read_end_inference.poly_a_matches`).

    Under a homopolymer tail model with per-base error rate ``error_rate`` vs
    a biological sequence null with base frequency ``background_freq``:

    - Matching base scores ``s_match = log2((1 - error_rate) / background_freq) > 0``
    - Mismatching base scores ``s_mismatch = log2(error_rate / (1 - background_freq)) < 0``

    Extension stops once the cumulative score drops more than ``xdrop_bits``
    below its running peak so a distant tail cannot bridge through biological
    sequence, and the cut always terminates on a matching ``base``.

    Parameters
    ----------
    edge : str
        Sequence oriented from the outermost read/clip base inward toward the
        alignment anchor.
    base : str
        Single homopolymer nucleotide (``"A"``, ``"T"``, ``"G"``, or ``"C"``).
    error_rate : float, optional
        Expected sequencing error rate inside the tail (in ``(0, 0.5)``,
        default ``0.05``). Lower values penalize mismatches more heavily;
        higher values (e.g. ONT R9) tolerate noisier tails while requiring
        more matching bases to reach ``min_llr_bits``.
    background_freq : float, optional
        Background probability of ``base`` in biological sequence (default ``0.25``).
    min_llr_bits : float, optional
        Minimum cumulative log-odds score in bits required to call a tail.
    xdrop_bits : float or None, optional
        Maximum drop in bits below the running peak before halting extension.
        Defaults to ``max(8.0, 2.2 * abs(s_mismatch))``.
    min_whole_clip_exact_length : int or None, optional
        When set, an exact pure-``base`` run covering all of ``edge`` with
        length ``>= min_whole_clip_exact_length`` also matches.
    min_length : int or None, optional
        Optional explicit minimum tail length floor (used by explicit
        ``ReadEndProfile(min_poly_a_length=...)`` overrides).
    max_error_rate : float or None, optional
        Optional explicit maximum fraction of non-``base`` positions across
        the returned tail (used by explicit ``ReadEndProfile`` overrides).

    Returns
    -------
    tuple[int, int]
        ``(tail_length, errors)``; ``(0, 0)`` if no tail meets thresholds.
    """
    n = len(edge)
    if len(base) != 1:
        raise ValueError(f"Expected a single homopolymer base, got {base!r}")
    if (
        isinstance(error_rate, bool)
        or not isinstance(error_rate, (int, float))
        or not 0.0 < float(error_rate) < 0.5
    ):
        raise ValueError(f"error_rate must be in (0, 0.5), got {error_rate!r}")
    if (
        isinstance(background_freq, bool)
        or not isinstance(background_freq, (int, float))
        or not 0.0 < float(background_freq) < 1.0
    ):
        raise ValueError(f"background_freq must be in (0, 1), got {background_freq!r}")
    eff_err = float(error_rate)
    bg = float(background_freq)
    if 1.0 - eff_err <= bg:
        raise ValueError(
            f"error_rate ({eff_err}) and background_freq ({bg}) must satisfy 1 - error_rate > background_freq"
        )
    if (
        isinstance(min_llr_bits, bool)
        or not isinstance(min_llr_bits, (int, float))
        or float(min_llr_bits) < 0.0
    ):
        raise ValueError(f"min_llr_bits must be >= 0, got {min_llr_bits!r}")
    if xdrop_bits is not None and (
        isinstance(xdrop_bits, bool)
        or not isinstance(xdrop_bits, (int, float))
        or float(xdrop_bits) <= 0.0
    ):
        raise ValueError(f"xdrop_bits must be > 0, got {xdrop_bits!r}")
    if min_whole_clip_exact_length is not None and (
        type(min_whole_clip_exact_length) is not int or min_whole_clip_exact_length < 1
    ):
        raise ValueError(
            f"min_whole_clip_exact_length must be >= 1, got {min_whole_clip_exact_length!r}"
        )
    if min_length is not None and (type(min_length) is not int or min_length < 1):
        raise ValueError(f"min_length must be >= 1, got {min_length!r}")
    if max_error_rate is not None and (
        isinstance(max_error_rate, bool)
        or not isinstance(max_error_rate, (int, float))
        or not 0.0 <= float(max_error_rate) < 1.0
    ):
        raise ValueError(f"max_error_rate must be in [0, 1), got {max_error_rate!r}")

    if n == 0:
        return 0, 0
    params = homopolymer_scoring_params(eff_err, bg)
    xdrop = params.default_xdrop if xdrop_bits is None else float(xdrop_bits)
    best_len, best_err, _ = scan_homopolymer_tail_upper(
        edge.upper(),
        base.upper(),
        s_match=params.s_match,
        s_mismatch=params.s_mismatch,
        min_bits=float(min_llr_bits),
        xdrop=xdrop,
        min_whole_clip_exact_length=min_whole_clip_exact_length,
        min_length=min_length,
        max_err=None if max_error_rate is None else float(max_error_rate),
    )
    return best_len, best_err


def poly_a_tail_length(
    edge: str,
    base: str = "A",
    *,
    calibration: LibraryCalibration | None = None,
) -> int:
    """Measure an A or T tail on a soft clip from outer edge toward the anchor.

    Uses LLR + X-drop scoring calibrated by ``calibration`` when provided
    (otherwise defaulting to ``error_rate=0.05`` and ``background_freq=0.25``).
    Exact 5+ bp whole-clip pure A/T runs also match for short reads running
    off into a poly-A site.
    """
    err = DEFAULT_TAIL_ERROR_RATE if calibration is None else calibration.empirical_error_rate
    bg = 0.25 if calibration is None else calibration.background_freq(base)
    length, _errors = homopolymer_tail_match(
        edge,
        base,
        error_rate=err,
        background_freq=bg,
        min_llr_bits=SOFT_CLIP_POLY_A_MIN_LLR_BITS,
        min_whole_clip_exact_length=MIN_EXACT_TAIL_BASES,
    )
    return length


def dark_cycle_gc_tail_length(
    edge: str,
    base: str = "G",
    *,
    calibration: LibraryCalibration | None = None,
) -> int:
    """Measure an outer 2-color dark-cycle poly-G (or RC poly-C) tail."""
    err = DEFAULT_TAIL_ERROR_RATE if calibration is None else calibration.empirical_error_rate
    bg = 0.25 if calibration is None else calibration.background_freq(base)
    length, _errors = homopolymer_tail_match(
        edge,
        base,
        error_rate=err,
        background_freq=bg,
        min_llr_bits=DARK_CYCLE_GC_MIN_LLR_BITS,
    )
    return length


def trim_dark_cycle_gc_tail(
    clip: str,
    *,
    side: str,
    is_reverse: bool | None = None,
    calibration: LibraryCalibration | None = None,
) -> tuple[int, int]:
    """Return retained bounds after stripping outer 3'-end 2-color poly-G dark-cycle tails.

    In BAM orientation, 2-color SBS dark-cycle poly-G occurs at the 3' end in
    sequencing orientation: trailing ``G`` on the right clip of forward reads
    (``is_reverse=False``) and leading ``C`` on the left clip of reverse reads
    (``is_reverse=True``). Opposite ends and bases are preserved.
    """
    n = len(clip)
    if n < MIN_POLY_GC_DARK_CYCLE_LENGTH:
        return 0, n
    if calibration is not None and not calibration.trim_dark_cycle_poly_g:
        return 0, n
    if is_reverse is False:
        if side != "right":
            return 0, n
        target_base = "G"
    elif is_reverse is True:
        if side != "left":
            return 0, n
        target_base = "C"
    else:
        # Without explicit strand, BAM right clips carry forward 3' G tails and
        # BAM left clips carry reverse-complemented 3' C tails.
        target_base = "G" if side == "right" else "C"
    edge = clip if side == "left" else clip[::-1]
    best = dark_cycle_gc_tail_length(edge, target_base, calibration=calibration)
    return (best, n) if side == "left" else (0, n - best)


def is_poly_at_tail(edge: str, *, calibration: LibraryCalibration | None = None) -> bool:
    """Return True if an outer-to-anchor clip segment is a poly(A) or poly(T) tail."""
    if not edge:
        return False
    return bool(
        poly_a_tail_length(edge, "A", calibration=calibration)
        or poly_a_tail_length(edge, "T", calibration=calibration)
    )


def trim_poly_at_tail(
    clip: str,
    *,
    side: str,
    calibration: LibraryCalibration | None = None,
) -> tuple[int, int]:
    """Return retained bounds after screening the outer A or T tail."""
    n = len(clip)
    if n < MIN_EXACT_TAIL_BASES:
        return 0, n
    err = DEFAULT_TAIL_ERROR_RATE if calibration is None else calibration.empirical_error_rate
    params_a = homopolymer_scoring_params(
        err, 0.25 if calibration is None else calibration.background_freq("A")
    )
    params_t = homopolymer_scoring_params(
        err, 0.25 if calibration is None else calibration.background_freq("T")
    )
    probe_len = max(params_a.leading_probe_len, params_t.leading_probe_len)
    if n >= probe_len:
        probe = (clip[:probe_len] if side == "left" else clip[-probe_len:]).upper()
        check_a = "A" in probe
        check_t = "T" in probe
        if not check_a and not check_t:
            return 0, n
    else:
        check_a = True
        check_t = True

    # For long reads, scan a bounded 256-bp outer window first and only
    # materialize the full (reversed) sequence if the scan does not X-drop
    # within that window, preserving exact results in O(1) on long reads.
    window = 256
    if n > window:
        edge_win = (clip[:window] if side == "left" else clip[-window:][::-1]).upper()
    else:
        edge_win = (clip if side == "left" else clip[::-1]).upper()
    edge_full: str | None = None

    best = 0
    for base, do_check, params in (("A", check_a, params_a), ("T", check_t, params_t)):
        if not do_check:
            continue
        length, _errs, xdropped = scan_homopolymer_tail_upper(
            edge_win,
            base,
            s_match=params.s_match,
            s_mismatch=params.s_mismatch,
            min_bits=SOFT_CLIP_POLY_A_MIN_LLR_BITS,
            xdrop=params.default_xdrop,
            min_whole_clip_exact_length=MIN_EXACT_TAIL_BASES if n <= window else None,
        )
        if n > window and not xdropped:
            if edge_full is None:
                edge_full = (clip if side == "left" else clip[::-1]).upper()
            length, _errs, _ = scan_homopolymer_tail_upper(
                edge_full,
                base,
                s_match=params.s_match,
                s_mismatch=params.s_mismatch,
                min_bits=SOFT_CLIP_POLY_A_MIN_LLR_BITS,
                xdrop=params.default_xdrop,
                min_whole_clip_exact_length=MIN_EXACT_TAIL_BASES,
            )
        if length > best:
            best = length
    return (best, n) if side == "left" else (0, n - best)


@dataclass(frozen=True, slots=True)
class AdapterSeedChunk:
    """One reversed pigeonhole seed chunk from an adapter prefix."""

    reversed_sequence: str
    start: int
    end: int


@dataclass(frozen=True, slots=True)
class AdapterOverlapBand:
    """Constant-edit-budget partial-overlap band ``[min_overlap, max_overlap]``."""

    min_overlap: int
    max_overlap: int
    edit_budget: int
    seed_chunks: tuple[AdapterSeedChunk, ...]


@dataclass(frozen=True, slots=True)
class PreparedAdapter:
    """Precomputed exact and pigeonhole-band seed tables for one adapter sequence."""

    sequence: str
    exact_seed: str
    reversed_sequence: str
    full_edit_budget: int
    full_seeds: tuple[str, ...]
    overlap_bands: tuple[AdapterOverlapBand, ...]


@lru_cache(maxsize=256)
def prepare_adapter_entries(
    adapters: tuple[str, ...],
    max_error_rate: float,
) -> tuple[PreparedAdapter, ...]:
    """Precompute exact seed & band-bounded pigeonhole tables per adapter catalogue.

    For partial right-edge overlaps ``ov in [MIN_ADAPTER_FUZZY_OVERLAP, len(adapter)]``
    grouped into constant-budget bands ``b = int(ov * max_error_rate)`` over
    ``[min_overlap, max_overlap]``, any alignment of ``adapter[:ov]`` to a suffix
    of ``sub`` with ``<= b`` edits incurs ``<= b`` edits across
    ``adapter[:min_overlap]``. By the pigeonhole principle, at least one of
    ``b + 1`` disjoint chunks ``adapter[start:end]`` must match verbatim inside
    ``sub_rev[max(0, ov - end - b) : ov - start + b]`` (hence within
    ``sub_rev[max(0, min_overlap - end - b) : max_overlap - start + b]`` for the band).
    """
    entries: list[PreparedAdapter] = []
    for adapter in adapters:
        alen = len(adapter)
        if alen < MIN_ADAPTER_EXACT_EDGE:
            continue
        exact_seed = adapter[:MIN_ADAPTER_EXACT_EDGE]
        adapter_rev = adapter[::-1]
        full_budget = int(alen * max_error_rate)
        n_full = full_budget + 1
        if n_full <= alen:
            base_len, rem = divmod(alen, n_full)
            seeds: list[str] = []
            pos = 0
            for j in range(n_full):
                clen = base_len + (1 if j < rem else 0)
                seeds.append(adapter[pos : pos + clen])
                pos += clen
            full_seeds = tuple(seeds)
        else:
            full_seeds = ()

        bands: list[AdapterOverlapBand] = []
        ov = MIN_ADAPTER_FUZZY_OVERLAP
        while ov <= alen:
            b = int(ov * max_error_rate)
            hi_ov = ov
            while hi_ov + 1 <= alen and int((hi_ov + 1) * max_error_rate) == b:
                hi_ov += 1
            n_chunks = b + 1
            if n_chunks <= ov:
                base_len, rem = divmod(ov, n_chunks)
                chunks: list[AdapterSeedChunk] = []
                pos = 0
                for j in range(n_chunks):
                    clen = base_len + (1 if j < rem else 0)
                    c_end = pos + clen
                    chunks.append(
                        AdapterSeedChunk(
                            reversed_sequence=adapter[pos:c_end][::-1],
                            start=pos,
                            end=c_end,
                        )
                    )
                    pos = c_end
                band_chunks = tuple(chunks)
            else:
                band_chunks = ()
            bands.append(
                AdapterOverlapBand(
                    min_overlap=ov,
                    max_overlap=hi_ov,
                    edit_budget=b,
                    seed_chunks=band_chunks,
                )
            )
            ov = hi_ov + 1

        entries.append(
            PreparedAdapter(
                sequence=adapter,
                exact_seed=exact_seed,
                reversed_sequence=adapter_rev,
                full_edit_budget=full_budget,
                full_seeds=full_seeds,
                overlap_bands=tuple(bands),
            )
        )
    return tuple(entries)


@dataclass(frozen=True, slots=True)
class PreparedAdapterCatalogue:
    """Compiled multi-adapter seed and positional index for fast exact screening."""

    entries: tuple[PreparedAdapter, ...]
    seed_regex: re.Pattern[str] | None
    seed_word_masks: dict[str, tuple[int, int]]
    always_full_mask: int
    ov_budgets: tuple[int, ...]
    max_tail_window: int
    tail_pos6: tuple[tuple[int, dict[str, tuple[tuple[int, int], ...]]], ...]
    tail_pos5: tuple[tuple[int, dict[str, tuple[tuple[int, int], ...]]], ...]
    tail_pos4: tuple[tuple[int, dict[str, tuple[tuple[int, int], ...]]], ...]
    tail_unindexed_ov: tuple[tuple[int, int], ...]
    max_left_head: int
    left_pos5: tuple[tuple[int, dict[str, tuple[tuple[int, int], ...]]], ...]
    left_unindexed_entries: tuple[int, ...]


def build_trie_regex_pattern(words: Sequence[str]) -> str:
    """Compile a prefix-shared trie regex that greedily matches the longest word at a position."""
    trie: dict[str, Any] = {}
    for word in words:
        node = trie
        for ch in word:
            node = node.setdefault(ch, {})
        node[""] = None

    def emit(node: dict[str, Any]) -> str:
        if "" in node and len(node) == 1:
            return ""
        parts = [re.escape(ch) + emit(node[ch]) for ch in sorted(k for k in node if k != "")]
        res = parts[0] if len(parts) == 1 else "(?:" + "|".join(parts) + ")"
        return "(?:" + res + ")?" if "" in node else res

    return emit(trie)


@lru_cache(maxsize=256)
def prepare_adapter_catalogue(
    adapters: tuple[str, ...],
    max_error_rate: float,
) -> PreparedAdapterCatalogue:
    """Build cached trie and positional seed indexes across ``adapters``."""
    entries = prepare_adapter_entries(adapters, max_error_rate)
    if not entries:
        return PreparedAdapterCatalogue(
            entries=(),
            seed_regex=None,
            seed_word_masks={},
            always_full_mask=0,
            ov_budgets=(),
            max_tail_window=0,
            tail_pos6=(),
            tail_pos5=(),
            tail_pos4=(),
            tail_unindexed_ov=(),
            max_left_head=0,
            left_pos5=(),
            left_unindexed_entries=(),
        )

    raw_exact: dict[str, int] = {}
    raw_full: dict[str, int] = {}
    always_full_mask = 0
    for idx, entry in enumerate(entries):
        bit = 1 << idx
        raw_exact[entry.exact_seed] = raw_exact.get(entry.exact_seed, 0) | bit
        if entry.full_seeds:
            for seed in entry.full_seeds:
                raw_full[seed] = raw_full.get(seed, 0) | bit
        else:
            always_full_mask |= bit

    all_words = sorted(set(raw_exact) | set(raw_full))
    # Prefix closure: when two words share a prefix (e.g. a 5-mer and a 6-mer),
    # the greedy lookahead returns the longest match at each position, so fold
    # every shorter prefix's masks into the longer word.
    seed_word_masks: dict[str, tuple[int, int]] = {}
    for word in all_words:
        em = 0
        fm = 0
        for prefix_len in range(1, len(word) + 1):
            pref = word[:prefix_len]
            if pref in raw_exact:
                em |= raw_exact[pref]
            if pref in raw_full:
                fm |= raw_full[pref]
        seed_word_masks[word] = (em, fm)
    seed_regex = (
        re.compile("(?=(" + build_trie_regex_pattern(all_words) + "))")
        if all_words
        else None
    )

    max_alen = max(len(e.sequence) for e in entries)
    ov_budgets = tuple(int(ov * max_error_rate) for ov in range(max_alen + 1))

    # Positional per-overlap reverse-tail index covering only the last ``max_tail_window`` bases.
    # Each overlap ``ov`` partitions ``adapter[:ov]`` into ``budget + 1`` disjoint chunks;
    # at least one chunk must land at ``pos in [max(0, ov - c_end - budget), ov - c_end + budget]``
    # inside ``tail_rev``. Indexing by exact ``ov`` bitmask uses 6-mers wherever ``clen >= 6``
    # and eliminates per-ov ``str.find`` scanning.
    max_tail_window = max(len(e.sequence) + e.full_edit_budget for e in entries)
    tbl6: list[dict[str, dict[int, int]]] = [{} for _ in range(max_tail_window)]
    tbl5: list[dict[str, dict[int, int]]] = [{} for _ in range(max_tail_window)]
    tbl4: list[dict[str, dict[int, int]]] = [{} for _ in range(max_tail_window)]
    unindexed_by_entry: dict[int, int] = {}
    for e_idx, entry in enumerate(entries):
        adapter = entry.sequence
        alen = len(adapter)
        for ov in range(MIN_ADAPTER_FUZZY_OVERLAP, alen + 1):
            budget = ov_budgets[ov]
            n_chunks = budget + 1
            ov_bit = 1 << ov
            if n_chunks > ov:
                unindexed_by_entry[e_idx] = unindexed_by_entry.get(e_idx, 0) | ov_bit
                continue
            base_len, rem = divmod(ov, n_chunks)
            if base_len < 4:
                unindexed_by_entry[e_idx] = unindexed_by_entry.get(e_idx, 0) | ov_bit
                continue
            cpos = 0
            for j in range(n_chunks):
                clen = base_len + (1 if j < rem else 0)
                c_start = cpos
                c_end = cpos + clen
                cpos = c_end
                c_rev = adapter[c_start:c_end][::-1]
                w_lo = max(0, ov - c_end - budget)
                if clen >= 6:
                    klen = 6
                    target_tbl = tbl6
                elif clen == 5:
                    klen = 5
                    target_tbl = tbl5
                else:
                    klen = 4
                    target_tbl = tbl4
                key = c_rev[:klen]
                w_hi = min(max_tail_window - klen, ov - c_end + budget)
                for pos in range(w_lo, w_hi + 1):
                    slot = target_tbl[pos].setdefault(key, {})
                    slot[e_idx] = slot.get(e_idx, 0) | ov_bit

    tail_pos6 = tuple(
        (pos, {k: tuple(v.items()) for k, v in d.items()})
        for pos, d in enumerate(tbl6)
        if d
    )
    tail_pos5 = tuple(
        (pos, {k: tuple(v.items()) for k, v in d.items()})
        for pos, d in enumerate(tbl5)
        if d
    )
    tail_pos4 = tuple(
        (pos, {k: tuple(v.items()) for k, v in d.items()})
        for pos, d in enumerate(tbl4)
        if d
    )

    # Positional 5-mer left-edge index for offsets 0..4 (matching full adapter length).
    max_left_offset = 4
    max_left_head = max_alen + max_left_offset
    left_tbl: list[dict[str, list[tuple[int, int]]]] = [{} for _ in range(max_left_head)]
    left_unindexed: list[int] = []
    for e_idx, entry in enumerate(entries):
        adapter = entry.sequence
        alen = len(adapter)
        left_budget = 0 if alen < MIN_ADAPTER_FUZZY_OVERLAP else int(alen * max_error_rate)
        n_chunks = left_budget + 1
        base_len, rem = divmod(alen, n_chunks)
        if base_len < 5:
            left_unindexed.append(e_idx)
            continue
        pos = 0
        for j in range(n_chunks):
            clen = base_len + (1 if j < rem else 0)
            key = adapter[pos : pos + 5]
            for off in range(max_left_offset + 1):
                left_tbl[off + pos].setdefault(key, []).append((e_idx, off))
            pos += clen

    left_pos5 = tuple(
        (pos, {k: tuple(dict.fromkeys(v)) for k, v in d.items()})
        for pos, d in enumerate(left_tbl)
        if d
    )

    return PreparedAdapterCatalogue(
        entries=entries,
        seed_regex=seed_regex,
        seed_word_masks=seed_word_masks,
        always_full_mask=always_full_mask,
        ov_budgets=ov_budgets,
        max_tail_window=max_tail_window,
        tail_pos6=tail_pos6,
        tail_pos5=tail_pos5,
        tail_pos4=tail_pos4,
        tail_unindexed_ov=tuple(unindexed_by_entry.items()),
        max_left_head=max_left_head,
        left_pos5=left_pos5,
        left_unindexed_entries=tuple(left_unindexed),
    )


def scan_adapter_seeds(
    sub: str,
    catalogue: PreparedAdapterCatalogue,
) -> tuple[int, int]:
    """Return ``(exact_entry_mask, full_entry_mask)`` for all seeds present in ``sub``."""
    exact_mask = 0
    full_mask = catalogue.always_full_mask
    regex = catalogue.seed_regex
    if regex is not None:
        word_masks = catalogue.seed_word_masks
        for hit in regex.finditer(sub):
            e_bit, f_bit = word_masks[hit.group(1)]
            exact_mask |= e_bit
            full_mask |= f_bit
    return exact_mask, full_mask


def scan_tail_overlap_candidates(
    tail_rev: str,
    catalogue: PreparedAdapterCatalogue,
) -> tuple[int, dict[int, int]]:
    """Return ``(entry_mask, entry_to_ov_mask)`` for candidate overlap lengths in ``tail_rev``."""
    n_tail = len(tail_rev)
    entry_mask = 0
    ov_masks: dict[int, int] = {}
    for pos, tbl in catalogue.tail_pos6:
        if pos + 6 > n_tail:
            break
        hits = tbl.get(tail_rev[pos : pos + 6])
        if hits is not None:
            for e_idx, ob in hits:
                entry_mask |= 1 << e_idx
                ov_masks[e_idx] = ov_masks.get(e_idx, 0) | ob
    for pos, tbl in catalogue.tail_pos5:
        if pos + 5 > n_tail:
            break
        hits = tbl.get(tail_rev[pos : pos + 5])
        if hits is not None:
            for e_idx, ob in hits:
                entry_mask |= 1 << e_idx
                ov_masks[e_idx] = ov_masks.get(e_idx, 0) | ob
    for pos, tbl in catalogue.tail_pos4:
        if pos + 4 > n_tail:
            break
        hits = tbl.get(tail_rev[pos : pos + 4])
        if hits is not None:
            for e_idx, ob in hits:
                entry_mask |= 1 << e_idx
                ov_masks[e_idx] = ov_masks.get(e_idx, 0) | ob
    for e_idx, ob in catalogue.tail_unindexed_ov:
        entry_mask |= 1 << e_idx
        ov_masks[e_idx] = ov_masks.get(e_idx, 0) | ob
    return entry_mask, ov_masks


def trim_left_edge_adapter(
    sequence: str,
    adapters: tuple[str, ...],
    *,
    max_error_rate: float = MAX_ADAPTER_ERROR_RATE,
) -> int:
    """Return left-edge cut position if a known adapter starts within the first 4 bases.

    Used for full unmapped reads where 5' adapters anchor near the left edge
    (offsets ``0..4``), avoiding mistaking an internal 3' adapter for a 5' adapter.
    """
    n = len(sequence)
    if n < MIN_ADAPTER_EXACT_EDGE or not adapters:
        return 0
    catalogue = prepare_adapter_catalogue(adapters, max_error_rate)
    entries = catalogue.entries
    if not entries:
        return 0

    max_offsets = min(5, n - MIN_ADAPTER_EXACT_EDGE + 1)
    head = sequence[: catalogue.max_left_head]
    head_len = len(head)
    candidates: set[tuple[int, int]] | None = None
    for pos, tbl in catalogue.left_pos5:
        if pos + 5 > head_len:
            break
        hit = tbl.get(head[pos : pos + 5])
        if hit is not None:
            if candidates is None:
                candidates = set(hit)
            else:
                candidates.update(hit)

    best_cut = 0

    def _check_entry_offset(adapter: str, offset: int) -> None:
        nonlocal best_cut
        cmp_len = min(len(adapter), n - offset)
        if cmp_len < MIN_ADAPTER_EXACT_EDGE or offset + cmp_len <= best_cut:
            return
        max_err = 0 if cmp_len < MIN_ADAPTER_FUZZY_OVERLAP else int(cmp_len * max_error_rate)
        mismatches = 0
        for a, b in zip(sequence[offset : offset + cmp_len], adapter[:cmp_len]):
            if a != b:
                mismatches += 1
                if mismatches > max_err:
                    return
        best_cut = offset + cmp_len

    if candidates:
        for e_idx, offset in candidates:
            if offset < max_offsets:
                _check_entry_offset(entries[e_idx].sequence, offset)

    for e_idx in catalogue.left_unindexed_entries:
        adapter = entries[e_idx].sequence
        for offset in range(max_offsets):
            _check_entry_offset(adapter, offset)

    # Reads shorter than ``alen + 4`` can match a truncated adapter prefix whose
    # trailing pigeonhole chunk falls past the read end; verify those entries directly.
    if n < catalogue.max_left_head:
        unindexed_set = set(catalogue.left_unindexed_entries)
        for e_idx, entry in enumerate(entries):
            if e_idx in unindexed_set:
                continue
            if len(entry.sequence) + 4 > n:
                adapter = entry.sequence
                for offset in range(max_offsets):
                    _check_entry_offset(adapter, offset)

    return best_cut


def trim_right_edge_adapter(
    clip: str,
    adapters: tuple[str, ...],
    max_error_rate: float = MAX_ADAPTER_ERROR_RATE,
) -> tuple[int, int]:
    """Uncached right-edge adapter trimmer using compiled trie/tail prefiltering and SHW."""
    n = len(clip)
    if n < MIN_ADAPTER_EXACT_EDGE:
        return 0, n

    edlib = _edlib
    catalogue = prepare_adapter_catalogue(adapters, max_error_rate)
    entries = catalogue.entries
    if not entries:
        return 0, n
    max_tail_window = catalogue.max_tail_window
    ov_budgets = catalogue.ov_budgets

    cut = n
    for _ in range(4):
        if cut < MIN_ADAPTER_EXACT_EDGE:
            break
        start_cut = cut
        sub = clip[:cut]
        exact_mask, full_mask = scan_adapter_seeds(sub, catalogue)

        # 1. Exact prefix of an adapter at/before the right edge (>= 8 bp)
        #    covering from match_pos to the right end (or full adapter inside clip).
        remaining_exact = exact_mask
        while remaining_exact:
            lsb = remaining_exact & -remaining_exact
            idx = lsb.bit_length() - 1
            remaining_exact ^= lsb
            entry = entries[idx]
            adapter = entry.sequence
            pos = sub.find(entry.exact_seed)
            while pos != -1 and pos < cut:
                rem = len(sub) - pos
                cmp_len = rem if rem < len(adapter) else len(adapter)
                mismatches = sum(
                    1 for a, b in zip(sub[pos : pos + cmp_len], adapter[:cmp_len]) if a != b
                )
                max_err = (
                    0 if cmp_len < MIN_ADAPTER_FUZZY_OVERLAP else int(cmp_len * max_error_rate)
                )
                if mismatches <= max_err:
                    cut = pos
                    if cut < MIN_ADAPTER_EXACT_EDGE:
                        return 0, cut
                    sub = clip[:cut]
                    exact_mask, full_mask = scan_adapter_seeds(sub, catalogue)
                    remaining_exact = exact_mask & ~((1 << (idx + 1)) - 1)
                    break
                pos = sub.find(entry.exact_seed, pos + 1)

        # 2. Error-tolerant partial/full adapter match on the surviving clip using edlib.
        if edlib is not None and cut >= MIN_ADAPTER_FUZZY_OVERLAP:
            tail_rev = sub[-max_tail_window:][::-1]
            tail_entry_mask, tail_ov_masks = scan_tail_overlap_candidates(tail_rev, catalogue)
            remaining_active = full_mask | tail_entry_mask
            while remaining_active:
                lsb = remaining_active & -remaining_active
                idx = lsb.bit_length() - 1
                remaining_active ^= lsb
                entry = entries[idx]
                adapter = entry.sequence
                adapter_rev = entry.reversed_sequence
                full_budget = entry.full_edit_budget
                alen = len(adapter)

                if ((full_mask >> idx) & 1) and len(sub) >= alen:
                    dist_res = edlib.align(adapter, sub, mode="HW", task="distance", k=full_budget)
                    if dist_res["editDistance"] >= 0:
                        res = edlib.align(adapter, sub, mode="HW", task="locations", k=full_budget)
                        dist = res["editDistance"]
                        if dist >= 0 and res["locations"]:
                            min_end = min(loc[1] for loc in res["locations"])
                            if dist > 0:
                                first = max(0, min_end + 1 - alen - dist)
                                anchored = edlib.align(
                                    adapter_rev,
                                    sub[first : min_end + 1][::-1],
                                    mode="SHW",
                                    task="locations",
                                    k=dist,
                                )
                                starts = [min_end - rev_end for _, rev_end in anchored["locations"]]
                                start_pos = (
                                    max(starts) if starts else min(loc[0] for loc in res["locations"])
                                )
                            else:
                                start_pos = min(
                                    loc[0] for loc in res["locations"] if loc[1] == min_end
                                )
                            if start_pos < cut:
                                cut = start_pos
                                sub = clip[:cut]
                                if cut < MIN_ADAPTER_FUZZY_OVERLAP:
                                    break
                                _, full_mask = scan_adapter_seeds(sub, catalogue)
                                tail_rev = sub[-max_tail_window:][::-1]
                                tail_entry_mask, tail_ov_masks = scan_tail_overlap_candidates(
                                    tail_rev, catalogue
                                )
                                remaining_active = (full_mask | tail_entry_mask) & ~(
                                    (1 << (idx + 1)) - 1
                                )

                # Partial adapter prefix anchored at the right edge of sub via exact per-ov
                # pigeonhole lookup + distance-first reversed SHW (maximizing ov - 3*errors).
                ov_mask = tail_ov_masks.get(idx, 0)
                if not ov_mask:
                    continue
                sub_len = len(sub)
                max_ov = sub_len if sub_len < alen else alen
                best_score: tuple[int, int, int] | None = None
                best_consumed = 0
                while ov_mask:
                    ov_lsb = ov_mask & -ov_mask
                    ov = ov_lsb.bit_length() - 1
                    ov_mask ^= ov_lsb
                    if ov > max_ov:
                        break
                    budget = ov_budgets[ov]
                    if budget == 0:
                        if adapter_rev[alen - ov :] == tail_rev[:ov]:
                            score = (ov, 0, ov)
                            if best_score is None or score > best_score:
                                best_score = score
                                best_consumed = ov
                        continue
                    query_ov = adapter_rev[alen - ov :]
                    target_ov = tail_rev[: ov + budget]
                    dist_res = edlib.align(query_ov, target_ov, mode="SHW", task="distance", k=budget)
                    dist = dist_res["editDistance"]
                    if dist < 0 or dist > budget:
                        continue
                    score = (ov - 3 * dist, -dist, ov)
                    if best_score is not None and score <= best_score:
                        continue
                    res = edlib.align(query_ov, target_ov, mode="SHW", task="locations", k=dist)
                    if res["locations"]:
                        # Pick shortest consumed suffix on tie so we never over-cut into biology.
                        consumed = min(
                            loc[1] for loc in res["locations"] if loc[1] is not None
                        ) + 1
                        if consumed <= sub_len:
                            best_score = score
                            best_consumed = consumed
                if best_consumed:
                    cut = sub_len - best_consumed
                    sub = clip[:cut]
                    if cut < MIN_ADAPTER_FUZZY_OVERLAP:
                        break
                    _, full_mask = scan_adapter_seeds(sub, catalogue)
                    tail_rev = sub[-max_tail_window:][::-1]
                    tail_entry_mask, tail_ov_masks = scan_tail_overlap_candidates(
                        tail_rev, catalogue
                    )
                    remaining_active = (full_mask | tail_entry_mask) & ~((1 << (idx + 1)) - 1)
        if cut >= start_cut:
            break
    return 0, cut


@lru_cache(maxsize=8192)
def _trim_adapter_from_clip_right(
    clip: str,
    adapters: tuple[str, ...],
    max_error_rate: float,
) -> tuple[int, int]:
    """Cached right-edge adapter trimmer for short soft clips."""
    return trim_right_edge_adapter(clip, adapters, max_error_rate)


def trim_adapter_from_clip(
    clip: str,
    *,
    side: str,
    adapters: tuple[str, ...],
    max_error_rate: float = MAX_ADAPTER_ERROR_RATE,
) -> tuple[int, int]:
    """Strip any known adapter/primer match reaching the outer edge of ``clip``.

    Iterates until convergence (bounded) so stacked outer + inner adapters
    (e.g. ONT ligation adapter + cDNA primer) are stripped regardless of
    catalogue order. Biological sequence between the genomic alignment anchor
    and the adapter is preserved; only adapters and sequence beyond them toward
    the read end are removed.
    """
    n = len(clip)
    if n < MIN_ADAPTER_EXACT_EDGE:
        return 0, n

    if side == "left":
        rev_lo, rev_hi = _trim_adapter_from_clip_right(
            clip[::-1],
            _reversed_adapter_sequences(adapters),
            max_error_rate,
        )
        return n - rev_hi, n - rev_lo

    return _trim_adapter_from_clip_right(clip, adapters, max_error_rate)


def screen_terminal_soft_clip(
    sequence: str,
    base_qualities: Sequence[int | None] | None,
    clip_start: int,
    clip_end: int,
    *,
    side: str,
    extra_adapters: Sequence[str] = (),
    min_base_quality: int | None = None,
    clip_reference=None,
    trim_adapters: bool = True,
    trim_poly_a: bool = True,
    trim_low_quality: bool = True,
    is_reverse: bool | None = None,
    calibration: LibraryCalibration | None = None,
) -> tuple[int, int]:
    """Screen a single terminal soft clip, stripping enabled technical artifacts.

    Removes outer low-quality decay (``Q < min_base_quality``) and ``N`` bases
    when ``trim_low_quality`` is True, terminal poly-A/T tails and low-complexity
    homopolymer clips when ``trim_poly_a`` is True, and known library
    adapters/primers when ``trim_adapters`` is True. When ``calibration`` is
    supplied, low-quality floor, tail LLR error rate/background frequency,
    adapter error tolerance, and 2-color poly-G gating adapt to the library.
    Preserves biological sequence adjacent to the genomic alignment anchor.

    Returns ``(screened_start, screened_end)`` in original query coordinates.
    An empty interval ``(anchor, anchor)`` means the entire clip was technical.
    """
    if side not in ("left", "right"):
        raise ValueError(f"Expected side 'left' or 'right', got {side!r}")
    anchor = clip_end if side == "left" else clip_start
    if clip_end <= clip_start:
        return anchor, anchor

    effective_min_q = (
        (calibration.min_clip_base_quality if calibration is not None else MIN_CLIP_BASE_QUALITY)
        if min_base_quality is None
        else min_base_quality
    )
    adapter_err_rate = (
        calibration.adapter_max_error_rate
        if calibration is not None
        else MAX_ADAPTER_ERROR_RATE
    )

    lo, hi = clip_start, clip_end
    # 1. Strip outer low-Q decay and N bases inward from the read end.
    if trim_low_quality:
        if side == "right":
            while hi > lo:
                base = sequence[hi - 1]
                q = None if base_qualities is None else base_qualities[hi - 1]
                if base == "N" or base == "n" or (q is not None and q < effective_min_q):
                    hi -= 1
                else:
                    break
        else:
            while lo < hi:
                base = sequence[lo]
                q = None if base_qualities is None else base_qualities[lo]
                if base == "N" or base == "n" or (q is not None and q < effective_min_q):
                    lo += 1
                else:
                    break

        if hi <= lo:
            return anchor, anchor

    # Preserve independently placed clips after base-quality filtering.
    # Anchor, allele and fragment support checks still apply downstream.
    if clip_reference is not None:
        clip_reference.verify_files()
        if sequence[lo:hi].upper() in clip_reference.matches:
            return lo, hi

    # 1b. Strip outer Illumina 2-color dark-cycle poly-G (3' sequencing end only).
    if trim_low_quality:
        clip_seq = sequence[lo:hi].upper()
        g_lo, g_hi = trim_dark_cycle_gc_tail(
            clip_seq,
            side=side,
            is_reverse=is_reverse,
            calibration=calibration,
        )
        lo += g_lo
        hi = lo + (g_hi - g_lo)
        if hi <= lo:
            return anchor, anchor

    # 2. Strip outer poly-A / poly-T tail.
    if trim_poly_a:
        clip_seq = sequence[lo:hi].upper()
        p_lo, p_hi = trim_poly_at_tail(clip_seq, side=side, calibration=calibration)
        lo += p_lo
        hi = lo + (p_hi - p_lo)
        if hi <= lo:
            return anchor, anchor

    # 3. Strip known library adapters/primers from the outer edge.
    if trim_adapters:
        adapters = normalize_adapter_sequences(extra_adapters)
        clip_seq = sequence[lo:hi].upper()
        a_lo, a_hi = trim_adapter_from_clip(
            clip_seq,
            side=side,
            adapters=adapters,
            max_error_rate=adapter_err_rate,
        )
        lo += a_lo
        hi = lo + (a_hi - a_lo)
        if hi <= lo:
            return anchor, anchor

    # 4. Re-check poly-A/T (e.g., poly-A sitting right before a 3' adapter!).
    if trim_poly_a and trim_adapters:
        clip_seq = sequence[lo:hi].upper()
        p_lo, p_hi = trim_poly_at_tail(clip_seq, side=side, calibration=calibration)
        lo += p_lo
        hi = lo + (p_hi - p_lo)
        if hi <= lo:
            return anchor, anchor

    # 5. Reject if any remaining N sits adjacent to the anchor or remaining clip is homopolymer.
    clip_seq = sequence[lo:hi].upper()
    if (trim_low_quality and "N" in clip_seq) or (trim_poly_a and is_low_complexity_homopolymer(clip_seq)):
        return anchor, anchor

    return lo, hi


@dataclass(frozen=True)
class VariantClipTarget:
    """Genomic/spliced context for one-sided soft-clip complex-variant rescue."""

    base0_start_inclusive: int
    base0_end_exclusive: int
    trimmed_alt: str
    upstream_refs: tuple[str, ...]
    downstream_refs: tuple[str, ...]
    trimmed_ref: str = ""


@dataclass(frozen=True)
class SoftClipVariantRescue:
    """Recovered allele query interval and screened clip bounds from a one-sided soft clip."""

    read_start: int
    read_end: int
    retained_start: int
    retained_end: int
    side: str


def variant_clip_target_for_variant(variant: Any) -> VariantClipTarget | None:
    """Build one-sided soft-clip rescue context for ``variant`` (zero FASTA I/O)."""
    try:
        trimmed_base1_start, trimmed_ref, trimmed_alt = trim_variant(variant)
    except Exception:
        return None
    if trimmed_alt is None:
        return None
    alt_str = str(trimmed_alt).upper()
    ref_str = str(trimmed_ref or "").upper()
    if len(ref_str) == 0:
        base0_start = trimmed_base1_start
        base0_end = trimmed_base1_start
    else:
        base0_start = trimmed_base1_start - 1
        base0_end = base0_start + len(ref_str)

    upstream: list[str] = []
    downstream: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    try:
        transcripts = getattr(variant, "transcripts", ()) or ()
    except Exception:
        transcripts = ()
    for transcript in transcripts:
        try:
            seq = getattr(transcript, "sequence", None)
            if not seq:
                continue
            cdna_start, cdna_end = interbase_range_affected_by_variant_on_transcript(
                variant, transcript
            )
        except (NoExonicReferenceBases, ValueError, KeyError, AttributeError):
            continue
        strand = getattr(transcript, "strand", "+")
        if strand == "+":
            up = seq[max(0, cdna_start - _FLANK_REF_WINDOW) : cdna_start].upper()
            down = seq[cdna_end : cdna_end + _FLANK_REF_WINDOW].upper()
        else:
            up = reverse_complement_dna(seq[cdna_end : cdna_end + _FLANK_REF_WINDOW].upper())
            down = reverse_complement_dna(seq[max(0, cdna_start - _FLANK_REF_WINDOW) : cdna_start].upper())
        if up and up not in seen_up:
            seen_up.add(up)
            upstream.append(up)
        if down and down not in seen_down:
            seen_down.add(down)
            downstream.append(down)

    return VariantClipTarget(
        base0_start_inclusive=base0_start,
        base0_end_exclusive=base0_end,
        trimmed_alt=alt_str,
        upstream_refs=tuple(upstream),
        downstream_refs=tuple(downstream),
        trimmed_ref=ref_str,
    )


def _longest_downstream_match(tail: str, downstream_refs: tuple[str, ...]) -> int:
    """Return length of longest exact prefix match against any downstream reference."""
    if not tail or not downstream_refs:
        return 0
    best = 0
    for ref in downstream_refs:
        limit = min(len(tail), len(ref))
        matched = 0
        while matched < limit and tail[matched] == ref[matched]:
            matched += 1
        if matched > best:
            best = matched
    return best


def _longest_upstream_match(head: str, upstream_refs: tuple[str, ...]) -> int:
    """Return length of longest exact suffix match against any upstream reference."""
    if not head or not upstream_refs:
        return 0
    best = 0
    for ref in upstream_refs:
        limit = min(len(head), len(ref))
        matched = 0
        while matched < limit and head[len(head) - 1 - matched] == ref[len(ref) - 1 - matched]:
            matched += 1
        if matched > best:
            best = matched
    return best


def resolve_soft_clipped_variant_interval(
    *,
    sequence: str,
    base_qualities: Sequence[int | None] | None,
    reference_blocks: Sequence[tuple[int, int, int, int]],
    query_alignment_start: int,
    query_alignment_end: int,
    view_start: int,
    view_end: int,
    target: VariantClipTarget,
    extra_adapters: Sequence[str] = (),
    min_base_quality: int | None = None,
    clip_reference=None,
    trim_adapters: bool = True,
    trim_poly_a: bool = True,
    is_reverse: bool | None = None,
    calibration: LibraryCalibration | None = None,
) -> SoftClipVariantRescue | None:
    """Rescue a one-sided soft-clipped read whose screened clip matches ``target.trimmed_alt``.

    Handles reads where an aligner soft-clipped right at a large insertion,
    large deletion, or complex delins/MNV instead of opening a CIGAR ``I``/``D``.
    Requires the verified allele + flanking reference match to extend into the
    actual soft-clipped bases (at least ``MIN_CLIP_RESCUE_BASES`` bp) so
    already-aligned microhomology followed by discordant clip bases is never
    misclassified as variant support.
    """
    alt = target.trimmed_alt
    alt_len = len(alt)
    aligned_bases = sum(q_end - q_start for q_start, q_end, _, _ in reference_blocks)
    if aligned_bases < MIN_CLIP_ANCHOR_BASES:
        return None

    def _query_pos(ref_pos: int) -> int | None:
        for q_s, _q_e, r_s, r_e in reference_blocks:
            if r_s <= ref_pos < r_e:
                return q_s + (ref_pos - r_s)
            if ref_pos < r_s:
                return None
        return None

    # 1. Right soft clip entering the variant from an aligned left anchor.
    right_clip_end = min(view_end, len(sequence))
    if query_alignment_end < right_clip_end:
        q_left = _query_pos(target.base0_start_inclusive - 1)
        if (
            q_left is not None
            and (q_left + 1 - query_alignment_start) >= MIN_CLIP_ANCHOR_BASES
            and query_alignment_end <= q_left + 1 + alt_len + _FLANK_REF_WINDOW
        ):
            s_lo, s_hi = screen_terminal_soft_clip(
                sequence,
                base_qualities,
                query_alignment_end,
                right_clip_end,
                side="right",
                extra_adapters=extra_adapters,
                min_base_quality=min_base_quality,
                clip_reference=clip_reference,
                trim_adapters=trim_adapters,
                trim_poly_a=trim_poly_a,
                is_reverse=is_reverse,
                calibration=calibration,
            )
            if s_hi > s_lo:
                q_var_start = q_left + 1
                q_var_end = q_var_start + alt_len
                if q_var_end <= s_hi and sequence[q_var_start:q_var_end].upper() == alt:
                    tail = sequence[q_var_end:s_hi].upper()
                    wt_refs = (
                        tuple(target.trimmed_ref + d for d in target.downstream_refs)
                        if target.downstream_refs
                        else ((target.trimmed_ref,) if target.trimmed_ref else ())
                    )
                    wt_match = _longest_downstream_match(sequence[q_var_start:s_hi].upper(), wt_refs)
                    if alt_len < MIN_CLIP_ANCHOR_BASES:
                        needed = max(MIN_CLIP_ANCHOR_BASES - alt_len, MIN_CLIP_RESCUE_BASES)
                        tail_match = _longest_downstream_match(tail, target.downstream_refs)
                        verified_end = q_var_end + tail_match
                        if (
                            tail_match >= needed
                            and (verified_end - query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                            and (verified_end - q_var_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                            and (verified_end == s_hi or tail_match >= max(12, needed))
                        ):
                            return SoftClipVariantRescue(
                                read_start=q_var_start,
                                read_end=q_var_end,
                                retained_start=max(view_start, query_alignment_start),
                                retained_end=verified_end,
                                side="right",
                            )
                    else:
                        if not tail or not target.downstream_refs:
                            verified_end = q_var_end
                            if (
                                (verified_end - query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                                and (verified_end - q_var_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                            ):
                                return SoftClipVariantRescue(
                                    read_start=q_var_start,
                                    read_end=q_var_end,
                                    retained_start=max(view_start, query_alignment_start),
                                    retained_end=verified_end,
                                    side="right",
                                )
                        else:
                            check_len = min(len(tail), MIN_CLIP_ANCHOR_BASES)
                            tail_match = _longest_downstream_match(tail, target.downstream_refs)
                            verified_end = q_var_end + tail_match
                            if (
                                tail_match >= check_len
                                and (verified_end - query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                                and (verified_end - q_var_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                                and (verified_end == s_hi or tail_match >= MIN_CLIP_ANCHOR_BASES)
                            ):
                                return SoftClipVariantRescue(
                                    read_start=q_var_start,
                                    read_end=q_var_end,
                                    retained_start=max(view_start, query_alignment_start),
                                    retained_end=verified_end,
                                    side="right",
                                )

    # 2. Left soft clip entering the variant from an aligned right anchor.
    left_clip_start = max(view_start, 0)
    if query_alignment_start > left_clip_start:
        q_right = _query_pos(target.base0_end_exclusive)
        if (
            q_right is not None
            and (query_alignment_end - q_right) >= MIN_CLIP_ANCHOR_BASES
            and query_alignment_start >= q_right - alt_len - _FLANK_REF_WINDOW
        ):
            s_lo, s_hi = screen_terminal_soft_clip(
                sequence,
                base_qualities,
                left_clip_start,
                query_alignment_start,
                side="left",
                extra_adapters=extra_adapters,
                min_base_quality=min_base_quality,
                clip_reference=clip_reference,
                trim_adapters=trim_adapters,
                trim_poly_a=trim_poly_a,
                is_reverse=is_reverse,
                calibration=calibration,
            )
            if s_hi > s_lo:
                q_var_end = q_right
                q_var_start = q_var_end - alt_len
                if q_var_start >= s_lo and sequence[q_var_start:q_var_end].upper() == alt:
                    head = sequence[s_lo:q_var_start].upper()
                    wt_refs = (
                        tuple(u + target.trimmed_ref for u in target.upstream_refs)
                        if target.upstream_refs
                        else ((target.trimmed_ref,) if target.trimmed_ref else ())
                    )
                    wt_match = _longest_upstream_match(sequence[s_lo:q_var_end].upper(), wt_refs)
                    if alt_len < MIN_CLIP_ANCHOR_BASES:
                        needed = max(MIN_CLIP_ANCHOR_BASES - alt_len, MIN_CLIP_RESCUE_BASES)
                        head_match = _longest_upstream_match(head, target.upstream_refs)
                        verified_start = q_var_start - head_match
                        if (
                            head_match >= needed
                            and (query_alignment_start - verified_start) >= MIN_CLIP_RESCUE_BASES
                            and (q_var_end - verified_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                            and (verified_start == s_lo or head_match >= max(12, needed))
                        ):
                            return SoftClipVariantRescue(
                                read_start=q_var_start,
                                read_end=q_var_end,
                                retained_start=verified_start,
                                retained_end=min(view_end, query_alignment_end),
                                side="left",
                            )
                    else:
                        if not head or not target.upstream_refs:
                            verified_start = q_var_start
                            if (
                                (query_alignment_start - verified_start) >= MIN_CLIP_RESCUE_BASES
                                and (q_var_end - verified_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                            ):
                                return SoftClipVariantRescue(
                                    read_start=q_var_start,
                                    read_end=q_var_end,
                                    retained_start=verified_start,
                                    retained_end=min(view_end, query_alignment_end),
                                    side="left",
                                )
                        else:
                            check_len = min(len(head), MIN_CLIP_ANCHOR_BASES)
                            head_match = _longest_upstream_match(head, target.upstream_refs)
                            verified_start = q_var_start - head_match
                            if (
                                head_match >= check_len
                                and (query_alignment_start - verified_start) >= MIN_CLIP_RESCUE_BASES
                                and (q_var_end - verified_start - wt_match) >= MIN_CLIP_RESCUE_BASES
                                and (verified_start == s_lo or head_match >= MIN_CLIP_ANCHOR_BASES)
                            ):
                                return SoftClipVariantRescue(
                                    read_start=q_var_start,
                                    read_end=q_var_end,
                                    retained_start=verified_start,
                                    retained_end=min(view_end, query_alignment_end),
                                    side="left",
                                )

    return None


@dataclass(frozen=True)
class PendingSoftClip:
    """Candidate screened terminal soft clip awaiting locus-level consensus check."""

    source_alignment: Any
    side: str
    anchor_ref_pos: int
    fragment_key: Any
    clip_sequence: str
    clip_qualities: tuple[int | None, ...]
    has_sa_tag: bool = False


def select_consensus_soft_clips(
    pending_clips: Sequence[PendingSoftClip],
    *,
    min_fragments: int = MIN_CLIP_CONSENSUS_FRAGMENTS,
    min_bases: int = MIN_CLIP_CONSENSUS_BASES,
) -> dict[tuple[Any, str], tuple[int, str, tuple[int | None, ...]]]:
    """Select biologically supported terminal soft clips across a locus.

    Retains a pending screened clip when at least ``min_fragments`` distinct
    fragments clip at the exact same ``(side, anchor_ref_pos)`` and share an
    exact ``min_bases`` seed immediately adjacent to the anchor (extending up
    to the longest common prefix/suffix supported by ``>= min_fragments``
    distinct fragments). Singleton clips — including singleton ``SA:`` chimeric
    template-switching artifacts — are rejected.

    Returns a mapping ``(source_alignment, side) -> (anchor_ref_pos, retained_seq, retained_quals)``.
    """
    if not pending_clips:
        return {}

    selected: dict[tuple[Any, str], tuple[int, str, tuple[int | None, ...]]] = {}
    by_anchor_seed: dict[tuple[str, int, str], list[PendingSoftClip]] = defaultdict(list)

    for item in pending_clips:
        seq = item.clip_sequence
        if len(seq) < min_bases:
            continue
        seed = seq[:min_bases].upper() if item.side == "right" else seq[-min_bases:].upper()
        by_anchor_seed[(item.side, item.anchor_ref_pos, seed)].append(item)

    for (side, anchor_ref_pos, _seed), group in by_anchor_seed.items():
        distinct_frags = {item.fragment_key for item in group}
        if len(distinct_frags) < min_fragments:
            continue
        # Extend position by position away from the anchor while >= min_fragments
        # distinct fragments agree on the exact base.
        max_len = max(len(item.clip_sequence) for item in group)
        consensus_chars: list[str] = []
        if side == "right":
            for offset in range(max_len):
                base_frags: dict[str, set[Any]] = defaultdict(set)
                for item in group:
                    if offset < len(item.clip_sequence):
                        base_frags[item.clip_sequence[offset].upper()].add(item.fragment_key)
                best_base, best_set = max(
                    base_frags.items(), key=lambda kv: (len(kv[1]), kv[0]), default=("", set())
                )
                if len(best_set) < min_fragments:
                    break
                consensus_chars.append(best_base)
            consensus_seq = "".join(consensus_chars)
            if len(consensus_seq) < min_bases:
                continue
            for item in group:
                # Retain the maximal prefix of this read's clip that agrees with consensus_seq
                match_len = 0
                limit = min(len(item.clip_sequence), len(consensus_seq))
                while match_len < limit and item.clip_sequence[match_len].upper() == consensus_seq[match_len]:
                    match_len += 1
                if match_len >= min_bases:
                    selected[(item.source_alignment, side)] = (
                        anchor_ref_pos,
                        item.clip_sequence[:match_len],
                        item.clip_qualities[:match_len],
                    )
        else:
            for offset in range(1, max_len + 1):
                base_frags = defaultdict(set)
                for item in group:
                    if offset <= len(item.clip_sequence):
                        base_frags[item.clip_sequence[-offset].upper()].add(item.fragment_key)
                best_base, best_set = max(
                    base_frags.items(), key=lambda kv: (len(kv[1]), kv[0]), default=("", set())
                )
                if len(best_set) < min_fragments:
                    break
                consensus_chars.append(best_base)
            consensus_seq = "".join(reversed(consensus_chars))
            if len(consensus_seq) < min_bases:
                continue
            for item in group:
                match_len = 0
                limit = min(len(item.clip_sequence), len(consensus_seq))
                while (
                    match_len < limit
                    and item.clip_sequence[len(item.clip_sequence) - 1 - match_len].upper()
                    == consensus_seq[len(consensus_seq) - 1 - match_len]
                ):
                    match_len += 1
                if match_len >= min_bases:
                    start_i = len(item.clip_sequence) - match_len
                    selected[(item.source_alignment, side)] = (
                        anchor_ref_pos,
                        item.clip_sequence[start_i:],
                        item.clip_qualities[start_i:],
                    )

    return selected
