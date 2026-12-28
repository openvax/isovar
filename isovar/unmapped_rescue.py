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

"""Fast, target-agnostic two-tier unmapped-read rescue (#839).

Standard RNA-seq aligners (STAR, HISAT2, minimap2) frequently leave genuine
variant-supporting or viral reads unmapped (``flag & 0x4``) or one-end-anchored
(OEA) across large insertions (``<INS>`` / long indels), complex SVs /
short-read fusions, densely mutated windows, and viral RNAs in human-only BAMs.

This module provides one lightweight sequence-finding kernel across all target
classes without rescanning the ~95% mapped human alignments:

- **Tier 1 (OEA rescue)**: inspects unmapped mates already stored at their
  mapped partner's genomic coordinate in a coordinate-sorted BAM/CRAM (zero
  extra BAM I/O when piggybacked on existing locus fetches).
- **Tier 2 (unmapped-tail rescue)**: seeks in O(1) directly to ``bam.fetch('*')``
  and streams unplaced/both-unmapped records in one pass through a
  Chinese-Remainder-Theorem strided k-mer bait index covering all nominated
  targets simultaneously (viral contigs + SV junctions + ``<INS>`` alleles +
  mutant windows).

Every candidate hit undergoes `#827` terminal adapter/poly-A/low-Q screening
and competitive target-vs-reference verification (via ``edlib``), retains
original ``(RG, QNAME, mate_bits)`` segment/fragment identities to prevent
double-counting, and explicitly reports ``unmapped_records_unavailable`` when
an aligner stripped unmapped records from the BAM/CRAM.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from math import gcd
import os
from pathlib import Path
from typing import Any

import edlib  # ty: ignore[import-not-found]
import pysam

from .alignment_open import open_alignment_file
from .dna import reverse_complement_dna
from .read_identity import segment_identity
from .soft_clip_screening import (
    is_low_complexity_homopolymer,
    normalize_adapter_sequences,
    trim_adapter_from_clip,
    trim_poly_at_tail,
)
from .variant_library_counts import VariantLibraryCounts

RESCUE_TARGET_KINDS = frozenset(
    ("viral", "sv_junction", "insertion", "variant", "fusion", "custom")
)
DEFAULT_BAIT_K = 19
DEFAULT_MAX_ERROR_RATE = 0.08
DEFAULT_MIN_ALIGNED_BASES = 25
DEFAULT_MIN_BASE_QUALITY = 10
DEFAULT_MIN_ANCHOR_BASES = 8
DEFAULT_MIN_COMPETITIVE_MARGIN = 1
_DENSE_INDEX_BP_LIMIT = 300_000
_SHORT_TARGET_BP_LIMIT = 2_000
_HOMOPOLYMER_KMERS_CACHE: dict[int, frozenset[str]] = {}


def _homopolymer_kmers(k: int) -> frozenset[str]:
    cached = _HOMOPOLYMER_KMERS_CACHE.get(k)
    if cached is None:
        cached = frozenset(base * k for base in "ACGT")
        _HOMOPOLYMER_KMERS_CACHE[k] = cached
    return cached


@dataclass(frozen=True)
class RescueTarget:
    """Unified nominated sequence target for Tier 1 (OEA) and Tier 2 (``*``) rescue."""

    target_id: str
    kind: str
    sequence: str
    required_interval: tuple[int, int] | None = None
    min_anchor_bases: int = DEFAULT_MIN_ANCHOR_BASES
    allow_junction_boundary_span: bool = False
    competitor_sequences: tuple[str, ...] = ()
    contig: str | None = None
    breakpoint: int | None = None
    strand: str | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not isinstance(self.target_id, str) or not self.target_id.strip():
            raise ValueError("RescueTarget.target_id must be a nonempty string")
        if self.kind not in RESCUE_TARGET_KINDS:
            raise ValueError(
                f"Unknown RescueTarget.kind {self.kind!r}; expected one of "
                f"{sorted(RESCUE_TARGET_KINDS)}"
            )
        seq = self.sequence.upper()
        if not seq:
            raise ValueError("RescueTarget.sequence must be nonempty")
        object.__setattr__(self, "sequence", seq)
        if self.required_interval is not None:
            lo, hi = self.required_interval
            if not (0 <= lo <= hi <= len(seq)):
                raise ValueError(
                    f"RescueTarget.required_interval {(lo, hi)!r} out of bounds for "
                    f"sequence length {len(seq)}"
                )
            object.__setattr__(self, "required_interval", (int(lo), int(hi)))
        if self.min_anchor_bases < 0:
            raise ValueError("RescueTarget.min_anchor_bases must be nonnegative")
        object.__setattr__(
            self,
            "competitor_sequences",
            tuple(s.upper() for s in self.competitor_sequences if s),
        )
        object.__setattr__(self, "metadata", dict(self.metadata))


@dataclass(frozen=True)
class RescuedRead:
    """One verified unmapped read rescued onto a :class:`RescueTarget`."""

    segment_identity: tuple[str, str, int]
    fragment_id: tuple[str, str]
    origin: str
    target_id: str
    target_kind: str
    target_start: int
    target_end: int
    strand: str
    edit_distance: int
    aligned_bases: int
    competitor_best_distance: int | None
    span_mode: str
    screened_sequence: str
    original_length: int
    trimmed_left: int
    trimmed_right: int
    sam_flag: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "segment_identity": list(self.segment_identity),
            "fragment_id": list(self.fragment_id),
            "origin": self.origin,
            "target_id": self.target_id,
            "target_kind": self.target_kind,
            "target_start": self.target_start,
            "target_end": self.target_end,
            "strand": self.strand,
            "edit_distance": self.edit_distance,
            "aligned_bases": self.aligned_bases,
            "competitor_best_distance": self.competitor_best_distance,
            "span_mode": self.span_mode,
            "screened_sequence": self.screened_sequence,
            "original_length": self.original_length,
            "trimmed_left": self.trimmed_left,
            "trimmed_right": self.trimmed_right,
            "sam_flag": self.sam_flag,
        }


@dataclass(frozen=True)
class UnmappedRescueReport:
    """Structured provenance and rescued-read summary for a Tier 1 or Tier 2 rescue pass."""

    status: str
    reason: str | None
    unmapped_records_unavailable: bool
    tier: str
    targets_indexed: int
    unmapped_records_scanned: int
    prefilter_hits: int
    rescued_reads: tuple[RescuedRead, ...]
    rejected_counts: dict[str, int]
    competitive_host_verification_performed: bool
    library_counts: VariantLibraryCounts | None = None

    @property
    def rescued_fragments(self) -> frozenset[tuple[str, str]]:
        return frozenset(r.fragment_id for r in self.rescued_reads)

    @property
    def by_target(self) -> dict[str, tuple[RescuedRead, ...]]:
        grouped: dict[str, list[RescuedRead]] = defaultdict(list)
        for item in self.rescued_reads:
            grouped[item.target_id].append(item)
        return {tid: tuple(rows) for tid, rows in sorted(grouped.items())}

    def target_summary(self) -> dict[str, dict[str, Any]]:
        """Per-target deduplicated read/fragment counts plus optional N_total/N_aligned RPM/FPM."""
        summary: dict[str, dict[str, Any]] = {}
        for tid, rows in self.by_target.items():
            seg_ids = {r.segment_identity for r in rows}
            frag_ids = {r.fragment_id for r in rows}
            entry: dict[str, Any] = {
                "target_id": tid,
                "target_kind": rows[0].target_kind,
                "rescued_reads": len(seg_ids),
                "rescued_fragments": len(frag_ids),
                "origins": sorted({r.origin for r in rows}),
            }
            if self.library_counts is not None:
                entry.update(
                    self.library_counts.normalize_counts(
                        reads=len(seg_ids), fragments=len(frag_ids)
                    )
                )
            summary[tid] = entry
        return summary

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "status": self.status,
            "reason": self.reason,
            "unmapped_records_unavailable": self.unmapped_records_unavailable,
            "tier": self.tier,
            "targets_indexed": self.targets_indexed,
            "unmapped_records_scanned": self.unmapped_records_scanned,
            "prefilter_hits": self.prefilter_hits,
            "rescued_read_count": len({r.segment_identity for r in self.rescued_reads}),
            "rescued_fragment_count": len(self.rescued_fragments),
            "rejected_counts": dict(self.rejected_counts),
            "competitive_host_verification_performed": self.competitive_host_verification_performed,
            "targets": self.target_summary(),
            "rescued_reads": [r.to_dict() for r in self.rescued_reads],
        }
        if self.library_counts is not None:
            payload["library_counts"] = self.library_counts.to_dict()
        return payload


class RescueBaitIndex:
    """Single-pass Chinese-Remainder-Theorem strided k-mer bait index across all targets.

    Short targets (SV junctions, ``<INS>`` alleles, mutant windows, or small
    viral sets) are indexed at stride 1; large multi-megabase viral panels
    automatically use a coprime target/query stride pair ``(s_t, s_q)`` with
    ``gcd(s_t, s_q) == 1`` so:

    - Memory stays compact (<50 MB even for the 200-contig GDC viral panel).
    - Every exact match of length ``>= k + s_t * s_q - 1`` is mathematically
      guaranteed to collide with at least one query probe on either strand.
    - Non-matching unmapped reads short-circuit in microseconds without any
      reverse-complement or alignment work.
    """

    def __init__(
        self,
        targets: Sequence[RescueTarget],
        *,
        k: int = DEFAULT_BAIT_K,
        long_target_stride: int | None = None,
        query_stride: int | None = None,
    ) -> None:
        if isinstance(k, bool) or not isinstance(k, int) or k < 11 or k > 31:
            raise ValueError(f"k must be an integer in [11, 31], got {k!r}")
        self.targets: tuple[RescueTarget, ...] = tuple(targets)
        self.k = k
        total_bp = sum(len(t.sequence) for t in self.targets)
        if long_target_stride is None and query_stride is None:
            if total_bp <= _DENSE_INDEX_BP_LIMIT:
                self.long_target_stride = 1
                self.query_stride = 10
            else:
                self.long_target_stride = 5
                self.query_stride = 4
        else:
            self.long_target_stride = 1 if long_target_stride is None else int(long_target_stride)
            self.query_stride = 1 if query_stride is None else int(query_stride)
            if self.long_target_stride < 1 or self.query_stride < 1:
                raise ValueError("long_target_stride and query_stride must be positive integers")
            if gcd(self.long_target_stride, self.query_stride) != 1:
                raise ValueError(
                    f"long_target_stride ({self.long_target_stride}) and query_stride "
                    f"({self.query_stride}) must be coprime for guaranteed CRT hit coverage"
                )
        self.guaranteed_exact_hit_length = self.k + (self.long_target_stride * self.query_stride) - 1
        self._kmer_to_targets: dict[str, tuple[int, ...]] = {}
        self._build()

    def _build(self) -> None:
        k = self.k
        homopolymers = _homopolymer_kmers(k)
        buckets: dict[str, list[int]] = defaultdict(list)
        for idx, target in enumerate(self.targets):
            seq = target.sequence
            if len(seq) < k:
                continue
            stride = (
                1
                if len(seq) <= _SHORT_TARGET_BP_LIMIT or self.long_target_stride == 1
                else self.long_target_stride
            )
            rc = reverse_complement_dna(seq)
            seen_for_target: set[str] = set()
            for strand_seq in (seq, rc):
                limit = len(strand_seq) - k + 1
                for pos in range(0, limit, stride):
                    kmer = strand_seq[pos : pos + k]
                    if "N" in kmer or kmer in homopolymers or kmer in seen_for_target:
                        continue
                    seen_for_target.add(kmer)
                    buckets[kmer].append(idx)
        self._kmer_to_targets = {kmer: tuple(idxs) for kmer, idxs in buckets.items()}

    @property
    def num_kmers(self) -> int:
        return len(self._kmer_to_targets)

    def candidate_target_indices(self, sequence: str) -> tuple[int, ...]:
        """Return deduplicated target indices hitting at least one bait k-mer in ``sequence``."""
        n = len(sequence)
        k = self.k
        if n < k or not self._kmer_to_targets:
            return ()
        step = 1 if n < self.guaranteed_exact_hit_length else self.query_stride
        lookup = self._kmer_to_targets.get
        hits: set[int] | None = None
        for pos in range(0, n - k + 1, step):
            matched = lookup(sequence[pos : pos + k])
            if matched is not None:
                if hits is None:
                    hits = set(matched)
                else:
                    hits.update(matched)
        if not hits:
            return ()
        return tuple(sorted(hits))


def screen_unmapped_read(
    sequence: str,
    qualities: Sequence[int] | None = None,
    *,
    min_base_quality: int = DEFAULT_MIN_BASE_QUALITY,
    min_length: int = DEFAULT_MIN_ALIGNED_BASES,
    extra_adapters: Sequence[str] = (),
) -> tuple[str | None, int, int, str | None]:
    """Apply `#827` terminal low-Q, adapter, and poly-A/T screening to an unmapped read.

    Returns ``(screened_sequence, trimmed_left, trimmed_right, rejection_reason)``.
    """
    seq = sequence.upper()
    n = len(seq)
    if n < min_length:
        return None, 0, 0, "too_short"

    lo = 0
    hi = n
    # 1. Trim leading/trailing N bases and terminal low-Q decay.
    if qualities is not None and len(qualities) == n and min_base_quality > 0:
        while lo < hi and (seq[lo] == "N" or qualities[lo] < min_base_quality):
            lo += 1
        while hi > lo and (seq[hi - 1] == "N" or qualities[hi - 1] < min_base_quality):
            hi -= 1
    else:
        while lo < hi and seq[lo] == "N":
            lo += 1
        while hi > lo and seq[hi - 1] == "N":
            hi -= 1

    if hi - lo < min_length:
        return None, lo, n - hi, "low_quality"

    # 2. Strip terminal poly-A/T tails and 5'/3' adapters (reusing #827 helpers).
    #    For the 5' (left) end of a full unmapped read, only strip adapters
    #    anchored near the 5' edge so a 3' adapter downstream of biological
    #    sequence is never mistaken for a 5' adapter.
    adapters = normalize_adapter_sequences(extra_adapters)

    def _strip_polya_both(s_lo: int, s_hi: int) -> tuple[int, int]:
        sub_s = seq[s_lo:s_hi]
        if sub_s:
            p_lo, p_hi = trim_poly_at_tail(sub_s, side="left")
            s_lo += p_lo
            s_hi = s_lo + (p_hi - p_lo)
        sub_s = seq[s_lo:s_hi]
        if sub_s:
            p_lo, p_hi = trim_poly_at_tail(sub_s, side="right")
            s_lo += p_lo
            s_hi = s_lo + (p_hi - p_lo)
        return s_lo, s_hi

    def _strip_left_edge_adapter(s_lo: int, s_hi: int) -> tuple[int, int]:
        sub_s = seq[s_lo:s_hi]
        if len(sub_s) < 8:
            return s_lo, s_hi
        # Check whether any known adapter starts within the first 4 bases of sub_s.
        best_cut = 0
        for adapter in adapters:
            alen = len(adapter)
            for offset in range(min(5, len(sub_s) - 7)):
                cmp_len = min(alen, len(sub_s) - offset)
                if cmp_len < 8:
                    continue
                mismatches = sum(
                    1
                    for a, b in zip(sub_s[offset : offset + cmp_len], adapter[:cmp_len])
                    if a != b
                )
                max_err = 0 if cmp_len < 10 else int(cmp_len * 0.15)
                if mismatches <= max_err:
                    best_cut = max(best_cut, offset + cmp_len)
        return s_lo + best_cut, s_hi

    lo, hi = _strip_polya_both(lo, hi)
    sub = seq[lo:hi]
    if sub:
        a_lo, a_hi = trim_adapter_from_clip(sub, side="right", adapters=adapters)
        lo += a_lo
        hi = lo + (a_hi - a_lo)
    lo, hi = _strip_left_edge_adapter(lo, hi)
    lo, hi = _strip_polya_both(lo, hi)

    screened = seq[lo:hi]
    if len(screened) < min_length:
        return None, lo, n - hi, "adapter_or_polya_only"
    if is_low_complexity_homopolymer(screened):
        return None, lo, n - hi, "low_complexity"
    return screened, lo, n - hi, None


def _best_infix_alignment(
    query: str,
    target_seq: str,
    *,
    max_edit_distance: int,
) -> tuple[int, str, int, int] | None:
    """Return ``(edit_distance, strand, start_0, end_0_excl)`` or None if > ``max_edit_distance``."""
    best: tuple[int, str, int, int] | None = None
    rc_query = reverse_complement_dna(query)
    for strand, q in (("+", query), ("-", rc_query)):
        limit = best[0] - 1 if best is not None else max_edit_distance
        if limit < 0:
            break
        aln = edlib.align(q, target_seq, mode="HW", task="locations", k=limit)
        dist = aln["editDistance"]
        if dist == -1 or dist > limit:
            continue
        locations = aln.get("locations") or ()
        if not locations:
            continue
        start_0, end_inclusive = locations[0]
        best = (int(dist), strand, int(start_0), int(end_inclusive) + 1)
    return best


def _best_competitor_distance(
    query: str,
    competitors: Sequence[str],
    *,
    max_edit_distance: int,
) -> int | None:
    """Return lowest infix edit distance across all competitor sequences on both strands."""
    if not competitors:
        return None
    best: int | None = None
    rc_query = reverse_complement_dna(query)
    for comp in competitors:
        if not comp:
            continue
        for q in (query, rc_query):
            limit = best - 1 if best is not None else max_edit_distance
            if limit < 0:
                return 0
            aln = edlib.align(q, comp, mode="HW", task="distance", k=limit)
            dist = aln["editDistance"]
            if dist != -1 and (best is None or dist < best):
                best = int(dist)
    return best


def _check_required_span(
    target: RescueTarget,
    t_start: int,
    t_end: int,
) -> str | None:
    """Verify anchor coverage of ``target.required_interval``; return span_mode or None."""
    if target.required_interval is None:
        return "contig_match"
    req_lo, req_hi = target.required_interval
    anchor = target.min_anchor_bases
    if t_start <= req_lo - anchor and t_end >= req_hi + anchor:
        return "full_interval"
    if target.allow_junction_boundary_span and req_hi > req_lo:
        if t_start <= req_lo - anchor and t_end >= req_lo + anchor:
            return "left_junction"
        if t_start <= req_hi - anchor and t_end >= req_hi + anchor:
            return "right_junction"
    return None


def _verify_and_pick_target(
    screened_seq: str,
    candidate_targets: Sequence[RescueTarget],
    *,
    max_error_rate: float,
    min_aligned_bases: int,
    global_competitors: Sequence[str],
    min_competitive_margin: int,
) -> tuple[tuple[RescueTarget, str, int, int, int, int | None, str] | None, str | None]:
    """Align ``screened_seq`` to candidate targets and run competitive verification."""
    qlen = len(screened_seq)
    if qlen < min_aligned_bases:
        return None, "too_short"
    max_dist = int(qlen * max_error_rate)
    best_match: tuple[int, RescueTarget, str, int, int, str] | None = None
    saw_alignment_without_anchor = False

    for target in candidate_targets:
        hit = _best_infix_alignment(screened_seq, target.sequence, max_edit_distance=max_dist)
        if hit is None:
            continue
        dist, strand, t_start, t_end = hit
        if t_end - t_start < min_aligned_bases:
            continue
        span_mode = _check_required_span(target, t_start, t_end)
        if span_mode is None:
            saw_alignment_without_anchor = True
            continue
        if best_match is None or dist < best_match[0]:
            best_match = (dist, target, strand, t_start, t_end, span_mode)

    if best_match is None:
        return None, ("missing_required_anchor" if saw_alignment_without_anchor else "alignment_mismatch")

    dist, target, strand, t_start, t_end, span_mode = best_match
    competitors = tuple(target.competitor_sequences) + tuple(global_competitors)
    comp_dist: int | None = None
    if competitors:
        comp_limit = dist + max(0, min_competitive_margin)
        comp_dist = _best_competitor_distance(
            screened_seq, competitors, max_edit_distance=comp_limit
        )
        if comp_dist is not None and comp_dist < dist + min_competitive_margin:
            return None, "competing_placement_outside_targets"
    return (target, strand, t_start, t_end, dist, comp_dist, span_mode), None


def _read_sequence_and_qualities(read: pysam.AlignedSegment) -> tuple[str | None, Sequence[int] | None]:
    seq = read.query_sequence
    if not seq:
        return None, None
    return seq.upper(), read.query_qualities


def rescue_oea_unmapped_mates(
    reads: Iterable[pysam.AlignedSegment],
    targets: Sequence[RescueTarget],
    *,
    max_error_rate: float = DEFAULT_MAX_ERROR_RATE,
    min_aligned_bases: int = DEFAULT_MIN_ALIGNED_BASES,
    min_base_quality: int = DEFAULT_MIN_BASE_QUALITY,
    min_competitive_margin: int = DEFAULT_MIN_COMPETITIVE_MARGIN,
    competitor_sequences: Sequence[str] = (),
    extra_adapters: Sequence[str] = (),
    library_counts: VariantLibraryCounts | None = None,
    use_bait_prefilter: bool = True,
    k: int = DEFAULT_BAIT_K,
) -> UnmappedRescueReport:
    """Tier 1: rescue one-end-anchored (OEA) unmapped mates already yielded by a local fetch.

    Only inspects unmapped QC-pass mates whose partner is mapped
    (``read.is_unmapped and not read.mate_is_unmapped and not read.is_qcfail``),
    requiring zero additional BAM I/O when called on reads already retrieved by
    ``bam.fetch(contig, bp - flank, bp + flank)``.
    """
    target_tuple = tuple(targets)
    rejected: Counter[str] = Counter()
    rescued: list[RescuedRead] = []
    seen_segments: set[tuple[str, str, int]] = set()
    bait_index = RescueBaitIndex(target_tuple, k=k) if (use_bait_prefilter and target_tuple) else None
    has_competitors = bool(competitor_sequences) or any(t.competitor_sequences for t in target_tuple)

    scanned = 0
    prefilter_hits = 0
    for read in reads:
        if not read.is_unmapped or read.is_qcfail:
            continue
        if read.is_paired and read.mate_is_unmapped:
            continue
        scanned += 1
        seg_id = segment_identity(read)
        if seg_id in seen_segments:
            continue
        seq, quals = _read_sequence_and_qualities(read)
        if seq is None:
            rejected["missing_sequence"] += 1
            continue
        if bait_index is not None:
            cand_idxs = bait_index.candidate_target_indices(seq)
            if not cand_idxs:
                rejected["no_bait_hit"] += 1
                continue
            cand_targets = [target_tuple[i] for i in cand_idxs]
        else:
            cand_targets = list(target_tuple)
        prefilter_hits += 1
        screened, trim_l, trim_r, screen_reason = screen_unmapped_read(
            seq,
            quals,
            min_base_quality=min_base_quality,
            min_length=min_aligned_bases,
            extra_adapters=extra_adapters,
        )
        if screened is None:
            rejected[screen_reason or "screened_out"] += 1
            continue
        verified, reject_reason = _verify_and_pick_target(
            screened,
            cand_targets,
            max_error_rate=max_error_rate,
            min_aligned_bases=min_aligned_bases,
            global_competitors=competitor_sequences,
            min_competitive_margin=min_competitive_margin,
        )
        if verified is None:
            rejected[reject_reason or "rejected"] += 1
            continue
        target, strand, t_start, t_end, dist, comp_dist, span_mode = verified
        seen_segments.add(seg_id)
        rescued.append(
            RescuedRead(
                segment_identity=seg_id,
                fragment_id=seg_id[:2],
                origin="unmapped_oea_rescue",
                target_id=target.target_id,
                target_kind=target.kind,
                target_start=t_start,
                target_end=t_end,
                strand=strand,
                edit_distance=dist,
                aligned_bases=t_end - t_start,
                competitor_best_distance=comp_dist,
                span_mode=span_mode,
                screened_sequence=screened,
                original_length=len(seq),
                trimmed_left=trim_l,
                trimmed_right=trim_r,
                sam_flag=int(read.flag),
            )
        )

    return UnmappedRescueReport(
        status="assessed",
        reason=None,
        unmapped_records_unavailable=False,
        tier="oea",
        targets_indexed=len(target_tuple),
        unmapped_records_scanned=scanned,
        prefilter_hits=prefilter_hits,
        rescued_reads=tuple(rescued),
        rejected_counts=dict(rejected),
        competitive_host_verification_performed=has_competitors,
        library_counts=library_counts,
    )


def rescue_oea_at_loci(
    alignment_file,
    targets: Sequence[RescueTarget],
    *,
    flank: int = 500,
    on_scan=None,
    reference_filename: str | os.PathLike | None = None,
    preloaded_reads: Sequence[pysam.AlignedSegment] | None = None,
    covered_windows: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    **kwargs: Any,
) -> UnmappedRescueReport:
    """Tier 1 convenience helper: fetch local windows around anchored ``targets`` and rescue OEA mates.

    When ``preloaded_reads`` and ``covered_windows`` are supplied from an
    already-completed unfiltered breakpoint search, windows completely covered
    by ``covered_windows`` reuse ``preloaded_reads`` directly without duplicate
    BAM fetches or double scan accounting (#1027).
    """
    target_tuple = tuple(targets)
    anchored = [t for t in target_tuple if t.contig is not None and t.breakpoint is not None]
    if not anchored:
        return UnmappedRescueReport(
            status="assessed",
            reason="no_genomic_anchors",
            unmapped_records_unavailable=False,
            tier="oea",
            targets_indexed=len(target_tuple),
            unmapped_records_scanned=0,
            prefilter_hits=0,
            rescued_reads=(),
            rejected_counts={},
            competitive_host_verification_performed=bool(kwargs.get("competitor_sequences"))
            or any(t.competitor_sequences for t in target_tuple),
            library_counts=kwargs.get("library_counts"),
        )

    opened_locally = isinstance(alignment_file, (str, os.PathLike))
    bam = (
        open_alignment_file(os.fspath(alignment_file), reference_filename=reference_filename)
        if opened_locally
        else alignment_file
    )
    try:
        lengths = dict(zip(bam.references, bam.lengths))
        local_reads: list[pysam.AlignedSegment] = []
        seen_windows: set[tuple[str, int, int]] = set()
        for t in anchored:
            assert t.contig is not None and t.breakpoint is not None
            contig = t.contig
            if contig not in lengths:
                continue
            lo = max(0, int(t.breakpoint) - flank)
            hi = min(lengths[contig], int(t.breakpoint) + flank)
            win = (contig, lo, hi)
            if win in seen_windows or lo >= hi:
                continue
            seen_windows.add(win)
            contig_covered = covered_windows.get(contig, ()) if covered_windows else ()
            if preloaded_reads is not None and any(
                c_start <= lo and hi <= c_end for c_start, c_end in contig_covered
            ):
                for read in preloaded_reads:
                    if (
                        read.reference_name == contig
                        and lo <= read.reference_start < hi
                        and read.is_unmapped
                        and not read.is_qcfail
                    ):
                        local_reads.append(read)
                continue
            for read in bam.fetch(contig, lo, hi):
                if on_scan is not None:
                    on_scan()
                if read.is_unmapped and not read.is_qcfail:
                    local_reads.append(read)
        return rescue_oea_unmapped_mates(local_reads, target_tuple, **kwargs)
    finally:
        if opened_locally:
            bam.close()


def _check_unmapped_tail_availability(
    bam: pysam.AlignmentFile,
    library_counts: VariantLibraryCounts | None,
) -> tuple[bool, str | None]:
    """Return ``(available, unavailable_reason)`` for ``bam.fetch('*')``."""
    if library_counts is not None and library_counts.unmapped_records_unavailable is True:
        return False, "unmapped_records_unavailable"
    if bam.has_index():
        nocoord = getattr(bam, "nocoordinate", None)
        unmapped = getattr(bam, "unmapped", None)
        if nocoord == 0 and (unmapped == 0 or unmapped is None):
            return False, "unmapped_records_unavailable"
        if nocoord == 0:
            return False, "unmapped_tail_empty"
    return True, None


def rescue_unmapped_tail(
    alignment_file,
    targets: Sequence[RescueTarget],
    *,
    bait_index: RescueBaitIndex | None = None,
    k: int = DEFAULT_BAIT_K,
    max_error_rate: float = DEFAULT_MAX_ERROR_RATE,
    min_aligned_bases: int = DEFAULT_MIN_ALIGNED_BASES,
    min_base_quality: int = DEFAULT_MIN_BASE_QUALITY,
    min_competitive_margin: int = DEFAULT_MIN_COMPETITIVE_MARGIN,
    competitor_sequences: Sequence[str] = (),
    extra_adapters: Sequence[str] = (),
    library_counts: VariantLibraryCounts | None = None,
    reference_filename: str | os.PathLike | None = None,
    max_unmapped_records: int | None = None,
    on_scan=None,
) -> UnmappedRescueReport:
    """Tier 2: O(1)-seek ``bam.fetch('*')`` single-pass k-mer rescue across all ``targets``.

    Streams unplaced / both-unmapped records once through a unified
    :class:`RescueBaitIndex` without touching the mapped human alignments.
    Explicitly returns ``status="unassessed"`` with
    ``unmapped_records_unavailable=True`` whenever the BAM/CRAM lacks unmapped
    records rather than reporting a silent zero.
    """
    target_tuple = tuple(targets)
    has_competitors = bool(competitor_sequences) or any(t.competitor_sequences for t in target_tuple)
    opened_locally = isinstance(alignment_file, (str, os.PathLike))
    bam = (
        open_alignment_file(os.fspath(alignment_file), reference_filename=reference_filename)
        if opened_locally
        else alignment_file
    )
    try:
        available, unavail_reason = _check_unmapped_tail_availability(bam, library_counts)
        if not available:
            return UnmappedRescueReport(
                status="unassessed",
                reason=unavail_reason,
                unmapped_records_unavailable=True,
                tier="unmapped_tail",
                targets_indexed=len(target_tuple),
                unmapped_records_scanned=0,
                prefilter_hits=0,
                rescued_reads=(),
                rejected_counts={},
                competitive_host_verification_performed=has_competitors,
                library_counts=library_counts,
            )

        index = bait_index if bait_index is not None else RescueBaitIndex(target_tuple, k=k)
        rejected: Counter[str] = Counter()
        rescued: list[RescuedRead] = []
        seen_segments: set[tuple[str, str, int]] = set()
        scanned = 0
        prefilter_hits = 0

        if bam.has_index():
            iterator = bam.fetch("*")
        else:
            iterator = (
                r
                for r in bam.fetch(until_eof=True)
                if r.is_unmapped and r.reference_id < 0
            )

        for read in iterator:
            if on_scan is not None:
                on_scan()
            if not read.is_unmapped or read.is_qcfail:
                continue
            scanned += 1
            if max_unmapped_records is not None and scanned > max_unmapped_records:
                rejected["scan_limit_reached"] += 1
                break
            seq, quals = _read_sequence_and_qualities(read)
            if seq is None:
                rejected["missing_sequence"] += 1
                continue
            cand_idxs = index.candidate_target_indices(seq)
            if not cand_idxs:
                continue
            prefilter_hits += 1
            seg_id = segment_identity(read)
            if seg_id in seen_segments:
                continue
            screened, trim_l, trim_r, screen_reason = screen_unmapped_read(
                seq,
                quals,
                min_base_quality=min_base_quality,
                min_length=min_aligned_bases,
                extra_adapters=extra_adapters,
            )
            if screened is None:
                rejected[screen_reason or "screened_out"] += 1
                continue
            cand_targets = [index.targets[i] for i in cand_idxs]
            verified, reject_reason = _verify_and_pick_target(
                screened,
                cand_targets,
                max_error_rate=max_error_rate,
                min_aligned_bases=min_aligned_bases,
                global_competitors=competitor_sequences,
                min_competitive_margin=min_competitive_margin,
            )
            if verified is None:
                rejected[reject_reason or "rejected"] += 1
                continue
            target, strand, t_start, t_end, dist, comp_dist, span_mode = verified
            seen_segments.add(seg_id)
            rescued.append(
                RescuedRead(
                    segment_identity=seg_id,
                    fragment_id=seg_id[:2],
                    origin="unmapped_tail_rescue",
                    target_id=target.target_id,
                    target_kind=target.kind,
                    target_start=t_start,
                    target_end=t_end,
                    strand=strand,
                    edit_distance=dist,
                    aligned_bases=t_end - t_start,
                    competitor_best_distance=comp_dist,
                    span_mode=span_mode,
                    screened_sequence=screened,
                    original_length=len(seq),
                    trimmed_left=trim_l,
                    trimmed_right=trim_r,
                    sam_flag=int(read.flag),
                )
            )

        if scanned == 0:
            return UnmappedRescueReport(
                status="unassessed",
                reason="unmapped_records_unavailable",
                unmapped_records_unavailable=True,
                tier="unmapped_tail",
                targets_indexed=len(target_tuple),
                unmapped_records_scanned=0,
                prefilter_hits=0,
                rescued_reads=(),
                rejected_counts=dict(rejected),
                competitive_host_verification_performed=has_competitors,
                library_counts=library_counts,
            )

        return UnmappedRescueReport(
            status="assessed",
            reason=None,
            unmapped_records_unavailable=False,
            tier="unmapped_tail",
            targets_indexed=len(target_tuple),
            unmapped_records_scanned=scanned,
            prefilter_hits=prefilter_hits,
            rescued_reads=tuple(rescued),
            rejected_counts=dict(rejected),
            competitive_host_verification_performed=has_competitors,
            library_counts=library_counts,
        )
    finally:
        if opened_locally:
            bam.close()


def rescue_unmapped_tail_by_group(
    alignment_file,
    target_groups: Mapping[Any, Sequence[RescueTarget]],
    *,
    k: int = DEFAULT_BAIT_K,
    max_error_rate: float = DEFAULT_MAX_ERROR_RATE,
    min_aligned_bases: int = DEFAULT_MIN_ALIGNED_BASES,
    min_base_quality: int = DEFAULT_MIN_BASE_QUALITY,
    min_competitive_margin: int = DEFAULT_MIN_COMPETITIVE_MARGIN,
    competitor_sequences: Sequence[str] = (),
    extra_adapters: Sequence[str] = (),
    library_counts: VariantLibraryCounts | None = None,
    reference_filename: str | os.PathLike | None = None,
    max_unmapped_records: int | None = None,
    on_scan=None,
) -> tuple[dict[Any, UnmappedRescueReport], int]:
    """Stream ``bam.fetch('*')`` once across multiple independent target groups (#1027).

    Builds one unified :class:`RescueBaitIndex` across all groups so unplaced
    reads are scanned once, while running competitive target verification
    independently per group so distinct SV nominations never steal reads from
    each other.

    Returns
    -------
    tuple[dict[Any, UnmappedRescueReport], int]
        Per-group :class:`UnmappedRescueReport` mapping and total raw records
        iterated from the unmapped tail (for exact per-event scan-budget
        accounting).
    """
    groups = {key: tuple(t_list) for key, t_list in target_groups.items() if t_list}
    if not groups:
        return {}, 0

    has_competitors_by_group = {
        key: bool(competitor_sequences) or any(t.competitor_sequences for t in targets)
        for key, targets in groups.items()
    }
    opened_locally = isinstance(alignment_file, (str, os.PathLike))
    bam = (
        open_alignment_file(os.fspath(alignment_file), reference_filename=reference_filename)
        if opened_locally
        else alignment_file
    )
    try:
        available, unavail_reason = _check_unmapped_tail_availability(bam, library_counts)
        if not available:
            return (
                {
                    key: UnmappedRescueReport(
                        status="unassessed",
                        reason=unavail_reason,
                        unmapped_records_unavailable=True,
                        tier="unmapped_tail",
                        targets_indexed=len(targets),
                        unmapped_records_scanned=0,
                        prefilter_hits=0,
                        rescued_reads=(),
                        rejected_counts={},
                        competitive_host_verification_performed=has_competitors_by_group[key],
                        library_counts=library_counts,
                    )
                    for key, targets in groups.items()
                },
                0,
            )

        flat_targets: list[RescueTarget] = []
        group_for_idx: list[Any] = []
        for key, targets in groups.items():
            for target in targets:
                flat_targets.append(target)
                group_for_idx.append(key)

        index = RescueBaitIndex(flat_targets, k=k)
        rejected_by_group: dict[Any, Counter[str]] = {key: Counter() for key in groups}
        rescued_by_group: dict[Any, list[RescuedRead]] = {key: [] for key in groups}
        seen_by_group: dict[Any, set[tuple[str, str, int]]] = {key: set() for key in groups}
        hits_by_group: dict[Any, int] = {key: 0 for key in groups}

        total_iterated = 0
        scanned = 0

        if bam.has_index():
            iterator = bam.fetch("*")
        else:
            iterator = (
                r
                for r in bam.fetch(until_eof=True)
                if r.is_unmapped and r.reference_id < 0
            )

        for read in iterator:
            total_iterated += 1
            if on_scan is not None:
                on_scan()
            if not read.is_unmapped or read.is_qcfail:
                continue
            scanned += 1
            if max_unmapped_records is not None and scanned > max_unmapped_records:
                for key in groups:
                    rejected_by_group[key]["scan_limit_reached"] += 1
                break
            seq, quals = _read_sequence_and_qualities(read)
            if seq is None:
                for key in groups:
                    rejected_by_group[key]["missing_sequence"] += 1
                continue
            cand_idxs = index.candidate_target_indices(seq)
            if not cand_idxs:
                continue
            hit_groups: dict[Any, list[RescueTarget]] = {}
            for idx in cand_idxs:
                gkey = group_for_idx[idx]
                hit_groups.setdefault(gkey, []).append(flat_targets[idx])
            seg_id = segment_identity(read)
            active_groups: list[Any] = []
            for gkey in hit_groups:
                hits_by_group[gkey] += 1
                if seg_id not in seen_by_group[gkey]:
                    active_groups.append(gkey)
            if not active_groups:
                continue
            screened, trim_l, trim_r, screen_reason = screen_unmapped_read(
                seq,
                quals,
                min_base_quality=min_base_quality,
                min_length=min_aligned_bases,
                extra_adapters=extra_adapters,
            )
            if screened is None:
                for gkey in active_groups:
                    rejected_by_group[gkey][screen_reason or "screened_out"] += 1
                continue
            for gkey in active_groups:
                verified, reject_reason = _verify_and_pick_target(
                    screened,
                    hit_groups[gkey],
                    max_error_rate=max_error_rate,
                    min_aligned_bases=min_aligned_bases,
                    global_competitors=competitor_sequences,
                    min_competitive_margin=min_competitive_margin,
                )
                if verified is None:
                    rejected_by_group[gkey][reject_reason or "rejected"] += 1
                    continue
                target, strand, t_start, t_end, dist, comp_dist, span_mode = verified
                seen_by_group[gkey].add(seg_id)
                rescued_by_group[gkey].append(
                    RescuedRead(
                        segment_identity=seg_id,
                        fragment_id=seg_id[:2],
                        origin="unmapped_tail_rescue",
                        target_id=target.target_id,
                        target_kind=target.kind,
                        target_start=t_start,
                        target_end=t_end,
                        strand=strand,
                        edit_distance=dist,
                        aligned_bases=t_end - t_start,
                        competitor_best_distance=comp_dist,
                        span_mode=span_mode,
                        screened_sequence=screened,
                        original_length=len(seq),
                        trimmed_left=trim_l,
                        trimmed_right=trim_r,
                        sam_flag=int(read.flag),
                    )
                )

        reports: dict[Any, UnmappedRescueReport] = {}
        for key, targets in groups.items():
            if scanned == 0:
                reports[key] = UnmappedRescueReport(
                    status="unassessed",
                    reason="unmapped_records_unavailable",
                    unmapped_records_unavailable=True,
                    tier="unmapped_tail",
                    targets_indexed=len(targets),
                    unmapped_records_scanned=0,
                    prefilter_hits=0,
                    rescued_reads=(),
                    rejected_counts=dict(rejected_by_group[key]),
                    competitive_host_verification_performed=has_competitors_by_group[key],
                    library_counts=library_counts,
                )
            else:
                reports[key] = UnmappedRescueReport(
                    status="assessed",
                    reason=None,
                    unmapped_records_unavailable=False,
                    tier="unmapped_tail",
                    targets_indexed=len(targets),
                    unmapped_records_scanned=scanned,
                    prefilter_hits=hits_by_group[key],
                    rescued_reads=tuple(rescued_by_group[key]),
                    rejected_counts=dict(rejected_by_group[key]),
                    competitive_host_verification_performed=has_competitors_by_group[key],
                    library_counts=library_counts,
                )
        return reports, total_iterated
    finally:
        if opened_locally:
            bam.close()


def viral_rescue_targets_from_fasta(
    fasta_path: str | Path,
    *,
    contigs: Iterable[str] | None = None,
    competitor_sequences: Sequence[str] = (),
) -> tuple[RescueTarget, ...]:
    """Build viral :class:`RescueTarget` entries from a FASTA file (e.g. GDC viral panel)."""
    path = Path(fasta_path).expanduser().resolve()
    if not path.is_file():
        raise ValueError(f"Viral FASTA file does not exist: {path}")
    wanted = None if contigs is None else set(contigs)
    targets: list[RescueTarget] = []
    with pysam.FastaFile(str(path)) as fasta:
        names = list(fasta.references)
        if wanted is not None:
            missing = sorted(wanted.difference(names))
            if missing:
                raise ValueError(
                    f"Requested viral contigs not found in {path}: {', '.join(missing)}"
                )
            names = [n for n in names if n in wanted]
        for name in names:
            seq = fasta.fetch(name).upper()
            if seq:
                targets.append(
                    RescueTarget(
                        target_id=name,
                        kind="viral",
                        sequence=seq,
                        required_interval=None,
                        competitor_sequences=tuple(competitor_sequences),
                        metadata={"contig": name, "length": len(seq)},
                    )
                )
    return tuple(targets)


def insertion_rescue_target(
    *,
    target_id: str,
    left_flank: str,
    inserted_sequence: str,
    right_flank: str,
    ref_allele: str = "",
    contig: str | None = None,
    breakpoint: int | None = None,
    min_anchor_bases: int = DEFAULT_MIN_ANCHOR_BASES,
    metadata: Mapping[str, Any] | None = None,
) -> RescueTarget:
    """Build a :class:`RescueTarget` for a sequence-resolved ``<INS>`` or large insertion."""
    left = left_flank.upper()
    ins = inserted_sequence.upper()
    right = right_flank.upper()
    ref = ref_allele.upper()
    mutant_seq = left + ins + right
    wild_type_seq = left + ref + right
    return RescueTarget(
        target_id=target_id,
        kind="insertion",
        sequence=mutant_seq,
        required_interval=(len(left), len(left) + len(ins)),
        min_anchor_bases=min_anchor_bases,
        allow_junction_boundary_span=True,
        competitor_sequences=(wild_type_seq,) if wild_type_seq else (),
        contig=contig,
        breakpoint=breakpoint,
        metadata=dict(metadata or {}),
    )


def sv_junction_rescue_target(
    *,
    target_id: str,
    donor_sequence: str,
    acceptor_sequence: str,
    wild_type_donor: str = "",
    wild_type_acceptor: str = "",
    inserted_sequence: str = "",
    contig: str | None = None,
    breakpoint: int | None = None,
    min_anchor_bases: int = DEFAULT_MIN_ANCHOR_BASES,
    metadata: Mapping[str, Any] | None = None,
) -> RescueTarget:
    """Build a :class:`RescueTarget` for an oriented SV or fusion breakpoint junction."""
    donor = donor_sequence.upper()
    ins = inserted_sequence.upper()
    acceptor = acceptor_sequence.upper()
    junction_seq = donor + ins + acceptor
    competitors = tuple(s.upper() for s in (wild_type_donor, wild_type_acceptor) if s)
    return RescueTarget(
        target_id=target_id,
        kind="sv_junction",
        sequence=junction_seq,
        required_interval=(len(donor), len(donor) + len(ins)),
        min_anchor_bases=min_anchor_bases,
        allow_junction_boundary_span=bool(ins),
        competitor_sequences=competitors,
        contig=contig,
        breakpoint=breakpoint,
        metadata=dict(metadata or {}),
    )


def variant_window_rescue_target(
    *,
    target_id: str,
    left_flank: str,
    mutant_core: str,
    right_flank: str,
    reference_core: str,
    contig: str | None = None,
    breakpoint: int | None = None,
    min_anchor_bases: int = DEFAULT_MIN_ANCHOR_BASES,
    metadata: Mapping[str, Any] | None = None,
) -> RescueTarget:
    """Build a :class:`RescueTarget` for a densely mutated somatic/germline window."""
    left = left_flank.upper()
    mut = mutant_core.upper()
    right = right_flank.upper()
    ref = reference_core.upper()
    return RescueTarget(
        target_id=target_id,
        kind="variant",
        sequence=left + mut + right,
        required_interval=(len(left), len(left) + len(mut)),
        min_anchor_bases=min_anchor_bases,
        allow_junction_boundary_span=False,
        competitor_sequences=(left + ref + right,),
        contig=contig,
        breakpoint=breakpoint,
        metadata=dict(metadata or {}),
    )
