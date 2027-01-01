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

"""Optional Parakeet-accelerated columnar read collection over ``AlignmentBatch`` (#1088).

Uses ``parakeet.alignment`` (``from_pysam``, ``cigar_geometry``, ``decode_bases``)
and compiled ``@parakeet.jit`` inner CIGAR-coalescing, locus-projection, and
allele-classification kernels while keeping the pure-Python ``ReadCollector``
path intact as the exact bit-for-bit oracle and zero-parakeet fallback.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import importlib
from typing import Any

import numpy as np
from pysam import AlignedSegment

from .default_parameters import SV_MAX_BREAKPOINT_SHIFT
from .read_evidence import LocusActivityAccumulator
from .read_identity import source_alignments_from_pysam

# Minimum fetched mapped reads in a window before ``use_parakeet="auto"`` engages
# columnar Parakeet kernels (avoids dispatch overhead on tiny loci).
PARAKEET_MIN_BATCH_READS = 256

ALLELE_UNRESOLVED = -1
ALLELE_REF = 0
ALLELE_ALT = 1
ALLELE_OTHER = 2


def resolve_use_parakeet(use_parakeet: bool | str) -> bool | str:
    """Validate the ``use_parakeet`` policy on ``ReadCollector``.

    Parameters
    ----------
    use_parakeet : bool or {"auto"}
        - ``"auto"``: use compiled Parakeet kernels on batches with at least
          :data:`PARAKEET_MIN_BATCH_READS` mapped ``pysam.AlignedSegment`` records
          when ``parakeet>=2.3`` is installed; otherwise use pure Python.
        - ``True``: always use compiled Parakeet kernels on ``pysam.AlignedSegment``
          batches (raising ``ImportError`` if ``parakeet>=2.3`` is not installed).
        - ``False``: always use the pure-Python implementation.
    """
    if isinstance(use_parakeet, bool):
        return use_parakeet
    if use_parakeet == "auto":
        return "auto"
    raise ValueError(
        f"Unsupported use_parakeet={use_parakeet!r}; expected True, False, or 'auto'"
    )


def load_parakeet_alignment_modules() -> tuple[Any, Any] | None:
    """Return ``(parakeet.alignment, isovar.parakeet_kernels)`` if available, else ``None``."""
    try:
        par = importlib.import_module("parakeet")
        aln = importlib.import_module("parakeet.alignment")
    except Exception:
        return None
    required_par = ("jit", "parfor")
    required_aln = ("from_pysam", "cigar_geometry", "decode_bases")
    if not all(callable(getattr(par, name, None)) for name in required_par):
        return None
    if not all(callable(getattr(aln, name, None)) for name in required_aln):
        return None
    try:
        kernels = importlib.import_module("isovar.parakeet_kernels")
    except Exception:
        return None
    return aln, kernels


def parakeet_alignment_available() -> bool:
    """Return whether optional ``parakeet>=2.3`` alignment kernels are importable."""
    return load_parakeet_alignment_modules() is not None


@dataclass(frozen=True, slots=True)
class CoalescedCigarBlocks:
    """Compiled coalesced gapless aligned blocks per read across an ``AlignmentBatch``."""

    offsets: np.ndarray
    query_start: np.ndarray
    query_end: np.ndarray
    ref_start: np.ndarray
    ref_end: np.ndarray

    def __len__(self) -> int:
        return len(self.offsets) - 1

    def blocks_for_read(self, row: int) -> tuple[tuple[int, int, int, int], ...]:
        """Return ``((q_start, q_end, r_start, r_end), ...)`` for ``row``."""
        lo = int(self.offsets[row])
        hi = int(self.offsets[row + 1])
        if lo >= hi:
            return ()
        qs = self.query_start
        qe = self.query_end
        rs = self.ref_start
        re = self.ref_end
        return tuple(
            (int(qs[i]), int(qe[i]), int(rs[i]), int(re[i]))
            for i in range(lo, hi)
        )


@dataclass(frozen=True, slots=True)
class ParakeetLocusProjection:
    """Compiled ``(read, locus)`` projection results matching Isovar's exact locus semantics."""

    read_hit_offsets: np.ndarray
    read_idx: np.ndarray
    locus_idx: np.ndarray
    overlaps_splice: np.ndarray
    event_splice_skip: np.ndarray
    query_start: np.ndarray
    query_end: np.ndarray
    missing_anchor: np.ndarray
    ins_query_start: np.ndarray
    ins_query_end: np.ndarray

    def __len__(self) -> int:
        return len(self.read_idx)


def coalesce_cigar_blocks(geom: Any) -> CoalescedCigarBlocks:
    """Coalesce adjacent ``M``/``=``/``X`` blocks in ``CigarGeometry`` via compiled Parakeet kernels.

    Matches ``isovar``'s pure-Python CIGAR block coalescing on minimap2 ``--eqx``
    (PacBio Kinnex / ONT) and standard ``M`` (Illumina) alignments bit-for-bit.
    """
    loaded = load_parakeet_alignment_modules()
    if loaded is None:
        raise ImportError(
            "parakeet>=2.3 with parakeet.alignment is required for coalesce_cigar_blocks"
        )
    _, kernels = loaded
    n = len(geom)
    if n == 0:
        e64 = np.empty(0, dtype=np.int64)
        return CoalescedCigarBlocks(
            offsets=np.zeros(1, dtype=np.int64),
            query_start=e64,
            query_end=e64.copy(),
            ref_start=e64.copy(),
            ref_end=e64.copy(),
        )
    counts = kernels.coalesce_blocks_count(
        geom.block_offsets,
        geom.block_query_start,
        geom.block_query_end,
        geom.block_ref_start,
        geom.block_ref_end,
    )
    out_offs = np.empty(n + 1, dtype=np.int64)
    out_offs[0] = 0
    np.cumsum(counts, out=out_offs[1:])
    if int(out_offs[n]) == 0:
        e64 = np.empty(0, dtype=np.int64)
        return CoalescedCigarBlocks(
            offsets=out_offs,
            query_start=e64,
            query_end=e64.copy(),
            ref_start=e64.copy(),
            ref_end=e64.copy(),
        )
    out_qs, out_qe, out_rs, out_re = kernels.coalesce_blocks_fill(
        geom.block_offsets,
        geom.block_query_start,
        geom.block_query_end,
        geom.block_ref_start,
        geom.block_ref_end,
        out_offs,
    )
    return CoalescedCigarBlocks(
        offsets=out_offs,
        query_start=out_qs,
        query_end=out_qe,
        ref_start=out_rs,
        ref_end=out_re,
    )


def project_batch_to_isovar_loci(
    geom: Any,
    blocks: CoalescedCigarBlocks,
    locus_starts: Sequence[int] | np.ndarray,
    locus_ends: Sequence[int] | np.ndarray,
    *,
    eligible_mask: np.ndarray | None = None,
    max_breakpoint_shift: int = SV_MAX_BREAKPOINT_SHIFT,
) -> ParakeetLocusProjection:
    """Project eligible reads onto target loci via compiled Parakeet kernels.

    Computes exact overlap against ``[max(0, ls - 1), le + 1)``, splice-skip
    overlap, event-matching splice skips, consecutive insertion spans at
    zero-width loci, and ``resolve_locus_query_span`` query coordinates in one
    compiled pass.
    """
    loaded = load_parakeet_alignment_modules()
    if loaded is None:
        raise ImportError(
            "parakeet>=2.3 with parakeet.alignment is required for project_batch_to_isovar_loci"
        )
    _, kernels = loaded
    n = len(geom)
    ls = np.ascontiguousarray(locus_starts, dtype=np.int64)
    le = np.ascontiguousarray(locus_ends, dtype=np.int64)
    if ls.ndim != 1 or le.ndim != 1 or len(ls) != len(le):
        raise ValueError("locus_starts and locus_ends must be 1D sequences of equal length")
    if np.any(le < ls):
        raise ValueError("locus_ends cannot precede locus_starts")
    if n == 0 or len(ls) == 0:
        e64 = np.empty(0, dtype=np.int64)
        eb = np.empty(0, dtype=np.bool_)
        return ParakeetLocusProjection(
            read_hit_offsets=np.zeros(n + 1, dtype=np.int64),
            read_idx=e64,
            locus_idx=e64.copy(),
            overlaps_splice=eb,
            event_splice_skip=eb.copy(),
            query_start=e64.copy(),
            query_end=e64.copy(),
            missing_anchor=eb.copy(),
            ins_query_start=e64.copy(),
            ins_query_end=e64.copy(),
        )
    elig = (
        np.ones(n, dtype=np.bool_)
        if eligible_mask is None
        else np.ascontiguousarray(eligible_mask, dtype=np.bool_)
    )
    counts = kernels.project_isovar_loci_count(
        elig,
        geom.ref_start,
        geom.ref_end,
        blocks.offsets,
        blocks.ref_start,
        blocks.ref_end,
        ls,
        le,
    )
    hit_offs = np.empty(n + 1, dtype=np.int64)
    hit_offs[0] = 0
    np.cumsum(counts, out=hit_offs[1:])
    if int(hit_offs[n]) == 0:
        e64 = np.empty(0, dtype=np.int64)
        eb = np.empty(0, dtype=np.bool_)
        return ParakeetLocusProjection(
            read_hit_offsets=hit_offs,
            read_idx=e64,
            locus_idx=e64.copy(),
            overlaps_splice=eb,
            event_splice_skip=eb.copy(),
            query_start=e64.copy(),
            query_end=e64.copy(),
            missing_anchor=eb.copy(),
            ins_query_start=e64.copy(),
            ins_query_end=e64.copy(),
        )
    (
        out_read,
        out_locus,
        out_ov_splice,
        out_ev_skip,
        out_qs,
        out_qe,
        out_missing,
        out_ins_qs,
        out_ins_qe,
    ) = kernels.project_isovar_loci_fill(
        elig,
        geom.ref_start,
        geom.ref_end,
        blocks.offsets,
        blocks.query_start,
        blocks.query_end,
        blocks.ref_start,
        blocks.ref_end,
        geom.junction_offsets,
        geom.junction_ref_start,
        geom.junction_ref_end,
        geom.insertion_offsets,
        geom.insertion_ref_pos,
        geom.insertion_query_start,
        geom.insertion_query_end,
        ls,
        le,
        hit_offs,
        np.int64(max_breakpoint_shift),
    )
    return ParakeetLocusProjection(
        read_hit_offsets=hit_offs,
        read_idx=out_read,
        locus_idx=out_locus,
        overlaps_splice=out_ov_splice,
        event_splice_skip=out_ev_skip,
        query_start=out_qs,
        query_end=out_qe,
        missing_anchor=out_missing,
        ins_query_start=out_ins_qs,
        ins_query_end=out_ins_qe,
    )


def pack_ascii_alleles(alleles: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    """Pack uppercase ASCII allele strings into ``(uint8 values, int64 offsets)``."""
    buf = bytearray()
    offs = np.empty(len(alleles) + 1, dtype=np.int64)
    offs[0] = 0
    pos = 0
    for idx, seq in enumerate(alleles):
        raw = seq.upper().encode("ascii")
        buf.extend(raw)
        pos += len(raw)
        offs[idx + 1] = pos
    vals = np.frombuffer(buf, dtype=np.uint8).copy()
    return vals, offs


def classify_projected_alleles(
    batch_or_geom: Any,
    projection: ParakeetLocusProjection,
    ref_alleles: Sequence[str],
    alt_alleles: Sequence[str],
) -> np.ndarray:
    """Decode and classify projected allele slices via ``decode_bases`` + compiled Parakeet kernel.

    Returns ``int8[len(projection)]`` with codes:
    - :data:`ALLELE_UNRESOLVED` (``-1``): splice-skipped, missing anchor, or empty query span
    - :data:`ALLELE_REF` (``0``): exact match to ``ref_alleles[locus_idx]``
    - :data:`ALLELE_ALT` (``1``): exact match to ``alt_alleles[locus_idx]``
    - :data:`ALLELE_OTHER` (``2``): observed allele matching neither ref nor alt
    """
    loaded = load_parakeet_alignment_modules()
    if loaded is None:
        raise ImportError(
            "parakeet>=2.3 with parakeet.alignment is required for classify_projected_alleles"
        )
    aln, kernels = loaded
    m = len(projection)
    if m == 0:
        return np.empty(0, dtype=np.int8)

    valid = (
        (~projection.overlaps_splice)
        & (~projection.missing_anchor)
        & (projection.query_start >= 0)
        & (projection.query_end >= projection.query_start)
    )
    safe_qs = np.where(valid, projection.query_start, 0)
    safe_qe = np.where(valid, projection.query_end, 0)
    decoded = aln.decode_bases(batch_or_geom, projection.read_idx, safe_qs, safe_qe)
    ref_vals, ref_offs = pack_ascii_alleles(ref_alleles)
    alt_vals, alt_offs = pack_ascii_alleles(alt_alleles)
    return kernels.classify_decoded_alleles(
        projection.locus_idx,
        valid,
        decoded.values,
        decoded.offsets,
        ref_vals,
        ref_offs,
        alt_vals,
        alt_offs,
    )


def junctions_for_read(geom: Any, row: int) -> tuple[tuple[int, int], ...]:
    """Return ``((j_start, j_end), ...)`` splice junctions for ``row`` from ``CigarGeometry``."""
    lo = int(geom.junction_offsets[row])
    hi = int(geom.junction_offsets[row + 1])
    if lo >= hi:
        return ()
    jrs = geom.junction_ref_start
    jre = geom.junction_ref_end
    return tuple((int(jrs[i]), int(jre[i])) for i in range(lo, hi))


def insertions_for_read(geom: Any, row: int) -> dict[int, tuple[int, int]]:
    """Return ``{ref_pos: (q_start, q_end)}`` insertions for ``row`` from ``CigarGeometry``."""
    lo = int(geom.insertion_offsets[row])
    hi = int(geom.insertion_offsets[row + 1])
    if lo >= hi:
        return {}
    irp = geom.insertion_ref_pos
    iqs = geom.insertion_query_start
    iqe = geom.insertion_query_end
    insertions: dict[int, tuple[int, int]] = {}
    for i in range(lo, hi):
        rp = int(irp[i])
        qs = int(iqs[i])
        qe = int(iqe[i])
        existing = insertions.get(rp)
        if existing is None:
            insertions[rp] = (qs, qe)
        else:
            insertions[rp] = (existing[0], qe)
    return insertions


def collect_windowed_batch_with_parakeet(
    collector: Any,
    batch: Sequence[tuple[Any, int, int, dict[str, Any]]],
    segments: Sequence[Any],
    *,
    references: Sequence[str] | None,
    library_id: str | None = None,
    per_variant_qnames: Sequence[frozenset[str] | set[str] | None] | None = None,
    per_variant_splice_targets: Sequence[Any],
    per_variant_clip_targets: Sequence[Any],
    per_variant_indel_resolvers: Sequence[Any],
    per_variant_activity: list[LocusActivityAccumulator] | None = None,
    include_consensus_clips: bool = True,
) -> list[tuple[Any, ...]] | None:
    """Collect a windowed variant batch using ``parakeet.alignment`` + compiled ``@jit`` kernels.

    Returns a list of ``(variant, ReadEvidence)`` (or ``(variant, ReadEvidence, LocusReadActivity)``
    when ``per_variant_activity`` is supplied), or ``None`` if the fetched segments are not
    eligible for columnar Parakeet extraction (for example mock segments or malformed CIGAR/QUAL
    records), allowing ``ReadCollector`` to fall back seamlessly to pure Python on the same
    already-fetched segments with zero extra BAM seeks.
    """
    loaded = load_parakeet_alignment_modules()
    if loaded is None:
        return None
    aln, _kernels = loaded

    if not segments:
        out = []
        for idx, (variant, _v_before, _v_after, _args) in enumerate(batch):
            evidence = collector.finalize_windowed_variant_reads(variant, [], None)
            if per_variant_activity is not None:
                out.append((variant, evidence, per_variant_activity[idx].freeze()))
            else:
                out.append((variant, evidence))
        return out

    if not all(type(seg) is AlignedSegment for seg in segments):
        return None

    try:
        aln_batch = aln.from_pysam(segments, references=references)
    except ValueError:
        return None

    bg = aln_batch.geometry
    geom = aln.cigar_geometry(bg)

    reject_mask = (
        0x4
        | 0x200
        | (0 if collector.use_duplicate_reads else 0x400)
        | (0 if collector.use_secondary_alignments else 0x100)
    )
    n_cigar = np.diff(bg.cigar.offsets)
    eligible = (
        ((bg.flag & np.uint16(reject_mask)) == 0)
        & (bg.mapq >= np.uint8(collector.min_mapping_quality))
        & bg.has_seq
        & (geom.cigar_query_length == bg.lengths)
        & (n_cigar > 0)
        & (geom.ref_start >= 0)
    )
    if not collector.use_reads_without_base_qualities:
        eligible = eligible & bg.has_qual

    read_filter = collector.read_filter
    if np.any(eligible):
        elig_indices = np.flatnonzero(eligible)
        for row_i in elig_indices:
            seg = segments[int(row_i)]
            if seg.query_name is None:
                eligible[row_i] = False
            elif read_filter is not None and not read_filter(seg):
                eligible[row_i] = False

    blocks = coalesce_cigar_blocks(geom)
    locus_starts = np.array(
        [args["base0_start_inclusive"] for _, _, _, args in batch], dtype=np.int64
    )
    locus_ends = np.array(
        [args["base0_end_exclusive"] for _, _, _, args in batch], dtype=np.int64
    )
    proj = project_batch_to_isovar_loci(
        geom,
        blocks,
        locus_starts,
        locus_ends,
        eligible_mask=eligible,
    )

    ref_alleles = [args["trimmed_ref"] or "" for _, _, _, args in batch]
    alt_alleles = [args["trimmed_alt"] or "" for _, _, _, args in batch]
    allele_codes = classify_projected_alleles(bg, proj, ref_alleles, alt_alleles)

    collect_consensus_clips = include_consensus_clips and collector.soft_clips == "auto"
    per_variant_reads: list[list[Any]] = [[] for _ in batch]
    per_variant_pending_clips: list[list[Any] | None] = (
        [[] for _ in batch] if collect_consensus_clips else [None] * len(batch)
    )

    hit_offs = proj.read_hit_offsets.tolist()
    hit_locus = proj.locus_idx.tolist()
    hit_ov_splice = proj.overlaps_splice.tolist()
    hit_ev_skip = proj.event_splice_skip.tolist()
    hit_qs = proj.query_start.tolist()
    hit_qe = proj.query_end.tolist()
    hit_missing = proj.missing_anchor.tolist()
    allele_codes_list = allele_codes.tolist()

    blk_offs = blocks.offsets.tolist()
    blk_qs = blocks.query_start.tolist()
    blk_qe = blocks.query_end.tolist()
    blk_rs = blocks.ref_start.tolist()
    blk_re = blocks.ref_end.tolist()

    jnc_offs = geom.junction_offsets.tolist()
    jnc_rs = geom.junction_ref_start.tolist()
    jnc_re = geom.junction_ref_end.tolist()

    ins_offs = geom.insertion_offsets.tolist()
    ins_rp = geom.insertion_ref_pos.tolist()
    ins_qs = geom.insertion_query_start.tolist()
    ins_qe = geom.insertion_query_end.tolist()

    n_reads = len(segments)
    has_qual = bg.has_qual.tolist()
    qual_offsets = bg.qual.offsets.tolist()
    qual_bytes_all = bg.qual.values.tobytes()
    lengths = bg.lengths.tolist()
    flags = bg.flag.tolist()
    aln_q_starts = geom.aligned_query_start.tolist()
    aln_q_ends = geom.aligned_query_end.tolist()
    views_enabled = collector.sequence_views_enabled
    build_compact = collector.build_compact_locus_read_from_predecoded
    observe_mapped = collector.observe_mapped_activity if per_variant_activity is not None else None

    for row in range(n_reads):
        h0 = hit_offs[row]
        h1 = hit_offs[row + 1]
        if h0 >= h1:
            continue

        seg = segments[row]
        name = seg.query_name

        # Filter per-variant query-name subsets if supplied.
        if per_variant_qnames is not None:
            active_hits = []
            for h in range(h0, h1):
                qset = per_variant_qnames[hit_locus[h]]
                if qset is None or name in qset:
                    active_hits.append(h)
            if not active_hits:
                continue
        else:
            active_hits = range(h0, h1)

        sequence = seg.query_sequence
        if isinstance(sequence, bytes):
            sequence = sequence.decode("ascii")
        seq_len = lengths[row]
        if has_qual[row]:
            base_qualities: Any = qual_bytes_all[qual_offsets[row] : qual_offsets[row + 1]]
        else:
            base_qualities = [None] * seq_len

        b0 = blk_offs[row]
        b1 = blk_offs[row + 1]
        row_blocks = (
            ()
            if b0 >= b1
            else tuple(zip(blk_qs[b0:b1], blk_qe[b0:b1], blk_rs[b0:b1], blk_re[b0:b1]))
        )
        j0 = jnc_offs[row]
        j1 = jnc_offs[row + 1]
        row_junctions = () if j0 >= j1 else tuple(zip(jnc_rs[j0:j1], jnc_re[j0:j1]))
        i0 = ins_offs[row]
        i1 = ins_offs[row + 1]
        if i0 >= i1:
            row_insertions: dict[int, tuple[int, int]] = {}
        else:
            row_insertions = {}
            for ii in range(i0, i1):
                rp = ins_rp[ii]
                existing = row_insertions.get(rp)
                if existing is None:
                    row_insertions[rp] = (ins_qs[ii], ins_qe[ii])
                else:
                    row_insertions[rp] = (existing[0], ins_qe[ii])

        source_alignments = source_alignments_from_pysam(seg, name, library_id=library_id)
        has_sa_tag = seg.has_tag("SA")
        flag_val = flags[row]
        is_secondary = bool(flag_val & 0x100)
        is_primary = not bool(flag_val & 0x900)
        has_soft_clips = not (aln_q_starts[row] == 0 and aln_q_ends[row] == seq_len)
        precomputed_bounds = (
            (0, seq_len, None, 0, seq_len)
            if (not views_enabled and not has_soft_clips)
            else None
        )
        n_active = len(active_hits)
        precomputed_view = (
            collector.read_sequence_view(seg)
            if views_enabled and n_active > 1
            else None
        )
        clip_screen_cache = (
            {} if (collect_consensus_clips and n_active > 1) else None
        )

        for h in active_hits:
            idx = hit_locus[h]
            _variant, _v_before, _v_after, args = batch[idx]
            if observe_mapped is not None and per_variant_activity is not None:
                acc = per_variant_activity[idx]
                if hit_ev_skip[h]:
                    acc.has_event_splice_skip = True
                observe_mapped(
                    acc,
                    seg,
                    args["base0_start_inclusive"],
                    args["base0_end_exclusive"],
                    already_filtered=True,
                    sequence=sequence,
                    base_qualities=base_qualities,
                    splice_junctions=row_junctions,
                )
            if hit_ov_splice[h]:
                continue

            qs_val = hit_qs[h]
            qe_val = hit_qe[h]
            locus_span = (
                None if qs_val < 0 else qs_val,
                None if qe_val < 0 else qe_val,
                hit_missing[h],
            )
            acode = allele_codes_list[h]
            allele_matches_alt = (
                None if acode == ALLELE_UNRESOLVED else (acode == ALLELE_ALT)
            )
            read = build_compact(
                seg,
                name=name,
                sequence=sequence,
                base_qualities=base_qualities,
                reference_blocks=row_blocks,
                splice_junctions=row_junctions,
                insertions=row_insertions,
                source_alignments=source_alignments,
                is_primary=is_primary,
                is_secondary=is_secondary,
                splice_clip_targets=per_variant_splice_targets[idx],
                variant_clip_target=per_variant_clip_targets[idx],
                pending_clips=per_variant_pending_clips[idx],
                precomputed_view=precomputed_view,
                clip_screen_cache=clip_screen_cache,
                indel_reference_resolver=per_variant_indel_resolvers[idx],
                precomputed_locus_span=locus_span,
                has_soft_clips=has_soft_clips,
                precomputed_bounds=precomputed_bounds,
                allele_matches_alt=allele_matches_alt,
                has_sa_tag=has_sa_tag,
                **args,
            )
            if read is not None:
                per_variant_reads[idx].append(read)

    results: list[tuple[Any, ...]] = []
    for idx, ((variant, _v_before, _v_after, _args), reads, pending_clips) in enumerate(
        zip(batch, per_variant_reads, per_variant_pending_clips)
    ):
        evidence = collector.finalize_windowed_variant_reads(variant, reads, pending_clips)
        if per_variant_activity is not None:
            results.append((variant, evidence, per_variant_activity[idx].freeze()))
        else:
            results.append((variant, evidence))
    return results
