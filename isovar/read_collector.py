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

"""Collect, filter, trim, and merge SAM/BAM reads overlapping genomic loci."""

import array
from collections.abc import Iterable, Iterator, Mapping
from itertools import groupby
import logging
import os
from pathlib import Path
from typing import Any
from hashlib import sha256
import json
import weakref

from pyensembl.common import file_fingerprint
from pysam import AlignedSegment, AlignmentFile
from varcode import ContigResolution, Variant

from .default_parameters import (
    USE_SECONDARY_ALIGNMENTS,
    USE_DUPLICATE_READS,
    MIN_READ_MAPPING_QUALITY,
    SOFT_CLIPS,
    USE_READS_WITHOUT_BASE_QUALITIES,
    MERGE_OVERLAPPING_FRAGMENTS,
    INFER_READ_ENDS, TRIM_ADAPTERS, TRIM_POLY_A, READ_END_PROFILE, MATCH_MITOCHONDRION_BY_LENGTH,
    RNA_PATH_READ_COLLECTOR_DEFAULTS, SV_BREAKPOINT_WINDOW, SV_MAX_BREAKPOINT_SHIFT,
)
from .soft_clip_screening import (
    MIN_CLIP_CONSENSUS_BASES,
    MIN_CLIP_RESCUE_BASES,
    PendingSoftClip,
    resolve_soft_clips,
    resolve_soft_clipped_variant_interval,
    screen_terminal_soft_clip,
    select_consensus_soft_clips,
    variant_clip_target_for_variant,
)
from .base_quality import AlleleQualityFootprint
from .dna import reverse_complement_dna
from .locus_read import LocusRead
from .logging import get_logger
from .allele_read import AlleleRead
from .allele_read_helpers import allele_reads_from_locus_reads
from .variant_helpers import LiteralVariantLocus, base0_interval_for_variant, require_literal_variant
from .read_evidence import LocusActivityAccumulator, LocusReadActivity, ReadEvidence
from .read_identity import read_group, source_alignments_from_pysam
from .read_merging import (
    CompactLocusRead,
    base_tokens_from_locus_read,
    locus_read_sort_key,
    merge_locus_read_pair,
    merge_overlapping_locus_reads,
    translate_read_interval,
)
from .chimeric_alignment import sa_entries, source_alignment_paths_from_pysam
from .read_end_inference import (
    ReadEndProfile, ReadEndInferenceCache, ReadSequenceView, infer_read_ends, read_sequence_view_from_alignment,
)
from .read_end_profiles import LibraryCalibration, resolve_read_end_profile
from .contig_resolution import (
    AlignmentContigCache, require_resolved_contig, resolve_reference_contig, variant_reference_name, variant_source_contig,
)
from .parakeet_read_collection import (
    PARAKEET_MIN_BATCH_READS,
    collect_windowed_batch_with_parakeet,
    parakeet_alignment_available,
    resolve_use_parakeet,
)

logger = get_logger(__name__)

_CompactLocusRead = CompactLocusRead
WINDOWED_FETCH_MAX_GAP_BP = 4096
WINDOWED_FETCH_MAX_SPAN_BP = 32768
WINDOWED_FETCH_MAX_BATCH = 64


def _reference_slice_resolver_for_variant(variant, clip_reference=None):
    """Build a lazy per-variant genomic reference slice lookup for MD-less indel normalization.

    Returns a callable ``(base0_start, base0_end) -> str | None`` that resolves
    contiguous ``+``-strand genomic DNA from ``clip_reference`` FASTA or a
    single enclosing exon on ``variant.transcripts`` without crossing introns.
    Nothing is loaded unless an MD-less alignment actually needs left-alignment.
    """
    cache: dict[tuple[int, int], str | None] = {}
    transcripts_loaded = False
    transcripts: tuple[Any, ...] = ()

    def resolve(base0_start: int, base0_end: int) -> str | None:
        nonlocal transcripts_loaded, transcripts
        if base0_start < 0 or base0_end <= base0_start:
            return None
        key = (base0_start, base0_end)
        if key in cache:
            return cache[key]
        expected_len = base0_end - base0_start
        if clip_reference is not None and getattr(clip_reference, "contigs", None) is not None:
            try:
                contig = resolve_reference_contig(
                    clip_reference.contigs, variant_source_contig(variant)
                ).resolved_name
                if contig is not None:
                    sub = clip_reference._fasta_handle().fetch(
                        contig, base0_start, base0_end
                    ).upper()
                    if len(sub) == expected_len:
                        cache[key] = sub
                        return sub
            except Exception:
                pass
        if not transcripts_loaded:
            transcripts_loaded = True
            try:
                transcripts = tuple(getattr(variant, "transcripts", ()) or ())
            except Exception:
                transcripts = ()
        base1_start = base0_start + 1
        base1_end = base0_end
        for transcript in transcripts:
            try:
                exons = getattr(transcript, "exons", None) or ()
                if not exons:
                    continue
                cdna_offset = 0
                for exon in exons:
                    exon_len = exon.end - exon.start + 1
                    if exon.start <= base1_start and base1_end <= exon.end:
                        seq = getattr(transcript, "sequence", None)
                        if not seq:
                            break
                        if getattr(transcript, "strand", "+") == "+":
                            s = cdna_offset + (base1_start - exon.start)
                            sub = seq[s : s + expected_len].upper()
                        else:
                            s = cdna_offset + (exon.end - base1_end)
                            sub = reverse_complement_dna(seq[s : s + expected_len].upper())
                        if len(sub) == expected_len:
                            cache[key] = sub
                            return sub
                        break
                    cdna_offset += exon_len
            except Exception:
                continue
        cache[key] = None
        return None

    return resolve


def _decode_cigar_once(cigartuples, ref_start):
    """Walk CIGAR once per fetched read into gapless blocks, introns, and insertions."""
    blocks = []
    junctions = []
    insertions = {}
    q_pos = 0
    r_pos = ref_start
    for operation, length in cigartuples:
        if operation in (0, 7, 8):
            if length > 0:
                if blocks and blocks[-1][1] == q_pos and blocks[-1][3] == r_pos:
                    prev_qs, _, prev_rs, _ = blocks[-1]
                    blocks[-1] = (prev_qs, q_pos + length, prev_rs, r_pos + length)
                else:
                    blocks.append((q_pos, q_pos + length, r_pos, r_pos + length))
                q_pos += length
                r_pos += length
        elif operation == 1:
            existing = insertions.get(r_pos)
            if existing is None:
                insertions[r_pos] = (q_pos, q_pos + length)
            else:
                insertions[r_pos] = (existing[0], q_pos + length)
            q_pos += length
        elif operation == 2:
            r_pos += length
        elif operation == 3:
            junctions.append((r_pos, r_pos + length))
            r_pos += length
        elif operation == 4:
            q_pos += length
    return tuple(blocks), tuple(junctions), insertions, q_pos


def _junctions_overlap_interval(junctions, base0_start_inclusive, base0_end_exclusive):
    is_insertion = base0_start_inclusive == base0_end_exclusive
    for j_start, j_end in junctions:
        if is_insertion:
            if j_start <= base0_start_inclusive <= j_end:
                return True
        elif base0_start_inclusive < j_end and base0_end_exclusive > j_start:
            return True
    return False


def _scan_cigar_for_locus(cigartuples, ref_start, base0_start_inclusive, base0_end_exclusive):
    """Walk CIGAR once to compute skip overlap, gapless blocks, splices, insertions, and locus span.

    Returns ``None`` if ``cigartuples`` overlaps an intron skip (``N``) at the
    target interval; otherwise returns ``(blocks, splice_junctions, ins_start,
    ins_end, query_length, locus_span)`` where ``locus_span`` is
    ``(q_start, q_end, missing_anchor)``.
    """
    blocks = []
    junctions = []
    q_pos = 0
    r_pos = ref_start
    is_insertion_locus = base0_start_inclusive == base0_end_exclusive
    ins_start = None
    ins_end = None
    # Keep the active contiguous block in scalars so minimap2 ``--eqx`` (=/X)
    # alignments never reallocate a 4-tuple on every mismatch op (#1103).
    has_block = False
    cur_qs = 0
    cur_qe = 0
    cur_rs = 0
    cur_re = 0

    for operation, length in cigartuples:
        if operation == 0 or operation == 7 or operation == 8:
            if length > 0:
                if has_block and cur_qe == q_pos and cur_re == r_pos:
                    cur_qe = q_pos + length
                    cur_re = r_pos + length
                else:
                    if has_block:
                        blocks.append((cur_qs, cur_qe, cur_rs, cur_re))
                    cur_qs = q_pos
                    cur_qe = q_pos + length
                    cur_rs = r_pos
                    cur_re = r_pos + length
                    has_block = True
                q_pos += length
                r_pos += length
        elif operation == 1:
            if is_insertion_locus and r_pos == base0_start_inclusive:
                if ins_start is None:
                    ins_start = q_pos
                ins_end = q_pos + length
            q_pos += length
        elif operation == 2:
            r_pos += length
        elif operation == 3:
            r_end = r_pos + length
            if (is_insertion_locus and r_pos <= base0_start_inclusive <= r_end) or (
                not is_insertion_locus
                and base0_start_inclusive < r_end
                and base0_end_exclusive > r_pos
            ):
                return None
            junctions.append((r_pos, r_end))
            r_pos = r_end
        elif operation == 4:
            q_pos += length

    if has_block:
        blocks.append((cur_qs, cur_qe, cur_rs, cur_re))

    blocks_tuple = tuple(blocks)
    locus_span = resolve_locus_query_span(
        blocks_tuple,
        base0_start_inclusive,
        base0_end_exclusive,
        ins_start=ins_start,
        ins_end=ins_end,
    )
    return blocks_tuple, tuple(junctions), ins_start, ins_end, q_pos, locus_span


def resolve_locus_query_span(
    reference_blocks,
    base0_start_inclusive,
    base0_end_exclusive,
    *,
    ins_start=None,
    ins_end=None,
):
    """Map ``[base0_start_inclusive, base0_end_exclusive)`` to ``(q_start, q_end, missing_anchor)``."""
    reference_interval_size = base0_end_exclusive - base0_start_inclusive
    if reference_interval_size == 0:
        if ins_start is not None:
            return ins_start, ins_end, False
        before = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
        after = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
        if before is not None and after == before + 1:
            return after, after, False
        return None, None, False

    start_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
    if start_pos is not None:
        q_start = start_pos
    else:
        prev_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
        if prev_pos is None:
            return None, None, True
        q_start = prev_pos + 1

    end_pos = _query_pos_from_blocks(reference_blocks, base0_end_exclusive)
    if end_pos is not None:
        q_end = end_pos
    else:
        prev_end = _query_pos_from_blocks(reference_blocks, base0_end_exclusive - 1)
        if prev_end is None:
            return None, None, True
        q_end = prev_end + 1
    return q_start, q_end, False


def _query_pos_from_blocks(reference_blocks, ref_pos):
    """Map a 0-based reference coordinate to a query index using sorted gapless blocks."""
    n = len(reference_blocks)
    if n <= 4:
        for q_start, _q_end, r_start, r_end in reference_blocks:
            if r_start <= ref_pos < r_end:
                return q_start + (ref_pos - r_start)
            if ref_pos < r_start:
                return None
        return None
    lo = 0
    hi = n - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        q_start, _q_end, r_start, r_end = reference_blocks[mid]
        if ref_pos < r_start:
            hi = mid - 1
        elif ref_pos >= r_end:
            lo = mid + 1
        else:
            return q_start + (ref_pos - r_start)
    return None


def _first_overlapping_block_index(reference_blocks, retained_start):
    """Return the index of the first sorted block with ``q_end > retained_start``."""
    lo = 0
    hi = len(reference_blocks)
    while lo < hi:
        mid = (lo + hi) // 2
        if reference_blocks[mid][1] <= retained_start:
            lo = mid + 1
        else:
            hi = mid
    return lo


def _slice_reference_blocks(reference_blocks, retained_start, retained_end):
    """Clip and rebase gapless ``(q_start, q_end, r_start, r_end)`` blocks to a slice."""
    n = len(reference_blocks)
    if n == 0 or retained_start >= retained_end:
        return ()
    if retained_start == 0 and retained_end >= reference_blocks[-1][1]:
        return reference_blocks if isinstance(reference_blocks, tuple) else tuple(reference_blocks)
    if retained_end <= reference_blocks[0][0] or retained_start >= reference_blocks[-1][1]:
        return ()
    start_idx = _first_overlapping_block_index(reference_blocks, retained_start) if n > 8 else 0
    sliced = []
    append = sliced.append
    for idx in range(start_idx, n):
        q_start, q_end, r_start, r_end = reference_blocks[idx]
        if q_start >= retained_end:
            break
        if q_end <= retained_start:
            continue
        overlap_start = q_start if q_start >= retained_start else retained_start
        overlap_end = q_end if q_end <= retained_end else retained_end
        if overlap_start < overlap_end:
            delta = overlap_start - q_start
            length = overlap_end - overlap_start
            append((
                overlap_start - retained_start,
                overlap_end - retained_start,
                r_start + delta,
                r_start + delta + length,
            ))
    return tuple(sliced)


def _truncate_reference_blocks_keep_coords(reference_blocks, min_q, max_q):
    """Clip ``(q_start, q_end, r_start, r_end)`` blocks to ``[min_q, max_q)`` without rebasing."""
    n = len(reference_blocks)
    if n == 0 or min_q >= max_q:
        return ()
    if min_q <= reference_blocks[0][0] and max_q >= reference_blocks[-1][1]:
        return reference_blocks if isinstance(reference_blocks, tuple) else tuple(reference_blocks)
    if max_q <= reference_blocks[0][0] or min_q >= reference_blocks[-1][1]:
        return ()
    start_idx = _first_overlapping_block_index(reference_blocks, min_q) if n > 8 else 0
    truncated = []
    append = truncated.append
    for idx in range(start_idx, n):
        q_start, q_end, r_start, r_end = reference_blocks[idx]
        if q_start >= max_q:
            break
        if q_end <= min_q:
            continue
        overlap_start = q_start if q_start >= min_q else min_q
        overlap_end = q_end if q_end <= max_q else max_q
        if overlap_start < overlap_end:
            delta = overlap_start - q_start
            length = overlap_end - overlap_start
            append((
                overlap_start,
                overlap_end,
                r_start + delta,
                r_start + delta + length,
            ))
    return tuple(truncated)


def _prune_junctions_to_blocks(splice_junctions, reference_blocks):
    """Retain only splice junctions flanked by surviving reference blocks."""
    if not splice_junctions or len(reference_blocks) < 2:
        return ()
    r_lo = reference_blocks[0][2]
    r_hi = reference_blocks[-1][3]
    return tuple(j for j in splice_junctions if r_lo < j[0] and j[1] < r_hi)


_MIN_SPLICE_CLIP_SEED_MATCH = 6
_MAX_SPLICE_CLIP_OVERALIGN = 2
_MAX_SPLICE_CLIP_ERROR_RATE = 0.1


class _LazyClipTarget:
    """Defer PyEnsembl transcript/cDNA lookup until a read actually has a terminal soft clip (#1024)."""

    __slots__ = ("_fn", "_variant", "_computed", "_value")

    def __init__(self, fn, variant):
        self._fn = fn
        self._variant = variant
        self._computed = False
        self._value = None

    def get(self):
        if not self._computed:
            self._value = self._fn(self._variant)
            self._computed = True
        return self._value


def _resolve_clip_target(target):
    """Unwrap a lazy clip target on demand, passing through concrete values unchanged."""
    if isinstance(target, _LazyClipTarget):
        return target.get()
    return target


def _annotated_splice_clip_targets_for_variant(variant):
    """Extract adjacent annotated exon sequences at boundaries of exons enclosing ``variant``.

    Returns ``(left_targets, right_targets)`` or ``None`` if no annotated
    splice boundary targets are available.

    - ``left_targets`` maps enclosing-exon 0-based inclusive start ``boundary_0``
      to a tuple of ``(adj_end_0, adj_seq_genomic_plus)``.
    - ``right_targets`` maps enclosing-exon 0-based exclusive end ``boundary_0``
      to a tuple of ``(adj_start_0, adj_seq_genomic_plus)``.
    """
    try:
        transcripts = getattr(variant, "transcripts", None)
    except Exception:
        return None
    if not transcripts:
        return None
    try:
        g_start, g_end = base0_interval_for_variant(variant)
    except Exception:
        return None

    left_targets: dict[int, set[tuple[int, str]]] = {}
    right_targets: dict[int, set[tuple[int, str]]] = {}
    for transcript in transcripts:
        exons = getattr(transcript, "exons", None)
        try:
            t_seq = getattr(transcript, "sequence", None)
        except ValueError:
            continue
        strand = getattr(transcript, "strand", None)
        if not exons or not t_seq or strand not in ("+", "-"):
            continue
        offset = 0
        for idx, exon in enumerate(exons):
            ex_start_0 = exon.start - 1
            ex_end_0 = exon.end
            ex_len = ex_end_0 - ex_start_0
            if ex_start_0 <= g_start and g_end <= ex_end_0:
                # Right genomic splice boundary (0-based exclusive ex_end_0).
                if strand == "+" and idx + 1 < len(exons):
                    adj = exons[idx + 1]
                    adj_len = adj.end - adj.start + 1
                    adj_seq = t_seq[offset + ex_len : offset + ex_len + adj_len]
                    if adj.start - 1 > ex_end_0 and len(adj_seq) >= _MIN_SPLICE_CLIP_SEED_MATCH:
                        right_targets.setdefault(ex_end_0, set()).add((adj.start - 1, adj_seq.upper()))
                elif strand == "-" and idx > 0:
                    adj = exons[idx - 1]
                    adj_len = adj.end - adj.start + 1
                    adj_tx_seq = t_seq[max(0, offset - adj_len) : offset]
                    if adj.start - 1 > ex_end_0 and len(adj_tx_seq) >= _MIN_SPLICE_CLIP_SEED_MATCH:
                        right_targets.setdefault(ex_end_0, set()).add(
                            (adj.start - 1, reverse_complement_dna(adj_tx_seq.upper()))
                        )
                # Left genomic splice boundary (0-based inclusive ex_start_0).
                if strand == "+" and idx > 0:
                    adj = exons[idx - 1]
                    adj_len = adj.end - adj.start + 1
                    adj_seq = t_seq[max(0, offset - adj_len) : offset]
                    if adj.end < ex_start_0 and len(adj_seq) >= _MIN_SPLICE_CLIP_SEED_MATCH:
                        left_targets.setdefault(ex_start_0, set()).add((adj.end, adj_seq.upper()))
                elif strand == "-" and idx + 1 < len(exons):
                    adj = exons[idx + 1]
                    adj_len = adj.end - adj.start + 1
                    adj_tx_seq = t_seq[offset + ex_len : offset + ex_len + adj_len]
                    if adj.end < ex_start_0 and len(adj_tx_seq) >= _MIN_SPLICE_CLIP_SEED_MATCH:
                        left_targets.setdefault(ex_start_0, set()).add(
                            (adj.end, reverse_complement_dna(adj_tx_seq.upper()))
                        )
                break
            offset += ex_len

    if not left_targets and not right_targets:
        return None
    return (
        {k: tuple(sorted(v)) for k, v in left_targets.items()},
        {k: tuple(sorted(v)) for k, v in right_targets.items()},
    )


def _match_splice_clip_right(clip, target_seq):
    """Return rescued prefix length (>= seed) of ``clip`` matching ``target_seq``, or 0."""
    limit = min(len(clip), len(target_seq))
    if limit < _MIN_SPLICE_CLIP_SEED_MATCH:
        return 0
    if clip[:_MIN_SPLICE_CLIP_SEED_MATCH] != target_seq[:_MIN_SPLICE_CLIP_SEED_MATCH]:
        return 0
    best_len = _MIN_SPLICE_CLIP_SEED_MATCH
    mismatches = 0
    prev_mismatch = -_MIN_SPLICE_CLIP_SEED_MATCH
    for idx in range(_MIN_SPLICE_CLIP_SEED_MATCH, limit):
        if clip[idx] == target_seq[idx]:
            if mismatches / (idx + 1) <= _MAX_SPLICE_CLIP_ERROR_RATE:
                best_len = idx + 1
        else:
            mismatches += 1
            if idx - prev_mismatch < _MIN_SPLICE_CLIP_SEED_MATCH:
                break
            if mismatches / (idx + 1) > _MAX_SPLICE_CLIP_ERROR_RATE:
                break
            prev_mismatch = idx
    return best_len


def _match_splice_clip_left(clip, target_seq):
    """Return rescued suffix length (>= seed) of ``clip`` matching ``target_seq``, or 0."""
    limit = min(len(clip), len(target_seq))
    if limit < _MIN_SPLICE_CLIP_SEED_MATCH:
        return 0
    if clip[-_MIN_SPLICE_CLIP_SEED_MATCH:] != target_seq[-_MIN_SPLICE_CLIP_SEED_MATCH:]:
        return 0
    best_len = _MIN_SPLICE_CLIP_SEED_MATCH
    mismatches = 0
    prev_mismatch = -_MIN_SPLICE_CLIP_SEED_MATCH
    for step in range(_MIN_SPLICE_CLIP_SEED_MATCH, limit):
        if clip[-1 - step] == target_seq[-1 - step]:
            if mismatches / (step + 1) <= _MAX_SPLICE_CLIP_ERROR_RATE:
                best_len = step + 1
        else:
            mismatches += 1
            if step - prev_mismatch < _MIN_SPLICE_CLIP_SEED_MATCH:
                break
            if mismatches / (step + 1) > _MAX_SPLICE_CLIP_ERROR_RATE:
                break
            prev_mismatch = step
    return best_len


def _rescue_splice_clips(
    sequence,
    reference_blocks,
    splice_junctions,
    retained_start,
    retained_end,
    view_start,
    view_end,
    query_alignment_start,
    query_alignment_end,
    query_interval,
    splice_clip_targets,
):
    """Rescue splice-verified terminal soft clips against adjacent annotated exons.

    Never fabricates bases: only extends ``retained_start``/``retained_end`` into
    already-sequenced read bases that match the adjacent annotated exon across
    the splice junction, attaching the corresponding genomic coordinates and
    splice junction.
    """
    if not splice_clip_targets or not reference_blocks:
        return retained_start, retained_end, reference_blocks, splice_junctions, None, None

    left_targets, right_targets = splice_clip_targets
    blocks = list(reference_blocks)
    junctions = list(splice_junctions)
    left_rescue = None
    right_rescue = None

    # Right soft clip rescue
    if (
        right_targets
        and retained_end < view_end
        and retained_end == query_alignment_end
    ):
        last_qs, last_qe, last_rs, last_re = blocks[-1]
        if last_qe == query_alignment_end:
            best = None
            tied = False
            for overalign in range(_MAX_SPLICE_CLIP_OVERALIGN + 1):
                boundary_0 = last_re - overalign
                if boundary_0 <= last_rs:
                    break
                if query_interval is not None and last_qe - overalign < query_interval[1]:
                    break
                candidates = right_targets.get(boundary_0)
                if not candidates:
                    continue
                clip_upper = sequence[last_qe:view_end].upper()
                over_upper = sequence[last_qe - overalign : last_qe].upper() if overalign else ""
                for adj_start_0, adj_seq in candidates:
                    if overalign and adj_seq[:overalign] != over_upper:
                        continue
                    matched = _match_splice_clip_right(clip_upper, adj_seq[overalign:])
                    if matched <= 0:
                        continue
                    cand = (matched, -overalign, boundary_0, adj_start_0, overalign)
                    if best is None or cand[:2] > best[:2]:
                        best = cand
                        tied = False
                    elif cand[:2] == best[:2] and (boundary_0, adj_start_0) != (best[2], best[3]):
                        tied = True
            if best is not None and not tied:
                matched, _neg_d, boundary_0, adj_start_0, overalign = best
                if overalign:
                    blocks[-1] = (last_qs, last_qe - overalign, last_rs, boundary_0)
                rescued_qs = last_qe - overalign
                rescued_qe = last_qe + matched
                rescued_rs = adj_start_0
                rescued_re = adj_start_0 + overalign + matched
                blocks.append((rescued_qs, rescued_qe, rescued_rs, rescued_re))
                junction = (boundary_0, adj_start_0)
                if junction not in junctions:
                    junctions.append(junction)
                retained_end = rescued_qe
                right_rescue = (rescued_qs, rescued_qe, rescued_rs, rescued_re)

    # Left soft clip rescue
    if (
        left_targets
        and retained_start > view_start
        and retained_start == query_alignment_start
    ):
        first_qs, first_qe, first_rs, first_re = blocks[0]
        if first_qs == query_alignment_start:
            best = None
            tied = False
            for overalign in range(_MAX_SPLICE_CLIP_OVERALIGN + 1):
                boundary_0 = first_rs + overalign
                if boundary_0 >= first_re:
                    break
                if query_interval is not None and first_qs + overalign > query_interval[0]:
                    break
                candidates = left_targets.get(boundary_0)
                if not candidates:
                    continue
                clip_upper = sequence[view_start:first_qs].upper()
                over_upper = sequence[first_qs : first_qs + overalign].upper() if overalign else ""
                for adj_end_0, adj_seq in candidates:
                    if overalign and adj_seq[-overalign:] != over_upper:
                        continue
                    target_slice = adj_seq[:-overalign] if overalign else adj_seq
                    matched = _match_splice_clip_left(clip_upper, target_slice)
                    if matched <= 0:
                        continue
                    cand = (matched, -overalign, boundary_0, adj_end_0, overalign)
                    if best is None or cand[:2] > best[:2]:
                        best = cand
                        tied = False
                    elif cand[:2] == best[:2] and (boundary_0, adj_end_0) != (best[2], best[3]):
                        tied = True
            if best is not None and not tied:
                matched, _neg_d, boundary_0, adj_end_0, overalign = best
                if overalign:
                    blocks[0] = (first_qs + overalign, first_qe, boundary_0, first_re)
                rescued_qs = first_qs - matched
                rescued_qe = first_qs + overalign
                rescued_re = adj_end_0
                rescued_rs = adj_end_0 - overalign - matched
                blocks.insert(0, (rescued_qs, rescued_qe, rescued_rs, rescued_re))
                junction = (adj_end_0, boundary_0)
                if junction not in junctions:
                    junctions.append(junction)
                retained_start = rescued_qs
                left_rescue = (rescued_qs, rescued_qe, rescued_rs, rescued_re)

    if left_rescue is None and right_rescue is None:
        return retained_start, retained_end, reference_blocks, splice_junctions, None, None
    junctions.sort()
    return retained_start, retained_end, tuple(blocks), tuple(junctions), left_rescue, right_rescue


class ReadCollector:
    """
    ReadCollector holds options related to extracting reads from SAM/BAM alignment files
    and provides methods for different ways to create LocusRead objects.
    """

    def __init__(
        self,
        use_secondary_alignments=USE_SECONDARY_ALIGNMENTS,
        use_duplicate_reads=USE_DUPLICATE_READS,
        min_mapping_quality=MIN_READ_MAPPING_QUALITY,
        merge_overlapping_fragments=MERGE_OVERLAPPING_FRAGMENTS,
        use_reads_without_base_qualities=USE_READS_WITHOUT_BASE_QUALITIES,
        infer_read_ends=INFER_READ_ENDS,
        read_end_profile=READ_END_PROFILE,
        trim_adapters=TRIM_ADAPTERS,
        trim_poly_a=TRIM_POLY_A,
        read_filter=None,
        match_mitochondrion_by_length=MATCH_MITOCHONDRION_BY_LENGTH,
        soft_clips=SOFT_CLIPS,
        clip_reference=None,
        use_parakeet="auto",
    ):
        """
        Parameters
        ----------
        use_secondary_alignments : bool
            Use a read even when it's not the primary alignment at a locus

        use_duplicate_reads : bool
            Use a read even if it's been marked as a duplicate

        min_mapping_quality : int
            Minimum MAPQ (mapping quality) to use a read

        soft_clips : {"auto", "none", "raw"}, optional
            How to handle terminal soft-clipped bases: ``"auto"`` (default)
            uses biological/mutational soft clips (ALT-matched large indels and
            complex variants, annotated splice junctions, SV breakpoints/exons,
            and >=2-fragment consensus flanks) while dropping singleton junk
            and short (<6 bp) terminal overhangs; ``"none"`` uses strictly
            aligned bases only; ``"raw"`` keeps terminal soft clips without
            consensus/length/low-Q gating (still respecting ``trim_adapters``
            and ``trim_poly_a`` when enabled).

        merge_overlapping_fragments : bool
            Merge overlapping paired-end reads from the same fragment into one
            fragment-level sequence while preserving the raw alignment count in
            `source_read_count`.

        use_reads_without_base_qualities : bool
            Retain sequence/alignment evidence when QUAL is absent. Unknown
            qualities remain None, never inferred from MAPQ. Disagreeing mates
            cannot be quality-resolved when either base has unknown quality.

        clip_reference : ClipReference, optional
            Independently searched reference for the nominated clips.
        infer_read_ends : bool
            Attach original-query adapter/poly-A/T candidates on each read's
            ``ReadSequenceView``. Supplying ``read_end_profile`` or
            ``clip_reference`` also enables sequence views.

        read_end_profile : ReadEndProfile, mapping of RG to ReadEndProfile, ``"auto"``, or None
            Explicit kit configuration (optionally per read group), or
            ``"auto"`` for bounded held-out adapter inference from the
            alignment file. Missing groups remain unknown; no kit is guessed
            from the instrument.

        trim_adapters : bool
            Strip known Illumina/ONT adapters from soft-clipped read ends
            (default True). When ``read_end_profile`` is supplied, also applies
            explicit kit-specific and internal motif rules.

        trim_poly_a : bool
            Strip terminal poly-A/T homopolymer tails from soft-clipped read
            ends (default True). Original alignments and aligned bases are
            never modified.

        match_mitochondrion_by_length : bool
            Under GRCh37, match a BAM's ``chrM``/``M`` of 16,569 bp to ``MT``:
            by length it is the rCRS, as in GENCODE's GRCh37. Off by default,
            so mitochondrial contigs match by name alone and an ``MT`` variant
            never reads an hg19 ``chrM``. Needs the BAM header's lengths.

        read_filter : callable or None
            Optional predicate on each eligible original pysam record. Return
            True to keep it. Used by both small-variant and SV reconstruction,
            before merging or segment building. No platform tags are decoded
            unless the predicate requests them. Missing-tag policy belongs to
            the caller; exceptions propagate rather than silently losing reads.

        use_parakeet : bool or {"auto"}, optional
            Optional Parakeet-compiled columnar acceleration policy (#1088).
            ``"auto"`` (default) uses compiled ``parakeet.alignment`` kernels on
            large fetched alignment windows when ``parakeet>=2.3`` is installed;
            ``True`` forces compiled Parakeet kernels on ``pysam.AlignedSegment``
            batches (raising ``ImportError`` if ``parakeet>=2.3`` is unavailable);
            ``False`` always executes the pure-Python path.
        """
        self.use_secondary_alignments = use_secondary_alignments
        self.use_duplicate_reads = use_duplicate_reads
        self.min_mapping_quality = min_mapping_quality
        self.soft_clips = resolve_soft_clips(
            soft_clips=soft_clips,
            default=SOFT_CLIPS,
        )
        self.merge_overlapping_fragments = merge_overlapping_fragments
        self.use_reads_without_base_qualities = use_reads_without_base_qualities
        self.use_parakeet = resolve_use_parakeet(use_parakeet)
        if read_end_profile is not None and read_end_profile != "auto":
            if isinstance(read_end_profile, (str, bytes)):
                raise ValueError(
                    f"Unsupported read_end_profile {read_end_profile!r}; expected None, "
                    "'auto', a ReadEndProfile, or a mapping of read groups to ReadEndProfile"
                )
            profiles = read_end_profile.values() if isinstance(read_end_profile, Mapping) else (read_end_profile,)
            if any(not isinstance(profile, ReadEndProfile) for profile in profiles):
                raise TypeError("read_end_profile must contain ReadEndProfile objects")
        self.clip_reference = clip_reference
        self.infer_read_ends = bool(infer_read_ends)
        self.read_end_profile = read_end_profile
        self.trim_adapters = bool(trim_adapters)
        self.trim_poly_a = bool(trim_poly_a)
        if read_filter is not None and not callable(read_filter):
            raise TypeError("read_filter must be callable or None")
        self.read_filter = read_filter
        self.match_mitochondrion_by_length = bool(match_mitochondrion_by_length)
        self.adapter_inference_report = None
        self._contig_cache = AlignmentContigCache(mitochondrion_by_length=self.match_mitochondrion_by_length)
        self._read_end_cache = ReadEndInferenceCache()
        self._auto_profile_cache: dict[Any, ReadCollector] = {}
        self._auto_profile_handle_cache: weakref.WeakKeyDictionary[Any, ReadCollector] = (
            weakref.WeakKeyDictionary()
        )

    def __getstate__(self):
        state = dict(self.__dict__)
        state["_auto_profile_cache"] = {}
        state["_auto_profile_handle_cache"] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        if "_auto_profile_cache" not in self.__dict__:
            self._auto_profile_cache = {}
        if self.__dict__.get("_auto_profile_handle_cache") is None:
            self._auto_profile_handle_cache = weakref.WeakKeyDictionary()
        if "adapter_inference_report" not in self.__dict__:
            self.adapter_inference_report = None
        if "use_parakeet" not in self.__dict__:
            self.use_parakeet = "auto"

    def resolve_for_alignment(
        self,
        alignment_file,
        *,
        reference_filename=None,
    ) -> "ReadCollector":
        """Resolve ``read_end_profile="auto"`` against ``alignment_file`` once.

        Returns ``self`` unchanged when ``read_end_profile != "auto"``.
        When ``read_end_profile == "auto"``, runs bounded held-out adapter
        inference on ``alignment_file`` (cached per alignment identity on this
        collector) and returns a concrete :class:`ReadCollector` with
        ``read_end_profile`` set to the inferred profile and
        ``adapter_inference_report`` populated.
        """
        if self.read_end_profile != "auto":
            return self
        path_cache_key: Any = None
        use_handle_cache = False
        if isinstance(alignment_file, (str, os.PathLike)):
            abs_path = os.path.abspath(os.fspath(alignment_file))
            try:
                fp = json.dumps(file_fingerprint(abs_path), sort_keys=True)
            except OSError:
                fp = None
            ref_key = None if reference_filename is None else os.path.abspath(os.fspath(reference_filename))
            path_cache_key = ("path", abs_path, fp, ref_key)
            cached = self._auto_profile_cache.get(path_cache_key)
            if cached is not None:
                return cached
        else:
            try:
                cached = self._auto_profile_handle_cache.get(alignment_file)
                use_handle_cache = True
            except TypeError:
                cached = None
                raw_name = getattr(alignment_file, "filename", None)
                if isinstance(raw_name, bytes):
                    raw_name = raw_name.decode("utf-8", errors="replace")
                if raw_name:
                    abs_path = os.path.abspath(raw_name)
                    try:
                        fp = json.dumps(file_fingerprint(abs_path), sort_keys=True)
                    except OSError:
                        fp = None
                    ref_key = (
                        None
                        if reference_filename is None
                        else os.path.abspath(os.fspath(reference_filename))
                    )
                    path_cache_key = ("handle_path", abs_path, fp, ref_key)
                    cached = self._auto_profile_cache.get(path_cache_key)
            if cached is not None:
                return cached
        from .adapter_profile_inference import infer_adapter_profiles_from_alignment

        report = infer_adapter_profiles_from_alignment(
            alignment_file,
            reference_filename=reference_filename,
        )
        resolved = type(self)(
            use_secondary_alignments=self.use_secondary_alignments,
            use_duplicate_reads=self.use_duplicate_reads,
            min_mapping_quality=self.min_mapping_quality,
            merge_overlapping_fragments=self.merge_overlapping_fragments,
            use_reads_without_base_qualities=self.use_reads_without_base_qualities,
            infer_read_ends=self.infer_read_ends,
            read_end_profile=report.read_end_profile,
            trim_adapters=self.trim_adapters,
            trim_poly_a=self.trim_poly_a,
            read_filter=self.read_filter,
            match_mitochondrion_by_length=self.match_mitochondrion_by_length,
            soft_clips=self.soft_clips,
            clip_reference=self.clip_reference,
            use_parakeet=self.use_parakeet,
        )
        resolved.adapter_inference_report = report
        if use_handle_cache:
            try:
                self._auto_profile_handle_cache[alignment_file] = resolved
            except TypeError:
                pass
        elif path_cache_key is not None:
            if len(self._auto_profile_cache) >= 16:
                self._auto_profile_cache.clear()
            self._auto_profile_cache[path_cache_key] = resolved
        return resolved

    @classmethod
    def for_rna_paths(cls, parameters: Mapping[str, Any] | None = None, *,
                      files: Mapping[str, Path] | None = None) -> "ReadCollector":
        """Build the common original-RNA path policy with explicit overrides.

        Retain secondary placements, MAPQ-zero reads and missing qualities for
        competitive attribution. Exclude duplicate records and soft-clipped
        bases by default. These defaults apply to literal-allele, antigen-isoform
        and viral path reconstruction, independently of small-variant defaults.
        Profile definitions use the same loader as :meth:`from_dict`.
        """
        settings = dict(RNA_PATH_READ_COLLECTOR_DEFAULTS)
        settings.update(parameters or {})
        return cls.from_dict(settings, files=files)

    @classmethod
    def from_dict(cls, parameters: Mapping[str, Any], *, files: Mapping[str, Path] | None = None) -> "ReadCollector":
        """Build from ordinary CLI/manifest settings without mutating them.

        Read-end profiles may be typed objects, inline JSON definitions (including
        the explicit ``read_groups`` wrapper), or ``{file_id: ID}`` pointing into
        the caller's verified file registry. Referenced FASTA is checksum-checked
        by the same profile loader used by the command-line interface.
        """
        settings = dict(parameters)
        if 'read_end_profile' in settings:
            settings['read_end_profile'] = resolve_read_end_profile(settings['read_end_profile'], files or {})
        return cls(**settings)

    def _filter_and_extract_alignment(self, read):
        """Run alignment filters once and return ``(reason, sequence, qualities)``."""
        if (
            type(self).alignment_filter_reason is not ReadCollector.alignment_filter_reason
            or "alignment_filter_reason" in self.__dict__
        ):
            reason = self.alignment_filter_reason(read)
            if reason is not None:
                return reason, None, None
            return None, read.query_sequence, read.query_qualities
        if read.is_unmapped:
            return "unmapped", None, None
        if read.is_qcfail:
            return "qc_fail", None, None
        if read.is_duplicate and not self.use_duplicate_reads:
            return "duplicate", None, None
        if read.is_secondary and not self.use_secondary_alignments:
            return "secondary", None, None
        if read.query_name is None:
            return "name_unavailable", None, None
        mapq = read.mapping_quality
        if (mapq is None and self.min_mapping_quality > 0) or (
                mapq is not None and mapq < self.min_mapping_quality):
            return "mapping_quality", None, None
        sequence = read.query_sequence
        if not sequence:
            return "sequence_unavailable", None, None
        qualities = read.query_qualities
        if qualities is None:
            if not self.use_reads_without_base_qualities:
                return "qualities_unavailable", None, None
        elif len(qualities) != len(sequence):
            return "qualities_length_mismatch", None, None
        if self.read_filter is not None and not self.read_filter(read):
            return "read_filter", None, None
        return None, sequence, qualities

    def alignment_filter_reason(self, read):
        """Return a rejection reason, or None, for one original SAM record.

        MAPQ is compared numerically, so STAR's 255 for unique mappings
        passes. Metadata reports 255 as unavailable, never Q255.
        Unknown QUAL remains optional on every platform.
        """
        if read.is_unmapped:
            return "unmapped"
        if read.is_qcfail:
            return "qc_fail"
        if read.is_duplicate and not self.use_duplicate_reads:
            return "duplicate"
        if read.is_secondary and not self.use_secondary_alignments:
            return "secondary"
        if read.query_name is None:
            return "name_unavailable"
        mapq = read.mapping_quality
        if (mapq is None and self.min_mapping_quality > 0) or (
                mapq is not None and mapq < self.min_mapping_quality):
            return "mapping_quality"
        sequence = read.query_sequence
        if not sequence:
            return "sequence_unavailable"
        qualities = read.query_qualities
        if qualities is None:
            if not self.use_reads_without_base_qualities:
                return "qualities_unavailable"
        elif len(qualities) != len(sequence):
            return "qualities_length_mismatch"
        if self.read_filter is not None and not self.read_filter(read):
            return "read_filter"
        return None

    @property
    def sequence_views_enabled(self) -> bool:
        """Whether full ReadSequenceView annotation or explicit profile/reference rules are active."""
        return bool(
            self.infer_read_ends
            or self.read_end_profile is not None
            or self.clip_reference is not None
        )

    @property
    def read_end_profile_fingerprint(self):
        """Fingerprint of the read-end profile(s): a hash, a hash per read group, ``"auto"``, or None."""
        profile = self.read_end_profile
        if profile is None or profile == "auto":
            return profile
        if isinstance(profile, Mapping):
            return {group: value.fingerprint for group, value in sorted(profile.items())}
        return profile.fingerprint

    @property
    def sequence_policy_fingerprint(self) -> str:
        """Identify derived sequence eligibility, independently of read filtering."""
        extra = {} if self.clip_reference is None else {"clip_reference": self.clip_reference.identity}
        return sha256(json.dumps(dict(**extra, profiles=self.read_end_profile_fingerprint, annotation=self.sequence_views_enabled,
                                      trim_adapters=self.trim_adapters, trim_poly_a=self.trim_poly_a),
                                 sort_keys=True).encode()).hexdigest()

    def collection_parameters(self) -> dict:
        """Every setting which can change the collected evidence, JSON-ready.

        Recorded beside results so a reader can tell which read policy produced
        them.
        """
        parameters = dict(
            min_mapping_quality=self.min_mapping_quality,
            use_duplicate_reads=self.use_duplicate_reads,
            use_secondary_alignments=self.use_secondary_alignments,
            soft_clips=self.soft_clips,
            use_reads_without_base_qualities=self.use_reads_without_base_qualities,
            merge_overlapping_fragments=self.merge_overlapping_fragments,
            infer_read_ends=self.infer_read_ends,
            trim_adapters=self.trim_adapters,
            trim_poly_a=self.trim_poly_a,
            read_end_profile_sha256=self.read_end_profile_fingerprint,
            custom_read_filter=self.read_filter is not None)
        if self.clip_reference is not None:
            parameters["clip_reference"] = self.clip_reference.identity
        if self.match_mitochondrion_by_length:
            # Recorded only when set, so existing results and their provenance are unchanged.
            parameters["match_mitochondrion_by_length"] = True
        return parameters

    def uses_builtin_raw_clip_screening(self, read=None) -> bool:
        """Whether ``soft_clips='raw'`` should apply built-in clip screening for ``read``.

        Active when trimming is enabled and either no explicit ``read_end_profile``
        was supplied or ``read_end_profile='auto'`` resolved to an empty/unknown
        profile for this read's read group (#1041). Explicit caller-supplied
        profiles remain authoritative for their mate/read-group rules.
        """
        if not (self.trim_adapters or self.trim_poly_a):
            return False
        if self.read_end_profile is None:
            return True
        if self.adapter_inference_report is None:
            return False
        if read is None:
            return True
        profile = self.profile_for_read_group(read_group(read))
        return profile is None or not profile.adapters

    def calibration_for_read(self, read) -> LibraryCalibration | None:
        """Return the empirical :class:`LibraryCalibration` for ``read`` if available."""
        if self.read_end_profile is None or self.read_end_profile == "auto":
            return None
        profile = self.profile_for_read_group(read_group(read))
        return None if profile is None else profile.calibration

    def calibrations_by_read_group(
        self,
    ) -> tuple[dict[str, LibraryCalibration], LibraryCalibration | None]:
        """Return ``(per_rg_calibrations, default_calibration)`` resolved on this collector.

        Per-read-group mappings are populated when ``read_end_profile`` is a
        per-read-group dict (such as from ``read_end_profile='auto'`` on a
        multi-RG or hybrid short+long library). Falls back to ``({}, None)``
        when no calibration has been resolved.
        """
        profile = self.read_end_profile
        if profile is None or profile == "auto":
            return {}, None
        if isinstance(profile, Mapping):
            by_rg = {
                rg: rg_prof.calibration
                for rg, rg_prof in profile.items()
                if rg_prof is not None and rg_prof.calibration is not None
            }
            report = self.adapter_inference_report
            default_cal = None if report is None else report.calibration
            return by_rg, default_cal
        return {}, profile.calibration

    def _extra_adapter_sequences(self, pysam_aligned_segment) -> tuple[str, ...]:
        if self.read_end_profile is None:
            return ()
        profile = self.profile_for_read_group(read_group(pysam_aligned_segment))
        if profile is None or not profile.adapters:
            return ()
        return tuple(adapter.sequence for adapter in profile.adapters if adapter.sequence)

    def screened_query_bounds(
        self,
        read,
        min_base_quality=None,
        *,
        trim_adapters=None,
        trim_poly_a=None,
        trim_low_quality=None,
    ):
        """Return half-open original query bounds after screening both soft clips."""
        sequence = read.query_sequence
        if not sequence:
            return 0, 0
        start, end = read.query_alignment_start, read.query_alignment_end
        if start == 0 and end == len(sequence):
            return start, end
        use_trim_adapters = self.trim_adapters if trim_adapters is None else bool(trim_adapters)
        use_trim_poly_a = self.trim_poly_a if trim_poly_a is None else bool(trim_poly_a)
        use_trim_low_q = (self.soft_clips == "auto") if trim_low_quality is None else bool(trim_low_quality)
        if not (use_trim_adapters or use_trim_poly_a or use_trim_low_q):
            return 0, len(sequence)
        adapters = self._extra_adapter_sequences(read) if use_trim_adapters else ()
        calibration = self.calibration_for_read(read)
        is_reverse = bool(getattr(read, "is_reverse", False))
        qualities = read.query_qualities
        lo, _ = screen_terminal_soft_clip(
            sequence, qualities, 0, start, side="left", extra_adapters=adapters,
            min_base_quality=min_base_quality, clip_reference=self.clip_reference,
            trim_adapters=use_trim_adapters, trim_poly_a=use_trim_poly_a,
            trim_low_quality=use_trim_low_q, is_reverse=is_reverse, calibration=calibration)
        _, hi = screen_terminal_soft_clip(
            sequence, qualities, end, len(sequence), side="right", extra_adapters=adapters,
            min_base_quality=min_base_quality, clip_reference=self.clip_reference,
            trim_adapters=use_trim_adapters, trim_poly_a=use_trim_poly_a,
            trim_low_quality=use_trim_low_q, is_reverse=is_reverse, calibration=calibration)
        return lo, hi

    def _try_soft_clip_variant_rescue(
        self,
        pysam_aligned_segment,
        sequence,
        base_qualities,
        reference_blocks,
        variant_clip_target,
        *,
        precomputed_view=None,
    ):
        if (
            self.soft_clips == "none"
            or variant_clip_target is None
            or not reference_blocks
        ):
            return None
        q_start = pysam_aligned_segment.query_alignment_start
        q_end = pysam_aligned_segment.query_alignment_end
        if q_start < MIN_CLIP_RESCUE_BASES and (len(sequence) - q_end) < MIN_CLIP_RESCUE_BASES:
            return None
        bounds = self._retained_read_bounds_with_limits(
            pysam_aligned_segment, len(sequence), None, precomputed_view=precomputed_view
        )
        if bounds is None:
            return None
        resolved_target = _resolve_clip_target(variant_clip_target)
        if resolved_target is None:
            return None
        _ret_s, _ret_e, _view, view_start, view_end = bounds
        return resolve_soft_clipped_variant_interval(
            sequence=sequence,
            base_qualities=base_qualities,
            reference_blocks=reference_blocks,
            query_alignment_start=q_start,
            query_alignment_end=q_end,
            view_start=view_start,
            view_end=view_end,
            target=resolved_target,
            clip_reference=self.clip_reference,
            extra_adapters=self._extra_adapter_sequences(pysam_aligned_segment),
            trim_adapters=self.trim_adapters,
            trim_poly_a=self.trim_poly_a,
            is_reverse=bool(getattr(pysam_aligned_segment, "is_reverse", False)),
            calibration=self.calibration_for_read(pysam_aligned_segment),
        )

    def _record_pending_soft_clips(
        self,
        pending_clips,
        pysam_aligned_segment,
        sequence,
        base_qualities,
        reference_blocks,
        retained_start,
        retained_end,
        view_start,
        view_end,
        source_alignments,
        *,
        left_rescued=False,
        right_rescued=False,
        clip_screen_cache=None,
    ):
        if (
            pending_clips is None
            or self.soft_clips != "auto"
            or not reference_blocks
            or not source_alignments
        ):
            return
        need_left = (
            not left_rescued
            and (retained_start - view_start) >= MIN_CLIP_CONSENSUS_BASES
        )
        need_right = (
            not right_rescued
            and (view_end - retained_end) >= MIN_CLIP_CONSENSUS_BASES
        )
        if not (need_left or need_right):
            return
        source_alignment = source_alignments[0]
        frag_key = source_alignment[0][:2]
        has_sa = hasattr(pysam_aligned_segment, "has_tag") and pysam_aligned_segment.has_tag("SA")
        is_reverse = bool(getattr(pysam_aligned_segment, "is_reverse", False))
        calibration = self.calibration_for_read(pysam_aligned_segment)
        extra_adapters = None
        if need_left:
            cache_key = ("left", view_start, retained_start)
            cached = None if clip_screen_cache is None else clip_screen_cache.get(cache_key)
            if cached is not None:
                s_lo, s_hi = cached
            else:
                extra_adapters = self._extra_adapter_sequences(pysam_aligned_segment)
                s_lo, s_hi = screen_terminal_soft_clip(
                    sequence,
                    base_qualities,
                    view_start,
                    retained_start,
                    side="left",
                    extra_adapters=extra_adapters,
                    clip_reference=self.clip_reference,
                    trim_adapters=self.trim_adapters,
                    trim_poly_a=self.trim_poly_a,
                    is_reverse=is_reverse,
                    calibration=calibration,
                )
                if clip_screen_cache is not None:
                    clip_screen_cache[cache_key] = (s_lo, s_hi)
            if s_hi - s_lo >= MIN_CLIP_CONSENSUS_BASES:
                pending_clips.append(
                    PendingSoftClip(
                        source_alignment=source_alignment,
                        side="left",
                        anchor_ref_pos=reference_blocks[0][2],
                        fragment_key=frag_key,
                        clip_sequence=sequence[s_lo:s_hi],
                        clip_qualities=tuple(base_qualities[s_lo:s_hi]),
                        has_sa_tag=has_sa,
                    )
                )
        if need_right:
            cache_key = ("right", retained_end, view_end)
            cached = None if clip_screen_cache is None else clip_screen_cache.get(cache_key)
            if cached is not None:
                s_lo, s_hi = cached
            else:
                if extra_adapters is None:
                    extra_adapters = self._extra_adapter_sequences(pysam_aligned_segment)
                s_lo, s_hi = screen_terminal_soft_clip(
                    sequence,
                    base_qualities,
                    retained_end,
                    view_end,
                    side="right",
                    extra_adapters=extra_adapters,
                    clip_reference=self.clip_reference,
                    trim_adapters=self.trim_adapters,
                    trim_poly_a=self.trim_poly_a,
                    is_reverse=is_reverse,
                    calibration=calibration,
                )
                if clip_screen_cache is not None:
                    clip_screen_cache[cache_key] = (s_lo, s_hi)
            if s_hi - s_lo >= MIN_CLIP_CONSENSUS_BASES:
                pending_clips.append(
                    PendingSoftClip(
                        source_alignment=source_alignment,
                        side="right",
                        anchor_ref_pos=reference_blocks[-1][3],
                        fragment_key=frag_key,
                        clip_sequence=sequence[s_lo:s_hi],
                        clip_qualities=tuple(base_qualities[s_lo:s_hi]),
                        has_sa_tag=has_sa,
                    )
                )

    @staticmethod
    def _apply_consensus_soft_clips(reads, pending_clips):
        if not pending_clips or not reads:
            return
        selected = select_consensus_soft_clips(pending_clips)
        if not selected:
            return
        for read_idx, read in enumerate(reads):
            src_alns = getattr(read, "source_alignments", ())
            if not src_alns:
                continue
            left_candidates = [
                selected[(aln, "left")]
                for aln in src_alns
                if (aln, "left") in selected
            ]
            right_candidates = [
                selected[(aln, "right")]
                for aln in src_alns
                if (aln, "right") in selected
            ]
            if not left_candidates and not right_candidates:
                continue
            is_compact = isinstance(read, _CompactLocusRead)
            if is_compact:
                blocks = read.reference_blocks
                if not blocks:
                    continue
                left_anchor = blocks[0][2] if blocks[0][0] == 0 else None
                right_anchor = blocks[-1][3] if blocks[-1][1] == len(read.sequence) else None
            else:
                ref_pos = read.reference_positions
                if not ref_pos:
                    continue
                left_anchor = ref_pos[0]
                right_anchor = None if ref_pos[-1] is None else ref_pos[-1] + 1

            left_valid = [
                (seq, quals)
                for anchor, seq, quals in left_candidates
                if left_anchor is not None and anchor == left_anchor
            ]
            right_valid = [
                (seq, quals)
                for anchor, seq, quals in right_candidates
                if right_anchor is not None and anchor == right_anchor
            ]
            if not left_valid and not right_valid:
                continue
            left_seq, left_quals = max(left_valid, key=lambda x: len(x[0])) if left_valid else ("", ())
            right_seq, right_quals = max(right_valid, key=lambda x: len(x[0])) if right_valid else ("", ())
            shift = len(left_seq)
            new_seq = left_seq + read.sequence + right_seq
            if isinstance(read.quality_scores, list):
                new_quals = list(left_quals) + read.quality_scores + list(right_quals)
            else:
                new_quals = list(left_quals) + list(read.quality_scores) + list(right_quals)
            new_start = (
                None if read.read_base0_start_inclusive is None
                else read.read_base0_start_inclusive + shift
            )
            new_end = (
                None if read.read_base0_end_exclusive is None
                else read.read_base0_end_exclusive + shift
            )
            if is_compact:
                if shift:
                    new_blocks = tuple(
                        (q_s + shift, q_e + shift, r_s, r_e)
                        for q_s, q_e, r_s, r_e in read.reference_blocks
                    )
                else:
                    new_blocks = read.reference_blocks
                read.sequence = new_seq
                read.quality_scores = new_quals
                read.reference_blocks = new_blocks
                read.read_base0_start_inclusive = new_start
                read.read_base0_end_exclusive = new_end
            else:
                new_ref_positions = (
                    [None] * len(left_seq)
                    + list(read.reference_positions)
                    + [None] * len(right_seq)
                )
                reads[read_idx] = LocusRead(
                    name=read.name,
                    sequence=new_seq,
                    reference_positions=new_ref_positions,
                    quality_scores=new_quals,
                    reference_base0_start_inclusive=read.reference_base0_start_inclusive,
                    reference_base0_end_exclusive=read.reference_base0_end_exclusive,
                    read_base0_start_inclusive=new_start,
                    read_base0_end_exclusive=new_end,
                    source_read_count=read.source_read_count,
                    splice_junctions=read.splice_junctions,
                    source_alignments=read.source_alignments,
                    source_alignment_paths=read.source_alignment_paths,
                    source_read_views=read.source_read_views,
                    source_allele_qualities=read.source_allele_qualities,
                    is_primary=read.is_primary,
                    is_secondary=read.is_secondary,
                )

    def profile_for_read_group(self, group: str) -> ReadEndProfile | None:
        """Resolve only the supplied RG, with an unknown fallback for absent groups."""
        profile = self.read_end_profile
        if profile == "auto":
            raise ValueError(
                "ReadCollector(read_end_profile='auto') must be resolved against an alignment "
                "file via resolve_for_alignment(alignment_file) before inspecting individual reads"
            )
        return profile.get(group) if isinstance(profile, Mapping) else profile

    def raw_sequence_view(self, sequence: str, *, read_group: str = '', mate: int = 0,
                          mate_sequence: str | None = None) -> ReadSequenceView:
        """Apply the same explicit profile to an original, unaligned FASTQ end."""
        return infer_read_ends(sequence, profile=self.profile_for_read_group(read_group), mate=mate,
                               mate_sequence=mate_sequence,
                               trim_adapters=self.trim_adapters, trim_poly_a=self.trim_poly_a,
                               cache=self._read_end_cache)

    def read_sequence_view(self, read: AlignedSegment) -> ReadSequenceView:
        """Infer original-query end structure independently of a variant locus."""
        return read_sequence_view_from_alignment(
            read, self.profile_for_read_group(read_group(read)),
            trim_adapters=self.trim_adapters, trim_poly_a=self.trim_poly_a,
            cache=self._read_end_cache, clip_reference=self.clip_reference)

    @staticmethod
    def _iter_left_aligned_indel_events(
        preceding_reference,
        base1_start,
        ref,
        alt,
        read_start,
        read_end,
        preceding_query=None,
    ):
        """
        Yield an indel and its left shifts within the immediately preceding
        contiguous aligned block. Never jump across another CIGAR event or
        across a mismatching read base (SNV).

        The query interval is shifted in lockstep with the indel representation
        so that downstream AlleleRead objects see the same canonical split for
        every equivalent alignment of the same indel.
        """
        ref = ref.upper()
        alt = alt.upper()
        query_tail = None if preceding_query is None else preceding_query.upper()

        yield base1_start, ref, alt, read_start, read_end
        n_prec = len(preceding_reference)
        for step, previous_ref_base in enumerate(reversed(preceding_reference)):
            if base1_start <= 1:
                break
            longer_allele = alt if len(alt) > len(ref) else ref
            if len(longer_allele) == 0 or previous_ref_base != longer_allele[-1]:
                break
            # Shifting an insertion across a mismatching query base alters the read
            # sequence and slices the wrong base as the inserted allele (#1061).
            if len(alt) > len(ref) and query_tail is not None:
                q_idx = n_prec - 1 - step
                if q_idx < 0 or query_tail[q_idx] != previous_ref_base:
                    break

            if len(alt) > len(ref):
                alt = previous_ref_base + alt[:-1]
            else:
                ref = previous_ref_base + ref[:-1]

            base1_start -= 1
            read_start -= 1
            read_end -= 1
            yield base1_start, ref, alt, read_start, read_end

    @classmethod
    def _left_aligned_indel_intervals_for_variant(
        cls,
        pysam_aligned_segment,
        trimmed_base1_start,
        trimmed_ref,
        trimmed_alt,
        indel_reference_resolver=None,
    ):
        """
        If the read contains an equivalent indel aligned to the right of the
        queried variant locus, return the canonical read interval for the
        left-aligned representation and its original CIGAR query interval.
        """
        is_insertion = len(trimmed_ref) == 0 and len(trimmed_alt) > 0
        is_deletion = len(trimmed_alt) == 0 and len(trimmed_ref) > 0
        if not (is_insertion or is_deletion):
            return None

        read = pysam_aligned_segment
        cigar = read.cigartuples or []
        target_op = 1 if is_insertion else 2
        target_len = len(trimmed_alt) if is_insertion else len(trimmed_ref)
        target_base0_start = trimmed_base1_start if is_insertion else trimmed_base1_start - 1

        # Scan CIGAR once to see if any candidate I/D of matching length lies at
        # or to the right of target_base0_start within a contiguous aligned block
        # covering target_base0_start. Avoids MD decoding and reference lookups
        # for REF reads and distant/intron-separated indels (#1061, #1070).
        query_pos, ref_pos, md_pos = 0, read.reference_start, 0
        block_ref_start = None
        block_q_start = 0
        block_md_start = 0
        candidates = []
        for operation, group in groupby(cigar, key=lambda pair: pair[0]):
            length = sum(n for _, n in group)
            if operation in (0, 7, 8):
                if block_ref_start is None:
                    block_ref_start = ref_pos
                    block_q_start = query_pos
                    block_md_start = md_pos
                query_pos += length
                ref_pos += length
                md_pos += length
                continue
            if operation == target_op and length == target_len and ref_pos >= target_base0_start:
                if ref_pos == target_base0_start or (
                    block_ref_start is not None and block_ref_start <= target_base0_start
                ):
                    candidates.append(
                        (block_ref_start, block_q_start, block_md_start, ref_pos, query_pos, md_pos, length)
                    )
            block_ref_start = None
            if operation in (1, 4):
                query_pos += length
            elif operation == 2:
                ref_pos += length
                md_pos += length
            elif operation == 3:
                ref_pos += length

        if not candidates:
            return None

        query_sequence = read.query_sequence
        if query_sequence is None:
            return None
        if isinstance(query_sequence, bytes):
            query_sequence = query_sequence.decode("ascii")
        trimmed_ref_upper = trimmed_ref.upper()
        trimmed_alt_upper = trimmed_alt.upper()

        # Exact-position insertion needs no reference sequence at all.
        if is_insertion:
            for _b_ref, _b_q, _b_md, ev_ref_pos, ev_q_pos, _ev_md, length in candidates:
                if ev_ref_pos == target_base0_start:
                    if query_sequence[ev_q_pos : ev_q_pos + length].upper() == trimmed_alt_upper:
                        return (ev_q_pos, ev_q_pos + length), (ev_q_pos, ev_q_pos + length)

        # MD describes M/=/X and D, but not N. Reconstructing this compact
        # reference avoids expanding potentially megabase introns into pairs
        # and keeps unavailable intronic bases out of deletion sequences.
        reference_sequence = None
        try:
            reference_sequence = read.get_reference_sequence().upper()
        except ValueError:
            reference_sequence = None

        if reference_sequence is not None:
            if len(reference_sequence) != sum(n for op, n in cigar if op in (0, 2, 7, 8)):
                logger.debug(
                    "Skipping indel normalization for inconsistent MD/CIGAR on '%s'",
                    read.query_name,
                )
                return None
            for b_ref, b_q, b_md, ev_ref_pos, ev_q_pos, ev_md, length in candidates:
                if b_ref is None:
                    preceding_reference = ""
                    preceding_query = ""
                else:
                    prec_len = ev_ref_pos - b_ref
                    preceding_reference = reference_sequence[b_md : b_md + prec_len]
                    preceding_query = query_sequence[b_q : b_q + prec_len]
                event_ref = reference_sequence[ev_md : ev_md + length] if is_deletion else ""
                event_alt = query_sequence[ev_q_pos : ev_q_pos + length] if is_insertion else ""
                for position, ref, alt, start, end in cls._iter_left_aligned_indel_events(
                    preceding_reference=preceding_reference,
                    base1_start=ev_ref_pos + (1 if is_deletion else 0),
                    ref=event_ref,
                    alt=event_alt,
                    read_start=ev_q_pos,
                    read_end=ev_q_pos + (length if is_insertion else 0),
                    preceding_query=preceding_query,
                ):
                    if (
                        position == trimmed_base1_start
                        and ref == trimmed_ref_upper
                        and alt == trimmed_alt_upper
                    ):
                        return (start, end), (ev_q_pos, ev_q_pos + len(event_alt))
            return None

        # Fallback for MD-less BAMs (default STAR/minimap2 output): resolve the
        # contiguous genomic reference slice covering [target_base0_start, need_end)
        # from clip_reference FASTA or an enclosing single exon (#1070).
        if indel_reference_resolver is None:
            logger.debug(
                "Skipping indel left-alignment for read '%s' because the alignment "
                "does not expose reference bases (for example, missing MD tag)",
                pysam_aligned_segment.query_name,
            )
            return None

        for _b_ref, _b_q, _b_md, ev_ref_pos, ev_q_pos, _ev_md, length in candidates:
            need_end = ev_ref_pos + (length if is_deletion else 0)
            if need_end <= target_base0_start:
                continue
            ref_span = indel_reference_resolver(target_base0_start, need_end)
            if ref_span is None or len(ref_span) != (need_end - target_base0_start):
                continue
            prec_len = ev_ref_pos - target_base0_start
            preceding_reference = ref_span[:prec_len]
            preceding_query = query_sequence[ev_q_pos - prec_len : ev_q_pos]
            event_ref = ref_span[prec_len:] if is_deletion else ""
            event_alt = query_sequence[ev_q_pos : ev_q_pos + length] if is_insertion else ""
            for position, ref, alt, start, end in cls._iter_left_aligned_indel_events(
                preceding_reference=preceding_reference,
                base1_start=ev_ref_pos + (1 if is_deletion else 0),
                ref=event_ref,
                alt=event_alt,
                read_start=ev_q_pos,
                read_end=ev_q_pos + (length if is_insertion else 0),
                preceding_query=preceding_query,
            ):
                if (
                    position == trimmed_base1_start
                    and ref == trimmed_ref_upper
                    and alt == trimmed_alt_upper
                ):
                    return (start, end), (ev_q_pos, ev_q_pos + len(event_alt))
        return None

    @staticmethod
    def interval_overlaps_reference_skip(read, start, end):
        """Reject skipped reference bases, without rejecting unrelated splices.

        An insertion has an empty interval and needs the two neighboring
        reference positions; its boundary must not be in or touch an intron.
        Nonempty intervals may end immediately before or start after a skip.
        """
        pos = read.reference_start
        for operation, length in read.cigartuples or []:
            if operation == 3:
                if (start == end and pos <= start <= pos + length) or (
                        start < end and start < pos + length and end > pos):
                    return True
            if operation in (0, 2, 3, 7, 8):
                pos += length
        return False

    @staticmethod
    def _splice_junctions(read):
        """Return CIGAR ``N`` intervals in 0-based half-open coordinates."""
        reference_position = read.reference_start
        junctions = []
        for operation, length in read.cigartuples or ():
            if operation == 3:
                junctions.append((reference_position, reference_position + length))
            if operation in (0, 2, 3, 7, 8):
                reference_position += length
        return tuple(junctions)

    @staticmethod
    def share_reference_positions(read_or_positions, shared_positions):
        """Share equal built-in coordinate integers in place through ``shared_positions``.

        Accepts either a read-like object exposing ``reference_positions`` or a
        plain ``list`` of coordinates. Custom sequence types and non-builtin
        integer subclasses are left untouched so hook-created objects preserve
        their identity and type.

        Parameters
        ----------
        read_or_positions : object or list
            A ``LocusRead`` (or read-like hook result) or plain ``list`` of
            ``int | None`` coordinates.
        shared_positions : dict or None
            Per-call integer interning table (maps coordinate ``int`` to the
            canonical shared ``int`` object). When ``None``, this is a no-op.

        Returns
        -------
        object or list
            ``read_or_positions``, modified in place when its coordinate store
            is a plain ``list``.
        """
        if shared_positions is None:
            return read_or_positions
        positions = (
            read_or_positions
            if type(read_or_positions) is list
            else getattr(read_or_positions, "reference_positions", None)
        )
        if type(positions) is list:
            share_position = shared_positions.setdefault
            for index, position in enumerate(positions):
                if type(position) is int:
                    shared = share_position(position, position)
                    if shared is not position:
                        positions[index] = shared
        return read_or_positions

    @staticmethod
    def _build_reference_position_map(base0_reference_positions, shared_positions):
        """Map 0-based reference coordinates to read indices, optionally interning ints."""
        if shared_positions is not None and type(base0_reference_positions) is list:
            share_position = shared_positions.setdefault
            reference_position_to_read_position = {}
            for read_pos, ref_pos in enumerate(base0_reference_positions):
                if ref_pos is not None:
                    if type(ref_pos) is int:
                        shared = share_position(ref_pos, ref_pos)
                        if shared is not ref_pos:
                            base0_reference_positions[read_pos] = shared
                            ref_pos = shared
                    reference_position_to_read_position[ref_pos] = read_pos
            return reference_position_to_read_position
        return {
            ref_pos: read_pos
            for read_pos, ref_pos in enumerate(base0_reference_positions)
            if ref_pos is not None
        }

    def _resolve_read_interval_for_locus(
        self,
        pysam_aligned_segment,
        base0_start_inclusive,
        base0_end_exclusive,
        reference_position_to_read_position,
        trimmed_base1_start,
        trimmed_ref,
        trimmed_alt,
        indel_reference_resolver=None,
    ):
        """Resolve a 0-based half-open reference interval to read query indices.

        Returns ``(read_start, read_end, normalized_indel_interval)`` or ``None``
        if a non-empty reference interval cannot be mapped on this read.
        """
        reference_interval_size = base0_end_exclusive - base0_start_inclusive
        if reference_interval_size < 0:
            raise ValueError("Unexpected interval start after interval end")

        normalized_indel_interval = None
        if (
            trimmed_base1_start is not None
            and trimmed_ref is not None
            and trimmed_alt is not None
        ):
            normalized_indel_interval = self._left_aligned_indel_intervals_for_variant(
                pysam_aligned_segment=pysam_aligned_segment,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
                indel_reference_resolver=indel_reference_resolver,
            )

        if normalized_indel_interval is not None:
            start, end = normalized_indel_interval[0]
            return start, end, normalized_indel_interval

        if reference_interval_size == 0:
            # Only CIGAR I supplies inserted bases. Missing anchors can be a
            # read end, clipping or D; none makes mapped flanks an insertion.
            # This also retains terminal/adjacent I operations without MD.
            read_start = read_end = None
            query_position = 0
            reference_position = pysam_aligned_segment.reference_start
            for operation, length in pysam_aligned_segment.cigartuples or ():
                if operation == 1 and reference_position == base0_start_inclusive:
                    if read_start is None:
                        read_start = query_position
                    read_end = query_position + length
                if operation in (0, 1, 4, 7, 8):
                    query_position += length
                if operation in (0, 2, 3, 7, 8):
                    reference_position += length
            if read_start is None:
                before = reference_position_to_read_position.get(base0_start_inclusive - 1)
                after = reference_position_to_read_position.get(base0_start_inclusive)
                if before is not None and after == before + 1:
                    read_start = read_end = after
            return read_start, read_end, None

        # Reference bases are selected for match or deletion.
        # Map the inclusive start and exclusive end (falling back one base left
        # when a boundary base is deleted in the read).
        if base0_start_inclusive in reference_position_to_read_position:
            read_start = reference_position_to_read_position[base0_start_inclusive]
        elif base0_start_inclusive - 1 in reference_position_to_read_position:
            read_start = reference_position_to_read_position[base0_start_inclusive - 1] + 1
        else:
            return None

        if base0_end_exclusive in reference_position_to_read_position:
            read_end = reference_position_to_read_position[base0_end_exclusive]
        elif (base0_end_exclusive - 1) in reference_position_to_read_position:
            read_end = reference_position_to_read_position[base0_end_exclusive - 1] + 1
        else:
            return None

        return read_start, read_end, None

    def _retained_read_bounds_with_limits(
        self,
        pysam_aligned_segment,
        sequence_length,
        query_interval,
        *,
        precomputed_view=None,
    ):
        """Return ``(retained_start, retained_end, view, view_start, view_end)`` or ``None``."""
        view = None
        view_start, view_end = 0, sequence_length
        if self.sequence_views_enabled:
            view = (
                precomputed_view
                if precomputed_view is not None
                else self.read_sequence_view(pysam_aligned_segment)
            )
            view_start, view_end = view.start, view.end
            if view.barrier_intervals:
                # One observed allele must fit wholly on one usable side. An
                # insertion at a barrier cannot be rescued by joining its flanks.
                if query_interval is None:
                    return None
                candidates = [(start, end) for start, end in view.usable_intervals
                              if start <= query_interval[0] <= query_interval[1] <= end]
                if len(candidates) != 1:
                    return None
                view_start, view_end = candidates[0]
        retained_start, retained_end = view_start, view_end
        if self.soft_clips != "raw":
            retained_start = max(retained_start, pysam_aligned_segment.query_alignment_start)
            retained_end = min(retained_end, pysam_aligned_segment.query_alignment_end)
        elif self.uses_builtin_raw_clip_screening(pysam_aligned_segment):
            lo, hi = self.screened_query_bounds(pysam_aligned_segment, trim_low_quality=False)
            retained_start = max(retained_start, lo)
            retained_end = min(retained_end, hi)
        if view is not None:
            view = view._replace(start=retained_start, end=retained_end)
        return retained_start, retained_end, view, view_start, view_end

    def _apply_read_end_and_clip_trimming(
        self,
        pysam_aligned_segment,
        sequence,
        base0_reference_positions,
        base_qualities,
        query_interval,
        splice_clip_targets=None,
        splice_junctions=(),
        clip_rescue=None,
        pending_clips=None,
        source_alignments=(),
    ):
        """Apply optional read-end barrier/trimming, splice-clip rescue, and soft-clip exclusion.

        Returns ``(sequence, base0_reference_positions, base_qualities, retained_start, view, splice_junctions)``
        or ``None`` when an internal read-end barrier excludes the allele.
        """
        bounds = self._retained_read_bounds_with_limits(
            pysam_aligned_segment, len(sequence), query_interval
        )
        if bounds is None:
            return None
        retained_start, retained_end, view, view_start, view_end = bounds
        left_rescued = False
        right_rescued = False
        if clip_rescue is not None:
            if clip_rescue.side == "left":
                retained_start = min(retained_start, clip_rescue.retained_start)
                left_rescued = True
            else:
                retained_end = max(retained_end, clip_rescue.retained_end)
                right_rescued = True
            if view is not None:
                view = view._replace(start=retained_start, end=retained_end)
        blocks = None
        if (
            splice_clip_targets is not None
            and self.soft_clips == "auto"
            and (
                (
                    (retained_start - view_start) >= _MIN_SPLICE_CLIP_SEED_MATCH
                    and retained_start == pysam_aligned_segment.query_alignment_start
                )
                or (
                    (view_end - retained_end) >= _MIN_SPLICE_CLIP_SEED_MATCH
                    and retained_end == pysam_aligned_segment.query_alignment_end
                )
            )
        ):
            resolved_splice_targets = _resolve_clip_target(splice_clip_targets)
            if resolved_splice_targets:
                blocks = AlleleRead._reference_blocks(base0_reference_positions)
                (
                    retained_start,
                    retained_end,
                    _new_blocks,
                    splice_junctions,
                    left_rescue,
                    right_rescue,
                ) = _rescue_splice_clips(
                    sequence=sequence,
                    reference_blocks=blocks,
                    splice_junctions=splice_junctions,
                    retained_start=retained_start,
                    retained_end=retained_end,
                    view_start=view_start,
                    view_end=view_end,
                    query_alignment_start=pysam_aligned_segment.query_alignment_start,
                    query_alignment_end=pysam_aligned_segment.query_alignment_end,
                    query_interval=query_interval,
                    splice_clip_targets=resolved_splice_targets,
                )
                if left_rescue is not None or right_rescue is not None:
                    base0_reference_positions = list(base0_reference_positions)
                    if left_rescue is not None:
                        lqs, lqe, lrs, lre = left_rescue
                        base0_reference_positions[lqs:lqe] = list(range(lrs, lre))
                        left_rescued = True
                    if right_rescue is not None:
                        rqs, rqe, rrs, rre = right_rescue
                        base0_reference_positions[rqs:rqe] = list(range(rrs, rre))
                        right_rescued = True
                    if view is not None:
                        view = view._replace(start=retained_start, end=retained_end)
        if pending_clips is not None and self.soft_clips == "auto":
            if blocks is None:
                blocks = AlleleRead._reference_blocks(base0_reference_positions)
            self._record_pending_soft_clips(
                pending_clips,
                pysam_aligned_segment,
                sequence,
                base_qualities,
                blocks,
                retained_start,
                retained_end,
                view_start,
                view_end,
                source_alignments,
                left_rescued=left_rescued,
                right_rescued=right_rescued,
            )
        # One slice and one coordinate shift for both policies. Allele and SA
        # intervals came from the unchanged original CIGAR/SEQ.
        if retained_start != 0 or retained_end != len(sequence):
            sequence = sequence[retained_start:retained_end]
            base0_reference_positions = base0_reference_positions[retained_start:retained_end]
            base_qualities = base_qualities[retained_start:retained_end]
        return sequence, base0_reference_positions, base_qualities, retained_start, view, splice_junctions

    def locus_read_from_pysam_aligned_segment(
        self,
        pysam_aligned_segment,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        shared_positions=None,
        library_id=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        pending_clips=None,
        indel_reference_resolver=None,
        cigar_cache=None,
    ):
        """
        Create LocusRead from pysam.AlignedSegment object and the start/end indices
        of the locus of interest. If any essential fields of the aligned segment
        are missing then None is returned instead.

        Parameters
        ----------
        pysam_aligned_segment : pysam.AlignedSegment
            AlignedSegment is expected to overlap the locus

        base0_start_inclusive : int

        base0_end_exclusive : int

        trimmed_base1_start, trimmed_ref, trimmed_alt : int, str, str or None
            Trimmed variant fields. When supplied for an indel, an equivalent
            indel aligned elsewhere in the same repeat is found and its query
            interval is used for the allele.

        shared_positions : dict or None
            Optional per-call table used to share equal built-in coordinate
            integers in a single pass while ``base0_reference_positions`` is
            inspected, avoiding a second post-build pass over the list.

        Returns
        -------
        LocusRead or None
        """
        name = pysam_aligned_segment.query_name
        reason = self.alignment_filter_reason(pysam_aligned_segment)
        if reason is not None:
            logger.debug("Skipping read %r: %s", name, reason)
            return None

        if base0_end_exclusive < base0_start_inclusive:
            raise ValueError("Unexpected interval start after interval end")

        ref_start = getattr(pysam_aligned_segment, "reference_start", None)
        cigartuples = getattr(pysam_aligned_segment, "cigartuples", None)
        cigar_str = None
        use_cigar_fast = bool(
            isinstance(cigartuples, (list, tuple))
            and cigartuples
            and isinstance(ref_start, int)
            and ref_start >= 0
        )

        sequence = pysam_aligned_segment.query_sequence
        base_qualities = pysam_aligned_segment.query_qualities
        if base_qualities is None:
            base_qualities = [None] * len(sequence)
        if isinstance(sequence, bytes):
            sequence = sequence.decode("ascii")

        clip_rescue = None
        if use_cigar_fast:
            cigar_key = None
            scanned = None
            if cigar_cache is not None and type(pysam_aligned_segment) is AlignedSegment:
                cigar_str = pysam_aligned_segment.cigarstring
                if cigar_str:
                    cigar_key = (ref_start, cigar_str)
                    if cigar_key in cigar_cache:
                        scanned = cigar_cache[cigar_key]
                        if scanned is None:
                            return None
            if scanned is None:
                scanned = _scan_cigar_for_locus(
                    cigartuples, ref_start, base0_start_inclusive, base0_end_exclusive
                )
                if cigar_key is not None and cigar_cache is not None and len(cigar_cache) < 4096:
                    cigar_cache[cigar_key] = scanned
                if scanned is None:
                    return None
            (
                reference_blocks,
                splice_junctions,
                _ins_start,
                _ins_end,
                cigar_query_len,
                locus_span,
            ) = scanned
            if cigar_query_len != len(base_qualities):
                logger.warning(
                    "Skipping read '%s' due to mismatch in length of positions (%d) and qualities (%d)"
                    % (name, cigar_query_len, len(base_qualities))
                )
                return None

            normalized_indel_interval = None
            if (
                trimmed_base1_start is not None
                and trimmed_ref is not None
                and trimmed_alt is not None
                and len(trimmed_ref) != len(trimmed_alt)
            ):
                normalized_indel_interval = self._left_aligned_indel_intervals_for_variant(
                    pysam_aligned_segment=pysam_aligned_segment,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    indel_reference_resolver=indel_reference_resolver,
                )
            if normalized_indel_interval is not None:
                read_base0_start_inclusive, read_base0_end_exclusive = normalized_indel_interval[0]
                missing_anchor = False
            else:
                read_base0_start_inclusive, read_base0_end_exclusive, missing_anchor = locus_span

            should_try_clip_rescue = missing_anchor or read_base0_start_inclusive is None
            if (
                not should_try_clip_rescue
                and self.soft_clips != "none"
                and variant_clip_target is not None
                and normalized_indel_interval is None
                and trimmed_alt is not None
                and (
                    pysam_aligned_segment.query_alignment_start >= MIN_CLIP_RESCUE_BASES
                    or (len(sequence) - pysam_aligned_segment.query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                )
                and sequence[read_base0_start_inclusive:read_base0_end_exclusive].upper()
                != trimmed_alt.upper()
            ):
                should_try_clip_rescue = True

            if should_try_clip_rescue:
                clip_rescue = self._try_soft_clip_variant_rescue(
                    pysam_aligned_segment,
                    sequence,
                    base_qualities,
                    reference_blocks,
                    variant_clip_target,
                )
                if clip_rescue is not None:
                    read_base0_start_inclusive = clip_rescue.read_start
                    read_base0_end_exclusive = clip_rescue.read_end
                    normalized_indel_interval = None
                    if clip_rescue.side == "right":
                        reference_blocks = _truncate_reference_blocks_keep_coords(
                            reference_blocks, 0, clip_rescue.read_start
                        )
                    else:
                        reference_blocks = _truncate_reference_blocks_keep_coords(
                            reference_blocks, clip_rescue.read_end, len(sequence)
                        )
                    if splice_junctions:
                        splice_junctions = _prune_junctions_to_blocks(
                            splice_junctions, reference_blocks
                        )
                elif missing_anchor:
                    return None

            base0_reference_positions = [None] * len(sequence)
            if shared_positions is not None:
                share_position = shared_positions.setdefault
                for qs, qe, rs, re in reference_blocks:
                    base0_reference_positions[qs:qe] = [
                        share_position(pos, pos) for pos in range(rs, re)
                    ]
            else:
                for qs, qe, rs, re in reference_blocks:
                    base0_reference_positions[qs:qe] = range(rs, re)
        else:
            if self.interval_overlaps_reference_skip(
                    pysam_aligned_segment, base0_start_inclusive, base0_end_exclusive):
                return None

            # By default, AlignedSegment.get_reference_positions returns only the
            # 0-based reference positions aligned to read bases. If full_length is
            # set, None values are included for soft-clipped or unaligned read
            # positions, so the returned list has the same length as the read.
            base0_reference_positions = pysam_aligned_segment.get_reference_positions(
                full_length=True
            )
            if len(base0_reference_positions) != len(base_qualities):
                logger.warning(
                    "Skipping read '%s' due to mismatch in length of positions (%d) and qualities (%d)"
                    % (name, len(base0_reference_positions), len(base_qualities))
                )
                return None

            reference_position_to_read_position = self._build_reference_position_map(
                base0_reference_positions, shared_positions
            )
            resolved = self._resolve_read_interval_for_locus(
                pysam_aligned_segment=pysam_aligned_segment,
                base0_start_inclusive=base0_start_inclusive,
                base0_end_exclusive=base0_end_exclusive,
                reference_position_to_read_position=reference_position_to_read_position,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
                indel_reference_resolver=indel_reference_resolver,
            )
            should_try_clip_rescue = resolved is None or resolved[0] is None
            if (
                not should_try_clip_rescue
                and self.soft_clips != "none"
                and variant_clip_target is not None
                and resolved is not None
                and resolved[2] is None
                and trimmed_alt is not None
                and (
                    pysam_aligned_segment.query_alignment_start >= MIN_CLIP_RESCUE_BASES
                    or (len(sequence) - pysam_aligned_segment.query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                )
                and sequence[resolved[0] : resolved[1]].upper() != trimmed_alt.upper()
            ):
                should_try_clip_rescue = True

            if should_try_clip_rescue:
                blocks = AlleleRead._reference_blocks(base0_reference_positions)
                clip_rescue = self._try_soft_clip_variant_rescue(
                    pysam_aligned_segment,
                    sequence,
                    base_qualities,
                    blocks,
                    variant_clip_target,
                )
                if clip_rescue is not None:
                    read_base0_start_inclusive = clip_rescue.read_start
                    read_base0_end_exclusive = clip_rescue.read_end
                    normalized_indel_interval = None
                    if clip_rescue.side == "right" and clip_rescue.read_start < len(base0_reference_positions):
                        base0_reference_positions = (
                            list(base0_reference_positions[: clip_rescue.read_start])
                            + [None] * (len(base0_reference_positions) - clip_rescue.read_start)
                        )
                    elif clip_rescue.side == "left" and clip_rescue.read_end > 0:
                        base0_reference_positions = (
                            [None] * clip_rescue.read_end
                            + list(base0_reference_positions[clip_rescue.read_end :])
                        )
                elif resolved is None:
                    return None
                else:
                    read_base0_start_inclusive, read_base0_end_exclusive, normalized_indel_interval = resolved
            else:
                assert resolved is not None
                read_base0_start_inclusive, read_base0_end_exclusive, normalized_indel_interval = resolved
            splice_junctions = self._splice_junctions(pysam_aligned_segment)
            if clip_rescue is not None and splice_junctions:
                splice_junctions = _prune_junctions_to_blocks(
                    splice_junctions, AlleleRead._reference_blocks(base0_reference_positions)
                )

        query_interval = (None if read_base0_start_inclusive is None else
                          (read_base0_start_inclusive, read_base0_end_exclusive))
        source_alignments = source_alignments_from_pysam(
            pysam_aligned_segment, name, library_id=library_id, cigar_string=cigar_str
        )
        footprint = AlleleQualityFootprint.from_alignment(
            source_alignments[0], sequence, base_qualities, base0_reference_positions, query_interval,
            None if normalized_indel_interval is None else normalized_indel_interval[1])
        trimmed = self._apply_read_end_and_clip_trimming(
            pysam_aligned_segment,
            sequence,
            base0_reference_positions,
            base_qualities,
            query_interval,
            splice_clip_targets=splice_clip_targets,
            splice_junctions=splice_junctions,
            clip_rescue=clip_rescue,
            pending_clips=pending_clips,
            source_alignments=source_alignments,
        )
        if trimmed is None:
            return None
        sequence, base0_reference_positions, base_qualities, retained_start, view, splice_junctions = trimmed
        if read_base0_start_inclusive is not None:
            read_base0_start_inclusive -= retained_start
        if read_base0_end_exclusive is not None:
            read_base0_end_exclusive -= retained_start
        return LocusRead(
            name=name,
            sequence=sequence,
            reference_positions=base0_reference_positions,
            quality_scores=base_qualities,
            reference_base0_start_inclusive=base0_start_inclusive,
            reference_base0_end_exclusive=base0_end_exclusive,
            read_base0_start_inclusive=read_base0_start_inclusive,
            read_base0_end_exclusive=read_base0_end_exclusive,
            source_read_count=1,
            splice_junctions=splice_junctions,
            source_alignments=source_alignments,
            source_alignment_paths=source_alignment_paths_from_pysam(
                pysam_aligned_segment, source_alignments, query_interval),
            source_read_views=() if view is None else ((source_alignments[0], view),),
            source_allele_qualities=() if footprint is None else (footprint,),
            is_primary=not (pysam_aligned_segment.is_secondary
                            or pysam_aligned_segment.is_supplementary),
            is_secondary=bool(pysam_aligned_segment.is_secondary),
        )

    def allele_read_from_pysam_aligned_segment(
        self,
        pysam_aligned_segment,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        library_id=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        pending_clips=None,
        cigar_cache=None,
        indel_reference_resolver=None,
    ):
        """Extract an :class:`AlleleRead` directly from CIGAR blocks without per-base position lists."""
        compact = self._compact_locus_read_from_pysam_aligned_segment(
            pysam_aligned_segment,
            base0_start_inclusive=base0_start_inclusive,
            base0_end_exclusive=base0_end_exclusive,
            trimmed_base1_start=trimmed_base1_start,
            trimmed_ref=trimmed_ref,
            trimmed_alt=trimmed_alt,
            library_id=library_id,
            splice_clip_targets=splice_clip_targets,
            variant_clip_target=variant_clip_target,
            pending_clips=pending_clips,
            cigar_cache=cigar_cache,
            indel_reference_resolver=indel_reference_resolver,
        )
        return None if compact is None else AlleleRead.from_locus_read(compact)

    def _compact_locus_read_from_pysam_aligned_segment(
        self,
        pysam_aligned_segment,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        library_id=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        pending_clips=None,
        cigar_cache=None,
        indel_reference_resolver=None,
    ):
        """Build a ``CompactLocusRead`` directly from CIGAR blocks without per-base lists/dicts."""
        reference_interval_size = base0_end_exclusive - base0_start_inclusive
        if reference_interval_size < 0:
            raise ValueError("Unexpected interval start after interval end")

        is_pysam_seg = type(pysam_aligned_segment) is AlignedSegment
        has_stock_filter = (
            type(self).alignment_filter_reason is ReadCollector.alignment_filter_reason
            and "alignment_filter_reason" not in self.__dict__
            and self.read_filter is None
        )
        if is_pysam_seg and has_stock_filter:
            flag = pysam_aligned_segment.flag
            reject_mask = (
                0x4
                | 0x200
                | (0 if self.use_duplicate_reads else 0x400)
                | (0 if self.use_secondary_alignments else 0x100)
            )
            if (flag & reject_mask) or pysam_aligned_segment.mapping_quality < self.min_mapping_quality:
                return None

        ref_start = getattr(pysam_aligned_segment, "reference_start", None)
        valid_ref_start = isinstance(ref_start, int) and ref_start >= 0
        cigar_str = None
        cigar_key = None
        cached_scan = None
        if cigar_cache is not None and is_pysam_seg and valid_ref_start:
            cigar_str = pysam_aligned_segment.cigarstring
            if cigar_str:
                cigar_key = (ref_start, cigar_str)
                if cigar_key in cigar_cache:
                    cached_scan = cigar_cache[cigar_key]
                    if cached_scan is None:
                        return None

        cigartuples = None
        if cached_scan is None:
            cigartuples = getattr(pysam_aligned_segment, "cigartuples", None)
            if not isinstance(cigartuples, (list, tuple)) or not cigartuples or not valid_ref_start:
                read = self.locus_read_from_pysam_aligned_segment(
                    pysam_aligned_segment,
                    base0_start_inclusive=base0_start_inclusive,
                    base0_end_exclusive=base0_end_exclusive,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    library_id=library_id,
                    splice_clip_targets=splice_clip_targets,
                    variant_clip_target=variant_clip_target,
                    pending_clips=pending_clips,
                    indel_reference_resolver=indel_reference_resolver,
                )
                return None if read is None else _CompactLocusRead.from_locus_read(read)

        if has_stock_filter:
            if cached_scan is not None:
                scanned = cached_scan
            else:
                scanned = _scan_cigar_for_locus(
                    cigartuples, ref_start, base0_start_inclusive, base0_end_exclusive
                )
                if cigar_key is not None and cigar_cache is not None and len(cigar_cache) < 4096:
                    cigar_cache[cigar_key] = scanned
                if scanned is None:
                    return None
            (
                reference_blocks,
                splice_junctions,
                ins_start,
                ins_end,
                cigar_query_len,
                locus_span,
            ) = scanned
            if (
                locus_span[2]
                and variant_clip_target is None
                and not (
                    trimmed_base1_start is not None
                    and trimmed_ref is not None
                    and trimmed_alt is not None
                    and len(trimmed_ref) != len(trimmed_alt)
                )
            ):
                return None
            if is_pysam_seg:
                name = pysam_aligned_segment.query_name
                if name is None:
                    return None
                sequence = pysam_aligned_segment.query_sequence
                if not sequence:
                    return None
                base_qualities = pysam_aligned_segment.query_qualities
                if base_qualities is None:
                    if not self.use_reads_without_base_qualities:
                        return None
                elif len(base_qualities) != len(sequence):
                    return None
            else:
                name = pysam_aligned_segment.query_name
                reason, sequence, base_qualities = self._filter_and_extract_alignment(
                    pysam_aligned_segment
                )
                if reason is not None:
                    logger.debug("Skipping read %r: %s", name, reason)
                    return None
        else:
            name = pysam_aligned_segment.query_name
            reason, sequence, base_qualities = self._filter_and_extract_alignment(
                pysam_aligned_segment
            )
            if reason is not None:
                logger.debug("Skipping read %r: %s", name, reason)
                return None
            if cached_scan is not None:
                scanned = cached_scan
            else:
                scanned = _scan_cigar_for_locus(
                    cigartuples, ref_start, base0_start_inclusive, base0_end_exclusive
                )
                if cigar_key is not None and cigar_cache is not None and len(cigar_cache) < 4096:
                    cigar_cache[cigar_key] = scanned
                if scanned is None:
                    return None
            (
                reference_blocks,
                splice_junctions,
                ins_start,
                ins_end,
                cigar_query_len,
                locus_span,
            ) = scanned

        if base_qualities is None:
            base_qualities = [None] * len(sequence)
        elif isinstance(base_qualities, array.array) and base_qualities.typecode == "B":
            base_qualities = base_qualities.tobytes()

        if cigar_query_len != len(base_qualities):
            logger.warning(
                "Skipping read '%s' due to mismatch in length of positions (%d) and qualities (%d)"
                % (name, cigar_query_len, len(base_qualities))
            )
            return None

        if isinstance(sequence, bytes):
            sequence = sequence.decode("ascii")

        insertions = (
            {base0_start_inclusive: (ins_start, ins_end)}
            if ins_start is not None
            else {}
        )
        source_alignments = source_alignments_from_pysam(
            pysam_aligned_segment, name, library_id=library_id, cigar_string=cigar_str
        )
        is_primary = not (
            pysam_aligned_segment.is_secondary or pysam_aligned_segment.is_supplementary
        )
        is_secondary = bool(pysam_aligned_segment.is_secondary)
        return self._compact_locus_read_from_predecoded(
            pysam_aligned_segment,
            name=name,
            sequence=sequence,
            base_qualities=base_qualities,
            reference_blocks=reference_blocks,
            splice_junctions=splice_junctions,
            insertions=insertions,
            source_alignments=source_alignments,
            is_primary=is_primary,
            is_secondary=is_secondary,
            base0_start_inclusive=base0_start_inclusive,
            base0_end_exclusive=base0_end_exclusive,
            trimmed_base1_start=trimmed_base1_start,
            trimmed_ref=trimmed_ref,
            trimmed_alt=trimmed_alt,
            splice_clip_targets=splice_clip_targets,
            variant_clip_target=variant_clip_target,
            pending_clips=pending_clips,
            indel_reference_resolver=indel_reference_resolver,
            precomputed_locus_span=locus_span,
        )

    @staticmethod
    def _locus_read_sort_key(locus_read):
        return locus_read_sort_key(locus_read)

    @staticmethod
    def _base_tokens_from_locus_read(locus_read):
        return base_tokens_from_locus_read(locus_read)

    @staticmethod
    def _translate_read_interval(locus_read, index_to_key, merged_index_by_key):
        return translate_read_interval(locus_read, index_to_key, merged_index_by_key)

    @classmethod
    def _merge_locus_read_pair(cls, first, second):
        tokenize = (
            base_tokens_from_locus_read
            if cls._base_tokens_from_locus_read is ReadCollector._base_tokens_from_locus_read
            else cls._base_tokens_from_locus_read
        )
        translate = (
            translate_read_interval
            if cls._translate_read_interval is ReadCollector._translate_read_interval
            else cls._translate_read_interval
        )
        return merge_locus_read_pair(
            first,
            second,
            tokenize=tokenize,
            translate_interval=translate,
        )

    @classmethod
    def _merge_overlapping_locus_reads(cls, reads):
        sort_key = (
            locus_read_sort_key
            if cls._locus_read_sort_key is ReadCollector._locus_read_sort_key
            else cls._locus_read_sort_key
        )
        merge_pair = (
            merge_locus_read_pair
            if (
                cls._merge_locus_read_pair.__func__ is ReadCollector._merge_locus_read_pair.__func__
                and cls._base_tokens_from_locus_read is ReadCollector._base_tokens_from_locus_read
                and cls._translate_read_interval is ReadCollector._translate_read_interval
            )
            else cls._merge_locus_read_pair
        )
        return merge_overlapping_locus_reads(
            reads,
            sort_key=sort_key,
            merge_pair=merge_pair,
        )

    def get_locus_reads(
        self,
        alignment_file,
        chromosome,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        library_id=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        indel_reference_resolver=None,
    ):
        """Return ``LocusRead`` objects overlapping a locus.

        See ``collect_locus_reads_with_optional_compaction`` for parameters.
        Each read has its own ``reference_positions`` list.
        """
        return self.collect_locus_reads_with_optional_compaction(
            alignment_file=alignment_file,
            chromosome=chromosome,
            base0_start_inclusive=base0_start_inclusive,
            base0_end_exclusive=base0_end_exclusive,
            trimmed_base1_start=trimmed_base1_start,
            trimmed_ref=trimmed_ref,
            trimmed_alt=trimmed_alt,
            compact=False,
            library_id=library_id,
            splice_clip_targets=splice_clip_targets,
            variant_clip_target=variant_clip_target,
            indel_reference_resolver=indel_reference_resolver,
        )

    def observe_unmapped_activity(
        self,
        accumulator: LocusActivityAccumulator,
        aligned_segment,
    ) -> None:
        """Record OEA unmapped-mate signal from an unmapped record placed at a locus."""
        if accumulator.has_unmapped_mate_reads:
            return
        flag = getattr(aligned_segment, "flag", 0)
        if (
            (flag & 0x4)
            and (flag & 0x1)
            and not (flag & 0x8)
            and not (flag & 0x200)
            and (self.use_duplicate_reads or not (flag & 0x400))
        ):
            accumulator.has_unmapped_mate_reads = True

    def observe_mapped_activity(
        self,
        accumulator: LocusActivityAccumulator,
        aligned_segment,
        base0_start_inclusive: int,
        base0_end_exclusive: int,
        *,
        already_filtered: bool = False,
        sequence: str | None = None,
        base_qualities=None,
        splice_junctions=None,
    ) -> None:
        """Record read length and breakpoint signals from one overlapping mapped alignment."""
        flag = getattr(aligned_segment, "flag", 0)
        if not already_filtered:
            reject_mask = (
                0x4
                | 0x200
                | (0 if self.use_duplicate_reads else 0x400)
                | (0 if self.use_secondary_alignments else 0x100)
            )
            if flag & reject_mask:
                return
            mapq = getattr(aligned_segment, "mapping_quality", None)
            if mapq is not None and mapq < self.min_mapping_quality:
                return
            if self.read_filter is not None and not self.read_filter(aligned_segment):
                return

        qlen = getattr(aligned_segment, "query_length", None)
        if not isinstance(qlen, int) or qlen <= 0:
            seq_val = sequence if sequence is not None else getattr(aligned_segment, "query_sequence", None)
            qlen = len(seq_val) if seq_val else 0
        if qlen > accumulator.max_read_length:
            accumulator.max_read_length = qlen

        if not accumulator.has_unmapped_mate_reads and (flag & 0x9) == 0x9:
            accumulator.has_unmapped_mate_reads = True

        if not accumulator.has_split_alignments:
            if hasattr(aligned_segment, "has_tag") and aligned_segment.has_tag("SA"):
                own_contig = getattr(aligned_segment, "reference_name", None)
                own_strand = "-" if getattr(aligned_segment, "is_reverse", False) else "+"
                sa_lo = base0_start_inclusive - SV_BREAKPOINT_WINDOW
                sa_hi = base0_end_exclusive + SV_BREAKPOINT_WINDOW
                try:
                    entries = sa_entries(aligned_segment.get_tag("SA"))
                except ValueError:
                    entries = ()
                for sa_contig, sa_start, sa_strand, _cigar, _mapq, _nm in entries:
                    if (
                        sa_contig == own_contig
                        and sa_strand == own_strand
                        and sa_lo <= sa_start <= sa_hi
                    ):
                        accumulator.has_split_alignments = True
                        break
            elif flag & 0x800:
                ref_start = getattr(aligned_segment, "reference_start", None)
                ref_end = getattr(aligned_segment, "reference_end", None)
                lo_bp = base0_start_inclusive - SV_MAX_BREAKPOINT_SHIFT
                hi_bp = base0_end_exclusive + SV_MAX_BREAKPOINT_SHIFT
                if (isinstance(ref_start, int) and lo_bp <= ref_start <= hi_bp) or (
                    isinstance(ref_end, int) and lo_bp <= ref_end <= hi_bp
                ):
                    accumulator.has_split_alignments = True

        if not accumulator.has_event_splice_skip and base0_end_exclusive > base0_start_inclusive:
            junctions = splice_junctions
            if junctions is None:
                cigar = getattr(aligned_segment, "cigartuples", None)
                ref_start = getattr(aligned_segment, "reference_start", None)
                if cigar and isinstance(ref_start, int) and ref_start >= 0:
                    r_pos = ref_start
                    for op, length in cigar:
                        if op == 3:
                            r_end = r_pos + length
                            if (
                                abs(r_pos - base0_start_inclusive) <= SV_MAX_BREAKPOINT_SHIFT
                                and abs(r_end - base0_end_exclusive) <= SV_MAX_BREAKPOINT_SHIFT
                            ):
                                accumulator.has_event_splice_skip = True
                                break
                            r_pos = r_end
                        elif op in (0, 2, 7, 8):
                            r_pos += length
            elif junctions:
                for r_pos, r_end in junctions:
                    if (
                        abs(r_pos - base0_start_inclusive) <= SV_MAX_BREAKPOINT_SHIFT
                        and abs(r_end - base0_end_exclusive) <= SV_MAX_BREAKPOINT_SHIFT
                    ):
                        accumulator.has_event_splice_skip = True
                        break

        if not accumulator.has_unconsumed_soft_clips and qlen >= MIN_CLIP_CONSENSUS_BASES:
            q_aln_start = getattr(aligned_segment, "query_alignment_start", 0)
            q_aln_end = getattr(aligned_segment, "query_alignment_end", qlen)
            ref_start = getattr(aligned_segment, "reference_start", None)
            ref_end = getattr(aligned_segment, "reference_end", None)
            lo_bp = base0_start_inclusive - SV_MAX_BREAKPOINT_SHIFT
            hi_bp = base0_end_exclusive + SV_MAX_BREAKPOINT_SHIFT
            left_near = (
                isinstance(q_aln_start, int)
                and q_aln_start >= MIN_CLIP_CONSENSUS_BASES
                and isinstance(ref_start, int)
                and lo_bp <= ref_start <= hi_bp
            )
            right_near = (
                isinstance(q_aln_end, int)
                and (qlen - q_aln_end) >= MIN_CLIP_CONSENSUS_BASES
                and isinstance(ref_end, int)
                and lo_bp <= ref_end <= hi_bp
            )
            if left_near or right_near:
                seq = sequence if sequence is not None else getattr(aligned_segment, "query_sequence", None)
                if isinstance(seq, bytes):
                    seq = seq.decode("ascii")
                if seq:
                    quals = base_qualities if base_qualities is not None else getattr(aligned_segment, "query_qualities", None)
                    if quals is None:
                        quals = [None] * len(seq)
                    is_rev = bool(getattr(aligned_segment, "is_reverse", False))
                    calibration = self.calibration_for_read(aligned_segment)
                    extra_adapters = self._extra_adapter_sequences(aligned_segment)
                    if left_near:
                        s_lo, s_hi = screen_terminal_soft_clip(
                            seq,
                            quals,
                            0,
                            q_aln_start,
                            side="left",
                            extra_adapters=extra_adapters,
                            clip_reference=self.clip_reference,
                            trim_adapters=self.trim_adapters,
                            trim_poly_a=self.trim_poly_a,
                            is_reverse=is_rev,
                            calibration=calibration,
                        )
                        if s_hi - s_lo >= MIN_CLIP_CONSENSUS_BASES:
                            accumulator.has_unconsumed_soft_clips = True
                    if right_near and not accumulator.has_unconsumed_soft_clips:
                        s_lo, s_hi = screen_terminal_soft_clip(
                            seq,
                            quals,
                            q_aln_end,
                            len(seq),
                            side="right",
                            extra_adapters=extra_adapters,
                            clip_reference=self.clip_reference,
                            trim_adapters=self.trim_adapters,
                            trim_poly_a=self.trim_poly_a,
                            is_reverse=is_rev,
                            calibration=calibration,
                        )
                        if s_hi - s_lo >= MIN_CLIP_CONSENSUS_BASES:
                            accumulator.has_unconsumed_soft_clips = True

    def collect_locus_reads_with_optional_compaction(
        self,
        alignment_file,
        chromosome,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        compact=False,
        library_id=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        records=None,
        indel_reference_resolver=None,
        locus_activity_accumulator: LocusActivityAccumulator | None = None,
    ):
        """
        Collect public LocusReads or compact internal equivalents.

        An optional iterator of indexed records can restrict acquisition
        independently of the interval whose alleles are being measured.

        If `merge_overlapping_fragments` is enabled then overlapping paired-end
        reads from the same fragment are conservatively merged so downstream
        assembly sees one fragment-spanning sequence instead of double-counting
        the overlap. The number of sequenced segments is retained on each
        merged LocusRead via `source_read_count`.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile

        chromosome : str

        base0_start_inclusive : int
            Start of genomic interval, base 0 and inclusive

        base0_end_exclusive : int
            End of genomic interval, base 0 and exclusive

        ``compact=False`` returns the public list-backed LocusRead form;
        ``compact=True`` returns internal block-backed observations. The main
        pipeline selects compact storage only when collection hooks are
        unmodified. Compaction drops each per-base coordinate list after
        converting it to a handful of aligned blocks.
        """
        if self.read_end_profile == "auto":
            return self.resolve_for_alignment(alignment_file).collect_locus_reads_with_optional_compaction(
                alignment_file=alignment_file,
                chromosome=chromosome,
                base0_start_inclusive=base0_start_inclusive,
                base0_end_exclusive=base0_end_exclusive,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
                compact=compact,
                library_id=library_id,
                splice_clip_targets=splice_clip_targets,
                variant_clip_target=variant_clip_target,
                records=records,
                indel_reference_resolver=indel_reference_resolver,
                locus_activity_accumulator=locus_activity_accumulator,
            )
        logger.debug(
            "Gathering reads at locus %s:%d-%d",
            chromosome,
            base0_start_inclusive,
            base0_end_exclusive,
        )
        reads = []
        pending_clips = [] if self.soft_clips == "auto" else None
        total_count = 0
        # Deep reads repeat the same coordinates millions of times. Share only
        # immutable integers, never lists or read evidence, through a cache
        # local to this call. Every cached integer is already held by a read,
        # so the cache adds only table slots, and its size is bounded by the
        # reference span of reads at this locus.
        shared_positions = {} if not compact else None
        has_stock_segment_hook = (
            type(self).locus_read_from_pysam_aligned_segment
            is ReadCollector.locus_read_from_pysam_aligned_segment
            and "locus_read_from_pysam_aligned_segment" not in self.__dict__
        )
        use_inline_sharing = shared_positions is not None and has_stock_segment_hook
        use_direct_compact = compact and has_stock_segment_hook

        # check overlap against wider overlap to make sure we don't miss
        # any reads
        base0_pos_before_start = max(0, base0_start_inclusive - 1)
        base0_pos_after_end = base0_end_exclusive + 1
        cigar_cache = {} if has_stock_segment_hook else None
        has_stock_fast_filter = (
            has_stock_segment_hook
            and type(self).alignment_filter_reason is ReadCollector.alignment_filter_reason
            and "alignment_filter_reason" not in self.__dict__
            and self.read_filter is None
            and not logger.isEnabledFor(logging.DEBUG)
        )
        reject_flag_mask = (
            0x4
            | 0x200
            | (0 if self.use_duplicate_reads else 0x400)
            | (0 if self.use_secondary_alignments else 0x100)
        )
        min_mapq = self.min_mapping_quality
        if records is None:
            records = alignment_file.fetch(chromosome, base0_pos_before_start, base0_pos_after_end)
        for aligned_segment in records:
            total_count += 1
            if locus_activity_accumulator is not None and (
                getattr(aligned_segment, "flag", 0) & 0x4
            ):
                self.observe_unmapped_activity(locus_activity_accumulator, aligned_segment)
                continue
            if (
                has_stock_fast_filter
                and type(aligned_segment) is AlignedSegment
                and (
                    (aligned_segment.flag & reject_flag_mask)
                    or aligned_segment.mapping_quality < min_mapq
                )
            ):
                continue
            # we get a significant speed up if we skip reads that have spliced
            # out the entire interval of interest. this is redundant with the
            # attempt to find mapping positions in
            #   self.locus_read_from_pysam_aligned_segment
            # but we do it here to skip the function call overhead for loci
            # where ~1M reads are mapped
            if (
                aligned_segment.get_overlap(base0_pos_before_start, base0_pos_after_end)
                == 0
            ):
                continue
            if locus_activity_accumulator is not None:
                self.observe_mapped_activity(
                    locus_activity_accumulator,
                    aligned_segment,
                    base0_start_inclusive,
                    base0_end_exclusive,
                    already_filtered=has_stock_fast_filter and type(aligned_segment) is AlignedSegment,
                )
            if use_direct_compact:
                read = self._compact_locus_read_from_pysam_aligned_segment(
                    aligned_segment,
                    base0_start_inclusive=base0_start_inclusive,
                    base0_end_exclusive=base0_end_exclusive,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    library_id=library_id,
                    splice_clip_targets=splice_clip_targets,
                    variant_clip_target=variant_clip_target,
                    pending_clips=pending_clips,
                    cigar_cache=cigar_cache,
                    indel_reference_resolver=indel_reference_resolver,
                )
                if read is not None:
                    reads.append(read)
                continue
            if use_inline_sharing:
                read = self.locus_read_from_pysam_aligned_segment(
                    aligned_segment,
                    base0_start_inclusive=base0_start_inclusive,
                    base0_end_exclusive=base0_end_exclusive,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    shared_positions=shared_positions,
                    library_id=library_id,
                    splice_clip_targets=splice_clip_targets,
                    variant_clip_target=variant_clip_target,
                    pending_clips=pending_clips,
                    indel_reference_resolver=indel_reference_resolver,
                    cigar_cache=cigar_cache,
                )
            else:
                extra_kwargs = {"library_id": library_id} if library_id is not None else {}
                read = self.locus_read_from_pysam_aligned_segment(
                    aligned_segment,
                    base0_start_inclusive=base0_start_inclusive,
                    base0_end_exclusive=base0_end_exclusive,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    **extra_kwargs,
                )
            if read is not None:
                if compact:
                    read = _CompactLocusRead.from_locus_read(read)
                elif not use_inline_sharing and shared_positions is not None:
                    self.share_reference_positions(read, shared_positions)
                reads.append(read)
        # Release the per-call coordinate table before mate merging; merging
        # builds fresh token lists and does not need the table.
        if shared_positions is not None:
            shared_positions.clear()
            shared_positions = None
        logger.debug(
            "Kept %d/%d reads overlapping locus %s:%d-%d",
            len(reads),
            total_count,
            chromosome,
            base0_start_inclusive,
            base0_end_exclusive,
        )
        if self.merge_overlapping_fragments:
            reads = self._merge_overlapping_locus_reads(reads)
            logger.debug(
                "Merged overlapping paired reads into %d locus reads",
                len(reads),
            )
        if pending_clips:
            self._apply_consensus_soft_clips(reads, pending_clips)
        return reads

    def resolve_contig(
            self, alignment_file: AlignmentFile, contig: str | int, *,
            reference_name: str | None = None) -> ContigResolution:
        """
        Resolve a supplied name against an alignment's actual vocabulary.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile
            Open alignment input with an immutable reference vocabulary.
        contig : str or int
            Supplied source name. Exact matches take precedence over aliases.
        reference_name : str, optional
            Assembly spelling context; required for assembly-specific aliases.

        Returns
        -------
        varcode.ContigResolution
            Exact, unique alias, ambiguous, missing or unavailable outcome.
            No annotation lookup, sequence validation or liftover is performed.
            Indexes are reused across queries in a bounded header/context cache.
        """
        return resolve_reference_contig(self._contig_cache.resolver(alignment_file, reference_name), contig)

    def resolve_variant_contig(self, variant: Variant, alignment_file: AlignmentFile) -> ContigResolution:
        """Resolve the original variant name using its declared assembly context."""
        return self.resolve_contig(alignment_file, variant_source_contig(variant),
                                   reference_name=variant_reference_name(variant))

    def locus_reads_overlapping_variant(
            self, alignment_file: AlignmentFile, variant: Variant,
            chromosome: str | None = None) -> list[LocusRead]:
        """Return public locus reads; unresolved contigs raise UnresolvedContigError.

        An explicit ``chromosome`` overrides the source name but must still
        resolve against the alignment vocabulary. No coordinate conversion is
        performed. Empty results mean a resolved locus had no eligible reads.
        """
        return self._locus_reads_overlapping_variant(
            alignment_file=alignment_file,
            variant=variant,
            chromosome=chromosome,
            compact=False,
        )

    def _locus_reads_overlapping_variant(
            self,
            alignment_file,
            variant,
            chromosome=None,
            compact=False,
            library_id=None,
            locus_activity_accumulator: LocusActivityAccumulator | None = None):
        """
        Find reads in the given SAM/BAM file which overlap the given variant and
        return them as a list of LocusRead objects.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile

        variant : varcode.Variant

        chromosome : str or None

        Returns sequence of LocusRead objects.
        """
        # Validate before consulting annotation or the alignment handle.
        require_literal_variant(variant)
        resolution = (self.resolve_variant_contig(variant, alignment_file) if chromosome is None else
                      self.resolve_contig(alignment_file, chromosome, reference_name=variant_reference_name(variant)))
        chromosome = require_resolved_contig(resolution, alignment_file)

        logger.info("Gathering reads for %s", getattr(variant, "short_description", None) or "%s:%s %s>%s" % (
            variant.contig, variant.start, variant.ref, variant.alt))

        locus = LiteralVariantLocus.from_variant(variant)
        kwargs = dict(alignment_file=alignment_file, chromosome=chromosome, **locus.collection_arguments())
        if library_id is not None:
            kwargs["library_id"] = library_id
        has_stock_get_locus_reads = (
            type(self).get_locus_reads is ReadCollector.get_locus_reads
            and "get_locus_reads" not in self.__dict__
        )
        if compact or has_stock_get_locus_reads:
            if self.soft_clips == "auto":
                kwargs["splice_clip_targets"] = _LazyClipTarget(
                    _annotated_splice_clip_targets_for_variant, variant
                )
            if self.soft_clips != "none":
                kwargs["variant_clip_target"] = _LazyClipTarget(
                    variant_clip_target_for_variant, variant
                )
            if len(kwargs["trimmed_ref"]) != len(kwargs["trimmed_alt"]):
                kwargs["indel_reference_resolver"] = _reference_slice_resolver_for_variant(
                    variant, clip_reference=self.clip_reference
                )
        if compact:
            return self.collect_locus_reads_with_optional_compaction(
                compact=True,
                locus_activity_accumulator=locus_activity_accumulator,
                **kwargs,
            )
        if locus_activity_accumulator is not None and has_stock_get_locus_reads:
            return self.collect_locus_reads_with_optional_compaction(
                compact=False,
                locus_activity_accumulator=locus_activity_accumulator,
                **kwargs,
            )
        return self.get_locus_reads(**kwargs)

    def _can_use_compact_evidence_path(self):
        """Use compact reads only when no collection hook is overridden.

        Subclasses and instance-level overrides of the LocusRead hooks
        receive the public list-backed LocusRead objects they expect.
        """
        return type(self) is ReadCollector and not any(
            name in self.__dict__
            for name in (
                "locus_reads_overlapping_variant",
                "get_locus_reads",
                "locus_read_from_pysam_aligned_segment",
                "_merge_overlapping_locus_reads",
            )
        )

    def allele_reads_overlapping_variant(self, variant, alignment_file, *, library_id=None):
        """
        Find reads in the given SAM/BAM file (or PooledAlignmentFiles) which
        overlap the given variant and return them as a list of AlleleRead objects.

        Parameters
        ----------
        variant : varcode.Variant

        alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
            Aligned RNA reads

        library_id : str or None
            Optional technical-library provenance label scoped onto segment IDs.

        Returns sequence of AlleleRead objects.
        """
        from .sample_manifest import PooledAlignmentFiles

        if isinstance(alignment_file, PooledAlignmentFiles):
            pooled_reads = []
            for lib_id, lib_bam in alignment_file.libraries:
                pooled_reads.extend(
                    self.allele_reads_overlapping_variant(
                        variant=variant,
                        alignment_file=lib_bam,
                        library_id=lib_id,
                    )
                )
            return pooled_reads

        if self.read_end_profile == "auto":
            return self.resolve_for_alignment(alignment_file).allele_reads_overlapping_variant(
                variant=variant,
                alignment_file=alignment_file,
                library_id=library_id,
            )

        if self._can_use_compact_evidence_path():
            locus_reads = self._locus_reads_overlapping_variant(
                alignment_file=alignment_file,
                variant=variant,
                compact=True,
                library_id=library_id,
            )
        elif library_id is None:
            locus_reads = self.locus_reads_overlapping_variant(
                alignment_file=alignment_file,
                variant=variant,
            )
        else:
            locus_reads = self._locus_reads_overlapping_variant(
                alignment_file=alignment_file,
                variant=variant,
                compact=False,
                library_id=library_id,
            )
        return allele_reads_from_locus_reads(locus_reads)

    def read_evidence_and_activity_for_variant(
        self, variant: Variant, alignment_file: AlignmentFile, *, library_id: str | None = None
    ) -> tuple[ReadEvidence, LocusReadActivity]:
        """Collect ``ReadEvidence`` and ``LocusReadActivity`` for one variant in a single BAM fetch."""
        from .sample_manifest import PooledAlignmentFiles

        if isinstance(alignment_file, PooledAlignmentFiles):
            pooled_reads = []
            combined_activity = LocusReadActivity()
            for lib_id, lib_bam in alignment_file.libraries:
                ev, act = self.read_evidence_and_activity_for_variant(
                    variant=variant,
                    alignment_file=lib_bam,
                    library_id=lib_id,
                )
                pooled_reads.extend(ev.ref_reads)
                pooled_reads.extend(ev.alt_reads)
                pooled_reads.extend(ev.other_reads)
                combined_activity = combined_activity.merged_with(act)
            return ReadEvidence.from_variant_and_allele_reads(variant, pooled_reads), combined_activity

        if self.read_end_profile == "auto":
            return self.resolve_for_alignment(alignment_file).read_evidence_and_activity_for_variant(
                variant=variant,
                alignment_file=alignment_file,
                library_id=library_id,
            )

        if not self.supports_windowed_evidence_fetch():
            evidence = (
                self.read_evidence_for_variant(variant, alignment_file)
                if library_id is None
                else self.read_evidence_for_variant(
                    variant=variant, alignment_file=alignment_file, library_id=library_id
                )
            )
            max_len = max(
                (
                    len(r.prefix) + len(r.allele) + len(r.suffix)
                    for r in (*evidence.ref_reads, *evidence.alt_reads, *evidence.other_reads)
                ),
                default=0,
            )
            return evidence, LocusReadActivity(max_read_length=max_len)

        if self._should_try_parakeet_for_alignment(alignment_file):
            return self.collect_single_variant_evidence_with_optional_parakeet(
                variant=variant,
                alignment_file=alignment_file,
                library_id=library_id,
                collect_activity=True,
            )
        accumulator = LocusActivityAccumulator()
        locus_reads = self._locus_reads_overlapping_variant(
            alignment_file=alignment_file,
            variant=variant,
            compact=True,
            library_id=library_id,
            locus_activity_accumulator=accumulator,
        )
        allele_reads = allele_reads_from_locus_reads(locus_reads)
        return ReadEvidence.from_variant_and_allele_reads(variant, allele_reads), accumulator.freeze()

    def read_evidence_for_variant(
        self, variant: Variant, alignment_file: AlignmentFile, *, library_id: str | None = None
    ) -> ReadEvidence:
        """
        Find reads in the given SAM/BAM file (or PooledAlignmentFiles) which
        overlap the given variant and return them as a ReadEvidence object,
        which splits the reads into ref/alt/other groups.

        Parameters
        ----------
        variant : varcode.Variant

        alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
            Aligned RNA reads

        Returns
        -------
        ReadEvidence
            Eligible observations split by reference, alternate and other allele.

        Raises
        ------
        UnresolvedContigError
            The original variant name has no unique target in the alignment
            header. This is unmeasured RNA support, not an empty ReadEvidence.
        """
        if self._should_try_parakeet_for_alignment(alignment_file):
            if self.read_end_profile == "auto":
                return self.resolve_for_alignment(alignment_file).read_evidence_for_variant(
                    variant=variant,
                    alignment_file=alignment_file,
                    library_id=library_id,
                )
            evidence, _ = self.collect_single_variant_evidence_with_optional_parakeet(
                variant=variant,
                alignment_file=alignment_file,
                library_id=library_id,
                collect_activity=False,
            )
            return evidence
        allele_reads = self.allele_reads_overlapping_variant(
            variant=variant, alignment_file=alignment_file, library_id=library_id
        )
        return ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)

    def collect_single_variant_evidence_with_optional_parakeet(
        self,
        *,
        variant: Variant,
        alignment_file: AlignmentFile,
        library_id: str | None = None,
        collect_activity: bool = False,
    ) -> tuple[ReadEvidence, LocusReadActivity]:
        """Collect single-variant ``ReadEvidence`` (and optional activity) with optional Parakeet."""
        require_literal_variant(variant)
        resolution = self.resolve_variant_contig(variant, alignment_file)
        chromosome = require_resolved_contig(resolution, alignment_file)
        logger.info(
            "Gathering reads for %s",
            getattr(variant, "short_description", None)
            or "%s:%s %s>%s" % (variant.contig, variant.start, variant.ref, variant.alt),
        )
        locus = LiteralVariantLocus.from_variant(variant)
        args = locus.collection_arguments()
        v_before = max(0, args["base0_start_inclusive"] - 1)
        v_after = args["base0_end_exclusive"] + 1
        splice_clip_targets = (
            _LazyClipTarget(_annotated_splice_clip_targets_for_variant, variant)
            if self.soft_clips == "auto"
            else None
        )
        variant_clip_target = (
            _LazyClipTarget(variant_clip_target_for_variant, variant)
            if self.soft_clips != "none"
            else None
        )
        indel_reference_resolver = (
            _reference_slice_resolver_for_variant(variant, clip_reference=self.clip_reference)
            if len(args["trimmed_ref"]) != len(args["trimmed_alt"])
            else None
        )

        reject_mask = (
            0x4
            | 0x200
            | (0 if self.use_duplicate_reads else 0x400)
            | (0 if self.use_secondary_alignments else 0x100)
        )
        min_mapq = self.min_mapping_quality
        accumulator = LocusActivityAccumulator() if collect_activity else None
        mapped_segments = []
        for seg in alignment_file.fetch(chromosome, v_before, v_after):
            seg_flag = getattr(seg, "flag", 0)
            if seg_flag & 0x4:
                if accumulator is not None:
                    self.observe_unmapped_activity(accumulator, seg)
                continue
            if (seg_flag & reject_mask) or getattr(seg, "mapping_quality", 0) < min_mapq:
                continue
            mapped_segments.append(seg)

        mode = getattr(self, "use_parakeet", "auto")
        if mode is True or len(mapped_segments) >= PARAKEET_MIN_BATCH_READS:
            references = tuple(getattr(alignment_file, "references", ()) or ()) or None
            parakeet_out = collect_windowed_batch_with_parakeet(
                self,
                [(variant, v_before, v_after, args)],
                mapped_segments,
                references=references,
                library_id=library_id,
                per_variant_qnames=None,
                per_variant_splice_targets=[splice_clip_targets],
                per_variant_clip_targets=[variant_clip_target],
                per_variant_indel_resolvers=[indel_reference_resolver],
                per_variant_activity=[accumulator] if accumulator is not None else None,
                include_consensus_clips=True,
            )
            if parakeet_out is not None:
                entry = parakeet_out[0]
                if accumulator is not None:
                    return entry[1], entry[2]
                return entry[1], LocusReadActivity()

        locus_reads = self.collect_locus_reads_with_optional_compaction(
            alignment_file=alignment_file,
            chromosome=chromosome,
            compact=True,
            library_id=library_id,
            splice_clip_targets=splice_clip_targets,
            variant_clip_target=variant_clip_target,
            records=mapped_segments,
            indel_reference_resolver=indel_reference_resolver,
            locus_activity_accumulator=accumulator,
            **args,
        )
        allele_reads = allele_reads_from_locus_reads(locus_reads)
        evidence = ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)
        return evidence, (accumulator.freeze() if accumulator is not None else LocusReadActivity())

    def allele_reads_supporting_variant(self, variant: Variant, alignment_file: AlignmentFile) -> list[AlleleRead]:
        """
        Gather AlleleRead objects which contain the same allele as the variant.

        Parameters
        ----------
        variant : varcode.Variant

        alignment_file : pysam.AlignmentFile
            Aligned RNA reads

        Returns list of AlleleRead
        """
        read_evidence = self.read_evidence_for_variant(
            variant=variant, alignment_file=alignment_file
        )
        return read_evidence.alt_reads

    def supports_windowed_evidence_fetch(self):
        """Return whether this collector can safely batch nearby variants into one BAM fetch."""
        return (
            self._can_use_compact_evidence_path()
            and ReadCollector.read_evidence_for_variant is _STOCK_READ_EVIDENCE_FOR_VARIANT
            and ReadCollector.allele_reads_overlapping_variant
            is _STOCK_ALLELE_READS_OVERLAPPING_VARIANT
            and ReadCollector.collect_locus_reads_with_optional_compaction
            is _STOCK_COLLECT_LOCUS_READS
            and not any(
                name in self.__dict__
                for name in (
                    "read_evidence_for_variant",
                    "allele_reads_overlapping_variant",
                    "collect_locus_reads_with_optional_compaction",
                )
            )
        )

    def _should_try_parakeet_for_alignment(self, alignment_file) -> bool:
        """Return whether columnar Parakeet read collection is eligible for ``alignment_file``."""
        mode = getattr(self, "use_parakeet", "auto")
        if mode is False:
            return False
        if not self.supports_windowed_evidence_fetch():
            return False
        if (
            type(self).alignment_filter_reason is not ReadCollector.alignment_filter_reason
            or "alignment_filter_reason" in self.__dict__
        ):
            return False
        if not isinstance(alignment_file, AlignmentFile):
            return False
        if mode is True:
            if not parakeet_alignment_available():
                raise ImportError(
                    "ReadCollector(use_parakeet=True) requires parakeet>=2.3 "
                    "with parakeet.alignment (install via 'pip install isovar[parakeet]')"
                )
            return True
        return parakeet_alignment_available()

    def finalize_windowed_variant_reads(self, variant, reads, pending_clips):
        """Merge overlapping fragments, apply consensus soft clips, and build ``ReadEvidence``."""
        if self.merge_overlapping_fragments:
            reads = self._merge_overlapping_locus_reads(reads)
        if pending_clips:
            self._apply_consensus_soft_clips(reads, pending_clips)
        allele_reads = allele_reads_from_locus_reads(reads)
        return ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)

    def build_compact_locus_read_from_predecoded(
        self,
        pysam_aligned_segment,
        *,
        name,
        sequence,
        base_qualities,
        reference_blocks,
        splice_junctions,
        insertions,
        source_alignments,
        is_primary,
        is_secondary,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        pending_clips=None,
        precomputed_view=None,
        clip_screen_cache=None,
        indel_reference_resolver=None,
        precomputed_locus_span=None,
        has_soft_clips=None,
        precomputed_bounds=None,
        allele_matches_alt=None,
        has_sa_tag=None,
    ):
        """Build a ``CompactLocusRead`` reusing per-read decoded CIGAR/sequence/qualities (#89, #1088)."""
        return self._compact_locus_read_from_predecoded(
            pysam_aligned_segment,
            name=name,
            sequence=sequence,
            base_qualities=base_qualities,
            reference_blocks=reference_blocks,
            splice_junctions=splice_junctions,
            insertions=insertions,
            source_alignments=source_alignments,
            is_primary=is_primary,
            is_secondary=is_secondary,
            base0_start_inclusive=base0_start_inclusive,
            base0_end_exclusive=base0_end_exclusive,
            trimmed_base1_start=trimmed_base1_start,
            trimmed_ref=trimmed_ref,
            trimmed_alt=trimmed_alt,
            splice_clip_targets=splice_clip_targets,
            variant_clip_target=variant_clip_target,
            pending_clips=pending_clips,
            precomputed_view=precomputed_view,
            clip_screen_cache=clip_screen_cache,
            indel_reference_resolver=indel_reference_resolver,
            precomputed_locus_span=precomputed_locus_span,
            has_soft_clips=has_soft_clips,
            precomputed_bounds=precomputed_bounds,
            allele_matches_alt=allele_matches_alt,
            has_sa_tag=has_sa_tag,
        )

    def _compact_locus_read_from_predecoded(
        self,
        pysam_aligned_segment,
        *,
        name,
        sequence,
        base_qualities,
        reference_blocks,
        splice_junctions,
        insertions,
        source_alignments,
        is_primary,
        is_secondary,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        splice_clip_targets=None,
        variant_clip_target=None,
        pending_clips=None,
        precomputed_view=None,
        clip_screen_cache=None,
        indel_reference_resolver=None,
        precomputed_locus_span=None,
        has_soft_clips=None,
        precomputed_bounds=None,
        allele_matches_alt=None,
        has_sa_tag=None,
    ):
        """Build a ``CompactLocusRead`` reusing per-read decoded CIGAR/sequence/qualities (#89)."""
        reference_interval_size = base0_end_exclusive - base0_start_inclusive
        if reference_interval_size < 0:
            raise ValueError("Unexpected interval start after interval end")
        if precomputed_locus_span is None and splice_junctions and _junctions_overlap_interval(
            splice_junctions, base0_start_inclusive, base0_end_exclusive
        ):
            return None

        normalized_indel_interval = None
        if (
            trimmed_base1_start is not None
            and trimmed_ref is not None
            and trimmed_alt is not None
            and len(trimmed_ref) != len(trimmed_alt)
        ):
            normalized_indel_interval = self._left_aligned_indel_intervals_for_variant(
                pysam_aligned_segment=pysam_aligned_segment,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
                indel_reference_resolver=indel_reference_resolver,
            )

        clip_rescue = None
        missing_anchor = False
        ins_span = None
        if normalized_indel_interval is not None:
            read_base0_start_inclusive, read_base0_end_exclusive = normalized_indel_interval[0]
        elif precomputed_locus_span is not None:
            read_base0_start_inclusive, read_base0_end_exclusive, missing_anchor = precomputed_locus_span
            if reference_interval_size == 0 and insertions:
                ins_span = insertions.get(base0_start_inclusive)
        else:
            ins_span = insertions.get(base0_start_inclusive) if reference_interval_size == 0 else None
            read_base0_start_inclusive, read_base0_end_exclusive, missing_anchor = resolve_locus_query_span(
                reference_blocks,
                base0_start_inclusive,
                base0_end_exclusive,
                ins_start=None if ins_span is None else ins_span[0],
                ins_end=None if ins_span is None else ins_span[1],
            )

        if missing_anchor and has_soft_clips is False:
            return None

        out_blocks = reference_blocks
        out_junctions = splice_junctions
        should_try_clip_rescue = (
            has_soft_clips is not False
            and (
                missing_anchor
                or read_base0_start_inclusive is None
                or (
                    self.soft_clips != "none"
                    and variant_clip_target is not None
                    and normalized_indel_interval is None
                    and (reference_interval_size > 0 or ins_span is None)
                    and trimmed_alt is not None
                    and (
                        pysam_aligned_segment.query_alignment_start >= MIN_CLIP_RESCUE_BASES
                        or (len(sequence) - pysam_aligned_segment.query_alignment_end) >= MIN_CLIP_RESCUE_BASES
                    )
                    and (
                        not allele_matches_alt
                        if allele_matches_alt is not None
                        else sequence[read_base0_start_inclusive:read_base0_end_exclusive].upper()
                        != trimmed_alt.upper()
                    )
                )
            )
        )
        if should_try_clip_rescue:
            clip_rescue = self._try_soft_clip_variant_rescue(
                pysam_aligned_segment,
                sequence,
                base_qualities,
                out_blocks,
                variant_clip_target,
                precomputed_view=precomputed_view,
            )
            if clip_rescue is not None:
                read_base0_start_inclusive = clip_rescue.read_start
                read_base0_end_exclusive = clip_rescue.read_end
                normalized_indel_interval = None
                if clip_rescue.side == "right":
                    out_blocks = _truncate_reference_blocks_keep_coords(
                        out_blocks, 0, clip_rescue.read_start
                    )
                else:
                    out_blocks = _truncate_reference_blocks_keep_coords(
                        out_blocks, clip_rescue.read_end, len(sequence)
                    )
                if out_junctions:
                    out_junctions = _prune_junctions_to_blocks(out_junctions, out_blocks)
            elif missing_anchor:
                return None

        query_interval = (
            None if read_base0_start_inclusive is None
            else (read_base0_start_inclusive, read_base0_end_exclusive)
        )
        footprint = AlleleQualityFootprint.from_alignment_blocks(
            source_alignments[0],
            sequence,
            base_qualities,
            out_blocks,
            query_interval,
            None if normalized_indel_interval is None else normalized_indel_interval[1],
        )

        bounds = (
            precomputed_bounds
            if precomputed_bounds is not None
            else self._retained_read_bounds_with_limits(
                pysam_aligned_segment,
                len(sequence),
                query_interval,
                precomputed_view=precomputed_view,
            )
        )
        if bounds is None:
            return None
        retained_start, retained_end, view, view_start, view_end = bounds
        left_rescued = False
        right_rescued = False
        if clip_rescue is not None:
            if clip_rescue.side == "left":
                retained_start = min(retained_start, clip_rescue.retained_start)
                left_rescued = True
            else:
                retained_end = max(retained_end, clip_rescue.retained_end)
                right_rescued = True
            if view is not None:
                view = view._replace(start=retained_start, end=retained_end)
        out_sequence = sequence
        out_qualities = base_qualities
        if (
            splice_clip_targets is not None
            and self.soft_clips == "auto"
            and (
                (
                    (retained_start - view_start) >= _MIN_SPLICE_CLIP_SEED_MATCH
                    and retained_start == pysam_aligned_segment.query_alignment_start
                )
                or (
                    (view_end - retained_end) >= _MIN_SPLICE_CLIP_SEED_MATCH
                    and retained_end == pysam_aligned_segment.query_alignment_end
                )
            )
        ):
            resolved_splice_targets = _resolve_clip_target(splice_clip_targets)
            if resolved_splice_targets:
                (
                    retained_start,
                    retained_end,
                    out_blocks,
                    out_junctions,
                    left_rescue,
                    right_rescue,
                ) = _rescue_splice_clips(
                    sequence=sequence,
                    reference_blocks=out_blocks,
                    splice_junctions=out_junctions,
                    retained_start=retained_start,
                    retained_end=retained_end,
                    view_start=view_start,
                    view_end=view_end,
                    query_alignment_start=pysam_aligned_segment.query_alignment_start,
                    query_alignment_end=pysam_aligned_segment.query_alignment_end,
                    query_interval=query_interval,
                    splice_clip_targets=resolved_splice_targets,
                )
                if left_rescue is not None:
                    left_rescued = True
                if right_rescue is not None:
                    right_rescued = True
                if (left_rescue is not None or right_rescue is not None) and view is not None:
                    view = view._replace(start=retained_start, end=retained_end)
        if pending_clips is not None and self.soft_clips == "auto":
            self._record_pending_soft_clips(
                pending_clips,
                pysam_aligned_segment,
                sequence,
                base_qualities,
                out_blocks,
                retained_start,
                retained_end,
                view_start,
                view_end,
                source_alignments,
                left_rescued=left_rescued,
                right_rescued=right_rescued,
                clip_screen_cache=clip_screen_cache,
            )
        if retained_start != 0 or retained_end != len(sequence):
            out_sequence = sequence[retained_start:retained_end]
            out_blocks = _slice_reference_blocks(out_blocks, retained_start, retained_end)
            out_qualities = base_qualities[retained_start:retained_end]

        if read_base0_start_inclusive is not None:
            read_base0_start_inclusive -= retained_start
        if read_base0_end_exclusive is not None:
            read_base0_end_exclusive -= retained_start

        return _CompactLocusRead(
            name=name,
            sequence=out_sequence,
            reference_blocks=out_blocks,
            quality_scores=out_qualities,
            reference_base0_start_inclusive=base0_start_inclusive,
            reference_base0_end_exclusive=base0_end_exclusive,
            read_base0_start_inclusive=read_base0_start_inclusive,
            read_base0_end_exclusive=read_base0_end_exclusive,
            source_read_count=1,
            splice_junctions=out_junctions,
            source_alignments=source_alignments,
            source_alignment_paths=(
                ()
                if has_sa_tag is False
                else source_alignment_paths_from_pysam(
                    pysam_aligned_segment, source_alignments, query_interval
                )
            ),
            source_read_views=() if view is None else ((source_alignments[0], view),),
            source_allele_qualities=() if footprint is None else (footprint,),
            is_primary=is_primary,
            is_secondary=is_secondary,
        )

    def _collect_windowed_variant_batch(
        self,
        batch,
        chromosome,
        win_start,
        win_end,
        alignment_file,
        *,
        library_id=None,
        allowed_query_names_by_variant=None,
        include_consensus_clips: bool = True,
        collect_activity: bool = False,
    ):
        """Fetch one BAM window covering ``batch`` and yield ``(variant, ReadEvidence)`` or with activity.

        Decodes per-read filtering, CIGAR blocks, sequence, qualities, and
        ``source_alignments`` once per fetched BAM record across all variants
        in ``batch`` (#89, #922).
        """
        per_variant_reads = [[] for _ in batch]
        per_variant_activity = (
            [LocusActivityAccumulator() for _ in batch] if collect_activity else None
        )
        collect_consensus_clips = include_consensus_clips and self.soft_clips == "auto"
        per_variant_pending_clips = (
            [[] for _ in batch] if collect_consensus_clips else [None] * len(batch)
        )
        per_variant_splice_targets = [
            _LazyClipTarget(_annotated_splice_clip_targets_for_variant, variant)
            if self.soft_clips == "auto"
            else None
            for variant, _v_before, _v_after, _args in batch
        ]
        per_variant_clip_targets = [
            _LazyClipTarget(variant_clip_target_for_variant, variant)
            if self.soft_clips != "none"
            else None
            for variant, _v_before, _v_after, _args in batch
        ]
        per_variant_indel_resolvers = [
            _reference_slice_resolver_for_variant(variant, clip_reference=self.clip_reference)
            if len(args["trimmed_ref"]) != len(args["trimmed_alt"])
            else None
            for variant, _v_before, _v_after, args in batch
        ]
        per_variant_qnames = (
            [allowed_query_names_by_variant.get(variant) for variant, *_ in batch]
            if allowed_query_names_by_variant is not None
            else None
        )
        batch_qnames = (
            frozenset().union(*per_variant_qnames)
            if per_variant_qnames is not None and all(q is not None for q in per_variant_qnames)
            else None
        )
        fetched_records = alignment_file.fetch(chromosome, win_start, win_end)
        if self._should_try_parakeet_for_alignment(alignment_file):
            reject_mask = (
                0x4
                | 0x200
                | (0 if self.use_duplicate_reads else 0x400)
                | (0 if self.use_secondary_alignments else 0x100)
            )
            min_mapq = self.min_mapping_quality
            mapped_segments = []
            for seg in fetched_records:
                if batch_qnames is not None and seg.query_name not in batch_qnames:
                    continue
                seg_flag = getattr(seg, "flag", 0)
                if seg_flag & 0x4:
                    if per_variant_activity is not None:
                        seg_start = getattr(seg, "reference_start", None)
                        if seg_start is not None:
                            for idx, (_variant, v_before, v_after, _args) in enumerate(batch):
                                if v_before <= seg_start < v_after:
                                    self.observe_unmapped_activity(per_variant_activity[idx], seg)
                    continue
                if (seg_flag & reject_mask) or getattr(seg, "mapping_quality", 0) < min_mapq:
                    continue
                mapped_segments.append(seg)
            mode = getattr(self, "use_parakeet", "auto")
            if mode is True or len(mapped_segments) >= PARAKEET_MIN_BATCH_READS:
                references = tuple(getattr(alignment_file, "references", ()) or ()) or None
                parakeet_out = collect_windowed_batch_with_parakeet(
                    self,
                    batch,
                    mapped_segments,
                    references=references,
                    library_id=library_id,
                    per_variant_qnames=per_variant_qnames,
                    per_variant_splice_targets=per_variant_splice_targets,
                    per_variant_clip_targets=per_variant_clip_targets,
                    per_variant_indel_resolvers=per_variant_indel_resolvers,
                    per_variant_activity=per_variant_activity,
                    include_consensus_clips=include_consensus_clips,
                )
                if parakeet_out is not None:
                    yield from parakeet_out
                    return
            fetched_records = mapped_segments

        cigar_cache = {}
        for aligned_segment in fetched_records:
            if batch_qnames is not None and aligned_segment.query_name not in batch_qnames:
                continue
            seg_start = getattr(aligned_segment, "reference_start", None)
            if per_variant_activity is not None and (getattr(aligned_segment, "flag", 0) & 0x4):
                if seg_start is not None:
                    for idx, (_variant, v_before, v_after, _args) in enumerate(batch):
                        if v_before <= seg_start < v_after:
                            self.observe_unmapped_activity(
                                per_variant_activity[idx], aligned_segment
                            )
                continue
            seg_end = getattr(aligned_segment, "reference_end", None)
            overlapping = []
            for idx, (_variant, v_before, v_after, args) in enumerate(batch):
                if per_variant_qnames is not None:
                    qnames = per_variant_qnames[idx]
                    if qnames is not None and aligned_segment.query_name not in qnames:
                        continue
                if seg_start is not None and seg_end is not None and (
                    seg_start >= v_after or seg_end <= v_before
                ):
                    continue
                if aligned_segment.get_overlap(v_before, v_after) == 0:
                    continue
                overlapping.append((idx, v_before, v_after, args))
            if not overlapping:
                continue

            # Hoist read-level filtering and CIGAR/sequence decoding once per record (#89, #922).
            cigar_key = None
            decoded = None
            if type(aligned_segment) is AlignedSegment and seg_start is not None and seg_start >= 0:
                cigar_str = aligned_segment.cigarstring
                if cigar_str:
                    cigar_key = (seg_start, cigar_str)
                    decoded = cigar_cache.get(cigar_key)
            cigartuples = None
            if decoded is None:
                cigartuples = getattr(aligned_segment, "cigartuples", None)
                if not cigartuples or seg_start is None or seg_start < 0:
                    for idx, v_before, v_after, args in overlapping:
                        if per_variant_activity is not None:
                            self.observe_mapped_activity(
                                per_variant_activity[idx],
                                aligned_segment,
                                args["base0_start_inclusive"],
                                args["base0_end_exclusive"],
                            )
                        read = self._compact_locus_read_from_pysam_aligned_segment(
                            aligned_segment,
                            library_id=library_id,
                            splice_clip_targets=per_variant_splice_targets[idx],
                            variant_clip_target=per_variant_clip_targets[idx],
                            pending_clips=per_variant_pending_clips[idx],
                            indel_reference_resolver=per_variant_indel_resolvers[idx],
                            **args,
                        )
                        if read is not None:
                            per_variant_reads[idx].append(read)
                    continue

            name = aligned_segment.query_name
            reason, sequence, base_qualities = self._filter_and_extract_alignment(aligned_segment)
            if reason is not None:
                logger.debug("Skipping read %r: %s", name, reason)
                continue

            if decoded is None:
                decoded = _decode_cigar_once(cigartuples, seg_start)
                if cigar_key is not None and len(cigar_cache) < 4096:
                    cigar_cache[cigar_key] = decoded
            reference_blocks, splice_junctions, insertions, cigar_query_len = decoded
            if isinstance(sequence, bytes):
                sequence = sequence.decode("ascii")
            if base_qualities is None:
                base_qualities = [None] * len(sequence)
            elif isinstance(base_qualities, array.array) and base_qualities.typecode == "B":
                # Convert once per alignment so all variants in the window share immutable bytes.
                base_qualities = base_qualities.tobytes()
            if cigar_query_len != len(base_qualities):
                logger.warning(
                    "Skipping read '%s' due to mismatch in length of positions (%d) and qualities (%d)"
                    % (name, cigar_query_len, len(base_qualities))
                )
                continue

            source_alignments = source_alignments_from_pysam(
                aligned_segment, name, library_id=library_id
            )
            is_primary = not (aligned_segment.is_secondary or aligned_segment.is_supplementary)
            is_secondary = bool(aligned_segment.is_secondary)
            precomputed_view = (
                self.read_sequence_view(aligned_segment)
                if self.sequence_views_enabled and len(overlapping) > 1
                else None
            )
            clip_screen_cache = {} if (collect_consensus_clips and len(overlapping) > 1) else None

            for idx, v_before, v_after, args in overlapping:
                if per_variant_activity is not None:
                    self.observe_mapped_activity(
                        per_variant_activity[idx],
                        aligned_segment,
                        args["base0_start_inclusive"],
                        args["base0_end_exclusive"],
                        already_filtered=True,
                        sequence=sequence,
                        base_qualities=base_qualities,
                        splice_junctions=splice_junctions,
                    )
                read = self._compact_locus_read_from_predecoded(
                    aligned_segment,
                    name=name,
                    sequence=sequence,
                    base_qualities=base_qualities,
                    reference_blocks=reference_blocks,
                    splice_junctions=splice_junctions,
                    insertions=insertions,
                    source_alignments=source_alignments,
                    is_primary=is_primary,
                    is_secondary=is_secondary,
                    splice_clip_targets=per_variant_splice_targets[idx],
                    variant_clip_target=per_variant_clip_targets[idx],
                    pending_clips=per_variant_pending_clips[idx],
                    precomputed_view=precomputed_view,
                    clip_screen_cache=clip_screen_cache,
                    indel_reference_resolver=per_variant_indel_resolvers[idx],
                    **args,
                )
                if read is not None:
                    per_variant_reads[idx].append(read)

        for idx, ((variant, _v_before, _v_after, _args), reads, pending_clips) in enumerate(
            zip(batch, per_variant_reads, per_variant_pending_clips)
        ):
            if self.merge_overlapping_fragments:
                reads = self._merge_overlapping_locus_reads(reads)
            if pending_clips:
                self._apply_consensus_soft_clips(reads, pending_clips)
            allele_reads = allele_reads_from_locus_reads(reads)
            evidence = ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)
            if per_variant_activity is not None:
                yield variant, evidence, per_variant_activity[idx].freeze()
            else:
                yield variant, evidence

    def read_evidence_generator(
            self,
            variants: Iterable[Variant],
            alignment_file: AlignmentFile,
            *,
            library_id: str | None = None,
            allowed_query_names_by_variant: Mapping[Variant, frozenset[str] | set[str]] | None = None,
            include_consensus_clips: bool = True,
    ) -> Iterator[tuple[Variant, ReadEvidence]]:
        """
        Consumes a generator of varcode.Variant objects, collects read evidence
        for each variant from the alignment_file (or PooledAlignmentFiles), and
        generates a sequence of (Variant, ReadEvidence) pairs.

        Consecutive same-contig variants within a few kilobases share one BAM
        fetch window on the default compact path, preserving exact input order
        and per-variant error semantics.

        Parameters
        ----------
        variants : varcode.VariantCollection
            Variants which will be the keys of the result

        alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
            Aligned RNA reads

        library_id : str or None
            Optional technical-library provenance label scoped onto segment IDs.

        allowed_query_names_by_variant : mapping or None
            Optional per-variant set of SAM ``QNAME`` values to retain during
            windowed collection (requires ``include_consensus_clips=False``
            when ``soft_clips == "auto"`` so consensus flank rescue
            never loses peer fragments).

        include_consensus_clips : bool, optional
            When False, skip multi-fragment consensus soft-clip flank appending
            while keeping one-sided complex-variant and annotated splice-clip
            rescue intact. Used by germline phasing collection (#1025).

        Generates sequence of (varcode.Variant, ReadEvidence) pairs
        """
        from .sample_manifest import PooledAlignmentFiles

        if isinstance(alignment_file, PooledAlignmentFiles):
            variants_tuple = tuple(variants)
            per_library_streams = [
                self.read_evidence_generator(
                    variants=variants_tuple,
                    alignment_file=lib_bam,
                    library_id=lib_id,
                    allowed_query_names_by_variant=allowed_query_names_by_variant,
                    include_consensus_clips=include_consensus_clips,
                )
                for lib_id, lib_bam in alignment_file.libraries
            ]
            for entries in zip(*per_library_streams):
                variant = entries[0][0]
                combined_reads = []
                for _, evidence in entries:
                    combined_reads.extend(evidence.ref_reads)
                    combined_reads.extend(evidence.alt_reads)
                    combined_reads.extend(evidence.other_reads)
                yield variant, ReadEvidence.from_variant_and_allele_reads(
                    variant, combined_reads
                )
            return

        if self.read_end_profile == "auto":
            yield from self.resolve_for_alignment(alignment_file).read_evidence_generator(
                variants=variants,
                alignment_file=alignment_file,
                library_id=library_id,
                allowed_query_names_by_variant=allowed_query_names_by_variant,
                include_consensus_clips=include_consensus_clips,
            )
            return

        if not self.supports_windowed_evidence_fetch():
            for variant in variants:
                if library_id is None:
                    yield variant, self.read_evidence_for_variant(variant, alignment_file)
                else:
                    yield variant, self.read_evidence_for_variant(
                        variant=variant, alignment_file=alignment_file, library_id=library_id
                    )
            return

        effective_qnames = (
            allowed_query_names_by_variant
            if (
                allowed_query_names_by_variant is not None
                and (not include_consensus_clips or self.soft_clips != "auto")
            )
            else None
        )

        def _flush(batch, chrom, win_start, win_end):
            if len(batch) == 1 and effective_qnames is None and include_consensus_clips:
                variant = batch[0][0]
                yield variant, self.read_evidence_for_variant(
                    variant=variant, alignment_file=alignment_file, library_id=library_id
                )
            else:
                yield from self._collect_windowed_variant_batch(
                    batch,
                    chrom,
                    win_start,
                    win_end,
                    alignment_file,
                    library_id=library_id,
                    allowed_query_names_by_variant=effective_qnames,
                    include_consensus_clips=include_consensus_clips,
                )

        batch = []
        batch_chrom = None
        win_start = 0
        win_end = 0

        for variant in variants:
            try:
                require_literal_variant(variant)
                resolution = self.resolve_variant_contig(variant, alignment_file)
                chrom = require_resolved_contig(resolution, alignment_file)
                locus = LiteralVariantLocus.from_variant(variant)
                args = locus.collection_arguments()
            except Exception:
                # Flush any prior valid batch before letting this variant's error propagate.
                if batch:
                    yield from _flush(batch, batch_chrom, win_start, win_end)
                    batch = []
                raise

            v_before = max(0, args["base0_start_inclusive"] - 1)
            v_after = args["base0_end_exclusive"] + 1
            entry = (variant, v_before, v_after, args)

            if not batch:
                batch = [entry]
                batch_chrom = chrom
                win_start, win_end = v_before, v_after
                continue

            new_start = min(win_start, v_before)
            new_end = max(win_end, v_after)
            can_extend = (
                chrom == batch_chrom
                and len(batch) < WINDOWED_FETCH_MAX_BATCH
                and v_before <= win_end + WINDOWED_FETCH_MAX_GAP_BP
                and v_after >= win_start - WINDOWED_FETCH_MAX_GAP_BP
                and (new_end - new_start) <= WINDOWED_FETCH_MAX_SPAN_BP
            )
            if can_extend:
                batch.append(entry)
                win_start, win_end = new_start, new_end
            else:
                yield from _flush(batch, batch_chrom, win_start, win_end)
                batch = [entry]
                batch_chrom = chrom
                win_start, win_end = v_before, v_after

        if batch:
            yield from _flush(batch, batch_chrom, win_start, win_end)


    def read_evidence_and_activity_generator(
        self,
        variants: Iterable[Variant],
        alignment_file: AlignmentFile,
        *,
        library_id: str | None = None,
        allowed_query_names_by_variant: Mapping[Variant, frozenset[str] | set[str]] | None = None,
        include_consensus_clips: bool = True,
    ) -> Iterator[tuple[Variant, ReadEvidence, LocusReadActivity]]:
        """Yield ``(variant, ReadEvidence, LocusReadActivity)`` in one pass with zero extra seeks."""
        from .sample_manifest import PooledAlignmentFiles

        if isinstance(alignment_file, PooledAlignmentFiles):
            variants_tuple = tuple(variants)
            per_library_streams = [
                self.read_evidence_and_activity_generator(
                    variants=variants_tuple,
                    alignment_file=lib_bam,
                    library_id=lib_id,
                    allowed_query_names_by_variant=allowed_query_names_by_variant,
                    include_consensus_clips=include_consensus_clips,
                )
                for lib_id, lib_bam in alignment_file.libraries
            ]
            for entries in zip(*per_library_streams):
                variant = entries[0][0]
                combined_reads = []
                combined_activity = LocusReadActivity()
                for _, evidence, activity in entries:
                    combined_reads.extend(evidence.ref_reads)
                    combined_reads.extend(evidence.alt_reads)
                    combined_reads.extend(evidence.other_reads)
                    combined_activity = combined_activity.merged_with(activity)
                yield (
                    variant,
                    ReadEvidence.from_variant_and_allele_reads(variant, combined_reads),
                    combined_activity,
                )
            return

        if self.read_end_profile == "auto":
            yield from self.resolve_for_alignment(alignment_file).read_evidence_and_activity_generator(
                variants=variants,
                alignment_file=alignment_file,
                library_id=library_id,
                allowed_query_names_by_variant=allowed_query_names_by_variant,
                include_consensus_clips=include_consensus_clips,
            )
            return

        has_stock_generator = (
            type(self).read_evidence_generator is _STOCK_READ_EVIDENCE_GENERATOR
            and "read_evidence_generator" not in self.__dict__
        )
        if not (has_stock_generator and self.supports_windowed_evidence_fetch()):
            extra_kwargs: dict[str, Any] = {}
            if library_id is not None:
                extra_kwargs["library_id"] = library_id
            if allowed_query_names_by_variant is not None:
                extra_kwargs["allowed_query_names_by_variant"] = allowed_query_names_by_variant
            if not include_consensus_clips:
                extra_kwargs["include_consensus_clips"] = include_consensus_clips
            for variant, evidence in self.read_evidence_generator(
                variants=variants,
                alignment_file=alignment_file,
                **extra_kwargs,
            ):
                max_len = max(
                    (
                        len(r.prefix) + len(r.allele) + len(r.suffix)
                        for r in (*evidence.ref_reads, *evidence.alt_reads, *evidence.other_reads)
                    ),
                    default=0,
                )
                yield variant, evidence, LocusReadActivity(max_read_length=max_len)
            return

        effective_qnames = (
            allowed_query_names_by_variant
            if (
                allowed_query_names_by_variant is not None
                and (not include_consensus_clips or self.soft_clips != "auto")
            )
            else None
        )

        def _flush(batch, chrom, win_start, win_end):
            if len(batch) == 1 and effective_qnames is None and include_consensus_clips:
                variant = batch[0][0]
                evidence, activity = self.read_evidence_and_activity_for_variant(
                    variant=variant, alignment_file=alignment_file, library_id=library_id
                )
                yield variant, evidence, activity
            else:
                yield from self._collect_windowed_variant_batch(
                    batch,
                    chrom,
                    win_start,
                    win_end,
                    alignment_file,
                    library_id=library_id,
                    allowed_query_names_by_variant=effective_qnames,
                    include_consensus_clips=include_consensus_clips,
                    collect_activity=True,
                )

        batch = []
        batch_chrom = None
        win_start = 0
        win_end = 0

        for variant in variants:
            try:
                require_literal_variant(variant)
                resolution = self.resolve_variant_contig(variant, alignment_file)
                chrom = require_resolved_contig(resolution, alignment_file)
                locus = LiteralVariantLocus.from_variant(variant)
                args = locus.collection_arguments()
            except Exception:
                if batch:
                    yield from _flush(batch, batch_chrom, win_start, win_end)
                    batch = []
                raise

            v_before = max(0, args["base0_start_inclusive"] - 1)
            v_after = args["base0_end_exclusive"] + 1
            entry = (variant, v_before, v_after, args)

            if not batch:
                batch = [entry]
                batch_chrom = chrom
                win_start, win_end = v_before, v_after
                continue

            new_start = min(win_start, v_before)
            new_end = max(win_end, v_after)
            can_extend = (
                chrom == batch_chrom
                and len(batch) < WINDOWED_FETCH_MAX_BATCH
                and v_before <= win_end + WINDOWED_FETCH_MAX_GAP_BP
                and v_after >= win_start - WINDOWED_FETCH_MAX_GAP_BP
                and (new_end - new_start) <= WINDOWED_FETCH_MAX_SPAN_BP
            )
            if can_extend:
                batch.append(entry)
                win_start, win_end = new_start, new_end
            else:
                yield from _flush(batch, batch_chrom, win_start, win_end)
                batch = [entry]
                batch_chrom = chrom
                win_start, win_end = v_before, v_after

        if batch:
            yield from _flush(batch, batch_chrom, win_start, win_end)


_STOCK_READ_EVIDENCE_GENERATOR = ReadCollector.read_evidence_generator
_STOCK_READ_EVIDENCE_FOR_VARIANT = ReadCollector.read_evidence_for_variant
_STOCK_ALLELE_READS_OVERLAPPING_VARIANT = ReadCollector.allele_reads_overlapping_variant
_STOCK_COLLECT_LOCUS_READS = ReadCollector.collect_locus_reads_with_optional_compaction
