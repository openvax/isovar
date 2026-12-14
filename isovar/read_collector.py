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

from collections.abc import Iterable, Iterator, Mapping
from itertools import groupby
from pathlib import Path
from typing import Any
from hashlib import sha256
import json

from pysam import AlignedSegment, AlignmentFile
from varcode import ContigResolution, Variant

from .default_parameters import (
    USE_SECONDARY_ALIGNMENTS,
    USE_DUPLICATE_READS,
    MIN_READ_MAPPING_QUALITY,
    USE_SOFT_CLIPPED_BASES,
    USE_READS_WITHOUT_BASE_QUALITIES,
    MERGE_OVERLAPPING_FRAGMENTS,
    INFER_READ_ENDS, TRIM_ADAPTERS, TRIM_POLY_A, READ_END_PROFILE, MATCH_MITOCHONDRION_BY_LENGTH,
    RNA_PATH_READ_COLLECTOR_DEFAULTS,
)
from .base_quality import AlleleQualityFootprint
from .locus_read import LocusRead
from .logging import get_logger
from .allele_read import AlleleRead
from .allele_read_helpers import allele_reads_from_locus_reads
from .variant_helpers import LiteralVariantLocus, require_literal_variant
from .read_evidence import ReadEvidence
from .read_identity import read_group, source_alignments_from_pysam
from .read_merging import (
    CompactLocusRead,
    base_tokens_from_compact_locus_read,
    base_tokens_from_locus_read,
    locus_read_sort_key,
    merge_locus_read_pair,
    merge_overlapping_locus_reads,
    translate_read_interval,
)
from .chimeric_alignment import source_alignment_paths_from_pysam
from .read_end_inference import (
    ReadEndProfile, ReadEndInferenceCache, ReadSequenceView, infer_read_ends, read_sequence_view_from_alignment,
)
from .read_end_profiles import resolve_read_end_profile
from .contig_resolution import (
    AlignmentContigCache, require_resolved_contig, resolve_reference_contig, variant_reference_name, variant_source_contig,
)

logger = get_logger(__name__)

_CompactLocusRead = CompactLocusRead
_WINDOWED_FETCH_MAX_GAP_BP = 4096
_WINDOWED_FETCH_MAX_SPAN_BP = 32768
_WINDOWED_FETCH_MAX_BATCH = 64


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
    """Walk CIGAR once to compute skip overlap, gapless blocks, splices, and insertions.

    Returns ``None`` if ``cigartuples`` overlaps an intron skip (``N``) at the
    target interval; otherwise returns ``(blocks, splice_junctions, ins_start,
    ins_end, query_length)``.
    """
    blocks = []
    junctions = []
    q_pos = 0
    r_pos = ref_start
    is_insertion_locus = base0_start_inclusive == base0_end_exclusive
    ins_start = None
    ins_end = None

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
            if is_insertion_locus and r_pos == base0_start_inclusive:
                if ins_start is None:
                    ins_start = q_pos
                ins_end = q_pos + length
            q_pos += length
        elif operation == 2:
            r_pos += length
        elif operation == 3:
            if (is_insertion_locus and r_pos <= base0_start_inclusive <= r_pos + length) or (
                not is_insertion_locus
                and base0_start_inclusive < r_pos + length
                and base0_end_exclusive > r_pos
            ):
                return None
            junctions.append((r_pos, r_pos + length))
            r_pos += length
        elif operation == 4:
            q_pos += length

    return tuple(blocks), tuple(junctions), ins_start, ins_end, q_pos


def _query_pos_from_blocks(reference_blocks, ref_pos):
    """Map a 0-based reference coordinate to a query index using sorted gapless blocks."""
    for q_start, _q_end, r_start, r_end in reference_blocks:
        if r_start <= ref_pos < r_end:
            return q_start + (ref_pos - r_start)
        if ref_pos < r_start:
            return None
    return None


def _slice_reference_blocks(reference_blocks, retained_start, retained_end):
    """Clip and rebase gapless ``(q_start, q_end, r_start, r_end)`` blocks to a slice."""
    sliced = []
    for q_start, q_end, r_start, r_end in reference_blocks:
        overlap_start = max(q_start, retained_start)
        overlap_end = min(q_end, retained_end)
        if overlap_start < overlap_end:
            delta = overlap_start - q_start
            length = overlap_end - overlap_start
            sliced.append((
                overlap_start - retained_start,
                overlap_end - retained_start,
                r_start + delta,
                r_start + delta + length,
            ))
    return tuple(sliced)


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
        use_soft_clipped_bases=USE_SOFT_CLIPPED_BASES,
        merge_overlapping_fragments=MERGE_OVERLAPPING_FRAGMENTS,
        use_reads_without_base_qualities=USE_READS_WITHOUT_BASE_QUALITIES,
        infer_read_ends=INFER_READ_ENDS,
        read_end_profile=READ_END_PROFILE,
        trim_adapters=TRIM_ADAPTERS,
        trim_poly_a=TRIM_POLY_A,
        read_filter=None,
        match_mitochondrion_by_length=MATCH_MITOCHONDRION_BY_LENGTH,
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

        use_soft_clipped_bases : bool
            Include soft-clipped positions on a read which were ignored by the aligner

        merge_overlapping_fragments : bool
            Merge overlapping paired-end reads from the same fragment into one
            fragment-level sequence while preserving the raw alignment count in
            `source_read_count`.

        use_reads_without_base_qualities : bool
            Retain sequence/alignment evidence when QUAL is absent. Unknown
            qualities remain None, never inferred from MAPQ. Disagreeing mates
            cannot be quality-resolved when either base has unknown quality.

        infer_read_ends : bool
            Attach original-query adapter/poly-A/T candidates without trimming.
            Supplying a profile or enabling trimming also enables annotation.

        read_end_profile : ReadEndProfile or mapping of RG to ReadEndProfile
            Explicit kit configuration, optionally per read group. Missing groups
            remain unknown; no adapter profile is guessed from the instrument.

        trim_adapters, trim_poly_a : bool
            Opt-in terminal cuts and, for explicit internal motifs, barriers to
            spanning inference. Original alignments and insertion hypotheses are
            retained; unresolved internal candidates are not called technical.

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
        """
        self.use_secondary_alignments = use_secondary_alignments
        self.use_duplicate_reads = use_duplicate_reads
        self.min_mapping_quality = min_mapping_quality
        self.use_soft_clipped_bases = use_soft_clipped_bases
        self.merge_overlapping_fragments = merge_overlapping_fragments
        self.use_reads_without_base_qualities = use_reads_without_base_qualities
        if read_end_profile is not None:
            profiles = read_end_profile.values() if isinstance(read_end_profile, Mapping) else (read_end_profile,)
            if any(not isinstance(profile, ReadEndProfile) for profile in profiles):
                raise TypeError("read_end_profile must contain ReadEndProfile objects")
        if trim_adapters and read_end_profile is None:
            raise ValueError("Adapter trimming requires an explicit read_end_profile")
        self.infer_read_ends = infer_read_ends
        self.read_end_profile = read_end_profile
        self.trim_adapters = trim_adapters
        self.trim_poly_a = trim_poly_a
        if read_filter is not None and not callable(read_filter):
            raise TypeError("read_filter must be callable or None")
        self.read_filter = read_filter
        self.match_mitochondrion_by_length = bool(match_mitochondrion_by_length)
        self._contig_cache = AlignmentContigCache(mitochondrion_by_length=self.match_mitochondrion_by_length)
        self._read_end_cache = ReadEndInferenceCache()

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
        """Whether the caller requested any read-end annotation or exclusion."""
        return bool(self.infer_read_ends or self.read_end_profile is not None
                    or self.trim_adapters or self.trim_poly_a)

    @property
    def read_end_profile_fingerprint(self):
        """Fingerprint of the read-end profile(s): a hash, a hash per read group, or None."""
        profile = self.read_end_profile
        if profile is None:
            return None
        if isinstance(profile, Mapping):
            return {group: value.fingerprint for group, value in sorted(profile.items())}
        return profile.fingerprint

    @property
    def sequence_policy_fingerprint(self) -> str:
        """Identify derived sequence eligibility, independently of read filtering."""
        return sha256(json.dumps(dict(profiles=self.read_end_profile_fingerprint, annotation=self.sequence_views_enabled,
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
            use_soft_clipped_bases=self.use_soft_clipped_bases,
            use_reads_without_base_qualities=self.use_reads_without_base_qualities,
            merge_overlapping_fragments=self.merge_overlapping_fragments,
            infer_read_ends=self.infer_read_ends,
            trim_adapters=self.trim_adapters,
            trim_poly_a=self.trim_poly_a,
            read_end_profile_sha256=self.read_end_profile_fingerprint,
            custom_read_filter=self.read_filter is not None)
        if self.match_mitochondrion_by_length:
            # Recorded only when set, so existing results and their provenance are unchanged.
            parameters["match_mitochondrion_by_length"] = True
        return parameters

    def profile_for_read_group(self, group: str) -> ReadEndProfile | None:
        """Resolve only the supplied RG, with an unknown fallback for absent groups."""
        profile = self.read_end_profile
        return profile.get(group) if isinstance(profile, Mapping) else profile

    def raw_sequence_view(self, sequence: str, *, read_group: str = '', mate: int = 0) -> ReadSequenceView:
        """Apply the same explicit profile to an original, unaligned FASTQ end."""
        return infer_read_ends(sequence, profile=self.profile_for_read_group(read_group), mate=mate,
                               trim_adapters=self.trim_adapters, trim_poly_a=self.trim_poly_a,
                               cache=self._read_end_cache)

    def read_sequence_view(self, read: AlignedSegment) -> ReadSequenceView:
        """Infer original-query end structure independently of a variant locus."""
        return read_sequence_view_from_alignment(
            read, self.profile_for_read_group(read_group(read)),
            trim_adapters=self.trim_adapters, trim_poly_a=self.trim_poly_a,
            cache=self._read_end_cache)

    @staticmethod
    def _iter_left_aligned_indel_events(
        preceding_reference,
        base1_start,
        ref,
        alt,
        read_start,
        read_end,
    ):
        """
        Yield an indel and its left shifts within the immediately preceding
        contiguous aligned block. Never jump across another CIGAR event.

        The query interval is shifted in lockstep with the indel representation
        so that downstream AlleleRead objects see the same canonical split for
        every equivalent alignment of the same indel.
        """
        ref = ref.upper()
        alt = alt.upper()

        yield base1_start, ref, alt, read_start, read_end
        for previous_ref_base in reversed(preceding_reference):
            if base1_start <= 1:
                break
            longer_allele = alt if len(alt) > len(ref) else ref
            if len(longer_allele) == 0 or previous_ref_base != longer_allele[-1]:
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
        query_sequence = read.query_sequence
        if query_sequence is None:
            return None
        if isinstance(query_sequence, bytes):
            query_sequence = query_sequence.decode("ascii")
        # MD describes M/=/X and D, but not N. Reconstructing this compact
        # reference avoids expanding potentially megabase introns into pairs
        # and keeps unavailable intronic bases out of deletion sequences.
        try:
            reference_sequence = read.get_reference_sequence().upper()
        except ValueError:
            logger.debug(
                "Skipping indel left-alignment for read '%s' because the alignment "
                "does not expose reference bases (for example, missing MD tag)",
                pysam_aligned_segment.query_name,
            )
            return None

        cigar = read.cigartuples or []
        if len(reference_sequence) != sum(n for op, n in cigar if op in (0, 2, 7, 8)):
            logger.debug("Skipping indel normalization for inconsistent MD/CIGAR on '%s'", read.query_name)
            return None
        query_pos, ref_pos, md_pos = 0, read.reference_start, 0
        preceding_reference = ""
        # Adjacent identical operations are legal and describe one event.
        for operation, group in groupby(cigar, key=lambda pair: pair[0]):
            length = sum(n for _, n in group)
            if operation in (0, 7, 8):
                preceding_reference += reference_sequence[md_pos:md_pos + length]
                query_pos += length
                ref_pos += length
                md_pos += length
                continue
            if (is_insertion and operation == 1) or (is_deletion and operation == 2):
                event_ref = reference_sequence[md_pos:md_pos + length] if operation == 2 else ""
                event_alt = query_sequence[query_pos:query_pos + length] if operation == 1 else ""
                for position, ref, alt, start, end in cls._iter_left_aligned_indel_events(
                        preceding_reference=preceding_reference,
                        base1_start=ref_pos + (operation == 2), ref=event_ref, alt=event_alt,
                        read_start=query_pos, read_end=query_pos + (length if operation == 1 else 0)):
                    if (position == trimmed_base1_start and ref == trimmed_ref.upper()
                            and alt == trimmed_alt.upper()):
                        return (start, end), (query_pos, query_pos + len(event_alt))
            # N, I, D, S, H and P all break the contiguous shifting context.
            preceding_reference = ""
            if operation in (1, 4):
                query_pos += length
            elif operation == 2:
                ref_pos += length
                md_pos += length
            elif operation == 3:
                ref_pos += length
        return None

    @staticmethod
    def _interval_overlaps_reference_skip(read, start, end):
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

    def _retained_read_bounds(self, pysam_aligned_segment, sequence_length, query_interval):
        """Return ``(retained_start, retained_end, view)`` or ``None`` if blocked by a barrier."""
        view = None
        retained_start, retained_end = 0, sequence_length
        if (self.infer_read_ends or self.read_end_profile is not None
                or self.trim_adapters or self.trim_poly_a):
            view = self.read_sequence_view(pysam_aligned_segment)
            retained_start, retained_end = view.start, view.end
            if view.barrier_intervals:
                # One observed allele must fit wholly on one usable side. An
                # insertion at a barrier cannot be rescued by joining its flanks.
                if query_interval is None:
                    return None
                candidates = [(start, end) for start, end in view.usable_intervals
                              if start <= query_interval[0] <= query_interval[1] <= end]
                if len(candidates) != 1:
                    return None
                retained_start, retained_end = candidates[0]
        if not self.use_soft_clipped_bases:
            retained_start = max(retained_start, pysam_aligned_segment.query_alignment_start)
            retained_end = min(retained_end, pysam_aligned_segment.query_alignment_end)
        if view is not None:
            view = view._replace(start=retained_start, end=retained_end)
        return retained_start, retained_end, view

    def _apply_read_end_and_clip_trimming(
        self,
        pysam_aligned_segment,
        sequence,
        base0_reference_positions,
        base_qualities,
        query_interval,
    ):
        """Apply optional read-end barrier/trimming and soft-clip exclusion.

        Returns ``(sequence, base0_reference_positions, base_qualities, retained_start, view)``
        or ``None`` when an internal read-end barrier excludes the allele.
        """
        bounds = self._retained_read_bounds(pysam_aligned_segment, len(sequence), query_interval)
        if bounds is None:
            return None
        retained_start, retained_end, view = bounds
        # One slice and one coordinate shift for both policies. Allele and SA
        # intervals came from the unchanged original CIGAR/SEQ.
        if retained_start != 0 or retained_end != len(sequence):
            sequence = sequence[retained_start:retained_end]
            base0_reference_positions = base0_reference_positions[retained_start:retained_end]
            base_qualities = base_qualities[retained_start:retained_end]
        return sequence, base0_reference_positions, base_qualities, retained_start, view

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

        if self._interval_overlaps_reference_skip(
                pysam_aligned_segment, base0_start_inclusive, base0_end_exclusive):
            return None

        sequence = pysam_aligned_segment.query_sequence
        base_qualities = pysam_aligned_segment.query_qualities
        if base_qualities is None:
            base_qualities = [None] * len(sequence)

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
        )
        if resolved is None:
            return None
        read_base0_start_inclusive, read_base0_end_exclusive, normalized_indel_interval = resolved

        if isinstance(sequence, bytes):
            sequence = sequence.decode("ascii")

        query_interval = (None if read_base0_start_inclusive is None else
                          (read_base0_start_inclusive, read_base0_end_exclusive))
        source_alignments = source_alignments_from_pysam(
            pysam_aligned_segment, name, library_id=library_id
        )
        footprint = AlleleQualityFootprint.from_alignment(
            source_alignments[0], sequence, base_qualities, base0_reference_positions, query_interval,
            None if normalized_indel_interval is None else normalized_indel_interval[1])
        trimmed = self._apply_read_end_and_clip_trimming(
            pysam_aligned_segment, sequence, base0_reference_positions, base_qualities, query_interval
        )
        if trimmed is None:
            return None
        sequence, base0_reference_positions, base_qualities, retained_start, view = trimmed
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
            splice_junctions=self._splice_junctions(pysam_aligned_segment),
            source_alignments=source_alignments,
            source_alignment_paths=source_alignment_paths_from_pysam(
                pysam_aligned_segment, source_alignments, query_interval),
            source_read_views=() if view is None else ((source_alignments[0], view),),
            source_allele_qualities=() if footprint is None else (footprint,),
            is_primary=not (pysam_aligned_segment.is_secondary
                            or pysam_aligned_segment.is_supplementary),
            is_secondary=bool(pysam_aligned_segment.is_secondary),
        )

    def _compact_locus_read_from_pysam_aligned_segment(
        self,
        pysam_aligned_segment,
        base0_start_inclusive,
        base0_end_exclusive,
        trimmed_base1_start=None,
        trimmed_ref=None,
        trimmed_alt=None,
        library_id=None,
    ):
        """Build a ``CompactLocusRead`` directly from CIGAR blocks without per-base lists/dicts."""
        cigartuples = getattr(pysam_aligned_segment, "cigartuples", None)
        ref_start = getattr(pysam_aligned_segment, "reference_start", None)
        if not cigartuples or ref_start is None or ref_start < 0:
            read = self.locus_read_from_pysam_aligned_segment(
                pysam_aligned_segment,
                base0_start_inclusive=base0_start_inclusive,
                base0_end_exclusive=base0_end_exclusive,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
                library_id=library_id,
            )
            return None if read is None else _CompactLocusRead.from_locus_read(read)

        name = pysam_aligned_segment.query_name
        reason = self.alignment_filter_reason(pysam_aligned_segment)
        if reason is not None:
            logger.debug("Skipping read %r: %s", name, reason)
            return None

        reference_interval_size = base0_end_exclusive - base0_start_inclusive
        if reference_interval_size < 0:
            raise ValueError("Unexpected interval start after interval end")

        scanned = _scan_cigar_for_locus(
            cigartuples, ref_start, base0_start_inclusive, base0_end_exclusive
        )
        if scanned is None:
            return None
        reference_blocks, splice_junctions, ins_start, ins_end, cigar_query_len = scanned

        sequence = pysam_aligned_segment.query_sequence
        base_qualities = pysam_aligned_segment.query_qualities
        if base_qualities is None:
            base_qualities = [None] * len(sequence)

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
        ):
            normalized_indel_interval = self._left_aligned_indel_intervals_for_variant(
                pysam_aligned_segment=pysam_aligned_segment,
                trimmed_base1_start=trimmed_base1_start,
                trimmed_ref=trimmed_ref,
                trimmed_alt=trimmed_alt,
            )

        if normalized_indel_interval is not None:
            read_base0_start_inclusive, read_base0_end_exclusive = normalized_indel_interval[0]
        elif reference_interval_size == 0:
            if ins_start is not None:
                read_base0_start_inclusive, read_base0_end_exclusive = ins_start, ins_end
            else:
                before = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
                after = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
                if before is not None and after == before + 1:
                    read_base0_start_inclusive = read_base0_end_exclusive = after
                else:
                    read_base0_start_inclusive = read_base0_end_exclusive = None
        else:
            start_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
            if start_pos is not None:
                read_base0_start_inclusive = start_pos
            else:
                prev_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
                if prev_pos is None:
                    return None
                read_base0_start_inclusive = prev_pos + 1

            end_pos = _query_pos_from_blocks(reference_blocks, base0_end_exclusive)
            if end_pos is not None:
                read_base0_end_exclusive = end_pos
            else:
                prev_end = _query_pos_from_blocks(reference_blocks, base0_end_exclusive - 1)
                if prev_end is None:
                    return None
                read_base0_end_exclusive = prev_end + 1

        if isinstance(sequence, bytes):
            sequence = sequence.decode("ascii")

        query_interval = (
            None if read_base0_start_inclusive is None
            else (read_base0_start_inclusive, read_base0_end_exclusive)
        )
        source_alignments = source_alignments_from_pysam(
            pysam_aligned_segment, name, library_id=library_id
        )
        footprint = AlleleQualityFootprint.from_alignment_blocks(
            source_alignments[0],
            sequence,
            base_qualities,
            reference_blocks,
            query_interval,
            None if normalized_indel_interval is None else normalized_indel_interval[1],
        )

        bounds = self._retained_read_bounds(pysam_aligned_segment, len(sequence), query_interval)
        if bounds is None:
            return None
        retained_start, retained_end, view = bounds
        if retained_start != 0 or retained_end != len(sequence):
            sequence = sequence[retained_start:retained_end]
            reference_blocks = _slice_reference_blocks(reference_blocks, retained_start, retained_end)
            base_qualities = base_qualities[retained_start:retained_end]

        if read_base0_start_inclusive is not None:
            read_base0_start_inclusive -= retained_start
        if read_base0_end_exclusive is not None:
            read_base0_end_exclusive -= retained_start

        return _CompactLocusRead(
            name=name,
            sequence=sequence,
            reference_blocks=reference_blocks,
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

    @staticmethod
    def _locus_read_sort_key(locus_read):
        return locus_read_sort_key(locus_read)

    @staticmethod
    def _base_tokens_from_locus_read(locus_read):
        return base_tokens_from_locus_read(locus_read)

    @staticmethod
    def _base_tokens_from_compact_locus_read(locus_read):
        return base_tokens_from_compact_locus_read(locus_read)

    @staticmethod
    def _translate_read_interval(locus_read, index_to_key, merged_index_by_key):
        return translate_read_interval(locus_read, index_to_key, merged_index_by_key)

    @classmethod
    def _merge_locus_read_pair(cls, first, second):
        return merge_locus_read_pair(
            first,
            second,
            tokenize=cls._base_tokens_from_locus_read,
            translate_interval=cls._translate_read_interval,
        )

    @classmethod
    def _merge_overlapping_locus_reads(cls, reads):
        return merge_overlapping_locus_reads(
            reads,
            sort_key=cls._locus_read_sort_key,
            merge_pair=cls._merge_locus_read_pair,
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
        )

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
    ):
        """
        Collect public LocusReads or compact internal equivalents.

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
        logger.debug(
            "Gathering reads at locus %s:%d-%d",
            chromosome,
            base0_start_inclusive,
            base0_end_exclusive,
        )
        reads = []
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
        for aligned_segment in alignment_file.fetch(
            chromosome, base0_pos_before_start, base0_pos_after_end
        ):
            total_count += 1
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
            if use_direct_compact:
                read = self._compact_locus_read_from_pysam_aligned_segment(
                    aligned_segment,
                    base0_start_inclusive=base0_start_inclusive,
                    base0_end_exclusive=base0_end_exclusive,
                    trimmed_base1_start=trimmed_base1_start,
                    trimmed_ref=trimmed_ref,
                    trimmed_alt=trimmed_alt,
                    library_id=library_id,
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
        if not self.merge_overlapping_fragments:
            return reads

        merged_reads = self._merge_overlapping_locus_reads(reads)
        logger.debug(
            "Merged overlapping paired reads into %d locus reads",
            len(merged_reads),
        )
        return merged_reads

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
            self, alignment_file, variant, chromosome=None, compact=False, library_id=None):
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
        if compact:
            return self.collect_locus_reads_with_optional_compaction(compact=True, **kwargs)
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
        allele_reads = self.allele_reads_overlapping_variant(
            variant=variant, alignment_file=alignment_file, library_id=library_id
        )
        return ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)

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

    def _can_use_windowed_evidence_fetch(self):
        return self._can_use_compact_evidence_path() and not any(
            name in self.__dict__
            for name in (
                "read_evidence_for_variant",
                "allele_reads_overlapping_variant",
                "collect_locus_reads_with_optional_compaction",
            )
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
    ):
        """Build a ``CompactLocusRead`` reusing per-read decoded CIGAR/sequence/qualities (#89)."""
        reference_interval_size = base0_end_exclusive - base0_start_inclusive
        if reference_interval_size < 0:
            raise ValueError("Unexpected interval start after interval end")
        if splice_junctions and _junctions_overlap_interval(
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
            )

        if normalized_indel_interval is not None:
            read_base0_start_inclusive, read_base0_end_exclusive = normalized_indel_interval[0]
        elif reference_interval_size == 0:
            ins_span = insertions.get(base0_start_inclusive)
            if ins_span is not None:
                read_base0_start_inclusive, read_base0_end_exclusive = ins_span
            else:
                before = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
                after = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
                if before is not None and after == before + 1:
                    read_base0_start_inclusive = read_base0_end_exclusive = after
                else:
                    read_base0_start_inclusive = read_base0_end_exclusive = None
        else:
            start_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive)
            if start_pos is not None:
                read_base0_start_inclusive = start_pos
            else:
                prev_pos = _query_pos_from_blocks(reference_blocks, base0_start_inclusive - 1)
                if prev_pos is None:
                    return None
                read_base0_start_inclusive = prev_pos + 1

            end_pos = _query_pos_from_blocks(reference_blocks, base0_end_exclusive)
            if end_pos is not None:
                read_base0_end_exclusive = end_pos
            else:
                prev_end = _query_pos_from_blocks(reference_blocks, base0_end_exclusive - 1)
                if prev_end is None:
                    return None
                read_base0_end_exclusive = prev_end + 1

        query_interval = (
            None if read_base0_start_inclusive is None
            else (read_base0_start_inclusive, read_base0_end_exclusive)
        )
        footprint = AlleleQualityFootprint.from_alignment_blocks(
            source_alignments[0],
            sequence,
            base_qualities,
            reference_blocks,
            query_interval,
            None if normalized_indel_interval is None else normalized_indel_interval[1],
        )

        bounds = self._retained_read_bounds(pysam_aligned_segment, len(sequence), query_interval)
        if bounds is None:
            return None
        retained_start, retained_end, view = bounds
        out_sequence = sequence
        out_blocks = reference_blocks
        out_qualities = base_qualities
        if retained_start != 0 or retained_end != len(sequence):
            out_sequence = sequence[retained_start:retained_end]
            out_blocks = _slice_reference_blocks(reference_blocks, retained_start, retained_end)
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
            splice_junctions=splice_junctions,
            source_alignments=source_alignments,
            source_alignment_paths=source_alignment_paths_from_pysam(
                pysam_aligned_segment, source_alignments, query_interval),
            source_read_views=() if view is None else ((source_alignments[0], view),),
            source_allele_qualities=() if footprint is None else (footprint,),
            is_primary=is_primary,
            is_secondary=is_secondary,
        )

    def _collect_windowed_variant_batch(
        self, batch, chromosome, win_start, win_end, alignment_file, *, library_id=None
    ):
        """Fetch one BAM window covering ``batch`` and yield ``(variant, ReadEvidence)``.

        Decodes per-read filtering, CIGAR blocks, sequence, qualities, and
        ``source_alignments`` once per fetched BAM record across all variants
        in ``batch`` (#89).
        """
        per_variant_reads = [[] for _ in batch]
        for aligned_segment in alignment_file.fetch(chromosome, win_start, win_end):
            seg_start = getattr(aligned_segment, "reference_start", None)
            seg_end = getattr(aligned_segment, "reference_end", None)
            overlapping = []
            for idx, (_variant, v_before, v_after, args) in enumerate(batch):
                if seg_start is not None and seg_end is not None and (
                    seg_start >= v_after or seg_end <= v_before
                ):
                    continue
                overlapping.append((idx, v_before, v_after, args))
            if not overlapping:
                continue

            # Hoist read-level filtering and CIGAR/sequence decoding once per record (#89).
            cigartuples = getattr(aligned_segment, "cigartuples", None)
            if not cigartuples or seg_start is None or seg_start < 0:
                for idx, v_before, v_after, args in overlapping:
                    if aligned_segment.get_overlap(v_before, v_after) == 0:
                        continue
                    read = self._compact_locus_read_from_pysam_aligned_segment(
                        aligned_segment, library_id=library_id, **args
                    )
                    if read is not None:
                        per_variant_reads[idx].append(read)
                continue

            name = aligned_segment.query_name
            reason = self.alignment_filter_reason(aligned_segment)
            if reason is not None:
                logger.debug("Skipping read %r: %s", name, reason)
                continue

            reference_blocks, splice_junctions, insertions, cigar_query_len = _decode_cigar_once(
                cigartuples, seg_start
            )
            sequence = aligned_segment.query_sequence
            if isinstance(sequence, bytes):
                sequence = sequence.decode("ascii")
            base_qualities = aligned_segment.query_qualities
            if base_qualities is None:
                base_qualities = [None] * len(sequence)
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

            for idx, v_before, v_after, args in overlapping:
                if not any(r_start < v_after and r_end > v_before for _, _, r_start, r_end in reference_blocks):
                    continue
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
                    **args,
                )
                if read is not None:
                    per_variant_reads[idx].append(read)

        for (variant, _v_before, _v_after, _args), reads in zip(batch, per_variant_reads):
            if self.merge_overlapping_fragments:
                reads = self._merge_overlapping_locus_reads(reads)
            allele_reads = allele_reads_from_locus_reads(reads)
            yield variant, ReadEvidence.from_variant_and_allele_reads(variant, allele_reads)

    def read_evidence_generator(
            self,
            variants: Iterable[Variant],
            alignment_file: AlignmentFile,
            *,
            library_id: str | None = None,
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

        if not self._can_use_windowed_evidence_fetch():
            for variant in variants:
                yield variant, self.read_evidence_for_variant(
                    variant=variant, alignment_file=alignment_file, library_id=library_id
                )
            return

        def _flush(batch, chrom, win_start, win_end):
            if len(batch) == 1:
                variant = batch[0][0]
                yield variant, self.read_evidence_for_variant(
                    variant=variant, alignment_file=alignment_file, library_id=library_id
                )
            else:
                yield from self._collect_windowed_variant_batch(
                    batch, chrom, win_start, win_end, alignment_file, library_id=library_id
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
                and len(batch) < _WINDOWED_FETCH_MAX_BATCH
                and v_before <= win_end + _WINDOWED_FETCH_MAX_GAP_BP
                and v_after >= win_start - _WINDOWED_FETCH_MAX_GAP_BP
                and (new_end - new_start) <= _WINDOWED_FETCH_MAX_SPAN_BP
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
