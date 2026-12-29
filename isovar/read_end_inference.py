"""Infer terminal sequence structure without modifying original alignments.

All intervals index the available original sequence, using ordinary half-open
integer coordinates. In BAM these are SAM SEQ coordinates, not forward-genomic
or hard-clip-inclusive coordinates. Terminal trimming is one contiguous derived slice; internal eligibility exposes
separate intervals without changing or concatenating the original sequence.
"""

import math
from collections import OrderedDict
from dataclasses import replace
from typing import Callable, Literal, NamedTuple, Sequence

import pysam

from .default_parameters import MAX_POLY_A_ERROR_RATE, MIN_POLY_A_LENGTH
from .dna import reverse_complement_dna
from .read_end_profiles import (  # Compatibility imports for existing callers.
    UNKNOWN_PROFILE,
    Adapter,
    ReadEndProfile,
)
from .read_end_profiles import (
    read_end_profiles_from_json as read_end_profiles_from_json,
)
from .read_sequence_origin import (
    GenomicQueryEvidence,
    OriginState,
    genomic_query_evidence_from_alignment,
)
from .soft_clip_screening import FULL_READ_POLY_A_MIN_LLR_BITS, homopolymer_tail_match


class ReadEndAnnotation(NamedTuple):
    """Candidate interval and reproducible match evidence, not a probability."""

    start: int
    end: int
    kind: str
    name: str
    side: str
    errors: int
    overlap: int
    partial: bool
    ambiguous: bool = False
    origin: OriginState = 'unassessed'
    origin_sources: tuple[str, ...] = ()
    orientation: Literal['+', '-'] = '+'
    tail_context: str = 'unassessed'


class ReadSequenceView(NamedTuple):
    """Immutable original sequence plus a contiguous retained interval.

    Qualities are preserved as supplied, including entirely missing QUAL.
    Adapter/tail annotations always index ``original_sequence``, not ``sequence``.
    Hard clips describe unavailable bases and are not fabricated in either view.
    """

    original_sequence: str
    original_qualities: tuple[int, ...] | None
    start: int
    end: int
    annotations: tuple[ReadEndAnnotation, ...] = ()
    profile: tuple[str, str, str] = ("unknown", "1", UNKNOWN_PROFILE.fingerprint)
    reverse: bool = False
    hard_clips: tuple[int, int] = (0, 0)
    upstream_poly_a_length: int | None = None
    barrier_intervals: tuple[tuple[int, int], ...] = ()
    genomic_evidence: GenomicQueryEvidence | None = None
    upstream_poly_a_status: Literal['not_reported', 'estimate', 'estimation_failed', 'invalid_tag'] = 'not_reported'
    adapter_order_status: Literal['not_specified', 'insufficient_evidence', 'consistent', 'inconsistent', 'ambiguous'] = 'not_specified'

    @property
    def usable_intervals(self) -> tuple[tuple[int, int], ...]:
        """Contiguous eligible intervals in original query coordinates.

        Internal technical candidates remain in ``sequence`` for review. Under
        explicit adapter exclusion they are barriers to a spanning inference;
        the flanks must never be concatenated into a biological sequence.
        """
        return uncovered_intervals(self.start, self.end, self.barrier_intervals)

    def contains_usable_interval(self, start: int, end: int) -> bool:
        """Whether one eligible interval carries the complete original-query span."""
        return any(left <= start <= end <= right for left, right in self.usable_intervals)

    @property
    def sequence(self) -> str:
        return self.original_sequence[self.start:self.end]

    @property
    def qualities(self) -> tuple[int, ...] | None:
        if self.original_qualities is None:
            return None
        return self.original_qualities[self.start:self.end]

    def original_interval(self, start: int, end: int) -> tuple[int, int]:
        """Map retained-query offsets back to available original SAM SEQ."""
        if not 0 <= start <= end <= self.end - self.start:
            raise ValueError("Interval lies outside the retained sequence")
        return self.start + start, self.start + end

    def sequenced_interval(self, start: int, end: int) -> tuple[int, int]:
        """Map to original sequencing orientation, including unavailable H bases."""
        start, end = self.original_interval(start, end)
        left, right = self.hard_clips
        start, end = start + left, end + left
        if self.reverse:
            length = left + len(self.original_sequence) + right
            return length - end, length - start
        return start, end


def _full_adapter_matches(pattern: str, target: str, budget: int) -> tuple[tuple[int, int, int], ...]:
    """All optimal infix boundaries, including starts tied at the same end."""
    import edlib  # ty: ignore[import-not-found]

    result = edlib.align(pattern, target, mode='HW', task='locations', k=budget)
    errors = result['editDistance']
    if errors < 0:
        return ()
    locations = result['locations']
    if errors:
        locations = []
        for _, end in result['locations']:
            first = max(0, end + 1 - len(pattern) - errors)
            anchored = edlib.align(pattern[::-1], target[first:end + 1][::-1],
                                   mode='SHW', task='locations', k=errors)
            locations.extend((end - reverse_end, end) for _, reverse_end in anchored['locations'])
    return tuple(sorted({(start, end + 1, errors) for start, end in locations
                         if start is not None and end >= start}))


def uncovered_intervals(start: int, end: int, blocked: Sequence[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    """Keep contiguous original-query intervals; never join across removed bases.

    Parameters
    ----------
    start, end : int
        Half-open original-query interval.
    blocked : sequence of tuple[int, int]
        Excluded intervals in the same query coordinates.

    Returns
    -------
    tuple of tuple[int, int]
        Contiguous retained intervals; removed bases never become a join.
    """
    intervals = []
    cursor = start
    for left, right in sorted(blocked):
        if right <= cursor or left >= end:
            continue
        if left > cursor:
            intervals.append((cursor, min(left, end)))
        cursor = max(cursor, right)
    if cursor < end:
        intervals.append((cursor, end))
    return tuple(intervals)


def internal_adapter_matches(sequence: str, adapter: Adapter) -> tuple[ReadEndAnnotation, ...]:
    """Find full internal motifs and lower-scoring disjoint occurrences.

    Optimal overlapping placements remain competing boundaries. Once a motif
    interval is found, search its disjoint flanks too, so a perfect occurrence
    cannot hide a noisier distant copy. Suboptimal placements overlapping an
    already stronger motif are not additional technical joins. Terminal partials
    are deliberately ineligible here; source flanks must be available on both sides.
    """
    if len(set(adapter.sequence)) < 3:
        return ()
    first, last = adapter.min_internal_flank, len(sequence) - adapter.min_internal_flank
    budget = math.floor(len(adapter.sequence) * adapter.max_error_rate)
    pending = [(first, last)]
    matches = set()
    while pending:
        first, last = pending.pop()
        if last - first < len(adapter.sequence) - budget:
            continue
        locations = _full_adapter_matches(adapter.sequence, sequence[first:last], budget)
        if not locations:
            continue
        occupied = [(first + start, first + end) for start, end, _ in locations]
        for start, end, errors in locations:
            ambiguous = any(left < end and start < right and (left, right) != (start, end)
                            for left, right, _ in locations)
            matches.add(ReadEndAnnotation(first + start, first + end, adapter.role, adapter.name,
                                           'internal', errors, len(adapter.sequence), False, ambiguous))
        pending.extend(uncovered_intervals(first, last, occupied))
    return tuple(sorted(matches))


def adapter_matches(sequence: str, adapter: Adapter, window: int) -> tuple[ReadEndAnnotation, ...]:
    """Match explicit terminal or internal technical motifs through Edlib.

    Terminal matches permit correctly anchored partials. Internal matches require
    the full motif and available flanks; neither mode establishes technical origin
    by sequence similarity alone. All intervals index the unchanged input query.
    """
    import edlib  # ty: ignore[import-not-found]

    if adapter.placement == 'internal':
        return internal_adapter_matches(sequence, adapter)
    reverse = adapter.end == 'left'
    query = sequence[::-1] if reverse else sequence
    pattern = adapter.sequence[::-1] if reverse else adapter.sequence
    target = query[-window:]
    offset = len(query) - len(target)
    if not target:
        return ()
    target_rev = target[::-1]
    matches = []
    for overlap in range(adapter.min_overlap, len(pattern) + 1):
        observed = pattern[:overlap]
        if len(set(observed)) < 3:
            continue
        partial = overlap < len(pattern)
        budget = math.floor(overlap * adapter.max_error_rate)
        if partial:
            result = edlib.align(
                observed[::-1],
                target_rev[:overlap + budget],
                mode='SHW',
                task='locations',
                k=budget,
            )
            errors = result['editDistance']
            if errors < 0:
                continue
            locations = [(len(target) - 1 - end, len(target) - start, errors)
                         for start, end in result['locations'] if start is not None and end >= start]
        else:
            locations = list(_full_adapter_matches(observed, target, budget))
        for start, end, errors in locations:
            start, end = offset + start, offset + end
            if reverse:
                start, end = len(sequence) - end, len(sequence) - start
            matches.append(ReadEndAnnotation(start, end, adapter.role, adapter.name,
                                              adapter.end, errors, overlap, partial))
    return tuple(matches)


def poly_a_matches(sequence: str, profile: ReadEndProfile, start: int = 0,
                   end: int | None = None) -> tuple[ReadEndAnnotation, ...]:
    """Infer locally supported A/T runs using the shared LLR + X-drop scanner."""
    end = len(sequence) if end is None else end
    matches = []
    cal = profile.calibration
    use_calibrated_llr = (
        cal is not None
        and profile.min_poly_a_length == MIN_POLY_A_LENGTH
        and profile.max_poly_a_error_rate == MAX_POLY_A_ERROR_RATE
    )
    for side in ("left", "right"):
        part = (
            sequence[start:min(end, start + profile.end_window)]
            if side == "left"
            else sequence[max(start, end - profile.end_window):end][::-1]
        )
        for base in "AT":
            if use_calibrated_llr and cal is not None:
                length, errors = homopolymer_tail_match(
                    part,
                    base,
                    error_rate=cal.empirical_error_rate,
                    background_freq=cal.background_freq(base),
                    min_llr_bits=FULL_READ_POLY_A_MIN_LLR_BITS,
                )
            else:
                bg = 0.25 if cal is None else cal.background_freq(base)
                err = min(0.25, max(0.02, profile.max_poly_a_error_rate))
                length, errors = homopolymer_tail_match(
                    part,
                    base,
                    error_rate=err,
                    background_freq=bg,
                    min_llr_bits=0.0,
                    min_length=profile.min_poly_a_length,
                    max_error_rate=profile.max_poly_a_error_rate,
                )
            if length > 0:
                left, right = (start, start + length) if side == "left" else (end - length, end)
                # Window saturation is a lower bound, not a resolved boundary.
                saturated = length == profile.end_window and end - start > length
                matches.append(ReadEndAnnotation(left, right, "poly_a", "poly-" + base,
                                                  side, errors, length, saturated, saturated,
                                                  tail_context="reference_unavailable"))
    return tuple(matches)


class _ReadEndStructure(NamedTuple):
    annotations: tuple[ReadEndAnnotation, ...]
    body_start: int
    body_end: int


def _infer_structure(sequence: str, profile: ReadEndProfile, reverse: bool, mate: int) -> _ReadEndStructure:
    """Match sequence once, independently of placement, QUAL and trimming policy."""
    candidates: list[ReadEndAnnotation] = []
    for adapter in profile.adapters:
        if adapter.mate and adapter.mate != mate:
            continue
        orientations = (False, True) if profile.both_orientations else (False,)
        for other_orientation in orientations:
            transformed = reverse != other_orientation
            spec = (replace(adapter, sequence=reverse_complement_dna(adapter.sequence),
                            end="left" if adapter.end == "right" else "right")
                    if transformed else adapter)
            candidates.extend(hit._replace(orientation='-' if transformed else '+')
                              for hit in adapter_matches(sequence, spec, profile.end_window))
    annotations: list[ReadEndAnnotation] = [hit for hit in candidates if hit.side == 'internal']
    body_start, body_end = 0, len(sequence)
    for side in ("left", "right"):
        hits = [hit for hit in candidates if hit.side == side]
        if not hits:
            continue
        score = max(hit.overlap - 2 * hit.errors for hit in hits)
        best = set(hit for hit in hits if hit.overlap - 2 * hit.errors == score)
        cuts = {hit.end if side == "left" else hit.start for hit in best}
        ambiguous = len(cuts) != 1
        annotations.extend(hit._replace(ambiguous=ambiguous) for hit in sorted(best))
        if not ambiguous:
            cut, = cuts
            if side == "left":
                body_start = cut
            else:
                body_end = cut
    if body_start > body_end:
        annotations = [a._replace(ambiguous=True) for a in annotations]
        body_start, body_end = 0, len(sequence)
    annotations.extend(poly_a_matches(sequence, profile, body_start, body_end))
    return _ReadEndStructure(tuple(annotations), body_start, body_end)


def _adapter_order_status(annotations: Sequence[ReadEndAnnotation], profile: ReadEndProfile
                          ) -> Literal['not_specified', 'insufficient_evidence', 'consistent', 'inconsistent', 'ambiguous']:
    """Compare observed anchor order without treating absent anchors as observed."""
    expected = profile.expected_adapter_order
    if not expected:
        return 'not_specified'
    hits = sorted(set(hit for hit in annotations if hit.kind != 'poly_a' and hit.name in expected))
    if any(hit.ambiguous for hit in hits) or len({hit.orientation for hit in hits}) > 1:
        return 'ambiguous'
    if len(hits) < 2:
        return 'insufficient_evidence'
    if any(left.end > right.start for left, right in zip(hits, hits[1:])):
        return 'ambiguous'
    if hits[0].orientation == '-':
        hits.reverse()
    names = tuple(hit.name for hit in hits)
    return ('consistent' if any(expected[start:start + len(names)] == names
                               for start in range(len(expected) - len(names) + 1)) else 'inconsistent')


class ReadEndInferenceCache:
    """Bound reusable sequence matches without retaining reads or file handles.

    Keys contain the exact sequence, full profile fingerprint, mate and orientation.
    Placement, qualities and upstream tags are applied to a fresh view afterwards.
    Reusing a match cannot merge identities or turn relatives into independent reads.
    Entries and retained sequence bases are bounded; oversized reads are not cached.
    """

    def __init__(self, max_entries: int = 1024, max_bases: int = 1_000_000) -> None:
        for value in (max_entries, max_bases):
            if type(value) is not int or value < 0:
                raise ValueError('Read-end cache limits must be nonnegative integers')
        self.max_entries = max_entries
        self.max_bases = max_bases
        self.retained_bases = 0
        self.hits = 0
        self.misses = 0
        self._entries: OrderedDict[tuple[str, str, bool, int], _ReadEndStructure] = OrderedDict()

    def structure(self, sequence: str, profile: ReadEndProfile, reverse: bool, mate: int) -> _ReadEndStructure:
        """Return immutable sequence evidence; never cache a placement-specific cut."""
        key = (sequence, profile.fingerprint, reverse, mate)
        if key in self._entries:
            self.hits += 1
            self._entries.move_to_end(key)
            return self._entries[key]
        self.misses += 1
        result = _infer_structure(sequence, profile, reverse, mate)
        if self.max_entries and len(sequence) <= self.max_bases:
            self._entries[key] = result
            self.retained_bases += len(sequence)
            while len(self._entries) > self.max_entries or self.retained_bases > self.max_bases:
                previous, _ = self._entries.popitem(last=False)
                self.retained_bases -= len(previous[0])
        return result


def paired_insert_length(sequence: str, mate_sequence: str) -> int | None:
    """Infer insert length from a unique perfect inward-facing read overlap.

    Parameters
    ----------
    sequence, mate_sequence : str
        Original, untrimmed paired FASTQ ends in sequencing orientation.

    Returns
    -------
    int or None
        Insert length if exactly one overlap of at least 50 bases exists
        and it contains all four canonical bases. No adapter motif is used.
    """
    first, second = sequence.upper(), reverse_complement_dna(mate_sequence.upper())
    if min(len(first), len(second)) < 50:
        return None
    result = None
    # Either the reverse-complement starts inside the first read or the
    # first read starts inside it. Visit coincident starts only once.
    for text, prefix, sign in ((first, second, 1), (second, first, -1)):
        seed = prefix[:50]
        offset = text.find(seed, 0 if sign == 1 else 1)
        while offset >= 0:
            overlap = text[offset:offset + len(prefix)]
            if prefix.startswith(overlap):
                if result is not None or set(overlap) != set("ACGT"):
                    return None
                result = len(second) + sign * offset
            offset = text.find(seed, offset + 1)
    return result


def infer_read_ends(sequence: str, qualities: Sequence[int] | None = None,
                    profile: ReadEndProfile | None = None, *, reverse: bool = False,
                    mate: int = 0, mate_sequence: str | None = None, hard_clips: tuple[int, int] = (0, 0),
                    soft_clip_bounds: tuple[int, int] | None = None,
                    trim_adapters: bool = False, trim_poly_a: bool = False,
                    upstream_poly_a_length: int | None = None,
                    cache: ReadEndInferenceCache | None = None,
                    genomic_evidence: GenomicQueryEvidence | Callable[[], GenomicQueryEvidence] | None = None
                    ) -> ReadSequenceView:
    """Annotate technical motifs/tails and return explicit derived eligibility.

    Parameters
    ----------
    sequence : str
        Unchanged available original sequence; SAM SEQ orientation for BAM input.
    profile : ReadEndProfile or None
        Explicit library profile. None allows tail inference, not guessed adapters.
    mate_sequence : str or None
        Opposite raw FASTQ end from this same pair, in original sequencing
        orientation. Requires mate 1 or 2. A unique perfect overlap protects
        the inferred insert from 3-prime adapter cuts. Missing or inconclusive
        mate evidence leaves the single-end decision unchanged.
    soft_clip_bounds : (int, int) or None
        For aligned input, original query alignment start/end. No bases between
        these bounds can be trimmed, including CIGAR insertions. None denotes an
        unaligned sequence, where terminal candidate trimming is unconstrained.
    reverse : bool
        Whether SAM SEQ is reversed relative to original sequencing orientation.
    cache : ReadEndInferenceCache or None
        Optional bounded cache of sequence matches. It never caches placement
        geometry, quality scores or trimming decisions.
    genomic_evidence : GenomicQueryEvidence, callable, or None
        Original-query reference competitors with explicit sources. A callable
        is evaluated only if a motif or tail candidate matches; results are never cached
        with sequence-only matches. Missing context is not a negative result.
    trim_adapters, trim_poly_a : bool
        Opt-in terminal cuts and internal barriers. Internal motifs without an
        exact genomic competitor cannot establish a spanning inference. Poly-A/T inference is heuristic; this is not proof of a
        non-templated tail. Ambiguous adapter boundaries are not trimmed.

    Returns
    -------
    ReadSequenceView
        Unchanged available query and qualities, candidate annotations and one
        contiguous body plus separate ``usable_intervals``. Internal candidate
        bases remain in ``sequence`` for review. Hard-clipped sequence is unavailable;
        a candidate tail does not establish translation or transcript completeness.
    """
    profile = UNKNOWN_PROFILE if profile is None else profile
    if not isinstance(sequence, str) or not isinstance(profile, ReadEndProfile):
        raise ValueError('Read-end inference requires a sequence string and ReadEndProfile')
    if type(mate) is not int or mate not in (0, 1, 2) or type(reverse) is not bool:
        raise ValueError('Read-end inference requires mate 0/1/2 and boolean orientation')
    if len(hard_clips) != 2 or any(type(value) is not int or value < 0 for value in hard_clips):
        raise ValueError('Hard clips must be two nonnegative unavailable-base counts')
    if mate_sequence is not None and (not isinstance(mate_sequence, str) or not mate or reverse
                                      or soft_clip_bounds is not None or any(hard_clips)):
        raise ValueError("Mate sequence requires unaligned, original FASTQ ends and mate 1 or 2")
    if qualities is not None and len(qualities) != len(sequence):
        raise ValueError("Sequence and quality lengths differ")
    if upstream_poly_a_length is not None and type(upstream_poly_a_length) is not int:
        raise ValueError('An upstream poly-A length must be an integer or None')
    if soft_clip_bounds is not None and not 0 <= soft_clip_bounds[0] <= soft_clip_bounds[1] <= len(sequence):
        raise ValueError("Invalid aligned query bounds")
    seq_upper = sequence.upper()
    structure = (_infer_structure(seq_upper, profile, reverse, mate) if cache is None else
                 cache.structure(seq_upper, profile, reverse, mate))
    annotations, body_start, body_end = structure
    origin_evidence: GenomicQueryEvidence | None = None
    if annotations:
        if isinstance(genomic_evidence, GenomicQueryEvidence):
            origin_evidence = genomic_evidence
        elif genomic_evidence is not None:
            origin_evidence = genomic_evidence()
        if origin_evidence is not None:
            origin_evidence.validate_length(len(sequence))
        annotations = tuple(annotation._replace(
            origin='reference_unavailable' if origin_evidence is None else origin_evidence.origin(annotation.start, annotation.end),
            origin_sources=() if origin_evidence is None else origin_evidence.sources) for annotation in annotations)
    start, end = 0, len(sequence)
    barriers = []
    insert_length = None
    if mate_sequence and trim_adapters and any(a.kind == "adapter" and a.side == "right" for a in annotations):
        insert_length = paired_insert_length(sequence, mate_sequence)

    # First pass: evaluate internal barriers and terminal adapters/primers/linkers.
    for annotation in annotations:
        if annotation.side == 'internal':
            external = origin_evidence is not None and any(
                lo <= annotation.start < annotation.end <= hi for lo, hi, *_ in origin_evidence.external_matches)
            if trim_adapters and annotation.origin != 'reference_supported' and not external:
                barriers.append((annotation.start, annotation.end))
            continue
        if annotation.ambiguous:
            continue
        if annotation.kind in ("adapter", "primer", "linker") and trim_adapters:
            if annotation.origin in ('reference_supported', 'alignment_competitor'):
                continue
            cut = annotation.end if annotation.side == "left" else annotation.start
            if (insert_length is not None and annotation.kind == "adapter" and annotation.side == "right"
                    and cut < insert_length):
                continue
            # An adapter match crossing into aligned evidence is a conflict,
            # not permission to trim that evidence or rewrite its CIGAR.
            if soft_clip_bounds is not None and (
                    annotation.end > soft_clip_bounds[0] if annotation.side == "left"
                    else annotation.start < soft_clip_bounds[1]):
                continue
            if annotation.side == "left":
                start = max(start, cut)
            else:
                end = min(end, cut)

    # When a terminal adapter hit was rejected (genomic/aligned conflict or trim_adapters=False),
    # also scan the true outer end(s) for poly-A/T tails so an untrimmed adapter candidate
    # never masks a real soft-clipped poly-A/T tail (#1061).
    untrimmed_left = body_start > 0 and start == 0
    untrimmed_right = body_end < len(sequence) and end == len(sequence)
    if untrimmed_left or untrimmed_right:
        fallback_tails = [
            tail
            for tail in poly_a_matches(seq_upper, profile, 0, len(sequence))
            if (tail.side == "left" and untrimmed_left) or (tail.side == "right" and untrimmed_right)
        ]
        if fallback_tails:
            if origin_evidence is None and genomic_evidence is not None:
                origin_evidence = (
                    genomic_evidence
                    if isinstance(genomic_evidence, GenomicQueryEvidence)
                    else genomic_evidence()
                )
                if origin_evidence is not None:
                    origin_evidence.validate_length(len(sequence))
            existing_keys = {(a.start, a.end, a.side, a.name, a.kind) for a in annotations}
            extra_ann: list[ReadEndAnnotation] = []
            for tail in fallback_tails:
                annotated_tail = tail._replace(
                    origin='reference_unavailable' if origin_evidence is None else origin_evidence.origin(tail.start, tail.end),
                    origin_sources=() if origin_evidence is None else origin_evidence.sources,
                )
                key = (annotated_tail.start, annotated_tail.end, annotated_tail.side, annotated_tail.name, annotated_tail.kind)
                if key not in existing_keys:
                    existing_keys.add(key)
                    extra_ann.append(annotated_tail)
            if extra_ann:
                annotations = annotations + tuple(extra_ann)

    # Second pass: evaluate poly-A/T tails anchored at the effective read end (0/len or post-adapter cut).
    if trim_poly_a:
        for annotation in annotations:
            if annotation.kind != "poly_a" or annotation.ambiguous:
                continue
            # A tail behind an untrimmed adapter cannot be removed as an internal interval:
            # require the tail to start at the current effective outer end.
            if annotation.side == "left" and annotation.start != start:
                continue
            if annotation.side == "right" and annotation.end != end:
                continue
            cut = annotation.end if annotation.side == "left" else annotation.start
            if soft_clip_bounds is not None:
                cut = min(cut, soft_clip_bounds[0]) if annotation.side == "left" else max(cut, soft_clip_bounds[1])
            removed = (start, cut) if annotation.side == 'left' else (cut, end)
            if (origin_evidence is not None and removed[0] < removed[1]
                    and origin_evidence.origin(*removed) in ('reference_supported', 'alignment_competitor')):
                continue
            if annotation.side == "left":
                start = max(start, cut)
            else:
                end = min(end, cut)
    # Entirely A/T sequences can have overlapping terminal candidates.
    end = max(start, end)
    tail_status: Literal['not_reported', 'estimate', 'estimation_failed', 'invalid_tag'] = (
        'not_reported' if upstream_poly_a_length is None else 'estimate' if upstream_poly_a_length > 0
        else 'estimation_failed' if upstream_poly_a_length in (-1, 0) else 'invalid_tag')
    return ReadSequenceView(sequence, None if qualities is None else tuple(qualities),
                            start, end, tuple(sorted(annotations)),
                            (profile.name, profile.version, profile.fingerprint), reverse, (hard_clips[0], hard_clips[1]),
                            upstream_poly_a_length, tuple(sorted(set(barriers))), origin_evidence, tail_status,
                            _adapter_order_status(annotations, profile))


def read_sequence_view_from_alignment(read: pysam.AlignedSegment, profile: ReadEndProfile | None = None, *,
                                      trim_adapters: bool = False,
                                      trim_poly_a: bool = False,
                                      cache: ReadEndInferenceCache | None = None,
                                      clip_reference=None) -> ReadSequenceView:
    """Build an original-query view without altering the pysam record or tags."""
    cigar = read.cigartuples or ()
    hard_clips = (cigar[0][1] if cigar and cigar[0][0] == 5 else 0,
                  cigar[-1][1] if cigar and cigar[-1][0] == 5 else 0)
    if read.query_sequence is None:
        raise ValueError("Cannot annotate unavailable SEQ")
    reported_tail = read.get_tag('pt') if read.has_tag('pt') else None
    tail_length = reported_tail if type(reported_tail) is int else None
    mate_bits = (read.flag & 0xC0) if read.is_paired else 0
    mate = 1 if mate_bits == 0x40 else 2 if mate_bits == 0x80 else 0
    evidence = None
    contexts: dict[tuple[int, int, str, str], str] = {}
    if clip_reference is not None:
        # Only sequence-only motif matches can be shared between placements.
        if cache is None:
            cache = ReadEndInferenceCache()
        effective_profile = profile or UNKNOWN_PROFILE
        seq_upper = read.query_sequence.upper()
        structure = cache.structure(seq_upper, effective_profile, read.is_reverse, mate)
        annotations = structure.annotations
        poly_a_candidates = [a for a in annotations if a.kind == "poly_a"]
        if structure.body_start > 0 or structure.body_end < len(seq_upper):
            poly_a_candidates.extend(poly_a_matches(seq_upper, effective_profile, 0, len(seq_upper)))
        if annotations or poly_a_candidates or read.query_alignment_length < len(read.query_sequence):
            evidence = clip_reference.evidence(read, annotations, genomic_query_evidence_from_alignment(read))
            for a in poly_a_candidates:
                key = (a.start, a.end, a.side, a.name)
                if key not in contexts:
                    contexts[key] = clip_reference.tail_context(read, a)
            templated = tuple(
                (lo, hi) for (lo, hi, _side, _name), state in contexts.items() if state == "templated"
            )
            if templated:
                evidence = replace(evidence, exact_intervals=evidence.exact_intervals + templated)
    view = infer_read_ends(
        read.query_sequence, read.query_qualities, profile, reverse=read.is_reverse, mate=mate,
        hard_clips=hard_clips,
        soft_clip_bounds=None if read.is_unmapped else (read.query_alignment_start, read.query_alignment_end),
        trim_adapters=trim_adapters, trim_poly_a=trim_poly_a,
        upstream_poly_a_length=tail_length, cache=cache,
        genomic_evidence=evidence or (lambda: genomic_query_evidence_from_alignment(read)))
    if evidence is not None and clip_reference is not None:
        view = view._replace(genomic_evidence=evidence, annotations=tuple(
            a._replace(
                tail_context=contexts.get(
                    (a.start, a.end, a.side, a.name),
                    clip_reference.tail_context(read, a),
                )
            )
            if a.kind == "poly_a"
            else a
            for a in view.annotations
        ))
    if reported_tail is not None and tail_length is None:
        view = view._replace(upstream_poly_a_status='invalid_tag')
    return view
