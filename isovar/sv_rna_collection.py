"""Bounded original-record acquisition around nominated SV adjacencies."""

from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict, deque
from copy import deepcopy
from dataclasses import dataclass, field
from heapq import heappop, heappush, heappushpop, merge
from itertools import chain, groupby, islice
from math import isfinite
from time import monotonic

from .chimeric_alignment import sa_entries
from .contig_resolution import require_resolved_contig
from .default_parameters import (
    SV_BREAKPOINT_WINDOW, SV_MAX_QUERIES, SV_MAX_RECORDS, SV_MAX_READ_GROUPS,
    SV_MAX_SCANNED_RECORDS, SV_MAX_QUERY_BASES, SV_MAX_SEGMENT_PLACEMENTS, SV_TIMEOUT_SECONDS,
)
from .read_identity import sam_record_id, segment_identity
from .rna_path_geometry import interval_contains, merge_intervals

_HOP_WINDOW = 1000  # Nearby SA/mate targets share one indexed query.
_MAX_GAP_SCANS = 16  # Seek past dense unrequested gaps instead of decoding them.
_MAX_ADAPTIVE_GAP = 65536  # Never stream between distant loci.
_MAX_SPAN_ENDS = 1024  # Bound gap work even when many long reads span it.
_MAX_DEFERRED_LINKS = 64  # Re-seek rather than retaining unbounded SAM payloads.


class _LibraryRead:
    """Expose a library and shared contig name without altering the SAM payload."""

    __slots__ = ("read", "library_id", "reference_name")

    def __init__(self, read, library_id, contig):
        self.read = read
        self.library_id = library_id
        self.reference_name = contig

    def __getattr__(self, name):
        return getattr(self.read, name)


class PooledIndexedAlignments:
    """Merge one indexed query across compatible technical libraries.

    Keep one lookahead per library. The SV search owns the shared scan,
    assembly and time limits, including both orientations and rescue.
    """

    def __init__(self, pool, variant, collector):
        self.libraries = pool.libraries
        self.headers_by_library = pool.headers_by_library
        self.collector = collector
        self.names = {}
        if variant is None:
            # Use the first header as the vocabulary for multi-contig paths.
            first = pool.libraries[0][1]
            self.references, self.lengths = first.references, first.lengths
        else:
            self.references = (variant.contig,)
            self.lengths = (self.resolve(variant.contig, variant),)
        self._length_by_name = dict(zip(self.references, self.lengths))

    def get_reference_length(self, contig):
        if contig in self._length_by_name:
            return self._length_by_name[contig]
        length = self.resolve(contig)
        self._length_by_name[contig] = length
        return length

    def resolve(self, contig, variant=None):
        names, lengths = [], set()
        for _, bam in self.libraries:
            resolution = (self.collector.resolve_variant_contig(variant, bam) if variant is not None
                          else self.collector.resolve_contig(bam, contig))
            name = require_resolved_contig(resolution, bam)
            lengths.add(bam.get_reference_length(name))
            names.append(name)
        if len(lengths) != 1:
            raise ValueError("Incompatible lengths for pooled contig")
        self.names[contig] = names
        return lengths.pop()

    def has_index(self):
        return all(bam.has_index() for _, bam in self.libraries)

    def fetch(self, contig, *args, **kwargs):
        def stream(library_id, bam, name):
            for read in bam.fetch(name, *args, **kwargs):
                yield _LibraryRead(read, library_id, contig if contig != "*" else None)

        if contig != "*" and contig not in self.names:
            self.resolve(contig)
        names = self.names.get(contig, ["*"] * len(self.libraries))
        streams = [stream(*entry, name) for entry, name in zip(self.libraries, names)]
        if contig == "*":
            return chain.from_iterable(streams)
        return merge(*streams, key=lambda r: r.reference_start)


def structural_record_key(read):
    """Cheap structural key for O(1) dedup without allocating ``cigarstring`` or SAM text."""
    lib_id = read.library_id if isinstance(read, _LibraryRead) else ""
    return (
        lib_id,
        read.reference_id,
        read.reference_start,
        read.flag,
        read.query_name or "",
    )


def record_key(read):
    """Deduplicate repeated fetches within a library, retaining original SAM hashes."""
    digest = sam_record_id(read)
    if isinstance(read, _LibraryRead):
        return (read.library_id, digest)
    return digest


class RecordDeduplicator:
    """Two-tier SAM record deduplicator avoiding eager ``to_string()`` / SHA-256 (#1086).

    Unique records pay only a cheap structural tuple lookup. Exact SAM-text
    comparison runs only when two records share the exact same structural key
    (such as overlapping breakpoint windows or hop queries), and ``sam_record_id``
    is computed only if two genuinely distinct records collide on the same key.
    """

    __slots__ = ("_buckets", "_count", "_texts")

    def __init__(self, buckets=None, count=0, texts=None):
        self._buckets = {} if buckets is None else buckets
        self._count = count
        self._texts = {} if texts is None else texts

    def __len__(self):
        return self._count

    def copy(self):
        copied = {
            k: (list(v) if isinstance(v, list) else v)
            for k, v in self._buckets.items()
        }
        return RecordDeduplicator(copied, self._count, dict(self._texts))

    def _cached_text(self, read) -> str:
        rid = id(read)
        text = self._texts.get(rid)
        if text is None:
            text = read.to_string()
            self._texts[rid] = text
        return text

    def _same_record(self, existing, read, read_text=None):
        if existing is read:
            return True, read_text
        if (
            existing.mapping_quality != read.mapping_quality
            or existing.next_reference_id != read.next_reference_id
            or existing.next_reference_start != read.next_reference_start
            or existing.query_sequence != read.query_sequence
        ):
            return False, read_text
        if read_text is None:
            read_text = read.to_string()
        return self._cached_text(existing) == read_text, read_text

    def contains(self, read) -> bool:
        """Return True if an identical SAM record is already stored."""
        skey = structural_record_key(read)
        existing = self._buckets.get(skey)
        if existing is None:
            return False
        if not isinstance(existing, list):
            same, _ = self._same_record(existing, read)
            return same
        read_text = None
        for prev in existing:
            same, read_text = self._same_record(prev, read, read_text)
            if same:
                return True
        return False

    def add(self, read) -> bool:
        """Insert ``read`` if not already present; return True if newly added."""
        skey = structural_record_key(read)
        existing = self._buckets.get(skey)
        if existing is None:
            self._buckets[skey] = read
            self._count += 1
            return True
        if not isinstance(existing, list):
            same, _ = self._same_record(existing, read)
            if same:
                return False
            self._buckets[skey] = [existing, read]
            self._count += 1
            return True
        read_text = None
        for prev in existing:
            same, read_text = self._same_record(prev, read, read_text)
            if same:
                return False
        existing.append(read)
        self._count += 1
        return True

    def items(self):
        """Yield deterministic ``(key, read)`` pairs sorted by structural key."""
        for skey in sorted(self._buckets):
            entry = self._buckets[skey]
            if not isinstance(entry, list):
                yield skey, entry
            else:
                for digest, read in sorted((sam_record_id(r), r) for r in entry):
                    yield (skey, digest), read

    def values(self):
        """Yield deduplicated records in deterministic sorted order."""
        for _, read in self.items():
            yield read

    def filter_excluding_fragments(self, excluded_fragments):
        """Return a new deduplicator omitting records whose fragment is in ``excluded_fragments``."""
        if not excluded_fragments:
            return self
        kept = RecordDeduplicator()
        for skey in sorted(self._buckets):
            entry = self._buckets[skey]
            if not isinstance(entry, list):
                if segment_identity(entry)[:2] not in excluded_fragments:
                    kept._buckets[skey] = entry
                    kept._count += 1
            else:
                remaining = [
                    r for r in entry if segment_identity(r)[:2] not in excluded_fragments
                ]
                if len(remaining) == 1:
                    kept._buckets[skey] = remaining[0]
                    kept._count += 1
                elif remaining:
                    kept._buckets[skey] = remaining
                    kept._count += len(remaining)
        return kept


class SVBudgetExceeded(Exception):
    """Stop this event without promoting an incomplete reconstruction."""


def clone_json_value(value):
    """Return an independent deep copy of plain JSON-like dicts, lists, and tuples.

    Recursively clones nested ``dict``, ``list``, and ``tuple`` containers while
    returning immutable scalars as-is, falling back to ``deepcopy`` for any
    other type. Avoids hardcoded key lists so future nested fields added to an
    audit record can never silently share mutable state across cached searches.
    """
    value_type = type(value)
    if value_type is dict:
        return {key: clone_json_value(item) for key, item in value.items()}
    if value_type is list:
        return [clone_json_value(item) for item in value]
    if value_type is tuple:
        return tuple(clone_json_value(item) for item in value)
    if value_type in (str, int, float, bool, type(None)):
        return value
    return deepcopy(value)


@dataclass(slots=True)
class CompletedSearch:
    """One event's bounded record selection, its audit and optional intron extension."""

    bam: object
    plan: tuple
    records: RecordDeduplicator
    audit: dict
    introns: tuple | None = None
    record_objs: set = field(default_factory=set, repr=False, compare=False)
    record_ids_by_obj: dict = field(default_factory=dict, repr=False, compare=False)
    gaps_cache: dict = field(default_factory=dict, repr=False, compare=False)
    retained_intron_cache: dict = field(default_factory=dict, repr=False, compare=False)


@dataclass(slots=True)
class SVSearchBudget:
    """Shared limits for the indexed RNA search across one SV's orientations.

    Charge scans before de-duplication and segment groups before materializing
    per-base observations. Both orientations can reuse a completed
    search and segment builds. Every new scan and every cache miss still consumes the same
    event budget, which bounds the lifetime and size of the cache.
    """

    flank: int
    max_scanned_records: int = SV_MAX_SCANNED_RECORDS
    max_read_groups: int = SV_MAX_READ_GROUPS
    max_query_bases: int = SV_MAX_QUERY_BASES
    timeout_seconds: float = SV_TIMEOUT_SECONDS
    scanned_records: int = field(default=0, init=False)
    read_groups: int = field(default=0, init=False)
    query_bases: int = field(default=0, init=False)
    deadline: float = field(init=False)
    completed_search: CompletedSearch | None = field(default=None, init=False, repr=False, compare=False)
    observation_cache: dict = field(default_factory=dict, init=False, repr=False, compare=False)
    frame_panel_cache: dict = field(default_factory=dict, init=False, repr=False, compare=False)
    peptide_report_cache: dict = field(default_factory=dict, init=False, repr=False, compare=False)

    def __post_init__(self):
        for name in ("flank", "max_scanned_records", "max_read_groups", "max_query_bases"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if (type(self.timeout_seconds) not in (int, float)
                or not isfinite(self.timeout_seconds) or self.timeout_seconds <= 0):
            raise ValueError("timeout_seconds must be a finite positive number")
        self.deadline = monotonic() + self.timeout_seconds

    def check(self):
        if monotonic() >= self.deadline:
            raise SVBudgetExceeded("timeout")

    def scan(self):
        self.check()
        if self.scanned_records >= self.max_scanned_records:
            raise SVBudgetExceeded("scanned_record_limit")
        self.scanned_records += 1

    def build_group(self, records):
        # A single multiply placed segment can exhaust pairwise linkage
        # work before the next group. Never truncate its alternatives.
        if len(records) > SV_MAX_SEGMENT_PLACEMENTS:
            raise SVBudgetExceeded("segment_placement_limit")
        bases = sum(r.query_length or r.infer_query_length() or 0 for r in records)
        self.account_group(bases)

    def observation_limit(self, groups):
        """Check whether all eligible groups would fit, without charging any."""
        read_groups = self.read_groups
        query_bases = self.query_bases
        for records in groups:
            self.check()
            if len(records) > SV_MAX_SEGMENT_PLACEMENTS:
                return "segment_placement_limit"
            bases = sum(r.query_length or r.infer_query_length() or 0 for r in records)
            if read_groups >= self.max_read_groups:
                return "read_group_limit"
            if query_bases + bases > self.max_query_bases:
                return "query_base_limit"
            read_groups += 1
            query_bases += bases
        return None

    def account_group(self, bases):
        """Charge one unique mapped or rescued segment before using it in a path."""
        self.check()
        if self.read_groups >= self.max_read_groups:
            raise SVBudgetExceeded("read_group_limit")
        if self.query_bases + bases > self.max_query_bases:
            raise SVBudgetExceeded("query_base_limit")
        self.read_groups += 1
        self.query_bases += bases

    def summary(self):
        return dict(flank=self.flank, max_segment_placements=SV_MAX_SEGMENT_PLACEMENTS,
                    scanned_records=self.scanned_records,
                    max_scanned_records=self.max_scanned_records, read_groups=self.read_groups,
                    max_read_groups=self.max_read_groups, query_bases=self.query_bases,
                    max_query_bases=self.max_query_bases, timeout_seconds=self.timeout_seconds)


def _hop_targets(read):
    """SA and mate locations: retrieval hints only, never observations."""
    targets, notes = [], set()
    if read.has_tag("SA"):
        try:
            targets.extend((contig, position) for contig, position, *_ in sa_entries(read.get_tag("SA")))
        except ValueError:
            notes.add("unparseable_SA_tag")
    if read.is_paired:
        if read.next_reference_id >= 0 and read.next_reference_start >= 0:
            targets.append((read.next_reference_name, read.next_reference_start))
        else:
            notes.add("mate_location_unavailable")
    return targets, notes


def query_batches(regions, windows):
    """Group sorted queries within a breakpoint window or across short gaps."""
    if windows:
        def window(query):
            c, start, _, _ = query
            return c, next(lo for lo, hi in windows[c] if lo <= start < hi)

        for _, group in groupby(regions, key=window):
            yield list(group)
        return

    batch = []
    for query in regions:
        if batch and (query[0] != batch[-1][0] or query[1] - batch[-1][2] > _MAX_ADAPTIVE_GAP):
            yield batch
            batch = []
        batch.append(query)
    if batch:
        yield batch


def background_streams(bam, budget, regions, windows, covered):
    """Serve sorted disjoint exon or link queries in their original order.

    Each read is encountered in the first interval it overlaps, including
    through CIGAR N or D. Exons accept any fragment. For filtered links a
    placement can first be eligible in a later interval. Defer just those
    matches, in file order, until their logical query is admitted.
    """
    def take(index, left, right):
        nonlocal pending, stream, restart
        if restart:
            stream = bam.fetch(contig, left, stop)
            pending = None
            span_ends.clear()
            restart = False
        for _ in range(len(deferred)):
            destination, read = deferred.popleft()
            if destination == index:
                yield read
            else:
                deferred.append((destination, read))

        # Seeking to the next exon re-reads every placement spanning it.
        # Scale the gap allowance with that cost. Only the longest end
        # coordinates are needed, never the spanning payloads.
        while span_ends and span_ends[0] <= left:
            heappop(span_ends)
        gap_limit = _MAX_GAP_SCANS if windows else max(1, len(span_ends))
        skipped = 0
        while True:
            if pending is None:
                pending = next(stream, None)
                if pending is None:
                    return
                budget.scan()
            if pending.reference_start >= right:
                return
            read, pending = pending, None
            start = read.reference_start
            end = read.reference_end or start + 1
            if end <= left:
                skipped += 1
                if skipped == gap_limit:
                    stream = bam.fetch(contig, left, stop)
                    span_ends.clear()
                    deferred.clear()
                continue
            if not windows and end > right and right < stop:
                if len(span_ends) < _MAX_SPAN_ENDS:
                    heappush(span_ends, end)
                else:
                    heappushpop(span_ends, end)
            if primary and any(start < b and a < end for a, b in primary):
                continue
            if not targets or read.query_name is None:
                yield read
                continue
            # Avoid reading tags on unrelated records at deep hop targets.
            # A matching name still requires the exact library/read group.
            if read.query_name not in names:
                continue
            rows = targets.get(segment_identity(read)[:2], ())
            slot = bisect_left(rows, index)
            if slot == len(rows):
                continue
            destination = rows[slot]
            if destination == index:
                yield read
            elif not restart and intervals[destination][0] < end:
                if len(deferred) < _MAX_DEFERRED_LINKS:
                    deferred.append((destination, read))
                else:
                    # A new indexed fetch at the next target will recover
                    # every deferred record, including the overflow.
                    deferred.clear()
                    restart = True

    for group in query_batches(regions, windows):
        contig = group[0][0]
        primary = covered[contig] if windows else ()
        intervals = []
        targets = defaultdict(list)
        for i, (_, a, b, fragments) in enumerate(group):
            for lo, hi in primary:
                if lo <= a < hi:
                    a = hi
                if lo < b <= hi:
                    b = lo
            intervals.append((a, b))
            for fragment in fragments or ():
                targets[fragment].append(i)
        names = {name for _, name in targets}
        stop = intervals[-1][1]
        stream = bam.fetch(contig, intervals[0][0], stop)
        pending = None
        span_ends = []
        deferred = deque()
        restart = False
        for i, (start, end) in enumerate(intervals):
            yield take(i, start, end)


def collect_sv_records(bam, regions, references, max_records=SV_MAX_RECORDS, max_queries=SV_MAX_QUERIES,
                       breakpoints=(), breakpoint_window=SV_BREAKPOINT_WINDOW, *, budget=None, plan_links=None):
    """Fetch both breakpoint neighborhoods and their links before background.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed alignments.
    regions : iterable of (str, int, int)
        Explicit 0-based half-open search intervals. Exons of every reference
        model are searched too.
    references : iterable of FusionReference
    max_records, max_queries : int
        Resource limits. Reaching one is reported, never silent.
    breakpoints : iterable of FusionBreakpoint
        Each is searched ``breakpoint_window`` bases to either side. Distinct
        windows take turns admitting records, then their observed SA/mate
        links are recovered before other regional/reference-exon queries.
    budget : SVSearchBudget, optional
        Charge all scans. With breakpoints, restrict acquisition to their
        flanks. Explicit exon regions without breakpoints use the same
        scan limits and can follow bounded, fragment-specific SA/mate links.

    plan_links : callable, optional
        For adaptive RNA, return priority fragment IDs and an optional
        observation limit from the completed regional records. Follow only
        priority links if limited. Withhold unresolved fragments as a unit.

    Returns
    -------
    records : list of pysam.AlignedSegment
        Unmodified records, including competing placements, in a stable order.
    acquisition : dict
        Requested intervals, logical regional/hop queries and limitations.
        Identical searches share physical I/O within an event, including
        the same incomplete query flags when a record or query cap binds.
        Records reachable only through unplaced mates or genome-wide
        realignment are not assessed.
    """
    lengths = dict(zip(bam.references, bam.lengths))
    restricted = budget is not None and bool(breakpoints)
    if plan_links is not None and (budget is None or breakpoints):
        raise ValueError("Local evidence recovery requires a bounded adaptive region search")
    spans, priority = defaultdict(list), set()
    windows = defaultdict(list)
    if budget is not None:
        budget.check()
        if budget.flank < breakpoint_window:
            raise ValueError("Search flank cannot be smaller than the breakpoint window")
    for breakpoint in breakpoints:
        if breakpoint.contig not in lengths:
            raise ValueError("Breakpoint contig %r is absent from the alignments" % breakpoint.contig)
        if breakpoint.position > lengths[breakpoint.contig]:
            raise ValueError("Breakpoint position exceeds alignment contig length")
        start = max(0, breakpoint.position - breakpoint_window)
        end = min(lengths[breakpoint.contig], breakpoint.position + breakpoint_window)
        if budget is not None:
            windows[breakpoint.contig].append((
                max(0, breakpoint.position - budget.flank),
                min(lengths[breakpoint.contig], breakpoint.position + budget.flank)))
        spans[breakpoint.contig].append((start, end))
        priority.add((breakpoint.contig, start, end, None))
    windows = {c: merge_intervals(intervals) for c, intervals in windows.items()}
    for contig, start, end in list(regions) + [(r.contig, a, b) for r in references for a, b in r.exons]:
        if (contig not in lengths or type(start) is not int or type(end) is not int
                or not 0 <= start < end or start >= lengths[contig]
                or (budget is None and end > lengths[contig])):
            raise ValueError("Invalid or unavailable SV search interval: %r" % ((contig, start, end),))
        if not restricted:
            spans[contig].append((start, end))
        else:
            for lo, hi in windows.get(contig, ()):
                if max(lo, start) < min(hi, end):
                    spans[contig].append((max(lo, start), min(hi, end)))
    searched = {contig: merge_intervals(intervals) for contig, intervals in spans.items()}
    if budget is not None:
        # Reciprocal views typically request the same search. Retain one
        # bounded set of original records, never a copy per overlapping exon.
        # Filtered hops are deterministic only for the complete plan.
        plan = (sorted(priority), windows, searched, max_records, max_queries)
        previous = budget.completed_search
        if plan_links is None and previous is not None and previous.bam is bam and previous.plan == plan:
            budget.check()
            return list(previous.records.values()), clone_json_value(previous.audit)
        budget.completed_search = None
    records, hops, region_queries, requested, limitations = RecordDeduplicator(), [], [], set(), set()
    covered = defaultdict(list)
    unresolved = set()
    queries = 0

    def collect(pending, interleave=False, streams=None):
        """Interleave breakpoint windows fairly without reopening the BAM per window (#1069)."""
        nonlocal queries
        targets = defaultdict(set)
        rows = []
        for contig, start, end, fragments in pending:
            row = dict(contig=contig, start=start, end=end, fetched=False, complete=False)
            if fragments is None:
                row['priority'] = interleave
                region_queries.append(row)
            else:
                row['fragments'] = len(fragments)
                hops.append(row)
            rows.append(row)

        # Prefetch the first K - 1 breakpoint windows on the already-open handle
        # (default multiple_iterators=False) up to a fair bounded cap, then stream
        # the last window directly on the same handle during round-robin. This avoids
        # htslib reopening the BAM and reloading .bai/.crai on every breakpoint window
        # while preserving exact round-robin record order and budget accounting.
        prefetched: list[tuple[list, bool] | None] = [None] * len(pending)
        if interleave and streams is None and len(pending) > 1 and "record_limit" not in limitations:
            num_fetchable = min(len(pending), max(0, max_queries - queries))
            if num_fetchable > 1:
                rem_records = max(0, max_records - len(records))
                if budget is not None:
                    rem_scans = max(0, budget.max_scanned_records - budget.scanned_records)
                    buf_cap = min(max(rem_records, 1), (rem_scans // num_fetchable) + 1)
                else:
                    buf_cap = max(rem_records, 1)
                for idx in range(num_fetchable - 1):
                    contig, start, end, _ = pending[idx]
                    buf = []
                    exhausted = True
                    for step_i, read in enumerate(bam.fetch(contig, start, end)):
                        if budget is not None and (step_i & 255) == 0:
                            budget.check()
                        if len(buf) >= buf_cap:
                            exhausted = False
                            break
                        buf.append(read)
                    prefetched[idx] = (buf, exhausted)

        def fetch(query, slot):
            contig, start, end, _ = query
            pref = prefetched[slot]
            if pref is not None:
                buf, exhausted = pref
                for read in buf:
                    if budget is not None:
                        budget.scan()
                    yield read
                if exhausted:
                    return
                # Resume only if the fair buffer actually drained. If no other
                # iterator remains active on ``bam``, reuse the open handle;
                # otherwise fall back to ``multiple_iterators=True``.
                resume_stream = (
                    bam.fetch(contig, start, end, multiple_iterators=True)
                    if (interleave and len(active) > 1)
                    else bam.fetch(contig, start, end)
                )
                for read in islice(resume_stream, len(buf), None):
                    if budget is not None:
                        budget.scan()
                    yield read
                return
            for read in bam.fetch(contig, start, end):
                if budget is not None:
                    budget.scan()
                yield read

        def _process_read(read, fragments, targets):
            if read.query_name is None:
                limitations.add("unnamed_records_skipped")
                return "skipped"
            fragment = segment_identity(read)[:2]
            if fragments is not None and fragment not in fragments:
                return "skipped"
            if len(records) >= max_records:
                if records.contains(read):
                    return "skipped"
                limitations.add("record_limit")
                return "limit"
            if not records.add(read):
                return "skipped"
            hop_targets, notes = _hop_targets(read)
            limitations.update(notes)
            for target_contig, position in hop_targets:
                if target_contig not in lengths or not 0 <= position < lengths[target_contig]:
                    limitations.add("unavailable_SA_or_mate_contig")
                elif restricted and not interval_contains(windows.get(target_contig, ()), position):
                    limitations.add("link_outside_breakpoint_windows")
                elif (target_contig, position, fragment) not in requested:
                    requested.add((target_contig, position, fragment))
                    targets[target_contig, position].add(fragment)
            return "added"

        if not interleave or len(pending) <= 1:
            try:
                for slot, (query, row) in enumerate(zip(pending, rows)):
                    contig, start, end, fragments = query
                    if queries >= max_queries or "record_limit" in limitations:
                        limitations.add("query_limit" if queries >= max_queries else "record_limit")
                        continue
                    queries += 1
                    row['fetched'] = True
                    reads = fetch(query, slot) if streams is None else next(streams)
                    stopped = False
                    for read in reads:
                        if _process_read(read, fragments, targets) == "limit":
                            stopped = True
                            break
                    if stopped:
                        break
                    row['complete'] = True
                    if fragments is None:
                        covered[contig] = merge_intervals(covered[contig] + [(start, end)])
            except SVBudgetExceeded as exc:
                if plan_links is None or not pending or pending[0][3] is None or str(exc) != "scanned_record_limit":
                    raise
                limitations.add(str(exc))
            if plan_links is not None:
                for (_, _, _, fragments), row in zip(pending, rows):
                    if fragments and not row["complete"]:
                        unresolved.update(fragments)
            return targets

        yield_batch = max(1, min(64, max_records // (2 * len(pending))))

        def scan(query, row, slot):
            nonlocal queries
            contig, start, end, fragments = query
            if queries >= max_queries or "record_limit" in limitations:
                limitations.add("query_limit" if queries >= max_queries else "record_limit")
                return
            queries += 1
            row['fetched'] = True
            reads = fetch(query, slot) if streams is None else next(streams)
            batch_count = 0
            for read in reads:
                status = _process_read(read, fragments, targets)
                if status == "limit":
                    return
                if status == "added":
                    batch_count += 1
                    if batch_count >= yield_batch:
                        batch_count = 0
                        yield
            row['complete'] = True
            if fragments is None:
                covered[contig] = merge_intervals(covered[contig] + [(start, end)])

        active = deque(scan(query, row, slot) for slot, (query, row) in enumerate(zip(pending, rows)))
        try:
            while active and "record_limit" not in limitations:
                try:
                    next(active[0])
                except StopIteration:
                    active.popleft()
                else:
                    active.rotate(-1)
        except SVBudgetExceeded as exc:
            # Only filtered links may fail independently of a completed
            # regional search. A partial region or expired deadline aborts.
            if plan_links is None or not pending or pending[0][3] is None or str(exc) != "scanned_record_limit":
                raise
            limitations.add(str(exc))
        finally:
            for iterator in active:
                iterator.close()
        if plan_links is not None:
            for (_, _, _, fragments), row in zip(pending, rows):
                if fragments and not row["complete"]:
                    unresolved.update(fragments)
        return targets

    def recover(targets, priority_fragments=()):
        while targets:
            pending = []
            for contig, position in sorted(targets):
                # Planned background regions are not evidence of retrieval.
                # Only exhausted, unfiltered queries can make a hop redundant.
                if interval_contains(covered[contig], position):
                    continue
                if (pending and pending[-1][0] == contig and position - pending[-1][2] < _HOP_WINDOW
                        and (not restricted or any(lo <= pending[-1][1] and position < hi
                                                  for lo, hi in windows[contig]))):
                    previous = pending[-1]
                    pending[-1] = (contig, previous[1], position + 1, previous[3] | targets[contig, position])
                else:
                    pending.append((contig, position, position + 1, frozenset(targets[contig, position])))
            streams = None
            if budget is not None and not restricted:
                # Keep merged hop intervals intact. Each batch must remain
                # coordinate sorted for shared alignment streams.
                if priority_fragments:
                    pending.sort(key=lambda q: q[3].isdisjoint(priority_fragments))
                batches = groupby(pending[:max_queries - queries],
                                  key=lambda q: q[3].isdisjoint(priority_fragments))
                streams = (stream for _, batch in batches
                           for stream in background_streams(bam, budget, batch, windows, covered))
            targets = collect(pending, streams=streams)
            if limitations & {"query_limit", "record_limit", "scanned_record_limit"}:
                if plan_links is not None:
                    for (c, position), fragments in targets.items():
                        if not interval_contains(covered[c], position):
                            unresolved.update(fragments)
                break

    recover(collect(sorted(priority), interleave=True))
    if not limitations & {"query_limit", "record_limit"}:
        background = [(c, a, b, None) for c in sorted(searched) for a, b in searched[c]
                      if not any(start <= a and b <= end for start, end in covered[c])]
        streams = None
        if budget is not None:
            streams = background_streams(
                bam, budget, background[:max_queries - queries], windows, covered)
        targets = collect(background, streams=streams)
        priority_fragments = set()
        if plan_links is not None and targets:
            # Only links outside completed, unfiltered regions need a lookup.
            targets = {(c, p): fragments for (c, p), fragments in targets.items()
                       if not interval_contains(covered[c], p)}
            if targets and all(row["complete"] for row in region_queries):
                priority_fragments, limit = plan_links(records.values())
                if limit:
                    limitations.add(limit)
                    for fragments in targets.values():
                        unresolved.update(fragments - priority_fragments)
                    targets = {target: fragments & priority_fragments for target, fragments in targets.items()
                               if not fragments.isdisjoint(priority_fragments)}
        recover(targets, priority_fragments)
    if unresolved:
        limitations.add("incomplete_fragment_links")
    selected = records.filter_excluding_fragments(unresolved)
    selected_list = list(selected.values())
    audit = dict(
        searched_regions=[[c, a, b] for c in sorted(searched) for a, b in searched[c]],
        region_queries=region_queries, hop_queries=hops, queries=queries, records=len(selected_list),
        limitations=sorted(limitations),
        scope=("breakpoint_windows" if restricted else "indexed_regions_and_observed_SA_or_mate_locations"),
        **({"breakpoint_windows": [[c, a, b] for c in sorted(windows) for a, b in windows[c]]}
           if restricted else {}),
        genome_wide_competing_placements_assessed=False)
    if unresolved:
        audit["unassessed_link_fragments"] = len(unresolved)
        audit["excluded_link_records"] = len(records) - len(selected_list)
    # The plan includes both caps and the ordered breakpoint queries. Repeating
    # it selects the same records even at a cap. Replay the audit verbatim,
    # never infer interval coverage from a truncated query. An interrupted
    # search (e.g. a scan budget exception) never reaches this point.
    if budget is not None and plan_links is None:
        record_objs = {id(read) for read in selected_list}
        budget.completed_search = CompletedSearch(
            bam, plan, selected, clone_json_value(audit), record_objs=record_objs,
        )
    return selected_list, audit
