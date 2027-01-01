"""SV adjacency classification and event-specific discovery seeds."""

from __future__ import annotations

from collections import Counter, defaultdict

from .read_identity import sam_record_id
from .rna_observation import (
    RnaObservationStore, alignment_gaps, alignment_insertions, build_segment_observations,
    can_extend_alignment, prepare_alignment_screen_info,
)
from .rna_path_assembly import SEQUENCE_BRIDGE_BASES
from .rna_path_geometry import next_position, path_insertion_breaks, position_runs, reverse_position
from .sv_rna_relations import LINKAGE_STATUSES

MIN_RETAINED_INTRON_OVERHANG = 10


def coding_splice_donors(models, exonic):
    """Return coding exon 3' donor -> intron-entry base pairs not exonic in another model."""
    donors = set()
    for model in models:
        ref = model.reference
        if ref.cds_start is None or ref.cds_end is None:
            continue
        exons = ref.exons
        if len(exons) < 2:
            continue
        strand = ref.strand
        ordered = exons if strand == "+" else exons[::-1]
        total_len = len(ref.sequence)
        cds_lo = ref.cds_start if ref.cds_start > 0 else 0
        limit = (ref.cds_end if ref.cds_end < total_len else total_len) - 1
        if cds_lo >= limit:
            continue
        contig = ref.contig
        cum_len = 0
        if strand == "+":
            for i in range(len(ordered) - 1):
                ex_start, ex_end = ordered[i]
                cum_len += ex_end - ex_start
                offset = cum_len - 1
                if offset >= limit:
                    break
                if offset < cds_lo:
                    continue
                if ordered[i + 1][0] != ex_end:
                    intron_entry = (contig, ex_end, "+")
                    if not exonic(intron_entry):
                        donors.add(((contig, ex_end - 1, "+"), intron_entry))
        else:
            for i in range(len(ordered) - 1):
                ex_start, ex_end = ordered[i]
                cum_len += ex_end - ex_start
                offset = cum_len - 1
                if offset >= limit:
                    break
                if offset < cds_lo:
                    continue
                if ordered[i + 1][1] != ex_start:
                    intron_entry = (contig, ex_start - 1, "-")
                    if not exonic(intron_entry):
                        donors.add(((contig, ex_start, "-"), intron_entry))
    return frozenset(donors)


def index_splice_donors_by_contig(donors):
    """Group ``(left, intron_entry)`` donor pairs by contig for fast read screening."""
    by_contig = defaultdict(list)
    for left, intron_entry in donors:
        by_contig[left[0]].append((left, intron_entry))
    return dict(by_contig)


def retained_intron_boundaries(read, donors_by_contig, min_overhang=MIN_RETAINED_INTRON_OVERHANG):
    """Return coding exon-intron donor pairs contiguously spanned by ``read``."""
    contig = read.reference_name
    candidates = donors_by_contig.get(contig)
    if not candidates:
        return ()
    ref_start = read.reference_start
    ref_end = read.reference_end
    if ref_start is None or ref_end is None:
        return ()
    blocks = None
    found = []
    for left, intron_entry in candidates:
        base = left[1]
        if left[2] == "+":
            need_lo = base - min_overhang + 1
            need_hi = base + 1 + min_overhang
        else:
            need_lo = base - min_overhang
            need_hi = base + min_overhang
        if ref_start > need_lo or ref_end < need_hi:
            continue
        if blocks is None:
            blocks = read.get_blocks()
        if any(blk_lo <= need_lo and blk_hi >= need_hi for blk_lo, blk_hi in blocks):
            found.append((left, intron_entry))
    return tuple(found)


def retained_intron_seeds(observations, key, min_overhang=MIN_RETAINED_INTRON_OVERHANG):
    """Build 2*min_overhang boundary seeds from observations spanning a retained-intron donor."""
    left, intron_entry = key
    seeds = {}
    for o in observations:
        positions = o.positions
        seq = o.sequence
        n = len(positions)
        for i in range(min_overhang - 1, n - min_overhang):
            if positions[i] != left or positions[i + 1] != intron_entry:
                continue
            start = i - min_overhang + 1
            end = i + 1 + min_overhang
            window_pos = positions[start:end]
            if any(p is None for p in window_pos):
                continue
            # Require contiguous genomic progression across the entire seed window.
            if any(window_pos[k + 1] != next_position(window_pos[k]) for k in range(len(window_pos) - 1)):
                continue
            seed = seeds.setdefault(
                (seq[start:end], window_pos),
                dict(
                    relation="regional_retained_intron",
                    fragments=set(),
                    observations=[],
                    kinds={"retained_intron"},
                    near_breakpoint=False,
                ),
            )
            seed["fragments"].add(o.fragment)
            seed["observations"].append((o, start))
            break
    return sorted(
        seeds.items(),
        key=lambda item: (-len(item[1]["fragments"]), item[0][0], repr(item[0][1])),
    )


def _distance(position, breakpoint, side):
    """Signed retained-partner bases between a base and a breakpoint.

    Negative when the base lies past the breakpoint, on the side the adjacency
    removes; ``None`` on another contig or strand.
    """
    contig, base, strand = position
    if (contig, strand) != (breakpoint.contig, breakpoint.strand):
        return None
    return breakpoint.position - base - 1 if (side == "donor") == (strand == "+") else base - breakpoint.position


def is_forward_splice(left, right):
    """Whether the unrearranged reference could make this join by cis-splicing.

    Parameters
    ----------
    left, right : tuple[str, int, str]
        The two flanking placed bases: contig, zero-based base and strand.

    Returns
    -------
    bool
        Whether the join has ordinary same-contig, same-strand forward geometry.
    """
    return left[::2] == right[::2] and (right[1] > left[1] if left[2] == "+" else right[1] < left[1])


class OrientedAdjacency:
    """The nominated oriented adjacency, compared with observed RNA joins.

    Parameters
    ----------
    donor, acceptor : FusionBreakpoint or None
        Oriented retained-partner boundaries of the nominated DNA adjacency.
        Exactly one side may be ``None`` for a single breakend whose mate
        locus is unknown; equal ``donor`` and ``acceptor`` represent an
        insertion site between adjacent reference bases.
    max_shift : int
        Declared bound for junction homology/breakpoint placement shifts.
    annotated : set of tuple
        Pairs of placed bases bounding annotated RNA junctions.
    tolerance : int
        Allowed displacement around annotated joins for seed classification.
    """

    def __init__(self, donor, acceptor, max_shift, annotated, tolerance):
        if donor is None and acceptor is None:
            raise ValueError("OrientedAdjacency requires at least one oriented breakpoint")
        self.donor, self.acceptor, self.max_shift = donor, acceptor, max_shift
        self.is_single_breakend = (donor is None) != (acceptor is None)
        self.is_insertion = (donor is not None and acceptor is not None and donor == acceptor)
        self.donor_sites = {left for left, _ in annotated}
        self.acceptor_sites = {right for _, right in annotated}
        self.nearby = defaultdict(set)
        for (contig, low, strand), right in annotated:
            for shift in range(-tolerance, tolerance + 1):
                self.nearby[contig, low + shift, strand].add(right)
        self.tolerance = tolerance
        if self.is_single_breakend or self.is_insertion:
            self.read_through = False
            self.backward = False
        else:
            # The adjacency is read-through-ambiguous when any placement on its
            # diagonal joins an annotated exon end to an annotated exon start
            # downstream on the same strand: cis-splicing can make that RNA.
            self.read_through = any(
                is_forward_splice(left, right) and left in self.donor_sites and right in self.acceptor_sites
                for left, right in (self._at(d, -d) for d in range(-max_shift, max_shift + 1)))
            # A duplication-like adjacency joins a base back to one upstream of it
            # on the same strand. Forward joins happen within either copy, so they
            # never cross it.
            left, right = self._at(0, 0)
            self.backward = left[::2] == right[::2] and not is_forward_splice(left, right)

    def _at(self, d, a):
        """The donor and acceptor bases at these signed distances from the breakpoints."""
        donor, acceptor = self.donor, self.acceptor
        left = donor.position - 1 - d if donor.strand == "+" else donor.position + d
        right = acceptor.position + a if acceptor.strand == "+" else acceptor.position - 1 - a
        return (donor.contig, left, donor.strand), (acceptor.contig, right, acceptor.strand)

    def near_annotated(self, left, right):
        """Whether an unannotated join lies within ``tolerance`` bases of an annotated one.

        Long-read aligners commonly misplace annotated junctions by a few
        bases; such joins seed no ordinary-splicing or regional path.
        """
        return any(r[::2] == right[::2] and abs(r[1] - right[1]) <= self.tolerance for r in self.nearby.get(left, ()))

    def alignment_joins(self, read, collector):
        """Screen reference gaps and, for insertion nominations, CIGAR insertions."""
        yield from alignment_gaps(read, collector)
        if self.is_insertion:
            yield from alignment_insertions(read, collector)

    def observation_breaks(self, observation):
        """Retain insertions in the same orientations as the eligible segment."""
        if not self.is_insertion:
            return observation.breaks
        return observation.breaks + tuple((i, j, "I") for i, j in path_insertion_breaks(observation.positions))

    def relation(self, left, right, unplaced, kind=None):
        """Relation of one join to the adjacency, and its breakpoint assignment.

        Unplaced junction bases (homology or untemplated insertion) may belong
        to either partner, and an aligner may place up to ``max_shift``
        homologous bases past a breakpoint: every such join on the adjacency's
        diagonal is the breakpoint junction. The homology is not verified
        against a genome sequence. Every placement of a read-through-ambiguous
        adjacency is splice-ambiguous. A join just off the diagonal, with one
        side past a breakpoint, is a (noisy) event join, not an unrelated one.
        Off the diagonal, a join must run in the adjacency's direction: a
        forward join (an ordinary splice or a small CIGAR deletion) cannot
        cross a duplication-like adjacency, because one copy can make it.
        """
        if self.is_single_breakend:
            if self.donor is not None:
                d = _distance(left, self.donor, "donor")
                if d is None:
                    return None, None
                if kind == "D" and not self.near_breakpoint(d, None, unplaced):
                    return None, None
                if self.on_diagonal(d, None, unplaced):
                    return ("splice_ambiguous_event_junction" if is_forward_splice(left, right)
                            else "breakpoint_junction"), [d, None]
                if d < 0 and not self.near_breakpoint(d, None, unplaced):
                    return None, None
                if is_forward_splice(left, right):
                    return None, None
                return "event_compatible_junction", [d, None]
            a = _distance(right, self.acceptor, "acceptor")
            if a is None:
                return None, None
            if kind == "D" and not self.near_breakpoint(None, a, unplaced):
                return None, None
            if self.on_diagonal(None, a, unplaced):
                return ("splice_ambiguous_event_junction" if is_forward_splice(left, right)
                        else "breakpoint_junction"), [None, a]
            if a < 0 and not self.near_breakpoint(None, a, unplaced):
                return None, None
            if is_forward_splice(left, right):
                return None, None
            return "event_compatible_junction", [None, a]

        d, a = _distance(left, self.donor, "donor"), _distance(right, self.acceptor, "acceptor")
        if d is None or a is None:
            return None, None
        if self.is_insertion:
            if right == next_position(left):
                if unplaced <= 0:
                    return None, None
                if d == 0 and a == 0:
                    return "breakpoint_junction", [0, 0]
                if self.on_diagonal(d, a, unplaced) and unplaced >= 3:
                    return "breakpoint_junction", [d, a]
                return None, None
            if kind == "I":
                return None, None
        # CIGAR deletions are alignment indels unless they place the nominated
        # adjacency itself. Apply the same rule during seeding and export.
        if kind == "D" and not self.near_breakpoint(d, a, unplaced):
            return None, None
        if self.on_diagonal(d, a, unplaced):
            if self.is_insertion and unplaced == 0:
                return None, None
            return ("splice_ambiguous_event_junction" if self.read_through else "breakpoint_junction"), [d, a]
        if self.backward and is_forward_splice(left, right):
            return None, None
        if min(d, a) < 0 and not self.near_breakpoint(d, a, unplaced):
            return None, None
        return ("splice_ambiguous_event_junction" if is_forward_splice(left, right)
                else "event_compatible_junction"), [d, a]

    def on_diagonal(self, d, a, unplaced):
        """Whether a join with this assignment is the adjacency itself.

        Junction bases may be assigned to either partner, but the RNA cannot
        contain reference bases from past both breakpoints (``d + a < 0``).
        """
        if d is None:
            return -self.max_shift <= a <= unplaced
        if a is None:
            return -self.max_shift <= d <= unplaced
        return 0 <= d + a <= unplaced and min(d, a) >= -self.max_shift

    def near_breakpoint(self, d, a, unplaced):
        """Within ``max_shift`` of the adjacency: a noisy placement of it, if weaker."""
        if d is None:
            return -self.max_shift <= a <= unplaced + self.max_shift
        if a is None:
            return -self.max_shift <= d <= unplaced + self.max_shift
        return max(d, a) <= unplaced + self.max_shift and min(d, a) >= -self.max_shift

    def clips(self, positions, length):
        """(i, j, assignment) where placed sequence stops exactly at a breakpoint."""
        found = []
        if self.donor is not None and positions[-1] is None:
            last = next(q for q in range(length - 1, -1, -1) if positions[q] is not None)
            if _distance(positions[last], self.donor, "donor") == 0:
                found.append((last, last + 1, [0, None]))
        if self.acceptor is not None and positions[0] is None:
            first = next(q for q, p in enumerate(positions) if p is not None)
            if _distance(positions[first], self.acceptor, "acceptor") == 0:
                found.append((first - 1, first, [None, 0]))
        return found


def canonical_join(left, right):
    """One key for a join and its reverse complement.

    Parameters
    ----------
    left, right : tuple[str, int, str]
        The two flanking placed bases: contig, zero-based base and strand.

    Returns
    -------
    tuple
        One deterministic key shared by a join and its reverse complement.
    """
    return min((left, right), (reverse_position(right), reverse_position(left)))


def classify_join(event, annotated, left, right, unplaced, kind):
    """How one join, seen in this orientation, is used.

    Parameters
    ----------
    event : OrientedAdjacency
        Nominated event and its explicit placement policy.
    annotated : set of tuple
        Known reference junctions.
    left, right : tuple[str, int, str]
        The two flanking placed bases: contig, zero-based base and strand.
    unplaced : int
        Observed unplaced query bases between the flanking bases.
    kind : str or None
        Observed CIGAR/split kind; None retains unknown kind.

    Returns
    -------
    tuple
        (Discovery class, event relation), preserving annotated/ambiguous/unrelated distinctions.

    Notes
    -----
    Returns ``("annotated", relation)``, ``("event", relation)`` for joins at
    or across the adjacency, ``("lazy", relation)`` for ordinary-splice joins
    across the event (seeded later, by support), ``("wobble", None)`` for
    unannotated joins beside annotated ones, or ``(None, relation)``.
    """
    relation, assignment = event.relation(left, right, unplaced, kind=kind)
    if unplaced == 0 and (left, right) in annotated:
        return "annotated", relation
    if relation and (relation != "splice_ambiguous_event_junction" or event.on_diagonal(*assignment, unplaced)):
        return "event", relation
    if kind == "D":
        return None, None  # A small deletion is an indel, not a splice across the event.
    if unplaced == 0 and event.near_annotated(left, right):
        return "wobble", None
    return ("lazy", relation) if relation else (None, None)


def has_breakpoint_clip(read, breakpoints):
    """Conservative clip screen using observed blocks, not terminal D/N spans.

    Parameters
    ----------
    read : pysam.AlignedSegment
        Original alignment record.
    breakpoints : sequence of tuple[str, int]
        Nominated contigs and boundary coordinates.

    Returns
    -------
    bool
        Whether a terminal clipped alignment could seed a breakpoint observation.
    """
    if not any(op == 4 for op, _ in read.cigartuples):
        return False
    blocks = read.get_blocks()
    return bool(blocks) and any(
        read.reference_name == contig and abs(edge - position) <= 1
        for contig, position in breakpoints for edge in (blocks[0][0], blocks[-1][1]))


def has_exon_clip(read, exonic, minimum):
    """Screen a terminal clip beside an exon before constructing read geometry.

    Parameters
    ----------
    read : pysam.AlignedSegment
        Original alignment record.
    exonic : callable
        Whether an oriented placed base lies in a supplied exon.
    minimum : int
        Required terminal clipped seed length.

    Returns
    -------
    bool
        Whether the record could supply an exon-anchored clipped seed.
    """
    if not read.cigartuples or not read.get_blocks():
        return False
    blocks = read.get_blocks()
    # A terminal soft clip can sit inside a terminal hard clip in valid SAM.
    operations = [item for item in read.cigartuples if item[0] != 5]
    edges = ((operations[0], blocks[0][0]),
             (operations[-1], blocks[-1][1] - 1))
    return any(operation == 4 and length >= minimum and any(
        exonic((read.reference_name, base, strand)) for strand in ('+', '-'))
        for (operation, length), base in edges)


def exon_clip_cores(observation, exonic, minimum):
    """Observed exon anchor and terminal unplaced query, in RNA orientation.

    Parameters
    ----------
    observation : RnaObservation
        Original processed observation in RNA orientation.
    exonic : callable
        Supplied exon-membership predicate.
    minimum : int
        Minimum observed unplaced terminal seed length.

    Returns
    -------
    sequence of tuple
        Original query intervals eligible as exon-anchored clip cores.
    """
    placed = [q for q, position in enumerate(observation.positions) if position is not None]
    if not placed:
        return ()
    first, last = placed[0], placed[-1]
    cores = []
    if first >= minimum and exonic(observation.positions[first]):
        cores.append((0, first, 'exon_anchored_clip_partner_unplaced', 'clip'))
    if len(observation.sequence) - last - 1 >= minimum and exonic(observation.positions[last]):
        cores.append((last, len(observation.sequence) - 1, 'exon_anchored_clip_partner_unplaced', 'clip'))
    return cores


def sv_path_seeds(observations, event, annotated, anchored, competing, key=None, deferred=None,
           exonic=None, exon_clipped=()):
    """Seeds at unannotated joins and breakpoint clips, strongest adjacency placement first.

    Parameters
    ----------
    observations : iterable of RnaObservation
        Original observations, retaining all selected placement alternatives.
    event : OrientedAdjacency
        Nominated adjacency and its relation policy.
    annotated : set of tuple
        Known annotated junctions.
    anchored : callable
        Whether a placed base lies in a supplied transcript span.
    competing : mapping
        Original fragments supporting competing annotated junctions.
    key : object, optional
        Deferred junction category to seed; None selects event seeds.
    deferred : mapping, optional
        Previously classified lazy junction candidates.
    exonic : callable, optional
        Exon-membership predicate for optional clipped seeds.
    exon_clipped : iterable, optional
        Original segment identities selected by the exon-clip screen.

    Returns
    -------
    list
        Ranked (sequence/placement seed, original evidence description) pairs.

    Notes
    -----
    Without ``key``, only joins at or across the event (and breakpoint clips)
    seed; other joins are added to ``deferred[relation][canonical join]`` so
    that all of their reads are judged together. With ``key``, only that
    (canonical) join seeds, in each orientation that is sense to a gene or
    crosses the event. Annotated joins across the event go to ``competing``.
    """
    seeds = {}
    for o in observations:
        cores = []
        for i, j, kind in event.observation_breaks(o):
            left, right = o.positions[i], o.positions[j]
            use, relation = classify_join(event, annotated, left, right, j - i - 1, kind)
            if use == "annotated":
                if relation:
                    competing[left, right].add(o.fragment)
                continue
            if use == "event" and key is None:
                cores.append((i, j, relation, kind))
                continue
            if kind == "I":
                continue
            regional = (use is None and relation is None and (anchored(left) or anchored(right))
                        and not event.relation(reverse_position(right), reverse_position(left), j - i - 1)[0] and kind != "D")
            if use != "lazy" and not regional:
                continue
            relation = relation or "regional_novel_junction"
            if key is None:
                if deferred is not None:
                    deferred[relation][canonical_join(left, right)].add(o.identity)
            elif canonical_join(left, right) == key:
                cores.append((i, j, relation, kind))
        if key is None:
            cores += [(i, j, "breakpoint_clip_partner_unplaced", "clip")
                      for i, j, _ in event.clips(o.positions, len(o.sequence))]
            if exonic is not None and o.identity in exon_clipped:
                cores += exon_clip_cores(o, exonic, SEQUENCE_BRIDGE_BASES)
        for i, j, relation, kind in cores:
            seed = seeds.setdefault((o.sequence[i:j + 1], o.positions[i:j + 1]), dict(
                relation=relation, fragments=set(), observations=[], kinds=set(),
                near_breakpoint=relation in ("breakpoint_junction", "event_compatible_junction",
                                             "splice_ambiguous_event_junction")
                and event.near_breakpoint(*event.relation(o.positions[i], o.positions[j], j - i - 1, kind=kind)[1], j - i - 1)))
            seed["fragments"].add(o.fragment)
            seed["observations"].append((o, i))
            seed["kinds"].add(kind)
    rank = {status: i for i, status in enumerate(LINKAGE_STATUSES)}
    # Placements of the adjacency are ordered by support alone, so the
    # strongest is the reference its weaker variants are pruned against.
    return sorted(seeds.items(), key=lambda item: (
        not item[1]["near_breakpoint"], 0 if item[1]["near_breakpoint"] else
        rank.get(item[1]["relation"], len(rank)),
        -len(item[1]["fragments"]), item[0][0], repr(item[0][1])))


def contains_seed(path, core, *, offset=None):
    """Check whether an observed path contains an event seed.

    Parameters
    ----------
    path, core : tuple[str, sequence]
        Path and core sequence/placements; unplaced core bases do not assert
        a genomic coordinate.
    offset : int, optional
        Check only this start offset when a placed base identifies it.

    Returns
    -------
    bool
        Exact seed bases with agreement at every placed core coordinate.
    """
    sequence, positions = path
    if offset is not None:
        if offset < 0 or not sequence.startswith(core[0], offset):
            return False
        return all(x is None or x == positions[offset + i] for i, x in enumerate(core[1]))
    start = sequence.find(core[0])
    while start >= 0:
        if all(x is None or x == y for x, y in zip(core[1], positions[start:start + len(core[0])])):
            return True
        start = sequence.find(core[0], start + 1)
    return False


class SvObservationStore(RnaObservationStore):
    """Lazy original observations with SV-specific join and seed classification.

    Parameters
    ----------
    *args, **kwargs : arguments
        RnaObservationStore construction arguments. The subclass adds
        SV join classification, gap kinds and exon-clipped seed identities.
    """

    def __init__(self, *args, budget=None, track_insertions: bool = False, **kwargs):
        self.budget = budget
        self.gaps = defaultdict(dict)
        self.gap_kinds = defaultdict(set)
        self.exon_clipped = set()
        self.retained_introns = defaultdict(set)
        self.track_insertions = bool(track_insertions)
        self.deferred = set()
        self.adjacency_segments = set()
        self.ranked_windows = {}
        self._subset_windows = {}
        self._record_id_cache: dict[int, str] = {}
        self._gaps_cache: dict[int, list] = {}
        self._screen_info_cache: dict[int, tuple] = {}
        super().__init__(*args, **kwargs)

    def record_id(self, read) -> str:
        """Return ``sam_record_id(read)``, cached per live record object."""
        oid = id(read)
        cached = self._record_id_cache.get(oid)
        if cached is not None:
            return cached
        search = self.budget.completed_search if self.budget is not None else None
        if search is not None and oid in search.record_objs:
            cached = search.record_ids_by_obj.get(oid)
            if cached is not None:
                self._record_id_cache[oid] = cached
                return cached
            digest = sam_record_id(read)
            search.record_ids_by_obj[oid] = digest
            self._record_id_cache[oid] = digest
            return digest
        digest = sam_record_id(read)
        self._record_id_cache[oid] = digest
        return digest

    def record_gaps(self, read):
        """Return ``alignment_gaps(read, self.collector)``, cached per live record object."""
        oid = id(read)
        cached = self._gaps_cache.get(oid)
        if cached is not None:
            return cached
        search = self.budget.completed_search if self.budget is not None else None
        gap_key = (
            oid,
            self.collector.sequence_policy_fingerprint
            if self.collector.sequence_views_enabled
            and (self.collector.trim_adapters or self.collector.trim_poly_a)
            else None,
        )
        if search is not None and oid in search.record_objs:
            cached = search.gaps_cache.get(gap_key)
            if cached is not None:
                self._gaps_cache[oid] = cached
                return cached
        gaps = alignment_gaps(read, self.collector)
        self._gaps_cache[oid] = gaps
        if search is not None and oid in search.record_objs:
            search.gaps_cache[gap_key] = gaps
        return gaps

    def _screen_info(self, read):
        oid = id(read)
        info = self._screen_info_cache.get(oid)
        if info is None:
            info = prepare_alignment_screen_info(read)
            self._screen_info_cache[oid] = info
        return info

    def grouped_overlapping(self, positions, lo, hi, *, sequence=None):
        """Defer impossible extenders without admitting lower-ranked replacements."""
        if (sequence is None or self.budget is None
                or self.collector.sequence_views_enabled or self.sequence_overlaps
                or self.track_insertions):
            return super().grouped_overlapping(positions, lo, hi)
        window = positions[lo:hi]
        cached_full = self.windows.get(window)
        if cached_full is not None:
            return [(o, lo + offset, members) for o, offset, members in cached_full]
        if window not in self.ranked_windows:
            runs = position_runs(window)
            self.ranked_windows[window] = runs, self.overlap_candidates(runs)
        runs, candidates = self.ranked_windows[window]
        clip_mode = self.collector.soft_clips
        clip_trim_active = (
            clip_mode == "auto"
            or self.collector.trim_adapters
            or self.collector.trim_poly_a
        )
        path_runs = None
        # Branches can share this terminal window but differ upstream. Only the
        # ranking is reusable. Always retest a deferred record on a new branch.
        built = self.built
        groups_by_id = self.groups
        adj = self.adjacency_segments
        possible = []
        any_deferred = False
        for identity in candidates:
            if identity not in built and identity not in adj:
                records = groups_by_id[identity]
                if len(records) == 1:
                    self.budget.check()
                    if path_runs is None:
                        path_runs = position_runs(positions)
                    read = records[0]
                    if not can_extend_alignment(
                        read,
                        sequence,
                        positions,
                        runs,
                        lo,
                        clip_mode=clip_mode,
                        clip_trim_active=clip_trim_active,
                        path_runs=path_runs,
                        read_screen_info=self._screen_info(read),
                    ):
                        self.deferred.add(identity)
                        any_deferred = True
                        continue
            possible.append(identity)
        if not any_deferred:
            grouped = self.build_overlap_groups(runs, possible)
            self.windows[window] = grouped
        else:
            subset_key = (window, tuple(possible))
            grouped = self._subset_windows.get(subset_key)
            if grouped is None:
                grouped = self.build_overlap_groups(runs, possible)
                self._subset_windows[subset_key] = grouped
        return [(o, lo + offset, members) for o, offset, members in grouped]

    def build(self, identity):
        if self.budget is None or identity in self.built:
            return super().build(identity)

        # Discovery can collect different supplementary records in each view.
        # Require the complete SAM payloads and the same collector. Never share
        # the view's mutable join index, classification or diagnostic counters.
        self.budget.check()
        records = self.groups[identity]
        policy_key = (
            self.collector.soft_clips,
            self.collector.trim_adapters,
            self.collector.trim_poly_a,
        )
        cached = self.budget.observation_cache.get(identity)
        if cached is not None:
            collector, cached_policy, record_ids, observations, reasons = cached
            if (collector is self.collector and cached_policy == policy_key
                    and len(records) == len(record_ids)
                    and all(self.record_id(r) == key for r, key in zip(records, record_ids))):
                self.reasons.update(reasons)
                self._register(identity, observations)
                return observations

        self.budget.build_group(records)
        reasons = Counter()
        observations = build_segment_observations(
            identity,
            records,
            self.collector,
            reasons,
            self.intern,
            self.geometry_cache,
            record_id_fn=self.record_id,
        )
        self.budget.observation_cache[identity] = (
            self.collector,
            policy_key,
            tuple(self.record_id(r) for r in records),
            observations,
            reasons,
        )
        self.reasons.update(reasons)
        self._register(identity, observations)
        return observations

    def _register(self, identity, observations):
        self.deferred.discard(identity)
        super()._register(identity, observations)
        if self.track_insertions:
            for o in observations:
                for i, j in path_insertion_breaks(o.positions):
                    self.joins[o.positions[i], o.positions[j]].append((o, i, j, "I"))

    def classify(self, event, annotated, anchored, exonic=None, splice_donors=None):
        """Sort segments by their CIGAR joins, without building single records.

        Returns segments to build now (multi-record paths, joins at or across
        the event, possible breakpoint clips); ``lazy[relation][canonical
        join]`` segments for splice-ambiguous, regional novel, and regional
        retained-intron candidates; and fragments of annotated joins crossing
        the event.
        """
        now, lazy, competing = set(), defaultdict(lambda: defaultdict(set)), defaultdict(set)
        breakpoints = [(b.contig, b.position) for b in (event.donor, event.acceptor) if b is not None]
        donors_by_contig = index_splice_donors_by_contig(splice_donors) if splice_donors else None
        join_cache: dict[tuple, tuple] = {}
        search = self.budget.completed_search if self.budget is not None else None
        ri_cache = None
        if donors_by_contig and search is not None:
            ri_cache = search.retained_intron_cache.setdefault(splice_donors, {})
        for identity, records in self.groups.items():
            if self.budget is not None:
                self.budget.check()
            if donors_by_contig:
                for rec in records:
                    oid = id(rec)
                    if search is not None and ri_cache is not None and oid in search.record_objs:
                        donors_hit = ri_cache.get(oid)
                        if donors_hit is None:
                            donors_hit = retained_intron_boundaries(rec, donors_by_contig)
                            ri_cache[oid] = donors_hit
                    else:
                        donors_hit = retained_intron_boundaries(rec, donors_by_contig)
                    for donor_key in donors_hit:
                        self.retained_introns[donor_key].add(identity)
                        lazy["regional_retained_intron"][donor_key].add(identity)
            if len(records) > 1:
                if any(r.has_tag("SA") for r in records):
                    now.add(identity)
                    continue
                # Multi-record segments with zero SA tags (e.g. primary + secondary
                # paralog alignments) can never form split joins in _segment_groupings.
                # Screen each placement individually instead of building all upfront.
                screen_records = records
            else:
                if records[0].has_tag("SA"):
                    self.reasons["SA_declared_piece_not_linked"] += 1  # Its declared pieces were not collected.
                screen_records = records
            for read in screen_records:
                for left, right, kind, inserted in self.record_gaps(read):
                    self.gaps[left, right][identity] = inserted
                    self.gap_kinds[left, right].add(kind)
                    jkey = (left, right, len(inserted), kind)
                    cached_join = join_cache.get(jkey)
                    if cached_join is None:
                        rev_right = reverse_position(right)
                        rev_left = reverse_position(left)
                        oriented = ((left, right), (rev_right, rev_left))
                        classes = tuple(
                            classify_join(event, annotated, *join, len(inserted), kind)
                            for join in oriented
                        )
                        uses = tuple(use for use, _ in classes)
                        is_annotated = "annotated" in uses
                        is_adj = is_annotated and any(
                            relation == "breakpoint_junction" for _, relation in classes
                        )
                        competing_joins = (
                            tuple(
                                join
                                for (use, relation), join in zip(classes, oriented)
                                if use == "annotated" and relation
                            )
                            if is_annotated
                            else ()
                        )
                        canon = None
                        lazy_rel = None
                        is_event = not is_annotated and "event" in uses
                        is_wobble = not is_annotated and not is_event and "wobble" in uses
                        if not is_annotated and not is_event and not is_wobble:
                            if "lazy" in uses:
                                lazy_rel = next(r for use, r in classes if use == "lazy")
                                canon = canonical_join(left, right)
                            elif kind != "D" and all(r is None for _, r in classes) and any(
                                anchored(p) for p in (left, right, rev_left, rev_right)
                            ):
                                lazy_rel = "regional_novel_junction"
                                canon = canonical_join(left, right)
                        cached_join = (
                            is_annotated,
                            is_adj,
                            competing_joins,
                            is_event,
                            is_wobble,
                            lazy_rel,
                            canon,
                        )
                        join_cache[jkey] = cached_join
                    is_annotated, is_adj, competing_joins, is_event, is_wobble, lazy_rel, canon = cached_join
                    if is_annotated:
                        if is_adj:
                            self.adjacency_segments.add(identity)
                        for join in competing_joins:
                            competing[join].add(identity[:2])
                    elif is_event:
                        now.add(identity)
                    elif is_wobble:
                        self.reasons["join_near_annotated_junction"] += 1
                    elif lazy_rel is not None:
                        lazy[lazy_rel][canon].add(identity)
                if event.is_insertion:
                    for left, right, kind, inserted in alignment_insertions(read, self.collector):
                        oriented = [(left, right), (reverse_position(right), reverse_position(left))]
                        if any(classify_join(event, annotated, *join, len(inserted), kind)[0] == "event"
                               for join in oriented):
                            self.gaps[left, right][identity] = inserted
                            self.gap_kinds[left, right].add(kind)
                            now.add(identity)
                # SAM permits soft clips inside terminal hard clips.
                if self.admits_soft_clips and has_breakpoint_clip(read, breakpoints):
                    now.add(identity)
                if (exonic is not None and self.admits_soft_clips
                        and has_exon_clip(read, exonic, SEQUENCE_BRIDGE_BASES)):
                    now.add(identity)
                    self.exon_clipped.add(identity)
        return now, lazy, competing

    def join_support(self, left, right):
        """Return direct observations and all original segments making this join.

        A failed extension can still witness a junction despite noise elsewhere.
        Build its observations once, under the same budget, when citing this join.
        Other unbuilt single records contribute CIGAR counts as before. Failed
        builds and trimmed ends without the join do not count.
        """
        opposite = reverse_position(right), reverse_position(left)
        segments = set(self.gaps.get((left, right), ())) | set(self.gaps.get(opposite, ()))
        for identity in sorted(segments & self.deferred):
            self.build(identity)
        direct = self.joins.get((left, right), [])
        return direct, {o.identity for o, *_ in direct} | (segments - self.built.keys())
