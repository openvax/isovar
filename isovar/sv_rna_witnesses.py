"""Exact original-read witnesses for junction-linked RNA intervals."""

from bisect import bisect_right
from itertools import chain, islice

from .rna_path_geometry import path_breaks, position_runs
from .sv_rna_relations import ADJACENCY_JOIN_RELATIONS

PLACEMENT_INDEX_CACHE_KEY = object()


SEQUENCE_MATCHES_CACHE_KEY = object()


_WITNESS_CACHE_ENTRIES = 4096


_WITNESS_CACHE_BASES = 250_000


def _sequence_offsets(sequence, dna):
    offset = sequence.find(dna)
    while offset >= 0:
        yield offset
        offset = sequence.find(dna, offset + 1)


class SequenceMatchCache:
    """Batch-local exact offsets shared by identical candidate DNA queries.

    Parameters
    ----------
    sequences : iterable[str]
        Frozen original observation sequences for one support batch.
    """

    def __init__(self, sequences):
        self.sequences = set(sequences)
        self.matches, self.entries, self.bases = {}, 0, 0

    def find(self, dna):
        if dna in self.matches:
            return self.matches[dna]
        room = _WITNESS_CACHE_ENTRIES - self.entries
        if room <= 0 or self.bases + len(dna) > _WITNESS_CACHE_BASES:
            return None
        matches, size = {}, 1
        for text in self.sequences:
            found = tuple(islice(_sequence_offsets(text, dna), room + 1))
            if found:
                size += len(found) + 1
                if size > room:
                    self.matches[dna] = None
                    self.entries += 1
                    self.bases += len(dna)
                    return None
                matches[text] = found
        self.matches[dna] = matches
        self.entries += size
        self.bases += len(dna)
        return matches


class PlacementCompatibility:
    """Compare placed coordinates by linear runs, allowing unplaced bases.

    Parameters
    ----------
    positions : sequence of Position or None
        One placement per observed query base; unknown placements remain None.
    """

    def __init__(self, positions):
        # Retain positions to prevent reuse of an identity-based cache key.
        self.positions = positions
        self.runs = position_runs(positions)
        self.ends = [run[1] for run in self.runs]

    def agrees(self, other, start, end, shift):
        """Every base placed on both sides has the same genomic placement."""
        i, j = bisect_right(self.ends, start), bisect_right(other.ends, start + shift)
        while i < len(self.runs) and j < len(other.runs):
            p0, p1, pc, pl, ph, ps = self.runs[i]
            q0, q1, qc, ql, qh, qs = other.runs[j]
            left, right = max(start, p0, q0 - shift), min(end, p1, q1 - shift)
            if left < right:
                if pc != qc or ps != qs:
                    return False
                own = pl + left - p0 if ps == '+' else ph - 1 - left + p0
                observed = ql + left + shift - q0 if qs == '+' else qh - 1 - left - shift + q0
                if own != observed:
                    return False
            if min(p1, q1 - shift) >= end:
                break
            if p1 <= q1 - shift:
                i += 1
            if q1 - shift <= p1:
                j += 1
        return True


def junction_interval_witnesses(sequence, positions, start, end, junctions, observations, group_cache=None):
    """Exact full-interval witnesses with compatible placements at this join.

    Parameters
    ----------
    sequence : str
        Observed RNA bases in path orientation.
    positions : sequence of Position or None
        One placement per observed query base; unknown placements remain None.
    start, end : int
        Half-open candidate interval requiring a whole original-read witness.
    junctions : sequence of dict
        Relevant junction intervals, placed flanks and direct observation keys.
    observations : mapping
        Observation key to original RnaObservation, including placement alternatives.
    group_cache : dict, optional
        Cache for one frozen observation collection; sequence and placement
        cache keys are declared by this module. Never reuse across changed observations.

    Returns
    -------
    list of dict
        Exact full-interval original witnesses and their junction links.

    Notes
    -----
    Sequence agreement includes unplaced bases. Two partial reads never
    become a full witness. Different assignments of junction homology are
    allowed only at unplaced bases, with shared placed anchors on each
    available side. A shorter ORF may need additional sequence to link it to
    the other flank; that interval must also match in this same observation.
    """
    # One cache belongs to one frozen observation store. Quality/metadata do
    # not affect sequence matching and are read from each original afterwards.
    group_cache = {} if group_cache is None else group_cache
    dna = sequence[start:end]
    search = group_cache.get(SEQUENCE_MATCHES_CACHE_KEY)
    shared_matches = search.find(dna) if search is not None else None
    if shared_matches == {}:
        return []
    witnesses = {}
    matches, consistent_intervals = {}, {}
    cached_matches = 0

    def offsets(text):
        nonlocal cached_matches
        if shared_matches is not None:
            return iter(shared_matches.get(text, ()))
        if text in matches:
            return iter(matches[text])
        iterator = _sequence_offsets(text, dna)
        room = _WITNESS_CACHE_ENTRIES - cached_matches
        if room <= 0:
            return iterator
        found = tuple(islice(iterator, room))
        if len(found) < room:
            matches[text] = found
            cached_matches += len(found) + 1
            return iter(found)
        # Repetitive sequences still yield every occurrence, without filling
        # an unbounded offsets table when no occurrence has valid placements.
        return chain(found, iterator)

    def index(pos):
        key = PLACEMENT_INDEX_CACHE_KEY, id(pos)
        if key not in group_cache:
            group_cache[key] = PlacementCompatibility(pos)
        return group_cache[key]

    for junction in junctions:
        # Flanking placed bases around the junction's unplaced interval.
        left, right = junction["query_interval"][0] - 1, junction["query_interval"][1]
        keys = tuple(junction["direct_observations"])
        if keys not in group_cache:
            groups = {}
            for key in keys:
                observation = observations[key]
                groups.setdefault(observation.comparison_key, []).append(observation)
            group_cache[keys] = list(groups.values())
        for members in group_cache[keys]:
            observation = members[0]
            if shared_matches is not None and observation.sequence not in shared_matches:
                continue
            comparison = observation.comparison_key
            for offset in offsets(observation.sequence):
                shift = offset - start
                core = comparison, shift, start, end
                if core in consistent_intervals:
                    compatible = consistent_intervals[core]
                else:
                    compatible = index(positions).agrees(index(observation.positions), start, end, shift)
                    if len(consistent_intervals) < _WITNESS_CACHE_ENTRIES:
                        consistent_intervals[core] = compatible
                if not compatible:
                    continue
                lo, hi = max(0, -shift), min(len(sequence), len(observation.sequence) - shift)

                def shared(q):
                    return positions[q] is not None and positions[q] == observation.positions[q + shift]

                anchors: list[int | None] = []
                if junction["left"] is not None:
                    anchors.append(next((q for q in range(min(left, end - 1), lo - 1, -1) if shared(q)), None))
                if junction["right"] is not None:
                    anchors.append(next((q for q in range(max(right, start), hi) if shared(q)), None))
                resolved_anchors = [q for q in anchors if q is not None]
                if anchors and len(resolved_anchors) == len(anchors):
                    a, b = min(start, *resolved_anchors), max(end, *(q + 1 for q in resolved_anchors))
                    interval = comparison, shift, a, b
                    if interval in consistent_intervals:
                        consistent = consistent_intervals[interval]
                    else:
                        consistent = (
                            sequence[a:b] == observation.sequence[a + shift:b + shift]
                            and index(positions).agrees(index(observation.positions), a, b, shift))
                        if len(consistent_intervals) < _WITNESS_CACHE_ENTRIES:
                            consistent_intervals[interval] = consistent
                else:
                    consistent = False
                if consistent:
                    link_interval = [a + shift, b + shift]
                    for original in members:
                        a = (original.query_interval[1] - offset - len(dna) if original.reverse_complement
                             else original.query_interval[0] + offset)
                        witness = witnesses.setdefault((original.key, offset), dict(
                            observation=original.key, observation_interval=[offset, offset + len(dna)],
                            original_query_interval=[a, a + len(dna)], junction_links=[]))
                        link = dict(junction_query_interval=list(junction["query_interval"]),
                                    observation_interval=list(link_interval))
                        if link not in witness["junction_links"]:
                            witness["junction_links"].append(link)
    return [witnesses[key] for key in sorted(witnesses)]


def sv_junction_windows(path, positions, annotated, anchor, *, scope):
    """Locate event and adjacent annotated splice windows in RNA coordinates.

    Parameters
    ----------
    path : dict
        Frozen SV RNA candidate with junctions in transcript order.
    positions : tuple
        Path placements, including unplaced insertion bases.
    annotated : set
        Oriented exon boundary pairs from the supplied reference models.
    anchor : int
        Required placed bases on each outer flank.
    scope : str
        Observation set used for the recount.

    Returns
    -------
    dict
        Windows by event interval. An absent splice has no window. An
        incomplete window has an explicit reason and no fragment count.
    """
    # An exact RNA match can also support ordinary splicing. Keep this
    # reporting rule separate from evidence for the DNA adjacency.
    relations = (*ADJACENCY_JOIN_RELATIONS, "splice_ambiguous_event_junction")
    events = [j for j in path["junctions"] if not j["annotated"] and j["relation"] in relations]
    if not events:
        return {}
    splices = [j for i, j in path_breaks(positions)
               if i + 1 == j and (positions[i], positions[j]) in annotated]
    windows = {}
    for junction in events:
        left, right = junction["query_interval"]
        before = max((q for q in splices if q < left), default=None)
        after = min((q for q in splices if q > right), default=None)
        spans = {"junction": (left, right)}
        if before is not None:
            spans["upstream"] = (before, right)
        if after is not None:
            spans["downstream"] = (left, after)
        if before is not None and after is not None:
            spans["both"] = (before, after)
        rows = {}
        for name, (a, b) in spans.items():
            start, end = a - anchor, b + anchor
            if scope == "built_direct_observations" and not junction["direct_observations"]:
                rows[name] = dict(unassessed="no_direct_observation_built")
            elif start < 0 or end > len(positions):
                rows[name] = dict(unassessed="short_flank")
            elif None in positions[start:a] or None in positions[b:end]:
                rows[name] = dict(unassessed="unplaced_flank")
            elif set(path["sequence"][start:end]) - set("ACGT"):
                rows[name] = dict(unassessed="ambiguous_bases")
            else:
                rows[name] = dict(query_interval=[start, end], fragments=0, example_observation=None)
        windows[left, right] = dict(scope=scope, anchor_bases=anchor, upstream_splice=before,
                                    downstream_splice=after, windows=rows)
    return windows


def count_sv_junction_windows(sequence, positions, support, observations):
    """Count exact, continuously observed paths within a template-complete batch.

    Parameters
    ----------
    sequence, positions : str, tuple
        Sequence and genomic placements of the candidate.
    support : dict
        One entry from sv_junction_windows, updated in place.
    observations : collection
        Eligible direct observations for this junction. All placements and
        both mates of a fragment must be counted in the same batch.
    """
    for row in support["windows"].values():
        if "unassessed" in row:
            continue
        start, end = row["query_interval"]
        dna, placement = sequence[start:end], positions[start:end]
        splices = [q for q in (support["upstream_splice"], support["downstream_splice"])
                   if q is not None and start < q < end]
        fragments = set()
        for obs in observations:
            if len(obs.sequence) < len(dna):
                continue
            for offset in _sequence_offsets(obs.sequence, dna):
                if obs.positions[offset:offset + len(dna)] != placement:
                    continue
                # A deletion with the same coordinates as an intron is not
                # independent splice evidence. Require a skip or a split.
                if any(not any(i == q + offset - start - 1 and j == i + 1 and kind in ("N", "split")
                               for i, j, kind in obs.breaks) for q in splices):
                    continue
                fragments.add(obs.fragment)
                if row["example_observation"] is None or obs.key < row["example_observation"]:
                    row["example_observation"] = obs.key
                break
        row["fragments"] += len(fragments)


def _placed_flank(positions, boundary, step, anchor):
    """Extend past local insertions until the outer anchor is fully placed."""
    run = 0
    indices = range(boundary, len(positions)) if step == 1 else range(boundary - 1, -1, -1)
    for q in indices:
        run = run + 1 if positions[q] is not None else 0
        boundary += step
        if run == anchor:
            return boundary
    return None


def _best_extensions(sequence, positions, joins, interval, window, stop, step, *, splice):
    """Keep the two furthest exact extensions from distinct fragments."""
    left, right = interval
    start, end = window
    candidates = joins.get((positions[left - 1], positions[right]), ())
    if not candidates:
        return []
    win_seq = sequence[start:end]
    win_pos = positions[start:end]
    # Precompute the earliest non-ACGT base in the path along ``step`` once
    # rather than re-checking ``sequence[q] not in "ACGT"`` on every read.
    if step == 1:
        eff_stop = stop
        if end < stop and sequence[end:stop].strip("ACGT"):
            for q in range(end, stop):
                if sequence[q] not in "ACGT":
                    eff_stop = q
                    break
    else:
        eff_stop = stop
        if stop < start and sequence[stop:start].strip("ACGT"):
            for q in range(start - 1, stop - 1, -1):
                if sequence[q] not in "ACGT":
                    eff_stop = q + 1
                    break

    best = {}
    span_len = right - left
    for obs, i, j, kind in candidates:
        if j - i - 1 != span_len or (splice and kind not in ("N", "split")):
            continue
        shift = i + 1 - left
        obs_seq = obs.sequence
        obs_len = len(obs_seq)
        if (start + shift < 0 or end + shift > obs_len
                or obs_seq[start + shift:end + shift] != win_seq
                or obs.positions[start + shift:end + shift] != win_pos):
            continue
        obs_pos = obs.positions
        if step == 1:
            max_reach = eff_stop
            obs_limit = obs_len - shift
            if obs_limit < max_reach:
                max_reach = obs_limit
            if max_reach <= end:
                reach = end
            elif (
                obs_seq[end + shift:max_reach + shift] == sequence[end:max_reach]
                and obs_pos[end + shift:max_reach + shift] == positions[end:max_reach]
            ):
                reach = max_reach
            else:
                reach = end
                while reach + 64 <= max_reach:
                    nxt = reach + 64
                    if (
                        obs_seq[reach + shift:nxt + shift] == sequence[reach:nxt]
                        and obs_pos[reach + shift:nxt + shift] == positions[reach:nxt]
                    ):
                        reach = nxt
                    else:
                        break
                while reach < max_reach:
                    k = reach + shift
                    if sequence[reach] != obs_seq[k] or positions[reach] != obs_pos[k]:
                        break
                    reach += 1
        else:
            min_reach = eff_stop
            obs_limit = -shift
            if obs_limit > min_reach:
                min_reach = obs_limit
            if min_reach >= start:
                reach = start
            elif (
                obs_seq[min_reach + shift:start + shift] == sequence[min_reach:start]
                and obs_pos[min_reach + shift:start + shift] == positions[min_reach:start]
            ):
                reach = min_reach
            else:
                reach = start
                while reach - 64 >= min_reach:
                    nxt = reach - 64
                    if (
                        obs_seq[nxt + shift:reach + shift] == sequence[nxt:reach]
                        and obs_pos[nxt + shift:reach + shift] == positions[nxt:reach]
                    ):
                        reach = nxt
                    else:
                        break
                while reach > min_reach:
                    q = reach - 1
                    k = q + shift
                    if sequence[q] != obs_seq[k] or positions[q] != obs_pos[k]:
                        break
                    reach = q
        # The opposite witness can rule out at most one fragment. Avoid
        # storing or pairing all the reads spanning a high-depth splice.
        rank = (step * reach, obs.key)
        if obs.fragment not in best or rank > best[obs.fragment]:
            best[obs.fragment] = rank
            if len(best) > 2:
                del best[min(best, key=best.__getitem__)]
    return [(fragment, step * rank, key) for fragment, (rank, key) in best.items()]


def _splice_transcripts(sequence, positions, models, start, end):
    """Require the entire splice anchor in one supplied transcript orientation."""
    bases = sequence[start:end]
    placement = positions[start:end]
    for model in models:
        offset = model.offsets.get(positions[start])
        if (offset is not None and model.positions[offset:offset + len(bases)] == placement
                and model.reference.sequence[offset:offset + len(bases)] == bases):
            yield model.reference.transcript_id


def splice_overlaps(sequence, positions, windows, models, joins, min_overlap):
    """Find two-fragment paths from a model splice to a placed RNA join.

    Only already built discovery observations are eligible. Each endpoint
    must have its own exact witness. The overlap lies strictly between the
    two joins. These examples never enter single-read counts or frame calls.
    """
    for (left, right), support in windows.items():
        anchor = support["anchor_bases"]
        for side in ("upstream", "downstream"):
            splice = support[side + "_splice"]
            if splice is None or splice < anchor or splice + anchor > len(sequence):
                continue
            a, b = splice - anchor, splice + anchor
            transcripts = sorted(_splice_transcripts(sequence, positions, models, a, b))
            if not transcripts:
                continue
            start = _placed_flank(positions, left, -1, anchor)
            end = _placed_flank(positions, right, 1, anchor)
            if start is None or end is None or set(sequence[a:b] + sequence[start:end]) - set("ACGT"):
                continue
            upstream = side == "upstream"
            # Each observation must independently cover its own anchor.
            # Overlapping anchor windows are outside this two-tile search.
            if (upstream and b > start) or (not upstream and end > a):
                continue
            step = 1 if upstream else -1
            spliced = _best_extensions(sequence, positions, joins, (splice, splice), (a, b),
                                       left if upstream else right, step, splice=True)
            if not spliced:
                continue
            direct = _best_extensions(sequence, positions, joins, (left, right), (start, end),
                                      splice, -step, splice=False)
            pairs = [(step * (s - d), sk, dk, min(s, d), max(s, d))
                     for sf, s, sk in spliced for df, d, dk in direct if sf != df]
            for overlap, sk, dk, lo, hi in sorted(pairs, reverse=True):
                if overlap < min_overlap or sum(p is not None for p in positions[lo:hi]) < min_overlap:
                    continue
                yield dict(scope="bounded_discovery", side=side, junction_interval=[left, right],
                           splice=splice, transcript_ids=transcripts,
                           query_interval=[min(a, start), max(b, end)], overlap_interval=[lo, hi],
                           splice_observation=sk, junction_observation=dk)
                break
