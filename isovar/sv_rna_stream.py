"""Frozen candidate support with bounded transient observation geometry."""

from collections import Counter, defaultdict
from typing import Any

from .rna_path_geometry import PathSpans, path_breaks, path_insertion_breaks
from .sv_rna_witnesses import (
    PLACEMENT_INDEX_CACHE_KEY,
    SEQUENCE_MATCHES_CACHE_KEY,
    PlacementCompatibility,
    SequenceMatchCache,
    junction_interval_witnesses,
    count_sv_junction_windows,
    sv_junction_windows,
)

# Internal working-set bound, independent of discovery and scientific settings.
# Templates are indivisible; a single oversized template is consumed on its own.
SUPPORT_BATCH_BASES = 250_000
_SHARED_WITNESS_ROWS = 4096
_LOCAL_FLANKS = (12, 24, 48, 96, 150)


def observation_witness_record(o):
    """Retain original observation metadata after transient geometry is released.

    Parameters
    ----------
    o : RnaObservation
        Original observation contributing to a support batch.

    Returns
    -------
    dict
        Identity, source records, query interval, orientation and quality-availability metadata.
    """
    return dict(identity=list(o.identity), records=list(o.records),
                reverse_complement=o.reverse_complement,
                original_query_interval=list(o.query_interval),
                missing_qualities=o.missing_qualities, secondary=o.secondary)


def _merge_interval(previous, interval):
    if not interval:
        return previous
    return (min(previous[0], interval[0]), max(previous[1], interval[1])) if previous else interval


def _share_witness(row, cache):
    """Share equal output rows; never combine distinct original observations."""
    key = (row['observation'], tuple(row['observation_interval']), tuple(row['original_query_interval']),
           tuple((tuple(link['junction_query_interval']), tuple(link['observation_interval']))
                 for link in row['junction_links']))
    if key in cache:
        return cache[key]
    if len(cache) < _SHARED_WITNESS_ROWS:
        cache[key] = row
    return row


def _local_windows(paths, positions, path_queries):
    """Choose the shortest exact event window separating retained sequences.

    The comparison is deliberately sequence based: a difference only in an
    aligner's genomic placement is not evidence for a distinct RNA molecule.
    An incomplete competing flank cannot establish uniqueness.
    """
    events = []
    for path_index, queries in enumerate(path_queries):
        query = next((q for q in queries if q['relation'] == 'breakpoint_junction'), None)
        if query is None:
            query = next((q for q in queries if q['relation'] == 'event_compatible_junction'), None)
        if query is not None:
            events.append((path_index, query))
    windows = {}
    for path_index, query in events:
        left, right = query['query_interval']
        for flank in _LOCAL_FLANKS:
            start, end = left - flank, right + flank
            if start < 0 or end > len(positions[path_index]):
                break
            sequence = paths[path_index]['sequence'][start:end]
            competitors = []
            complete = True
            for other_index, other_query in events:
                if other_index == path_index:
                    continue
                other_left, other_right = other_query['query_interval']
                other_start, other_end = other_left - flank, other_right + flank
                if other_start < 0 or other_end > len(positions[other_index]):
                    complete = False
                    break
                competitors.append(paths[other_index]['sequence'][other_start:other_end])
            status = ('no_competing_retained_path' if not competitors and complete
                      else 'unique_among_retained_paths' if complete and sequence not in competitors
                      else 'shared_or_unresolved')
            if flank == _LOCAL_FLANKS[0]:
                base_interval, base_specificity = [start, end], status
            windows[path_index] = dict(query_interval=[start, end], flank_bases=flank,
                                       specificity=status, compared_paths=len(events),
                                       base_query_interval=base_interval,
                                       base_specificity=base_specificity)
            if status in ('unique_among_retained_paths', 'no_competing_retained_path'):
                break
    return windows


class SvSupportStream:
    """Transpose batches into output-sized junction and interval evidence.

    Parameters
    ----------
    paths : sequence of dict
        Frozen candidate paths and exploratory ORF intervals.
    positions : sequence
        Per-base placements corresponding to each path.
    event : OrientedAdjacency
        Nominated adjacency policy.
    annotated : set of tuple
        Annotated joins retained as context rather than event evidence.
    anchor : int
        Placed bases needed on either side of an event or splice window.

    Notes
    -----
    No observation, sequence, quality vector or coordinate tuple from a batch
    survives ``consume``. The retained rows are original observation metadata,
    direct-junction sequence counts, and exact witnesses required by the output.
    """

    def __init__(self, paths, positions, event, annotated, anchor):
        self.paths, self.positions, self.event = paths, positions, event
        self.queries, self.path_queries = defaultdict(list), []
        self.pairs = defaultdict(set)
        self.retained_pairs: dict[tuple[Any, Any], Any] = {}
        self.cache_keys, self.rows, self.counts, self.kinds = {}, {}, defaultdict(Counter), defaultdict(set)
        self.direct = defaultdict(dict)
        self.spans = [PathSpans(p['sequence'], pos) for p, pos in zip(paths, positions)]
        self.placement_indices = {(PLACEMENT_INDEX_CACHE_KEY, id(pos)): PlacementCompatibility(pos) for pos in positions}
        self.linked = [dict() for _ in paths]
        self.witnesses = [defaultdict(list) for _ in paths]
        for path_index, (path, pos) in enumerate(zip(paths, positions)):
            queries = []
            breaks = path_breaks(pos)
            if event.is_insertion:
                breaks.extend((i, j) for i, j in path_insertion_breaks(pos)
                              if event.relation(pos[i], pos[j], j - i - 1, kind="I")[0])
            for i, j in breaks:
                left, right = pos[i], pos[j]
                relation, _ = event.relation(left, right, j - i - 1)
                if relation is None and j == i + 1 and (left, right) in annotated:
                    continue
                cache_key = (left, right, relation)
                key = 'event' if relation == 'breakpoint_junction' else (left, right)
                self.cache_keys[cache_key] = key
                if key != 'event':
                    self.pairs[left, right].add(key)
                queries.append((i, j, key, relation))
            for i, j, assignment in event.clips(pos, len(path['sequence'])):
                key = ('clip', 'donor' if assignment[0] == 0 else 'acceptor')
                self.cache_keys[key] = key
                queries.append((i, j, key, 'breakpoint_clip_partner_unplaced'))
            for junction in path.get('junctions', ()):
                if (
                    junction.get('relation') == 'regional_retained_intron'
                    and junction.get('left') is not None
                    and junction.get('right') is not None
                ):
                    left, right = tuple(junction['left']), tuple(junction['right'])
                    key = ('retained_intron', left, right)
                    self.cache_keys[key] = key
                    self.retained_pairs[(left, right)] = key
                    q_start, q_end = junction['query_interval']
                    queries.append((q_start - 1, q_end, key, 'regional_retained_intron'))
            self.path_queries.append([
                dict(query_interval=[i + 1, j], left=pos[i] and list(pos[i]), right=pos[j] and list(pos[j]),
                     key=key, relation=relation)
                for i, j, key, relation in sorted(queries, key=lambda row: row[:2])])
            for key in {key for _, _, key, _ in queries}:
                self.queries[key].append(path_index)
        self.splice_windows = [sv_junction_windows(path, pos, annotated, anchor,
                                                  scope="complete_input_direct_junction_observations")
                               for path, pos in zip(paths, positions)]
        self.local_windows = _local_windows(paths, positions, self.path_queries)

    def consume(self, observations):
        """Record a batch's contributions, releasing all per-base objects."""
        direct = defaultdict(list)
        for o in observations:
            for i, j, kind in self.event.observation_breaks(o):
                left, right = o.positions[i], o.positions[j]
                keys = self.pairs.get((left, right), ())
                for key in keys:
                    direct[key].append((o, i, j, kind))
                if 'event' in self.queries and self.event.relation(left, right, j - i - 1, kind=kind)[0] == 'breakpoint_junction':
                    direct['event'].append((o, i, j, kind))
            for i, j, assignment in self.event.clips(o.positions, len(o.sequence)):
                key = ('clip', 'donor' if assignment[0] == 0 else 'acceptor')
                if key in self.queries:
                    direct[key].append((o, i, j, 'clip'))
            if self.retained_pairs:
                obs_pos = o.positions
                for k in range(len(obs_pos) - 1):
                    rkey = self.retained_pairs.get((obs_pos[k], obs_pos[k + 1]))
                    if rkey is not None:
                        direct[rkey].append((o, k, k + 1, 'retained_intron'))
        by_key, affected, shared_rows = {}, set(), {}
        groups: dict[Any, Any] = dict(self.placement_indices)
        for key, entries in direct.items():
            evidence = {o.key: o for o, *_ in entries}
            by_key[key] = evidence
            for observation_key, o in evidence.items():
                row = self.rows.setdefault(observation_key, observation_witness_record(o))
                self.direct[key][observation_key] = row
            self.kinds[key].update(kind for *_, kind in entries)
            self.counts[key].update(o.sequence[i + 1:j] for o, i, j, _ in entries)
            equivalent = {o.comparison_key: o for o in evidence.values()}
            for path_index in self.queries[key]:
                affected.add(path_index)
                span = self.spans[path_index]
                interval = self.linked[path_index].get(key, ())
                for o in equivalent.values():
                    interval = _merge_interval(interval, span(o))
                self.linked[path_index][key] = interval
        groups[SEQUENCE_MATCHES_CACHE_KEY] = SequenceMatchCache(o.sequence for evidence in by_key.values() for o in evidence.values())
        for path_index in affected:
            path, pos = self.paths[path_index], self.positions[path_index]
            junctions = [dict(q, direct_observations=sorted(by_key[q['key']]))
                         for q in self.path_queries[path_index] if q['key'] in by_key]
            for q in junctions:
                support = self.splice_windows[path_index].get(tuple(q['query_interval']))
                if support:
                    count_sv_junction_windows(path['sequence'], pos, support, by_key[q['key']].values())
            evidence = {key: o for q in junctions for key, o in by_key[q['key']].items()}
            intervals = {(0, len(pos))} | {tuple(c['query_interval']) for c in path['exploratory_orfs']['candidates']}
            if path_index in self.local_windows:
                intervals.add(tuple(self.local_windows[path_index]['query_interval']))
                intervals.add(tuple(self.local_windows[path_index]['base_query_interval']))
            for start, end in intervals:
                self.witnesses[path_index][start, end].extend(
                    _share_witness(row, shared_rows) for row in
                    junction_interval_witnesses(path['sequence'], pos, start, end, junctions, evidence, group_cache=groups))
            self.spans[path_index].cache.clear()

    def summaries(self, cell_umi, lineage):
        """Resolve original identities once, after all batches are accounted for."""
        summaries, cache = {}, {}
        for cache_key, key in self.cache_keys.items():
            if key not in summaries:
                evidence = self.direct[key]
                identities = {tuple(row['identity']) for row in evidence.values()}
                summaries[key] = dict(
                    evidence=evidence, spanning=[], kinds=sorted(self.kinds[key]),
                    direct_support=cell_umi.support(identities), direct_read_lineage=lineage.support(identities),
                    direct_observations=sorted(evidence),
                    direct_junction_sequences=[list(item) for item in sorted(
                        self.counts[key].items(), key=lambda item: (-item[1], item[0]))])
            cache[cache_key] = summaries[key]
        return cache, [{id(summaries[key]): [interval] for key, interval in linked.items()
                        if key in summaries and interval} for linked in self.linked]

    def interval_witnesses(self, path_index, start, end, junctions):
        """Keep only links to the final reported/crossed junctions, in original order."""
        selected = {tuple(j['query_interval']) for j in junctions}
        rows = []
        for witness in self.witnesses[path_index][start, end]:
            links = [link for link in witness['junction_links'] if tuple(link['junction_query_interval']) in selected]
            if links:
                rows.append(witness if len(links) == len(witness['junction_links']) else dict(witness, junction_links=links))
        return sorted(rows, key=lambda row: (row['observation'], row['observation_interval'][0]))
