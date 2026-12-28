"""Disk-backed, bounded discovery followed by complete-input SV support.

Only candidate witnesses are retained in memory during support reporting. The
SQLite index keeps unrelated background and arbitrarily distant pieces on disk.
"""


import sqlite3
from bisect import bisect_left
from collections import Counter, defaultdict
from contextlib import ExitStack, closing
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from . import sv_rna_stream
from .cell_umi import CellUmiEvidence
from .read_identity import sam_record_id, segment_identity
from .read_lineage import ReadLineage
from .read_metadata import record_evidence
from .rna_evidence import rna_support
from .rna_library import original_library_context
from .rna_observation import (
    ObservationGeometryCache,
    admits_soft_clips,
    build_segment_observations,
)
from .rna_path_assembly import SEQUENCE_BRIDGE_BASES
from .rna_path_geometry import interval_contains, merge_intervals, path_positions, reverse_position
from .sv_rna import discover_sv_rna
from .sv_rna_event import (
    OrientedAdjacency,
    SvObservationStore,
    classify_join,
    exon_clip_cores,
    has_breakpoint_clip,
    has_exon_clip,
)
from .sv_rna_relations import ADJACENCY_JOIN_RELATIONS, LINKAGE_STATUSES
from .sv_rna_result import build_sv_path_result
from .transcript_path_frames import TranscriptPathModel


def _search_regions(bam, options):
    lengths = dict(zip(bam.references, bam.lengths))
    regions = list(options['regions']) + [(r.contig, a, b) for r in options['references'] for a, b in r.exons]
    for breakpoint in (options['donor'], options['acceptor']):
        if breakpoint is None:
            continue
        if breakpoint.contig not in lengths:
            raise ValueError('Breakpoint contig %r is absent from the alignments' % breakpoint.contig)
        regions.append((breakpoint.contig, max(0, breakpoint.position - options['breakpoint_window']),
                        min(lengths[breakpoint.contig], breakpoint.position + options['breakpoint_window'])))
    spans = defaultdict(list)
    for contig, start, end in regions:
        if (contig not in lengths or type(start) is not int or type(end) is not int
                or not 0 <= start < end <= lengths[contig]):
            raise ValueError('Invalid or unavailable SV search interval: %r' % ((contig, start, end),))
        spans[contig].append((start, end))
    return spans


def _exonic(references):
    """Membership in a versioned reference exon on the model's RNA strand."""
    spans = defaultdict(list)
    for reference in references:
        spans[reference.contig, reference.strand].extend(reference.exons)
    spans = {key: merge_intervals(intervals) for key, intervals in spans.items()}
    return lambda position: interval_contains(spans.get((position[0], position[2]), ()), position[1])


def _priority(records, collector, event, annotated, exonic=None, *, include_screened_soft_clips=False):
    """Placed joins, breakpoint/exon clips, other joins, then context."""
    clip = exon_clip = False
    possible_clip = admits_soft_clips(collector, include_screened_soft_clips) and any(
        has_breakpoint_clip(read, [(b.contig, b.position) for b in (event.donor, event.acceptor) if b is not None])
        for read in records)
    possible_exon_clip = exonic is not None and any(
        has_exon_clip(read, exonic, SEQUENCE_BRIDGE_BASES) for read in records)
    if len(records) > 1 or possible_clip or possible_exon_clip:
        # Actual supplementary/alternative records stay together. An SA hint
        # alone neither raises priority nor fabricates its missing record.
        store = SvObservationStore(
            records,
            collector,
            1,
            {},
            '',
            '',
            include_screened_soft_clips=include_screened_soft_clips,
        )
        for identity in store.groups:
            for o in store.build(identity):
                clip |= bool(event.clips(o.positions, len(o.sequence)))
                exon_clip |= exonic is not None and bool(exon_clip_cores(o, exonic, SEQUENCE_BRIDGE_BASES))
                if any(classify_join(event, annotated, o.positions[i], o.positions[j], j - i - 1, kind)[0]
                       in ('event', 'lazy') for i, j, kind in event.observation_breaks(o)):
                    return 0
    priority = 3
    for read in records:
        for left, right, kind, inserted in event.alignment_joins(read, collector):
            classes = [classify_join(event, annotated, left, right, len(inserted), kind),
                       classify_join(event, annotated, (right[0], right[1], '-'),
                                   (left[0], left[1], '-'), len(inserted), kind)]
            if any(use in ('event', 'lazy') for use, _ in classes):
                return 0
            if not any(use in ('annotated', 'wobble') for use, _ in classes) and kind != 'D':
                priority = 2
    return 1 if clip or exon_clip else priority


def _group_signatures(identity, records):
    """Full placement bins subdivided by every observed base, without QUAL/labels.

    Actual alternative/supplementary pieces, SA linkage hints and trimming tags
    remain in the key. No sketch, local window or consensus replaces an allele.
    Original qualities, names and labels remain in the source BAM, not in this key.
    """
    placed = sorted((r.reference_name, r.reference_start, r.flag, r.cigarstring,
                     r.get_tag('SA') if r.has_tag('SA') else '',
                     repr(r.get_tag('pt')) if r.has_tag('pt') else '',
                     r.get_tag('MD') if r.has_tag('MD') else '', r.query_sequence)
                    for r in records)
    structure = (identity[0], identity[2], [r[:-1] for r in placed])
    return (sha256(repr(structure).encode()).digest(),
            sha256(repr((identity[0], identity[2], placed)).encode()).digest())


def _select(groups, db, options, collector, spans, event, annotated, exonic):
    priorities = {}
    max_read_length = 0
    db.execute('CREATE TABLE alleles (group_id INTEGER PRIMARY KEY, priority INTEGER, signature BLOB, '
               'structure BLOB, UNIQUE (priority, signature))')
    db.execute('CREATE TABLE discovery (rg TEXT, name TEXT, segment INTEGER, group_id INTEGER, size INTEGER)')
    regions = [(contig, start, end) for contig, intervals in spans.items() for start, end in intervals]
    for template in groups.templates(regions):
        members = defaultdict(list)
        for read in template:
            max_read_length = max(max_read_length, read.infer_read_length() or read.query_length or 0)
            members[segment_identity(read)].append(read)
        for identity, records in members.items():
            if not any(a < end and start < b for read in records for a, b in read.get_blocks()
                       for start, end in spans.get(read.reference_name, ())):
                continue
            structure, signature = _group_signatures(identity, records)
            # QUAL and labels do not affect junction/clip priority. Six pieces
            # have at most 64 subsets, below the segment-grouping truncation
            # boundary; larger bundles must be validated separately because
            # ordering under that boundary can depend on original record IDs.
            cacheable = len(records) <= 6
            cached = priorities.get(signature) if cacheable else None
            if cached is None:
                priority = (
                    _priority(records, collector, event, annotated, exonic, include_screened_soft_clips=True)
                    if options['include_screened_soft_clips']
                    else _priority(records, collector, event, annotated, exonic)
                )
                cursor = db.execute('INSERT OR IGNORE INTO alleles (priority, signature, structure) VALUES (?, ?, ?)',
                                    (priority, signature, structure))
                group_id = (cursor.lastrowid if cursor.rowcount else db.execute(
                    'SELECT group_id FROM alleles WHERE priority=? AND signature=?', (priority, signature)).fetchone()[0])
                if cacheable:
                    if len(priorities) >= 4096:
                        priorities.pop(next(iter(priorities)))
                    priorities[signature] = group_id
            else:
                group_id = cached
            db.execute('INSERT INTO discovery VALUES (?, ?, ?, ?, ?)', (*identity, group_id, len(records)))
    db.commit()
    total = db.execute('SELECT coalesce(sum(size), 0) FROM discovery').fetchone()[0]
    selected, details = _select_group_representatives(groups, db, options)
    return selected, total, details, max_read_length


def _select_group_representatives(groups, db, options):
    """Visit distinct alleles first, retaining abundance inside the record cap.

    Representative-only sampling would flatten major/minor allele ratios. Keep
    the original voters; binning shares calculations, not biological counts.
    """
    group_limit = options['max_evidence_groups']
    budgeted_join = ''
    if group_limit is not None:
        db.execute('CREATE TABLE budgeted_groups (group_id INTEGER PRIMARY KEY)')
        db.execute('INSERT INTO budgeted_groups SELECT group_id FROM alleles '
                   'ORDER BY priority, signature LIMIT ?', (group_limit,))
        budgeted_join = 'JOIN budgeted_groups USING (group_id)'
    query = '''SELECT group_id, rg, name, segment, size FROM (
        SELECT *, row_number() OVER (PARTITION BY group_id ORDER BY rg, name, segment) AS copy
        FROM discovery JOIN alleles USING (group_id) %s)
        ORDER BY priority, (copy - 1) / ?, signature, copy''' % budgeted_join
    rows = db.execute(query, (options['min_alternative_fragments'],))
    chosen_identities, selected_groups, count, record_limited = [], set(), 0, False
    for group_id, rg, name, segment, size in rows:
        if count + size > options['max_records']:
            record_limited = True
            continue
        chosen_identities.append((rg, name, segment))
        count += size
        selected_groups.add(group_id)
    by_segment = groups.segments(chosen_identities) if chosen_identities else {}
    selected = [read for identity in chosen_identities for read in by_segment[identity]]
    db.execute('CREATE TABLE selected_groups (group_id INTEGER PRIMARY KEY)')
    db.executemany('INSERT INTO selected_groups VALUES (?)', ((group_id,) for group_id in selected_groups))
    total_groups = db.execute('SELECT count(*) FROM alleles').fetchone()[0]
    total_records = db.execute('SELECT coalesce(sum(size), 0) FROM discovery').fetchone()[0]
    budgeted_groups = (total_groups if group_limit is None else db.execute(
        'SELECT count(*) FROM budgeted_groups').fetchone()[0])
    budgeted_records = (total_records if group_limit is None else db.execute(
        'SELECT coalesce(sum(size), 0) FROM discovery '
        'JOIN budgeted_groups USING (group_id)').fetchone()[0])
    represented = db.execute('SELECT coalesce(sum(size), 0) FROM discovery '
                             'JOIN selected_groups USING (group_id)').fetchone()[0]
    return selected, dict(
        eligible_structural_bins=db.execute('SELECT count(DISTINCT structure) FROM alleles').fetchone()[0],
        eligible_regional_groups=total_groups, budgeted_groups=budgeted_groups,
        selected_groups=len(selected_groups), omitted_groups=total_groups - len(selected_groups),
        omitted_groups_by_group_limit=total_groups - budgeted_groups,
        omitted_groups_by_record_limit=budgeted_groups - len(selected_groups),
        budgeted_records=budgeted_records, represented_records=represented,
        omitted_records_by_group_limit=total_records - budgeted_records,
        omitted_records_by_record_limit=budgeted_records - count,
        groups_complete=total_groups == len(selected_groups),
        group_limit_reached=total_groups > budgeted_groups, record_limit_reached=record_limited,
        initial_representatives_per_group=options['min_alternative_fragments'])


def _may_support(template, joins, collector, event, exonic=None, *, include_screened_soft_clips=False):
    """Conservative CIGAR screen: false positives are built and checked normally.

    Mates never form a split read. More than one actual record of a segment
    needs full validation, including alternative placements and missing pieces.
    """
    identities = set()
    for read in template:
        identity = segment_identity(read)
        if identity in identities:
            return True
        identities.add(identity)
        if admits_soft_clips(collector, include_screened_soft_clips) and has_breakpoint_clip(
                read, [(b.contig, b.position) for b in (event.donor, event.acceptor) if b is not None]):
            return True
        if exonic is not None and has_exon_clip(read, exonic, SEQUENCE_BRIDGE_BASES):
            return True
        for left, right, kind, inserted in event.alignment_joins(read, collector):
            for a, b in ((left, right), (reverse_position(right), reverse_position(left))):
                if (a, b) in joins or event.relation(a, b, len(inserted), kind=kind)[0] == 'breakpoint_junction':
                    return True
    return False


def _overlaps_retained_spans(template, retained_spans):
    """Whether any read in ``template`` spans a retained-intron donor boundary."""
    for read in template:
        contig_spans = retained_spans.get(read.reference_name)
        if contig_spans and any(
            a <= low and high < b
            for a, b in read.get_blocks()
            for low, high in contig_spans
        ):
            return True
    return False


def _overlaps_placements(read, intervals):
    """Whether a CIGAR block overlaps the disjoint union of candidate blocks."""
    return any((i := bisect_left(intervals, (b,))) and intervals[i - 1][1] > a
               for a, b in read.get_blocks()) if intervals else False


def _support(groups, result, collector, event, annotated, options, exonic=None):
    """Stream complete templates, retaining join and exon-clip witnesses."""
    header = groups.header.to_dict()
    clip_seeds = defaultdict(list)
    if exonic is not None:
        for index, seed in enumerate(result['seeds']):
            if seed['relation'] == 'exon_anchored_clip_partner_unplaced' and seed['paths']:
                clip_seeds[(seed['core_sequence'], tuple(seed['left']) if seed['left'] else None,
                            tuple(seed['right']) if seed['right'] else None)].append(index)
    clip_exonic = exonic if clip_seeds else None
    joins = {(tuple(j['left']), tuple(j['right'])) for path in result['paths'] for j in path['junctions']
             if j['left'] is not None and j['right'] is not None}
    retained_pairs = {
        (tuple(j['left']), tuple(j['right']))
        for path in result['paths']
        for j in path['junctions']
        if j.get('relation') == 'regional_retained_intron'
        and j['left'] is not None
        and j['right'] is not None
    }
    retained_spans = defaultdict(list)
    for left, right in retained_pairs:
        if left[0] == right[0]:
            retained_spans[left[0]].append((min(left[1], right[1]), max(left[1], right[1])))
    placements = defaultdict(list)
    for path in result['paths']:
        for block in path['blocks']:
            placements[block['contig']].append((block['reference_start'], block['reference_end']))
    placements = {contig: merge_intervals(intervals) for contig, intervals in placements.items()}
    stream = sv_rna_stream.SvSupportStream(result['paths'], [tuple(path_positions(p)) for p in result['paths']], event, annotated,
                                           options['min_anchor_bases'])
    reasons, geometry_cache, batch, bases, intern = Counter(), ObservationGeometryCache(), [], 0, {}
    clip_matches, clip_records = defaultdict(dict), {}
    regions = [(contig, start, end) for contig, intervals in placements.items() for start, end in intervals]
    for template in groups.templates(regions) if result['paths'] else ():
        if not any(_overlaps_placements(read, placements.get(read.reference_name, ())) for read in template):
            continue
        if not (
            (retained_spans and _overlaps_retained_spans(template, retained_spans))
            or (
                _may_support(template, joins, collector, event, clip_exonic, include_screened_soft_clips=True)
                if options['include_screened_soft_clips']
                else _may_support(template, joins, collector, event, clip_exonic)
            )
        ):
            continue
        members = defaultdict(list)
        # Share overlapping coordinates without accumulating an input-wide
        # interning table. An indivisible template can exceed this bound.
        if len(intern) >= sv_rna_stream.SUPPORT_BATCH_BASES:
            intern.clear()
        for read in template:
            members[segment_identity(read)].append(read)
        observations = [
            o
            for identity, records in members.items()
            for o in (
                build_segment_observations(
                    identity, records, collector, reasons, intern, geometry_cache,
                    include_screened_soft_clips=True,
                )
                if options['include_screened_soft_clips']
                else build_segment_observations(
                    identity, records, collector, reasons, intern, geometry_cache
                )
            )
        ]
        matched = set()
        if clip_seeds:
            for observation in observations:
                for i, j, _, _ in exon_clip_cores(observation, clip_exonic, SEQUENCE_BRIDGE_BASES):
                    signature = (observation.sequence[i:j + 1], observation.positions[i], observation.positions[j])
                    for index in clip_seeds.get(signature, ()):
                        clip_matches[index][observation.key] = sv_rna_stream.observation_witness_record(observation)
                        matched.update(observation.records)
            if matched:
                for read in template:
                    record_id = sam_record_id(read)
                    if record_id in matched:
                        clip_records[record_id] = (read.to_string(), record_evidence(read))
        hit = any((o.positions[i], o.positions[j]) in joins
                  or event.relation(o.positions[i], o.positions[j], j - i - 1, kind=kind)[0] == 'breakpoint_junction'
                  for o in observations for i, j, kind in event.observation_breaks(o))
        hit |= any(event.clips(o.positions, len(o.sequence)) for o in observations)
        if retained_pairs and not hit:
            hit = any(
                (o.positions[k], o.positions[k + 1]) in retained_pairs
                for o in observations
                for k in range(len(o.positions) - 1)
            )
        hit |= bool(matched)
        if hit:
            size = sum(len(o.sequence) for o in observations)
            if batch and bases + size > sv_rna_stream.SUPPORT_BATCH_BASES:
                stream.consume(batch)
                batch, bases = [], 0
            batch.extend(observations)
            bases += size
            if bases >= sv_rna_stream.SUPPORT_BATCH_BASES:
                stream.consume(batch)
                batch, bases = [], 0
    stream.consume(batch)
    batch.clear()
    observations, intern = [], {}
    del geometry_cache
    # Only output metadata persists. Parents and mates resolve from the original
    # disk-backed input, including records outside every candidate's intervals.
    store = SvObservationStore(
        [],
        collector,
        options['max_extension_segments'],
        header,
        options['sample_id'],
        options['source'],
        include_screened_soft_clips=options['include_screened_soft_clips'],
        lineage=ReadLineage(groups, header),
        cell_umi=CellUmiEvidence(
            groups,
            header,
            options['sample_id'],
            options['source'],
            template_loader=groups.template,
        ),
    )
    for index in sorted({i for indices in clip_seeds.values() for i in indices}):
        witnesses = clip_matches[index]
        identities = {tuple(row['identity']) for row in witnesses.values()}
        support = store.cell_umi.support(identities)
        result['seeds'][index]['complete_input_support'] = dict(
            **support, read_lineage=store.lineage.support(identities),
            missing_quality_reads=len({tuple(row['identity']) for row in witnesses.values()
                                       if row['missing_qualities']}),
            scope='complete_eligible_input_exact_exon_clip_core',
            observations=sorted(witnesses),
            original_read_ids=sorted({identity[1] for identity in identities}),
            raw_mapping_qualities=sorted({clip_records[record_id][1]['mapping_quality_raw']
                                          for row in witnesses.values() for record_id in row['records']}))
        result['observations'].update(witnesses)
    result['original_records'].update((key, sam) for key, (sam, _) in clip_records.items())
    result['record_evidence'].update((key, evidence) for key, (_, evidence) in clip_records.items())
    junction_cache, linked = stream.summaries(store.cell_umi, store.lineage)
    used = {}

    def support(witnesses):
        identities = {tuple(stream.rows[w['observation']]['identity']) for w in witnesses}
        return dict(**store.cell_umi.support(identities), read_lineage=store.lineage.support(identities),
                    missing_quality_reads=len({tuple(stream.rows[w['observation']]['identity']) for w in witnesses
                                               if stream.rows[w['observation']]['missing_qualities']}),
                    scope='complete_input_direct_junction_observations', witnesses=witnesses)

    is_deletion = (options.get('event_provenance') or {}).get('sv_type') == 'DEL'
    for index, path in enumerate(result['paths']):
        positions = stream.positions[index]
        retained_junctions = [
            j for j in path.get('junctions', ()) if j.get('relation') == 'regional_retained_intron'
        ]
        reported, evidence = build_sv_path_result(
            path['sequence'], positions, set(), store, event, annotated, [], {},
            lambda *args: {}, lambda *args: None, junction_cache=junction_cache,
            linked_intervals=linked[index], deletion=is_deletion,
        )
        if retained_junctions:
            refreshed_retained = []
            for j in retained_junctions:
                left = tuple(j['left']) if j.get('left') is not None else None
                right = tuple(j['right']) if j.get('right') is not None else None
                cache_key = ('retained_intron', left, right)
                summary = junction_cache.get(cache_key)
                if summary is not None:
                    spans = linked[index].get(id(summary), [])
                    updated = dict(
                        j,
                        direct_support=summary['direct_support'],
                        direct_read_lineage=summary['direct_read_lineage'],
                        direct_observations=summary['direct_observations'],
                        linked_interval=[min(min(q) for q in spans), max(max(q) for q in spans)] if spans else None,
                    )
                    refreshed_retained.append(updated)
                    evidence.update(summary['evidence'])
                else:
                    refreshed_retained.append(j)
            path['junctions'] = sorted(
                list(reported['junctions']) + refreshed_retained,
                key=lambda j: tuple(j['query_interval']),
            )
        else:
            path['junctions'] = reported['junctions']
        for junction in path['junctions']:
            support_row = stream.splice_windows[index].get(tuple(junction['query_interval']))
            if support_row:
                junction['path_support'] = support_row
        used.update(evidence)
        path['sequence_evidence']['voting_support_scope'] = 'bounded_discovery'
        path['full_interval_support'] = support(stream.interval_witnesses(index, 0, len(positions), path['junctions']))
        if index in stream.local_windows:
            window = stream.local_windows[index]
            start, end = window['query_interval']
            junctions = [j for j in path['junctions']
                         if j['relation'] in ADJACENCY_JOIN_RELATIONS]
            base_start, base_end = window['base_query_interval']
            path['event_junction_window_support'] = dict(
                query_interval=[base_start, base_end], flank_bases=12,
                specificity=window['base_specificity'],
                exact_match_policy='one_original_observation_matches_full_window_and_junction_placements',
                **support(stream.interval_witnesses(index, base_start, base_end, junctions)))
            path['event_local_support'] = dict(
                **{key: value for key, value in window.items()
                   if key not in ('base_query_interval', 'base_specificity')},
                exact_match_policy='one_original_observation_matches_full_window_and_junction_placements',
                **support(stream.interval_witnesses(index, start, end, junctions)))
        for candidate in path['exploratory_orfs']['candidates']:
            candidate['start_evidence']['observation_scope'] = 'bounded_discovery'
            start, end = candidate['query_interval']
            crossed = [path['junctions'][i] for i in candidate['crossed_junctions']]
            candidate['full_interval_support'] = support(stream.interval_witnesses(index, start, end, crossed))
        stream.witnesses[index].clear()
    # Discovery-only context also needs original visible mates/parents. Its
    # voting counts remain explicitly scoped to the bounded discovery set.
    consulted = {tuple(row['identity']) for row in result['cell_umi_evidence']['reads']}
    original = CellUmiEvidence(groups, header, options['sample_id'], options['source'], template_loader=groups.template)
    for identity in sorted(consulted):
        original.segment(identity)
    labels = {tuple(row['identity']): row for row in original.evidence()['reads']}
    labels.update((tuple(row['identity']), row) for row in store.cell_umi.evidence()['reads'])
    result['cell_umi_evidence']['reads'] = [labels[key] for key in sorted(labels)]
    for path in result['paths']:
        voting = {tuple(result['observations'][key]['identity'])
                  for key in path['sequence_evidence']['voting_observations']}
        path['sequence_evidence']['voting_support'] = rna_support(voting, labels.__getitem__)
        path['sequence_evidence']['label_resolution_scope'] = 'complete_eligible_input'
    for row in result['read_lineage']['reads']:
        store.lineage.segment(tuple(row['identity']))
    lineage = {tuple(row['identity']): row for row in store.lineage.evidence()}
    result['read_lineage'] = dict(scope='complete_eligible_input', reads=[lineage[key] for key in sorted(lineage)])
    result['observations'].update(sorted(used.items()))
    cited = {rid for row in used.values() for rid in row['records']}
    for identity in {tuple(row['identity']) for row in used.values()}:
        for read in groups[identity]:
            rid = sam_record_id(read)
            if rid in cited and rid not in result['original_records']:
                result['original_records'][rid] = read.to_string()
                result['record_evidence'][rid] = record_evidence(read)
    return dict(reasons)


def reconstruct_dense_sv_rna(bam, config):
    """Discover bounded hypotheses and recount their witnesses across the input."""
    options = config.dense_options()
    scratch = options.pop('scratch_dir')
    library_index = options.pop('library_index')
    read_filter_identity = options.pop('read_filter_identity')
    group_limit = options['max_evidence_groups']
    collector = options['read_collector']
    spans = _search_regions(bam, options)
    models = [TranscriptPathModel(r) for r in options['references']]
    annotated = set().union(*(m.junctions() for m in models))
    event = OrientedAdjacency(options['donor'], options['acceptor'], options['max_breakpoint_shift'], annotated,
                   options['annotated_junction_tolerance'])

    with TemporaryDirectory(prefix='isovar-sv-', dir=scratch) as directory:
        with closing(sqlite3.connect(str(Path(directory) / 'discovery.sqlite'))) as db, ExitStack() as stack:
            # Event-specific grouping never mutates the shared source index.
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA synchronous=OFF')
            db.execute('PRAGMA temp_store=FILE')
            db.execute('PRAGMA cache_size=-65536')
            groups = stack.enter_context(original_library_context(bam, collector, directory, library_index=library_index,
                reference_name=options['reference_name'], read_filter_identity=read_filter_identity))
            statistics = groups.statistics
            exonic = _exonic(options['references']) if options['exon_anchored_clips'] else None
            selected, available, grouping, max_read_length = _select(groups, db, options, collector, spans, event, annotated, exonic)
            unsorted, discovery = str(Path(directory) / 'discovery.unsorted.bam'), str(Path(directory) / 'discovery.bam')
            with pysam.AlignmentFile(unsorted, 'wb', header=bam.header) as output:
                for read in selected:
                    output.write(read)
            selected_count = len(selected)
            del selected
            pysam.sort('--no-PG', '-o', discovery, unsorted)
            pysam.index(discovery)
            with pysam.AlignmentFile(discovery) as discovery_bam:
                result = discover_sv_rna(discovery_bam, config, max_read_length=max_read_length)
            support_notes = _support(groups, result, collector, event, annotated, options, exonic)
            result['parameters']['dense_support'] = True
            result['parameters']['max_evidence_groups'] = group_limit
            result['acquisition']['input_scope'] = 'bounded_discovery_representatives'
            result['support_acquisition'] = dict(scope='all_original_input_records', records_complete=True,
                                                  complete=not support_notes.get('segment_grouping_limit'),
                                                  records_scanned=statistics['records_scanned'], unique_records=statistics['unique_records'],
                                                  eligible_segments=len(groups),
                                                  excluded_records=statistics['excluded_records'], read_path_notes=support_notes,
                                                  library_index_identity=groups.prepared.identity)
            policy = ('event_first_full_allele_groups_with_exon_clips' if exonic is not None
                      else 'event_first_full_allele_groups')
            policy += '.v2' if group_limit is not None else '.v1'
            result['discovery'] = dict(policy=policy, **grouping,
                                       eligible_regional_records=available, selected_records=selected_count,
                                       omitted_records=available - selected_count,
                                       complete=available == selected_count and not result['acquisition']['limitations'])
            if grouping['record_limit_reached']:
                result['limitations'] = sorted(set(result['limitations']) | {'discovery_record_limit'})
            if grouping['group_limit_reached']:
                result['limitations'] = sorted(set(result['limitations']) | {'discovery_group_limit'})
            if support_notes.get('segment_grouping_limit'):
                result['limitations'] = sorted(set(result['limitations']) | {'support_segment_grouping_limit'})
            result['inclusion_competing_splice_scope'] = 'bounded_discovery'
            result['seeds_scope'] = result['competing_annotated_junctions_scope'] = 'bounded_discovery'
            result['observation_counts_scope'] = 'bounded_discovery'
            rank = {status: i for i, status in enumerate(LINKAGE_STATUSES)}
            result['paths'].sort(key=lambda path: (
                rank.get(path['event_linkage']['status'], len(rank)),
                -max((j['direct_support']['fragments'] for j in path['junctions']), default=0),
                path['sequence'], path['path_id']))
            return result
