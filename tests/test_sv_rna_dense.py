"""Complete-input support remains separate from bounded hypothesis discovery."""

import json
import weakref
from dataclasses import asdict
from pathlib import Path

import pysam
import pytest

import isovar.rna_observation as rna_observation
import isovar.sv_rna_dense as sv_rna_dense
import isovar.sv_rna_stream as sv_rna_stream
from isovar import export_sv_rna_orfs
from isovar.cli.isovar_sv_rna import run as cli_run
from isovar.fusion import FusionBreakpoint, FusionReference
from isovar.read_collector import ReadCollector
from isovar.sv_rna import reconstruct_sv_rna
from tests.test_sv_rna import Scenario, aligned, record, write_bam


@pytest.mark.parametrize('strand', ['+', '-'])
def test_frozen_span_index_keeps_nested_and_repeated_genomic_blocks(strand):
    from isovar.rna_path_geometry import PathPositions, PathSpans

    positions = []
    for low, high in [(1000, 1010), (100, 150), (105, 110), (100, 150)]:
        bases = range(low, high) if strand == '+' else range(high - 1, low - 1, -1)
        positions.extend(('1', base, strand) for base in bases)
    span = PathSpans('A' * len(positions), PathPositions(positions))
    assert {start for start, _, _ in span.overlapping_runs('1', strand, 108, 109)} == {10, 60, 65}
    assert span.overlapping_runs('1', strand, 150, 1000) == []
    assert not span.overlapping_runs('2', strand, 100, 1001)
    assert not span.overlapping_runs('1', '+' if strand == '-' else '-', 100, 1001)


def test_fragmented_candidate_span_queries_skip_disjoint_blocks():
    from types import SimpleNamespace

    from isovar.rna_path_geometry import PathPositions, PathSpans

    positions = PathPositions([('1', q + q // 10, '+') for q in range(4000)])
    span = PathSpans('A' * 4000, positions)
    assert len(span.overlapping_runs('1', '+', 110, 120)) == 1
    # Placed-base alleles do not alter the co-observed interval; exact sequence
    # agreement remains the separate full-interval witness calculation.
    observation = SimpleNamespace(key='original', positions=positions, sequence='C' * 4000)
    assert span(observation) == (0, 4000)


@pytest.mark.parametrize('strand', ['+', '-'])
def test_span_rejects_incompatible_query_offsets_before_remaining_blocks(strand):
    from types import SimpleNamespace

    from isovar.rna_path_geometry import PathPositions, PathSpans

    bases = [q + q // 10 for q in range(4000)]
    if strand == '-':
        bases.reverse()
    positions = PathPositions([('1', q, strand) for q in bases])
    span = PathSpans('A' * 4000, positions)
    original = span.overlapping_runs
    visited = []

    def record(*args):
        visited.append(args)
        return original(*args)

    span.overlapping_runs = record
    # One inserted query base changes the offset after the first block. The
    # old equal-gap-length rule rejects it regardless of all later blocks.
    observed = PathPositions(positions[:10] + (None,) + positions[10:])
    observation = SimpleNamespace(key='indel', positions=observed, sequence='A' * 4001)
    assert span(observation) == ()
    assert len(visited) == 2


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('batch_bases', [1, 400, 1700])
def test_stream_batches_preserve_whole_results_and_release_observations(tmp_path, monkeypatch, strand, batch_bases):

    scenario = Scenario(strand)
    reads = dense_reads(scenario, 23)
    # Shared cell labels across batches must count once, while individual
    # qualities and an allele difference still belong to their original reads.
    for read in reads:
        if read.query_name.startswith('event-'):
            read.set_tag('CB', 'shared-cell')
            read.set_tag('UB', 'shared-umi')
    for read in reads[-4:-2]:
        quality = read.query_qualities
        read.query_sequence = 'A' + read.query_sequence[1:]
        read.query_qualities = quality
    bam = write_bam(tmp_path / 'batches.bam', reads)
    expected = scenario.run(bam, dense_support=True, max_records=4, assemble=False)
    monkeypatch.setattr(sv_rna_stream, 'SUPPORT_BATCH_BASES', batch_bases)
    live, sizes = weakref.WeakSet(), []
    build, consume = sv_rna_dense.build_segment_observations, sv_rna_stream.SvSupportStream.consume

    def tracked(*args):
        built = build(*args)
        live.update(built)
        # One indivisible template may exceed the base budget; the next
        # template may be built before the previous batch is consumed.
        assert sum(len(o.sequence) for o in live) <= max(batch_bases, 400) + 400
        return built

    def counted(self, observations):
        sizes.append(sum(len(o.sequence) for o in observations))
        return consume(self, observations)

    monkeypatch.setattr(sv_rna_dense, 'build_segment_observations', tracked)
    monkeypatch.setattr(sv_rna_stream.SvSupportStream, 'consume', counted)
    observed = scenario.run(bam, dense_support=True, max_records=4, assemble=False)
    assert observed == expected
    assert not live
    assert len(sizes) > 1
    assert max(sizes) <= max(batch_bases, 400)
    assert candidate(observed)['junctions'][0]['direct_support']['cells'] == 1


def test_splice_ambiguous_event_joins_survive_abundant_breakpoint_clips(tmp_path):
    sequence = "ATG" + "GCT" * 29
    reads = [record("clip-%02d" % i, "1", 10, "90M10S", "C" * 90 + "A" * 10)
             for i in range(20)]
    for i in range(7):
        read = record("ambiguous-%02d" % i, "1", 60, "40M200N50M", sequence, qualities=False)
        read.set_tag("CB", "cell-%d" % i)
        reads.append(read)
    with pysam.AlignmentFile(str(write_bam(tmp_path / "ambiguous.bam", reads))) as bam:
        result = reconstruct_sv_rna(
            bam, event_id="ordinary-splice-compatible", reference_name="test",
            donor=FusionBreakpoint("1", 100, "+"), acceptor=FusionBreakpoint("1", 200, "+"),
            regions=[], references=[], sample_id="sample", source="pinned-original",
            event_provenance={"test": "dense-splice-priority"}, dense_support=True, assemble=False, max_records=2,
            read_collector=ReadCollector(use_soft_clipped_bases=True))
    path, = [p for p in result["paths"] if p["sequence"] == sequence]
    assert path["junctions"][0]["relation"] == "splice_ambiguous_event_junction"
    assert path["full_interval_support"]["fragments"] == 7
    assert path["full_interval_support"]["cells"] == 7
    assert path["full_interval_support"]["missing_quality_reads"] == 7
    assert result["support_acquisition"]["records_scanned"] == len(reads)
    assert result["discovery"]["selected_records"] == 2


def dense_reads(scenario, n=13):
    reads = [record('background-%04d' % i, '1', 2000, '90M', scenario.donor_ref.sequence[100:190])
             for i in range(250)]
    for i in range(n):
        pieces = aligned('event-%03d' % i, scenario.sequence[200:300], scenario.positions[200:300],
                         qualities=i != n - 1)
        for read in pieces:
            read.set_tag('CB', 'cell-%d' % i)
            read.set_tag('UB', 'umi-%d' % i)
        reads.extend(pieces)
    return reads


def candidate(result):
    path, = result['paths']
    return path


def test_late_rare_event_and_complete_support_do_not_depend_on_discovery_cap_or_order(tmp_path):
    scenario = Scenario()
    reads = dense_reads(scenario)
    bam = tmp_path / 'dense.bam'
    write_bam(bam, reads)
    assert scenario.run(bam, max_records=2, assemble=False)['status'] == 'no_candidate_paths'
    results = []
    for cap, ordering in [(2, reads), (4, list(reversed(reads))), (10, reads)]:
        write_bam(bam, ordering)
        result = scenario.run(bam, max_records=cap, assemble=False, dense_support=True, scratch_dir=tmp_path)
        path = candidate(result)
        assert path['sequence'] == scenario.sequence[200:300]
        assert path['full_interval_support']['reads'] == path['full_interval_support']['fragments'] == 13
        assert path['full_interval_support']['cells'] == path['full_interval_support']['umis'] == 13
        assert path['full_interval_support']['missing_quality_reads'] == 1
        assert path['junctions'][0]['direct_support']['fragments'] == 13
        assert len(path['full_interval_support']['witnesses']) == 13
        assert path['sequence_evidence']['voting_support']['fragments'] <= cap // 2
        assert path['sequence_evidence']['voting_support_scope'] == 'bounded_discovery'
        assert 'discovery_record_limit' in result['limitations']
        assert result['discovery']['omitted_records'] > 200
        assert result['support_acquisition']['complete']
        assert result['support_acquisition']['records_scanned'] == len(reads)
        assert all('background' not in sam for sam in result['original_records'].values())
        assert {sam for sam in result['original_records'].values()} == {
            read.to_string() for read in reads if read.query_name.startswith('event-')}
        assert sorted(row['cell_barcode'] for row in result['cell_umi_evidence']['reads']) == [
            'cell-%d' % i for i in sorted(range(13), key=lambda i: 'cell-%d' % i)]
        results.append(path['full_interval_support'])
    assert results[0] == results[1] == results[2]
    # All spool/BAM files are cleaned on success.
    assert not list(tmp_path.glob('isovar-sv-*'))


def test_quality_and_label_variation_share_discovery_work_but_keep_all_support(tmp_path, monkeypatch):

    scenario = Scenario()
    reads = dense_reads(scenario, 30)
    for i, read in enumerate(reads):
        if read.query_qualities is not None:
            read.query_qualities = [1 + i % 40] * len(read.query_sequence)
    calls = []
    priority = sv_rna_dense._priority

    def counted(records, *args):
        calls.append(records[0].query_name)
        return priority(records, *args)

    monkeypatch.setattr(sv_rna_dense, '_priority', counted)
    result = scenario.run(write_bam(tmp_path / 'quality.bam', reads), dense_support=True, assemble=False)
    assert len(calls) == 2  # Background and event, independent of quality/name/labels.
    assert result['discovery']['eligible_regional_groups'] == 2
    assert result['discovery']['selected_records'] == len(reads)
    assert result['discovery']['represented_records'] == len(reads)
    assert result['discovery']['groups_complete']
    assert result['discovery']['complete']
    path = candidate(result)
    assert path['full_interval_support']['fragments'] == 30
    assert path['full_interval_support']['cells'] == path['full_interval_support']['umis'] == 30
    assert path['full_interval_support']['missing_quality_reads'] == 1
    assert set(result['original_records'].values()) == {
        read.to_string() for read in reads if read.query_name.startswith('event-')}


def test_group_budget_finds_late_event_and_recounts_all_original_fragments(tmp_path):
    scenario = Scenario()
    reads = dense_reads(scenario, 13)
    # These distinct ordinary alleles precede the rare event in the BAM.
    for i, read in enumerate(reads[:100]):
        read.query_sequence = read.query_sequence[:20] + ('A' if i % 2 else 'C') + read.query_sequence[21:]
    result = scenario.run(write_bam(tmp_path / 'group-budget.bam', reads), dense_support=True,
                          max_evidence_groups=1, max_records=10, assemble=False)
    path = candidate(result)
    assert path['full_interval_support']['fragments'] == 13
    assert path['junctions'][0]['direct_support']['fragments'] == 13
    assert result['parameters']['max_evidence_groups'] == 1
    discovery = result['discovery']
    assert discovery['budgeted_groups'] == discovery['selected_groups'] == 1
    assert discovery['eligible_regional_groups'] > 1
    assert discovery['omitted_groups_by_group_limit'] == discovery['omitted_groups']
    assert discovery['omitted_groups_by_record_limit'] == 0
    assert discovery['omitted_records_by_group_limit'] > 0
    assert discovery['budgeted_records'] == discovery['represented_records'] == 26
    assert discovery['selected_records'] == 10
    assert discovery['omitted_records_by_record_limit'] == 16
    assert discovery['group_limit_reached'] and discovery['record_limit_reached']
    assert {'discovery_group_limit', 'discovery_record_limit'} <= set(result['limitations'])
    assert result['support_acquisition']['complete']


def test_group_budget_preserves_competing_base_alleles_and_raw_labels(tmp_path):
    scenario = Scenario()
    major = scenario.sequence[200:300]
    minor = major[:20] + ('A' if major[20] != 'A' else 'C') + major[21:]
    reads = [r for name, count, sequence in [('major', 5, major), ('minor', 4, minor)]
             for i in range(count) for r in aligned('%s-%d' % (name, i), sequence, scenario.positions[200:300])]
    for i, read in enumerate(reads):
        read.set_tag('CB', 'cell-%s' % read.query_name)
        read.set_tag('UB', 'umi-%s' % read.query_name)
        if read.query_qualities is not None:
            read.query_qualities = [10 + i % 20] * len(read.query_sequence)
    bam = write_bam(tmp_path / 'group-alleles.bam', reads)
    result = scenario.run(bam, dense_support=True, max_evidence_groups=2,
                          max_records=18, assemble=False, min_alternative_fraction=0,
                          min_local_variant_fraction=0)
    assert result['discovery']['eligible_regional_groups'] == 2
    assert result['discovery']['groups_complete']
    assert result['discovery']['selected_records'] == len(reads)
    assert {path['sequence']: path['full_interval_support']['fragments'] for path in result['paths']} == {
        major: 5, minor: 4}
    assert len({row['cell_barcode'] for row in result['cell_umi_evidence']['reads']}) == 9
    limited = scenario.run(bam, dense_support=True, max_evidence_groups=1,
                           max_records=18, assemble=False)
    assert limited['discovery']['omitted_groups_by_group_limit'] == 1
    assert len(limited['paths']) == 1
    assert limited['paths'][0]['junctions'][0]['direct_support']['fragments'] == 9
    assert limited['paths'][0]['event_local_support']['specificity'] == 'no_competing_retained_path'


def test_group_budget_requires_dense_mode_and_positive_integer(tmp_path):
    scenario = Scenario()
    bam = write_bam(tmp_path / 'validation.bam', dense_reads(scenario, 1))
    with pytest.raises(ValueError, match='requires dense_support'):
        scenario.run(bam, max_evidence_groups=1)
    for value in (0, -1, True, 1.5):
        with pytest.raises(ValueError, match='positive integer'):
            scenario.run(bam, dense_support=True, max_evidence_groups=value)


def test_grouping_preserves_major_minor_allele_proportions(tmp_path):
    scenario = Scenario()
    major = scenario.sequence[200:300]
    minor = major[:20] + ('A' if major[20] != 'A' else 'C') + major[21:]
    reads = [r for name, count, sequence in [('major', 20, major), ('minor', 2, minor)]
             for i in range(count) for r in aligned('%s-%d' % (name, i), sequence, scenario.positions[200:300])]
    result = scenario.run(write_bam(tmp_path / 'proportions.bam', reads), dense_support=True, assemble=False)
    path = candidate(result)
    assert path['sequence'] == major
    assert path['full_interval_support']['fragments'] == 20
    assert path['junctions'][0]['direct_support']['fragments'] == 22


@pytest.mark.parametrize('reverse', [False, True])
def test_structural_cache_shares_positions_but_preserves_bases_and_quality(reverse, monkeypatch):
    from collections import Counter

    from isovar import sv_rna
    from isovar.read_identity import segment_identity

    collector, cache = ReadCollector(use_soft_clipped_bases=True), {}
    reads = [record('read-%d' % i, '1', 100, '5S40M100N50M5S', 'A' * 100,
                    flag=16 if reverse else 0, qualities=i != 2) for i in range(3)]
    reads[1].query_sequence = 'A' * 60 + 'C' + 'A' * 39
    reads[1].query_qualities = [7] * 100
    expected = [rna_observation.build_segment_observations(segment_identity(r), [r], collector, Counter(), {}) for r in reads]
    calls, placements = [], rna_observation._single_record_geometry

    def counted(*args):
        calls.append(1)
        return placements(*args)

    monkeypatch.setattr(rna_observation, '_single_record_geometry', counted)
    observed = [rna_observation.build_segment_observations(segment_identity(r), [r], collector, Counter(), {}, cache) for r in reads]
    assert [[asdict(o) for o in group] for group in observed] == [[asdict(o) for o in group] for group in expected]
    assert len(calls) == 1
    assert observed[0][0].positions is observed[1][0].positions
    assert observed[0][1].positions is observed[2][1].positions


def test_support_screen_skips_overlapping_background_without_changing_evidence(tmp_path, monkeypatch):

    scenario = Scenario()
    reads = dense_reads(scenario, 5)
    bam = write_bam(tmp_path / 'background.bam', reads)
    screened = scenario.run(bam, dense_support=True, assemble=False)
    monkeypatch.setattr(sv_rna_dense, '_may_support', lambda *args: True)
    exhaustive = scenario.run(bam, dense_support=True, assemble=False)
    assert screened == exhaustive


@pytest.mark.parametrize('dense', [False, True])
@pytest.mark.parametrize('leading', [False, True])
@pytest.mark.parametrize('operation', ['D', 'N'])
def test_clip_discovery_and_support_use_actual_aligned_edges(tmp_path, dense, leading, operation):
    scenario = Scenario()
    contig, start, cigar = ('2', 5995, '50S5%s50M' % operation) if leading else (
        '1', 2100, '50M5%s50S' % operation)
    reads = [record('terminal-%d' % i, contig, start, cigar, scenario.sequence[200:300]) for i in range(3)]
    options = dict(dense_support=dense, assemble=False, read_collector=ReadCollector(use_soft_clipped_bases=True))
    result = scenario.run(write_bam(tmp_path / 'terminal.bam', reads), *scenario.exact, **options)
    path = candidate(result)
    assert path['junctions'][0]['relation'] == 'breakpoint_clip_partner_unplaced'
    assert path['junctions'][0]['direct_support']['fragments'] == 3
    if dense:
        assert path['full_interval_support']['fragments'] == 3
    reads.append(record('ordinary', contig, 6000 if leading else 2100,
                        '50S50M' if leading else '50M50S', scenario.sequence[200:300]))
    result = scenario.run(write_bam(tmp_path / 'mixed.bam', reads), *scenario.exact, **options)
    assert candidate(result)['junctions'][0]['direct_support']['fragments'] == 4


@pytest.mark.parametrize('dense', [False, True])
def test_screened_soft_clips_admit_biological_clips_and_drop_poly_a_without_mutating_collector(tmp_path, dense):
    scenario = Scenario()
    reads = [record(f'bio-{i}', '1', 2100, '50M50S', scenario.sequence[200:300]) for i in range(3)]
    reads += [record(f'tail-{i}', '1', 2100, '50M20S', scenario.sequence[200:250] + 'A' * 20) for i in range(3)]
    collector = ReadCollector()
    result = scenario.run(
        write_bam(tmp_path / 'screened.bam', reads),
        *scenario.exact,
        dense_support=dense,
        assemble=False,
        read_collector=collector,
        include_screened_soft_clips=True,
    )
    assert not collector.use_soft_clipped_bases
    assert result['parameters']['include_screened_soft_clips'] is True
    assert result['parameters']['read_collection']['soft_clip_policy'] == 'screened'
    assert result['parameters']['read_collection']['use_soft_clipped_bases'] is False
    path = candidate(result)
    assert path['sequence'] == scenario.sequence[200:300]
    assert path['junctions'][0]['direct_support']['fragments'] == 3
    if dense:
        assert path['full_interval_support']['fragments'] == 3


@pytest.mark.parametrize('change', ['base', 'insertion', 'coverage', 'placement',
                                    'supplementary', 'missing_supplementary', 'mate', 'sa_hint'])
def test_grouping_keeps_full_alleles_and_actual_alignment_paths(change):
    from isovar.sv_rna_dense import _group_signatures

    original = record('a', '1', 100, '90M', 'A' * 90)
    other = record('b', '1', 100, '90M', 'A' * 90)
    originals = [original]
    records = [other]
    if change == 'base':
        # Even a distal difference, outside a breakpoint fingerprint, stays distinct.
        other.query_sequence = 'A' * 89 + 'C'
    elif change == 'insertion':
        other.cigarstring = '45M1I45M'
        other.query_sequence = 'A' * 45 + 'C' + 'A' * 45
    elif change == 'coverage':
        other.cigarstring = '80M'
        other.query_sequence = 'A' * 80
    elif change == 'placement':
        other.reference_start += 1
    elif change == 'supplementary':
        records.append(record('b', '2', 100, '90M', 'A' * 90, flag=2048))
    elif change == 'missing_supplementary':
        originals.append(record('a', '2', 100, '90M', 'A' * 90, flag=2048))
    elif change == 'mate':
        records.append(record('b', '2', 100, '90M', 'A' * 90, flag=129))
    else:
        other.set_tag('SA', '2,101,+,90M,0,0;')
    structure, allele = _group_signatures(('a', 'a', 0), originals)
    other_structure, other_allele = _group_signatures(('a', 'b', 0), records)
    assert (structure == other_structure) == (change == 'base')
    assert allele != other_allele


@pytest.mark.parametrize('strand', ['+', '-'])
def test_original_query_witnesses_and_orf_export_use_all_records(tmp_path, strand):
    scenario = Scenario(strand)
    reads = []
    for i in range(9):
        reads += aligned('long-%d' % i, scenario.sequence, scenario.positions, qualities=False)
    result = scenario.run(write_bam(tmp_path / 'long.bam', reads), dense_support=True,
                          max_records=4, assemble=False)
    path = candidate(result)
    assert path['full_interval_support']['fragments'] == 9
    assert path['full_interval_support']['missing_quality_reads'] == 9
    assert path['exploratory_orfs']['candidates']
    for orf in path['exploratory_orfs']['candidates']:
        support = orf['full_interval_support']
        assert support['fragments'] == support['missing_quality_reads'] == 9
        assert len(support['witnesses']) == 9
        start, end = orf['query_interval']
        assert all(w['original_query_interval'] == [start, end] for w in support['witnesses'])
    for orf in export_sv_rna_orfs(result)['candidates']:
        assert orf['rna_support']['fragments'] == 9
        assert orf['rna_support']['missing_quality_reads'] == 9


def test_filters_and_conflicting_mate_labels_are_preserved(tmp_path):
    scenario = Scenario()
    reads = []
    for i in range(5):
        pieces = aligned('template-%d' % i, scenario.sequence[200:300], scenario.positions[200:300], flag=65)
        for read in pieces:
            read.set_tag('CB', 'cell-A')
            read.set_tag('UB', 'umi-%d' % i)
        reads += pieces
        mate = record('template-%d' % i, '2', 15000, '80M', 'A' * 80, flag=129)
        mate.set_tag('CB', 'cell-B')
        mate.set_tag('UB', 'umi-%d' % i)
        reads.append(mate)
    # Duplicate and low-MAPQ event observations remain excluded in both passes.
    reads += aligned('duplicate', scenario.sequence[200:300], scenario.positions[200:300], flag=1024)
    low = aligned('low', scenario.sequence[200:300], scenario.positions[200:300])
    for read in low:
        read.mapping_quality = 0
    reads += low
    result = scenario.run(write_bam(tmp_path / 'mates.bam', reads), dense_support=True,
                          max_records=4, max_evidence_groups=1, assemble=False)
    support = candidate(result)['full_interval_support']
    assert support['reads'] == support['fragments'] == 5
    assert support['cells'] == support['umis'] == 0
    assert support['label_statuses'] == {'conflicting_template_labels': 5}
    assert result['support_acquisition']['excluded_records']
    assert all('duplicate' not in sam and not sam.startswith('low\t') for sam in result['original_records'].values())


def test_distinct_sequences_are_not_combined_into_one_supported_hypothesis(tmp_path):
    scenario = Scenario()
    original = scenario.sequence[200:300]
    changed = original[:20] + ('A' if original[20] != 'A' else 'C') + original[21:]
    reads = [read for i in range(5) for read in aligned('a-%d' % i, original, scenario.positions[200:300])]
    reads += [read for i in range(4) for read in aligned('b-%d' % i, changed, scenario.positions[200:300])]
    result = scenario.run(write_bam(tmp_path / 'alternatives.bam', reads), dense_support=True,
                          max_records=8, assemble=False)
    assert {path['sequence']: path['full_interval_support']['fragments'] for path in result['paths']} == {
        original: 5, changed: 4}
    assert all(path['junctions'][0]['direct_support']['fragments'] == 9 for path in result['paths'])
    assert {path['sequence']: path['event_local_support']['fragments'] for path in result['paths']} == {
        original: 5, changed: 4}
    assert {path['event_junction_window_support']['fragments'] for path in result['paths']} == {9}
    assert {path['event_junction_window_support']['specificity'] for path in result['paths']} == {
        'shared_or_unresolved'}
    assert all(path['event_local_support']['specificity'] == 'unique_among_retained_paths'
               for path in result['paths'])


def test_local_window_requires_the_branch_beyond_a_shared_junction():
    from isovar.sv_rna_stream import _local_windows

    shared = 'A' * 120
    first = shared[:90] + 'C' + shared[91:]
    second = shared[:90] + 'G' + shared[91:]
    paths = [{'sequence': first}, {'sequence': second}]
    positions = [(None,) * len(first), (None,) * len(second)]
    queries = [[{'key': 'event', 'relation': 'breakpoint_junction',
                 'query_interval': [60, 60]}] for _ in paths]
    windows = _local_windows(paths, positions, queries)
    assert {row['flank_bases'] for row in windows.values()} == {48}
    assert {row['specificity'] for row in windows.values()} == {'unique_among_retained_paths'}
    assert {tuple(row['query_interval']) for row in windows.values()} == {(12, 108)}


def test_local_window_marks_distant_branch_unresolved():
    from isovar.sv_rna_stream import _local_windows

    first = 'A' * 450
    second = first[:400] + 'C' + first[401:]
    paths = [{'sequence': first}, {'sequence': second}]
    positions = [(None,) * len(first), (None,) * len(second)]
    queries = [[{'key': 'event', 'relation': 'breakpoint_junction',
                 'query_interval': [200, 200]}] for _ in paths]
    windows = _local_windows(paths, positions, queries)
    assert {row['flank_bases'] for row in windows.values()} == {150}
    assert {row['specificity'] for row in windows.values()} == {'shared_or_unresolved'}


def test_no_candidates_and_failed_scans_never_claim_negative_evidence(tmp_path):
    scenario = Scenario()
    reads = [record('ordinary', '1', 2000, '90M', scenario.donor_ref.sequence[100:190])]
    result = scenario.run(write_bam(tmp_path / 'ordinary.bam', reads), dense_support=True, max_records=2)
    assert result['status'] == 'no_candidate_paths'
    assert result['discovery']['complete'] and result['support_acquisition']['complete']
    with pytest.raises(ValueError, match='scratch_dir requires'):
        scenario.run(tmp_path / 'ordinary.bam', scratch_dir=tmp_path)
    with pytest.raises(ValueError, match='positive integers'):
        scenario.run(tmp_path / 'ordinary.bam', dense_support=True, max_records=0)
    with pytest.raises(OSError):
        scenario.run(tmp_path / 'ordinary.bam', dense_support=True, scratch_dir=tmp_path / 'absent')


def test_cli_dense_support_and_scratch_directory(tmp_path):
    scenario = Scenario()
    bam = write_bam(tmp_path / 'cli.bam', dense_reads(scenario, 5))
    inputs = dict(event_id='D--A', reference_name='test', sample_id='sample',
                  donor=asdict(scenario.donor), acceptor=asdict(scenario.acceptor), regions=[],
                  references=[asdict(scenario.donor_ref), asdict(scenario.acceptor_ref)],
                  event_provenance=dict(caller='synthetic DNA call'))
    event, output = tmp_path / 'event.json', tmp_path / 'output.json'
    event.write_text(json.dumps(inputs))
    cli_run(['--input', str(event), '--bam', str(bam), '--output', str(output), '--dense-support',
             '--scratch-dir', str(tmp_path), '--max-records', '2',
             '--max-evidence-groups', '1', '--no-assembly'])
    result = json.loads(output.read_text())
    assert candidate(result)['full_interval_support']['fragments'] == 5
    assert result['parameters']['dense_support'] is True
    assert result['parameters']['max_evidence_groups'] == 1
    assert result['discovery']['selected_groups'] == 1
    assert 'discovery_group_limit' in result['limitations']
    with pytest.raises(SystemExit):
        cli_run(['--input', str(event), '--bam', str(bam), '--output', str(output),
                 '--max-evidence-groups', '1'])


def test_duplicate_fetches_and_alternative_placements_do_not_create_support(tmp_path):
    scenario = Scenario()
    reads = dense_reads(scenario, 4)
    original = scenario.run(write_bam(tmp_path / 'original.bam', reads), max_records=4,
                            max_evidence_groups=1, assemble=False, dense_support=True)
    # Repeated identical records are one original alignment, not new molecules.
    duplicate = scenario.run(write_bam(tmp_path / 'duplicate.bam', reads + reads), max_records=4,
                             max_evidence_groups=1, assemble=False, dense_support=True)
    assert candidate(original)['full_interval_support'] == candidate(duplicate)['full_interval_support']
    assert duplicate['support_acquisition']['records_scanned'] == 2 * len(reads)
    assert duplicate['support_acquisition']['unique_records'] == len(reads)

    alternative = record('event-000', '1', 12000, '100M', scenario.sequence[200:300], flag=256)
    ambiguous = scenario.run(write_bam(tmp_path / 'ambiguous.bam', reads + [alternative]), max_records=8,
                             max_evidence_groups=1, assemble=False, dense_support=True)
    assert candidate(ambiguous)['full_interval_support']['fragments'] == 4


def test_interrupted_scan_leaves_no_partial_result(tmp_path, monkeypatch):
    from isovar import rna_library
    scenario = Scenario()
    reads = dense_reads(scenario, 3)
    bam = write_bam(tmp_path / 'interrupted.bam', reads)
    original = rna_library._index_records

    def interrupted(*args):
        original(*args)
        raise OSError('injected scan interruption')

    monkeypatch.setattr(rna_library, '_index_records', interrupted)
    with pytest.raises(OSError, match='injected scan interruption'):
        scenario.run(bam, dense_support=True, scratch_dir=tmp_path)
    assert not list(tmp_path.glob('isovar-sv-*'))


@pytest.mark.parametrize('dense', [False, True])
def test_distinct_original_payloads_preserve_ambiguous_labels_without_extra_fragments(tmp_path, dense):
    scenario = Scenario()
    reads = dense_reads(scenario, 3)
    conflict = pysam.AlignedSegment.fromstring(reads[-1].to_string(), reads[-1].header)
    conflict.set_tag('CB', 'another-cell')
    bam = write_bam(tmp_path / 'conflicting.bam', reads + [conflict])
    result = scenario.run(bam, dense_support=dense, assemble=False, **({'scratch_dir': tmp_path} if dense else {}))
    path = candidate(result)
    assert path['junctions'][0]['direct_support']['fragments'] == 3
    assert path['junctions'][0]['direct_support']['cells'] == 2
    assert path['junctions'][0]['direct_support']['label_statuses']['conflicting_tags'] == 1
    assert {read.to_string() for read in reads if read.query_name.startswith('event-')} | {
        conflict.to_string()} <= set(result['original_records'].values())
    if dense:
        assert path['full_interval_support']['fragments'] == 3
        assert path['full_interval_support']['cells'] == 2
        assert result['support_acquisition']['unique_records'] == len(reads) + 1
    assert not list(tmp_path.glob('isovar-sv-*'))


@pytest.mark.parametrize('field', ['mapping_quality', 'next_reference_id', 'next_reference_start',
                                 'template_length', 'query_sequence', 'query_qualities', 'CB', 'UB', 'custom'])
def test_indexed_collection_keeps_distinct_sam_payloads_and_deduplicates_repeat_fetches(tmp_path, field):
    from isovar.read_identity import sam_record_id
    from isovar.sv_rna_collection import collect_sv_records
    original = record('same-segment', '1', 100, '90M', 'A' * 90)
    different = pysam.AlignedSegment.fromstring(original.to_string(), original.header)
    if field == 'query_sequence':
        different.query_sequence = 'C' + 'A' * 89
    elif field == 'query_qualities':
        different.query_qualities = [17] * 90
    elif field in ('CB', 'UB', 'custom'):
        different.set_tag('ZZ' if field == 'custom' else field, 'changed')
    else:
        setattr(different, field, 1 if field == 'next_reference_id' else 123)
    assert sam_record_id(original) != sam_record_id(different)
    bam_path = write_bam(tmp_path / 'distinct.bam', [original, different, original])
    with pysam.AlignmentFile(bam_path) as bam:
        records, _ = collect_sv_records(bam, [('1', 100, 150), ('1', 110, 190)], [])
    assert {read.to_string() for read in records} == {original.to_string(), different.to_string()}
    assert len(records) == 2


def test_original_short_read_fixture_keeps_pinned_translation_and_support(tmp_path):
    from isovar.read_end_inference import Adapter, ReadEndProfile
    from tests.test_sv_rna import corpus_bam, run_corpus
    _, bam, inputs = corpus_bam(tmp_path, 'ATP5MG--KMT2A')
    original = run_corpus(bam, inputs)
    result = run_corpus(bam, inputs, dense_support=True, max_records=10)
    path = candidate(result)
    assert path['sequence'] == candidate(original)['sequence']
    assert [t['amino_acids'] for t in path['translations']] == ['MAQFVRNLVEKTPALVNG']
    assert path['junctions'][0]['direct_support']['fragments'] == 2
    assert path['full_interval_support']['fragments'] <= 2
    assert result['support_acquisition']['records_complete']
    assert export_sv_rna_orfs(result)['support_acquisition'] == result['support_acquisition']
    profile = ReadEndProfile('TruSeq', '1', (Adapter('TruSeq', 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'),))
    trimmed = run_corpus(bam, inputs, dense_support=True, max_records=10, read_collector=ReadCollector(
        use_soft_clipped_bases=True, read_end_profile=profile, trim_adapters=True))
    assert [p['sequence'] for p in trimmed['paths']] == [path['sequence']]


def test_iterable_parameters_and_input_scoped_signal_parents(tmp_path):
    from tests.test_sv_rna import HEADER
    scenario = Scenario()
    header = HEADER.to_dict()
    header['RG'][0].update(PL='ONT', PG='dorado', LB='library', SM='sample')
    header['PG'] = [dict(ID='dorado', PN='dorado', CL='dorado basecaller model input')]
    header = pysam.AlignmentHeader.from_dict(header)
    reads = []
    for i in range(3):
        pieces = aligned('child-%d' % i, scenario.sequence[200:300], scenario.positions[200:300])
        for read in pieces:
            read.set_tag('pi', 'parent')
            read.set_tag('dx', 0)
            read.set_tag('sp', i * 100)
        reads += pieces
    # The visible parent has invalid ancestry, beyond every candidate interval.
    parent = record('parent', '2', 18000, '50M', 'A' * 50)
    parent.set_tag('dx', 1)
    reads.append(parent)
    reads = [pysam.AlignedSegment.fromstring(r.to_string(), header) for r in reads]
    bam = write_bam(tmp_path / 'parent.bam', reads, header=header)
    result = scenario.run(bam, dense_support=True, max_records=2, max_evidence_groups=1,
                          assemble=False, peptide_lengths=(n for n in (8, 9)))
    support = candidate(result)['full_interval_support']
    assert support['fragments'] == 3
    assert support['read_lineage']['signal_groups'] == 0
    assert support['read_lineage']['statuses'] == {'unresolved_parent': 3}
    assert any(r['identity'][1] == 'parent' for r in result['read_lineage']['reads'])


def test_discovery_context_labels_consult_original_mates_outside_search_regions(tmp_path):
    scenario = Scenario()
    reads = aligned('event', scenario.sequence[200:300], scenario.positions[200:300])
    context = record('context', '1', 2090, '60M', scenario.donor_ref.sequence[190:250], flag=65)
    mate = record('context', '2', 18000, '60M', 'A' * 60, flag=129)
    for read, cell in [(context, 'cell-A'), (mate, 'cell-B')]:
        read.set_tag('CB', cell)
        read.set_tag('UB', 'umi')
    reads.extend([context, mate])
    result = scenario.run(write_bam(tmp_path / 'context.bam', reads), dense_support=True,
                          max_records=3, min_alternative_fragments=1, min_overlap=20)
    rows = [row for row in result['cell_umi_evidence']['reads'] if row['identity'][1] == 'context']
    assert len(rows) == 2
    assert {row['status'] for row in rows} == {'conflicting_template_labels'}
    assert all(path['sequence_evidence']['voting_support']['cells'] == 0 for path in result['paths'])


def test_placed_rare_event_precedes_unlinked_breakpoint_clips(tmp_path):
    scenario = Scenario()
    reads = []
    for i in range(40):
        pieces = aligned('unlinked-%03d' % i, scenario.sequence[200:300], scenario.positions[200:300])
        for read in pieces:
            read.set_tag('SA', '1,17000,+,100M,60,0;')
        reads += pieces
    reads += aligned('rare-linked', scenario.sequence[200:300], scenario.positions[200:300])
    result = scenario.run(write_bam(tmp_path / 'clips.bam', reads), *scenario.exact,
                          dense_support=True, max_records=2, assemble=False,
                          read_collector=ReadCollector(use_soft_clipped_bases=True))
    path = candidate(result)
    assert path['sequence'] == scenario.sequence[200:300]
    assert path['event_linkage']['status'] == 'breakpoint_junction'
    assert path['full_interval_support']['fragments'] == 1


def test_dense_exon_clip_priority_and_complete_original_support(tmp_path):
    scenario = Scenario()
    reads = [record('clip-%d' % i, '1', 2120, '30M30S', scenario.sequence[220:280], mapq=60)
             for i in range(16)]
    reads += aligned('donor', scenario.sequence[160:250], scenario.positions[160:250])
    partner = aligned('partner', scenario.sequence[250:350], scenario.positions[250:350])
    partner[0].mapping_quality = 1
    reads += partner + [partner[0]]  # Repeated original SAM payload is not another fragment.
    reads += aligned('ordinary', scenario.donor_ref.sequence[160:350], scenario.donor_positions[160:350])
    reads += [record('background-%d' % i, '1', 2010, '50M', scenario.donor_ref.sequence[10:60])
              for i in range(30)]
    bam = write_bam(tmp_path / 'dense-exon-clip.bam', reads)
    options = dict(read_collector=ReadCollector(min_mapping_quality=0, use_soft_clipped_bases=True),
                   include_regional_candidates=False, exon_anchored_clips=True)

    limited = scenario.run(bam, dense_support=True, max_records=4, **options)
    clip, = [seed for seed in limited['seeds']
             if seed['relation'] == 'exon_anchored_clip_partner_unplaced']
    assert clip['fragments'] == 4
    assert clip['complete_input_support']['fragments'] == 16
    assert len(clip['complete_input_support']['original_read_ids']) == 16
    assert clip['complete_input_support']['raw_mapping_qualities'] == [60]
    assert limited['discovery']['policy'] == 'event_first_full_allele_groups_with_exon_clips.v1'
    assert limited['support_acquisition']['unique_records'] == len(reads) - 1
    assert 'discovery_record_limit' in limited['limitations']

    bounded = scenario.run(bam, max_records=80, **options)
    dense = scenario.run(bam, max_records=80, dense_support=True, **options)
    expected = scenario.sequence[160:350]
    assert {path['sequence'] for path in bounded['paths']} == {expected}
    assert {path['sequence'] for path in dense['paths']} == {expected}
    assert dense['paths'][0]['frame_status'] == 'translated'
    assert dense['paths'][0]['junctions'][0]['direct_support']['fragments'] == 0
    clip, = [seed for seed in dense['seeds']
             if seed['relation'] == 'exon_anchored_clip_partner_unplaced']
    assert clip['complete_input_support']['fragments'] == 16
    assert all(row['identity'][1].startswith('clip-') for row in
               (dense['observations'][key] for key in clip['complete_input_support']['observations']))


def test_dense_exon_clips_replay_original_hcc1395_reads():
    import gzip

    root = Path(__file__).parent / 'data/hcc1395_sv_junction'
    models = json.loads(gzip.open(root / 'ensembl87_models.json.gz', 'rt').read())['models']['SUGT1']
    references = [FusionReference(**row) for row in models]
    bam = root / 'SRR23456709.sv_candidates.grch38.bam'
    options = dict(event_id='chr13_52688329_chr13_60966095_+-', reference_name='GRCh38',
                   sample_id='HCC1395', source='SRA:SRR23456709',
                   donor=FusionBreakpoint('chr13', 52688329, '+'),
                   acceptor=FusionBreakpoint('chr13', 60966095, '+'),
                   regions=[], references=references, event_provenance={'dna_call_id': 'chr13'},
                   read_collector=ReadCollector(min_mapping_quality=20, use_soft_clipped_bases=True),
                   max_records=5000, max_queries=100, max_paths=20,
                   include_regional_candidates=False, exon_anchored_clips=True)
    with pysam.AlignmentFile(str(bam)) as alignment:
        bounded = reconstruct_sv_rna(alignment, **options)
    with pysam.AlignmentFile(str(bam)) as alignment:
        dense = reconstruct_sv_rna(alignment, dense_support=True, **options)
    assert {path['path_id'] for path in dense['paths']} == {path['path_id'] for path in bounded['paths']}
    assert max(j['direct_support']['fragments'] for path in dense['paths'] for j in path['junctions']
               if j['relation'] == 'breakpoint_junction') == 3
    clips = [seed for seed in dense['seeds'] if seed['relation'] == 'exon_anchored_clip_partner_unplaced']
    assert clips and all(seed['complete_input_support']['fragments'] >= 1 for seed in clips if seed['paths'])


@pytest.mark.parametrize("evidence", ["extensions", "coding", "spanning"])
def test_dense_breadth_preserves_coding_and_natural_path_ends(tmp_path, evidence):
    s = Scenario()
    # Two independently supported extensions of a single junction fill both
    # slots before a second, unconnected splice is considered.
    anchor = s.donor_ref.sequence[20:45] if evidence == "coding" else "A" * 25
    reads = [record(f"strong-{i}", "1", 1020, "25M1000N25M", anchor + "A" * 25) for i in range(6)]
    reads += [record(f"extend-{base}-{i}", "1", 2045, "50M", "A" * 25 + base * 25)
              for base in "CG" for i in range(3)]
    if evidence == "spanning":
        reads += [record(f"whole-{base}", "1", 1020, "25M1000N50M", "A" * 50 + base * 25)
                  for base in "CG"]
    alternative = "G" * 25 + "T" * 25
    reads += [record(f"other-{i}", "1", 3010, "25M120N25M", alternative) for i in range(3)]
    bam = write_bam(tmp_path / "fork.bam", reads)
    ordinary = s.run(bam, max_paths=2, min_overlap=20)
    assert [len(p["sequence"]) for p in ordinary["paths"]] == [75, 75]
    assert ordinary["seeds"][-1]["unexplored"]
    dense = s.run(bam, max_paths=2, min_overlap=20, dense_support=True)
    assert "path_limit" in dense["limitations"]
    paths = {p["path_id"]: p for p in dense["paths"]}
    assert len(paths) == 2
    assert set(paths) == {pid for seed in dense["seeds"] for pid in seed["paths"]}
    assert ordinary["seeds"][0]["paths"][0] in paths
    assert dense["support_acquisition"]["records_scanned"] == len(reads)
    if evidence != "extensions":
        if evidence == "coding":
            assert all(p["translations"] for p in paths.values())
        else:
            assert all(p["full_interval_support"]["fragments"] == 1 for p in paths.values())
        assert dense["seeds"][-1]["unexplored"]
        assert "regional_alternatives_limited" not in dense["limitations"]
    else:
        assert "regional_alternatives_limited" in dense["limitations"]
        pid, = dense["seeds"][-1]["paths"]
        assert paths[pid]["sequence"] == alternative
        assert paths[pid]["reconstruction_scopes"] == ["seed_spanning"]
        assert paths[pid]["full_interval_support"]["fragments"] == 3
        assert all(end == ["observations_end"] for end in paths[pid]["end_reasons"].values())


def test_dense_support_preserves_del_splice_ambiguous_and_retained_intron_witnesses(tmp_path):
    """Regression for #985: dense DEL preserves splice_ambiguous_event_junction and retained-intron support."""
    seq = "ATG" + "GCT" * 31 + "TAA" + "A"
    # 1. Exact DEL coordinates matched only by forward CIGAR N reads -> must stay splice_ambiguous_event_junction.
    del_reads = [record(f"spliced-{i}", "1", 100, "50M150N50M", seq) for i in range(4)]
    del_bam = write_bam(tmp_path / "del.bam", del_reads)
    del_common = dict(
        event_id="DEL1",
        reference_name="GRCh38",
        donor=FusionBreakpoint("1", 150, "+"),
        acceptor=FusionBreakpoint("1", 300, "+"),
        regions=[("1", 90, 360)],
        references=[],
        sample_id="S1",
        source="bulk_rnaseq",
        event_provenance={"sv_type": "DEL"},
    )
    with pysam.AlignmentFile(str(del_bam), "rb") as bam:
        res_std = reconstruct_sv_rna(bam, dense_support=False, **del_common)
    with pysam.AlignmentFile(str(del_bam), "rb") as bam:
        res_dense = reconstruct_sv_rna(bam, dense_support=True, scratch_dir=str(tmp_path), **del_common)
    assert res_std["paths"][0]["junctions"][0]["relation"] == "splice_ambiguous_event_junction"
    assert res_dense["paths"][0]["event_linkage"]["status"] == "splice_ambiguous_event_junction"
    assert res_dense["paths"][0]["junctions"][0]["relation"] == "splice_ambiguous_event_junction"

    # 2. Unspliced regional_retained_intron reads must be witnessed in dense full_interval_support & direct_support.
    ret_reads = [record(f"retained-{i}", "1", 100, "100M", seq) for i in range(6)]
    ret_bam = write_bam(tmp_path / "ret.bam", ret_reads)
    ref = FusionReference(
        transcript_id="T1",
        reference_name="GRCh38",
        annotation="GENCODE",
        contig="1",
        strand="+",
        exons=((100, 150), (300, 350)),
        sequence=seq,
        cds_start=0,
        cds_end=99,
    )
    ret_common = dict(
        event_id="DEL2",
        reference_name="GRCh38",
        donor=FusionBreakpoint("1", 150, "+"),
        acceptor=FusionBreakpoint("1", 300, "+"),
        regions=[("1", 90, 360)],
        references=[ref],
        sample_id="S1",
        source="bulk_rnaseq",
        event_provenance={"sv_type": "DEL"},
        max_records=3,
    )
    with pysam.AlignmentFile(str(ret_bam), "rb") as bam:
        ret_dense = reconstruct_sv_rna(bam, dense_support=True, scratch_dir=str(tmp_path), **ret_common)
    ret_path = ret_dense["paths"][0]
    assert ret_path["junctions"][0]["relation"] == "regional_retained_intron"
    assert ret_path["junctions"][0]["direct_support"]["fragments"] == 6
    assert ret_path["full_interval_support"]["fragments"] == 6
