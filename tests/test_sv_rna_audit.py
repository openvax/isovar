"""The unified workflow preserves source identity, uncertainty and original witnesses."""

from copy import deepcopy
from dataclasses import asdict
from pathlib import Path

import pysam
import pytest

from isovar.sv_rna_assessment import assess_sv_rna_paths, coding_intervals
from isovar.sv_rna_audit import file_sha256, read_json, run_sv_rna_audit, write_json
from isovar.sv_rna_reconciliation import hypotheses_from_varcode, reconcile_sv_rna_hypotheses
from tests.test_sv_rna import Scenario, record, write_bam


def assess(scenario, bam_path, result=None):
    result = scenario.run(bam_path) if result is None else result
    with pysam.AlignmentFile(str(bam_path)) as bam:
        return assess_sv_rna_paths(result, bam, [scenario.donor_ref, scenario.acceptor_ref], max_chain_reads=30)


def test_splice_ambiguous_frames_are_not_counted_as_event_linked(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / 'rna.bam', s.reads())
    result = s.run(bam)
    assert result['paths'][0]['translations']
    for path in result['paths']:
        for translation in path['translations']:
            translation['departure_relations'] = ['splice_ambiguous_event_junction']
    value = assess(s, bam, result)
    assert not any(p['event_linked'] for path in value['paths'] for p in path['proteins'])


@pytest.mark.parametrize('strand', ['+', '-'])
def test_all_paths_have_separate_junction_exon_frame_and_sequence_evidence(tmp_path, strand):
    s = Scenario(strand)
    bam = write_bam(tmp_path / 'rna.bam', s.reads())
    result = s.run(bam)
    original = deepcopy(result)
    # An unresolved branch must not acquire the coding branch's frame.
    unresolved = deepcopy(result['paths'][0])
    unresolved.update(path_id='unresolved', translations=[], frame_status='unresolved')
    result['paths'].append(unresolved)
    value = assess(s, bam, result)
    first, second = value['paths']
    assert first['proteins'] and first['proteins'][0]['event_linked']
    assert first['exon_links'] and first['exact_exon_anchors']
    assert first['junctions'][0]['exact_sequence_support']['complete_fragments']
    assert first['full_sequence_support']['overlap_chain']
    assert not first['full_sequence_support']['complete_fragments']
    assert second['frame_status'] == 'unresolved' and not second['proteins']
    assert result['paths'][0] == original['paths'][0]
    # The reverse-strand CDS starts in the last genomic exon.
    intervals = coding_intervals(s.acceptor_ref)
    assert sum(b - a for a, b in intervals) == s.acceptor_ref.cds_end - s.acceptor_ref.cds_start
    assert intervals[0][0] > intervals[-1][0] if strand == '-' else intervals[0][0] < intervals[-1][0]


def test_duplicate_processed_records_do_not_add_fragments(tmp_path):
    s = Scenario()
    reads = s.reads()
    bam = write_bam(tmp_path / 'rna.bam', reads)
    result = s.run(bam)
    one = assess(s, bam, result)
    copies = write_bam(tmp_path / 'copies.bam', reads + reads)
    two = assess(s, copies, result)
    assert two['records_scanned'] == 2 * one['records_scanned']
    assert two['fragments_scanned'] == one['fragments_scanned']
    assert two['paths'] == one['paths']


def test_original_alternative_placement_is_retained_as_competitor(tmp_path):
    s = Scenario()
    reads = s.reads()
    # f20 spans the junction; this competing secondary alignment places its
    # exact sequence elsewhere. It is an alternative placement, not a new read.
    reads.append(record('f20', '1', 15000, '100M', s.sequence[200:300], flag=256))
    bam = write_bam(tmp_path / 'rna.bam', reads)
    value = assess(s, bam)
    assert value['alternative_placements']
    reconciled = reconcile_sv_rna_hypotheses(value)
    placements = [r for r in reconciled['hypotheses'] if r['hypothesis']['kind'] == 'alternative_original_alignment']
    assert placements and all(r['status'] == 'indistinguishable_in_observed_RNA' for r in placements)
    assert any(r['hypothesis']['source']['alignment']['fragment_id'] == ['a', 'f20'] for r in placements)


def comparison_fixture():
    window = 'ACGTCAGTGCAT' + 'TGCA' + 'CGATGACTACGA'
    alternative = window[:12] + 'AAAAAA' + window[-12:]
    assessment = dict(event_id='event', sample_id='sample', source='library', reference_name='test',
                      reference_models=[], limitations=[], parameters=dict(junction_flank=12),
                      paths=[dict(path_id='observed', sequence=window, junctions=[dict(
                          window_sequence=window, relation='breakpoint_junction',
                          exact_sequence_support=dict(complete_fragments=[['rg', 'fragment']]))])])
    hypotheses = [dict(hypothesis_id='varcode', kind='varcode_prediction', source='Varcode', sequence=alternative),
                  dict(hypothesis_id='unresolved', kind='varcode_prediction', source='Varcode', sequence=None),
                  dict(hypothesis_id='partial', kind='ordinary_transcript', source='annotation', sequence=window[:15]),
                  dict(hypothesis_id='shared', kind='ordinary_transcript', source='annotation', sequence=window)]
    return assessment, hypotheses


def test_competition_requires_informative_original_intervals_and_keeps_all_hypotheses():
    assessment, hypotheses = comparison_fixture()
    result = reconcile_sv_rna_hypotheses(assessment, hypotheses)
    states = {r['hypothesis']['hypothesis_id']: r['status'] for r in result['hypotheses']}
    assert states == {'varcode': 'contradicted_by_informative_evidence', 'unresolved': 'unassessed',
                      'partial': 'insufficient_RNA', 'shared': 'supported', 'rna:observed': 'supported'}
    assert not result['translation_observed'] and not result['somatic_causation_proven']
    # With no discriminated alternative, matching reference and RNA remain tied.
    tied = reconcile_sv_rna_hypotheses(assessment, hypotheses[1:])
    assert tied['hypotheses'][-1]['status'] == 'indistinguishable_in_observed_RNA'
    # A reconstructed sequence with no original full-window witness is not evidence.
    assessment['paths'][0]['junctions'][0]['exact_sequence_support']['complete_fragments'] = []
    unobserved = reconcile_sv_rna_hypotheses(assessment, hypotheses)
    assert all(r['status'] in ('insufficient_RNA', 'unassessed') for r in unobserved['hypotheses'])
    assert not any(e['contradicted_hypothesis_ids'] for e in unobserved['evidence'])


def test_coexisting_conflicting_paths_are_not_ranked_or_dropped():
    assessment, hypotheses = comparison_fixture()
    other = deepcopy(assessment['paths'][0])
    other.update(path_id='alternative', sequence=hypotheses[0]['sequence'])
    other['junctions'][0].update(window_sequence=other['sequence'])
    other['junctions'][0]['exact_sequence_support']['complete_fragments'] = [['rg', 'other-fragment']]
    assessment['paths'].append(other)
    result = reconcile_sv_rna_hypotheses(assessment, hypotheses)
    assert all(r['status'] == 'mixed_support_and_contradiction' for r in result['hypotheses']
               if r['hypothesis']['hypothesis_id'] in ('varcode', 'shared', 'rna:observed', 'rna:alternative'))
    assert len(result['hypotheses']) == 6


def test_varcode_adapter_preserves_unresolved_and_materialized_candidates():
    from types import SimpleNamespace
    import varcode
    effect = SimpleNamespace(mutant_transcript=SimpleNamespace(cdna_sequence='ATGAAATAA'),
                             mutant_protein_sequence='MK', transcript=SimpleNamespace(id='tx'),
                             short_description='synthetic')
    unresolved = SimpleNamespace(mutant_transcript=None, mutant_protein_sequence=None,
                                 transcript=None, short_description='unresolved')
    candidates = [varcode.EffectCandidate(effect=effect, source='test'),
                  varcode.EffectCandidate(effect=unresolved, source='test')]
    values = hypotheses_from_varcode([SimpleNamespace(candidates=candidates)])
    assert {v['sequence'] for v in values} == {'ATGAAATAA', None}
    assert all(v['source']['varcode_version'] == varcode.__version__ for v in values)


def test_varcode13_adapter_preserves_junctions_and_open_templates():
    from types import SimpleNamespace
    import varcode

    closed_model = varcode.MutantTranscript(
        reference_transcript=None,
        reference_segments=(),
        cdna_sequence='ATGAAACCC',
        evidence={
            'novel_junctions': (('7', 55181379, 55191718, '+'),),
            'back_junctions': (('7', 55181379, 55200317, '+'),),
            'wildtype_junctions': (('7', 55181379, 55181478, '+'),),
        },
    )
    open_model = varcode.MutantTranscript(
        reference_transcript=None,
        reference_segments=(),
        cdna_sequence=None,
        evidence={
            'mate_search_region': ('7', 55191000, 55195000, '+'),
            'exit_frame': 2,
            'inserted_sequence': 'GGCC',
            'template_segments': (
                ('five_prime_anchor', '7', 100, 105, '+'),
                ('inserted_sequence', '7', 105, 105, '+'),
                ('mate_window', '7', 200, 205, '+'),
            ),
        },
    )
    closed_effect = SimpleNamespace(
        mutant_transcript=closed_model,
        mutant_protein_sequence='MKP',
        transcript=SimpleNamespace(id='ENST_EGFR'),
        short_description='ex20-skip',
    )
    open_effect = SimpleNamespace(
        mutant_transcript=open_model,
        mutant_protein_sequence=None,
        transcript=SimpleNamespace(id='ENST_EGFR'),
        short_description='large-ins',
    )
    candidates = [
        varcode.EffectCandidate(
            effect=closed_effect,
            source='varcode.dna',
            mechanisms=('exon_skipping',),
            phase=(('chr7 g.1A>G', 'cis'),),
            uncertainty=('splice',),
        ),
        varcode.EffectCandidate(
            effect=open_effect,
            source='varcode.dna',
            mechanisms=('large_insertion',),
            uncertainty=('splice', 'structural'),
        ),
    ]
    without_fasta = hypotheses_from_varcode([SimpleNamespace(candidates=candidates)])
    by_desc = {row['description']: row for row in without_fasta}
    assert by_desc['ex20-skip']['is_complete'] is True
    assert by_desc['ex20-skip']['novel_junctions'] == [['7', 55181379, 55191718, '+']]
    assert by_desc['ex20-skip']['back_junctions'] == [['7', 55181379, 55200317, '+']]
    assert by_desc['ex20-skip']['wildtype_junctions'] == [['7', 55181379, 55181478, '+']]
    assert by_desc['ex20-skip']['mechanisms'] == ['exon_skipping']
    assert by_desc['ex20-skip']['phase'] == [['chr7 g.1A>G', 'cis']]
    assert by_desc['ex20-skip']['uncertainty'] == ['splice']
    assert by_desc['ex20-skip']['template_sequence'] is None

    assert by_desc['large-ins']['is_complete'] is False
    assert by_desc['large-ins']['sequence'] is None
    assert by_desc['large-ins']['mate_region'] == ['7', 55191000, 55195000, '+']
    assert by_desc['large-ins']['exit_frame'] == 2
    assert by_desc['large-ins']['template_sequence'] is None

    def provider(contig, start, end):
        return {('7', 100, 105): 'ATGAAA', ('7', 200, 205): 'TTTCCC'}[(contig, start, end)]

    with_fasta = hypotheses_from_varcode([SimpleNamespace(candidates=candidates)], sequence_provider=provider)
    by_desc_fasta = {row['description']: row for row in with_fasta}
    # Open pre-mRNA template is materialized separately without overwriting spliced sequence=None.
    assert by_desc_fasta['large-ins']['sequence'] is None
    assert by_desc_fasta['large-ins']['template_sequence'] == 'ATGAAAGGCC' + 'TTTCCC'
    assert by_desc_fasta['ex20-skip']['template_sequence'] is None


def manifest_fixture(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / 'rna.bam', s.reads())
    refs = tmp_path / 'references.json'
    write_json(refs, [asdict(s.donor_ref), asdict(s.acceptor_ref)])
    manifest = dict(schema='isovar.sv_rna_audit_manifest.v1',
                    files={k: dict(path=p.name, sha256=file_sha256(p)) for k, p in [('bam', bam), ('refs', refs)]},
                    sources=[dict(source_id='tumor', sample_id='sample', library_id='library', culture='culture-1',
                                  role='tumor', provenance=dict(caller='synthetic'), bam='bam'),
                             dict(source_id='normal', sample_id='normal', library_id='normal-library',
                                  culture='culture-2', role='normal', provenance=dict(caller='synthetic'),
                                  unavailable_reason='original normal reads unavailable')],
                    events=[dict(event_id='D--A', sources=['tumor', 'normal'], provenance=dict(caller='synthetic'),
                                 views=[dict(view_id='forward', references='refs', input=dict(
                                     reference_name='test', donor=asdict(s.donor), acceptor=asdict(s.acceptor), regions=[]))])])
    path = tmp_path / 'manifest.json'
    write_json(path, manifest)
    return path, manifest


def test_manifest_end_to_end_is_source_separated_and_resume_checks_outputs(tmp_path):
    manifest, _ = manifest_fixture(tmp_path)
    output = tmp_path / 'output'
    first = run_sv_rna_audit(manifest, output)
    assert len(first['runs']) == 2
    tumor, normal = first['runs']
    assert tumor['paths_with_event_linked_protein'] == 1
    assert normal['status'] == 'unassessed' and normal['retained_paths'] == 0
    snapshot = read_json(output / tumor['artifact'])
    assert snapshot['assessment']['source'] == 'tumor'
    assert snapshot['reconciliation']['hypotheses']
    assert first == run_sv_rna_audit(manifest, output, resume=True)
    with pytest.raises(ValueError, match='already exists'):
        run_sv_rna_audit(manifest, output)
    write_json(output / tumor['artifact'], {})
    with pytest.raises(ValueError, match='Cannot resume'):
        run_sv_rna_audit(manifest, output, resume=True)


def test_dense_inventory_prepares_one_library_for_all_events_and_views(tmp_path, monkeypatch):
    from isovar import rna_library, sv_rna_audit
    manifest_path, manifest = manifest_fixture(tmp_path)
    manifest['parameters'] = dict(dense_support=True, max_records=4, assemble=False)
    original_view = manifest['events'][0]['views'][0]
    manifest['events'][0]['views'].append(dict(deepcopy(original_view), view_id='second-budget', parameters=dict(max_records=6)))
    manifest['events'].append(dict(deepcopy(manifest['events'][0]), event_id='another-nomination'))
    write_json(manifest_path, manifest)
    prepared = []
    original = sv_rna_audit.prepare_rna_library

    def counted(*args, **kwargs):
        value = original(*args, **kwargs)
        prepared.append(value.directory)
        return value

    monkeypatch.setattr(sv_rna_audit, 'prepare_rna_library', counted)
    cache = tmp_path / 'library-cache'
    output = tmp_path / 'first'
    first = run_sv_rna_audit(manifest_path, output, library_cache_dir=cache)
    assert len(prepared) == 1
    assert len(first['runs']) == 8
    assert sum(row['status'] == 'unassessed' for row in first['runs']) == 4

    def no_rebuild(*args, **kwargs):
        raise AssertionError('An unchanged library must reuse its verified index')

    monkeypatch.setattr(rna_library, '_index_records', no_rebuild)
    second_output = tmp_path / 'second'
    second = run_sv_rna_audit(manifest_path, second_output, library_cache_dir=cache)
    assert first == second
    for row in first['runs']:
        assert read_json(output / row['artifact']) == read_json(second_output / row['artifact'])
    assert len(prepared) == 2 and prepared[0] == prepared[1]
    assert first == run_sv_rna_audit(manifest_path, output, library_cache_dir=cache, resume=True)
    assert len(prepared) == 2  # Resume needs no reconstruction index at all.


def test_manifest_verifies_inputs_before_creating_output(tmp_path):
    path, manifest = manifest_fixture(tmp_path)
    manifest['files']['bam']['sha256'] = '0' * 64
    write_json(path, manifest)
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='checksum mismatch'):
        run_sv_rna_audit(path, output)
    assert not output.exists()


def test_supplied_fusion_uses_existing_validator_and_partial_candidate(tmp_path):
    from tests.testing_helpers import fusion_input
    manifest_path, manifest = manifest_fixture(tmp_path)
    from tests.sid_data import restore_records
    data = fusion_input(restore_records(read_json(Path(__file__).parent / 'data/fusions/coding-corpus/BCR--ABL1.input.json.gz')))
    supplied = tmp_path / 'fusion.json'
    write_json(supplied, data)
    refs = tmp_path / 'supplied_refs.json'
    write_json(refs, data['references'])
    for key, path in [('supplied', supplied), ('supplied_refs', refs)]:
        manifest['files'][key] = dict(path=path.name, sha256=file_sha256(path))
    fusion = data['fusion']
    manifest['sources'][0]['sample_id'] = fusion['provenance']['sample_id']
    event = manifest['events'][0]
    event.update(event_id=fusion['event_id'], sources=['tumor'])
    view = event['views'][0]
    view.update(supplied_fusion='supplied', references='supplied_refs', input=dict(
        reference_name=fusion['reference_name'], donor=fusion['donor'], acceptor=fusion['acceptor'], regions=[]))
    write_json(manifest_path, manifest)
    output = tmp_path / 'out'
    report = run_sv_rna_audit(manifest_path, output)
    snapshot = read_json(output / report['runs'][0]['artifact'])
    assert snapshot['reconstruction']['schema'].startswith('isovar.fusion_rna.')
    assert snapshot['assessment']['paths'][0]['proteins']
    assert all(p['event_linked'] for p in snapshot['assessment']['paths'][0]['proteins'])


def test_reconciliation_is_order_independent_and_keeps_repeated_flanks_unresolved():
    assessment, hypotheses = comparison_fixture()
    window = assessment['paths'][0]['sequence']
    hypotheses[0]['sequence'] = window[:12] + hypotheses[0]['sequence']
    first = reconcile_sv_rna_hypotheses(assessment, hypotheses)
    second = reconcile_sv_rna_hypotheses(assessment, hypotheses[::-1])
    keyed = lambda result: {r['hypothesis']['hypothesis_id']: r for r in result['hypotheses']}
    assert keyed(first) == keyed(second)
    assert keyed(first)['varcode']['status'] == 'insufficient_RNA'


def test_manifest_rejects_ambiguous_identities_and_unknown_selections(tmp_path):
    path, manifest = manifest_fixture(tmp_path)
    with pytest.raises(ValueError, match='not in manifest'):
        run_sv_rna_audit(path, tmp_path / 'out', event_ids=['missing'])
    manifest['sources'].append(manifest['sources'][0])
    write_json(path, manifest)
    with pytest.raises(ValueError, match='Duplicate source'):
        run_sv_rna_audit(path, tmp_path / 'out')
    assert not (tmp_path / 'out').exists()


def test_exon_clip_link_requires_the_exon_alignments_own_clipped_bases():
    from isovar.sv_rna_assessment import aligned_exon_clip_contains
    record = dict(query_sequence='AACCGGTTGATCAGTA', query_aligned_interval=[0, 8])
    assert aligned_exon_clip_contains(record, 'TTGATCAG')
    assert not aligned_exon_clip_contains(record, 'AACCGGTT')
    assert not aligned_exon_clip_contains(dict(record, query_aligned_interval=[0, 16]), 'TTGATCAG')


def test_original_fastq_names_are_explicit_and_duplicate_segments_rejected(tmp_path):
    from isovar.sv_rna_audit import raw_fastq_reads
    path = tmp_path / 'original.fq'
    path.write_text('@SRR1.5.1\nACGT\n+\nIIII\n@SRR1.5.2\nTGCA\n+\nIIII\n')
    assert list(raw_fastq_reads(path, read_group='rg')) == [('rg', 'SRR1.5', 1, 'ACGT'), ('rg', 'SRR1.5', 2, 'TGCA')]
    path.write_text(path.read_text() * 2)
    with pytest.raises(ValueError, match='Duplicate'):
        list(raw_fastq_reads(path))


def test_installed_cli_contract_does_not_return_report_as_exit_status(tmp_path):
    from isovar.cli.commands import run
    manifest, _ = manifest_fixture(tmp_path)
    assert run(['sv-audit', '--manifest', str(manifest), '--output-dir', str(tmp_path / 'out')]) is None
    assert (tmp_path / 'out/report.json').exists()


def test_predicted_transcript_loss_is_retained_without_treating_no_rna_as_validation():
    assessment, hypotheses = comparison_fixture()
    hypotheses.append(dict(hypothesis_id='exon-loss', kind='varcode_prediction', source='Varcode', sequence=''))
    result = reconcile_sv_rna_hypotheses(assessment, hypotheses)
    row = next(r for r in result['hypotheses'] if r['hypothesis']['hypothesis_id'] == 'exon-loss')
    assert row['status'] == 'unassessed' and row['sequence_state'] == 'predicted_empty_transcript'
    assert row['hypothesis']['sequence'] == ''
    assert not any(r['status'] == 'contradicted_by_informative_evidence' for r in row['comparisons'])


def test_an_event_selection_keeps_the_complete_report(tmp_path):
    # `--resume --event-id X` used to replace a complete report with X's rows.
    manifest, data = manifest_fixture(tmp_path)
    output = tmp_path / 'output'
    run_sv_rna_audit(manifest, output)
    complete = (output / 'report.tsv').read_text()
    selected = run_sv_rna_audit(manifest, output, resume=True, event_ids=['D--A'])
    assert (output / 'report.tsv').read_text() == complete
    selection, = output.glob('report-events-*.tsv')
    assert read_json(selection.with_suffix('.json')) == selected
    assert selected['selected_event_ids'] == ['D--A']


@pytest.mark.parametrize('scope', ['manifest', 'view'])
def test_unknown_reconstruction_settings_fail_before_any_work(tmp_path, scope):
    manifest, data = manifest_fixture(tmp_path)
    holder = data if scope == 'manifest' else data['events'][0]['views'][0]
    holder['parameters'] = dict(max_reccords=5)
    write_json(manifest, data)
    with pytest.raises(ValueError, match='Unknown SV reconstruction setting in .*: max_reccords'):
        run_sv_rna_audit(manifest, tmp_path / 'output')
    assert not (tmp_path / 'output').exists()


@pytest.mark.parametrize("reverse", [False, True])
def test_frozen_junction_witnesses_are_local_and_require_one_placement(tmp_path, reverse):
    from isovar import ReadCollector, SVBudgetExceeded, SVSearchBudget, assess_sv_rna_junction
    from isovar.dna import reverse_complement_dna

    scenario = Scenario()
    ref = scenario.donor_ref
    seq = ref.sequence[80:120]
    positions = [(0, 20, 1080, 1100), (20, 40, 2000, 2020)]
    if reverse:
        seq = reverse_complement_dna(seq)
        positions = [(40-b, 40-a, lo, hi) for a, b, lo, hi in reversed(positions)]
    blocks = [dict(contig="1", strand="-" if reverse else "+", query_start=a, query_end=b,
                   reference_start=lo, reference_end=hi) for a, b, lo, hi in positions]
    path = dict(sequence=seq, blocks=blocks, path_id="p", junctions=[dict(query_interval=[20, 20])])
    result = dict(reference_name="test", event_id="alt", source="discovery", paths=[path],
                  donor=dict(contig="1", position=1100), acceptor=dict(contig="1", position=2000))
    original = deepcopy(result)
    seq = ref.sequence[80:120]
    exact = record("a", "1", 1080, "20M900N20M", seq)
    records = [exact, exact, record("a", "1", 1080, "20M900D20M", seq, group="b"),
               record("left", "1", 1080, "40M", seq, flag=65),
               record("left", "1", 1980, "40M", seq, flag=129),
               record("clip", "1", 1080, "20M20S", seq),
               record("fail", "1", 1080, "20M900N20M", seq, flag=512),
               record("decoy", "1", 1080, "20M900N20M", seq[:-1] + "N")]
    with pysam.AlignmentFile(write_bam(tmp_path / "target.bam", records)) as bam:
        def check(*, read_collector=None, **limits):
            return assess_sv_rna_junction(
                result, bam, [ref], source="second", path_id="p", junction_index=0,
                budget=SVSearchBudget(flank=1000, **limits), junction_flank=20, anchor_bases=10,
                read_collector=read_collector)
        # Under soft_clip_policy="none", the 20S clip witness is excluded.
        value_none = check(read_collector=ReadCollector(soft_clip_policy="none"))
        assert value_none["sequence_fragments"] == value_none["exon_linked_fragments"] == 3
        assert value_none["clipped_fragments"] == 0
        assert value_none["both_anchor_fragments"] == value_none["exact_placement_fragments"] == 2
        assert value_none["annotated_skip_fragments"] == 1  # D is not an observed splice.
        assert value_none["regional_annotated_splice_fragments"] == 2
        assert len(value_none["witnesses"]) == 4
        assert all(w["reverse_complement"] == reverse for w in value_none["witnesses"])
        # Default soft_clip_policy="rescue" admits the clean 20-bp biological clip witness
        # without turning it into a placed anchor.
        value_rescue = check()
        assert value_rescue["sequence_fragments"] == value_rescue["exon_linked_fragments"] == 4
        assert value_rescue["clipped_fragments"] == 1
        assert value_rescue["both_anchor_fragments"] == value_rescue["exact_placement_fragments"] == 2
        assert len(value_rescue["witnesses"]) == 5
        assert all(w["reverse_complement"] == reverse for w in value_rescue["witnesses"])
        with pytest.raises(SVBudgetExceeded, match="scanned_record_limit"):
            check(max_scanned_records=3)
        with pytest.raises(SVBudgetExceeded, match="query_base_limit"):
            check(max_query_bases=79)
        with pytest.raises(SVBudgetExceeded, match="read_group_limit"):
            check(max_read_groups=1)
        with pytest.raises(ValueError, match="Incomplete junction"):
            assess_sv_rna_junction(result, bam, [ref], source="second", path_id="p", junction_index=0,
                                   budget=SVSearchBudget(flank=1000), junction_flank=21)
    assert result == original


@pytest.mark.parametrize("reverse", [False, True])
def test_adaptive_junction_clips_require_one_screened_anchored_segment(tmp_path, reverse):
    from isovar import ReadCollector, SVSearchBudget, assess_sv_rna_junction
    from isovar.dna import reverse_complement_dna
    from isovar.read_end_inference import Adapter, ReadEndProfile

    scenario = Scenario()
    ref = scenario.donor_ref
    seq = ref.sequence[80:120]
    blocks = [(0, 20, "1", 1080, 1100, "+"), (20, 40, "1", 2000, 2020, "+")]
    if reverse:
        blocks = [(40-b, 40-a, c, lo, hi, "-") for a, b, c, lo, hi, _ in reversed(blocks)]
    path = dict(sequence=reverse_complement_dna(seq) if reverse else seq, blocks=blocks,
                path_id="p", junctions=[dict(query_interval=[20, 20])])
    result = dict(reference_name="test", event_id="alt", source="discovery", paths=[path],
                  search_status="unassessed")
    original = deepcopy(result)

    def clipped(name, **kwargs):
        return record(name, "1", 1080, "20M20S", seq, **kwargs)

    good = clipped("good", flag=65, mapq=255)
    good.set_tag("SA", "2,999,+,20S20M,60,0;")
    good.query_qualities = [2] + [20] * 38 + [2]  # low outside the selected interval
    low = clipped("low")
    low.query_qualities = [30] * 29 + [19] + [30] * 10
    multi = clipped("multi")
    multi.set_tag("NH", 2)
    rows = [
        good, good, record("good", "1", 2000, "20S20M", seq, flag=129),
        clipped("good", group="b"), low, multi, clipped("missing", qualities=False),
        clipped("two"), record("two", "1", 2000, "20S20M", seq, flag=2048),
        record("wrong", "1", 1081, "20M20S", seq),
        record("entire", "1", 1095, "5M40S", "CTAGC" + seq),
        record("mates", "1", 1080, "20M", seq[:20], flag=65),
        record("mates", "1", 2000, "20M", seq[20:], flag=129),
    ]
    with pysam.AlignmentFile(write_bam(tmp_path / "clips.bam", rows)) as bam:
        def check(models=(scenario.acceptor_ref,), interval=(2, 37), **kwargs):
            return assess_sv_rna_junction(
                result, bam, models, source="other", path_id="p", junction_index=0,
                budget=SVSearchBudget(flank=10), anchor_bases=10, query_interval=interval,
                read_collector=ReadCollector(soft_clip_policy="all",
                                             use_reads_without_base_qualities=True, **kwargs))

        value = check()
        assert value["regions"] == [("1", 1090, 1110), ("1", 1990, 2010)]
        assert value["path_search_status"] == "unassessed" and not value["remote_placements_assessed"]
        assert value["sequence_fragments"] == value["clipped_fragments"] == 8
        assert value["quality_clipped_fragments"] == 6
        assert value["compatible_clip_fragments"] == 2
        assert value["exact_placement_fragments"] == value["both_anchor_fragments"] == 0
        witnesses = value["witnesses"]
        assert len(witnesses) == 10
        assert {w["query_name"] for w in witnesses if w["compatible_clip"]} == {"good"}
        assert {w["query_name"] for w in witnesses if w["ambiguous_placement"]} == {"two", "multi"}
        first, = [w for w in witnesses if w["has_sa_tag"]]
        assert first["soft_clipped_bases"] == (18 if reverse else 17)
        assert first["min_base_quality"] == 20 and first["reverse_complement"] == reverse
        assert first["right_anchor"] == reverse and first["left_anchor"] != reverse
        assert check([])["compatible_clip_fragments"] is None
        competing = check([ref])
        assert competing["reference_match_ids"] == [ref.transcript_id]
        assert competing["compatible_clip_fragments"] == 0
        with pytest.raises(ValueError, match="Incomplete junction"):
            check(interval=(11, 38))

        # An adapter on the clipped side cannot validate even an exact, high-Q match.
        profile = ReadEndProfile("test", "1", (Adapter("test", seq[20:]),))
        screened = check(read_end_profile=profile)
        assert not any(w["compatible_clip"] for w in screened["witnesses"] if w["has_sa_tag"])
        trimmed = check(read_end_profile=profile, trim_adapters=True)
        assert not any(w["has_sa_tag"] for w in trimmed["witnesses"])
    assert result == original
