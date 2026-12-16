"""RNA-source adapters retain uncertain outcomes and source-scoped evidence."""

from copy import deepcopy
from dataclasses import replace
import gzip
from hashlib import sha256
import json

from orfdata import Proteome, ReferenceContext
import pytest

from isovar import (
    candidates_from_result,
    export_sv_rna_orfs,
    from_rna_result,
    reconstruct_fusion,
    to_proteome,
)
from isovar.cli import commands
from tests.test_fusion import example
from tests.test_proteome_adapter import exported, records_of, REFERENCE
from tests.test_sv_rna_orf_export import reconstruction
from tests.test_variant_rna_orfs import assess, noncoding_rna as noncoding_rna


SV_REFERENCE = ReferenceContext(9606, 'human', 'synthetic', 'test', '1')
FUSION_REFERENCE = ReferenceContext(9606, 'human', 'test', 'test annotation', '1')


def test_sv_native_and_offline_keep_all_placements_and_zero_support(tmp_path):
    result = reconstruction()
    other = deepcopy(result['paths'][0])
    other['path_id'] = 'unsupported'
    other['exploratory_orfs']['candidates'][0]['full_interval_support']['witnesses'] = []
    result['paths'].append(other)
    before = deepcopy(result)
    export = export_sv_rna_orfs(result)
    native = from_rna_result(result, reference=SV_REFERENCE)
    offline = from_rna_result(json.loads(json.dumps(result)), reference=SV_REFERENCE)
    assert native.identity == offline.identity and result == before
    compact = from_rna_result(export, reference=SV_REFERENCE)
    assert [p.accession for p in native] == [p.accession for p in compact]
    assert native.identity == candidates_from_result(result).to_proteome(reference=SV_REFERENCE).identity
    assert len(native) == 2
    assert {p.sequence for p in native} == {'MKMK'}
    assert all(p.producer.origin == 'sv_orf' for p in native)
    assert all(p.producer.start_complete is None and p.producer.stop_complete is True for p in native)
    assert all(not p.evidence and p.producer.tool_version is None for p in native)
    hypotheses = records_of(native, 'hypothesis')
    assert {h.payload['origin']['path_id']: h.payload['rna_support']['fragments'] for h in hypotheses} == {
        'path1': 1, 'unsupported': 0}
    linked = {link.target for link in native.links if link.relation == 'supports_rna_sequence'}
    assert {h.key for h in hypotheses} <= linked
    path = tmp_path / 'rna.proteome.json.gz'
    native.save(path)
    assert Proteome.load(path).identity == native.identity


def test_old_sv_export_keeps_unknown_placement_support_unlinked():
    result = reconstruction()
    other = deepcopy(result['paths'][0])
    other['path_id'] = 'second'
    result['paths'].append(other)
    export = export_sv_rna_orfs(result)
    for occurrence in export['candidates'][0]['occurrences']:
        del occurrence['rna_support']
    proteome = from_rna_result(export, reference=SV_REFERENCE)
    hypotheses = records_of(proteome, 'hypothesis')
    assert len(hypotheses) == 2
    assert all(h.payload['rna_support']['evidence_set_id'] is None for h in hypotheses)
    assert not any(link.target in {h.key for h in hypotheses} and link.relation == 'supports_rna_sequence'
                   for link in proteome.links)
    assert len(proteome) == 2


def test_zero_candidate_limited_sv_result_retains_the_event():
    result = reconstruction()
    result['paths'] = []
    result['limitations'] = ['max_paths']
    proteome = from_rna_result(result, reference=SV_REFERENCE)
    assert not len(proteome)
    event, = records_of(proteome, 'event')
    assert event.schema_version == 'rna_candidates'
    assert event.status == 'limited' and event.complete is None
    assert event.payload['limitations'] == ('max_paths',)
    assert records_of(proteome, 'unresolved')


def test_sv_source_alternatives_and_equal_sequences_do_not_collapse():
    first = reconstruction()
    second = deepcopy(first)
    second['source'] = 'different-library'
    a = from_rna_result(first, reference=SV_REFERENCE)
    b = from_rna_result(second, reference=SV_REFERENCE)
    joint = a.merge(b)
    assert len(joint) == 2
    assert len(joint.by_sequence()['MKMK']) == 2
    assert {p.producer.run_id for p in joint} == {'source', 'different-library'}
    assert a.merge(a).identity == a.identity


def test_fusion_partial_and_unresolved_outcomes_keep_their_provenance(tmp_path):
    fusion, refs, reads = example(partial=1)
    result = reconstruct_fusion(fusion, refs, reads)
    before = deepcopy(result)
    proteome = from_rna_result(result, reference=FUSION_REFERENCE)
    protein, = proteome
    assert protein.sequence == result['paths'][0]['translations'][0]['amino_acids']
    assert protein.producer.start_complete is False
    assert protein.producer.stop_complete is True
    assert protein.producer.origin == 'fusion' and not protein.evidence
    assert set(protein.producer.transcript_ids) == {'donor.1', 'acceptor.1'}
    assert proteome.identity == candidates_from_result(result).to_proteome(reference=FUSION_REFERENCE).identity
    hypothesis, = records_of(proteome, 'hypothesis')
    assert hypothesis.payload['coding_support']['total_fusion_support'] == result['evidence']['support']
    assert result == before
    path = tmp_path / 'fusion.json.gz'
    proteome.save(path)
    assert Proteome.load(path).identity == proteome.identity
    unresolved = reconstruct_fusion(fusion, (), reads)
    empty = from_rna_result(unresolved, reference=FUSION_REFERENCE)
    assert not len(empty)
    assert records_of(empty, 'event')[0].status == 'zero_product'
    assert records_of(empty, 'unresolved')[0].payload['status'] == 'unresolved'


def test_variant_orf_native_snapshot_keeps_models_support_and_counterfactual(noncoding_rna, tmp_path):
    _, model, observations = noncoding_rna
    variant, evidence = observations(split=True)
    result = assess(variant, evidence, [model])
    before = deepcopy(result)
    proteome = from_rna_result(result, reference=model.context)
    assert len(proteome) == len(result['protein_candidates'])
    assert [p.sequence for p in proteome] == [r['protein_sequence'] for r in result['protein_candidates']]
    assert all(p.producer.origin == 'nc_orf' and not p.evidence for p in proteome)
    rows = records_of(proteome, 'hypothesis')
    assert {r.payload['candidate_id'] for r in rows} == {
        r['candidate_id'] for r in result['protein_candidates']}
    assert all(r.payload['counterfactual_protein'] is not None for r in rows)
    assert proteome.identity == candidates_from_result(result).to_proteome(reference=model.context).identity
    assert from_rna_result(json.loads(json.dumps(result)), reference=model.context).identity == proteome.identity
    assert len(records_of(proteome, 'evidence')) == len(result['evidence_sets'])
    assert result == before
    path = tmp_path / 'nc.proteome.json.gz'
    proteome.save(path)
    assert Proteome.load(path).identity == proteome.identity
    with pytest.raises(ValueError, match='reference context'):
        from_rna_result(result, reference=replace(model.context, annotation_version='another'))


def test_unresolved_ncorf_retains_rna_and_model_outcomes(noncoding_rna):
    _, model, observations = noncoding_rna
    variant, evidence = observations(index=15, alt='C')
    result = assess(variant, evidence, [model])
    proteome = from_rna_result(result, reference=model.context)
    assert not len(proteome)
    assert records_of(proteome, 'unresolved')[0].payload['reason'] == 'reference_start_affected'


def test_dispatch_rejects_unknown_schema_build_and_corrupt_translation():
    assert from_rna_result(exported(), reference=REFERENCE)
    with pytest.raises(ValueError, match="Unsupported.*'not-isovar'.*isovar.fusion_rna.v3.*isovar.protein_hypotheses.v2"):
        from_rna_result({'schema': 'not-isovar'}, reference=REFERENCE)
    with pytest.raises(ValueError, match='conflicts'):
        from_rna_result(reconstruction(), reference=REFERENCE)
    export = export_sv_rna_orfs(reconstruction())
    export['candidates'][0]['amino_acids'] = 'MMMM'
    with pytest.raises(ValueError, match='translation disagree'):
        from_rna_result(export, reference=SV_REFERENCE)


def test_native_sv_keeps_annotated_frame_products_and_original_paths(tmp_path):
    from tests.test_sv_rna import Scenario, write_bam

    scenario = Scenario()
    result = scenario.run(write_bam(tmp_path / 'rna.bam', scenario.reads()))
    reference = ReferenceContext(9606, 'human', 'test', 'synthetic', '1')
    proteome = from_rna_result(result, reference=reference)
    expected = [t['amino_acids'] for p in result['paths'] for t in p['translations']]
    assert expected
    assert [p.sequence for p in proteome if p.producer.origin == 'sv_translation'] == expected
    assert any(p.producer.origin == 'sv_orf' for p in proteome)
    assert proteome.identity == candidates_from_result(result).to_proteome(reference=reference).identity
    recorded_paths = {
        h.payload['origin']['path_id']
        for h in records_of(proteome, 'hypothesis')
        if h.payload['origin'].get('sv_mode') == 'annotated_frame'
    }
    assert recorded_paths == {p['path_id'] for p in result['paths'] if p['translations']}
    assert from_rna_result(json.loads(json.dumps(result)), reference=reference).identity == proteome.identity


def test_cli_combines_validated_sources_and_keeps_empty_results(tmp_path):
    reference = tmp_path / 'reference.json'
    reference.write_text(json.dumps(SV_REFERENCE.to_dict()))
    paths, expected = [], None
    for source in ['library-A', 'library-B']:
        raw = reconstruction()
        raw['source'] = source
        value = export_sv_rna_orfs(raw)
        path = tmp_path / (source + '.json.gz')
        path.write_bytes(gzip.compress(json.dumps(value).encode()))
        paths.append(str(path))
        converted = from_rna_result(value, reference=SV_REFERENCE)
        expected = converted if expected is None else expected.merge(converted)
    output, fasta = tmp_path / 'combined.json.gz', tmp_path / 'combined.fasta'
    commands.run(['proteome', '--input', paths[0], '--input', paths[1],
                  '--reference-context', str(reference), '--output', str(output), '--fasta', str(fasta)])
    assert Proteome.load(output).identity == expected.identity
    assert fasta.read_text().count('>') == 2
    empty = export_sv_rna_orfs(dict(reconstruction(), paths=[]))
    empty_path = tmp_path / 'empty.json'
    empty_path.write_text(json.dumps(empty))
    commands.run(['proteome', '--input', str(empty_path), '--reference-context', str(reference),
                  '--output', str(output), '--fasta', str(fasta)])
    restored = Proteome.load(output)
    assert len(restored) == 0 and records_of(restored, 'event')
    assert fasta.read_text() == ''


def test_cli_rejects_collisions_and_reference_mismatch_before_writing(tmp_path, capsys):
    input_path = tmp_path / 'input.json'
    input_path.write_text(json.dumps(export_sv_rna_orfs(reconstruction())))
    reference = tmp_path / 'reference.json'
    reference.write_text(json.dumps(REFERENCE.to_dict()))
    before = input_path.read_bytes()
    with pytest.raises(SystemExit):
        commands.run(['proteome', '--input', str(input_path), '--reference-context', str(reference),
                      '--output', str(input_path)])
    assert 'distinct' in capsys.readouterr().err
    assert input_path.read_bytes() == before
    output = tmp_path / 'output.json.gz'
    with pytest.raises(SystemExit):
        commands.run(['proteome', '--input', str(input_path), '--reference-context', str(reference),
                      '--output', str(output)])
    assert 'conflicts' in capsys.readouterr().err and not output.exists()


def test_fusion_evidence_cannot_be_relabelled_or_inflated():
    result = reconstruct_fusion(*example())
    result['sample_id'] = 'different'
    with pytest.raises(ValueError, match='evidence scope'):
        from_rna_result(result, reference=FUSION_REFERENCE)
    result['provenance']['sample_id'] = 'different'
    with pytest.raises(ValueError, match='evidence scope'):
        from_rna_result(result, reference=FUSION_REFERENCE)
    result = reconstruct_fusion(*example())
    result['evidence']['support']['fragments'] += 1
    with pytest.raises(ValueError, match='support disagrees'):
        from_rna_result(result, reference=FUSION_REFERENCE)


def test_sv_occurrence_support_must_be_part_of_the_union():
    from isovar.rna_evidence import evidence_set

    export = export_sv_rna_orfs(reconstruction())
    candidate = export['candidates'][0]
    candidate['occurrences'][0]['rna_support'].update(evidence_set(['sample', 'source'], [('rg', 'unrelated', 0)]))
    with pytest.raises(ValueError, match='outside the candidate union'):
        from_rna_result(export, reference=SV_REFERENCE)


def test_native_sv_unknown_cell_labels_remain_unknown_and_conflicts_fail():
    from isovar.cell_umi import missing_label_row

    result = reconstruction()
    row = missing_label_row(result['observations']['full']['identity'])
    result['cell_umi_evidence']['reads'] = [row]
    proteome = from_rna_result(result, reference=SV_REFERENCE)
    hypothesis, = records_of(proteome, 'hypothesis')
    union = hypothesis.payload['coding_support']['candidate_union_support']
    assert union['unknown_library_reads'] == 1
    assert union['umis_complete'] is False
    row['scope'] = {'sample_id': 'other', 'source': 'source'}
    with pytest.raises(ValueError, match='cell/UMI evidence scope'):
        from_rna_result(result, reference=SV_REFERENCE)


def test_candidate_union_cannot_masquerade_as_measured_occurrence_support():
    export = export_sv_rna_orfs(reconstruction())
    candidate = export['candidates'][0]
    candidate['occurrences'][0]['rna_support'] = deepcopy(candidate['rna_support'])
    with pytest.raises(ValueError, match='measured for that occurrence'):
        from_rna_result(export, reference=SV_REFERENCE)


def test_cli_merge_conflict_says_to_use_a_distinct_source(tmp_path, capsys):
    reference = tmp_path / 'reference.json'
    reference.write_text(json.dumps(dict(taxon_id=9606, species='human', genome_build='GRCh38',
                                         annotation_name='Ensembl', annotation_version=REFERENCE.annotation_version)))
    first = tmp_path / 'first.json'
    export = exported()
    first.write_text(json.dumps(export))
    # The same sample and source, with different content for an evidence set.
    key = next(iter(export['evidence_sets']))
    export['evidence_sets'][key]['reprocessed'] = True
    second = tmp_path / 'second.json'
    second.write_text(json.dumps(export))
    args = ['proteome', '--input', str(first), '--input', str(second), '--reference-context', str(reference),
            '--output', str(tmp_path / 'out.json.gz')]
    with pytest.raises(SystemExit):
        commands.run(args)
    assert 'distinct --source' in capsys.readouterr().err


def test_viral_sequences_adapt_to_proteome_with_host_and_viral_provenance(tmp_path):
    import gzip as gzip_mod
    from hashlib import md5
    from pathlib import Path
    import pysam
    from tests.test_viral_sequences import read as viral_read, reconstruct as viral_reconstruct

    text = gzip_mod.decompress((Path(__file__).parent / 'data/viral/hpv16-GDC.fa.gz').read_bytes()).decode()
    dna = ''.join(text.splitlines()[1:])
    sequences = {'HPV16': dna, 'host': 'ACGT' * 250}
    fasta = tmp_path / 'reference.fa'
    fasta.write_text(''.join('>%s\n%s\n' % row for row in sequences.items()))
    header = pysam.AlignmentHeader.from_dict(dict(
        SQ=[dict(SN=name, LN=len(seq), M5=md5(seq.encode()).hexdigest()) for name, seq in sequences.items()],
        RG=[dict(ID='a', SM='sample')],
    ))
    hpv_inputs = (sequences, fasta, header)
    observed = dna[538:882]
    result = viral_reconstruct(
        tmp_path,
        hpv_inputs,
        [viral_read(hpv_inputs, 'observed-E7', 'HPV16', 538, sequence=observed, length=344)],
        contigs=['HPV16'],
    )
    before = deepcopy(result)
    host_ref = ReferenceContext(9606, 'human', 'GRCh38', 'Ensembl', '115')
    proteome = from_rna_result(result, reference=host_ref)
    assert result == before
    assert len(proteome) == sum(len(row['coding']) for row in result['sequences'])
    assert len(proteome) >= 1
    assert all(p.producer.origin == 'viral' for p in proteome)
    assert all(p.producer.host_taxon_ids == (9606,) for p in proteome)
    assert all(p.producer.host_source == 'isovar_rna_alignment' for p in proteome)
    assert any(len(p.sequence) == 98 and p.producer.start_complete and p.producer.stop_complete for p in proteome)
    assert to_proteome(result, reference=host_ref).identity == proteome.identity
    offline = from_rna_result(json.loads(json.dumps(result)), reference=host_ref)
    assert offline.identity == proteome.identity
    out_path = tmp_path / 'viral.proteome.json.gz'
    proteome.save(out_path)
    assert Proteome.load(out_path).identity == proteome.identity

    # Tampered coding sequence or translation fails validation
    bad = deepcopy(result)
    bad['sequences'][0]['coding'][0]['amino_acids'] = 'MMMM'
    with pytest.raises(ValueError, match='disagree'):
        from_rna_result(bad, reference=host_ref)

    # Declared assembly mismatch fails validation
    wrong_build = deepcopy(result)
    wrong_build['reference']['assembly'] = 'GRCh37'
    with pytest.raises(ValueError, match='conflicts'):
        from_rna_result(wrong_build, reference=host_ref)


def test_antigen_isoforms_adapt_to_proteome_and_merge_in_cli(tmp_path):
    from tests.test_antigen_isoforms import reconstruct as isoform_reconstruct, target_models
    from tests.test_sv_rna import aligned

    targets, paths = target_models('+')
    reads = aligned('full1', targets[0].reference.sequence, paths[0])
    full_dir = tmp_path / 'full'
    full_dir.mkdir()
    result = isoform_reconstruct(full_dir, reads, targets)
    before = deepcopy(result)
    iso_ref = ReferenceContext(9606, 'human', 'test', 'test', '1')
    proteome = from_rna_result(result, reference=iso_ref)
    assert result == before
    expected_coding = sum(len(r['coding']) for r in result['isoforms'] + result['partial_sequences'])
    assert len(proteome) == expected_coding
    assert all(p.producer.origin == 'antigen_isoform' for p in proteome)
    assert all(p.producer.gene_names == ('CTA',) for p in proteome)
    assert all(p.producer.gene_ids == ('G',) for p in proteome)
    assert records_of(proteome, 'hypothesis')
    assert proteome.identity == candidates_from_result(result).to_proteome(reference=iso_ref).identity
    assert to_proteome(result, reference=iso_ref).identity == proteome.identity
    assert from_rna_result(json.loads(json.dumps(result)), reference=iso_ref).identity == proteome.identity

    # Partial-only reads preserve partial coding products and partial-sequence origin
    partial_reads = aligned('partial1', targets[0].reference.sequence[:120], paths[0][:120])
    partial_dir = tmp_path / 'partial'
    partial_dir.mkdir()
    partial_result = isoform_reconstruct(partial_dir, partial_reads, targets)
    partial_proteome = from_rna_result(partial_result, reference=iso_ref)
    assert any(h.payload['origin']['is_partial_sequence'] for h in records_of(partial_proteome, 'hypothesis'))
    assert any(p.producer.stop_complete is False for p in partial_proteome)

    # Merge antigen_isoform + fusion via to_proteome([...]) and CLI
    fusion, refs, fusion_reads = example(partial=1)
    fusion_result = reconstruct_fusion(fusion, refs, fusion_reads)
    merged = to_proteome([result, fusion_result], reference=iso_ref)
    assert {p.producer.origin for p in merged} == {'antigen_isoform', 'fusion'}

    ref_json = tmp_path / 'ref.json'
    ref_json.write_text(json.dumps(iso_ref.to_dict()))
    iso_json = tmp_path / 'isoforms.json'
    iso_json.write_text(json.dumps(result))
    fus_json = tmp_path / 'fusion.json'
    fus_json.write_text(json.dumps(fusion_result))
    cli_out = tmp_path / 'combined.proteome.json.gz'
    commands.run([
        'rna-proteome',
        '--input', str(iso_json),
        '--input', str(fus_json),
        '--reference-context', str(ref_json),
        '--output', str(cli_out),
    ])
    assert Proteome.load(cli_out).identity == merged.identity

    # Corrupt translation and mismatched reference build fail
    bad = deepcopy(result)
    bad['isoforms'][0]['coding'][0]['amino_acids'] = 'MMMM'
    with pytest.raises(ValueError, match='disagree'):
        from_rna_result(bad, reference=iso_ref)
    with pytest.raises(ValueError, match='conflicts'):
        from_rna_result(result, reference=REFERENCE)
