"""The cohort runner reuses library reconstruction and preserves failed calls."""

import csv
import gzip
import json
from pathlib import Path
import sqlite3

import pytest
import pysam

from isovar.cohort import _literal, _reference_declaration, run_cohort, run_small_variant_source
from pyensembl import EnsemblRelease
from isovar.sv_rna_audit import file_sha256, write_json

from .testing_helpers import data_path


@pytest.mark.parametrize('contig,start,ref,alt,category', [
    ('6', 26055824, 'ACCTTGGGCTTAGCGG', 'A', 'In-frame indel'),
    ('1', 151242178, 'AG', 'A', 'Frameshift'),
    ('2', 209694768, 'CCTGGGCTACTGTGTGTTCAATA', 'C', 'Frameshift'),
])
def test_dna_categories_are_available_without_rna_support(tmp_path, contig, start, ref, alt, category):
    from isovar.cli.isovar_evidence_report import collect
    from isovar.effect_prediction import variant_effect_summary
    from isovar.read_collector import ReadCollector
    from isovar.protein_sequence_creator import ProteinSequenceCreator

    bam = tmp_path / 'empty.bam'
    with pysam.AlignmentFile(bam, 'wb', header={'SQ': [{'SN': contig, 'LN': 300000000}]}):
        pass
    pysam.index(str(bam))
    calls = tmp_path / 'calls.json'
    nomination = dict(contig=contig, start=start, ref=ref, alt=alt)
    write_json(calls, [nomination])
    output = tmp_path / 'result'
    receipt = run_small_variant_source(dict(variants='calls', ensembl_release=87),
        dict(sample_id='Sid', source_id='empty', bam='bam'), dict(calls=calls, bam=bam), output)
    with gzip.open(output / receipt['results'], 'rt') as stream:
        row, = [json.loads(line) for line in stream]
    assert row['status'] == 'assessed'
    assert row['category'] == category
    variant = _literal(nomination, EnsemblRelease.cached(87))
    assert row['annotation'] == variant_effect_summary(variant, variant.effects())
    assert row['protein_hypotheses']['events'][0]['protein_hypotheses'] == []
    with pysam.AlignmentFile(bam) as alignment:
        _, annotations, _ = collect([variant], alignment, ReadCollector(), ProteinSequenceCreator(),
                                    sample_id='Sid', source='empty')
    assert annotations[variant.short_description]['category'] == category


@pytest.mark.parametrize('source_contig', ['M', 'MT', 'chrM', 'chrMT'])
def test_mitochondrial_nomination_uses_annotation_alias_and_preserves_source(source_contig):
    variant = _literal(dict(contig=source_contig, start=12994, ref='G', alt='A'), EnsemblRelease.cached(87))
    assert variant.contig == 'MT'
    assert variant.original_contig == source_contig
    assert variant.effects().top_priority_effect().gene_name == 'MT-ND5'


@pytest.mark.parametrize('source_contig,release,expected', [
    ('chr1', 87, '1'), ('chrUn_KI270442v1', 87, 'KI270442.1'),
    ('chrUn_gl000216', 75, 'GL000216.1'), ('GL000216.2', 75, 'GL000216.2'),
    ('chrUn_unrecognized', 87, 'chrUn_unrecognized')])
def test_contig_conversion_preserves_accession_versions_and_unknown_names(source_contig, release, expected):
    variant = _literal(dict(contig=source_contig, start=100, ref='A', alt='C'), EnsemblRelease(release))
    assert variant.contig == expected
    assert variant.original_contig == source_contig


def test_reference_declaration_recognizes_alias_but_rejects_different_build():
    genome = EnsemblRelease.cached(87)
    matched = _reference_declaration({'reference_name': 'hg38'}, genome)
    assert matched['status'] == 'assembly_declaration_matches'
    assert matched['sequence_equivalence'] == 'not_established_by_assembly_name'
    with pytest.raises(ValueError, match='does not perform liftover'):
        _reference_declaration({'provenance': {'assembly': 'GRCh37'}}, genome)


def test_real_rna_resume_export_and_changed_inputs(tmp_path, monkeypatch):
    connections = []
    connect = sqlite3.connect

    def tracked_connect(database, *args, **kwargs):
        connection = connect(database, *args, **kwargs)
        if Path(database).name == 'checkpoint.sqlite':
            # Retain a strong reference: cleanup must not depend on Python's
            # implementation or the timing of cyclic garbage collection.
            connections.append(connection)
        return connection

    monkeypatch.setattr(sqlite3, 'connect', tracked_connect)

    def assert_closed(count):
        assert len(connections) == count
        for connection in connections:
            with pytest.raises(sqlite3.ProgrammingError, match='closed'):
                connection.execute('SELECT 1')
        assert not list(output.glob('checkpoint.sqlite-*'))

    bam = Path(data_path('data/colo829_whole_run/SRR8615617.all_sites.grch38.bam'))
    calls = tmp_path / 'calls.json'
    write_json(calls, [dict(contig='14', start=92811641, ref='GAGA', alt='G'),
                       dict(contig='not_a_contig', start=100, ref='A', alt='G')])
    task = dict(variants='calls', ensembl_release=87,
                protein_settings=dict(protein_sequence_length=33, protein_sequence_preference='support'))
    source = dict(sample_id='COLO829', source_id='original', bam='bam')
    files = dict(calls=calls, bam=bam)
    output = tmp_path / 'result'
    receipt = run_small_variant_source(task, source, files, output)
    assert_closed(1)
    assert receipt['status'] == 'completed_with_errors'
    assert receipt['errors'] == 0
    assert receipt['unresolved_chromosomes'] == 1
    with gzip.open(output / receipt['results'], 'rt') as stream:
        good, bad = [json.loads(line) for line in stream]
    assert good['gene_names'] == ['GOLGA5']
    proteins = good['protein_hypotheses']['events'][0]['protein_hypotheses']
    assert proteins and proteins[0]['amino_acids']
    comparison = proteins[0]['translations'][0]['reference_comparison']
    assert comparison['focal_amino_acid_change']
    assert bad['status'] == 'unresolved_chromosome'
    assert bad['contig_resolution']['status'] == 'missing'
    assert 'protein_hypotheses' not in bad
    prior = file_sha256(output / 'variants.jsonl.gz')
    again = run_small_variant_source(task, source, files, output, resume=True)
    assert_closed(2)
    assert again['identity_key'] == receipt['identity_key']
    assert prior == file_sha256(output / 'variants.jsonl.gz')
    with pytest.raises(ValueError, match='Checkpoint exists'):
        run_small_variant_source(task, source, files, output)
    write_json(calls, [dict(contig='14', start=92811641, ref='GAGA', alt='G')])
    with pytest.raises(ValueError, match='Resume inputs'):
        run_small_variant_source(task, source, files, output, resume=True)
    assert_closed(3)


def test_source_selection_does_not_require_other_library_inputs(tmp_path):
    earlier = tmp_path / 'assessment.json'
    write_json(earlier, {'scope': 'original assessment'})
    manifest = dict(schema='isovar.cohort_manifest.v1', samples=[{'sample_id': 'sample'}],
        files={'earlier': dict(path=str(earlier), sha256=file_sha256(earlier)),
               'pending-bam': dict(path='not-downloaded.bam', sha256='0' * 64),
               'calls': dict(path='not-downloaded.json', sha256='0' * 64)},
        sources=[dict(source_id=name, sample_id='sample', library_id=name,
                      scope='declared input scope', provenance={'accession': name},
                      **({'bam': 'pending-bam'} if name == 'pending' else {}))
                 for name in ['earlier', 'pending']],
        prior_assessments=[dict(id='prior', source_id='earlier', sample_id='sample', input='earlier')],
        small_variants=[dict(source_id='pending', variants='calls', ensembl_release=87)])
    path = tmp_path / 'manifest.json'
    write_json(path, manifest)
    assert run_cohort(path, tmp_path / 'out', source_ids=['earlier'], render=False) == []
    table, = (tmp_path / 'out').glob('cohort-*.tsv')
    with table.open() as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert row["source_id"] == "earlier" and row["status"] == "recorded"
    assert row["result"] == "prior_assessments/prior/result.json.gz"
    with pytest.raises(ValueError, match='Requested source'):
        run_cohort(path, tmp_path / 'out', source_ids=['unknown'], render=False)
    earlier.write_text('{}')
    with pytest.raises(ValueError, match='checksum mismatch'):
        run_cohort(path, tmp_path / 'out', source_ids=['earlier'], render=False)


def test_report_sample_id_cannot_escape_output_directory(tmp_path):
    path = tmp_path / 'manifest.json'
    write_json(path, dict(schema='isovar.cohort_manifest.v1', samples=[{'sample_id': '../outside'}],
                         sources=[], files={}))
    with pytest.raises(ValueError, match='Sample IDs'):
        run_cohort(path, tmp_path / 'out', render_only=True)


@pytest.mark.parametrize('family', ['sv_audits', 'fusions', 'viral', 'isoforms', 'prior_assessments'])
@pytest.mark.parametrize('render', [False, True])
def test_unavailable_additional_source_does_not_require_missing_inputs(tmp_path, family, render):
    manifest = dict(schema='isovar.cohort_manifest.v1', samples=[{'sample_id': 'sample'}],
        files={}, sources=[dict(source_id='missing', sample_id='sample', library_id='library',
                               scope='Original RNA', provenance={'accession': 'missing'},
                               unavailable_reason='Source server did not provide the file')])
    manifest[family] = [dict(id='task', source_id='missing', sample_id='sample', input='not-present')]
    path = tmp_path / 'manifest.json'
    write_json(path, manifest)
    paths = run_cohort(path, tmp_path / 'out', render=render)
    assert len(paths) == int(render)
    if render:
        assert paths[0].exists()
    entry = json.loads((tmp_path / 'out/cohort.json').read_text())['additional'][0]
    assert entry['status'] == 'unavailable'
    assert entry['reason'] == manifest['sources'][0]['unavailable_reason']
    manifest[family][0]['sample_id'] = 'another-sample'
    write_json(path, manifest)
    with pytest.raises(ValueError, match='different samples'):
        run_cohort(path, tmp_path / 'out', render=False)


def test_cohort_and_evidence_report_record_effective_assembly_route(tmp_path):
    """#940: distinguish configured overlap assembly, disabled assembly, high-depth override, and unassessed branches."""
    import pysam
    from varcode import Variant

    from isovar import ProteinSequenceCreator, ReadCollector, resolve_assembly_route
    from isovar.cli.isovar_evidence_report import collect

    # Unit matrix for resolve_assembly_route
    assert resolve_assembly_route(0, variant_sequence_assembly=True, assessed=False) == ("configured", "not_assessed")
    assert resolve_assembly_route(10, variant_sequence_assembly=False, assessed=True) == (
        "configured", "direct_read_contexts_disabled"
    )
    assert resolve_assembly_route(10, variant_sequence_assembly=True, max_alt_observations_for_overlap_assembly=5, assessed=True) == (
        "read_contexts", "direct_read_contexts_high_depth"
    )
    assert resolve_assembly_route(10, variant_sequence_assembly=True, max_alt_observations_for_overlap_assembly=750, assessed=True) == (
        "configured", "overlap_assembly"
    )

    # Real-read COLO829 regression matching #940
    bam = Path(data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam"))
    calls = tmp_path / "calls.json"
    write_json(calls, [dict(contig="14", start=92811641, ref="GAGA", alt="G")])
    source = dict(sample_id="COLO829", source_id="original", bam="bam")
    files = dict(calls=calls, bam=bam)

    # 1. Disabled overlap assembly + nc_orf_catalog='none'
    disabled_task = dict(
        variants="calls",
        ensembl_release=87,
        nc_orf_catalog="none",
        protein_settings=dict(
            protein_sequence_length=33,
            protein_sequence_preference="support",
            variant_sequence_assembly=False,
        ),
    )
    out_disabled = tmp_path / "disabled"
    receipt = run_small_variant_source(disabled_task, source, files, out_disabled)
    assert receipt["status"] == "completed"
    with gzip.open(out_disabled / receipt["results"], "rt") as stream:
        (row_disabled,) = [json.loads(line) for line in stream]
    assert row_disabled["status"] == "assessed"
    assert row_disabled["assembly_route"] == "direct_read_contexts_disabled"
    assert row_disabled["protein_hypotheses"]["events"][0]["protein_sequence_settings"]["variant_sequence_assembly"] is False
    assert row_disabled["nc_orfs"]["status"] == "not_assessed"
    assert row_disabled["nc_orfs"]["assembly_route"] == "not_assessed"

    # 2. High-depth override when overlap assembly is enabled but depth exceeds threshold
    dense_task = dict(
        variants="calls",
        ensembl_release=87,
        nc_orf_catalog="none",
        max_alt_observations_for_overlap_assembly=1,
        protein_settings=dict(
            protein_sequence_length=33,
            protein_sequence_preference="support",
            variant_sequence_assembly=True,
        ),
    )
    out_dense = tmp_path / "dense"
    receipt_dense = run_small_variant_source(dense_task, source, files, out_dense)
    with gzip.open(out_dense / receipt_dense["results"], "rt") as stream:
        (row_dense,) = [json.loads(line) for line in stream]
    assert row_dense["assembly_route"] == "direct_read_contexts_high_depth"
    assert row_dense["nc_orfs"]["assembly_route"] == "not_assessed"

    # 3. Configured overlap assembly
    enabled_task = dict(
        variants="calls",
        ensembl_release=87,
        nc_orf_catalog="none",
        protein_settings=dict(
            protein_sequence_length=33,
            protein_sequence_preference="support",
            variant_sequence_assembly=True,
        ),
    )
    out_enabled = tmp_path / "enabled"
    receipt_enabled = run_small_variant_source(enabled_task, source, files, out_enabled)
    with gzip.open(out_enabled / receipt_enabled["results"], "rt") as stream:
        (row_enabled,) = [json.loads(line) for line in stream]
    assert row_enabled["assembly_route"] == "overlap_assembly"
    assert row_enabled["protein_hypotheses"]["events"][0]["protein_sequence_settings"]["variant_sequence_assembly"] is True
    assert row_enabled["nc_orfs"]["assembly_route"] == "not_assessed"

    # 4. evidence-report reuses the same decision
    variant = Variant("14", 92811641, "GAGA", "G", genome=87)
    with pysam.AlignmentFile(bam) as handle:
        calls_disabled, _, _ = collect(
            [variant], handle, ReadCollector(),
            ProteinSequenceCreator(variant_sequence_assembly=False),
            sample_id="COLO829", source="original",
        )
        calls_enabled, _, _ = collect(
            [variant], handle, ReadCollector(),
            ProteinSequenceCreator(variant_sequence_assembly=True),
            sample_id="COLO829", source="original",
        )
    assert calls_disabled[0]["assembly_route"] == "direct_read_contexts_disabled"
    assert calls_enabled[0]["assembly_route"] == "overlap_assembly"

