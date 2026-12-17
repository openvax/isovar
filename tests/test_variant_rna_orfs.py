"""Alternate coding frames retain actual RNA and never inherit translation evidence."""

from dataclasses import replace
import json
from pathlib import Path

import pytest
from orfdata import ORFModel, ORFRecord
from pyensembl import Genome
from pyensembl.species import find_species_by_name
from varcode import Variant

from isovar import AlleleRead, ProteinSequenceCreator, ReadEvidence, reconstruct_variant_orfs
from isovar.dna import reverse_complement_dna
from isovar.reference_context_helpers import reference_contexts_for_variant


@pytest.fixture(params=['+', '-'])
def noncoding_rna(tmp_path, request):
    strand = request.param
    sequence = 'C' * 15 + 'ATG' + 'GCC' * 10 + 'TAA' + 'G' * 15
    end = 99 + len(sequence)
    attrs = 'gene_id "G"; gene_name "NONCODING"; transcript_id "T"; gene_biotype "lncRNA"; transcript_biotype "lncRNA";'
    gtf, fasta = tmp_path / 'reference.gtf', tmp_path / 'reference.fa'
    gtf.write_text(''.join(f'1\ttest\t{kind}\t100\t{end}\t.\t{strand}\t.\t{attrs}{extra}\n'
                           for kind, extra in [('gene', ''), ('transcript', ''),
                                                ('exon', ' exon_id "E"; exon_number "1";')]))
    fasta.write_text('>T\n' + sequence + '\n')
    genome = Genome('test_assembly', 'test_annotation', '1', gtf_path_or_url=str(gtf),
                    transcript_fasta_paths_or_urls=[str(fasta)], cache_directory_path=str(tmp_path))
    genome.species = find_species_by_name('homo_sapiens')
    genome.index()
    transcript = genome.transcript_by_id('T')
    start, stop = (115, 150) if strand == '+' else (end - 50, end - 15)
    record = ORFRecord.from_model(ORFModel(
        'noncoding_orf', 'T', 'G', 'NONCODING', '1', strand, ((start, stop),),
        'M' + 'A' * 10, 'lncRNA', 'test_assembly', 9606, 'homo_sapiens', source='synthetic'))
    reference = record.bind(transcript)

    def observations(index=34, alt='T', split=False):
        genomic = sequence if strand == '+' else reverse_complement_dna(sequence)
        position = index if strand == '+' else len(sequence) - index - 1
        allele = alt if strand == '+' else reverse_complement_dna(alt)
        variant = Variant('1', 100 + position, genomic[position], allele, genome)
        spans = [(0, 50), (20, len(sequence))] if split else [(0, len(sequence))] * 2
        reads = []
        for i, (left, right) in enumerate(spans):
            assert left <= position < right
            reads.append(AlleleRead(
                genomic[left:position], allele, genomic[position + 1:right], name=f'fragment{i}',
                reference_blocks=[(0, right - left, 99 + left, 99 + right)]))
        return variant, ReadEvidence.from_variant_and_allele_reads(variant, reads)

    yield genome, reference, observations
    genome.close()


def assess(variant, evidence, references):
    return reconstruct_variant_orfs(
        variant, evidence, references, sample_id='sample', source='RNA-library',
        protein_sequence_creator=ProteinSequenceCreator(
            protein_sequence_length=49, protein_sequence_preference='support',
            min_variant_sequence_coverage=1))


def test_noncoding_parent_recovers_observed_mutant_protein(noncoding_rna):
    _, reference, observations = noncoding_rna
    variant, evidence = observations()
    assert reference_contexts_for_variant(variant) == []
    result = assess(variant, evidence, [reference])
    candidate, = result['protein_candidates']
    assert candidate['protein_sequence'] == 'MAAAAAVAAAA'
    assert candidate['reference_protein_window'] == 'MAAAAAAAAAA'
    assert candidate['reference_allele_counterfactual_protein'] == 'MAAAAAAAAAA'
    assert candidate['mutation_interval'] == [6, 7]
    assert candidate['focal_amino_acid_change']
    assert candidate['sequence_extent'] == 'complete_coding_candidate'
    assert candidate['coding_support']['single_read_span_support']['fragments'] == 2
    assert candidate['coding_support']['minimum_fragment_depth'] == 2
    assert not candidate['initiation_observed'] and not candidate['translation_observed']
    assert result['models'][0]['reference']['resolved_transcript']['biotype'] == 'lncRNA'
    assert candidate['transcript_id'] == 'T'
    assert json.loads(json.dumps(result))['schema'] == 'isovar.variant_rna_orfs.v2'


def test_synonymous_context_is_not_promoted_to_amino_acid_change(noncoding_rna):
    _, reference, observations = noncoding_rna
    variant, evidence = observations(index=35)
    candidate, = assess(variant, evidence, [reference])['protein_candidates']
    assert candidate['protein_sequence'] == 'MAAAAAAAAAA'
    assert not candidate['focal_amino_acid_change']


def test_tiling_does_not_count_as_single_read_span(noncoding_rna):
    _, reference, observations = noncoding_rna
    variant, evidence = observations(split=True)
    result = assess(variant, evidence, [reference])
    full = [p for p in result['protein_candidates'] if p['sequence_extent'] == 'complete_coding_candidate']
    assert full
    for candidate in full:
        assert candidate['coding_support']['fully_tiled']
        assert candidate['coding_support']['single_read_span_support']['fragments'] == 0
        assert min(candidate['coding_support']['fragment_depth']) == 1


def test_no_model_keeps_rna_but_does_not_guess_a_frame(noncoding_rna):
    _, _, observations = noncoding_rna
    variant, evidence = observations()
    result = assess(variant, evidence, [])
    assert result['assembly_state'] == 'assembled'
    assert result['rna_candidates']
    assert not result['models'] and not result['protein_candidates']
    assert result['reference_incompatible_support']['fragments'] == 2


def test_no_alt_and_start_loss_are_explicit_unresolved_outcomes(noncoding_rna):
    _, reference, observations = noncoding_rna
    variant, evidence = observations()
    empty = ReadEvidence.from_variant_and_allele_reads(variant, [])
    result = assess(variant, empty, [reference])
    assert result['assembly_state'] == 'no_alt_reads'
    assert result['models'][0]['reason'] == 'no_alt_reads'
    variant, evidence = observations(index=15, alt='C')
    result = assess(variant, evidence, [reference])
    assert result['models'][0]['reason'] == 'reference_start_affected'
    assert not result['protein_candidates']


def test_native_annotated_orf_retains_undeclared_table_and_reconstructs():
    from orfdata import TranscriptORF
    from .genomes_for_testing import grch38

    transcript = grch38.transcripts_by_name('TP53-001')[0]
    reference = TranscriptORF.from_annotation(transcript)
    assert reference.translation_table is None
    positions = [p for start, end in sorted(transcript.exon_intervals)
                 for p in range(start, end + 1)]
    reverse = transcript.strand == '-'
    if reverse:
        positions.reverse()
    index = reference.start + 18
    sequence = reference.transcript_sequence
    ref = sequence[index]
    alt = 'C' if ref != 'C' else 'A'
    prefix, suffix = sequence[index - 24:index], sequence[index + 1:index + 31]
    if reverse:
        ref, alt = reverse_complement_dna(ref), reverse_complement_dna(alt)
        prefix, suffix = reverse_complement_dna(suffix), reverse_complement_dna(prefix)
    variant = Variant(transcript.contig, positions[index], ref, alt, grch38)
    reads = [AlleleRead(prefix, alt, suffix, name='native-annotated-model')]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, reads)
    result = assess(variant, evidence, [reference])
    model, = result['models']
    assert model['state'] == 'rna_frame_candidates'
    assert model['reference']['translation_table'] is None
    assert result['protein_candidates']
    assert all(candidate['rna_support']['fragments'] == 1 for candidate in result['protein_candidates'])


def test_reference_and_focal_evidence_validation(noncoding_rna):
    genome, reference, observations = noncoding_rna
    variant, evidence = observations()
    with pytest.raises(ValueError, match='Duplicate supplied ORF'):
        assess(variant, evidence, [reference, reference])
    different = Variant('1', variant.start + 1, variant.ref, variant.alt, genome)
    with pytest.raises(ValueError, match='Read evidence does not describe'):
        assess(different, evidence, [reference])
    mismatched = replace(reference.context, annotation_version='other')
    old = reference.context
    object.__setattr__(reference, 'context', mismatched)
    try:
        with pytest.raises(ValueError, match='reference contexts differ'):
            assess(variant, evidence, [reference])
    finally:
        object.__setattr__(reference, 'context', old)


@pytest.mark.parametrize('removed,inserted,frameshift', [(3, '', False), (1, '', True), (0, 'GCC', False)])
def test_indels_keep_observed_flanks_and_coding_support(noncoding_rna, removed, inserted, frameshift):
    genome, reference, _ = noncoding_rna
    seq, index = reference.transcript_sequence, 33
    genomic = seq if reference.strand == '+' else reverse_complement_dna(seq)
    pos = index if reference.strand == '+' else len(seq) - index - removed
    allele = inserted if reference.strand == '+' else reverse_complement_dna(inserted)
    # Unanchored literal alleles use Varcode's interbase insertion convention.
    variant = Variant('1', 100 + pos - int(not removed), genomic[pos:pos + removed], allele, genome)
    reads = [AlleleRead(genomic[:pos], allele, genomic[pos + removed:], name=f'indel{i}') for i in range(2)]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, reads)
    candidate, = assess(variant, evidence, [reference])['protein_candidates']
    assert candidate['frameshift'] == frameshift
    assert candidate['focal_amino_acid_change']
    assert candidate['coding_support']['minimum_fragment_depth'] == 2
    assert candidate['coding_support']['single_read_span_support']['fragments'] == 2
    assert candidate['reference_allele_counterfactual_protein'] == reference.protein_sequence
    if not frameshift:
        assert len(candidate['protein_sequence']) == len(reference.protein_sequence) + (len(inserted) - removed) // 3


def test_competing_placements_never_become_independent_support(noncoding_rna):
    _, reference, observations = noncoding_rna
    variant, evidence = observations()
    read = evidence.alt_reads[0]
    alternatives = [AlleleRead(read.prefix, read.allele, read.suffix, name='same',
                              source_alignments=((('', 'same', 0), (0, start, '66M', False)),))
                    for start in [99, 100]]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, alternatives)
    result = assess(variant, evidence, [reference])
    assert result['allele_support']['fragments'] == 1
    assert len(result['protein_candidates']) == 2
    assert len({p['candidate_id'] for p in result['protein_candidates']}) == 2
    assert all(p['rna_support']['fragments'] == 1 for p in result['protein_candidates'])
    assert all(p['coding_support']['minimum_fragment_depth'] == 1 for p in result['protein_candidates'])


def test_observed_premature_stop_is_retained_with_zero_width_change(noncoding_rna):
    genome, reference, _ = noncoding_rna
    seq, index = reference.transcript_sequence, 33
    genomic = seq if reference.strand == '+' else reverse_complement_dna(seq)
    pos = index if reference.strand == '+' else len(seq) - index - 3
    allele = 'TAA' if reference.strand == '+' else 'TTA'
    variant = Variant('1', 100 + pos, genomic[pos:pos + 3], allele, genome)
    reads = [AlleleRead(genomic[:pos], allele, genomic[pos + 3:], name=f'stop{i}') for i in range(2)]
    result = assess(variant, ReadEvidence.from_variant_and_allele_reads(variant, reads), [reference])
    candidate, = result['protein_candidates']
    assert candidate['protein_sequence'] == 'MAAAAA'
    assert candidate['mutation_interval'] == [6, 6]
    assert candidate['ends_with_stop_codon']
    assert candidate['focal_amino_acid_change']
    assert candidate['coding_interval'][1] - candidate['coding_interval'][0] == 21
    assert candidate['coding_support']['minimum_fragment_depth'] == 2


def test_colo829_dynll2_original_rna_separates_merged_and_single_read_spans():
    import orfdata
    import pysam
    from pyensembl import EnsemblRelease
    from isovar import ReadCollector

    genome = EnsemblRelease(87)
    variant = Variant('17', 58089866, 'G', 'A', genome)
    record = orfdata.load_catalog().get('c17norep133')
    reference = record.bind(genome.transcript_by_id(record.transcript_id))
    path = Path(__file__).parent / 'data/colo829_whole_run/SRR8615617.all_sites.grch38.bam'
    with pysam.AlignmentFile(path) as bam:
        evidence = ReadCollector().read_evidence_for_variant(variant, bam)
    result = reconstruct_variant_orfs(variant, evidence, [reference], sample_id='COLO829', source='SRR8615617')
    assert result['allele_support']['fragments'] == 45
    candidates = [p for p in result['protein_candidates'] if p['protein_sequence'] == 'MPSLEALRCVCLWCV']
    assert candidates
    candidate = max(candidates, key=lambda p: p['rna_support']['fragments'])
    assert candidate['reference_protein_window'] == 'MPSLGALRCVCLWCV'
    assert candidate['mutation_interval'] == [4, 5]
    # Under default soft_clip_policy='screened', SRR8615617.62501082 retains its
    # multi-fragment-supported 30-bp tandem-repeat prefix at chr17:58089846,
    # truthfully separating that non-linear molecule from the 34 linear c17norep133 fragments.
    assert candidate['rna_support']['fragments'] == 34
    assert candidate['coding_support']['allele_observation_span_support']['fragments'] == 12
    assert candidate['coding_support']['single_read_span_support']['fragments'] == 6
    assert candidate['coding_support']['minimum_fragment_depth'] == 15
    assert candidate['sequence_extent'] == 'partial_coding_candidate'
    assert not candidate['translation_observed']

    # Strict drop policy discards the 30-bp tandem-repeat clip, recovering the pre-#827 linear count.
    with pysam.AlignmentFile(path) as bam:
        drop_evidence = ReadCollector(soft_clip_policy='drop').read_evidence_for_variant(variant, bam)
    drop_result = reconstruct_variant_orfs(variant, drop_evidence, [reference], sample_id='COLO829', source='SRR8615617')
    drop_candidate = max(
        (p for p in drop_result['protein_candidates'] if p['protein_sequence'] == 'MPSLEALRCVCLWCV'),
        key=lambda p: p['rna_support']['fragments'],
    )
    assert drop_candidate['rna_support']['fragments'] == 35
    assert drop_candidate['coding_support']['allele_observation_span_support']['fragments'] == 13
    assert drop_candidate['coding_support']['single_read_span_support']['fragments'] == 7
    assert drop_candidate['coding_support']['minimum_fragment_depth'] == 16


def test_coding_models_share_one_placement_of_each_rna_sequence(noncoding_rna, monkeypatch):
    """Support is per model, but placing the reads on an RNA sequence is not (#707)."""
    from isovar import variant_rna_orfs

    built = []

    class CountedTiling(variant_rna_orfs.AlleleReadTiling):
        def __init__(self, *args):
            built.append(args)
            super().__init__(*args)

    monkeypatch.setattr(variant_rna_orfs, 'AlleleReadTiling', CountedTiling)
    _, reference, observations = noncoding_rna
    variant, evidence = observations(split=True)
    models = [replace(reference.record, orf_id=f'orf{i}').bind(reference.transcript) for i in range(4)]
    alone = assess(variant, evidence, models[:1])
    per_model = len(built)
    assert per_model == len(alone['rna_candidates']) > 0
    del built[:]
    together = assess(variant, evidence, models)
    assert len(built) == per_model
    assert len(together['protein_candidates']) == 4 * len(alone['protein_candidates'])
    supports = {json.dumps(p['coding_support'], sort_keys=True) for p in together['protein_candidates']}
    assert supports == {json.dumps(p['coding_support'], sort_keys=True) for p in alone['protein_candidates']}


def test_reconstruct_variant_orfs_attributes_germline_and_co_somatic_phasing(noncoding_rna, tmp_path):
    """#768: reconstruct_variant_orfs accepts germline_variants (iterable or VCF path),
    co_somatic_variants, and known_variants, recording JSON-serializable phasing provenance.
    """
    from isovar import KnownVariants

    genome, reference, _ = noncoding_rna
    sequence = reference.transcript.sequence
    strand = reference.strand
    genomic = sequence if strand == '+' else reverse_complement_dna(sequence)

    # Focal somatic at cDNA index 34 (GCC -> GTC, Ala -> Val),
    # cis germline at cDNA index 40 (GCC -> GAC, Ala -> Asp),
    # cis co-somatic at cDNA index 27 (GCC -> TCC, Ala -> Ser).
    def make_variant(cdna_idx, alt_cdna):
        g_idx = cdna_idx if strand == '+' else len(sequence) - cdna_idx - 1
        g_alt = alt_cdna if strand == '+' else reverse_complement_dna(alt_cdna)
        return g_idx, g_alt, Variant('1', 100 + g_idx, genomic[g_idx], g_alt, genome)

    f_pos, f_alt, v_focal = make_variant(34, 'T')
    g_pos, g_alt, v_germ = make_variant(40, 'A')
    c_pos, c_alt, v_cosom = make_variant(27, 'T')

    mut_genomic = list(genomic)
    mut_genomic[f_pos] = f_alt
    mut_genomic[g_pos] = g_alt
    mut_genomic[c_pos] = c_alt
    mut_str = ''.join(mut_genomic)

    reads = [
        AlleleRead(
            mut_str[:f_pos], f_alt, mut_str[f_pos + 1:], name=f'frag{i}',
            reference_blocks=[(0, len(mut_str), 99, 99 + len(mut_str))],
        )
        for i in range(2)
    ]
    evidence = ReadEvidence.from_variant_and_allele_reads(v_focal, reads)
    creator = ProteinSequenceCreator(
        protein_sequence_length=49,
        protein_sequence_preference='support',
        min_variant_sequence_coverage=1,
        max_transcript_mismatches=4,
    )

    # 1. Without phasing context: both cis partner edits remain unexplained.
    plain = reconstruct_variant_orfs(
        v_focal, evidence, [reference],
        sample_id='sample', source='RNA-library',
        protein_sequence_creator=creator,
    )
    plain_cand, = plain['protein_candidates']
    assert plain['phasing_context']['supplied'] is False
    assert plain_cand['phased_germline_variants'] == []
    assert plain_cand['phased_co_somatic_variants'] == []
    assert plain_cand['unexplained_edit_count'] == 2

    # 2. With germline_variants (VCF path) + co_somatic_variants (iterable):
    # both cis edits are cleanly attributed and unexplained_edit_count drops to 0.
    germ_vcf = tmp_path / 'germline.vcf'
    germ_vcf.write_text(
        '##fileformat=VCFv4.2\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        f'{v_germ.contig}\t{v_germ.start}\t.\t{v_germ.ref}\t{v_germ.alt}\t.\tPASS\t.\n'
    )
    phased = reconstruct_variant_orfs(
        v_focal, evidence, [reference],
        sample_id='sample', source='RNA-library',
        protein_sequence_creator=creator,
        germline_variants=str(germ_vcf),
        co_somatic_variants=[v_focal, v_cosom],
    )
    cand, = phased['protein_candidates']
    assert cand['protein_sequence'] == 'MAAASAVADAA'
    assert cand['unexplained_edit_count'] == 0
    assert [v['short_description'] for v in cand['phased_germline_variants']] == [v_germ.short_description]
    assert [v['short_description'] for v in cand['phased_co_somatic_variants']] == [v_cosom.short_description]
    origins = {e['origin'] for e in cand['observed_edits']}
    assert origins == {'nominated_variant', 'germline_variant', 'co_somatic_variant'}
    assert phased['phasing_context']['supplied'] is True
    assert phased['phasing_context']['num_germline_variants'] == 1
    assert phased['phasing_context']['num_co_somatic_variants'] == 1
    assert phased['phasing_context']['germline_source'] == str(germ_vcf)
    assert len(phased['phasing_context']['observed_germline_variants']) == 1
    assert len(phased['phasing_context']['observed_co_somatic_variants']) == 1
    # Must remain strictly JSON-serializable.
    roundtrip = json.loads(json.dumps(phased))
    assert roundtrip['phasing_context']['observed_germline_variants'][0]['start'] == v_germ.start

    # 3. Pre-built KnownVariants produces identical attribution; conflicting kwargs raise ValueError.
    kv = KnownVariants(somatic=[v_focal, v_cosom], germline=[v_germ])
    via_kv = reconstruct_variant_orfs(
        v_focal, evidence, [reference],
        sample_id='sample', source='RNA-library',
        protein_sequence_creator=creator,
        known_variants=kv,
    )
    assert via_kv['protein_candidates'][0]['observed_edits'] == cand['observed_edits']
    assert via_kv['protein_candidates'][0]['unexplained_edit_count'] == 0

    with pytest.raises(ValueError, match='not both'):
        reconstruct_variant_orfs(
            v_focal, evidence, [reference],
            sample_id='sample', source='RNA-library',
            germline_variants=[v_germ],
            known_variants=kv,
        )
