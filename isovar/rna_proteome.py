"""Preserve RNA producer hypotheses and evidence in ORFdata snapshots."""

from collections.abc import Mapping
from hashlib import sha256

from orfdata import (
    ProducerInfo,
    ProducerLink,
    ProteinSequence,
    Proteome,
    ReferenceContext,
)

from .dna import reverse_complement_dna
from .genetic_code import standard_genetic_code
from .proteome import (
    PROTEIN_TARGET,
    from_protein_hypotheses,
    producer_record,
    rna_support_link,
)
from .rna_evidence import canonical_json
from .rna_validation import (
    extract_coding_sequence,
    index_unique_rows,
    validate_evidence_scope,
    validate_interval,
    validate_json_rows,
    validate_rna_evidence_set,
    validate_rna_support_counts,
    validate_translation,
)
from .sv_rna_orf_export import export_sv_rna_orfs
from .variant_rna_orfs import variant_orf_translation_table


class _Snapshot:
    """Build one source-qualified record graph without selecting a protein."""

    def __init__(self, value, reference, source):
        self.reference = reference
        self.sample, self.source = validate_evidence_scope(value.get('sample_id'), source)
        self.schema = (value.get('schema') or 'rna_candidates').removeprefix('isovar.')
        self.digest = sha256(canonical_json(value).encode()).hexdigest()
        self.version = value.get('producer', {}).get('version') or value.get('isovar_version')
        self.records, self.links, self.proteins, self.evidence = [], [], [], {}

    def record(self, kind, native_id, payload, **kwargs):
        record = producer_record(kind, self.digest + ':' + native_id, payload, self.sample, self.source,
                         schema_version=self.schema, **kwargs)
        self.records.append(record)
        return record

    def link(self, parent, child, relation, **payload):
        self.links.append(ProducerLink(parent.key, child.key, 'record', relation, payload))

    def add_evidence(self, evidence_id, payload):
        validate_rna_evidence_set(evidence_id, payload, self.sample, self.source)
        prior = self.evidence.get(evidence_id)
        if prior is not None:
            if prior.to_dict()['payload'] != dict(payload):
                raise ValueError("Conflicting RNA evidence records with the same identity")
            return prior
        record = self.record('evidence', evidence_id, payload, support='rna_sequence',
                             scope={'sample': self.sample, 'read_set': self.source})
        self.evidence[evidence_id] = record
        return record

    def support(self, support, target, *, inline=False):
        if inline and isinstance(support, Mapping) and support.get('evidence_set_id') is not None:
            keys = ('evidence_set_id', 'evidence_scope', 'reads', 'fragments', 'read_ids', 'fragment_ids')
            self.add_evidence(support['evidence_set_id'], {k: support.get(k) for k in keys})
        link = rna_support_link(support, target, self.evidence)
        if link is not None:
            self.links.append(link)

    def protein(self, record, native_id, amino, origin, *, start, stop,
                producer_reference=None, taxon_id=None, **identities):
        effective_reference = self.reference if producer_reference is None else producer_reference
        effective_taxon = self.reference.taxon_id if taxon_id is None else taxon_id
        producer = ProducerInfo(
            origin=origin, method='rna_assembly', tool='isovar', native_id=native_id,
            tool_version=self.version, exporter='isovar', sample_id=self.sample, run_id=self.source,
            reference=effective_reference, source_sha256=self.digest,
            start_complete=start, stop_complete=stop, **identities)
        protein = ProteinSequence.from_producer(amino, taxon_id=effective_taxon, producer=producer)
        self.proteins.append(protein)
        self.links.append(ProducerLink(record.key, protein.accession, PROTEIN_TARGET, 'has_sequence'))

    def finish(self):
        return Proteome.from_proteins(self.proteins, reference=self.reference,
                                     records=self.records, links=self.links)


def _sv(value, reference):
    if value.get('interval_convention') != 'zero_based_half_open':
        raise ValueError("Unsupported Isovar interval convention")
    candidates = validate_json_rows(value.get('candidates'), 'SV candidates')
    index_unique_rows(candidates, 'candidate_id')
    graph = _Snapshot(value, reference, value.get('source'))
    event = graph.record('event', value['event_id'], {k: v for k, v in value.items() if k != 'candidates'},
                         status='limited' if value['limitations'] else 'retained' if candidates else 'zero_product')
    for index, candidate in enumerate(candidates):
        cid = candidate['candidate_id']
        dna, amino, stop = candidate['nucleotide_sequence'], candidate['amino_acids'], candidate['ends_with_stop_codon']
        validate_translation(dna, amino, stop, start=True, require_atg=True)
        occurrences = validate_json_rows(candidate.get('occurrences'), 'SV occurrences')
        if not occurrences or candidate.get('initiation_observed') is not False or candidate.get('translation_observed') is not False:
            raise ValueError("SV RNA candidates require occurrences and unobserved initiation/translation")
        record = graph.record('hypothesis', cid, {k: v for k, v in candidate.items() if k != 'occurrences'},
                              status='exploratory')
        graph.link(event, record, 'has_hypothesis', index=index)
        graph.support(candidate['rna_support'], record, inline=True)
        transcripts = set()
        measured = []
        for i, occurrence in enumerate(occurrences):
            lo, hi = occurrence['query_interval']
            if type(lo) is not int or type(hi) is not int or lo < 0 or hi - lo != len(dna):
                raise ValueError("SV occurrence interval disagrees with its nucleotide sequence")
            placed = graph.record('occurrence', cid + ':' + str(i), occurrence,
                                  status=occurrence['frame_status'])
            graph.link(record, placed, 'has_occurrence', index=i)
            if 'rna_support' in occurrence:
                graph.support(occurrence['rna_support'], placed, inline=True)
                scoped = occurrence['rna_support']
                if scoped.get('scope') != 'full_interval_junction_linked_witnesses_for_occurrence':
                    raise ValueError("SV occurrence RNA support must be measured for that occurrence")
                if bool(occurrence['witnesses']) != bool(scoped['reads']):
                    raise ValueError("SV occurrence witnesses and RNA support disagree")
                for ids in ('read_ids', 'fragment_ids'):
                    if not set(scoped[ids]) <= set(candidate['rna_support'][ids]):
                        raise ValueError("SV occurrence support lies outside the candidate union")
                measured.append(scoped)
            transcripts.update(c['transcript_id'] for c in occurrence['reference_comparisons'] if c.get('transcript_id'))
        if len(measured) == len(occurrences):
            for ids in ('read_ids', 'fragment_ids'):
                if set(candidate['rna_support'][ids]) != {value for support in measured for value in support[ids]}:
                    raise ValueError("SV candidate union disagrees with occurrence support")
        graph.protein(record, cid, amino, 'sv_orf',
                      start=True if all(o['annotated_start'] for o in occurrences) else None,
                      stop=stop, transcript_ids=tuple(sorted(transcripts)))
    return graph.finish()


def _variant(value, reference):
    candidates = validate_json_rows(value.get('protein_candidates'), 'Protein candidates')
    index_unique_rows(candidates, 'candidate_id')
    models = index_unique_rows(validate_json_rows(value.get('models'), 'ORF models'), 'model_id')
    rna = index_unique_rows(validate_json_rows(value.get('rna_candidates'), 'RNA candidates'), 'rna_candidate_id')
    graph = _Snapshot(value, reference, value.get('source'))
    excluded = {'protein_candidates', 'models', 'rna_candidates', 'evidence_sets'}
    event = graph.record('event', 'variant', {k: v for k, v in value.items() if k not in excluded},
                         status=value['assembly_state'])
    if not isinstance(value.get('evidence_sets'), Mapping):
        raise ValueError("Variant RNA ORFs require evidence_sets")
    for eid, evidence in value['evidence_sets'].items():
        graph.add_evidence(eid, evidence)
    for key in ('allele_support', 'reference_incompatible_support'):
        graph.support(value[key], event)
    model_records, rna_records = {}, {}
    for i, (mid, model) in enumerate(models.items()):
        context = ReferenceContext(**model['reference']['reference_context'])
        if context.key != reference.key:
            raise ValueError("ORF model reference context conflicts with the supplied reference")
        record = graph.record('model', mid, model, status=model['state'])
        model_records[mid] = record
        graph.link(event, record, 'has_model', index=i)
    for i, (rid, row) in enumerate(rna.items()):
        record = graph.record('rna_candidate', rid, row, status=row['state'])
        rna_records[rid] = record
        graph.link(event, record, 'has_rna_candidate', index=i)
        graph.support(row['rna_support'], record)
    for index, candidate in enumerate(candidates):
        cid, mid, rid = candidate['candidate_id'], candidate['model_id'], candidate['rna_candidate_id']
        if mid not in models or rid not in rna or cid not in models[mid]['candidate_ids']:
            raise ValueError("Protein candidate has an unknown model/RNA linkage")
        model = models[mid]['reference']
        amino, stop, start = candidate['protein_sequence'], candidate['ends_with_stop_codon'], candidate['starts_at_reference_start']
        if type(start) is not bool or candidate.get('initiation_observed') is not False or candidate.get('translation_observed') is not False:
            raise ValueError("Variant RNA candidates must retain unobserved initiation/translation and start status")
        dna = extract_coding_sequence(candidate['nucleotide_sequence'], candidate['coding_interval'])
        if start and dna[:3] != model['start_codon']:
            raise ValueError("RNA start codon disagrees with the selected ORF model")
        table = variant_orf_translation_table(candidate, model, schema=value['schema'])
        validate_translation(dna, amino, stop, table=table, start=start)
        record = graph.record('hypothesis', cid, candidate, status=candidate['evidence_state'])
        graph.link(event, record, 'has_hypothesis', index=index)
        graph.link(model_records[mid], record, 'supplies_frame')
        graph.link(rna_records[rid], record, 'has_translation')
        graph.support(candidate['rna_support'], record)
        for key in ('single_read_span_support', 'allele_observation_span_support'):
            if key in candidate['coding_support']:
                graph.support(candidate['coding_support'][key], record)
        gene = model.get('source_gene_id') if model.get('on_source_transcript') else None
        if model['kind'] not in ('annotated', 'extra_orf'):
            raise ValueError("Unknown ORF model kind")
        graph.protein(record, cid, amino, 'reference_cds' if model['kind'] == 'annotated' else 'nc_orf',
                      start=start, stop=stop, gene_ids=(gene,) if gene else (),
                      gene_names=(candidate['gene_name'],) if candidate.get('gene_name') else (),
                      transcript_ids=(candidate['transcript_id'],), orf_ids=(candidate['orf_id'],),
                      orf_kind=model.get('orf_type'))
    return graph.finish()


def _fusion(value, reference):
    graph = _Snapshot(value, reference, value.get('provenance', {}).get('source'))
    observations = validate_json_rows(value['evidence']['observations'], 'Fusion observations')
    if value['provenance'].get('sample_id') != graph.sample or any(o['sample_id'] != graph.sample for o in observations):
        raise ValueError("Fusion RNA evidence scope does not match sample_id")
    support = value['evidence']['support']
    fragments = {(o['sample_id'], o['library_id'], o['fragment_id']) for o in observations}
    reads = {(o['sample_id'], o['library_id'], o['read_id']) for o in observations}
    if (type(support['reads']) is not int or type(support['fragments']) is not int
            or len(reads) != len(observations) or support['reads'] != len(reads)
            or support['fragments'] != len(fragments)):
        raise ValueError("Fusion RNA support disagrees with its original observations")
    event = graph.record('event', value['event_id'], {k: v for k, v in value.items() if k not in ('paths', 'evidence')},
                         status=value['status'])
    evidence = graph.record('evidence', 'original_rna', value['evidence'], support='rna_sequence',
                            scope={'sample': graph.sample, 'read_set': graph.source})
    graph.link(evidence, event, 'supports_rna_sequence')
    _path_translations(graph, event, value.get('paths'), origin='fusion')
    return graph.finish()


def _path_translations(graph, event, values, *, origin):
    """Map all annotated-frame products without choosing a transcript winner."""
    paths = validate_json_rows(values, 'RNA paths')
    index_unique_rows(paths, 'path_id')
    for i, path in enumerate(paths):
        record = graph.record('path', path['path_id'], {k: v for k, v in path.items() if k != 'translations'},
                              status=path['frame_status'])
        graph.link(event, record, 'has_path', index=i)
        for j, row in enumerate(validate_json_rows(path.get('translations', []), 'RNA translations')):
            dna = extract_coding_sequence(path['sequence'], (row['translation_start'], row['translation_end']))
            if type(row['complete_5prime']) is not bool or row.get('translation_observed') is not False:
                raise ValueError("RNA candidates must retain unobserved translation and start status")
            if row['complete_5prime'] and dna[:3] not in standard_genetic_code.start_codons:
                raise ValueError("RNA start codon is unavailable")
            validate_translation(dna, row['amino_acids'], row['ends_with_stop_codon'], start=row['complete_5prime'])
            tid = path['path_id'] + ':translation:' + str(j)
            translation = graph.record('translation', tid, row, status=path['frame_status'])
            graph.link(record, translation, 'has_translation', index=j)
            transcripts = sorted(set(row['transcript_ids']) | {r['transcript_id'] for r in row.get('acceptor_frames', [])})
            graph.protein(translation, tid, row['amino_acids'], origin, start=row['complete_5prime'],
                          stop=row['ends_with_stop_codon'], transcript_ids=tuple(transcripts))


def _native_sv(value, reference):
    graph = _Snapshot(value, reference, value.get('source'))
    for row in value.get('cell_umi_evidence', {}).get('reads', []):
        scope = row.get('scope')
        if scope is None:
            continue
        if not isinstance(scope, Mapping):
            raise ValueError("Invalid SV RNA cell/UMI evidence scope")
        if any(scope.get(key) is not None and scope[key] != expected for key, expected in
               (('sample_id', graph.sample), ('source', graph.source))):
            raise ValueError("SV RNA cell/UMI evidence scope contradicts sample_id or source")
    evidence_keys = {'observations', 'original_records', 'record_evidence', 'cell_umi_evidence', 'read_lineage'}
    event = graph.record('event', value['event_id'],
                         {k: v for k, v in value.items() if k not in evidence_keys | {'paths'}},
                         status=value.get('status', 'status_unavailable'))
    evidence = graph.record('evidence', 'original_rna',
                            {k: value[k] for k in evidence_keys if k in value}, support='rna_sequence',
                            scope={'sample': graph.sample, 'read_set': graph.source})
    graph.link(evidence, event, 'supports_rna_sequence')
    _path_translations(graph, event, value.get('paths'), origin='sv_translation')
    exploratory = _sv(export_sv_rna_orfs(value), reference)
    graph.records.extend(exploratory.records)
    graph.links.extend(exploratory.links)
    graph.proteins.extend(exploratory)
    exported_event, = [record for record in exploratory.records if record.kind == 'event']
    graph.link(event, exported_event, 'has_exploratory_orf_export')
    return graph.finish()


def _viral(value, reference):
    sequences = validate_json_rows(value.get('sequences'), 'Viral sequences')
    index_unique_rows(sequences, 'id')
    support = value.get('support')
    if not isinstance(support, Mapping):
        raise ValueError("Viral sequences require a support record")
    validate_json_rows(support.get('witnesses', []), 'Viral witnesses')
    graph = _Snapshot(value, reference, value.get('source'))
    truncated = bool((value.get('discovery') or {}).get('truncated'))
    has_coding = any(row.get('coding') for row in sequences)
    event = graph.record(
        'event', 'viral',
        {k: v for k, v in value.items() if k not in ('sequences', 'support')},
        status='limited' if truncated else 'retained' if has_coding else 'zero_product',
    )
    evidence = graph.record(
        'evidence', 'original_rna', support, support='rna_sequence',
        scope={'sample': graph.sample, 'read_set': graph.source},
    )
    graph.link(evidence, event, 'supports_rna_sequence')
    for seq_index, row in enumerate(sequences):
        seq = row.get('sequence')
        if not isinstance(seq, str) or not seq:
            raise ValueError("Viral sequence entry requires a nonempty nucleotide sequence")
        if 'rna_support' in row:
            validate_rna_support_counts(row['rna_support'], name='Viral RNA support')
        coding_rows = validate_json_rows(row.get('coding', []), 'Viral coding predictions')
        seq_record = graph.record(
            'sequence', row['id'],
            {k: v for k, v in row.items() if k != 'coding'},
            status=row.get('sequence_status', 'observed'),
        )
        graph.link(event, seq_record, 'has_sequence', index=seq_index)
        for coding_index, coding in enumerate(coding_rows):
            lo, hi = validate_interval(
                (coding['query_start'], coding['query_end']),
                len(seq),
                name='viral coding interval',
                allow_empty=False,
            )
            orientation = coding.get('orientation', '+')
            if orientation not in ('+', '-'):
                raise ValueError(f"Invalid viral coding orientation: {orientation!r}")
            expected_dna = seq[lo:hi] if orientation == '+' else reverse_complement_dna(seq[lo:hi])
            dna = coding.get('coding_sequence', expected_dna)
            if dna != expected_dna:
                raise ValueError("Viral coding sequence disagrees with its query interval and orientation")
            table = coding.get('translation_table', 1)
            validate_translation(
                dna, coding['amino_acids'], coding['observed_stop'],
                table=table, start=coding['complete_start'],
                allow_trailing_partial_codon=True,
            )
            ref_orfs = validate_json_rows(coding.get('reference_orfs', []), 'Viral reference ORFs')
            viral_refs = []
            seen_ref_keys = set()
            for ref in ref_orfs:
                ctx_dict = ref.get('reference_context')
                if isinstance(ctx_dict, Mapping):
                    ctx = ReferenceContext(**ctx_dict)
                    if ctx.key not in seen_ref_keys:
                        seen_ref_keys.add(ctx.key)
                        viral_refs.append(ctx)
            taxa = {ctx.taxon_id for ctx in viral_refs}
            if len(taxa) > 1:
                raise ValueError("Viral coding prediction has conflicting source taxa")
            viral_ref = viral_refs[0] if viral_refs else None
            cid = coding.get('id') or f"{row['id']}:coding:{coding_index}"
            coding_record = graph.record(
                'coding', cid, coding, status=coding.get('status', 'partial_CDS'),
            )
            graph.link(seq_record, coding_record, 'has_coding', index=coding_index)
            gene_names = tuple(sorted({r['gene_name'] for r in ref_orfs if r.get('gene_name')}))
            orf_ids = tuple(sorted({r['protein_id'] for r in ref_orfs if r.get('protein_id')}))
            graph.protein(
                coding_record, cid, coding['amino_acids'], 'viral',
                start=coding['complete_start'], stop=coding['observed_stop'],
                producer_reference=viral_ref if viral_ref is not None else reference,
                taxon_id=viral_ref.taxon_id if viral_ref is not None else reference.taxon_id,
                host_taxon_ids=(reference.taxon_id,),
                host_source='isovar_rna_alignment',
                gene_names=gene_names,
                orf_ids=orf_ids,
            )
    return graph.finish()


def _antigen_isoform(value, reference):
    targets = validate_json_rows(value.get('targets', []), 'Antigen isoform targets')
    target_by_tid = {}
    for target in targets:
        ref = target.get('reference')
        if not isinstance(ref, Mapping) or not isinstance(ref.get('transcript_id'), str):
            raise ValueError("Antigen isoform target requires a reference transcript_id")
        target_by_tid[ref['transcript_id']] = target
    isoforms = validate_json_rows(value.get('isoforms'), 'Antigen isoforms')
    partials = validate_json_rows(value.get('partial_sequences', []), 'Antigen partial sequences')
    index_unique_rows(isoforms + partials, 'id')
    support = value.get('support')
    if not isinstance(support, Mapping):
        raise ValueError("Antigen isoforms require a support record")
    validate_json_rows(support.get('witnesses', []), 'Antigen isoform witnesses')
    graph = _Snapshot(value, reference, value.get('source'))
    truncated = bool((value.get('discovery') or {}).get('truncated'))
    has_coding = any(row.get('coding') for row in isoforms + partials)
    event = graph.record(
        'event', 'antigen_isoforms',
        {k: v for k, v in value.items() if k not in ('isoforms', 'partial_sequences', 'support')},
        status='limited' if truncated else 'retained' if has_coding else 'zero_product',
    )
    evidence = graph.record(
        'evidence', 'original_rna', support, support='rna_sequence',
        scope={'sample': graph.sample, 'read_set': graph.source},
    )
    graph.link(evidence, event, 'supports_rna_sequence')
    groups = (('isoform', 'has_isoform', isoforms), ('partial_sequence', 'has_partial_sequence', partials))
    for record_kind, relation, rows in groups:
        for seq_index, row in enumerate(rows):
            seq = row.get('sequence')
            if not isinstance(seq, str) or not seq:
                raise ValueError("Antigen isoform entry requires a nonempty nucleotide sequence")
            if 'rna_support' in row:
                validate_rna_support_counts(row['rna_support'], name='Antigen isoform RNA support')
            coding_rows = validate_json_rows(row.get('coding', []), 'Antigen isoform coding predictions')
            seq_record = graph.record(
                record_kind, row['id'],
                {k: v for k, v in row.items() if k != 'coding'},
                status=row.get('sequence_status', 'observed'),
            )
            graph.link(event, seq_record, relation, index=seq_index)
            for coding_index, coding in enumerate(coding_rows):
                dna = extract_coding_sequence(seq, (coding['query_start'], coding['query_end']))
                table = coding.get('translation_table', 1)
                validate_translation(
                    dna, coding['amino_acids'], coding['observed_stop'],
                    table=table, start=coding['complete_start'],
                )
                cid = f"{row['id']}:coding:{coding_index}"
                coding_record = graph.record(
                    'coding', cid, coding, status=coding.get('status', 'partial_CDS'),
                )
                graph.link(seq_record, coding_record, 'has_coding', index=coding_index)
                transcript_ids = tuple(sorted(set(coding.get('transcript_ids', ()))))
                gene_ids = tuple(sorted(set(row.get('gene_ids', ()))))
                gene_names = tuple(sorted({
                    target_by_tid[tid]['gene_name']
                    for tid in transcript_ids
                    if tid in target_by_tid and target_by_tid[tid].get('gene_name')
                }))
                graph.protein(
                    coding_record, cid, coding['amino_acids'], 'antigen_isoform',
                    start=coding['complete_start'], stop=coding['observed_stop'],
                    gene_ids=gene_ids, gene_names=gene_names, transcript_ids=transcript_ids,
                )
    return graph.finish()


def _rna_candidates(value, reference):
    from .rna_candidates import RNACandidateSet

    candidate_set = RNACandidateSet.from_dict(value)
    graph = _Snapshot(value, reference, candidate_set.source)
    event = graph.record(
        'event', 'rna_candidates',
        {k: v for k, v in value.items() if k not in ('candidates', 'evidence_sets', 'unresolved')},
        status='limited' if candidate_set.limitations else 'retained' if candidate_set.candidates else 'zero_product',
    )
    for eid, payload in sorted(candidate_set.evidence_sets.items()):
        graph.add_evidence(eid, payload)
    for idx, item in enumerate(candidate_set.unresolved):
        unres = graph.record('unresolved', f'unresolved:{idx}', item, status=item.get('status') or item.get('state') or 'unresolved')
        graph.link(event, unres, 'has_unresolved', index=idx)
    origin_map = {
        'variant': 'reference_cds',
        'ncorf': 'nc_orf',
        'fusion': 'fusion',
        'viral': 'viral',
        'antigen_isoform': 'antigen_isoform',
    }
    for idx, candidate in enumerate(candidate_set.candidates):
        payload = candidate.to_dict()
        record = graph.record('hypothesis', candidate.candidate_id, payload, status=candidate.completeness)
        graph.link(event, record, 'has_hypothesis', index=idx)
        if candidate.rna_support.evidence_set_id is not None and candidate.rna_support.evidence_set_id in graph.evidence:
            graph.support(candidate.rna_support.to_dict(), record)
        if candidate.kind == 'sv':
            origin = 'sv_orf' if candidate.origin.get('sv_mode') == 'exploratory_orf' else 'sv_translation'
        else:
            origin = origin_map[candidate.kind]
        extra_kwargs = {}
        if origin == 'viral':
            ref_orfs = candidate.origin.get('reference_orfs') or ()
            viral_ref = None
            for ref in ref_orfs:
                ctx_dict = ref.get('reference_context') if isinstance(ref, Mapping) else None
                if isinstance(ctx_dict, Mapping):
                    viral_ref = ReferenceContext(**ctx_dict)
                    break
            extra_kwargs['producer_reference'] = viral_ref if viral_ref is not None else reference
            extra_kwargs['taxon_id'] = viral_ref.taxon_id if viral_ref is not None else reference.taxon_id
            extra_kwargs['host_taxon_ids'] = (reference.taxon_id,)
            extra_kwargs['host_source'] = 'isovar_rna_alignment'
        orf_ids = (candidate.orf_id,) if candidate.orf_id else ()
        graph.protein(
            record, candidate.candidate_id, candidate.amino_acids, origin,
            start=candidate.starts_at_reference_start, stop=candidate.ends_with_stop_codon,
            gene_ids=candidate.gene_ids, gene_names=candidate.gene_names,
            transcript_ids=candidate.transcript_ids, orf_ids=orf_ids,
            orf_kind=candidate.origin.get('orf_type'),
            **extra_kwargs,
        )
    return graph.finish()


def _declared_builds(schema, result):
    if schema in ('isovar.variant_rna_orfs.v1', 'isovar.variant_rna_orfs.v2'):
        return [result['variant']['reference_name']]
    if schema == 'isovar.viral_sequences.v1':
        assembly = (result.get('reference') or {}).get('assembly')
        return [assembly] if isinstance(assembly, str) and assembly and assembly != 'custom' else []
    if schema == 'isovar.antigen_isoforms.v1':
        builds = []
        assembly = (result.get('reference') or {}).get('assembly')
        if isinstance(assembly, str) and assembly and assembly != 'custom':
            builds.append(assembly)
        for target in validate_json_rows(result.get('targets', []), 'Antigen isoform targets'):
            ref = target.get('reference')
            if isinstance(ref, Mapping) and ref.get('reference_name'):
                builds.append(ref['reference_name'])
        return builds
    return [result['reference_name']]


def from_rna_result(result, *, reference):
    """Adapt native or offline RNA results without inferring protein expression.

    Parameters
    ----------
    result : dict
        An Isovar protein-hypotheses v2, SV ORF v4, SV reconstruction v5,
        fusion RNA v3, variant RNA ORF v1/v2, viral sequences v1, or antigen
        isoforms v1 result. Native SV results retain annotated-frame products
        and use the same exploratory-ORF mapping as compact v4 exports. A JSON
        round trip uses exactly the same mapping.
    reference : orfdata.ReferenceContext
        Explicit genomic reference. Recorded builds and complete ORF model
        contexts must agree. Unrecorded species/annotation remain caller claims.

    Returns
    -------
    orfdata.Proteome
        Every retained protein hypothesis, plus source-qualified producer
        records, RNA evidence, placements and unresolved outcomes. No grouping
        by amino-acid sequence and no observed translation evidence are added.
    """
    from .rna_candidates import RNACandidateSet, is_candidate_set_dict

    if isinstance(result, RNACandidateSet):
        result = result.to_dict()
    if not isinstance(result, Mapping):
        raise ValueError("Expected an Isovar RNA result JSON object")
    if not isinstance(reference, ReferenceContext) or not reference.is_genomic:
        raise ValueError("A genomic ORFdata ReferenceContext is required")
    if is_candidate_set_dict(result):
        ref_name = result.get('reference_name')
        if isinstance(ref_name, str) and ref_name and ref_name != reference.genome_build:
            raise ValueError(f"Isovar build {ref_name!r} conflicts with {reference.genome_build!r}")
        return _rna_candidates(result, reference)
    schema = result.get('schema')
    if schema == 'isovar.protein_hypotheses.v2':
        return from_protein_hypotheses(result, reference=reference)
    handlers = {
        'isovar.sv_rna_orfs.v4': _sv,
        'isovar.variant_rna_orfs.v1': _variant,
        'isovar.variant_rna_orfs.v2': _variant,
        'isovar.fusion_rna.v3': _fusion,
        'isovar.sv_rna_candidates.v5': _native_sv,
        'isovar.viral_sequences.v1': _viral,
        'isovar.antigen_isoforms.v1': _antigen_isoform,
    }
    if schema not in handlers:
        raise ValueError(f"Unsupported Isovar RNA result schema {schema!r}; supported: "
                         + ", ".join(sorted(handlers) + ['isovar.protein_hypotheses.v2']))
    try:
        for build in _declared_builds(schema, result):
            if build != reference.genome_build:
                raise ValueError(f"Isovar build {build!r} conflicts with {reference.genome_build!r}")
        return handlers[schema](result, reference)
    except (KeyError, TypeError) as error:
        raise ValueError(f"Malformed {schema} result: {error}") from error
