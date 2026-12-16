"""Preserve RNA producer hypotheses and evidence in ORFdata snapshots.

All Isovar RNA inputs flow through :class:`isovar.RNACandidateSet` via
:func:`isovar.candidates_from_result`, keeping one unified validation and
protein-mapping path across all six target families.
"""

from collections.abc import Mapping
from hashlib import sha256

from orfdata import (
    ProducerInfo,
    ProducerLink,
    ProteinSequence,
    Proteome,
    ReferenceContext,
)

from .proteome import (
    PROTEIN_TARGET,
    producer_record,
    rna_support_link,
)
from .rna_evidence import canonical_json
from .rna_validation import (
    validate_evidence_scope,
    validate_rna_evidence_set,
)


_KIND_TO_ORIGIN = {
    'variant': 'reference_cds',
    'ncorf': 'nc_orf',
    'fusion': 'fusion',
    'viral': 'viral',
    'antigen_isoform': 'antigen_isoform',
}


class _Snapshot:
    """Build one source-qualified record graph without selecting a protein."""

    def __init__(self, payload, reference, *, sample_id, source, version=None):
        self.reference = reference
        self.sample, self.source = validate_evidence_scope(sample_id, source)
        self.schema = 'rna_candidates'
        self.digest = sha256(canonical_json(payload).encode()).hexdigest()
        self.version = version
        self.records, self.links, self.proteins, self.evidence = [], [], [], {}

    def record(self, kind, native_id, payload, **kwargs):
        record = producer_record(
            kind,
            self.digest + ':' + native_id,
            payload,
            self.sample,
            self.source,
            schema_version=self.schema,
            **kwargs,
        )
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
        # Evidence set IDs are already content-scoped to (sample, source), so
        # omitting the per-result digest lets Proteome.merge detect conflicting
        # evidence sets across repeated runs of the same sample and source.
        record = producer_record(
            'evidence',
            evidence_id,
            payload,
            self.sample,
            self.source,
            schema_version=self.schema,
            support='rna_sequence',
            scope={'sample': self.sample, 'read_set': self.source},
        )
        self.records.append(record)
        self.evidence[evidence_id] = record
        return record

    def support(self, support, target):
        link = rna_support_link(support, target, self.evidence)
        if link is not None:
            self.links.append(link)

    def protein(
        self,
        record,
        native_id,
        amino,
        origin,
        *,
        start,
        stop,
        producer_reference=None,
        taxon_id=None,
        **identities,
    ):
        effective_reference = self.reference if producer_reference is None else producer_reference
        effective_taxon = self.reference.taxon_id if taxon_id is None else taxon_id
        producer = ProducerInfo(
            origin=origin,
            method='rna_assembly',
            tool='isovar',
            native_id=native_id,
            tool_version=self.version,
            exporter='isovar',
            sample_id=self.sample,
            run_id=self.source,
            reference=effective_reference,
            source_sha256=self.digest,
            start_complete=start,
            stop_complete=stop,
            **identities,
        )
        protein = ProteinSequence.from_producer(amino, taxon_id=effective_taxon, producer=producer)
        self.proteins.append(protein)
        self.links.append(ProducerLink(record.key, protein.accession, PROTEIN_TARGET, 'has_sequence'))

    def finish(self):
        return Proteome.from_proteins(
            self.proteins,
            reference=self.reference,
            records=self.records,
            links=self.links,
        )


def _validate_reference_agreement(candidate_set, reference):
    builds = list(candidate_set.metadata.get('declared_builds') or ())
    if candidate_set.reference_name:
        builds.append(candidate_set.reference_name)
    for build in builds:
        if isinstance(build, str) and build and build != reference.genome_build:
            raise ValueError(f"Isovar build {build!r} conflicts with {reference.genome_build!r}")
    for ctx_dict in candidate_set.metadata.get('model_reference_contexts') or ():
        if ReferenceContext(**ctx_dict).key != reference.key:
            raise ValueError("ORF model reference context conflicts with the supplied reference")
    releases = candidate_set.metadata.get('ensembl_releases') or ()
    if releases and reference.annotation_name == 'Ensembl' and reference.annotation_version is not None:
        recorded = sorted({str(r) for r in releases if r})
        if recorded and recorded != [str(reference.annotation_version)]:
            raise ValueError(
                f"Isovar export used Ensembl release {', '.join(recorded)}, "
                f"but the reference context says {reference.annotation_version}"
            )


def _rna_candidates(candidate_set, reference):
    payload = candidate_set.to_dict()
    version = candidate_set.metadata.get('isovar_version')
    graph = _Snapshot(
        payload,
        reference,
        sample_id=candidate_set.sample_id,
        source=candidate_set.source,
        version=version if isinstance(version, str) and version else None,
    )
    event = graph.record(
        'event',
        'rna_candidates',
        {k: v for k, v in payload.items() if k not in ('candidates', 'evidence_sets', 'unresolved')},
        status=(
            'limited'
            if candidate_set.limitations
            else 'retained'
            if candidate_set.candidates
            else 'zero_product'
        ),
    )
    for eid, ev_payload in sorted(candidate_set.evidence_sets.items()):
        graph.add_evidence(eid, ev_payload)
    for idx, item in enumerate(candidate_set.unresolved):
        unres = graph.record(
            'unresolved',
            f'unresolved:{idx}',
            item,
            status=item.get('status') or item.get('state') or 'unresolved',
        )
        graph.link(event, unres, 'has_unresolved', index=idx)
    for idx, candidate in enumerate(candidate_set.candidates):
        cand_payload = candidate.to_dict()
        record = graph.record('hypothesis', candidate.candidate_id, cand_payload, status=candidate.completeness)
        graph.link(event, record, 'has_hypothesis', index=idx)
        if candidate.rna_support.evidence_set_id is not None and candidate.rna_support.evidence_set_id in graph.evidence:
            graph.support(candidate.rna_support.to_dict(), record)
        if candidate.kind == 'sv':
            origin = 'sv_orf' if candidate.origin.get('sv_mode') == 'exploratory_orf' else 'sv_translation'
        else:
            origin = _KIND_TO_ORIGIN[candidate.kind]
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
            record,
            candidate.candidate_id,
            candidate.amino_acids,
            origin,
            start=candidate.starts_at_reference_start,
            stop=candidate.ends_with_stop_codon,
            gene_ids=candidate.gene_ids,
            gene_names=candidate.gene_names,
            transcript_ids=candidate.transcript_ids,
            orf_ids=orf_ids,
            orf_kind=candidate.origin.get('orf_type'),
            **extra_kwargs,
        )
    return graph.finish()


def from_rna_result(result, *, reference):
    """Adapt any Isovar RNA result to an ORFdata Proteome via :class:`isovar.RNACandidateSet`.

    Parameters
    ----------
    result : RNACandidateSet or dict
        An :class:`isovar.RNACandidateSet`, its plain JSON dict, or any
        per-family Isovar RNA result dict (normalized via
        :func:`isovar.candidates_from_result`).
    reference : orfdata.ReferenceContext
        Explicit genomic reference. Recorded builds, Ensembl releases, and
        ORF model reference contexts must agree.

    Returns
    -------
    orfdata.Proteome
        Every retained protein hypothesis, plus source-qualified producer
        records, RNA evidence, and unresolved outcomes.
    """
    from .rna_candidates import RNACandidateSet, candidates_from_result

    if not isinstance(reference, ReferenceContext) or not reference.is_genomic:
        raise ValueError("A genomic ORFdata ReferenceContext is required")
    if not isinstance(result, (RNACandidateSet, Mapping)):
        raise ValueError("Expected an RNACandidateSet or Isovar RNA result JSON object")
    candidate_set = candidates_from_result(result)
    _validate_reference_agreement(candidate_set, reference)
    return _rna_candidates(candidate_set, reference)
