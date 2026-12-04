"""Mutation-supporting RNA interpreted in supplied, validated reference ORFs.

An ORFdata TranscriptORF can describe an ordinary CDS or a noncanonical ORF
on a noncoding transcript. Its reference observations supply a frame hypothesis,
not evidence that this sample initiates translation or produces a protein.
"""

from dataclasses import asdict
import os
from typing import Any

from orfdata import ReferenceContext as ORFReferenceContext
from varcode import ContigResolver, load_vcf

from .dna import reverse_complement_dna
from .contig_resolution import resolve_reference_contig, variant_reference_name, variant_source_contig
from .coding_interval_support import AlleleReadTiling
from .genetic_code import genetic_code_by_id, translate_cdna_with_initiator
from .known_variants import KnownVariants
from .protein_sequence_creator import ProteinSequenceCreator
from .protein_window_comparison import compare_protein_windows, reference_window_stop
from .reference_context import ReferenceContext
from .reference_sequence_key import ReferenceSequenceKey
from .rna_evidence import EvidenceSets, content_identifier
from .transcript_edit_helpers import categorize_transcript_assembly_edits_from_translation
from .translation import Translation
from .variant_read_assessment import assemble_variant_reads
from .translation_helpers import find_mutant_amino_acid_interval
from .variant_helpers import (
    NoExonicReferenceBases, interbase_range_affected_by_variant_on_transcript,
    require_literal_variant, trim_variant,
)
from .variant_orf_helpers import match_variant_sequence_to_reference_context


SCHEMA = 'isovar.variant_rna_orfs.v2'


def variant_orf_translation_table(candidate, reference, *, schema):
    """Read the decoding table from a native variant-ORF export.

    Parameters
    ----------
    candidate : dict
        Exported protein candidate. V2 requires an effective integer table and
        provenance consistent with its source reference.
    reference : dict
        The candidate's model ``reference`` record, whose declared table is
        preserved independently of the effective decoding table.
    schema : str
        Native export schema. Historical v1 retains its original source-table
        convention, including None (standard decoding); it is not re-inferred.

    Returns
    -------
    int or None
        Validated table ID, or the historical v1 undeclared-code value.
    """
    declared = reference['translation_table']
    if declared is not None:
        genetic_code_by_id(declared)
    if schema == 'isovar.variant_rna_orfs.v1':
        table = declared
    elif schema == SCHEMA:
        table = candidate.get('translation_table')
        if type(table) is not int:
            raise ValueError('Native ORF candidate requires an integer translation_table')
        source = 'reference_context' if declared is None else 'orf_model'
        if candidate.get('translation_table_source') != source or (declared is not None and table != declared):
            raise ValueError('Native ORF translation table disagrees with its source declaration/provenance')
    else:
        raise ValueError('Unsupported native variant-ORF schema: %r' % schema)
    if table is not None:
        genetic_code_by_id(table)
    return table


def _context(variant, reference, size, resolved_contig):
    """Use the selected ORF frame without changing its parent's annotation."""
    if resolved_contig is None:
        return None, None, 'unresolved_reference_contig'
    if reference.contig != resolved_contig:
        return None, None, 'outside_reference_locus'
    if not reference.start_complete or not reference.stop_complete:
        return None, None, 'incomplete_reference_orf'
    try:
        start, end = interbase_range_affected_by_variant_on_transcript(
            variant, reference.transcript)
    except NoExonicReferenceBases:
        return None, None, 'no_exonic_reference_bases'
    if start < reference.start + 3:
        return None, None, ('reference_start_affected' if end > reference.start
                            else 'outside_reference_orf')
    if start >= reference.end:
        return None, None, 'outside_reference_orf'
    key = ReferenceSequenceKey.from_variant_and_transcript(variant, reference.transcript, size)
    if key is None:
        return None, None, 'reference_sequence_or_allele_unresolved'
    prefix_start = start - len(key.sequence_before_variant_locus)
    contains_start = prefix_start <= reference.start
    offset = reference.start - prefix_start if contains_start else (reference.start - prefix_start) % 3
    first_amino = max(0, (prefix_start + offset - reference.start) // 3)
    before_amino = (start - reference.start) // 3
    context = ReferenceContext(
        strand=reference.strand,
        sequence_before_variant_locus=key.sequence_before_variant_locus,
        sequence_at_variant_locus=key.sequence_at_variant_locus,
        sequence_after_variant_locus=key.sequence_after_variant_locus,
        offset_to_first_complete_codon=offset,
        contains_start_codon=contains_start,
        overlaps_start_codon=prefix_start < reference.start + 3,
        contains_five_prime_utr=prefix_start < reference.start,
        amino_acids_before_variant=reference.protein_sequence[first_amino:before_amino],
        variant=variant, transcripts=[reference.transcript],
        translation_table=reference.translation_table)
    return context, (start, end), None


def _tiling(sequence, strand):
    """Place an assembled sequence's reads on its transcript-oriented cDNA."""
    if strand == '-':
        return AlleleReadTiling(sequence.reads, reverse_complement_dna(sequence.sequence),
                                len(sequence.suffix), strand)
    return AlleleReadTiling(sequence.reads, sequence.sequence, len(sequence.prefix), strand)


def _serialize_variant(variant):
    return dict(
        reference_name=variant.reference_name,
        contig=variant.contig,
        start=variant.start,
        ref=variant.ref,
        alt=variant.alt,
        short_description=variant.short_description,
    )


def _variant_sort_key(variant):
    return (variant.contig, variant.start, variant.ref, variant.alt)


def _coerce_variants(variants, *, genome):
    if variants is None:
        return (), None
    source_label = None
    if isinstance(variants, (str, os.PathLike)):
        source_label = os.fspath(variants)
        loaded = load_vcf(source_label, genome=genome)
        items = tuple(loaded)
    else:
        items = tuple(variants)
    for v in items:
        require_literal_variant(v)
    return items, source_label


def _resolve_known_variants(variant, *, germline_variants, co_somatic_variants, known_variants):
    if known_variants is not None and (germline_variants is not None or co_somatic_variants is not None):
        raise ValueError(
            "Pass either known_variants or germline_variants/co_somatic_variants, not both"
        )
    if known_variants is not None:
        if not isinstance(known_variants, KnownVariants):
            raise TypeError(
                f"known_variants must be a KnownVariants instance, got {type(known_variants).__name__}"
            )
        if known_variants.origin(variant) == "germline":
            raise ValueError(
                f"Focal variant {variant.short_description} cannot be in known_variants.germline"
            )
        somatic = tuple(known_variants.somatic)
        if variant not in known_variants.somatic:
            known_variants = KnownVariants(somatic=(variant, *somatic), germline=known_variants.germline)
        return known_variants, None
    if germline_variants is None and co_somatic_variants is None:
        return None, None
    germline, germline_source = _coerce_variants(germline_variants, genome=variant.genome)
    co_somatic, _ = _coerce_variants(co_somatic_variants, genome=variant.genome)
    somatic = tuple(dict.fromkeys((variant, *co_somatic)))
    return KnownVariants(somatic=somatic, germline=germline), germline_source


def _candidate_edit_provenance(translation, transcript, known_variants):
    focal = translation.reference_context.variant
    categories = categorize_transcript_assembly_edits_from_translation(
        translation, transcript, known_variants
    )
    edit_records: list[dict[str, Any]] = []
    germline_by_key = {}
    co_somatic_by_key = {}
    unexplained_count = 0
    for category, edits in categories.items():
        for edit in edits:
            source_variant = edit.source_variant
            if source_variant is None:
                origin = "unexplained"
                unexplained_count += 1
            elif source_variant == focal:
                origin = "nominated_variant"
            elif category == "known_germline":
                origin = "germline_variant"
                germline_by_key[_variant_sort_key(source_variant)] = source_variant
            else:
                origin = "co_somatic_variant"
                co_somatic_by_key[_variant_sort_key(source_variant)] = source_variant
            edit_records.append(dict(
                transcript_id=edit.transcript_id,
                cdna_interval=[edit.cdna_start, edit.cdna_end],
                alt_bases=edit.alt_bases,
                origin=origin,
                variant=None if source_variant is None else _serialize_variant(source_variant),
            ))
    edit_records.sort(key=lambda r: (r["transcript_id"], r["cdna_interval"][0], r["cdna_interval"][1], r["origin"]))
    phased_germline = [_serialize_variant(germline_by_key[k]) for k in sorted(germline_by_key)]
    phased_co_somatic = [_serialize_variant(co_somatic_by_key[k]) for k in sorted(co_somatic_by_key)]
    return edit_records, phased_germline, phased_co_somatic, unexplained_count


def _candidate(sequence, tiling, context, locus, reference, model_id, rna_id, evidence, creator,
               known_variants=None):
    framed = match_variant_sequence_to_reference_context(
        sequence, context, creator.min_transcript_prefix_length,
        creator.max_transcript_mismatches, creator.count_mismatches_after_variant)
    if framed is None:
        return None
    cdna, offset = framed.cdna_sequence, framed.offset_to_first_complete_codon
    reference_prefix_start = locus[0] - len(framed.reference_cdna_sequence_before_variant)
    starts = reference_prefix_start <= reference.start
    if starts and cdna[offset:offset + 3] != reference.start_codon:
        return None
    table = context.translation_table
    protein, stop = translate_cdna_with_initiator(
        cdna[offset:], translation_table=table, starts_at_reference_start=starts)
    if creator.protein_sequence_length and len(protein) > creator.protein_sequence_length:
        protein, stop = protein[:creator.protein_sequence_length], False
    begin, end = framed.variant_cdna_interval_start, framed.variant_cdna_interval_end
    mutation_start, mutation_end, frameshift = find_mutant_amino_acid_interval(
        cdna, offset, begin, end, len(context.sequence_at_variant_locus), len(protein))
    if stop and mutation_start == len(protein):
        # A focal premature stop has no amino-acid residue to highlight.
        mutation_end = mutation_start
    contains = (0 < mutation_start <= len(protein) if mutation_start == mutation_end and stop else
                0 < mutation_start < len(protein) if mutation_start == mutation_end
                else mutation_start < len(protein))
    if not contains:
        return None
    counterfactual = cdna[:begin] + context.sequence_at_variant_locus + cdna[end:]
    counter_protein, counter_stop = translate_cdna_with_initiator(
        counterfactual[offset:], translation_table=table, starts_at_reference_start=starts)
    delta = len(context.sequence_at_variant_locus) - (end - begin)
    comparison_limit = max(0, len(protein) + (delta // 3 if delta % 3 == 0 else 0))
    counter_stop = reference_window_stop(counter_protein, counter_stop, comparison_limit, stop)
    counter_protein = counter_protein[:comparison_limit]
    reference_codon_start = max(reference.start, reference_prefix_start +
                                (reference.start - reference_prefix_start) % 3)
    reference_end = min(reference.end, locus[1] + len(cdna) - end)
    reference_window, reference_stop = translate_cdna_with_initiator(
        reference.transcript_sequence[reference_codon_start:reference_end],
        translation_table=table, starts_at_reference_start=reference_codon_start == reference.start)
    reference_stop = reference_window_stop(reference_window, reference_stop, comparison_limit, stop)
    reference_window = reference_window[:comparison_limit]
    comparison_options = dict(allele_length_delta=delta, frameshift=frameshift, stop=stop)
    annotation_comparison = compare_protein_windows(
        reference_window, protein, (mutation_start, mutation_end), reference_stop=reference_stop, **comparison_options)
    focal_comparison = compare_protein_windows(
        counter_protein, protein, (mutation_start, mutation_end), reference_stop=counter_stop, **comparison_options)
    shift = tiling.variant_start - begin
    if tiling.sequence[shift:shift + len(cdna)] != cdna:
        raise ValueError('Framed RNA does not map back to the original assembly')
    coding_end = offset + 3 * (len(protein) + int(stop))
    # Exact single-read spans and fragment tiling are separate measurements.
    support = tiling.interval_support((shift + offset, shift + coding_end), evidence.support)
    translation = Translation(
        amino_acids=protein,
        contains_mutation=contains,
        frameshift=frameshift,
        ends_with_stop_codon=stop,
        mutation_start_idx=mutation_start,
        mutation_end_idx=mutation_end,
        untrimmed_variant_sequence=sequence,
        reference_context=context,
        variant_orf=framed,
    )
    observed_edits, phased_germline, phased_co_somatic, unexplained_count = (
        _candidate_edit_provenance(translation, reference.transcript, known_variants)
    )
    return dict(
        candidate_id=content_identifier('orf_candidate', [model_id, rna_id, cdna, offset, table, protein]),
        model_id=model_id, rna_candidate_id=rna_id, orf_id=reference.orf_id,
        transcript_id=reference.transcript_id, gene_name=reference.gene_name,
        nucleotide_sequence=cdna, coding_interval=[offset, coding_end],
        translation_table=table,
        translation_table_source='reference_context' if reference.translation_table is None else 'orf_model',
        variant_cdna_interval=[begin, end], protein_sequence=protein,
        mutation_interval=[mutation_start, mutation_end], frameshift=frameshift,
        starts_at_reference_start=starts, ends_with_stop_codon=stop,
        sequence_extent='complete_coding_candidate' if starts and stop else 'partial_coding_candidate',
        reference_protein_window=reference_window,
        reference_protein_start_0based=(reference_codon_start - reference.start) // 3,
        reference_allele_counterfactual_protein=counter_protein,
        reference_stop_in_context=reference_stop, reference_allele_counterfactual_stop=counter_stop,
        annotation_comparison=annotation_comparison, focal_allele_comparison=focal_comparison,
        focal_amino_acid_change=(None if focal_comparison['status'] == 'unresolved' else
                                focal_comparison['status'] == 'amino_acid_divergent'),
        comparison_scope='focal allele replaced on the same observed RNA background',
        mismatches_before_variant=framed.num_mismatches_before_variant,
        mismatches_after_variant=framed.num_mismatches_after_variant,
        observed_edits=observed_edits,
        phased_germline_variants=phased_germline,
        phased_co_somatic_variants=phased_co_somatic,
        unexplained_edit_count=unexplained_count,
        rna_support=evidence.support(sequence.reads), coding_support=support,
        initiation_observed=False, translation_observed=False,
        evidence_state='reference_orf_frame_on_mutation_supporting_rna')


def reconstruct_variant_orfs(variant, read_evidence, reference_orfs, *, sample_id, source,
                             protein_sequence_creator=None, assembly_mode="configured",
                             germline_variants=None, co_somatic_variants=None,
                             known_variants=None):
    """Reconstruct local RNA candidates in supplied ORFdata coding frames.

    Parameters
    ----------
    variant : varcode.Variant
        Literal small variant. Structural events use ``reconstruct_sv_rna``.
    read_evidence : ReadEvidence
        Original observations grouped by their focal allele.
    reference_orfs : iterable of orfdata.TranscriptORF
        Sequence-validated models, including ordinary CDS competitors. No
        catalogue download, canonical-CDS filter or strongest-frame choice.
    sample_id, source : str
        Independent RNA sample and library identities for evidence accounting.
    protein_sequence_creator : ProteinSequenceCreator, optional
        Assembly, matching and local protein-window budgets. Its protein-count
        cap does not discard models or RNA alternatives in this assessment.
    assembly_mode : {"configured", "read_contexts"}
        Shared local assembly policy; read contexts avoid overlap extension.
    germline_variants : varcode.VariantCollection, iterable of varcode.Variant, path-like or None
        Optional matched normal germline variants (or VCF path) used to
        attribute cis germline edits observed on the assembled RNA (#768).
    co_somatic_variants : varcode.VariantCollection, iterable of varcode.Variant, path-like or None
        Optional co-somatic variants (or VCF path) used to attribute cis
        co-somatic edits (such as MNVs or multi-codon haplotypes) observed on
        the same assembled RNA (#768).
    known_variants : KnownVariants, optional
        Pre-constructed somatic/germline background collection. Mutually
        exclusive with ``germline_variants`` and ``co_somatic_variants``.

    Returns
    -------
    dict
        JSON-ready RNA/model/protein candidates, phasing provenance, and scoped
        original witnesses. Missing candidates and unresolved models remain
        explicit. Reference frame assignment does not establish initiation,
        translation or HLA display.
    """
    require_literal_variant(variant)
    from . import __version__
    if (read_evidence.trimmed_base1_start, read_evidence.trimmed_ref,
            read_evidence.trimmed_alt) != trim_variant(variant):
        raise ValueError('Read evidence does not describe the supplied variant')
    if not sample_id or not source:
        raise ValueError('sample_id and source are required')
    known, germline_source = _resolve_known_variants(
        variant,
        germline_variants=germline_variants,
        co_somatic_variants=co_somatic_variants,
        known_variants=known_variants,
    )
    creator = protein_sequence_creator or ProteinSequenceCreator(max_protein_sequences_per_variant=0)
    references = list(reference_orfs)
    resolver = ContigResolver(tuple(dict.fromkeys(reference.contig for reference in references)) or None,
                              reference_name=variant_reference_name(variant))
    resolution = resolve_reference_contig(resolver, variant_source_contig(variant))
    variant_context = ORFReferenceContext.from_genome(variant.genome)
    transcripts, all_transcripts = {}, {}
    for reference in references:
        if reference.context.key != variant_context.key:
            raise ValueError('Variant and ORF reference contexts differ')
        transcript = reference.transcript
        prior = all_transcripts.get(transcript.id)
        if prior is not None and (prior.contig != transcript.contig or prior.strand != transcript.strand or
                                  prior.sequence != transcript.sequence or
                                  prior.exon_intervals != transcript.exon_intervals):
            raise ValueError('Ambiguous supplied transcript identity')
        all_transcripts[transcript.id] = transcript
        if reference.contig == resolution.resolved_name:
            transcripts[transcript.id] = transcript
    evidence = EvidenceSets([sample_id, source])
    reads = list(read_evidence.alt_reads)
    assembly = assemble_variant_reads(variant, reads, transcripts.values(), creator=creator, mode=assembly_mode)
    sequences = assembly.compatible_sequences
    classified = assembly.compatible_reads + assembly.unmatched_reads
    excluded = assembly.unmatched_reads
    records = assembly.candidate_records(evidence)
    sequence_ids = {id(sequence): row['rna_candidate_id'] for sequence, row in records}
    rna_rows = [row for _, row in records]
    models, candidates = [], []
    size = max(creator._cdna_sequence_length, creator.min_transcript_prefix_length)
    seen_models = set()
    tilings = {}  # the reads of an RNA sequence are placed once per strand, not once per ORF model
    for reference in references:
        model = reference.to_dict()
        model_id = content_identifier('orf_model', model)
        if model_id in seen_models:
            raise ValueError('Duplicate supplied ORF model')
        seen_models.add(model_id)
        context, locus, reason = _context(variant, reference, size, resolution.resolved_name)
        matching_sequences = [s for s in sequences if reference.transcript_id in
                              (s.compatible_transcript_ids or ())]
        accepted = []
        if context is not None:
            for sequence in matching_sequences:
                key = id(sequence), reference.strand
                if key not in tilings:
                    tilings[key] = _tiling(sequence, reference.strand)
                candidate = _candidate(sequence, tilings[key], context, locus, reference, model_id,
                                       sequence_ids[id(sequence)], evidence, creator,
                                       known_variants=known)
                if candidate is not None:
                    accepted.append(candidate)
        if not accepted and reason is None:
            reason = ('no_alt_reads' if not reads else
                      'no_compatible_rna_reads' if not any(
                          reference.transcript_id in (r.compatible_transcript_ids or ()) for r in classified)
                      else 'no_rna_sequence_passed_coverage_and_assembly' if not matching_sequences
                      else 'no_retained_rna_frame_match')
        models.append(dict(model_id=model_id, reference=model,
                           state='rna_frame_candidates' if accepted else 'unresolved',
                           reason=None if accepted else reason,
                           compatible_rna_candidate_count=len(matching_sequences),
                           candidate_ids=[c['candidate_id'] for c in accepted]))
        candidates.extend(accepted)
    candidates = list({c['candidate_id']: c for c in candidates}.values())
    candidates.sort(key=lambda c: (-c['rna_support']['fragments'], -len(c['protein_sequence']), c['candidate_id']))
    obs_germline = {
        (v['contig'], v['start'], v['ref'], v['alt']): v
        for c in candidates for v in c['phased_germline_variants']
    }
    obs_co_somatic = {
        (v['contig'], v['start'], v['ref'], v['alt']): v
        for c in candidates for v in c['phased_co_somatic_variants']
    }
    phasing_context = dict(
        supplied=known is not None,
        num_germline_variants=len(known.germline) if known is not None else 0,
        num_co_somatic_variants=(
            sum(1 for v in known.somatic if v != variant) if known is not None else 0
        ),
        germline_source=germline_source,
        observed_germline_variants=[obs_germline[k] for k in sorted(obs_germline)],
        observed_co_somatic_variants=[obs_co_somatic[k] for k in sorted(obs_co_somatic)],
    )
    return dict(schema=SCHEMA, producer=dict(name='isovar', version=__version__),
                sample_id=sample_id, source=source,
                reference_contig_resolution=asdict(resolution),
                variant=dict(reference_name=variant.reference_name, contig=variant.contig,
                             start=variant.start, ref=variant.ref, alt=variant.alt),
                assembly_state=assembly.state, assembly_mode=assembly.mode,
                settings=creator.settings(), phasing_context=phasing_context,
                allele_support=evidence.support(reads),
                protein_candidate_limit_applied=None,
                reference_incompatible_support=evidence.support(excluded),
                rna_candidates=rna_rows, models=models, protein_candidates=candidates,
                evidence_sets=evidence.sets,
                limitations=['Local allele-centred assembly; no whole-transcript discovery claim.',
                             'Reference ORF evidence is not mutant initiation or translation evidence.'])
