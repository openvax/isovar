"""Every protein hypothesis for small variants, with scoped RNA evidence.

`export_protein_hypotheses` turns `run_isovar` results into one JSON-ready
exchange format, ``isovar.protein_hypotheses.v2``. It keeps every protein
Isovar reconstructed for each variant, in Isovar's ranked order, and every
nucleotide translation behind each protein, so synonymous cDNAs stay distinct.
Every support is the RNA support record (reads, fragments, UMIs and cells; see
`isovar.rna_evidence.rna_support`) plus an evidence set ID; each set's hashed
read identities are stored once, so consumers can combine evidence without
counting a read twice. The export selects nothing:
ranking and filtering stay later policies, and recorded filter outcomes are
reported, not applied.
"""

from collections.abc import Mapping
import csv
import gzip
from pathlib import Path

from . import __version__
from .coding_interval_support import coding_interval_support
from .json_files import json_stem, write_json
from .rna_validation import validate_translation
from .protein_differences import summarize_protein_differences
from .protein_reference_comparison import reference_comparison
from .protein_sequence_helpers import covered_protein_groups
from .read_identity import source_read_ids
from .read_metadata import unique_header_entries
from .rna_candidate_support import (
    candidate_catalog,
    score_fragments,
    validate_comparison_settings,
)
from .rna_evidence import (
    SUPPORT_COLUMNS,
    ScopedEvidenceSets,
    content_identifier,
    support_columns,
)
from .transcript_edit_helpers import (
    categorize_transcript_assembly_edits_from_translation,
)
from .translation_helpers import starts_at_annotated_start_codon
from .variant_initiation import INITIATION_COLUMNS, initiation_columns, translation_initiation

SCHEMA = "isovar.protein_hypotheses.v2"
COMPACT_SCHEMA = "isovar.protein_hypotheses.compact.v1"

_EFFECT_FIELDS = ("gene_name", "gene_id", "transcript_id", "transcript_name", "modifies_protein_sequence")


def literal_variant_record(variant):
    """Serialize a literal nomination without changing its coordinate convention.

    Parameters
    ----------
    variant : varcode.Variant
        Literal allele and its declared reference identity.

    Returns
    -------
    dict
        Reference name, contig, original 1-based start, REF, ALT and description.
    """
    return dict(reference_name=variant.reference_name, contig=variant.contig, start=variant.start,
                ref=variant.ref, alt=variant.alt, description=variant.short_description)


def variant_event_id(variant):
    """Identify a literal allele in its declared reference.

    Parameters
    ----------
    variant : varcode.Variant
        Literal allele and its declared reference identity.

    Returns
    -------
    str
        Content identifier over reference, contig, start, REF and ALT.
    """
    return content_identifier("variant", [variant.reference_name, variant.contig, variant.start,
                                          variant.ref, variant.alt])


def validate_translation_sequence(translation):
    """The exported cDNA, frame and protein must agree (a length cap may shorten the protein).

    Parameters
    ----------
    translation : Translation
        Observed coding context, focal interval and its retained references.

    Returns
    -------
    None
        Raises ValueError when observed cDNA, frame, amino acids or stop state disagree.
    """
    orf = translation.variant_orf
    try:
        validate_translation(
            orf.cdna_sequence[orf.offset_to_first_complete_codon:],
            translation.amino_acids,
            translation.ends_with_stop_codon,
            table=translation.reference_context.translation_table,
            start=False,
            allow_truncated=True,
        )
    except ValueError as error:
        raise ValueError("Translation cDNA, frame and amino acids disagree") from error


def translation_edit_records_and_descriptions(translation, known_variants):
    """Return observed transcript edit records and a source-event description map."""
    focal = translation.reference_context.variant
    rows = set()
    descriptions = {}
    for transcript in getattr(translation.reference_context, "transcripts", ()) or ():
        categories = categorize_transcript_assembly_edits_from_translation(
            translation, transcript, known_variants)
        for category, edits in categories.items():
            for edit in edits:
                source = edit.source_variant
                origin = ("unexplained" if source is None else "nominated_variant" if source == focal
                          else "germline_variant" if category == "known_germline" else "co_somatic_variant")
                source_id = None if source is None else variant_event_id(source)
                if source_id is not None:
                    descriptions[source_id] = source.short_description
                rows.add((edit.transcript_id, edit.cdna_start, edit.cdna_end, edit.alt_bases, origin, source_id))
    records = [dict(transcript_id=t, cdna_interval=[a, b], alt_bases=alt, origin=origin, source_event_id=source)
               for t, a, b, alt, origin, source in sorted(rows, key=lambda row: row[:5])]
    return records, descriptions


def translation_edit_records(translation, known_variants):
    """Each difference from each transcript, with the supplied variant it is, if any.

    Parameters
    ----------
    translation : Translation
        Observed coding context, focal interval and its retained references.
    known_variants : KnownVariantCollection or None
        Supplied somatic/germline background used for edit attribution.

    Returns
    -------
    list of dict
        Transcript-local half-open edit intervals and source-event identities.
        Unattributed differences remain unexplained.
    """
    records, _ = translation_edit_records_and_descriptions(translation, known_variants)
    return records


def _translation(translation, event_id, evidence, known_variants, labels):
    validate_translation_sequence(translation)
    orf, context = translation.variant_orf, translation.reference_context
    transcripts = sorted(context.transcripts, key=lambda t: t.id)
    offset, cdna = orf.offset_to_first_complete_codon, orf.cdna_sequence
    translated = 3 * (len(translation.amino_acids) + int(translation.ends_with_stop_codon))
    edits, descriptions = translation_edit_records_and_descriptions(translation, known_variants)
    return dict(
        translation_id=content_identifier("translation", [
            event_id, cdna, offset, [t.id for t in transcripts], translation.amino_acids,
            context.translation_table]),
        nucleotide_sequence=cdna, nucleotide_sequence_id=content_identifier("nt", cdna),
        translated_interval=[offset, offset + translated],
        variant_cdna_interval=[orf.variant_cdna_interval_start, orf.variant_cdna_interval_end],
        starts_at_annotated_start_codon=starts_at_annotated_start_codon(translation),
        **translation_initiation(translation),
        reference_context=dict(
            strand=context.strand, transcript_ids=[t.id for t in transcripts],
            transcript_names=[getattr(t, "name", None) for t in transcripts],
            contains_start_codon=context.contains_start_codon,
            overlaps_start_codon=context.overlaps_start_codon,
            contains_five_prime_utr=context.contains_five_prime_utr,
            amino_acids_before_variant=context.amino_acids_before_variant,
            translation_table=context.translation_table),
        mismatches_before_variant=orf.num_mismatches_before_variant,
        mismatches_after_variant=orf.num_mismatches_after_variant,
        observed_edits=edits,
        reference_comparison=reference_comparison(translation, edits, variant_descriptions=descriptions),
        coding_support=coding_interval_support(
            translation.reads, cdna, orf.variant_cdna_interval_start,
            (offset, offset + translated), context.strand,
            lambda reads: evidence.support(reads, "exact_coding_interval_spans", labels)),
        rna_support=evidence.support(translation.reads, "reads_assembled_into_this_cdna", labels))


def _frame_contexts(protein):
    return {(t.reference_context.strand,
             (t.variant_orf.variant_cdna_interval_start - t.variant_orf.offset_to_first_complete_codon) % 3,
             transcript.id, t.reference_context.translation_table)
            for t in protein.translations for transcript in t.reference_context.transcripts}


def protein_hypothesis_id(protein, event_id):
    """Identify a protein hypothesis within its nominated event.

    Parameters
    ----------
    protein : ProteinSequence
        Observed amino acids, mutation interval and stop/frame states.
    event_id : str
        Stable identity of the nominated event, included in child identifiers.

    Returns
    -------
    str
        Content-derived hypothesis identifier.
    """
    return content_identifier("protein_hypothesis", [
        event_id, protein.amino_acids, [protein.mutation_start_idx, protein.mutation_end_idx],
        protein.ends_with_stop_codon, protein.frameshift])


def _consensus_difference_summary(translations):
    summaries = [t["reference_comparison"]["difference_summary"] for t in translations]
    if not summaries:
        return summarize_protein_differences([], provenance_status="partial")
    first = summaries[0]
    if all(other == first for other in summaries[1:]):
        return first
    shared = [d for d in first["differences"] if all(d in other["differences"] for other in summaries[1:])]
    return summarize_protein_differences(shared, provenance_status="partial")


def _protein(protein, rank, event_id, evidence, labels):
    translations = sorted((_translation(t, event_id, evidence, protein.known_variants, labels)
                           for t in protein.translations),
                          key=lambda t: t["translation_id"])
    starts = {t["starts_at_annotated_start_codon"] for t in translations}
    interval = [protein.mutation_start_idx, protein.mutation_end_idx]
    return dict(
        hypothesis_id=protein_hypothesis_id(protein, event_id), isovar_rank=rank, amino_acids=protein.amino_acids,
        protein_sequence_id=content_identifier("aa", protein.amino_acids),
        mutation_interval=interval, mutant_amino_acids=protein.mutant_amino_acids,
        contains_mutation=protein.contains_mutation, frameshift=protein.frameshift,
        ends_with_stop_codon=protein.ends_with_stop_codon,
        n_terminus=("annotated_start_codon" if starts == {True} else "local_window" if starts == {False}
                    else "mixed"),
        c_terminus="stop_codon" if protein.ends_with_stop_codon else "no_stop_in_context",
        transcript_ids=list(protein.transcript_ids), transcript_names=list(protein.transcript_names),
        gene_ids=list(protein.gene_ids), gene_names=list(protein.gene_names),
        difference_summary=_consensus_difference_summary(translations),
        rna_support=evidence.support(protein.supporting_reads, "reads_assembled_into_this_protein", labels),
        translations=translations)


def protein_hypothesis_records(proteins, event_id, evidence, labels):
    """Every protein, marking the shorter contexts that another one contains.

    Parameters
    ----------
    proteins : sequence of ProteinSequence
        Retained hypotheses in their original producer order.
    event_id : str
        Stable identity of the nominated event, included in child identifiers.
    evidence : ScopedEvidenceSets
        Accumulator for original, scoped evidence identities.
    labels : CellUmiEvidence or None
        Original cell/UMI metadata; absent labels remain unknown.

    Returns
    -------
    list of dict
        Native protein/translation records with support, coverage relationships
        and original ranking; no hypothesis is silently discarded.
    """
    rows = [_protein(p, rank, event_id, evidence, labels) for rank, p in enumerate(proteins, 1)]
    keys = [(_frame_contexts(p), p.frameshift, p.mutation_start_idx,
             p.amino_acids + ("*" if p.ends_with_stop_codon else "")) for p in proteins]
    groups = covered_protein_groups(keys)
    representatives = {i for i, _ in groups}
    for j, row in enumerate(rows):
        row["representative"] = j in representatives
        row["covered_by"] = [
            dict(hypothesis_id=rows[i]["hypothesis_id"], protein_interval=[
                proteins[i].mutation_start_idx - proteins[j].mutation_start_idx,
                proteins[i].mutation_start_idx - proteins[j].mutation_start_idx + len(proteins[j])])
            for i, covered in groups if i != j and j in covered]
    return rows


def _edit_attribution(proteins):
    """How many supplied variants the edits were checked against; null if none were."""
    known_values = {v for p in proteins if (v := getattr(p, "known_variants", None)) is not None}
    if len(known_values) != 1:
        return None
    known, = known_values
    return dict(somatic_variants=len(known.somatic), germline_variants=len(known.germline))


def reconstruction_completeness(result):
    """Whether the returned proteins are all that Isovar found, given its cap.

    Parameters
    ----------
    result : IsovarResult
        Result with retained proteins and recorded reconstruction settings.

    Returns
    -------
    tuple
        (Configured limit, completeness): completeness remains None if unknown.
    """
    settings = result.protein_sequence_settings
    if settings is None:
        return None, None
    limit = settings["max_protein_sequences_per_variant"]
    return limit, not limit or len(result.sorted_protein_sequences) < limit


def _allele_support(reads, evidence, labels):
    """Support of each allele at the locus; only the alternate allele stores an evidence set."""
    return dict(
        ref=evidence.counts(reads.ref_reads, "ref_allele_reads_at_locus", labels),
        alt=evidence.support(reads.alt_reads, "alt_allele_reads_at_locus", labels),
        other=evidence.counts(reads.other_reads, "other_allele_reads_at_locus", labels),
        total=evidence.counts(list(reads.ref_reads) + list(reads.alt_reads) + list(reads.other_reads),
                              "all_reads_at_locus", labels),
        cells_with_ref_and_alt=None if labels is None else labels.shared_cells(
            *({key for read in group for key in source_read_ids(read)} for group in (reads.ref_reads, reads.alt_reads))))


def _event(result, evidence, cell_labels, partial_read_support=False, support_max_edits=1, support_min_overlap=10):
    variant, reads = result.variant, result.read_evidence
    event_id = variant_event_id(variant)
    effect = result.predicted_effect
    limit, complete = reconstruction_completeness(result)
    labels = None if cell_labels is None else cell_labels.labels(variant, [
        key for group in (reads.ref_reads, reads.alt_reads, reads.other_reads)
        for read in group for key in source_read_ids(read)])
    protein_hypotheses = protein_hypothesis_records(result.sorted_protein_sequences, event_id, evidence, labels)
    row = dict(
        event_id=event_id, variant=literal_variant_record(variant),
        reference_prediction=None if effect is None else dict(
            effect_class=type(effect).__name__, description=getattr(effect, "short_description", None),
            **{name: getattr(effect, name, None) for name in _EFFECT_FIELDS}),
        allele_support=_allele_support(reads, evidence, labels),
        filters=dict(values=dict(result.filter_values), passes_all_filters=result.passes_all_filters),
        phased_variants=dict(
            supporting_reads=sorted(variant_event_id(v) for v in result.phased_variants_in_supporting_reads),
            top_protein_sequence=sorted(variant_event_id(v) for v in result.phased_variants_in_protein_sequence)),
        protein_sequence_limit=limit, protein_hypotheses_complete=complete,
        edit_attribution=_edit_attribution(result.sorted_protein_sequences),
        protein_sequence_settings=result.protein_sequence_settings,
        rna_assessment=(None if not evidence.store_identities or result.rna_assessment is None else
                        result.rna_assessment.to_dict(evidence, labels)),
        protein_hypotheses=protein_hypotheses)

    if result.rna_fetch_skip_reason is not None:
        row["rna_fetch_skip_reason"] = result.rna_fetch_skip_reason
    if getattr(result, "normal_rna", None) is not None:
        row["normal_rna"] = result.normal_rna.to_record()
    if partial_read_support:
        candidates, transcripts = candidate_catalog(result.sorted_protein_sequences, protein_hypotheses, event_id)
        scored = score_fragments(
            reads.ref_reads + reads.alt_reads + reads.other_reads, candidates, transcripts,
            reads.trimmed_ref, evidence, labels, max_edits=support_max_edits,
            min_overlap=support_min_overlap, catalog_complete=complete)
        if not evidence.store_identities:
            del scored["fragments"]
        row["partial_read_support"] = scored
        scores = {score["hypothesis_id"]: score for score in scored["protein_scores"]}
        for protein in protein_hypotheses:
            protein["partial_read_support"] = scores[protein["hypothesis_id"]]
    return row


def read_group_metadata(alignment_header):
    """Sample, library and platform of each read group in a SAM header.

    Parameters
    ----------
    alignment_header : pysam.AlignmentHeader or dict
        The header of the alignment file, or its ``to_dict()``.

    Returns
    -------
    dict
        Read group ID to ``sample``, ``library`` and ``platform`` (the ``SM``,
        ``LB`` and ``PL`` fields; null when absent). IDs that appear more than
        once are omitted, since they cannot identify one read group.
    """
    header = alignment_header if isinstance(alignment_header, dict) else alignment_header.to_dict()
    return {group: dict(sample=entry.get("SM"), library=entry.get("LB"), platform=entry.get("PL"))
            for group, entry in unique_header_entries(header.get("RG", [])).items()}


def _read_groups(results, alignment_header):
    groups = set()
    for result in results:
        evidence = result.read_evidence
        for read in list(evidence.ref_reads) + list(evidence.alt_reads) + list(evidence.other_reads):
            groups.update(key[0] for key in source_read_ids(read))
    if alignment_header is None:
        return {
            (f"{g[0]}:{g[1]}" if isinstance(g, tuple) else g): None
            for g in sorted(groups, key=lambda g: (isinstance(g, tuple), g))
        }
    _SAM_HEADER_SECTIONS = frozenset(("RG", "HD", "SQ", "PG", "CO"))
    if (
        isinstance(alignment_header, Mapping)
        and alignment_header
        and not (_SAM_HEADER_SECTIONS & set(alignment_header))
        and all(
            isinstance(v, Mapping) or hasattr(v, "to_dict")
            for v in alignment_header.values()
        )
    ):
        by_lib = {lib_id: read_group_metadata(hdr) for lib_id, hdr in alignment_header.items()}
        output = {}
        for group in sorted(groups, key=lambda g: (isinstance(g, tuple), g)):
            if isinstance(group, tuple) and len(group) == 2:
                lib_id, rg = group
                output[f"{lib_id}:{rg}"] = by_lib.get(lib_id, {}).get(rg)
            else:
                output[group] = None
        return output
    metadata = read_group_metadata(alignment_header)
    return {
        (f"{g[0]}:{g[1]}" if isinstance(g, tuple) else g): (
            metadata.get(g[1]) if isinstance(g, tuple) and len(g) == 2 else metadata.get(g)
        )
        for g in sorted(groups, key=lambda g: (isinstance(g, tuple), g))
    }


def analysis_provenance(results, read_collector=None, filter_thresholds=None):
    """The annotation, read policy and filter thresholds which produced these results.

    Parameters
    ----------
    results : iterable of IsovarResult
    read_collector : ReadCollector, optional
        The collector used for the results; omitted keys mean the policy was not supplied.
    filter_thresholds : mapping, optional
        The thresholds given to ``run_isovar``.

    Returns
    -------
    dict
        ``annotation`` is the distinct Ensembl annotation (species, reference
        name, release) of the results' variants. ``read_collection`` and
        ``filter_thresholds`` are present only when supplied.
    """
    # A custom pyensembl Genome (GTF/FASTA) has no species or release.
    annotations = {
        (getattr(getattr(genome, "species", None), "latin_name", None), genome.reference_name,
         getattr(genome, "release", None))
        for genome in (result.variant.genome for result in results)}
    return dict(
        annotation=[dict(species=species, reference_name=name, ensembl_release=release)
                    for species, name, release in sorted(annotations, key=repr)],
        **({} if read_collector is None else dict(read_collection=read_collector.collection_parameters())),
        **({} if filter_thresholds is None else dict(filter_thresholds=dict(filter_thresholds))))


def export_protein_hypotheses(isovar_results, *, sample_id, source, alignment_header=None,
                              cell_umi_alignment_file=None, read_collector=None, base_quality_policy=None,
                              partial_read_support=False, support_max_edits=1, support_min_overlap=10,
                              filter_thresholds=None, include_reference_completion=False, compact=False):
    """Export every protein hypothesis and translation, with scoped RNA evidence.

    Parameters
    ----------
    isovar_results : iterable of IsovarResult
        Results from `run_isovar`. Proteins beyond the creator's
        ``max_protein_sequences_per_variant`` were never kept, so run with 0
        to export them all; each event says whether its list is complete.
    sample_id : str
        The sample the reads came from.
    source : str
        Identity of the read set, such as the BAM path or an accession. With
        `sample_id` it scopes the read identities: exports with the same
        scope give the same read the same ID.
    alignment_header : pysam.AlignmentHeader or dict, optional
        Header of the alignment file, used to report each read group's sample
        and library. Without it their metadata are null (unknown).
    cell_umi_alignment_file : pysam.AlignmentFile, optional
        The alignments the results came from. When given, every support's
        ``umis`` and ``cells`` are counted from the reads' cell barcodes and
        UMIs, and ``allele_support`` gains ``cells_with_ref_and_alt``;
        otherwise those fields are null (not assessed).
    read_collector : ReadCollector, optional
        The collector used for the results, for record eligibility when
        resolving cell/UMI labels. Its read policy is recorded in the export.
    filter_thresholds : mapping, optional
        The thresholds given to ``run_isovar``, recorded in the export. Each
        event's own ``filters`` hold the values they were compared with.
    base_quality_policy : BaseQualityPolicy, optional
        Add focal-allele quality support alongside raw RNA support in JSON.
        Reconstruction, ranking and the TSV's raw support are unchanged.
    partial_read_support : bool
        Add separate fractional fragment scores and dense ranks using original
        partial reads and all exported candidates. Default False.
    support_max_edits, support_min_overlap : int
        Edit tolerance and minimum compared bases for partial-read scoring.
        Defaults are 1 and 10, as in cell attribution. These are not probabilities.
    include_reference_completion : bool
        Attach separate ``reference_completion_hypotheses`` and
        ``reference_completion_exclusions`` entries per event without modifying
        RNA-derived ``protein_hypotheses`` or observed RNA support. Default False.
    compact : bool
        Keep every protein, translation, rank and support count in the compact
        schema. Omit evidence identities, per-fragment scores and the RNA
        candidate catalog. Counts from compact files cannot be deduplicated.

    Returns
    -------
    dict
        ``isovar.protein_hypotheses.v2``: one event per result, in input
        order, each with its protein hypotheses in Isovar's ranked order and
        their translations, plus ``evidence_sets``, the hashed read IDs of
        every support by evidence set ID. Intervals are 0-based and
        half-open. Read and fragment counts are not molecule counts.

    Raises
    ------
    ValueError
        If a translation's cDNA and frame do not give its amino acids.
    """
    if partial_read_support:
        validate_comparison_settings(support_max_edits, support_min_overlap)
    results = list(isovar_results)
    scope = [sample_id, source]
    evidence = ScopedEvidenceSets(scope, base_quality_policy, store_identities=not compact)
    cell_labels = None
    if cell_umi_alignment_file is not None:
        from .cell_evidence import CellUmiAlleles, warn_if_unlabelled
        cell_labels = CellUmiAlleles(cell_umi_alignment_file, sample_id=sample_id, source=source,
                                     read_collector=read_collector)
    events = [_event(result, evidence, cell_labels, partial_read_support, support_max_edits, support_min_overlap)
              for result in results]
    if include_reference_completion:
        from .reference_completion import reference_completion_hypotheses

        for result, event in zip(results, events):
            completion = reference_completion_hypotheses(result)
            event["reference_completion_hypotheses"] = [h.to_dict() for h in completion.hypotheses]
            event["reference_completion_exclusions"] = [e.to_dict() for e in completion.exclusions]
    if cell_labels is not None:
        warn_if_unlabelled(e["allele_support"][a] for e in events for a in ("ref", "alt", "other"))
    return dict(
        **({} if base_quality_policy is None else dict(base_quality_policy=base_quality_policy.description())),
        **({} if not partial_read_support else dict(partial_read_support=dict(
            max_edits=support_max_edits, min_overlap=support_min_overlap))),
        **({} if not include_reference_completion else dict(reference_completion_included=True)),
        schema=COMPACT_SCHEMA if compact else SCHEMA,
        isovar_version=__version__, sample_id=sample_id, source=source,
        **analysis_provenance(results, read_collector, filter_thresholds),
        evidence_scope=scope, interval_convention="zero_based_half_open",
        evidence_identity_policy=("counts_only" if compact else
                                  "sha256_of_domain_and_canonical_json; sample/source scoped"),
        **(dict(omitted=["evidence_identities", "rna_assessment", "per_fragment_scores"]) if compact else {}),
        read_group_metadata="alignment_header" if alignment_header is not None else "not_supplied",
        read_groups=_read_groups(results, alignment_header),
        interpretation="RNA-derived protein hypotheses in Isovar's ranked order; nothing is selected. "
                       "Counts are reads, fragments, UMIs and cells, not molecules or abundance.",
        events=events,
        evidence_sets={key: evidence.sets[key] for key in sorted(evidence.sets)})


EVENT_SUPPORT_TSV_COLUMNS = (
    "num_ref_reads",
    "num_alt_reads",
    "num_other_reads",
    "num_total_reads",
    "num_ref_fragments",
    "num_alt_fragments",
    "num_other_fragments",
    "num_total_fragments",
)


_TSV_COLUMNS = (
    "schema", "sample_id", "source", "event_id", "variant", "hypothesis_id", "isovar_rank", "representative",
    "amino_acids", "mutation_start", "mutation_end", "ends_with_stop_codon", "frameshift", "n_terminus",
    "gene_names", "protein_transcript_ids", *("protein_" + column for column in SUPPORT_COLUMNS),
    "protein_evidence_set_id", "translation_id", "nucleotide_sequence", "translated_start",
    "translated_end", "starts_at_annotated_start_codon", "context_transcript_ids",
    *("translation_" + column for column in SUPPORT_COLUMNS), "translation_evidence_set_id",
    "annotation_comparison_status", "focal_comparison_status", "changed_residue_count",
    "focal_changed_residue_count", "annotation_stop_changed", "coding_sequence_extent",
    "coding_window_fragments", "coding_window_evidence_set_id", "single_read_span_fragments",
    "single_read_span_evidence_set_id", "paired_template_span_fragments", "paired_template_span_evidence_set_id",
    "minimum_coding_fragment_depth", "coding_fully_tiled",
    "protein_hypotheses_complete",
    *EVENT_SUPPORT_TSV_COLUMNS, *INITIATION_COLUMNS)


_SCORE_TSV_COLUMNS = ("protein_fractional_fragments", "protein_unique_support_fragments",
                      "protein_ambiguous_support_fragments", "protein_support_score_rank")


def protein_hypotheses_tsv_columns(export):
    """Return the ordered TSV column names for a protein-hypotheses export.

    Includes per-event allele support, optional normal RNA counts, ``filter:*`` columns
    present across the export's events, and ``passes_all_filters``.

    Parameters
    ----------
    export : dict
        A full or compact protein hypotheses export.

    Returns
    -------
    tuple of str
        Ordered TSV column names.
    """
    filter_names = []
    seen = set()
    optional_columns = {}
    for event in export.get("events", ()):
        if "rna_fetch_skip_reason" in event:
            optional_columns["rna_fetch_skip_reason"] = None
        optional_columns.update(event.get("normal_rna") or {})
        values = (event.get("filters") or {}).get("values") or {}
        for name in values:
            if name not in seen:
                seen.add(name)
                filter_names.append(name)
    score_columns = _SCORE_TSV_COLUMNS if export.get("partial_read_support") is not None else ()
    filter_columns = tuple("filter:" + name for name in filter_names) + ("passes_all_filters",)
    return _TSV_COLUMNS + tuple(optional_columns) + score_columns + filter_columns


def event_tsv_fields(export, event):
    """Return event-level TSV fields shared by hypothesis and no-hypothesis rows.

    Parameters
    ----------
    export : dict
        A full or compact protein hypotheses export.
    event : dict
        One event record from ``export["events"]``.

    Returns
    -------
    dict
        Event identity, allele read/fragment support, completeness, and filter
        outcome fields.
    """
    allele_support = event.get("allele_support") or {}
    filters = event.get("filters") or {}
    filter_values = filters.get("values") or {}
    complete = event.get("protein_hypotheses_complete")
    row = dict(
        schema=export.get("schema", ""),
        sample_id=export.get("sample_id", ""),
        source=export.get("source", ""),
        event_id=event["event_id"],
        variant=event["variant"]["description"],
        protein_hypotheses_complete="" if complete is None else complete,
        passes_all_filters=filters.get("passes_all_filters", ""),
    )
    if "rna_fetch_skip_reason" in event:
        row["rna_fetch_skip_reason"] = event["rna_fetch_skip_reason"]
        allele_support = {}
    for allele in ("ref", "alt", "other", "total"):
        counts = allele_support.get(allele) or {}
        row["num_%s_reads" % allele] = counts.get("reads", "")
        row["num_%s_fragments" % allele] = counts.get("fragments", "")
    row.update(event.get("normal_rna") or {})
    for name, value in filter_values.items():
        row["filter:" + name] = value
    return row


def protein_hypotheses_tsv_rows(export):
    """Yield TSV row dicts for a protein-hypotheses export.

    Emits one row per translation when an event has reconstructed protein
    hypotheses, and one event-level row (with empty hypothesis/translation
    columns) when an event has no hypotheses so every input variant is
    represented.

    Parameters
    ----------
    export : dict
        A full or compact protein hypotheses export.

    Yields
    ------
    dict
        Row mapping TSV column names to scalar values.
    """
    for event in export["events"]:
        base = event_tsv_fields(export, event)
        emitted = False
        for protein in event.get("protein_hypotheses") or ():
            for translation in protein.get("translations") or ():
                emitted = True
                comparison = translation["reference_comparison"]
                annotation = comparison.get("annotation_comparison", {})
                focal = comparison.get("focal_allele_comparison", {})
                coverage = translation["coding_support"]
                paired = coverage.get("paired_template_span_support", {})
                row = dict(
                    base,
                    hypothesis_id=protein["hypothesis_id"], isovar_rank=protein["isovar_rank"],
                    representative=protein["representative"],
                    amino_acids=protein["amino_acids"], mutation_start=protein["mutation_interval"][0],
                    mutation_end=protein["mutation_interval"][1],
                    ends_with_stop_codon=protein["ends_with_stop_codon"], frameshift=protein["frameshift"],
                    n_terminus=protein["n_terminus"], gene_names=";".join(protein["gene_names"]),
                    protein_transcript_ids=";".join(protein["transcript_ids"]),
                    **support_columns(protein["rna_support"], "protein_"),
                    protein_evidence_set_id=protein["rna_support"]["evidence_set_id"] or "",
                    translation_id=translation["translation_id"],
                    nucleotide_sequence=translation["nucleotide_sequence"],
                    translated_start=translation["translated_interval"][0],
                    translated_end=translation["translated_interval"][1],
                    starts_at_annotated_start_codon=translation["starts_at_annotated_start_codon"],
                    context_transcript_ids=";".join(translation["reference_context"]["transcript_ids"]),
                    **initiation_columns(translation),
                    **support_columns(translation["rna_support"], "translation_"),
                    translation_evidence_set_id=translation["rna_support"]["evidence_set_id"] or "",
                    annotation_comparison_status=annotation.get("status", "unresolved"),
                    focal_comparison_status=focal.get("status", "unresolved"),
                    changed_residue_count=annotation.get("changed_residue_count"),
                    focal_changed_residue_count=focal.get("changed_residue_count"),
                    annotation_stop_changed=annotation.get("stop_changed"),
                    coding_sequence_extent="complete_coding_candidate"
                        if translation["starts_at_annotated_start_codon"] and protein["ends_with_stop_codon"]
                        else "partial_coding_candidate",
                    coding_window_fragments=coverage["allele_observation_span_support"]["fragments"],
                    coding_window_evidence_set_id=coverage["allele_observation_span_support"]["evidence_set_id"],
                    single_read_span_fragments=coverage["single_read_span_support"]["fragments"],
                    single_read_span_evidence_set_id=coverage["single_read_span_support"]["evidence_set_id"],
                    paired_template_span_fragments=paired.get("fragments"),
                    paired_template_span_evidence_set_id=paired.get("evidence_set_id"),
                    minimum_coding_fragment_depth=coverage["minimum_fragment_depth"],
                    coding_fully_tiled=coverage["fully_tiled"])

                if export.get("partial_read_support") is not None:
                    score = protein["partial_read_support"]
                    row.update(zip(_SCORE_TSV_COLUMNS, (score[key] for key in (
                        "fractional_fragments", "unique_fragments", "ambiguous_fragments", "rank"))))
                yield row
        if not emitted:
            prediction = event.get("reference_prediction") or {}
            yield dict(base, gene_names=prediction.get("gene_name") or "")


def protein_hypotheses_tsv_path(path):
    """Return a TSV destination, including explicitly requested standalone tables."""
    if str(path).lower().endswith((".tsv", ".tsv.gz")):
        return Path(path).expanduser()
    stem = json_stem(Path(path).expanduser())
    return stem.with_name(stem.name + ".tsv")


def write_protein_hypotheses(export, path):
    """Write an export as TSV with optional JSON and one row per translation
    (and one event-level row for variants with no reconstructed hypothesis).

    Parameters
    ----------
    export : dict
        A full or compact protein hypotheses export.
    path : str or Path
        Use ``.tsv`` or ``.tsv.gz`` for just the table. Otherwise, supply the JSON path,
        gzip-compressed when it ends in ``.gz``. The TSV is
        written beside it with ``.tsv`` in place of ``.json`` or ``.json.gz``
        (or appended). Existing files are replaced.

    Returns
    -------
    dict
        The written ``tsv`` path and the ``json`` path when requested.
    """
    if export.get("schema") not in (SCHEMA, COMPACT_SCHEMA):
        raise ValueError("Expected an %s export" % SCHEMA)
    path = Path(path).expanduser()
    tsv = protein_hypotheses_tsv_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path != tsv:
        write_json(path, export, indent=None if export["schema"] == COMPACT_SCHEMA else 2)
    opener = gzip.open if tsv.suffix.lower() == ".gz" else open
    with opener(tsv, "wt", newline="") as handle:
        columns = protein_hypotheses_tsv_columns(export)
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(protein_hypotheses_tsv_rows(export))
    return dict(tsv=tsv) if path == tsv else dict(json=path, tsv=tsv)
