"""Build a visual evidence report from small variants and indexed tumor RNA.
Use isovar run for structural variants.

The PDF and per-call TSV distinguish original-read allele support, reference
annotation and local mutant protein contexts. Optional ncORF and reference-self
inputs add candidate coding-block and exact 9-mer comparisons.
"""

import csv
import hashlib
import json
from pathlib import Path

from ..default_parameters import ALL_PROTEIN_SEQUENCES
from .input_args import add_sample_id_arg
from .main_args import add_nc_orf_catalog_arg, nc_orf_catalog_from_args
from .output_args import add_log_level_arg, add_output_file_arg
from ..logging import configure_cli_logging
from .protein_sequence_args import add_protein_sequence_args, protein_sequence_creator_from_args
from .translation_args import make_translation_arg_parser
from .rna_args import alignment_file_from_args, read_collector_from_args
from .validation import CommandInputError, check_outputs, input_error, variant_collection_from_args


def make_parser(prog=None):
    p = make_translation_arg_parser(prog=prog, description=__doc__)
    add_protein_sequence_args(p)
    p.set_defaults(max_protein_sequences_per_variant=ALL_PROTEIN_SEQUENCES)
    add_sample_id_arg(p, required=True, help="Identity of the RNA sample")
    add_output_file_arg(p, required=True, type=Path, help="Output PDF file")
    p.add_argument("--output-tsv", dest="per_call", type=Path, metavar="FILE",
                   help="Per-call TSV file (default: PDF stem + .tsv)")
    p.add_argument("--output-json", dest="evidence_json", type=Path, metavar="FILE",
                   help="Complete per-call protein paths and witness sets JSON file (default: PDF stem + .json)")
    p.add_argument("--dna-source", help="DNA call-set identity (default: VCF path)")
    p.add_argument("--rna-source", help="RNA read-set identity (default: BAM path)")
    add_nc_orf_catalog_arg(
        p,
        help_text=(
            "ORFdata ncORF/uORF catalog for reference coding-block candidates "
            "(default %(default)s; uses the bundled GRCh38 catalog when matching genome). "
            "Pass none, false, off, or disabled to disable, or a catalog JSON/JSON.gz path."
        ),
    )
    p.add_argument("--self-fasta", type=Path,
                   help="Optional reference protein FASTA for exact mutant-overlapping 9-mer screen")
    add_log_level_arg(p)
    return p


FIELDS = (
    "sample_id", "dna_source", "rna_source", "call_id", "class", "chrom", "pos",
    "ref", "alt", "gene", "top_effect", "exon_overlap", "reference_coding_effect",
    "orfdata_coding_block_overlap", "top_effect_type", "category", "rna_status", "ref_reads",
    "alt_reads", "other_reads", "alt_fragments", "ref_fragments", "other_fragments",
    "total_reads", "total_fragments", "protein_count",
    "top_changed_aa_positions", "top_local_protein", "novel_9mers", "total_9mers",
    "self_fasta_sha256", "contig_resolution", "top_marked_aa_positions",
    "reference_identical_contexts", "amino_acid_divergent_contexts", "unresolved_contexts",
    "focal_changed_contexts", "top_contributor_fragments", "top_window_fragments",
    "top_single_read_fragments", "top_paired_template_fragments", "top_translation_id",
)


def _rna_status(ref, alt, other, raw_overlap):
    if alt:
        return "alternate_observed"
    if ref and other:
        return "reference_and_other_only"
    if ref:
        return "reference_only"
    if other:
        return "other_allele_only"
    return "alignment_without_allele_call" if raw_overlap else "no_alignment_overlap"


def _raw_overlap(alignment, variant, collector):
    from ..contig_resolution import require_resolved_contig

    start = variant.original_start - 1
    end = start + max(1, len(variant.original_ref))
    contig = require_resolved_contig(collector.resolve_variant_contig(variant, alignment), alignment)
    return alignment.count(contig, start, end)


def collect(variants, alignment, collector, creator, *, sample_id, source, catalog=None):
    """Retain assessed zero-support calls and unmeasured chromosome failures.

    Unresolved rows have null support and annotation fields. No annotation
    absence or reference allele is inferred from an unavailable RNA locus.
    """
    from ..contig_resolution import UnresolvedContigError
    from ..effect_prediction import variant_effect_summary
    from ..evidence_report import (
        catalog_coding_index,
        changed_reference_interval,
        overlapping_catalog_orfs,
        overlaps_exon,
    )
    from ..isovar_result import IsovarResult
    from ..protein_hypotheses import export_protein_hypotheses
    from ..protein_reporting import protein_report_record
    from ..variant_read_assessment import resolve_assembly_route

    calls, annotations, proteins = [], {}, []
    index = catalog_coding_index(catalog.records) if catalog is not None else None
    genome = variants[0].genome
    if catalog is not None and (catalog.metadata.get("genome_build") != genome.reference_name
                                or catalog.metadata.get("species") != genome.species.latin_name):
        raise ValueError("ncORF catalogue and VCF genome have incompatible references")
    for variant in variants:
        if variant.genome is not genome:
            raise ValueError("All variants must use the same reference genome")
        ident = variant.short_description
        if ident in annotations:
            raise ValueError(f"Duplicate variant identity: {ident}")
        pos = variant.original_start
        ref_base, alt_base = variant.original_ref, variant.original_alt
        cls = ("SNV" if len(ref_base) == len(alt_base) == 1 else
               "indel" if len(ref_base) != len(alt_base) else "replacement")
        call = dict(call_id=ident, **{"class": cls}, chrom=variant.original_contig,
                    pos=str(pos), ref=ref_base, alt=alt_base)
        try:
            evidence = collector.read_evidence_for_variant(variant, alignment)
        except UnresolvedContigError as error:
            call.update(rna_status="unresolved_chromosome", contig_resolution=error.to_dict(),
                        assembly_route="not_assessed",
                        ref_reads=None, alt_reads=None, other_reads=None, alt_fragments=None, protein_count=None)
            calls.append(call)
            # Annotation availability is separate from RNA availability. Avoid
            # querying an unknown annotation contig while preserving the input.
            annotations[ident] = dict(exon_overlap=None, reference_coding_effect=None,
                                      orfdata_coding_block_overlap=None, top_effect_type=None)
            continue
        ref, alt, other = (list(getattr(evidence, field))
                           for field in ("ref_reads", "alt_reads", "other_reads"))
        raw_overlap = _raw_overlap(alignment, variant, collector) if not (ref or alt or other) else 0
        assembly_mode, assembly_route = resolve_assembly_route(
            len(alt),
            variant_sequence_assembly=bool(creator.variant_sequence_assembly),
            assessed=bool(alt),
        )
        assessment = creator.assess_variant_reads(variant, alt, assembly_mode=assembly_mode)
        products = creator.protein_sequences_from_assessment(assessment)
        call.update(
            rna_status=_rna_status(ref, alt, other, raw_overlap),
            assembly_route=assembly_route,
            protein_count=str(len(products)),
        )
        calls.append(call)
        effects = variant.effects()
        top_effect = effects.top_priority_effect()
        result = IsovarResult(variant=variant, read_evidence=evidence, predicted_effect=top_effect,
                              sorted_protein_sequences=products, protein_sequence_settings=creator.settings(),
                              rna_assessment=assessment)
        export = export_protein_hypotheses([result], sample_id=sample_id, source=source,
                                            alignment_header=alignment.header, read_collector=collector)
        call["protein_hypotheses"] = export
        event = export["events"][0]
        call.update({allele + "_" + unit: str(event["allele_support"][allele][unit])
                     for allele in ("ref", "alt", "other", "total") for unit in ("reads", "fragments")})
        prediction = event["reference_prediction"] or {}
        begin, end, _ = changed_reference_interval(pos, ref_base, alt_base)
        ids = (overlapping_catalog_orfs(index, variant.contig, begin - 1, end)
               if index is not None else ())
        annotations[ident] = dict(
            gene=prediction.get("gene_name"), top_effect=prediction.get("description"),
            exon_overlap=overlaps_exon(genome, variant.contig, pos, ref_base, alt_base),
            orfdata_coding_block_overlap=bool(ids) if catalog is not None else None,
            **variant_effect_summary(variant, effects))
        proteins.extend(protein_report_record(protein, ident)
                        for protein in export["events"][0]["protein_hypotheses"])
    return calls, annotations, proteins


def write_per_call(path, calls, annotations, summary, sources, self_scores):
    """Write the exact records underlying the report figures."""
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for call in calls:
            ident = call["call_id"]
            top = summary["top"].get(ident)
            score = self_scores.get(ident)
            serialized = dict({key: value for key, value in call.items() if key in FIELDS and key not in ('gene', 'top_effect')},
                              contig_resolution=json.dumps(call["contig_resolution"], sort_keys=True)
                              if call.get("contig_resolution") else "")
            context_counts = summary["context_counts_by_call"].get(ident, {})
            writer.writerow(dict(
                sample_id=sources["sample_id"], dna_source=sources["dna_source"],
                rna_source=sources["rna_source"], **serialized,
                exon_overlap=annotations[ident]["exon_overlap"],
                reference_coding_effect=annotations[ident]["reference_coding_effect"],
                orfdata_coding_block_overlap=annotations[ident]["orfdata_coding_block_overlap"],
                top_effect_type=annotations[ident]["top_effect_type"],
                gene=annotations[ident].get("gene"), top_effect=annotations[ident].get("top_effect"),
                category=annotations[ident].get("category"),
                top_changed_aa_positions=top.get("changed_residue_count") if top else "",
                top_marked_aa_positions=(int(top["mutation_end_idx"]) - int(top["mutation_start_idx"])) if top else "",
                **{name + "_contexts": context_counts.get(name, 0) if call.get("protein_count") not in (None, "") else None for name in
                   ("reference_identical", "amino_acid_divergent", "unresolved", "focal_changed")},
                **{"top_" + key: top.get(key) if top else None for key in
                   ("contributor_fragments", "window_fragments", "single_read_fragments", "paired_template_fragments")},
                top_translation_id=top.get("displayed_translation_id", "") if top else "",
                top_local_protein=top["protein_sequence"] if top else "",
                novel_9mers=score[0] if score else "",
                total_9mers=score[1] if score else "",
                self_fasta_sha256=sources.get("self_fasta_sha256", "")))


def run(args=None, *, prog=None):
    command = make_parser(prog)
    parsed = command.parse_args(args)
    configure_cli_logging(parsed.log_level)
    if parsed.output.suffix.lower() != ".pdf":
        command.error("--output must end in .pdf")
    try:
        output = parsed.output.expanduser()
        per_call = (parsed.per_call or output.with_suffix(".tsv")).expanduser()
        evidence_json = (parsed.evidence_json or output.with_suffix(".json")).expanduser()
        check_outputs(
            parsed,
            output,
            per_call,
            evidence_json,
            output_attrs=("output", "per_call", "evidence_json"),
        )
        catalog_spec = nc_orf_catalog_from_args(parsed)
        catalog_path = (
            catalog_spec
            if catalog_spec is not None and catalog_spec not in ("bundled", True)
            else None
        )
        for option, path in (("--self-fasta", parsed.self_fasta), ("--nc-orf-catalog", catalog_path)):
            if path is not None and not Path(path).is_file():
                raise CommandInputError("%s %s does not exist" % (option, path))
        variants = tuple(variant_collection_from_args(parsed))
        if not variants:
            raise CommandInputError("VCF contains no loaded variants")
        collector = read_collector_from_args(parsed)
        creator = protein_sequence_creator_from_args(parsed)
        from ..ncorf_catalog import resolve_nc_orf_catalog

        catalog, _ = resolve_nc_orf_catalog(catalog_spec, genome=variants[0].genome)
        for path in (output, per_call, evidence_json):
            path.parent.mkdir(parents=True, exist_ok=True)
        with alignment_file_from_args(parsed) as alignment:
            calls, annotations, proteins = collect(
                variants, alignment, collector, creator, sample_id=parsed.sample_id,
                source=parsed.rna_source or parsed.bam, catalog=catalog)
        from ..evidence_report import reference_ninemer_matches, self_novelty, summarize

        summary = summarize(calls, annotations, proteins)
        self_scores = {}
        self_fasta_sha256 = ""
        if parsed.self_fasta is not None:
            with parsed.self_fasta.open("rb") as source:
                self_fasta_sha256 = hashlib.file_digest(source, "sha256").hexdigest()
            matches = reference_ninemer_matches(summary["top"].values(), parsed.self_fasta)
            self_scores = {key: self_novelty(value, matches)
                           for key, value in summary["top"].items()}
        sources = dict(sample_id=parsed.sample_id,
                       dna_source=parsed.dna_source or ", ".join(parsed.vcf),
                       vcf_paths=parsed.vcf, alignment_path=parsed.bam,
                       rna_source=parsed.rna_source or parsed.bam,
                       self_fasta=str(parsed.self_fasta) if parsed.self_fasta else "",
                       self_fasta_sha256=self_fasta_sha256)
        write_per_call(per_call, calls, annotations, summary, sources, self_scores)
        with evidence_json.open("w") as stream:
            json.dump(dict(schema="isovar.evidence_report.v1", sources=sources, calls=calls,
                           annotations=annotations, proteins=proteins), stream, sort_keys=True)
            stream.write("\n")
        from ..evidence_pdf import write_generic_report
        write_generic_report(output, calls, annotations, summary, sources,
                             self_scores, catalog_assessed=catalog is not None)
    except (OSError, ValueError, CommandInputError) as error:
        input_error(command, error)
    print(output)
    print(per_call)
    print(evidence_json)
