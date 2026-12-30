"""Reconstruct antigen isoforms, then optionally estimate short-read abundance."""

import gzip
import json
from pathlib import Path

from ..default_parameters import CTA_GENE_SET, GDC_REFERENCE
from ..logging import configure_cli_logging, get_logger
from .help import HelpArgumentParser
from .input_args import (
    add_genome_fasta_arg,
    add_gtf_arg,
    add_input_arg,
    add_sample_id_arg,
    add_scratch_dir_arg,
)
from .output_args import add_force_arg, add_log_level_arg, add_output_dir_arg
from .rna_args import add_rna_path_args, cram_reference_from_args, rna_path_context
from .validation import check_outputs, input_error

logger = get_logger(__name__)


def _infer_annotation_name(gtf_path):
    """Infer Ensembl vs GENCODE from GTF header comments, defaulting to GENCODE."""
    path = Path(gtf_path).expanduser()
    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for _ in range(30):
                line = handle.readline()
                if not line or not line.startswith("#"):
                    break
                lower = line.lower()
                if "gencode" in lower:
                    return "GENCODE"
                if line.startswith(("#!genome-build", "#!genebuild")):
                    return "Ensembl"
    except OSError:
        pass
    return "GENCODE"


def _warn_sample_id_mismatch(bam, sample_id):
    bam_samples = {row["SM"] for row in bam.header.to_dict().get("RG", []) if row.get("SM")}
    if len(bam_samples) == 1 and sample_id not in bam_samples:
        logger.warning(
            "Provided --sample-id %r differs from BAM @RG SM %r",
            sample_id,
            next(iter(bam_samples)),
        )


def _parse_max_error_rate(value: str) -> float | None:
    """Parse ``--max-error-rate`` as either ``"auto"`` (per-RG calibration) or a float."""
    if str(value).strip().lower() == "auto":
        return None
    return float(value)


def make_parser(prog="isovar isoforms"):
    parser = HelpArgumentParser(prog=prog, description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    reconstruct = actions.add_parser("reconstruct", help="Reconstruct selected genes or a named catalogue from RNA alignments")
    add_rna_path_args(reconstruct)
    selection = reconstruct.add_mutually_exclusive_group(required=True)
    selection.add_argument("--gene", action="append", help="Gene ID/name; repeat for each target")
    selection.add_argument("--gene-set", choices=[CTA_GENE_SET], help="Versioned OncoRef CTA catalogue")
    add_sample_id_arg(reconstruct, required=True)
    add_genome_fasta_arg(reconstruct, required=True, help="Local FASTA used for alignment")
    add_gtf_arg(reconstruct, required=True, help="Local, versioned transcript/CDS annotation")
    reconstruct.add_argument("--annotation-version", required=True,
                             help="Release of the --gtf annotation, e.g. 115 for Ensembl or 47 for GENCODE")
    reconstruct.add_argument("--annotation-name", default=None,
                             help="Source of the --gtf annotation, e.g. Ensembl or GENCODE "
                                  "(inferred from GTF header when omitted)")
    reconstruct.add_argument("--assembly", default="GRCh38",
                             help="Assembly of the reads, FASTA and GTF (default: %(default)s)")
    reconstruct.add_argument("--alignment-reference", choices=[GDC_REFERENCE, "custom"], default=GDC_REFERENCE,
                             help="Combined-reference profile (default: %(default)s); checked against the BAM")
    add_output_dir_arg(reconstruct, required=True, help="New result directory")
    add_force_arg(reconstruct, help="Allow writing into an existing --output-dir")
    reconstruct.add_argument("--reference-cache", help="Reusable annotation-cache root (default: PyEnsembl cache)")
    reconstruct.add_argument("--max-discovery-reads", type=int, default=10000,
                             help="Reads used to discover sequence paths; support still scans the full input "
                                  "(default: %(default)s)")
    reconstruct.add_argument("--max-paths", type=int, default=256,
                             help="Assembled paths kept per discovery scope (default: %(default)s)")
    reconstruct.add_argument("--discovery-partition", choices=['panel', 'gene'], default='panel',
                             help="Apply discovery budgets across the panel or independently per gene "
                                  "(default: %(default)s)")
    reconstruct.add_argument("--min-overlap", type=int, default=30,
                             help="Minimum exact overlap for assembling reads (default: %(default)s)")
    reconstruct.add_argument("--min-protein-length", type=int, default=8,
                             help="Minimum amino-acid length written to proteins.fa (default: %(default)s)")
    reconstruct.add_argument("--min-protein-fragments", type=int, default=1,
                             help="Minimum supporting fragments required for proteins.fa entries "
                                  "(default: %(default)s)")
    add_scratch_dir_arg(reconstruct, help="Existing directory for temporary disk indexes")
    reconstruct.add_argument(
        "--library-cpm",
        action="store_true",
        default=False,
        help="Compute whole-library N_total and N_aligned denominators via fast "
             "htslib flagstat and attach RPM/FPM rates to isoforms.json.",
    )
    reconstruct.add_argument(
        "--error-tolerant",
        action="store_true",
        default=False,
        help="Enable error-tolerant long-read splice-chain consensus, true-allele "
             "phasing, and edit-bounded support attribution (default: off).",
    )
    reconstruct.add_argument(
        "--max-error-rate",
        type=_parse_max_error_rate,
        default=0.05,
        help="Maximum alignment edit rate for error-tolerant support attribution when "
             "--error-tolerant is set, or 'auto' to derive per-read-group tolerances from "
             "LibraryCalibration (default: %(default)s).",
    )
    reconstruct.add_argument(
        "--min-allele-support",
        type=int,
        default=2,
        help="Minimum distinct fragments required to retain a segregating allele "
             "during --error-tolerant consensus phasing (default: %(default)s).",
    )
    reconstruct.add_argument(
        "--min-allele-fraction",
        type=float,
        default=0.20,
        help="Minimum covering-fragment fraction required to treat an allele as "
             "segregating during --error-tolerant consensus phasing (default: %(default)s).",
    )
    quantify = actions.add_parser("quantify", help="Run installed Salmon against the complete competing transcriptome")
    add_input_arg(quantify, required=True, help="Reconstruction isoforms.json")
    quantify.add_argument("--transcriptome", required=True, help="Full matching background transcript FASTA")
    quantify.add_argument("--reads1", required=True, help="Short-read FASTQ, or first mates")
    quantify.add_argument("--reads2", help="Second mates of paired short reads")
    add_output_dir_arg(quantify, required=True, help="New directory for Salmon inputs, estimates and report")
    quantify.add_argument("--threads", type=int, default=1, help="Salmon threads (default: %(default)s)")
    quantify.add_argument("--salmon", default="salmon", help="Installed Salmon executable (default: %(default)s)")
    quantify_lr = actions.add_parser(
        "quantify-long-reads",
        help="Estimate long-read isoform transcript_tpm and peptide_tpm via equivalence-class EM",
    )
    add_input_arg(quantify_lr, required=True, help="Reconstruction isoforms.json")
    add_output_dir_arg(quantify_lr, required=True, help="New directory for updated isoforms.json and long_read_quant.tsv")
    add_force_arg(quantify_lr, help="Allow writing into an existing --output-dir")
    quantify_lr.add_argument(
        "--total-library-fragments",
        type=int,
        default=None,
        help="Optional whole-library aligned fragment denominator for whole-library transcript_tpm "
             "(defaults to embedded library_counts if present, otherwise within-panel scope).",
    )
    quantify_lr.add_argument(
        "--max-iterations",
        type=int,
        default=200,
        help="Maximum EM iterations (default: %(default)s).",
    )
    for action in (reconstruct, quantify, quantify_lr):
        add_log_level_arg(action)
    return parser


def run(args=None, prog=None):
    parser = make_parser(prog or "isovar isoforms")
    options = parser.parse_args(args)
    configure_cli_logging(options.log_level)
    from gtfparse import ParsingError
    from ..antigen_isoforms import reconstruct_antigen_isoforms
    from ..antigen_targets import prepare_antigen_reference
    from ..file_identity import file_sha256 as digest
    from ..isoform_quantification import (
        quantify_antigen_isoforms,
        quantify_long_read_isoforms,
        write_isoform_fastas,
    )
    from ..json_files import publish_json

    try:
        if options.action == "quantify":
            result = json.loads(Path(options.input).expanduser().read_text())
            quantify_antigen_isoforms(result, transcriptome=options.transcriptome, reads1=options.reads1,
                                     reads2=options.reads2, output_dir=options.output_dir,
                                     salmon=options.salmon, threads=options.threads)
            return
        if options.action == "quantify-long-reads":
            input_path = Path(options.input).expanduser()
            output = Path(options.output_dir).expanduser()
            if output.exists() and not options.force:
                raise ValueError("Output directory already exists: %s" % output)
            check_outputs(
                options,
                output / "isoforms.json",
                output / "long_read_quant.tsv",
                directories=("output_dir",),
                output_attrs=("output_dir",),
                allow_missing_parent=True,
            )
            result = json.loads(input_path.read_text())
            quantify_long_read_isoforms(
                result,
                total_library_fragments=options.total_library_fragments,
                max_iterations=options.max_iterations,
                provenance={"input": str(input_path.resolve()), "input_sha256": digest(input_path)},
            )
            output.mkdir(parents=True, exist_ok=options.force)
            publish_json(output / "isoforms.json", result, force=options.force)
            tsv_lines = [
                "isoform_id\torigin\tgenes\ttranscripts\tlength\tunique_fragments\tcompatible_fragments\testimated_fragments\tpanel_fraction\ttranscript_tpm\tnormalization_scope\n"
            ]
            q = result["quantification"]
            scope = q["normalization_scope"]
            for row in result["isoforms"]:
                est = q["estimates"][row["id"]]
                tsv_lines.append(
                    "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\t%s\n"
                    % (
                        row["id"],
                        row["origin"],
                        ",".join(row.get("gene_ids", ())) or "none",
                        ",".join(row.get("annotated_transcript_ids", ())) or "none",
                        est["Length"],
                        est["unique_fragments"],
                        est["compatible_fragments"],
                        est["estimated_fragments"],
                        est["panel_fraction"],
                        est["transcript_tpm"],
                        scope,
                    )
                )
            (output / "long_read_quant.tsv").write_text("".join(tsv_lines))
            return
        output = Path(options.output_dir).expanduser()
        # Created only after reconstruction succeeds, so a failed run can simply be repeated.
        if output.exists() and not options.force:
            raise ValueError("Output directory already exists: %s" % output)
        check_outputs(
            options,
            output / "isoforms.json",
            output / "transcripts.fa",
            output / "proteins.fa",
            directories=("output_dir",),
            output_attrs=("output_dir",),
            allow_missing_parent=True,
        )
        if options.min_protein_length < 1:
            raise ValueError("--min-protein-length must be a positive integer")
        if options.min_protein_fragments < 1:
            raise ValueError("--min-protein-fragments must be a positive integer")
        bam_path = Path(options.bam).expanduser().resolve()
        annotation_name = options.annotation_name or _infer_annotation_name(options.gtf)
        with rna_path_context(options, reference_name=options.assembly) as (bam, collector, library):
            _warn_sample_id_mismatch(bam, options.sample_id)
            lib_counts = None
            if getattr(options, "library_cpm", False):
                from ..variant_library_counts import VariantLibraryCounts

                lib_counts = VariantLibraryCounts.from_flagstat(
                    bam,
                    options.sample_id,
                    threads=getattr(options, "num_rna_decompression_threads", 1),
                    reference_filename=cram_reference_from_args(options),
                )
            prepared = prepare_antigen_reference(
                bam, genes=options.gene, gene_set=options.gene_set,
                genome_fasta=options.genome_fasta, gtf=options.gtf,
                annotation_version=options.annotation_version, annotation_name=annotation_name,
                assembly=options.assembly, alignment_reference=options.alignment_reference,
                reference_cache=options.reference_cache)
            result = reconstruct_antigen_isoforms(
                bam, targets=prepared.targets, sample_id=options.sample_id, source=str(bam_path),
                reference_identity=prepared.identity, max_discovery_reads=options.max_discovery_reads,
                max_paths=options.max_paths, min_overlap=options.min_overlap, scratch_dir=options.scratch_dir,
                discovery_partition=options.discovery_partition,
                read_collector=collector, library_index=library,
                library_counts=lib_counts,
                error_tolerant=options.error_tolerant,
                max_error_rate=options.max_error_rate,
                min_allele_support=options.min_allele_support,
                min_allele_fraction=options.min_allele_fraction)
            result["input"]["sha256"] = digest(bam_path)
            result["target_selection"] = prepared.target_selection
        output.mkdir(parents=True, exist_ok=options.force)
        publish_json(output / "isoforms.json", result, force=options.force)
        write_isoform_fastas(
            result,
            output / "transcripts.fa",
            output / "proteins.fa",
            min_protein_length=options.min_protein_length,
            min_supporting_fragments=options.min_protein_fragments,
        )
        observed = sum(row.get("sequence_status") != "not_observed" for row in result["isoforms"])
        logger.info(
            "Wrote isoforms.json, transcripts.fa and proteins.fa to %s "
            "(%d/%d observed isoforms, %d target fragments)",
            output,
            observed,
            len(result["isoforms"]),
            result["support"]["target_fragments"],
        )
        if result["discovery"]["truncated"]:
            logger.warning(
                "Isoform discovery was truncated; increase --max-discovery-reads or --max-paths"
            )
    except (OSError, ValueError, KeyError, TypeError, ParsingError) as error:
        input_error(parser, error)
