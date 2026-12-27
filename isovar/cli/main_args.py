# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Create parser and run Isovar from parsed args
"""

from argparse import Namespace
import json

from ..default_parameters import (
    DEFAULT_NC_ORF_CATALOG,
    DEFAULT_NUM_WORKERS,
    MAX_P_VALUE_FOR_PHASING,
    PHASING_ERROR_RATE,
    PROTEIN_SEQUENCE_DEFAULTS,
)
from .filter_args import add_filter_args, filter_threshold_dict_from_args
from .protein_sequence_args import (
    make_protein_sequences_arg_parser,
    protein_sequence_creator_from_args,
    sv_kwargs_from_args,
)
from .rna_args import alignment_file_from_args, read_collector_from_args
from .validation import (
    CommandInputError,
    germline_variants_from_args,
    open_fraction,
    positive_int,
    variant_collection_from_args,
)


def _defer_defaults(parser, names):
    """Keep upstream help while distinguishing omission from explicit defaults."""
    for action in parser._actions:
        if action.dest in names and action.help and action.default is not None:
            action.help = action.help.replace("%(default)s", str(action.default))
    parser.set_defaults(**dict.fromkeys(names))


def add_reconstruction_args(parser):
    """Add RNA protein reconstruction to a parser that also accepts DNA-only input.

    Return the destinations so consumers can reject explicit RNA flags without
    RNA input. Omitted options remain None until reconstruction_kwargs_from_args.
    """
    from .protein_sequence_args import add_protein_sequence_args
    from .translation_args import add_translation_args
    from .variant_sequences_args import add_variant_sequence_args

    start = len(parser._actions)
    add_variant_sequence_args(parser)
    add_translation_args(parser)
    add_protein_sequence_args(parser)
    names = tuple(action.dest for action in parser._actions[start:])
    _defer_defaults(parser, names)
    return names


def add_nc_orf_catalog_arg(parser, *, default=DEFAULT_NC_ORF_CATALOG, help_text=None):
    """Add the catalog flag. Mixed DNA/RNA parsers can defer the default."""
    parser.add_argument(
        "--nc-orf-catalog", default=default, metavar="CATALOG",
        help=help_text or (
            "ORFdata ncORF/uORF catalog for RNA reconstruction (default %(default)s). "
            "Pass none or false to disable, or a catalog JSON/JSON.gz path."))


def nc_orf_catalog_from_args(args):
    """Resolve the shared live RNA catalog choice, including explicit opt-out."""
    value = getattr(args, "nc_orf_catalog", DEFAULT_NC_ORF_CATALOG)
    if isinstance(value, str) and value.strip().lower() in ("none", "false"):
        return None
    return value


def add_live_export_args(parser):
    """Attach shared replayable live-run RNA candidate export options (#947).

    Registers ``--output-rna-candidates`` (plus optional ``--sample-id`` and
    ``--source`` when not already declared on ``parser``) so standalone
    ``isovar run`` and downstream CLIs (Topiary, Vaxrank) share identical flags
    and semantics.
    """
    from .input_args import add_sample_id_arg, add_source_arg

    group = parser.add_argument_group("Replayable RNA export")
    group.add_argument(
        "--output-rna-candidates",
        metavar="FILE",
        default=None,
        help="Write a replayable RNACandidateSet (.json or .json.gz) from this live "
             "run, preserving small variants, ncORFs, SVs, unresolved/empty events, "
             "evidence scope, and effective retention settings. For multi-sample "
             "manifests include '{sample_id}' in the path.",
    )
    existing = getattr(parser, "_option_string_actions", {})
    if "--sample-id" not in existing:
        add_sample_id_arg(
            parser,
            required=False,
            help="Sample identifier scoping live RNA exports (default: 'sample' or --library-cpm)",
            group=group,
        )
    if "--source" not in existing:
        add_source_arg(
            parser,
            required=False,
            help="Read-set source identifier scoping live RNA exports (default: --bam)",
            group=group,
        )
    return group


def run_config_from_args(args, variants=None):
    """Build a reusable :class:`isovar.IsovarRunConfig` from parsed CLI arguments."""
    from ..live_export import IsovarRunConfig

    return IsovarRunConfig.from_args(args, variants=variants)


def add_dna_annotation_args(parser):
    """Attach Varcode's shared pre-selection DNA annotation and export options.

    Registers ``--extra-orfs`` and ``--output-effects-json`` via
    :func:`varcode.cli.add_annotation_args` inside a dedicated ``DNA annotation``
    argument group so Isovar and downstream callers share exact Varcode
    annotation and archive semantics.
    """
    from varcode.cli import add_annotation_args

    group = parser.add_argument_group("DNA annotation")
    add_annotation_args(group)
    return group


def dna_annotation_options_from_args(args, variants):
    """Resolve Varcode's shared DNA annotation options and optional archive path.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments containing variant and DNA annotation flags.
    variants : varcode.VariantCollection or iterable
        Loaded somatic calls used to validate ``--extra-orfs`` placements.

    Returns
    -------
    tuple[DNAAnnotationOptions, str | None]
        Resolved :class:`isovar.DNAAnnotationOptions` and the optional
        ``--output-effects-json`` archive path.
    """
    from varcode.cli import annotation_kwargs_from_args

    from ..dna_annotation import DNAAnnotationOptions, coerce_variant_collection

    # Avoid reloading --germline-vcf inside Varcode's helper when Isovar loads
    # it separately through germline_variants_from_args, while still checking
    # germline VCF paths against output collisions.
    raw = vars(args).copy()
    raw.setdefault("extra_orfs", None)
    raw.setdefault("output_effects_json", None)
    raw.setdefault("include_filtered", False)
    raw.setdefault("interval_list", None)
    raw.setdefault("interval_mode", None)
    raw.setdefault("skip_unannotated_contigs", False)
    raw.setdefault("skip_errors", False)
    germline_paths = list(raw.get("germline_vcf") or ())
    raw["germline_vcf"] = []
    # Include germline VCFs in vcf collision scan without re-reading them as germline context.
    raw["vcf"] = [*list(raw.get("vcf") or ()), *germline_paths]
    probe = Namespace(**raw)
    try:
        resolved = annotation_kwargs_from_args(probe, coerce_variant_collection(variants))
    except (OSError, ValueError, ImportError) as error:
        raise CommandInputError(str(error)) from error
    options = DNAAnnotationOptions(
        extra_orfs=resolved["extra_orfs"],
        raise_on_error=resolved["raise_on_error"],
        input_settings=resolved["input_settings"],
    )
    return options, resolved["output_effects_json"]


def make_isovar_arg_parser(*, defer_defaults=(), **kwargs):
    """
    Create argument parser with all options required to run Isovar

    Parameters
    ----------
    defer_defaults : iterable of str
        Reconstruction destinations resolved by a downstream configuration
        layer. Keep their help text but use None to signal omission.
    **kwargs : dict
        Passed directly to argparse.ArgumentParser
    """
    from varcode.cli import add_germline_args

    parser = make_protein_sequences_arg_parser(**kwargs)
    add_filter_args(parser)
    add_nc_orf_catalog_arg(parser)
    add_dna_annotation_args(parser)
    if defer_defaults:
        names = set(defer_defaults)
        unknown = names.difference(PROTEIN_SEQUENCE_DEFAULTS).union(
            names.difference(action.dest for action in parser._actions))
        if unknown:
            raise ValueError(f"Unknown reconstruction arguments: {sorted(unknown)}")
        _defer_defaults(parser, names)
    germline = add_germline_args(parser)
    germline.description = (
        "Normal DNA calls for annotation and phasing. Exact shared alleles can "
        "annotate the nominated variant but never provide a second phasing observation. "
        "Patient-wide self-screening requires the full normal (--germline-window-bp all)."
    )
    group = parser.add_argument_group("Read phasing")
    group.add_argument("--phasing-error-rate", type=open_fraction, default=PHASING_ERROR_RATE,
                       help="Wrong-allele probability floor; use a calibrated value for the reads "
                            "(default: %(default)s)")
    group.add_argument("--max-p-value-for-phasing", type=open_fraction, default=MAX_P_VALUE_FOR_PHASING,
                       help="Maximum one-sided p-value for allele support beyond read errors "
                            "(default: %(default)s)")
    group.add_argument("--phasing-error-rates", metavar="JSON",
                       help="Per-locus calibration, as written by isovar calibrate-phasing: JSON rows "
                            "with contig, start, ref, alt, ref_to_alt and alt_to_ref, one per input "
                            "variant they apply to (VCF-style or normalized alleles).")
    perf_group = parser.add_argument_group("Parallel execution")
    perf_group.add_argument(
        "--num-workers",
        type=positive_int,
        default=DEFAULT_NUM_WORKERS,
        help="Maximum worker processes for parallel per-variant read collection, "
             "assembly, and translation (default %(default)s, serial; preserves exact "
             "input order and cross-variant phasing). Linux may reduce the pool for available memory.",
    )
    return parser


def _locus(variant):
    return (variant.contig, variant.start, variant.ref, variant.alt)


def _phasing_error_rates_from_args(args, variants):
    path = getattr(args, "phasing_error_rates", None)
    if path is None:
        return None
    from varcode import Variant
    from ..phasing import validate_locus_error_rates

    # Rows may spell a locus as VCF does ("chr7", anchored alleles) or as
    # calibrate-phasing and Varcode do; normalize each the way the inputs were.
    small = [v for v in variants if not getattr(v, "is_structural", False)]
    genome = next(iter(small)).genome if small else (next(iter(variants)).genome if len(variants) else None)
    by_key = {_locus(v): v for v in small}
    try:
        with open(path) as handle:
            rows = json.load(handle)
    except (OSError, ValueError) as error:
        raise CommandInputError("Cannot read --phasing-error-rates %s: %s" % (path, error)) from None
    if not isinstance(rows, list):
        raise CommandInputError("--phasing-error-rates must be a JSON list of locus records")
    rates = {}
    for number, row in enumerate(rows, 1):
        try:
            locus = _locus(Variant(str(row["contig"]), int(row["start"]), row["ref"], row["alt"],
                                   genome, convert_ucsc_contig_names=True))
            pair = (row["ref_to_alt"], row["alt_to_ref"])
        except (KeyError, TypeError, ValueError) as error:
            raise CommandInputError(
                "--phasing-error-rates row %d needs contig, start, ref, alt, ref_to_alt and "
                "alt_to_ref (%s)" % (number, error)) from None
        variant = by_key.get(locus)
        if variant is None:
            raise CommandInputError("--phasing-error-rates row %d (%s %s %s>%s) matches no input variant" % (
                number, row["contig"], row["start"], row["ref"], row["alt"]))
        if variant in rates:
            raise CommandInputError("--phasing-error-rates row %d repeats %s" % (number, variant))
        rates[variant] = pair
    try:
        return validate_locus_error_rates(rates)
    except ValueError as error:
        raise CommandInputError("--phasing-error-rates: %s" % error) from None


def phasing_parameters_from_args(args, variants):
    """Validated phasing keywords for Isovar and downstream CLI callers."""
    from ..phasing import validate_phasing_rates

    rate = getattr(args, "phasing_error_rate", PHASING_ERROR_RATE)
    alpha = getattr(args, "max_p_value_for_phasing", MAX_P_VALUE_FOR_PHASING)
    validate_phasing_rates(rate, alpha)
    return dict(phasing_error_rate=rate, max_p_value_for_phasing=alpha,
                phasing_error_rates=_phasing_error_rates_from_args(args, variants))


def run_isovar_from_parsed_args(args, *, alignment_file=None, read_collector=None, retain_rna_assessment=True):
    """
    Extract parameters from parsed arguments and use them to run Isovar
    """
    from ..main import run_isovar

    if read_collector is None:
        read_collector = read_collector_from_args(args)
    protein_sequence_creator = protein_sequence_creator_from_args(args)
    filter_thresholds = filter_threshold_dict_from_args(args)
    variants = variant_collection_from_args(args, allow_structural=True)
    germline_variants = germline_variants_from_args(args, variants)
    dna_options, output_varcode_effects = dna_annotation_options_from_args(args, variants)
    sv_kwargs = sv_kwargs_from_args(args, variants)
    opened_alignment = alignment_file is None
    if alignment_file is None:
        from ..alignment_open import installed_genome_fasta_path, is_cram_path
        from .rna_args import cram_reference_from_args
        from .validation import genome_from_variants

        genome = genome_from_variants(variants)
        if (
            cram_reference_from_args(args) is None
            and is_cram_path(getattr(args, "bam", None))
            and installed_genome_fasta_path(genome) is not None
        ):
            alignment_file = alignment_file_from_args(args, genome=genome)
        else:
            alignment_file = alignment_file_from_args(args)
    try:
        num_workers = getattr(args, "num_workers", DEFAULT_NUM_WORKERS)
        extra = {"num_workers": num_workers} if num_workers != DEFAULT_NUM_WORKERS else {}
        catalog = nc_orf_catalog_from_args(args)
        if catalog != DEFAULT_NC_ORF_CATALOG:
            extra["nc_orf_catalog"] = catalog
        if not retain_rna_assessment:
            extra["retain_rna_assessment"] = False
        from .rna_args import cram_reference_from_args, normal_rna_kwargs_from_args

        extra.update(normal_rna_kwargs_from_args(args))
        sample_id = getattr(args, "sample_id", None)
        if sample_id is not None:
            extra["sample_id"] = sample_id
        source = getattr(args, "source", None)
        if source is not None:
            extra["source"] = source
        cram_ref = cram_reference_from_args(args)
        if cram_ref is not None:
            extra["reference_filename"] = cram_ref
        if (
            dna_options.extra_orfs is not None
            or dna_options.annotator is not None
            or dna_options.raise_on_error is not None
            or output_varcode_effects is not None
        ):
            extra["dna_annotation_options"] = dna_options
        if output_varcode_effects is not None:
            extra["output_varcode_effects"] = output_varcode_effects
        return run_isovar(
            variants=variants,
            alignment_file=alignment_file,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            filter_thresholds=filter_thresholds,
            germline_variants=germline_variants,
            **phasing_parameters_from_args(args, variants),
            **sv_kwargs,
            **extra)
    finally:
        if opened_alignment and alignment_file is not None and hasattr(alignment_file, "close"):
            alignment_file.close()
