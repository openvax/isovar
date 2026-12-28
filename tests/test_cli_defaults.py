"""CLI adapters must preserve Python defaults and explicit user choices."""

from inspect import signature

import pytest

from isovar import ProteinSequenceCreator, ReadCollector, run_isovar
from isovar import default_parameters as defaults
from isovar.cli import rna_args
from isovar.cli.filter_args import filter_threshold_dict_from_args
from isovar.cli.main_args import make_isovar_arg_parser
from isovar.cli.protein_sequence_args import (
    make_protein_sequences_arg_parser,
    protein_sequence_creator_from_args,
)
from isovar.cli.reference_context_args import make_reference_context_arg_parser
from isovar.cli.translation_args import (
    make_translation_arg_parser,
    protein_sequence_creator_kwargs_from_args,
)
from isovar.cli.validation import CommandInputError
from isovar.cli.variant_sequences_args import make_variant_sequences_arg_parser
from isovar.reference_context_helpers import (
    reference_contexts_for_variant,
    reference_contexts_generator,
)
from isovar.variant_sequence_creator import VariantSequenceCreator

from .mock_objects import MockAlignmentFile, make_pysam_read


@pytest.mark.parametrize("factory", [
    make_isovar_arg_parser, make_protein_sequences_arg_parser, make_translation_arg_parser,
])
def test_cli_protein_defaults_match_python(factory):
    args = factory().parse_args(["--bam", "unused.bam"])
    cli = ProteinSequenceCreator(**protein_sequence_creator_kwargs_from_args(args))
    api = ProteinSequenceCreator()
    for name in signature(ProteinSequenceCreator).parameters:
        assert getattr(cli, name) == getattr(api, name), name
    assert vars(cli._variant_sequence_creator) == vars(api._variant_sequence_creator)


def test_cli_rna_defaults_match_python_and_merge_mates():
    args = make_isovar_arg_parser().parse_args(["--bam", "unused.bam"])
    cli = rna_args.read_collector_from_args(args)
    api = ReadCollector()
    for name in signature(ReadCollector).parameters:
        assert getattr(cli, name) == getattr(api, name), name
    reads = [
        make_pysam_read("ACCGTG", "6M", name="pair", reference_start=0),
        make_pysam_read("CGTGAA", "6M", name="pair", reference_start=2),
    ]
    reads[0].flag, reads[1].flag = 65, 129
    for collector in (cli, api):
        merged = collector.get_locus_reads(MockAlignmentFile(["1"], reads), "1", 3, 4)
        assert len(merged) == 1
        assert merged[0].sequence == "ACCGTGAA"
        assert merged[0].source_read_count == 2


def test_explicit_rna_options_and_legacy_namespace():
    args = make_isovar_arg_parser().parse_args([
        "--bam", "unused.bam", "--min-mapping-quality", "17",
        "--use-duplicate-reads", "--drop-secondary-alignments",
        "--soft-clips", "raw", "--no-trim-adapters", "--no-trim-poly-a",
        "--no-merge-overlapping-fragments",
        "--require-base-qualities",
    ])
    cli = rna_args.read_collector_from_args(args)
    api = ReadCollector(
        min_mapping_quality=17, use_duplicate_reads=True, use_secondary_alignments=False,
        soft_clips="raw", trim_adapters=False, trim_poly_a=False,
        merge_overlapping_fragments=False, use_reads_without_base_qualities=False)
    for name in signature(ReadCollector).parameters:
        assert getattr(cli, name) == getattr(api, name), name
    del args.merge_overlapping_fragments
    del args.use_reads_without_base_qualities
    assert rna_args.read_collector_from_args(args).use_reads_without_base_qualities == defaults.USE_READS_WITHOUT_BASE_QUALITIES
    assert rna_args.read_collector_from_args(args).merge_overlapping_fragments == \
        defaults.MERGE_OVERLAPPING_FRAGMENTS


def test_cli_variant_sequence_defaults_match_python():
    args = make_variant_sequences_arg_parser(add_sequence_length_arg=True).parse_args(["--bam", "unused"])
    creator = VariantSequenceCreator()
    assert args.variant_sequence_length is None
    assert args.min_variant_sequence_coverage == creator.min_variant_sequence_coverage
    assert args.variant_sequence_assembly == creator.variant_sequence_assembly
    fixed = make_variant_sequences_arg_parser(add_sequence_length_arg=True).parse_args(
        ["--bam", "unused", "--variant-sequence-length", str(creator.preferred_sequence_length)])
    assert fixed.variant_sequence_length == creator.preferred_sequence_length


def test_filter_defaults_match_python_and_overrides_do_not_remove_other_filters():
    parser = make_isovar_arg_parser()
    args = parser.parse_args(["--bam", "unused"])
    assert filter_threshold_dict_from_args(args) == defaults.DEFAULT_FILTER_THRESHOLDS
    args = parser.parse_args([
        "--bam", "unused", "--min-alt-rna-reads", "7", "--min-alt-rna-fragments", "4",
        "--min-alt-rna-fraction", "0.1", "--min-ratio-alt-to-other-fragments", "5",
    ])
    expected = defaults.DEFAULT_FILTER_THRESHOLDS.copy()
    expected.update(min_num_alt_reads=7, min_num_alt_fragments=4,
                    min_fraction_alt_reads=0.1, min_fraction_alt_fragments=0.1,
                    min_ratio_alt_to_other_fragments=5)
    assert filter_threshold_dict_from_args(args) == expected
    separate = parser.parse_args([
        "--bam", "unused", "--min-alt-rna-fraction", "0.1", "--min-alt-rna-read-fraction", "0.02",
    ])
    thresholds = filter_threshold_dict_from_args(separate)
    assert thresholds["min_fraction_alt_fragments"] == 0.1
    assert thresholds["min_fraction_alt_reads"] == 0.02
    expected["max_num_other_reads"] = -1
    assert defaults.DEFAULT_FILTER_THRESHOLDS["max_num_other_reads"] != -1


def test_main_keeps_public_default_filter_imports():
    from isovar.main import DEFAULT_FILTER_FLAGS, DEFAULT_FILTER_THRESHOLDS
    assert DEFAULT_FILTER_THRESHOLDS is defaults.DEFAULT_FILTER_THRESHOLDS
    assert DEFAULT_FILTER_FLAGS is defaults.DEFAULT_FILTER_FLAGS


@pytest.mark.parametrize("threads", [None, 4])
def test_cli_and_api_pass_same_decompression_threads(monkeypatch, threads):
    import pysam
    import isovar.main as main
    calls = []

    def alignment_file(path, **kwargs):
        calls.append((path, kwargs))
        return MockAlignmentFile([], [])

    monkeypatch.setattr(main, "AlignmentFile", alignment_file)
    monkeypatch.setattr(pysam, "AlignmentFile", alignment_file)
    cli_options = ["--bam", "unused.bam"]
    api_options = {}
    if threads is not None:
        cli_options += ["--num-rna-decompression-threads", str(threads)]
        api_options["decompression_threads"] = threads
    run_isovar([], "unused.bam", **api_options)
    rna_args.alignment_file_from_args(make_isovar_arg_parser().parse_args(cli_options))
    assert calls[0] == calls[1]
    assert calls[0][1]["threads"] == (defaults.NUM_RNA_DECOMPRESSION_THREADS if threads is None else threads)


def test_explicit_protein_options_and_vaxrank_peptide_override():
    args = make_protein_sequences_arg_parser().parse_args([
        "--bam", "unused", "--protein-sequence-length", "60",
        "--protein-context-peptide-length", "15", "--protein-sequence-preference", "support",
        "--min-variant-sequence-coverage", "3", "--min-transcript-prefix-length", "12",
        "--max-reference-transcript-mismatches", "4", "--count-mismatches-after-variant",
        "--disable-variant-sequence-assembly", "--max-protein-sequences-per-variant", "0",
        "--min-protein-sequence-support-fraction", "0.9",
    ])
    cli = protein_sequence_creator_from_args(args)
    api = ProteinSequenceCreator(
        protein_sequence_length=60, protein_context_peptide_length=15,
        protein_sequence_preference="support", min_variant_sequence_coverage=3,
        min_transcript_prefix_length=12, max_transcript_mismatches=4,
        count_mismatches_after_variant=True, variant_sequence_assembly=False,
        max_protein_sequences_per_variant=0, min_protein_sequence_support_fraction=0.9)
    for name in signature(ProteinSequenceCreator).parameters:
        assert getattr(cli, name) == getattr(api, name), name

    args.protein_sequence_length = None
    args.protein_context_peptide_length = None
    args.vaccine_peptide_length = 31
    cli = protein_sequence_creator_from_args(args)
    assert cli.protein_context_peptide_length == 31
    assert cli.protein_sequence_length == 61
    args.protein_context_peptide_length = 15
    assert protein_sequence_creator_from_args(args).protein_sequence_length == 29


@pytest.mark.parametrize("factory", [
    make_isovar_arg_parser, make_protein_sequences_arg_parser, make_translation_arg_parser,
])
def test_protein_commands_reject_ignored_reference_context_option(factory, capsys):
    parser = factory()
    assert "--reference-context-size" not in parser.format_help()
    with pytest.raises(SystemExit) as error:
        parser.parse_args(["--bam", "unused", "--reference-context-size", "5"])
    assert error.value.code == 2
    assert "unrecognized arguments: --reference-context-size" in capsys.readouterr().err


@pytest.mark.parametrize("value", ["0", "-7"])
def test_reference_context_command_rejects_nonpositive_sizes(value, capsys):
    with pytest.raises(SystemExit) as error:
        make_reference_context_arg_parser().parse_args(["--reference-context-size", value])
    assert error.value.code == 2
    assert "positive integer" in capsys.readouterr().err


def test_reference_context_command_passes_size_to_api(monkeypatch):
    from isovar.cli import reference_context_args
    parser = make_reference_context_arg_parser()
    default = parser.parse_args([]).reference_context_size
    assert default == defaults.REFERENCE_CONTEXT_SIZE
    for fn in (reference_contexts_for_variant, reference_contexts_generator):
        assert signature(fn).parameters["context_size"].default == default
    from isovar import dataframe_helpers, reference_context_helpers

    monkeypatch.setattr(reference_context_args, "variant_collection_from_args", lambda args: ["variant"])
    calls = []

    def contexts(**kwargs):
        calls.append(kwargs)
        return []

    monkeypatch.setattr(reference_context_helpers, "reference_contexts_generator", contexts)
    monkeypatch.setattr(dataframe_helpers, "variants_to_reference_contexts_dataframe", list)
    reference_context_args.reference_contexts_dataframe_from_args(
        parser.parse_args(["--reference-context-size", "7"]))
    assert calls == [{"variants": ["variant"], "context_size": 7}]



def test_phasing_calibration_cli(monkeypatch, tmp_path):
    import json

    from varcode import Variant

    from isovar import main as main_mod
    from isovar.cli import main_args
    variant = Variant("1", 10, "A", "G", normalize_contig_names=False)
    profile = tmp_path / "calibration.json"
    profile.write_text(json.dumps([dict(contig="1", start=10, ref="A", alt="G",
                                       ref_to_alt=0.1, alt_to_ref=0.02)]))
    args = make_isovar_arg_parser().parse_args([
        "--bam", "unused.bam", "--phasing-error-rate", "0.03",
        "--max-p-value-for-phasing", "0.01", "--phasing-error-rates", str(profile)])
    for name in ("read_collector_from_args", "protein_sequence_creator_from_args",
                 "filter_threshold_dict_from_args", "alignment_file_from_args"):
        monkeypatch.setattr(main_args, name, lambda args: None)
    monkeypatch.setattr(main_args, "variant_collection_from_args", lambda args, **_kw: [variant])
    monkeypatch.setattr(main_args, "germline_variants_from_args", lambda *args: [])
    monkeypatch.setattr(main_mod, "run_isovar", lambda **kwargs: kwargs)
    received = main_args.run_isovar_from_parsed_args(args)
    assert received["phasing_error_rate"] == 0.03
    assert received["max_p_value_for_phasing"] == 0.01
    assert received["phasing_error_rates"] == {variant: (0.1, 0.02)}
    profile.write_text(json.dumps([dict(contig="unknown", start=10, ref="A", alt="G",
                                       ref_to_alt=0.1, alt_to_ref=0.02)]))
    with pytest.raises(CommandInputError, match="row 1 .* matches no input variant"):
        main_args.run_isovar_from_parsed_args(args)
    # Rows from calibrate-phasing keep the reference's "chr" contig names, and
    # VCF-style rows keep the anchor base; both name the same normalized loci.
    deletion = Variant("1", 20, "AG", "A", normalize_contig_names=False)
    monkeypatch.setattr(main_args, "variant_collection_from_args", lambda args, **_kw: [variant, deletion])
    profile.write_text(json.dumps([
        dict(contig="chr1", start=10, ref="A", alt="G", ref_to_alt=0.1, alt_to_ref=0.02),
        dict(contig="chr1", start=20, ref="AG", alt="A", ref_to_alt=0.2, alt_to_ref=0.03)]))
    assert main_args.run_isovar_from_parsed_args(args)["phasing_error_rates"] == {
        variant: (0.1, 0.02), deletion: (0.2, 0.03)}
    for rows, message in [({}, "JSON list"), ([dict(contig="1")], "row 1 needs contig"),
                          ([dict(contig="1", start=10, ref="A", alt="G", ref_to_alt=2, alt_to_ref=0)],
                           "two probabilities")]:
        profile.write_text(json.dumps(rows))
        with pytest.raises(CommandInputError, match=message):
            main_args.run_isovar_from_parsed_args(args)
    profile.write_text("not JSON")
    with pytest.raises(CommandInputError, match="Cannot read --phasing-error-rates"):
        main_args.run_isovar_from_parsed_args(args)


@pytest.mark.parametrize("option", ["--phasing-error-rate", "--max-p-value-for-phasing"])
@pytest.mark.parametrize("value", ["0", "1", "2", "-0.1"])
def test_phasing_probabilities_are_checked_when_parsed(option, value, capsys):
    with pytest.raises(SystemExit) as error:
        make_isovar_arg_parser().parse_args(["--bam", "unused.bam", option, value])
    assert error.value.code == 2
    assert "is not strictly between 0 and 1" in capsys.readouterr().err


def test_structural_variant_records_are_skipped_with_a_warning(monkeypatch, caplog):
    import varcode.cli as varcode_cli
    from varcode import Variant, VariantCollection
    from varcode.structural_variant import StructuralVariant

    from isovar.cli import validation

    snv = Variant("7", 133274996, "G", "T", normalize_contig_names=False)
    sv = StructuralVariant("7", 133274000, end=133276000, sv_type="DEL", normalize_contig_names=False)
    collection = VariantCollection([snv, sv])
    monkeypatch.setattr(varcode_cli, "variant_collection_from_args", lambda args: collection)
    caplog.set_level("WARNING", logger="isovar")  # Earlier CLI tests may have raised the CLI level.
    assert list(validation.variant_collection_from_args(None, allow_structural=True)) == list(collection)
    assert list(validation.variant_collection_from_args(None)) == [snv]
    assert "Skipping 1 structural variant record(s)" in caplog.text
    assert "isovar sv-audit" in caplog.text
    monkeypatch.setattr(varcode_cli, "variant_collection_from_args",
                        lambda args: VariantCollection([sv]))
    with pytest.raises(validation.CommandInputError, match="All 1 input variants are structural"):
        validation.variant_collection_from_args(None)
    assert list(validation.variant_collection_from_args(None, allow_structural=True)) == [sv]


def test_isovar_cli_inherits_repeatable_germline_vcf_and_retires_sv_vcf(capsys):
    parser = make_isovar_arg_parser()
    empty = parser.parse_args(["--bam", "unused.bam"])
    assert empty.germline_vcf == []
    repeated = parser.parse_args([
        "--bam", "unused.bam",
        "--germline-vcf", "g1.vcf",
        "--germline-vcf", "g2.vcf",
    ])
    assert repeated.germline_vcf == ["g1.vcf", "g2.vcf"]
    for flag in ("--sv-vcf", "--sv-source-profile"):
        assert flag not in parser.format_help()
        with pytest.raises(SystemExit) as error:
            parser.parse_args(["--bam", "unused.bam", flag, "val"])
        assert error.value.code == 2
        assert f"unrecognized arguments: {flag}" in capsys.readouterr().err


def test_public_defaults_match_signatures_and_inherited_groups():
    from argparse import ArgumentParser

    import isovar
    import varcode
    from isovar.cli import add_reconstruction_args, reconstruction_kwargs_from_args

    assert isovar.PROTEIN_SEQUENCE_DEFAULTS == {
        k: p.default for k, p in signature(ProteinSequenceCreator).parameters.items()
    }
    with pytest.raises(TypeError):
        isovar.PROTEIN_SEQUENCE_DEFAULTS["min_variant_sequence_coverage"] = 0
    params = signature(run_isovar).parameters
    assert params["nc_orf_catalog"].default == isovar.DEFAULT_NC_ORF_CATALOG
    assert params["germline_window_bp"].default == varcode.DEFAULT_GERMLINE_WINDOW_BP
    assert params["germline_overlap"].default == varcode.DEFAULT_GERMLINE_OVERLAP
    assert params["num_workers"].default == isovar.DEFAULT_NUM_WORKERS
    assert params["sv_source_profile"].default == isovar.DEFAULT_SV_SOURCE_PROFILE
    parent = ArgumentParser(add_help=False)
    add_reconstruction_args(parent)
    parser = ArgumentParser(parents=[parent])
    assert reconstruction_kwargs_from_args(parser.parse_args([])) == {}
    flags = ["--disable-variant-sequence-assembly", "--min-variant-sequence-coverage", "0",
             "--max-reference-transcript-mismatches", "0", "--max-protein-sequences-per-variant", "0"]
    options = reconstruction_kwargs_from_args(parser.parse_args(flags))
    assert options == dict(variant_sequence_assembly=False, min_variant_sequence_coverage=0,
                           max_transcript_mismatches=0, max_protein_sequences_per_variant=0)
    full = make_isovar_arg_parser().parse_args(["--bam", "unused", *flags])
    assert ProteinSequenceCreator(**options).settings() == protein_sequence_creator_from_args(full).settings()


@pytest.mark.parametrize("choice, expected", [(None, defaults.DEFAULT_NC_ORF_CATALOG),
                                             ("none", None), ("FALSE", None), ("a.json", "a.json")])
def test_catalog_override_reaches_live_run(monkeypatch, choice, expected):
    from isovar import main as main_mod
    from isovar.cli import main_args

    monkeypatch.setattr(main_args, "variant_collection_from_args", lambda *a, **kw: [])
    monkeypatch.setattr(main_mod, "run_isovar", lambda **kwargs: kwargs)
    flags = [] if choice is None else ["--nc-orf-catalog", choice]
    args = make_isovar_arg_parser().parse_args(["--bam", "unused", *flags])
    result = main_args.run_isovar_from_parsed_args(args, alignment_file=object())
    assert result.get("nc_orf_catalog", signature(run_isovar).parameters["nc_orf_catalog"].default) == expected


def test_defer_preserves_help_and_explicit_default():
    name = "min_variant_sequence_coverage"
    parser = make_isovar_arg_parser(defer_defaults=[name])
    assert parser.format_help() == make_isovar_arg_parser().format_help()
    assert parser.parse_args(["--bam", "x"]).min_variant_sequence_coverage is None
    value = defaults.MIN_VARIANT_SEQUENCE_COVERAGE
    args = parser.parse_args(["--bam", "x", "--min-variant-sequence-coverage", str(value)])
    assert args.min_variant_sequence_coverage == value
    with pytest.raises(ValueError, match="typo"):
        make_isovar_arg_parser(defer_defaults=["typo"])
