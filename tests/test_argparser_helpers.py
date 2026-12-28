from isovar.cli.rna_args import (
    make_rna_reads_arg_parser,
    read_collector_from_args,
)
from isovar.cli.reference_context_args import add_reference_context_args
from isovar.cli.protein_sequence_args import add_protein_sequence_args
from isovar.cli.variant_sequences_args import add_variant_sequence_args


def test_extend_parser():
    parser = make_rna_reads_arg_parser()
    extra_arg_fns = [
        add_reference_context_args,
        add_protein_sequence_args,
        add_variant_sequence_args,
    ]
    for fn in extra_arg_fns:
        fn(parser)
    args = parser.parse_args([
        "--vcf", "ABC.vcf",
        "--maf", "ZZZ.maf",
        "--variant", "chr1", "39000", "C", "G",
        "--bam", "xyz.bam"])
    assert args.vcf == ["ABC.vcf"]
    assert args.maf == ["ZZZ.maf"]
    assert args.variant == [["chr1", "39000", "C", "G"]]
    assert args.bam == "xyz.bam"


def test_soft_clip_policy_default_rescue():
    parser = make_rna_reads_arg_parser()
    args = parser.parse_args(["--vcf", "x.vcf", "--bam", "x.bam"])
    rc = read_collector_from_args(args)
    assert rc.soft_clip_policy == "rescue"


def test_soft_clip_policy_cli_overrides():
    parser = make_rna_reads_arg_parser()
    for policy in ("all", "none", "rescue"):
        args = parser.parse_args([
            "--vcf", "x.vcf",
            "--bam", "x.bam",
            "--soft-clip-policy", policy])
        rc = read_collector_from_args(args)
        assert rc.soft_clip_policy == policy
