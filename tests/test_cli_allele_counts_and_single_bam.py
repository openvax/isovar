"""Regression tests for allele-counts manifest/multi-BAM options (#926) and single-BAM enforcement (#936)."""

from importlib import import_module
import json
import shutil

import pandas as pd
import pysam
import pytest

from isovar.cli import commands
from isovar.cli.main_args import make_isovar_arg_parser
from isovar.cli.rna_args import BamPathAction, enable_multi_bam_args
from tests.testing_helpers import data_path


def _write_chr1_grch37_vcf(path):
    """One-row GRCh37 VCF overlapping tests/data/primary.chr1.bam."""
    # Find the first mapped read position in primary.chr1.bam so the locus is covered.
    bam_path = data_path("data/primary.chr1.bam")
    with pysam.AlignmentFile(bam_path, "rb") as handle:
        read = next(r for r in handle.fetch(until_eof=True) if not r.is_unmapped and r.reference_start >= 0)
        chrom = handle.get_reference_name(read.reference_id)
        pos = read.reference_start + 1
        base = (read.query_sequence or "A")[0].upper()
        if base not in "ACGT":
            base = "A"
        alt = "G" if base != "G" else "C"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{chrom}\t{pos}\t.\t{base}\t{alt}\t.\tPASS\t.\n"
    )
    return chrom, pos, base, alt


def _copy_indexed_bam(src_bam, dst_bam):
    shutil.copy2(src_bam, dst_bam)
    src_bai = f"{src_bam}.bai"
    dst_bai = f"{dst_bam}.bai"
    shutil.copy2(src_bai, dst_bai)
    return dst_bam


def _build_synthetic_cram(tmp_path, name="reads.cram", contig="1", seq="ACGT" * 25):
    """Build a real indexed CRAM that requires its reference FASTA for decoding."""
    ref_fa = tmp_path / f"{name}.fa"
    ref_fa.write_text(f">{contig}\n{seq}\n")
    pysam.faidx(str(ref_fa))

    bam_path = tmp_path / f"{name}.tmp.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": len(seq)}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        rec = pysam.AlignedSegment(out.header)
        rec.query_name = "cram_read_1"
        rec.flag = 0
        rec.reference_id = 0
        rec.reference_start = 10
        rec.mapping_quality = 60
        rec.cigar = [(0, 20)]
        # Introduce an alt base at 0-based position 15 (1-based pos 16)
        read_seq = list(seq[10:30])
        orig = read_seq[5]
        alt = "G" if orig != "G" else "T"
        read_seq[5] = alt
        rec.query_sequence = "".join(read_seq)
        rec.query_qualities = pysam.qualitystring_to_array("I" * 20)
        out.write(rec)

    cram_path = tmp_path / name
    with (
        pysam.AlignmentFile(str(bam_path), "rb") as src,
        pysam.AlignmentFile(str(cram_path), "wc", template=src, reference_filename=str(ref_fa)) as dst,
    ):
        for rec in src.fetch(until_eof=True):
            dst.write(rec)
    pysam.index(str(cram_path))
    bam_path.unlink()
    return cram_path, ref_fa, contig, 16, orig, alt


def test_allele_counts_min_base_quality_matches_direct_bam_across_manifest_and_multi_bam(tmp_path):
    """#926: direct BAM, 1-row manifest, multiple samples, and pooled BAMs all report identical base-quality columns."""
    vcf_path = tmp_path / "case.vcf"
    _write_chr1_grch37_vcf(vcf_path)
    bam1 = _copy_indexed_bam(data_path("data/primary.chr1.bam"), tmp_path / "lib1.bam")
    bam2 = _copy_indexed_bam(data_path("data/primary.chr1.bam"), tmp_path / "lib2.bam")

    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(
        json.dumps({"samples": [{"sample_id": "S1", "libraries": [{"library_id": "L1", "path": str(bam1)}]}]})
    )

    direct_out = tmp_path / "direct.csv"
    manifest_out = tmp_path / "manifest.csv"
    multi_out = tmp_path / "multi.csv"
    pooled_out = tmp_path / "pooled.csv"

    commands.run([
        "allele-counts", "--vcf", str(vcf_path), "--genome", "GRCh37",
        "--bam", str(bam1), "--min-base-quality", "20", "-o", str(direct_out),
    ])
    commands.run([
        "allele-counts", "--vcf", str(vcf_path), "--genome", "GRCh37",
        "--sample-manifest", str(manifest_path), "--min-base-quality", "20", "-o", str(manifest_out),
    ])
    commands.run([
        "allele-counts", "--vcf", str(vcf_path), "--genome", "GRCh37",
        "--bam", str(bam1), "--bam", str(bam2), "--rna-multiple-samples",
        "--min-base-quality", "20", "-o", str(multi_out),
    ])
    commands.run([
        "allele-counts", "--vcf", str(vcf_path), "--genome", "GRCh37",
        "--bam", str(bam1), "--bam", str(bam2), "--rna-combine-alignment-files",
        "--pooled-sample-id", "POOL", "--min-base-quality", "20", "-o", str(pooled_out),
    ])

    direct_df = pd.read_csv(direct_out)
    manifest_df = pd.read_csv(manifest_out)
    multi_df = pd.read_csv(multi_out)
    pooled_df = pd.read_csv(pooled_out)

    quality_cols = [c for c in direct_df.columns if "base_quality" in c]
    assert len(quality_cols) == 19
    assert list(manifest_df.columns) == ["sample_id", "library_ids", *direct_df.columns]
    assert list(multi_df.columns) == ["sample_id", "library_ids", *direct_df.columns]
    assert list(pooled_df.columns) == ["sample_id", "library_ids", *direct_df.columns]

    for col in quality_cols:
        assert int(manifest_df[col].iloc[0]) == int(direct_df[col].iloc[0])
        assert int(multi_df[col].iloc[0]) == int(direct_df[col].iloc[0])
        assert int(multi_df[col].iloc[1]) == int(direct_df[col].iloc[0])
    # Pooled libraries combine two distinct physical libraries -> double counts, same threshold.
    assert int(pooled_df["min_base_quality"].iloc[0]) == 20
    assert int(pooled_df["num_alt_reads"].iloc[0]) == 2 * int(direct_df["num_alt_reads"].iloc[0])


@pytest.mark.parametrize("mode", ["direct", "manifest", "multiple_samples", "combine"])
def test_allele_counts_rejects_out_of_range_min_base_quality_in_all_modes(tmp_path, mode):
    """#926: --min-base-quality 256 exits 2 with no output in every input mode."""
    vcf_path = tmp_path / "case.vcf"
    _write_chr1_grch37_vcf(vcf_path)
    bam1 = _copy_indexed_bam(data_path("data/primary.chr1.bam"), tmp_path / "lib1.bam")
    bam2 = _copy_indexed_bam(data_path("data/primary.chr1.bam"), tmp_path / "lib2.bam")
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(
        json.dumps({"samples": [{"sample_id": "S1", "libraries": [{"library_id": "L1", "path": str(bam1)}]}]})
    )
    out_path = tmp_path / f"out_{mode}.csv"

    argv = ["allele-counts", "--vcf", str(vcf_path), "--genome", "GRCh37", "--min-base-quality", "256", "-o", str(out_path)]
    if mode == "direct":
        argv += ["--bam", str(bam1)]
    elif mode == "manifest":
        argv += ["--sample-manifest", str(manifest_path)]
    elif mode == "multiple_samples":
        argv += ["--bam", str(bam1), "--bam", str(bam2), "--rna-multiple-samples"]
    else:
        argv += ["--bam", str(bam1), "--bam", str(bam2), "--rna-combine-alignment-files"]

    with pytest.raises(SystemExit) as err:
        commands.run(argv)
    assert err.value.code == 2
    assert not out_path.exists()


def test_allele_counts_forwards_cram_reference_and_preserves_library_override(tmp_path):
    """#926: CLI --cram-reference decodes manifest CRAMs while keeping per-library manifest reference overrides."""
    cram1, ref1, contig, pos, orig, alt = _build_synthetic_cram(tmp_path, name="s1.cram", seq="ACGT" * 25)
    # Build a second CRAM with a distinct reference sequence (all 'C's -> base 'C' mutated to 'G',
    # wait: make read carry 'A' at pos 16 so decoding with ref2 yields num_other_reads == 1,
    # whereas decoding with ref1 fails CRAM slice MD5 verification!).
    cram2, ref2, _, _, _, _ = _build_synthetic_cram(tmp_path, name="s2.cram", seq="GGGG" * 25)
    # In cram2, ref2[15] == 'G' -> alt in cram2 is 'T' (which equals ref1[15] == 'T' -> num_ref_reads == 1!).
    vcf_path = tmp_path / "cram.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{contig}\t{pos}\t.\t{orig}\t{alt}\t.\tPASS\t.\n"
    )
    # Library S1 relies on CLI --cram-reference (ref1); Library S2 declares its own reference_filename (ref2).
    manifest_path = tmp_path / "cram_manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                "samples": [
                    {"sample_id": "S1", "libraries": [{"library_id": "L1", "path": str(cram1)}]},
                    {
                        "sample_id": "S2",
                        "libraries": [
                            {"library_id": "L2", "path": str(cram2), "reference_filename": str(ref2)}
                        ],
                    },
                ]
            }
        )
    )
    out_path = tmp_path / "cram_counts.csv"
    commands.run([
        "allele-counts",
        "--vcf", str(vcf_path),
        "--genome", "GRCh37",
        "--sample-manifest", str(manifest_path),
        "--cram-reference", str(ref1),
        "--min-base-quality", "20",
        "-o", str(out_path),
    ])
    df = pd.read_csv(out_path)
    assert list(df["sample_id"]) == ["S1", "S2"]
    assert int(df.loc[df["sample_id"] == "S1", "num_alt_reads"].iloc[0]) == 1
    assert int(df.loc[df["sample_id"] == "S1", "alt_base_quality_passed_reads"].iloc[0]) == 1
    assert int(df.loc[df["sample_id"] == "S2", "num_ref_reads"].iloc[0]) == 1
    assert int(df["min_base_quality"].iloc[0]) == 20


def test_every_single_library_command_uses_single_bam_action():
    """#936: every registered command with --bam except run and allele-counts rejects repeated --bam."""
    multi_bam_commands = {"run", "allele-counts"}
    checked = set()
    for name, (mod_name, _) in sorted(commands.COMMANDS.items()):
        mod = import_module(f"isovar.cli.{mod_name}")
        parser = mod.make_parser()
        # Check top-level parser and any subparsers (e.g., isoforms reconstruct).
        parsers = [(name, parser)]
        for action in parser._actions:
            if hasattr(action, "choices") and isinstance(action.choices, dict):
                for sub_name, sub_parser in action.choices.items():
                    if hasattr(sub_parser, "_actions"):
                        parsers.append((f"{name} {sub_name}", sub_parser))
        for full_name, p in parsers:
            for action in p._actions:
                if "--bam" in action.option_strings:
                    checked.add(full_name)
                    assert isinstance(action, BamPathAction), f"{full_name} uses {type(action)}"
                    if name in multi_bam_commands:
                        assert action.allow_multiple is True, f"{full_name} should allow multiple --bam"
                    else:
                        assert action.allow_multiple is False, f"{full_name} must reject repeated --bam"
    assert len(checked) >= 19
    assert {"protein-hypotheses", "protein-sequences", "translations", "allele-reads", "evidence-report", "rna-candidates", "isoforms reconstruct"}.issubset(checked)


@pytest.mark.parametrize("subcmd", [
    "protein-hypotheses",
    "protein-sequences",
    "translations",
    "allele-reads",
    "evidence-report",
])
@pytest.mark.parametrize("missing_first", [True, False])
def test_single_library_commands_reject_repeated_bam_in_both_orders_without_output(tmp_path, subcmd, missing_first):
    """#936: repeated --bam fails with exit 2 and creates no output file regardless of order."""
    vcf_path = tmp_path / "case.vcf"
    _write_chr1_grch37_vcf(vcf_path)
    real_bam = data_path("data/primary.chr1.bam")
    missing_bam = str(tmp_path / "missing.bam")
    bams = [missing_bam, real_bam] if missing_first else [real_bam, missing_bam]
    out_path = tmp_path / f"{subcmd}.out"

    argv = [subcmd, "--vcf", str(vcf_path), "--genome", "GRCh37", "--bam", bams[0], "--bam", bams[1]]
    if subcmd == "protein-hypotheses":
        argv += ["--sample-id", "S1", "--output", str(out_path)]
    elif subcmd == "evidence-report":
        argv += ["--sample-id", "S1", "--output", str(out_path)]
    else:
        argv += ["-o", str(out_path)]

    with pytest.raises(SystemExit) as err:
        commands.run(argv)
    assert err.value.code == 2
    assert not out_path.exists()


def test_vaxrank_enable_multi_bam_args_enables_multiple_without_mutating_action_class():
    """#936: downstream make_isovar_arg_parser + enable_multi_bam_args stays compatible without __class__ hacks."""
    parser = make_isovar_arg_parser()
    bam_action = next(a for a in parser._actions if "--bam" in a.option_strings)
    original_cls = type(bam_action)
    assert original_cls is BamPathAction
    assert bam_action.allow_multiple is False

    enable_multi_bam_args(parser)
    assert type(bam_action) is original_cls
    assert bam_action.allow_multiple is True

    args = parser.parse_args(["--bam", "a.bam", "--bam", "b.bam", "--rna-multiple-samples"])
    assert args.bam == "a.bam"
    assert args.bams == ["a.bam", "b.bam"]
