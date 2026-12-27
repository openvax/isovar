"""Every command checks its outputs before working and never overwrites its inputs.

Each case comes from running the CLI on Sid data (#661): outputs replaced the
VCF or input JSON, failed after the whole analysis, or ignored ``.gz``.
"""

from argparse import ArgumentParser, Namespace
import gzip
import json

import pytest

from isovar.cli.commands import run
from isovar.cli.validation import CommandInputError, check_outputs, input_error
from isovar.json_files import json_stem, read_json, write_json


def test_an_output_may_not_overwrite_an_input_named_in_any_option(tmp_path):
    vcf, maf, profile = (tmp_path / name for name in ("calls.vcf", "calls.maf", "profile.json"))
    for path in (vcf, maf, profile):
        path.write_text("keep")
    args = Namespace(vcf=[str(vcf)], maf=str(maf), read_end_profile=profile, output=None, count=3)
    for target in (vcf, maf, profile):
        args.output = str(target)
        with pytest.raises(CommandInputError, match="would overwrite an input file"):
            check_outputs(args, "output")
    args.output = str(tmp_path / "new.json")
    check_outputs(args, "output")
    # A previous output may be replaced.
    (tmp_path / "new.json").write_text("old")
    check_outputs(args, "output")
    assert all(path.read_text() == "keep" for path in (vcf, maf, profile))


def test_outputs_are_files_in_existing_directories_and_distinct(tmp_path):
    (tmp_path / "a-directory").mkdir()
    (tmp_path / "a-file").write_text("")
    args = Namespace(output=str(tmp_path / "a-directory"), plot_dir=str(tmp_path / "a-file"))
    with pytest.raises(CommandInputError, match="Output is a directory"):
        check_outputs(args, "output")
    with pytest.raises(CommandInputError, match="Output directory is an existing file"):
        check_outputs(args, directories=("plot_dir",))
    with pytest.raises(CommandInputError, match="Output directory does not exist"):
        check_outputs(args, str(tmp_path / "missing" / "out.json"))
    with pytest.raises(CommandInputError, match="must be distinct"):
        check_outputs(args, str(tmp_path / "x.json"), str(tmp_path / "x.json"))


def test_outputs_reject_symlink_and_hardlink_aliases_before_writing(tmp_path, capsys):
    """Aliased output destinations (parent symlink, file symlink, hardlink) fail before writes (#798)."""
    import os
    from isovar.cli.isovar_antigen_report import run as run_antigen_report

    sub = tmp_path / "sub"
    sub.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(sub, target_is_directory=True)
    args = Namespace()

    # Non-existent files aliased through a symlinked parent directory.
    pdf = sub / "report.pdf"
    aliased_pdf = alias / "report.pdf"
    with pytest.raises(CommandInputError, match="must be distinct"):
        check_outputs(args, str(pdf), str(aliased_pdf))

    # Dangling file symlink pointing to another output.
    dangling = tmp_path / "dangling.pdf"
    dangling.symlink_to(pdf)
    with pytest.raises(CommandInputError, match="must be distinct"):
        check_outputs(args, str(pdf), str(dangling))

    # Existing file aliased via symlinked parent, direct symlink, and hardlink.
    pdf.write_bytes(b"%PDF-1.4")
    hardlink = tmp_path / "hardlink.pdf"
    os.link(pdf, hardlink)
    for other in (aliased_pdf, dangling, hardlink):
        with pytest.raises(CommandInputError, match="must be distinct"):
            check_outputs(args, str(pdf), str(other))

    # End-to-end antigen-report reproducer refuses before writing either PDF or JSON.
    pdf.unlink()
    tsv = tmp_path / "mini.tsv"
    tsv.write_text(
        "sample_id\tcall_id\tref\talt\texon_overlap\talt_reads\tprotein_count\torfdata_coding_block_overlap\n"
        "S\tcall1\tA\tG\tTrue\t0\t0\tFalse\n"
    )
    with pytest.raises(SystemExit) as error:
        run_antigen_report([
            "--sample-id", "S",
            "--small-variant-tsv", str(tsv),
            "--output", str(pdf),
            "--output-json", str(aliased_pdf),
        ])
    assert error.value.code == 2
    assert "must be distinct" in capsys.readouterr().err
    assert not pdf.exists()


def test_input_errors_are_one_line_without_the_usage_block(capsys):
    parser = ArgumentParser(prog="isovar example")
    parser.add_argument("--many", help="an option whose usage would bury the message")
    with pytest.raises(SystemExit) as error:
        input_error(parser, CommandInputError("Output x.json would overwrite an input file"))
    assert error.value.code == 2
    assert capsys.readouterr().err == "isovar example: error: Output x.json would overwrite an input file\n"


def test_json_files_compress_by_name_and_replace_atomically(tmp_path, monkeypatch):
    for name in ("result.json", "result.json.gz"):
        path = tmp_path / name
        write_json(path, {"b": [1, 2]})
        assert read_json(path) == {"b": [1, 2]}
        assert (path.read_bytes()[:2] == b"\x1f\x8b") == name.endswith(".gz")
    path = tmp_path / "result.json"

    def fail(*args, **kwargs):
        raise TypeError("not serializable")
    monkeypatch.setattr(json, "dumps", fail)
    with pytest.raises(TypeError):
        write_json(path, {"replaced": True})
    assert read_json(path) == {"b": [1, 2]}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["result.json", "result.json.gz"]
    assert json_stem(tmp_path / "x.json.gz").name == json_stem(tmp_path / "x.json").name == "x"


def test_protein_hypotheses_writes_gzip_with_the_tsv_beside_the_stem(tmp_path):
    from isovar.protein_hypotheses import protein_hypotheses_tsv_path, write_protein_hypotheses

    assert protein_hypotheses_tsv_path(tmp_path / "x.json.gz") == tmp_path / "x.tsv"
    assert protein_hypotheses_tsv_path(tmp_path / "x.json") == tmp_path / "x.tsv"
    assert protein_hypotheses_tsv_path(tmp_path / "x.out") == tmp_path / "x.out.tsv"
    export = dict(schema="isovar.protein_hypotheses.v2", events=[])
    paths = write_protein_hypotheses(export, tmp_path / "x.json.gz")
    with gzip.open(paths["json"], "rt") as stream:
        assert json.load(stream)["schema"] == "isovar.protein_hypotheses.v2"
    assert b"\r\n" not in paths["tsv"].read_bytes()


@pytest.mark.parametrize("command, outputs", [
    ("protein-hypotheses", ["--output", "{vcf}"]),
    ("patient-background-pairs", ["--output", "{vcf}"]),
    ("run", ["--output", "{directory}"]),
])
def test_commands_refuse_outputs_before_reading_reads(command, outputs, tmp_path, capsys):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    (tmp_path / "directory").mkdir()
    values = [value.format(vcf=vcf, directory=tmp_path / "directory") for value in outputs]
    with pytest.raises(SystemExit) as error:
        run([command, "--vcf", str(vcf), "--bam", str(tmp_path / "not-read.bam"), "--genome", "GRCh38",
             "--sample-id", "s"][:None if command != "run" else -2] + values)
    assert error.value.code == 2
    err = capsys.readouterr().err
    assert err.startswith("isovar %s: error: Output" % command) and "usage:" not in err
    assert vcf.read_text().startswith("##fileformat")


def test_json_commands_read_and_write_gzip(tmp_path, capsys):
    interpretations = tmp_path / "in.json.gz"
    write_json(interpretations, [{"not": "an object"}])
    with pytest.raises(SystemExit) as error:
        run(["allele-interpretations", "--input", str(interpretations), "--bam", str(tmp_path / "x.bam"),
             "--sample-id", "s", "--output", str(interpretations)])
    assert error.value.code == 2 and "would overwrite an input file" in capsys.readouterr().err
    with pytest.raises(SystemExit) as error:
        run(["allele-interpretations", "--input", str(interpretations), "--bam", str(tmp_path / "x.bam"),
             "--sample-id", "s", "--output", str(tmp_path / "out.json.gz")])
    assert error.value.code == 2 and "exactly the keys" in capsys.readouterr().err


def test_antigen_report_counts_blank_calls_as_unmeasured_and_guards_its_inputs(tmp_path, capsys):
    from isovar.antigen_report import load_small_variants, small_variant_summary

    tsv = tmp_path / "calls.tsv"
    fields = ["sample_id", "call_id", "ref", "alt", "exon_overlap", "alt_reads", "protein_count",
              "orfdata_coding_block_overlap"]
    rows = [["T1", "a", "G", "T", "True", "7", "1", "False"],
            # An unresolved chromosome: the evidence report leaves counts blank.
            ["T1", "b", "C", "A", "True", "", "", "False"]]
    tsv.write_text("\n".join("\t".join(row) for row in [fields] + rows) + "\n")
    summary = small_variant_summary(load_small_variants(tsv, "T1"))
    assert summary["rna_unmeasured"] == 1 and summary["rna_alt_observed"] == 1
    assert summary["exonic_reads_by_class"] == {"SNV": [7]}
    with pytest.raises(SystemExit) as error:
        run(["antigen-report", "--sample-id", "T1", "--output", str(tmp_path / "r.pdf"),
             "--small-variant-tsv", str(tsv), "--output-json", str(tsv)])
    assert error.value.code == 2 and "would overwrite an input file" in capsys.readouterr().err
    assert tsv.read_text().startswith("sample_id")


def test_cohort_reports_are_never_rendered_from_a_source_selection(tmp_path):
    from isovar.cohort import run_cohort

    with pytest.raises(ValueError, match="Reports cover every source"):
        run_cohort(tmp_path / "manifest.json", tmp_path / "out", source_ids=["T1"])
    with pytest.raises(SystemExit) as error:
        run(["cohort-report", "--manifest", str(tmp_path / "manifest.json"), "--output-dir", str(tmp_path / "out"),
             "--render-only", "--resume"])
    assert error.value.code == 2


def test_sv_source_rejects_an_unknown_assembly_before_reading_rows(tmp_path, capsys):
    from isovar.sv_rna_audit import file_sha256

    vcf = tmp_path / "sv.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(SystemExit) as error:
        run(["sv-source", "--vcf", str(vcf), "--sha256", file_sha256(vcf), "--reference-name", "banana",
             "--output", str(tmp_path / "out.json")])
    assert error.value.code == 2
    assert "Unknown reference assembly 'banana'" in capsys.readouterr().err
    assert not (tmp_path / "out.json").exists()


def test_a_failed_isoform_reconstruction_leaves_no_output_directory(tmp_path, capsys):
    # The directory used to be created first, so repeating a failed run hit "File exists".
    output = tmp_path / "isoforms"
    command = ["isoforms", "reconstruct", "--bam", str(tmp_path / "missing.bam"), "--sample-id", "s",
               "--gene", "TPST1", "--genome-fasta", str(tmp_path / "missing.fa"),
               "--gtf", str(tmp_path / "missing.gtf"), "--output-dir", str(output)]
    for _ in range(2):
        with pytest.raises(SystemExit) as error:
            run(command)
        assert error.value.code == 2 and "File exists" not in capsys.readouterr().err
        assert not output.exists()


@pytest.mark.parametrize("subcommand", ["allele-counts", "run"])
def test_manifest_commands_refuse_to_overwrite_manifest_inputs_indexes_and_normals(
    subcommand, tmp_path, capsys
):
    """Regression for #923: --sample-manifest libraries, references, indexes and normals stay intact."""
    import os
    import shutil
    from pathlib import Path

    fixture_bam = Path(__file__).parent / "data" / "primary.chr1.bam"
    fixture_bai = Path(__file__).parent / "data" / "primary.chr1.bam.bai"
    case_bam = tmp_path / "case.bam"
    case_bai = tmp_path / "case.bam.bai"
    shutil.copy2(fixture_bam, case_bam)
    shutil.copy2(fixture_bai, case_bai)
    ref_fasta = tmp_path / "ref.fa"
    ref_fasta.write_text(">1\nACGT\n")
    ref_fai = tmp_path / "ref.fa.fai"
    ref_fai.write_text("1\t4\t3\t4\t5\n")
    normal_bam = tmp_path / "S.normal.bam"
    normal_bai = tmp_path / "S.normal.bam.bai"
    shutil.copy2(fixture_bam, normal_bam)
    shutil.copy2(fixture_bai, normal_bai)

    vcf = tmp_path / "case.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\tPASS\t.\n"
    )
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "sample_id\tpath\treference_filename\n"
        f"S\t{case_bam.name}\t{ref_fasta.name}\n"
    )

    symlink_bam = tmp_path / "symlink.bam"
    symlink_bam.symlink_to(case_bam)
    hardlink_bam = tmp_path / "hardlink.bam"
    os.link(case_bam, hardlink_bam)
    hardlink_bai = tmp_path / "hardlink.bai"
    os.link(case_bai, hardlink_bai)

    protected = [case_bam, case_bai, ref_fasta, ref_fai, normal_bam, normal_bai]
    snapshots = {path: path.read_bytes() for path in protected}

    base_cmd = [subcommand, "--vcf", str(vcf), "--genome", "GRCh37", "--sample-manifest", str(manifest)]
    targets = [case_bam, symlink_bam, hardlink_bam, case_bai, hardlink_bai, ref_fasta, ref_fai]
    if subcommand == "run":
        base_cmd += ["--normal-bam", str(tmp_path / "{sample_id}.normal.bam")]
        targets.extend([normal_bam, normal_bai])

    for target in targets:
        with pytest.raises(SystemExit) as error:
            run(base_cmd + ["-o", str(target)])
        assert error.value.code == 2
        assert "would overwrite an input file" in capsys.readouterr().err
        for path, expected_bytes in snapshots.items():
            assert path.read_bytes() == expected_bytes


def test_rna_candidates_uses_file_identity_checks_for_all_inputs_and_outputs(tmp_path, capsys):
    """Regression for #930: rna-candidates protects JSON, BAM, CRAM ref, derived TSV and FASTA."""
    import os
    import shutil
    from pathlib import Path
    from isovar import write_rna_candidates
    from .test_proteome_adapter import exported

    candidate_json = tmp_path / "input.json"
    write_rna_candidates(exported(), candidate_json, write_tsv=False)
    json_bytes = candidate_json.read_bytes()

    fixture_bam = Path(__file__).parent / "data" / "primary.chr1.bam"
    fixture_bai = Path(__file__).parent / "data" / "primary.chr1.bam.bai"
    case_bam = tmp_path / "case.bam"
    case_bai = tmp_path / "case.bam.bai"
    shutil.copy2(fixture_bam, case_bam)
    shutil.copy2(fixture_bai, case_bai)
    bam_bytes = case_bam.read_bytes()
    bai_bytes = case_bai.read_bytes()

    cram_ref = tmp_path / "ref.fa"
    cram_ref.write_text(">1\nACGT\n")
    ref_bytes = cram_ref.read_bytes()

    # 1. Direct table output hardlinked to input JSON.
    hard_tsv = tmp_path / "hard_out.tsv"
    os.link(candidate_json, hard_tsv)
    with pytest.raises(SystemExit) as error:
        run(["rna-candidates", "--input", str(candidate_json), "-o", str(hard_tsv)])
    assert error.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert candidate_json.read_bytes() == json_bytes

    # 2. Derived companion TSV hardlinked to input JSON when writing JSON output.
    derived_tsv = tmp_path / "derived.tsv"
    os.link(candidate_json, derived_tsv)
    derived_json = tmp_path / "derived.json"
    with pytest.raises(SystemExit) as error:
        run(["rna-candidates", "--input", str(candidate_json), "-o", str(derived_json)])
    assert error.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert candidate_json.read_bytes() == json_bytes
    assert not derived_json.exists()

    # 3. Output aliasing --bam, --bam index, or --cram-reference (direct, symlink, hardlink).
    symlink_bam = tmp_path / "link.bam"
    symlink_bam.symlink_to(case_bam)
    hard_bam = tmp_path / "hard.bam"
    os.link(case_bam, hard_bam)
    for target in (case_bam, symlink_bam, hard_bam, case_bai, cram_ref):
        with pytest.raises(SystemExit) as error:
            run([
                "rna-candidates",
                "--input", str(candidate_json),
                "--bam", str(case_bam),
                "--cram-reference", str(cram_ref),
                "-o", str(target),
            ])
        assert error.value.code == 2
        assert "would overwrite an input file" in capsys.readouterr().err
        assert case_bam.read_bytes() == bam_bytes
        assert case_bai.read_bytes() == bai_bytes
        assert cram_ref.read_bytes() == ref_bytes
        assert candidate_json.read_bytes() == json_bytes

    # 4. Hardlinked output pair (--output JSON and --output-fasta, or derived TSV and FASTA).
    out_json = tmp_path / "pair.json"
    out_json.write_text("{}")
    out_tsv = tmp_path / "pair.tsv"
    out_tsv.write_text("old")
    fasta_hard_json = tmp_path / "fasta_hard_json.fa"
    os.link(out_json, fasta_hard_json)
    fasta_hard_tsv = tmp_path / "fasta_hard_tsv.fa"
    os.link(out_tsv, fasta_hard_tsv)
    for fasta_target in (fasta_hard_json, fasta_hard_tsv):
        with pytest.raises(SystemExit) as error:
            run([
                "rna-candidates",
                "--input", str(candidate_json),
                "-o", str(out_json),
                "--output-fasta", str(fasta_target),
            ])
        assert error.value.code == 2
        assert "must be distinct" in capsys.readouterr().err
        assert out_json.read_text() == "{}"
        assert out_tsv.read_text() == "old"

    # 5. rna-proteome also rejects hardlinked input/output pairs.
    ref_ctx = tmp_path / "ref_ctx.json"
    ref_ctx.write_text("{}")
    hard_proteome_out = tmp_path / "hard_proteome.json"
    os.link(candidate_json, hard_proteome_out)
    with pytest.raises(SystemExit) as error:
        run([
            "rna-proteome",
            "--input", str(candidate_json),
            "--reference-context", str(ref_ctx),
            "-o", str(hard_proteome_out),
        ])
    assert error.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert candidate_json.read_bytes() == json_bytes


def test_reports_allow_rerunning_explicit_sidecars_while_guarding_inputs(tmp_path, capsys):
    """Regression for #939: explicit --output-tsv/--output-json may be overwritten on rerun."""
    import os
    from pathlib import Path
    pytest.importorskip("reportlab")

    data = Path(__file__).parent / "data" / "somatic-variant-with-2-supporting-rna-reads"
    vcf = data / "single_variant.vcf"
    bam = data / "rna.14.105849746.G.A.2-alt.sorted.bam"

    # Evidence report: default sidecars rerun cleanly.
    default_pdf = tmp_path / "default.pdf"
    base_ev = [
        "evidence-report",
        "--vcf", str(vcf),
        "--bam", str(bam),
        "--no-merge-overlapping-fragments",
        "--sample-id", "fixture",
        "--output", str(default_pdf),
    ]
    run(base_ev)
    run(base_ev)
    assert default_pdf.is_file()
    assert default_pdf.with_suffix(".tsv").is_file()
    assert default_pdf.with_suffix(".json").is_file()

    # Evidence report: explicit existing sidecars rerun cleanly.
    custom_pdf = tmp_path / "custom.pdf"
    custom_tsv = tmp_path / "custom.tsv"
    custom_json = tmp_path / "custom.json"
    custom_tsv.write_text("stale tsv")
    custom_json.write_text("stale json")
    custom_ev = [
        "evidence-report",
        "--vcf", str(vcf),
        "--bam", str(bam),
        "--no-merge-overlapping-fragments",
        "--sample-id", "fixture",
        "--output", str(custom_pdf),
        "--output-tsv", str(custom_tsv),
        "--output-json", str(custom_json),
    ]
    run(custom_ev)
    run(custom_ev)
    assert "sample_id" in custom_tsv.read_text()
    assert json.loads(custom_json.read_text())["schema"] == "isovar.evidence_report.v1"

    # Evidence report still refuses hardlink to an input file or to another output.
    vcf_copy = tmp_path / "calls.vcf"
    vcf_copy.write_text(vcf.read_text())
    hard_vcf = tmp_path / "hard_vcf.tsv"
    os.link(vcf_copy, hard_vcf)
    with pytest.raises(SystemExit) as error:
        run([
            "evidence-report",
            "--vcf", str(vcf_copy),
            "--bam", str(bam),
            "--sample-id", "fixture",
            "--output", str(tmp_path / "bad.pdf"),
            "--output-tsv", str(hard_vcf),
        ])
    assert error.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert vcf_copy.read_text() == vcf.read_text()

    hard_pdf = tmp_path / "hard_pdf.json"
    os.link(custom_pdf, hard_pdf)
    with pytest.raises(SystemExit) as error:
        run([
            "evidence-report",
            "--vcf", str(vcf),
            "--bam", str(bam),
            "--sample-id", "fixture",
            "--output", str(custom_pdf),
            "--output-json", str(hard_pdf),
        ])
    assert error.value.code == 2
    assert "must be distinct" in capsys.readouterr().err

    # Antigen report: default and explicit existing --output-json rerun cleanly.
    ag_pdf = tmp_path / "antigen.pdf"
    ag_json = tmp_path / "antigen_custom.json"
    ag_json.write_text("stale")
    ag_default = [
        "antigen-report",
        "--sample-id", "fixture",
        "--small-variant-tsv", str(custom_tsv),
        "--output", str(ag_pdf),
    ]
    run(ag_default)
    run(ag_default)
    assert ag_pdf.with_suffix(".json").is_file()

    ag_explicit = ag_default + ["--output-json", str(ag_json)]
    run(ag_explicit)
    run(ag_explicit)
    assert json.loads(ag_json.read_text())["sample_id"] == "fixture"

    # Antigen report still refuses hardlinked input overwrite via --output-json.
    hard_ag_in = tmp_path / "hard_ag_in.json"
    os.link(custom_tsv, hard_ag_in)
    with pytest.raises(SystemExit) as error:
        run([
            "antigen-report",
            "--sample-id", "fixture",
            "--small-variant-tsv", str(custom_tsv),
            "--output", str(tmp_path / "bad_ag.pdf"),
            "--output-json", str(hard_ag_in),
        ])
    assert error.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert "sample_id" in custom_tsv.read_text()


def test_force_cannot_overwrite_inputs_in_rna_paths_features_origin_and_cohort(tmp_path, capsys):
    """#995: --force must never overwrite inputs, and cohort refuses overwriting input manifest."""
    from isovar.cohort import run_cohort

    in_json = tmp_path / "input.json"
    in_json.write_text('{"sentinel": true}\n')
    in_bytes = in_json.read_bytes()
    dummy_bam = tmp_path / "reads.bam"
    dummy_bam.write_bytes(b"BAM_SENTINEL")
    bam_bytes = dummy_bam.read_bytes()
    dummy_ref = tmp_path / "ref.fa"
    dummy_ref.write_text(">1\nACGT\n")

    for argv, protected, expected in [
        (
            ["variant-rna-paths", "--input", str(in_json), "--bam", str(dummy_bam),
             "--genome-fasta", str(dummy_ref), "--source", "test-src",
             "--force", "--output", str(in_json)],
            in_json,
            in_bytes,
        ),
        (
            ["variant-rna-paths", "--input", str(in_json), "--bam", str(dummy_bam),
             "--genome-fasta", str(dummy_ref), "--source", "test-src",
             "--force", "--output", str(dummy_bam)],
            dummy_bam,
            bam_bytes,
        ),
        (
            ["rna-features", "--bam", str(dummy_bam), "--features", str(in_json),
             "--sample-id", "S1", "--source", "test-src", "--force", "--output", str(in_json)],
            in_json,
            in_bytes,
        ),
        (
            ["rna-origin", "--bam", str(dummy_bam), "--hypotheses", str(in_json),
             "--sample-id", "S1", "--source", "test-src", "--force", "--output", str(in_json)],
            in_json,
            in_bytes,
        ),
    ]:
        with pytest.raises(SystemExit) as err:
            run(argv)
        assert err.value.code == 2
        assert "would overwrite an input file" in capsys.readouterr().err
        assert protected.read_bytes() == expected

    # Cohort run refuses when output_dir/manifest.json resolves to the input manifest.
    manifest = tmp_path / "manifest.json"
    manifest.write_text('{"schema": "isovar.cohort_manifest.v1", "samples": [], "sources": [], "files": {}}\n')
    manifest_bytes = manifest.read_bytes()
    with pytest.raises(ValueError, match="overwrite input manifest"):
        run_cohort(manifest, tmp_path, render=False)
    assert manifest.read_bytes() == manifest_bytes


def test_patient_background_pairs_and_calibrate_phasing_expand_tilde_and_create_parents(
    tmp_path, monkeypatch
):
    """#995: patient-background-pairs and calibrate-phasing expand ~ and create parent dirs."""
    from pathlib import Path
    import shutil
    from types import SimpleNamespace
    from pyensembl import EnsemblRelease
    from isovar.cli import isovar_calibrate_phasing

    # Pin PYENSEMBL_CACHE_DIR to the real cache root before changing HOME (datacache appends "pyensembl").
    import os
    import datacache

    if not os.environ.get("PYENSEMBL_CACHE_DIR"):
        monkeypatch.setenv(
            "PYENSEMBL_CACHE_DIR",
            str(Path(datacache.get_data_dir("pyensembl")).parent),
        )
    monkeypatch.setenv("HOME", str(tmp_path))

    data_dir = Path(__file__).parent / "data"
    bam = tmp_path / "cal.bam"
    bai = tmp_path / "cal.bam.bai"
    shutil.copy2(data_dir / "primary.chr1.bam", bam)
    shutil.copy2(data_dir / "primary.chr1.bam.bai", bai)
    vcf = tmp_path / "somatic.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )

    # 1. patient-background-pairs
    run([
        "patient-background-pairs",
        "--vcf", str(vcf),
        "--bam", str(bam),
        "--sample-id", "S1",
        "--genome", "GRCh37",
        "--output", "~/bg_nested/pairs.json",
    ])
    pairs_out = tmp_path / "bg_nested" / "pairs.json"
    assert pairs_out.is_file()

    # 2. calibrate-phasing
    cal_manifest = tmp_path / "cal_manifest.json"
    cal_manifest.write_text(json.dumps({
        "schema": "isovar.phasing_calibration_manifest.v1",
        "genome": "GRCh37",
        "reference_fasta": "ref.fa",
        "targets": [],
    }))
    monkeypatch.setattr(
        isovar_calibrate_phasing,
        "_calibrate",
        lambda manifest, base_path: SimpleNamespace(
            profile_rows=lambda: [],
            confidence=0.95,
            report=[],
        ),
    )
    run([
        "calibrate-phasing",
        "--manifest", str(cal_manifest),
        "--output", "~/cal_nested/rates.json",
        "--report", "~/cal_nested/report.json",
    ])
    assert (tmp_path / "cal_nested" / "rates.json").is_file()
    assert (tmp_path / "cal_nested" / "report.json").is_file()


def test_cli_alignment_handles_are_closed_on_return_and_error(tmp_path, monkeypatch):
    """#995: CLI helpers close internally opened pysam.AlignmentFile handles on return and error."""
    from types import SimpleNamespace
    from isovar.cli import main_args, rna_args, isovar_evidence_report

    class _TrackingAlignment:
        def __init__(self):
            self.closed = False

        def close(self):
            self.closed = True

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            self.close()
            return False

    # 1. run_isovar_from_parsed_args closes internally opened handle on success and exception,
    #    but leaves caller-supplied alignment_file open.
    opened_handles = []

    def fake_open(args, **kwargs):
        handle = _TrackingAlignment()
        opened_handles.append(handle)
        return handle

    monkeypatch.setattr(main_args, "read_collector_from_args", lambda args: object())
    monkeypatch.setattr(main_args, "protein_sequence_creator_from_args", lambda args: object())
    monkeypatch.setattr(main_args, "filter_threshold_dict_from_args", lambda args: {})
    monkeypatch.setattr(main_args, "variant_collection_from_args", lambda args, **kw: [])
    monkeypatch.setattr(main_args, "germline_variants_from_args", lambda args, v: None)
    monkeypatch.setattr(
        main_args,
        "dna_annotation_options_from_args",
        lambda args, v: (SimpleNamespace(extra_orfs=None, annotator=None, raise_on_error=None), None),
    )
    monkeypatch.setattr(main_args, "sv_kwargs_from_args", lambda args, v: {})
    monkeypatch.setattr(main_args, "alignment_file_from_args", fake_open)
    monkeypatch.setattr(main_args, "phasing_parameters_from_args", lambda args, v: {})
    monkeypatch.setattr("isovar.main.run_isovar", lambda **kw: ["ok"])

    dummy_args = SimpleNamespace(bam="x.bam", normal_bam=None)
    assert main_args.run_isovar_from_parsed_args(dummy_args) == ["ok"]
    assert len(opened_handles) == 1 and opened_handles[0].closed is True

    caller_handle = _TrackingAlignment()
    assert main_args.run_isovar_from_parsed_args(dummy_args, alignment_file=caller_handle) == ["ok"]
    assert caller_handle.closed is False

    monkeypatch.setattr("isovar.main.run_isovar", lambda **kw: (_ for _ in ()).throw(RuntimeError("boom")))
    with pytest.raises(RuntimeError, match="boom"):
        main_args.run_isovar_from_parsed_args(dummy_args)
    assert len(opened_handles) == 2 and opened_handles[1].closed is True

    # 2. read_evidence_generator_from_args closes samfile on exhaustion and on early close.
    gen_handles = []

    def fake_rna_open(args):
        handle = _TrackingAlignment()
        gen_handles.append(handle)
        return handle

    class _FakeCollector:
        def read_evidence_generator(self, variants, alignment_file):
            yield ("v1", "e1")
            yield ("v2", "e2")

    monkeypatch.setattr(rna_args, "read_collector_from_args", lambda args: _FakeCollector())
    monkeypatch.setattr(rna_args, "variant_collection_from_args", lambda args: [])
    monkeypatch.setattr(rna_args, "alignment_file_from_args", fake_rna_open)

    gen1 = rna_args.read_evidence_generator_from_args(dummy_args)
    assert list(gen1) == [("v1", "e1"), ("v2", "e2")]
    assert gen_handles[0].closed is True

    gen2 = rna_args.read_evidence_generator_from_args(dummy_args)
    assert next(gen2) == ("v1", "e1")
    assert gen_handles[1].closed is False
    gen2.close()
    assert gen_handles[1].closed is True

    # 3. isovar_evidence_report resolves nc_orf_catalog BEFORE opening alignment.
    opened_report = []

    def fail_if_opened(args):
        opened_report.append(True)
        return _TrackingAlignment()

    monkeypatch.setattr(isovar_evidence_report, "alignment_file_from_args", fail_if_opened)
    monkeypatch.setattr(
        isovar_evidence_report,
        "variant_collection_from_args",
        lambda parsed: [SimpleNamespace(genome=None)],
    )
    monkeypatch.setattr(
        "isovar.ncorf_catalog.resolve_nc_orf_catalog",
        lambda *a, **kw: (_ for _ in ()).throw(ValueError("bad catalog")),
    )
    vcf = tmp_path / "ev.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    bam = tmp_path / "ev.bam"
    bam.write_bytes(b"")
    with pytest.raises(SystemExit) as err:
        isovar_evidence_report.run([
            "--vcf", str(vcf),
            "--bam", str(bam),
            "--sample-id", "S1",
            "--output", str(tmp_path / "report.pdf"),
        ])
    assert err.value.code == 2
    assert opened_report == []


def test_input_overwrite_guards_cover_germline_templates_manifests_and_clis(tmp_path, capsys, monkeypatch):
    """#1018 & #1029: ExportOutputPlan and CLI guards protect raw germline VCFs, {sample_id} templates, manifests, and output-dir files."""
    import os
    from varcode import Variant, VariantCollection
    from isovar.cli import isovar_calibrate_phasing, isovar_isoforms, isovar_main, isovar_viral
    from isovar.live_export import (
        ExportOutputPlan,
        collect_protected_export_inputs,
        run_isovar_with_exports,
        validate_live_export_paths,
    )
    from isovar.main import run_isovar
    from isovar.sample_manifest import SampleManifest, run_isovar_samples

    # 1. run_isovar protects raw germline VCF and its .tbi index from output_varcode_effects.
    somatic_vcf = tmp_path / "somatic.vcf"
    somatic_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    germline_vcf = tmp_path / "germline.vcf"
    germline_sentinel = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    germline_vcf.write_text(germline_sentinel)
    germline_tbi = tmp_path / "germline.vcf.tbi"
    germline_tbi.write_bytes(b"TBI-SENTINEL")
    tumor_bam = tmp_path / "tumor.bam"
    tumor_bam.write_bytes(b"BAM-SENTINEL")
    normal_bam = tmp_path / "S1.normal.bam"
    normal_bam.write_bytes(b"NORMAL-BAM-SENTINEL")
    normal_bai = tmp_path / "S1.normal.bam.bai"
    normal_bai.write_bytes(b"NORMAL-BAI-SENTINEL")
    normal_tpl = str(tmp_path / "{sample_id}.normal.bam")

    for target in (germline_vcf, germline_tbi):
        with pytest.raises(ValueError, match="would overwrite input file"):
            run_isovar(
                somatic_vcf,
                tumor_bam,
                germline_variants=germline_vcf,
                output_varcode_effects=target,
            )
    assert germline_vcf.read_text() == germline_sentinel
    assert germline_tbi.read_bytes() == b"TBI-SENTINEL"

    # 2. run_isovar and run_isovar_with_exports expand {sample_id} in normal_bam before checking outputs.
    for target in (normal_bam, normal_bai):
        with pytest.raises(ValueError, match="would overwrite input file"):
            run_isovar(
                somatic_vcf,
                tumor_bam,
                sample_id="S1",
                normal_bam=normal_tpl,
                output_varcode_effects=target,
            )
        with pytest.raises(ValueError, match="would overwrite input file"):
            run_isovar_with_exports(
                somatic_vcf,
                tumor_bam,
                sample_id="S1",
                normal_bam=normal_tpl,
                table_path=target,
            )
    assert normal_bam.read_bytes() == b"NORMAL-BAM-SENTINEL"
    assert normal_bai.read_bytes() == b"NORMAL-BAI-SENTINEL"

    # 3. run_isovar_samples protects the manifest file itself (path OR preloaded SampleManifest).
    manifest_tsv = tmp_path / "samples.tsv"
    manifest_text = f"sample_id\tbam\nS1\t{tumor_bam}\n"
    manifest_tsv.write_text(manifest_text)
    with pytest.raises(ValueError, match="would overwrite input file"):
        run_isovar_samples(somatic_vcf, manifest_tsv, output_varcode_effects=manifest_tsv)
    loaded_manifest = SampleManifest.load(manifest_tsv)
    assert loaded_manifest.source_path == manifest_tsv
    with pytest.raises(ValueError, match="would overwrite input file"):
        run_isovar_samples(somatic_vcf, loaded_manifest, output_phase_refined_effects=manifest_tsv)
    assert manifest_tsv.read_text() == manifest_text

    # 4. isovar run --library-cpm S1 expands {sample_id} to S1 (not "sample") before check_outputs.
    with pytest.raises(SystemExit) as err:
        isovar_main.run([
            "--vcf", str(somatic_vcf),
            "--bam", str(tumor_bam),
            "--library-cpm", "S1",
            "--normal-bam", normal_tpl,
            "--output", str(normal_bam),
        ])
    assert err.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert normal_bam.read_bytes() == b"NORMAL-BAM-SENTINEL"

    # 5. calibrate-phasing protects manifest-declared reference_fasta, target_bam, control bam, and indexes.
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">1\nACGT\n")
    ref_fai = tmp_path / "ref.fa.fai"
    ref_fai.write_text("1\t4\t3\t4\t5\n")
    ctrl_bam = tmp_path / "ctrl.bam"
    ctrl_bam.write_bytes(b"CTRL-SENTINEL")
    cal_manifest = tmp_path / "cal.json"
    cal_manifest.write_text(
        json.dumps({
            "reference_fasta": "ref.fa",
            "targets": [
                {
                    "variant": {"contig": "1", "start": 1, "ref": "A", "alt": "C"},
                    "target_bam": "tumor.bam",
                    "controls": [{"bam": "ctrl.bam"}],
                }
            ],
        })
    )
    for bad_target in (ref_fa, ref_fai, tumor_bam, ctrl_bam):
        with pytest.raises(SystemExit) as err:
            isovar_calibrate_phasing.run([
                "--manifest", str(cal_manifest),
                "--output", str(bad_target),
                "--report", str(tmp_path / "cal_report.json"),
            ])
        assert err.value.code == 2
        assert "would overwrite an input file" in capsys.readouterr().err
    assert ref_fa.read_text() == ">1\nACGT\n"
    assert ctrl_bam.read_bytes() == b"CTRL-SENTINEL"

    # 6. viral-rna and isoforms reconstruct protect input files placed inside --output-dir even with --force.
    viral_dir = tmp_path / "viral_out"
    viral_dir.mkdir()
    viral_fa = viral_dir / "sequences.fa"
    viral_fa.write_text(">V1\nACGTACGT\n")
    with pytest.raises(SystemExit) as err:
        isovar_viral.run([
            "--bam", str(tumor_bam),
            "--genome-fasta", str(viral_fa),
            "--sample-id", "S1",
            "--output-dir", str(viral_dir),
            "--force",
        ])
    assert err.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert viral_fa.read_text() == ">V1\nACGTACGT\n"

    iso_dir = tmp_path / "iso_out"
    iso_dir.mkdir()
    iso_fa = iso_dir / "transcripts.fa"
    iso_fa.write_text(">T1\nACGTACGT\n")
    iso_gtf = tmp_path / "ann.gtf"
    iso_gtf.write_text("")
    with pytest.raises(SystemExit) as err:
        isovar_isoforms.run([
            "reconstruct",
            "--bam", str(tumor_bam),
            "--genome-fasta", str(iso_fa),
            "--gtf", str(iso_gtf),
            "--annotation-version", "1",
            "--gene", "TP53",
            "--sample-id", "S1",
            "--output-dir", str(iso_dir),
            "--force",
        ])
    assert err.value.code == 2
    assert "would overwrite an input file" in capsys.readouterr().err
    assert iso_fa.read_text() == ">T1\nACGTACGT\n"

    # 7. #1029: validate_live_export_paths catches hardlinks in O(O+I) without os.path.samefile,
    #    and ExportOutputPlan / collect_protected_export_inputs skips Variant objects cleanly.
    hardlink = tmp_path / "tumor_hardlink.bam"
    os.link(tumor_bam, hardlink)
    monkeypatch.setattr(
        os.path,
        "samefile",
        lambda *a, **kw: (_ for _ in ()).throw(AssertionError("samefile loop should not run")),
    )
    with pytest.raises(ValueError, match="would overwrite input file"):
        validate_live_export_paths({"table": hardlink}, protected_inputs=[tumor_bam])

    v = Variant("1", 10, "A", "G", normalize_contig_names=False)
    protected = collect_protected_export_inputs(
        variants=VariantCollection([v]),
        germline_variants=(v,),
        alignment_file=tumor_bam,
    )
    assert tumor_bam in protected
    plan = ExportOutputPlan.for_run(
        {"table": tmp_path / "safe.tsv"},
        variants=(v,),
        alignment_file=tumor_bam,
    )
    assert plan.outputs["table"] == tmp_path / "safe.tsv"
