"""Tests for unified replayable live-run RNA exports and reusable run configuration (#947)."""

from argparse import ArgumentParser
from pathlib import Path

import pandas as pd
from pyensembl import EnsemblRelease, cached_release
import pytest
from varcode import StructuralVariant, Variant, VariantCollection

from isovar import (
    IsovarRunConfig,
    ProteinSequenceCreator,
    ReadCollector,
    load_rna_candidates,
    run_isovar_with_exports,
)
from isovar.cli import add_live_export_args, commands, run_config_from_args
from isovar.cli.isovar_main import make_parser as make_run_parser
from tests.test_sv_integration import (
    EXPECTED_CHIMERIC_AA,
    _make_fake_genome,
    _write_chimeric_bam,
    _write_sv_vcf,
)
from tests.testing_helpers import data_path, load_bam, load_vcf


def _candidate_signature(candidate_set):
    """Order-preserving comparison tuple of candidate identity, sequence, model, support, disposition."""
    return [
        (
            c.candidate_id,
            c.kind,
            c.amino_acids,
            c.nucleotide_sequence,
            c.target_intervals,
            c.gene_names,
            c.transcript_ids,
            c.orf_id,
            c.rna_support.reads,
            c.rna_support.fragments,
            c.rna_support.evidence_set_id,
            c.origin.get("isovar_rank"),
            c.origin.get("representative"),
            c.origin.get("is_amino_acid_changing"),
            (c.origin.get("filters") or {}).get("passes_all_filters"),
            c.reasons,
        )
        for c in candidate_set
    ]


def test_b16_direct_vs_embedded_vs_reloaded_and_retention_policy_distinction(tmp_path):
    """#947: CLI, embedded run_isovar_with_exports, and reloaded RNACandidateSet match at equal settings."""
    b16_vcf = data_path("data/b16.f10/b16.vcf")
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    variants = load_vcf("data/b16.f10/b16.vcf")
    bam = load_bam("data/b16.f10/b16.combined.bam")

    # 1. Opting into --output-rna-candidates leaves the variant table unchanged.
    plain_csv = tmp_path / "b16_plain.csv"
    commands.run(["run", "--vcf", b16_vcf, "--bam", b16_bam, "--output", str(plain_csv)])

    export_csv = tmp_path / "b16_export.csv"
    export_json = tmp_path / "b16_candidates.json.gz"
    commands.run(
        [
            "run",
            "--vcf",
            b16_vcf,
            "--bam",
            b16_bam,
            "--sample-id",
            "B16",
            "--source",
            "b16.combined.bam",
            "--output",
            str(export_csv),
            "--output-rna-candidates",
            str(export_json),
        ]
    )
    pd.testing.assert_frame_equal(pd.read_csv(plain_csv), pd.read_csv(export_csv))

    # 2. Direct CLI reload matches embedded run_isovar_with_exports with default config.
    reloaded = load_rna_candidates(export_json)
    embedded = run_isovar_with_exports(
        variants,
        bam,
        config=IsovarRunConfig(),
        sample_id="B16",
        source="b16.combined.bam",
        build_candidate_set=True,
    )
    assert embedded.candidate_set is not None
    assert reloaded.sample_id == embedded.candidate_set.sample_id == "B16"
    assert reloaded.source == embedded.candidate_set.source == "b16.combined.bam"
    assert _candidate_signature(reloaded) == _candidate_signature(embedded.candidate_set)
    assert reloaded.evidence_sets == embedded.candidate_set.evidence_sets
    assert reloaded.unresolved == embedded.candidate_set.unresolved
    assert reloaded.metadata["retention_policy"]["max_protein_sequences_per_variant"] == 1
    assert reloaded.metadata["retention_policy"]["retains_all_protein_sequences"] is False
    assert all(c.origin.get("representative") is True for c in reloaded if c.origin.get("isovar_rank") == 1)

    # 3. Unlimited retention (--max-protein-sequences-per-variant 0) exposes alternatives separately from top.
    all_json = tmp_path / "b16_all_candidates.json.gz"
    all_csv = tmp_path / "b16_all.csv"
    commands.run(
        [
            "run",
            "--vcf",
            b16_vcf,
            "--bam",
            b16_bam,
            "--sample-id",
            "B16",
            "--source",
            "b16.combined.bam",
            "--max-protein-sequences-per-variant",
            "0",
            "--output",
            str(all_csv),
            "--output-rna-candidates",
            str(all_json),
        ]
    )
    reloaded_all = load_rna_candidates(all_json)
    embedded_all = run_isovar_with_exports(
        variants,
        bam,
        config=IsovarRunConfig(
            protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=0)
        ),
        sample_id="B16",
        source="b16.combined.bam",
        build_candidate_set=True,
    )
    assert embedded_all.candidate_set is not None
    assert _candidate_signature(reloaded_all) == _candidate_signature(embedded_all.candidate_set)
    assert reloaded_all.metadata["retention_policy"]["max_protein_sequences_per_variant"] == 0
    assert reloaded_all.metadata["retention_policy"]["retains_all_protein_sequences"] is True
    assert len(reloaded_all) > len(reloaded)
    reps = [c for c in reloaded_all if c.origin.get("representative") is True]
    alts = [c for c in reloaded_all if c.origin.get("representative") is False]
    assert reps and alts
    assert all(c.origin["isovar_rank"] == 1 for c in reps)
    assert all(c.origin["isovar_rank"] > 1 for c in alts)


def test_dynll2_live_export_preserves_ncorfs_and_distinguishes_amino_acid_changing(tmp_path):
    """#947: DYNLL2 live export retains ncORFs, catalog provenance, and amino-acid-changing disposition."""
    if not cached_release(87).required_local_files_exist():
        pytest.skip("Requires GRCh38:87")
    genome = EnsemblRelease(87)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")

    cli_csv = tmp_path / "dynll2.csv"
    cli_json = tmp_path / "dynll2_candidates.json.gz"
    commands.run(
        [
            "run",
            "--genome",
            "GRCh38:87",
            "--variant",
            "17",
            "58089866",
            "G",
            "A",
            "--bam",
            bam,
            "--sample-id",
            "COLO829",
            "--source",
            "colo829.bam",
            "--output",
            str(cli_csv),
            "--output-rna-candidates",
            str(cli_json),
        ]
    )
    reloaded = load_rna_candidates(cli_json)
    embedded = run_isovar_with_exports(
        VariantCollection([variant]),
        bam,
        config=IsovarRunConfig(),
        sample_id="COLO829",
        source="colo829.bam",
        build_candidate_set=True,
    )
    assert embedded.candidate_set is not None
    assert _candidate_signature(reloaded) == _candidate_signature(embedded.candidate_set)
    assert reloaded.sample_id == "COLO829"
    assert reloaded.source == "colo829.bam"
    # Canonical variant yielded no protein -> explicit unresolved variant entry; ncORFs retained.
    assert any(u.get("kind") == "variant" for u in reloaded.unresolved)
    ncorfs = reloaded.by_kind("ncorf")
    assert len(ncorfs) >= len(embedded.results[0].nc_orf_protein_candidates) > 0
    assert any(c.orf_id == "c17norep133" for c in ncorfs)
    changing = [c for c in ncorfs if c.origin.get("is_amino_acid_changing") is True]
    assert len(changing) == len(embedded.results[0].nc_orf_protein_candidates)
    # Catalog identity preserved in run_settings metadata.
    catalog_scopes = reloaded.metadata["run_settings"]["nc_orf_catalog"]
    assert catalog_scopes[0]["status"] == "assessed"
    assert catalog_scopes[0]["catalog"]["genome_build"] == "GRCh38"


def test_sv_and_no_support_locus_live_export_replay(tmp_path, monkeypatch):
    """#947: SV events, no-support loci, and empty variant lists all replay cleanly."""
    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    sv_json = tmp_path / "sv_live.json.gz"
    sv_table = tmp_path / "sv_live.csv"
    cfg = IsovarRunConfig(
        read_collector=ReadCollector(use_soft_clipped_bases=True),
        nc_orf_catalog=None,
    )
    live_sv = run_isovar_with_exports(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        config=cfg,
        sample_id="S_SV",
        source="chimeric.bam",
        table_path=sv_table,
        rna_candidates_path=sv_json,
    )
    assert live_sv.candidate_set is not None
    assert sv_table.is_file() and sv_json.is_file()
    reloaded_sv = load_rna_candidates(sv_json)
    assert _candidate_signature(reloaded_sv) == _candidate_signature(live_sv.candidate_set)
    assert reloaded_sv.sv_path_rows == live_sv.candidate_set.sv_path_rows
    assert any(c.amino_acids == EXPECTED_CHIMERIC_AA for c in reloaded_sv.by_kind("sv"))

    # No-support locus (0 ALT reads) stays explicitly represented in unresolved with counts and limits.
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    b16_variants = load_vcf("data/b16.f10/b16.vcf")
    no_support_var = Variant("9", 82927100, "C", "T", genome=b16_variants[0].genome)
    no_sup_json = tmp_path / "no_support.json"
    no_sup = run_isovar_with_exports(
        VariantCollection([no_support_var]),
        b16_bam,
        config=IsovarRunConfig(nc_orf_catalog=None),
        sample_id="B16",
        source="b16.bam",
        rna_candidates_path=no_sup_json,
    )
    reloaded_no_sup = load_rna_candidates(no_sup_json)
    assert len(reloaded_no_sup) == 0
    assert reloaded_no_sup.unresolved == no_sup.candidate_set.unresolved
    unres = reloaded_no_sup.unresolved[0]
    assert unres["kind"] == "variant"
    assert unres["reason"] == "no_reconstructed_protein_hypotheses"
    assert unres["allele_support"]["alt"]["reads"] == 0
    assert unres["protein_sequence_limit"] == 1

    # Empty variant input produces an empty, valid, reloadable RNACandidateSet.
    empty_json = tmp_path / "empty.json"
    run_isovar_with_exports(
        (),
        b16_bam,
        config=IsovarRunConfig(nc_orf_catalog=None),
        sample_id="EMPTY",
        source="b16.bam",
        rna_candidates_path=empty_json,
    )
    reloaded_empty = load_rna_candidates(empty_json)
    assert len(reloaded_empty) == 0
    assert reloaded_empty.sample_id == "EMPTY"


def test_multi_sample_manifest_live_export_and_cli_reuse(tmp_path):
    """#947: Manifest runs write per-sample replayable files, enforce I/O safety, and share CLI helpers."""
    b16_vcf = data_path("data/b16.f10/b16.vcf")
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        f"sample_id\tlibrary_id\tbam\nS1\tL1\t{b16_bam}\nS2\tL2\t{b16_bam}\n",
        encoding="utf-8",
    )

    # Multi-sample without {sample_id} template is rejected before work.
    with pytest.raises(SystemExit) as err:
        commands.run(
            [
                "run",
                "--vcf",
                b16_vcf,
                "--sample-manifest",
                str(manifest),
                "--output",
                str(tmp_path / "m.csv"),
                "--output-rna-candidates",
                str(tmp_path / "single.json.gz"),
            ]
        )
    assert err.value.code == 2

    # Multi-sample with {sample_id} writes distinct scoped files preserving library_ids.
    template = str(tmp_path / "{sample_id}.candidates.json.gz")
    commands.run(
        [
            "run",
            "--vcf",
            b16_vcf,
            "--sample-manifest",
            str(manifest),
            "--output",
            str(tmp_path / "m.csv"),
            "--output-rna-candidates",
            template,
        ]
    )
    s1 = load_rna_candidates(tmp_path / "S1.candidates.json.gz")
    s2 = load_rna_candidates(tmp_path / "S2.candidates.json.gz")
    assert s1.sample_id == "S1" and s1.metadata["library_ids"] == ["L1"]
    assert s2.sample_id == "S2" and s2.metadata["library_ids"] == ["L2"]
    assert len(s1) == len(s2) > 0

    # Overwrite guard blocks --output-rna-candidates clobbering --output or --vcf.
    before_vcf = Path(b16_vcf).read_bytes()
    with pytest.raises(SystemExit) as err2:
        commands.run(
            [
                "run",
                "--vcf",
                b16_vcf,
                "--bam",
                b16_bam,
                "--output",
                str(tmp_path / "out.csv"),
                "--output-rna-candidates",
                b16_vcf,
            ]
        )
    assert err2.value.code == 2
    assert Path(b16_vcf).read_bytes() == before_vcf

    # Downstream CLI parsers with an existing --sample-id can reuse add_live_export_args cleanly.
    downstream = ArgumentParser()
    downstream.add_argument("--sample-id", default="S_DOWN")
    add_live_export_args(downstream)
    parsed = downstream.parse_args(["--output-rna-candidates", "out.json.gz", "--source", "lib1"])
    assert parsed.sample_id == "S_DOWN"
    assert parsed.source == "lib1"
    assert parsed.output_rna_candidates == "out.json.gz"

    # run_config_from_args matches parsed isovar run flags identically.
    run_args = make_run_parser().parse_args(
        ["--bam", b16_bam, "--max-protein-sequences-per-variant", "0", "--protein-context-peptide-length", "25"]
    )
    cfg = run_config_from_args(run_args)
    assert cfg.retention_policy()["max_protein_sequences_per_variant"] == 0
    assert cfg.retention_policy()["protein_context_peptide_length"] == 25
