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
    import shutil

    b16_vcf = data_path("data/b16.f10/b16.vcf")
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    s1_bam = tmp_path / "s1.bam"
    s2_bam = tmp_path / "s2.bam"
    for dest in (s1_bam, s2_bam):
        shutil.copy2(b16_bam, dest)
        shutil.copy2(b16_bam + ".bai", str(dest) + ".bai")
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        f"sample_id\tlibrary_id\tbam\nS1\tL1\t{s1_bam}\nS2\tL2\t{s2_bam}\n",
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


def test_write_live_exports_rejects_output_collisions_and_preserves_sentinels(tmp_path, monkeypatch):
    """#1007: Preflight rejects derived TSV, explicit, home-expanded, and symlink collisions."""
    from isovar import write_live_exports

    # 1. Derived companion TSV from both .json.gz and .json collides with table_path.
    for suffix in (".json.gz", ".json"):
        sub = tmp_path / suffix.replace(".", "_")
        sub.mkdir()
        base = sub / "run"
        cand_path = base.with_suffix(suffix)
        tsv_path = base.with_suffix(".tsv")
        cand_path.write_bytes(b"SENTINEL_JSON")
        tsv_path.write_bytes(b"SENTINEL_TSV")
        with pytest.raises(ValueError, match="distinct files"):
            write_live_exports(
                [],
                sample_id="T",
                source="synthetic",
                table_path=tsv_path,
                rna_candidates_path=cand_path,
                write_rna_candidates_tsv=True,
            )
        assert cand_path.read_bytes() == b"SENTINEL_JSON"
        assert tsv_path.read_bytes() == b"SENTINEL_TSV"

    # 2. Direct identical path for JSON and table is rejected before writing.
    same_json = tmp_path / "same.json"
    same_json.write_bytes(b"KEEP_ME")
    with pytest.raises(ValueError, match="distinct files"):
        write_live_exports(
            [],
            sample_id="T",
            source="synthetic",
            table_path=same_json,
            rna_candidates_path=same_json,
            write_rna_candidates_tsv=False,
        )
    assert same_json.read_bytes() == b"KEEP_ME"

    # 3. Relative/home alias and symlink collisions (including symlinked parent dir).
    fake_home = tmp_path / "home"
    fake_home.mkdir()
    monkeypatch.setenv("HOME", str(fake_home))
    (fake_home / "alias.tsv").write_bytes(b"HOME_SENTINEL")
    with pytest.raises(ValueError, match="distinct files"):
        write_live_exports(
            [],
            sample_id="T",
            source="synthetic",
            table_path="~/alias.tsv",
            rna_candidates_path=fake_home / "alias.json.gz",
            write_rna_candidates_tsv=True,
        )
    assert (fake_home / "alias.tsv").read_bytes() == b"HOME_SENTINEL"
    assert not (fake_home / "alias.json.gz").exists()

    link_dir = tmp_path / "link_home"
    link_dir.symlink_to(fake_home)
    linked_tsv = tmp_path / "pointed.tsv"
    linked_tsv.symlink_to(fake_home / "alias.tsv")
    with pytest.raises(ValueError, match="distinct files"):
        write_live_exports(
            [],
            sample_id="T",
            source="synthetic",
            table_path=linked_tsv,
            rna_candidates_path=link_dir / "alias.json.gz",
            write_rna_candidates_tsv=True,
        )
    assert (fake_home / "alias.tsv").read_bytes() == b"HOME_SENTINEL"

    # 4. Disjoint outputs succeed and round-trip independently.
    disjoint_table = tmp_path / "variants.tsv"
    disjoint_json = tmp_path / "candidates.json.gz"
    cset, _, paths = write_live_exports(
        [],
        sample_id="T",
        source="synthetic",
        table_path=disjoint_table,
        rna_candidates_path=disjoint_json,
        write_rna_candidates_tsv=True,
    )
    assert cset is not None
    assert paths["table"] != paths["rna_candidates_tsv"]
    assert paths["table"].read_text().splitlines()[0].split("\t")[:4] == [
        "variant",
        "chr",
        "pos",
        "ref",
    ]
    assert paths["rna_candidates_tsv"].read_text().splitlines()[0].split("\t")[:2] == [
        "sample_id",
        "source",
    ]
    assert load_rna_candidates(paths["rna_candidates_json"]).sample_id == "T"


def test_run_isovar_with_exports_preflight_blocks_dna_and_input_clobbers(tmp_path):
    """#1007: run_isovar_with_exports validates DNA/RNA/table/input paths before running."""
    b16_vcf = tmp_path / "input.vcf"
    b16_vcf.write_bytes(Path(data_path("data/b16.f10/b16.vcf")).read_bytes())
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    vcf_bytes = b16_vcf.read_bytes()

    # DNA effects output colliding with derived candidate TSV fails before DNA writer runs.
    dna_sentinel = tmp_path / "run.tsv"
    dna_sentinel.write_bytes(b"DNA_SENTINEL")
    with pytest.raises(ValueError, match="distinct files"):
        run_isovar_with_exports(
            str(b16_vcf),
            b16_bam,
            sample_id="B16",
            rna_candidates_path=tmp_path / "run.json.gz",
            write_rna_candidates_tsv=True,
            output_varcode_effects=dna_sentinel,
        )
    assert dna_sentinel.read_bytes() == b"DNA_SENTINEL"
    assert not (tmp_path / "run.json.gz").exists()

    # Output colliding with an input VCF or BAM index is blocked before running.
    with pytest.raises(ValueError, match="overwrite input file"):
        run_isovar_with_exports(
            str(b16_vcf),
            b16_bam,
            sample_id="B16",
            output_varcode_effects=b16_vcf,
        )
    assert b16_vcf.read_bytes() == vcf_bytes

    bam_index = Path(b16_bam + ".bai")
    if bam_index.is_file():
        with pytest.raises(ValueError, match="overwrite input file"):
            run_isovar_with_exports(
                str(b16_vcf),
                b16_bam,
                sample_id="B16",
                table_path=bam_index,
            )


def test_live_export_persists_and_replays_calibrated_phasing_rates(tmp_path):
    """#1008: Calibrated per-locus phasing rates are deterministically exported and replayable."""
    from isovar import (
        build_live_candidate_set,
        phasing_error_rates_from_metadata,
        write_rna_candidates,
    )
    from isovar.phasing import locus_error_rates

    v1 = Variant("1", 10, "A", "C", genome="GRCh38")
    v2 = Variant("1", 25, "G", "T", genome="GRCh38")
    v1_grch37 = Variant("1", 10, "A", "C", genome="GRCh37")

    def export_phasing(cfg):
        cset = build_live_candidate_set([], sample_id="T", source="rna", config=cfg)
        return cset, cset.metadata["run_settings"]["phasing"]

    # Exact reproduction from #1008: 0.001 (floored to 0.01) vs 0.10 are distinguishable.
    cfg_low = IsovarRunConfig(phasing_error_rates={v1: (0.001, 0.001)})
    cfg_high = IsovarRunConfig(phasing_error_rates={v1: (0.10, 0.10)})
    cset_low, meta_low = export_phasing(cfg_low)
    cset_high, meta_high = export_phasing(cfg_high)
    assert meta_low != meta_high
    assert meta_low["has_calibrated_locus_rates"] is True
    assert meta_high["has_calibrated_locus_rates"] is True
    cal_low = meta_low["locus_error_rates_calibration"]
    cal_high = meta_high["locus_error_rates_calibration"]
    assert cal_low["sha256"] != cal_high["sha256"]
    assert cal_low["loci"][0]["ref_to_alt"] == pytest.approx(0.001)
    assert cal_low["loci"][0]["effective_ref_to_alt"] == pytest.approx(0.01)
    assert cal_high["loci"][0]["effective_ref_to_alt"] == pytest.approx(0.10)

    # Changing either direction, floor, or reference/locus changes the receipt.
    _, meta_dir_a = export_phasing(IsovarRunConfig(phasing_error_rates={v1: (0.05, 0.02)}))
    _, meta_dir_b = export_phasing(IsovarRunConfig(phasing_error_rates={v1: (0.02, 0.05)}))
    _, meta_other_ref = export_phasing(IsovarRunConfig(phasing_error_rates={v1_grch37: (0.05, 0.02)}))
    _, meta_other_floor = export_phasing(
        IsovarRunConfig(phasing_error_rate=0.03, phasing_error_rates={v1: (0.05, 0.02)})
    )
    digests = {
        m["locus_error_rates_calibration"]["sha256"]
        for m in (meta_dir_a, meta_dir_b, meta_other_ref, meta_other_floor)
    }
    assert len(digests) == 4

    # Reordering equivalent mappings produces identical metadata and digest.
    _, meta_order_1 = export_phasing(
        IsovarRunConfig(phasing_error_rates={v1: (0.005, 0.08), v2: (0.04, 0.002)})
    )
    _, meta_order_2 = export_phasing(
        IsovarRunConfig(phasing_error_rates={v2: (0.04, 0.002), v1: (0.005, 0.08)})
    )
    assert meta_order_1 == meta_order_2

    # JSON round-trip and replay recover exact effective and raw rates.
    out_json = tmp_path / "phasing_cal.json.gz"
    write_rna_candidates(cset_low, out_json, write_tsv=False)
    reloaded = load_rna_candidates(out_json)
    recovered_eff = phasing_error_rates_from_metadata(
        reloaded.metadata["run_settings"]["phasing"], effective=True
    )
    recovered_raw = phasing_error_rates_from_metadata(
        reloaded.metadata["run_settings"]["phasing"], effective=False
    )
    assert recovered_eff == {
        v1: locus_error_rates(v1, cfg_low.phasing_error_rates, cfg_low.phasing_error_rate)
    }
    assert recovered_raw == {v1: (0.001, 0.001)}

    # Tampered calibration digest fails loudly on reload.
    tampered = reloaded.to_dict()
    tampered["metadata"]["run_settings"]["phasing"]["locus_error_rates_calibration"]["loci"][0][
        "ref_to_alt"
    ] = 0.25
    with pytest.raises(ValueError, match="sha256|effective_ref_to_alt"):
        from isovar.rna_candidates import RNACandidateSet

        RNACandidateSet.from_dict(tampered)


def test_rna_candidate_set_validates_library_counts_on_construction_and_reload():
    """#1009: Reject mismatched sample_id, stale rates, basis conflicts, and zero/missing mismatches."""
    from isovar.rna_candidates import RNACandidate, RNACandidateSet, RNASupport
    from isovar.variant_library_counts import VariantLibraryCounts

    cand = RNACandidate(
        "x",
        "variant",
        "MAAAAAAAA",
        "ATG" + "GCT" * 8 + "TAA",
        ((3, 4),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=10, fragments=5),
    )
    base_set = RNACandidateSet(candidates=(cand,), sample_id="T", source="rna")

    # 1. Unmodified round-trip succeeds (both aligned and total denominator bases).
    counts_aligned = VariantLibraryCounts("T", "rna", "[]", "{}", 1000, 500)
    annotated = base_set.with_library_counts(counts_aligned)
    restored = RNACandidateSet.from_dict(annotated.to_dict())
    assert restored[0].rna_support.extra["reads_per_million"] == pytest.approx(10000.0)
    assert restored[0].rna_support.extra["fragments_per_million"] == pytest.approx(10000.0)

    counts_total = VariantLibraryCounts(
        "T",
        "rna",
        "[]",
        "{}",
        reads=2000,
        fragments=1000,
        total_reads=2000,
        total_fragments=1000,
        aligned_reads=1000,
        aligned_fragments=500,
        count_method="flagstat",
        denominator_basis="total",
    )
    annotated_total = base_set.with_library_counts(counts_total)
    restored_total = RNACandidateSet.from_dict(annotated_total.to_dict())
    assert restored_total[0].rna_support.extra["reads_per_million"] == pytest.approx(5000.0)
    assert restored_total[0].rna_support.extra["aligned_reads_per_million"] == pytest.approx(10000.0)

    # 2. Sample mismatch rejected on both from_dict and direct construction.
    bad_sample = annotated.to_dict()
    bad_sample["metadata"]["library_counts"]["sample_id"] = "OTHER"
    with pytest.raises(ValueError, match="sample_id"):
        RNACandidateSet.from_dict(bad_sample)
    with pytest.raises(ValueError, match="sample_id"):
        RNACandidateSet(
            candidates=annotated.candidates,
            sample_id="T",
            source="rna",
            metadata=bad_sample["metadata"],
        )

    # 3. Changed primary or aligned denominators invalidate saved RPM/FPM rates.
    bad_primary = annotated.to_dict()
    bad_primary["metadata"]["library_counts"]["reads"] = 2000
    bad_primary["metadata"]["library_counts"]["aligned_reads"] = 2000
    with pytest.raises(ValueError, match="reads_per_million"):
        RNACandidateSet.from_dict(bad_primary)

    bad_aligned = annotated_total.to_dict()
    bad_aligned["metadata"]["library_counts"]["aligned_reads"] = 500
    with pytest.raises(ValueError, match="aligned_reads_per_million"):
        RNACandidateSet.from_dict(bad_aligned)

    bad_basis = annotated_total.to_dict()
    bad_basis["metadata"]["library_counts"]["reads"] = 1500
    with pytest.raises(ValueError, match="total_reads"):
        RNACandidateSet.from_dict(bad_basis)

    # 4. Zero denominators round-trip cleanly as None, but reject stale numeric rates.
    zero_counts = VariantLibraryCounts("T", "rna", "[]", "{}", 0, 0)
    zero_set = base_set.with_library_counts(zero_counts)
    reloaded_zero = RNACandidateSet.from_dict(zero_set.to_dict())
    assert reloaded_zero[0].rna_support.extra["reads_per_million"] is None
    stale_zero = annotated.to_dict()
    stale_zero["metadata"]["library_counts"]["reads"] = 0
    stale_zero["metadata"]["library_counts"]["aligned_reads"] = 0
    with pytest.raises(ValueError, match="reads_per_million"):
        RNACandidateSet.from_dict(stale_zero)

    # 5. Missing measurements (reads=None or fragments=None) round-trip as None, reject non-None.
    missing_cand = RNACandidate(
        "m",
        "variant",
        "MAAAAAAAA",
        "ATG" + "GCT" * 8 + "TAA",
        ((3, 4),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=None, fragments=None),
    )
    missing_set = RNACandidateSet(
        candidates=(missing_cand,), sample_id="T", source="rna"
    ).with_library_counts(counts_aligned)
    reloaded_missing = RNACandidateSet.from_dict(missing_set.to_dict())
    assert reloaded_missing[0].rna_support.extra["reads_per_million"] is None
    bad_missing = missing_set.to_dict()
    bad_missing["candidates"][0]["rna_support"]["extra"]["reads_per_million"] = 100.0
    with pytest.raises(ValueError, match="reads_per_million"):
        RNACandidateSet.from_dict(bad_missing)
