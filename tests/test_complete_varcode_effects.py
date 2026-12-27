"""Tests for complete pre-selection Varcode DNA effects and DNA vs RNA-refined provenance (#946)."""

from pathlib import Path

from pyensembl import EnsemblRelease, cached_release
import pysam
import pytest
from varcode import DNAAnnotation, GermlineContext, Variant, VariantCollection, annotate_variants
from varcode.effects import Failure
from varcode.errors import ReferenceMismatchError

from isovar import (
    DNAAnnotationOptions,
    annotate_input_dna_effects,
    run_isovar,
    run_isovar_with_dna_effects,
)
from isovar.cli import commands
from isovar.effect_prediction import predicted_effects_for_variant
from tests.test_phasing_and_mnv_regressions import (
    _transcript_spliced_read_segments,
    _write_synthetic_bam,
)
from tests.testing_helpers import data_path, load_bam, load_vcf


def _normalized_effect_keys(effects):
    """Canonical order-independent comparison key matching Varcode's DNA annotation contract."""
    return sorted(
        (
            str(e.variant),
            e.transcript_id,
            type(e).__name__,
            e.short_description,
            getattr(e, "error", None),
            getattr(e.orf, "orf_id", None),
            tuple((c.source, c.mechanisms, c.probability) for c in e.candidates),
        )
        for e in effects
    )


def _protein_and_filter_snapshot(results):
    return [
        (
            str(r.variant),
            r.num_alt_reads,
            r.num_alt_fragments,
            [
                (p.amino_acids, p.num_supporting_reads, p.num_supporting_fragments)
                for p in r.sorted_protein_sequences
            ],
            dict(r.filter_values),
            r.passes_all_filters,
        )
        for r in results
    ]


def test_b16_complete_varcode_effects_match_direct_varcode_and_leave_ranking_unchanged(tmp_path):
    """#946: B16 unfiltered effects match direct varcode.annotate_variants and preserve Isovar outputs."""
    b16_vcf = data_path("data/b16.f10/b16.vcf")
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    variants = load_vcf("data/b16.f10/b16.vcf")
    bam = load_bam("data/b16.f10/b16.combined.bam")

    direct = annotate_variants(variants)
    baseline_results = run_isovar(variants, bam)
    assert all(r.varcode_effects is None for r in baseline_results)
    assert all(r.predicted_effect_stage == "dna" for r in baseline_results)

    archive_path = tmp_path / "b16_dna_effects.json"
    export_results = run_isovar(
        variants,
        bam,
        output_varcode_effects=archive_path,
    )
    assert _protein_and_filter_snapshot(export_results) == _protein_and_filter_snapshot(
        baseline_results
    )
    assert all(r.varcode_effects is None for r in export_results)

    restored = DNAAnnotation.from_json(archive_path.read_bytes())
    assert restored.settings["stage"] == "input"
    assert len(restored.effects) == len(direct.effects)
    assert len(restored.effects) > len(variants)
    assert _normalized_effect_keys(restored.effects) == _normalized_effect_keys(direct.effects)
    # Every input variant (including zero-ALT loci) is preserved in the archive.
    assert {str(e.variant) for e in restored.effects} == {str(v) for v in variants}

    # Reusing a precomputed DNAAnnotation avoids recomputation and gives identical results.
    reused = run_isovar(variants, bam, dna_annotation=restored, retain_varcode_effects=True)
    assert _protein_and_filter_snapshot(reused) == _protein_and_filter_snapshot(baseline_results)
    for res in reused:
        assert res.varcode_effects is not None
        assert _normalized_effect_keys(res.varcode_effects) == _normalized_effect_keys(
            direct.effects.effects_for_variant(res.variant)
        )

    # CLI parity on `isovar run --output-effects-json`
    cli_csv = tmp_path / "b16_run.csv"
    cli_archive = tmp_path / "b16_cli_effects.json"
    commands.run(
        [
            "run",
            "--vcf",
            b16_vcf,
            "--bam",
            b16_bam,
            "--output",
            str(cli_csv),
            "--output-effects-json",
            str(cli_archive),
        ]
    )
    cli_restored = DNAAnnotation.from_json(cli_archive.read_bytes())
    assert _normalized_effect_keys(cli_restored.effects) == _normalized_effect_keys(direct.effects)

    # Output collision guard rejects overwriting an input VCF or main CSV.
    before_vcf = Path(b16_vcf).read_bytes()
    with pytest.raises(SystemExit) as err:
        commands.run(
            [
                "run",
                "--vcf",
                b16_vcf,
                "--bam",
                b16_bam,
                "--output",
                str(tmp_path / "other.csv"),
                "--output-effects-json",
                b16_vcf,
            ]
        )
    assert err.value.code == 2
    assert Path(b16_vcf).read_bytes() == before_vcf


def test_dynll2_extra_orfs_enabled_vs_disabled_and_catalog_comparison(tmp_path):
    """#946: DYNLL2 DNA extra-ORFs match direct Varcode and distinguish DNA vs RNA ncORF catalogs."""
    if not cached_release(87).required_local_files_exist():
        pytest.skip("Requires GRCh38:87")
    genome = EnsemblRelease(87)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    vc = VariantCollection([variant])
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")

    # 1. Default (DNA extra_orfs disabled, RNA bundled ncORF catalog active)
    direct_disabled = annotate_variants(vc)
    baseline = run_isovar(vc, bam)
    disabled_bundle = run_isovar_with_dna_effects(vc, bam)
    assert _protein_and_filter_snapshot(disabled_bundle.results) == _protein_and_filter_snapshot(
        baseline
    )
    assert _normalized_effect_keys(disabled_bundle.dna_annotation.effects) == _normalized_effect_keys(
        direct_disabled.effects
    )
    assert disabled_bundle.catalog_comparison is not None
    assert disabled_bundle.catalog_comparison["dna_extra_orfs"][0]["status"] == "disabled"
    assert disabled_bundle.catalog_comparison["rna_nc_orf_catalog"][0]["status"] == "assessed"
    assert (
        "dna_extra_orfs_disabled_while_rna_nc_orf_assessed"
        in disabled_bundle.catalog_comparison["differences"]
    )
    # RNA ncORF reconstruction still finds c17norep133 even while DNA extra_orfs is disabled.
    assert any(c["orf_id"] == "c17norep133" for c in disabled_bundle.results[0].nc_orf_protein_candidates)

    # 2. DNA extra_orfs enabled (`all`) via API and CLI matches direct Varcode and records assessed scope.
    direct_all = annotate_variants(vc, extra_orfs="all")
    all_archive = tmp_path / "dynll2_extra_orfs.json"
    all_csv = tmp_path / "dynll2_extra_orfs.csv"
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
            "--extra-orfs",
            "all",
            "--output",
            str(all_csv),
            "--output-effects-json",
            str(all_archive),
        ]
    )
    cli_all = DNAAnnotation.from_json(all_archive.read_bytes())
    assert _normalized_effect_keys(cli_all.effects) == _normalized_effect_keys(direct_all.effects)
    assert {"c17norep133", "c17riboseqorf123"} <= {a.orf_id for a in cli_all.effects.orf_annotations}
    comp = cli_all.settings["input"]["catalog_comparison"]
    assert comp["dna_extra_orfs"][0]["status"] == "assessed"
    assert comp["rna_nc_orf_catalog"][0]["status"] == "assessed"
    assert comp["differences"] == []


def test_error_policies_for_reference_mismatch_and_absent_contig(tmp_path):
    """#946: Default policy raises ReferenceMismatchError and keeps missing contigs; --skip-errors retains Failure."""
    genome = EnsemblRelease(102, species="mouse")
    bad_ref = Variant("9", 82927102, "C", "T", genome=genome)
    missing_contig = Variant("99", 1, "A", "G", genome=genome)
    bam = data_path("data/b16.f10/b16.combined.bam")

    # Direct helper honors default Varcode error policy (raises ReferenceMismatchError) vs raise_on_error=False.
    with pytest.raises(ReferenceMismatchError):
        predicted_effects_for_variant(bad_ref)
    skipped_effects = predicted_effects_for_variant(bad_ref, raise_on_error=False)
    assert any(isinstance(e, Failure) for e in skipped_effects)
    assert len(skipped_effects) == len(VariantCollection([bad_ref]).effects(raise_on_error=False))

    # Default policy on CLI rejects wrong REF with non-zero exit and writes no archive.
    fail_archive = tmp_path / "should_not_exist.json"
    with pytest.raises(SystemExit) as err:
        commands.run(
            [
                "run",
                "--genome",
                "GRCm38:102",
                "--variant",
                "9",
                "82927102",
                "C",
                "T",
                "--bam",
                bam,
                "--output",
                str(tmp_path / "fail.csv"),
                "--output-effects-json",
                str(fail_archive),
            ]
        )
    assert err.value.code == 2
    assert not fail_archive.exists()

    # With --skip-errors, bad REF is retained as Failure alongside NoncodingTranscripts matching Varcode.
    vc_bad = VariantCollection([bad_ref])
    direct_skip = annotate_variants(vc_bad, raise_on_error=False)
    skip_csv = tmp_path / "skip.csv"
    skip_archive = tmp_path / "skip_effects.json"
    commands.run(
        [
            "run",
            "--genome",
            "GRCm38:102",
            "--skip-errors",
            "--variant",
            "9",
            "82927102",
            "C",
            "T",
            "--bam",
            bam,
            "--output",
            str(skip_csv),
            "--output-effects-json",
            str(skip_archive),
        ]
    )
    restored = DNAAnnotation.from_json(skip_archive.read_bytes())
    assert restored.settings["raise_on_error"] is False
    assert _normalized_effect_keys(restored.effects) == _normalized_effect_keys(direct_skip.effects)
    assert any(isinstance(e, Failure) and e.variant.contig == "9" for e in restored.effects)

    # Absent-from-annotation contig present in the BAM header is retained as Failure under default policy.
    bam_with_99 = tmp_path / "with_99.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "9", "LN": 100_000_000}, {"SN": "99", "LN": 10_000}],
    }
    with pysam.AlignmentFile(str(bam_with_99), "wb", header=header):
        pass
    pysam.index(str(bam_with_99))

    direct_missing = annotate_variants(VariantCollection([missing_contig]))
    missing_csv = tmp_path / "missing_contig.csv"
    missing_archive = tmp_path / "missing_contig.json"
    commands.run(
        [
            "run",
            "--genome",
            "GRCm38:102",
            "--variant",
            "99",
            "1",
            "A",
            "G",
            "--bam",
            str(bam_with_99),
            "--output",
            str(missing_csv),
            "--output-effects-json",
            str(missing_archive),
        ]
    )
    restored_missing = DNAAnnotation.from_json(missing_archive.read_bytes())
    assert restored_missing.settings["raise_on_error"] is None
    assert _normalized_effect_keys(restored_missing.effects) == _normalized_effect_keys(
        direct_missing.effects
    )
    assert any(isinstance(e, Failure) and e.variant.contig == "99" for e in restored_missing.effects)

    # --skip-unannotated-contigs skips contig 99 cleanly and records the setting.
    skipped_contig_archive = tmp_path / "skipped_unannotated.json"
    commands.run(
        [
            "run",
            "--genome",
            "GRCm38:102",
            "--skip-unannotated-contigs",
            "--variant",
            "99",
            "1",
            "A",
            "G",
            "--bam",
            bam,
            "--output",
            str(tmp_path / "skipped_unannotated.csv"),
            "--output-effects-json",
            str(skipped_contig_archive),
        ]
    )
    restored_skipped_contig = DNAAnnotation.from_json(skipped_contig_archive.read_bytes())
    assert restored_skipped_contig.settings["input"]["skip_unannotated_contigs"] is True
    assert len(restored_skipped_contig.effects) == 0


def test_phased_pair_with_matched_normal_separates_input_dna_from_rna_refined(tmp_path):
    """#946: Original input DNA archive stays distinct from RNA-phase-refined effects."""
    from tests.genomes_for_testing import grch38

    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(
        tx, [v_som, v_germ], flank_exons=0
    )
    bam_path = _write_synthetic_bam(tmp_path / "prc1.bam", contig, ref_start, cigar, seq)
    germline_ctx = GermlineContext.from_variants([v_germ])
    vc = VariantCollection([v_som])

    input_archive = tmp_path / "prc1_input_dna.json"
    refined_archive = tmp_path / "prc1_phase_refined.json"
    with pysam.AlignmentFile(str(bam_path)) as bam:
        bundle = run_isovar_with_dna_effects(
            vc,
            bam,
            transcript_id_whitelist={tid},
            germline_variants=germline_ctx,
            nc_orf_catalog=None,
            output_varcode_effects=input_archive,
            output_phase_refined_effects=refined_archive,
        )

    res = bundle.results[0]
    assert res.predicted_effect_stage == "rna_phase_refined"
    assert res.dna_predicted_effect is not None
    assert res.original_dna_predicted_effect == res.dna_predicted_effect

    # Input archive stays stage="input" with no RNA phase resolver, matching direct Varcode.
    direct_input = annotate_variants(vc, germline=germline_ctx)
    restored_input = DNAAnnotation.from_json(input_archive.read_bytes())
    assert restored_input.settings["stage"] == "input"
    assert restored_input.settings["phase"] is None
    assert _normalized_effect_keys(restored_input.effects) == _normalized_effect_keys(
        direct_input.effects
    )

    # Separate phase-refined archive records stage="phase_refined" and IsovarReadPhasing resolver.
    assert bundle.phase_refined_annotation is not None
    restored_refined = DNAAnnotation.from_json(refined_archive.read_bytes())
    assert restored_refined.settings["stage"] == "phase_refined"
    assert restored_refined.settings["phase"] is not None
    assert restored_refined.settings["phase"]["resolver"] == "MolecularPhaseResolver"
    assert restored_refined.settings["germline"] == restored_input.settings["germline"]

    # Direct helper preserves exact options for reannotation.
    direct_helper = annotate_input_dna_effects(
        vc,
        options=DNAAnnotationOptions(raise_on_error=False),
        germline=germline_ctx,
        nc_orf_catalog=None,
    )
    assert direct_helper.settings["raise_on_error"] is False
    assert direct_helper.settings["stage"] == "input"


def test_manifest_run_writes_shared_varcode_effects_once(tmp_path):
    """#946: Multi-sample manifest CLI writes one shared pre-selection Varcode archive."""
    import shutil

    b16_vcf = data_path("data/b16.f10/b16.vcf")
    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    s1_bam = tmp_path / "s1.bam"
    s2_bam = tmp_path / "s2.bam"
    for dest in (s1_bam, s2_bam):
        shutil.copy2(b16_bam, dest)
        shutil.copy2(b16_bam + ".bai", str(dest) + ".bai")
    variants = load_vcf("data/b16.f10/b16.vcf")
    direct = annotate_variants(variants)

    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        f"sample_id\tlibrary_id\tbam\nS1\tL1\t{s1_bam}\nS2\tL2\t{s2_bam}\n",
        encoding="utf-8",
    )
    out_csv = tmp_path / "manifest.csv"
    out_effects = tmp_path / "manifest_effects.json"
    commands.run(
        [
            "run",
            "--vcf",
            b16_vcf,
            "--sample-manifest",
            str(manifest),
            "--output",
            str(out_csv),
            "--output-effects-json",
            str(out_effects),
        ]
    )
    restored = DNAAnnotation.from_json(out_effects.read_bytes())
    assert restored.settings["stage"] == "input"
    assert _normalized_effect_keys(restored.effects) == _normalized_effect_keys(direct.effects)


def test_parallel_workers_respect_precomputed_dna_annotation_and_annotator(monkeypatch):
    """#984: num_workers > 1 honors precomputed dna_annotation and custom annotator in Phase 1."""
    from varcode import EffectCollection
    from varcode.effects import Intronic
    from isovar.reference_context_helpers import reference_contexts_for_variant

    b16_bam = data_path("data/b16.f10/b16.combined.bam")
    variants = list(load_vcf("data/b16.f10/b16.vcf"))
    # Pick 2 coding variants with RNA alt support so num_workers=2 spawns >=2 batches.
    serial_default = run_isovar(variants[:6], b16_bam, num_workers=1, nc_orf_catalog=False)
    expressed = [r for r in serial_default if r.top_protein_sequence is not None][:2]
    assert len(expressed) == 2
    pair = VariantCollection([r.variant for r in expressed])

    # Build a custom DNAAnnotation where variant 0 is explicitly downgraded to Intronic
    # (so it has NO coding transcripts in dna_annotation) while variant 1 keeps its real effects.
    v0, v1 = pair[0], pair[1]
    v0_real_effects = list(v0.effects())
    v0_tx = next(e.transcript for e in v0_real_effects if getattr(e, "transcript", None) is not None)
    custom_effects = EffectCollection([
        Intronic(variant=v0, transcript=v0_tx, nearest_exon=v0_tx.exons[0], distance_to_exon=10),
        *list(v1.effects()),
    ])
    custom_annotation = DNAAnnotation(
        effects=custom_effects,
        settings={"stage": "input", "source": "custom_test"},
    )

    res_serial = run_isovar(
        pair,
        b16_bam,
        dna_annotation=custom_annotation,
        num_workers=1,
        nc_orf_catalog=False,
    )
    res_parallel = run_isovar(
        pair,
        b16_bam,
        dna_annotation=custom_annotation,
        num_workers=2,
        nc_orf_catalog=False,
    )

    # Variant 0 must have NO coding reference contexts or proteins in BOTH serial and parallel runs.
    for run_results in (res_serial, res_parallel):
        assert run_results[0].rna_assessment is not None
        assert run_results[0].rna_assessment.reference_contexts == ()
        assert run_results[0].sorted_protein_sequences == []
        assert isinstance(run_results[0].predicted_effect, Intronic)
        assert run_results[1].top_protein_sequence is not None

    assert [
        r.top_protein_sequence.amino_acids if r.top_protein_sequence is not None else None
        for r in res_parallel
    ] == [
        r.top_protein_sequence.amino_acids if r.top_protein_sequence is not None else None
        for r in res_serial
    ]
    assert [
        tuple(t.id for rc in r.rna_assessment.reference_contexts for t in rc.transcripts)
        for r in res_parallel
    ] == [
        tuple(t.id for rc in r.rna_assessment.reference_contexts for t in rc.transcripts)
        for r in res_serial
    ]

    # Also verify custom DNAAnnotationOptions(annotator=...) matches serial vs parallel.
    class _FirstVariantNonCodingAnnotator:
        name = "test_first_noncoding"
        version = "1"

        def annotate_on_transcript(self, variant, transcript):
            if variant == v0:
                return Intronic(
                    variant=variant,
                    transcript=transcript,
                    nearest_exon=transcript.exons[0],
                    distance_to_exon=10,
                )
            return variant.effect_on_transcript(transcript)

    opts = DNAAnnotationOptions(annotator=_FirstVariantNonCodingAnnotator())
    ann_serial = run_isovar(
        pair, b16_bam, dna_annotation_options=opts, num_workers=1, nc_orf_catalog=False
    )
    ann_parallel = run_isovar(
        pair, b16_bam, dna_annotation_options=opts, num_workers=2, nc_orf_catalog=False
    )
    assert ann_serial[0].sorted_protein_sequences == []
    assert ann_parallel[0].sorted_protein_sequences == []
    assert [
        r.top_protein_sequence.amino_acids if r.top_protein_sequence is not None else None
        for r in ann_parallel
    ] == [
        r.top_protein_sequence.amino_acids if r.top_protein_sequence is not None else None
        for r in ann_serial
    ]

    # Direct coding_transcript_ids resolution never falls back to default variant.effects().
    monkeypatch.setattr(
        "isovar.reference_context_helpers.reference_coding_transcripts_for_variant",
        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("should not recompute effects")),
    )
    direct_contexts = reference_contexts_for_variant(v0, coding_transcript_ids=(v0_tx.id,))
    assert any(v0_tx.id in {t.id for t in rc.transcripts} for rc in direct_contexts)
    assert reference_contexts_for_variant(v0, coding_transcript_ids=()) == []


def test_precomputed_dna_annotation_writes_gzip_expanduser_and_parents(tmp_path, monkeypatch):
    """#997: Pre-supplied dna_annotation + output_varcode_effects writes real .json.gz, creates dirs, expands ~."""
    import gzip
    from isovar.dna_annotation import annotate_input_dna_effects

    vcf_path = data_path("data/b16.f10/b16.vcf")
    bam_path = data_path("data/b16.f10/b16.combined.bam")
    variants = VariantCollection([list(load_vcf(vcf_path))[0]])
    precomputed = annotate_input_dna_effects(variants)

    nested_gz = tmp_path / "nested" / "dir" / "effects.json.gz"
    run_isovar(
        variants,
        bam_path,
        dna_annotation=precomputed,
        output_varcode_effects=nested_gz,
        nc_orf_catalog=False,
    )
    raw_bytes = nested_gz.read_bytes()
    assert raw_bytes[:2] == b"\x1f\x8b"
    restored = DNAAnnotation.from_json(gzip.decompress(raw_bytes))
    assert _normalized_effect_keys(restored.effects) == _normalized_effect_keys(precomputed.effects)

    import os
    import datacache

    if not os.environ.get("PYENSEMBL_CACHE_DIR"):
        monkeypatch.setenv(
            "PYENSEMBL_CACHE_DIR",
            str(Path(datacache.get_data_dir("pyensembl")).parent),
        )
    monkeypatch.setenv("HOME", str(tmp_path))
    tilde_out = "~/home_sub/effects.json.gz"
    run_isovar(
        variants,
        bam_path,
        dna_annotation=precomputed,
        output_varcode_effects=tilde_out,
        nc_orf_catalog=False,
    )
    expanded = tmp_path / "home_sub" / "effects.json.gz"
    assert expanded.is_file()
    assert expanded.read_bytes()[:2] == b"\x1f\x8b"

