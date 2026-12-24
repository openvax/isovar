"""Lossless JSON/JSON.gz round-trip and CLI tests for RNACandidateSet."""

from copy import deepcopy
import csv
import gzip
from hashlib import md5
import json
from pathlib import Path

from orfdata import Proteome, ReferenceContext
import pysam
import pytest

from isovar import (
    CANDIDATE_KINDS,
    RNACandidateSet,
    candidates_from_result,
    export_rna_candidates,
    export_sv_rna_orfs,
    from_rna_result,
    load_rna_candidates,
    reconstruct_fusion,
    sv_path_rows,
    write_rna_candidates,
)
from isovar.cli import commands
from tests.test_antigen_isoforms import reconstruct as isoform_reconstruct, target_models
from tests.test_fusion import example as fusion_example
from tests.test_proteome_adapter import REFERENCE, exported as exported_hypotheses
from tests.test_sv_rna import Scenario as SVScenario, aligned, antisense, write_bam
from tests.test_variant_rna_orfs import assess as assess_variant_orfs, noncoding_rna as noncoding_rna
from tests.test_viral_sequences import read as viral_read, reconstruct as viral_reconstruct


def _hpv_viral_result(tmp_path):
    text = gzip.decompress((Path(__file__).parent / "data/viral/hpv16-GDC.fa.gz").read_bytes()).decode()
    dna = "".join(text.splitlines()[1:])
    sequences = {"HPV16": dna, "host": "ACGT" * 250}
    fasta = tmp_path / "hpv_ref.fa"
    fasta.write_text("".join(">%s\n%s\n" % row for row in sequences.items()))
    header = pysam.AlignmentHeader.from_dict(dict(
        SQ=[dict(SN=name, LN=len(seq), M5=md5(seq.encode()).hexdigest()) for name, seq in sequences.items()],
        RG=[dict(ID="a", SM="sample")],
    ))
    hpv_inputs = (sequences, fasta, header)
    observed = dna[538:882]
    return viral_reconstruct(
        tmp_path,
        hpv_inputs,
        [viral_read(hpv_inputs, "observed-E7", "HPV16", 538, sequence=observed, length=344)],
        contigs=["HPV16"],
    )


def test_lossless_json_and_json_gz_roundtrip_all_six_families(tmp_path, noncoding_rna):
    _, model, observations = noncoding_rna
    nc_variant, nc_evidence = observations(split=True)
    nc_result = assess_variant_orfs(nc_variant, nc_evidence, [model])

    sv_dir = tmp_path / "sv"
    sv_dir.mkdir()
    sv_scenario = SVScenario()
    sv_result = sv_scenario.run(write_bam(sv_dir / "sv.bam", sv_scenario.reads()))

    fus_result = reconstruct_fusion(*fusion_example(partial=1))

    viral_dir = tmp_path / "viral"
    viral_dir.mkdir()
    viral_result = _hpv_viral_result(viral_dir)

    iso_dir = tmp_path / "iso"
    iso_dir.mkdir()
    targets, paths = target_models("+")
    iso_result = isoform_reconstruct(
        iso_dir, aligned("full1", targets[0].reference.sequence, paths[0]), targets
    )

    family_results = {
        "variant": (exported_hypotheses(), REFERENCE),
        "ncorf": (nc_result, model.context),
        "sv": (sv_result, ReferenceContext(9606, "human", "test", "synthetic", "1")),
        "fusion": (fus_result, ReferenceContext(9606, "human", "test", "test annotation", "1")),
        "viral": (viral_result, ReferenceContext(9606, "human", "GRCh38", "Ensembl", "115")),
        "antigen_isoform": (iso_result, ReferenceContext(9606, "human", "test", "test", "1")),
    }
    assert set(family_results) == set(CANDIDATE_KINDS)

    for family, (raw_result, ref_ctx) in family_results.items():
        exported = export_rna_candidates(raw_result)
        assert "schema" not in exported
        assert "source_schemas" not in exported
        expected_set = candidates_from_result(raw_result)
        assert family in expected_set.kinds

        for suffix in (".json", ".json.gz"):
            out_path = tmp_path / f"{family}_candidates{suffix}"
            written = write_rna_candidates(raw_result, out_path, write_tsv=True)
            assert written["json"].is_file()
            assert written["tsv"].is_file()

            restored = load_rna_candidates(written["json"])
            assert isinstance(restored, RNACandidateSet)
            assert restored == expected_set
            assert restored.to_dict() == exported

            # Companion TSV has one row per candidate
            with written["tsv"].open(newline="") as handle:
                tsv_rows = list(csv.DictReader(handle, delimiter="\t"))
            assert len(tsv_rows) == len(expected_set)
            assert all(row["kind"] == family for row in tsv_rows)

            # Proteome identity matches before and after JSON/JSON.gz round-trip
            p1 = from_rna_result(expected_set, reference=ref_ctx)
            p2 = from_rna_result(restored.to_dict(), reference=ref_ctx)
            assert p1.identity == p2.identity


def test_sv_unified_representation_uses_native_v5_and_retires_v4(tmp_path):
    scenario = SVScenario()
    native = scenario.run(write_bam(tmp_path / "sv.bam", scenario.reads()))
    compact = export_sv_rna_orfs(native)

    native_set = candidates_from_result(native)
    assert {"annotated_frame", "exploratory_orf"} == {c.origin["sv_mode"] for c in native_set}
    exploratory_from_native = [c for c in native_set if c.origin["sv_mode"] == "exploratory_orf"]
    assert exploratory_from_native
    with pytest.raises(ValueError, match="Unsupported.*isovar.sv_rna_orfs.v4"):
        candidates_from_result(compact)


def test_splice_witnesses_are_shared_by_annotated_and_exploratory_candidates(tmp_path):
    from isovar.variant_library_counts import VariantLibraryCounts

    s = SVScenario()
    reads = (aligned("first", s.sequence[:185], s.positions[:185])
             + aligned("middle", s.sequence[150:450], s.positions[150:450])
             + aligned("last", *antisense(s.sequence[400:], s.positions[400:])))
    bam = write_bam(tmp_path / "tiles.bam", reads)
    view = s.run(bam)
    expected, = [r for r in sv_path_rows(view) if r["row_type"] == "junction"]
    counts = VariantLibraryCounts.from_flagstat(str(bam), "sample")
    original = candidates_from_result(view)
    saved = tmp_path / "tiles.json.gz"
    write_rna_candidates(original.with_library_counts(counts), saved, write_tsv=False)
    replay = load_rna_candidates(saved)
    assert replay.sv_path_rows == (expected,)
    assert replay.to_dict()["sv_path_rows"] == [expected]
    assert len(replay) == 6
    assert {c.origin["sv_mode"] for c in replay} == {"annotated_frame", "exploratory_orf"}
    assert {(c.origin["event_id"], c.origin["path_id"]) for c in replay} == {
        (expected["event_id"], expected["path_id"])}
    assert [(c.candidate_id, c.rna_support.fragments) for c in replay] == [
        (c.candidate_id, c.rna_support.fragments) for c in original]
    assert expected["direct_fragments"] == 1
    assert expected["upstream_fragments"] == expected["downstream_fragments"] == expected["both_fragments"] == 0
    for side, bases, read, tx in (("upstream", 35, "first", "D-201"), ("downstream", 50, "last", "A-201")):
        assert expected[side + "_overlap_bases"] == bases
        assert expected[side + "_splice_read"] == read
        assert expected[side + "_junction_read"] == "middle"
        assert expected[side + "_splice_transcripts"] == tx

    legacy = replay.to_dict()
    del legacy["sv_path_rows"]
    assert not RNACandidateSet.from_dict(legacy).sv_path_rows


def test_junction_merge_keys_on_oriented_event_path_and_interval(tmp_path):
    s = SVScenario()
    view = s.run(write_bam(tmp_path / "sv.bam", s.reads()))
    first = candidates_from_result(dict(view, event_id="sv:forward"))
    second = candidates_from_result(dict(view, event_id="sv:reverse"))
    merged = first.merge(second).merge(first)
    assert merged.sv_path_rows == first.sv_path_rows + second.sv_path_rows
    assert {r["event_id"] for r in merged.sv_path_rows} == {"sv:forward", "sv:reverse"}
    assert len(merged) == len(first) + len(second)

    changed = first.to_dict()
    changed["sv_path_rows"][0]["direct_fragments"] += 1
    with pytest.raises(ValueError, match="Conflicting SV junction"):
        first.merge(RNACandidateSet.from_dict(changed))
    changed["sv_path_rows"][0]["row_type"] = "translation"
    with pytest.raises(ValueError, match="Invalid SV junction"):
        RNACandidateSet.from_dict(changed)


def test_cli_rna_candidates_to_proteome_pipeline(tmp_path):
    iso_dir = tmp_path / "iso"
    iso_dir.mkdir()
    targets, paths = target_models("+")
    iso_result = isoform_reconstruct(
        iso_dir, aligned("full1", targets[0].reference.sequence, paths[0]), targets
    )
    iso_json = tmp_path / "isoforms.json"
    iso_json.write_text(json.dumps(iso_result))

    fus_result = reconstruct_fusion(*fusion_example(partial=1))
    fus_same = deepcopy(fus_result)
    fus_same["sample_id"] = "sample"
    fus_same["provenance"]["sample_id"] = "sample"
    fus_same["provenance"]["source"] = "library"
    for obs in fus_same["evidence"]["observations"]:
        obs["sample_id"] = "sample"
    fus_json = tmp_path / "fusion.json"
    fus_json.write_text(json.dumps(fus_same))

    unified_out = tmp_path / "unified.json.gz"
    fasta_out = tmp_path / "unified.fasta"
    commands.run([
        "rna-candidates",
        "--input", str(iso_json),
        "--input", str(fus_json),
        "--output", str(unified_out),
        "--output-fasta", str(fasta_out),
    ])
    restored = load_rna_candidates(unified_out)
    assert set(restored.kinds) == {"antigen_isoform", "fusion"}
    assert fasta_out.read_text().count(">") == len(restored)

    # Feed plain RNACandidateSet JSON directly into isovar rna-proteome
    ref = ReferenceContext(9606, "human", "test", "test", "1")
    ref_json = tmp_path / "ref.json"
    ref_json.write_text(json.dumps(ref.to_dict()))
    prot_out = tmp_path / "unified.proteome.json.gz"
    commands.run([
        "rna-proteome",
        "--input", str(unified_out),
        "--reference-context", str(ref_json),
        "--output", str(prot_out),
    ])
    proteome = Proteome.load(prot_out)
    assert len(proteome) == len(restored)
    assert {p.producer.origin for p in proteome} == {"antigen_isoform", "fusion"}


def test_plain_candidate_set_rejects_foreign_schema_field():
    exported = export_rna_candidates(exported_hypotheses())
    assert "schema" not in exported
    bad = dict(exported, schema="some.foreign.schema.v1")
    with pytest.raises(ValueError, match="RNACandidateSet"):
        RNACandidateSet.from_dict(bad)


def test_candidates_from_sv_and_small_variant_results_validate_and_infer_scope(tmp_path, monkeypatch):
    """Regression for #931: scope is validated before merging/writing and inferred when consistent."""
    from varcode import StructuralVariant

    from isovar import ProteinSequenceCreator, ReadCollector, run_isovar
    from tests.test_sv_integration import (
        _make_fake_genome,
        _write_chimeric_bam,
        _write_sv_vcf,
    )
    from tests.testing_helpers import load_bam, load_vcf

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    sv_results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(use_soft_clipped_bases=True),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    # Inferred scope and explicit matching scope both round-trip cleanly.
    inferred = candidates_from_result(sv_results[0])
    assert inferred.sample_id == "sample"
    assert inferred.source == str(bam_path)
    assert RNACandidateSet.from_dict(inferred.to_dict()) == inferred

    explicit = candidates_from_result(sv_results[0], sample_id="sample", source=str(bam_path))
    assert explicit == inferred
    good_out = tmp_path / "sv_good.json"
    write_rna_candidates(sv_results[0], good_out, write_tsv=False)
    assert load_rna_candidates(good_out) == inferred

    # Conflicting sample_id or source is rejected before writing any file.
    bad_out = tmp_path / "sv_bad.json"
    with pytest.raises(ValueError, match="disagrees with recorded scope"):
        write_rna_candidates(sv_results[0], bad_out, sample_id="A", source="rna", write_tsv=False)
    assert not bad_out.exists()
    with pytest.raises(ValueError, match="disagrees with recorded scope"):
        candidates_from_result(sv_results[0], sample_id="sample", source="rna")

    # Setting sample_id and source at reconstruction time keeps one scope end to end.
    scoped_results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(use_soft_clipped_bases=True),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
        sample_id="A",
        source="rna",
    )
    scoped_out = tmp_path / "sv_scoped.json"
    write_rna_candidates(scoped_results[0], scoped_out, sample_id="A", source="rna", write_tsv=False)
    reloaded = load_rna_candidates(scoped_out)
    assert reloaded.sample_id == "A"
    assert reloaded.source == "rna"
    assert len(reloaded) == len(inferred)

    # Already-labelled small-variant results cannot be silently relabelled or mixed across samples.
    b16_variants = load_vcf("data/b16.f10/b16.vcf")
    b16_bam = load_bam("data/b16.f10/b16.combined.bam")
    res_a = run_isovar(b16_variants[:1], b16_bam, sample_id="sample_A", nc_orf_catalog=None)
    res_b = run_isovar(b16_variants[:1], b16_bam, sample_id="sample_B", nc_orf_catalog=None)
    with pytest.raises(ValueError, match="disagrees with recorded scope"):
        candidates_from_result(res_a, sample_id="other", source="b16.bam")
    with pytest.raises(ValueError, match="multiple samples"):
        candidates_from_result([res_a[0], res_b[0]], source="b16.bam")


def test_attached_ncorf_scope_validated_before_writing(tmp_path):
    """Regression for #954: attached ncORF evidence scope is validated before creating any file."""
    from pyensembl import EnsemblRelease
    from varcode import Variant

    from isovar import run_isovar
    from tests.testing_helpers import data_path

    v = Variant("17", 58089866, "G", "A", genome=EnsemblRelease(87))
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")

    default_results = run_isovar([v], bam)
    bad_path = tmp_path / "mismatched_ncorf.json"
    with pytest.raises(ValueError, match="disagrees with recorded scope"):
        write_rna_candidates(
            default_results,
            bad_path,
            sample_id="COLO829",
            source=bam,
            write_tsv=False,
        )
    assert not bad_path.exists()

    # Inferred default scope round-trips cleanly.
    default_out = tmp_path / "default_ncorf.json"
    write_rna_candidates(default_results, default_out, write_tsv=False)
    reloaded_default = load_rna_candidates(default_out)
    assert reloaded_default.sample_id == "sample"
    assert reloaded_default.source == bam
    assert reloaded_default.by_kind("ncorf")

    # Supplying sample_id at reconstruction time produces a readable COLO829 file.
    labeled_results = run_isovar([v], bam, sample_id="COLO829")
    labeled_out = tmp_path / "colo829_ncorf.json"
    write_rna_candidates(
        labeled_results,
        labeled_out,
        sample_id="COLO829",
        source=bam,
        write_tsv=False,
    )
    reloaded_labeled = load_rna_candidates(labeled_out)
    assert reloaded_labeled.sample_id == "COLO829"
    assert reloaded_labeled.source == bam
    assert len(reloaded_labeled.by_kind("ncorf")) == len(reloaded_default.by_kind("ncorf"))
    assert all(
        ev["evidence_scope"] == ["COLO829", bam]
        for ev in reloaded_labeled.evidence_sets.values()
    )


def test_merge_preserves_provenance_order_independently():
    """Regression for #932: merge retains every reference constraint and rejects conflicts in both orders."""
    from dataclasses import replace

    s = candidates_from_result(exported_hypotheses())
    current_release = str(REFERENCE.annotation_version)
    other_release = str(int(current_release) - 1)
    expected_releases = sorted([other_release, current_release])
    a = replace(
        s,
        candidates=s.candidates[:1],
        metadata={**s.metadata, "ensembl_releases": [other_release]},
    )
    b = replace(s, candidates=s.candidates[1:])

    # Both merge orders retain both releases and reject against REFERENCE.
    ab = a.merge(b)
    ba = b.merge(a)
    assert ab.metadata["ensembl_releases"] == expected_releases
    assert ba.metadata["ensembl_releases"] == expected_releases
    for merged in (ab, ba):
        with pytest.raises(ValueError, match="Ensembl release"):
            merged.to_proteome(reference=REFERENCE)

    # Missing declaration on one side still rejects in both merge orders.
    b_missing = replace(
        b,
        metadata={k: v for k, v in b.metadata.items() if k != "ensembl_releases"},
    )
    for merged in (a.merge(b_missing), b_missing.merge(a)):
        assert merged.metadata["ensembl_releases"] == [other_release]
        with pytest.raises(ValueError, match="Ensembl release"):
            merged.to_proteome(reference=REFERENCE)

    # Multi-build declarations are retained in both orders.
    a_builds = replace(
        s,
        candidates=s.candidates[:1],
        reference_name=None,
        metadata={**s.metadata, "declared_builds": ["GRCh37", "GRCh38"]},
    )
    for merged in (a_builds.merge(b), b.merge(a_builds)):
        assert merged.metadata["declared_builds"] == ["GRCh37", "GRCh38"]
        with pytest.raises(ValueError, match="conflicts"):
            merged.to_proteome(reference=REFERENCE)

    # Model reference contexts are unioned deterministically in both orders.
    ctx_a = REFERENCE.to_dict()
    ctx_b = replace(REFERENCE, annotation_version=other_release).to_dict()
    m_a = replace(s, candidates=s.candidates[:1], metadata={"model_reference_contexts": [ctx_a]})
    m_b = replace(s, candidates=s.candidates[1:], metadata={"model_reference_contexts": [ctx_b]})
    assert m_a.merge(m_b).metadata["model_reference_contexts"] == m_b.merge(m_a).metadata["model_reference_contexts"]
    for merged in (m_a.merge(m_b), m_b.merge(m_a)):
        with pytest.raises(ValueError, match="reference context"):
            merged.to_proteome(reference=REFERENCE)

    # Conflicting species and single-valued metadata fail in both orders.
    human = replace(s, candidates=s.candidates[:1], species="homo_sapiens")
    mouse = replace(s, candidates=s.candidates[1:], species="mus_musculus")
    with pytest.raises(ValueError, match="Conflicting species"):
        human.merge(mouse)
    with pytest.raises(ValueError, match="Conflicting species"):
        mouse.merge(human)

    v1 = replace(s, candidates=s.candidates[:1], metadata={**s.metadata, "isovar_version": "2.29.2"})
    v2 = replace(s, candidates=s.candidates[1:], metadata={**s.metadata, "isovar_version": "2.29.3"})
    with pytest.raises(ValueError, match="Conflicting isovar_version"):
        v1.merge(v2)
    with pytest.raises(ValueError, match="Conflicting isovar_version"):
        v2.merge(v1)


def test_dangling_evidence_ids_rejected_while_compact_exports_stay_valid():
    """Regression for #933: non-null evidence_set_id must resolve; null IDs in compact exports stay valid."""
    from dataclasses import replace

    from isovar import run_isovar
    from isovar.rna_proteome import _rna_candidates
    from tests.testing_helpers import load_bam, load_vcf

    full = candidates_from_result(exported_hypotheses())
    d = full.to_dict()
    assert d["candidates"][0]["rna_support"]["evidence_set_id"]

    # Stripping evidence_sets while leaving non-null evidence_set_id fails on load.
    missing = deepcopy(d)
    missing["evidence_sets"] = {}
    with pytest.raises(ValueError, match="missing RNA evidence set"):
        RNACandidateSet.from_dict(missing)

    # Pointing evidence_set_id to an unknown ID fails on load and construction.
    mismatched = deepcopy(d)
    mismatched["candidates"][0]["rna_support"]["evidence_set_id"] = "evidence:does_not_exist"
    with pytest.raises(ValueError, match="missing RNA evidence set"):
        RNACandidateSet.from_dict(mismatched)
    with pytest.raises(ValueError, match="missing RNA evidence set"):
        replace(full, evidence_sets={})

    # Even if an in-memory object is corrupted after construction, proteome conversion rejects it.
    tampered = deepcopy(full)
    object.__setattr__(tampered, "evidence_sets", {})
    with pytest.raises(ValueError, match="Unknown RNA evidence set"):
        _rna_candidates(tampered, REFERENCE)

    # Compact counts-only export (evidence_set_id=None, evidence_sets={}) remains valid.
    compact_dict = deepcopy(d)
    compact_dict["evidence_sets"] = {}
    for cand in compact_dict["candidates"]:
        cand["rna_support"]["evidence_set_id"] = None
    restored_counts_only = RNACandidateSet.from_dict(compact_dict)
    assert len(restored_counts_only.to_proteome(reference=REFERENCE)) == len(full)

    b16_variants = load_vcf("data/b16.f10/b16.vcf")
    b16_bam = load_bam("data/b16.f10/b16.combined.bam")
    b16_results = run_isovar(b16_variants, b16_bam, nc_orf_catalog=None)
    compact_set = candidates_from_result(
        b16_results, sample_id="b16", source="b16.bam", compact=True
    )
    assert compact_set.candidates
    assert compact_set.evidence_sets == {}
    assert all(c.rna_support.evidence_set_id is None for c in compact_set)
    restored_compact = RNACandidateSet.from_dict(compact_set.to_dict())
    assert restored_compact == compact_set
    b16_ref = ReferenceContext(10090, "mouse", "GRCm38", "Ensembl", "102")
    assert len(restored_compact.to_proteome(reference=b16_ref)) == len(compact_set)
