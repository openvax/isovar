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
