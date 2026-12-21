"""Compare cached observations with Varcode models independently of assembly."""

from dataclasses import replace
import json

from pyensembl import cached_release
import pytest
from varcode import Completeness, GermlineContext, transcript_product
from varcode.effect_hypotheses import ClassifiedOutcome, EffectHypothesis

from isovar import reconcile_sv_rna_hypotheses
from isovar.rna_path_geometry import position_runs
from isovar.sv_rna_reconciliation import placed_matches


@pytest.fixture(scope="module")
def vps13b():
    # Same exon 2, 3, 4 and CDS coordinates as the documented Ensembl 81 example.
    tx = cached_release(87).transcript_by_id("ENST00000357162")
    return tx, transcript_product(tx), transcript_product(tx, skip_exons=(3,))


def assessment_for(product, start=234, end=282):
    seq = product.cdna_sequence[start:end]
    positions = [(c, n-1, strand) for c, n, strand in product.base_origins[start:end]]
    path = dict(path_id="observed", sequence=seq, blocks=position_runs(positions),
                event_linkage={"status": "splice_ambiguous_event_junction"},
                junctions=[dict(window_sequence=seq, relation="splice_ambiguous_event_junction",
                                exact_sequence_support=dict(complete_fragments=[["rg", "a"]]))])
    return dict(event_id="7619", sample_id="sample", source="example", reference_name="GRCh38",
                reference_models=[], limitations=[], parameters=dict(junction_flank=12),
                event_provenance={"record_id": "7619"}, paths=[path])


def test_cached_path_hypothesis_and_normal_isoform(vps13b):
    tx, reference, skipped = vps13b
    saved = json.loads(json.dumps(assessment_for(skipped)))
    result = reconcile_sv_rna_hypotheses(saved, products=[skipped, skipped], normals=[tx])
    compared = result["product_comparison"]
    path, = compared["paths"]
    assert [x["status"] for x in path["matches"]] == ["compatible", "compatible", "incompatible"]
    assert path["matches"][0]["intervals"] == [[234, 282]]
    # The predicted protein is a model. The observed path has no frame evidence.
    assert path["readings"][0]["amino_acids"] is None
    assert not path["readings"][0]["difference"]["peptides"]
    assert path["readings"][0]["difference"]["novel_junctions"] == (24,)
    diff = compared["predictions"][0]["difference"]
    assert diff["novel_junctions"] == (258,) and not diff["novel_residues"]
    assert [p["sequence"] for p in diff["peptides"] if p["status"] == "shared"] == ["QDDHESCGS"]
    assert sum(p["status"] == "novel" for p in diff["peptides"]) == 7
    assert not result["translation_observed"] and not result["somatic_causation_proven"]
    assert result["evidence"][0]["fragment_ids"] == [["rg", "a"]]
    replayed = json.loads(json.dumps(result))
    assert replayed["event_provenance"] == {"record_id": "7619"}
    assert replayed["observed_paths"][0]["event_linkage"] == saved["paths"][0]["event_linkage"]
    explained = reconcile_sv_rna_hypotheses(saved, products=[skipped], normals=[reference, skipped])
    change = explained["product_comparison"]["predictions"][0]["difference"]
    assert not change["peptides"] and not change["novel_junctions"]


def test_paired_copy_and_partial_order(vps13b):
    _, reference, skipped = vps13b
    paired = ClassifiedOutcome(EffectHypothesis(), None, reference, skipped)
    saved = assessment_for(skipped)
    observed = saved["paths"][0]
    observed["blocks"][1] = (*observed["blocks"][1][:-1], "-")
    result = reconcile_sv_rna_hypotheses(saved, products=[paired])["product_comparison"]
    assert result["predictions"][0]["paired_normal_index"] == 0
    assert result["paths"][0]["matches"][0]["status"] == "sequence_only"
    origins = skipped.base_origins[234:282]
    sequence = observed["sequence"]
    repeat = placed_matches(sequence, origins, sequence*2, origins*2, 12)
    assert repeat["intervals"] == [[0, 48], [48, 96]]
    partial = placed_matches(sequence, origins, sequence[12:], origins[12:], 12)
    assert partial["overlaps"] == [dict(path_interval=[12, 48], product_interval=[0, 36])]


def test_germline_copy_explains_base_and_sparse_panel_blocks_novelty(vps13b, tmp_path):
    tx, reference, skipped = vps13b
    path = tmp_path / "normal.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\n"
        "8\t99013811\t.\tC\tG\t.\tPASS\t.\tGT\t0/1\n")
    ctx = GermlineContext.from_germline_vcf(path, genome=87, distinct=False)
    ctx = replace(ctx, completeness=Completeness.SPARSE)
    saved = assessment_for(reference, 120, 150)
    observed, = saved["paths"]
    sequence = observed["sequence"]
    assert sequence[13] == "C"
    observed["sequence"] = sequence[:13] + "G" + sequence[14:]
    base = reconcile_sv_rna_hypotheses(saved, normals=[reference])["product_comparison"]
    assert base["paths"][0]["readings"][0]["difference"]["novel_bases"] == ((13, 14),)
    result = reconcile_sv_rna_hypotheses(saved, products=[skipped], normals=[tx], germline=ctx)
    compared = result["product_comparison"]
    assert len(compared["normal_products"]) == 2
    assert all(row["sample"] == "N" for row in compared["normal_products"])
    assert not compared["paths"][0]["readings"][0]["difference"]["novel_bases"]
    assert any(x["status"] == "compatible" for x in compared["paths"][0]["matches"] if x["kind"] == "normal")
    assert all(w["status"] == "ambiguous" for w in compared["predictions"][0]["difference"]["peptides"])
    json.dumps(compared)


def test_unpredicted_segment_stays_unplaced_and_linkage_survives_replay(vps13b):
    _, reference, skipped = vps13b
    saved = assessment_for(skipped)
    path, = saved["paths"]
    seq = path["sequence"]
    path["sequence"] = seq[:24] + "GCA" + seq[24:]
    path["blocks"][1] = (27, 51, *path["blocks"][1][2:])
    path["unplaced_intervals"] = [[24, 27]]
    path["junctions"][0].update(window_sequence=path["sequence"], relation="breakpoint_junction")
    path["event_linkage"] = dict(status="direct", fragment_ids=[["rg", "a"]])
    result = reconcile_sv_rna_hypotheses(saved, products=[skipped], normals=[reference])
    compared, = result["product_comparison"]["paths"]
    assert all(m["status"] == "incompatible" for m in compared["matches"])
    assert compared["readings"][0]["amino_acids"] is None
    assert compared["readings"][0]["difference"]["ambiguous_bases"] == ((24, 27),)
    assert result["observed_paths"][0]["event_linkage"] == path["event_linkage"]
    assert result["observed_paths"][0]["unplaced_intervals"] == [[24, 27]]
    assert "sequence" not in result["hypotheses"][0]["hypothesis"]
    assert not result["translation_observed"] and not result["somatic_causation_proven"]
