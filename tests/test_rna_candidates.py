"""Tests for the unified RNACandidate / RNACandidateSet model across all 6 families."""

from copy import deepcopy
import gzip
from hashlib import md5
import json
from pathlib import Path

from orfdata import ReferenceContext
import pysam
import pytest

from isovar import (
    CANDIDATE_KINDS,
    RNACandidate,
    RNACandidateSet,
    RNASupport,
    candidates_from_result,
    export_sv_rna_orfs,
    from_rna_result,
    reconstruct_candidates,
    reconstruct_fusion,
    run_isovar,
)
from tests.testing_helpers import data_path, load_bam, load_vcf
from tests.test_antigen_isoforms import reconstruct as isoform_reconstruct, target_models
from tests.test_fusion import example as fusion_example
from tests.test_proteome_adapter import REFERENCE, exported as exported_hypotheses
from tests.test_sv_rna import Scenario as SVScenario, aligned, write_bam
from tests.test_sv_rna_orf_export import reconstruction as sv_reconstruction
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


def test_variant_family_from_protein_hypotheses_and_isovar_results():
    export = exported_hypotheses()
    cset = candidates_from_result(export)
    assert isinstance(cset, RNACandidateSet)
    assert cset.kinds == ("variant",)
    assert len(cset) >= 1
    cand = cset[0]
    assert cand.kind == "variant"
    assert cand.amino_acids
    assert cand.nucleotide_sequence
    assert cand.target_intervals
    assert cand.rna_support.fragments is not None and cand.rna_support.fragments >= 1
    assert cand.rna_support.evidence_set_id in cset.evidence_sets
    assert cand.counterfactual_protein is not None
    assert cand.reference_protein is not None

    # Direct IsovarResult adaptation from real B16 RNA data
    variants = load_vcf("data/b16.f10/b16.vcf")
    bam = load_bam("data/b16.f10/b16.combined.bam")
    results = run_isovar(variants, bam)
    live_set = candidates_from_result(results, sample_id="b16", source="b16.combined.bam")
    assert live_set.sample_id == "b16"
    assert live_set.by_kind("variant")
    assert any(c.target_intervals for c in live_set)

    # JSON round-trip and Proteome conversion
    rt = RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict())))
    assert rt.to_dict() == cset.to_dict()
    proteome = cset.to_proteome(reference=REFERENCE)
    assert len(proteome) == len(cset)
    assert from_rna_result(cset, reference=REFERENCE).identity == proteome.identity


def test_ncorf_family_from_variant_rna_orfs(noncoding_rna):
    _, model, observations = noncoding_rna
    variant, evidence = observations(split=True)
    result = assess_variant_orfs(variant, evidence, [model])
    cset = candidates_from_result(result)
    assert cset.kinds == ("ncorf",)
    assert len(cset) == len(result["protein_candidates"])
    cand = cset[0]
    assert cand.kind == "ncorf"
    assert cand.orf_id == model.orf_id
    assert cand.target_intervals
    assert cand.counterfactual_protein is not None
    assert cand.reference_protein is not None
    assert cand.rna_support.fragments == 2
    assert cand.rna_support.reads == 2
    if cand.rna_support.evidence_set_id is not None:
        assert cand.rna_support.evidence_set_id in cset.evidence_sets

    # Unresolved ncORF retains explicit unresolved entry
    bad_var, bad_ev = observations(index=15, alt="C")
    unresolved_set = candidates_from_result(assess_variant_orfs(bad_var, bad_ev, [model]))
    assert len(unresolved_set) == 0
    assert unresolved_set.unresolved[0]["reason"] == "reference_start_affected"

    # Proteome & round-trip
    rt = RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict())))
    assert rt.to_dict() == cset.to_dict()
    proteome = cset.to_proteome(reference=model.context)
    assert len(proteome) == len(cset)
    assert all(p.producer.origin == "nc_orf" for p in proteome)


def test_sv_family_native_and_retired_v4_rejection(tmp_path):
    scenario = SVScenario()
    native_result = scenario.run(write_bam(tmp_path / "sv.bam", scenario.reads()))
    cset = candidates_from_result(native_result)
    assert cset.kinds == ("sv",)
    modes = {c.origin["sv_mode"] for c in cset}
    assert modes == {"annotated_frame", "exploratory_orf"}
    assert any(c.target_intervals for c in cset)
    assert RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict()))).to_dict() == cset.to_dict()

    # Standalone v4 SV ORF export split is retired in 2.0.0; pass sv_rna_candidates.v5 instead
    compact = export_sv_rna_orfs(sv_reconstruction())
    with pytest.raises(ValueError, match="Unsupported.*isovar.sv_rna_orfs.v4"):
        candidates_from_result(compact)

    sv_ref = ReferenceContext(9606, "human", "synthetic", "test", "1")
    native_exploratory = candidates_from_result(sv_reconstruction())
    assert len(native_exploratory) == 1
    assert native_exploratory[0].origin["sv_mode"] == "exploratory_orf"
    assert native_exploratory[0].amino_acids == "MKMK"
    assert len(native_exploratory.to_proteome(reference=sv_ref)) == 1


def test_fusion_family_translated_and_unresolved():
    fusion, refs, reads = fusion_example(partial=1)
    result = reconstruct_fusion(fusion, refs, reads)
    cset = candidates_from_result(result)
    assert cset.kinds == ("fusion",)
    assert len(cset) == 1
    cand = cset[0]
    assert cand.kind == "fusion"
    assert cand.partial is True
    assert cand.starts_at_reference_start is False
    assert cand.ends_with_stop_codon is True
    assert cand.target_intervals
    assert cand.rna_support.fragments == result["paths"][0]["junctions"][0]["direct_support"]["fragments"]
    assert RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict()))).to_dict() == cset.to_dict()

    # Unresolved fusion stays explicit
    unresolved = candidates_from_result(reconstruct_fusion(fusion, (), reads))
    assert len(unresolved) == 0
    assert unresolved.unresolved[0]["status"] == "unresolved"


def test_viral_family_from_hpv16_rna(tmp_path):
    result = _hpv_viral_result(tmp_path)
    cset = candidates_from_result(result)
    assert cset.kinds == ("viral",)
    assert len(cset) >= 1
    e7 = next(c for c in cset if len(c.amino_acids) == 98 and c.completeness == "complete")
    assert e7.target_intervals == ((0, 98),)
    assert e7.rna_support.fragments == 1
    assert e7.reference_protein is not None
    assert RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict()))).to_dict() == cset.to_dict()

    host_ref = ReferenceContext(9606, "human", "GRCh38", "Ensembl", "115")
    proteome = cset.to_proteome(reference=host_ref)
    assert len(proteome) == len(cset)
    assert all(p.producer.origin == "viral" for p in proteome)
    assert all(p.producer.host_taxon_ids == (9606,) for p in proteome)


def test_antigen_isoform_family_and_multi_family_merge(tmp_path):
    targets, paths = target_models("+")
    reads = aligned("full1", targets[0].reference.sequence, paths[0])
    iso_dir = tmp_path / "iso"
    iso_dir.mkdir()
    iso_result = isoform_reconstruct(iso_dir, reads, targets)
    cset = candidates_from_result(iso_result)
    assert cset.kinds == ("antigen_isoform",)
    assert len(cset) >= 2
    assert all(c.target_intervals == ((0, len(c.amino_acids)),) for c in cset)
    assert all(c.gene_names == ("CTA",) for c in cset)
    assert any("sequence_not_observed" in c.reasons for c in cset)
    assert RNACandidateSet.from_dict(json.loads(json.dumps(cset.to_dict()))).to_dict() == cset.to_dict()

    # Merge heterogeneous families sharing the same sample/source into one RNACandidateSet
    fusion, refs, fusion_reads = fusion_example(partial=1)
    fus_result = reconstruct_fusion(fusion, refs, fusion_reads)
    # Match sample/source scope on fusion fixture for same-source merge
    fus_same_scope = deepcopy(fus_result)
    fus_same_scope["sample_id"] = "sample"
    fus_same_scope["provenance"]["sample_id"] = "sample"
    fus_same_scope["provenance"]["source"] = "library"
    for obs in fus_same_scope["evidence"]["observations"]:
        obs["sample_id"] = "sample"
    merged = candidates_from_result([iso_result, fus_same_scope])
    assert set(merged.kinds) == {"antigen_isoform", "fusion"}
    assert len(merged.by_kind("antigen_isoform")) == len(cset)
    assert len(merged.by_kind("fusion")) == 1

    # Different sample/source scopes cannot be silently merged
    with pytest.raises(ValueError, match="different sample_id/source"):
        cset.merge(candidates_from_result(fus_result))


def test_reconstruct_candidates_unified_entry_point(tmp_path):
    # Reconstruct canonical variants via run_isovar + fusion in one call
    variants = load_vcf("data/b16.f10/b16.vcf")
    bam = load_bam("data/b16.f10/b16.combined.bam")
    cset = reconstruct_candidates(
        sample_id="b16",
        source="b16.combined.bam",
        alignment_file=bam,
        variants=variants,
    )
    assert cset.kinds == ("variant",)
    assert len(cset) >= 1

    # Reconstruct antigen isoforms via reconstruct_candidates
    targets, paths = target_models("+")
    bam_path = write_bam(tmp_path / "iso.bam", aligned("r1", targets[0].reference.sequence, paths[0]))
    with pysam.AlignmentFile(bam_path) as handle:
        iso_set = reconstruct_candidates(
            sample_id="sample",
            source="library",
            alignment_file=handle,
            isoform_targets=targets,
            isoform_kwargs={"scratch_dir": tmp_path},
        )
    assert iso_set.kinds == ("antigen_isoform",)
    assert len(iso_set) >= 1


def test_corrupt_candidate_rejected_on_load():
    export = exported_hypotheses()
    cset = candidates_from_result(export)
    bad = cset.to_dict()
    bad["candidates"][0]["amino_acids"] = "MMMMM"
    with pytest.raises(ValueError, match="disagree"):
        RNACandidateSet.from_dict(bad)

    assert set(CANDIDATE_KINDS) == {"variant", "ncorf", "sv", "fusion", "viral", "antigen_isoform"}
    with pytest.raises(ValueError, match="reads and fragments disagree"):
        RNASupport(reads=1, fragments=2)
    with pytest.raises(ValueError, match="Unknown RNACandidate.kind"):
        RNACandidate(
            candidate_id="x",
            kind="unknown",
            amino_acids="M",
            nucleotide_sequence="ATG",
            target_intervals=(),
            ends_with_stop_codon=False,
            starts_at_reference_start=True,
            completeness="partial",
            partial=True,
            ambiguous=False,
            rna_support=RNASupport(),
        )


def test_variant_normal_rna_preserved_in_candidate_and_unresolved_proteome_records():
    from isovar.normal_rna import NormalRNAEvidence

    export = exported_hypotheses()
    original = candidates_from_result(export)
    assert "normal_rna" not in original[0].origin
    observed = NormalRNAEvidence("control.bam", "ref_observed", 0, 12, 0).to_record()
    missing = NormalRNAEvidence("control.bam", "unresolved_contig").to_record()
    event = export["events"][0]
    event["normal_rna"] = deepcopy(observed)
    export["events"].append(dict(
        event, event_id="unresolved", normal_rna=missing, protein_hypotheses=[]))
    candidates = candidates_from_result(export)
    event["normal_rna"]["num_normal_alt_reads"] = 10
    assert candidates.evidence_sets == original.evidence_sets
    assert [c.rna_support for c in candidates] == [c.rna_support for c in original]
    assert all(c.origin["normal_rna"] == observed for c in candidates)
    assert candidates.unresolved[0]["normal_rna"] == missing
    restored = RNACandidateSet.from_dict(candidates.to_dict())
    records = restored.to_proteome(reference=REFERENCE).records
    hypotheses = [r.to_dict()["payload"] for r in records if r.kind == "hypothesis"]
    assert len(hypotheses) == len(original)
    assert all(h["origin"]["normal_rna"] == observed for h in hypotheses)
    assert [r.to_dict()["payload"]["normal_rna"] for r in records if r.kind == "unresolved"] == [missing]
