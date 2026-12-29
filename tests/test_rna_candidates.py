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


def test_from_protein_hypotheses_forwards_locus_allele_support_counts_into_rna_support_extra(
    tmp_path,
):
    """Regression for #967: preserve locus-level allele counts in RNASupport.extra."""
    from isovar import (
        VariantLibraryCounts,
        build_live_candidate_set,
        export_protein_hypotheses,
        load_rna_candidates,
        write_rna_candidates,
    )
    from isovar.protein_hypotheses import variant_event_id

    variants = load_vcf("data/b16.f10/b16.vcf")
    bam_path = data_path("data/b16.f10/b16.combined.bam")
    bam = load_bam("data/b16.f10/b16.combined.bam")
    sample_id = "Tumor_B16_F10_0810_127A"
    results = run_isovar(variants, bam)
    results_by_event_id = {variant_event_id(r.variant): r for r in results}

    hypotheses = export_protein_hypotheses(results, sample_id=sample_id, source="b16.combined.bam")
    from_hypotheses = candidates_from_result(hypotheses)
    live_set = build_live_candidate_set(results, sample_id=sample_id, source="b16.combined.bam")

    hypotheses_path = tmp_path / "hypotheses.json"
    hypotheses_path.write_text(json.dumps(hypotheses))
    loaded_from_hypotheses = load_rna_candidates(hypotheses_path)

    candidates_path = tmp_path / "candidates.json.gz"
    write_rna_candidates(live_set, candidates_path, write_tsv=False)
    loaded_from_candidates = load_rna_candidates(candidates_path)

    expected_keys = (
        "overlapping_reads",
        "alt_reads",
        "ref_reads",
        "other_reads",
        "overlapping_fragments",
        "alt_fragments",
        "ref_fragments",
        "other_fragments",
    )

    assert len(live_set) >= 1
    for cset in (from_hypotheses, live_set, loaded_from_hypotheses, loaded_from_candidates):
        assert len(cset) == len(live_set)
        for cand in cset:
            result = results_by_event_id[cand.origin["event_id"]]
            extra = cand.rna_support.extra
            assert all(key in extra for key in expected_keys)
            assert extra["overlapping_reads"] == result.num_total_reads
            assert extra["alt_reads"] == result.num_alt_reads
            assert extra["ref_reads"] == result.num_ref_reads
            assert extra["other_reads"] == result.num_other_reads
            assert extra["overlapping_fragments"] == result.num_total_fragments
            assert extra["alt_fragments"] == result.num_alt_fragments
            assert extra["ref_fragments"] == result.num_ref_fragments
            assert extra["other_fragments"] == result.num_other_fragments
            # Protein-supporting counts remain distinct from locus totals.
            assert cand.rna_support.reads is not None
            assert cand.rna_support.fragments is not None
            assert cand.rna_support.reads <= extra["alt_reads"]
            assert cand.rna_support.fragments <= extra["alt_fragments"]
            if cand.origin.get("isovar_rank") == 1:
                assert cand.rna_support.reads == result.num_reads_supporting_top_protein_sequence
                assert cand.rna_support.fragments == result.num_fragments_supporting_top_protein_sequence

    # Library normalization preserves locus-level counts alongside RPM/FPM rates.
    from isovar import ReadCollector

    counts = VariantLibraryCounts.from_alignment(str(bam_path), ReadCollector(), sample_id)
    normalized = live_set.with_library_counts(counts)
    for cand, orig in zip(normalized, live_set):
        for key in expected_keys:
            assert cand.rna_support.extra[key] == orig.rna_support.extra[key]
        assert "reads_per_million" in cand.rna_support.extra
        assert "fragments_per_million" in cand.rna_support.extra


def test_locus_allele_support_counts_handles_missing_overrides_and_invalid_payloads():
    from isovar.rna_candidates import locus_allele_support_counts

    assert locus_allele_support_counts(None) == {}
    assert locus_allele_support_counts({}) == {}

    # Missing allele_support in a hypotheses payload does not fail and leaves extra empty.
    export = exported_hypotheses()
    del export["events"][0]["allele_support"]
    no_locus = candidates_from_result(export)
    assert "overlapping_reads" not in no_locus[0].rna_support.extra

    # Explicit per-hypothesis extra keys are preserved alongside locus counts.
    with_override = exported_hypotheses()
    with_override["events"][0]["protein_hypotheses"][0]["rna_support"]["alt_reads"] = 999
    overridden = candidates_from_result(with_override)
    assert overridden[0].rna_support.extra["alt_reads"] == 999
    assert overridden[0].rna_support.extra["overlapping_reads"] == (
        with_override["events"][0]["allele_support"]["total"]["reads"]
    )

    # Malformed payloads fail early rather than silently dropping counts.
    with pytest.raises(ValueError, match="allele_support must be a JSON object"):
        locus_allele_support_counts("bad")
    with pytest.raises(ValueError, match="allele_support.alt must be a JSON object"):
        locus_allele_support_counts({"alt": 5})
    with pytest.raises(ValueError, match="nonnegative integer"):
        locus_allele_support_counts({"alt": {"reads": -1, "fragments": 0}})
    with pytest.raises(ValueError, match="nonnegative integer"):
        locus_allele_support_counts({"alt": {"reads": True, "fragments": 1}})
    with pytest.raises(ValueError, match="read and fragment counts disagree"):
        locus_allele_support_counts({"alt": {"reads": 1, "fragments": 2}})
    with pytest.raises(ValueError, match="read and fragment counts disagree"):
        locus_allele_support_counts({"alt": {"reads": 2, "fragments": 0}})


def test_from_fusion_accepts_paired_end_mates_overlapping_fusion():
    """Regression for #979: both mates of a fragment overlapping a fusion must not crash."""
    from dataclasses import replace

    from isovar.fusion import reconstruct_fusion

    fusion, refs, reads = fusion_example()
    first = reads[0]
    mate1 = replace(first, mate_number=1)
    mate2 = replace(first, mate_number=2)
    paired_reads = (mate1, mate2, *reads[1:])
    result = reconstruct_fusion(fusion, refs, paired_reads)
    assert result["evidence"]["support"]["reads"] == len(paired_reads)
    assert result["evidence"]["support"]["fragments"] == len(reads)

    cand_set = candidates_from_result(result)
    assert len(cand_set) >= 1
    assert cand_set[0].rna_support.reads == len(paired_reads)
    assert cand_set[0].rna_support.fragments == len(reads)


def test_from_sv_native_matches_interior_departure_in_multi_base_junction_interval():
    """Regression for #980: departure strictly inside [start, end] must match junction."""
    # Sequence: 30 nt coding (10 aa) + TAA stop; junction spans [15, 22] with departure at 17.
    seq = "ATG" + "GCT" * 9 + "TAA"
    sv_result = {
        "schema": "isovar.sv_rna_candidates.v5",
        "event_id": "SV_INS1",
        "event_provenance": {},
        "donor": {"contig": "chr1", "position": 115, "strand": "+"},
        "acceptor": {"contig": "chr1", "position": 115, "strand": "+"},
        "reference_models": [],
        "parameters": {},
        "limitations": [],
        "sample_id": "S1",
        "source": "rna.bam",
        "reference_name": "GRCh38",
        "paths": [
            {
                "path_id": "p1",
                "sequence": seq,
                "frame_status": "translated",
                "exploratory_orfs": {"candidates": []},
                "event_linkage": {"status": "breakpoint_junction"},
                "junctions": [
                    {
                        "query_interval": [15, 22],
                        "left": ["chr1", 114, "+"],
                        "right": ["chr1", 115, "+"],
                        "annotated": False,
                        "relation": "breakpoint_junction",
                        "direct_support": {"reads": 5, "fragments": 4},
                    }
                ],
                "translations": [
                    {
                        "translation_start": 0,
                        "translation_end": len(seq),
                        "complete_5prime": True,
                        "translation_observed": False,
                        "amino_acids": "M" + "A" * 9,
                        "ends_with_stop_codon": True,
                        "transcript_ids": ["T1"],
                        "frame_evidence": [{"transcript_id": "T1", "departure": 17}],
                    }
                ],
            }
        ],
    }
    cand_set = candidates_from_result(sv_result)
    assert len(cand_set) == 1
    cand = cand_set[0]
    assert cand.rna_support.reads == 5
    assert cand.rna_support.fragments == 4
    assert len(cand.origin["junctions"]) == 1
    assert cand.target_intervals != ()


def test_rna_candidate_rejects_scalar_string_and_non_array_list_fields():
    """#1002: Scalar reasons/gene/transcript/limitation strings cannot split into characters."""
    base = RNACandidate(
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
        RNASupport(reads=10, fragments=10),
        gene_ids=("ENSG1",),
        gene_names=("GENE1",),
        transcript_ids=("ENST1",),
        reasons=("isovar_filters_failed", "coding_interval_not_observed"),
    )
    cs = RNACandidateSet(
        candidates=(base,),
        sample_id="T",
        source="rna",
        limitations=("limit_a",),
    )
    restored = RNACandidateSet.from_dict(cs.to_dict())
    assert restored[0].reasons == ("isovar_filters_failed", "coding_interval_not_observed")
    assert restored[0].gene_ids == ("ENSG1",)
    assert restored[0].gene_names == ("GENE1",)
    assert restored[0].transcript_ids == ("ENST1",)
    assert restored.limitations == ("limit_a",)

    for field_name in ("reasons", "gene_ids", "gene_names", "transcript_ids"):
        for bad_val in ("isovar_filters_failed", {"code": 1}, ["ok", 42], [""], ["  "]):
            payload = cs.to_dict()
            payload["candidates"][0][field_name] = bad_val
            with pytest.raises(ValueError, match=field_name):
                RNACandidateSet.from_dict(payload)
            with pytest.raises(ValueError, match=field_name):
                RNACandidate(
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
                    RNASupport(reads=10, fragments=10),
                    **{field_name: bad_val},
                )

    for bad_lim in ("scalar_limit", {"a": 1}, [123]):
        payload = cs.to_dict()
        payload["limitations"] = bad_lim
        with pytest.raises(ValueError, match="limitations"):
            RNACandidateSet.from_dict(payload)
        with pytest.raises(ValueError, match="limitations"):
            RNACandidateSet(candidates=(base,), sample_id="T", source="rna", limitations=bad_lim)


def test_rna_candidate_enforces_translation_and_initiator_rules_live_and_on_replay():
    """#1003 & #991: Live construction, replace(), and from_dict() share translation verification."""
    from dataclasses import replace

    valid = RNACandidate(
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
        RNASupport(reads=10, fragments=10),
    )
    # Contradictory protein rejected on both direct construction and replace().
    with pytest.raises(ValueError, match="translation disagree"):
        replace(valid, amino_acids="MVVVVVVVV")
    with pytest.raises(ValueError, match="translation disagree"):
        RNACandidate(
            "bad",
            "variant",
            "MVVVVVVVV",
            "ATG" + "GCT" * 8 + "TAA",
            ((3, 4),),
            True,
            True,
            "complete",
            False,
            False,
            RNASupport(reads=10, fragments=10),
        )

    # Alternate genetic code (vertebrate mitochondrial table 2: TGA -> W, AGA -> stop).
    mito = RNACandidate(
        "mito",
        "variant",
        "MW",
        "ATGTGATAA",
        ((0, 2),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=5, fragments=5),
        translation_table=2,
    )
    assert RNACandidate.from_dict(mito.to_dict()).amino_acids == "MW"
    with pytest.raises(ValueError, match="translation disagree|length disagree"):
        replace(mito, translation_table=1)

    # Viral trailing partial codon (1-2 extra bases when ends_with_stop_codon=False) is allowed.
    viral = RNACandidate(
        "v1",
        "viral",
        "MA",
        "ATGGCTG",
        ((0, 2),),
        False,
        True,
        "partial",
        True,
        False,
        RNASupport(reads=3, fragments=3),
    )
    assert RNACandidate.from_dict(viral.to_dict()).nucleotide_sequence == "ATGGCTG"
    with pytest.raises(ValueError, match="length disagree"):
        replace(viral, kind="variant")

    # #991: literal_alt_assembly SV candidates at non-AUG annotated start codons (CTG) round-trip
    # cleanly both without initiator coercion (from _from_protein_hypotheses) and with initiator Met.
    sv_uncoerced = RNACandidate(
        "sv_ctg_leu",
        "sv",
        "LAAAAAAAA",
        "CTG" + "GCT" * 8 + "TAA",
        ((3, 4),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=5, fragments=5),
        origin={"sv_mode": "literal_alt_assembly", "initiator_coerced": False},
    )
    assert RNACandidate.from_dict(sv_uncoerced.to_dict()).amino_acids == "LAAAAAAAA"

    sv_coerced = RNACandidate(
        "sv_ctg_met",
        "sv",
        "MAAAAAAAA",
        "CTG" + "GCT" * 8 + "TAA",
        ((3, 4),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=5, fragments=5),
        origin={"sv_mode": "literal_alt_assembly"},
    )
    assert RNACandidate.from_dict(sv_coerced.to_dict()).amino_acids == "MAAAAAAAA"


@pytest.mark.parametrize(
    "starts,stop,expected_completeness,expected_partial",
    [
        (True, True, "complete", False),
        (True, False, "partial", True),
        (False, True, "partial", True),
        (False, False, "partial", True),
        (None, True, "unknown", True),
        (None, False, "partial", True),
    ],
)
def test_rna_candidate_enforces_coupled_completeness_and_partial_invariants(
    starts, stop, expected_completeness, expected_partial
):
    """#1004: All 6 start/stop combinations enforce exact completeness/partial coupling."""
    dna = "ATGGCT" + ("TAA" if stop else "")
    cand = RNACandidate(
        "c",
        "variant",
        "MA",
        dna,
        ((0, 2),),
        stop,
        starts,
        expected_completeness,
        expected_partial,
        False,
        RNASupport(reads=5, fragments=5),
    )
    reloaded = RNACandidate.from_dict(cand.to_dict())
    assert (reloaded.completeness, reloaded.partial) == (expected_completeness, expected_partial)

    for comp in ("complete", "partial", "unknown"):
        for part in (True, False):
            if (comp, part) == (expected_completeness, expected_partial):
                continue
            with pytest.raises(ValueError, match="completeness"):
                RNACandidate(
                    "c",
                    "variant",
                    "MA",
                    dna,
                    ((0, 2),),
                    stop,
                    starts,
                    comp,
                    part,
                    False,
                    RNASupport(reads=5, fragments=5),
                )
            bad = cand.to_dict()
            bad["completeness"] = comp
            bad["partial"] = part
            with pytest.raises(ValueError, match="completeness"):
                RNACandidate.from_dict(bad)


def test_candidate_set_merge_all_fusion_path_id_library_counts_and_validation_1062():
    """#1062: merge_all dedups unresolved, multi-path fusions include path_id, mismatched library_counts raise, and validate_translation hardens orfdata/N checks."""
    from isovar.rna_candidates import RNACandidateSet, candidates_from_result
    from isovar.rna_validation import validate_translation
    from isovar.variant_library_counts import VariantLibraryCounts

    # 1. merge_all deduplicates identical unresolved entries in O(N).
    c1 = RNACandidate("c1", "variant", "MA", "ATGGCT", ((0, 2),), False, True, "partial", True, False, RNASupport(reads=3, fragments=3))
    c2 = RNACandidate("c2", "variant", "MK", "ATGAAA", ((0, 2),), False, True, "partial", True, False, RNASupport(reads=4, fragments=4))
    unres = {"kind": "sv", "event_id": "e1", "reason": "zero_product"}
    s1 = RNACandidateSet(candidates=(c1,), sample_id="S1", source="L1", unresolved=(unres,))
    s2 = RNACandidateSet(candidates=(c2,), sample_id="S1", source="L1", unresolved=(unres,))
    merged = RNACandidateSet.merge_all([s1, s2])
    assert [c.candidate_id for c in merged] == ["c1", "c2"]
    assert len(merged.unresolved) == 1

    # 2. Multi-path fusion payload yields distinct candidate_ids including path_id.
    fusion_payload = {
        "schema": "isovar.fusion_rna.v3",
        "event_id": "FUS1",
        "sample_id": "S1",
        "reference_name": "GRCh38",
        "status": "translated",
        "provenance": {"sample_id": "S1", "source": "L1"},
        "evidence": {
            "observations": [{"sample_id": "S1", "library_id": "L1", "fragment_id": "f1", "read_id": "r1", "mate_number": 1}],
            "support": {"reads": 1, "fragments": 1},
        },
        "paths": [
            {
                "path_id": "pathA",
                "sequence": "ATGGCTTAA",
                "junctions": [{"query_interval": [3, 3], "direct_support": {"reads": 1, "fragments": 1}}],
                "translations": [{
                    "translation_start": 0, "translation_end": 9, "complete_5prime": True,
                    "translation_observed": False, "amino_acids": "MA", "ends_with_stop_codon": True,
                }],
            },
            {
                "path_id": "pathB",
                "sequence": "ATGAAATAA",
                "junctions": [{"query_interval": [3, 3], "direct_support": {"reads": 1, "fragments": 1}}],
                "translations": [{
                    "translation_start": 0, "translation_end": 9, "complete_5prime": True,
                    "translation_observed": False, "amino_acids": "MK", "ends_with_stop_codon": True,
                }],
            },
        ],
    }
    fset = candidates_from_result(fusion_payload)
    assert [c.candidate_id for c in fset] == [
        "FUS1:pathA:translation:0",
        "FUS1:pathB:translation:0",
    ]

    # 3. Embedded library_counts with mismatched sample_id raises ValueError instead of silent drop.
    bad_lc_payload = dict(
        fusion_payload,
        library_counts=VariantLibraryCounts.from_dict(
            {
                "sample_id": "OTHER",
                "source": "L1",
                "reads": 100,
                "fragments": 100,
                "read_groups": [],
                "count_policy": {},
            }
        ).to_dict(),
    )
    with pytest.raises(ValueError, match="disagrees with result sample_id"):
        candidates_from_result(bad_lc_payload)

    # 4. validate_translation checks trailing bases after stop, allow_truncated in orfdata branch, start_codon, and N->ValueError.
    validate_translation("GTGGCCTAG", "MA", True, start=True, start_codon="GTG")
    validate_translation("GTGGCCTTTTAG", "MA", False, start=True, start_codon="GTG", allow_truncated=True)
    with pytest.raises(ValueError, match="length disagree"):
        validate_translation("GTGGCCTAGAAAAAA", "MA", True, start=True, start_codon="GTG")
    with pytest.raises(ValueError, match="start_codon"):
        validate_translation("ATGGCCTAG", "MA", True, start=True, start_codon="GTG")
    with pytest.raises(ValueError, match="Invalid nucleotide codon"):
        validate_translation("ATGNAA", "MX", False, start=True)
    with pytest.raises(ValueError, match="Ambiguous|Invalid nucleotide codon"):
        validate_translation("GTGNAA", "MX", False, start=True, start_codon="GTG")
