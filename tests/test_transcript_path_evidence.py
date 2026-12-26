"""Handoff tests for transcript-path evidence links across small variants, SVs, and fusions (#948)."""

from dataclasses import replace
from types import SimpleNamespace

from pyensembl import Genome as PyEnsemblGenome
import pytest
from varcode import (
    GermlineContext,
    MutantTranscript,
    StructuralVariant,
    Variant,
    VariantCollection,
    iter_transcript_outcomes,
)
from varcode.effects import GeneFusion
from varcode.genome import Genome as VarcodeGenome

from isovar import (
    ObservedTranscriptPath,
    RNACandidateSet,
    ScopedRNAObservation,
    TranscriptPathRecord,
    VariantNomination,
    assess_path_consequence_with_varcode,
    attach_transcript_paths,
    candidates_from_result,
    link_fusion_to_nominations,
    load_rna_candidates,
    make_scoped_observation,
    match_nominations_to_path,
    observed_path_from_varcode_product,
    observed_path_id,
    reconcile_observed_path_hypotheses,
    reconstruct_fusion,
    write_rna_candidates,
)
from tests.test_fusion import example as fusion_example


def _make_varcode_953_synthetic_genome(tmp_path):
    """Offline synthetic multi-gene genome matching openvax/varcode#953."""
    chr1 = ["C"] * 1200
    ex1_a = "ATG" + "GCT" * 9  # 30 bp: M + A*9
    int1_a = "GT" + "CCG" * 3 + "C" + "GT" + "A" * 54 + "AG"  # 70 bp
    ex2_a = "GAA" * 20  # 60 bp: E*20
    int2_a = "GT" + "A" * 66 + "AG"  # 70 bp
    ex3_a = "CTG" * 19 + "TAA"  # 60 bp: L*19 + *
    chr1[100:130] = list(ex1_a)
    chr1[130:200] = list(int1_a)
    chr1[200:260] = list(ex2_a)
    chr1[260:330] = list(int2_a)
    chr1[330:390] = list(ex3_a)
    seq1 = "".join(chr1)

    chr2 = ["C"] * 1200
    chr2[100:130] = list("ATG" + "TTT" * 9)
    chr2[130:200] = list("GT" + "A" * 66 + "AG")
    chr2[200:260] = list("GGT" * 20)
    chr2[260:330] = list("GT" + "A" * 66 + "AG")
    chr2[330:390] = list("AAA" * 19 + "TAA")
    seq2 = "".join(chr2)

    gtf_lines = []

    def add_gene(contig, gene_id, gene_name, tx_id, exons, cds_bounds):
        g_start = min(s for s, _ in exons)
        g_end = max(e for _, e in exons)
        attrs_gene = f'gene_id "{gene_id}"; gene_name "{gene_name}"; gene_biotype "protein_coding";'
        gtf_lines.append(f"{contig}\ttest\tgene\t{g_start}\t{g_end}\t.\t+\t.\t{attrs_gene}\n")
        attrs_tx = (
            f'{attrs_gene} transcript_id "{tx_id}"; transcript_name "{gene_name}-001"; '
            f'transcript_biotype "protein_coding";'
        )
        gtf_lines.append(f"{contig}\ttest\ttranscript\t{g_start}\t{g_end}\t.\t+\t.\t{attrs_tx}\n")
        for num, (s, e) in enumerate(exons, 1):
            ex_attr = f'{attrs_tx} exon_id "{tx_id}.e{num}"; exon_number "{num}";'
            gtf_lines.append(f"{contig}\ttest\texon\t{s}\t{e}\t.\t+\t.\t{ex_attr}\n")
            gtf_lines.append(f'{contig}\ttest\tCDS\t{s}\t{e}\t.\t+\t0\t{ex_attr} protein_id "P{tx_id}";\n')
        sc_s, sc_e, st_s, st_e = cds_bounds
        gtf_lines.append(f"{contig}\ttest\tstart_codon\t{sc_s}\t{sc_e}\t.\t+\t0\t{attrs_tx}\n")
        gtf_lines.append(f"{contig}\ttest\tstop_codon\t{st_s}\t{st_e}\t.\t+\t0\t{attrs_tx}\n")

    add_gene("1", "GA", "GENEA", "TXA", [(101, 130), (201, 260), (331, 390)], (101, 103, 388, 390))
    add_gene("2", "GB", "GENEB", "TXB", [(101, 130), (201, 260), (331, 390)], (101, 103, 388, 390))

    gtf_path = tmp_path / "synthetic.gtf"
    gtf_path.write_text("".join(gtf_lines))
    cdna_fasta = tmp_path / "cdna.fa"
    cdna_fasta.write_text(
        f">TXA\n{ex1_a + ex2_a + ex3_a}\n"
        f">TXB\n{('ATG' + 'TTT' * 9) + ('GGT' * 20) + ('AAA' * 19 + 'TAA')}\n"
    )
    prot_fasta = tmp_path / "prot.fa"
    prot_fasta.write_text(
        f">PTXA transcript:TXA\nM{'A'*9}{'E'*20}{'L'*19}\n"
        f">PTXB transcript:TXB\nM{'F'*9}{'G'*20}{'K'*19}\n"
    )
    genome_fasta = tmp_path / "genome.fa"
    genome_fasta.write_text(f">1\n{seq1}\n>2\n{seq2}\n")

    pyensembl_genome = PyEnsemblGenome(
        reference_name="SYNTH",
        annotation_name="synth",
        gtf_path_or_url=str(gtf_path),
        transcript_fasta_paths_or_urls=str(cdna_fasta),
        protein_fasta_paths_or_urls=str(prot_fasta),
        cache_directory_path=str(tmp_path),
    )
    pyensembl_genome.index()
    return VarcodeGenome(pyensembl_genome, fasta=str(genome_fasta))


def test_short_junction_ambiguity_resolves_with_extended_coverage_and_is_invariant():
    """Handoff test 1: indistinguishable short junction -> resolved by extension, order/dup invariant."""
    shared_prefix = "ATGGCTGCTAAACCTGA"  # 17 bp across donor + shared acceptor start
    shared_junction_flank = "GGGTCCCTT"  # 9 bp immediately after join
    tail_isoform_a = "ACGTACGTACGTTAA"
    tail_isoform_b = "TTGGCCAATTGGTAA"

    seq_a = shared_prefix + shared_junction_flank + tail_isoform_a
    seq_b = shared_prefix + shared_junction_flank + tail_isoform_b
    shared_len = len(shared_prefix + shared_junction_flank)  # 26 bp

    hyp_a = {
        "hypothesis_id": "dna_hyp_isoform_A",
        "sequence": seq_a,
        "transcript_ids": ["ENST_A"],
        "variant_description": "chr1:100_chr2:200_BND",
        "reconstruction_strategy": "junction_reconstruction",
        "effect_type": "GeneFusion",
    }
    hyp_b = {
        "hypothesis_id": "dna_hyp_isoform_B",
        "sequence": seq_b,
        "transcript_ids": ["ENST_B"],
        "variant_description": "chr1:100_chr2:200_BND",
        "reconstruction_strategy": "junction_reconstruction",
        "effect_type": "GeneFusion",
    }
    hyp_unexamined = {
        "hypothesis_id": "dna_hyp_budget_skipped",
        "sequence": None,
        "transcript_ids": ["ENST_C"],
        "unexamined": True,
    }

    # Case A: short read covers ONLY the shared junction interval (0..shared_len).
    short_blocks = (
        (0, len(shared_prefix), "chr1", 100, 100 + len(shared_prefix), "+"),
        (len(shared_prefix), shared_len, "chr2", 200, 200 + len(shared_junction_flank), "+"),
    )
    short_path = ObservedTranscriptPath(
        path_id=observed_path_id(seq_a[:shared_len], short_blocks, reference_name="GRCh38"),
        sequence=seq_a[:shared_len],
        blocks=short_blocks,
        observed_extent=(0, shared_len),
        uncovered_gaps=(),
        reference_completed=False,
        junctions=({"query_interval": [len(shared_prefix), len(shared_prefix)], "relation": "chimeric_join"},),
        reference_name="GRCh38",
        frame_status="unresolved",
    )
    short_obs = make_scoped_observation(
        sample_id="S1",
        source="short_rna.bam",
        library_id="lib1",
        path_id=short_path.path_id,
        support_kind="junction",
        scope="junction_window",
        measurement_unit="fragments",
        fragment_ids=[("S1", "lib1", "frag1"), ("S1", "lib1", "frag2")],
        covered_intervals=[(0, shared_len)],
    )
    rec_short = reconcile_observed_path_hypotheses(
        short_path,
        [hyp_a, hyp_b, hyp_unexamined],
        observations=[short_obs],
    )
    statuses_short = {h.hypothesis_id: h.status for h in rec_short.hypothesis_assessments}
    assert statuses_short == {
        "dna_hyp_isoform_A": "indistinguishable",
        "dna_hyp_isoform_B": "indistinguishable",
        "dna_hyp_budget_skipped": "unexamined",
    }
    # Initial DNA hypothesis details preserved alongside RNA assessment.
    by_id_short = {h.hypothesis_id: h for h in rec_short.hypothesis_assessments}
    assert by_id_short["dna_hyp_isoform_A"].initial_dna_hypothesis["effect_type"] == "GeneFusion"
    assert by_id_short["dna_hyp_isoform_B"].initial_dna_hypothesis["transcript_ids"] == ["ENST_B"]

    # No-coverage region stays explicit (0 fragments vs missing counts).
    zero_obs = make_scoped_observation(
        sample_id="S1",
        source="short_rna.bam",
        library_id="lib1",
        path_id=short_path.path_id,
        support_kind="assembled_sequence",
        scope="uncovered_locus",
        measurement_unit="fragments",
        reads=0,
        fragments=0,
        covered_intervals=[(0, shared_len)],
    )
    missing_obs = make_scoped_observation(
        sample_id="S1",
        source="short_rna.bam",
        library_id="lib1",
        path_id=short_path.path_id,
        support_kind="assembled_sequence",
        scope="external_counts_unavailable",
        measurement_unit="fragments",
        reads=None,
        fragments=None,
        covered_intervals=[(0, shared_len)],
    )
    assert zero_obs.reads == 0 and zero_obs.fragments == 0
    assert missing_obs.reads is None and missing_obs.fragments is None
    rec_no_cov = reconcile_observed_path_hypotheses(
        short_path,
        [hyp_a, hyp_b, hyp_unexamined],
        observations=[zero_obs],
    )
    assert {h.hypothesis_id: h.status for h in rec_no_cov.hypothesis_assessments} == {
        "dna_hyp_isoform_A": "no_coverage",
        "dna_hyp_isoform_B": "no_coverage",
        "dna_hyp_budget_skipped": "unexamined",
    }

    # Case B: extend coverage into isoform A's distinguishing downstream segment.
    ext_blocks = (
        (0, len(shared_prefix), "chr1", 100, 100 + len(shared_prefix), "+"),
        (len(shared_prefix), len(seq_a), "chr2", 200, 200 + len(shared_junction_flank) + len(tail_isoform_a), "+"),
    )
    ext_path = ObservedTranscriptPath(
        path_id=observed_path_id(seq_a, ext_blocks, reference_name="GRCh38"),
        sequence=seq_a,
        blocks=ext_blocks,
        observed_extent=(0, len(seq_a)),
        uncovered_gaps=(),
        reference_completed=False,
        junctions=({"query_interval": [len(shared_prefix), len(shared_prefix)], "relation": "chimeric_join"},),
        reference_name="GRCh38",
        frame_status="unresolved",
    )
    ext_obs = make_scoped_observation(
        sample_id="S1",
        source="long_rna.bam",
        library_id="lib1",
        path_id=ext_path.path_id,
        support_kind="assembled_sequence",
        scope="extended_assembled_path",
        measurement_unit="fragments",
        fragment_ids=[("S1", "lib1", "frag1"), ("S1", "lib1", "frag2")],
        covered_intervals=[(0, len(seq_a))],
    )
    rec_ext = reconcile_observed_path_hypotheses(
        ext_path,
        [hyp_a, hyp_b, hyp_unexamined],
        observations=[ext_obs],
    )
    assert {h.hypothesis_id: h.status for h in rec_ext.hypothesis_assessments} == {
        "dna_hyp_isoform_A": "supported",
        "dna_hyp_isoform_B": "contradicted",
        "dna_hyp_budget_skipped": "unexamined",
    }

    # Reordering hypotheses leaves statuses and support unchanged.
    rec_reordered = reconcile_observed_path_hypotheses(
        ext_path,
        [hyp_unexamined, hyp_b, hyp_a],
        observations=[ext_obs],
    )
    assert rec_reordered.to_dict() == rec_ext.to_dict()

    # Duplicating an alignment record (same fragment_ids or repeated observation) leaves support unchanged.
    dup_obs = make_scoped_observation(
        sample_id="S1",
        source="long_rna.bam",
        library_id="lib1",
        path_id=ext_path.path_id,
        support_kind="assembled_sequence",
        scope="extended_assembled_path",
        measurement_unit="fragments",
        fragment_ids=[
            ("S1", "lib1", "frag1"),
            ("S1", "lib1", "frag1"),  # duplicate alignment record
            ("S1", "lib1", "frag2"),
        ],
        covered_intervals=[(0, len(seq_a))],
    )
    assert dup_obs.observation_id == ext_obs.observation_id
    assert dup_obs.fragments == 2
    rec_dup = reconcile_observed_path_hypotheses(
        ext_path,
        [hyp_a, hyp_b, hyp_unexamined],
        observations=[ext_obs, dup_obs],
    )
    assert rec_dup.to_dict() == rec_ext.to_dict()
    assert rec_dup.hypothesis_assessments[0].covered_regions[0]["supporting_fragments"] == 2


def test_supplied_fusion_replay_without_dna_then_with_compatible_nomination(tmp_path):
    """Handoff test 2: fusion enters without DNA call, then replays with compatible VariantNomination."""
    from tests.genomes_for_testing import grch38

    fusion, refs, reads = fusion_example()
    fusion = replace(fusion, reference_name=grch38.reference_name)
    refs = tuple(replace(r, reference_name=grch38.reference_name) for r in refs)
    fusion_result = reconstruct_fusion(fusion, refs, reads)

    # First run: supplied RNA fusion with NO DNA nomination.
    cset_no_dna = candidates_from_result(fusion_result)
    assert len(cset_no_dna.transcript_paths) == 1
    rec_no_dna = TranscriptPathRecord.from_dict(cset_no_dna.transcript_paths[0])
    assert rec_no_dna.compatible_nominations == ()
    assert rec_no_dna.path.transcript_ids == ("donor.1", "acceptor.1")
    assert rec_no_dna.path.translation_observed is False
    obs_by_kind = {o.support_kind: o for o in rec_no_dna.observations}
    assert set(obs_by_kind) == {"junction", "assembled_sequence"}
    assert obs_by_kind["junction"].fragments == 2
    assert obs_by_kind["junction"].reads == 2
    assert obs_by_kind["junction"].sample_id == "sample"
    assert obs_by_kind["junction"].library_id == "library"
    assert obs_by_kind["junction"].source == "synthetic"
    assert obs_by_kind["assembled_sequence"].fragments == 2

    # Second run: add a compatible genomic BND nomination (donor d:112 keeps left -> acceptor a:204 keeps right).
    # In fusion_example(): donor block ends at interbase 112 (1-based pos 112 keeps left),
    # acceptor block starts at interbase 203 (1-based pos 204 keeps right).
    sv_exact = StructuralVariant(
        "d", 112, "BND", alt="N[a:204[", mate_contig="a", mate_start=204, genome=grch38,
        normalize_contig_names=False, convert_ucsc_contig_names=False,
    )
    sv_intronic = StructuralVariant(
        "d", 150, "BND", alt="N[a:180[", mate_contig="a", mate_start=180, genome=grch38,
        normalize_contig_names=False, convert_ucsc_contig_names=False,
    )
    sv_unrelated = StructuralVariant(
        "z", 500, "BND", alt="N[w:600[", mate_contig="w", mate_start=600, genome=grch38,
        normalize_contig_names=False, convert_ucsc_contig_names=False,
    )
    nom_exact = VariantNomination.from_variant(sv_exact, record_id="BND_EXACT")
    nom_intronic = VariantNomination.from_variant(sv_intronic, record_id="BND_INTRONIC")
    nom_unrelated = VariantNomination.from_variant(sv_unrelated, record_id="BND_OTHER")

    linked_records = link_fusion_to_nominations(
        fusion_result,
        nominations=[nom_exact, nom_intronic, nom_unrelated],
    )
    assert len(linked_records) == 1
    rec_with_dna = linked_records[0]
    assert rec_with_dna.path.path_id == rec_no_dna.path.path_id
    # Observation identity and counts are preserved identically (counted once).
    assert [o.to_dict() for o in rec_with_dna.observations] == [o.to_dict() for o in rec_no_dna.observations]
    noms_by_id = {n["record_id"]: n for n in rec_with_dna.compatible_nominations}
    assert set(noms_by_id) == {"BND_EXACT", "BND_INTRONIC"}
    assert noms_by_id["BND_EXACT"]["match_basis"] == "exact_breakpoint"
    assert noms_by_id["BND_EXACT"]["strategy"] == "junction_reconstruction"
    assert noms_by_id["BND_INTRONIC"]["match_basis"] == "spliced_breakpoint_compatible"

    # Merging DNA-less run + DNA-linked replay into one RNACandidateSet preserves observations ONCE
    # while carrying the new nomination links through save/load!
    cset_replayed = attach_transcript_paths(cset_no_dna, linked_records)
    assert len(cset_replayed.transcript_paths) == 1
    merged_rec = TranscriptPathRecord.from_dict(cset_replayed.transcript_paths[0])
    assert len(merged_rec.observations) == len(rec_no_dna.observations) == 2
    assert {o.support_kind: o.fragments for o in merged_rec.observations} == {
        "junction": 2,
        "assembled_sequence": 2,
    }
    assert {n["record_id"] for n in merged_rec.compatible_nominations} == {"BND_EXACT", "BND_INTRONIC"}

    out_path = tmp_path / "fusion_replayed.json"
    write_rna_candidates(cset_replayed, out_path)
    reloaded = load_rna_candidates(out_path)
    assert reloaded.to_dict() == cset_replayed.to_dict()

    # Frame-unresolved fusion (no references) still retains path + junction support for review
    # without claiming translation or full-length expression.
    unresolved_fusion = reconstruct_fusion(fusion, (), reads)
    cset_unres = candidates_from_result(unresolved_fusion)
    assert len(cset_unres.candidates) == 0
    assert len(cset_unres.transcript_paths) == 1
    unres_rec = TranscriptPathRecord.from_dict(cset_unres.transcript_paths[0])
    assert unres_rec.path.frame_status == "unresolved"
    assert unres_rec.path.translation_observed is False
    assert unres_rec.path.full_length_observed is False
    assert unres_rec.products == ()
    assert {o.support_kind: o.fragments for o in unres_rec.observations} == {
        "junction": 2,
        "assembled_sequence": 2,
    }


def test_local_substitution_skipped_exon_phased_fusion_and_unresolved_round_trip(tmp_path):
    """Handoff test 3: SNV, skipped exon, varcode#953 phased fusion, and frame-unresolved path."""
    genome = _make_varcode_953_synthetic_genome(tmp_path)
    tx_a = genome.transcript_by_id("TXA")
    tx_b = genome.transcript_by_id("TXB")

    # 1. Local substitution on TXA exon 2 (pos 202 A>C -> E10A)
    v_snv = Variant("1", 202, "A", "C", genome=genome)
    nom_snv = VariantNomination.from_variant(v_snv, record_id="SNV_EX2")
    snv_product = assess_path_consequence_with_varcode(
        tx_a,
        path_id="path:snv_ex2",
        variants=[v_snv],
    )
    assert snv_product.frame_status == "resolved"
    assert snv_product.altered_protein_intervals == ((10, 11),)
    assert snv_product.baseline_transcript_ids == ("TXA",)
    assert snv_product.translation_observed is False
    # Build observed path from the mutated TXA product and confirm local nomination links.
    from varcode import transcript_product

    mut_snv_prod = transcript_product(tx_a, variants=[v_snv])
    snv_path = observed_path_from_varcode_product(mut_snv_prod, path_id="path:snv_ex2")
    snv_obs = make_scoped_observation(
        sample_id="P1",
        source="tumor.bam",
        library_id="rna1",
        path_id=snv_path.path_id,
        support_kind="assembled_sequence",
        scope="local_variant_window",
        measurement_unit="fragments",
        fragment_ids=[("P1", "rna1", "f1"), ("P1", "rna1", "f2"), ("P1", "rna1", "f3")],
    )
    snv_record = reconcile_observed_path_hypotheses(
        snv_path,
        [{"hypothesis_id": "hyp_snv", "sequence": mut_snv_prod.cdna_sequence, "transcript_ids": ["TXA"]}],
        observations=[snv_obs],
        nominations=[nom_snv],
        products=[snv_product],
    )
    assert [n["record_id"] for n in snv_record.compatible_nominations] == ["SNV_EX2"]
    assert snv_record.compatible_nominations[0]["strategy"] == "local_assembly"
    assert snv_record.hypothesis_assessments[0].status == "supported"

    # 2. Skipped exon 2 on TXA: v_snv lies in skipped exon 2 -> recorded in skipped_variants.
    skip_product = assess_path_consequence_with_varcode(
        tx_a,
        path_id="path:skip_ex2",
        variants=[v_snv],
        skip_exons=[2],
    )
    assert skip_product.frame_status == "resolved"
    assert skip_product.altered_protein_intervals == ()
    assert str(v_snv) in skip_product.skipped_variants
    assert skip_product.unresolved_variants == ()
    skip_realized = transcript_product(tx_a, variants=[v_snv], skip_exons=[2])
    skip_path = observed_path_from_varcode_product(skip_realized, path_id="path:skip_ex2")
    assert len(skip_path.junctions) >= 1
    skip_obs = make_scoped_observation(
        sample_id="P1",
        source="tumor.bam",
        library_id="rna1",
        path_id=skip_path.path_id,
        support_kind="junction",
        scope="exon_skip_junction",
        measurement_unit="fragments",
        fragment_ids=[("P1", "rna1", "skip_f1")],
    )
    skip_record = reconcile_observed_path_hypotheses(
        skip_path,
        [
            {"hypothesis_id": "hyp_skip_ex2", "sequence": skip_realized.cdna_sequence, "transcript_ids": ["TXA"]},
            {"hypothesis_id": "hyp_full_txa", "sequence": tx_a.sequence, "transcript_ids": ["TXA"]},
        ],
        observations=[skip_obs],
        products=[skip_product],
    )
    assert {h.hypothesis_id: h.status for h in skip_record.hypothesis_assessments} == {
        "hyp_skip_ex2": "supported",
        "hyp_full_txa": "contradicted",
    }

    # 3. Phased fusion from openvax/varcode#953:
    #    BND chr1:150 -> chr2:150 + cis germline SNP (chr1:108 C>T) + cis 3' somatic SNV (chr2:347 A>G).
    sv_ab = StructuralVariant(
        "1", 150, "BND", alt="N[2:150[", mate_contig="2", mate_start=150, genome=genome,
    )
    g_5p = Variant("1", 108, "C", "T", genome=genome)
    s_3p = Variant("2", 347, "A", "G", genome=genome)
    phaser_cis = SimpleNamespace(in_cis=lambda v1, v2, transcript=None: True, phase_source="long_read")
    effects = VariantCollection([sv_ab, s_3p]).effects(
        germline=GermlineContext.from_variants([g_5p]),
        phase_resolver=phaser_cis,
    )
    joint = next(
        e for e in effects
        if isinstance(e, GeneFusion) and len(getattr(e, "variants", ())) == 2
    )
    (outcome, _), = iter_transcript_outcomes(joint)
    fusion_path = observed_path_from_varcode_product(
        outcome.mutant,
        path_id="path:phased_fusion_ab",
        transcript_ids=(tx_a.id, tx_b.id),
        phase=tuple((str(v), st) for v, st in outcome.hypothesis.phase),
    )
    fusion_product = assess_path_consequence_with_varcode(
        outcome,
        path_id=fusion_path.path_id,
    )
    expected_prot = "M" + "A" + "V" + "A" * 7 + "G" * 20 + "K" * 5 + "R" + "K" * 13
    assert fusion_product.frame_status == "resolved"
    assert fusion_product.amino_acids == expected_prot
    assert fusion_product.altered_protein_intervals == ((10, 10), (35, 36))
    assert set(fusion_product.baseline_transcript_ids) == {"TXA", "TXB"}

    nom_sv = VariantNomination.from_variant(sv_ab, record_id="SV_AB")
    nom_s3p = VariantNomination.from_variant(s_3p, record_id="SNV_3P")
    fusion_junction_obs = make_scoped_observation(
        sample_id="P1",
        source="tumor.bam",
        library_id="rna1",
        path_id=fusion_path.path_id,
        support_kind="junction",
        scope="fusion_junction",
        measurement_unit="fragments",
        fragment_ids=[("P1", "rna1", "fus_f1"), ("P1", "rna1", "fus_f2")],
    )
    fusion_seq_obs = make_scoped_observation(
        sample_id="P1",
        source="tumor.bam",
        library_id="rna1",
        path_id=fusion_path.path_id,
        support_kind="assembled_sequence",
        scope="full_fusion_path",
        measurement_unit="fragments",
        fragment_ids=[("P1", "rna1", "fus_f1"), ("P1", "rna1", "fus_f2"), ("P1", "rna1", "fus_f3")],
    )
    fusion_record = reconcile_observed_path_hypotheses(
        fusion_path,
        [outcome],
        observations=[fusion_junction_obs, fusion_seq_obs],
        nominations=[nom_sv, nom_s3p],
        products=[fusion_product],
    )
    matched_ids = {n["record_id"]: n for n in fusion_record.compatible_nominations}
    assert set(matched_ids) == {"SV_AB", "SNV_3P"}
    assert matched_ids["SV_AB"]["match_basis"] == "spliced_breakpoint_compatible"
    assert matched_ids["SV_AB"]["strategy"] == "junction_reconstruction"
    assert matched_ids["SNV_3P"]["match_basis"] == "local_allele_overlap"
    assert matched_ids["SNV_3P"]["strategy"] == "local_assembly"
    assert fusion_record.hypothesis_assessments[0].status == "supported"

    # 4. Frame-unresolved partial path stays available for review with explicit uncovered/reference flags.
    partial_model = MutantTranscript.from_sequence(
        tx_a.sequence[:30],
        reference_transcript=tx_a,
        evidence={"partial_sequence": True},
    )
    unres_product = assess_path_consequence_with_varcode(
        partial_model,
        path_id="path:partial_unresolved",
        variants=[v_snv],
    )
    assert unres_product.frame_status == "unresolved"
    assert unres_product.amino_acids is None
    assert str(v_snv) in unres_product.unresolved_variants
    unres_path = ObservedTranscriptPath(
        path_id="path:partial_unresolved",
        sequence=tx_a.sequence[:30],
        blocks=((0, 30, "1", 100, 130, "+"),),
        observed_extent=(0, 24),
        uncovered_gaps=((24, 30),),
        reference_completed=True,
        transcript_ids=("TXA",),
        reference_name="SYNTH",
        frame_status="unresolved",
    )
    assert unres_path.uncovered_gaps == ((24, 30),)
    assert unres_path.reference_completed is True
    unres_record = TranscriptPathRecord(
        path=unres_path,
        observations=(
            make_scoped_observation(
                sample_id="P1",
                source="tumor.bam",
                library_id="rna1",
                path_id=unres_path.path_id,
                support_kind="assembled_sequence",
                scope="partial_5prime_fragment",
                measurement_unit="fragments",
                fragment_ids=[("P1", "rna1", "part_f1")],
                covered_intervals=[(0, 24)],
            ),
        ),
        products=(unres_product,),
    )

    # Carry all 4 records in one RNACandidateSet and verify before/after save equality!
    cset = attach_transcript_paths(
        RNACandidateSet(
            candidates=(),
            sample_id="P1",
            source="tumor.bam",
            reference_name="SYNTH",
            unresolved=({"kind": "variant", "path_id": unres_path.path_id, "reason": "unresolved_frame"},),
        ),
        [snv_record, skip_record, fusion_record, unres_record],
    )
    assert len(cset.transcript_paths) == 4

    saved_path = tmp_path / "linked_paths.json"
    write_rna_candidates(cset, saved_path)
    loaded = load_rna_candidates(saved_path)
    assert loaded.to_dict() == cset.to_dict()

    loaded_by_id = {
        rec["path"]["path_id"]: TranscriptPathRecord.from_dict(rec)
        for rec in loaded.transcript_paths
    }
    assert loaded_by_id["path:snv_ex2"].products[0].altered_protein_intervals == ((10, 11),)
    assert loaded_by_id["path:skip_ex2"].products[0].skipped_variants == (str(v_snv),)
    assert loaded_by_id["path:phased_fusion_ab"].products[0].altered_protein_intervals == ((10, 10), (35, 36))
    assert loaded_by_id["path:phased_fusion_ab"].path.phase == fusion_path.phase
    assert loaded_by_id["path:partial_unresolved"].products[0].frame_status == "unresolved"
    assert loaded_by_id["path:partial_unresolved"].products[0].amino_acids is None
    assert loaded_by_id["path:partial_unresolved"].path.uncovered_gaps == ((24, 30),)
    assert loaded_by_id["path:partial_unresolved"].path.reference_completed is True


def test_validation_rejects_invalid_observations_and_mismatched_fusion_scope():
    with pytest.raises(ValueError, match="disagree"):
        ScopedRNAObservation(
            observation_id="obs:1",
            sample_id="S1",
            source="rna.bam",
            reads=1,
            fragments=2,
        )
    from tests.genomes_for_testing import grch38

    fusion, refs, reads = fusion_example()
    fusion = replace(fusion, reference_name=grch38.reference_name)
    refs = tuple(replace(r, reference_name=grch38.reference_name) for r in refs)
    fusion_result = reconstruct_fusion(fusion, refs, reads)
    with pytest.raises(ValueError, match="sample_id"):
        link_fusion_to_nominations(fusion_result, sample_id="other_sample")
    with pytest.raises(ValueError, match="source"):
        link_fusion_to_nominations(fusion_result, source="other_source")
    # Confirm match_nominations_to_path returns empty tuple for non-matching strand.
    obs_path = link_fusion_to_nominations(fusion_result)[0].path
    wrong_strand = StructuralVariant(
        "d", 112, "BND", alt="]a:204]N", mate_contig="a", mate_start=204, genome=grch38,
        normalize_contig_names=False, convert_ucsc_contig_names=False,
    )
    assert match_nominations_to_path(obs_path, [VariantNomination.from_variant(wrong_strand)]) == ()
    # Confirm replace() + empty observations preserve explicit 0 vs None.
    no_reads_fusion = reconstruct_fusion(fusion, refs, ())
    no_reads_rec = link_fusion_to_nominations(no_reads_fusion)[0]
    assert {o.support_kind: o.fragments for o in no_reads_rec.observations} == {
        "junction": 0,
        "assembled_sequence": 0,
    }
    assert replace(obs_path, frame_status="ambiguous").frame_status == "ambiguous"


def test_match_nominations_to_path_handles_mnv_del_ins_and_minus_strand():
    """Regression for #983: accurate WT vs ALT matching for MNV, DEL, INS, and DELINS."""
    from varcode import Variant
    from tests.genomes_for_testing import grch38

    # 1-based genomic coords 100..109 (0-based 99..108): ref sequence "ACGTACGTAC"
    wt_seq = "ACGTACGTAC"
    wt_plus = ObservedTranscriptPath(
        path_id="wt_plus",
        reference_name=grch38.reference_name,
        sequence=wt_seq,
        blocks=((0, 10, "1", 99, 109, "+"),),
    )
    # MNV at 1-based 102..103 (0-based 101..102): GT -> CA
    mnv = VariantNomination.from_variant(Variant("1", 102, "GT", "CA", genome=grch38))
    mnv_path = ObservedTranscriptPath(
        path_id="mnv_plus",
        reference_name=grch38.reference_name,
        sequence="ACCA" + "ACGTAC",
        blocks=((0, 10, "1", 99, 109, "+"),),
    )
    assert len(match_nominations_to_path(mnv_path, [mnv])) == 1
    assert match_nominations_to_path(wt_plus, [mnv]) == ()

    # Deletion of 1-based 102..103 (0-based 101..102, "GT"):
    deletion = VariantNomination.from_variant(Variant("1", 101, "CGT", "C", genome=grch38))
    del_path = ObservedTranscriptPath(
        path_id="del_plus",
        reference_name=grch38.reference_name,
        sequence="AC" + "ACGTAC",
        blocks=((0, 2, "1", 99, 101, "+"), (2, 8, "1", 103, 109, "+")),
    )
    assert len(match_nominations_to_path(del_path, [deletion])) == 1
    assert match_nominations_to_path(wt_plus, [deletion]) == ()

    # Insertion after 1-based 101 (between 0-based 100 and 101): insert "TTT"
    insertion = VariantNomination.from_variant(Variant("1", 101, "C", "CTTT", genome=grch38))
    ins_path = ObservedTranscriptPath(
        path_id="ins_plus",
        reference_name=grch38.reference_name,
        sequence="AC" + "TTT" + "GTACGTAC",
        blocks=((0, 2, "1", 99, 101, "+"), (5, 13, "1", 101, 109, "+")),
    )
    assert len(match_nominations_to_path(ins_path, [insertion])) == 1
    assert match_nominations_to_path(wt_plus, [insertion]) == ()

    # Minus strand MNV & deletion: reverse complement of "ACGTACGTAC" is "GTACGTACGT"
    wt_minus = ObservedTranscriptPath(
        path_id="wt_minus",
        reference_name=grch38.reference_name,
        sequence="GTACGTACGT",
        blocks=((0, 10, "1", 99, 109, "-"),),
    )
    # On '-' strand, 0-based 102, 101 are indices 6, 7; rc("CA") == "TG"
    mnv_minus = ObservedTranscriptPath(
        path_id="mnv_minus",
        reference_name=grch38.reference_name,
        sequence="GTACGT" + "TG" + "GT",
        blocks=((0, 10, "1", 99, 109, "-"),),
    )
    assert len(match_nominations_to_path(mnv_minus, [mnv])) == 1
    assert match_nominations_to_path(wt_minus, [mnv]) == ()

    # Minus strand deletion of 0-based 101..102: keeps [103..109) then [99..101)
    del_minus = ObservedTranscriptPath(
        path_id="del_minus",
        reference_name=grch38.reference_name,
        sequence="GTACGT" + "GT",
        blocks=((0, 6, "1", 103, 109, "-"), (6, 8, "1", 99, 101, "-")),
    )
    assert len(match_nominations_to_path(del_minus, [deletion])) == 1
    assert match_nominations_to_path(wt_minus, [deletion]) == ()
