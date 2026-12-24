# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for cis-germline effect matching (#758) and cis-phased MNVs (#759).

Each case uses real GRCh38 coordinates uncovered in the COLO829 / HCC1395 proteome audit:
- PRC1 (COLO829): somatic p.G507E in cis with germline p.Y511C (#758).
- PTBP3 (COLO829): adjacent dinucleotide MNV CCT>TTT (p.P43F, not p.P43L or p.P43S) (#759).
- KATNA1 (COLO829): adjacent dinucleotide MNV CCA>TTA (p.P241L, not ghost p.P241S) (#759).
- FKTN (HCC1395): same-codon 2-bp-apart MNV GAT>AAA (p.D225K, not p.D225N or p.D225E) (#759).
"""

import pysam
from varcode import GermlineContext, Variant

from isovar import (
    IsovarReadPhasing,
    export_patient_background_pairs,
    run_isovar,
)
from isovar.dna import reverse_complement_dna
from isovar.effect_prediction import (
    effect_protein_comparisons,
    predicted_effects_for_variant,
    top_varcode_effect,
)
from tests.genomes_for_testing import grch38


def _transcript_spliced_read_segments(transcript, variants, *, flank_exons=1):
    """Build (contig, ref_start_0based, cigar, genomic_query_seq) spanning the exons around ``variants``.

    Applies every SNV in ``variants`` directly to the transcript's spliced cDNA so
    plus- and minus-strand transcripts both emit exact forward-strand BAM records.
    """
    positions = sorted(v.start for v in variants)
    exons = sorted(transcript.exons, key=lambda e: e.start)
    hit_indices = [
        i for i, exon in enumerate(exons)
        if any(exon.start <= p <= exon.end for p in positions)
    ]
    lo = max(0, min(hit_indices) - flank_exons)
    hi = min(len(exons) - 1, max(hit_indices) + flank_exons)
    selected = exons[lo:hi + 1]

    # Map transcript cDNA bases onto genomic coordinates (1-based).
    cdna = list(transcript.sequence)
    for variant in variants:
        assert len(variant.ref) == 1 and len(variant.alt) == 1
        offset = transcript.spliced_offset(variant.start)
        expected_ref = (
            variant.ref if transcript.strand == "+"
            else reverse_complement_dna(variant.ref)
        )
        assert cdna[offset] == expected_ref, (
            f"Reference mismatch at {variant}: expected {expected_ref}, got {cdna[offset]}"
        )
        cdna[offset] = (
            variant.alt if transcript.strand == "+"
            else reverse_complement_dna(variant.alt)
        )
    mutated_cdna = "".join(cdna)

    cigar_parts = []
    seq_parts = []
    prev_end = None
    for exon in selected:
        if prev_end is not None:
            intron_len = exon.start - prev_end - 1
            if intron_len > 0:
                cigar_parts.append(f"{intron_len}N")
        if transcript.strand == "+":
            s0 = transcript.spliced_offset(exon.start)
            s1 = transcript.spliced_offset(exon.end) + 1
            exon_genomic_seq = mutated_cdna[s0:s1]
        else:
            s0 = transcript.spliced_offset(exon.end)
            s1 = transcript.spliced_offset(exon.start) + 1
            exon_genomic_seq = reverse_complement_dna(mutated_cdna[s0:s1])
        cigar_parts.append(f"{len(exon_genomic_seq)}M")
        seq_parts.append(exon_genomic_seq)
        prev_end = exon.end

    return (
        transcript.contig,
        selected[0].start - 1,
        "".join(cigar_parts),
        "".join(seq_parts),
    )


def _write_synthetic_bam_reads(path, contig, read_specs, *, contig_len=250_000_000):
    """Write ``read_specs`` = iterable of ``(name, ref_start, cigar, sequence)`` to a sorted indexed BAM."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": contig_len}]}
    )
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for name, ref_start, cigar, sequence in read_specs:
            rec = pysam.AlignedSegment(header)
            rec.query_name = name
            rec.reference_id = header.get_tid(contig)
            rec.reference_start = ref_start
            rec.cigarstring = cigar
            rec.flag = 0
            rec.query_sequence = sequence
            rec.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
            rec.mapping_quality = 60
            out.write(rec)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _write_synthetic_bam(path, contig, ref_start, cigar, sequence, *, num_reads=6, contig_len=250_000_000):
    specs = [(f"read_{i}", ref_start, cigar, sequence) for i in range(num_reads)]
    return _write_synthetic_bam_reads(path, contig, specs, contig_len=contig_len)


def test_top_varcode_effect_forwards_germline_context_prc1():
    """#758: predicted_effects_for_variant and top_varcode_effect forward GermlineContext."""
    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    gc = GermlineContext.from_variants([v_germ])
    tid = "ENST00000394249"

    eff_without = top_varcode_effect(v_som, transcript_id_whitelist={tid})
    eff_with = top_varcode_effect(v_som, transcript_id_whitelist={tid}, germline=gc)
    eff_fallback = top_varcode_effect(v_som, transcript_id_whitelist={"ENST_DOES_NOT_EXIST"}, germline=gc)

    muts_without = [mut for _, _, mut in effect_protein_comparisons(eff_without) if mut]
    muts_with = [mut for _, _, mut in effect_protein_comparisons(eff_with) if mut]
    muts_fallback = [mut for _, _, mut in effect_protein_comparisons(eff_fallback) if mut]

    assert len(muts_without) == 1
    assert "IRPIFEGTVYHSPV" in muts_without[0]
    assert "IRPIFEGTVCHSPV" not in muts_without[0]

    assert any("IRPIFEGTVYHSPV" in m for m in muts_with)
    assert any("IRPIFEGTVCHSPV" in m for m in muts_with)
    assert any("IRPIFEGTVCHSPV" in m for m in muts_fallback)

    # Also verify predicted_effects_for_variant accepts germline directly.
    effects = predicted_effects_for_variant(v_som, transcript_id_whitelist={tid}, germline=gc)
    assert len(effects) == 1
    assert any("IRPIFEGTVCHSPV" in m for _, _, m in effect_protein_comparisons(effects[0]) if m)


def test_predicted_effects_omits_germline_kwarg_when_none():
    """Backward compatibility: germline=None must not pass a germline kwarg to variant.effects."""
    seen_kwargs = []

    class _StubCollection(list):
        def clone_with_new_elements(self, elems):
            return _StubCollection(elems)

    class _StubVariant:
        def effects(self, **kwargs):
            seen_kwargs.append(kwargs)
            return _StubCollection()

    predicted_effects_for_variant(_StubVariant())
    assert seen_kwargs == [{"raise_on_error": False}]


def test_run_isovar_matches_cis_germline_predicted_effect_prc1(tmp_path):
    """#758: run_isovar(germline_variants=...) passes GermlineContext to top_varcode_effect."""
    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_som, v_germ], flank_exons=0)
    bam_path = _write_synthetic_bam(tmp_path / "prc1.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        without_germline, = run_isovar([v_som], bam, transcript_id_whitelist={tid})
    with pysam.AlignmentFile(str(bam_path)) as bam:
        with_germline, = run_isovar(
            [v_som], bam, transcript_id_whitelist={tid}, germline_variants=[v_germ]
        )

    # Both runs assemble the true cis-phased peptide from RNA reads (G507E + Y511C).
    assert "IRPIFEGTVCHSPV" in without_germline.top_protein_sequence.amino_acids
    assert "IRPIFEGTVCHSPV" in with_germline.top_protein_sequence.amino_acids

    # Without germline_variants, Y511C is unexplained and mismatches the reference-only prediction.
    assert without_germline.num_unexplained_edits_in_top_protein_sequence == 1
    assert without_germline.germline_variants_in_top_protein_sequence == set()
    assert without_germline.protein_sequence_matches_predicted_mutation_effect is False
    assert without_germline.num_amino_acid_mismatches_from_predicted_effect == 1

    # With germline_variants, Y511C is attributed, RNA read phasing collapses cis/trans
    # ambiguity to the single proven cis outcome (#760), and trimmed sequences agree.
    assert with_germline.germline_variants_in_top_protein_sequence == {v_germ}
    assert with_germline.num_unexplained_edits_in_top_protein_sequence == 0
    assert with_germline.protein_sequence_matches_predicted_mutation_effect is True
    assert with_germline.num_amino_acid_mismatches_from_predicted_effect == 0
    assert len(list(effect_protein_comparisons(with_germline.predicted_effect))) == 1
    assert with_germline.trimmed_predicted_mutant_protein_sequence is not None
    assert "IRPIFEGTVCHSPV" in with_germline.trimmed_predicted_mutant_protein_sequence
    assert with_germline.trimmed_reference_protein_sequence is not None
    assert "IRPIFGGTVCHSPV" in with_germline.trimmed_reference_protein_sequence

    # Patient background pair keeps cis-germline C511 in baseline while reverting only somatic G507E.
    payload = export_patient_background_pairs([with_germline], sample_id="COLO829", source="RNA")
    pair, = payload["events"][0]["pairs"]
    assert pair["state"] == "paired"
    assert "IRPIFEGTVCHSPV" in pair["mutant"]["protein_sequence"]
    assert "IRPIFGGTVCHSPV" in pair["baseline"]["protein_sequence"]


def test_ptbp3_dinucleotide_mnv_translates_phased_pro_to_phe(tmp_path):
    """#759: PTBP3 cis dinucleotide MNV CCT>TTT translates Pro->Phe, not single-SNV Leu/Ser."""
    v_p43l = Variant("9", 112297849, "G", "A", genome=grch38)  # CCT -> CTT (p.P43L)
    v_p43s = Variant("9", 112297850, "G", "A", genome=grch38)  # CCT -> TCT (p.P43S)
    tid = "ENST00000458258"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_p43l, v_p43s], flank_exons=1)
    bam_path = _write_synthetic_bam(tmp_path / "ptbp3.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_p43l, v_p43s], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    for focal, partner in [(v_p43l, v_p43s), (v_p43s, v_p43l)]:
        res = by_var[focal]
        aa = res.top_protein_sequence.amino_acids
        # True phased codon is TTT (Phe), NOT CTT (Leu) or TCT (Ser).
        assert "NSSTFSTANG" in aa
        assert "NSSTLSTANG" not in aa
        assert "NSSTSSTANG" not in aa
        assert res.co_somatic_variants_in_top_protein_sequence == {partner}
        assert res.num_unexplained_edits_in_top_protein_sequence == 0
        # #760: Varcode phase_resolver merges the cis MNV into p.P43F on both results.
        assert res.predicted_effect.short_description == "p.P43F"
        assert set(res.predicted_effect.variants) == {v_p43l, v_p43s}
        assert res.protein_sequence_matches_predicted_mutation_effect is True
        assert res.num_amino_acid_mismatches_from_predicted_effect == 0

    assert IsovarReadPhasing(results).in_cis(v_p43l, v_p43s) is True

    # Reverting the full somatic haplotype restores wildtype Pro (CCT); focal-only reverts one base.
    haplotype_payload = export_patient_background_pairs(
        [by_var[v_p43l]], sample_id="COLO829", source="RNA", baseline="supplied_somatic_haplotype"
    )
    haplotype_pair, = haplotype_payload["events"][0]["pairs"]
    assert "NSSTFSTANG" in haplotype_pair["mutant"]["protein_sequence"]
    assert "NSSTPSTANG" in haplotype_pair["baseline"]["protein_sequence"]
    assert {e["origin"] for e in haplotype_pair["removed_edits"]} == {
        "nominated_variant", "co_somatic_variant"
    }

    focal_payload = export_patient_background_pairs(
        [by_var[v_p43l]], sample_id="COLO829", source="RNA", baseline="focal"
    )
    focal_pair, = focal_payload["events"][0]["pairs"]
    assert "NSSTSSTANG" in focal_pair["baseline"]["protein_sequence"]


def test_katna1_dinucleotide_mnv_avoids_ghost_p241s_peptide(tmp_path):
    """#759: KATNA1 cis dinucleotide MNV CCA>TTA translates p.P241L, never ghost p.P241S."""
    v_p241l = Variant("6", 149603275, "G", "A", genome=grch38)  # CCA -> CTA (p.P241L)
    v_p241s = Variant("6", 149603276, "G", "A", genome=grch38)  # CCA -> TCA (p.P241S)
    tid = "ENST00000367411"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_p241l, v_p241s], flank_exons=1)
    bam_path = _write_synthetic_bam(tmp_path / "katna1.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_p241l, v_p241s], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    # Even for the v_p241s record (isolated DNA prediction p.P241S), both RNA assembly
    # and the phase-resolved Varcode effect (#760) report Leu (TTA = p.P241L).
    res_s = by_var[v_p241s]
    assert res_s.predicted_effect.short_description == "p.P241L"
    assert set(res_s.predicted_effect.variants) == {v_p241l, v_p241s}
    assert res_s.protein_sequence_matches_predicted_mutation_effect is True
    assert res_s.num_amino_acid_mismatches_from_predicted_effect == 0
    assert "RLWKGV" in res_s.top_protein_sequence.amino_acids
    assert "RSWKGV" not in res_s.top_protein_sequence.amino_acids
    assert res_s.co_somatic_variants_in_top_protein_sequence == {v_p241l}
    assert res_s.num_unexplained_edits_in_top_protein_sequence == 0
    assert IsovarReadPhasing(results).in_cis(v_p241l, v_p241s) is True

    haplotype_payload = export_patient_background_pairs(
        [res_s], sample_id="COLO829", source="RNA", baseline="supplied_somatic_haplotype"
    )
    pair, = haplotype_payload["events"][0]["pairs"]
    assert "RLWKGV" in pair["mutant"]["protein_sequence"]
    assert "RPWKGV" in pair["baseline"]["protein_sequence"]


def test_fktn_same_codon_split_mnv_translates_phased_asp_to_lys(tmp_path):
    """#759: FKTN same-codon split MNV GAT>AAA translates Asp->Lys, not single-SNV Asn/Glu."""
    v_d225n = Variant("9", 105607844, "G", "A", genome=grch38)  # GAT -> AAT (p.D225N)
    v_d225e = Variant("9", 105607846, "T", "A", genome=grch38)  # GAT -> GAA (p.D225E)
    tid = "ENST00000223528"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_d225n, v_d225e], flank_exons=0)
    bam_path = _write_synthetic_bam(tmp_path / "fktn.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_d225n, v_d225e], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    for focal, partner in [(v_d225n, v_d225e), (v_d225e, v_d225n)]:
        res = by_var[focal]
        aa = res.top_protein_sequence.amino_acids
        # True phased codon is AAA (Lys), NOT AAT (Asn) or GAA (Glu).
        assert "VTVKGL" in aa
        assert "VTVNGL" not in aa
        assert "VTVEGL" not in aa
        assert res.co_somatic_variants_in_top_protein_sequence == {partner}
        assert res.num_unexplained_edits_in_top_protein_sequence == 0
        # #760: Varcode phase_resolver merges the same-codon split MNV into p.D225K.
        assert res.predicted_effect.short_description == "p.D225K"
        assert set(res.predicted_effect.variants) == {v_d225n, v_d225e}
        assert res.protein_sequence_matches_predicted_mutation_effect is True
        assert res.num_amino_acid_mismatches_from_predicted_effect == 0

    assert IsovarReadPhasing(results).in_cis(v_d225n, v_d225e) is True

    haplotype_payload = export_patient_background_pairs(
        [by_var[v_d225n]], sample_id="HCC1395", source="RNA", baseline="supplied_somatic_haplotype"
    )
    pair, = haplotype_payload["events"][0]["pairs"]
    assert "VTVKGL" in pair["mutant"]["protein_sequence"]
    assert "VTVDGL" in pair["baseline"]["protein_sequence"]


def test_prc1_multi_codon_cis_somatic_haplotype_aligns_both_variants(tmp_path):
    """#760: multi-codon cis somatic pairs align cleanly for both upstream and downstream variants."""
    v_g507e = Variant("15", 90970456, "C", "T", genome=grch38)
    v_y511c = Variant("15", 90970444, "T", "C", genome=grch38)
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_g507e, v_y511c], flank_exons=0)
    bam_path = _write_synthetic_bam(tmp_path / "prc1_two_somatic.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_g507e, v_y511c], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    for v in (v_g507e, v_y511c):
        res = by_var[v]
        assert res.predicted_effect.short_description == "p.GGTVY507EGTVC"
        assert set(res.predicted_effect.variants) == {v_g507e, v_y511c}
        assert res.protein_sequence_matches_predicted_mutation_effect is True
        assert res.num_amino_acid_mismatches_from_predicted_effect == 0


def test_ptbp3_trans_snvs_stay_separate_predicted_effects(tmp_path):
    """#760: adjacent SNVs on separate haplotypes (trans) must NOT be merged into an MNV."""
    v_p43l = Variant("9", 112297849, "G", "A", genome=grch38)
    v_p43s = Variant("9", 112297850, "G", "A", genome=grch38)
    tid = "ENST00000458258"
    tx = grch38.transcript_by_id(tid)

    contig, start1, cigar1, seq1 = _transcript_spliced_read_segments(tx, [v_p43l], flank_exons=1)
    _, start2, cigar2, seq2 = _transcript_spliced_read_segments(tx, [v_p43s], flank_exons=1)
    read_specs = (
        [(f"hap1_{i}", start1, cigar1, seq1) for i in range(4)]
        + [(f"hap2_{i}", start2, cigar2, seq2) for i in range(4)]
    )
    bam_path = _write_synthetic_bam_reads(tmp_path / "ptbp3_trans.bam", contig, read_specs)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_p43l, v_p43s], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    assert IsovarReadPhasing(results).in_cis(v_p43l, v_p43s) is False
    assert by_var[v_p43l].predicted_effect.short_description == "p.P43L"
    assert by_var[v_p43s].predicted_effect.short_description == "p.P43S"
    assert by_var[v_p43l].protein_sequence_matches_predicted_mutation_effect is True
    assert by_var[v_p43s].protein_sequence_matches_predicted_mutation_effect is True


def test_cis_frameshift_rescue_replaces_unphased_frameshift_effects(tmp_path):
    """#760: a cis 1-bp deletion + 1-bp insertion restores frame and resolves to ComplexSubstitution."""
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    exon = next(e for e in tx.exons if e.start <= 90970456 <= e.end)

    # Minus strand: 90970460 is upstream of 90970450 in coding order.
    ref_del = reverse_complement_dna(tx.sequence[tx.spliced_offset(90970460)])
    ref_ins = reverse_complement_dna(tx.sequence[tx.spliced_offset(90970450)])
    v_del = Variant("15", 90970460, ref_del, "", genome=grch38)
    v_ins = Variant("15", 90970450, ref_ins, ref_ins + "A", genome=grch38)

    # Build forward-strand exon sequence carrying BOTH indels in cis.
    s0 = tx.spliced_offset(exon.end)
    s1 = tx.spliced_offset(exon.start) + 1
    exon_ref = reverse_complement_dna(tx.sequence[s0:s1])
    i_ins = 90970450 - exon.start
    i_del = 90970460 - exon.start
    mut_seq = (
        exon_ref[:i_ins + 1]
        + "A"
        + exon_ref[i_ins + 1:i_del]
        + exon_ref[i_del + 1:]
    )
    cigar = f"{i_ins + 1}M1I{i_del - (i_ins + 1)}M1D{len(exon_ref) - (i_del + 1)}M"
    bam_path = _write_synthetic_bam(
        tmp_path / "prc1_fs_rescue.bam", tx.contig, exon.start - 1, cigar, mut_seq
    )

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_del, v_ins], bam, transcript_id_whitelist={tid})
    by_var = {r.variant: r for r in results}

    assert IsovarReadPhasing(results).in_cis(v_del, v_ins) is True
    for v in (v_del, v_ins):
        res = by_var[v]
        assert res.predicted_effect.short_description == "p.FGGT506LEGS"
        assert set(res.predicted_effect.variants) == {v_del, v_ins}
        assert res.protein_sequence_matches_predicted_mutation_effect is True
        assert res.num_amino_acid_mismatches_from_predicted_effect == 0


def test_run_isovar_preserves_homozygous_germline_vcf_metadata(tmp_path):
    """#766: run_isovar(germline_variants=vcf_or_vc) preserves GT=1/1 homozygous metadata.

    With 4 homozygous (1/1) germline SNPs on PRC1 (ENST00000394249), stripping
    VariantCollection.metadata forces 2^4 = 16 > 8 phase hypotheses and collapses
    p.G507E into Unresolved(mechanism='hypothesis_limit'). Preserving metadata keeps
    all 4 homozygous and yields a single resolved p.G507E outcome.
    """
    from varcode import load_vcf

    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    # Four distant intronic/exonic homozygous 1/1 germline SNPs on PRC1 (outside the focal read).
    exons_sorted = sorted(tx.exons, key=lambda e: e.start)
    hom_germline = [
        Variant("15", (e1.end + e2.start) // 2, "A", "G", genome=grch38)
        for e1, e2 in zip(exons_sorted[:4], exons_sorted[1:5])
    ]
    vcf_path = tmp_path / "homozygous_germline.vcf"
    vcf_lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL",
    ] + [
        f"{v.contig}\t{v.start}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t.\tGT\t1/1"
        for v in hom_germline
    ]
    vcf_path.write_text("\n".join(vcf_lines) + "\n")

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_som], flank_exons=0)
    bam_path = _write_synthetic_bam(tmp_path / "prc1_hom.bam", contig, ref_start, cigar, seq)

    # Both VCF path and pre-loaded VariantCollection must preserve GT=1/1 metadata.
    for germline_arg in (str(vcf_path), load_vcf(str(vcf_path), genome=grch38)):
        with pysam.AlignmentFile(str(bam_path)) as bam:
            res, = run_isovar(
                [v_som], bam, transcript_id_whitelist={tid}, germline_variants=germline_arg
            )
        assert res.predicted_effect.short_description == "p.G507E"
        assert res.protein_sequence_matches_predicted_mutation_effect is True
        assert res.num_amino_acid_mismatches_from_predicted_effect == 0


def test_truncated_context_does_not_promote_unphased_prc1_full_protein():
    """#759 bug 2: A short truncated RNA snippet ('PIFE') must NOT promote an unphased
    PRC1 full protein (p.G507E + wildtype Y511) when a longer observed RNA translation
    ('ANSSIRPIFEGTVCHSPVSRLPP') for the same transcript contradicts it at position 511.
    """
    from isovar import verify_full_protein_against_rna_contexts

    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    wt = tx.protein_sequence
    assert wt[506] == "G" and wt[510] == "Y"

    unphased_full = wt[:506] + "E" + wt[507:]
    phased_full = wt[:506] + "E" + wt[507:510] + "C" + wt[511:]

    # Short truncated 4-aa snippet stops before germline Y511C, while longer
    # RNA translation observes cis Y511C 4 residues downstream.
    contexts = [
        {
            "protein_sequence": "PIFE",
            "mutation_start_idx": 3,
            "mutation_end_idx": 4,
            "compatible_transcript_ids": tid,
            "supporting_fragments": 2,
            "supporting_reads": 2,
        },
        {
            "protein_sequence": "ANSSIRPIFEGTVCHSPVSRLPP",
            "mutation_start_idx": 9,
            "mutation_end_idx": 10,
            "compatible_transcript_ids": tid,
            "supporting_fragments": 182,
            "supporting_reads": 182,
        },
    ]

    # Unphased full protein must be rejected as contradicted (not promoted via 'PIFE').
    unphased_report = verify_full_protein_against_rna_contexts(
        unphased_full, 506, 507, contexts, transcript_id=tid
    )
    assert unphased_report["status"] == "contradicted"
    assert unphased_report["best_matching_context"] is None
    assert len(unphased_report["matched_contexts"]) == 1
    assert unphased_report["best_contradicting_context"]["mismatches"] == [
        {"position0": 510, "predicted_aa": "Y", "observed_aa": "C"}
    ]

    # Cis-phased full protein (G507E + Y511C) matches BOTH contexts cleanly.
    phased_report = verify_full_protein_against_rna_contexts(
        phased_full, 506, 507, contexts, transcript_id=tid
    )
    assert phased_report["status"] == "matched"
    assert phased_report["best_matching_context"]["amino_acids"] == "ANSSIRPIFEGTVCHSPVSRLPP"
    assert phased_report["context_start0"] == 497


def test_phased_full_protein_hypotheses_deduplicate_mnvs_and_phase_germline(tmp_path):
    """#759 bug 1: phased_full_protein_hypotheses emits one phased full-length protein
    per cis MNV (PTBP3 p.P43F, KATNA1 p.P241L, FKTN p.D225K) with zero unphased ghost
    single-SNV proteins, and keeps only the RNA-verified cis germline protein on PRC1.
    """
    from isovar import phased_full_protein_hypotheses

    # 1. PTBP3 cis dinucleotide MNV -> 1 deduplicated p.P43F full protein (no p.P43L / p.P43S).
    ptbp3_tx = grch38.transcript_by_id("ENST00000374257")
    v1 = Variant("9", 112297849, "G", "A", genome=grch38)
    v2 = Variant("9", 112297850, "G", "A", genome=grch38)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(ptbp3_tx, [v1, v2], flank_exons=0)
    ptbp3_bam = _write_synthetic_bam(tmp_path / "ptbp3_full.bam", contig, ref_start, cigar, seq)
    with pysam.AlignmentFile(str(ptbp3_bam)) as bam:
        ptbp3_results = run_isovar([v1, v2], bam, transcript_id_whitelist={"ENST00000374257"})
    ptbp3_hyps = phased_full_protein_hypotheses(ptbp3_results)
    assert len(ptbp3_hyps) == 1
    assert ptbp3_hyps[0]["verification_status"] == "matched"
    assert set(ptbp3_hyps[0]["somatic_variants"]) == {v1, v2}
    assert "SSTFSTGVY" in ptbp3_hyps[0]["full_protein_sequence"]
    assert "FTMNSSTL" not in ptbp3_hyps[0]["full_protein_sequence"]

    # 2. KATNA1 cis dinucleotide MNV -> 1 deduplicated p.P241L full protein (no ghost p.P241S).
    katna1_tx = grch38.transcript_by_id("ENST00000367411")
    k1 = Variant("6", 149603275, "G", "A", genome=grch38)
    k2 = Variant("6", 149603276, "G", "A", genome=grch38)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(katna1_tx, [k1, k2], flank_exons=0)
    katna1_bam = _write_synthetic_bam(tmp_path / "katna1_full.bam", contig, ref_start, cigar, seq)
    with pysam.AlignmentFile(str(katna1_bam)) as bam:
        katna1_results = run_isovar([k1, k2], bam, transcript_id_whitelist={"ENST00000367411"})
    katna1_hyps = phased_full_protein_hypotheses(katna1_results)
    assert len(katna1_hyps) == 1
    assert katna1_hyps[0]["verification_status"] == "matched"
    assert "RLWKGVLMV" in katna1_hyps[0]["full_protein_sequence"]
    assert "RSWKGVLMV" not in katna1_hyps[0]["full_protein_sequence"]

    # 3. FKTN same-codon split MNV GAT>AAA -> 1 deduplicated p.D225K full protein (no D225N / D225E).
    fktn_tx = grch38.transcript_by_id("ENST00000223528")
    f1 = Variant("9", 105607844, "G", "A", genome=grch38)
    f2 = Variant("9", 105607846, "T", "A", genome=grch38)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(fktn_tx, [f1, f2], flank_exons=0)
    fktn_bam = _write_synthetic_bam(tmp_path / "fktn_full.bam", contig, ref_start, cigar, seq)
    with pysam.AlignmentFile(str(fktn_bam)) as bam:
        fktn_results = run_isovar([f1, f2], bam, transcript_id_whitelist={"ENST00000223528"})
    fktn_hyps = phased_full_protein_hypotheses(fktn_results)
    assert len(fktn_hyps) == 1
    assert fktn_hyps[0]["verification_status"] == "matched"
    assert set(fktn_hyps[0]["somatic_variants"]) == {f1, f2}
    assert "VTVKGL" in fktn_hyps[0]["full_protein_sequence"]
    assert "VTVNGL" not in fktn_hyps[0]["full_protein_sequence"]
    assert "VTVEGL" not in fktn_hyps[0]["full_protein_sequence"]

    # 4. PRC1 somatic p.G507E + cis germline p.Y511C -> rejects trans/unphased Y511 protein,
    # emits ONLY the RNA-verified cis-phased C511 full protein.
    prc1_tx = grch38.transcript_by_id("ENST00000394249")
    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(prc1_tx, [v_som, v_germ], flank_exons=0)
    prc1_bam = _write_synthetic_bam(tmp_path / "prc1_full.bam", contig, ref_start, cigar, seq)
    with pysam.AlignmentFile(str(prc1_bam)) as bam:
        prc1_results = run_isovar(
            [v_som], bam, transcript_id_whitelist={"ENST00000394249"}, germline_variants=[v_germ]
        )
    prc1_hyps = phased_full_protein_hypotheses(prc1_results)
    assert len(prc1_hyps) == 1
    assert prc1_hyps[0]["verification_status"] == "matched"
    assert prc1_hyps[0]["somatic_variants"] == (v_som,)
    assert "FEGTVCHSP" in prc1_hyps[0]["full_protein_sequence"]
    assert "IRPIFEGTVY" not in prc1_hyps[0]["full_protein_sequence"]
    assert v_germ in prc1_hyps[0]["germline_variants"]


def test_run_isovar_survives_many_het_deep_intronic_germline_snps_prc1(tmp_path):
    """varcode#814 + #759: 11+ heterozygous (0/1) deep-intronic germline SNPs on PRC1
    alongside cis exonic germline p.Y511C must NOT blow max_phase_hypotheses=8 or
    collapse somatic p.G507E into Unresolved(mechanism='hypothesis_limit').
    """
    import pytest
    import varcode
    from isovar import phased_full_protein_hypotheses

    if not hasattr(varcode, "annotate_transcript_with_context"):
        pytest.skip("requires varcode >= 14.1.0 (openvax/varcode#814)")

    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ_cis = Variant("15", 90970444, "T", "C", genome=grch38)

    exons_sorted = sorted(tx.exons, key=lambda e: e.start)
    het_intronic = [
        Variant("15", (e1.end + e2.start) // 2, "A", "G", genome=grch38)
        for e1, e2 in zip(exons_sorted, exons_sorted[1:])
        if e2.start - e1.end > 400
    ]
    assert len(het_intronic) >= 10

    vcf_path = tmp_path / "prc1_het_germline.vcf"
    vcf_lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL",
        f"{v_germ_cis.contig}\t{v_germ_cis.start}\t.\t{v_germ_cis.ref}\t{v_germ_cis.alt}\t.\tPASS\t.\tGT\t0/1",
    ] + [
        f"{v.contig}\t{v.start}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t.\tGT\t0/1"
        for v in het_intronic
    ]
    vcf_path.write_text("\n".join(vcf_lines) + "\n")

    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(
        tx, [v_som, v_germ_cis], flank_exons=0
    )
    bam_path = _write_synthetic_bam(tmp_path / "prc1_het_intronic.bam", contig, ref_start, cigar, seq)
    with pysam.AlignmentFile(str(bam_path)) as bam:
        res, = run_isovar(
            [v_som], bam, transcript_id_whitelist={tid}, germline_variants=str(vcf_path)
        )

    assert res.predicted_effect.short_description == "p.G507E"
    assert res.protein_sequence_matches_predicted_mutation_effect is True
    assert res.num_amino_acid_mismatches_from_predicted_effect == 0

    hyps = phased_full_protein_hypotheses([res])
    assert len(hyps) == 1
    assert hyps[0]["verification_status"] == "matched"
    assert "FEGTVCHSP" in hyps[0]["full_protein_sequence"]
    assert "IRPIFEGTVY" not in hyps[0]["full_protein_sequence"]
    assert v_germ_cis in hyps[0]["germline_variants"]


def test_mitochondrial_colo829_mt_nd5_frameshift_and_hcc1395_mt_nd6_end_to_end(tmp_path):
    """#770: COLO829 MT-ND5 p.N30fs (homopolymer frameshift in AAAAAAAA tract) and
    HCC1395 MT-ND6 p.A142V loaded from rCRS chrM VCFs and chrM BAMs translate with
    vertebrate mitochondrial genetic code (Table 2) and align with 0 mismatches.
    """
    from varcode import load_vcf
    from isovar import phased_full_protein_hypotheses

    # 1. COLO829 MT-ND5 p.N30fs (chrM:12417 C>CA, ENST00000361567, + strand)
    nd5_tx = grch38.transcript_by_id("ENST00000361567")
    nd5_exon = nd5_tx.exons[0]
    nd5_fwd = nd5_tx.sequence
    nd5_idx = 12417 - nd5_exon.start
    nd5_w0 = max(0, nd5_idx - 70)
    nd5_w1 = min(len(nd5_fwd), nd5_idx + 80)
    nd5_seq = nd5_fwd[nd5_w0:nd5_idx + 1] + "A" + nd5_fwd[nd5_idx + 1:nd5_w1]
    nd5_cigar = f"{(nd5_idx - nd5_w0) + 1}M1I{nd5_w1 - (nd5_idx + 1)}M"
    nd5_bam = tmp_path / "colo829_mt_nd5.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chrM", "LN": 16569}]}
    with pysam.AlignmentFile(str(nd5_bam), "wb", header=header) as out:
        for i in range(6):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"nd5_{i}"
            a.reference_id = 0
            a.reference_start = (nd5_exon.start - 1) + nd5_w0
            a.cigarstring = nd5_cigar
            a.query_sequence = nd5_seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(nd5_seq))
            a.mapping_quality = 60
            a.flag = 0
            out.write(a)
    pysam.index(str(nd5_bam))

    nd5_vcf = tmp_path / "colo829_mt_nd5.vcf"
    nd5_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrM,length=16569>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrM\t12417\t.\tC\tCA\t.\tPASS\t.\n"
    )
    nd5_variants = load_vcf(str(nd5_vcf), genome=grch38)
    with pysam.AlignmentFile(str(nd5_bam)) as bam:
        nd5_results = run_isovar(nd5_variants, bam)
    nd5_res, = nd5_results
    assert nd5_res.num_alt_reads == 6
    assert nd5_res.predicted_effect.short_description == "p.N30fs"
    assert nd5_res.protein_sequence_matches_predicted_mutation_effect is True
    assert nd5_res.num_amino_acid_mismatches_from_predicted_effect == 0
    assert "NPNKKKLMPPLCKIHCRIHLYYQSL" in nd5_res.top_protein_sequence.amino_acids
    nd5_hyps = phased_full_protein_hypotheses(nd5_results)
    assert len(nd5_hyps) == 1
    assert nd5_hyps[0]["verification_status"] == "matched"
    assert (
        nd5_hyps[0]["full_protein_sequence"]
        == "MTMHTTMTTLTLTSLIPPILTTLVNPNKKKLMPPLCKIHCRIHLYYQSLPHNNIHVP"
    )

    # 2. HCC1395 MT-ND6 p.A142V (chrM:14249 G>A, ENST00000361681, - strand)
    nd6_tx = grch38.transcript_by_id("ENST00000361681")
    nd6_exon = nd6_tx.exons[0]
    nd6_fwd = reverse_complement_dna(nd6_tx.sequence)
    nd6_idx = 14249 - nd6_exon.start
    nd6_w0 = max(0, nd6_idx - 70)
    nd6_w1 = min(len(nd6_fwd), nd6_idx + 80)
    nd6_seq = nd6_fwd[nd6_w0:nd6_idx] + "A" + nd6_fwd[nd6_idx + 1:nd6_w1]
    nd6_cigar = f"{len(nd6_seq)}M"
    nd6_bam = tmp_path / "hcc1395_mt_nd6.bam"
    with pysam.AlignmentFile(str(nd6_bam), "wb", header=header) as out:
        for i in range(6):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"nd6_{i}"
            a.reference_id = 0
            a.reference_start = (nd6_exon.start - 1) + nd6_w0
            a.cigarstring = nd6_cigar
            a.query_sequence = nd6_seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(nd6_seq))
            a.mapping_quality = 60
            a.flag = 0
            out.write(a)
    pysam.index(str(nd6_bam))

    nd6_vcf = tmp_path / "hcc1395_mt_nd6.vcf"
    nd6_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrM,length=16569>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrM\t14249\t.\tG\tA\t.\tPASS\t.\n"
    )
    nd6_variants = load_vcf(str(nd6_vcf), genome=grch38)
    with pysam.AlignmentFile(str(nd6_bam)) as bam:
        nd6_results = run_isovar(nd6_variants, bam)
    nd6_res, = nd6_results
    assert nd6_res.num_alt_reads == 6
    assert nd6_res.predicted_effect.short_description == "p.A142V"
    assert nd6_res.protein_sequence_matches_predicted_mutation_effect is True
    assert nd6_res.num_amino_acid_mismatches_from_predicted_effect == 0
    nd6_hyps = phased_full_protein_hypotheses(nd6_results)
    assert len(nd6_hyps) == 1
    assert nd6_hyps[0]["verification_status"] == "matched"
    assert nd6_hyps[0]["full_protein_sequence"][141] == "V"


def test_refine_predicted_effects_fails_closed_on_unresolved_cis_haplotype(monkeypatch):
    """Live refine_predicted_effects_with_phasing must fail closed on Unresolved cis haplotypes (#944)."""
    from types import SimpleNamespace
    from varcode import EffectCollection
    from varcode.effects import Unresolved
    import isovar.effect_prediction as ep

    v1 = Variant("9", 112297849, "G", "A", genome=grch38)
    v2 = Variant("9", 112297850, "G", "A", genome=grch38)
    tid = "ENST00000458258"
    tx = grch38.transcript_by_id(tid)
    ghost1 = v1.effect_on_transcript(tx)
    ghost2 = v2.effect_on_transcript(tx)
    unresolved = Unresolved(v1, tx, mechanism="unsupported_haplotype", reason="test")
    unresolved.variants = (v1, v2)

    raw_effects = EffectCollection([ghost1, ghost2, unresolved])
    seen_collapse = []

    def fake_vc_effects(self, *args, collapse_cis=False, **kwargs):
        seen_collapse.append(collapse_cis)
        return raw_effects.collapse_cis_haplotypes() if collapse_cis else raw_effects

    monkeypatch.setattr(ep.VariantCollection, "effects", fake_vc_effects)

    def make_stub(var, partner, initial):
        return SimpleNamespace(
            variant=var,
            predicted_effect=initial,
            phased_variants_in_supporting_reads={partner},
            co_somatic_variants_in_top_protein_sequence=set(),
            germline_read_evidence={},
            germline_variants_in_top_protein_sequence=set(),
            num_alt_fragments=4,
        )

    refined = ep.refine_predicted_effects_with_phasing(
        [make_stub(v1, v2, ghost1), make_stub(v2, v1, ghost2)],
        transcript_id_whitelist={tid},
    )
    assert seen_collapse == [True]
    for v in (v1, v2):
        assert isinstance(refined[v], Unresolved)
        assert set(refined[v].variants) == {v1, v2}

    # Distinct equivalent untrimmed Variant instance for the non-first cis member
    # also resolves to the Unresolved cis haplotype through the live refinement path.
    v2_copy = Variant("9", 112297850, "GA", "AA", genome=grch38)
    refined_copy = ep.refine_predicted_effects_with_phasing(
        [make_stub(v1, v2_copy, ghost1), make_stub(v2_copy, v1, ghost2)],
        transcript_id_whitelist={tid},
    )
    assert isinstance(refined_copy[v2_copy], Unresolved)
    assert set(refined_copy[v2_copy].variants) == {v1, v2}


def test_refine_predicted_effects_uses_effect_refine_for_germline_singleton(monkeypatch):
    """Germline-phased singletons refine on their transcript rather than re-annotating all transcripts."""
    from types import SimpleNamespace
    import isovar.effect_prediction as ep

    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    tid = "ENST00000394249"
    gc = GermlineContext.from_variants([v_germ])
    initial_effect = top_varcode_effect(v_som, transcript_id_whitelist={tid}, germline=gc)
    assert len(list(effect_protein_comparisons(initial_effect))) == 2

    def _forbid_vc_effects(*args, **kwargs):
        raise AssertionError(
            "Germline singleton should refine on its single transcript, not VariantCollection.effects()"
        )

    monkeypatch.setattr(ep.VariantCollection, "effects", _forbid_vc_effects)

    stub_result = SimpleNamespace(
        variant=v_som,
        predicted_effect=initial_effect,
        phased_variants_in_supporting_reads=set(),
        co_somatic_variants_in_top_protein_sequence=set(),
        germline_read_evidence={},
        germline_variants_in_top_protein_sequence={v_germ},
        num_alt_fragments=6,
    )
    refined = ep.refine_predicted_effects_with_phasing(
        [stub_result],
        transcript_id_whitelist={tid},
        germline=gc,
    )
    assert v_som in refined
    comparisons = list(effect_protein_comparisons(refined[v_som]))
    assert len(comparisons) == 1
    assert "IRPIFEGTVCHSPV" in comparisons[0][2]
