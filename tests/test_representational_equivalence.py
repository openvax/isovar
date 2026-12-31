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

"""End-to-end tests for representational equivalence between literal indels and SVs (#1092)."""

from pathlib import Path

from orfdata import ORFCatalog, ORFRecord
import pyensembl
import pysam
from varcode import StructuralVariant, Variant, load_vcf
from varcode.genome_sequence import reference_range

from isovar import (
    IsovarReadPhasing,
    run_isovar,
    run_isovar_with_dna_effects,
    variant_allele_key,
)
from isovar.variant_nomination import nominate_variants


def _write_indexed_bam(path: Path, contig: str, contig_len: int, records: list[dict]) -> str:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": contig, "LN": contig_len}],
        "RG": [{"ID": "rg1", "SM": "tumor"}],
    }
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for rec in records:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = rec["qname"]
            seg.flag = rec.get("flag", 0)
            seg.reference_id = 0
            seg.reference_start = rec["pos0"]
            seg.mapping_quality = 60
            seg.cigarstring = rec["cigar"]
            seg.query_sequence = rec["seq"]
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(rec["seq"]))
            seg.set_tag("RG", "rg1")
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return str(path)


def _tp53_exon_fixture():
    """Return GRCh38 TP53 exon 7 context around chr17:7674220 (ENST00000269305)."""
    genome = pyensembl.ensembl_grch38
    tx = genome.transcript_by_id("ENST00000269305")
    # Exon covering 7674181..7674290 (110 bp coding exon on '-' strand)
    exon_start = 7674181
    exon_end = 7674290
    exon_seq = reference_range(genome, "17", exon_start, exon_end)
    assert len(exon_seq) == exon_end - exon_start + 1
    return genome, tx, exon_start, exon_end, exon_seq


def _make_custom_nc_orf_catalog(exon_start: int, exon_end: int, exon_seq: str) -> ORFCatalog:
    """Build a synthetic GRCh38 +strand ncORF catalog overlapping the TP53 exon fixture."""
    from isovar.genetic_code import translate_cdna

    # Pick an in-frame coding block starting at ATG with no premature stop codons
    # that spans the insertion (7674220) and SNV (7674229) sites.
    atg_offset = exon_seq.find("ATG")
    assert atg_offset >= 0
    cds_start = exon_start + atg_offset
    raw_cdna = exon_seq[atg_offset:]
    raw_cdna = raw_cdna[: (len(raw_cdna) // 3) * 3]
    aa_full, ended_with_stop = translate_cdna(raw_cdna, first_codon_is_start=True)
    cds_len = 3 * (len(aa_full) + int(ended_with_stop))
    cds_end = cds_start + cds_len - 1
    assert cds_start <= 7674220 <= cds_end
    record = ORFRecord(
        orf_id="test_ncorf_tp53_locus",
        gene_id="ENSG00000141510",
        gene_name="TP53",
        transcript_id="ENST00000269305",
        contig="17",
        strand="+",
        coding_blocks=((cds_start, cds_end),),
        protein_sequence=aa_full,
        biotype="intORF",
        ribosome_studies=(),
        peptides=(),
        genome_build="GRCh38",
        taxon_id=9606,
        species="Homo sapiens",
        source="test_representational_equivalence",
    )
    return ORFCatalog(
        [record],
        {
            "genome_build": "GRCh38",
            "taxon_id": 9606,
            "species": "Homo sapiens",
            "name": "test_ncorf_equiv",
        },
    )


def _mutate_exon_window(exon_start: int, exon_seq: str, snv_pos1: int, alt_base: str) -> str:
    idx = snv_pos1 - exon_start
    return exon_seq[:idx] + alt_base + exon_seq[idx + 1:]


def test_1300bp_insertion_full_representational_equivalence(tmp_path):
    """#1092: A 1,299 bp (in-frame) insertion nominated as Variant vs StructuralVariant
    produces identical allele_key, ReadEvidence, proteins, germline evidence, cis phasing
    (without self-phasing!), phasing-refined predicted_effect, nc_orf_result, and normal_rna.
    """
    genome, tx, exon_start, exon_end, exon_seq = _tp53_exon_fixture()
    ins_anchor1 = 7674220
    # 1,299 bp in-frame insertion (no stop codons on '-' strand: RC of GCT is AGC -> Ser)
    ins_seq = "GCT" * 433
    assert len(ins_seq) == 1299

    anchor_base = exon_seq[ins_anchor1 - exon_start]
    v_lit = Variant("17", ins_anchor1, anchor_base, anchor_base + ins_seq, genome=genome)
    v_sv = StructuralVariant(
        "17", ins_anchor1, "INS", ref=anchor_base, alt="<INS>", alt_assembly=ins_seq, genome=genome
    )

    assert variant_allele_key(v_lit) is not None
    assert variant_allele_key(v_lit) == variant_allele_key(v_sv)
    from isovar.variant_nomination import VariantNomination
    assert (
        VariantNomination.from_variant(v_lit).allele_key
        == VariantNomination.from_variant(v_sv).allele_key
        == variant_allele_key(v_lit)
    )
    deduped_noms, _ = nominate_variants([v_lit, v_sv], genome=genome)
    assert len(deduped_noms) == 1
    assert deduped_noms[0].allele_key == variant_allele_key(v_lit)

    # Cis somatic SNV 9 bp upstream (17:7674229) and matched germline SNV 6 bp downstream (17:7674214)
    snv_pos1 = 7674229
    snv_ref = exon_seq[snv_pos1 - exon_start]
    snv_alt = "A" if snv_ref != "A" else "G"
    cis_snv = Variant("17", snv_pos1, snv_ref, snv_alt, genome=genome)

    germ_pos1 = 7674214
    germ_ref = exon_seq[germ_pos1 - exon_start]
    germ_alt = "T" if germ_ref != "T" else "C"
    germline_snv = Variant("17", germ_pos1, germ_ref, germ_alt, genome=genome)

    # Build long reads spanning the full exon:
    # - 4 alt haplotype reads carrying insertion + cis_snv + germline_snv
    # - 3 ref haplotype reads carrying reference alleles at all 3 loci
    left_len = ins_anchor1 - exon_start + 1  # inclusive of anchor base
    right_len = exon_end - ins_anchor1
    alt_base_exon = _mutate_exon_window(exon_start, exon_seq, snv_pos1, snv_alt)
    alt_base_exon = _mutate_exon_window(exon_start, alt_base_exon, germ_pos1, germ_alt)
    alt_read_seq = alt_base_exon[:left_len] + ins_seq + alt_base_exon[left_len:]
    alt_cigar = f"{left_len}M{len(ins_seq)}I{right_len}M"
    ref_cigar = f"{len(exon_seq)}M"

    tumor_records = []
    for i in range(4):
        tumor_records.append(
            dict(qname=f"alt_{i}", pos0=exon_start - 1, cigar=alt_cigar, seq=alt_read_seq)
        )
    for i in range(3):
        tumor_records.append(
            dict(qname=f"ref_{i}", pos0=exon_start - 1, cigar=ref_cigar, seq=exon_seq)
        )
    tumor_bam = _write_indexed_bam(tmp_path / "tumor.bam", "17", 84_000_000, tumor_records)

    # Matched normal BAM with 5 reference reads and 0 alt reads
    normal_records = [
        dict(qname=f"norm_{i}", pos0=exon_start - 1, cigar=ref_cigar, seq=exon_seq)
        for i in range(5)
    ]
    normal_bam = _write_indexed_bam(tmp_path / "normal.bam", "17", 84_000_000, normal_records)

    nc_catalog = _make_custom_nc_orf_catalog(exon_start, exon_end, exon_seq)
    common_kwargs = dict(
        alignment_file=tumor_bam,
        transcript_id_whitelist={tx.id},
        germline_variants=[germline_snv],
        normal_bam=normal_bam,
        nc_orf_catalog=nc_catalog,
    )

    # 1. Separate runs: [v_lit, cis_snv] vs [v_sv, cis_snv]
    run_lit = run_isovar_with_dna_effects([v_lit, cis_snv], **common_kwargs)
    run_sv = run_isovar_with_dna_effects([v_sv, cis_snv], **common_kwargs)

    by_lit = {r.variant: r for r in run_lit.results}
    by_sv = {r.variant: r for r in run_sv.results}
    r_lit, snv_from_lit = by_lit[v_lit], by_lit[cis_snv]
    r_sv, snv_from_sv = by_sv[v_sv], by_sv[cis_snv]

    # Identity & metadata preservation
    assert r_sv.variant.is_structural is True
    assert r_sv.sv_rna_result["resolution_mode"] == "literal_alt_assembly"
    assert "sv_rna_within_budget" in r_sv.filter_values
    assert r_lit.allele_key == r_sv.allele_key == variant_allele_key(v_lit)

    # ReadEvidence & ProteinSequence parity
    assert r_lit.num_alt_reads == r_sv.num_alt_reads == 4
    assert r_lit.num_ref_reads == r_sv.num_ref_reads == 3
    assert r_lit.num_alt_fragments == r_sv.num_alt_fragments == 4
    assert r_lit.top_protein_sequence is not None
    assert r_sv.top_protein_sequence is not None
    assert r_lit.top_protein_sequence.amino_acids == r_sv.top_protein_sequence.amino_acids
    assert r_lit.top_protein_sequence.mutation_start_idx == r_sv.top_protein_sequence.mutation_start_idx
    assert r_lit.top_protein_sequence.mutation_end_idx == r_sv.top_protein_sequence.mutation_end_idx

    # KnownVariants edit attribution parity (both directions, no self-attribution!)
    assert r_lit.co_somatic_variants_in_top_protein_sequence == {cis_snv}
    assert r_sv.co_somatic_variants_in_top_protein_sequence == {cis_snv}
    assert r_lit.germline_variants_in_top_protein_sequence == {germline_snv}
    assert r_sv.germline_variants_in_top_protein_sequence == {germline_snv}
    assert r_lit.num_unexplained_edits_in_top_protein_sequence == 0
    assert r_sv.num_unexplained_edits_in_top_protein_sequence == 0
    assert (
        snv_from_lit.num_co_somatic_variants_in_top_protein_sequence
        == snv_from_sv.num_co_somatic_variants_in_top_protein_sequence
    )
    assert (
        snv_from_lit.num_unexplained_edits_in_top_protein_sequence
        == snv_from_sv.num_unexplained_edits_in_top_protein_sequence
    )

    # Germline read evidence parity
    assert set(r_lit.germline_read_evidence) == set(r_sv.germline_read_evidence) == {germline_snv}
    assert len(r_lit.germline_read_evidence[germline_snv].alt_reads) == 4
    assert len(r_sv.germline_read_evidence[germline_snv].alt_reads) == 4

    # Phasing & phase-refined predicted effect parity
    assert r_lit.phased_variants_in_supporting_reads == {cis_snv}
    assert r_sv.phased_variants_in_supporting_reads == {cis_snv}
    assert snv_from_lit.phased_variants_in_supporting_reads == {v_lit}
    assert snv_from_sv.phased_variants_in_supporting_reads == {v_sv}
    assert r_lit.predicted_effect_stage == "rna_phase_refined"
    assert r_sv.predicted_effect_stage == "rna_phase_refined"
    assert r_lit.predicted_effect.mutant_protein_sequence == r_sv.predicted_effect.mutant_protein_sequence
    assert r_lit.predicted_effect.short_description == r_sv.predicted_effect.short_description
    assert r_lit.dna_predicted_effect.short_description == r_sv.dna_predicted_effect.short_description
    assert snv_from_lit.predicted_effect.mutant_protein_sequence == snv_from_sv.predicted_effect.mutant_protein_sequence
    assert r_lit.protein_sequence_matches_predicted_mutation_effect is True
    assert r_sv.protein_sequence_matches_predicted_mutation_effect is True
    assert snv_from_sv.protein_sequence_matches_predicted_mutation_effect is True
    assert run_lit.phase_refined_annotation is not None
    assert run_sv.phase_refined_annotation is not None

    # ncORF assessment parity
    assert r_lit.nc_orf_result is not None and r_sv.nc_orf_result is not None
    assert r_lit.nc_orf_result["status"] == r_sv.nc_orf_result["status"] == "assessed"
    assert r_lit.nc_orf_result["overlapping_models"] == r_sv.nc_orf_result["overlapping_models"] >= 1
    assert [c["protein_sequence"] for c in r_lit.nc_orf_protein_candidates] == [
        c["protein_sequence"] for c in r_sv.nc_orf_protein_candidates
    ]

    # Matched-normal RNA evidence parity
    assert r_lit.normal_rna == r_sv.normal_rna
    assert r_sv.normal_rna.alt == 0 and r_sv.normal_rna.ref == 5

    # 2. Combined run: [v_lit, v_sv, cis_snv] deduplicates biologically identical
    #    representations to 1 insertion + 1 cis SNV (regardless of input order).
    combined = run_isovar([v_lit, v_sv, cis_snv], **common_kwargs)
    by_comb = {r.variant: r for r in combined}
    assert set(by_comb) == {v_lit, cis_snv}
    c_lit, c_snv = by_comb[v_lit], by_comb[cis_snv]
    assert c_lit.phased_variants_in_supporting_reads == {cis_snv}
    assert c_lit.predicted_effect.mutant_protein_sequence == r_lit.predicted_effect.mutant_protein_sequence
    assert c_snv.predicted_effect.mutant_protein_sequence == r_lit.predicted_effect.mutant_protein_sequence
    assert c_snv.protein_sequence_matches_predicted_mutation_effect is True

    combined_sv_first = run_isovar([v_sv, v_lit, cis_snv], **common_kwargs)
    by_comb_sv = {r.variant: r for r in combined_sv_first}
    assert set(by_comb_sv) == {v_sv, cis_snv}
    assert by_comb_sv[v_sv].phased_variants_in_supporting_reads == {cis_snv}
    assert by_comb_sv[v_sv].predicted_effect.mutant_protein_sequence == r_sv.predicted_effect.mutant_protein_sequence

    # Direct IsovarReadPhasing over two separately reconstructed results never self-phases.
    phasing = IsovarReadPhasing([r_lit, r_sv, snv_from_lit])
    assert phasing.in_cis(v_lit, v_sv) is None
    assert phasing.in_cis(v_sv, v_lit) is None
    assert phasing.in_cis(v_lit, cis_snv) is True
    assert phasing.in_cis(v_sv, cis_snv) is True
    assert phasing.in_cis(v_sv, germline_snv) is True

    # 3. Duplicate encodings alone ([v_lit, v_sv]) deduplicate to 1 result
    dup_only = run_isovar([v_lit, v_sv], tumor_bam, transcript_id_whitelist={tx.id}, nc_orf_catalog=False)
    assert len(dup_only) == 1
    assert dup_only[0].variant == v_lit
    assert dup_only[0].phased_variants_in_supporting_reads == set()
    assert dup_only[0].phase_group_from_supporting_reads is None

    # 4. Germline-singleton refinement & exact germline overlap exclusion across representations
    sv_germ_only = run_isovar(
        [v_sv],
        tumor_bam,
        transcript_id_whitelist={tx.id},
        germline_variants=[germline_snv],
        nc_orf_catalog=False,
    )
    lit_germ_only = run_isovar(
        [v_lit],
        tumor_bam,
        transcript_id_whitelist={tx.id},
        germline_variants=[germline_snv],
        nc_orf_catalog=False,
    )
    assert sv_germ_only[0].predicted_effect.mutant_protein_sequence == (
        lit_germ_only[0].predicted_effect.mutant_protein_sequence
    )
    # When germline_variants contains the literal representation of v_sv, v_sv must NOT
    # trigger a KnownVariants overlap error or collect itself as germline_read_evidence.
    sv_same_as_germline = run_isovar(
        [v_sv],
        tumor_bam,
        transcript_id_whitelist={tx.id},
        germline_variants=[v_lit, germline_snv],
        nc_orf_catalog=False,
    )
    assert v_lit not in sv_same_as_germline[0].germline_read_evidence
    assert germline_snv in sv_same_as_germline[0].germline_read_evidence

    # 5. Multiprocessing parity (num_workers=2 with >=2 small variants so the warm worker pool runs)
    extra_pos1 = 7674250
    extra_ref = exon_seq[extra_pos1 - exon_start]
    extra_alt = "G" if extra_ref != "G" else "T"
    extra_snv = Variant("17", extra_pos1, extra_ref, extra_alt, genome=genome)
    parallel_sv = run_isovar([v_sv, cis_snv, extra_snv], num_workers=2, **common_kwargs)
    by_par = {r.variant: r for r in parallel_sv}
    assert by_par[v_sv].top_protein_sequence.amino_acids == r_sv.top_protein_sequence.amino_acids
    assert by_par[v_sv].phased_variants_in_supporting_reads == {cis_snv}
    assert by_par[v_sv].predicted_effect.mutant_protein_sequence == r_sv.predicted_effect.mutant_protein_sequence
    assert by_par[v_sv].nc_orf_result["status"] == "assessed"
    assert [c["protein_sequence"] for c in by_par[v_sv].nc_orf_protein_candidates] == [
        c["protein_sequence"] for c in r_sv.nc_orf_protein_candidates
    ]
    assert set(by_par[v_sv].germline_read_evidence) == {germline_snv}
    assert by_par[v_sv].normal_rna == r_sv.normal_rna


def test_bounded_deletion_vcf_representational_equivalence(tmp_path):
    """#1092: A bounded deletion loaded from VCF as literal REF/ALT vs symbolic <DEL>
    matches across allele_key, protein, phasing, refined effect, ncORF, and normal_rna.
    """
    genome, tx, exon_start, exon_end, exon_seq = _tp53_exon_fixture()
    # 12 bp in-frame deletion at 17:7674209..7674220 (VCF anchor at 7674208)
    anchor1 = 7674208
    del_start1 = 7674209
    del_end1 = 7674220
    anchor_base = exon_seq[anchor1 - exon_start]
    deleted_seq = exon_seq[del_start1 - exon_start:del_end1 - exon_start + 1]
    assert len(deleted_seq) == 12

    snv_pos1 = 7674229
    snv_ref = exon_seq[snv_pos1 - exon_start]
    snv_alt = "A" if snv_ref != "A" else "G"
    cis_snv = Variant("17", snv_pos1, snv_ref, snv_alt, genome=genome)

    vcf_path = tmp_path / "del_pair.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"17\t{anchor1}\tdel_lit\t{anchor_base}{deleted_seq}\t{anchor_base}\t.\tPASS\t.\n"
        f"17\t{anchor1}\tdel_sym\t{anchor_base}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={del_end1}\n"
    )
    loaded = list(load_vcf(str(vcf_path), genome=genome, parse_structural_variants=True))
    v_sv = next(v for v in loaded if getattr(v, "is_structural", False))
    v_lit = next(v for v in loaded if not getattr(v, "is_structural", False))
    assert variant_allele_key(v_lit) == variant_allele_key(v_sv)

    left_len = anchor1 - exon_start + 1
    right_len = exon_end - del_end1
    alt_exon = _mutate_exon_window(exon_start, exon_seq, snv_pos1, snv_alt)
    alt_seq = alt_exon[:left_len] + alt_exon[left_len + len(deleted_seq):]
    alt_cigar = f"{left_len}M{len(deleted_seq)}D{right_len}M"
    ref_cigar = f"{len(exon_seq)}M"

    tumor_records = [
        dict(qname=f"del_alt_{i}", pos0=exon_start - 1, cigar=alt_cigar, seq=alt_seq)
        for i in range(4)
    ] + [
        dict(qname=f"del_ref_{i}", pos0=exon_start - 1, cigar=ref_cigar, seq=exon_seq)
        for i in range(3)
    ]
    tumor_bam = _write_indexed_bam(tmp_path / "del_tumor.bam", "17", 84_000_000, tumor_records)
    normal_bam = _write_indexed_bam(
        tmp_path / "del_normal.bam",
        "17",
        84_000_000,
        [dict(qname=f"del_norm_{i}", pos0=exon_start - 1, cigar=ref_cigar, seq=exon_seq) for i in range(4)],
    )

    res_lit = {
        r.variant: r
        for r in run_isovar(
            [v_lit, cis_snv],
            tumor_bam,
            transcript_id_whitelist={tx.id},
            normal_bam=normal_bam,
            nc_orf_catalog=False,
        )
    }
    res_sv = {
        r.variant: r
        for r in run_isovar(
            [v_sv, cis_snv],
            tumor_bam,
            transcript_id_whitelist={tx.id},
            normal_bam=normal_bam,
            nc_orf_catalog=False,
        )
    }
    r_lit, snv_lit = res_lit[v_lit], res_lit[cis_snv]
    r_sv, snv_sv = res_sv[v_sv], res_sv[cis_snv]
    assert r_lit.allele_key == r_sv.allele_key
    assert r_lit.num_alt_reads == r_sv.num_alt_reads == 4
    assert r_lit.top_protein_sequence.amino_acids == r_sv.top_protein_sequence.amino_acids
    assert r_lit.co_somatic_variants_in_top_protein_sequence == {cis_snv}
    assert r_sv.co_somatic_variants_in_top_protein_sequence == {cis_snv}
    assert snv_lit.num_co_somatic_variants_in_top_protein_sequence == 1
    assert snv_sv.num_co_somatic_variants_in_top_protein_sequence == 1
    assert snv_sv.num_unexplained_edits_in_top_protein_sequence == 0
    assert r_lit.phased_variants_in_supporting_reads == {cis_snv}
    assert r_sv.phased_variants_in_supporting_reads == {cis_snv}
    assert r_lit.predicted_effect.mutant_protein_sequence == r_sv.predicted_effect.mutant_protein_sequence
    assert r_lit.normal_rna == r_sv.normal_rna
    assert r_sv.normal_rna.alt == 0 and r_sv.normal_rna.ref == 4


def test_mixed_snv_and_nonliteral_sv_custom_phasing_settings_work_in_read_phasing(tmp_path):
    """Custom phasing settings propagate onto non-literal SV results so IsovarReadPhasing never conflicts."""
    genome, tx, exon_start, _exon_end, exon_seq = _tp53_exon_fixture()
    snv_pos1 = 7674229
    snv_ref = exon_seq[snv_pos1 - exon_start]
    snv_alt = "A" if snv_ref != "A" else "G"
    snv = Variant("17", snv_pos1, snv_ref, snv_alt, genome=genome)
    bnd = StructuralVariant(
        "17", 7674220, "BND", alt="C[1:100000[", mate_contig="1", mate_start=100000, genome=genome
    )
    alt_seq = _mutate_exon_window(exon_start, exon_seq, snv_pos1, snv_alt)
    bam = _write_indexed_bam(
        tmp_path / "mixed.bam",
        "17",
        84_000_000,
        [dict(qname=f"r{i}", pos0=exon_start - 1, cigar=f"{len(alt_seq)}M", seq=alt_seq) for i in range(3)],
    )
    results = run_isovar(
        [snv, bnd],
        bam,
        transcript_id_whitelist={tx.id},
        min_shared_fragments_for_phasing=3,
        phasing_error_rate=0.05,
        nc_orf_catalog=False,
    )
    assert len(results) == 2
    phasing = IsovarReadPhasing(results)
    assert phasing.min_shared_fragments_for_phasing == 3
    assert phasing.phasing_error_rate == 0.05


def _assert_equivalent_isovar_results(r_lit, r_sv):
    """Assert full biological and record-level parity except representation metadata."""
    assert r_lit.allele_key is not None and r_lit.allele_key == r_sv.allele_key
    assert r_lit.read_evidence.trimmed_base1_start == r_sv.read_evidence.trimmed_base1_start
    assert r_lit.read_evidence.trimmed_ref == r_sv.read_evidence.trimmed_ref
    assert r_lit.read_evidence.trimmed_alt == r_sv.read_evidence.trimmed_alt
    assert r_lit.num_alt_reads == r_sv.num_alt_reads
    assert r_lit.num_ref_reads == r_sv.num_ref_reads
    assert r_lit.num_other_reads == r_sv.num_other_reads
    assert r_lit.num_alt_fragments == r_sv.num_alt_fragments
    assert r_lit.top_protein_sequence is not None and r_sv.top_protein_sequence is not None
    assert r_lit.top_protein_sequence.amino_acids == r_sv.top_protein_sequence.amino_acids
    assert r_lit.top_protein_sequence.mutation_start_idx == r_sv.top_protein_sequence.mutation_start_idx
    assert r_lit.top_protein_sequence.mutation_end_idx == r_sv.top_protein_sequence.mutation_end_idx
    assert (
        r_lit.top_protein_sequence.num_supporting_fragments
        == r_sv.top_protein_sequence.num_supporting_fragments
    )
    assert r_lit.num_co_somatic_variants_in_top_protein_sequence == 0
    assert r_sv.num_co_somatic_variants_in_top_protein_sequence == 0
    assert r_lit.nc_orf_result == r_sv.nc_orf_result
    assert r_lit.phased_variants_in_supporting_reads == r_sv.phased_variants_in_supporting_reads
    shared_filters = set(r_lit.filter_values) & set(r_sv.filter_values)
    assert {k: r_lit.filter_values[k] for k in shared_filters} == {
        k: r_sv.filter_values[k] for k in shared_filters
    }
    rep_metadata_keys = {
        "variant",
        "chr",
        "pos",
        "ref",
        "alt",
        "sv_rna_within_budget",
        "sv_rna_event_id",
        "sv_rna_sv_type",
        "sv_rna_resolution_mode",
        "sv_rna_status",
        "sv_rna_budget_exceeded",
    }
    lit_rec = r_lit.to_record()
    sv_rec = r_sv.to_record()
    shared_cols = (set(lit_rec) & set(sv_rec)) - rep_metadata_keys
    for col in sorted(shared_cols):
        assert lit_rec[col] == sv_rec[col], f"Mismatch on to_record()[{col!r}]: {lit_rec[col]!r} != {sv_rec[col]!r}"


def test_63bp_oea_insertion_and_200bp_deletion_exact_equivalence_and_vcf_dedup(tmp_path):
    """#1085 PR A: Literal vs symbolic INS (INSSEQ, SVINSSEQ, alt_assembly) and 200 bp DEL
    run through the exact same local+rescue path, never self-count co-somatic edits, and
    deduplicate to 1 result when combined in one VCF."""
    genome, tx, exon_start, exon_end, exon_seq = _tp53_exon_fixture()
    ins_anchor1 = 7674220
    anchor_base = exon_seq[ins_anchor1 - exon_start]
    # 63 bp in-frame insertion (21 codons; no stop codons on '-' strand)
    ins_seq = "GCTTGGGAT" * 7
    assert len(ins_seq) == 63

    v_lit = Variant("17", ins_anchor1, anchor_base, anchor_base + ins_seq, genome=genome)
    v_sv_asm = StructuralVariant(
        "17", ins_anchor1, "INS", ref=anchor_base, alt="<INS>", alt_assembly=ins_seq, genome=genome
    )
    v_sv_insseq = StructuralVariant(
        "17", ins_anchor1, "INS", ref=anchor_base, alt="<INS>", info={"INSSEQ": ins_seq}, genome=genome
    )
    v_sv_svinsseq = StructuralVariant(
        "17", ins_anchor1, "INS", ref=anchor_base, alt="<INS>", info={"SVINSSEQ": ins_seq}, genome=genome
    )

    # Build BAM with ONLY OEA unmapped mates carrying the 63 bp insertion (mapped R1 sits upstream,
    # never spanning the insertion) so BOTH literal Variant and symbolic <INS> use unified OEA rescue!
    left_len = ins_anchor1 - exon_start + 1
    mut_span = exon_seq[:left_len] + ins_seq + exon_seq[left_len:]
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "17", "LN": 84_000_000}],
        "RG": [{"ID": "rg1", "SM": "tumor"}],
    }
    unsorted = tmp_path / "oea63.unsorted.bam"
    bam_path = tmp_path / "oea63.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for i in range(4):
            qname = f"oea63_{i}"
            r1 = pysam.AlignedSegment(out.header)
            r1.query_name = qname
            r1.flag = 65 | 8
            r1.reference_id = 0
            r1.reference_start = exon_start - 1
            r1.next_reference_id = 0
            r1.next_reference_start = exon_start - 1
            r1.mapping_quality = 60
            r1.cigarstring = "20M"
            r1.query_sequence = exon_seq[:20]
            r1.query_qualities = pysam.qualitystring_to_array("I" * 20)
            r1.set_tag("RG", "rg1")
            out.write(r1)

            r2 = pysam.AlignedSegment(out.header)
            r2.query_name = qname
            r2.flag = 129 | 4
            r2.reference_id = 0
            r2.reference_start = exon_start - 1
            r2.next_reference_id = 0
            r2.next_reference_start = exon_start - 1
            r2.mapping_quality = 0
            r2.query_sequence = mut_span
            r2.query_qualities = pysam.qualitystring_to_array("I" * len(mut_span))
            r2.set_tag("RG", "rg1")
            out.write(r2)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink()

    nc_catalog = _make_custom_nc_orf_catalog(exon_start, exon_end, exon_seq)
    run_kwargs = dict(
        alignment_file=str(bam_path),
        transcript_id_whitelist={tx.id},
        nc_orf_catalog=nc_catalog,
    )
    r_lit, = run_isovar([v_lit], **run_kwargs)
    for sv_variant in (v_sv_asm, v_sv_insseq, v_sv_svinsseq):
        r_sv, = run_isovar([sv_variant], **run_kwargs)
        assert r_sv.sv_rna_result["resolution_mode"] == "literal_alt_assembly"
        assert r_sv.sv_rna_result["unmapped_rescue"]["oea"]["rescued_fragment_count"] == 4
        _assert_equivalent_isovar_results(r_lit, r_sv)

    # Combined VCF containing literal + INSSEQ + SVINSSEQ deduplicates to 1 result.
    combined_vcf = tmp_path / "combined_ins.vcf"
    combined_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"17\t{ins_anchor1}\tlit_ins\t{anchor_base}\t{anchor_base}{ins_seq}\t.\tPASS\t.\n"
        f"17\t{ins_anchor1}\tsym_insseq\t{anchor_base}\t<INS>\t.\tPASS\tSVTYPE=INS;INSSEQ={ins_seq}\n"
        f"17\t{ins_anchor1}\tsym_svinsseq\t{anchor_base}\t<INS>\t.\tPASS\tSVTYPE=INS;SVINSSEQ={ins_seq}\n"
    )
    vcf_calls = load_vcf(str(combined_vcf), genome=genome, parse_structural_variants=True)
    dedup_results = run_isovar(vcf_calls, **run_kwargs)
    assert len(dedup_results) == 1
    assert dedup_results[0].num_alt_fragments == 4
    assert dedup_results[0].num_co_somatic_variants_in_top_protein_sequence == 0
    assert dedup_results[0].top_protein_sequence.amino_acids == r_lit.top_protein_sequence.amino_acids

    # 200 bp bounded deletion (synthetic single-exon transcript for clean coding exon span)
    from types import SimpleNamespace
    from tests.test_sv_integration import _make_single_contig_multi_exon_genome

    del_genome, first, _, last = _make_single_contig_multi_exon_genome()
    del_tx = del_genome.transcript_by_id("ENST_MULTI1")
    del_ref_bases = "GCT" * 66 + "GC"  # 200 bp deletion
    assert len(del_ref_bases) == 200
    del_tx.sequence = del_tx.coding_sequence = first + del_ref_bases + last
    del_tx.end = 1000 + len(del_tx.sequence)
    del_tx.exons = [SimpleNamespace(start=1001, end=del_tx.end)]
    del_tx.start_codon_positions = [1001, 1002, 1003]
    del_tx.stop_codon_positions = [del_tx.end - 2, del_tx.end - 1, del_tx.end]
    del_tx.coding_sequence_position_ranges = [(1001, del_tx.end)]
    del_tx.exon_intervals = [(1001, del_tx.end)]
    del_tx.last_stop_codon_spliced_offset = len(del_tx.sequence) - 1
    del_tx.stop_codon_spliced_offsets = list(range(len(del_tx.sequence) - 3, len(del_tx.sequence)))

    del_anchor = first[-1]
    del_lit = Variant("1", 1030, del_anchor + del_ref_bases, del_anchor, genome=del_genome)
    del_sv = StructuralVariant(
        "1",
        1030,
        "DEL",
        end=1030 + 200,
        affected_start=1031,
        ref=del_anchor,
        alt="<DEL>",
        genome=del_genome,
    )
    del_bam = _write_indexed_bam(
        tmp_path / "del200.bam",
        "1",
        10_000,
        [
            dict(qname=f"d{i}", pos0=1000, cigar=f"{len(first)}M200D{len(last)}M", seq=first + last)
            for i in range(4)
        ],
    )
    r_del_lit, = run_isovar([del_lit], del_bam, nc_orf_catalog=None)
    r_del_sv, = run_isovar([del_sv], del_bam, nc_orf_catalog=None)
    _assert_equivalent_isovar_results(r_del_lit, r_del_sv)
    assert len(run_isovar([del_lit, del_sv], del_bam, nc_orf_catalog=None)) == 1
