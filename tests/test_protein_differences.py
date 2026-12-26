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

"""Tests for unified per-interval protein difference provenance (#763)."""

from dataclasses import dataclass
import pysam
from orfdata import ReferenceContext as ProteomeReferenceContext
from varcode import Variant

from isovar import (
    AlleleRead,
    IsovarResult,
    ProteinSequence,
    export_protein_hypotheses,
    format_protein_differences,
    protein_difference_from_junction,
    run_isovar,
    summarize_protein_differences,
    to_proteome,
)
from isovar.dna import reverse_complement_dna
from isovar.genetic_code import translate_cdna
from isovar.known_variants import KnownVariants
from isovar.protein_reporting import protein_report_record
from isovar.read_evidence import ReadEvidence
from isovar.reference_context import ReferenceContext
from isovar.translation import Translation
from isovar.variant_orf import VariantORF
from isovar.variant_sequence import VariantSequence
from tests.genomes_for_testing import grch38
from tests.test_phasing_and_mnv_regressions import (
    _transcript_spliced_read_segments,
    _write_synthetic_bam,
)


@dataclass(frozen=True)
class _FakeGene:
    id: str = "ENSG_FAKE"
    name: str = "FAKE"


@dataclass(frozen=True)
class _FakeTranscript:
    id: str = "ENST_FAKE"
    name: str = "FAKE-201"
    gene: _FakeGene = _FakeGene()
    contig: str = "1"
    start: int = 100
    end: int = 150
    strand: str = "+"

    def spliced_offset(self, position):
        return position - self.start


def _synthetic_result(
        ref_before,
        ref_at,
        ref_after,
        obs_before,
        obs_at,
        obs_after,
        *,
        offset=0,
        focal_start=None,
        co_somatic=(),
        germline=(),
):
    """Build a self-contained plus-strand IsovarResult for arbitrary nucleotide edits."""
    tx = _FakeTranscript(end=100 + len(ref_before) + len(ref_at) + len(ref_after))
    pos = (100 + len(ref_before)) if focal_start is None else focal_start
    focal = Variant("1", pos, ref_at, obs_at, normalize_contig_names=False)
    obs_cdna = obs_before + obs_at + obs_after
    obs_aa, obs_stop = translate_cdna(obs_cdna[offset:], translation_table=1)
    ref_cdna = ref_before + ref_at + ref_after
    ref_aa, _ = translate_cdna(ref_cdna[offset:], translation_table=1)

    mut_start = max(0, (len(obs_before) - offset) // 3)
    mut_end = min(len(obs_aa), mut_start + max(1, (len(obs_at) + 2) // 3))
    read = AlleleRead(
        obs_before, obs_at, obs_after, "read_0",
        source_alignments=[(("rg", "read_0", 0), None)],
    )
    vseq = VariantSequence(obs_before, obs_at, obs_after, [read])
    context = ReferenceContext(
        strand="+",
        sequence_before_variant_locus=ref_before,
        sequence_at_variant_locus=ref_at,
        sequence_after_variant_locus=ref_after,
        offset_to_first_complete_codon=offset,
        contains_start_codon=(offset == 0),
        overlaps_start_codon=(offset == 0),
        contains_five_prime_utr=(offset > 0),
        amino_acids_before_variant=ref_aa[:mut_start],
        variant=focal,
        transcripts=[tx],
    )
    orf = VariantORF(
        cdna_sequence=obs_cdna,
        offset_to_first_complete_codon=offset,
        variant_cdna_interval_start=len(obs_before),
        variant_cdna_interval_end=len(obs_before) + len(obs_at),
        reference_cdna_sequence_before_variant=ref_before,
        reference_cdna_sequence_after_variant=ref_after,
        num_mismatches_before_variant=int(obs_before != ref_before),
        num_mismatches_after_variant=int(obs_after != ref_after),
    )
    translation = Translation(
        amino_acids=obs_aa,
        contains_mutation=(obs_aa != ref_aa or obs_stop != (len(ref_cdna) % 3 == 0)),
        mutation_start_idx=mut_start,
        mutation_end_idx=mut_end,
        ends_with_stop_codon=obs_stop,
        frameshift=(len(ref_at) % 3 != len(obs_at) % 3),
        untrimmed_variant_sequence=vseq,
        reference_context=context,
        variant_orf=orf,
    )
    known = KnownVariants(somatic=[focal, *co_somatic], germline=list(germline))
    protein = ProteinSequence.from_translations([translation], known)
    evidence = ReadEvidence(
        trimmed_base1_start=pos, trimmed_ref=ref_at, trimmed_alt=obs_at,
        ref_reads=[], alt_reads=[read], other_reads=[],
    )
    return IsovarResult(
        variant=focal,
        predicted_effect=None,
        read_evidence=evidence,
        sorted_protein_sequences=[protein],
    )


def test_ptbp3_same_codon_mnv_reports_somatic_co_somatic_interaction(tmp_path):
    """#763: COLO829 PTBP3 CCT>TTT marks P>F as a same_codon somatic+co_somatic interaction."""
    v1 = Variant("9", 112297849, "G", "A", genome=grch38)
    v2 = Variant("9", 112297850, "G", "A", genome=grch38)
    tid = "ENST00000458258"
    tx = grch38.transcript_by_id(tid)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v1, v2], flank_exons=1)
    bam_path = _write_synthetic_bam(tmp_path / "ptbp3_diff.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v1, v2], bam, transcript_id_whitelist={tid})
    res = next(r for r in results if r.variant == v1)

    summary = res.top_protein_differences
    assert summary["provenance_status"] == "complete"
    assert summary["causes_present"] == ["somatic", "co_somatic"]
    assert summary["interactions_present"] == ["same_codon"]
    assert summary["cis_composite_causes"] == ["somatic", "co_somatic"]
    diff, = summary["differences"]
    assert diff["kind"] == "substitution"
    assert diff["ref_amino_acids"] == "P"
    assert diff["alt_amino_acids"] == "F"
    assert diff["causes"] == ["somatic", "co_somatic"]
    assert diff["interaction"] == "same_codon"
    assert set(diff["source_variants"]) == {v1.short_description, v2.short_description}

    # Flat tabular record columns
    rec = res.to_record()
    assert rec["top_protein_difference_causes"] == "somatic;co_somatic"
    assert rec["top_protein_difference_interactions"] == "same_codon"
    assert "P>F[somatic+co_somatic:same_codon]" in rec["top_protein_differences"]

    # JSON export + report record + ORFdata Proteome passthrough
    exported = export_protein_hypotheses([res], sample_id="COLO829", source="RNA")
    hyp, = exported["events"][0]["protein_hypotheses"]
    assert hyp["difference_summary"] == summary
    assert hyp["translations"][0]["reference_comparison"]["protein_differences"] == summary["differences"]
    report = protein_report_record(hyp, "PTBP3")
    assert report["difference_causes"] == "somatic;co_somatic"
    assert report["difference_interactions"] == "same_codon"
    assert "P>F[somatic+co_somatic:same_codon]" in report["protein_differences"]

    proteome = to_proteome(
        [res], sample_id="COLO829", source="RNA",
        reference=ProteomeReferenceContext(9606, "human", "GRCh38", "Ensembl", str(grch38.release)),
    )
    hyp_records = [r for r in proteome.records if r.kind == "hypothesis"]
    assert list(hyp_records[0].payload["difference_summary"]["interactions_present"]) == ["same_codon"]


def test_prc1_cis_germline_reports_composite_haplotype_and_unexplained_when_omitted(tmp_path):
    """#763: COLO829 PRC1 G507E (somatic) + Y511C (germline) marks both causes + cis_haplotype."""
    v_som = Variant("15", 90970456, "C", "T", genome=grch38)
    v_germ = Variant("15", 90970444, "T", "C", genome=grch38)
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    contig, ref_start, cigar, seq = _transcript_spliced_read_segments(tx, [v_som, v_germ], flank_exons=0)
    bam_path = _write_synthetic_bam(tmp_path / "prc1_diff.bam", contig, ref_start, cigar, seq)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        with_germ, = run_isovar([v_som], bam, transcript_id_whitelist={tid}, germline_variants=[v_germ])
    with pysam.AlignmentFile(str(bam_path)) as bam:
        without_germ, = run_isovar([v_som], bam, transcript_id_whitelist={tid})

    s_with = with_germ.top_protein_differences
    assert s_with["provenance_status"] == "complete"
    assert s_with["causes_present"] == ["somatic", "germline"]
    assert s_with["interactions_present"] == ["cis_haplotype"]
    assert s_with["cis_composite_causes"] == ["somatic", "germline"]
    d_som, d_germ = s_with["differences"]
    assert (d_som["ref_amino_acids"], d_som["alt_amino_acids"], d_som["causes"]) == ("G", "E", ["somatic"])
    assert (d_germ["ref_amino_acids"], d_germ["alt_amino_acids"], d_germ["causes"]) == ("Y", "C", ["germline"])
    assert d_germ["aa_interval"][0] - d_som["aa_interval"][0] == 4

    rec = with_germ.to_record()
    assert rec["top_protein_difference_causes"] == "somatic;germline"
    assert rec["top_protein_difference_interactions"] == "cis_haplotype"
    assert "G>E[somatic]" in rec["top_protein_differences"]
    assert "Y>C[germline]" in rec["top_protein_differences"]

    # Without germline_variants, Y511C is explicitly marked unexplained.
    s_without = without_germ.top_protein_differences
    assert s_without["provenance_status"] == "unexplained_present"
    assert s_without["causes_present"] == ["somatic", "unexplained"]
    assert s_without["differences"][1]["causes"] == ["unexplained"]


def test_inframe_somatic_and_germline_deletions_are_attributed():
    """#763: deletions (alt_bases == '') are no longer dropped from provenance."""
    # Reference: ATG GCT AAA GAC GAA TAA (M A K D E *)
    # Focal somatic SNV: GCT -> GAT (A->D, pos 104); downstream germline 3-bp deletion removes AAA (K, pos 106).
    germ_del = Variant("1", 106, "AAA", "", normalize_contig_names=False)
    res = _synthetic_result(
        ref_before="ATGG", ref_at="C", ref_after="TAAAGACGAATAA",
        obs_before="ATGG", obs_at="A", obs_after="TGACGAATAA",
        focal_start=104,
        germline=[germ_del],
    )
    summary = res.top_protein_differences
    assert summary["provenance_status"] == "complete"
    assert summary["causes_present"] == ["somatic", "germline"]
    assert summary["interactions_present"] == ["cis_haplotype"]
    d_sub, d_del = summary["differences"]
    assert d_sub["kind"] == "substitution"
    assert (d_sub["ref_amino_acids"], d_sub["alt_amino_acids"], d_sub["causes"]) == ("A", "D", ["somatic"])
    assert d_del["kind"] == "deletion"
    assert (d_del["ref_amino_acids"], d_del["alt_amino_acids"], d_del["causes"]) == ("K", "", ["germline"])
    assert d_del["source_variants"] == [germ_del.short_description]


def test_frameshift_tail_marks_downstream_germline_interaction():
    """#763: frameshift tails carry somatic cause and mark downstream variants as frameshift_x_variant."""
    # Reference: ATG GCT AAA GAC GAA TTT GGG TAA (M A K D E F G *)
    # Focal 1-bp deletion at pos 106 (removes first A of AAA) -> frameshift tail!
    # Downstream germline SNV at pos 113 (G->C in GAA) sits inside the shifted frame.
    germ_snv = Variant("1", 112, "G", "C", normalize_contig_names=False)
    res = _synthetic_result(
        ref_before="ATGGCT", ref_at="A", ref_after="AAGACGAATTTGGGTAA",
        obs_before="ATGGCT", obs_at="", obs_after="AAGACCAATTTGGGTAA",
        focal_start=106,
        germline=[germ_snv],
    )
    summary = res.top_protein_differences
    assert summary["causes_present"] == ["somatic", "germline"]
    assert "frameshift_x_variant" in summary["interactions_present"]
    tail_diffs = [d for d in summary["differences"] if d["kind"] == "frameshift_tail"]
    assert any(d["causes"] == ["somatic"] and d["interaction"] == "none" for d in tail_diffs)
    assert any(
        d["causes"] == ["somatic", "germline"] and d["interaction"] == "frameshift_x_variant"
        for d in tail_diffs
    )


def test_cis_frameshift_rescue_marks_frameshift_x_variant_and_resyncs_downstream(tmp_path):
    """#763: cis 1-bp del + 1-bp ins marks the rescued 4-aa block as frameshift_x_variant."""
    tid = "ENST00000394249"
    tx = grch38.transcript_by_id(tid)
    exon = next(e for e in tx.exons if e.start <= 90970456 <= e.end)
    ref_del = reverse_complement_dna(tx.sequence[tx.spliced_offset(90970460)])
    ref_ins = reverse_complement_dna(tx.sequence[tx.spliced_offset(90970450)])
    v_del = Variant("15", 90970460, ref_del, "", genome=grch38)
    v_ins = Variant("15", 90970450, ref_ins, ref_ins + "A", genome=grch38)

    s0 = tx.spliced_offset(exon.end)
    s1 = tx.spliced_offset(exon.start) + 1
    exon_ref = reverse_complement_dna(tx.sequence[s0:s1])
    i_ins = 90970450 - exon.start
    i_del = 90970460 - exon.start
    mut_seq = exon_ref[:i_ins + 1] + "A" + exon_ref[i_ins + 1:i_del] + exon_ref[i_del + 1:]
    cigar = f"{i_ins + 1}M1I{i_del - (i_ins + 1)}M1D{len(exon_ref) - (i_del + 1)}M"
    bam_path = _write_synthetic_bam(
        tmp_path / "prc1_fs_rescue_diff.bam", tx.contig, exon.start - 1, cigar, mut_seq
    )

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = run_isovar([v_del, v_ins], bam, transcript_id_whitelist={tid})
    res = next(r for r in results if r.variant == v_del)
    summary = res.top_protein_differences
    assert summary["provenance_status"] == "complete"
    assert summary["causes_present"] == ["somatic", "co_somatic"]
    assert summary["interactions_present"] == ["frameshift_x_variant"]
    diff, = summary["differences"]
    assert diff["ref_amino_acids"] == "FGGT"
    assert diff["alt_amino_acids"] == "LEGS"
    assert diff["interaction"] == "frameshift_x_variant"
    assert set(diff["source_variants"]) == {v_del.short_description, v_ins.short_description}


def test_stop_gain_and_stop_loss_provenance():
    """#763: stop_gain and stop_loss emit explicit differences with their source cause."""
    # Stop gain: ATG AAA CAA CCC TAA (M K Q P *) -> CAA > TAA (Q > *)
    stop_gain_res = _synthetic_result(
        ref_before="ATGAAA", ref_at="C", ref_after="AACCCTAA",
        obs_before="ATGAAA", obs_at="T", obs_after="AACCCTAA",
        focal_start=106,
    )
    sg_summary = stop_gain_res.top_protein_differences
    diff, = sg_summary["differences"]
    assert diff["kind"] == "stop_gain"
    assert (diff["ref_amino_acids"], diff["alt_amino_acids"], diff["causes"]) == ("Q", "*", ["somatic"])

    # Stop loss: ATG AAA TAA CCC GGT TAA (M K *) -> TAA > CAA (reads through Q P G *)
    stop_loss_res = _synthetic_result(
        ref_before="ATGAAA", ref_at="T", ref_after="AACCCGGTTAA",
        obs_before="ATGAAA", obs_at="C", obs_after="AACCCGGTTAA",
        focal_start=106,
    )
    sl_summary = stop_loss_res.top_protein_differences
    sl_diff, = sl_summary["differences"]
    assert sl_diff["kind"] == "stop_loss"
    assert sl_diff["ref_amino_acids"] == "*"
    assert sl_diff["alt_amino_acids"] == "QPG"
    assert sl_diff["causes"] == ["somatic"]


def test_splice_and_sv_junction_differences_share_unified_schema():
    """#763: splice and SV junctions construct the exact same ProteinDifference schema."""
    splice_diff = protein_difference_from_junction(
        kind="splice_junction",
        aa_interval=[12, 24],
        causes=["somatic", "splicing"],
        source_event_ids=["evt_splice_1"],
        source_variants=["chr15 g.100G>A"],
    )
    sv_diff = protein_difference_from_junction(
        kind="sv_junction",
        aa_interval=[30, 50],
        source_event_ids=["sv_fusion_1"],
    )
    assert splice_diff["interaction"] == "splice_x_variant"
    assert sv_diff["causes"] == ["structural_variant"]
    assert sv_diff["interaction"] == "none"

    summary = summarize_protein_differences([splice_diff, sv_diff])
    assert summary["causes_present"] == ["somatic", "splicing", "structural_variant"]
    assert "splice_x_variant" in summary["interactions_present"]
    assert "cis_haplotype" in summary["interactions_present"]
    formatted = format_protein_differences(summary)
    assert "12-24:splice_junction[somatic+splicing:splice_x_variant]" in formatted
    assert "30-50:sv_junction[structural_variant]" in formatted


def test_five_prime_utr_indel_keeps_reference_window_and_differences_in_frame(tmp_path):
    """#981: A 5' UTR deletion before ATG shifts obs offset without shifting reference frame."""
    tid = "ENST00000275493"  # GRCh38 EGFR-001 (+ strand, 5' UTR + ATG in exon 1)
    tx = grch38.transcript_by_id(tid)
    start_idx = min(tx.start_codon_spliced_offsets)
    exon1 = tx.exons[0]
    assert tx.strand == "+" and start_idx >= 30

    # Place a 1-bp deletion 12 nt upstream of ATG (strictly in 5' UTR) and
    # a somatic missense SNV in codon 4 (12 nt downstream of ATG).
    del_cdna = start_idx - 12
    snv_cdna = start_idx + 12
    del_pos = exon1.start + del_cdna
    snv_pos = exon1.start + snv_cdna

    snv_ref = tx.sequence[snv_cdna]
    snv_alt = "A" if snv_ref != "A" else "G"
    v_utr_del = Variant(tx.contig, del_pos - 1, tx.sequence[del_cdna - 1 : del_cdna + 1], tx.sequence[del_cdna - 1], genome=grch38)
    v_som = Variant(tx.contig, snv_pos, snv_ref, snv_alt, genome=grch38)

    # Read spans [start_idx - 25, start_idx + 60) inside exon 1 with 1-bp 5' UTR deletion.
    win_start = start_idx - 25
    win_end = min(len(exon1), start_idx + 60)
    ref_slice = tx.sequence[win_start:win_end]
    rel_del = del_cdna - win_start
    rel_snv = snv_cdna - win_start
    mut_seq = (
        ref_slice[:rel_del]
        + ref_slice[rel_del + 1 : rel_snv]
        + snv_alt
        + ref_slice[rel_snv + 1 :]
    )
    cigar = f"{rel_del}M1D{len(ref_slice) - rel_del - 1}M"
    bam_path = _write_synthetic_bam(
        tmp_path / "egfr_5utr_del.bam",
        tx.contig,
        exon1.start - 1 + win_start,
        cigar,
        mut_seq,
    )

    with pysam.AlignmentFile(str(bam_path)) as bam:
        (res,) = run_isovar(
            [v_som],
            bam,
            transcript_id_whitelist={tid},
            germline_variants=[v_utr_del],
            nc_orf_catalog=False,
        )

    assert res.top_protein_sequence is not None
    expected_ref_prefix = tx.protein_sequence[:10]
    assert res.top_protein_sequence.amino_acids.startswith(expected_ref_prefix[:4])
    exported = export_protein_hypotheses([res], sample_id="egfr", source="egfr.bam")
    comp = exported["events"][0]["protein_hypotheses"][0]["translations"][0]["reference_comparison"]
    assert comp["reference_protein_window"].startswith(expected_ref_prefix)
    assert comp["annotation_comparison"]["status"] == "amino_acid_divergent"

    summary = res.top_protein_differences
    assert summary is not None
    assert summary["provenance_status"] == "complete"
    assert all(d["kind"] != "frameshift_tail" for d in summary["differences"])
    assert len(summary["differences"]) == 1
    diff = summary["differences"][0]
    assert diff["kind"] == "substitution"
    assert diff["aa_interval"] == [4, 5]
    assert diff["ref_aa_interval"] == [4, 5]
    assert diff["causes"] == ["somatic"]
