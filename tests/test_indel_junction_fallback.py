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

"""Regression tests for evidence-gated indel junction fallback, unified ranking, and native SV budget filtering (#1085 PR B)."""

from types import SimpleNamespace

import pysam
import pytest
from varcode import StructuralVariant, Variant

from isovar import ProteinSequenceCreator, ReadCollector, run_isovar
from isovar.allele_read import AlleleRead
from isovar.filtering import apply_filters
from isovar.read_evidence import ReadEvidence
from isovar.sv_integration import SVReferenceContext, SVTranslation, group_and_rank_sv_proteins


def _make_two_exon_coding_genome():
    """Two-exon coding gene on chr1(+) with a 200 bp intron for retained-intron and <50 bp indel tests."""
    # Exon 1: 1-based [1001, 1120] (120 bp = 40 codons)
    exon1_codons = [
        "ATG", "GCT", "GAA", "CCG", "ATC", "GGT", "TAC", "CAG", "TTG", "CGT",
        "ACT", "GCA", "TTT", "CCA", "GAT", "AGC", "TGG", "CAC", "GTG", "AAG",
        "GAC", "CTG", "AAT", "CGC", "TTC", "GAG", "TAC", "ATC", "CAG", "CCT",
        "GGA", "CAT", "CTG", "TTC", "AAG", "GAC", "CCG", "ATT", "CGT", "GAG",
    ]
    exon1 = "".join(exon1_codons)
    assert len(exon1) == 120
    # Intron 1: 1-based [1121, 1320] (200 bp, GT..AG with non-stop codons so retained-intron translates if allowed)
    intron1 = "GT" + ("GCAACT" * 32) + "GCAGGC"
    assert len(intron1) == 200
    # Exon 2: 1-based [1321, 1410] (90 bp = 30 codons ending with TAA)
    exon2_codons = [
        "CTG", "AAG", "GAT", "CCG", "TAC", "ATC", "GCT", "CAG", "TTC", "CGT",
        "ACT", "GCA", "GAG", "CCA", "ATG", "AGC", "TGG", "CAC", "GTG", "AAG",
        "GAC", "CTG", "AAT", "CGC", "TTC", "GAG", "TAC", "ATC", "CAG", "TAA",
    ]
    exon2 = "".join(exon2_codons)
    assert len(exon2) == 90

    full_chr = ("A" * 1000) + exon1 + intron1 + exon2 + ("T" * 1000)
    cdna = exon1 + exon2

    ex1 = SimpleNamespace(start=1001, end=1120, contig="1", strand="+")
    ex2 = SimpleNamespace(start=1321, end=1410, contig="1", strand="+")

    def spliced_offset(pos: int) -> int:
        if 1001 <= pos <= 1120:
            return pos - 1001
        if 1321 <= pos <= 1410:
            return 120 + (pos - 1321)
        raise ValueError(f"Position {pos} is not exonic")

    tx = SimpleNamespace(
        id="ENST_INDEL2EX",
        name="INDEL2EX-001",
        gene_id="ENSG_INDEL2EX",
        gene_name="INDEL2EX",
        contig="1",
        strand="+",
        on_backward_strand=False,
        start=1001,
        end=1410,
        exons=[ex1, ex2],
        exon_intervals=[(1001, 1120), (1321, 1410)],
        sequence=cdna,
        contains_start_codon=True,
        contains_stop_codon=True,
        start_codon_complete=True,
        stop_codon_complete=True,
        first_start_codon_spliced_offset=0,
        last_stop_codon_spliced_offset=len(cdna) - 1,
        start_codon_positions=[1001, 1002, 1003],
        start_codon_spliced_offsets=[0, 1, 2],
        stop_codon_positions=[1408, 1409, 1410],
        stop_codon_spliced_offsets=[len(cdna) - 3, len(cdna) - 2, len(cdna) - 1],
        coding_sequence_position_ranges=[(1001, 1120), (1321, 1410)],
        complete=True,
        biotype="protein_coding",
        is_protein_coding=True,
        coding_sequence=cdna[:-3],
        protein_sequence="M" + ("A" * ((len(cdna) - 6) // 3)),
        spliced_offset=spliced_offset,
    )
    gene = SimpleNamespace(id="ENSG_INDEL2EX", name="INDEL2EX", transcripts=[tx])
    tx.gene = gene

    class TwoExonGenome:
        reference_name = "GRCh38"
        release = 110
        fasta = None

        def contigs(self):
            return ["1"]

        def contig_length(self, contig):
            return len(full_chr) if str(contig) == "1" else None

        def sequence(self, contig, start, end):
            if str(contig) != "1":
                raise KeyError(contig)
            return full_chr[start - 1 : end]

        def transcripts_at_locus(self, contig, start, end=None):
            lo = start
            hi = start if end is None else end
            if str(contig) == "1" and hi >= 1001 and lo <= 1410:
                return [tx]
            return []

        def genes_at_locus(self, contig, start, end=None):
            return [gene] if self.transcripts_at_locus(contig, start, end) else []

        def transcript_ids_at_locus(self, contig, start, end=None):
            return [t.id for t in self.transcripts_at_locus(contig, start, end)]

        def gene_ids_at_locus(self, contig, start, end=None):
            return [g.id for g in self.genes_at_locus(contig, start, end)]

        def transcript_by_id(self, tid):
            if tid == tx.id:
                return tx
            raise KeyError(tid)

    return TwoExonGenome(), tx, exon1, intron1, exon2


def _write_bam(tmp_path, name, segments_fn):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": 5000}],
        "RG": [{"ID": "rg1", "SM": "tumor"}],
    }
    unsorted = tmp_path / f"{name}.unsorted.bam"
    bam_path = tmp_path / f"{name}.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for seg in segments_fn(out.header):
            out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink()
    return bam_path


@pytest.mark.parametrize("evidence_mode", ["sa_split", "cigar_n", "oea_mate", "soft_clip", "compound_oea"])
def test_short_28bp_indel_recovers_mutant_protein_via_evidence_gated_junction_fallback(
    tmp_path, evidence_mode
):
    """<50 bp (28 bp) simple and compound indels recover mutant protein via junction or clip rescue."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()
    # 28 bp exonic deletion inside exon 1: anchor at 1042 (0-based 41), deleting 1-based [1043, 1070] (28 bp).
    # Left kept in exon1: exon1[:42] (1-based 1001..1042, 0-based [1000, 1042)).
    # Right kept in exon1: exon1[70:] (1-based 1071..1120, 0-based [1070, 1120)).
    del_anchor = exon1[41]
    deleted_28 = exon1[42:70]
    assert len(deleted_28) == 28
    inserted_9 = "CGAATCGGT" if evidence_mode == "compound_oea" else ""
    variant = Variant("1", 1042, del_anchor + deleted_28, del_anchor + inserted_9, genome=genome)

    left_seq = exon1[:42]  # 42 bp
    right_seq = exon1[70:114]  # 44 bp
    mut_seq = left_seq + inserted_9 + right_seq

    def make_reads(header):
        for i in range(4):
            qname = f"m_{evidence_mode}_{i}"
            if evidence_mode == "sa_split":
                # Primary covers left flank + right soft clip; supplementary covers right flank with SA tag.
                p = pysam.AlignedSegment(header)
                p.query_name = qname
                p.flag = 0
                p.reference_id = 0
                p.reference_start = 1000
                p.mapping_quality = 60
                p.cigarstring = f"{len(left_seq)}M{len(right_seq)}S"
                p.query_sequence = mut_seq
                p.query_qualities = pysam.qualitystring_to_array("I" * len(mut_seq))
                p.set_tag("RG", "rg1")
                p.set_tag("SA", f"1,1071,+,{len(left_seq)}S{len(right_seq)}M,60,0;")
                yield p

                s = pysam.AlignedSegment(header)
                s.query_name = qname
                s.flag = 0x800
                s.reference_id = 0
                s.reference_start = 1070
                s.mapping_quality = 60
                s.cigarstring = f"{len(left_seq)}S{len(right_seq)}M"
                s.query_sequence = mut_seq
                s.query_qualities = pysam.qualitystring_to_array("I" * len(mut_seq))
                s.set_tag("RG", "rg1")
                s.set_tag("SA", f"1,1001,+,{len(left_seq)}M{len(right_seq)}S,60,0;")
                yield s
            elif evidence_mode == "soft_clip":
                # Exonic 28 bp deletion represented as soft-clipped reads matching the mutant exon.
                r = pysam.AlignedSegment(header)
                r.query_name = qname
                r.flag = 0
                r.reference_id = 0
                r.reference_start = 1000
                r.mapping_quality = 60
                r.cigarstring = f"{len(left_seq)}M{len(right_seq)}S"
                r.query_sequence = mut_seq
                r.query_qualities = pysam.qualitystring_to_array("I" * len(mut_seq))
                r.set_tag("RG", "rg1")
                yield r
            elif evidence_mode == "cigar_n":
                # STAR-style CIGAR N skip representing the 28 bp deletion.
                r = pysam.AlignedSegment(header)
                r.query_name = qname
                r.flag = 0
                r.reference_id = 0
                r.reference_start = 1000
                r.mapping_quality = 60
                r.cigarstring = f"{len(left_seq)}M28N{len(right_seq)}M"
                r.query_sequence = mut_seq
                r.query_qualities = pysam.qualitystring_to_array("I" * len(mut_seq))
                r.set_tag("RG", "rg1")
                yield r
            elif evidence_mode in ("oea_mate", "compound_oea"):
                # Paired-end OEA: R1 maps up to the deletion boundary with mate unmapped; R2 is unmapped mutant.
                r1 = pysam.AlignedSegment(header)
                r1.query_name = qname
                r1.flag = 0x1 | 0x8 | 0x40
                r1.reference_id = 0
                r1.reference_start = 1000
                r1.next_reference_id = 0
                r1.next_reference_start = 1000
                r1.mapping_quality = 60
                r1.cigarstring = f"{len(left_seq)}M"
                r1.query_sequence = left_seq
                r1.query_qualities = pysam.qualitystring_to_array("I" * len(left_seq))
                r1.set_tag("RG", "rg1")
                yield r1

                r2 = pysam.AlignedSegment(header)
                r2.query_name = qname
                r2.flag = 0x1 | 0x4 | 0x80
                r2.reference_id = 0
                r2.reference_start = 1000
                r2.next_reference_id = 0
                r2.next_reference_start = 1000
                r2.mapping_quality = 0
                r2.query_sequence = mut_seq
                r2.query_qualities = pysam.qualitystring_to_array("I" * len(mut_seq))
                r2.set_tag("RG", "rg1")
                yield r2

    bam_path = _write_bam(tmp_path, f"indel28_{evidence_mode}", make_reads)

    collector = ReadCollector(soft_clips="none") if evidence_mode == "sa_split" else ReadCollector()
    results = run_isovar([variant], str(bam_path), read_collector=collector, nc_orf_catalog=None)
    assert len(results) == 1
    res = results[0]
    assert res.variant is variant
    assert res.sv_rna_within_budget is True
    if evidence_mode == "cigar_n":
        assert res.sv_rna_result is not None
        # Pure CIGAR N triggers <50 bp junction inspection and is classified as splice-ambiguous.
        relations = {
            j["relation"]
            for v in res.sv_rna_result["views"]
            for p in v["paths"]
            for j in p["junctions"]
        }
        assert "splice_ambiguous_event_junction" in relations
        assert res.top_protein_sequence is None
    elif evidence_mode == "soft_clip":
        # Local soft-clip rescue verifies the exact mutant exon sequence directly without SV fallback.
        assert res.top_protein_sequence is not None
        assert res.num_alt_fragments == 4
    else:
        assert res.sv_rna_result is not None
        assert res.filter_values["sv_rna_within_budget"] is True
        assert res.top_protein_sequence is not None
        assert res.num_alt_fragments == 4


def test_unexpressed_12bp_exonic_deletion_with_retained_intron_reads_produces_zero_proteins(tmp_path):
    """Exp 2 Case B regression: unexpressed 12 bp deletion with WT retained-intron reads yields 0 proteins."""
    genome, _tx, exon1, intron1, _exon2 = _make_two_exon_coding_genome()
    # Unexpressed 12 bp exonic deletion inside exon 1 (1-based 1043..1054).
    anchor = exon1[41]
    deleted_12 = exon1[42:54]
    assert len(deleted_12) == 12
    variant = Variant("1", 1042, anchor + deleted_12, anchor, genome=genome)

    # Wild-type retained-intron reads spanning exon1 into intron1 (100% reference at the 12 bp deletion).
    wt_ri_seq = exon1[20:] + intron1[:60]  # 160 bp unspliced WT read crossing exon1/intron1 boundary
    # Case 1: Pure WT retained-intron reads (quiet at the 12 bp deletion).
    def make_quiet_ri_reads(header):
        for i in range(5):
            r = pysam.AlignedSegment(header)
            r.query_name = f"wt_ri_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1020
            r.mapping_quality = 60
            r.cigarstring = f"{len(wt_ri_seq)}M"
            r.query_sequence = wt_ri_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(wt_ri_seq))
            r.set_tag("RG", "rg1")
            yield r

    quiet_bam = _write_bam(tmp_path, "exp2_quiet_ri", make_quiet_ri_reads)
    quiet_res, = run_isovar([variant], str(quiet_bam), nc_orf_catalog=None)
    assert quiet_res.top_protein_sequence is None
    assert quiet_res.sorted_protein_sequences == []
    assert quiet_res.sv_rna_result is None  # quiet locus never even entered junction fallback

    # Case 2: Same WT retained-intron reads PLUS a local decoy SA-tagged read overlapping the
    # deletion so junction fallback IS entered — bounded literal fallback MUST run event-linked
    # ONLY (include_regional_candidates=False, include_retained_introns=False), emit 0 proteins,
    # and leave sv_rna_result as None when no matching literal junction is found (#1155).
    def make_triggered_ri_reads(header):
        yield from make_quiet_ri_reads(header)
        decoy = pysam.AlignedSegment(header)
        decoy.query_name = "decoy_sa"
        decoy.flag = 0
        decoy.reference_id = 0
        decoy.reference_start = 1020
        decoy.mapping_quality = 60
        decoy.cigarstring = "40M20S"
        decoy.query_sequence = exon1[20:60] + ("CGTAGCTAGCATGCTAGCTA")
        decoy.query_qualities = pysam.qualitystring_to_array("I" * 60)
        decoy.set_tag("RG", "rg1")
        decoy.set_tag("SA", "1,1500,+,40S20M,60,0;")
        yield decoy

    triggered_bam = _write_bam(tmp_path, "exp2_triggered_ri", make_triggered_ri_reads)
    triggered_res, = run_isovar([variant], str(triggered_bam), nc_orf_catalog=None)
    assert triggered_res.sv_rna_result is None
    assert triggered_res.top_protein_sequence is None
    assert triggered_res.sorted_protein_sequences == []


def test_zero_extra_bam_fetches_on_snvs_and_quiet_short_indels(tmp_path):
    """SNVs (even with clips/SA) and quiet or unexpressed short indels perform zero extra BAM seeks."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()

    # Build a BAM with:
    # - Expressed WT 100 bp reads around exon 1 (pos 1001..1100) including a poly-A soft-clip at pos 1042
    #   and an SA-tagged read at SNV pos 1015.
    # - ZERO reads in exon 2 (pos 1321..1410) for unexpressed short indels + SNV.
    def make_reads(header):
        for i in range(4):
            r = pysam.AlignedSegment(header)
            r.query_name = f"wt_ex1_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1000
            r.mapping_quality = 60
            r.cigarstring = "100M"
            r.query_sequence = exon1[:100]
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            r.set_tag("RG", "rg1")
            yield r
        # Decoy SA-tagged read overlapping ONLY the SNV at pos 1015 (not pos 1042):
        # single-base SNVs must NEVER do junction fallback even with SA tags!
        sa_snv = pysam.AlignedSegment(header)
        sa_snv.query_name = "sa_at_snv"
        sa_snv.flag = 0
        sa_snv.reference_id = 0
        sa_snv.reference_start = 1000
        sa_snv.mapping_quality = 60
        sa_snv.cigarstring = "25M25S"
        sa_snv.query_sequence = exon1[:25] + ("GCTAGCATGC" * 2 + "GCTAG")
        sa_snv.query_qualities = pysam.qualitystring_to_array("I" * 50)
        sa_snv.set_tag("RG", "rg1")
        sa_snv.set_tag("SA", "1,1350,+,25S25M,60,0;")
        yield sa_snv
        # Poly-A tail soft-clip right at pos 1042 (technical clip must be screened out, no extra seek!)
        polya = pysam.AlignedSegment(header)
        polya.query_name = "polya_clip"
        polya.flag = 0
        polya.reference_id = 0
        polya.reference_start = 1000
        polya.mapping_quality = 60
        polya.cigarstring = "42M24S"
        polya.query_sequence = exon1[:42] + ("A" * 24)
        polya.query_qualities = pysam.qualitystring_to_array("I" * 66)
        polya.set_tag("RG", "rg1")
        yield polya

    bam_path = _write_bam(tmp_path, "quiet_loci", make_reads)

    # Variants spaced >5 kb apart or tested individually so every BAM fetch is counted cleanly.
    snv_with_sa = Variant("1", 1015, exon1[14], "T" if exon1[14] != "T" else "A", genome=genome)
    quiet_del_12 = Variant("1", 1042, exon1[41:54], exon1[41], genome=genome)
    quiet_ins_12 = Variant("1", 1042, exon1[41], exon1[41] + "GCTAGCATGCAT", genome=genome)
    quiet_del_28 = Variant("1", 1042, exon1[41:70], exon1[41], genome=genome)
    unexpr_snv = Variant("1", 1350, "A", "G", genome=genome)
    unexpr_del_12 = Variant("1", 1350, "CTG" * 4 + "A", "C", genome=genome)
    unexpr_ins_12 = Variant("1", 1350, "C", "C" + "GCTAGCATGCAT", genome=genome)
    unexpr_compound_12 = Variant("1", 1350, "CTGAAGGATCCG", "CGCTAGCA", genome=genome)

    class CountingAlignmentFile:
        """Thin wrapper over a real pysam.AlignmentFile counting every fetch() call."""

        def __init__(self, inner):
            self._inner = inner
            self.fetch_calls = []

        def fetch(self, *args, **kwargs):
            self.fetch_calls.append((args, kwargs))
            return self._inner.fetch(*args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    for variant in (
        snv_with_sa,
        quiet_del_12,
        quiet_ins_12,
        quiet_del_28,
        unexpr_snv,
        unexpr_del_12,
        unexpr_ins_12,
        unexpr_compound_12,
    ):
        with pysam.AlignmentFile(str(bam_path), "rb") as raw_bam:
            counting_bam = CountingAlignmentFile(raw_bam)
            res, = run_isovar([variant], counting_bam, nc_orf_catalog=None)
            assert res.sv_rna_result is None
            assert len(counting_bam.fetch_calls) == 1, (
                f"Expected exactly 1 local BAM fetch for {variant}, got {counting_bam.fetch_calls}"
            )


def test_apply_filters_natively_preserves_sv_rna_within_budget_and_unified_ranking(tmp_path):
    """apply_filters evaluates IsovarResult.sv_rna_within_budget natively; SV ranking shares ProteinSequenceCreator."""
    genome, tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()

    # Build a small SV BAM and trigger budget_exceeded via max_scanned_records=1.
    def make_reads(header):
        for i in range(4):
            r = pysam.AlignedSegment(header)
            r.query_name = f"r_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1000
            r.mapping_quality = 60
            r.cigarstring = "80M"
            r.query_sequence = exon1[:80]
            r.query_qualities = pysam.qualitystring_to_array("I" * 80)
            r.set_tag("RG", "rg1")
            yield r

    bam_path = _write_bam(tmp_path, "budget_sv", make_reads)
    sv = StructuralVariant("1", 1040, "DEL", end=2200, genome=genome)
    stopped, = run_isovar(
        [sv],
        str(bam_path),
        nc_orf_catalog=None,
        sv_options={"max_scanned_records": 1},
        filter_thresholds={},
        filter_flags=[],
    )
    assert stopped.sv_rna_within_budget is False
    assert stopped.filter_values["sv_rna_within_budget"] is False
    assert stopped.passes_all_filters is False

    # Re-evaluating apply_filters with arbitrary thresholds/flags (including empty!) preserves False natively.
    re_empty = apply_filters(stopped, filter_thresholds={}, filter_flags=[])
    assert re_empty.sv_rna_within_budget is False
    assert re_empty.filter_values["sv_rna_within_budget"] is False
    assert re_empty.passes_all_filters is False

    re_custom = apply_filters(
        stopped,
        filter_thresholds={"min_num_alt_reads": 0},
        filter_flags=["not_has_mutant_protein_sequence_from_rna"],
    )
    assert re_custom.filter_values["min_num_alt_reads"] is True
    assert re_custom.filter_values["not_has_mutant_protein_sequence_from_rna"] is True
    assert re_custom.filter_values["sv_rna_within_budget"] is False
    assert re_custom.passes_all_filters is False

    # Non-SV result has sv_rna_within_budget == True as a native boolean property,
    # without adding "sv_rna_within_budget" to filter_values unless requested.
    snv = Variant("1", 1015, exon1[14], "T" if exon1[14] != "T" else "A", genome=genome)
    snv_res, = run_isovar([snv], str(bam_path), nc_orf_catalog=None)
    assert snv_res.sv_rna_within_budget is True
    assert "sv_rna_within_budget" not in snv_res.filter_values
    explicit_flag = apply_filters(snv_res, filter_flags=["sv_rna_within_budget"])
    assert explicit_flag.filter_values["sv_rna_within_budget"] is True

    # Unified SV ranking shares ProteinSequenceCreator preference ("support" vs "balanced").
    reads_10 = tuple(
        AlleleRead(prefix="", allele="A", suffix="", name=f"f{i}", source_alignments=((("", f"f{i}", 0), True),))
        for i in range(10)
    )
    reads_9 = reads_10[:9]
    short_10 = SVTranslation(
        amino_acids="M" + ("A" * 24),
        contains_mutation=True,
        mutation_start_idx=12,
        mutation_end_idx=25,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATG" + ("GCT" * 24),
        reads=reads_10,
        reference_context=SVReferenceContext(transcripts=(tx,)),
        event_id="ev",
        view_id="1-forward",
        path_id="p_short",
        reading_frame_keys=[("1-forward", 0, 1)],
    )
    long_9 = SVTranslation(
        amino_acids="M" + ("A" * 44),
        contains_mutation=True,
        mutation_start_idx=12,
        mutation_end_idx=45,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATG" + ("GCT" * 44),
        reads=reads_9,
        reference_context=SVReferenceContext(transcripts=(tx,)),
        event_id="ev",
        view_id="1-forward",
        path_id="p_long",
        reading_frame_keys=[("1-forward", 0, 1)],
    )
    balanced_creator = ProteinSequenceCreator(
        protein_sequence_preference="balanced",
        protein_context_peptide_length=25,
        min_protein_sequence_support_fraction=0.85,
        max_protein_sequences_per_variant=1,
    )
    support_creator = ProteinSequenceCreator(
        protein_sequence_preference="support",
        max_protein_sequences_per_variant=1,
    )
    balanced_top = group_and_rank_sv_proteins(
        [short_10, long_9], max_protein_sequences=1, protein_sequence_creator=balanced_creator
    )
    support_top = group_and_rank_sv_proteins(
        [short_10, long_9], max_protein_sequences=1, protein_sequence_creator=support_creator
    )
    assert [p.amino_acids for p in balanced_top] == [long_9.amino_acids]
    assert [p.amino_acids for p in support_top] == [short_10.amino_acids]


def test_unplaced_soft_clips_at_bounded_deletion_do_not_emit_false_protein_1155(tmp_path):
    """Regression for #1155 (MAP2): unplaced soft clips near a 22 bp deletion must yield 0 proteins."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()
    anchor = exon1[41]
    deleted_22 = exon1[42:64]
    variant = Variant("1", 1042, anchor + deleted_22, anchor, genome=genome)

    # 6 reads aligning up to the deletion boundary with unrelated/bogus soft-clipped sequence
    # (mirrors real osteosarc MAP2 bulk_star_t0 emitting bogus "...RAQ" via breakpoint_clip_partner_unplaced).
    left_seq = exon1[:42]
    bogus_clip = "CGAGCCCAGTAAGTCGTACGTACGTACGTA"
    full_seq = left_seq + bogus_clip

    def make_reads(header):
        for i in range(6):
            r = pysam.AlignedSegment(header)
            r.query_name = f"map2_clip_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1000
            r.mapping_quality = 60
            r.cigarstring = f"{len(left_seq)}M{len(bogus_clip)}S"
            r.query_sequence = full_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(full_seq))
            r.set_tag("RG", "rg1")
            yield r

    bam_path = _write_bam(tmp_path, "map2_unplaced_clips", make_reads)
    res, = run_isovar([variant], str(bam_path), nc_orf_catalog=None)
    assert res.top_protein_sequence is None
    assert res.sorted_protein_sequences == []
    assert res.sv_rna_result is None


def test_wrong_insertion_sequence_and_below_coverage_floor_rejected_1155(tmp_path):
    """Regression for #1155 (KTN1): wrong insertion bases ('T' vs 'TT') and <min_coverage must yield 0 proteins."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()
    # 2 bp insertion 'TT' after base 1042.
    anchor = exon1[41]
    ins_variant = Variant("1", 1042, anchor, anchor + "TT", genome=genome)

    # Case 1: 4 reads with a 1 bp 'T' homopolymer insertion error (NOT 'TT') + a local decoy soft-clip.
    left_seq = exon1[:42]
    right_seq = exon1[42:100]
    err_seq = left_seq + "T" + right_seq

    def make_wrong_ins_reads(header):
        for i in range(4):
            r = pysam.AlignedSegment(header)
            r.query_name = f"ktn1_err_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1000
            r.mapping_quality = 60
            r.cigarstring = f"{len(left_seq)}M1I{len(right_seq)}M"
            r.query_sequence = err_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(err_seq))
            r.set_tag("RG", "rg1")
            yield r
        decoy = pysam.AlignedSegment(header)
        decoy.query_name = "ktn1_clip"
        decoy.flag = 0
        decoy.reference_id = 0
        decoy.reference_start = 1000
        decoy.mapping_quality = 60
        decoy.cigarstring = f"{len(left_seq)}M20S"
        decoy.query_sequence = left_seq + "CGTAGCTAGCATGCTAGCTA"
        decoy.query_qualities = pysam.qualitystring_to_array("I" * (len(left_seq) + 20))
        decoy.set_tag("RG", "rg1")
        yield decoy

    bam_wrong = _write_bam(tmp_path, "ktn1_wrong_ins", make_wrong_ins_reads)
    res_wrong, = run_isovar(
        [ins_variant],
        str(bam_wrong),
        protein_sequence_creator=ProteinSequenceCreator(min_variant_sequence_coverage=2),
        nc_orf_catalog=None,
    )
    assert res_wrong.top_protein_sequence is None
    assert res_wrong.sv_rna_result is None

    # Case 2: Only 1 exact SA-split read supporting a 28 bp deletion while min_variant_sequence_coverage=2.
    deleted_28 = exon1[42:70]
    del_variant = Variant("1", 1042, anchor + deleted_28, anchor, genome=genome)
    del_right = exon1[70:114]
    del_seq = left_seq + del_right

    def make_single_sa_read(header):
        p = pysam.AlignedSegment(header)
        p.query_name = "single_sa_0"
        p.flag = 0
        p.reference_id = 0
        p.reference_start = 1000
        p.mapping_quality = 60
        p.cigarstring = f"{len(left_seq)}M{len(del_right)}S"
        p.query_sequence = del_seq
        p.query_qualities = pysam.qualitystring_to_array("I" * len(del_seq))
        p.set_tag("RG", "rg1")
        p.set_tag("SA", f"1,1071,+,{len(left_seq)}S{len(del_right)}M,60,0;")
        yield p

        s = pysam.AlignedSegment(header)
        s.query_name = "single_sa_0"
        s.flag = 0x800
        s.reference_id = 0
        s.reference_start = 1070
        s.mapping_quality = 60
        s.cigarstring = f"{len(left_seq)}S{len(del_right)}M"
        s.query_sequence = del_seq
        s.query_qualities = pysam.qualitystring_to_array("I" * len(del_seq))
        s.set_tag("RG", "rg1")
        s.set_tag("SA", f"1,1001,+,{len(left_seq)}M{len(del_right)}S,60,0;")
        yield s

    bam_single = _write_bam(tmp_path, "single_sa_below_cov", make_single_sa_read)
    res_single, = run_isovar(
        [del_variant],
        str(bam_single),
        read_collector=ReadCollector(soft_clips="none"),
        protein_sequence_creator=ProteinSequenceCreator(min_variant_sequence_coverage=2),
        nc_orf_catalog=None,
    )
    assert res_single.top_protein_sequence is None
    assert res_single.sv_rna_result is None


def test_distant_sa_split_on_short_deletion_does_zero_extra_fetches_and_no_sv_rna_pollution_1155(tmp_path):
    """Regression for #1155 (FGFR3): distant SA chimeric read on a 1 bp deletion must not trigger SV fallback."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()
    anchor = exon1[41]
    deleted_1 = exon1[42]
    variant = Variant("1", 1042, anchor + deleted_1, anchor, genome=genome)

    def make_reads(header):
        for i in range(4):
            r = pysam.AlignedSegment(header)
            r.query_name = f"fgfr3_wt_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 1000
            r.mapping_quality = 60
            r.cigarstring = "100M"
            r.query_sequence = exon1[:100]
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            r.set_tag("RG", "rg1")
            yield r
        # Unrelated distant (~800 kb) SA read overlapping the 1 bp deletion locus.
        far_sa = pysam.AlignedSegment(header)
        far_sa.query_name = "distant_chimera"
        far_sa.flag = 0
        far_sa.reference_id = 0
        far_sa.reference_start = 1000
        far_sa.mapping_quality = 60
        far_sa.cigarstring = "80M20S"
        far_sa.query_sequence = exon1[:80] + ("A" * 20)
        far_sa.query_qualities = pysam.qualitystring_to_array("I" * 100)
        far_sa.set_tag("RG", "rg1")
        far_sa.set_tag("SA", "1,800000,+,80S20M,60,0;")
        yield far_sa

    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="1", LN=1000000)], RG=[dict(ID="rg1")]))
    unsorted = tmp_path / "fgfr3_unsorted.bam"
    bam_path = tmp_path / "fgfr3.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for seg in make_reads(header):
            out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))

    fetch_count = 0
    with pysam.AlignmentFile(str(bam_path)) as raw_bam:
        class _CountingBam:
            def __getattr__(self, name):
                return getattr(raw_bam, name)

            def fetch(self, *args, **kwargs):
                nonlocal fetch_count
                fetch_count += 1
                return raw_bam.fetch(*args, **kwargs)

        res, = run_isovar([variant], _CountingBam(), nc_orf_catalog=None)
    assert fetch_count == 1
    assert res.sv_rna_result is None
    assert res.top_protein_sequence is None


def test_custom_read_collector_two_arg_read_evidence_generator_compatible_1155():
    """Regression for #1155 (Topiary): subclasses overriding read_evidence_generator(self, variants, alignment_file) work."""
    genome, _tx, exon1, _intron1, _exon2 = _make_two_exon_coding_genome()
    ref_base = exon1[15]
    alt_base = "A" if ref_base != "A" else "C"
    variant = Variant("1", 1016, ref_base, alt_base, genome=genome)
    evidence = ReadEvidence(1016, ref_base, alt_base, (), (), ())

    class TwoArgReadCollector(ReadCollector):
        def read_evidence_generator(self, variants, alignment_file):
            assert list(variants) == [variant]
            yield variant, evidence

    results = run_isovar(
        [variant],
        alignment_file=object(),
        read_collector=TwoArgReadCollector(),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    assert results[0].variant == variant
    assert results[0].read_evidence == evidence
