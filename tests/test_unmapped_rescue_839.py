"""Tests for fast Tier 1 OEA + Tier 2 bam.fetch('*') k-mer rescue (#839)."""

from __future__ import annotations

import gzip
from pathlib import Path
import random
import time

import pysam
import pytest
from varcode.structural_variant import StructuralVariant

from isovar import (
    LibraryCounts,
    ProteinSequenceCreator,
    ReadCollector,
    RescueBaitIndex,
    RescueTarget,
    insertion_rescue_target,
    rescue_oea_at_loci,
    rescue_oea_unmapped_mates,
    rescue_unmapped_tail,
    rescue_viral_from_unmapped,
    run_isovar,
    screen_unmapped_read,
    sv_junction_rescue_target,
    variant_window_rescue_target,
)
from isovar.dna import reverse_complement_dna
from isovar.read_identity import fragment_ids
from tests.test_sv_integration import (
    _make_single_contig_multi_exon_genome,
    _write_bam_from_segments,
)


def _mapped(
    header: pysam.AlignmentHeader,
    name: str,
    contig: str,
    start: int,
    seq: str,
    flag: int,
    *,
    mate_contig: str | None = None,
    mate_start: int | None = None,
    rg: str = "a",
    mapq: int = 60,
) -> pysam.AlignedSegment:
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = flag
    r.reference_id = header.get_tid(contig)
    r.reference_start = start
    r.mapping_quality = mapq
    r.cigar = [(0, len(seq))]
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if mate_contig is not None:
        r.next_reference_id = header.get_tid(mate_contig)
    if mate_start is not None:
        r.next_reference_start = mate_start
    r.set_tag("RG", rg)
    return r


def _oea_unmapped_mate(
    header: pysam.AlignmentHeader,
    name: str,
    anchor_contig: str,
    anchor_start: int,
    seq: str,
    *,
    is_read2: bool = True,
    rg: str = "a",
    qual_char: str = "I",
) -> pysam.AlignedSegment:
    """SAM v1.6 OEA unmapped mate placed at its mapped partner's coordinate."""
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = (129 if is_read2 else 65) | 4  # paired, unmapped, mate mapped
    tid = header.get_tid(anchor_contig)
    r.reference_id = tid
    r.reference_start = anchor_start
    r.next_reference_id = tid
    r.next_reference_start = anchor_start
    r.mapping_quality = 0
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array(qual_char * len(seq))
    r.set_tag("RG", rg)
    return r


def _tail_unmapped(
    header: pysam.AlignmentHeader,
    name: str,
    seq: str,
    *,
    flag: int = 65 | 4 | 8,
    rg: str = "a",
    qual_char: str = "I",
) -> pysam.AlignedSegment:
    """Both-unmapped / unplaced SAM record stored in ``*``."""
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = flag
    r.reference_id = -1
    r.reference_start = -1
    r.next_reference_id = -1
    r.next_reference_start = -1
    r.mapping_quality = 0
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array(qual_char * len(seq))
    r.set_tag("RG", rg)
    return r


def test_crt_bait_index_guaranteed_hit_across_strands_and_mixed_targets():
    rng = random.Random(839)
    # Mix a large (>300 kb) viral panel target with short SV/INS/variant targets in one index.
    long_viral = "".join(rng.choice("ACGT") for _ in range(350_000))
    short_sv = "".join(rng.choice("ACGT") for _ in range(240))
    short_ins = "".join(rng.choice("ACGT") for _ in range(260))
    targets = [
        RescueTarget(target_id="VIR1", kind="viral", sequence=long_viral),
        RescueTarget(target_id="SV1", kind="sv_junction", sequence=short_sv),
        RescueTarget(target_id="INS1", kind="insertion", sequence=short_ins),
    ]
    index = RescueBaitIndex(targets, k=19)
    assert index.long_target_stride == 5
    assert index.query_stride == 4
    assert index.guaranteed_exact_hit_length == 38

    # Exhaustively verify CRT guaranteed hit across EVERY modulo phase 0..19 on both strands
    for offset in range(20):
        probe_fwd = long_viral[1000 + offset : 1000 + offset + 38]
        probe_rc = reverse_complement_dna(probe_fwd)
        assert 0 in index.candidate_target_indices(probe_fwd)
        assert 0 in index.candidate_target_indices(probe_rc)
        # Short target (indexed at stride 1) hits on even shorter 25 bp windows!
        sv_probe = short_sv[30 + offset : 30 + offset + 25]
        assert 1 in index.candidate_target_indices(sv_probe)
        assert 1 in index.candidate_target_indices(reverse_complement_dna(sv_probe))

    # Homopolymer and N-only reads never trigger false hits
    assert index.candidate_target_indices("A" * 100) == ()
    assert index.candidate_target_indices("N" * 100) == ()

    # Reject non-coprime strides explicitly
    with pytest.raises(ValueError, match="coprime"):
        RescueBaitIndex(targets[:1], k=19, long_target_stride=4, query_stride=6)


def test_adapter_polya_lowq_screening_and_competitive_rejection():
    rng = random.Random(101)
    bio = "".join(rng.choice("ACGT") for _ in range(60))
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    contaminated = bio + truseq + "A" * 15
    screened, trim_l, trim_r, reason = screen_unmapped_read(contaminated, [35] * len(contaminated))
    assert reason is None
    assert screened == bio
    assert trim_l == 0 and trim_r == len(truseq) + 15

    # Pure adapter / poly-A / homopolymer / low-Q reads rejected cleanly
    assert screen_unmapped_read(truseq + "A" * 20)[0] is None
    assert screen_unmapped_read("A" * 80)[3] == "adapter_or_polya_only"
    assert screen_unmapped_read(bio, [2] * len(bio))[3] == "low_quality"

    # Competitive rejection against wild-type reference & missing-anchor rejection
    left = "".join(rng.choice("ACGT") for _ in range(80))
    right = "".join(rng.choice("ACGT") for _ in range(80))
    ins_seq = "".join(rng.choice("ACGT") for _ in range(36))
    target = insertion_rescue_target(
        target_id="INS_COMP",
        left_flank=left,
        inserted_sequence=ins_seq,
        right_flank=right,
        ref_allele="",
        contig="1",
        breakpoint=1000,
    )
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="1", LN=5000)], RG=[dict(ID="a")]))
    # 1. Genuine insertion-spanning OEA mate with 3' poly-A tail -> RESCUED
    good_read = _oea_unmapped_mate(header, "good1", "1", 900, left[-30:] + ins_seq + right[:30] + "A" * 15)
    # 2. Wild-type read matching left + right (no insertion) -> REJECTED competitively
    wt_read = _oea_unmapped_mate(header, "wt1", "1", 900, left[-45:] + right[:45])
    # 3. Read matching ONLY left flank (no insertion anchor) -> REJECTED missing anchor / competitor
    flank_only = _oea_unmapped_mate(header, "flank1", "1", 900, left[:60])
    # 4. Pure poly-A junk -> REJECTED
    polya_junk = _oea_unmapped_mate(header, "junk1", "1", 900, "A" * 80)

    report = rescue_oea_unmapped_mates([good_read, wt_read, flank_only, polya_junk], [target])
    assert report.status == "assessed"
    assert len(report.rescued_reads) == 1
    rr = report.rescued_reads[0]
    assert rr.origin == "unmapped_oea_rescue"
    assert rr.fragment_id == ("a", "good1")
    assert rr.span_mode == "full_interval"
    assert rr.edit_distance == 0
    assert rr.trimmed_right >= 15
    assert report.competitive_host_verification_performed is True
    assert report.rejected_counts.get("missing_required_anchor", 0) >= 1

    # 5. Near-identical competitor (1-SNP viral/host paralog) -> rejected specifically as competing_placement_outside_targets
    paralog_target = RescueTarget(
        target_id="VIR_PARALOG",
        kind="viral",
        sequence=bio,
        competitor_sequences=(bio,),
    )
    comp_read = _oea_unmapped_mate(header, "comp1", "1", 900, bio)
    comp_report = rescue_oea_unmapped_mates([comp_read], [paralog_target])
    assert len(comp_report.rescued_reads) == 0
    assert comp_report.rejected_counts.get("competing_placement_outside_targets", 0) == 1


def test_tier1_oea_rescue_large_insertion_assembles_mutant_protein(tmp_path, monkeypatch):
    """Tier 1 OEA unmapped mates spanning a 36 bp <INS> are rescued and translated in run_isovar."""
    genome, exon1, exon2, exon3 = _make_single_contig_multi_exon_genome()
    # Provide genomic start/stop codon positions on the synthetic FakeTranscript so
    # varcode's Insertion effect annotator can resolve reference contexts cleanly.
    tx = genome.transcript_by_id("ENST_MULTI1")
    tx.start_codon_positions = [1001, 1002, 1003]
    tx.stop_codon_positions = [1425, 1426, 1427]
    # Exon 1 is 1-based [1001, 1030] (30 bp). Insert 36 bp (12 in-frame codons: AWD * 4)
    # right after 1-based position 1015 (codon boundary at offset 15).
    ins_pos_1based = 1015
    ins_seq = "GCTTGGGAT" * 4  # 36 bp (AWD * 4), distinct non-homopolymer sequence
    ins_sv = StructuralVariant(
        "1",
        ins_pos_1based,
        "INS",
        ref="",
        alt="<INS>",
        info={"INSSEQ": ins_seq},
        genome=genome,
    )
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # Full mutant transcript sequence around insertion (exon1[:15] + ins_seq + exon1[15:] + exon2 + exon3)
    tx_seq = exon1 + exon2 + exon3
    mut_span = tx_seq[:15] + ins_seq + tx_seq[15:]

    # Build BAM with ONLY OEA pairs:
    # - R1 maps upstream on exon1 (1000..1012, does NOT span insertion at 1015!)
    # - R2 is unmapped (flag=129|4), placed at R1's coordinate per SAM v1.6, carrying the 36 bp <INS>!
    def build_records(header):
        segs = []
        for i in range(4):
            qname = f"oea_ins_{i}"
            r1 = _mapped(
                header,
                qname,
                "1",
                1000,
                exon1[:12],
                65 | 8,  # paired, R1, mate unmapped
                mate_contig="1",
                mate_start=1000,
            )
            r2 = _oea_unmapped_mate(header, qname, "1", 1000, mut_span, is_read2=True)
            segs.extend([r1, r2])
        return segs

    bam_path = _write_bam_from_segments(tmp_path, "oea_ins", ["1"], build_records)

    # With rescue_unmapped_oea=False: 0 alt reads, 0 proteins (mapped R1 never spans insertion!)
    no_rescue = run_isovar(
        variants=[ins_sv],
        alignment_file=str(bam_path),
        read_collector=ReadCollector(),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
        sv_options={"rescue_unmapped_oea": False},
    )
    assert len(no_rescue) == 1
    assert no_rescue[0].top_protein_sequence is None

    # With default rescue_unmapped_oea=True: Tier 1 rescues all 4 OEA mates and translates AWD*4!
    rescued = run_isovar(
        variants=[ins_sv],
        alignment_file=str(bam_path),
        read_collector=ReadCollector(),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(rescued) == 1
    res = rescued[0]
    assert res.top_protein_sequence is not None
    assert "AWDAWDAWDAWD" in res.top_protein_sequence.amino_acids
    assert res.num_alt_fragments == 4
    assert res.sv_rna_result["unmapped_rescue"]["oea"]["rescued_fragment_count"] == 4


def test_tier1_oea_and_tier2_tail_rescue_sv_junction_no_double_counting(tmp_path):
    """Tier 1 OEA + Tier 2 '*' rescue on an SV junction preserves fragment identity (no double count)."""
    donor_seq = "ATGGCTGAACTGACCAAGCTGGAATCGATC"
    acceptor_seq = "GTCCGAATCGGATTCGACCTGAAGCTGTAA"
    # Pad flanks to make realistic 50bp donor + 50bp acceptor + distinct WT continuations
    rng = random.Random(202)
    extra_d = "".join(rng.choice("ACGT") for _ in range(30))
    extra_a = "".join(rng.choice("ACGT") for _ in range(30))
    wt_d_cont = "".join(rng.choice("ACGT") for _ in range(40))
    wt_a_prev = "".join(rng.choice("ACGT") for _ in range(40))

    d_full = extra_d + donor_seq
    a_full = acceptor_seq + extra_a
    junc_read_seq = d_full[-35:] + a_full[:35]  # 70 bp spanning breakpoint cleanly
    wt_donor_read = d_full[-35:] + wt_d_cont[:35]

    target = sv_junction_rescue_target(
        target_id="DEL_JUNC1",
        donor_sequence=d_full,
        acceptor_sequence=a_full,
        wild_type_donor=d_full + wt_d_cont,
        wild_type_acceptor=wt_a_prev + a_full,
        contig="1",
        breakpoint=1030,
    )

    def build_records(header):
        return [
            # Pair 1: OEA pair at donor breakpoint (R1 mapped + R2 unmapped spanning junction)
            _mapped(header, "frag_oea", "1", 980, d_full[:40], 65 | 8, mate_contig="1", mate_start=980),
            _oea_unmapped_mate(header, "frag_oea", "1", 980, junc_read_seq, is_read2=True),
            # Pair 2: OEA wild-type read -> must be rejected competitively!
            _mapped(header, "frag_wt", "1", 980, d_full[:40], 65 | 8, mate_contig="1", mate_start=980),
            _oea_unmapped_mate(header, "frag_wt", "1", 980, wt_donor_read, is_read2=True),
            # Pair 3: Both-unmapped pair in '*' where R1 spans junction (reverse strand!)
            _tail_unmapped(header, "frag_tail", reverse_complement_dna(junc_read_seq), flag=65 | 4 | 8),
            _tail_unmapped(header, "frag_tail", "CGTAGCTA" * 8, flag=129 | 4 | 8),
        ]

    bam_path = _write_bam_from_segments(tmp_path, "sv_rescue", ["1", "2"], build_records)

    oea = rescue_oea_at_loci(bam_path, [target], flank=500)
    assert oea.status == "assessed"
    assert [r.fragment_id for r in oea.rescued_reads] == [("a", "frag_oea")]
    assert oea.rescued_reads[0].origin == "unmapped_oea_rescue"
    assert sum(oea.rejected_counts.values()) == 1

    tail = rescue_unmapped_tail(bam_path, [target])
    assert tail.status == "assessed"
    assert [r.fragment_id for r in tail.rescued_reads] == [("a", "frag_tail")]
    assert tail.rescued_reads[0].origin == "unmapped_tail_rescue"
    assert tail.rescued_reads[0].strand == "-"

    # Verify fragment deduplication if R1 of frag_oea is already counted alongside rescued R2
    from isovar.allele_read import AlleleRead

    mapped_r1 = AlleleRead("", d_full[:40], "", "frag_oea", source_alignments=((("a", "frag_oea", 64), True),))
    rescued_r2 = AlleleRead(
        "",
        oea.rescued_reads[0].screened_sequence,
        "",
        "frag_oea",
        source_alignments=((oea.rescued_reads[0].segment_identity, True),),
    )
    assert fragment_ids([mapped_r1, rescued_r2]) == {("a", "frag_oea")}


def test_tier2_viral_rescue_human_only_bam_and_stripped_unmapped_provenance(tmp_path):
    """Human-only BAM (no viral contig in @SQ) rescues HPV16 from '*' with N_total RPM/FPM."""
    hpv_text = gzip.decompress(
        (Path(__file__).parent / "data/viral/hpv16-GDC.fa.gz").read_bytes()
    ).decode()
    hpv_dna = "".join(hpv_text.splitlines()[1:]).upper()
    viral_fa = tmp_path / "hpv16.fa"
    viral_fa.write_text(f">HPV16\n{hpv_dna}\n")
    pysam.faidx(str(viral_fa))

    rng = random.Random(465)
    human_chr1 = "".join(rng.choice("ACGT") for _ in range(5000))

    header = pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[dict(SN="chr1", LN=len(human_chr1))],
            RG=[dict(ID="a", SM="tumor")],
        )
    )
    # 20 mapped human pairs + 2 HPV16 both-unmapped pairs (one with 1 SNP + 3' poly-A tail)
    # + 1 human-identical both-unmapped pair (competitively rejected) + 2 random unmapped pairs.
    # Total = 25 PE pairs (50 reads), aligned = 20 pairs (40 reads), unmapped = 10 reads.
    unsorted = tmp_path / "human_only_unsorted.bam"
    bam_path = tmp_path / "human_only.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as w:
        for i in range(20):
            pos = 100 + i * 100
            r1 = _mapped(header, f"h{i}", "chr1", pos, human_chr1[pos : pos + 75], 65 | 2, mate_contig="chr1", mate_start=pos + 50)
            r2 = _mapped(header, f"h{i}", "chr1", pos + 50, human_chr1[pos + 50 : pos + 125], 129 | 2, mate_contig="chr1", mate_start=pos)
            w.write(r1)
            w.write(r2)
        # HPV16 pair 1: both mates from HPV16 E7 (+ and - strands)
        w.write(_tail_unmapped(header, "hpv_frag1", hpv_dna[560:640], flag=65 | 4 | 8))
        w.write(_tail_unmapped(header, "hpv_frag1", reverse_complement_dna(hpv_dna[620:700]), flag=129 | 4 | 8))
        # HPV16 pair 2: R1 has 1 sequencing error + 12 bp poly-A tail; R2 is unrelated noise
        mut_hpv = hpv_dna[700:740] + ("A" if hpv_dna[740] != "A" else "C") + hpv_dna[741:780] + "A" * 12
        w.write(_tail_unmapped(header, "hpv_frag2", mut_hpv, flag=65 | 4 | 8))
        w.write(_tail_unmapped(header, "hpv_frag2", "".join(rng.choice("ACGT") for _ in range(75)), flag=129 | 4 | 8))
        # Human-matching unmapped pair -> must be rejected competitively when host_competitor_sequences provided
        w.write(_tail_unmapped(header, "human_unmap", human_chr1[2000:2075], flag=65 | 4 | 8))
        w.write(_tail_unmapped(header, "human_unmap", human_chr1[2050:2125], flag=129 | 4 | 8))
        # 2 random unmapped noise pairs
        for i in range(2):
            w.write(_tail_unmapped(header, f"noise{i}", "".join(rng.choice("ACGT") for _ in range(75)), flag=65 | 4 | 8))
            w.write(_tail_unmapped(header, f"noise{i}", "".join(rng.choice("ACGT") for _ in range(75)), flag=129 | 4 | 8))
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))

    res = rescue_viral_from_unmapped(
        bam_path,
        viral_fasta=viral_fa,
        sample_id="tumor",
        source=str(bam_path),
        host_competitor_sequences=[human_chr1],
    )
    assert res["status"] == "assessed"
    assert res["unmapped_records_unavailable"] is False
    assert res["library_counts"]["total_fragments"] == 25
    assert res["library_counts"]["aligned_fragments"] == 20
    hpv_row = res["contigs"][0]
    assert hpv_row["contig"] == "HPV16"
    assert hpv_row["rescued_reads"] == 3
    assert hpv_row["rescued_fragments"] == 2
    # Universal N_total FPM (2 / 25 * 1e6 = 80,000) and N_aligned FPM (2 / 20 * 1e6 = 100,000)
    assert hpv_row["fragments_per_million"] == pytest.approx(2 * 1e6 / 25)
    assert hpv_row["aligned_fragments_per_million"] == pytest.approx(2 * 1e6 / 20)

    # Stripped-unmapped BAM (0 unmapped records) -> explicit status="unassessed", NEVER silent zero!
    stripped_unsorted = tmp_path / "stripped_u.bam"
    stripped_bam = tmp_path / "stripped.bam"
    with pysam.AlignmentFile(stripped_unsorted, "wb", header=header) as w:
        for i in range(10):
            pos = 100 + i * 100
            w.write(_mapped(header, f"h{i}", "chr1", pos, human_chr1[pos : pos + 75], 65 | 2, mate_contig="chr1", mate_start=pos + 50))
            w.write(_mapped(header, f"h{i}", "chr1", pos + 50, human_chr1[pos + 50 : pos + 125], 129 | 2, mate_contig="chr1", mate_start=pos))
    pysam.sort("-o", str(stripped_bam), str(stripped_unsorted))
    pysam.index(str(stripped_bam))

    unassessed = rescue_viral_from_unmapped(
        stripped_bam,
        viral_fasta=viral_fa,
        sample_id="tumor",
        source=str(stripped_bam),
    )
    assert unassessed["status"] == "unassessed"
    assert unassessed["reason"] == "unmapped_records_unavailable"
    assert unassessed["unmapped_records_unavailable"] is True
    assert "unmapped_records_unavailable" in unassessed["limitations"]


def test_tier2_o1_seek_skips_mapped_human_reads_benchmark(tmp_path):
    """Tier 2 bam.fetch('*') seeks in O(1) past 50,000 mapped human reads and scans only '*'."""
    rng = random.Random(8390)
    human_seq = "".join(rng.choice("ACGT") for _ in range(2000))
    target_seq = "".join(rng.choice("ACGT") for _ in range(1500))
    header = pysam.AlignmentHeader.from_dict(
        dict(SQ=[dict(SN="chr1", LN=len(human_seq))], RG=[dict(ID="a", SM="tumor")])
    )
    bam_path = tmp_path / "large_mapped.bam"
    # Write sorted mapped records first, then '*' unmapped tail at end so indexing is immediate
    with pysam.AlignmentFile(bam_path, "wb", header=header) as w:
        for i in range(50_000):
            pos = (i * 1500) // 50_000  # monotonically non-decreasing coordinate order
            w.write(_mapped(header, f"hm{i}", "chr1", pos, human_seq[pos : pos + 50], 0))
        for i in range(197):
            w.write(_tail_unmapped(header, f"noise{i}", "".join(rng.choice("ACGT") for _ in range(75)), flag=4))
        for i in range(3):
            w.write(_tail_unmapped(header, f"hit{i}", target_seq[200 + i * 50 : 275 + i * 50], flag=4))
    pysam.index(str(bam_path))

    target = RescueTarget(target_id="VIR_BENCH", kind="viral", sequence=target_seq)
    t0 = time.perf_counter()
    report = rescue_unmapped_tail(bam_path, [target], competitor_sequences=[human_seq])
    elapsed = time.perf_counter() - t0

    assert report.status == "assessed"
    # Scanned ONLY the 200 unmapped tail records — completely skipped all 50,000 mapped reads!
    assert report.unmapped_records_scanned == 200
    assert len(report.rescued_reads) == 3
    assert elapsed < 2.0


def test_variant_window_rescue_target_helper():
    rng = random.Random(55)
    left = "".join(rng.choice("ACGT") for _ in range(60))
    right = "".join(rng.choice("ACGT") for _ in range(60))
    # 3-SNV clustered somatic window (within 8% edit distance of WT so competitive check decides!)
    ref_core = "ACGTACGTACGT"
    mut_core = "TCGAACGTACGA"
    target = variant_window_rescue_target(
        target_id="DENSE_MNV",
        left_flank=left,
        mutant_core=mut_core,
        right_flank=right,
        reference_core=ref_core,
        contig="chr7",
        breakpoint=1000,
    )
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="chr7", LN=5000)], RG=[dict(ID="a")]))
    hit = _oea_unmapped_mate(header, "mut1", "chr7", 950, left[-30:] + mut_core + right[:30])
    wt = _oea_unmapped_mate(header, "wt1", "chr7", 950, left[-30:] + ref_core + right[:30])
    rep = rescue_oea_unmapped_mates([hit, wt], [target])
    assert [r.fragment_id for r in rep.rescued_reads] == [("a", "mut1")]
    assert rep.rejected_counts.get("competing_placement_outside_targets", 0) == 1


def test_long_insertion_boundary_spans_and_tier2_sv_options_in_run_isovar(tmp_path, monkeypatch):
    """Long <INS> boundary spans (left/right junction) and Tier 2 '*' rescue via sv_options."""
    rng = random.Random(909)
    left = "".join(rng.choice("ACGT") for _ in range(80))
    right = "".join(rng.choice("ACGT") for _ in range(80))
    # 120 bp insertion — longer than an 80 bp short read, so single reads span left OR right junction
    long_ins = "".join(rng.choice("ACGT") for _ in range(120))
    target = insertion_rescue_target(
        target_id="LONG_INS_120",
        left_flank=left,
        inserted_sequence=long_ins,
        right_flank=right,
        ref_allele="",
        contig="1",
        breakpoint=1000,
    )
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="1", LN=5000)], RG=[dict(ID="a")]))
    left_junc = _oea_unmapped_mate(header, "lj1", "1", 950, left[-40:] + long_ins[:40])
    right_junc = _oea_unmapped_mate(header, "rj1", "1", 950, long_ins[-40:] + right[:40])
    interior_only = _oea_unmapped_mate(header, "mid1", "1", 950, long_ins[20:100])
    rep = rescue_oea_unmapped_mates([left_junc, right_junc, interior_only], [target])
    by_frag = {r.fragment_id[1]: r for r in rep.rescued_reads}
    assert set(by_frag) == {"lj1", "rj1"}
    assert by_frag["lj1"].span_mode == "left_junction"
    assert by_frag["rj1"].span_mode == "right_junction"

    # End-to-end Tier 2 '*' rescue via run_isovar(..., sv_options={"rescue_unmapped_tail": True})
    genome, exon1, exon2, exon3 = _make_single_contig_multi_exon_genome()
    tx = genome.transcript_by_id("ENST_MULTI1")
    tx.start_codon_positions = [1001, 1002, 1003]
    tx.stop_codon_positions = [1425, 1426, 1427]
    ins_seq = "GCTTGGGAT" * 4
    ins_sv = StructuralVariant(
        "1", 1015, "INS", ref="", alt="<INS>", info={"INSSEQ": ins_seq}, genome=genome
    )
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    mut_span = (exon1 + exon2 + exon3)[:15] + ins_seq + (exon1 + exon2 + exon3)[15:]

    def build_tail_only(hdr):
        segs = [
            _mapped(hdr, "bg0", "1", 1000, exon1[:12], 0),
        ]
        for i in range(3):
            segs.append(_tail_unmapped(hdr, f"tail_ins_{i}", mut_span, flag=65 | 4 | 8))
            segs.append(_tail_unmapped(hdr, f"tail_ins_{i}", "ACGT" * 10, flag=129 | 4 | 8))
        return segs

    bam_tail = _write_bam_from_segments(tmp_path, "tail_ins", ["1"], build_tail_only)
    res_tail = run_isovar(
        variants=[ins_sv],
        alignment_file=str(bam_tail),
        nc_orf_catalog=None,
        sv_options={"rescue_unmapped_oea": False, "rescue_unmapped_tail": True},
    )
    assert len(res_tail) == 1
    assert res_tail[0].top_protein_sequence is not None
    assert "AWDAWDAWDAWD" in res_tail[0].top_protein_sequence.amino_acids
    assert res_tail[0].num_alt_fragments == 3
    assert res_tail[0].sv_rna_result["unmapped_rescue"]["unmapped_tail"]["rescued_fragment_count"] == 3
    from isovar import candidates_from_result
    candidate = candidates_from_result(res_tail, sample_id="sample", source=bam_tail.name)[0]
    assert candidate.origin["sv_mode"] == "literal_alt_assembly"
    assert candidate.amino_acids == res_tail[0].top_protein_sequence.amino_acids


@pytest.mark.parametrize("oea,tail,expected", [(True, False, 1), (False, True, 1),
                                               (True, True, 2), (False, False, 0)])
def test_integrated_unmapped_only_sv_translation(tmp_path, monkeypatch, oea, tail, expected):
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, EXPECTED_CHIMERIC_AA, _make_fake_genome, _write_sv_vcf,
    )

    seq = DONOR_DNA + ACCEPTOR_DNA

    def records(header):
        return [
            _mapped(header, "oea", "1", 980, DONOR_DNA, 65 | 8, mate_contig="1", mate_start=980),
            _oea_unmapped_mate(header, "oea", "1", 980, seq, is_read2=True),
            _tail_unmapped(header, "tail", reverse_complement_dna(seq), flag=4),
            _tail_unmapped(header, "wt", DONOR_DNA + "GCCGCTTAA", flag=4),
        ]

    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    path = _write_bam_from_segments(tmp_path, "only_unmapped", ["1", "2"], records)
    result, = run_isovar(
        variants=(), alignment_file=str(path), sv_variants=str(_write_sv_vcf(tmp_path)),
        sv_genome=_make_fake_genome(), nc_orf_catalog=None, source=path.name,
        sv_options={"rescue_unmapped_oea": oea, "rescue_unmapped_tail": tail},
    )
    assert result.num_alt_fragments == result.num_alt_reads == expected
    if not expected:
        assert result.top_protein_sequence is None
        return
    protein = result.top_protein_sequence
    assert protein.amino_acids == EXPECTED_CHIMERIC_AA
    assert protein.mutation_start_idx == 10
    assert protein.num_supporting_fragments == protein.num_supporting_reads == expected
    assert {tr.source_kind for tr in protein.translations} == {"sv_rna_unmapped_rescue"}
    assert protein.translations[0].reading_frame_keys == (("1-forward", 0, 1),)
    assert not any(v["paths"] for v in result.sv_rna_result["views"])
    from isovar import candidates_from_result
    candidates = candidates_from_result(result, sample_id="sample", source=path.name)
    candidate, = candidates
    assert candidate.origin["source_kind"] == "sv_rna_unmapped_rescue"
    assert candidate.amino_acids == EXPECTED_CHIMERIC_AA
    assert candidate.rna_support.fragments == expected
    assert candidate.target_intervals == ((10, 10),)


def test_rescued_and_mapped_sv_reads_share_protein_and_deduplicate_segments(tmp_path, monkeypatch):
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, _make_fake_genome, _write_chimeric_bam, _write_sv_vcf,
    )

    seq = DONOR_DNA + ACCEPTOR_DNA
    mapped = _write_chimeric_bam(tmp_path, n_reads=1)

    def records(header):
        with pysam.AlignmentFile(mapped) as bam:
            mapped_reads = list(bam)
        mate = mapped_reads[0].flag & 192
        return [*mapped_reads,
                _tail_unmapped(header, "new", seq, flag=4),
                _tail_unmapped(header, mapped_reads[0].query_name, seq, flag=4 | mate)]

    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    path = _write_bam_from_segments(tmp_path, "mixed", ["1", "2"], records)
    result, = run_isovar(
        variants=(), alignment_file=str(path), sv_variants=str(_write_sv_vcf(tmp_path)),
        sv_genome=_make_fake_genome(), nc_orf_catalog=None,
        sv_options={"rescue_unmapped_tail": True},
    )
    assert result.num_alt_fragments == result.num_alt_reads == 2
    protein = result.top_protein_sequence
    assert protein.num_supporting_fragments == protein.num_supporting_reads == 2
    assert {tr.source_kind for tr in protein.translations} == {
        "sv_rna_annotated", "sv_rna_unmapped_rescue",
    }


@pytest.mark.parametrize("limit,reason", [
    ("max_scanned_records", "scanned_record_limit"),
    ("max_read_groups", "read_group_limit"),
    ("max_query_bases", "query_base_limit"),
])
def test_sv_tail_scan_budget_rejects_partial_result(tmp_path, monkeypatch, limit, reason):
    from isovar import candidates_from_result
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, _make_fake_genome, _write_sv_vcf,
    )

    def records(header):
        return [_tail_unmapped(header, name, DONOR_DNA + ACCEPTOR_DNA, flag=4)
                for name in ("first", "second")]

    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    path = _write_bam_from_segments(tmp_path, "limited", ["1", "2"], records)
    result, = run_isovar(
        variants=(), alignment_file=str(path), sv_variants=str(_write_sv_vcf(tmp_path)),
        sv_genome=_make_fake_genome(), nc_orf_catalog=None,
        sv_options={"rescue_unmapped_tail": True, limit: 1},
    )
    assert result.sv_rna_result["budget_exceeded"] == reason
    assert not result.sorted_protein_sequences
    assert not result.passes_all_filters
    candidates = candidates_from_result(result, sample_id="sample", source=path.name)
    assert not candidates
    assert candidates.unresolved[0]["status"] == "unassessed"
    assert candidates.unresolved[0]["reason"] == reason


def test_rescued_sv_keeps_two_supported_coding_frames_under_cap(tmp_path, monkeypatch):
    from copy import copy
    from types import SimpleNamespace
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, _make_fake_genome, _write_sv_vcf,
    )

    genome = _make_fake_genome()
    lookup = genome.transcript_by_id
    first = lookup("ENST_DONOR1")
    second = copy(first)
    second.id = "ENST_DONOR2"
    second.exons = [SimpleNamespace(start=996, end=1031), SimpleNamespace(start=1201, end=1203)]
    second.sequence = "ATGCC" + DONOR_DNA + "GTAA"
    second.last_stop_codon_spliced_offset = len(second.sequence) - 1
    first.gene.transcripts.append(second)
    monkeypatch.setattr(genome, "transcript_by_id", lambda tid: second if tid == second.id else lookup(tid))
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    def records(header):
        return [_tail_unmapped(header, "both", DONOR_DNA + ACCEPTOR_DNA, flag=4)]

    path = _write_bam_from_segments(tmp_path, "frames", ["1", "2"], records)
    result, = run_isovar(
        variants=(), alignment_file=str(path), sv_variants=str(_write_sv_vcf(tmp_path)),
        sv_genome=genome, nc_orf_catalog=None,
        protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=1),
        sv_options={"rescue_unmapped_tail": True},
    )
    proteins = result.distinct_reading_frame_protein_sequences
    assert len(proteins) == 2
    assert {tuple(p.transcript_ids) for p in proteins} == {(first.id,), (second.id,)}
    assert {t.reading_frame_keys for p in proteins for t in p.translations} == {
        (("1-forward", 0, 1),), (("1-forward", 2, 1),),
    }
    assert result.num_alt_fragments == 1


def test_unmapped_junction_support_does_not_imply_a_coding_anchor(tmp_path, monkeypatch):
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, _make_fake_genome, _write_sv_vcf,
    )

    genome = _make_fake_genome()
    genome.transcript_by_id("ENST_DONOR1").contains_start_codon = False
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    def records(header):
        return [_tail_unmapped(header, "noncoding", DONOR_DNA + ACCEPTOR_DNA, flag=4)]

    path = _write_bam_from_segments(tmp_path, "noncoding", ["1", "2"], records)
    result, = run_isovar(
        variants=(), alignment_file=str(path), sv_variants=str(_write_sv_vcf(tmp_path)),
        sv_genome=genome, nc_orf_catalog=None, sv_options={"rescue_unmapped_tail": True},
    )
    assert result.num_alt_reads == 1
    assert result.top_protein_sequence is None
    assert not result.passes_all_filters


def test_shared_unmapped_tail_rescue_scans_star_once_across_multiple_svs(tmp_path, monkeypatch):
    """#1027: rescue_unmapped_tail=True scans bam.fetch('*') once across M SVs with independent per-SV rescue."""
    from tests.test_sv_integration import (
        DONOR_DNA, ACCEPTOR_DNA, EXPECTED_CHIMERIC_AA, _make_fake_genome,
    )

    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # Two distinct SV nominations sharing the same BAM (a BND fusion + a second BND on the same loci
    # with distinct record IDs so both build junction rescue targets and must NOT steal reads from each other).
    sv_vcf = tmp_path / "two_svs.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\tBND_A\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n"
        "1\t1030\tBND_B\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n",
        encoding="utf-8",
    )
    seq = DONOR_DNA + ACCEPTOR_DNA

    def records(header):
        return [
            _tail_unmapped(header, "tail_1", seq, flag=4),
            _tail_unmapped(header, "tail_2", reverse_complement_dna(seq), flag=4),
        ]

    bam_path = _write_bam_from_segments(tmp_path, "two_sv_tail", ["1", "2"], records)
    star_fetches = 0

    class _CountingBam:
        def __init__(self, inner):
            self._inner = inner

        def fetch(self, contig=None, *args, **kwargs):
            nonlocal star_fetches
            if contig == "*":
                star_fetches += 1
            return self._inner.fetch(contig, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    with pysam.AlignmentFile(str(bam_path), "rb") as raw:
        counting = _CountingBam(raw)
        results = run_isovar(
            variants=(),
            alignment_file=counting,
            sv_variants=str(sv_vcf),
            sv_genome=genome,
            nc_orf_catalog=None,
            sv_options={"rescue_unmapped_oea": False, "rescue_unmapped_tail": True},
        )
    assert len(results) == 2
    assert star_fetches == 1
    for res in results:
        assert res.num_alt_fragments == 2
        assert res.top_protein_sequence is not None
        assert res.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_unmapped_tail_rescue_works_on_crai_indexed_cram_1062(tmp_path):
    """#1062: Tier 2 unmapped tail rescue works on .crai-indexed CRAM where bam.nocoordinate == 0."""
    viral_seq = "ACGTACGTTAGCTAGCTAGGCATGCTAGCTAGCATGCATGCTAGCTAGCGATCG"
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + ("A" * 200) + "\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}]})
    cram_path = tmp_path / "reads.cram"
    with pysam.AlignmentFile(str(cram_path), "wc", header=header, reference_filename=str(fa)) as out:
        mapped = pysam.AlignedSegment(header)
        mapped.query_name = "m1"
        mapped.flag = 0
        mapped.reference_id = 0
        mapped.reference_start = 10
        mapped.mapping_quality = 60
        mapped.cigarstring = "20M"
        mapped.query_sequence = "A" * 20
        mapped.query_qualities = pysam.qualitystring_to_array("I" * 20)
        out.write(mapped)

        unm = pysam.AlignedSegment(header)
        unm.query_name = "u1"
        unm.flag = 4
        unm.reference_id = -1
        unm.reference_start = -1
        unm.query_sequence = viral_seq
        unm.query_qualities = pysam.qualitystring_to_array("I" * len(viral_seq))
        out.write(unm)
    pysam.index(str(cram_path))

    target = RescueTarget(target_id="HPV16", kind="viral", sequence=viral_seq)
    report = rescue_unmapped_tail(cram_path, [target], reference_filename=fa, k=15)
    assert report.status == "assessed"
    assert report.unmapped_records_unavailable is False
    assert len(report.rescued_reads) == 1
    assert report.rescued_reads[0].target_id == "HPV16"


def test_infix_alignment_checks_all_locations_and_both_strands_for_anchor_1062():
    """#1062: Tied/secondary optimal locations across both strands are evaluated for required_interval anchors."""
    from isovar.dna import reverse_complement_dna
    from isovar.unmapped_rescue import _verify_and_pick_target

    # Build a target where the read matches at distance 0 BOTH outside the required
    # interval (earlier on + strand) and spanning the required interval (later, on - strand).
    query = "GCTAGCTAGGTTAACCGGAATTCCGGAATTCCGGTT"
    rc_query = reverse_complement_dna(query)
    # Place unanchored + match at [0, 36), then spacer, then anchored - match (rc_query) at [56, 92).
    spacer = "CCCCCCCCCCCCCCCCCCCC"
    target_seq = query + spacer + rc_query + "TTTTTTTTTT"
    req_start = len(query) + len(spacer) + 12
    req_end = req_start + 12
    target = RescueTarget(
        target_id="junc",
        kind="sv_junction",
        sequence=target_seq,
        required_interval=(req_start, req_end),
        min_anchor_bases=8,
    )
    verified, reason = _verify_and_pick_target(
        query,
        [target],
        max_error_rate=0.05,
        min_aligned_bases=25,
        global_competitors=(),
        min_competitive_margin=1,
    )
    assert reason is None
    assert verified is not None
    _target, strand, t_start, t_end, dist, _comp, span_mode = verified
    assert strand == "-"
    assert dist == 0
    assert t_start == len(query) + len(spacer)
    assert t_end == len(query) + len(spacer) + len(rc_query)
    assert span_mode == "full_interval"


class _QualityAccessSpy:
    """Wrap a pysam.AlignedSegment to count ``query_qualities`` accesses (#1110)."""

    def __init__(self, inner: pysam.AlignedSegment) -> None:
        self._inner = inner
        self.qual_accesses = 0

    @property
    def query_qualities(self):
        self.qual_accesses += 1
        return self._inner.query_qualities

    def __getattr__(self, name: str):
        return getattr(self._inner, name)


class _SpyTailBam:
    """Minimal BAM wrapper yielding spy-wrapped records from ``fetch('*')`` (#1110)."""

    def __init__(self, records: list[_QualityAccessSpy]) -> None:
        self._records = records
        self.nocoordinate = len(records)
        self.unmapped = len(records)
        self.is_cram = False

    def has_index(self) -> bool:
        return True

    def fetch(self, contig: str = "*"):
        assert contig == "*"
        return iter(self._records)


def test_unmapped_rescue_defers_query_qualities_until_kmer_hit_1110():
    """#1110: K-mer rejected reads never copy query_qualities across OEA, tail, and grouped tail."""
    from isovar.unmapped_rescue import rescue_unmapped_tail_by_group

    rng = random.Random(11101)
    target_seq = "".join(rng.choice("ACGT") for _ in range(120))
    target = RescueTarget(target_id="VIR1", kind="viral", sequence=target_seq)
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="chr1", LN=5000)], RG=[dict(ID="a")]))

    noise_seqs = ["".join(rng.choice("ACGT") for _ in range(80)) for _ in range(25)]
    hit_seq = target_seq[20:90]
    # Add low-Q padding to confirm qualities are still read and trimmed on k-mer hits.
    hit_lowq_seq = "GGGG" + hit_seq + "CCCC"
    hit_lowq_quals = "!!!!" + ("I" * len(hit_seq)) + "!!!!"

    # 1. Tier 1 OEA
    oea_noise = [_QualityAccessSpy(_oea_unmapped_mate(header, f"n{i}", "chr1", 100, s)) for i, s in enumerate(noise_seqs)]
    oea_hit_raw = _oea_unmapped_mate(header, "hit1", "chr1", 100, hit_lowq_seq)
    oea_hit_raw.query_qualities = pysam.qualitystring_to_array(hit_lowq_quals)
    oea_hit = _QualityAccessSpy(oea_hit_raw)
    oea_dup = _QualityAccessSpy(_oea_unmapped_mate(header, "hit1", "chr1", 100, hit_seq))

    oea_rep = rescue_oea_unmapped_mates([*oea_noise, oea_hit, oea_dup], [target])
    assert len(oea_rep.rescued_reads) == 1
    assert oea_rep.rescued_reads[0].screened_sequence == hit_seq
    assert all(r.qual_accesses == 0 for r in oea_noise)
    assert oea_hit.qual_accesses == 1
    assert oea_dup.qual_accesses == 0

    # 2. Tier 2 single-group tail
    tail_noise = [_QualityAccessSpy(_tail_unmapped(header, f"tn{i}", s, flag=4)) for i, s in enumerate(noise_seqs)]
    tail_hit_raw = _tail_unmapped(header, "thit1", hit_lowq_seq, flag=4)
    tail_hit_raw.query_qualities = pysam.qualitystring_to_array(hit_lowq_quals)
    tail_hit = _QualityAccessSpy(tail_hit_raw)
    tail_dup = _QualityAccessSpy(_tail_unmapped(header, "thit1", hit_seq, flag=4))

    tail_rep = rescue_unmapped_tail(_SpyTailBam([*tail_noise, tail_hit, tail_dup]), [target])
    assert len(tail_rep.rescued_reads) == 1
    assert tail_rep.rescued_reads[0].screened_sequence == hit_seq
    assert all(r.qual_accesses == 0 for r in tail_noise)
    assert tail_hit.qual_accesses == 1
    assert tail_dup.qual_accesses == 0

    # 3. Tier 2 grouped tail
    grp_noise = [_QualityAccessSpy(_tail_unmapped(header, f"gn{i}", s, flag=4)) for i, s in enumerate(noise_seqs)]
    grp_hit_raw = _tail_unmapped(header, "ghit1", hit_lowq_seq, flag=4)
    grp_hit_raw.query_qualities = pysam.qualitystring_to_array(hit_lowq_quals)
    grp_hit = _QualityAccessSpy(grp_hit_raw)
    grp_dup = _QualityAccessSpy(_tail_unmapped(header, "ghit1", hit_seq, flag=4))

    grp_reps, total_iterated = rescue_unmapped_tail_by_group(
        _SpyTailBam([*grp_noise, grp_hit, grp_dup]), {"g1": [target]}
    )
    assert total_iterated == len(grp_noise) + 2
    assert len(grp_reps["g1"].rescued_reads) == 1
    assert grp_reps["g1"].rescued_reads[0].screened_sequence == hit_seq
    assert all(r.qual_accesses == 0 for r in grp_noise)
    assert grp_hit.qual_accesses == 1
    assert grp_dup.qual_accesses == 0

    # 4. min_base_quality == 0 skips query_qualities even on k-mer hits.
    no_q_hit = _QualityAccessSpy(_tail_unmapped(header, "noq", hit_seq, flag=4))
    no_q_rep = rescue_unmapped_tail(_SpyTailBam([no_q_hit]), [target], min_base_quality=0)
    assert len(no_q_rep.rescued_reads) == 1
    assert no_q_hit.qual_accesses == 0


def test_screen_unmapped_read_indexed_adapters_and_polya_equivalence_1110():
    """#1110: Indexed left/right adapter & bounded poly-A trimming match exact screening semantics."""
    from isovar.soft_clip_screening import (
        _trim_adapter_from_clip_right,
        normalize_adapter_sequences,
        poly_a_tail_length,
        trim_left_edge_adapter,
        trim_poly_at_tail,
        trim_right_edge_adapter,
    )

    adapters = normalize_adapter_sequences()
    truseq = adapters[0]
    nextera = "CTGTCTCTTATACACATCT"
    rng = random.Random(11102)
    bio = "".join(rng.choice("ACGT") for _ in range(70))

    # Reference brute-force left-edge adapter matcher (offsets 0..4, <=15% mismatch for len>=10).
    def ref_left_edge(seq: str, cat: tuple[str, ...]) -> int:
        if len(seq) < 8:
            return 0
        best = 0
        for ad in cat:
            alen = len(ad)
            for off in range(min(5, len(seq) - 7)):
                clen = min(alen, len(seq) - off)
                if clen < 8:
                    continue
                mm = sum(1 for a, b in zip(seq[off : off + clen], ad[:clen]) if a != b)
                max_err = 0 if clen < 10 else int(clen * 0.15)
                if mm <= max_err:
                    best = max(best, off + clen)
        return best

    # 1. Left-edge adapter at offset 0..4 with substitutions, short truncated reads, and custom adapters.
    custom_cat = normalize_adapter_sequences(["ACGTACGT", "GCTAGCTAG", "TGCATGCATGCATG", "ACGT" * 12 + "GG"])
    mut_truseq = truseq[:5] + ("T" if truseq[5] != "T" else "A") + truseq[6:15] + ("G" if truseq[15] != "G" else "C") + truseq[16:]
    left_cases = [
        truseq + bio,
        "GTC" + mut_truseq + bio,
        "ACGT" + nextera + bio,
        truseq[:12],
        "GT" + truseq[:12],
        "A" * 6 + truseq,
        "GCTAGCTAG" + bio,
        "TT" + "TGCATGCATGCATG" + bio,
        bio,
    ]
    for case in left_cases:
        assert trim_left_edge_adapter(case, adapters) == ref_left_edge(case, adapters)
        assert trim_left_edge_adapter(case, custom_cat) == ref_left_edge(case, custom_cat)

    # 2. Stacked 5' low-Q + poly-T + bio + stacked 3' adapters + poly-A + low-Q.
    stacked = "GGGG" + "T" * 14 + bio + nextera + mut_truseq + "A" * 16 + "CCCC"
    stacked_quals = [2] * 4 + [35] * (len(stacked) - 8) + [2] * 4
    screened, trim_l, trim_r, reason = screen_unmapped_read(stacked, stacked_quals)
    assert reason is None
    assert screened == bio
    assert trim_l == 4 + 14
    assert trim_r == len(nextera) + len(mut_truseq) + 16 + 4

    # Exposed whole-clip 6-bp poly-A after right-edge adapter removal preserves exact trim_l/trim_r.
    exposed = "A" * 6 + truseq
    s_exp, tl_exp, tr_exp, r_exp = screen_unmapped_read(exposed, min_length=10)
    assert s_exp is None
    assert r_exp == "adapter_or_polya_only"
    assert tl_exp == 6
    assert tr_exp == len(truseq)

    # Bounded 256-bp poly-A window expands cleanly for >256-bp tails and handles leading mismatches.
    for poly_case in (
        "G" + "A" * 14 + bio,
        bio + "A" * 14 + "C",
        bio * 5 + "A" * 300,
        "T" * 300 + bio * 5,
        bio * 5 + "G" + "A" * 280,
    ):
        for side in ("left", "right"):
            edge = poly_case if side == "left" else poly_case[::-1]
            expected_len = max(poly_a_tail_length(edge, "A"), poly_a_tail_length(edge, "T"))
            expected_bounds = (expected_len, len(poly_case)) if side == "left" else (0, len(poly_case) - expected_len)
            assert trim_poly_at_tail(poly_case, side=side) == expected_bounds

    # 3. Right-edge partial overlap around ov=14 (4-mer chunk band) with 2 interior mismatches & 1-bp deletion.
    ov14 = truseq[:14]
    ov14_2mm = (
        ov14[:2]
        + ("T" if ov14[2] != "T" else "G")
        + ov14[3:9]
        + ("T" if ov14[9] != "T" else "G")
        + ov14[10:]
    )
    ov14_del = truseq[:6] + truseq[7:15]
    assert trim_right_edge_adapter(bio + ov14_2mm, adapters) == (0, len(bio))
    assert trim_right_edge_adapter(bio + ov14_del, adapters) == (0, len(bio))

    # 4. screen_unmapped_read must not populate/thrash the short-clip LRU cache (#1110).
    _trim_adapter_from_clip_right.cache_clear()
    before_info = _trim_adapter_from_clip_right.cache_info()
    for i in range(20):
        unique_read = "".join(rng.choice("ACGT") for _ in range(120))
        screen_unmapped_read(unique_read)
    after_info = _trim_adapter_from_clip_right.cache_info()
    assert after_info.currsize == before_info.currsize == 0
    assert after_info.misses == before_info.misses == 0
