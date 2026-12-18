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

"""Regression tests for SV-proximal retained-intron reconstruction (openvax/isovar#823, STK3)."""

from types import SimpleNamespace

import pysam
from varcode import ContigResolver
from varcode.structural_variant import StructuralVariant

from isovar.dna import reverse_complement_dna
from isovar.fusion import FusionBreakpoint, FusionReference
from isovar.protein_sequence_creator import ProteinSequenceCreator
from isovar.read_collector import ReadCollector
from isovar.sv_integration import run_sv_variants
from isovar.sv_rna import reconstruct_sv_rna
from isovar.sv_rna_collection import SVSearchBudget


def _write_bam(path, contigs, records):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in contigs],
    }
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in records:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["name"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = spec.get("ref_id", 0)
            seg.reference_start = spec["ref_start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec["cigar"]
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            out.write(seg)
    pysam.sort("--no-PG", "-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def test_sv_proximal_retained_intron_short_read_and_long_read_recovery(tmp_path):
    """#823 (STK3): SV breakpoint 10 kb away in intron 1; exon 2 -> intron 2 readthrough translates."""
    # Plus-strand 3-exon gene on chr8:
    # Exon 1: [1000, 1060)  (60 bp, starts with ATG)
    # Intron 1: [1060, 20000)  <-- SV translocation breakpoint at 10000 (~10 kb from exon 2!)
    # Exon 2: [20000, 20060) (60 bp, 3' donor at 20059 -> intron 2 starts at 20060)
    # Intron 2: [20060, 25000) <-- retained intron readthrough encoding YLSVILLKY + TAA stop!
    # Exon 3: [25000, 25060) (60 bp, ends with TAA)
    exon1 = "ATG" + "GCT" * 19  # 60 bp: M + 19*A
    exon2 = "CAG" * 20  # 60 bp: 20*Q
    exon3 = "GAC" * 19 + "TAA"  # 60 bp: 19*D + *
    # Retained intron sequence starting right at 20060:
    # TAC TTA AGC GTG ATC TTG CTC AAG TAT (YLSVILLKY) + ATT AAA (IK) + TAA (*) + tail
    intron2_seq = (
        "GTTTGCAACTAT"  # VCNY (12 bp)
        "TACTTAAGCGTGATCTTGCTCAAGTAT"  # YLSVILLKY (27 bp)
        "ATTAAATCTACCTAA"  # IKST* (15 bp)
        "GGGGCCCCAAAATTTTGGGGCCCCAAAATTTT"  # 32 bp downstream tail (total 86 bp)
    )
    assert len(exon1) == 60 and len(exon2) == 60 and len(exon3) == 60

    ref = FusionReference(
        transcript_id="ENST_STK3_SYN",
        reference_name="GRCh38",
        annotation="test",
        contig="8",
        strand="+",
        exons=((1000, 1060), (20000, 20060), (25000, 25060)),
        sequence=exon1 + exon2 + exon3,
        cds_start=0,
        cds_end=180,
    )
    donor = FusionBreakpoint("3", 5000, "+")
    acceptor = FusionBreakpoint("8", 10000, "+")

    # Short-read tiling across exon 2 -> intron 2:
    # - 4 reads span exon 2 + first 25 bp of intron 2 (overlap exon 2)
    # - 4 reads lie purely inside intron 2 (positions 20065..20146, recovered via on-demand intron fetch!)
    exon2_and_entry = exon2 + intron2_seq[:25]
    intron_tile = intron2_seq[5:]  # starts at 20065 (purely intronic, overlaps 20 bp with exon2_and_entry!)
    records = []
    for i in range(4):
        records.append({
            "name": f"bridge_{i}",
            "ref_id": 0,
            "ref_start": 20000,
            "cigar": [(0, len(exon2_and_entry))],
            "seq": exon2_and_entry,
        })
        records.append({
            "name": f"intron_tile_{i}",
            "ref_id": 0,
            "ref_start": 20065,
            "cigar": [(0, len(intron_tile))],
            "seq": intron_tile,
        })

    bam_path = _write_bam(tmp_path / "stk3_short.bam", [("8", 40000), ("3", 20000)], records)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        res = reconstruct_sv_rna(
            bam,
            event_id="stk3_t3_8",
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=[],
            references=[ref],
            sample_id="HCC1395",
            source="short_rna",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector.for_rna_paths(),
            min_overlap=15,
        )

    assert res["status"] == "regional_candidates_only"
    assert len(res["paths"]) >= 1
    ri_paths = [p for p in res["paths"] if p["event_linkage"]["status"] == "regional_retained_intron"]
    assert ri_paths
    path = ri_paths[0]
    assert path["event_linkage"]["somatic_causation_proven"] is False
    assert any(j["relation"] == "regional_retained_intron" and j["kinds"] == ["retained_intron"] for j in path["junctions"])
    assert path["frame_status"] == "translated"
    tr = path["translations"][0]
    assert tr["ends_with_stop_codon"] is True
    assert tr["departure_relations"] == ["regional_retained_intron"]
    assert "VCNYYLSVILLKYIKST" in tr["amino_acids"]
    assert "YLSVILLKY" in {p["sequence"] for p in tr["candidate_peptides"]}

    # A full intron region is read once. Without it, the extra request
    # also sees the four bridge reads. Both views reuse the complete plan.
    for regions, scans in (([("8", 20060, 20560)], 8), ([], 12)):
        budget = SVSearchBudget(flank=11000, max_scanned_records=scans)
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for _ in range(2):
                covered = reconstruct_sv_rna(
                    bam, event_id="stk3_t3_8", reference_name="GRCh38", donor=donor,
                    acceptor=acceptor, regions=regions, references=[ref],
                    sample_id="HCC1395", source="short_rna", event_provenance={"caller": "test"},
                    read_collector=ReadCollector.for_rna_paths(), min_overlap=15, budget=budget)
                assert budget.scanned_records == scans
                assert covered["paths"] == res["paths"]

    # Disabling include_retained_introns suppresses retained-intron seeding cleanly
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        res_off = reconstruct_sv_rna(
            bam,
            event_id="stk3_t3_8",
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=[],
            references=[ref],
            sample_id="HCC1395",
            source="short_rna",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector.for_rna_paths(),
            include_retained_introns=False,
        )
    assert res_off["status"] == "no_candidate_paths"
    assert res_off["paths"] == []

    # Dense mode preserves regional_retained_intron junctions without crashing
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        res_dense = reconstruct_sv_rna(
            bam,
            event_id="stk3_t3_8",
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=[],
            references=[ref],
            sample_id="HCC1395",
            source="short_rna",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector.for_rna_paths(),
            min_overlap=15,
            dense_support=True,
        )
    assert any(
        j["relation"] == "regional_retained_intron"
        for p in res_dense["paths"]
        for j in p["junctions"]
    )


def test_sv_retained_intron_guardrails_short_overhang_and_alternative_exon(tmp_path):
    """Short (<10 bp) intronic overhangs and bases exonic in another isoform do not seed retained introns."""
    exon1 = "ATG" + "GCT" * 19
    exon2 = "CAG" * 20
    exon3 = "GAC" * 19 + "TAA"
    intron_ext = "GTTTGCAACTATTACTTAAGCGTGATC"  # 27 bp

    ref_short_ex2 = FusionReference(
        transcript_id="ENST_SHORT",
        reference_name="GRCh38",
        annotation="test",
        contig="8",
        strand="+",
        exons=((1000, 1060), (20000, 20060), (25000, 25060)),
        sequence=exon1 + exon2 + exon3,
        cds_start=0,
        cds_end=180,
    )
    # Alternative isoform where 20060..20090 is already part of a longer exon 2
    ref_long_ex2 = FusionReference(
        transcript_id="ENST_LONG",
        reference_name="GRCh38",
        annotation="test",
        contig="8",
        strand="+",
        exons=((1000, 1060), (20000, 20090), (25000, 25060)),
        sequence=exon1 + exon2 + intron_ext + "AAA" + exon3,
        cds_start=0,
        cds_end=210,
    )
    donor = FusionBreakpoint("3", 5000, "+")
    acceptor = FusionBreakpoint("8", 10000, "+")

    # Case 1: Only 5 bp overhang into intron (< MIN_RETAINED_INTRON_OVERHANG=10) -> no path
    bam_short = _write_bam(
        tmp_path / "short_overhang.bam",
        [("8", 40000), ("3", 20000)],
        [{"name": f"r{i}", "ref_start": 20000, "cigar": [(0, 65)], "seq": exon2 + intron_ext[:5]} for i in range(4)],
    )
    with pysam.AlignmentFile(str(bam_short), "rb") as bam:
        res_short = reconstruct_sv_rna(
            bam,
            event_id="guard_short",
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=[],
            references=[ref_short_ex2],
            sample_id="S",
            source="rna",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector.for_rna_paths(),
        )
    assert res_short["status"] == "no_candidate_paths"

    # Case 2: 27 bp readthrough past ENST_SHORT exon 2, but exonic in ENST_LONG -> no false retained intron
    bam_alt_ex = _write_bam(
        tmp_path / "alt_exon.bam",
        [("8", 40000), ("3", 20000)],
        [{"name": f"r{i}", "ref_start": 20000, "cigar": [(0, len(exon2 + intron_ext))], "seq": exon2 + intron_ext} for i in range(4)],
    )
    with pysam.AlignmentFile(str(bam_alt_ex), "rb") as bam:
        res_alt = reconstruct_sv_rna(
            bam,
            event_id="guard_alt_ex",
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=[],
            references=[ref_short_ex2, ref_long_ex2],
            sample_id="S",
            source="rna",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector.for_rna_paths(),
        )
    assert res_alt["status"] == "no_candidate_paths"


def test_run_sv_variants_emits_retained_intron_isovar_result_minus_strand(tmp_path):
    """#823: run_sv_variants surfaces SV-proximal retained-intron ProteinSequence on minus strand."""
    # Minus-strand 3-exon gene on chr8 (5'->3' right to left, mirroring STK3):
    # Exon 1 (5'): 1-based 25001..25060 (0-based [25000, 25060))
    # Intron 1: [10060, 25000) <-- SV breakpoint at 18000 (8 kb from exon 2!)
    # Exon 2: 1-based 10001..10060 (0-based [10000, 10060)), 3' donor at base 10000 -> intron 2 at 9999..
    # Exon 3 (3'): 1-based 5001..5060 (0-based [5000, 5060))
    exon1_tx = "ATG" + "GCT" * 19
    exon2_tx = "CAG" * 20
    exon3_tx = "GAC" * 19 + "TAA"
    intron2_tx = "GTTTGCAACTATTACTTAAGCGTGATCTTGCTCAAGTATATTAAATCTACCTAA"  # VCNYYLSVILLKYIKST*

    tx_seq = exon1_tx + exon2_tx + exon3_tx
    # Genomic + sequence spanning intron2 (downstream in tx -> left in genome) + exon2
    read_genomic = reverse_complement_dna(exon2_tx + intron2_tx)
    ref_start = 10000 - len(intron2_tx)  # 9946..10060

    fake_exons = [
        SimpleNamespace(start=25001, end=25060),
        SimpleNamespace(start=10001, end=10060),
        SimpleNamespace(start=5001, end=5060),
    ]
    fake_tx = SimpleNamespace(
        id="ENST_MINUS_STK3",
        name="STK3-201",
        contig="8",
        strand="-",
        start=5001,
        end=25060,
        is_protein_coding=True,
        complete=True,
        exons=fake_exons,
        exon_intervals=[(25001, 25060), (10001, 10060), (5001, 5060)],
        sequence=tx_seq,
        first_start_codon_spliced_offset=0,
        last_stop_codon_spliced_offset=179,
        contains_start_codon=True,
        contains_stop_codon=True,
        start_codon_complete=True,
        stop_codon_complete=True,
        start_codon_spliced_offsets=[0, 1, 2],
        stop_codon_spliced_offsets=[177, 178, 179],
        gene_name="STK3",
    )

    class _MiniGenome:
        reference_name = "GRCh38"
        release = 115
        fasta = None

        def contigs(self):
            return ["3", "8"]

        def contig_names(self):
            return ["3", "8"]

        def gene_ids_at_locus(self, contig, position, end=None):
            return [g.id for g in self.genes_at_locus(contig, position, end)]

        def transcript_ids_at_locus(self, contig, position, end=None):
            return [t.id for t in self.transcripts_at_locus(contig, position, end)]

        def genes_at_locus(self, contig, position, end=None):
            lo = position
            hi = position if end is None else end
            if str(contig) == "8" and lo <= 25060 and hi >= 5001:
                return [SimpleNamespace(id="ENSG_STK3", name="STK3", transcripts=[fake_tx])]
            return []

        def transcripts_at_locus(self, contig, position, end=None):
            lo = position
            hi = position if end is None else end
            if str(contig) == "8" and lo <= 25060 and hi >= 5001:
                return [fake_tx]
            return []

        def transcript_by_id(self, tid):
            if tid == fake_tx.id:
                return fake_tx
            raise ValueError(tid)

    genome = _MiniGenome()
    sv = StructuralVariant(
        contig="3",
        start=5000,
        end=5000,
        sv_type="BND",
        mate_contig="8",
        mate_start=18000,
        alt="N]8:18000]",
        genome=genome,
    )
    bam_path = _write_bam(
        tmp_path / "stk3_minus.bam",
        [("8", 40000), ("3", 20000)],
        [{"name": f"m{i}", "ref_start": ref_start, "cigar": [(0, len(read_genomic))], "seq": read_genomic} for i in range(4)],
    )

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        results = run_sv_variants(
            [sv],
            bam,
            genome=genome,
            read_collector=ReadCollector.for_rna_paths(),
            protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=3),
            sample_id="HCC1395",
            source="minus_rna",
        )
    assert len(results) == 1
    res = results[0]
    assert res.num_alt_fragments == 4
    assert len(res.sorted_protein_sequences) == 1
    prot = res.sorted_protein_sequences[0]
    assert prot.ends_with_stop_codon is True
    assert "YLSVILLKY" in prot.amino_acids
    assert prot.amino_acids[prot.mutation_start_idx:] == "VCNYYLSVILLKYIKST"
    assert prot.translations[0].source_kind == "sv_rna_retained_intron"
    assert ContigResolver is not None
