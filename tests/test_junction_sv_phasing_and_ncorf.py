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

"""Tests for unified phasing and breakpoint ncORF support on junction-reconstructed SVs (#1085 PR C)."""

from dataclasses import replace
from types import SimpleNamespace

import orfdata
import pysam
from pyensembl import EnsemblRelease
from varcode import StructuralVariant, Variant

from isovar import (
    IsovarReadPhasing,
    ProteinSequenceCreator,
    ReadCollector,
    run_isovar,
)
from isovar.ncorf_catalog import (
    assess_sv_breakpoint_nc_orfs,
    resolve_nc_orf_catalog,
    sv_breakpoint_nc_orf_overlap_keys,
)
from isovar.phasing import allele_fragment_table, assess_four_gamete, variant_order_key
from isovar.read_evidence import ReadEvidence
from tests.test_sv_integration import (
    ACCEPTOR_DNA,
    DONOR_DNA,
    _make_fake_genome,
    _write_sv_vcf,
)
from tests.test_sv_rna import aligned, link


def _make_phasing_genome():
    """Extend ``_make_fake_genome`` with locus ID helpers required by ``Variant.effects()``."""
    genome = _make_fake_genome()
    tx_by_id = {
        tx.id: tx
        for contig in genome.contigs()
        for tx in genome.transcripts_at_locus(contig, 1, 20000)
    }
    gene_by_id = {tx.gene.id: tx.gene for tx in tx_by_id.values()}
    genome.species = SimpleNamespace(latin_name="homo_sapiens", tax_id=9606)
    for tx in tx_by_id.values():
        tx.genome = genome
        tx.complete = True
        tx.start = tx.exons[0].start
        tx.end = tx.exons[0].end
        tx.exon_intervals = [(tx.exons[0].start, tx.exons[0].end)]
        tx.coding_sequence = tx.sequence
        tx.coding_sequence_position_ranges = [(tx.exons[0].start, tx.exons[0].end)]
        tx.start_codon_spliced_offsets = [0, 1, 2]
        tx.stop_codon_spliced_offsets = [len(tx.sequence) - 3, len(tx.sequence) - 2, len(tx.sequence) - 1]
        tx.spliced_offset = lambda pos, _tx=tx: pos - _tx.exons[0].start
        tx.protein_sequence = "MAEGSKVLRPAA" if tx.id == "ENST_DONOR1" else "FWDYINQK"
        tx.exons[0].contig = tx.contig
        tx.exons[0].strand = tx.strand
        tx.exons[0].exon_id = f"ENSE_{tx.id}"
        tx.exons[0].length = tx.exons[0].end - tx.exons[0].start + 1

    genome.gene_ids_at_locus = lambda contig, start, end=None: [
        g.id for g in genome.genes_at_locus(contig, start, end)
    ]
    genome.transcript_ids_at_locus = lambda contig, start, end=None: [
        t.id for t in genome.transcripts_at_locus(contig, start, end)
    ]
    genome.gene_by_id = lambda gid: gene_by_id[gid]
    return genome


def _mutate_base(seq: str, index: int, new_base: str) -> str:
    assert seq[index] != new_base
    return seq[:index] + new_base + seq[index + 1 :]


def _write_phasing_bam(
    tmp_path,
    *,
    filename="phasing.bam",
    chimeric_specs,
    linear_donor_specs=(),
):
    """Build a sorted/indexed BAM with chimeric split reads and optional linear donor reads."""
    header = pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[dict(SN="1", LN=20000), dict(SN="2", LN=20000)],
            RG=[dict(ID="a")],
        )
    )
    placements = (
        [("1", 1000 + i, "+") for i in range(len(DONOR_DNA))]
        + [("2", 2000 + i, "+") for i in range(len(ACCEPTOR_DNA))]
    )
    unsorted = tmp_path / f"unsorted_{filename}"
    bam_path = tmp_path / filename
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for qname, donor_seq, acceptor_seq in chimeric_specs:
            fusion_seq = donor_seq + acceptor_seq
            for rec in link(aligned(qname, fusion_seq, placements)):
                seg = pysam.AlignedSegment(header)
                seg.query_name = rec.query_name
                seg.reference_id = header.get_tid(rec.reference_name)
                seg.reference_start = rec.reference_start
                seg.flag = rec.flag
                seg.cigarstring = rec.cigarstring
                seg.query_sequence = rec.query_sequence
                seg.query_qualities = rec.query_qualities
                seg.mapping_quality = 60
                seg.set_tag("RG", "a")
                if rec.has_tag("SA"):
                    seg.set_tag("SA", rec.get_tag("SA"))
                out.write(seg)
        for qname, donor_seq in linear_donor_specs:
            full_seq = donor_seq + "GCCGCTTAA"
            seg = pysam.AlignedSegment(header)
            seg.query_name = qname
            seg.reference_id = header.get_tid("1")
            seg.reference_start = 1000
            seg.flag = 0
            seg.cigarstring = f"{len(full_seq)}M"
            seg.query_sequence = full_seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(full_seq))
            seg.mapping_quality = 60
            seg.set_tag("RG", "a")
            out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    return bam_path


def test_bnd_cis_phasing_with_donor_and_acceptor_snvs(tmp_path, monkeypatch):
    """BND fusion phases in cis with both a donor SNP (primary piece) and an acceptor SNP (SA piece)."""
    genome = _make_phasing_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # Donor SNP at 1-based pos 1016 (0-based index 15 in DONOR_DNA: 'A' -> 'G')
    donor_idx = 15
    assert DONOR_DNA[donor_idx] == "A"
    donor_alt_seq = _mutate_base(DONOR_DNA, donor_idx, "G")
    donor_snv = Variant("1", 1001 + donor_idx, "A", "G", genome=genome)

    # Acceptor SNP at 1-based pos 2011 (0-based index 10 in ACCEPTOR_DNA: 'A' -> 'C')
    acc_idx = 10
    assert ACCEPTOR_DNA[acc_idx] == "A"
    acc_alt_seq = _mutate_base(ACCEPTOR_DNA, acc_idx, "C")
    acc_snv = Variant("2", 2001 + acc_idx, "A", "C", genome=genome)

    bam_path = _write_phasing_bam(
        tmp_path,
        filename="cis.bam",
        chimeric_specs=[
            (f"cis_frag_{i}", donor_alt_seq, acc_alt_seq) for i in range(3)
        ],
    )
    sv_vcf = _write_sv_vcf(tmp_path)

    results = run_isovar(
        variants=[donor_snv, acc_snv],
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    by_var = {r.variant: r for r in results}
    sv_res = next(r for r in results if getattr(r.variant, "is_structural", False))
    donor_res = by_var[donor_snv]
    acc_res = by_var[acc_snv]

    # Real genomic placement tuples (tid, ref_start, cigar, is_reverse) on SV witness reads
    assert len(sv_res.read_evidence.alt_reads) == 3
    for read in sv_res.read_evidence.alt_reads:
        assert len(read.source_alignments) == 1
        _seg_id, placement = read.source_alignments[0]
        assert isinstance(placement, tuple) and len(placement) == 4
        assert placement[0] == 0 and placement[1] == 1000
        assert len(read.source_alignment_paths) == 1

    # Exact four-gamete tables for both donor (primary) and acceptor (reciprocal SA) SNPs
    assert allele_fragment_table(sv_res.variant, sv_res, donor_snv, donor_res) == (3, 0, 0, 0)
    assert allele_fragment_table(sv_res.variant, sv_res, acc_snv, acc_res) == (3, 0, 0, 0)

    # All three variants phase into one unified PhaseGroup
    assert donor_snv in sv_res.phased_variants_in_supporting_reads
    assert acc_snv in sv_res.phased_variants_in_supporting_reads
    assert sv_res.variant in donor_res.phased_variants_in_supporting_reads
    assert sv_res.variant in acc_res.phased_variants_in_supporting_reads
    assert sv_res.phase_group_from_supporting_reads is not None
    assert sv_res.phase_group_from_supporting_reads == donor_res.phase_group_from_supporting_reads
    assert set(sv_res.phase_group_from_supporting_reads.somatic_variants) == {
        donor_snv,
        acc_snv,
        sv_res.variant,
    }

    phasing = IsovarReadPhasing(results)
    assert phasing.in_cis(sv_res.variant, donor_snv) is True
    assert phasing.in_cis(sv_res.variant, acc_snv) is True


def test_bnd_trans_control_does_not_phase(tmp_path, monkeypatch):
    """Chimeric reads carrying SNV REF + separate non-chimeric reads carrying SNV ALT must NOT phase."""
    genome = _make_phasing_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    donor_idx = 15
    donor_alt_seq = _mutate_base(DONOR_DNA, donor_idx, "G")
    donor_snv = Variant("1", 1001 + donor_idx, "A", "G", genome=genome)

    bam_path = _write_phasing_bam(
        tmp_path,
        filename="trans.bam",
        chimeric_specs=[
            (f"chim_ref_{i}", DONOR_DNA, ACCEPTOR_DNA) for i in range(3)
        ],
        linear_donor_specs=[
            (f"lin_alt_{i}", donor_alt_seq) for i in range(3)
        ],
    )
    sv_vcf = _write_sv_vcf(tmp_path)

    results = run_isovar(
        variants=[donor_snv],
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    sv_res = next(r for r in results if getattr(r.variant, "is_structural", False))
    donor_res = next(r for r in results if r.variant == donor_snv)

    assert allele_fragment_table(sv_res.variant, sv_res, donor_snv, donor_res) == (0, 3, 0, 0)
    assert sv_res.phased_variants_in_supporting_reads == set()
    assert donor_res.phased_variants_in_supporting_reads == set()
    assert sv_res.phase_group_from_supporting_reads is None
    assert IsovarReadPhasing(results).in_cis(sv_res.variant, donor_snv) is not True


def test_bnd_noise_control_does_not_false_phase(tmp_path, monkeypatch):
    """50 (or 20) chimeric SNV-REF reads + 2 error chimeric SNV-ALT reads must NOT false-phase as cis."""
    genome = _make_phasing_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    donor_idx = 15
    donor_alt_seq = _mutate_base(DONOR_DNA, donor_idx, "G")
    donor_snv = Variant("1", 1001 + donor_idx, "A", "G", genome=genome)
    sv_vcf = _write_sv_vcf(tmp_path)

    # Test both high-depth (50 REF + 2 error ALT) and moderate-depth (20 REF + 2 error ALT,
    # where raw Binomial(22, 0.01) >= 2 has p=0.02 <= 0.05 without the unmeasured-ref guard).
    for n_ref in (50, 20):
        bam_path = _write_phasing_bam(
            tmp_path,
            filename=f"noise_{n_ref}.bam",
            chimeric_specs=(
                [(f"chim_ref_{i}", DONOR_DNA, ACCEPTOR_DNA) for i in range(n_ref)]
                + [(f"chim_err_{i}", donor_alt_seq, ACCEPTOR_DNA) for i in range(2)]
            ),
            linear_donor_specs=[(f"lin_alt_{i}", donor_alt_seq) for i in range(5)],
        )
        results = run_isovar(
            variants=[donor_snv],
            alignment_file=str(bam_path),
            sv_variants=str(sv_vcf),
            sv_genome=genome,
            read_collector=ReadCollector(soft_clips="raw"),
            protein_sequence_creator=ProteinSequenceCreator(),
            nc_orf_catalog=None,
        )
        sv_res = next(r for r in results if getattr(r.variant, "is_structural", False))
        donor_res = next(r for r in results if r.variant == donor_snv)

        assert allele_fragment_table(sv_res.variant, sv_res, donor_snv, donor_res) == (2, n_ref, 0, 0)
        assert sv_res.phased_variants_in_supporting_reads == set()
        assert donor_res.phased_variants_in_supporting_reads == set()
        assert sv_res.phase_group_from_supporting_reads is None
        assert IsovarReadPhasing(results).in_cis(sv_res.variant, donor_snv) is not True

    # Direct unit verification of assess_four_gamete unmeasured-ref symmetry
    assert assess_four_gamete(2, 20, 0, 0, first_ref_unmeasured=True) is None
    assert assess_four_gamete(2, 0, 20, 0, second_ref_unmeasured=True) is None
    assert assess_four_gamete(3, 0, 0, 0, first_ref_unmeasured=True) is True
    assert assess_four_gamete(3, 0, 0, 0, second_ref_unmeasured=True) is True


def test_bnd_germline_phasing_discovers_donor_germline_snp(tmp_path, monkeypatch):
    """Germline SNPs covered by a junction SV's chimeric reads populate germline_read_evidence."""
    genome = _make_phasing_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    donor_idx = 15
    donor_alt_seq = _mutate_base(DONOR_DNA, donor_idx, "G")
    germline_snv = Variant("1", 1001 + donor_idx, "A", "G", genome=genome)

    bam_path = _write_phasing_bam(
        tmp_path,
        filename="germline_bnd.bam",
        chimeric_specs=[
            (f"cis_germ_{i}", donor_alt_seq, ACCEPTOR_DNA) for i in range(3)
        ],
    )
    sv_vcf = _write_sv_vcf(tmp_path)

    results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        germline_variants=[germline_snv],
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    sv_res = results[0]
    assert germline_snv in sv_res.germline_read_evidence
    assert len(sv_res.germline_read_evidence[germline_snv].alt_reads) == 3
    assert IsovarReadPhasing(results).in_cis(sv_res.variant, germline_snv) is True


def test_variant_order_key_handles_structural_variants_with_missing_ref_alt():
    """variant_order_key sorts StructuralVariants with ref=None/alt=None without TypeError."""
    sv_del = StructuralVariant("1", 1000, "DEL", end=2000)
    sv_inv = StructuralVariant("1", 1000, "INV", end=2000)
    sv_bnd = StructuralVariant("1", 1000, "BND", ref="A", alt="A[2:2000[", mate_contig="2", mate_start=2000)
    lit = Variant("1", 1000, "A", "G")
    ordered = sorted([sv_inv, sv_bnd, lit, sv_del], key=variant_order_key)
    assert len(ordered) == 4
    assert ordered == sorted(reversed(ordered), key=variant_order_key)
    assert len({variant_order_key(v) for v in ordered}) == 4


def test_sv_breakpoint_ncorf_overlap_real_grch38_and_run_isovar(tmp_path, monkeypatch):
    """BND breakpoints overlapping a bundled/supplied ORFdata ncORF populate nc_orf_result cleanly."""
    # 1. Real GRCh38 bundled ORFdata catalog: DYNLL2 dORF c17norep133 covers chr17:58089866.
    grch38 = EnsemblRelease.cached(87)
    bundled_cat, bundled_idx = resolve_nc_orf_catalog("bundled", genome=grch38)
    assert bundled_cat is not None and bundled_idx is not None

    hit_bnd = StructuralVariant(
        "17",
        58089866,
        "BND",
        ref="G",
        alt="G[1:100000[",
        mate_contig="1",
        mate_start=100000,
        genome=grch38,
    )
    miss_bnd = StructuralVariant(
        "1",
        100000,
        "BND",
        ref="A",
        alt="A[2:200000[",
        mate_contig="2",
        mate_start=200000,
        genome=grch38,
    )
    assert "c17norep133" in sv_breakpoint_nc_orf_overlap_keys(bundled_idx, hit_bnd)
    assert sv_breakpoint_nc_orf_overlap_keys(bundled_idx, miss_bnd) == ()

    # Zero-alt evidence reports status='no_alt_reads'
    empty_ev = ReadEvidence(58089866, "G", "G[1:100000[", (), (), ())
    no_alt_res = assess_sv_breakpoint_nc_orfs(
        hit_bnd, empty_ev, None, bundled_cat, bundled_idx, grch38
    )
    assert no_alt_res is not None
    assert no_alt_res["status"] == "no_alt_reads"
    assert "c17norep133" in no_alt_res["overlapping_orf_ids"]

    # Non-empty alt evidence binds real GRCh38 transcript and reports status='breakpoint_overlap'
    dummy_alt_ev = ReadEvidence(58089866, "G", "G[1:100000[", (), (SimpleNamespace(name="r1"),), ())
    hit_res = assess_sv_breakpoint_nc_orfs(
        hit_bnd, dummy_alt_ev, None, bundled_cat, bundled_idx, grch38
    )
    assert hit_res is not None
    assert hit_res["status"] == "breakpoint_overlap"
    assert hit_res["bound_models"] >= 1
    assert any(entry["orf_id"] == "c17norep133" for entry in hit_res["bound_orfs"])
    assert hit_res["result"] is None

    # 2. End-to-end run_isovar attaches breakpoint nc_orf_result on overlapping BND and leaves
    # non-overlapping BND as None.
    genome = _make_phasing_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    bam_path = _write_phasing_bam(
        tmp_path,
        filename="ncorf_bnd.bam",
        chimeric_specs=[(f"fus_{i}", DONOR_DNA, ACCEPTOR_DNA) for i in range(3)],
    )
    sv_vcf = _write_sv_vcf(tmp_path)

    template = bundled_cat.get("c17norep133")
    ref_ctx = orfdata.ReferenceContext(
        taxon_id=9606,
        species="homo_sapiens",
        genome_build="GRCh38",
        annotation_name="ensembl",
        annotation_version="115",
    )
    overlap_rec = replace(
        template,
        orf_id="test_bp_ncorf_1",
        transcript_id="ENST_DONOR1",
        gene_id="ENSG_DONOR1",
        gene_name="DONOR1",
        contig="1",
        strand="+",
        coding_blocks=((1001, 1039),),
        protein_sequence="MAEGSKVLRPAA",
        initiation_context=None,
        reference_context=ref_ctx,
    )
    far_rec = replace(
        overlap_rec,
        orf_id="test_far_ncorf_2",
        coding_blocks=((5001, 5039),),
    )
    hit_catalog = orfdata.ORFCatalog([overlap_rec], bundled_cat.metadata)
    miss_catalog = orfdata.ORFCatalog([far_rec], bundled_cat.metadata)

    hit_results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=hit_catalog,
    )
    assert len(hit_results) == 1
    assert hit_results[0].nc_orf_result is not None
    assert hit_results[0].nc_orf_result["status"] == "breakpoint_overlap"
    assert hit_results[0].nc_orf_result["overlapping_orf_ids"] == ["test_bp_ncorf_1"]
    assert hit_results[0].nc_orf_protein_candidates == ()

    miss_results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=miss_catalog,
    )
    assert len(miss_results) == 1
    assert miss_results[0].nc_orf_result is None
