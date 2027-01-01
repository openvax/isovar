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

"""Differential parity tests for optional Parakeet columnar read collection (#1088)."""

import sys

import numpy as np
import pysam
import pytest
from pyensembl import cached_release
from varcode import Variant, load_vcf

from isovar import (
    ReadCollector,
    classify_projected_alleles,
    coalesce_cigar_blocks,
    parakeet_alignment_available,
    project_batch_to_isovar_loci,
    run_isovar,
)
from isovar.parakeet_read_collection import (
    ALLELE_ALT,
    ALLELE_OTHER,
    ALLELE_REF,
    ALLELE_UNRESOLVED,
)
from tests.testing_helpers import data_path


requires_parakeet = pytest.mark.skipif(
    not parakeet_alignment_available(),
    reason="optional parakeet>=2.3 package is not installed",
)


def _allele_read_signature(read):
    return (
        read.prefix,
        read.allele,
        read.suffix,
        read.name,
        read.source_read_count,
        read.splice_junctions,
        read.source_alignments,
        read.source_alignment_paths,
        read.source_read_views,
        read.source_allele_qualities,
        read.is_secondary,
    )


def _assert_read_evidence_equal(ev_py, ev_par):
    assert ev_py.trimmed_base1_start == ev_par.trimmed_base1_start
    assert ev_py.trimmed_ref == ev_par.trimmed_ref
    assert ev_py.trimmed_alt == ev_par.trimmed_alt
    for bucket in ("ref_reads", "alt_reads", "other_reads"):
        py_sigs = [_allele_read_signature(r) for r in getattr(ev_py, bucket)]
        par_sigs = [_allele_read_signature(r) for r in getattr(ev_par, bucket)]
        assert py_sigs == par_sigs, f"Mismatch in {bucket}: {len(py_sigs)} vs {len(par_sigs)}"


def _write_indexed_bam_and_cram(tmp_path, ref_seq, contig, build_records):
    """Write identical sorted+indexed BAM and CRAM files over ``ref_seq``."""
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text(f">{contig}\n{ref_seq}\n")
    pysam.faidx(str(fasta_path))

    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": contig, "LN": len(ref_seq)}],
            "RG": [{"ID": "rg1", "SM": "tumor", "LB": "lib1"}],
        }
    )
    unsorted_bam = tmp_path / "unsorted.bam"
    sorted_bam = tmp_path / "reads.bam"
    sorted_cram = tmp_path / "reads.cram"
    with pysam.AlignmentFile(str(unsorted_bam), "wb", header=header) as out:
        for seg in build_records(header):
            out.write(seg)
    pysam.sort("-o", str(sorted_bam), str(unsorted_bam))
    pysam.index(str(sorted_bam))

    with pysam.AlignmentFile(str(sorted_bam), "rb") as src:
        with pysam.AlignmentFile(
            str(sorted_cram),
            "wc",
            header=src.header,
            reference_filename=str(fasta_path),
        ) as dst:
            for rec in src:
                dst.write(rec)
    pysam.index(str(sorted_cram))
    return sorted_bam, sorted_cram, fasta_path


def _make_seg(
    header,
    qname,
    ref_start,
    cigar,
    seq,
    *,
    flag=0,
    mapq=60,
    qual=None,
    omit_qual=False,
    rg="rg1",
    sa=None,
):
    seg = pysam.AlignedSegment(header)
    seg.query_name = qname
    seg.flag = flag
    seg.reference_id = 0 if not (flag & 0x4) else -1
    seg.reference_start = ref_start if not (flag & 0x4) else -1
    seg.mapping_quality = mapq
    if not (flag & 0x4):
        seg.cigarstring = cigar
    seg.query_sequence = seq
    if omit_qual:
        seg.query_qualities = None
    else:
        seg.query_qualities = (
            pysam.qualitystring_to_array("I" * len(seq)) if qual is None else qual
        )
    if rg is not None:
        seg.set_tag("RG", rg)
    if sa is not None:
        seg.set_tag("SA", sa)
    return seg


@requires_parakeet
def test_parakeet_low_level_eqx_coalescing_projection_and_classification(tmp_path):
    """Compiled CIGAR coalescing, locus projection, and allele classification handle
    --eqx ops, zero-width insertions, deletions, and splice skips identically to pure Python."""
    from parakeet.alignment import cigar_geometry, from_pysam

    ref_seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT" * 4

    def records(header):
        # 0: --eqx SNV ALT at pos0=20 (A->G), adjacent =/X/= ops must coalesce into 1 block!
        seq0 = ref_seq[10:20] + "G" + ref_seq[21:60]
        yield _make_seg(header, "eqx_alt", 10, "10=1X39=", seq0)
        # 1: REF read covering all loci
        yield _make_seg(header, "ref_read", 10, "50M", ref_seq[10:60])
        # 2: 3bp insertion after base1=30 (base0=[30, 30)) using consecutive I ops
        seq2 = ref_seq[10:30] + "TTT" + ref_seq[30:60]
        yield _make_seg(header, "ins_read", 10, "20M2I1I30M", seq2)
        # 3: 4bp deletion of base0=[40, 44)
        seq3 = ref_seq[10:40] + ref_seq[44:64]
        yield _make_seg(header, "del_read", 10, "30M4D20M", seq3)
        # 4: Splice skip N spanning [20, 45)
        seq4 = ref_seq[10:20] + ref_seq[45:65]
        yield _make_seg(header, "splice_read", 10, "10M25N20M", seq4)

    bam_path, _, _ = _write_indexed_bam_and_cram(tmp_path, ref_seq, "chr1", records)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        segs = list(bam.fetch("chr1", 0, 100))
    by_name = {s.query_name: idx for idx, s in enumerate(segs)}

    batch = from_pysam(segs)
    geom = cigar_geometry(batch.geometry)
    blocks = coalesce_cigar_blocks(geom)

    # 10=1X39= coalesces into a single gapless (0, 50, 10, 60) block.
    assert blocks.blocks_for_read(by_name["eqx_alt"]) == ((0, 50, 10, 60),)
    assert blocks.blocks_for_read(by_name["del_read"]) == ((0, 30, 10, 40), (30, 50, 44, 64))
    assert blocks.blocks_for_read(by_name["splice_read"]) == ((0, 10, 10, 20), (10, 30, 45, 65))

    # Project 3 loci simultaneously: SNV [20,21), zero-width INS [30,30), DEL [40,44).
    proj = project_batch_to_isovar_loci(
        geom,
        blocks,
        np.array([20, 30, 40], dtype=np.int64),
        np.array([21, 30, 44], dtype=np.int64),
    )
    codes = classify_projected_alleles(
        batch.geometry,
        proj,
        ref_alleles=[ref_seq[20], "", ref_seq[40:44]],
        alt_alleles=["G", "TTT", ""],
    )

    hit_map = {
        (segs[int(proj.read_idx[h])].query_name, int(proj.locus_idx[h])): (
            bool(proj.overlaps_splice[h]),
            int(proj.query_start[h]),
            int(proj.query_end[h]),
            int(codes[h]),
        )
        for h in range(len(proj))
    }
    assert hit_map[("eqx_alt", 0)] == (False, 10, 11, ALLELE_ALT)
    assert hit_map[("ref_read", 0)] == (False, 10, 11, ALLELE_REF)
    assert hit_map[("ins_read", 1)] == (False, 20, 23, ALLELE_ALT)
    assert hit_map[("ref_read", 1)] == (False, 20, 20, ALLELE_REF)
    assert hit_map[("del_read", 2)] == (False, 30, 30, ALLELE_ALT)
    assert hit_map[("ref_read", 2)] == (False, 30, 34, ALLELE_REF)
    # Splice read overlaps [19, 22) via its first exon block, but its N skip [20, 45)
    # overlaps locus 0 [20, 21), so it is flagged overlaps_splice=True and UNRESOLVED.
    assert hit_map[("splice_read", 0)] == (True, -1, -1, ALLELE_UNRESOLVED)


@requires_parakeet
@pytest.mark.parametrize("soft_clips", ["auto", "none", "raw"])
@pytest.mark.parametrize("merge_mates", [True, False])
def test_parakeet_exact_parity_on_real_illumina_b16_bam(soft_clips, merge_mates):
    """Exact bit-for-bit parity on real B16 Illumina PE tumor RNA across all soft-clip and mate-merge modes."""
    vcf_path = data_path("data/b16.f10/b16.vcf")
    bam_path = data_path("data/b16.f10/b16.combined.sorted.bam")
    variants = load_vcf(vcf_path)

    rc_py = ReadCollector(
        soft_clips=soft_clips,
        merge_overlapping_fragments=merge_mates,
        use_parakeet=False,
    )
    rc_par = ReadCollector(
        soft_clips=soft_clips,
        merge_overlapping_fragments=merge_mates,
        use_parakeet=True,
    )
    assert rc_py.collection_parameters() == rc_par.collection_parameters()

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        py_items = list(rc_py.read_evidence_and_activity_generator(variants, bam))
        par_items = list(rc_par.read_evidence_and_activity_generator(variants, bam))

    assert len(py_items) == len(par_items) == len(variants)
    for (v_py, ev_py, act_py), (v_par, ev_par, act_par) in zip(py_items, par_items):
        assert v_py == v_par
        _assert_read_evidence_equal(ev_py, ev_par)
        assert act_py == act_par

    # End-to-end run_isovar parity on protein sequences and records.
    if soft_clips == "auto" and merge_mates:
        res_py = run_isovar(variants=vcf_path, alignment_file=bam_path, read_collector=rc_py)
        res_par = run_isovar(variants=vcf_path, alignment_file=bam_path, read_collector=rc_par)
        assert len(res_py) == len(res_par)
        for r_py, r_par in zip(res_py, res_par):
            assert r_py.to_record() == r_par.to_record()


@requires_parakeet
def test_parakeet_exact_parity_on_deep_colo829_illumina_locus():
    """Exact bit-for-bit parity on the 6,001-read COLO829 chr12 locus (also exercises auto threshold)."""
    genome = cached_release(87)
    variant = Variant("12", 118246166, "G", "A", genome=genome)
    bam_path = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")

    rc_py = ReadCollector(use_parakeet=False)
    rc_par = ReadCollector(use_parakeet=True)
    rc_auto = ReadCollector(use_parakeet="auto")

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        ev_py, act_py = rc_py.read_evidence_and_activity_for_variant(variant, bam)
        ev_par, act_par = rc_par.read_evidence_and_activity_for_variant(variant, bam)
        ev_auto, act_auto = rc_auto.read_evidence_and_activity_for_variant(variant, bam)

    assert len(ev_py.ref_reads) > 2000
    _assert_read_evidence_equal(ev_py, ev_par)
    _assert_read_evidence_equal(ev_py, ev_auto)
    assert act_py == act_par == act_auto


@requires_parakeet
def test_parakeet_exact_parity_on_real_pacbio_kinnex_and_ont_long_reads(tmp_path):
    """Exact bit-for-bit parity on real PacBio Kinnex (--eqx) and ONT long-read BAM fixtures."""
    genome = cached_release(87)

    # 1. Real PacBio Kinnex long reads (HCC1395)
    hcc_vcf = data_path("data/hcc1395_colo829_original/hcc1395_selected.vcf")
    hcc_bam = data_path("data/hcc1395_colo829_original/hcc1395_srr23456709.bam")
    variants = load_vcf(hcc_vcf, genome=genome, only_passing=False)
    rc_py = ReadCollector(use_parakeet=False)
    rc_par = ReadCollector(use_parakeet=True)

    with pysam.AlignmentFile(hcc_bam, "rb") as bam:
        py_hcc = list(rc_py.read_evidence_and_activity_generator(variants, bam))
        par_hcc = list(rc_par.read_evidence_and_activity_generator(variants, bam))

    assert len(py_hcc) == len(par_hcc) and len(py_hcc) > 0
    for (v_py, ev_py, act_py), (v_par, ev_par, act_par) in zip(py_hcc, par_hcc):
        assert v_py == v_par
        _assert_read_evidence_equal(ev_py, ev_par)
        assert act_py == act_par

    # 2. Real ONT cDNA long reads (ont_pcb114_hg002.bam, sorted+indexed in tmp_path)
    ont_src = data_path("data/read_ends/ont_pcb114_hg002.bam")
    ont_sorted = tmp_path / "ont_sorted.bam"
    pysam.sort("-o", str(ont_sorted), ont_src)
    pysam.index(str(ont_sorted))
    with pysam.AlignmentFile(str(ont_sorted), "rb") as bam:
        first_mapped = next(
            r for r in bam.fetch(until_eof=True)
            if not r.is_unmapped and r.query_sequence and r.cigartuples
        )
        contig = bam.get_reference_name(first_mapped.reference_id)
        pairs = first_mapped.get_aligned_pairs(matches_only=True)
        q_idx, r_pos = pairs[min(25, len(pairs) - 1)]
        ref_base = first_mapped.query_sequence[q_idx].upper()
        alt_base = "C" if ref_base != "C" else "G"
        ont_variant = Variant(contig.removeprefix("chr"), r_pos + 1, ref_base, alt_base, genome=genome)
        ev_py, act_py = rc_py.read_evidence_and_activity_for_variant(ont_variant, bam)
        ev_par, act_par = rc_par.read_evidence_and_activity_for_variant(ont_variant, bam)

    assert len(ev_py.ref_reads) + len(ev_py.alt_reads) + len(ev_py.other_reads) > 0
    _assert_read_evidence_equal(ev_py, ev_par)
    assert act_py == act_par


@requires_parakeet
@pytest.mark.parametrize("use_without_qual", [True, False])
def test_parakeet_exact_parity_on_cram_indels_soft_clips_mates_and_missing_qual(
    tmp_path, use_without_qual
):
    """Exact bit-for-bit parity on real indexed CRAM covering PE mate merging, indels,
    compound indels, soft clips, splice skips, missing QUAL ('*'), and multi-variant windows."""
    genome = cached_release(87)
    ref_seq = (
        "ATGGCAGAAGGTTCTAAAGTTCTTCGTCCTGCTTGGGATTTTTGGGATTATATTAATCAGAAATAACGTACGTACGTA"
        "GCTAGCTAGCTAGCTAGCTAGCTAGCTTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
    )
    # Build variants spanning SNV, 3bp insertion, 4bp deletion, and 2->3 compound indel
    # within one windowed fetch on contig "1".
    v_snv = Variant("1", 21, ref_seq[20], "C" if ref_seq[20] != "C" else "G", genome=genome)
    v_ins = Variant("1", 35, ref_seq[34], ref_seq[34] + "GGG", genome=genome)
    v_del = Variant("1", 50, ref_seq[49:54], ref_seq[49], genome=genome)
    v_cmp = Variant("1", 70, ref_seq[69:71], "AAA", genome=genome)
    variants = [v_snv, v_ins, v_del, v_cmp]

    def records(header):
        # Overlapping PE mate pair carrying SNV alt + soft clip
        snv_seq = ref_seq[5:20] + v_snv.alt + ref_seq[21:60]
        yield _make_seg(header, "pair_alt", 5, "55M", snv_seq, flag=0x41)
        yield _make_seg(header, "pair_alt", 12, "48M", snv_seq[7:], flag=0x81)
        # Missing base qualities (QUAL == "*") on ONT-style --eqx read carrying SNV alt
        yield _make_seg(header, "ont_no_qual", 5, "15=1X39=", snv_seq, omit_qual=True)
        # 3bp insertion after base1=35 (base0=35)
        ins_seq = ref_seq[15:35] + "GGG" + ref_seq[35:65]
        yield _make_seg(header, "ins_alt", 15, "20M3I30M", ins_seq)
        # 4bp deletion of base0=[50, 54)
        del_seq = ref_seq[25:50] + ref_seq[54:85]
        yield _make_seg(header, "del_alt", 25, "25M4D31M", del_seq)
        # Compound indel 2bp -> 3bp at base0=[69, 71)
        cmp_seq = ref_seq[45:69] + "AAA" + ref_seq[71:100]
        yield _make_seg(header, "cmp_alt", 45, "24M2M1I29M", cmp_seq)
        # Soft-clipped read + secondary + duplicate + low MAPQ + splice skip
        yield _make_seg(header, "clipped", 10, "8S45M8S", "ACGTACGT" + ref_seq[10:55] + "TGCATGCA")
        yield _make_seg(header, "dup_read", 10, "50M", ref_seq[10:60], flag=0x400)
        yield _make_seg(header, "sec_read", 10, "50M", ref_seq[10:60], flag=0x100)
        yield _make_seg(header, "low_mapq", 10, "50M", ref_seq[10:60], mapq=0)
        yield _make_seg(header, "spliced", 10, "10M45N20M", ref_seq[10:20] + ref_seq[65:85])
        # Unmapped mate at locus (for OEA activity check)
        yield _make_seg(header, "oea_unmapped", 20, "", "ACGT" * 10, flag=0x4)

    bam_path, cram_path, fasta_path = _write_indexed_bam_and_cram(tmp_path, ref_seq, "1", records)

    rc_py = ReadCollector(
        use_reads_without_base_qualities=use_without_qual,
        use_parakeet=False,
    )
    rc_par = ReadCollector(
        use_reads_without_base_qualities=use_without_qual,
        use_parakeet=True,
    )

    with pysam.AlignmentFile(str(cram_path), "rc", reference_filename=str(fasta_path)) as cram:
        py_gen = list(rc_py.read_evidence_and_activity_generator(variants, cram))
        par_gen = list(rc_par.read_evidence_and_activity_generator(variants, cram))

    assert len(py_gen) == len(par_gen) == len(variants)
    for (v_py, ev_py, act_py), (v_par, ev_par, act_par) in zip(py_gen, par_gen):
        assert v_py == v_par
        _assert_read_evidence_equal(ev_py, ev_par)
        assert act_py == act_par

    # Also test custom read_filter and per-variant allowed_query_names_by_variant parity on BAM.
    rc_py_flt = ReadCollector(
        use_reads_without_base_qualities=use_without_qual,
        read_filter=lambda seg: seg.query_name != "clipped",
        use_parakeet=False,
    )
    rc_par_flt = ReadCollector(
        use_reads_without_base_qualities=use_without_qual,
        read_filter=lambda seg: seg.query_name != "clipped",
        use_parakeet=True,
    )
    qnames = {v_snv: frozenset({"pair_alt", "ont_no_qual"}), v_ins: frozenset({"ins_alt"})}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        py_flt = list(
            rc_py_flt.read_evidence_generator(
                [v_snv, v_ins], bam, allowed_query_names_by_variant=qnames, include_consensus_clips=False
            )
        )
        par_flt = list(
            rc_par_flt.read_evidence_generator(
                [v_snv, v_ins], bam, allowed_query_names_by_variant=qnames, include_consensus_clips=False
            )
        )
    for (v_py, ev_py), (v_par, ev_par) in zip(py_flt, par_flt):
        assert v_py == v_par
        _assert_read_evidence_equal(ev_py, ev_par)


def test_parakeet_fallback_when_unavailable_and_validation(monkeypatch):
    """When optional parakeet is unavailable, use_parakeet='auto' falls back seamlessly to
    pure Python while use_parakeet=True fails loudly with ImportError."""
    with pytest.raises(ValueError, match="Unsupported use_parakeet"):
        ReadCollector(use_parakeet="invalid")

    vcf_path = data_path("data/b16.f10/b16.vcf")
    bam_path = data_path("data/b16.f10/b16.combined.sorted.bam")
    variants = load_vcf(vcf_path)

    rc_baseline = ReadCollector(use_parakeet=False)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        baseline = list(rc_baseline.read_evidence_generator(variants, bam))

    monkeypatch.setitem(sys.modules, "parakeet", None)
    monkeypatch.setitem(sys.modules, "parakeet.alignment", None)
    assert parakeet_alignment_available() is False

    rc_auto = ReadCollector(use_parakeet="auto")
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        auto_out = list(rc_auto.read_evidence_generator(variants, bam))
    for (v1, e1), (v2, e2) in zip(baseline, auto_out):
        assert v1 == v2
        _assert_read_evidence_equal(e1, e2)

    rc_forced = ReadCollector(use_parakeet=True)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        with pytest.raises(ImportError, match="parakeet>=2.3"):
            list(rc_forced.read_evidence_generator(variants, bam))
