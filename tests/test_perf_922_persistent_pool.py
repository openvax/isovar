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

"""Regression tests for persistent worker pool, dynamic batching, and cached phasing (#922)."""

from pathlib import Path
from types import SimpleNamespace

import pysam
from pyensembl import ensembl_grch37
from varcode import Variant

from isovar import (
    AlleleRead,
    LibraryInput,
    SampleGroup,
    run_isovar,
)
from isovar.effect_prediction import plan_phasing_refinement_tasks
from isovar.main import alignment_contig_mapped_counts, partition_variant_batches
from isovar.phasing import (
    FragmentAlleleIndex,
    allele_fragment_table,
    annotate_phased_variants,
)
from isovar.read_collector import WINDOWED_FETCH_MAX_GAP_BP
from isovar.read_phasing import IsovarReadPhasing


def _exon_window(tx_id: str, exon_index: int = 0, min_len: int = 120):
    tx = ensembl_grch37.transcript_by_id(tx_id)
    cds_coords = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    coding_exons = [
        e
        for e in tx.exons
        if e.end - e.start >= min_len
        and e.start >= min(cds_coords)
        and e.end <= max(cds_coords)
    ]
    exon = coding_exons[exon_index]
    offset = 0
    exon_tx_seq = None
    for ex in tx.exons:
        ex_len = ex.end - ex.start + 1
        if ex.id == exon.id:
            exon_tx_seq = tx.sequence[offset : offset + ex_len]
            break
        offset += ex_len
    assert exon_tx_seq is not None
    comp = str.maketrans("ACGT", "TGCA")
    genomic_seq = exon_tx_seq.translate(comp)[::-1] if tx.strand == "-" else exon_tx_seq
    return tx, exon, genomic_seq


def _write_indexed_bam(path: Path, header: dict, specs: list[dict]) -> Path:
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in specs:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["qname"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = spec.get("reference_id", 0)
            seg.reference_start = spec["start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec.get("cigartuples", [(0, len(spec["seq"]))])
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _make_read(
    name: str,
    *,
    rg: str = "",
    mate_bits: int = 0,
    ref_id: int = 0,
    start: int = 100,
    cigar: str = "50M",
    is_reverse: bool = False,
    extra_alignments=(),
):
    sa = (((rg, name, mate_bits), (ref_id, start, cigar, is_reverse)),) + tuple(extra_alignments)
    return AlleleRead(
        prefix="AAAA",
        allele="G",
        suffix="TTTT",
        name=name,
        source_alignments=sa,
    )


def test_partition_variant_batches_splits_skewed_contig_and_preserves_windows():
    """Large single-contig workloads split into small dynamic batches without splitting nearby pairs."""
    gap = WINDOWED_FETCH_MAX_GAP_BP + 50_000
    variants = []
    # 12 distant pairs on chr1 (24 variants total); each pair sits 100 bp apart.
    for i in range(12):
        base = 100_000 + i * gap
        variants.append(SimpleNamespace(contig="1", start=base, ref="A", alt="G"))
        variants.append(SimpleNamespace(contig="1", start=base + 100, ref="C", alt="T"))

    batches = partition_variant_batches(variants, num_workers=4)
    # 24 variants on a single contig must split across many dynamic batches (>= 4).
    assert len(batches) >= 4
    # Every original index appears exactly once.
    flat_indices = sorted(idx for batch in batches for idx, _ in batch)
    assert flat_indices == list(range(len(variants)))
    # Nearby pairs within _WINDOWED_FETCH_MAX_GAP_BP stay in the same batch.
    batch_of = {idx: b_i for b_i, batch in enumerate(batches) for idx, _ in batch}
    for i in range(12):
        assert batch_of[2 * i] == batch_of[2 * i + 1]

    # Serial (num_workers=1) returns a single unsplit batch in input order.
    serial = partition_variant_batches(variants, num_workers=1)
    assert len(serial) == 1
    assert [idx for idx, _ in serial[0]] == list(range(len(variants)))


def test_partition_variant_batches_orders_by_contig_weights():
    """Contigs with heavier BAM mapped counts are scheduled first (LPT order)."""
    variants = [
        SimpleNamespace(contig="1", start=1000, ref="A", alt="G"),
        SimpleNamespace(contig="2", start=1000, ref="A", alt="G"),
        SimpleNamespace(contig="17", start=1000, ref="A", alt="G"),
        SimpleNamespace(contig="chr7", start=1000, ref="A", alt="G"),
    ]
    weights = {"chr1": 100, "1": 100, "chr2": 500, "2": 500, "chr7": 50_000, "7": 50_000, "chr17": 5_000, "17": 5_000}
    batches = partition_variant_batches(variants, num_workers=4, max_batch_size=1, contig_weights=weights)
    ordered_contigs = [batch[0][1].contig for batch in batches]
    assert ordered_contigs == ["chr7", "17", "2", "1"]


def test_alignment_contig_mapped_counts_single_and_pooled(tmp_path):
    """Index-header mapped counts aggregate cleanly across single and pooled BAMs."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 10_000}, {"SN": "chr2", "LN": 10_000}],
    }
    bam1 = _write_indexed_bam(
        tmp_path / "lib1.bam",
        header,
        [
            {"qname": "r1", "seq": "A" * 50, "start": 100, "reference_id": 0},
            {"qname": "r2", "seq": "A" * 50, "start": 200, "reference_id": 0},
            {"qname": "r3", "seq": "A" * 50, "start": 100, "reference_id": 1},
        ],
    )
    bam2 = _write_indexed_bam(
        tmp_path / "lib2.bam",
        header,
        [
            {"qname": "r4", "seq": "A" * 50, "start": 300, "reference_id": 0},
            {"qname": "r5", "seq": "A" * 50, "start": 300, "reference_id": 1},
            {"qname": "r6", "seq": "A" * 50, "start": 400, "reference_id": 1},
        ],
    )
    with pysam.AlignmentFile(str(bam1)) as h1:
        c1 = alignment_contig_mapped_counts(h1)
    assert c1["chr1"] == 2 and c1["1"] == 2
    assert c1["chr2"] == 1 and c1["2"] == 1

    group = SampleGroup(
        sample_id="S1",
        libraries=(
            LibraryInput("S1", "lib1", path=bam1),
            LibraryInput("S1", "lib2", path=bam2),
        ),
    )
    with group.open_alignments() as pooled:
        cp = alignment_contig_mapped_counts(pooled)
    assert cp["chr1"] == 3 and cp["1"] == 3
    assert cp["chr2"] == 3 and cp["2"] == 3

    # Unindexed / mock objects fall back cleanly to {}.
    assert alignment_contig_mapped_counts(SimpleNamespace()) == {}


def test_fragment_allele_index_matches_allele_fragment_table_oracle():
    """FragmentAlleleIndex matches allele_fragment_table across mates, conflicts, other alleles, and legacy names."""
    v1 = Variant("1", 100, "A", "G", normalize_contig_names=False)
    v2 = Variant("1", 150, "C", "T", normalize_contig_names=False)
    v3 = Variant("1", 200, "G", "A", normalize_contig_names=False)

    # f_both: single segment same placement -> (alt, alt)
    r_both_1 = _make_read("f_both", start=90)
    r_both_2 = _make_read("f_both", start=90)
    # f_mates: R1 at v1 (alt), R2 at v2 (ref) -> (alt, ref)
    r_mates_1 = _make_read("f_mates", mate_bits=0x40, start=90)
    r_mates_2 = _make_read("f_mates", mate_bits=0x80, start=140)
    # f_merged: merged mate pair (2 source alignments) -> (ref, alt)
    r_merged_1 = _make_read(
        "f_merged",
        mate_bits=0x40,
        start=90,
        extra_alignments=((("", "f_merged", 0x80), (0, 130, "50M", True)),),
    )
    r_merged_2 = _make_read("f_merged", mate_bits=0x80, start=130, is_reverse=True)
    # f_disagree: unmerged mates disagreeing at v2 (one alt, one ref) -> ambiguous, excluded
    r_dis_1 = _make_read("f_disagree", mate_bits=0x40, start=90)
    r_dis_2a = _make_read("f_disagree", mate_bits=0x40, start=90)
    r_dis_2b = _make_read("f_disagree", mate_bits=0x80, start=140)
    # f_other_ambig: alt at v1, both alt and other at v2 -> ambiguous, excluded
    r_oth_1 = _make_read("f_other_ambig", start=90)
    r_oth_2a = _make_read("f_other_ambig", mate_bits=0x40, start=90)
    r_oth_2b = _make_read("f_other_ambig", mate_bits=0x80, start=140)
    # f_conflict: same segment placed at two different starts without reciprocal SA -> incompatible, excluded
    r_conf_1 = _make_read("f_conflict", start=90)
    r_conf_2 = _make_read("f_conflict", start=500)
    # f_neither: both ref -> (ref, ref)
    r_neither_1 = _make_read("f_neither", start=90)
    r_neither_2 = _make_read("f_neither", start=90)

    ev1 = SimpleNamespace(
        variant=v1,
        alt_reads=[r_both_1, r_mates_1, r_dis_1, r_oth_1, r_conf_1],
        ref_reads=[r_merged_1, r_neither_1],
        other_reads=[],
    )
    ev2 = SimpleNamespace(
        variant=v2,
        alt_reads=[r_both_2, r_merged_2, r_dis_2a, r_oth_2a, r_conf_2],
        ref_reads=[r_mates_2, r_dis_2b, r_neither_2],
        other_reads=[r_oth_2b],
    )
    # Legacy name-only result
    ev3_legacy = SimpleNamespace(
        variant=v3,
        alt_reads=None,
        ref_reads=None,
        other_reads=None,
        alt_read_names=["leg1", "leg2", "leg_ambig"],
        ref_read_names=["leg3", "leg_ambig"],
        other_read_names=["leg4"],
    )
    ev4_legacy = SimpleNamespace(
        variant=Variant("1", 250, "T", "C", normalize_contig_names=False),
        alt_reads=None,
        ref_reads=None,
        other_reads=None,
        alt_read_names=["leg1", "leg3", "leg4"],
        ref_read_names=["leg2", "leg_ambig"],
        other_read_names=[],
    )

    by_variant = {v1: ev1, v2: ev2, v3: ev3_legacy, ev4_legacy.variant: ev4_legacy}
    index = FragmentAlleleIndex(by_variant)

    expected_12 = allele_fragment_table(v1, ev1, v2, ev2)
    assert expected_12 == (1, 1, 1, 1)
    assert index.allele_fragment_table(v1, v2) == expected_12
    assert index.allele_fragment_table(v2, v1) == allele_fragment_table(v2, ev2, v1, ev1)
    assert index.allele_fragment_table_with_reads(v1, ev2) == expected_12

    expected_34 = allele_fragment_table(v3, ev3_legacy, ev4_legacy.variant, ev4_legacy)
    assert index.allele_fragment_table(v3, ev4_legacy.variant) == expected_34
    assert len(index._cache) == 4


def test_persistent_pool_inpool_germline_and_phasing_refinement_equivalence(tmp_path):
    """Persistent worker pool matches serial run across multi-cluster somatic + germline refinement."""
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    # TP53 (chr 17), BRAF (chr 7), EGFR (chr 7, distinct gene/exons), KRAS (chr 12)
    tx_tp53, ex_tp53, gs_tp53 = _exon_window("ENST00000269305")
    tx_braf, ex_braf, gs_braf = _exon_window("ENST00000288602")
    tx_kras, ex_kras, gs_kras = _exon_window("ENST00000256078", min_len=90)

    # Cluster 1 (TP53): 2 cis-phased somatic SNVs (same-codon / nearby) + 1 cis germline SNP
    v_tp53_a = Variant(tx_tp53.contig, ex_tp53.start + 15, gs_tp53[15], alt_map[gs_tp53[15]], ensembl_grch37)
    v_tp53_b = Variant(tx_tp53.contig, ex_tp53.start + 16, gs_tp53[16], alt_map[gs_tp53[16]], ensembl_grch37)
    g_tp53 = Variant(tx_tp53.contig, ex_tp53.start + 40, gs_tp53[40], alt_map[gs_tp53[40]], ensembl_grch37)

    # Cluster 2 (BRAF): 2 cis-phased somatic SNVs + 1 trans germline SNP
    v_braf_a = Variant(tx_braf.contig, ex_braf.start + 15, gs_braf[15], alt_map[gs_braf[15]], ensembl_grch37)
    v_braf_b = Variant(tx_braf.contig, ex_braf.start + 18, gs_braf[18], alt_map[gs_braf[18]], ensembl_grch37)
    g_braf = Variant(tx_braf.contig, ex_braf.start + 45, gs_braf[45], alt_map[gs_braf[45]], ensembl_grch37)

    # Singleton 1 (KRAS): 1 somatic SNV + 1 cis germline SNP
    v_kras = Variant(tx_kras.contig, ex_kras.start + 15, gs_kras[15], alt_map[gs_kras[15]], ensembl_grch37)
    g_kras = Variant(tx_kras.contig, ex_kras.start + 35, gs_kras[35], alt_map[gs_kras[35]], ensembl_grch37)

    # Singleton 2 (TP53 distant position in same exon, unphased with cluster 1? Use BRAF exon 2 or KRAS alt)
    # Use a second somatic SNV on BRAF exon 1 far from cluster 2 on non-overlapping reads + germline SNP
    v_braf_s = Variant(tx_braf.contig, ex_braf.start + 80, gs_braf[80], alt_map[gs_braf[80]], ensembl_grch37)
    g_braf_s = Variant(tx_braf.contig, ex_braf.start + 95, gs_braf[95], alt_map[gs_braf[95]], ensembl_grch37)

    variants = [v_tp53_a, v_braf_a, v_kras, v_tp53_b, v_braf_b, v_braf_s]
    germline_variants = [g_tp53, g_braf, g_kras, g_braf_s]

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": str(tx_tp53.contig), "LN": 81195210},
            {"SN": str(tx_braf.contig), "LN": 159138663},
            {"SN": str(tx_kras.contig), "LN": 133851895},
        ],
    }

    s_tp53 = list(gs_tp53)
    s_tp53[15] = v_tp53_a.alt
    s_tp53[16] = v_tp53_b.alt
    s_tp53[40] = g_tp53.alt

    s_braf_cluster = list(gs_braf[:65])
    s_braf_cluster[15] = v_braf_a.alt
    s_braf_cluster[18] = v_braf_b.alt
    # Trans germline on separate REF reads at BRAF
    s_braf_germ = list(gs_braf[:65])
    s_braf_germ[45] = g_braf.alt

    s_braf_singleton = list(gs_braf[68:])
    s_braf_singleton[80 - 68] = v_braf_s.alt
    s_braf_singleton[95 - 68] = g_braf_s.alt

    s_kras = list(gs_kras)
    s_kras[15] = v_kras.alt
    s_kras[35] = g_kras.alt

    specs = []
    for i in range(6):
        specs.append({"qname": f"tp53_{i}", "seq": "".join(s_tp53), "start": ex_tp53.start - 1, "reference_id": 0})
        specs.append({"qname": f"braf_c_{i}", "seq": "".join(s_braf_cluster), "start": ex_braf.start - 1, "reference_id": 1})
        specs.append({"qname": f"braf_g_{i}", "seq": "".join(s_braf_germ), "start": ex_braf.start - 1, "reference_id": 1})
        specs.append({"qname": f"braf_s_{i}", "seq": "".join(s_braf_singleton), "start": ex_braf.start - 1 + 68, "reference_id": 1})
        specs.append({"qname": f"kras_{i}", "seq": "".join(s_kras), "start": ex_kras.start - 1, "reference_id": 2})

    bam = _write_indexed_bam(tmp_path / "phased_cohort.bam", header, specs)

    res1 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=1,
    )
    # Verify our fixture genuinely exercises multiple clusters AND multiple germline singletons.
    from isovar.main import matched_germline_context

    gctx = matched_germline_context(
        germline_variants, variants, ensembl_grch37, window_bp=10_000, overlap_policy="keep"
    )
    cluster_tasks, singleton_tasks = plan_phasing_refinement_tasks(res1, germline=gctx)
    assert len(cluster_tasks) == 2
    assert len(singleton_tasks) == 2

    res2 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=2,
    )
    res4 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=4,
    )

    assert res1 == res2 == res4
    assert [r.predicted_effect for r in res1] == [r.predicted_effect for r in res2]
    assert [r.original_dna_predicted_effect for r in res1] == [r.original_dna_predicted_effect for r in res2]
    assert [r.germline_read_evidence for r in res1] == [r.germline_read_evidence for r in res2]

    # IsovarReadPhasing with cached FragmentAlleleIndex produces identical cis/trans calls.
    rp1 = IsovarReadPhasing(res1)
    assert rp1.in_cis(v_tp53_a, v_tp53_b) is True
    assert rp1.in_cis(v_tp53_a, g_tp53) is True
    assert rp1.in_cis(v_braf_a, g_braf) is False
    assert rp1.in_cis(v_kras, g_kras) is True

    # Also verify germline_overlap="keep" with a somatic variant overlapping germline_variants
    # and retain_varcode_effects=True (defer_in_workers=True) remain identical across workers.
    res_ov1 = run_isovar(
        variants,
        str(bam),
        germline_variants=[*germline_variants, v_braf_s],
        germline_overlap="keep",
        retain_varcode_effects=True,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=1,
    )
    res_ov2 = run_isovar(
        variants,
        str(bam),
        germline_variants=[*germline_variants, v_braf_s],
        germline_overlap="keep",
        retain_varcode_effects=True,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=2,
    )
    assert res_ov1 == res_ov2
    assert [r.predicted_effect for r in res_ov1] == [r.predicted_effect for r in res_ov2]
    assert [r.varcode_effects for r in res_ov1] == [r.varcode_effects for r in res_ov2]

    # Re-annotating via annotate_phased_variants matches end-to-end phasing fields.
    reannotated = annotate_phased_variants(res1, min_shared_fragments_for_phasing=2)
    assert [r.phased_variants_in_supporting_reads for r in reannotated] == [
        r.phased_variants_in_supporting_reads for r in res1
    ]


def test_reference_context_transcript_order_invariant_across_cold_and_warm_variant():
    """ReferenceContext.transcripts and predicted effects stay deterministically ordered before and after touching variant.transcripts."""
    from isovar.effect_prediction import predicted_effects_for_variant
    from isovar.reference_context_helpers import reference_contexts_for_variant

    v = Variant("12", 25380183, "T", "C", ensembl_grch37)
    cold_effects = predicted_effects_for_variant(v)
    cold = reference_contexts_for_variant(v)
    warm_transcripts = v.transcripts
    warm_effects = predicted_effects_for_variant(v)
    warm = reference_contexts_for_variant(v)
    assert [t.id for t in warm_transcripts] == sorted(t.id for t in warm_transcripts)
    assert list(cold_effects) == list(warm_effects)
    assert [e.transcript.id for e in cold_effects] == [e.transcript.id for e in warm_effects]
    assert cold == warm
    assert len(cold) == 1
    assert [t.id for t in cold[0].transcripts] == sorted(t.id for t in cold[0].transcripts)


def test_persistent_pool_with_varcode_genome_fasta_preserves_variant_identity_and_refinements(tmp_path):
    """#1036: num_workers>1 with varcode.Genome(fasta=...) must not KeyError, drop refined effects, or drift variant identity."""
    from varcode import Genome

    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">17\n" + ("A" * 120) + "\n>7\n" + ("A" * 120) + "\n>12\n" + ("A" * 120) + "\n")
    wrapped_genome = Genome(ensembl_grch37, fasta=str(ref_fa))

    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    tx_tp53, ex_tp53, gs_tp53 = _exon_window("ENST00000269305")
    tx_braf, ex_braf, gs_braf = _exon_window("ENST00000288602")
    tx_kras, ex_kras, gs_kras = _exon_window("ENST00000256078", min_len=90)

    v_tp53_a = Variant(tx_tp53.contig, ex_tp53.start + 15, gs_tp53[15], alt_map[gs_tp53[15]], wrapped_genome)
    v_tp53_b = Variant(tx_tp53.contig, ex_tp53.start + 16, gs_tp53[16], alt_map[gs_tp53[16]], wrapped_genome)
    g_tp53 = Variant(tx_tp53.contig, ex_tp53.start + 40, gs_tp53[40], alt_map[gs_tp53[40]], wrapped_genome)

    v_braf_a = Variant(tx_braf.contig, ex_braf.start + 15, gs_braf[15], alt_map[gs_braf[15]], wrapped_genome)
    v_braf_b = Variant(tx_braf.contig, ex_braf.start + 18, gs_braf[18], alt_map[gs_braf[18]], wrapped_genome)
    g_braf = Variant(tx_braf.contig, ex_braf.start + 45, gs_braf[45], alt_map[gs_braf[45]], wrapped_genome)

    v_kras = Variant(tx_kras.contig, ex_kras.start + 15, gs_kras[15], alt_map[gs_kras[15]], wrapped_genome)
    g_kras = Variant(tx_kras.contig, ex_kras.start + 35, gs_kras[35], alt_map[gs_kras[35]], wrapped_genome)

    v_braf_s = Variant(tx_braf.contig, ex_braf.start + 80, gs_braf[80], alt_map[gs_braf[80]], wrapped_genome)
    g_braf_s = Variant(tx_braf.contig, ex_braf.start + 95, gs_braf[95], alt_map[gs_braf[95]], wrapped_genome)

    variants = [v_tp53_a, v_braf_a, v_kras, v_tp53_b, v_braf_b, v_braf_s]
    germline_variants = [g_tp53, g_braf, g_kras, g_braf_s]

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": str(tx_tp53.contig), "LN": 81195210},
            {"SN": str(tx_braf.contig), "LN": 159138663},
            {"SN": str(tx_kras.contig), "LN": 133851895},
        ],
    }

    s_tp53 = list(gs_tp53)
    s_tp53[15] = v_tp53_a.alt
    s_tp53[16] = v_tp53_b.alt
    s_tp53[40] = g_tp53.alt

    s_braf_cluster = list(gs_braf[:65])
    s_braf_cluster[15] = v_braf_a.alt
    s_braf_cluster[18] = v_braf_b.alt
    s_braf_germ = list(gs_braf[:65])
    s_braf_germ[45] = g_braf.alt

    s_braf_singleton = list(gs_braf[68:])
    s_braf_singleton[80 - 68] = v_braf_s.alt
    s_braf_singleton[95 - 68] = g_braf_s.alt

    s_kras = list(gs_kras)
    s_kras[15] = v_kras.alt
    s_kras[35] = g_kras.alt

    specs = []
    for i in range(6):
        specs.append({"qname": f"tp53_{i}", "seq": "".join(s_tp53), "start": ex_tp53.start - 1, "reference_id": 0})
        specs.append({"qname": f"braf_c_{i}", "seq": "".join(s_braf_cluster), "start": ex_braf.start - 1, "reference_id": 1})
        specs.append({"qname": f"braf_g_{i}", "seq": "".join(s_braf_germ), "start": ex_braf.start - 1, "reference_id": 1})
        specs.append({"qname": f"braf_s_{i}", "seq": "".join(s_braf_singleton), "start": ex_braf.start - 1 + 68, "reference_id": 1})
        specs.append({"qname": f"kras_{i}", "seq": "".join(s_kras), "start": ex_kras.start - 1, "reference_id": 2})

    bam = _write_indexed_bam(tmp_path / "phased_wrapped_genome.bam", header, specs)

    res1 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=1,
    )
    res2 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=2,
    )

    assert res1 == res2
    assert all(r.variant is v for r, v in zip(res2, variants))
    assert [r.predicted_effect for r in res1] == [r.predicted_effect for r in res2]
    assert [r.original_dna_predicted_effect for r in res1] == [r.original_dna_predicted_effect for r in res2]
    assert any(r.predicted_effect_stage == "rna_phase_refined" for r in res2)
    assert [r.germline_read_evidence for r in res1] == [r.germline_read_evidence for r in res2]
    germline_set = set(germline_variants)
    assert any(r.germline_read_evidence for r in res2)
    for r in res2:
        assert set(r.germline_read_evidence).issubset(germline_set)

    # Also verify defer_in_workers + precomputed_coding_transcript_ids + retain_varcode_effects.
    res_ret1 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        retain_varcode_effects=True,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=1,
    )
    res_ret2 = run_isovar(
        variants,
        str(bam),
        germline_variants=germline_variants,
        retain_varcode_effects=True,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=2,
    )
    assert res_ret1 == res_ret2
    assert all(r.variant is v for r, v in zip(res_ret2, variants))
    assert [r.varcode_effects for r in res_ret1] == [r.varcode_effects for r in res_ret2]


def test_worker_phase1_batch_strips_cohort_refs_and_parent_reattaches_1062(monkeypatch):
    """#1062: worker_run_local_batch strips KnownVariants/GermlineContext before IPC pickling and parent shares one instance."""
    from isovar import nomination_runner
    from isovar.known_variants import KnownVariants
    from isovar.read_evidence import LocusReadActivity

    kv = KnownVariants(somatic=(), germline=())
    loader = SimpleNamespace(variant="v", germline="BIG_GERMLINE")
    prot = SimpleNamespace(known_variants=kv)
    fake_res = SimpleNamespace(sorted_protein_sequences=[prot], _predicted_effect_loader=loader)

    monkeypatch.setitem(nomination_runner._NOMINATION_WORKER_STATE, "genome", None)
    for k in (
        "alignment", "resolver", "transcript_id_whitelist", "read_collector", "protein_sequence_creator",
        "filter_thresholds", "filter_flags", "known_variants", "germline_context",
        "resolved_nc_catalog", "resolved_nc_index", "resolved_sample_id", "resolved_library_ids",
        "rna_source_name", "library_counts", "retain_rna_assessment", "raise_on_error",
        "precomputed_coding_transcript_ids", "defer_dna_effects", "sv_options",
    ):
        monkeypatch.setitem(nomination_runner._NOMINATION_WORKER_STATE, k, None)
    monkeypatch.setattr(
        nomination_runner,
        "reconstruct_local_nominations",
        lambda *a, **kw: [(0, fake_res, LocusReadActivity())],
    )

    out = nomination_runner.worker_run_local_batch(
        [(0, SimpleNamespace(contig="1", start=1, ref="A", alt="G"))]
    )
    assert out[0][1].sorted_protein_sequences[0].known_variants is None
    assert out[0][1]._predicted_effect_loader.germline is None

    # Also verify partition_variant_batches scales beyond 6 variants per batch on large cohorts.
    many = [SimpleNamespace(contig="1", start=100_000 + i * 200_000, ref="A", alt="G") for i in range(1000)]
    large_batches = partition_variant_batches(many, num_workers=4)
    assert max(len(b) for b in large_batches) > 6
    assert max(len(b) for b in large_batches) <= 64
