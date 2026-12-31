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

from dataclasses import FrozenInstanceError
from pathlib import Path
from types import MappingProxyType, SimpleNamespace

import pytest
from varcode import ContigResolver, Variant, load_vcf
from varcode.structural_variant import StructuralVariant

from isovar import SVTranslation, VariantNomination, nominate_variants
from isovar.protein_sequence import ProteinSequence
from isovar.protein_sequence_helpers import protein_reading_frame_keys
from isovar.reference_context import ReferenceContext
from isovar.translation import SVReferenceContext, Translation
from isovar.variant_orf import VariantORF
from isovar.variant_sequence import VariantSequence


def _make_mini_genome(seq_len=3000):
    bases = ("ACGT" * ((seq_len // 4) + 1))[:seq_len]

    class MiniGenome:
        reference_name = "GRCh38"
        release = 110
        fasta = None

        def contigs(self):
            return ["1"]

        def contig_length(self, contig):
            return len(bases) if str(contig) == "1" else None

        def sequence(self, contig, start, end):
            if str(contig) != "1":
                raise KeyError(contig)
            return bases[start - 1 : end]

        def transcripts_at_locus(self, contig, start, end=None):
            return []

        def genes_at_locus(self, contig, start, end=None):
            return []

        def transcript_ids_at_locus(self, contig, start, end=None):
            return []

        def gene_ids_at_locus(self, contig, start, end=None):
            return []

    return MiniGenome(), bases


def test_nominate_variants_uniform_routes_across_sizes(monkeypatch):
    genome, bases = _make_mini_genome(3000)
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    monkeypatch.setattr(
        "isovar.variant_helpers.reference_range",
        lambda g, contig, start, end: g.sequence(contig, start, end),
    )

    snv = Variant("1", 100, bases[99], "T" if bases[99] != "T" else "A", genome=genome)
    short_del = Variant("1", 110, bases[109:120], bases[109], genome=genome)
    bounded_del = Variant("1", 200, bases[199:300], bases[199], genome=genome)
    bounded_ins = Variant("1", 400, bases[399], bases[399] + ("G" * 60), genome=genome)
    long_del = Variant("1", 500, bases[499:2000], bases[499], genome=genome)
    sym_del = StructuralVariant("1", 100, "DEL", end=200, genome=genome)
    sym_ins = StructuralVariant(
        "1", 250, "INS", alt_assembly="ACGTACGTACGT", genome=genome
    )
    imprecise_del = StructuralVariant(
        "1", 100, "DEL", end=200, info={"imprecise": True}, genome=genome
    )
    opaque_cpx = StructuralVariant("1", 100, "CPX", end=500, genome=genome)

    nominations, resolved_genome = nominate_variants(
        [
            snv,
            short_del,
            bounded_del,
            bounded_ins,
            long_del,
            sym_del,
            sym_ins,
            imprecise_del,
            opaque_cpx,
        ]
    )
    assert resolved_genome is genome
    # Opaque CPX without breakpoints is skipped cleanly.
    assert len(nominations) == 8

    n_snv, n_short, n_bdel, n_bins, n_ldel, n_sdel, n_sins, n_imp = nominations

    assert n_snv.supports_local_assembly and not n_snv.supports_junction_reconstruction
    assert not n_snv.has_dual_routes and n_snv.local_variant is snv and n_snv.from_literal

    # Bounded literal indels of any length carry dual-route capability without a 50 bp cliff;
    # structural_record/geometry materialize lazily on demand via ensure_junction_geometry().
    assert n_short.has_dual_routes and n_short.local_variant is short_del
    assert n_short.structural_record is None and n_short.geometry is None
    short_mat = n_short.ensure_junction_geometry()
    assert short_mat is not None and short_mat.structural_record is not None
    assert short_mat.structural_record.literal_variant is short_del

    assert n_bdel.has_dual_routes and n_bdel.local_variant is bounded_del
    bdel_mat = n_bdel.ensure_junction_geometry()
    assert bdel_mat is not None and bdel_mat.structural_record is not None
    assert bdel_mat.structural_record.literal_variant is bounded_del
    assert n_bdel.resolve_local_variant(genome, resolver) is bounded_del

    assert n_bins.has_dual_routes and n_bins.local_variant is bounded_ins
    bins_mat = n_bins.ensure_junction_geometry()
    assert bins_mat is not None and bins_mat.geometry is not None
    assert bins_mat.geometry.literal_insertion_sequence == "G" * 60

    assert not n_ldel.supports_local_assembly and n_ldel.supports_junction_reconstruction
    assert n_ldel.local_variant is None and n_ldel.from_literal
    assert n_ldel.resolve_local_variant(genome, resolver) is None

    assert n_sdel.supports_local_assembly and n_sdel.supports_junction_reconstruction
    assert n_sdel.has_dual_routes and not n_sdel.from_literal
    assert n_sdel.local_variant is not None
    resolved_sdel = n_sdel.resolve_local_variant(genome, resolver)
    assert resolved_sdel is n_sdel.local_variant
    assert resolved_sdel.start == 101
    assert resolved_sdel.ref == bases[100:200]
    assert resolved_sdel.alt == ""

    assert n_sins.supports_local_assembly and n_sins.supports_junction_reconstruction
    assert n_sins.has_dual_routes and not n_sins.from_literal
    assert n_sins.local_variant is not None
    resolved_sins = n_sins.resolve_local_variant(genome, resolver)
    assert resolved_sins is n_sins.local_variant
    assert resolved_sins.start == 250
    assert resolved_sins.ref == ""
    assert resolved_sins.alt == "ACGTACGTACGT"

    assert not n_imp.supports_local_assembly and n_imp.supports_junction_reconstruction
    assert n_imp.local_variant is None
    assert n_imp.resolve_local_variant(genome, resolver) is None


def test_nominate_variants_preserves_vcf_ids_info_and_immutability(tmp_path):
    genome, bases = _make_mini_genome(1000)
    anchor_snv = bases[99]
    alt_snv = "T" if anchor_snv != "T" else "A"
    anchor_del = bases[199]
    del_ref = bases[199:260]
    vcf = tmp_path / "mixed.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t100\tsnv_id\t{anchor_snv}\t{alt_snv}\t.\tPASS\tDP=40\n"
        f"1\t200\tlit_del_id\t{del_ref}\t{anchor_del}\t.\tPASS\tSVLEN=-60\n"
        f"1\t300\tsym_del_id\t{bases[299]}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=420;IMPRECISE\n"
    )
    calls = load_vcf(str(vcf), genome=genome, parse_structural_variants=True)
    nominations, resolved_genome = nominate_variants(calls)

    assert resolved_genome is genome
    assert [n.record_id for n in nominations] == ["snv_id", "lit_del_id", "sym_del_id"]
    assert all(isinstance(n, VariantNomination) for n in nominations)
    assert all(isinstance(n.vcf_info, MappingProxyType) for n in nominations)
    assert nominations[2].vcf_info.get("IMPRECISE") is True
    assert nominations[1].has_dual_routes
    assert nominations[2].supports_junction_reconstruction and not nominations[2].from_literal

    with pytest.raises(FrozenInstanceError):
        nominations[0].record_id = "mutated"  # type: ignore[misc]
    with pytest.raises(TypeError):
        nominations[2].vcf_info["IMPRECISE"] = False  # type: ignore[index]


def test_nominate_variants_explicit_genome_avoids_infer_genome(monkeypatch):
    genome, _ = _make_mini_genome(1000)
    monkeypatch.setattr(
        "isovar.variant_nomination.infer_genome",
        lambda name: pytest.fail(f"unexpected infer_genome({name!r})"),
    )
    sv = StructuralVariant("1", 100, "DEL", end=250, genome=None)
    nominations, resolved_genome = nominate_variants([sv], genome=genome)
    assert len(nominations) == 1
    assert resolved_genome is genome
    assert nominations[0].supports_junction_reconstruction


def test_translation_reading_frame_keys_uniform_contract():
    genome, _ = _make_mini_genome(1000)
    tx = SimpleNamespace(id="ENST1", gene_name="G1", gene_id="ENSG1")
    variant = Variant("1", 10, "A", "G", genome=genome)
    ctx = ReferenceContext(
        strand="+",
        sequence_before_variant_locus="ATGCCC",
        sequence_at_variant_locus="AAA",
        sequence_after_variant_locus="TTT",
        offset_to_first_complete_codon=0,
        contains_start_codon=True,
        overlaps_start_codon=False,
        contains_five_prime_utr=False,
        amino_acids_before_variant="MP",
        transcripts=(tx,),
        variant=variant,
    )
    vseq = VariantSequence(
        prefix="ATGCCC",
        alt="GAA",
        suffix="TTT",
        reads=(),
    )
    orf = VariantORF(
        cdna_sequence="ATGCCCGAA",
        offset_to_first_complete_codon=0,
        variant_cdna_interval_start=6,
        variant_cdna_interval_end=9,
        reference_cdna_sequence_before_variant="ATGCCC",
        reference_cdna_sequence_after_variant="TTT",
        num_mismatches_before_variant=0,
        num_mismatches_after_variant=0,
    )
    local_tr = Translation(
        amino_acids="MPE",
        frameshift=False,
        ends_with_stop_codon=False,
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=3,
        variant_orf=orf,
        reference_context=ctx,
        untrimmed_variant_sequence=vseq,
    )
    sv_tr = SVTranslation(
        amino_acids="MPEK",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=4,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATGCCCGAAAAG",
        reads=(),
        reference_context=SVReferenceContext(transcripts=(tx,)),
        event_id="sv1",
        view_id="1-forward",
        path_id="p1",
        reading_frame_keys=[("1-forward", 1, 1)],
    )

    assert local_tr.reading_frame_keys == (("+", 0, 1),)
    assert sv_tr.reading_frame_keys == (("1-forward", 1, 1),)
    assert protein_reading_frame_keys(ProteinSequence.from_translations([local_tr])) == {("+", 0, 1)}
    assert protein_reading_frame_keys(ProteinSequence.from_translations([sv_tr])) == {
        ("1-forward", 1, 1)
    }


def test_no_shallow_copy_in_isovar_library():
    root = Path(__file__).resolve().parent.parent / "isovar"
    offenders = [
        str(path.relative_to(root.parent))
        for path in sorted(root.rglob("*.py"))
        if "copy.copy(" in path.read_text()
    ]
    assert offenders == []


def test_compound_literal_indels_match_varcode_allele_junctions_and_routes():
    """#1084: Large compound literal indels route through dual-route local + junction paths."""
    from varcode import allele_junctions

    from isovar.sv_source_preparation import prepare_sv_source_record
    from isovar.variant_helpers import literal_indel_for_junction
    from isovar.variant_nomination import indel_structural_variant

    genome, bases = _make_mini_genome(3000)
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)

    # Deletion-dominant bounded compound indel (60 bp ref -> 18 bp alt).
    bounded_del_indel = Variant(
        "1", 200, bases[199:260], bases[199] + ("TGCATG" * 3), genome=genome
    )
    # Insertion-dominant bounded compound indel (10 bp ref -> 60 bp alt).
    bounded_ins_indel = Variant(
        "1", 400, bases[399:410], bases[399] + ("GCTAGC" * 10), genome=genome
    )
    # Unbounded compound indel (>SV_BREAKPOINT_WINDOW ref -> 24 bp alt): junction-only, no huge local fetch.
    long_compound_indel = Variant(
        "1", 600, bases[599:2000], bases[599] + ("ACGTAC" * 4), genome=genome
    )
    # Short compound indel (<50 bp): also eligible for evidence-gated junction fallback (no 50 bp cliff).
    short_compound_indel = Variant(
        "1", 120, bases[119:135], bases[119] + "GCTAGCTA", genome=genome
    )
    snv = Variant("1", 100, bases[99], "T" if bases[99] != "T" else "A", genome=genome)
    # Position-1 compound indel without retained left anchor is not junction-eligible.
    no_left_anchor = Variant("1", 1, bases[:60], "G" * 15, genome=genome)
    # Ambiguous N-containing alt never interpolates "None" into the breakend string.
    ambiguous_indel = Variant(
        "1", 300, bases[299:360], bases[299] + ("A" * 5) + "N" + ("C" * 5),
        genome=genome, allow_extended_nucleotides=True,
    )

    assert literal_indel_for_junction(snv) is None
    assert literal_indel_for_junction(no_left_anchor) is None
    for variant in (short_compound_indel, bounded_del_indel, bounded_ins_indel, long_compound_indel):
        assert literal_indel_for_junction(variant) is not None
        sv = indel_structural_variant(variant)
        assert sv.sv_type == "BND"
        assert allele_junctions(sv) == allele_junctions(variant)

    sv_ambig = indel_structural_variant(ambiguous_indel)
    assert "None" not in (sv_ambig.alt or "")
    assert sv_ambig.junctions

    nominations, _ = nominate_variants(
        [short_compound_indel, bounded_del_indel, bounded_ins_indel, long_compound_indel]
    )
    n_short, n_bdel, n_bins, n_long = nominations
    assert n_short.has_dual_routes and n_short.local_variant is short_compound_indel and n_short.from_literal
    assert n_bdel.has_dual_routes and n_bdel.local_variant is bounded_del_indel and n_bdel.from_literal
    assert n_bins.has_dual_routes and n_bins.local_variant is bounded_ins_indel and n_bins.from_literal
    assert not n_long.supports_local_assembly and n_long.supports_junction_reconstruction
    assert n_long.local_variant is None and n_long.from_literal

    # Prepared SV views carry forward and reverse-complemented inserted_sequence.
    bdel_mat = n_bdel.ensure_junction_geometry()
    assert bdel_mat is not None and bdel_mat.structural_record is not None
    prepared = prepare_sv_source_record(
        bdel_mat.structural_record,
        genome,
        resolver,
        annotation="test",
        geometry=bdel_mat.geometry,
        include_hypotheses=False,
    )
    assert [v.inserted_sequence for v in prepared.views] == [
        "TGCATG" * 3,
        "CATGCA" * 3,
    ]


def test_group_equivalent_translations_and_limit_protein_sequences_unify_local_and_sv():
    """#1085 Phase 1: TranslationKey.as_translation_key, grouping, and frame-preserving limiting."""
    from isovar import limit_protein_sequences
    from isovar.allele_read import AlleleRead
    from isovar.protein_sequence_helpers import group_equivalent_translations
    from isovar.sv_integration import group_and_rank_sv_proteins, limit_sv_proteins

    genome, _ = _make_mini_genome(1000)
    tx1 = SimpleNamespace(id="ENST1", gene_name="G1", gene_id="ENSG1")
    tx2 = SimpleNamespace(id="ENST2", gene_name="G1", gene_id="ENSG1")
    r1 = AlleleRead(prefix="", allele="A", suffix="", name="f1", source_alignments=((("", "f1", 0), True),))
    r2 = AlleleRead(prefix="", allele="A", suffix="", name="f2", source_alignments=((("", "f2", 0), True),))
    r3 = AlleleRead(prefix="", allele="A", suffix="", name="f3", source_alignments=((("", "f3", 0), True),))

    # Two equivalent SVTranslations collapse into one ProteinSequence with combined read support.
    sv_a1 = SVTranslation(
        amino_acids="MPEK",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=4,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATGCCCGAAAAG",
        reads=(r1,),
        reference_context=SVReferenceContext(transcripts=(tx1,)),
        event_id="sv1",
        view_id="1-forward",
        path_id="p1",
        reading_frame_keys=[("1-forward", 0, 1)],
    )
    sv_a2 = SVTranslation(
        amino_acids="MPEK",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=4,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATGCCCGAGAAA",
        reads=(r2,),
        reference_context=SVReferenceContext(transcripts=(tx2,)),
        event_id="sv1",
        view_id="1-forward",
        path_id="p2",
        reading_frame_keys=[("1-forward", 0, 1)],
    )
    sv_b = SVTranslation(
        amino_acids="MPRQ",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=4,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATGCCCCGACAG",
        reads=(r3,),
        reference_context=SVReferenceContext(transcripts=(tx2,)),
        event_id="sv1",
        view_id="1-forward",
        path_id="p3",
        reading_frame_keys=[("1-forward", 1, 1)],
    )
    sv_a_secondary = SVTranslation(
        amino_acids="MPEKL",
        contains_mutation=True,
        mutation_start_idx=2,
        mutation_end_idx=5,
        ends_with_stop_codon=False,
        frameshift=True,
        cdna_sequence="ATGCCCGAAAAGCTG",
        reads=(r1,),
        reference_context=SVReferenceContext(transcripts=(tx1,)),
        event_id="sv1",
        view_id="1-forward",
        path_id="p4",
        reading_frame_keys=[("1-forward", 0, 1)],
    )

    assert sv_a1.as_translation_key() == sv_a2.as_translation_key()
    grouped = group_equivalent_translations([sv_a1, sv_a2, sv_b])
    assert len(grouped) == 2
    assert grouped[0].amino_acids == "MPEK"
    assert grouped[0].num_supporting_fragments == 2

    ranked = group_and_rank_sv_proteins([sv_a1, sv_a2, sv_a_secondary, sv_b], max_protein_sequences=0)
    # Unified sort_protein_sequences places distinct reading-frame leaders ("MPEK", "MPRQ")
    # ahead of secondary same-frame hypotheses ("MPEKL").
    assert [p.amino_acids for p in ranked] == ["MPEK", "MPRQ", "MPEKL"]

    # limit=1 still preserves both distinct reading frames ("MPEK" frame 0 and "MPRQ" frame 1).
    limited_1 = limit_protein_sequences(ranked, 1)
    assert [p.amino_acids for p in limited_1] == ["MPEK", "MPRQ"]
    assert limit_sv_proteins(ranked, 1) == limited_1
    assert limit_protein_sequences(ranked, 3) == ranked
    assert limit_protein_sequences(ranked, 0) == ranked
    assert limit_protein_sequences(ranked, None) == ranked


def test_canonical_sv_geometry_key_distinguishes_and_matches_inserted_bases():
    """Reciprocal BND pairs with complementary inserted bases dedup; distinct insertions do not."""
    from isovar.sv_integration import canonical_sv_geometry_key

    genome, _ = _make_mini_genome(3000)
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)

    bnd_fwd = StructuralVariant(
        "1", 200, "BND", mate_contig="1", mate_start=801,
        ref="A", alt="AGCT[1:801[", genome=genome, normalize_contig_names=False,
    )
    bnd_rev_same = StructuralVariant(
        "1", 801, "BND", mate_contig="1", mate_start=200,
        ref="C", alt="]1:200]GCTC", genome=genome, normalize_contig_names=False,
    )
    bnd_fwd_diff = StructuralVariant(
        "1", 200, "BND", mate_contig="1", mate_start=801,
        ref="A", alt="ATTT[1:801[", genome=genome, normalize_contig_names=False,
    )
    noms, _ = nominate_variants([bnd_fwd, bnd_rev_same, bnd_fwd_diff], genome=genome)
    k_fwd, k_rev, k_diff = [canonical_sv_geometry_key(n, genome, resolver) for n in noms]
    assert k_fwd is not None
    assert k_fwd == k_rev
    assert k_fwd != k_diff


def test_compound_indel_junction_rescue_with_inserted_sequence(tmp_path):
    """Unmapped junction rescue preserves inserted bases on compound indels / BNDs."""
    import pysam

    from isovar.fusion import FusionBreakpoint, FusionReference
    from isovar.rescue_paths import rescued_junction_paths, sv_junction_rescue_targets
    from isovar.sv_rna_collection import SVSearchBudget
    from isovar.unmapped_rescue import rescue_oea_at_loci

    # 300 bp coding exon on chr1:100..400 (0-based), compound indel deletes [180, 240) and inserts 12 bp.
    codons = [
        "ATG", "GCT", "GAA", "CCG", "ATC", "GGT", "TAC", "CAG", "TTG", "CGT",
        "ACT", "GCA", "TTT", "CCA", "GAT", "AGC", "TGG", "CAC", "GTG", "AAG",
    ] * 5
    codons[-1] = "TAA"
    exon_seq = "".join(codons)  # 300 bp with start ATG and stop TAA
    ref = FusionReference(
        transcript_id="ENST_INDEL",
        reference_name="GRCh38",
        annotation="test",
        contig="1",
        strand="+",
        exons=((100, 400),),
        sequence=exon_seq,
        cds_start=0,
        cds_end=300,
    )
    donor = FusionBreakpoint("1", 180, "+")
    acceptor = FusionBreakpoint("1", 240, "+")
    inserted = "CGAATCGGTTAC"  # 12 bp in-frame insertion replacing 60 bp deleted exon sequence

    targets = sv_junction_rescue_targets(
        record_id="compound_indel_1",
        view_id="1-forward",
        donor=donor,
        acceptor=acceptor,
        refs=[ref],
        inserted_sequence=inserted,
    )
    assert len(targets) == 1
    target = targets[0]
    assert target.required_interval == (80, 92)
    assert target.sequence[80:92] == inserted
    assert all(p is None for p in target.metadata["positions"][80:92])

    # Write a BAM with one mapped anchor mate + one unmapped OEA mate spanning donor + inserted + acceptor.
    bam_path = tmp_path / "compound_indel_oea.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 2000}]}
    span_seq = exon_seq[40:80] + inserted + exon_seq[140:180]
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        r1 = pysam.AlignedSegment(out.header)
        r1.query_name = "oea_pair_1"
        r1.flag = 0x1 | 0x8 | 0x40
        r1.reference_id = 0
        r1.reference_start = 120
        r1.mapping_quality = 60
        r1.query_sequence = exon_seq[20:70]
        r1.cigarstring = "50M"
        r1.query_qualities = pysam.qualitystring_to_array("I" * 50)
        r1.next_reference_id = 0
        r1.next_reference_start = 120
        out.write(r1)

        r2 = pysam.AlignedSegment(out.header)
        r2.query_name = "oea_pair_1"
        r2.flag = 0x1 | 0x4 | 0x80
        r2.reference_id = 0
        r2.reference_start = 120
        r2.mapping_quality = 0
        r2.query_sequence = span_seq
        r2.query_qualities = pysam.qualitystring_to_array("I" * len(span_seq))
        r2.next_reference_id = 0
        r2.next_reference_start = 120
        out.write(r2)
    pysam.index(str(bam_path))

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        report = rescue_oea_at_loci(bam, targets)
    assert len(report.rescued_reads) == 1
    event_reads = {}
    rescued_paths = list(
        rescued_junction_paths(
            report.rescued_reads, targets, [ref], event_reads, SVSearchBudget(500), max_paths=10
        )
    )
    assert len(rescued_paths) == 1
    view_id, path, reads = rescued_paths[0]
    assert view_id == "1-forward"
    assert len(reads) == 1
    assert inserted in path["sequence"]
    assert path["junctions"][0]["query_interval"] == [40, 52]
    assert path["translations"]
    # Breakpoint at offset 80 (phase 2) splits inserted CGAATCGGTTAC into ..C|GAA|TCG|GTT|AC. -> ESVT
    # (and base 0 of inserted matches reference exon_seq[80]=='C', exercising range-based departure lookup).
    assert "ESVT" in path["translations"][0]["amino_acids"]


def test_run_isovar_compound_literal_indel_falls_back_to_junction_route(tmp_path):
    """#1084 end-to-end: run_isovar falls back to junction rescue for a compound literal indel."""
    import pysam

    from isovar import ProteinSequenceCreator, ReadCollector, run_isovar

    codons = [
        "ATG", "GCT", "GAA", "CCG", "ATC", "GGT", "TAC", "CAG", "TTG", "CGT",
        "ACT", "GCA", "TTT", "CCA", "GAT", "AGC", "TGG", "CAC", "GTG", "AAG",
    ] * 5
    codons[-1] = "TAA"
    exon_seq = "".join(codons)  # 300 bp coding exon at 1-based [101, 400]
    inserted = "CGAATCGGTTAC"

    exon = SimpleNamespace(start=101, end=400, contig="1", strand="+")
    tx = SimpleNamespace(
        id="ENST_COMPOUND",
        name="COMPOUND-001",
        gene_id="ENSG_COMPOUND",
        gene_name="COMP1",
        contig="1",
        strand="+",
        start=101,
        end=400,
        exons=[exon],
        sequence=exon_seq,
        contains_start_codon=True,
        contains_stop_codon=True,
        start_codon_complete=True,
        stop_codon_complete=True,
        first_start_codon_spliced_offset=0,
        last_stop_codon_spliced_offset=299,
        complete=True,
        biotype="protein_coding",
        is_protein_coding=True,
        coding_sequence=exon_seq[:-3],
        protein_sequence="",
        spliced_offset=lambda pos: pos - 101,
    )
    gene = SimpleNamespace(id="ENSG_COMPOUND", name="COMP1", transcripts=[tx])

    class ExonGenome:
        reference_name = "GRCh38"
        release = 110
        fasta = None

        def contigs(self):
            return ["1"]

        def contig_length(self, contig):
            return 2000 if str(contig) == "1" else None

        def transcripts_at_locus(self, contig, start, end=None):
            return [tx] if str(contig) == "1" else []

        def genes_at_locus(self, contig, start, end=None):
            return [gene] if str(contig) == "1" else []

        def transcript_by_id(self, tid):
            if tid == tx.id:
                return tx
            raise KeyError(tid)

    genome = ExonGenome()
    compound_indel = Variant(
        "1", 180, exon_seq[79:140], exon_seq[79] + inserted,
        genome=genome, normalize_contig_names=False,
    )

    bam_path = tmp_path / "compound_indel_run.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 2000}]}
    span_seq = exon_seq[40:80] + inserted + exon_seq[140:180]
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        for idx in range(2):
            r1 = pysam.AlignedSegment(out.header)
            r1.query_name = f"oea_pair_{idx}"
            r1.flag = 0x1 | 0x8 | 0x40
            r1.reference_id = 0
            r1.reference_start = 120
            r1.mapping_quality = 60
            r1.query_sequence = exon_seq[20:70]
            r1.cigarstring = "50M"
            r1.query_qualities = pysam.qualitystring_to_array("I" * 50)
            r1.next_reference_id = 0
            r1.next_reference_start = 120
            out.write(r1)

            r2 = pysam.AlignedSegment(out.header)
            r2.query_name = f"oea_pair_{idx}"
            r2.flag = 0x1 | 0x4 | 0x80
            r2.reference_id = 0
            r2.reference_start = 120
            r2.mapping_quality = 0
            r2.query_sequence = span_seq
            r2.query_qualities = pysam.qualitystring_to_array("I" * len(span_seq))
            r2.next_reference_id = 0
            r2.next_reference_start = 120
            out.write(r2)
    pysam.index(str(bam_path))

    results = run_isovar(
        [compound_indel],
        str(bam_path),
        read_collector=ReadCollector(),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=False,
    )
    assert len(results) == 1
    res = results[0]
    # Caller's original literal Variant is preserved even when junction rescue produces the protein.
    assert res.variant is compound_indel
    assert res.top_protein_sequence is not None
    assert "ESVT" in res.top_protein_sequence.amino_acids
    assert res.sv_rna_result is not None
    assert res.sv_rna_result["event_id"]
    assert res.num_alt_fragments == 2
