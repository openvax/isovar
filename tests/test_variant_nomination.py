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

    assert n_short.supports_local_assembly and not n_short.supports_junction_reconstruction
    assert n_short.local_variant is short_del

    assert n_bdel.has_dual_routes and n_bdel.local_variant is bounded_del
    assert n_bdel.structural_record is not None
    assert n_bdel.structural_record.literal_variant is bounded_del
    assert n_bdel.resolve_local_variant(genome, resolver) is bounded_del

    assert n_bins.has_dual_routes and n_bins.local_variant is bounded_ins
    assert n_bins.geometry is not None
    assert n_bins.geometry.literal_insertion_sequence == "G" * 60

    assert not n_ldel.supports_local_assembly and n_ldel.supports_junction_reconstruction
    assert n_ldel.local_variant is None and n_ldel.from_literal
    assert n_ldel.resolve_local_variant(genome, resolver) is None

    assert not n_sdel.supports_local_assembly and n_sdel.supports_junction_reconstruction
    assert not n_sdel.from_literal
    resolved_sdel = n_sdel.resolve_local_variant(genome, resolver)
    assert resolved_sdel is not None
    assert resolved_sdel.start == 101
    assert resolved_sdel.ref == bases[100:200]
    assert resolved_sdel.alt == ""

    resolved_sins = n_sins.resolve_local_variant(genome, resolver)
    assert resolved_sins is not None
    assert resolved_sins.start == 250
    assert resolved_sins.ref == ""
    assert resolved_sins.alt == "ACGTACGTACGT"

    assert n_imp.supports_junction_reconstruction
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
