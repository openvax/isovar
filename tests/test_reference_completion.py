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

"""Tests for explicit, opt-in reference-completion hypotheses (#66)."""

from collections import namedtuple
from types import SimpleNamespace

from pyensembl import ensembl_grch37
from varcode import Variant

from isovar import (
    AlleleRead,
    IsovarResult,
    ProteinSequence,
    ReadEvidence,
    ReferenceCompletionHypothesis,
    VariantORF,
    VariantSequence,
    export_protein_hypotheses,
    reference_completion_hypotheses,
)
from isovar.genetic_code import translate_cdna
from isovar.reference_context import ReferenceContext
from isovar.translation import Translation

_SyntheticGene = namedtuple("_SyntheticGene", ["id", "name"])


class _SyntheticTranscript:
    """Minimal transcript object compatible with interbase_range_affected_by_variant_on_transcript."""

    def __init__(
        self,
        *,
        tx_id: str,
        tx_name: str,
        gene_id: str,
        gene_name: str,
        contig: str,
        exon_start: int,
        sequence: str,
        start_codon_offset: int | None,
        stop_codon_offset: int | None,
        strand: str = "+",
    ):
        self.id = tx_id
        self.name = tx_name
        self.gene_id = gene_id
        self.gene_name = gene_name
        self.gene = _SyntheticGene(id=gene_id, name=gene_name)
        self.contig = contig
        self.strand = strand
        self.sequence = sequence
        self.protein_sequence = None
        self.coding_sequence = None
        self.start = exon_start
        self.end = exon_start + len(sequence) - 1
        self.start_codon_spliced_offsets = (
            [start_codon_offset, start_codon_offset + 1, start_codon_offset + 2]
            if start_codon_offset is not None
            else []
        )
        self.stop_codon_spliced_offsets = (
            [stop_codon_offset, stop_codon_offset + 1, stop_codon_offset + 2]
            if stop_codon_offset is not None
            else []
        )
        self.complete = start_codon_offset is not None and stop_codon_offset is not None
        self.genome = SimpleNamespace(reference_name="GRCh37")

    def spliced_offset(self, genomic_pos: int) -> int:
        if self.strand == "+":
            return genomic_pos - self.start
        return self.end - genomic_pos


def _build_translation(
    *,
    variant: Variant,
    transcripts: list,
    obs_prefix: str,
    obs_alt: str,
    obs_suffix: str,
    ref_prefix: str,
    ref_suffix: str,
    offset_to_first_codon: int,
    contains_start_codon: bool = False,
    contains_five_prime_utr: bool = False,
    reads: list[AlleleRead] | None = None,
) -> Translation:
    cdna = obs_prefix + obs_alt + obs_suffix
    aa, ends_stop = translate_cdna(
        cdna[offset_to_first_codon:],
        first_codon_is_start=contains_start_codon,
        translation_table=1,
    )
    var_start = len(obs_prefix)
    var_end = var_start + len(obs_alt)
    n_ref = len(variant.ref)
    n_alt = len(obs_alt)
    frameshift = abs(n_ref - n_alt) % 3 != 0
    mut_aa_start = (var_start - offset_to_first_codon) // 3
    mut_aa_end = len(aa) if frameshift else mut_aa_start + 1

    if reads is None:
        reads = [
            AlleleRead(
                prefix=obs_prefix,
                allele=obs_alt,
                suffix=obs_suffix,
                name="read_1",
                source_alignments=((("RG1", "read_1", 0), (0, 100, f"{len(cdna)}M", False)),),
            ),
            AlleleRead(
                prefix=obs_prefix,
                allele=obs_alt,
                suffix=obs_suffix,
                name="read_2",
                source_alignments=((("RG1", "read_2", 0), (0, 100, f"{len(cdna)}M", False)),),
            ),
        ]

    vseq = VariantSequence(
        prefix=obs_prefix,
        alt=obs_alt,
        suffix=obs_suffix,
        reads=set(reads),
    )
    ref_ctx = ReferenceContext(
        strand="+",
        sequence_before_variant_locus=ref_prefix,
        sequence_at_variant_locus=variant.ref,
        sequence_after_variant_locus=ref_suffix,
        offset_to_first_complete_codon=offset_to_first_codon,
        contains_start_codon=contains_start_codon,
        overlaps_start_codon=False,
        contains_five_prime_utr=contains_five_prime_utr,
        amino_acids_before_variant="",
        variant=variant,
        transcripts=transcripts,
        translation_table=1,
    )
    orf = VariantORF(
        cdna_sequence=cdna,
        offset_to_first_complete_codon=offset_to_first_codon,
        variant_cdna_interval_start=var_start,
        variant_cdna_interval_end=var_end,
        reference_cdna_sequence_before_variant=ref_prefix,
        reference_cdna_sequence_after_variant=ref_suffix,
        num_mismatches_before_variant=0,
        num_mismatches_after_variant=0,
    )
    return Translation(
        amino_acids=aa,
        contains_mutation=True,
        mutation_start_idx=mut_aa_start,
        mutation_end_idx=mut_aa_end,
        ends_with_stop_codon=ends_stop,
        frameshift=frameshift,
        untrimmed_variant_sequence=vseq,
        reference_context=ref_ctx,
        variant_orf=orf,
    )


def test_reference_completion_extends_both_ends_preserving_intervals_and_support():
    """#66: Compatible partial RNA is completed at 5' and 3' without mutating RNA or inflating counts."""
    # 5' UTR (6 nt) + CDS (12 codons + TGA stop = 39 nt) + 3' UTR (6 nt)
    # CDS codons: ATG(M) GCT(A) GAA(E) TTC(F) AAG(K) GAT(D) CCG(P) CTG(L) GTT(V) CAC(H) TGC(C) AGG(R) TGA(*)
    utr5 = "CCCCCC"
    cds = "ATGGCTGAATTCAAGGATCCGCTGGTTCACTGCAGGTGA"
    utr3 = "AAAAAA"
    full_seq = utr5 + cds + utr3
    exon_start = 1000

    # Variant at codon 6 (GAT -> GGT, D->G): index in cds = 16 (A->G), in full_seq = 6 + 16 = 22
    tx = _SyntheticTranscript(
        tx_id="ENST_SYNTH_1",
        tx_name="SYNTH-201",
        gene_id="ENSG_SYNTH",
        gene_name="SYNTH",
        contig="1",
        exon_start=exon_start,
        sequence=full_seq,
        start_codon_offset=6,
        stop_codon_offset=6 + 36,
    )
    variant = Variant("1", exon_start + 22, "A", "G", ensembl_grch37)

    # Observed RNA covers codons 4..9 (from cds offset 10 -> 1 nt into codon 4, so offset_to_first_codon=2!)
    # cds[10:27] = "TCAAGGATCCGCTGGTT" with mutation A->G at index 6 in window (cds pos 16)
    ref_prefix = cds[10:16]  # "TCAAGG" (6 nt)
    ref_suffix = cds[17:27]  # "TCCGCTGGTT" (10 nt)
    obs_prefix = ref_prefix
    obs_suffix = ref_suffix
    translation = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix=obs_prefix,
        obs_alt="G",
        obs_suffix=obs_suffix,
        ref_prefix=ref_prefix,
        ref_suffix=ref_suffix,
        offset_to_first_codon=2,  # cds[12:] = AAG(K) GGT(G) CCG(P) CTG(L) GTT(V) -> KGPLV
    )
    orig_aa = translation.amino_acids
    assert orig_aa == "KGPLV"

    protein = ProteinSequence.from_translations([translation])
    report = reference_completion_hypotheses(protein)
    assert len(report.hypotheses) == 1
    assert report.exclusions == ()

    hyp = report.hypotheses[0]
    assert isinstance(hyp, ReferenceCompletionHypothesis)
    assert hyp.is_reference_completed is True
    assert hyp.evidence_origin == "reference_completed_hypothesis"
    assert hyp.transcript_id == "ENST_SYNTH_1"
    assert hyp.five_prime_status == "reference_completed"
    assert hyp.three_prime_status == "reference_completed"
    assert hyp.starts_with_annotated_start_codon is True
    assert hyp.ends_with_stop_codon is True
    assert hyp.protein_completeness == "complete"
    assert hyp.amino_acids == "MAEFKGPLVHCR"
    assert hyp.observed_amino_acids == orig_aa
    # Original RNA sequence and support are NEVER mutated or inflated!
    assert protein.amino_acids == orig_aa
    assert translation.amino_acids == orig_aa
    assert hyp.observed_supporting_reads == 2
    assert hyp.observed_supporting_fragments == 2
    assert hyp.source_read_names == ("read_1", "read_2")

    # Exact observed vs assumed intervals!
    assert hyp.assumed_five_prime_cdna_interval == (0, 10)
    assert hyp.observed_cdna_interval == (10, 27)
    assert hyp.assumed_three_prime_cdna_interval == (27, 39)
    assert hyp.five_prime_junction_aa_index == 3  # codon 3 (TTC) spans nt 9(assumed) + nt 10..11(observed)
    assert hyp.assumed_five_prime_aa_interval == (0, 3)  # MAE
    assert hyp.observed_aa_interval == (4, 9)  # KGPLV
    assert hyp.amino_acids[hyp.observed_aa_interval[0] : hyp.observed_aa_interval[1]] == orig_aa
    assert hyp.assumed_three_prime_aa_interval == (9, 12)  # HCR
    assert hyp.mutation_aa_interval == (5, 6)  # G at index 5 (0-based)
    assert hyp.amino_acids[5] == "G"

    payload = hyp.to_dict()
    assert payload["reference_completion"] is True
    assert payload["evidence_origin"] == "reference_completed_hypothesis"


def test_incompatible_terminal_mappings_and_frame_conflicts_are_excluded():
    """#66: Divergent 5'/3' terminal bases or shifted 5' frames are rejected with explicit reasons."""
    cds = "ATGGCTGAATTCAAGGATCCGCTGGTTCACTGCAGGTGA"
    exon_start = 2000
    tx = _SyntheticTranscript(
        tx_id="ENST_COMPAT",
        tx_name="C-201",
        gene_id="ENSG_C",
        gene_name="C",
        contig="1",
        exon_start=exon_start,
        sequence=cds,
        start_codon_offset=0,
        stop_codon_offset=36,
    )
    variant = Variant("1", exon_start + 16, "A", "G", ensembl_grch37)
    ref_prefix = cds[9:16]  # "TTCAAGG"
    ref_suffix = cds[17:27]  # "TCCGCTGGTT"

    # 1. Incompatible 5' terminal bases (novel splice / non-reference prefix end)
    bad_5p = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix="GGG" + ref_prefix[3:],
        obs_alt="G",
        obs_suffix=ref_suffix,
        ref_prefix=ref_prefix,
        ref_suffix=ref_suffix,
        offset_to_first_codon=0,
    )
    rep_5p = reference_completion_hypotheses(bad_5p)
    assert rep_5p.hypotheses == ()
    assert len(rep_5p.exclusions) == 1
    assert rep_5p.exclusions[0].reason == "incompatible_5p_terminal"

    # 2. Incompatible 3' terminal bases (novel 3' splice / cryptic exon tail)
    bad_3p = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix=ref_prefix,
        obs_alt="G",
        obs_suffix=ref_suffix[:-3] + "CCC",
        ref_prefix=ref_prefix,
        ref_suffix=ref_suffix,
        offset_to_first_codon=0,
    )
    rep_3p = reference_completion_hypotheses(bad_3p)
    assert rep_3p.hypotheses == ()
    assert len(rep_3p.exclusions) == 1
    assert rep_3p.exclusions[0].reason == "incompatible_3p_terminal"

    # 3. Frame mismatch when prepending 5' reference (9 nt + offset 1 != 0 mod 3)
    bad_frame = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix=ref_prefix,
        obs_alt="G",
        obs_suffix=ref_suffix,
        ref_prefix=ref_prefix,
        ref_suffix=ref_suffix,
        offset_to_first_codon=1,
    )
    rep_frame = reference_completion_hypotheses(bad_frame)
    assert rep_frame.hypotheses == ()
    assert rep_frame.exclusions[0].reason == "incompatible_5p_reading_frame"


def test_known_complete_rna_ends_and_multiple_compatible_transcripts():
    """#66: Known-complete RNA ends add no assumed bases; multiple compatible transcripts all emit."""
    cds_short = "ATGGCTGAATTCAAGGATCCGCTGGTTTGA"  # stop right after GTT
    cds_long = "ATGGCTGAATTCAAGGATCCGCTGGTTCACTGCAGGTGA"  # longer 3' coding tail
    exon_start = 3000

    tx_short = _SyntheticTranscript(
        tx_id="ENST_SHORT",
        tx_name="ISO-201",
        gene_id="ENSG_ISO",
        gene_name="ISO",
        contig="1",
        exon_start=exon_start,
        sequence=cds_short,
        start_codon_offset=0,
        stop_codon_offset=27,
    )
    tx_long = _SyntheticTranscript(
        tx_id="ENST_LONG",
        tx_name="ISO-202",
        gene_id="ENSG_ISO",
        gene_name="ISO",
        contig="1",
        exon_start=exon_start,
        sequence=cds_long,
        start_codon_offset=0,
        stop_codon_offset=36,
    )
    variant = Variant("1", exon_start + 16, "A", "G", ensembl_grch37)

    # Case A: Known-complete RNA covering ATG -> TGA on tx_short!
    complete_tr = _build_translation(
        variant=variant,
        transcripts=[tx_short],
        obs_prefix=cds_short[:16],
        obs_alt="G",
        obs_suffix=cds_short[17:],
        ref_prefix=cds_short[:16],
        ref_suffix=cds_short[17:],
        offset_to_first_codon=0,
        contains_start_codon=True,
    )
    rep_complete = reference_completion_hypotheses(complete_tr, include_already_complete=True)
    assert len(rep_complete.hypotheses) == 1
    h = rep_complete.hypotheses[0]
    assert h.is_reference_completed is False
    assert h.evidence_origin == "observed_rna_complete"
    assert h.five_prime_status == "observed_complete"
    assert h.three_prime_status == "observed_complete"
    assert h.assumed_five_prime_cdna_interval is None
    assert h.assumed_three_prime_cdna_interval is None
    assert h.amino_acids == complete_tr.amino_acids

    # With include_already_complete=False, no completion hypothesis is fabricated
    rep_only_completed = reference_completion_hypotheses(
        complete_tr, include_already_complete=False
    )
    assert rep_only_completed.hypotheses == ()
    assert rep_only_completed.exclusions[0].reason == "no_reference_completion_needed"

    # Case B: Partial RNA matching BOTH tx_short and tx_long -> BOTH isoforms preserved!
    partial_tr = _build_translation(
        variant=variant,
        transcripts=[tx_short, tx_long],
        obs_prefix=cds_short[6:16],
        obs_alt="G",
        obs_suffix=cds_short[17:24],  # ends before stop in tx_short and before extra codons in tx_long
        ref_prefix=cds_short[6:16],
        ref_suffix=cds_short[17:24],
        offset_to_first_codon=0,
    )
    rep_multi = reference_completion_hypotheses(partial_tr)
    assert [h.transcript_id for h in rep_multi.hypotheses] == ["ENST_SHORT", "ENST_LONG"]
    assert rep_multi.hypotheses[0].amino_acids == "MAEFKGPLV"
    assert rep_multi.hypotheses[1].amino_acids == "MAEFKGPLVHCR"


def test_partial_starts_stops_no_completion_and_protein_hypotheses_export():
    """#66: Handle partial 5'/3' annotations, empty translations, and separate JSON export."""
    # Transcript with NO annotated start codon (partial 5') and NO stop codon (frameshift readthrough)
    cds_no_stop = "GCTGAATTCAAGGATCCGCTGGTTCACTGCAGG"
    exon_start = 4000
    tx_partial = _SyntheticTranscript(
        tx_id="ENST_PARTIAL",
        tx_name="PART-201",
        gene_id="ENSG_P",
        gene_name="PART",
        contig="1",
        exon_start=exon_start,
        sequence=cds_no_stop,
        start_codon_offset=None,
        stop_codon_offset=None,
    )
    variant = Variant("1", exon_start + 13, "A", "G", ensembl_grch37)
    tr_partial = _build_translation(
        variant=variant,
        transcripts=[tx_partial],
        obs_prefix=cds_no_stop[6:13],
        obs_alt="G",
        obs_suffix=cds_no_stop[14:21],
        ref_prefix=cds_no_stop[6:13],
        ref_suffix=cds_no_stop[14:21],
        offset_to_first_codon=0,
    )
    rep_partial = reference_completion_hypotheses(tr_partial)
    assert len(rep_partial.hypotheses) == 1
    hp = rep_partial.hypotheses[0]
    assert hp.five_prime_status == "reference_partial_5p"
    assert hp.three_prime_status == "reference_completed"
    assert hp.starts_with_annotated_start_codon is False
    assert hp.ends_with_stop_codon is False
    assert hp.protein_completeness == "partial_both"
    assert hp.assumed_five_prime_cdna_interval is None
    assert hp.assumed_three_prime_cdna_interval is not None

    # No observed translations -> explicit exclusion, no crash
    empty_ev = ReadEvidence(
        trimmed_base1_start=variant.start,
        trimmed_ref=variant.ref,
        trimmed_alt=variant.alt,
        ref_reads=[],
        alt_reads=[],
        other_reads=[],
    )
    empty_res = IsovarResult(
        variant=variant,
        read_evidence=empty_ev,
        predicted_effect=None,
        sorted_protein_sequences=[],
    )
    rep_empty = empty_res.reference_completion_hypotheses()
    assert rep_empty.hypotheses == ()
    assert rep_empty.exclusions[0].reason == "no_observed_translations"

    # Integration with export_protein_hypotheses keeps RNA-only hypotheses untouched
    protein = ProteinSequence.from_translations([tr_partial])
    ev = ReadEvidence(
        trimmed_base1_start=variant.start,
        trimmed_ref=variant.ref,
        trimmed_alt=variant.alt,
        ref_reads=[],
        alt_reads=list(tr_partial.reads),
        other_reads=[],
    )
    res = IsovarResult(
        variant=variant,
        read_evidence=ev,
        predicted_effect=None,
        sorted_protein_sequences=[protein],
    )
    export_default = export_protein_hypotheses([res], sample_id="S1", source="rna.bam")
    assert "reference_completion_hypotheses" not in export_default["events"][0]

    export_with_rc = export_protein_hypotheses(
        [res], sample_id="S1", source="rna.bam", include_reference_completion=True
    )
    assert export_with_rc["reference_completion_included"] is True
    event = export_with_rc["events"][0]
    # Pure RNA hypothesis stays unchanged
    assert event["protein_hypotheses"][0]["amino_acids"] == tr_partial.amino_acids
    assert event["protein_hypotheses"][0]["rna_support"]["reads"] == 2
    # Separate reference-completion section is clearly labelled
    rc_list = event["reference_completion_hypotheses"]
    assert len(rc_list) == 1
    assert rc_list[0]["reference_completion"] is True
    assert rc_list[0]["evidence_origin"] == "reference_completed_hypothesis"
    assert rc_list[0]["observed_supporting_reads"] == 2
    assert len(rc_list[0]["amino_acids"]) > len(tr_partial.amino_acids)


def test_reference_completion_3p_obs_suffix_anchor_non_aug_start_and_capped_obs_aa():
    """#978: 3' anchor uses len(obs_suffix), non-AUG start preserves L, capped obs_aa bounds observed_aa_interval."""
    cds = "ATGGCTGAATTCAAGGATCCGCTGGTTCACTGCAGGTGA"  # MAEFKDPLVHCR*
    exon_start = 5000
    tx = _SyntheticTranscript(
        tx_id="ENST_OBS_3P",
        tx_name="OBS3P-201",
        gene_id="ENSG_OBS3P",
        gene_name="OBS3P",
        contig="1",
        exon_start=exon_start,
        sequence=cds,
        start_codon_offset=0,
        stop_codon_offset=36,
    )
    variant = Variant("1", exon_start + 16, "A", "G", ensembl_grch37)

    # 1. Untrimmed ref_suffix (22 nt) much longer than obs_suffix (3 nt):
    # must anchor 3' tail at ref_var_end + len(obs_suffix), not len(ref_suffix).
    tr_short_suffix = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix=cds[6:16],
        obs_alt="G",
        obs_suffix=cds[17:20],
        ref_prefix=cds[6:16],
        ref_suffix=cds[17:],
        offset_to_first_codon=0,
    )
    for anchor_bases in (3, 0):
        rep = reference_completion_hypotheses(
            tr_short_suffix, terminal_anchor_bases=anchor_bases
        )
        assert rep.exclusions == ()
        assert len(rep.hypotheses) == 1
        hyp = rep.hypotheses[0]
        assert hyp.amino_acids == "MAEFKGPLVHCR"
        assert hyp.cdna_sequence == cds[:16] + "G" + cds[17:]
        assert hyp.assumed_three_prime_cdna_interval == (20, 39)

    # 2. Non-AUG start codon (CTG) in observed RNA translated with first_codon_is_start=False:
    # completed protein must keep 'L' instead of rewriting to 'M'.
    cds_non_aug = "CTG" + cds[3:]
    tx_non_aug = _SyntheticTranscript(
        tx_id="ENST_NONAUG",
        tx_name="NONAUG-201",
        gene_id="ENSG_NA",
        gene_name="NONAUG",
        contig="1",
        exon_start=exon_start,
        sequence=cds_non_aug,
        start_codon_offset=0,
        stop_codon_offset=36,
    )
    obs_cdna_na = cds_non_aug[:16] + "G" + cds_non_aug[17:24]
    obs_aa_na, _ = translate_cdna(obs_cdna_na, first_codon_is_start=False, translation_table=1)
    assert obs_aa_na.startswith("L")
    tr_base_na = _build_translation(
        variant=variant,
        transcripts=[tx_non_aug],
        obs_prefix=cds_non_aug[:16],
        obs_alt="G",
        obs_suffix=cds_non_aug[17:24],
        ref_prefix=cds_non_aug[:16],
        ref_suffix=cds_non_aug[17:],
        offset_to_first_codon=0,
        contains_start_codon=True,
    )
    tr_non_aug = Translation(
        amino_acids=obs_aa_na,
        contains_mutation=True,
        mutation_start_idx=tr_base_na.mutation_start_idx,
        mutation_end_idx=tr_base_na.mutation_end_idx,
        ends_with_stop_codon=False,
        frameshift=False,
        untrimmed_variant_sequence=tr_base_na.untrimmed_variant_sequence,
        reference_context=tr_base_na.reference_context,
        variant_orf=tr_base_na.variant_orf,
    )
    rep_na = reference_completion_hypotheses(tr_non_aug)
    assert len(rep_na.hypotheses) == 1
    hyp_na = rep_na.hypotheses[0]
    assert hyp_na.amino_acids == "LAEFKGPLVHCR"
    assert hyp_na.amino_acids[hyp_na.observed_aa_interval[0] : hyp_na.observed_aa_interval[1]] == obs_aa_na

    # 3. Capped obs_aa (e.g., from protein_sequence_length) must not mark observed cDNA codons as assumed 3'.
    tr_long_obs = _build_translation(
        variant=variant,
        transcripts=[tx],
        obs_prefix=cds[:16],
        obs_alt="G",
        obs_suffix=cds[17:30],  # 30 nt observed = 10 complete codons MAEFKGPLVH
        ref_prefix=cds[:16],
        ref_suffix=cds[17:],
        offset_to_first_codon=0,
        contains_start_codon=True,
    )
    tr_capped = Translation(
        amino_acids=tr_long_obs.amino_acids[:7],  # capped to 7 aa ("MAEFKGP")
        contains_mutation=True,
        mutation_start_idx=tr_long_obs.mutation_start_idx,
        mutation_end_idx=min(tr_long_obs.mutation_end_idx, 7),
        ends_with_stop_codon=False,
        frameshift=False,
        untrimmed_variant_sequence=tr_long_obs.untrimmed_variant_sequence,
        reference_context=tr_long_obs.reference_context,
        variant_orf=tr_long_obs.variant_orf,
    )
    rep_capped = reference_completion_hypotheses(tr_capped)
    assert len(rep_capped.hypotheses) == 1
    hyp_capped = rep_capped.hypotheses[0]
    assert hyp_capped.amino_acids == "MAEFKGPLVHCR"
    assert hyp_capped.observed_aa_interval == (0, 10)
    assert hyp_capped.assumed_three_prime_aa_interval == (10, 12)


def test_phase1_exon_pos2_split_codon_stop_and_missense_never_invert_intervals():
    """#1020: Phase-1 exon pos-2 unspliced reads never mark WT codon 0 mutant or emit inverted completion intervals."""
    from isovar.protein_sequence_creator import ProteinSequenceCreator

    # Transcript: exon 1 ends with "ATG T" (4 nt, phase 1), exon 2 starts with "A C GGG AAA TTT TGA"
    # Reference CDS: ATG(M) | TAC(Y) | GGG(G) | AAA(K) | TTT(F) | TGA(*)
    cds_stop_ref = "ATGTACGGGAAATTTTAG"
    exon_start = 8000
    tx_stop = _SyntheticTranscript(
        tx_id="ENST_PHASE1_STOP",
        tx_name="PH1S-201",
        gene_id="ENSG_PH1S",
        gene_name="PH1S",
        contig="1",
        exon_start=exon_start,
        sequence=cds_stop_ref,
        start_codon_offset=0,
        stop_codon_offset=15,
    )
    # SNV at index 5 of CDS (exon 2 pos 2, C>A): turns split codon T|AC -> T|AA premature stop!
    v_stop = Variant("1", exon_start + 5, "C", "A", ensembl_grch37)
    obs_prefix = "A"
    obs_alt = "A"
    obs_suffix = "GGGAAATTT"
    ref_prefix = "A"
    ref_suffix = "GGGAAATTTTAG"
    tr_stop = _build_translation(
        variant=v_stop,
        transcripts=[tx_stop],
        obs_prefix=obs_prefix,
        obs_alt=obs_alt,
        obs_suffix=obs_suffix,
        ref_prefix=ref_prefix,
        ref_suffix=ref_suffix,
        offset_to_first_codon=2,
    )
    # Local translation skips split codon and only sees wild-type "GKF" -> not mutant!
    creator = ProteinSequenceCreator(min_transcript_prefix_length=1)
    live_tr = creator.translation_from_variant_sequence_and_reference_context(
        tr_stop.untrimmed_variant_sequence, tr_stop.reference_context
    )
    assert live_tr is not None
    assert live_tr.amino_acids == "GKF"
    assert (live_tr.mutation_start_idx, live_tr.mutation_end_idx) == (0, 0)
    assert live_tr.contains_mutation is False

    # Reference completion prepends "ATGT", forming "ATG TAA ..." -> stops after "M" with non-inverted intervals!
    rep_stop = reference_completion_hypotheses(live_tr)
    assert rep_stop.exclusions == ()
    assert len(rep_stop.hypotheses) == 1
    hyp_stop = rep_stop.hypotheses[0]
    assert hyp_stop.amino_acids == "M"
    assert hyp_stop.ends_with_stop_codon is True
    assert hyp_stop.observed_aa_interval == (1, 1)
    assert hyp_stop.mutation_aa_interval == (1, 1)
    assert hyp_stop.five_prime_junction_aa_index is None
    assert hyp_stop.contains_mutation is False

    # Missense split codon: "ATG G" + "A C GGG AAA TTT TAG" -> C>A turns G|AC(D) -> G|AA(E)
    cds_mis_ref = "ATGGACGGGAAATTTTAG"
    tx_mis = _SyntheticTranscript(
        tx_id="ENST_PHASE1_MIS",
        tx_name="PH1M-201",
        gene_id="ENSG_PH1M",
        gene_name="PH1M",
        contig="1",
        exon_start=exon_start,
        sequence=cds_mis_ref,
        start_codon_offset=0,
        stop_codon_offset=15,
    )
    v_mis = Variant("1", exon_start + 5, "C", "A", ensembl_grch37)
    tr_mis_base = _build_translation(
        variant=v_mis,
        transcripts=[tx_mis],
        obs_prefix="A",
        obs_alt="A",
        obs_suffix="GGGAAATTT",
        ref_prefix="A",
        ref_suffix="GGGAAATTTTAG",
        offset_to_first_codon=2,
    )
    live_mis = creator.translation_from_variant_sequence_and_reference_context(
        tr_mis_base.untrimmed_variant_sequence, tr_mis_base.reference_context
    )
    assert live_mis is not None
    assert live_mis.contains_mutation is False
    rep_mis = reference_completion_hypotheses(live_mis)
    assert len(rep_mis.hypotheses) == 1
    hyp_mis = rep_mis.hypotheses[0]
    assert hyp_mis.amino_acids == "MEGKF"
    assert hyp_mis.mutation_aa_interval == (1, 2)
    assert hyp_mis.amino_acids[1:2] == "E"
    assert hyp_mis.contains_mutation is True

    # Constructing ReferenceCompletionHypothesis with an inverted interval fails loudly.
    import pytest

    with pytest.raises(ValueError, match="violates 0 <= start <= end"):
        ReferenceCompletionHypothesis(
            **{
                **{f: getattr(hyp_stop, f) for f in hyp_stop.__dataclass_fields__},
                "observed_aa_interval": (2, 1),
            }
        )


def test_reference_completion_handles_n_bases_and_distinct_mutation_intervals_1062():
    """#1062: N bases in 5'/3' reference produce explicit exclusions (never KeyError); dedup keeps distinct mutation intervals/reads."""
    exon_start = 9000
    # 5' reference CDS contains 'NNN' -> returns ambiguous_reference_sequence exclusion.
    cds_n = "ATGNNNGGGAAATTTTAG"
    tx_n = _SyntheticTranscript(
        tx_id="ENST_N_REF",
        tx_name="NREF-201",
        gene_id="ENSG_NREF",
        gene_name="NREF",
        contig="1",
        exon_start=exon_start,
        sequence=cds_n,
        start_codon_offset=0,
        stop_codon_offset=15,
    )
    v_n = Variant("1", exon_start + 9, "A", "G", ensembl_grch37)
    tr_n = _build_translation(
        variant=v_n,
        transcripts=[tx_n],
        obs_prefix="GGG",
        obs_alt="G",
        obs_suffix="AATTT",
        ref_prefix="GGG",
        ref_suffix="AATTTTAG",
        offset_to_first_codon=0,
    )
    rep_n = reference_completion_hypotheses(tr_n)
    assert rep_n.hypotheses == ()
    assert len(rep_n.exclusions) == 1
    assert rep_n.exclusions[0].reason == "ambiguous_reference_sequence"

    # Two cis-phased variants on the same observed cDNA produce identical completed cDNA/AA/observed_cdna_interval
    # but different mutation_aa_intervals ((2, 3) vs (3, 4)) and must not collapse during dedup.
    cds_ok = "ATGAAAGGGAAATTTTAG"
    tx_ok = _SyntheticTranscript(
        tx_id="ENST_DEDUP_OK",
        tx_name="DOK-201",
        gene_id="ENSG_DOK",
        gene_name="DOK",
        contig="1",
        exon_start=exon_start,
        sequence=cds_ok,
        start_codon_offset=0,
        stop_codon_offset=15,
    )
    # Cis-phased cDNA has G>A at pos +6 (codon 2 GGG->AGG) and A>G at pos +9 (codon 3 AAA->GAA):
    # "ATGAAAAGGGAATTTTAG"
    tr1 = _build_translation(
        variant=Variant("1", exon_start + 6, "G", "A", ensembl_grch37),
        transcripts=[tx_ok],
        obs_prefix="ATGAAA",
        obs_alt="A",
        obs_suffix="GGGAATTTTAG",
        ref_prefix="ATGAAA",
        ref_suffix="GGAAATTTTAG",
        offset_to_first_codon=0,
        contains_start_codon=True,
    )
    tr2 = _build_translation(
        variant=Variant("1", exon_start + 9, "A", "G", ensembl_grch37),
        transcripts=[tx_ok],
        obs_prefix="ATGAAAAGG",
        obs_alt="G",
        obs_suffix="AATTTTAG",
        ref_prefix="ATGAAAGGG",
        ref_suffix="AATTTTAG",
        offset_to_first_codon=0,
        contains_start_codon=True,
    )
    rep_dedup = reference_completion_hypotheses([tr1, tr2])
    assert len(rep_dedup.hypotheses) == 2
    assert {h.mutation_aa_interval for h in rep_dedup.hypotheses} == {(2, 3), (3, 4)}
