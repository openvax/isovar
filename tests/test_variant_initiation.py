"""The AUG prior stays separate from read support and translation evidence."""

import csv
import json
import subprocess
import sys
from types import SimpleNamespace

try:
    from orfdata.translation_initiation import score_start_codon_context
except ImportError:
    from orfdata import predict_initiation_efficiency

    def score_start_codon_context(sequence, start_offset):
        return predict_initiation_efficiency(sequence, start_offset)

import pytest
from varcode import Variant

from isovar import (
    AlleleRead, ProteinSequence, ProteinSequenceCreator, ReadEvidence,
    candidates_from_result, export_protein_hypotheses, protein_initiation, translation_initiation,
)
from isovar.cli import commands
from isovar.dna import reverse_complement_dna
from isovar.isovar_result import IsovarResult
from isovar.protein_hypotheses import protein_hypotheses_tsv_rows
from isovar.protein_sequence_helpers import sort_protein_sequences
from isovar.reference_context import ReferenceContext
from isovar.rna_candidates import rna_candidates_tsv_rows
from .test_protein_hypotheses import READS, TRANSCRIPT, translation
from .test_variant_rna_orfs import assess, noncoding_rna as noncoding_rna


def test_negative_strand_tp53_rna_background():
    from orfdata import TranscriptORF
    from .genomes_for_testing import grch38

    tx = grch38.transcripts_by_name("TP53-001")[0]
    model = TranscriptORF.from_annotation(tx)
    assert tx.strand == "-"
    start = model.start
    sequence = model.transcript_sequence
    positions = [p for lo, hi in sorted(tx.exon_intervals) for p in range(lo, hi + 1)][::-1]
    # An upstream difference present on the same RNA must survive REF restoration.
    focal = start + 3
    alt = "G" if sequence[focal] != "G" else "C"
    prefix = sequence[start - 18:focal]
    prefix = prefix[:-6] + ("C" if prefix[-6] != "C" else "A") + prefix[-5:]
    suffix = sequence[focal + 1:focal + 37]
    variant = Variant(tx.contig, positions[focal], reverse_complement_dna(sequence[focal]),
                      reverse_complement_dna(alt), grch38)
    reads = [AlleleRead(reverse_complement_dna(suffix), variant.alt, reverse_complement_dna(prefix),
                        name="read%d" % i) for i in range(3)]
    evidence = ReadEvidence.from_variant_and_allele_reads(variant, reads)
    proteins = ProteinSequenceCreator().sorted_protein_sequences_for_variant(
        variant, evidence, transcript_id_whitelist={tx.id})
    result = IsovarResult(variant=variant, read_evidence=evidence, predicted_effect=None,
                          sorted_protein_sequences=proteins)
    export = export_protein_hypotheses([result], sample_id="sample", source="library")
    candidate = candidates_from_result(export)[0]
    baseline = prefix[-9:] + sequence[focal:focal + 2]
    observed = prefix[-9:] + alt + suffix[0]
    assert baseline != sequence[start - 6:start + 5]
    assert candidate.origin["initiation_efficiency"]["context"] == observed
    assert candidate.origin["reference_initiation_efficiency"]["context"] == baseline
    def _score_value(seq, offset):
        res = score_start_codon_context(seq, offset)
        return res.value if hasattr(res, "value") else res.efficiency

    delta = _score_value(observed, 6) - _score_value(baseline, 6)
    assert candidate.origin["initiation_efficiency_delta"] == delta
    assert next(iter(protein_hypotheses_tsv_rows(export)))["initiation_efficiency_delta"] == delta
    assert candidate.rna_support.fragments == 3
    assert result.to_record()["initiation_efficiency_delta"] == delta


@pytest.mark.parametrize("suffix,delimiter", [(".csv", ","), (".tsv", "\t")])
def test_direct_table_only(noncoding_rna, tmp_path, suffix, delimiter):
    _, reference, observations = noncoding_rna
    result = assess(*observations(index=18), [reference])
    assert result["models"][0]["dna_initiation"]["initiation_efficiency_delta"] == -20
    assert result["protein_candidates"][0]["initiation_observed"] is False
    source = tmp_path / "input.json"
    source.write_text(json.dumps(result))
    output = tmp_path / ("only" + suffix)
    commands.run(["rna-candidates", "--input", str(source), "--output", str(output)])
    with output.open() as handle:
        row, = csv.DictReader(handle, delimiter=delimiter)
    assert row["reference_initiation_efficiency"] == "98"
    assert row["initiation_efficiency"] == "78"
    assert row["initiation_efficiency_delta"] == "-20"
    assert row["initiation_model"] == "noderer2014"
    assert list(tmp_path.glob("only.*")) == [output]


def test_utr_and_lost_start_are_dna_only(noncoding_rna):
    _, reference, observations = noncoding_rna
    for index, expected in [(12, 6), (15, None)]:
        result = assess(*observations(index=index), [reference])
        candidates = candidates_from_result(result)
        assert not candidates
        prediction = candidates.unresolved[0]["dna_initiation"]
        assert prediction["reference_initiation_efficiency"] == 98
        assert prediction["initiation_efficiency_delta"] == expected
        assert prediction["initiation_efficiency"] == (104 if index == 12 else None)


@pytest.mark.parametrize("removed,inserted", [(1, ""), (0, "T")])
def test_start_adjacent_indel(noncoding_rna, removed, inserted):
    genome, ref, _ = noncoding_rna
    seq = ref.transcript_sequence
    forward = ref.strand == "+"
    genomic = seq if forward else reverse_complement_dna(seq)
    pos = 18 if forward else len(seq) - 18 - removed
    allele = inserted if forward else reverse_complement_dna(inserted)
    variant = Variant("1", 100 + pos - int(not removed), genomic[pos:pos + removed], allele, genome)
    reads = [AlleleRead(genomic[:pos], allele, genomic[pos + removed:], name="indel")]
    result = assess(variant, ReadEvidence.from_variant_and_allele_reads(variant, reads), [ref])
    candidate, = candidates_from_result(result)
    assert candidate.origin["reference_initiation_efficiency"]["context"] == "CCCCCCATGGC"
    expected = seq[:18] + inserted + seq[18 + removed:]
    assert candidate.origin["initiation_efficiency"]["context"] == expected[9:20]


def _translation(utr="CCCCCC", codon="GCT", names=("a1",), **kwargs):
    prefix = utr + "ATG" + codon
    aa = "MAQG" if codon == "GCT" else "MVQG"
    tr = translation(prefix + "CAAGGCTAA", len(utr), len(prefix), prefix, "AAGGCTAA",
                     aa, True, (2, 3), [READS[name] for name in names])
    tr.reference_context = ReferenceContext(
        strand="+", sequence_before_variant_locus=prefix, sequence_at_variant_locus="A",
        sequence_after_variant_locus="AAGGCTAA", offset_to_first_complete_codon=len(utr),
        contains_start_codon=kwargs.get("starts", True), overlaps_start_codon=True,
        contains_five_prime_utr=True, amino_acids_before_variant=aa[:2],
        transcripts=[TRANSCRIPT], translation_table=kwargs.get("table", 1),
        variant=SimpleNamespace(contig=kwargs.get("contig", "1"),
                                genome=SimpleNamespace(species=kwargs.get("species", "human"))))
    return tr


@pytest.mark.parametrize("options", [
    {"utr": "CCCCC"}, {"utr": "CNCCCC"}, {"starts": False}, {"table": 2},
    {"contig": "MT"}, {"species": "yeast"}, {"species": None},
])
def test_unscorable_translation(options):
    assert translation_initiation(_translation(**options)) == {}


@pytest.mark.parametrize("preference", ["support", "context", "balanced"])
def test_prediction_breaks_ties_after_rna_support(preference):
    strong = ProteinSequence.from_translations([_translation()])
    weak = ProteinSequence.from_translations([_translation("TTTTTT", "GTT")])
    assert (protein_initiation(strong)["initiation_efficiency"]["efficiency"]
            > protein_initiation(weak)["initiation_efficiency"]["efficiency"])
    assert strong.amino_acids < weak.amino_acids
    assert sort_protein_sequences([weak, strong], preference) == [strong, weak]
    better_supported = ProteinSequence.from_translations([_translation("TTTTTT", "GTT", ("a1", "b"))])
    assert sort_protein_sequences([strong, better_supported], preference)[0] is better_supported
    mixed = ProteinSequence.from_translations([_translation(), _translation("TTTTTT")])
    assert not protein_initiation(mixed)


def test_zero_delta_is_preserved(noncoding_rna):
    _, reference, observations = noncoding_rna
    result = assess(*observations(), [reference])
    row, = rna_candidates_tsv_rows(candidates_from_result(result))
    assert row["initiation_efficiency_delta"] == 0


def test_importing_initiation_modules_emits_no_orfdata_deprecation_warnings():
    """#1093: Importing isovar.orf_start and isovar.rna_initiation stays clean under -W error."""
    code = (
        "import isovar, isovar.orf_start, isovar.rna_initiation, isovar.variant_initiation\n"
        "pred = isovar.orf_start.initiation_prediction('AAACCCATGGGGTTT', 6)\n"
        "assert pred == {'context': 'AAACCCATGGG', 'efficiency': 83, 'lower_bound': 75, "
        "'upper_bound': 91, 'model': 'noderer2014'}\n"
        "assert isovar.orf_start.initiation_prediction('CCCATGGGGTTT', 3) is None\n"
        "assert isovar.orf_start.initiation_prediction('AAACCCCTGGGGTTT', 6) is None\n"
        "assert isovar.orf_start.initiation_prediction('AAACCNATGGGGTTT', 6) is None\n"
    )
    proc = subprocess.run(
        [sys.executable, "-W", "error::DeprecationWarning", "-c", code],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
