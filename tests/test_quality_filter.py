"""Tests for opt-in focal-allele quality filtering and before/after comparison (#8)."""

import json

import pysam
import pytest
from pyensembl import Genome
from varcode import Variant

from isovar import (
    ProteinSequenceCreator,
    QualityFilter,
    ReadCollector,
    compare_quality_filter,
    filter_read_evidence,
    run_isovar,
)
from tests.test_sv_rna import record, write_bam

CDNA = "ATG" + "GCT" * 4 + "AAA" + "GGC" * 4 + "TAA"
MUTANT = CDNA[:15] + "C" + CDNA[16:]


@pytest.fixture
def synthetic_locus(tmp_path):
    gtf = tmp_path / "ref.gtf"
    attrs = (
        'gene_id "g1"; gene_name "G1"; transcript_id "t1"; transcript_name "T1"; '
        'exon_number "1"; exon_id "e1"; protein_id "p1"; '
        'gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    features = [
        ("gene", 1001, 1033),
        ("transcript", 1001, 1033),
        ("exon", 1001, 1033),
        ("CDS", 1001, 1030),
        ("start_codon", 1001, 1003),
        ("stop_codon", 1031, 1033),
    ]
    gtf.write_text(
        "".join(f"1\ttest\t{f}\t{s}\t{e}\t.\t+\t0\t{attrs}\n" for f, s, e in features)
    )
    fasta = tmp_path / "cdna.fa"
    fasta.write_text(">t1\n" + CDNA + "\n")
    prot = tmp_path / "prot.fa"
    prot.write_text(">p1 transcript:t1\nMAAAAKGGGG\n")
    genome = Genome(
        reference_name="qual-filter-test",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(fasta)],
        protein_fasta_paths_or_urls=[str(prot)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    snv = Variant("1", 1016, "A", "C", genome=genome)
    deletion = Variant("1", 1016, "AAA", "", genome=genome)
    return snv, deletion


def _hdr():
    return pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="1", LN=20000)]))


def _bam_read(name, seq, cigar, *, quals=None):
    r = record(name, "1", 1000, cigar, seq)
    r.mapping_quality = 60
    r.query_qualities = None if quals is None else pysam.qualitystring_to_array(
        "".join(chr(q + 33) for q in quals)
    )
    return r


def test_q0_alt_reads_filtered_while_raw_counts_preserved(tmp_path, synthetic_locus):
    snv, _ = synthetic_locus
    q0_quals = [35] * 15 + [0] + [35] * (len(MUTANT) - 16)
    bam_path = write_bam(
        tmp_path / "q0.bam",
        [
            _bam_read("r1", MUTANT, f"{len(MUTANT)}M", quals=q0_quals),
            _bam_read("r2", MUTANT, f"{len(MUTANT)}M", quals=q0_quals),
        ],
        header=_hdr(),
    )
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    with pysam.AlignmentFile(bam_path) as bam:
        results = list(run_isovar([snv], bam, protein_sequence_creator=creator))

    assert len(results[0].sorted_protein_sequences) == 1
    qf = QualityFilter(min_base_quality=20, calibration_label="unit-test")
    comparison = compare_quality_filter(results, qf)
    assert json.loads(json.dumps(comparison)) == comparison
    assert comparison["schema"] == "isovar.quality_filter_comparison.v1"
    assert comparison["quality_filter"]["reconstruction_filtered"] is True
    assert comparison["quality_filter"]["calibrated_probability"] is False

    ev = comparison["events"][0]
    assert ev["counts"]["raw"]["alt"]["reads"] == 2
    assert ev["counts"]["filtered"]["alt"]["reads"] == 0
    assert ev["counts"]["removed_low_quality"]["alt"]["reads"] == 2
    assert ev["counts"]["removed_unknown_quality"]["alt"]["reads"] == 0
    assert len(ev["before_protein_sequences"]) == 1
    assert ev["after_protein_sequences"] == []
    assert ev["lost_all_proteins"] is True
    assert ev["top_protein_changed"] is True


def test_missing_qual_retained_by_default_and_dropped_only_on_opt_in(tmp_path, synthetic_locus):
    snv, _ = synthetic_locus
    bam_path = write_bam(
        tmp_path / "missing_qual.bam",
        [
            _bam_read("p1", MUTANT, f"{len(MUTANT)}M", quals=None),
            _bam_read("p2", MUTANT, f"{len(MUTANT)}M", quals=None),
        ],
        header=_hdr(),
    )
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
    )
    with pysam.AlignmentFile(bam_path) as bam:
        results = list(run_isovar([snv], bam, protein_sequence_creator=creator))

    kept = compare_quality_filter(results, QualityFilter(20, unknown_quality="keep"))["events"][0]
    assert kept["counts"]["raw"]["alt"]["reads"] == 2
    assert kept["counts"]["filtered"]["alt"]["reads"] == 2
    assert kept["counts"]["effective_weights"]["alt"]["unweighted_unknown_or_anchor_reads"] == 2
    assert kept["counts"]["effective_weights"]["alt"]["weighted_retained_reads"] == 0
    assert kept["lost_all_proteins"] is False
    assert kept["sequence_set_changed"] is False

    dropped = compare_quality_filter(results, QualityFilter(20, unknown_quality="drop"))["events"][0]
    assert dropped["counts"]["filtered"]["alt"]["reads"] == 0
    assert dropped["counts"]["removed_unknown_quality"]["alt"]["reads"] == 2
    assert dropped["lost_all_proteins"] is True


def test_deletion_anchor_quality_preserved_by_default(tmp_path, synthetic_locus):
    _, deletion = synthetic_locus
    del_seq = CDNA[:15] + CDNA[18:]
    low_anchor_quals = [35] * 14 + [5, 5] + [35] * (len(del_seq) - 16)
    bam_path = write_bam(
        tmp_path / "del.bam",
        [
            _bam_read("d1", del_seq, "15M3D15M", quals=low_anchor_quals),
            _bam_read("d2", del_seq, "15M3D15M", quals=low_anchor_quals),
        ],
        header=_hdr(),
    )
    collector = ReadCollector()
    with pysam.AlignmentFile(bam_path) as bam:
        ev = collector.read_evidence_for_variant(deletion, bam)

    assert len(ev.alt_reads) == 2
    default_qf = QualityFilter(20)
    filtered_default = filter_read_evidence(ev, default_qf)
    assert len(filtered_default.filtered_read_evidence.alt_reads) == 2
    assert filtered_default.effective_weight_summary["alt"]["unweighted_unknown_or_anchor_reads"] == 2
    assert default_qf.evaluate(ev.alt_reads[0]).is_deletion_anchor_only is True
    assert default_qf.evaluate(ev.alt_reads[0]).reported_weight is None

    strict_qf = QualityFilter(20, deletion_anchors="filter")
    filtered_strict = filter_read_evidence(ev, strict_qf)
    assert len(filtered_strict.filtered_read_evidence.alt_reads) == 0
    assert len(filtered_strict.removed_low_quality["alt"]) == 2


def test_real_osteosarc_fixtures_before_after_quality_comparison(tmp_path):
    """Exercise real committed osteosarc ONT fixture referenced in #8."""
    from examples import osteosarc_assembly_figures as figures
    from tests.data.osteosarc.expansion.references import load_reference, reference_genome

    manifest_data = json.loads((figures.CORPUS / "manifest.json").read_text())
    case = next(
        c for c in manifest_data["cases"] if c["case_id"] == "26-NME1-chr17-51154443-53f498a544883d51"
    )
    bam_path = figures.corpus_file(case["primary_bam"])
    reference_dir = figures.CORPUS / "references" / "GRCh38"
    reference_manifest, _ = load_reference(reference_dir)
    genome = reference_genome(reference_dir, tmp_path)
    var = case["variant"]
    variant = Variant("17", var["pos"], var["ref"], var["alt"], genome=genome)
    whitelist = set(reference_manifest["variant_transcripts"][var["variant_id"]])
    collector = ReadCollector(use_secondary_alignments=False)

    with pysam.AlignmentFile(str(bam_path)) as bam:
        results = list(
            run_isovar([variant], bam, read_collector=collector, transcript_id_whitelist=whitelist)
        )

    qf = QualityFilter(
        min_base_quality=20,
        unknown_quality="keep",
        deletion_anchors="keep",
        calibration_label="osteosarc_ont_nme1_regression",
    )
    comp = compare_quality_filter(results, qf, transcript_id_whitelist=whitelist)
    ev = comp["events"][0]
    raw_alt = ev["counts"]["raw"]["alt"]["reads"]
    filt_alt = ev["counts"]["filtered"]["alt"]["reads"]
    removed_low = ev["counts"]["removed_low_quality"]["alt"]["reads"]
    removed_unk = ev["counts"]["removed_unknown_quality"]["alt"]["reads"]
    assert raw_alt > 0
    assert filt_alt + removed_low + removed_unk == raw_alt
    assert len(ev["before_protein_sequences"]) >= 1
    assert len(ev["after_protein_sequences"]) >= 1
    assert results[0].num_alt_reads == raw_alt


def test_invalid_quality_filter_options_raise():
    with pytest.raises(ValueError, match="min_base_quality"):
        QualityFilter(255)
    with pytest.raises(ValueError, match="unknown_quality"):
        QualityFilter(20, unknown_quality="guess")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="deletion_anchors"):
        QualityFilter(20, deletion_anchors="always_drop")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="weight_mode"):
        QualityFilter(20, weight_mode="calibrated_magic")  # type: ignore[arg-type]
