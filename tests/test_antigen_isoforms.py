"""Known transcript mixtures, original fragment identity and coding sequences."""

from copy import deepcopy
from dataclasses import replace
from hashlib import md5
import json
from pathlib import Path
import random

import pysam
import pytest
from pyensembl import Genome

from isovar import IsoformTarget, reconstruct_antigen_isoforms
from isovar.antigen_reference import (
    gdc_genome, gdc_reference_dictionary, isoform_targets_from_genome, validate_alignment_reference,
)
from isovar.cli.commands import run
from isovar.dna import reverse_complement_dna
from isovar.fusion import FusionReference
from isovar.isoform_quantification import add_isoform_abundances, _augmented_transcriptome, write_isoform_fastas
from tests.test_sv_rna import HEADER, aligned, record, write_bam


def target_models(strand="+"):
    rng = random.Random(465)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in {"TAA", "TAG", "TGA"}]
    first = "A" * 30 + "ATG" + "".join(rng.choice(codons) for _ in range(49))
    middle = "".join(rng.choice(codons) for _ in range(30))
    last = "".join(rng.choice(codons) for _ in range(49)) + "TAA" + "C" * 30
    exons = ((100, 280), (400, 490), (600, 780))
    sequences = [first + middle + last, first + last]
    paths = [exons, (exons[0], exons[2])]
    targets, positions = [], []
    for i, (seq, blocks) in enumerate(zip(sequences, paths)):
        if strand == "-":
            blocks = tuple(sorted((1000 - b, 1000 - a) for a, b in blocks))
        reference = FusionReference("T%d" % (i + 1), "test", "test:1", "1", strand, blocks, seq, 30, len(seq) - 30)
        targets.append(IsoformTarget("G", "CTA", reference))
        mapping = [("1", p, strand) for a, b in blocks for p in range(a, b)]
        positions.append(mapping[::-1] if strand == "-" else mapping)
    return targets, positions


def reconstruct(tmp_path, reads, targets=None, **kwargs):
    tmp_path.mkdir(parents=True, exist_ok=True)
    targets = target_models()[0] if targets is None else targets
    path = write_bam(tmp_path / "reads.bam", reads)
    with pysam.AlignmentFile(path) as bam:
        return reconstruct_antigen_isoforms(bam, targets=targets, sample_id="sample", source="library",
                                           scratch_dir=tmp_path, **kwargs)


def estimates(tmp_path, result, weights):
    path = tmp_path / "quant.sf"
    with path.open("w") as out:
        out.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        for row, weight in zip(result["isoforms"], weights):
            out.write("%s\t%d\t%d\t%g\t%g\n" % (row["id"], len(row["sequence"]), len(row["sequence"]) - 50,
                                                      weight * 1000000, weight * 100))
    return path


@pytest.mark.parametrize("strand", ["+", "-"])
def test_two_isoform_mixture_reconstructs_exact_sequences_and_counts_once(tmp_path, strand):
    targets, paths = target_models(strand)
    reads = [read for i, n in enumerate((8, 2)) for j in range(n)
             for read in aligned("isoform%d-%d" % (i, j), targets[i].reference.sequence, paths[i])]
    reads += [read for j in range(3) for read in aligned("shared%d" % j, targets[0].reference.sequence[:100], paths[0][:100])]
    result = reconstruct(tmp_path, reads, targets)
    assert {r["sequence"] for r in result["isoforms"]} == {t.reference.sequence for t in targets}
    assert not result["partial_sequences"]
    by_id = {r["annotated_transcript_ids"][0]: r for r in result["isoforms"]}
    assert [by_id[t]["unique_fragments"] for t in ("T1", "T2")] == [8, 2]
    assert [by_id[t]["compatible_fragments"] for t in ("T1", "T2")] == [11, 5]
    assert result["support"]["target_fragments"] == 13
    assert sum(c["fragments"] for c in result["support"]["equivalence_classes"]) == 13
    for row in by_id.values():
        assert row["sequence_status"] == "whole_path_observed"
        assert row["coding"][0]["status"] == "complete_CDS"
        # Independent Biotite translation, including the observed start/stop.
        from biotite.sequence import CodonTable, NucleotideSequence
        expected_aa = str(
            NucleotideSequence(row["sequence"][30:-30]).translate(
                complete=True, codon_table=CodonTable.load(1)
            )
        ).split("*", 1)[0]
        assert row["coding"][0]["amino_acids"] == expected_aa
    quant = estimates(tmp_path, result, [0.8 if r["id"] == by_id["T1"]["id"] else 0.2 for r in result["isoforms"]])
    add_isoform_abundances(result, quant, provenance={"fixture": "known-mixture"})
    gene, = result["quantification"]["genes"]
    assert gene["dominant_isoform_id"] == by_id["T1"]["id"]
    assert gene["isoform_fractions"][by_id["T1"]["id"]] == pytest.approx(0.8)
    # A missing annotated competitor prevents a resolved call, even when the
    # available transcripts have distinguishing reads and unequal estimates.
    result["target_selection"] = dict(genes=["CTA"], unavailable_transcripts=[
        dict(gene_id="G", transcript_id="T3", reason="ambiguous reference bases")])
    add_isoform_abundances(result, quant, provenance={"fixture": "missing-competitor"})
    assert result["quantification"]["genes"][0]["dominant_isoform_id"] is None


def test_partial_reads_do_not_fill_reference_or_resolve_ambiguous_dominance(tmp_path):
    targets, paths = target_models()
    observed = targets[0].reference.sequence[:120]
    result = reconstruct(tmp_path, aligned("partial", observed, paths[0][:120]))
    partial, = result["partial_sequences"]
    assert partial["sequence"] == observed
    assert all(r["origin"] == "reference_model" and r["sequence_status"] == "partially_covered_reference"
               for r in result["isoforms"])
    quant = estimates(tmp_path, result, [0.99, 0.01])
    add_isoform_abundances(result, quant, provenance={"fixture": "ambiguous"})
    gene, = result["quantification"]["genes"]
    assert gene["dominant_isoform_id"] is None
    assert len(gene["groups"]) == 1
    assert gene["groups"][0]["fraction"] == 1


def test_observed_sequence_allele_keeps_exact_bases_and_original_quality_metadata(tmp_path):
    targets, paths = target_models()
    original = targets[0].reference.sequence
    mutant = original[:75] + ("A" if original[75] != "A" else "T") + original[76:]
    reads = aligned("reference", original, paths[0]) + aligned("allele", mutant, paths[0])
    reads[-1].query_qualities = None
    reads[-1].set_tag("CB", "cell")
    reads[-1].set_tag("UB", "umi")
    result = reconstruct(tmp_path, reads)
    novel, = [r for r in result["isoforms"] if r["origin"] == "observed_assembly"]
    assert novel["sequence"] == mutant
    assert novel["whole_path_segments"] == [["a", "allele", 0]]
    assert novel["unique_fragments"] == 1
    witness, = [w for w in result["support"]["witnesses"] if w["fragment"][1] == "allele"]
    assert witness["records"][0]["base_qualities_available"] is False
    assert witness["records"][0]["tags"]["CB"] == "cell"


def test_discovery_limit_never_caps_support_and_prevents_dominance_claim(tmp_path):
    targets, paths = target_models()
    reads = [r for i in range(20) for r in aligned("r%02d" % i, targets[0].reference.sequence, paths[0])]
    result = reconstruct(tmp_path, reads, max_discovery_reads=1)
    assert result["discovery"]["truncated"]
    row, = [r for r in result["isoforms"] if "T1" in r["annotated_transcript_ids"]]
    assert row["unique_fragments"] == 20
    assert result["support"]["target_fragments"] == 20
    add_isoform_abundances(result, estimates(tmp_path, result, [0.5, 0.5]), provenance={"fixture": "limited"})
    assert result["quantification"]["genes"][0]["dominant_isoform_id"] is None


def test_paralog_secondary_alignments_and_read_groups_preserve_ambiguity(tmp_path):
    targets, paths = target_models()
    target = targets[0]
    paralog = IsoformTarget("P", "PARALOG", replace(target.reference, transcript_id="P1", contig="2"))
    other_path = [("2", p, s) for _, p, s in paths[0]]
    reads = aligned("same", target.reference.sequence, paths[0])
    reads += aligned("same", target.reference.sequence, other_path, flag=256)
    reads += aligned("same", target.reference.sequence, paths[0], group="b")
    result = reconstruct(tmp_path, reads, [target, paralog])
    assert result["support"]["target_fragments"] == 2
    first = next(w for w in result["support"]["witnesses"] if w["fragment"][0] == "a")
    assert len(first["compatible_isoforms"]) == 2
    assert len(first["records"]) == 2
    add_isoform_abundances(result, estimates(tmp_path, result, [0.8, 0.2]), provenance={"fixture": "paralog"})
    assert all(g["dominant_isoform_id"] is None for g in result["quantification"]["genes"])


def test_mates_and_repeated_payloads_do_not_inflate_fragments(tmp_path):
    targets, paths = target_models()
    seq = targets[0].reference.sequence
    reads = aligned("pair", seq[:210], paths[0][:210], flag=65)
    reads += aligned("pair", seq[-210:], paths[0][-210:], flag=129)
    result = reconstruct(tmp_path, reads + reads)
    assert result["input"]["records"] == 4 and result["input"]["unique_records"] == 2
    assert result["support"]["target_fragments"] == 1
    row = next(r for r in result["isoforms"] if "T1" in r["annotated_transcript_ids"])
    assert row["unique_fragments"] == 1


def test_unreported_competing_alignment_prevents_unique_attribution(tmp_path):
    targets, paths = target_models()
    reads = aligned("multi", targets[0].reference.sequence, paths[0])
    reads[0].set_tag("NH", 2)
    result = reconstruct(tmp_path, reads)
    assert all(r["unique_fragments"] == 0 for r in result["isoforms"])
    assert result["support"]["witnesses"][0]["competing_placement_outside_targets"]
    add_isoform_abundances(result, estimates(tmp_path, result, [0.9, 0.1]), provenance={"fixture": "NH"})
    assert result["quantification"]["genes"][0]["dominant_isoform_id"] is None


def test_identical_proteins_sum_transcript_estimates_once(tmp_path):
    targets, paths = target_models()
    original = targets[0]
    r = original.reference
    shorter = IsoformTarget("G", "CTA", replace(r, transcript_id="T3", sequence=r.sequence[15:],
        exons=((115, 280), *r.exons[1:]), cds_start=15, cds_end=r.cds_end - 15))
    reads = aligned("full", r.sequence, paths[0]) + aligned("short", r.sequence[15:], paths[0][15:])
    result = reconstruct(tmp_path, reads, [original, shorter])
    add_isoform_abundances(result, estimates(tmp_path, result, [0.8, 0.2]), provenance={"fixture": "UTR"})
    protein, = result["quantification"]["proteins"]
    assert protein["tpm"] == 1000000
    assert protein["estimated_fragments"] == 100
    assert len(protein["isoform_ids"]) == 2
    observed, = result["protein_groups"]
    assert observed["compatible_fragments"] == 2


def test_complete_cds_does_not_require_observed_utrs(tmp_path):
    targets, paths = target_models()
    r = targets[0].reference
    result = reconstruct(tmp_path, aligned("cds", r.sequence[30:-30], paths[0][30:-30]), [targets[0]])
    model, = result["isoforms"]
    assert model["whole_path_segments"] == []
    coding, = model["coding"]
    assert coding["all_bases_observed"] and coding["whole_cds_segments"] == [["a", "cds", 0]]
    write_isoform_fastas(result, tmp_path / "rna.fa", tmp_path / "protein.fa")
    assert coding["amino_acids"] in (tmp_path / "protein.fa").read_text()


def test_uncovered_reference_cds_is_not_exported_as_observed_protein(tmp_path):
    targets, paths = target_models()
    r = targets[0].reference
    result = reconstruct(tmp_path, aligned("utr", r.sequence[:20], paths[0][:20]), [targets[0]])
    write_isoform_fastas(result, tmp_path / "rna.fa", tmp_path / "protein.fa")
    assert (tmp_path / "protein.fa").read_text() == ""
    add_isoform_abundances(result, estimates(tmp_path, result, [1.0]), provenance={"fixture": "UTR-only"})
    protein, = result["quantification"]["proteins"]
    assert protein["observed_coding_tpm"] == 0
    assert protein["uncovered_reference_coding_tpm"] == 1000000


def test_start_loss_and_missing_cds_never_acquire_an_invented_start(tmp_path):
    targets, paths = target_models()
    r = targets[0].reference
    lost = r.sequence[:30] + "CCC" + r.sequence[33:]
    result = reconstruct(tmp_path, aligned("lost", lost, paths[0]), [targets[0]])
    novel, = [r for r in result["isoforms"] if r["origin"] == "observed_assembly"]
    assert all(c["status"] == "partial_CDS" for c in novel["coding"])
    unknown = IsoformTarget("G", "CTA", replace(r, cds_start=None, cds_end=None))
    assert unknown.coding_status == "no_complete_annotated_CDS"
    result = reconstruct(tmp_path, aligned("no-cds", r.sequence, paths[0]), [unknown])
    assert result["protein_groups"] == [] and all(not row["coding"] for row in result["isoforms"])


def test_novel_splice_path_preserves_observed_coding_sequence(tmp_path):
    targets, paths = target_models()
    # A newly observed internal splice removes 30 coding bases without using
    # any reference fill or introducing a nominated variant.
    r = targets[0].reference
    seq = r.sequence[:210] + r.sequence[240:]
    positions = paths[0][:210] + paths[0][240:]
    result = reconstruct(tmp_path, aligned("novel-splice", seq, positions), [targets[0]])
    novel, = [row for row in result["isoforms"] if row["origin"] == "observed_assembly"]
    assert novel["sequence"] == seq and novel["reaches_annotated_transcript_ends"]
    from biotite.sequence import CodonTable, NucleotideSequence
    expected_aa = str(
        NucleotideSequence(seq[30:-30]).translate(
            complete=True, codon_table=CodonTable.load(1)
        )
    ).split("*", 1)[0]
    assert novel["coding"][0]["amino_acids"] == expected_aa


@pytest.mark.parametrize("bad", ["nan", "-1", "inf"])
def test_invalid_abundance_does_not_mutate_result(tmp_path, bad):
    targets, paths = target_models()
    result = reconstruct(tmp_path, aligned("r", targets[0].reference.sequence, paths[0]))
    quant = estimates(tmp_path, result, [0.8, 0.2])
    quant.write_text(quant.read_text().replace("800000", bad))
    with pytest.raises(ValueError, match="Invalid Salmon estimate"):
        add_isoform_abundances(result, quant, provenance={"fixture": "bad"})
    assert result["quantification"] is None


def test_background_export_replaces_exact_target_models_and_keeps_competitors(tmp_path):
    targets, paths = target_models()
    result = reconstruct(tmp_path, aligned("r", targets[0].reference.sequence, paths[0]))
    source = tmp_path / "all.fa"
    source.write_text("".join(">%s|gencode\n%s\n" % (t.reference.transcript_id, t.reference.sequence) for t in targets)
                      + ">unrelated\nACGT\n")
    output = tmp_path / "augmented.fa"
    _augmented_transcriptome(result, source, output)
    with pysam.FastxFile(output) as fasta:
        records = {r.name: r.sequence for r in fasta}
    assert records.pop("unrelated") == "ACGT"
    assert records == {r["id"]: r["sequence"] for r in result["isoforms"]}
    source.write_text(source.read_text().replace(targets[0].reference.sequence, "ACGT"))
    with pytest.raises(ValueError, match="differs"):
        _augmented_transcriptome(result, source, output)


def reference_fixture(tmp_path):
    targets, paths = target_models()
    bases = list("N" * 20000)
    for t, mapping in zip(targets, paths):
        for base, (_, p, _) in zip(t.reference.sequence, mapping):
            bases[p] = base
    sequence = "".join(bases)
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\n" + sequence + "\n>chr2\n" + "N" * 20000 + "\n")
    gtf = tmp_path / "reference.gtf"
    with gtf.open("w") as out:
        def feature(kind, start, end, attrs):
            out.write('chr1\ttest\t%s\t%d\t%d\t.\t+\t.\t%s\n' % (kind, start, end, attrs))
        base = 'gene_id "G"; gene_name "CTA"; gene_biotype "protein_coding";'
        feature("gene", 101, 780, base)
        for target in targets:
            attrs = base + ' transcript_id "%s"; transcript_biotype "protein_coding";' % target.reference.transcript_id
            feature("transcript", 101, 780, attrs)
            for i, (a, b) in enumerate(target.reference.exons):
                feature("exon", a + 1, b, attrs + ' exon_number "%d"; exon_id "%s%d";' % (i + 1, target.reference.transcript_id, i))
                lo, hi = max(a, 130), min(b, 747)
                feature("CDS", lo + 1, hi, attrs)
            feature("start_codon", 131, 133, attrs)
            feature("stop_codon", 748, 750, attrs)
    header = HEADER.to_dict()
    header["SQ"] = [dict(SN="chr1", LN=20000, M5=md5(sequence.encode()).hexdigest()),
                    dict(SN="chr2", LN=20000)]
    bam = write_bam(tmp_path / "input.bam", aligned("read", targets[0].reference.sequence, paths[0]),
                    pysam.AlignmentHeader.from_dict(header))
    return fasta, gtf, bam


def test_pyensembl_adapter_and_cli_use_same_genome_dna_and_exon_coordinates(tmp_path):
    fasta, gtf, bam_path = reference_fixture(tmp_path)
    with gdc_genome(genome_fasta=fasta, gtf=gtf, annotation_version="test", cache_directory=tmp_path / "cache") as genome:
        genome.index()
        targets, missing = isoform_targets_from_genome(genome, ["CTA"], contig_names=["chr1", "chr2"])
        assert not missing and len(targets) == 2
        assert targets[0].reference.sequence == target_models()[0][0].reference.sequence
        assert targets[0].reference.cds_start == 30
        with pysam.AlignmentFile(bam_path) as bam:
            evidence = validate_alignment_reference(bam, genome, contigs=["1"])
            assert evidence["checked_sequence_contigs"] == ["chr1"]
            with pytest.raises(ValueError, match="dictionary"):
                validate_alignment_reference(bam, genome, profile="GRCh38.d1.vd1")
    output = tmp_path / "output"
    run(["isoforms", "reconstruct", "--bam", str(bam_path), "--gene", "CTA", "--sample-id", "sample",
         "--genome-fasta", str(fasta), "--gtf", str(gtf), "--annotation-version", "test",
         "--alignment-reference", "custom", "--reference-cache", str(tmp_path / "cli-cache"), "--output-dir", str(output)])
    result = json.loads((output / "isoforms.json").read_text())
    assert len(result["isoforms"]) == 2
    assert result["reference"]["files"]["gtf"]["sha256"]
    assert (output / "proteins.fa").is_file()


@pytest.mark.parametrize("bam_name,fasta_name", [
    ("1", "chr1"), ("KI270728.1", "chr16_KI270728v1_random"),
])
def test_aliases_reach_transcript_sequence_extraction_and_cli(tmp_path, bam_name, fasta_name):
    fasta, gtf, original = reference_fixture(tmp_path)
    fasta.write_text(fasta.read_text().replace(">chr1\n", ">%s\n" % fasta_name))
    gtf.write_text(gtf.read_text().replace("chr1\t", bam_name + "\t"))
    bam_path = tmp_path / "renamed.bam"
    with pysam.AlignmentFile(original) as source:
        header = source.header.to_dict()
        header["SQ"][0]["SN"] = bam_name
        with pysam.AlignmentFile(bam_path, "wb", header=header) as destination:
            for read in source:
                destination.write(read)
    output = tmp_path / "aliased-output"
    run(["isoforms", "reconstruct", "--bam", str(bam_path), "--gene", "CTA", "--sample-id", "sample",
         "--genome-fasta", str(fasta), "--gtf", str(gtf), "--annotation-version", "test",
         "--alignment-reference", "custom", "--reference-cache", str(tmp_path / "alias-cache"),
         "--output-dir", str(output)])
    result = json.loads((output / "isoforms.json").read_text())
    assert result["support"]["target_fragments"] == 1
    assert {target["reference"]["contig"] for target in result["targets"]} == {bam_name}
    assert {row["sequence"] for row in result["isoforms"]} == {
        target.reference.sequence for target in target_models()[0]}
    assert result["reference"]["checked_sequence_contigs"] == [bam_name]


def test_gdc_factory_remains_a_normal_pyensembl_transcript_provider(tmp_path):
    fasta, gtf, _ = reference_fixture(tmp_path)
    cdna = tmp_path / "transcripts.fa"
    cdna.write_text("".join(">%s\n%s\n" % (t.reference.transcript_id, t.reference.sequence)
                             for t in target_models()[0]))
    with gdc_genome(genome_fasta=fasta, gtf=gtf, annotation_version="test", transcript_fasta=cdna,
                    cache_directory=tmp_path / "cache") as genome:
        genome.index()
        assert isinstance(genome, Genome)
        transcript = genome.transcript_by_id("T1")
        assert transcript.sequence == target_models()[0][0].reference.sequence
        assert transcript.coding_sequence == transcript.sequence[30:-30]


def test_ensembl_separate_transcript_versions_match_versioned_fasta_ids(tmp_path):
    fasta, gtf, _ = reference_fixture(tmp_path)
    gtf.write_text(gtf.read_text().replace('transcript_biotype "protein_coding";',
                                         'transcript_biotype "protein_coding"; transcript_version "2";'))
    with gdc_genome(genome_fasta=fasta, gtf=gtf, annotation_version="test", cache_directory=tmp_path / "cache") as genome:
        genome.index()
        targets, unavailable = isoform_targets_from_genome(genome, ["CTA"], contig_names=["chr1", "chr2"])
    assert not unavailable
    assert {t.reference.transcript_id for t in targets} == {"T1.2", "T2.2"}


def test_identical_annotations_share_cache_but_changed_contents_never_reuse_old_models(tmp_path):
    fasta, gtf, _ = reference_fixture(tmp_path)
    kwargs = dict(genome_fasta=fasta, gtf=gtf, annotation_version="test", cache_directory=tmp_path / "cache")
    with gdc_genome(**kwargs) as first:
        first.index()
        first_cache = first.cache_directory_path
        assert first.gene_by_id("G").name == "CTA"
    with gdc_genome(**kwargs) as same:
        assert same.cache_directory_path == first_cache
    gtf.write_text(gtf.read_text().replace('gene_name "CTA"', 'gene_name "CHANGED"'))
    with gdc_genome(**kwargs) as changed:
        changed.index()
        assert changed.cache_directory_path != first_cache
        assert changed.gene_by_id("G").name == "CHANGED"


def test_reference_checksum_mismatch_is_rejected_even_when_lengths_match(tmp_path):
    fasta, gtf, bam_path = reference_fixture(tmp_path)
    with pysam.AlignmentFile(bam_path) as source:
        header = source.header.to_dict()
    header["SQ"][0]["M5"] = "0" * 32
    wrong = tmp_path / "wrong.bam"
    with pysam.AlignmentFile(wrong, "wb", header=header):
        pass
    with gdc_genome(genome_fasta=fasta, gtf=gtf, annotation_version="test", cache_directory=tmp_path / "cache") as genome:
        with pysam.AlignmentFile(wrong) as bam, pytest.raises(ValueError, match="checksum mismatch"):
            validate_alignment_reference(bam, genome, contigs=["chr1"])


def test_multiple_declared_samples_are_not_pooled(tmp_path):
    header = HEADER.to_dict()
    header["RG"] = [dict(ID="a", SM="sample-A"), dict(ID="b", SM="sample-B")]
    path = tmp_path / "mixed.bam"
    with pysam.AlignmentFile(path, "wb", header=header):
        pass
    with pysam.AlignmentFile(path) as bam, pytest.raises(ValueError, match="multiple samples"):
        reconstruct_antigen_isoforms(bam, targets=target_models()[0], sample_id="pool", source="mixed")


def test_unresolved_partial_allele_blocks_dominance(tmp_path):
    targets, paths = target_models()
    r = targets[0].reference
    altered = r.sequence[:75] + ("A" if r.sequence[75] != "A" else "T") + r.sequence[76:120]
    reads = aligned("complete", r.sequence, paths[0]) + aligned("new-partial", altered, paths[0][:120])
    result = reconstruct(tmp_path, reads)
    assert any(not row["compatible_models"] for row in result["partial_sequences"])
    add_isoform_abundances(result, estimates(tmp_path, result, [0.9, 0.1]), provenance={"fixture": "partial-allele"})
    assert result["quantification"]["genes"][0]["dominant_isoform_id"] is None


def test_published_gdc_dictionary_keeps_human_and_viral_contigs():
    manifest = gdc_reference_dictionary()
    assert manifest["source_md5"] == "f64be73587a7f376c0d8353f1636dca7"
    assert len(manifest["contigs"]) == 2779
    assert next(r for r in manifest["contigs"] if r["name"] == "chr1")["length"] == 248956422
    assert {"chrEBV", "HPV16", "HPV18"}.issubset({row["name"] for row in manifest["contigs"]})


def test_isoform_fastas_include_provenance_skip_unobserved_and_compact_zero_coverage(tmp_path):
    targets, paths = target_models()
    # Observe only T1; T2 stays unobserved.
    result = reconstruct(tmp_path, aligned("only-t1", targets[0].reference.sequence, paths[0]), targets)
    by_tx = {row["annotated_transcript_ids"][0]: row for row in result["isoforms"]}
    assert by_tx["T1"]["sequence_status"] == "whole_path_observed"
    assert len(by_tx["T1"]["coverage"]) == len(by_tx["T1"]["sequence"])
    assert by_tx["T2"]["sequence_status"] == "not_observed"
    assert by_tx["T2"]["coverage"] == []

    tx_fa, prot_fa = tmp_path / "transcripts.fa", tmp_path / "proteins.fa"
    write_isoform_fastas(result, tx_fa, prot_fa)
    tx_lines = [line for line in tx_fa.read_text().splitlines() if line.startswith(">")]
    assert len(tx_lines) == 1
    assert "genes=CTA" in tx_lines[0] and "transcripts=T1" in tx_lines[0]
    assert "status=whole_path_observed" in tx_lines[0] and "supporting_fragments=1" in tx_lines[0]

    prot_lines = [line for line in prot_fa.read_text().splitlines() if line.startswith(">")]
    assert len(prot_lines) == 1
    assert "genes=CTA" in prot_lines[0] and "transcripts=T1" in prot_lines[0]
    assert "supporting_fragments=1" in prot_lines[0] and "whole_cds_reads=1" in prot_lines[0]

    # Filtering by min_supporting_fragments or min_protein_length excludes low-support/short proteins.
    write_isoform_fastas(result, tx_fa, prot_fa, min_supporting_fragments=2)
    assert prot_fa.read_text() == ""
    write_isoform_fastas(result, tx_fa, prot_fa, include_unobserved=True)
    assert sum(line.startswith(">") for line in tx_fa.read_text().splitlines()) == 2


def test_isoforms_assembly_mismatch_annotation_inference_and_sample_warning(tmp_path, caplog):
    from isovar.antigen_targets import _check_assembly_contig_lengths
    from isovar import gtf_annotation_identity

    # GRCh38 chr1 length must conflict with --assembly GRCh37 (and vice versa).
    grch38_bam = tmp_path / "grch38.bam"
    header = {"HD": {"VN": "1.0"}, "SQ": [{"SN": "chr1", "LN": 248956422}]}
    with pysam.AlignmentFile(grch38_bam, "wb", header=header):
        pass
    with pysam.AlignmentFile(grch38_bam) as bam:
        _check_assembly_contig_lengths(bam, "GRCh38")
        with pytest.raises(ValueError, match="matches GRCh38.*--assembly GRCh37"):
            _check_assembly_contig_lengths(bam, "GRCh37")

    ensembl_gtf = tmp_path / "ensembl.gtf"
    ensembl_gtf.write_text("#!genome-build GRCh38.p14\n#!genebuild-version 115\n")
    assert gtf_annotation_identity(ensembl_gtf, version=115) == ("Ensembl", 115)
    gencode_gtf = tmp_path / "gencode.gtf"
    gencode_gtf.write_text("##description: evidence-based annotation of the human genome (GRCh38), version 47 (Ensembl 113)\n##provider: GENCODE\n")
    assert gtf_annotation_identity(gencode_gtf) == ("GENCODE", "47")

    fasta, gtf, bam_path = reference_fixture(tmp_path)
    sm_bam = tmp_path / "with_sm.bam"
    with pysam.AlignmentFile(bam_path) as source:
        sm_header = source.header.to_dict()
        sm_header["RG"] = [dict(ID="a", SM="declared-sample")]
        with pysam.AlignmentFile(sm_bam, "wb", header=sm_header) as destination:
            for item in source:
                destination.write(item)
    output = tmp_path / "sample-warn"
    with caplog.at_level("WARNING", logger="isovar"):
        run(["isoforms", "reconstruct", "--bam", str(sm_bam), "--gene", "CTA",
             "--sample-id", "different-sample", "--genome-fasta", str(fasta), "--gtf", str(gtf),
             "--annotation-version", "test", "--alignment-reference", "custom",
             "--reference-cache", str(tmp_path / "cache-warn"), "--output-dir", str(output)])
    assert any("differs from BAM @RG SM" in entry.getMessage() for entry in caplog.records)

    # The CLI can use one unambiguous sample and the release from the GTF.
    gtf.write_text("##provider: GENCODE\n##description: human genome, version 47 (Ensembl 113)\n"
                   + gtf.read_text())
    inferred = tmp_path / "inferred"
    run(["isoforms", "reconstruct", "--bam", str(sm_bam), "--gene", "CTA",
         "--genome-fasta", str(fasta), "--gtf", str(gtf), "--alignment-reference", "custom",
         "--reference-cache", str(tmp_path / "cache-infer"), "--output-dir", str(inferred)])
    result = json.loads((inferred / "isoforms.json").read_text())
    assert result["sample_id"] == "declared-sample"
    assert result["reference"]["annotation"]["name"] == "GENCODE"
    assert str(result["reference"]["annotation"]["version"]) == "47"


def _mutate_base(seq: str, idx: int) -> str:
    alt = "A" if seq[idx] != "A" else "C"
    return seq[:idx] + alt + seq[idx + 1 :]


def _noisy_read(name, seq, positions, *, sub_positions=(), del_pos=None, flag=0, group="a"):
    s = list(seq)
    p = list(positions)
    for idx in sub_positions:
        s[idx] = "A" if s[idx] != "A" else "C"
    if del_pos is not None:
        del s[del_pos]
        del p[del_pos]
    reads = aligned(name, "".join(s), p, flag=flag, group=group)
    if del_pos is not None:
        for r in reads:
            r.cigarstring = r.cigarstring.replace("1N", "1D")
    return reads


@pytest.mark.parametrize("strand", ["+", "-"])
def test_error_tolerant_polishes_noisy_long_reads_while_preserving_phased_alleles(tmp_path, strand):
    """#1049: error-tolerant mode polishes random ONT/PacBio errors while keeping phased alleles distinct."""
    targets, paths = target_models(strand)
    t1_seq, t2_seq = targets[0].reference.sequence, targets[1].reference.sequence
    t1_pos, t2_pos = paths[0], paths[1]

    # Genuine phased 2-SNP mutant haplotype on T1 (coding positions 60 and 200, well away from random errors)
    hap2_seq = _mutate_base(_mutate_base(t1_seq, 60), 200)
    assert hap2_seq != t1_seq

    reads = []
    # 8 noisy T1 reads (each with 3 random substitutions + 1-bp intra-exon sequencing deletion)
    for i in range(8):
        subs = (15 + i * 7, 90 + i * 9, 250 + i * 11)
        reads.extend(_noisy_read(f"t1_noisy_{i}", t1_seq, t1_pos, sub_positions=subs, del_pos=130 + i * 5))
    # 4 noisy reads of phased 2-SNP mutant T1 haplotype
    for i in range(4):
        subs = (20 + i * 8, 105 + i * 7, 300 + i * 9)
        reads.extend(_noisy_read(f"hap2_noisy_{i}", hap2_seq, t1_pos, sub_positions=subs))
    # 4 noisy T2 (exon-skipping) reads
    for i in range(4):
        subs = (25 + i * 9, 140 + i * 8)
        reads.extend(_noisy_read(f"t2_noisy_{i}", t2_seq, t2_pos, sub_positions=subs, del_pos=80 + i * 4))

    # Default exact mode leaves noisy reads as 16 distinct error hypotheses (T1/T2 unobserved)
    exact_res = reconstruct(tmp_path / "exact", reads, targets)
    assert len(exact_res["isoforms"]) > 3

    # Consensus mode polishes random errors cleanly into T1, phased hap2, and T2
    et_res = reconstruct(
        tmp_path / "tolerant",
        reads,
        targets,
        discovery_partition="gene" if strand == "-" else "panel",
        max_error_rate=0.05,
        min_allele_support=2,
        min_allele_fraction=0.20,
    )
    assert "error_tolerant_consensus_reconstruction" in et_res["limitations"]
    assert et_res["support"]["target_fragments"] == 16
    assert et_res["support"]["unassigned_target_fragments"] == 0
    assert {r["sequence"] for r in et_res["isoforms"]} == {t1_seq, hap2_seq, t2_seq}
    by_seq = {r["sequence"]: r for r in et_res["isoforms"]}
    assert by_seq[t1_seq]["unique_fragments"] == 8
    assert by_seq[hap2_seq]["unique_fragments"] == 4
    assert by_seq[t2_seq]["unique_fragments"] == 4
    assert by_seq[t1_seq]["error_tolerant_compatible_fragments"] == 8
    assert by_seq[t1_seq]["exact_compatible_fragments"] == 0
    assert by_seq[hap2_seq]["origin"] == "observed_assembly"
    assert by_seq[hap2_seq]["coding"][0]["status"] == "complete_CDS"


def test_error_tolerant_preserves_paralog_and_shared_exon_ambiguity(tmp_path):
    """#1049: competing paralogs and shared exons stay ambiguous; incompatible splice chains never match."""
    targets, paths = target_models("+")
    t1, t2 = targets
    paralog = IsoformTarget("P", "PARALOG", replace(t1.reference, transcript_id="P1", contig="2"))
    paralog_path = [("2", p, s) for _, p, s in paths[0]]

    # 1. Noisy read with equal-edit secondary placement on paralog -> must stay ambiguous (unique=0)
    paralog_reads = _noisy_read("ambig_paralog", t1.reference.sequence, paths[0], sub_positions=(45, 110))
    paralog_reads += _noisy_read(
        "ambig_paralog", t1.reference.sequence, paralog_path, sub_positions=(45, 110), flag=256
    )
    # 2. Noisy read covering only shared exon 1 (0..120) -> compatible with T1, T2 (and not P1 since on chr1)
    shared_reads = _noisy_read("shared_exon1", t1.reference.sequence[:120], paths[0][:120], sub_positions=(50,))
    # 3. Noisy T2 exon-skipping read -> must match T2 ONLY, never T1 despite low edit rate
    t2_reads = _noisy_read("t2_skip", t2.reference.sequence, paths[1], sub_positions=(35, 145))

    res = reconstruct(
        tmp_path,
        paralog_reads + shared_reads + t2_reads,
        [t1, t2, paralog],
        max_error_rate=0.05,
    )
    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"] if r["annotated_transcript_ids"]}
    assert by_tx["T2"]["unique_fragments"] == 1
    assert by_tx["T1"]["unique_fragments"] == 0
    assert by_tx["P1"]["unique_fragments"] == 0
    w_by_name = {w["fragment"][1]: w for w in res["support"]["witnesses"]}
    assert set(w_by_name["ambig_paralog"]["compatible_isoforms"]) == {by_tx["T1"]["id"], by_tx["P1"]["id"]}
    assert set(w_by_name["shared_exon1"]["compatible_isoforms"]) == {by_tx["T1"]["id"], by_tx["T2"]["id"]}
    assert w_by_name["t2_skip"]["compatible_isoforms"] == [by_tx["T2"]["id"]]


def test_quantify_long_read_isoforms_em_mixture_and_cli(tmp_path):
    """#1049: EM resolves shared-exon long-read mixtures accurately, preserves safeguards, and works via CLI."""
    from isovar import quantify_long_read_isoforms

    targets, paths = target_models("+")
    t1_seq, t2_seq = targets[0].reference.sequence, targets[1].reference.sequence
    # 80/20 mixture: 16 unique noisy T1 reads, 4 unique noisy T2 reads, plus 10 noisy shared-exon1 reads
    reads = []
    for i in range(16):
        reads.extend(_noisy_read(f"t1_{i}", t1_seq, paths[0], sub_positions=(10 + i * 9, 190 + i * 11)))
    for i in range(4):
        reads.extend(_noisy_read(f"t2_{i}", t2_seq, paths[1], sub_positions=(22 + i * 9, 150 + i * 7)))
    for i in range(10):
        reads.extend(_noisy_read(f"sh_{i}", t1_seq[:120], paths[0][:120], sub_positions=(10 + i * 10,)))

    res = reconstruct(tmp_path / "rec", reads, targets, max_error_rate=0.05)
    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"]}
    t1_id, t2_id = by_tx["T1"]["id"], by_tx["T2"]["id"]

    # 1. Within-panel EM scope (no total_library_fragments)
    quantify_long_read_isoforms(res)
    q = res["quantification"]
    assert q["method"] == "long_read_em"
    assert q["em_converged"] is True
    assert q["normalization_scope"] == "reconstructed_panel_only"
    assert q["assigned_full_transcript_fragments"] == 30
    assert q["estimates"][t1_id]["estimated_fragments"] == pytest.approx(24.0, abs=0.2)
    assert q["estimates"][t2_id]["estimated_fragments"] == pytest.approx(6.0, abs=0.2)
    assert q["estimates"][t1_id]["panel_fraction"] == pytest.approx(0.80, abs=0.01)
    assert q["estimates"][t2_id]["panel_fraction"] == pytest.approx(0.20, abs=0.01)
    gene, = q["genes"]
    assert gene["dominant_isoform_id"] == t1_id
    assert gene["isoform_fractions"][t1_id] == pytest.approx(0.80, abs=0.01)
    assert sum(p["peptide_tpm"] for p in q["proteins"]) == pytest.approx(1_000_000.0, rel=1e-4)
    assert "protein_synthesis_rate" in q["interpretation"]

    # 2. Whole-library denominator scope (explicit total_library_fragments=100_000)
    quantify_long_read_isoforms(res, total_library_fragments=100_000)
    q_lib = res["quantification"]
    assert q_lib["normalization_scope"] == "declared_library_fragments"
    assert q_lib["estimates"][t1_id]["transcript_tpm"] == pytest.approx(240.0, abs=2.0)
    assert q_lib["estimates"][t2_id]["transcript_tpm"] == pytest.approx(60.0, abs=2.0)

    # 3. Indistinguishable / shared-only reads must never assert a dominant isoform
    ambig_res = reconstruct(tmp_path / "ambig", reads[-10:], targets, max_error_rate=0.05)
    quantify_long_read_isoforms(ambig_res)
    assert ambig_res["quantification"]["genes"][0]["dominant_isoform_id"] is None
    assert ambig_res["quantification"]["genes"][0]["dominance"] == "unresolved"

    # 4. CLI quantify-long-reads writes isoforms.json and long_read_quant.tsv
    in_json = tmp_path / "input_isoforms.json"
    in_json.write_text(json.dumps(res))
    cli_out = tmp_path / "lr_quant_out"
    run([
        "isoforms", "quantify-long-reads",
        "--input", str(in_json),
        "--output-dir", str(cli_out),
        "--total-library-fragments", "100000",
    ])
    assert (cli_out / "isoforms.json").is_file()
    tsv_text = (cli_out / "long_read_quant.tsv").read_text()
    assert "transcript_tpm" in tsv_text and "declared_library_fragments" in tsv_text
    assert t1_id in tsv_text and t2_id in tsv_text


def test_error_tolerant_keeps_novel_splice_singleton_and_rejects_intron_retention(tmp_path):
    """#1049: singleton novel splice isoforms stay preserved, while intron-retention reads never match spliced models."""
    targets, paths = target_models("+")
    t1 = targets[0].reference
    # Genuine singleton novel internal splice removing 30 coding bases (not matching T1 or T2)
    novel_seq = t1.sequence[:210] + t1.sequence[240:]
    novel_pos = paths[0][:210] + paths[0][240:]
    novel_reads = aligned("novel_singleton", novel_seq, novel_pos)

    # Intron-retention read running straight from exon 1 (100..280) into intron 1 (280..350)
    intron_seq = t1.sequence[:180] + "A" * 70
    intron_pos = list(paths[0][:180]) + [("1", p, "+") for p in range(280, 350)]
    intron_reads = aligned("intron_ret", intron_seq, intron_pos)

    res = reconstruct(
        tmp_path,
        novel_reads + intron_reads,
        targets,
        max_error_rate=0.05,
    )
    novel_rows = [r for r in res["isoforms"] if r["origin"] == "observed_assembly"]
    assert len(novel_rows) == 1
    assert novel_rows[0]["sequence"] == novel_seq
    assert novel_rows[0]["unique_fragments"] == 1

    # Intron-retention read must NOT be attributed as compatible OR supporting for spliced T1/T2
    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"] if r["annotated_transcript_ids"]}
    assert by_tx["T1"]["compatible_fragments"] == 0
    assert by_tx["T1"]["supporting_fragments"] == 0
    assert by_tx["T2"]["compatible_fragments"] == 0
    assert by_tx["T2"]["supporting_fragments"] == 0


def test_cli_isoforms_error_tolerant_and_library_cpm_quantify_long_reads(tmp_path):
    """#1049: end-to-end CLI reconstruct --error-tolerant --library-cpm feeds quantify-long-reads."""
    fasta, gtf, _ = reference_fixture(tmp_path)
    targets, paths = target_models("+")
    t1_seq, t2_seq = targets[0].reference.sequence, targets[1].reference.sequence
    reads = []
    for i in range(6):
        reads.extend(_noisy_read(f"t1_{i}", t1_seq, paths[0], sub_positions=(20 + i * 9, 200 + i * 7)))
    for i in range(2):
        reads.extend(_noisy_read(f"t2_{i}", t2_seq, paths[1], sub_positions=(30 + i * 11,)))
    with pysam.AlignmentFile(tmp_path / "input.bam") as ref_bam:
        header = ref_bam.header
    noisy_bam = write_bam(tmp_path / "noisy.bam", reads, header)

    rec_dir = tmp_path / "et_cli_out"
    run([
        "isoforms", "reconstruct",
        "--bam", str(noisy_bam),
        "--gene", "CTA",
        "--sample-id", "sample",
        "--genome-fasta", str(fasta),
        "--gtf", str(gtf),
        "--annotation-version", "test",
        "--alignment-reference", "custom",
        "--reference-cache", str(tmp_path / "cli-et-cache"),
        "--max-error-rate", "0.05",
        "--library-cpm",
        "--output-dir", str(rec_dir),
    ])
    rec_json = json.loads((rec_dir / "isoforms.json").read_text())
    assert rec_json["library_counts"]["aligned_fragments"] == 8
    assert rec_json["support"]["unassigned_target_fragments"] == 0

    quant_dir = tmp_path / "et_quant_out"
    run([
        "isoforms", "quantify-long-reads",
        "--input", str(rec_dir / "isoforms.json"),
        "--output-dir", str(quant_dir),
    ])
    quant_json = json.loads((quant_dir / "isoforms.json").read_text())
    q = quant_json["quantification"]
    # Embedded library_counts automatically sets whole-library scope
    assert q["normalization_scope"] == "declared_library_fragments"
    assert q["denominator_fragments"] == 8
    by_tx = {r["annotated_transcript_ids"][0]: r for r in quant_json["isoforms"]}
    assert q["estimates"][by_tx["T1"]["id"]]["transcript_tpm"] == pytest.approx(750_000.0, rel=1e-4)
    assert q["estimates"][by_tx["T2"]["id"]]["transcript_tpm"] == pytest.approx(250_000.0, rel=1e-4)

    # Genuine 2-read shared SNP is preserved as observed_assembly (unlike depth-2 single-read errors)
    snp_seq = _mutate_base(t2_seq, 70)
    snp_reads = aligned("snp_a", snp_seq, paths[1]) + aligned("snp_b", snp_seq, paths[1])
    snp_res = reconstruct(tmp_path / "shared_snp", snp_reads, targets, max_error_rate=0.05)
    observed_snps = [r for r in snp_res["isoforms"] if r["origin"] == "observed_assembly"]
    assert len(observed_snps) == 1
    assert observed_snps[0]["sequence"] == snp_seq
    assert observed_snps[0]["unique_fragments"] == 2


def test_quantify_long_read_isoforms_rejects_mismatched_sample_counts_1057(tmp_path):
    """#1057: Reject mismatched sample_id on typed and embedded library_counts without mutating result."""
    from isovar import VariantLibraryCounts, quantify_long_read_isoforms

    counts_b = VariantLibraryCounts(
        sample_id="B",
        source="example",
        read_groups_json="[]",
        count_policy_json="{}",
        reads=100,
        fragments=100,
        aligned_fragments=100,
    )
    counts_a = VariantLibraryCounts(
        sample_id="A",
        source="example",
        read_groups_json="[]",
        count_policy_json="{}",
        reads=100,
        fragments=100,
        aligned_fragments=None,  # tests effective_aligned_fragments fallback (#1060)
    )
    base_result = dict(
        schema="isovar.antigen_isoforms.v1",
        sample_id="A",
        isoforms=[dict(id="a", sequence="X", gene_ids=[], coding=[])],
        support=dict(equivalence_classes=[dict(isoform_ids=["a"], fragments=5)]),
    )

    # Control: no denominator -> within-panel 1,000,000 TPM
    res_ctrl = deepcopy(base_result)
    q_ctrl = quantify_long_read_isoforms(res_ctrl)["quantification"]
    assert q_ctrl["denominator_source"] is None
    assert q_ctrl["normalization_scope"] == "reconstructed_panel_only"
    assert q_ctrl["estimates"]["a"]["transcript_tpm"] == pytest.approx(1_000_000.0)

    # Matching typed library_counts (using effective_aligned_fragments fallback) succeeds
    res_ok = deepcopy(base_result)
    q_ok = quantify_long_read_isoforms(res_ok, library_counts=counts_a)["quantification"]
    assert q_ok["normalization_scope"] == "declared_library_fragments"
    assert q_ok["denominator_fragments"] == 100
    assert q_ok["estimates"]["a"]["transcript_tpm"] == pytest.approx(50_000.0)

    # Matching embedded library_counts succeeds
    res_emb_ok = deepcopy(base_result)
    res_emb_ok["library_counts"] = counts_a.to_dict()
    q_emb_ok = quantify_long_read_isoforms(res_emb_ok)["quantification"]
    assert q_emb_ok["estimates"]["a"]["transcript_tpm"] == pytest.approx(50_000.0)

    # Mismatched typed library_counts raises ValueError and leaves result unchanged
    res_bad_typed = deepcopy(base_result)
    before = deepcopy(res_bad_typed)
    with pytest.raises(ValueError, match="disagrees with result sample_id"):
        quantify_long_read_isoforms(res_bad_typed, library_counts=counts_b)
    assert res_bad_typed == before

    # Mismatched embedded library_counts raises ValueError and leaves result unchanged (Python & CLI)
    res_bad_emb = deepcopy(base_result)
    res_bad_emb["library_counts"] = counts_b.to_dict()
    before_emb = deepcopy(res_bad_emb)
    with pytest.raises(ValueError, match="disagrees with result sample_id"):
        quantify_long_read_isoforms(res_bad_emb)
    assert res_bad_emb == before_emb

    bad_json = tmp_path / "mismatched.json"
    bad_json.write_text(json.dumps(res_bad_emb))
    with pytest.raises(SystemExit):
        run(["isoforms", "quantify-long-reads", "--input", str(bad_json), "--output-dir", str(tmp_path / "cli_bad")])
    assert not (tmp_path / "cli_bad").exists()


def test_quantify_long_read_isoforms_rejects_impossible_denominator_1058():
    """#1058: Declared whole-library total below assigned fragments is rejected; equality is valid."""
    from isovar import VariantLibraryCounts, quantify_long_read_isoforms

    row = dict(id="a", sequence="X", gene_ids=[], coding=[], origin="local")
    base = dict(
        schema="isovar.antigen_isoforms.v1",
        sample_id="S1",
        isoforms=[row],
        support=dict(equivalence_classes=[dict(isoform_ids=["a"], fragments=5)]),
    )

    # Total = 2 (< 5 assigned): rejected, result left unchanged
    res_too_small = deepcopy(base)
    before = deepcopy(res_too_small)
    with pytest.raises(ValueError, match="smaller than assigned fragment count"):
        quantify_long_read_isoforms(res_too_small, total_library_fragments=2)
    assert res_too_small == before

    # Same via embedded library_counts with aligned_fragments=2
    small_counts = VariantLibraryCounts(
        sample_id="S1",
        source="example",
        read_groups_json="[]",
        count_policy_json="{}",
        reads=2,
        fragments=2,
        aligned_fragments=2,
    )
    res_emb_small = deepcopy(base)
    res_emb_small["library_counts"] = small_counts.to_dict()
    before_emb = deepcopy(res_emb_small)
    with pytest.raises(ValueError, match="smaller than assigned fragment count"):
        quantify_long_read_isoforms(res_emb_small)
    assert res_emb_small == before_emb

    # Equality (5 == 5) is valid -> 1,000,000 TPM
    res_eq = deepcopy(base)
    q_eq = quantify_long_read_isoforms(res_eq, total_library_fragments=5)["quantification"]
    assert q_eq["normalization_scope"] == "declared_library_fragments"
    assert q_eq["estimates"]["a"]["transcript_tpm"] == pytest.approx(1_000_000.0)

    # Larger total (10 > 5) is valid -> 500,000 TPM
    res_gt = deepcopy(base)
    q_gt = quantify_long_read_isoforms(res_gt, total_library_fragments=10)["quantification"]
    assert q_gt["estimates"]["a"]["transcript_tpm"] == pytest.approx(500_000.0)

    # Outside-target fragments are excluded from panel TPM, and unconverged EM never claims dominance (#1060)
    res_mix = dict(
        schema="isovar.antigen_isoforms.v1",
        sample_id="S1",
        isoforms=[
            dict(id="a", sequence="AAA", gene_ids=["G"], coding=[], unique_fragments=10),
            dict(id="b", sequence="CCC", gene_ids=["G"], coding=[], unique_fragments=2),
        ],
        partial_sequences=[],
        discovery={"truncated": False},
        support=dict(
            equivalence_classes=[
                dict(isoform_ids=["a"], outside_targets=False, fragments=10),
                dict(isoform_ids=["b"], outside_targets=False, fragments=2),
                dict(isoform_ids=["a", "b"], outside_targets=False, fragments=8),
                dict(isoform_ids=["a"], outside_targets=True, fragments=50),
            ]
        ),
    )
    q_unconv = quantify_long_read_isoforms(res_mix, max_iterations=1)["quantification"]
    assert q_unconv["assigned_full_transcript_fragments"] == 20
    assert q_unconv["outside_target_fragments"] == 50
    assert q_unconv["em_converged"] is False
    assert q_unconv["genes"][0]["dominant_isoform_id"] is None


def test_write_isoform_fastas_rejects_aliased_destinations_1059(tmp_path):
    """#1059: Reject aliased transcript/protein destinations without truncating existing contents."""
    import os

    result = {
        "isoforms": [dict(id="one", origin="local", sequence="ACGT", coding=[])],
        "partial_sequences": [],
    }
    tx_file = tmp_path / "a.fa"
    prot_file = tmp_path / "b.fa"

    # Distinct destinations succeed even when protein export is empty
    write_isoform_fastas(result, tx_file, prot_file)
    original_content = tx_file.read_text()
    assert original_content.startswith(">one ")
    assert prot_file.read_text() == ""

    # Same path rejected without modifying existing file
    with pytest.raises(ValueError, match="distinct files"):
        write_isoform_fastas(result, tx_file, tx_file)
    assert tx_file.read_text() == original_content

    # Symlink alias rejected without modifying existing file
    symlink = tmp_path / "alias.fa"
    symlink.symlink_to(tx_file)
    with pytest.raises(ValueError, match="distinct files"):
        write_isoform_fastas(result, tx_file, symlink)
    assert tx_file.read_text() == original_content

    # Hardlink alias rejected without modifying existing file
    hardlink = tmp_path / "hardlink.fa"
    os.link(tx_file, hardlink)
    with pytest.raises(ValueError, match="distinct files"):
        write_isoform_fastas(result, tx_file, hardlink)
    assert tx_file.read_text() == original_content


def test_long_read_consensus_audit_regressions_1060(tmp_path):
    """#1060: Zero-depth gap separation, clonal small deletion retention, partial-phasing ties, chimeras, empty quals."""
    from isovar import assemble_consensus_rna_paths, consensus_path_match
    from isovar.rna_observation import RnaObservation

    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]

    # 1. Disjoint unspliced read piles on the same (contig, strand) never fuse across zero-depth gap
    disjoint_reads = []
    for i in range(3):
        disjoint_reads.extend(aligned(f"e1_{i}", t1_seq[:80], t1_pos[:80]))
        disjoint_reads.extend(aligned(f"e3_{i}", t1_seq[-80:], t1_pos[-80:]))
    res_disjoint = reconstruct(tmp_path / "disjoint", disjoint_reads, targets, max_error_rate=0.05)
    # Neither full-length novel phantom fusion nor bridged 160-bp partial should exist
    assert all(len(p["sequence"]) == 80 for p in res_disjoint["partial_sequences"])
    assert not any(r["origin"] == "observed_assembly" for r in res_disjoint["isoforms"])

    # 2. Clonal 15-bp intra-exon coding deletion (< min_intron_gap=20) is preserved, never erased into WT
    del_seq = t1_seq[:100] + t1_seq[115:]
    del_pos = t1_pos[:100] + t1_pos[115:]
    del_reads = [r for i in range(6) for r in aligned(f"egfr_del_{i}", del_seq, del_pos)]
    for r in del_reads:
        r.cigarstring = r.cigarstring.replace("15N", "15D")
    res_del = reconstruct(tmp_path / "clonal_del", del_reads, targets, max_error_rate=0.05)
    novel_del = [r for r in res_del["isoforms"] if r["origin"] == "observed_assembly"]
    assert len(novel_del) == 1
    assert novel_del[0]["sequence"] == del_seq
    assert novel_del[0]["unique_fragments"] == 6

    def _obs(name, seq, positions, qualities=()):
        return RnaObservation(
            key=f"{name}+",
            identity=("a", name, 0),
            records=(name,),
            sequence=seq,
            positions=tuple(positions),
            breaks=(),
            reverse_complement=False,
            query_interval=(0, len(seq)),
            missing_qualities=not qualities,
            secondary=False,
            qualities=qualities,
        )

    # 3. Partial haplotype phasing with tied fragment counts and None entries + empty qualities=() never crashes
    pos_all = [("1", p, "+") for p in range(100, 140)]
    base_seq = "G" * 40
    obs_partial = []
    # Two segregating sites (pos 105 and pos 135) with non-spanning reads + uninformative middle read
    for i in range(3):
        obs_partial.append(_obs(f"la{i}", base_seq[:20], pos_all[:20]))
        s_a = base_seq[:5] + "A" + base_seq[6:20]
        obs_partial.append(_obs(f"lb{i}", s_a, pos_all[:20]))
        obs_partial.append(_obs(f"ra{i}", base_seq[15:], pos_all[15:]))
        s_c = base_seq[15:35] + "C" + base_seq[36:]
        obs_partial.append(_obs(f"rb{i}", s_c, pos_all[15:]))
    # Middle read covering neither segregating site -> sig=(None, None) ties all partial haplotypes
    obs_partial.append(_obs("mid", base_seq[10:25], pos_all[10:25]))
    polished_paths, _ = assemble_consensus_rna_paths(obs_partial)
    assert polished_paths

    # 4. Chimeric/inverted reads preserve segment order and strand orientation instead of scrambling
    chim_pos = tuple([("2", 10, "+"), ("2", 11, "+"), ("1", 51, "-"), ("1", 50, "-")])
    chim_obs = [_obs(f"c{i}", "ACGT", chim_pos) for i in range(3)]
    chim_paths, _ = assemble_consensus_rna_paths(chim_obs)
    assert chim_paths == [("ACGT", chim_pos)]

    # 5. Mismatched junction insertion is properly penalized in consensus_path_match
    e1_p = [("1", p, "+") for p in range(100, 200)]
    e2_p = [("1", p, "+") for p in range(500, 600)]
    cand_seq = "G" * 100 + "A" * 15 + "T" * 100
    cand_pos = tuple(e1_p + [None] * 15 + e2_p)
    bad_q_seq = "G" * 100 + "C" * 14 + "T" * 100
    bad_q_pos = tuple(e1_p + [None] * 14 + e2_p)
    assert consensus_path_match(cand_seq, cand_pos, bad_q_seq, bad_q_pos, max_error_rate=0.05) is None

    # 6. Complex indel (deletion + insertion at same site) preserved without fabricating a WT+ins chimera
    pos_cx = [("1", p, "+") for p in range(200, 220)]
    cx_del_ins_seq = "A" * 8 + "TT" + "A" * 9  # delete pos 208..210, insert TT after pos 207
    cx_del_ins_pos = tuple(pos_cx[:8] + [None, None] + pos_cx[11:])
    cx_obs = [_obs(f"cx{i}", cx_del_ins_seq, cx_del_ins_pos) for i in range(4)]
    cx_paths, _ = assemble_consensus_rna_paths(cx_obs)
    assert cx_paths == [(cx_del_ins_seq, cx_del_ins_pos)]


@pytest.mark.parametrize("reverse", [False, True])
def test_gtf_annotation_provider_is_independent_of_comment_order(tmp_path, reverse):
    import gzip
    from isovar import gtf_annotation_identity

    gtf = tmp_path / "models.gtf.gz"
    lines = ["#!genome-build GRCh38.p14", "##description: GENCODE version 50 (Ensembl 116)"]
    with gzip.open(gtf, "wt") as handle:
        handle.write("# comment\n" * 35 + "\n".join(reversed(lines) if reverse else lines) + "\n")
    assert gtf_annotation_identity(gtf) == ("GENCODE", "50")


def test_ambiguous_gtf_metadata_never_acquires_an_invented_provider(tmp_path, caplog):
    from isovar import gtf_annotation_identity

    gtf = tmp_path / "custom.gtf"
    for header in ["# source: local-lab", "#!genome-build GRCh38.p14",
                   "##provider: GENCODE\n##provider: Ensembl"]:
        gtf.write_text(header + "\n")
        assert gtf_annotation_identity(gtf, version=3) == ("unknown", 3)
        assert "--annotation-name" in caplog.text
        assert gtf_annotation_identity(gtf, name="custom", version=3) == ("custom", 3)
        with pytest.raises(ValueError, match="--annotation-version"):
            gtf_annotation_identity(gtf)


@pytest.mark.parametrize("description", [
    "GENCODE version 47 or version 48",
    "derived from Ensembl version 113",
    "GENCODE version 47\n##description: GENCODE version 48",
])
def test_gtf_annotation_release_must_be_unambiguous(tmp_path, description):
    from isovar import gtf_annotation_identity

    gtf = tmp_path / "ambiguous.gtf"
    gtf.write_text(f"##provider: GENCODE\n##description: {description}\n")
    with pytest.raises(ValueError, match="--annotation-version"):
        gtf_annotation_identity(gtf)
    assert gtf_annotation_identity(gtf, version=47) == ("GENCODE", 47)


def test_mouse_gencode_release_is_distinct_from_ensembl_release(tmp_path):
    from isovar import gtf_annotation_identity

    gtf = tmp_path / "mouse.gtf"
    gtf.write_text("##description: evidence-based annotation of the mouse genome (GRCm39), "
                   "version M36 (Ensembl 113)\n##provider: GENCODE\n")
    assert gtf_annotation_identity(gtf) == ("GENCODE", "M36")
