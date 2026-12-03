"""Declared library reference contexts and persistent index reuse across cohort tasks (#650)."""

from dataclasses import asdict

import pysam
import pytest

from isovar import UnresolvedContigError, reconstruct_antigen_isoforms, reconstruct_viral_sequences
from isovar.antigen_reference import IsoformTarget
from isovar.cli.commands import run as run_cli
from isovar.cohort import run_cohort
from isovar.contig_resolution import canonical_reference_name, resolve_declared_reference_context
from isovar.fusion import FusionReference
from isovar.read_collector import ReadCollector
from isovar.rna_library import prepare_rna_library
from isovar.sv_rna_audit import file_sha256, read_json, write_json

from .test_antigen_isoforms import reference_fixture
from .test_sv_rna import write_bam


def _segment(header, name, contig, start, cigar, sequence, *, mapq=60, flag=0):
    seg = pysam.AlignedSegment(header)
    seg.query_name = name
    seg.reference_id = header.get_tid(contig)
    seg.reference_start = start
    seg.cigarstring = cigar
    seg.flag = flag
    seg.query_sequence = sequence
    seg.query_qualities = [30] * len(sequence)
    seg.mapping_quality = mapq
    seg.set_tag("RG", "a")
    return seg


def _combined_human_viral_fixture(tmp_path, *, human_bam_contig="chr1", human_fasta_contig=None,
                                  assembly="GRCh38", include_chrm=False):
    """Build one combined human/viral BAM, FASTA and matching isoform target."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    human_fasta_contig = human_fasta_contig or human_bam_contig
    exon1 = "ATG" + "GCT" * 18 + "G"
    exon2 = "GA" + "AAG" * 18 + "TAA"
    transcript_seq = exon1 + exon2
    viral_seq = "ACGT" * 20 + "TGCA" * 15
    human_dna = ["N"] * 500
    for offset, base in enumerate(exon1):
        human_dna[100 + offset] = base
    for offset, base in enumerate(exon2):
        human_dna[250 + offset] = base
    viral_dna = ["A"] * 100 + list(viral_seq) + ["T"] * 100

    sq = [
        {"SN": human_bam_contig, "LN": len(human_dna)},
        {"SN": "HPV16", "LN": len(viral_dna)},
    ]
    if include_chrm:
        sq.append({"SN": "chrM", "LN": 200})
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": sq, "RG": [{"ID": "a", "SM": "sample"}]})

    intron_len = 250 - (100 + len(exon1))
    spliced_cigar = f"{len(exon1)}M{intron_len}N{len(exon2)}M"
    reads = [
        _segment(header, "human_good", human_bam_contig, 100, spliced_cigar, transcript_seq, mapq=60),
        _segment(header, "human_low", human_bam_contig, 100, spliced_cigar, transcript_seq, mapq=0),
        _segment(header, "viral_good", "HPV16", 100, f"{len(viral_seq)}M", viral_seq, mapq=60),
        _segment(header, "viral_low", "HPV16", 100, f"{len(viral_seq)}M", viral_seq, mapq=0),
    ]

    bam_path = write_bam(tmp_path / "combined.bam", reads, header)
    fasta_lines = [
        f">{human_fasta_contig}\n{''.join(human_dna)}\n",
        f">HPV16\n{''.join(viral_dna)}\n",
    ]
    if include_chrm:
        fasta_lines.append(">chrM\n" + "A" * 200 + "\n")
    fasta_path = tmp_path / "combined.fa"
    fasta_path.write_text("".join(fasta_lines))

    target = IsoformTarget(
        gene_id="GENE1",
        gene_name="CTA1",
        reference=FusionReference(
            transcript_id="TX1",
            reference_name=assembly,
            annotation="test",
            contig=human_bam_contig,
            strand="+",
            exons=((100, 100 + len(exon1)), (250, 250 + len(exon2))),
            sequence=transcript_seq,
            cds_start=0,
            cds_end=len(transcript_seq),
        ),
    )
    targets_path = tmp_path / "targets.json"
    write_json(targets_path, [asdict(target)])
    return bam_path, fasta_path, targets_path, [target]


def _cohort_manifest(tmp_path, bam, fasta, targets_path, *, source_extra=None,
                     isoform_policy=None, viral_policy=None, viral_params=None):
    source = dict(
        sample_id="sample",
        source_id="combined_rna",
        library_id="SRR23456709",
        bam="bam",
        scope="Complete combined human/viral alignment",
        provenance={"accession": "SRR23456709"},
    )
    if source_extra:
        source.update(source_extra)
    vparams = dict(contigs=["HPV16"], reference_profile=None, reference_cache=str(tmp_path / "ref-cache"))
    if viral_params:
        vparams.update(viral_params)
    manifest = dict(
        schema="isovar.cohort_manifest.v1",
        samples=[dict(sample_id="sample")],
        files={
            key: dict(path=str(path), sha256=file_sha256(path))
            for key, path in [("bam", bam), ("fasta", fasta), ("targets", targets_path)]
        },
        sources=[source],
        isoforms=[dict(
            id="cta_panel",
            sample_id="sample",
            source_id="combined_rna",
            targets="targets",
            reference_identity={},
            read_collection=isoform_policy or {},
        )],
        viral=[dict(
            id="viral_panel",
            sample_id="sample",
            source_id="combined_rna",
            genome_fasta="fasta",
            read_collection=viral_policy or {},
            parameters=vparams,
        )],
    )
    path = tmp_path / "cohort.json"
    write_json(path, manifest)
    return path, manifest


def test_canonical_and_declared_reference_context_reconciliation():
    assert canonical_reference_name(None) is None
    assert canonical_reference_name("hg38") == "GRCh38"
    assert canonical_reference_name("hg19") == "GRCh37"
    assert canonical_reference_name("custom_ref") == "custom_ref"
    assert resolve_declared_reference_context(None, None) is None
    assert resolve_declared_reference_context("GRCh38", None) == "GRCh38"
    assert resolve_declared_reference_context("hg38", "GRCh38") == "GRCh38"
    assert resolve_declared_reference_context("hg19", "GRCh37") == "GRCh37"
    assert resolve_declared_reference_context(None, "GRCh37") == "GRCh37"
    with pytest.raises(ValueError, match="differs"):
        resolve_declared_reference_context("GRCh37", "GRCh38")
    with pytest.raises(ValueError, match="non-empty"):
        canonical_reference_name("   ")


@pytest.mark.parametrize("source_extra", [
    {"reference_name": "GRCh38"},
    {"provenance": {"accession": "SRR23456709", "assembly": "GRCh38"}},
    {"reference_name": "hg38", "provenance": {"accession": "SRR23456709", "assembly": "GRCh38"}},
])
def test_declared_source_reference_builds_one_index_for_cta_and_custom_viral(tmp_path, monkeypatch, source_extra):
    import isovar.rna_library as rna_library

    bam, fasta, targets_path, targets = _combined_human_viral_fixture(tmp_path, assembly="GRCh38")
    manifest_path, _ = _cohort_manifest(tmp_path, bam, fasta, targets_path, source_extra=source_extra)
    cache_dir = tmp_path / "persistent-cache"

    indexed = []
    original_index = rna_library._index_records

    def tracked_index(*args, **kwargs):
        indexed.append(args[0])
        return original_index(*args, **kwargs)

    monkeypatch.setattr(rna_library, "_index_records", tracked_index)

    out1 = tmp_path / "run1"
    run_cohort(manifest_path, out1, render=False, library_cache_dir=cache_dir)
    assert len(indexed) == 1
    assert len(list(cache_dir.rglob("records.sqlite"))) == 1

    isoform_result = read_json(out1 / "isoforms/cta_panel/result.json.gz")
    viral_result = read_json(out1 / "viral/viral_panel/result.json.gz")
    assert isoform_result["support"]["target_fragments"] == 2
    assert viral_result["support"]["target_fragments"] == 2
    assert viral_result["reference"]["assembly"] == "GRCh38"

    # Match standalone independent reconstructions bit-for-bit on original support.
    with pysam.AlignmentFile(bam) as reader:
        standalone_iso = reconstruct_antigen_isoforms(
            reader, targets=targets, sample_id="sample", source="combined_rna", scratch_dir=tmp_path)
        standalone_viral = reconstruct_viral_sequences(
            reader, genome_fasta=fasta, sample_id="sample", source="combined_rna",
            contigs=["HPV16"], reference_profile=None, reference_name="GRCh38",
            scratch_dir=tmp_path, reference_cache=tmp_path / "ref-cache-standalone")
    assert isoform_result["support"] == standalone_iso["support"]
    assert viral_result["support"] == standalone_viral["support"]

    # Second cohort run into a new output directory reuses the persistent cache with zero re-indexing.
    indexed.clear()
    out2 = tmp_path / "run2"
    run_cohort(manifest_path, out2, render=False, library_cache_dir=cache_dir)
    assert indexed == []
    assert len(list(cache_dir.rglob("records.sqlite"))) == 1
    assert read_json(out1 / "isoforms/cta_panel/receipt.json") == read_json(out2 / "isoforms/cta_panel/receipt.json")
    assert read_json(out1 / "viral/viral_panel/receipt.json") == read_json(out2 / "viral/viral_panel/receipt.json")


def test_undeclared_source_does_not_assume_grch38_and_separates_incompatible_policies(tmp_path, monkeypatch):
    import isovar.rna_library as rna_library

    bam, fasta, targets_path, _ = _combined_human_viral_fixture(tmp_path, assembly="GRCh38")
    manifest_path, _ = _cohort_manifest(tmp_path, bam, fasta, targets_path)
    cache_dir = tmp_path / "cache"

    prepared_refs = []
    original_prepare = rna_library.prepare_rna_library

    def tracked_prepare(*args, **kwargs):
        prepared_refs.append(kwargs.get("reference_name"))
        return original_prepare(*args, **kwargs)

    monkeypatch.setattr(rna_library, "prepare_rna_library", tracked_prepare)

    out = tmp_path / "out"
    run_cohort(manifest_path, out, render=False, library_cache_dir=cache_dir)
    assert prepared_refs == [None, "GRCh38"]
    assert len(list(cache_dir.rglob("records.sqlite"))) == 2
    assert read_json(out / "viral/viral_panel/result.json.gz")["reference"]["assembly"] == "custom"

    # Incompatible eligibility policies on a declared source also produce distinct indexes.
    manifest_diff_policy, _ = _cohort_manifest(
        tmp_path, bam, fasta, targets_path,
        source_extra={"reference_name": "GRCh38"},
        isoform_policy={"min_mapping_quality": 20},
        viral_policy={"min_mapping_quality": 0},
    )
    policy_cache = tmp_path / "policy-cache"
    out_policy = tmp_path / "out-policy"
    run_cohort(manifest_diff_policy, out_policy, render=False, library_cache_dir=policy_cache)
    assert len(list(policy_cache.rglob("records.sqlite"))) == 2
    assert read_json(out_policy / "isoforms/cta_panel/result.json.gz")["support"]["target_fragments"] == 1
    assert read_json(out_policy / "viral/viral_panel/result.json.gz")["support"]["target_fragments"] == 2


def test_conflicting_reference_contexts_are_rejected(tmp_path):
    bam, fasta, targets_path, targets = _combined_human_viral_fixture(tmp_path, assembly="GRCh38")

    # Source declares GRCh37 while isoform targets require GRCh38.
    manifest_path, _ = _cohort_manifest(
        tmp_path, bam, fasta, targets_path, source_extra={"reference_name": "GRCh37"})
    with pytest.raises(ValueError, match="differs"):
        run_cohort(manifest_path, tmp_path / "conflict-task", render=False)

    # Source declares conflicting reference_name vs provenance.assembly.
    manifest_conflict_source, _ = _cohort_manifest(
        tmp_path, bam, fasta, targets_path,
        source_extra={"reference_name": "GRCh37", "provenance": {"accession": "SRR", "assembly": "GRCh38"}})
    with pytest.raises(ValueError, match="differs"):
        run_cohort(manifest_conflict_source, tmp_path / "conflict-source", render=False)

    # Direct API: a reference_name=None index cannot silently satisfy a GRCh38/GRCh37 task.
    collector = ReadCollector.for_rna_paths()
    with prepare_rna_library(bam, tmp_path / "idx", read_collector=collector, reference_name=None).open() as lib:
        with pysam.AlignmentFile(bam) as reader:
            with pytest.raises(ValueError, match="reference context differs"):
                reconstruct_antigen_isoforms(
                    reader, targets=targets, sample_id="sample", source="combined_rna",
                    read_collector=collector, library_index=lib)


def test_grch37_accession_aliases_and_mitochondrial_rules_with_shared_cohort_index(tmp_path):
    """Combined GRCh37+viral alignment resolves GRCh37 GL000211.1 alias and keeps MT != chrM."""
    bam, fasta, targets_path, _ = _combined_human_viral_fixture(
        tmp_path,
        human_bam_contig="chrUn_gl000211",
        human_fasta_contig="GL000211.1",
        assembly="GRCh37",
        include_chrm=True,
    )
    # Without GRCh37 context, GL000211.1 is not a valid alias for chrUn_gl000211.
    with pysam.AlignmentFile(bam) as reader:
        with pytest.raises(UnresolvedContigError) as caught:
            reconstruct_viral_sequences(
                reader, genome_fasta=fasta, sample_id="sample", source="combined_rna",
                contigs=["HPV16"], reference_profile=None, reference_name=None,
                scratch_dir=tmp_path, reference_cache=tmp_path / "ref-no-asm")
    assert caught.value.resolution.status == "missing"
    assert caught.value.resolution.original_name == "chrUn_gl000211"

    # With declared GRCh37 context on the source, both CTA and custom viral share ONE index.
    manifest_path, _ = _cohort_manifest(
        tmp_path, bam, fasta, targets_path,
        source_extra={"reference_name": "GRCh37"},
    )
    cache_dir = tmp_path / "grch37-cache"
    out = tmp_path / "grch37-out"
    run_cohort(manifest_path, out, render=False, library_cache_dir=cache_dir)
    assert len(list(cache_dir.rglob("records.sqlite"))) == 1

    iso = read_json(out / "isoforms/cta_panel/result.json.gz")
    viral = read_json(out / "viral/viral_panel/result.json.gz")
    assert iso["support"]["target_fragments"] == 2
    assert viral["support"]["target_fragments"] == 2
    assert viral["reference"]["assembly"] == "GRCh37"
    resolutions = {row["bam_contig"]: row for row in viral["reference"]["alignment_contig_resolutions"]}
    assert resolutions["chrUn_gl000211"]["fasta_contig"] == "GL000211.1"
    assert resolutions["chrUn_gl000211"]["status"] == "alias"

    # The persisted GRCh37 library preserves GRCh37's MT vs chrM separation and GL000211.1 alias.
    prepared = prepare_rna_library(bam, cache_dir, read_collector=ReadCollector.for_rna_paths(), reference_name="GRCh37")
    with prepared.open() as lib:
        assert len(list(lib.templates([("GL000211.1", 100, 160)]))) == 2
        with pytest.raises(ValueError, match="absent"):
            list(lib.templates([("MT", 10, 50)]))


def test_cohort_cli_and_standalone_antigen_clis_share_persistent_library_cache(tmp_path):
    fasta, gtf, bam = reference_fixture(tmp_path)
    cache_dir = tmp_path / "shared-cli-cache"
    run_cli([
        "isoforms", "reconstruct",
        "--bam", str(bam), "--genome-fasta", str(fasta), "--gtf", str(gtf),
        "--gene", "CTA", "--annotation-version", "test", "--assembly", "GRCh38",
        "--alignment-reference", "custom", "--sample-id", "sample",
        "--reference-cache", str(tmp_path / "ref-cache"),
        "--library-cache", str(cache_dir),
        "--output-dir", str(tmp_path / "iso-out"),
    ])
    run_cli([
        "viral-rna",
        "--bam", str(bam), "--genome-fasta", str(fasta),
        "--contig", "chr1", "--alignment-reference", "custom", "--assembly", "GRCh38",
        "--sample-id", "sample",
        "--reference-cache", str(tmp_path / "ref-cache"),
        "--library-cache", str(cache_dir),
        "--output-dir", str(tmp_path / "viral-out"),
    ])
    assert len(list(cache_dir.rglob("records.sqlite"))) == 1
    assert read_json(tmp_path / "viral-out/viral.json")["reference"]["assembly"] == "GRCh38"

    # Cohort CLI --library-cache reuses the same persistent index directory.
    bam2, fasta2, targets_path, _ = _combined_human_viral_fixture(tmp_path / "cohort_cli", assembly="GRCh38")
    manifest_path, _ = _cohort_manifest(
        tmp_path / "cohort_cli", bam2, fasta2, targets_path, source_extra={"reference_name": "GRCh38"})
    cohort_cache = tmp_path / "cohort-cli-cache"
    run_cli([
        "cohort-report",
        "--manifest", str(manifest_path),
        "--output-dir", str(tmp_path / "cohort-out"),
        "--no-render",
        "--library-cache", str(cohort_cache),
    ])
    assert len(list(cohort_cache.rglob("records.sqlite"))) == 1


def test_path_only_read_policy_differences_reuse_single_index(tmp_path):
    """Tasks differing only in soft-clip/path settings share one eligibility index."""
    bam, fasta, targets_path, _ = _combined_human_viral_fixture(tmp_path, assembly="GRCh38")
    manifest_path, _ = _cohort_manifest(
        tmp_path, bam, fasta, targets_path,
        source_extra={"reference_name": "GRCh38"},
        isoform_policy={"use_soft_clipped_bases": True},
        viral_policy={"use_soft_clipped_bases": False},
    )
    cache_dir = tmp_path / "softclip-cache"
    out = tmp_path / "softclip-out"
    run_cohort(manifest_path, out, render=False, library_cache_dir=cache_dir)
    assert len(list(cache_dir.rglob("records.sqlite"))) == 1
    assert read_json(out / "isoforms/cta_panel/result.json.gz")["collection"]["use_soft_clipped_bases"] is True
    assert read_json(out / "viral/viral_panel/result.json.gz")["collection"]["use_soft_clipped_bases"] is False

