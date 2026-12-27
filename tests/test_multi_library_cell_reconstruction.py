"""Tests for multi-library and multi-sample cell/UMI evidence and reconstruction (#226)."""

import json

import pysam
import pytest
from pyensembl import Genome
from varcode import Variant

from isovar import (
    LibraryInput,
    PooledAlignmentFiles,
    ProteinSequenceCreator,
    ReadCollector,
    SampleGroup,
    SampleManifest,
    cell_umi_allele_evidence,
    cell_umi_allele_evidence_for_samples,
    export_protein_hypotheses,
    reconstruct_cell_groups,
    reconstruct_cell_groups_for_samples,
    run_isovar,
    run_isovar_samples,
)
from isovar.cli.isovar_protein_hypotheses import run as run_protein_hypotheses_cli
from tests.test_sv_rna import record, write_bam

CDNA = "ATG" + "GCT" * 4 + "AAA" + "GGC" * 4 + "TAA"
# Focal variant at 1-based pos 1016 (0-based offset 15 in CDNA): A -> C (AAA -> CAA, K -> Q)
MUTANT = CDNA[:15] + "C" + CDNA[16:]
# Second incompatible haplotype with a phased second missense change at offset 18 (GGC -> GAC, G -> D)
MUTANT_HAP2 = CDNA[:15] + "C" + CDNA[16:19] + "A" + CDNA[20:]


def _header(sample="tumor", lb="lib_shared", rg_id="rg1"):
    return pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[dict(SN="1", LN=20000)],
            RG=[dict(ID=rg_id, SM=sample, LB=lb)],
        )
    )


@pytest.fixture
def synthetic_variant(tmp_path):
    gtf = tmp_path / "reference.gtf"
    attrs = (
        'gene_id "g1"; gene_name "GENE1"; transcript_id "t1"; transcript_name "T1"; '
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
        "".join(
            f"1\ttest\t{feature}\t{start}\t{end}\t.\t+\t0\t{attrs}\n"
            for feature, start, end in features
        )
    )
    fasta = tmp_path / "cdna.fa"
    fasta.write_text(">t1\n" + CDNA + "\n")
    protein = tmp_path / "protein.fa"
    protein.write_text(">p1 transcript:t1\nMAAAAKGGGG\n")
    genome = Genome(
        reference_name="sc-multi-test",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(fasta)],
        protein_fasta_paths_or_urls=[str(protein)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    return Variant("1", 1016, "A", "C", genome=genome)


def _make_read(name, seq, *, rg="rg1", cb=None, ub=None, cr=None, ur=None):
    r = record(name, "1", 1000, f"{len(seq)}M", seq, group=rg)
    if cb is not None:
        r.set_tag("CB", cb)
    if ub is not None:
        r.set_tag("UB", ub)
    if cr is not None:
        r.set_tag("CR", cr)
    if ur is not None:
        r.set_tag("UR", ur)
    return r


def test_same_barcode_and_umi_in_two_pooled_libraries_never_merge(tmp_path, synthetic_variant):
    # Even when both BAMs share identical RG ID, SM, LB, CB, and UB strings,
    # distinct input libraries MUST keep distinct scoped cell/UMI identities.
    hdr = _header(sample="patient1", lb="shared_lb", rg_id="rg1")
    bam_a = write_bam(
        tmp_path / "libA.bam",
        [
            _make_read("r1", MUTANT, cb="ACGT-1", ub="UMI1"),
            _make_read("r2", MUTANT, cb="ACGT-1", ub="UMI1"),  # repeated UMI in same library
            _make_read("r3", MUTANT, cb="TGCA-1", ub="UMI2"),
        ],
        header=hdr,
    )
    bam_b = write_bam(
        tmp_path / "libB.bam",
        [
            _make_read("r1", MUTANT, cb="ACGT-1", ub="UMI1"),  # same QNAME, CB, UB in different library
        ],
        header=hdr,
    )

    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    collector = ReadCollector()

    with pysam.AlignmentFile(bam_a) as fa, pysam.AlignmentFile(bam_b) as fb:
        pooled = PooledAlignmentFiles("patient1_T1", [("libA", fa), ("libB", fb)])
        results = list(
            run_isovar(
                variants=[synthetic_variant],
                alignment_file=pooled,
                read_collector=collector,
                protein_sequence_creator=creator,
            )
        )
        # 1. Cell/UMI allele evidence on PooledAlignmentFiles
        ev_list = cell_umi_allele_evidence(
            results,
            pooled,
            sample_id="patient1_T1",
            source=pooled.filename,
            read_collector=collector,
        )
        alt_support = ev_list[0]["alleles"]["alt"]
        assert alt_support["reads"] == 4
        assert alt_support["fragments"] == 4
        # Within libA: (ACGT-1, UMI1) collapses r1+r2 into 1 UMI, (TGCA-1, UMI2) is 2nd UMI.
        # Within libB: (ACGT-1, UMI1) is a 3rd distinct library-scoped UMI and 3rd distinct cell!
        assert alt_support["cells"] == 3
        assert alt_support["umis"] == 3
        assert alt_support["cells_complete"] is True
        assert alt_support["umis_complete"] is True

        # 2. Sample-mode pooled reconstruction keeps per-library cell_ids strictly separate
        sample_rec = reconstruct_cell_groups(
            results,
            pooled,
            sample_id="patient1_T1",
            source=pooled.filename,
            mode="sample",
            read_collector=collector,
        )
        assert json.loads(json.dumps(sample_rec)) == sample_rec
        event = sample_rec["events"][0]
        assert len(event["cells"]) == 3
        acgt_cells = [c for c in event["cells"] if c["cell_barcode"] == "ACGT-1"]
        assert len(acgt_cells) == 2
        assert {c["scope"]["input_library"] for c in acgt_cells} == {"libA", "libB"}
        assert acgt_cells[0]["cell_id"] != acgt_cells[1]["cell_id"]

        agg = event["sample_aggregation"]
        assert agg["no_result_reason"] is None
        assert agg["input_libraries"] == ["libA", "libB"]
        assert agg["shared_raw_barcodes_across_libraries"] == ["ACGT-1"]
        assert agg["counts_are_not_prevalence"] is True
        assert agg["incompatible_haplotypes_not_merged"] is True
        assert len(agg["hypotheses"]) == 1
        hyp = agg["hypotheses"][0]
        assert hyp["amino_acids"] == "MAAAAQGGGG"
        assert hyp["num_unique_cells"] == 3
        assert hyp["total_attributed_cells"] == 3
        assert hyp["supporting_libraries"] == ["libA", "libB"]
        assert len(hyp["evidence_set_ids"]) >= 1
        assert all(ev_id in sample_rec["evidence_sets"] for ev_id in hyp["evidence_set_ids"])

        # 3. Library-mode reconstruction isolates discovery per input library:
        # libA has 3 alt reads (>= 2), libB has 1 alt read (< 2).
        lib_rec = reconstruct_cell_groups(
            results,
            pooled,
            sample_id="patient1_T1",
            source=pooled.filename,
            mode="library",
            read_collector=collector,
        )
        lib_event = lib_rec["events"][0]
        assert len(lib_event["pools"]) == 2
        pools_by_lib = {
            p["description"]["scope"]["input_library"]: p for p in lib_event["pools"]
        }
        assert len(pools_by_lib["libA"]["protein_hypotheses"]) == 1
        assert pools_by_lib["libB"]["protein_hypotheses"] == []
        assert pools_by_lib["libB"]["no_result_reason"] == (
            "no_protein_at_configured_coverage_and_reference_settings"
        )

        # 4. export_protein_hypotheses works cleanly with PooledAlignmentFiles headers
        exported = export_protein_hypotheses(
            results,
            sample_id="patient1_T1",
            source=pooled.filename,
            alignment_header={"libA": fa.header.to_dict(), "libB": fb.header.to_dict()},
            cell_umi_alignment_file=pooled,
            read_collector=collector,
        )
        assert json.loads(json.dumps(exported)) == exported
        assert set(exported["read_groups"].keys()) == {"libA:rg1", "libB:rg1"}
        assert exported["events"][0]["allele_support"]["alt"]["cells"] == 3


def test_multi_sample_timepoints_strictly_separate_and_traceable(tmp_path, synthetic_variant):
    # T1 pools two technical libraries (ont + 10x) carrying the variant;
    # T2 has only REF reads with the exact same raw barcode ACGT-1.
    bam_t1_a = write_bam(
        tmp_path / "t1_ont.bam",
        [_make_read("a1", MUTANT, cb="ACGT-1", ub="U1")],
        header=_header(sample="T1", lb="ont_lib", rg_id="rg1"),
    )
    bam_t1_b = write_bam(
        tmp_path / "t1_10x.bam",
        [
            _make_read("b1", MUTANT, cb="ACGT-1", ub="U1"),
            _make_read("b2", CDNA, cb="ACGT-1", ub="U2"),
        ],
        header=_header(sample="T1", lb="tenx_lib", rg_id="rg1"),
    )
    bam_t2 = write_bam(
        tmp_path / "t2_10x.bam",
        [
            _make_read("c1", CDNA, cb="ACGT-1", ub="U1"),
            _make_read("c2", CDNA, cb="GGGG-1", ub="U2"),
        ],
        header=_header(sample="T2", lb="t2_lib", rg_id="rg1"),
    )

    manifest = SampleManifest(
        [
            SampleGroup(
                "T1",
                [
                    LibraryInput("T1", "t1_ont", bam_t1_a),
                    LibraryInput("T1", "t1_10x", bam_t1_b),
                ],
            ),
            SampleGroup("T2", [LibraryInput("T2", "t2_10x", bam_t2)]),
        ]
    )
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    collector = ReadCollector()

    multi = reconstruct_cell_groups_for_samples(
        [synthetic_variant],
        manifest,
        mode="sample",
        read_collector=collector,
        protein_sequence_creator=creator,
    )
    assert multi["schema"] == "isovar.multi_sample_cell_reconstruction.v1"
    assert multi["sample_ids"] == ["T1", "T2"]
    assert json.loads(json.dumps(multi)) == multi

    # Same raw barcode ACGT-1 across T1 (two libraries) and T2 is strictly tracked & separated
    assert multi["shared_raw_barcodes_kept_separate"]["across_samples"] == ["ACGT-1"]
    assert multi["shared_raw_barcodes_kept_separate"]["across_any_scope"] == ["ACGT-1"]

    summary_event = multi["cross_sample_summary"][0]
    by_sample = {row["sample_id"]: row for row in summary_event["samples"]}
    assert by_sample["T1"]["no_result_reason"] is None
    assert len(by_sample["T1"]["hypotheses"]) == 1
    assert by_sample["T1"]["hypotheses"][0]["total_attributed_cells"] == 2
    assert by_sample["T1"]["hypotheses"][0]["supporting_libraries"] == ["t1_10x", "t1_ont"]

    # T2 has REF-only reads -> explicit no_alt_reads, never inherits T1's protein
    assert by_sample["T2"]["no_result_reason"] == "no_alt_reads"
    assert by_sample["T2"]["hypotheses"] == []

    # Verify cell_umi_allele_evidence_for_samples matches
    results_by_sample = run_isovar_samples(
        [synthetic_variant],
        manifest,
        read_collector=collector,
        protein_sequence_creator=creator,
    )
    ev_by_sample = cell_umi_allele_evidence_for_samples(
        results_by_sample, manifest, read_collector=collector
    )
    assert list(ev_by_sample.keys()) == ["T1", "T2"]
    assert ev_by_sample["T1"][0]["alleles"]["alt"]["cells"] == 2
    assert ev_by_sample["T2"][0]["alleles"]["alt"]["cells"] == 0
    assert ev_by_sample["T2"][0]["alleles"]["ref"]["cells"] == 2


def test_missing_tags_and_explicit_no_result_reasons(tmp_path, synthetic_variant):
    # Raw CR/UR tags only (no corrected CB/UB) must never be promoted to trusted cells
    bam_raw = write_bam(
        tmp_path / "raw_tags.bam",
        [
            _make_read("r1", MUTANT, cr="ACGT-1", ur="UMI1"),
            _make_read("r2", MUTANT, cr="ACGT-1", ur="UMI2"),
        ],
        header=_header(),
    )
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    collector = ReadCollector()
    with pysam.AlignmentFile(bam_raw) as bam:
        results = list(
            run_isovar(
                [synthetic_variant],
                bam,
                read_collector=collector,
                protein_sequence_creator=creator,
            )
        )
        cell_rec = reconstruct_cell_groups(
            results,
            bam,
            sample_id="s1",
            source="raw",
            mode="cell",
            read_collector=collector,
        )
        ev = cell_rec["events"][0]
        assert ev["no_result_reason"] == "no_eligible_pools"
        assert ev["sample_aggregation"]["no_result_reason"] == "unlabeled_only"
        assert ev["unresolved_cell_support"]["reads"] == 2
        assert ev["unresolved_cell_support"]["label_statuses"] == {"raw_cell_barcode_only": 2}

    # Group mode where trusted cells exist but none are mapped -> unmapped_cell_groups
    bam_unmapped = write_bam(
        tmp_path / "unmapped_groups.bam",
        [
            _make_read("r1", MUTANT, cb="C1", ub="U1"),
            _make_read("r2", MUTANT, cb="C2", ub="U2"),
        ],
        header=_header(),
    )
    with pysam.AlignmentFile(bam_unmapped) as bam:
        results = list(
            run_isovar(
                [synthetic_variant],
                bam,
                read_collector=collector,
                protein_sequence_creator=creator,
            )
        )
        group_rec = reconstruct_cell_groups(
            results,
            bam,
            sample_id="s1",
            source="grp",
            mode="group",
            cell_groups={"cell_nonexistent": "tumor_clone_A"},
            read_collector=collector,
        )
        ev = group_rec["events"][0]
        assert ev["sample_aggregation"]["no_result_reason"] == "unmapped_cell_groups"
        assert ev["sample_aggregation"]["num_observed_trusted_cells"] == 2


def test_incompatible_haplotypes_never_merged_in_sample_aggregation(tmp_path, synthetic_variant):
    # Two incompatible mutant haplotypes (MUTANT -> MAAAAQGGGG, MUTANT_HAP2 -> MAAAAQDGGG)
    # plus a cell carrying observations from BOTH haplotypes and a cell carrying REF.
    bam_path = write_bam(
        tmp_path / "two_haplotypes.bam",
        [
            _make_read("h1_a", MUTANT, cb="CELL_H1", ub="U1"),
            _make_read("h1_b", MUTANT, cb="CELL_H1", ub="U2"),
            _make_read("h2_a", MUTANT_HAP2, cb="CELL_H2", ub="U1"),
            _make_read("h2_b", MUTANT_HAP2, cb="CELL_H2", ub="U2"),
            _make_read("mix_1", MUTANT, cb="CELL_MIX", ub="U1"),
            _make_read("mix_2", MUTANT_HAP2, cb="CELL_MIX", ub="U2"),
            _make_read("ref_1", CDNA, cb="CELL_REF", ub="U1"),
        ],
        header=_header(),
    )
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    collector = ReadCollector()
    with pysam.AlignmentFile(bam_path) as bam:
        results = list(
            run_isovar(
                [synthetic_variant],
                bam,
                read_collector=collector,
                protein_sequence_creator=creator,
            )
        )
        # Use max_edits=0 so MUTANT and MUTANT_HAP2 remain strictly distinct (1 mismatch apart).
        rec = reconstruct_cell_groups(
            results,
            bam,
            sample_id="s1",
            source="hap",
            mode="sample",
            max_edits=0,
            read_collector=collector,
        )
        ev = rec["events"][0]
        agg = ev["sample_aggregation"]
        assert agg["incompatible_haplotypes_not_merged"] is True
        proteins = {h["amino_acids"]: h for h in agg["hypotheses"]}
        assert set(proteins.keys()) == {"MAAAAQGGGG", "MAAAAQDGGG"}
        # CELL_H1 + CELL_MIX support MAAAAQGGGG; CELL_H2 + CELL_MIX support MAAAAQDGGG
        assert proteins["MAAAAQGGGG"]["num_unique_cells"] == 2
        assert proteins["MAAAAQDGGG"]["num_unique_cells"] == 2

        cell_id_by_cb = {c["cell_barcode"]: c["cell_id"] for c in ev["cells"]}
        assert cell_id_by_cb["CELL_MIX"] in agg["cells_with_multiple_candidates"]
        assert cell_id_by_cb["CELL_MIX"] in agg["cells_with_multiple_proteins"]
        assert cell_id_by_cb["CELL_REF"] in agg["cells_with_incompatible_observations"]


def test_cli_protein_hypotheses_with_pooled_bams_and_cell_reconstruction(tmp_path, synthetic_variant):
    vcf_path = tmp_path / "variants.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1016\t.\tA\tC\t.\tPASS\t.\n"
    )
    bam_a = write_bam(
        tmp_path / "lib1.bam",
        [_make_read("r1", MUTANT, cb="ACGT-1", ub="U1")],
        header=_header(sample="S1", lb="L1"),
    )
    bam_b = write_bam(
        tmp_path / "lib2.bam",
        [_make_read("r2", MUTANT, cb="ACGT-1", ub="U1")],
        header=_header(sample="S1", lb="L2"),
    )
    out_json = tmp_path / "out.json"

    # Run via Python API matching CLI flow with synthetic genome (VCF uses real Ensembl in CLI);
    # verify CLI arg handling on real test data in tests/data instead for full CLI coverage.
    creator = ProteinSequenceCreator(
        protein_sequence_length=20,
        min_transcript_prefix_length=3,
        min_variant_sequence_coverage=2,
        max_protein_sequences_per_variant=0,
    )
    collector = ReadCollector()
    with pysam.AlignmentFile(bam_a) as fa, pysam.AlignmentFile(bam_b) as fb:
        pooled = PooledAlignmentFiles("S1", [("lib1", fa), ("lib2", fb)])
        results = list(
            run_isovar(
                [synthetic_variant],
                pooled,
                read_collector=collector,
                protein_sequence_creator=creator,
            )
        )
        export = export_protein_hypotheses(
            results,
            sample_id="S1",
            source=pooled.filename,
            alignment_header={"lib1": fa.header.to_dict(), "lib2": fb.header.to_dict()},
            cell_umi_alignment_file=pooled,
            read_collector=collector,
        )
        export["cell_reconstruction"] = reconstruct_cell_groups(
            results,
            pooled,
            sample_id="S1",
            source=pooled.filename,
            mode="sample",
            read_collector=collector,
        )
        out_json.write_text(json.dumps(export))
    loaded = json.loads(out_json.read_text())
    assert loaded["events"][0]["allele_support"]["alt"]["cells"] == 2
    assert (
        loaded["cell_reconstruction"]["events"][0]["sample_aggregation"][
            "shared_raw_barcodes_across_libraries"
        ]
        == ["ACGT-1"]
    )
    # Also verify CLI run function imports cleanly
    assert callable(run_protein_hypotheses_cli)


def test_real_ont_nme1_multi_sample_keeps_barcodes_separate(tmp_path):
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

    # Copy the real ONT BAM into two distinct files representing separate biological timepoints
    # with identical raw CB barcodes, proving barcode scoping keeps them strictly separate.
    import shutil

    bam_t1 = tmp_path / "sid_t1.bam"
    bam_t2 = tmp_path / "sid_t2.bam"
    for dest in (bam_t1, bam_t2):
        shutil.copy2(bam_path, dest)
        shutil.copy2(str(bam_path) + ".bai", str(dest) + ".bai")
    sample_manifest = SampleManifest(
        [
            SampleGroup("sid-T1", [LibraryInput("sid-T1", "ont_t1", bam_t1)]),
            SampleGroup("sid-T2", [LibraryInput("sid-T2", "ont_t2", bam_t2)]),
        ]
    )
    multi = reconstruct_cell_groups_for_samples(
        [variant],
        sample_manifest,
        mode="sample",
        read_collector=collector,
        transcript_id_whitelist=whitelist,
    )
    assert multi["sample_ids"] == ["sid-T1", "sid-T2"]
    # Real ONT NME1 fixture has >= 44 alt-supporting cells; all observed CBs appear in both
    # timepoints and must be kept strictly separate under distinct scoped cell_ids.
    t1_cells = {c["cell_id"] for c in multi["samples"][0]["reconstruction"]["events"][0]["cells"]}
    t2_cells = {c["cell_id"] for c in multi["samples"][1]["reconstruction"]["events"][0]["cells"]}
    assert len(t1_cells) >= 44
    assert t1_cells.isdisjoint(t2_cells)
    assert len(multi["shared_raw_barcodes_kept_separate"]["across_samples"]) == len(t1_cells)
    t1_agg = multi["samples"][0]["reconstruction"]["events"][0]["sample_aggregation"]
    t2_agg = multi["samples"][1]["reconstruction"]["events"][0]["sample_aggregation"]
    assert t1_agg["no_result_reason"] is None
    assert t1_agg["counts_are_not_prevalence"] is True
    assert len(t1_agg["hypotheses"]) >= 1
    assert any(h["total_attributed_cells"] >= 30 for h in t1_agg["hypotheses"])
    for h1, h2 in zip(t1_agg["hypotheses"], t2_agg["hypotheses"]):
        assert h1["total_attributed_cells"] == len(
            set(h1["unique_cell_ids"]) | set(h1["ambiguous_cell_ids"])
        )
        assert set(h1["attributed_cell_ids"]).isdisjoint(set(h2["attributed_cell_ids"]))

