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

"""Tests for opt-in bounded adapter-profile inference (#309)."""

from pathlib import Path
import random

import pysam
import pytest

from isovar import (
    ADAPTER_CATALOGUE_VERSION,
    BUILTIN_ADAPTER_CATALOGUE,
    Adapter,
    ReadCollector,
    SampledRead,
    infer_adapter_profiles_from_alignment,
    infer_adapter_profiles_from_reads,
    infer_read_ends,
    sample_reads_for_adapter_inference,
)
from isovar.cli.rna_args import make_rna_reads_arg_parser, read_collector_from_args
from isovar.dna import reverse_complement_dna


def _rand_insert(seed: int, length: int = 60) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_bam(path: Path, header: dict, specs: list[dict], *, indexed: bool = True) -> Path:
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
            if spec.get("missing_qual", False):
                seg.query_qualities = None
            else:
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            if spec.get("rg") is not None:
                seg.set_tag("RG", spec["rg"])
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    unsorted.unlink()
    if indexed:
        pysam.index(str(path))
    return path


def test_catalogue_inference_distinct_r1_r2_noisy_partial_and_ont_pacbio():
    """#309: Infers distinct R1/R2 TruSeq, noisy/partial, reverse-oriented ONT, and PacBio primers."""
    truseq_r1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    truseq_r2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
    ont_ssp = "TTTCTGTTGGTGCTGATATTGCT"
    ont_vnp = "ACTTGCCTGTCGCTCTATCTTC"
    pacbio_5p = "AAGCAGTGGTATCAACGCAGAGTAC"

    reads: list[SampledRead] = []
    # RG1 paired-end: R1 has partial/noisy TruSeq R1 at 3', R2 has TruSeq R2 at 3'
    for i in range(30):
        ins = _rand_insert(100 + i, 55)
        # Introduce 1 substitution in R1 adapter and partial truncation on half the reads
        a1 = truseq_r1[:14] if i % 2 == 0 else ("A" + "C" + truseq_r1[2:22])
        reads.append(
            SampledRead(
                qname=f"pe_{i}",
                sequence=ins + a1,
                read_group="RG_ILLUMINA",
                mate=1,
                right_soft_clip=len(a1),
                is_mapped=True,
                locus_key=f"loc:1:{i}",
                has_qualities=(i % 3 != 0),  # include missing-QUAL reads
            )
        )
        reads.append(
            SampledRead(
                qname=f"pe_{i}",
                sequence=_rand_insert(200 + i, 55) + truseq_r2[:18],
                read_group="RG_ILLUMINA",
                mate=2,
                right_soft_clip=18,
                is_mapped=True,
                locus_key=f"loc:2:{i}",
            )
        )

    # RG_ONT: ONT cDNA SSP at 5' and reverse-complement VNP at 3' (noisy, missing QUAL!)
    rc_vnp = reverse_complement_dna(ont_vnp)
    for i in range(26):
        noisy_ssp = ont_ssp[:6] + "A" + ont_ssp[7:]  # 1 mismatch
        reads.append(
            SampledRead(
                qname=f"ont_{i}",
                sequence=noisy_ssp + _rand_insert(300 + i, 80) + rc_vnp,
                read_group="RG_ONT",
                mate=0,
                left_soft_clip=len(noisy_ssp),
                right_soft_clip=len(rc_vnp),
                is_mapped=True,
                locus_key=f"loc:3:{i}",
                has_qualities=False,
            )
        )

    # RG_PACBIO: PacBio Iso-Seq 5' primer
    for i in range(24):
        reads.append(
            SampledRead(
                qname=f"pb_{i}",
                sequence=pacbio_5p + _rand_insert(400 + i, 80),
                read_group="RG_PACBIO",
                mate=0,
                left_soft_clip=len(pacbio_5p),
                is_mapped=True,
                locus_key=f"loc:4:{i}",
            )
        )

    report = infer_adapter_profiles_from_reads(reads)
    assert report.catalogue_version == ADAPTER_CATALOGUE_VERSION
    by_key = {(g.read_group, g.mate): g for g in report.groups}

    assert by_key[("RG_ILLUMINA", 1)].status == "supported"
    assert [a.name for a in by_key[("RG_ILLUMINA", 1)].selected_adapters] == ["illumina_truseq_r1_3p"]
    assert by_key[("RG_ILLUMINA", 2)].status == "supported"
    assert [a.name for a in by_key[("RG_ILLUMINA", 2)].selected_adapters] == ["illumina_truseq_r2_3p"]

    assert by_key[("RG_ONT", 0)].status == "supported"
    ont_names = {a.name for a in by_key[("RG_ONT", 0)].selected_adapters}
    assert ont_names == {"ont_cdna_ssp_5p", "ont_cdna_vnp_3p"}
    assert report.profile_by_read_group["RG_ONT"].both_orientations is True

    assert by_key[("RG_PACBIO", 0)].status == "supported"
    # PacBio 5' primer is a prefix of 10x TSO; ensure a valid 5' primer was inferred without crashing.
    assert by_key[("RG_PACBIO", 0)].selected_adapters[0].end == "left"

    # Inferred profile plugs directly into ReadCollector and infer_read_ends!
    rc = ReadCollector(read_end_profile=report.read_end_profile, infer_read_ends=True)
    illumina_prof = rc.profile_for_read_group("RG_ILLUMINA")
    assert illumina_prof is not None
    view = infer_read_ends(_rand_insert(999, 50) + truseq_r1[:16], profile=illumina_prof, mate=1)
    assert any(ann.kind == "adapter" for ann in view.annotations)
    # Inferred reverse-oriented ONT primer is emitted in matched orientation so it actually trims both ends.
    ont_prof = rc.profile_for_read_group("RG_ONT")
    assert ont_prof is not None
    ont_insert = _rand_insert(998, 60)
    ont_view = infer_read_ends(ont_ssp + ont_insert + rc_vnp, profile=ont_prof, trim_adapters=True)
    assert ont_view.sequence == ont_insert
    ont_rc_view = infer_read_ends(
        reverse_complement_dna(ont_ssp + ont_insert + rc_vnp),
        profile=ont_prof,
        trim_adapters=True,
    )
    assert ont_rc_view.sequence == reverse_complement_dna(ont_insert)


def test_negative_controls_reject_biological_and_genomic_false_positives():
    """#309: Overexpressed single locus, genomic motifs, poly-A/T tails, pre-trimmed, and small samples stay safe."""
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"

    # 1. Single overexpressed locus / shared TSS (all 30 reads at 1 locus!) -> rejected!
    single_locus = [
        SampledRead(
            qname=f"ov_{i}",
            sequence=_rand_insert(500, 50) + truseq[:20],
            right_soft_clip=20,
            is_mapped=True,
            locus_key="loc:1:10",  # all same locus!
        )
        for i in range(30)
    ]
    rep_single = infer_adapter_profiles_from_reads(single_locus)
    assert rep_single.groups[0].status == "no_adapter_detected"
    assert any(
        c.rejection_reason == "single_locus_or_overexpressed_transcript"
        for c in rep_single.groups[0].candidate_evidence
    )

    # 2. Genomic adapter-like motif (100% inside CIGAR-aligned bases, 0 soft clip!) -> rejected!
    genomic_motif = [
        SampledRead(
            qname=f"gen_{i}",
            sequence=_rand_insert(600 + i, 50) + truseq[:20],
            right_soft_clip=0,  # fully aligned to reference!
            is_mapped=True,
            locus_key=f"loc:1:{i}",
        )
        for i in range(30)
    ]
    rep_genomic = infer_adapter_profiles_from_reads(genomic_motif)
    assert rep_genomic.groups[0].status == "no_adapter_detected"
    assert any(
        c.rejection_reason == "genomic_or_transcript_sequence"
        for c in rep_genomic.groups[0].candidate_evidence
    )

    # 3. Biological poly-A/T tails & clean/pre-trimmed reads -> no_adapter_detected, no false novel motif!
    polya_reads = [
        SampledRead(
            qname=f"pa_{i}",
            sequence=_rand_insert(700 + i, 55) + ("A" * 25),
            right_soft_clip=25,
            is_mapped=True,
            locus_key=f"loc:2:{i}",
        )
        for i in range(30)
    ]
    rep_polya = infer_adapter_profiles_from_reads(polya_reads)
    assert rep_polya.groups[0].status == "no_adapter_detected"
    assert rep_polya.groups[0].novel_candidates == ()
    assert "does not establish prior trimming" in rep_polya.groups[0].note

    # 4. Insufficient sample size (< 20 reads) -> insufficient_sample, never guesses!
    tiny = [
        SampledRead(qname=f"t_{i}", sequence=_rand_insert(800 + i, 50) + truseq[:20], right_soft_clip=20, locus_key=f"loc:3:{i}")
        for i in range(8)
    ]
    rep_tiny = infer_adapter_profiles_from_reads(tiny)
    assert rep_tiny.groups[0].status == "insufficient_sample"
    assert rep_tiny.read_end_profile.adapters == ()

    # 5. Ambiguous tie between two distinct adapters on same end -> ambiguous_tie, none selected!
    nextera = "CTGTCTCTTATACACATCT"
    tied_reads = [
        SampledRead(
            qname=f"tie_a_{i}",
            sequence=_rand_insert(900 + i, 50) + truseq[:20],
            right_soft_clip=20,
            is_mapped=True,
            locus_key=f"loc:4:{i}",
        )
        for i in range(16)
    ] + [
        SampledRead(
            qname=f"tie_b_{i}",
            sequence=_rand_insert(950 + i, 50) + nextera,
            right_soft_clip=len(nextera),
            is_mapped=True,
            locus_key=f"loc:5:{i}",
        )
        for i in range(16)
    ]
    rep_tie = infer_adapter_profiles_from_reads(tied_reads)
    assert rep_tie.groups[0].status == "ambiguous_tie"
    assert rep_tie.groups[0].selected_adapters == ()
    assert len(rep_tie.groups[0].tied_candidates) >= 2


def test_novel_custom_adapter_reported_as_candidate_only_and_never_auto_trimmed():
    """#309: Unknown custom motif with variable barcode is surfaced as a labelled candidate only."""
    custom_fixed = "GTCAGTCAGTACGTCGAT"  # 18 bp absent from BUILTIN_ADAPTER_CATALOGUE
    rng = random.Random(42)
    reads = []
    for i in range(32):
        barcode = "".join(rng.choice("ACGT") for _ in range(8))
        clip = custom_fixed + barcode
        reads.append(
            SampledRead(
                qname=f"nov_{i}",
                sequence=_rand_insert(1000 + i, 55) + clip,
                right_soft_clip=len(clip),
                is_mapped=True,
                locus_key=f"loc:7:{i}",
            )
        )
    report = infer_adapter_profiles_from_reads(reads)
    grp = report.groups[0]
    assert grp.status == "no_adapter_detected"
    # Never auto-promoted into active ReadEndProfile.adapters!
    assert report.read_end_profile.adapters == ()
    assert len(grp.novel_candidates) == 1
    cand = grp.novel_candidates[0]
    assert cand.status == "unvalidated_novel_candidate"
    assert cand.end == "right"
    assert custom_fixed in cand.sequence or cand.sequence in custom_fixed
    assert cand.distinct_loci >= 2


def test_bounded_stratified_bam_sampling_and_cli_integration(tmp_path):
    """#309: Stratified indexed BAM sampling spans multiple contigs and integrates with CLI."""
    nextera = "CTGTCTCTTATACACATCT"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 100000},
            {"SN": "chr2", "LN": 100000},
            {"SN": "chr3", "LN": 100000},
        ],
    }
    specs = []
    for ref_id in range(3):
        for i in range(25):
            ins = _rand_insert(2000 + ref_id * 100 + i, 50)
            seq = ins + nextera
            specs.append(
                {
                    "qname": f"c{ref_id}_r{i}",
                    "seq": seq,
                    "reference_id": ref_id,
                    "start": 100 + i * 1000,
                    "cigartuples": [(0, 50), (4, len(nextera))],
                    "missing_qual": (i % 4 == 0),
                }
            )
    bam = _write_bam(tmp_path / "stratified.bam", header, specs, indexed=True)

    sampled, scope, inspected, n_contigs = sample_reads_for_adapter_inference(
        bam, max_reads=45, max_inspected_records=100
    )
    assert scope == "genome_stratified"
    assert n_contigs == 3
    assert len(sampled) <= 45
    assert inspected <= 100

    report = infer_adapter_profiles_from_alignment(bam, max_reads=45)
    assert report.scope == "genome_stratified"
    assert report.groups[0].status == "supported"
    assert [a.name for a in report.groups[0].selected_adapters] == ["illumina_nextera_3p"]
    as_json = report.to_dict()
    assert as_json["catalogue_version"] == ADAPTER_CATALOGUE_VERSION
    assert as_json["distinct_contigs_sampled"] == 3

    # CLI flag --read-end-profile auto builds a ReadCollector with inferred profile
    parser = make_rna_reads_arg_parser()
    args = parser.parse_args(["--bam", str(bam), "--read-end-profile", "auto", "--vcf", "dummy.vcf"])
    collector = read_collector_from_args(args)
    assert collector.infer_read_ends is False
    assert collector.sequence_views_enabled is True
    assert collector.trim_adapters is True
    assert collector.read_end_profile is not None
    assert collector.adapter_inference_report is not None
    assert any(a.name == "illumina_nextera_3p" for a in collector.read_end_profile.adapters)
    no_trim_args = parser.parse_args([
        "--bam", str(bam), "--read-end-profile", "auto", "--no-trim-adapters", "--vcf", "dummy.vcf"
    ])
    no_trim_collector = read_collector_from_args(no_trim_args)
    assert no_trim_collector.infer_read_ends is False
    assert no_trim_collector.sequence_views_enabled is True
    assert no_trim_collector.trim_adapters is False

    # Python ReadCollector(read_end_profile="auto") resolves once per BAM and rejects single-read use before resolution
    auto_collector = ReadCollector(read_end_profile="auto")
    assert auto_collector.read_end_profile_fingerprint == "auto"
    assert auto_collector.sequence_views_enabled is True
    with pytest.raises(ValueError, match="resolve_for_alignment"):
        auto_collector.profile_for_read_group("")
    resolved = auto_collector.resolve_for_alignment(bam)
    assert resolved.adapter_inference_report is not None
    assert any(a.name == "illumina_nextera_3p" for a in resolved.read_end_profile.adapters)
    # Cached reuse on the same BAM path
    assert auto_collector.resolve_for_alignment(bam) is resolved
    # Also supported via ReadCollector.from_dict
    from_dict_auto = ReadCollector.from_dict({"read_end_profile": "auto"})
    assert from_dict_auto.read_end_profile == "auto"

    # Invalid string values fail early
    with pytest.raises(ValueError, match="Unsupported read_end_profile"):
        ReadCollector(read_end_profile="guess")

    # Custom catalogue extension sanity check
    custom_cat = BUILTIN_ADAPTER_CATALOGUE + (
        Adapter(name="custom_test", sequence="ACGTACGTACGTACGT", end="right"),
    )
    assert len(custom_cat) == len(BUILTIN_ADAPTER_CATALOGUE) + 1


def test_real_ont_cdna_infers_ligation_and_primers_and_rejects_tandem_repeats():
    """Real ONT cDNA BAM infers ONT ligation adapter + SSP/VNP primers without chimeric/repeat novel hits."""
    ont_cdna_bam = Path(__file__).parent / "data/hcc1395_colo829_original/hcc1395_srr23456710.bam"
    report = infer_adapter_profiles_from_alignment(ont_cdna_bam)
    assert len(report.groups) == 1
    grp = report.groups[0]
    assert grp.status == "supported"
    assert {a.name for a in grp.selected_adapters} == {
        "ont_ligation_5p",
        "ont_cdna_ssp_5p",
        "ont_cdna_vnp_3p",
    }
    assert grp.novel_candidates == ()

    # Resolving against an already-open BAM handle must restore its cursor for sequential reads.
    with pysam.AlignmentFile(ont_cdna_bam, "rb") as open_bam:
        resolved = ReadCollector(read_end_profile="auto").resolve_for_alignment(open_bam)
        assert resolved.adapter_inference_report is not None
        assert sum(1 for r in open_bam if not r.is_unmapped and r.query_sequence) == 163

    # Low-complexity tandem repeats (e.g. NA12878 direct-RNA TCCTCCATCCTCCATC) and
    # 2-base-dominated runs (CATAACCCACCA) must not surface as novel adapter candidates.
    repeat_reads = [
        SampledRead(
            qname=f"rep_{i}",
            sequence=_rand_insert(3000 + i, 55) + "TCCTCCATCCTCCATC",
            right_soft_clip=16,
            is_mapped=True,
            locus_key=f"loc:8:{i}",
        )
        for i in range(30)
    ]
    rep_repeat = infer_adapter_profiles_from_reads(repeat_reads)
    assert rep_repeat.groups[0].novel_candidates == ()

    two_base_reads = [
        SampledRead(
            qname=f"tb_{i}",
            sequence=_rand_insert(3100 + i, 55) + "CATAACCCACCACATA",
            right_soft_clip=16,
            is_mapped=True,
            locus_key=f"loc:9:{i}",
        )
        for i in range(30)
    ]
    rep_two_base = infer_adapter_profiles_from_reads(two_base_reads)
    assert rep_two_base.groups[0].novel_candidates == ()


def test_read_end_profile_auto_cram_with_reference_filename(tmp_path):
    """#1040: read_end_profile='auto' stratifies and decodes indexed CRAM inputs via reference_filename."""
    nextera = "CTGTCTCTTATACACATCT"
    contig_len = 30000
    rng = random.Random(77)
    ref_seq_1 = "".join(rng.choice("ACGT") for _ in range(contig_len))
    ref_seq_2 = "".join(rng.choice("ACGT") for _ in range(contig_len))
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{ref_seq_1}\n>chr2\n{ref_seq_2}\n")
    pysam.faidx(str(fasta))

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": contig_len}, {"SN": "chr2", "LN": contig_len}],
    }
    bam_path = _write_bam(
        tmp_path / "src.bam",
        header,
        [
            {
                "qname": f"cram_c{ref_id}_{i}",
                "seq": (ref_seq_1 if ref_id == 0 else ref_seq_2)[100 + i * 800 : 150 + i * 800] + nextera,
                "reference_id": ref_id,
                "start": 100 + i * 800,
                "cigartuples": [(0, 50), (4, len(nextera))],
            }
            for ref_id in (0, 1)
            for i in range(14)
        ],
        indexed=True,
    )
    cram_path = tmp_path / "src.cram"
    with pysam.AlignmentFile(str(bam_path), "rb") as src, pysam.AlignmentFile(
        str(cram_path), "wc", header=src.header, reference_filename=str(fasta)
    ) as dst:
        for rec in src:
            dst.write(rec)
    pysam.index(str(cram_path))

    sampled, scope, _insp, n_contigs = sample_reads_for_adapter_inference(
        cram_path, reference_filename=fasta
    )
    assert len(sampled) == 28
    assert scope == "genome_stratified"
    assert n_contigs == 2

    report = infer_adapter_profiles_from_alignment(cram_path, reference_filename=fasta)
    assert report.groups[0].status == "supported"
    assert [a.name for a in report.groups[0].selected_adapters] == ["illumina_nextera_3p"]

    resolved = ReadCollector(read_end_profile="auto").resolve_for_alignment(
        cram_path, reference_filename=fasta
    )
    assert resolved.adapter_inference_report is not None
    assert any(a.name == "illumina_nextera_3p" for a in resolved.read_end_profile.adapters)

    parser = make_rna_reads_arg_parser()
    args = parser.parse_args(
        [
            "--bam", str(cram_path),
            "--cram-reference", str(fasta),
            "--read-end-profile", "auto",
            "--vcf", "dummy.vcf",
        ]
    )
    cli_collector = read_collector_from_args(args)
    assert cli_collector.adapter_inference_report is not None
    assert any(a.name == "illumina_nextera_3p" for a in cli_collector.read_end_profile.adapters)


def test_read_end_profile_auto_pooled_alignment_files(tmp_path):
    """#1040: read_end_profile='auto' handles PooledAlignmentFiles across distinct library chemistries."""
    from types import SimpleNamespace

    from isovar import LibraryInput, SampleGroup

    nextera = "CTGTCTCTTATACACATCT"
    ont_ssp = "TTTCTGTTGGTGCTGATATTGCT"
    ont_vnp_rc = reverse_complement_dna("ACTTGCCTGTCGCTCTATCTTC")
    exon = "ACGTACGTAC" + "G" + "TGCATGCATGCATGCATGC"  # 30 bp [1000, 1030)
    header_n = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 50000}],
        "RG": [{"ID": "RG_NEXTERA", "SM": "S1"}],
    }
    header_o = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 50000}],
        "RG": [{"ID": "RG_ONT", "SM": "S1"}],
    }
    specs_n = [
        {
            "qname": "focal_nextera",
            "seq": exon + nextera,
            "start": 1000,
            "cigartuples": [(0, 30), (4, len(nextera))],
            "rg": "RG_NEXTERA",
        }
    ] + [
        {
            "qname": f"bg_n_{i}",
            "seq": _rand_insert(4000 + i, 50) + nextera,
            "start": 2000 + i * 800,
            "cigartuples": [(0, 50), (4, len(nextera))],
            "rg": "RG_NEXTERA",
        }
        for i in range(25)
    ]
    specs_o = [
        {
            "qname": "focal_ont",
            "seq": ont_ssp + exon + ont_vnp_rc,
            "start": 1000,
            "cigartuples": [(4, len(ont_ssp)), (0, 30), (4, len(ont_vnp_rc))],
            "rg": "RG_ONT",
        }
    ] + [
        {
            "qname": f"bg_o_{i}",
            "seq": ont_ssp + _rand_insert(4500 + i, 50) + ont_vnp_rc,
            "start": 2000 + i * 800,
            "cigartuples": [(4, len(ont_ssp)), (0, 50), (4, len(ont_vnp_rc))],
            "rg": "RG_ONT",
        }
        for i in range(25)
    ]
    bam_n = _write_bam(tmp_path / "lib_nextera.bam", header_n, specs_n)
    bam_o = _write_bam(tmp_path / "lib_ont.bam", header_o, specs_o)
    group = SampleGroup(
        sample_id="S1",
        libraries=(
            LibraryInput(sample_id="S1", library_id="lib_n", path=bam_n),
            LibraryInput(sample_id="S1", library_id="lib_o", path=bam_o),
        ),
    )
    variant = SimpleNamespace(
        contig="chr1",
        start=1011,
        end=1011,
        ref="A",
        alt="G",
        short_description="chr1 g.1011A>G",
        transcripts=(),
        reference_name="GRCh38",
    )

    with group.open_alignments() as pooled:
        auto_collector = ReadCollector(soft_clips="raw", read_end_profile="auto")
        # 1. Explicit resolve_for_alignment on PooledAlignmentFiles infers both RG profiles.
        resolved = auto_collector.resolve_for_alignment(pooled)
        assert resolved.adapter_inference_report is not None
        assert resolved.adapter_inference_report.scope == "pooled_libraries"
        assert isinstance(resolved.read_end_profile, dict)
        assert any(a.name == "illumina_nextera_3p" for a in resolved.read_end_profile["RG_NEXTERA"].adapters)
        ont_names = {a.name for a in resolved.read_end_profile["RG_ONT"].adapters}
        assert {"ont_cdna_ssp_5p", "ont_cdna_vnp_3p"} <= ont_names

        # 2. Lazy auto-resolution via read_evidence_for_variant & read_evidence_generator trims both libraries.
        lazy = ReadCollector(soft_clips="raw", read_end_profile="auto")
        ev = lazy.read_evidence_for_variant(variant, pooled)
        by_name = {r.name: r for r in ev.alt_reads}
        assert set(by_name) == {"focal_nextera", "focal_ont"}
        assert len(by_name["focal_nextera"].suffix) == 19
        assert len(by_name["focal_ont"].prefix) == 10
        assert len(by_name["focal_ont"].suffix) == 19

        gen_pairs = list(lazy.read_evidence_generator([variant], pooled))
        assert len(gen_pairs) == 1
        assert {r.name for r in gen_pairs[0][1].alt_reads} == {"focal_nextera", "focal_ont"}


def test_read_end_profile_auto_run_isovar_multiprocessing_workers(tmp_path):
    """#1040: ReadCollector(read_end_profile='auto') resolves before worker-pool pickling in run_isovar."""
    from pyensembl import ensembl_grch37
    from varcode import Variant

    from isovar import run_isovar

    tx = ensembl_grch37.transcript_by_id("ENST00000269305")
    cds = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    exon = [e for e in tx.exons if e.end - e.start >= 120 and e.start >= min(cds) and e.end <= max(cds)][0]
    offset = 0
    exon_tx_seq = ""
    for ex in tx.exons:
        ex_len = ex.end - ex.start + 1
        if ex.id == exon.id:
            exon_tx_seq = tx.sequence[offset : offset + ex_len]
            break
        offset += ex_len
    comp = str.maketrans("ACGT", "TGCA")
    gseq = exon_tx_seq.translate(comp)[::-1] if tx.strand == "-" else exon_tx_seq
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}

    v1 = Variant(tx.contig, exon.start + 20, gseq[20], alt_map[gseq[20]], ensembl_grch37)
    v2 = Variant(tx.contig, exon.start + 70, gseq[70], alt_map[gseq[70]], ensembl_grch37)

    nextera = "CTGTCTCTTATACACATCT"
    contig_len = exon.end + 30000
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": contig_len}],
    }
    mut1 = gseq[:20] + v1.alt + gseq[21:55]
    mut2 = gseq[50:70] + v2.alt + gseq[71:105]
    specs = []
    for i in range(6):
        specs.append(
            {
                "qname": f"v1_r{i}",
                "seq": mut1 + nextera,
                "start": exon.start - 1,
                "cigartuples": [(0, len(mut1)), (4, len(nextera))],
            }
        )
        specs.append(
            {
                "qname": f"v2_r{i}",
                "seq": mut2 + nextera,
                "start": exon.start - 1 + 50,
                "cigartuples": [(0, len(mut2)), (4, len(nextera))],
            }
        )
    for i in range(24):
        specs.append(
            {
                "qname": f"bg_{i}",
                "seq": _rand_insert(5000 + i, 50) + nextera,
                "start": exon.end + 500 + i * 800,
                "cigartuples": [(0, 50), (4, len(nextera))],
            }
        )
    bam = _write_bam(tmp_path / "workers_auto.bam", header, specs)

    import pickle

    resolved_workers = ReadCollector(soft_clips="raw", read_end_profile="auto").resolve_for_alignment(bam)
    assert resolved_workers.read_end_profile.calibration is not None
    assert pickle.loads(pickle.dumps(resolved_workers)).read_end_profile == resolved_workers.read_end_profile

    res_serial = run_isovar(
        variants=[v1, v2],
        alignment_file=str(bam),
        read_collector=ReadCollector(soft_clips="raw", read_end_profile="auto"),
        num_workers=1,
        nc_orf_catalog=None,
    )
    res_parallel = run_isovar(
        variants=[v1, v2],
        alignment_file=str(bam),
        read_collector=ReadCollector(soft_clips="raw", read_end_profile="auto"),
        num_workers=2,
        nc_orf_catalog=None,
    )
    assert len(res_parallel) == 2
    assert [r.num_alt_fragments for r in res_parallel] == [6, 6]
    assert [r.top_protein_sequence.amino_acids if r.top_protein_sequence else None for r in res_parallel] == [
        r.top_protein_sequence.amino_acids if r.top_protein_sequence else None for r in res_serial
    ]
    # Nextera adapter was trimmed cleanly out of alt reads in both worker and serial paths.
    for r in res_parallel:
        for alt_read in r.read_evidence.alt_reads:
            assert nextera not in alt_read.suffix


def test_read_end_profile_auto_lazy_resolution_across_rna_producers(tmp_path):
    """#1040: All RNA reconstruction producers lazily resolve ReadCollector(read_end_profile='auto')."""
    from varcode import Variant

    from isovar import (
        FusionBreakpoint,
        FusionReference,
        IsoformTarget,
        reconstruct_antigen_isoforms,
        reconstruct_cpx_rna,
        reconstruct_sv_rna,
        reconstruct_variant_rna_paths,
        reconstruct_viral_sequences,
    )

    nextera = "CTGTCTCTTATACACATCT"
    exon1 = "ATG" + "GCTGAC" * 10  # 63 bp [100, 163)
    exon2 = "CGTACG" * 10 + "TAA"  # 63 bp [260, 323)
    cdna = exon1 + exon2  # 126 bp
    intron = "TGGCCA" * 16 + "T"  # 97 bp [163, 260)
    contig_seq = ("C" * 100) + exon1 + intron + exon2 + ("G" * 25000)

    fasta = tmp_path / "mini.fa"
    fasta.write_text(f">1\n{contig_seq}\n")
    pysam.faidx(str(fasta))

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": len(contig_seq)}],
        "RG": [{"ID": "lib1", "SM": "sample"}],
    }
    specs = [
        # Spliced reads spanning exon1+exon2 with a 3' Nextera adapter clip
        {
            "qname": f"sp_{i}",
            "seq": cdna + nextera,
            "start": 100,
            "cigartuples": [(0, len(exon1)), (3, len(intron)), (0, len(exon2)), (4, len(nextera))],
            "rg": "lib1",
        }
        for i in range(4)
    ] + [
        # Unspliced read carrying a 1-bp deletion at pos 125 (1-based) + Nextera clip
        {
            "qname": f"del_{i}",
            "seq": exon1[:24] + exon1[25:] + intron + exon2 + nextera,
            "start": 100,
            "cigartuples": [(0, 24), (2, 1), (0, len(exon1) - 25 + len(intron) + len(exon2)), (4, len(nextera))],
            "rg": "lib1",
        }
        for i in range(3)
    ] + [
        # Diverse background Nextera-clipped reads so held-out inference detects illumina_nextera_3p
        {
            "qname": f"bg_{i}",
            "seq": contig_seq[1000 + i * 700 : 1050 + i * 700] + nextera,
            "start": 1000 + i * 700,
            "cigartuples": [(0, 50), (4, len(nextera))],
            "rg": "lib1",
        }
        for i in range(26)
    ]
    bam_path = _write_bam(tmp_path / "producers.bam", header, specs)
    ref_model = FusionReference(
        "TX1",
        "GRCh38",
        "test.1",
        "1",
        "+",
        ((100, 163), (260, 323)),
        cdna,
        0,
        len(cdna),
    )

    def _assert_concrete_sha(policy_dict):
        sha = policy_dict["read_end_profile_sha256"]
        assert sha is not None and sha != "auto"
        assert isinstance(sha, dict) and "lib1" in sha and len(sha["lib1"]) == 64

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        # 1. reconstruct_sv_rna
        sv_res = reconstruct_sv_rna(
            bam,
            event_id="ev1",
            reference_name="GRCh38",
            donor=FusionBreakpoint("1", 163, "+"),
            acceptor=FusionBreakpoint("1", 261, "+"),
            regions=[("1", 100, 350)],
            references=[ref_model],
            sample_id="sample",
            source="lib1",
            event_provenance={"caller": "test"},
            read_collector=ReadCollector(soft_clips="raw", read_end_profile="auto"),
        )
        _assert_concrete_sha(sv_res["parameters"]["read_collection"])

        # 2. reconstruct_cpx_rna lazily resolves ReadCollector(read_end_profile="auto")
        variant = Variant("1", 125, exon1[24], "", genome="GRCh38")
        cpx_collector = ReadCollector(soft_clips="raw", read_end_profile="auto")
        assert cpx_collector._auto_profile_cache == {}
        cpx_res = reconstruct_cpx_rna(
            bam,
            variant,
            read_collector=cpx_collector,
        )
        assert cpx_res["sample_id"] == "sample"
        assert len(cpx_collector._auto_profile_cache) == 1
        resolved_cpx = next(iter(cpx_collector._auto_profile_cache.values()))
        assert resolved_cpx.adapter_inference_report is not None
        assert any(
            a.name == "illumina_nextera_3p"
            for g in resolved_cpx.adapter_inference_report.groups
            for a in g.selected_adapters
        )

        # 3. reconstruct_antigen_isoforms
        iso_scratch = tmp_path / "iso_scratch"
        iso_scratch.mkdir()
        iso_res = reconstruct_antigen_isoforms(
            bam,
            targets=[IsoformTarget("G1", "GENE1", ref_model)],
            sample_id="sample",
            source="lib1",
            scratch_dir=iso_scratch,
            read_collector=ReadCollector.for_rna_paths({"soft_clips": "raw", "read_end_profile": "auto"}),
        )
        _assert_concrete_sha(iso_res["collection"])
        assert all(nextera not in row["sequence"] for row in iso_res["isoforms"])

        # 4. reconstruct_variant_rna_paths
        vrp_scratch = tmp_path / "vrp_scratch"
        vrp_scratch.mkdir()
        vrp_res = reconstruct_variant_rna_paths(
            bam,
            variant=variant,
            sample_id="sample",
            source="lib1",
            references=[ref_model],
            min_overlap=12,
            min_anchor_bases=12,
            flank=100,
            scratch_dir=str(vrp_scratch),
            read_collector=ReadCollector.for_rna_paths({"soft_clips": "raw", "read_end_profile": "auto"}),
        )
        _assert_concrete_sha(vrp_res["collection"])

        # 5. reconstruct_viral_sequences
        viral_scratch = tmp_path / "viral_scratch"
        viral_scratch.mkdir()
        viral_res = reconstruct_viral_sequences(
            bam,
            genome_fasta=fasta,
            sample_id="sample",
            source="lib1",
            contigs=["1"],
            reference_profile=None,
            reference_cache=tmp_path / "viral_cache",
            scratch_dir=viral_scratch,
            read_collector=ReadCollector.for_rna_paths({"soft_clips": "raw", "read_end_profile": "auto"}),
        )
        _assert_concrete_sha(viral_res["collection"])
        assert all(nextera not in row["sequence"] for row in viral_res["sequences"])


def test_calibrate_library_across_real_multiplatform_bams():
    """#1051: empirical calibration separates Illumina, PacBio, and ONT without @RG PL guessing."""
    data = Path(__file__).parent / "data"

    # Illumina STAR (nM tag only, no NM tag)
    rep_star = infer_adapter_profiles_from_alignment(data / "real_rna/illumina_star.sam.gz")
    assert rep_star.calibration.error_rate_source == "star_nm_tag"
    assert rep_star.calibration.empirical_error_rate <= 0.05
    assert rep_star.calibration.median_read_length == 75
    assert rep_star.calibration.min_clip_base_quality == 10
    assert rep_star.calibration.trim_dark_cycle_poly_g is True
    assert "calibration" in rep_star.to_dict()

    # Illumina COLO829 & binned WLOS0001
    rep_colo = infer_adapter_profiles_from_alignment(data / "hcc1395_colo829_original/colo829_srr8615617.bam")
    assert rep_colo.calibration.error_rate_source == "nm_tag"
    assert rep_colo.calibration.empirical_error_rate <= 0.05
    assert rep_colo.calibration.trim_dark_cycle_poly_g is True

    rep_wlos = infer_adapter_profiles_from_alignment(data / "wlos0001_tp53/wlos0001-tp53.bam")
    assert rep_wlos.calibration.empirical_error_rate <= 0.03
    assert rep_wlos.calibration.aligned_core_median_quality >= 35
    assert rep_wlos.calibration.min_clip_base_quality == 10

    # PacBio Iso-Seq: low error rate, long reads, 2-color poly-G disabled
    rep_pb = infer_adapter_profiles_from_alignment(data / "real_rna/pacbio_minimap2.sam.gz")
    assert rep_pb.calibration.empirical_error_rate <= 0.04
    assert rep_pb.calibration.is_long_read is True
    assert rep_pb.calibration.trim_dark_cycle_poly_g is False

    # ONT R9 cDNA and direct-RNA: higher empirical error rate, 2-color poly-G disabled, noisy tails rescued
    rep_ont_cdna = infer_adapter_profiles_from_alignment(data / "hcc1395_colo829_original/hcc1395_srr23456710.bam")
    assert rep_ont_cdna.calibration.empirical_error_rate >= 0.07
    assert rep_ont_cdna.calibration.is_long_read is True
    assert rep_ont_cdna.calibration.trim_dark_cycle_poly_g is False

    rep_ont_drna = infer_adapter_profiles_from_alignment(data / "hcc1395_colo829_original/hcc1395_srr23456709.bam")
    assert rep_ont_drna.calibration.empirical_error_rate >= 0.08
    assert rep_ont_drna.calibration.trim_dark_cycle_poly_g is False
    # Verify real 22-bp noisy direct-RNA poly-A tail (SRR23456709.52124) is rescued cleanly
    with pysam.AlignmentFile(data / "hcc1395_colo829_original/hcc1395_srr23456709.bam", "rb") as bam:
        rc_drna = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        found = False
        for read in bam:
            if read.query_name == "SRR23456709.52124":
                found = True
                view = rc_drna.read_sequence_view(read)
                assert view.end == read.query_alignment_end
                assert view.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
                assert any(a.kind == "poly_a" and a.errors >= 2 for a in view.annotations)
        assert found

    # Verify real 39-bp noisy ONT R9 poly-T tail (SRR23456710.86891) is rescued cleanly
    with pysam.AlignmentFile(data / "hcc1395_colo829_original/hcc1395_srr23456710.bam", "rb") as bam:
        rc_cdna = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        found_t = False
        for read in bam:
            if (
                read.query_name == "SRR23456710.86891"
                and not read.is_secondary
                and not read.is_supplementary
            ):
                found_t = True
                view = rc_cdna.read_sequence_view(read)
                assert view.start == 39
                assert view.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
                assert any(a.kind == "poly_a" and a.name == "poly-T" and a.errors >= 3 for a in view.annotations)
        assert found_t

    # Older NA12878 ONT direct-RNA: median aligned Q=12 -> calibrated min_clip_base_quality=6
    rep_ont_old = infer_adapter_profiles_from_alignment(data / "real_rna/ont_minimap2.sam.gz")
    assert rep_ont_old.calibration.empirical_error_rate >= 0.12
    assert rep_ont_old.calibration.aligned_core_median_quality <= 14
    assert rep_ont_old.calibration.min_clip_base_quality == 6
    assert rep_ont_old.calibration.trim_dark_cycle_poly_g is False


def test_calibration_ignores_rg_pl_and_instrument_metadata(tmp_path):
    """#1051: misleading @RG PL / PM metadata has zero effect on LibraryCalibration."""
    def _build_bam(path: Path, pl: str | None) -> Path:
        header: dict = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
        if pl is not None:
            header["RG"] = [{"ID": "RG1", "PL": pl, "PM": f"FAKE_{pl}"}]
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for i in range(25):
                r = pysam.AlignedSegment(out.header)
                r.query_name = f"r{i}"
                r.flag = 0
                r.reference_id = 0
                r.reference_start = 100 + i * 20
                r.mapping_quality = 60
                r.query_sequence = ("ACGTACGTTGCATGCA" * 6) + "ACGT"
                r.cigarstring = "100M"
                r.query_qualities = pysam.qualitystring_to_array("I" * 100)
                r.set_tag("NM", 1)
                if pl is not None:
                    r.set_tag("RG", "RG1")
                out.write(r)
        pysam.index(str(path))
        return path

    b_ill = _build_bam(tmp_path / "ill.bam", "ILLUMINA")
    b_ont = _build_bam(tmp_path / "ont.bam", "ONT")
    b_none = _build_bam(tmp_path / "none.bam", None)

    cal_ill = infer_adapter_profiles_from_alignment(b_ill).calibration
    cal_ont = infer_adapter_profiles_from_alignment(b_ont).calibration
    cal_none = infer_adapter_profiles_from_alignment(b_none).calibration
    assert cal_ill == cal_ont == cal_none
    assert cal_ill.empirical_error_rate == 0.02
    assert cal_ill.error_rate_source == "nm_tag"


def test_calibrated_base_quality_floor_preserves_low_q_ont_and_strips_binned_novaseq_decay(tmp_path):
    """#1051: calibrated Q floor preserves Q6-Q9 clips on low-Q ONT, strips NovaSeq Q2 bins, and keeps missing QUAL."""
    data = Path(__file__).parent / "data"
    ont_path = data / "real_rna/ont_minimap2.sam.gz"
    with pysam.AlignmentFile(ont_path) as bam:
        rc_auto = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
    rc_default = ReadCollector()
    def_trimmed = cal_trimmed = 0
    with pysam.AlignmentFile(ont_path) as bam:
        for read in bam:
            if read.is_unmapped or not read.query_sequence:
                continue
            dlo, dhi = rc_default.screened_query_bounds(read)
            clo, chi = rc_auto.screened_query_bounds(read)
            def_trimmed += int(dlo > 0 or dhi < len(read.query_sequence))
            cal_trimmed += int(clo > 0 or chi < len(read.query_sequence))
            assert clo <= read.query_alignment_start <= read.query_alignment_end <= chi
    assert cal_trimmed < def_trimmed

    # Synthetic NovaSeq X binned qualities {2, 11, 25, 37}: Q2 decay stripped, Q11 clip preserved
    binned_bam = tmp_path / "novaseq_binned.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    with pysam.AlignmentFile(binned_bam, "wb", header=header) as out:
        for i in range(25):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"nx_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 100 + i * 20
            r.mapping_quality = 60
            r.query_sequence = ("ACGTACGTTGCATGCA" * 5) + "CTAGTCGA" + "GCTAGCTA"
            r.cigarstring = "80M16S"
            # 80 aligned bases in {11, 25, 37}, 8 good clip bases at Q11, 8 outer decay bases at Q2
            r.query_qualities = [37, 25, 37, 11] * 20 + [11] * 8 + [2] * 8
            r.set_tag("NM", 1)
            out.write(r)
    pysam.index(str(binned_bam))
    with pysam.AlignmentFile(binned_bam, "rb") as bam:
        rc_nx = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        cal_nx = rc_nx.adapter_inference_report.calibration
        assert cal_nx.min_clip_base_quality == 10
        first = next(bam.fetch("chr1"))
        lo, hi = rc_nx.screened_query_bounds(first)
        assert (lo, hi) == (0, 88)  # Q2 outer 8 bp stripped, Q11 inner 8 bp preserved

    # Missing QUAL BAM: calibration keeps aligned_core_median_quality=None and never drops clips by quality
    noq_bam = tmp_path / "no_qual.bam"
    with pysam.AlignmentFile(noq_bam, "wb", header=header) as out:
        for i in range(25):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"nq_{i}"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 100 + i * 20
            r.mapping_quality = 60
            r.query_sequence = ("ACGTACGTTGCATGCA" * 5) + "CTAGTCGAGCTA"
            r.cigarstring = "80M12S"
            r.query_qualities = None
            r.set_tag("NM", 1)
            out.write(r)
    pysam.index(str(noq_bam))
    with pysam.AlignmentFile(noq_bam, "rb") as bam:
        rc_nq = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        assert rc_nq.adapter_inference_report.calibration.aligned_core_median_quality is None
        first = next(bam.fetch("chr1"))
        assert rc_nq.screened_query_bounds(first) == (0, 92)


def test_adapter_inference_opposite_end_rc_hs_cigar_star_nm_sparse_contigs_and_cache_1061(tmp_path):
    """#1061: Opposite-end RC detection, H+S clips, paired STAR nM/2, sparse-contig fallback, subclass & fingerprint cache."""
    from isovar.adapter_profile_inference import _sampled_read_from_pysam

    # 1. Opposite-end RC detection: unpaired cDNA reads carrying ONLY RC(ont_cdna_ssp_5p) on the right end.
    ont_ssp = "TTTCTGTTGGTGCTGATATTGCT"
    rc_ssp = reverse_complement_dna(ont_ssp)
    rev_only_reads = [
        SampledRead(
            qname=f"rev_{i}",
            sequence=_rand_insert(7000 + i, 80) + rc_ssp,
            read_group="RG_REV",
            mate=0,
            right_soft_clip=len(rc_ssp),
            is_mapped=True,
            locus_key=f"loc:1:{i}",
        )
        for i in range(26)
    ]
    rev_report = infer_adapter_profiles_from_reads(rev_only_reads)
    grp, = rev_report.groups
    assert grp.status == "supported"
    assert [a.name for a in grp.selected_adapters] == ["ont_cdna_ssp_5p"]
    prof = rev_report.profile_by_read_group["RG_REV"]
    assert prof.both_orientations is True
    # Profile must trim both RC(SSP) on right AND forward SSP on left
    assert infer_read_ends("ACGTACGTACGTTGCATGCA" + rc_ssp, profile=prof, trim_adapters=True).sequence == "ACGTACGTACGTTGCATGCA"
    assert infer_read_ends(ont_ssp + "ACGTACGTACGTTGCATGCA", profile=prof, trim_adapters=True).sequence == "ACGTACGTACGTTGCATGCA"

    # 2. H+S CIGAR soft-clip length and paired STAR nM/2 in _sampled_read_from_pysam.
    header_hs = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 50000}]})
    seg = pysam.AlignedSegment(header_hs)
    seg.query_name = "hs_star"
    seg.flag = 0x43  # paired, proper, R1 forward, mate mapped
    seg.reference_id = 0
    seg.reference_start = 100
    seg.query_sequence = "C" * 100
    seg.cigarstring = "10H20S60M20S5H"
    seg.set_tag("nM", 4)
    sampled_item = _sampled_read_from_pysam(seg)
    assert sampled_item is not None
    assert (sampled_item.left_soft_clip, sampled_item.right_soft_clip) == (20, 20)
    assert sampled_item.aligned_edits == 2.0  # paired STAR nM=4 -> 2.0 per mate

    # 3. Single-contig reads in a 24-contig header CRAM must still fill >= 20 reads via dynamic quota + reset fallback.
    nextera = "CTGTCTCTTATACACATCT"
    contig_len = 30000
    rng = random.Random(1061)
    seqs = ["".join(rng.choice("ACGT") for _ in range(contig_len)) for _ in range(24)]
    fasta = tmp_path / "c24.fa"
    fasta.write_text("".join(f">chr{i+1}\n{s}\n" for i, s in enumerate(seqs)))
    pysam.faidx(str(fasta))
    header_24 = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": f"chr{i+1}", "LN": contig_len} for i in range(24)],
    }
    bam_24 = _write_bam(
        tmp_path / "single_contig.bam",
        header_24,
        [
            {
                "qname": f"sc_{i}",
                "seq": seqs[0][100 + i * 800 : 150 + i * 800] + nextera,
                "reference_id": 0,
                "start": 100 + i * 800,
                "cigartuples": [(0, 50), (4, len(nextera))],
            }
            for i in range(26)
        ],
        indexed=True,
    )
    cram_24 = tmp_path / "single_contig.cram"
    with pysam.AlignmentFile(str(bam_24), "rb") as src, pysam.AlignmentFile(
        str(cram_24), "wc", header=src.header, reference_filename=str(fasta)
    ) as dst:
        for rec in src:
            dst.write(rec)
    pysam.index(str(cram_24))
    rep_cram = infer_adapter_profiles_from_alignment(cram_24, max_reads=40, reference_filename=fasta)
    assert rep_cram.sampled_reads == 26
    assert rep_cram.groups[0].status == "supported"
    assert [a.name for a in rep_cram.groups[0].selected_adapters] == ["illumina_nextera_3p"]

    # 4. ReadCollector.resolve_for_alignment preserves subclass (type(self)), preserves infer_read_ends,
    #    and invalidates its path cache when a BAM at the same path is rewritten.
    class CustomCollector(ReadCollector):
        pass

    custom = CustomCollector(read_end_profile="auto", infer_read_ends=False)
    res1 = custom.resolve_for_alignment(bam_24)
    assert type(res1) is CustomCollector
    assert res1.infer_read_ends is False
    assert any(a.name == "illumina_nextera_3p" for a in res1.read_end_profile.adapters)
    # Rewriting bam_24 with TruSeq adapters must invalidate the fingerprint-keyed cache.
    truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    _write_bam(
        bam_24,
        header_24,
        [
            {
                "qname": f"ts_{i}",
                "seq": seqs[0][100 + i * 800 : 150 + i * 800] + truseq,
                "reference_id": 0,
                "start": 100 + i * 800,
                "cigartuples": [(0, 50), (4, len(truseq))],
            }
            for i in range(26)
        ],
        indexed=True,
    )
    res2 = custom.resolve_for_alignment(bam_24)
    assert res2 is not res1
    assert any("truseq" in a.name for a in res2.read_end_profile.adapters)
