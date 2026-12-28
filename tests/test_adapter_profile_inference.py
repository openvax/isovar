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
    assert collector.infer_read_ends is True
    assert collector.trim_adapters is True
    assert collector.read_end_profile is not None
    assert collector.adapter_inference_report is not None
    assert any(a.name == "illumina_nextera_3p" for a in collector.read_end_profile.adapters)
    no_trim_args = parser.parse_args([
        "--bam", str(bam), "--read-end-profile", "auto", "--no-trim-adapters", "--vcf", "dummy.vcf"
    ])
    no_trim_collector = read_collector_from_args(no_trim_args)
    assert no_trim_collector.infer_read_ends is True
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
