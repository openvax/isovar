"""Single-library normalization of ordinary variant results (#112)."""

import json

import pandas as pd
import pysam
import pytest

from isovar.cli.isovar_main import isovar_results_dataframe_from_args, make_parser
from isovar.dataframe_helpers import isovar_results_to_dataframe
from isovar.read_collector import ReadCollector
from isovar.variant_library_counts import VariantLibraryCounts
from .test_sv_rna import HEADER, record, write_bam
from .testing_helpers import data_path


def scan(path, sample, **kwargs):
    with pysam.AlignmentFile(path) as bam:
        return VariantLibraryCounts.from_alignment(bam, ReadCollector(**kwargs), sample)


def test_eligible_segments_and_templates_follow_the_numerator_policy(tmp_path):
    def r(name, flag=0, **kwargs):
        return record(name, "1", 100, "10M", "A" * 10, flag, **kwargs)

    path = write_bam(tmp_path / "first.bam", [
        r("pair", 65), r("pair", 129), r("pair", 65 | 256), r("pair", 65 | 2048),
        r("pair", group="b"), r("secondary", 256), r("duplicate", 1024), r("qc", 512),
        r("low", mapq=1), r("unknown_qual", qualities=False),
    ])
    counts = scan(path, "first", min_mapping_quality=10, use_duplicate_reads=False,
                  use_secondary_alignments=False, use_reads_without_base_qualities=False)
    assert (counts.reads, counts.fragments) == (3, 2)
    policy = json.loads(counts.count_policy_json)
    assert policy["min_mapping_quality"] == 10
    assert policy["include_supplementary_alignments"] is True
    permissive = scan(path, "first", min_mapping_quality=0, use_duplicate_reads=True,
                      use_secondary_alignments=True, use_reads_without_base_qualities=True)
    assert (permissive.reads, permissive.fragments) == (7, 6)
    second = scan(write_bam(tmp_path / "second.bam", [r("pair")]), "second")
    assert (second.reads, second.fragments) == (1, 1)
    assert second.source != counts.source and second.sample_id != counts.sample_id


def test_empty_library_and_header_only_export(tmp_path):
    counts = scan(write_bam(tmp_path / "empty.bam", []), "empty")
    frame = isovar_results_to_dataframe([])
    assert counts.reads == counts.fragments == 0
    assert counts.add_to_dataframe(frame).empty
    raw = pd.DataFrame([{col: 0 for col in frame.columns}])
    row = counts.add_to_dataframe(raw).iloc[0]
    assert pd.isna(row.alt_reads_per_million) and pd.isna(row.alt_fragments_per_million)
    assert row.num_alt_reads == row.library_reads == 0
    assert "alt_reads_per_million" not in raw


def test_mixed_biological_samples_rejected(tmp_path):
    header = HEADER.to_dict()
    header["RG"] = [dict(ID="a", SM="tumor"), dict(ID="b", SM="normal")]
    path = write_bam(tmp_path / "mixed.bam", [], header=header)
    with pytest.raises(ValueError, match="SM values"):
        scan(path, "tumor")


def test_ordinary_variant_export_adds_unit_matched_rates(tmp_path):
    bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    args = ["--vcf", data_path("data/b16.f10/b16.vcf"), "--bam", bam]
    parser = make_parser()
    raw = isovar_results_dataframe_from_args(parser.parse_args(args))
    sample = "Tumor_B16_F10_0810_127A"
    frame = isovar_results_dataframe_from_args(parser.parse_args(args + ["--library-cpm", sample]))
    pd.testing.assert_frame_equal(frame[raw.columns], raw)
    assert set(frame.library_sample_id) == {sample} and len(frame) == 4
    for unit in ("reads", "fragments"):
        assert (frame[f"library_{unit}"] >= frame[f"num_total_{unit}"]).all()
        for allele in ("ref", "alt", "other", "total"):
            assert list(frame[f"{allele}_{unit}_per_million"]) == pytest.approx(
                frame[f"num_{allele}_{unit}"] * 1e6 / frame[f"library_{unit}"])


def test_cram_denominator_uses_eligible_templates(tmp_path):
    path = tmp_path / "library.cram"
    with pysam.AlignmentFile(path, "wc", header=HEADER, format_options=[b"no_ref=1"]) as writer:
        for flag in (65, 129):
            writer.write(record("pair", "1", 100, "10M", "A" * 10, flag))
    pysam.index(str(path))
    counts = scan(path, "tumor")
    assert (counts.reads, counts.fragments) == (2, 1)
