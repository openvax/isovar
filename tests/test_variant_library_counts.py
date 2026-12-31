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


def test_top_level_export():
    import isovar

    assert isovar.VariantLibraryCounts is VariantLibraryCounts


def test_partitioned_spill_matches_in_memory_and_cleans_scratch(tmp_path):
    def r(name, flag=0, **kwargs):
        return record(name, "1", 100, "10M", "A" * 10, flag, **kwargs)

    reads = []
    for i in range(40):
        reads.append(r(f"frag{i}", 65, group="a" if i % 2 == 0 else "b"))
        if i % 3 != 0:
            reads.append(r(f"frag{i}", 129, group="a" if i % 2 == 0 else "b"))
        if i % 5 == 0:
            reads.append(r(f"frag{i}", 65 | 2048, group="a" if i % 2 == 0 else "b"))
    path = write_bam(tmp_path / "many.bam", reads)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    collector = ReadCollector()
    with pysam.AlignmentFile(path) as bam:
        in_mem = VariantLibraryCounts.from_alignment(bam, collector, "tumor")
    with pysam.AlignmentFile(path) as bam:
        spilled = VariantLibraryCounts.from_alignment(
            bam, collector, "tumor", scratch_dir=scratch, in_memory_limit=3
        )
    assert spilled == in_mem
    assert list(scratch.iterdir()) == []


def test_unindexed_bam_supported_by_from_alignment(tmp_path):
    path = tmp_path / "unindexed.bam"
    with pysam.AlignmentFile(path, "wb", header=HEADER) as writer:
        writer.write(record("pair", "1", 100, "10M", "A" * 10, 65))
        writer.write(record("pair", "1", 100, "10M", "A" * 10, 129))
        writer.write(record("unmapped", "1", 100, "10M", "A" * 10, 4))
    counts = scan(path, "tumor")
    assert (counts.reads, counts.fragments) == (2, 1)


def test_strict_rg_and_sample_id_validation(tmp_path):
    # Partially labelled @RG SM is rejected.
    header = HEADER.to_dict()
    header["RG"] = [dict(ID="a", SM="tumor"), dict(ID="b")]
    path = write_bam(tmp_path / "partial_sm.bam", [], header=header)
    with pytest.raises(ValueError, match="missing SM"):
        scan(path, "tumor")

    # Multiple distinct @RG LB libraries under the same sample are rejected.
    header = HEADER.to_dict()
    header["RG"] = [dict(ID="a", SM="tumor", LB="lib1"), dict(ID="b", SM="tumor", LB="lib2")]
    path = write_bam(tmp_path / "multi_lb.bam", [], header=header)
    with pytest.raises(ValueError, match="multiple LB"):
        scan(path, "tumor")

    # Multiple lanes sharing the same SM and LB are accepted.
    header = HEADER.to_dict()
    header["RG"] = [dict(ID="lane1", SM="tumor", LB="lib1"), dict(ID="lane2", SM="tumor", LB="lib1")]
    path = write_bam(tmp_path / "multi_lane.bam", [], header=header)
    assert scan(path, "tumor").reads == 0

    # Leading/trailing whitespace in sample_id is rejected.
    for bad in ("", "  ", " tumor", "tumor "):
        with pytest.raises(ValueError, match="sample ID"):
            scan(path, bad)

    # Nonexistent scratch_dir fails fast even on an empty BAM.
    with pysam.AlignmentFile(path) as bam:
        with pytest.raises(ValueError, match="scratch_dir"):
            VariantLibraryCounts.from_alignment(
                bam, ReadCollector(), "tumor", scratch_dir=tmp_path / "missing"
            )


def test_instance_and_subclass_eligibility_overrides_rejected(tmp_path):
    path = write_bam(tmp_path / "one.bam", [record("r1", "1", 100, "10M", "A" * 10, 0)])

    class CustomCollector(ReadCollector):
        def alignment_filter_reason(self, read):
            return super().alignment_filter_reason(read)

    instance_override = ReadCollector()
    instance_override.alignment_filter_reason = lambda read: None

    for collector in (
        ReadCollector(read_filter=lambda read: True),
        CustomCollector(),
        instance_override,
    ):
        with pysam.AlignmentFile(path) as bam:
            with pytest.raises(ValueError, match="reproducible built-in"):
                VariantLibraryCounts.from_alignment(bam, collector, "tumor")


def test_rna_library_cache_reuse_matches_direct_scan(tmp_path):
    from isovar.cli.validation import CommandInputError
    from isovar.rna_library import prepare_rna_library

    bam_path = data_path("data/b16.f10/b16.combined.sorted.bam")
    vcf_path = data_path("data/b16.f10/b16.vcf")
    sample = "Tumor_B16_F10_0810_127A"
    cache_dir = tmp_path / "libcache"
    collector = ReadCollector()

    prepared = prepare_rna_library(bam_path, cache_dir, read_collector=collector)
    with pysam.AlignmentFile(bam_path) as bam:
        direct = VariantLibraryCounts.from_alignment(bam, collector, sample)
    from_prepared = VariantLibraryCounts.from_rna_library(prepared, collector, sample)
    with prepared.open() as index:
        from_index = VariantLibraryCounts.from_rna_library(index, collector, sample)
    assert from_prepared == from_index
    assert (from_prepared.reads, from_prepared.fragments) == (direct.reads, direct.fragments)
    assert from_prepared.read_groups_json == direct.read_groups_json
    assert from_prepared.count_policy_json == direct.count_policy_json

    # Mismatched eligibility policy is rejected.
    with pytest.raises(ValueError, match="eligibility differs"):
        VariantLibraryCounts.from_rna_library(
            prepared, ReadCollector(min_mapping_quality=20), sample
        )

    # CLI --library-cache and --scratch-dir require --library-cpm.
    parser = make_parser()
    base_args = ["--vcf", vcf_path, "--bam", bam_path]
    with pytest.raises(CommandInputError, match="--library-cache"):
        isovar_results_dataframe_from_args(
            parser.parse_args(base_args + ["--library-cache", str(cache_dir)])
        )
    with pytest.raises(CommandInputError, match="--scratch-dir"):
        isovar_results_dataframe_from_args(
            parser.parse_args(base_args + ["--scratch-dir", str(tmp_path)])
        )

    # CLI --library-cpm with --library-cache produces identical CPM rates.
    direct_df = isovar_results_dataframe_from_args(
        parser.parse_args(base_args + ["--library-cpm", sample])
    )
    cached_df = isovar_results_dataframe_from_args(
        parser.parse_args(base_args + ["--library-cpm", sample, "--library-cache", str(cache_dir)])
    )
    explicit = isovar_results_dataframe_from_args(
        parser.parse_args(base_args + ["--sample-id", sample, "--library-cpm",
                                       "--library-cpm-method", "exact", "--library-cache", str(cache_dir)])
    )
    assert set(explicit.library_denominator_basis) == {"aligned"}
    assert set(explicit.library_count_method) == {"exact_scan"}
    pd.testing.assert_frame_equal(explicit, cached_df)
    for col in direct_df.columns:
        if col == "library_source":
            continue
        pd.testing.assert_series_equal(cached_df[col], direct_df[col])


def test_variant_library_counts_validates_invariants_on_init_and_from_dict():
    """Regression for #935: reject malformed/negative counts without silent coercion."""
    for bad in (-2, -1, True, False, 1.7, 1.0, "2", None):
        with pytest.raises(ValueError):
            VariantLibraryCounts("A", "a.bam", "[]", "{}", bad, 1)
        with pytest.raises(ValueError):
            VariantLibraryCounts("A", "a.bam", "[]", "{}", 1, bad)
        with pytest.raises(ValueError):
            VariantLibraryCounts.from_dict({"sample_id": "A", "reads": bad, "fragments": 1})
        with pytest.raises(ValueError):
            VariantLibraryCounts.from_dict({"sample_id": "A", "reads": 1, "fragments": bad})

    for optional_field in (
        "total_reads",
        "total_fragments",
        "aligned_reads",
        "aligned_fragments",
        "unmapped_reads",
        "primary_duplicates",
    ):
        for bad in (-1, True, 1.5, "3"):
            with pytest.raises(ValueError):
                VariantLibraryCounts("A", "a.bam", "[]", "{}", 10, 5, **{optional_field: bad})
            with pytest.raises(ValueError):
                VariantLibraryCounts.from_dict(
                    {"sample_id": "A", "reads": 10, "fragments": 5, optional_field: bad}
                )

    for bad_rate in (-0.1, 1.1, float("nan"), float("inf"), True, "0.5"):
        with pytest.raises(ValueError):
            VariantLibraryCounts("A", "a.bam", "[]", "{}", 10, 5, mapping_rate=bad_rate)
        with pytest.raises(ValueError):
            VariantLibraryCounts.from_dict(
                {"sample_id": "A", "reads": 10, "fragments": 5, "mapping_rate": bad_rate}
            )

    with pytest.raises(ValueError):
        VariantLibraryCounts("A", "a.bam", "[]", "{}", 10, 5, denominator_basis="bogus")

    # Zero is a valid count with unavailable rates and lossless JSON round-trip.
    zero = VariantLibraryCounts.from_dict(
        {
            "sample_id": "A",
            "reads": 0,
            "fragments": 0,
            "total_reads": None,
            "total_fragments": None,
            "aligned_reads": 0,
            "aligned_fragments": 0,
            "mapping_rate": None,
        }
    )
    assert zero.normalize_counts(reads=1, fragments=1) == {
        "reads_per_million": None,
        "fragments_per_million": None,
        "aligned_reads_per_million": None,
        "aligned_fragments_per_million": None,
    }
    df = zero.add_to_dataframe(pd.DataFrame([{"num_alt_reads": 1, "num_alt_fragments": 1}]))
    assert pd.isna(df["alt_reads_per_million"].iloc[0])
    assert pd.isna(df["alt_fragments_per_million"].iloc[0])
    assert pd.isna(df["alt_aligned_reads_per_million"].iloc[0])
    assert pd.isna(df["alt_aligned_fragments_per_million"].iloc[0])

    roundtrip = VariantLibraryCounts.from_dict(json.loads(json.dumps(zero.to_dict())))
    assert roundtrip == zero

    # Positive counts match across scalar, table, and JSON round-trip.
    valid = VariantLibraryCounts.from_dict(
        {
            "sample_id": "A",
            "source": "a.bam",
            "reads": 10,
            "fragments": 5,
            "total_reads": 10,
            "total_fragments": 5,
            "aligned_reads": 8,
            "aligned_fragments": 4,
            "unmapped_reads": 2,
            "mapping_rate": 0.8,
            "unmapped_records_unavailable": False,
            "denominator_basis": "total",
        }
    )
    restored = VariantLibraryCounts.from_dict(json.loads(json.dumps(valid.to_dict())))
    assert restored == valid
    scalar = restored.normalize_counts(reads=2, fragments=1)
    table = restored.add_to_dataframe(pd.DataFrame([{"num_alt_reads": 2, "num_alt_fragments": 1}]))
    assert table["alt_reads_per_million"].iloc[0] == pytest.approx(scalar["reads_per_million"])
    assert table["alt_fragments_per_million"].iloc[0] == pytest.approx(scalar["fragments_per_million"])
    assert table["alt_aligned_reads_per_million"].iloc[0] == pytest.approx(
        scalar["aligned_reads_per_million"]
    )
    assert table["alt_aligned_fragments_per_million"].iloc[0] == pytest.approx(
        scalar["aligned_fragments_per_million"]
    )


@pytest.mark.parametrize("extra, message", [
    (["--library-cpm-method", "auto"], "requires --library-cpm"),
    (["--library-cpm-method", "exact"], "requires --library-cpm"),
    (["--library-cpm-method", "flagstat"], "requires --library-cpm"),
    (["--library-cpm", "S", "--library-cache", "cache", "--library-cpm-method", "flagstat"], "conflicts"),
    (["--library-cpm", "S", "--library-cache", "cache", "--scratch-dir", "."], "--scratch-dir"),
    (["--library-cpm", "S", "--library-cpm-method", "flagstat", "--scratch-dir", "."], "--scratch-dir"),
    (["--library-cpm"], "requires --sample-id"),
])
def test_invalid_cpm_combinations_fail_before_opening_inputs(extra, message):
    from isovar.cli.validation import CommandInputError

    args = make_parser().parse_args(["--vcf", "missing.vcf", "--bam", "missing.bam"] + extra)
    with pytest.raises(CommandInputError, match=message):
        isovar_results_dataframe_from_args(args)
