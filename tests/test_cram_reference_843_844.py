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

"""Regression tests for openvax/isovar#843 and #844 (CRAM reference forwarding & auto-resolution)."""

import json
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest
from varcode import Variant

from isovar import LibraryInput, SampleGroup, SampleManifest, run_isovar, run_isovar_samples
from isovar.alignment_open import resolve_cram_reference
from isovar.cli.main_args import make_isovar_arg_parser
from isovar.cli.rna_args import alignment_file_from_args
from isovar.rna_library import original_library_context, prepare_rna_library
from isovar.read_collector import ReadCollector
from isovar.sample_manifest import sample_allele_counts_to_dataframe


def _make_detached_cram(tmp_path: Path, *, contig: str = "1") -> tuple[Path, Path, Variant, Variant]:
    """Create a CRAM + .crai whose header UR: points to a removed path, plus the moved FASTA."""
    # 240-bp synthetic contig with two alt SNVs at 1-based pos 60 (A>G) and 140 (C>T).
    ref_bases = list("ACGT" * 60)
    ref_bases[59] = "A"
    ref_bases[139] = "C"
    ref_seq = "".join(ref_bases)

    orig_fa = tmp_path / "build_machine_ref.fa"
    orig_fa.write_text(f">{contig}\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(orig_fa))

    cram_path = tmp_path / "sample.cram"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": contig, "LN": len(ref_seq)}],
    }

    alt_seq1 = list(ref_seq[30:100])
    alt_seq1[59 - 30] = "G"
    alt_seq2 = list(ref_seq[110:180])
    alt_seq2[139 - 110] = "T"

    with pysam.AlignmentFile(
        str(cram_path), "wc", header=header, reference_filename=str(orig_fa)
    ) as writer:
        for i in range(4):
            seg = pysam.AlignedSegment(writer.header)
            seg.query_name = f"v1_read_{i}"
            seg.query_sequence = "".join(alt_seq1)
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 30
            seg.mapping_quality = 60
            seg.cigartuples = [(0, len(alt_seq1))]
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(alt_seq1))
            writer.write(seg)
        for i in range(4):
            seg = pysam.AlignedSegment(writer.header)
            seg.query_name = f"v2_read_{i}"
            seg.query_sequence = "".join(alt_seq2)
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 110
            seg.mapping_quality = 60
            seg.cigartuples = [(0, len(alt_seq2))]
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(alt_seq2))
            writer.write(seg)

    pysam.index(str(cram_path))

    # Move reference FASTA away so the @SQ UR: stored inside the CRAM header is broken.
    moved_fa = tmp_path / "local_ref.fa"
    orig_fa.rename(moved_fa)
    Path(f"{orig_fa}.fai").rename(Path(f"{moved_fa}.fai"))

    v1 = Variant(contig, 60, "A", "G", genome=None, normalize_contig_names=False)
    v2 = Variant(contig, 140, "C", "T", genome=None, normalize_contig_names=False)
    return cram_path, moved_fa, v1, v2


def test_alignment_file_from_args_forwards_genome_fasta_and_cram_reference(tmp_path, monkeypatch):
    """#843 & #844: alignment_file_from_args decodes detached CRAM via --genome-fasta or --cram-reference."""
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "empty_ref_cache"))
    cram_path, moved_fa, _, _ = _make_detached_cram(tmp_path)

    # Confirm the CRAM actually fails without a reference path when UR: is dead and REF_PATH is empty.
    with pysam.AlignmentFile(str(cram_path), "rc") as broken:
        with pytest.raises(OSError):
            list(broken.fetch("1", 30, 100))

    parser = make_isovar_arg_parser()

    # 1. --genome-fasta alone fixes #843.
    args_gf = parser.parse_args(["--bam", str(cram_path), "--genome-fasta", str(moved_fa)])
    with alignment_file_from_args(args_gf) as af:
        assert af.is_cram
        assert len(list(af.fetch("1", 30, 100))) == 4

    # 2. --cram-reference overrides a non-matching/missing --genome-fasta (#844).
    wrong_fa = tmp_path / "wrong.fa"
    wrong_fa.write_text(">1\n" + "T" * 240 + "\n", encoding="utf-8")
    pysam.faidx(str(wrong_fa))
    args_cr = parser.parse_args([
        "--bam", str(cram_path),
        "--genome-fasta", str(wrong_fa),
        "--cram-reference", str(moved_fa),
    ])
    with alignment_file_from_args(args_cr) as af:
        assert af.is_cram
        reads = list(af.fetch("1", 30, 100))
        assert len(reads) == 4
        assert reads[0].query_sequence[59 - 30] == "G"


def test_run_isovar_cram_reference_serial_and_parallel(tmp_path, monkeypatch):
    """#844: run_isovar forwards reference_filename in serial, num_workers=2, and open-handle paths."""
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "empty_ref_cache"))
    cram_path, moved_fa, v1, v2 = _make_detached_cram(tmp_path)

    # Serial path from CRAM path + explicit reference_filename
    serial = run_isovar(
        variants=[v1, v2],
        alignment_file=cram_path,
        reference_filename=moved_fa,
        nc_orf_catalog=None,
        num_workers=1,
    )
    assert [r.num_alt_reads for r in serial] == [4, 4]

    # Parallel path (num_workers=2) from CRAM path + explicit reference_filename
    parallel = run_isovar(
        variants=[v1, v2],
        alignment_file=cram_path,
        reference_filename=moved_fa,
        nc_orf_catalog=None,
        num_workers=2,
    )
    assert [r.num_alt_reads for r in parallel] == [4, 4]

    # Parallel path (num_workers=2) from an already-open CRAM handle carrying reference_filename
    with pysam.AlignmentFile(str(cram_path), "rc", reference_filename=str(moved_fa)) as open_cram:
        parallel_handle = run_isovar(
            variants=[v1, v2],
            alignment_file=open_cram,
            nc_orf_catalog=None,
            num_workers=2,
        )
    assert [r.num_alt_reads for r in parallel_handle] == [4, 4]


def test_resolve_cram_reference_falls_back_to_installed_genome_fasta(tmp_path):
    """Auto-resolve installed genome.genome_fasta_path for .cram without triggering downloads."""
    fasta = tmp_path / "installed.fa"
    fasta.write_text(">1\nACGT\n", encoding="utf-8")
    fake_genome = SimpleNamespace(genome_fasta_path=str(fasta))

    assert resolve_cram_reference(tmp_path / "sample.cram", genome=fake_genome) == str(fasta)
    # Non-CRAM paths do not needlessly forward genome_fasta_path
    assert resolve_cram_reference(tmp_path / "sample.bam", genome=fake_genome) is None
    # Explicit reference_filename takes priority over genome_fasta and genome
    explicit = tmp_path / "explicit.fa"
    assert resolve_cram_reference(
        tmp_path / "sample.cram",
        reference_filename=explicit,
        genome_fasta=fasta,
        genome=fake_genome,
    ) == str(explicit)


def test_sample_manifest_and_group_open_cram_with_reference(tmp_path, monkeypatch):
    """#843 & #844: SampleGroup, LibraryInput, JSON/TSV manifests, and run_isovar_samples decode CRAM."""
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "empty_ref_cache"))
    cram_path, moved_fa, v1, v2 = _make_detached_cram(tmp_path)

    # 1. SampleGroup.open_alignments(reference_filename=...)
    group = SampleGroup(
        sample_id="tumor",
        libraries=(LibraryInput(sample_id="tumor", library_id="lib1", path=cram_path),),
    )
    with group.open_alignments(reference_filename=moved_fa) as af:
        assert af.is_cram
        assert len(list(af.fetch("1", 30, 100))) == 4

    # 2. LibraryInput with per-library reference_filename in JSON manifest
    manifest_json = tmp_path / "manifest.json"
    manifest_json.write_text(
        json.dumps([
            {
                "sample_id": "tumor",
                "library_id": "lib1",
                "path": str(cram_path),
                "cram_reference": str(moved_fa),
            }
        ]),
        encoding="utf-8",
    )
    loaded = SampleManifest.load(manifest_json)
    assert loaded.samples[0].libraries[0].reference_filename == moved_fa.resolve()

    results_by_sample = run_isovar_samples(
        variants=[v1, v2],
        manifest=loaded,
        nc_orf_catalog=None,
    )
    assert [r.num_alt_reads for r in results_by_sample["tumor"]] == [4, 4]

    # 3. sample_allele_counts_to_dataframe with manifest-level reference_filename
    df = sample_allele_counts_to_dataframe(
        variants=[v1, v2],
        manifest=SampleManifest.from_separate_samples([cram_path]),
        reference_filename=moved_fa,
    )
    assert list(df["num_alt_reads"]) == [4, 4]


def test_prepare_rna_library_and_original_library_context_support_cram(tmp_path, monkeypatch):
    """#844: prepare_rna_library and original_library_context handle CRAM inputs with reference_filename."""
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "empty_ref_cache"))
    cram_path, moved_fa, _, _ = _make_detached_cram(tmp_path)

    cache_dir = tmp_path / "rna_cache"
    collector = ReadCollector()
    prepared = prepare_rna_library(
        cram_path,
        cache_dir,
        read_collector=collector,
        reference_filename=moved_fa,
    )
    assert prepared.statistics["records_scanned"] == 8
    with prepared.open() as idx:
        assert len(list(idx.original_records())) == 8

    # Reusable library_index validates against an open CRAM handle for the same source
    with pysam.AlignmentFile(str(cram_path), "rc", reference_filename=str(moved_fa)) as open_cram:
        with prepared.open() as idx:
            with original_library_context(
                open_cram,
                collector,
                tmp_path / "ctx_reuse",
                library_index=idx,
                reference_name=None,
                read_filter_identity=None,
            ) as reused:
                assert reused is idx

        # Private temporary context also works directly from an open CRAM handle
        with original_library_context(
            open_cram,
            collector,
            tmp_path / "ctx_private",
            library_index=None,
            reference_name=None,
            read_filter_identity=None,
        ) as private_idx:
            assert private_idx.statistics["records_scanned"] == 8


def test_matched_cram_uses_its_own_fasta_and_leaves_tumor_counts_unchanged(tmp_path, monkeypatch):
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "empty_ref_cache"))
    normal, reference, first, second = _make_detached_cram(tmp_path)
    tumor = tmp_path / "tumor.bam"
    with pysam.AlignmentFile(str(tumor), "wb", header={"SQ": [{"SN": "1", "LN": 240}]}):
        pass
    pysam.index(str(tumor))
    results = run_isovar(
        [first, second], tumor, normal_bam=normal, normal_cram_reference=reference, nc_orf_catalog=None)
    assert [r.num_alt_reads for r in results] == [0, 0]
    assert [r.normal_rna.alt for r in results] == [4, 4]
    assert all(r.normal_rna.status == "alt_observed" for r in results)
