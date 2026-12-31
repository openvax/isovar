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

from isovar import ProteinSequenceCreator, run_isovar, isovar_results_to_dataframe
from isovar.cli.variant_sequences_args import make_variant_sequences_arg_parser
from isovar.variant_sequence_creator import VariantSequenceCreator
from isovar.cli.main_args import make_isovar_arg_parser, run_isovar_from_parsed_args
from pandas.testing import assert_frame_equal
from .testing_helpers import data_path


def test_isovar_main_to_dataframe():
    results = run_isovar(
        variants=data_path("data/b16.f10/b16.vcf"),
        alignment_file=data_path("data/b16.f10/b16.combined.sorted.bam"))
    df = isovar_results_to_dataframe(results)
    print(df)
    assert len(df) == 4
    # B16 test data has 3/4 variants with enough RNA coverage to translate
    # protein sequences (chr13 Klf6 p.E107fs, chr9, chrX; chr4 is unexpressed).
    assert df["passes_all_filters"].sum() == 3
    cli_args = make_isovar_arg_parser().parse_args([
        "--vcf", data_path("data/b16.f10/b16.vcf"),
        "--bam", data_path("data/b16.f10/b16.combined.sorted.bam"),
    ])
    cli_df = isovar_results_to_dataframe(run_isovar_from_parsed_args(cli_args))
    assert_frame_equal(cli_df, df)


def test_python_and_cli_enable_variant_sequence_assembly_by_default():
    protein_creator = ProteinSequenceCreator()
    variant_creator = VariantSequenceCreator()
    cli_args = make_variant_sequences_arg_parser().parse_args(["--bam", "unused.bam"])

    assert protein_creator.variant_sequence_assembly is True
    assert variant_creator.variant_sequence_assembly is True
    assert cli_args.variant_sequence_assembly is True


def test_cli_can_disable_variant_sequence_assembly():
    cli_args = make_variant_sequences_arg_parser().parse_args([
        "--bam", "unused.bam",
        "--disable-variant-sequence-assembly",
    ])

    assert cli_args.variant_sequence_assembly is False


def test_run_isovar_defers_predicted_effect_for_zero_alt_read_variants(monkeypatch):
    """Zero-alt-read variants avoid eager varcode effect prediction until accessed (#792)."""
    import pickle
    from types import SimpleNamespace
    import pytest
    from pyensembl import ensembl_grch38
    from varcode import Variant
    import isovar.ncorf_catalog as ncorf_mod
    import isovar.nomination_runner as runner_mod
    from isovar.filtering import apply_filters

    # Variant on chr12 with zero alt reads in the tiny B16 mouse/chr12 BAM.
    zero_alt_variant = Variant("12", 65857041, "A", "T", genome=ensembl_grch38)
    bam = data_path("data/cancer-wgs-primary.chr12.bam")

    real_top_effect = runner_mod.top_varcode_effect
    calls = []

    def counting_top_effect(*args, **kwargs):
        calls.append(kwargs.get("variant") or args[0])
        return real_top_effect(*args, **kwargs)

    monkeypatch.setattr(runner_mod, "top_varcode_effect", counting_top_effect)

    results = run_isovar([zero_alt_variant], bam, nc_orf_catalog=False)
    assert len(results) == 1
    res = results[0]
    assert res.num_alt_reads == 0
    # Zero varcode calls during run_isovar, passes_all_filters, cheap filter lookup,
    # cloning, or pickling.
    assert calls == []
    assert res.passes_all_filters is False
    assert res.filter_values["min_num_alt_reads"] is False
    assert res.filter_values["has_mutant_protein_sequence_from_rna"] is False
    cloned = res.clone()
    assert cloned.passes_all_filters is False
    restored = pickle.loads(pickle.dumps(res))
    assert restored.passes_all_filters is False
    assert calls == []

    # Invalid filter names still fail eagerly on deferred results.
    with pytest.raises(ValueError):
        apply_filters(res, filter_flags=["not_a_real_property"])
    with pytest.raises(ValueError):
        apply_filters(res, filter_thresholds={"bad_num_alt_reads": 1})
    assert calls == []

    # Accessing predicted_effect or a predicted_effect-dependent filter resolves lazily once.
    effect = restored.predicted_effect
    assert effect is not None
    assert len(calls) == 1
    assert restored.filter_values["has_protein_changing_predicted_effect"] == (
        bool(effect.modifies_protein_sequence)
    )
    assert len(calls) == 1

    # Full DataFrame export resolves cleanly and matches eager evaluation.
    df_lazy = isovar_results_to_dataframe(results)
    assert len(df_lazy) == 1
    assert df_lazy["predicted_effect"].iloc[0] == effect.short_description
    assert len(calls) == 2

    # Non-GRCh38 bundled ncORF lookup skips loading orfdata completely.
    def fail_load():
        raise AssertionError("orfdata should not be loaded for non-GRCh38 genomes")

    monkeypatch.setattr(ncorf_mod, "_bundled_catalog_and_index", fail_load)
    assert ncorf_mod.resolve_nc_orf_catalog(
        "bundled", genome=SimpleNamespace(reference_name="GRCh37", species="homo_sapiens")
    ) == (None, None)
    assert ncorf_mod.resolve_nc_orf_catalog(
        "bundled", genome=SimpleNamespace(reference_name="GRCm39", species="mus_musculus")
    ) == (None, None)


def test_run_isovar_closes_self_opened_alignment_file_and_keeps_caller_handle_open(monkeypatch):
    """run_isovar closes AlignmentFiles it opens (success & error), never caller-owned handles (#800)."""
    from pathlib import Path
    import pytest
    import isovar.main as main_mod

    class FakeAlignmentHandle:
        def __init__(self, path="fake.bam", threads=1):
            self.filename = path
            self.threads = threads
            self.entered = False
            self.exited = False
            self.closed = False

        def __enter__(self):
            self.entered = True
            return self

        def __exit__(self, exc_type, exc, tb):
            self.exited = True
            self.closed = True
            return False

        def close(self):
            self.closed = True

    class CloseOnlyHandle:
        def __init__(self, path="fake.bam", threads=1):
            self.filename = path
            self.closed = False

        def close(self):
            self.closed = True

    # 1. Path input (str and Path): opened by run_isovar -> closed on success and on exception.
    opened = []

    def fake_open(path, threads=1):
        handle = FakeAlignmentHandle(path, threads=threads)
        opened.append(handle)
        return handle

    monkeypatch.setattr(main_mod, "AlignmentFile", fake_open)
    assert run_isovar([], "fake.bam", nc_orf_catalog=False) == []
    assert len(opened) == 1 and opened[-1].entered and opened[-1].exited and opened[-1].closed

    assert run_isovar([], Path("fake2.bam"), nc_orf_catalog=False) == []
    assert len(opened) == 2 and opened[-1].entered and opened[-1].exited and opened[-1].closed

    # Close-only handle (without __enter__/__exit__) is also closed.
    close_only_opened = []

    def fake_open_close_only(path, threads=1):
        handle = CloseOnlyHandle(path, threads=threads)
        close_only_opened.append(handle)
        return handle

    monkeypatch.setattr(main_mod, "AlignmentFile", fake_open_close_only)
    assert run_isovar([], "fake3.bam", nc_orf_catalog=False) == []
    assert len(close_only_opened) == 1 and close_only_opened[0].closed

    # 2. Caller-owned handle: left open on success.
    caller_handle = FakeAlignmentHandle("caller.bam")
    assert run_isovar([], caller_handle, nc_orf_catalog=False) == []
    assert not caller_handle.entered and not caller_handle.exited and not caller_handle.closed

    # 3. Exception after opening: self-opened handle closes; caller-owned handle stays open.
    def boom(*args, **kwargs):
        raise RuntimeError("synthetic post-open failure")

    monkeypatch.setattr(main_mod, "AlignmentFile", fake_open)
    monkeypatch.setattr(main_mod, "ProteinSequenceCreator", boom)

    with pytest.raises(RuntimeError, match="synthetic post-open failure"):
        run_isovar([], "fake-err.bam")
    assert len(opened) == 3 and opened[-1].entered and opened[-1].exited and opened[-1].closed

    caller_err_handle = FakeAlignmentHandle("caller-err.bam")
    with pytest.raises(RuntimeError, match="synthetic post-open failure"):
        run_isovar([], caller_err_handle)
    assert not caller_err_handle.entered and not caller_err_handle.exited and not caller_err_handle.closed
