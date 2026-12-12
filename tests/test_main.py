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
    # B16 test data has 2/4 variants with enough coverage
    # to translate protein sequences
    assert df["passes_all_filters"].sum() == 2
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
    import isovar.main as main_mod
    import isovar.ncorf_catalog as ncorf_mod
    from isovar.filtering import apply_filters

    # Variant on chr12 with zero alt reads in the tiny B16 mouse/chr12 BAM.
    zero_alt_variant = Variant("12", 65857041, "G", "T", genome=ensembl_grch38)
    bam = data_path("data/cancer-wgs-primary.chr12.bam")

    real_top_effect = main_mod.top_varcode_effect
    calls = []

    def counting_top_effect(*args, **kwargs):
        calls.append(kwargs.get("variant") or args[0])
        return real_top_effect(*args, **kwargs)

    monkeypatch.setattr(main_mod, "top_varcode_effect", counting_top_effect)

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
