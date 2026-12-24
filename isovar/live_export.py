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

"""Reusable live-run configuration and replayable RNA/table export writers (#947)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass, field, replace
import os
from pathlib import Path
from types import MappingProxyType
from typing import Any

from varcode import (
    DEFAULT_GERMLINE_OVERLAP,
    DEFAULT_GERMLINE_WINDOW_BP,
    DNAAnnotation,
)

from .default_parameters import (
    DEFAULT_FILTER_FLAGS,
    DEFAULT_FILTER_THRESHOLDS,
    DEFAULT_NC_ORF_CATALOG,
    DEFAULT_NUM_WORKERS,
    DEFAULT_SV_SOURCE_PROFILE,
    MAX_P_VALUE_FOR_PHASING,
    MIN_SHARED_FRAGMENTS_FOR_PHASING,
    NUM_RNA_DECOMPRESSION_THREADS,
    PHASING_ERROR_RATE,
)
from .dna_annotation import DNAAnnotationOptions, rna_nc_orf_catalog_scope
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .rna_candidates import RNACandidateSet, candidates_from_result, write_rna_candidates
from .variant_library_counts import VariantLibraryCounts

_EMPTY_THRESHOLDS: Mapping[str, Any] = MappingProxyType(dict(DEFAULT_FILTER_THRESHOLDS))


@dataclass(frozen=True, slots=True)
class IsovarRunConfig:
    """Immutable, reusable Isovar execution configuration for CLI and embedded callers.

    Captures all reconstruction, filtering, phasing, ncORF, SV, and Varcode
    DNA annotation settings in one value object so standalone ``isovar run``
    and embedded callers (such as Topiary and Vaxrank) execute with identical
    options and record their exact effective retention policy on replayable
    exports.
    """

    read_collector: ReadCollector = field(default_factory=ReadCollector)
    protein_sequence_creator: ProteinSequenceCreator = field(
        default_factory=ProteinSequenceCreator
    )
    filter_thresholds: Mapping[str, Any] = field(default_factory=lambda: _EMPTY_THRESHOLDS)
    filter_flags: tuple[str, ...] = tuple(DEFAULT_FILTER_FLAGS)
    nc_orf_catalog: Any = DEFAULT_NC_ORF_CATALOG
    min_shared_fragments_for_phasing: int = MIN_SHARED_FRAGMENTS_FOR_PHASING
    phasing_error_rate: float = PHASING_ERROR_RATE
    max_p_value_for_phasing: float = MAX_P_VALUE_FOR_PHASING
    phasing_error_rates: Mapping[Any, tuple[float, float]] | None = None
    sv_source_profile: str = DEFAULT_SV_SOURCE_PROFILE
    sv_options: Mapping[str, Any] | None = None
    decompression_threads: int = NUM_RNA_DECOMPRESSION_THREADS
    num_workers: int = DEFAULT_NUM_WORKERS
    germline_window_bp: int | None = DEFAULT_GERMLINE_WINDOW_BP
    germline_overlap: str = DEFAULT_GERMLINE_OVERLAP
    dna_annotation_options: DNAAnnotationOptions | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.filter_thresholds, MappingProxyType):
            object.__setattr__(
                self,
                "filter_thresholds",
                MappingProxyType(dict(self.filter_thresholds)),
            )
        object.__setattr__(self, "filter_flags", tuple(self.filter_flags))
        if self.sv_options is not None and not isinstance(self.sv_options, MappingProxyType):
            object.__setattr__(self, "sv_options", MappingProxyType(dict(self.sv_options)))
        if self.dna_annotation_options is not None:
            object.__setattr__(
                self,
                "dna_annotation_options",
                DNAAnnotationOptions.coerce(self.dna_annotation_options),
            )

    def retention_policy(self) -> dict[str, Any]:
        """Return an explicit, JSON-serializable summary of hypothesis retention limits."""
        settings = self.protein_sequence_creator.settings()
        limit = settings["max_protein_sequences_per_variant"]
        nc_disabled = self.nc_orf_catalog is None or self.nc_orf_catalog is False or (
            isinstance(self.nc_orf_catalog, str)
            and self.nc_orf_catalog.strip().lower() in ("none", "false")
        )
        return {
            "max_protein_sequences_per_variant": limit,
            "retains_all_protein_sequences": limit == 0,
            "distinct_frame_safeguard": True,
            "min_protein_sequence_support_fraction": settings[
                "min_protein_sequence_support_fraction"
            ],
            "protein_sequence_length": settings["protein_sequence_length"],
            "protein_context_peptide_length": settings["protein_context_peptide_length"],
            "protein_sequence_preference": settings["protein_sequence_preference"],
            "variant_sequence_assembly": settings["variant_sequence_assembly"],
            "nc_orf_catalog": (
                None
                if nc_disabled
                else (
                    str(self.nc_orf_catalog)
                    if isinstance(self.nc_orf_catalog, (str, Path))
                    else type(self.nc_orf_catalog).__qualname__
                )
            ),
            "sv_exploratory_orfs": bool(
                (self.sv_options or {}).get("include_exploratory_orfs", False)
            ),
        }

    def to_metadata(self, *, genomes: Sequence[Any] = ()) -> dict[str, Any]:
        """Serialize effective settings, limits, and catalog identity for replayable exports."""
        unique_genomes = list({id(g): g for g in genomes if g is not None}.values())
        catalog_scopes = [
            rna_nc_orf_catalog_scope(self.nc_orf_catalog, genome) for genome in unique_genomes
        ]
        meta: dict[str, Any] = {
            "retention_policy": self.retention_policy(),
            "protein_sequence_settings": self.protein_sequence_creator.settings(),
            "read_collector": self.read_collector.collection_parameters(),
            "filter_thresholds": dict(self.filter_thresholds),
            "filter_flags": list(self.filter_flags),
            "phasing": {
                "min_shared_fragments_for_phasing": self.min_shared_fragments_for_phasing,
                "phasing_error_rate": self.phasing_error_rate,
                "max_p_value_for_phasing": self.max_p_value_for_phasing,
                "has_calibrated_locus_rates": bool(self.phasing_error_rates),
            },
            "sv_source_profile": self.sv_source_profile,
            "sv_options": dict(self.sv_options) if self.sv_options else {},
            "germline_window_bp": self.germline_window_bp,
            "germline_overlap": self.germline_overlap,
        }
        if catalog_scopes:
            meta["nc_orf_catalog"] = catalog_scopes
        return meta

    def to_run_isovar_kwargs(self) -> dict[str, Any]:
        """Return keyword arguments matching :func:`isovar.run_isovar`."""
        kwargs: dict[str, Any] = {
            "read_collector": self.read_collector,
            "protein_sequence_creator": self.protein_sequence_creator,
            "filter_thresholds": dict(self.filter_thresholds),
            "filter_flags": list(self.filter_flags),
            "min_shared_fragments_for_phasing": self.min_shared_fragments_for_phasing,
            "phasing_error_rate": self.phasing_error_rate,
            "max_p_value_for_phasing": self.max_p_value_for_phasing,
            "phasing_error_rates": (
                dict(self.phasing_error_rates)
                if self.phasing_error_rates is not None
                else None
            ),
            "nc_orf_catalog": self.nc_orf_catalog,
            "sv_source_profile": self.sv_source_profile,
            "sv_options": dict(self.sv_options) if self.sv_options else None,
            "decompression_threads": self.decompression_threads,
            "num_workers": self.num_workers,
            "germline_window_bp": self.germline_window_bp,
            "germline_overlap": self.germline_overlap,
        }
        if self.dna_annotation_options is not None:
            kwargs["dna_annotation_options"] = self.dna_annotation_options
        return kwargs

    @classmethod
    def from_args(cls, args: Any, variants: Any = None) -> IsovarRunConfig:
        """Build an :class:`IsovarRunConfig` from parsed Isovar CLI arguments."""
        from .cli.filter_args import filter_threshold_dict_from_args
        from .cli.main_args import (
            dna_annotation_options_from_args,
            nc_orf_catalog_from_args,
            phasing_parameters_from_args,
        )
        from .cli.protein_sequence_args import (
            protein_sequence_creator_from_args,
            sv_kwargs_from_args,
        )
        from .cli.rna_args import read_collector_from_args

        loaded_variants = () if variants is None else variants
        phasing = phasing_parameters_from_args(args, loaded_variants)
        sv_kwargs = sv_kwargs_from_args(args, loaded_variants)
        dna_options, _ = dna_annotation_options_from_args(args, loaded_variants)
        has_dna_override = (
            dna_options.extra_orfs is not None
            or dna_options.annotator is not None
            or dna_options.raise_on_error is not None
            or getattr(args, "output_effects_json", None) is not None
        )
        germline_window = getattr(args, "germline_window_bp", DEFAULT_GERMLINE_WINDOW_BP)
        if isinstance(germline_window, str) and germline_window.strip().lower() == "all":
            germline_window = None
        return cls(
            read_collector=read_collector_from_args(args),
            protein_sequence_creator=protein_sequence_creator_from_args(args),
            filter_thresholds=filter_threshold_dict_from_args(args),
            nc_orf_catalog=nc_orf_catalog_from_args(args),
            phasing_error_rate=phasing["phasing_error_rate"],
            max_p_value_for_phasing=phasing["max_p_value_for_phasing"],
            phasing_error_rates=phasing["phasing_error_rates"],
            sv_options=sv_kwargs.get("sv_options"),
            decompression_threads=getattr(
                args, "num_rna_decompression_threads", NUM_RNA_DECOMPRESSION_THREADS
            ),
            num_workers=getattr(args, "num_workers", DEFAULT_NUM_WORKERS),
            germline_window_bp=germline_window,
            germline_overlap=getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP),
            dna_annotation_options=dna_options if has_dna_override else None,
        )


@dataclass(frozen=True, slots=True)
class IsovarLiveExport:
    """Combined results, optional replayable candidate set, table, and written paths from one run."""

    results: list[Any]
    candidate_set: RNACandidateSet | None = None
    dataframe: Any = None
    dna_annotation: DNAAnnotation | None = None
    phase_refined_annotation: DNAAnnotation | None = None
    written_files: Mapping[str, Path] = field(default_factory=lambda: MappingProxyType({}))


def _infer_retention_policy_from_results(results: Sequence[Any]) -> dict[str, Any] | None:
    for item in results:
        settings = getattr(item, "protein_sequence_settings", None)
        if isinstance(settings, Mapping) and "max_protein_sequences_per_variant" in settings:
            limit = settings["max_protein_sequences_per_variant"]
            return {
                "max_protein_sequences_per_variant": limit,
                "retains_all_protein_sequences": limit == 0,
                "distinct_frame_safeguard": True,
                "min_protein_sequence_support_fraction": settings.get(
                    "min_protein_sequence_support_fraction"
                ),
                "protein_sequence_length": settings.get("protein_sequence_length"),
                "protein_context_peptide_length": settings.get(
                    "protein_context_peptide_length"
                ),
                "protein_sequence_preference": settings.get("protein_sequence_preference"),
                "variant_sequence_assembly": settings.get("variant_sequence_assembly"),
            }
    return None


def build_live_candidate_set(
    results: Sequence[Any],
    *,
    sample_id: str | None = None,
    source: str | None = None,
    config: IsovarRunConfig | None = None,
    library_ids: Sequence[str] | None = None,
    library_counts: VariantLibraryCounts | None = None,
    filter_thresholds: Mapping[str, Any] | None = None,
    read_collector: ReadCollector | None = None,
    alignment_header: Any = None,
) -> RNACandidateSet:
    """Build a replayable unified :class:`RNACandidateSet` from live ``IsovarResult`` objects.

    Preserves small variants, attached ncORFs, attached SVs, explicit
    unresolved/empty/failed events, scoped sample/library identities, effective
    retention policy, and catalog provenance without modifying ``results``.
    """
    effective_collector = (
        read_collector
        if read_collector is not None
        else (config.read_collector if config is not None else None)
    )
    effective_thresholds = (
        dict(filter_thresholds)
        if filter_thresholds is not None
        else (dict(config.filter_thresholds) if config is not None else None)
    )
    export_kwargs: dict[str, Any] = {}
    if effective_collector is not None:
        export_kwargs["read_collector"] = effective_collector
    if effective_thresholds is not None:
        export_kwargs["filter_thresholds"] = effective_thresholds
    if alignment_header is not None:
        export_kwargs["alignment_header"] = alignment_header

    candidate_set = candidates_from_result(
        list(results),
        sample_id=sample_id,
        source=source,
        library_counts=library_counts,
        **export_kwargs,
    )

    inferred_lib_ids: list[tuple[str, ...]] = []
    for item in results:
        libs = getattr(item, "library_ids", None)
        if libs:
            tup = tuple(libs)
            if tup not in inferred_lib_ids:
                inferred_lib_ids.append(tup)
    if library_ids is not None:
        resolved_libs: list[str] | None = list(library_ids)
    elif len(inferred_lib_ids) == 1:
        resolved_libs = list(inferred_lib_ids[0])
    else:
        resolved_libs = None

    metadata = deepcopy(candidate_set.metadata)
    if config is not None:
        genomes = [
            getattr(getattr(item, "variant", None), "genome", None)
            for item in results
            if getattr(getattr(item, "variant", None), "genome", None) is not None
        ]
        run_meta = config.to_metadata(genomes=genomes)
        metadata["retention_policy"] = run_meta["retention_policy"]
        metadata["run_settings"] = run_meta
    else:
        inferred_policy = _infer_retention_policy_from_results(results)
        if inferred_policy is not None:
            metadata["retention_policy"] = inferred_policy
    if resolved_libs is not None:
        metadata["library_ids"] = resolved_libs

    return replace(candidate_set, metadata=metadata)


def write_live_exports(
    results: Sequence[Any],
    *,
    table_path: str | os.PathLike[str] | None = None,
    rna_candidates_path: str | os.PathLike[str] | None = None,
    write_rna_candidates_tsv: bool = False,
    sample_id: str | None = None,
    source: str | None = None,
    config: IsovarRunConfig | None = None,
    library_ids: Sequence[str] | None = None,
    library_counts: VariantLibraryCounts | None = None,
    output_columns: Sequence[str] | None = None,
    sv_review: bool = False,
    alignment_header: Any = None,
    build_candidate_set: bool = False,
    build_dataframe: bool = False,
) -> tuple[RNACandidateSet | None, Any, dict[str, Path]]:
    """Write optional variant table and/or replayable ``RNACandidateSet`` from one live run.

    Reusable across ``isovar run``, Topiary, and Vaxrank so standalone and
    embedded runs emit identical replayable native RNA evidence without
    altering which hypotheses feed ranking.
    """
    from .cli.output_args import table_separator_for_path
    from .dataframe_helpers import isovar_results_to_dataframe, sv_review_dataframe

    written: dict[str, Path] = {}
    candidate_set: RNACandidateSet | None = None
    dataframe = None

    if rna_candidates_path is not None or build_candidate_set:
        candidate_set = build_live_candidate_set(
            results,
            sample_id=sample_id,
            source=source,
            config=config,
            library_ids=library_ids,
            library_counts=library_counts,
            alignment_header=alignment_header,
        )
        if rna_candidates_path is not None:
            paths = write_rna_candidates(
                candidate_set,
                Path(rna_candidates_path),
                write_tsv=write_rna_candidates_tsv,
            )
            for kind, out_file in paths.items():
                written[f"rna_candidates_{kind}"] = out_file

    if table_path is not None or build_dataframe:
        dataframe = sv_review_dataframe(results) if sv_review else isovar_results_to_dataframe(results)
        if library_counts is not None and not sv_review:
            dataframe = library_counts.add_to_dataframe(dataframe)
        if output_columns is not None and len(output_columns) > 0:
            missing = [col for col in output_columns if col not in set(dataframe.columns)]
            if missing:
                raise ValueError(
                    "Unknown output_columns %s; valid columns: %s"
                    % (", ".join(missing), ", ".join(dataframe.columns))
                )
            dataframe = dataframe[list(output_columns)]
        if table_path is not None:
            text = os.fspath(table_path)
            if text != "-":
                out_table = Path(text).expanduser()
                out_table.parent.mkdir(parents=True, exist_ok=True)
                dataframe.to_csv(
                    out_table,
                    sep=table_separator_for_path(out_table),
                    index=False,
                    float_format="%.6g",
                    lineterminator="\n",
                )
                written["table"] = out_table

    return candidate_set, dataframe, written


def _default_source_label(alignment_file: Any, explicit_source: str | None) -> str:
    if explicit_source is not None:
        if not isinstance(explicit_source, str) or not explicit_source.strip():
            raise ValueError(f"source must be a nonempty string or None, got {explicit_source!r}")
        return explicit_source.strip()
    if isinstance(alignment_file, (str, os.PathLike)):
        return os.fspath(alignment_file)
    raw_name = getattr(alignment_file, "filename", None)
    if isinstance(raw_name, bytes):
        raw_name = raw_name.decode("utf-8", errors="replace")
    return str(raw_name) if raw_name else "rna"


def run_isovar_with_exports(
    variants,
    alignment_file,
    *,
    config: IsovarRunConfig | None = None,
    sample_id: str | None = None,
    source: str | None = None,
    library_ids: Sequence[str] | None = None,
    library_counts: VariantLibraryCounts | None = None,
    germline_variants=None,
    sv_variants=None,
    sv_genome=None,
    transcript_id_whitelist=None,
    reference_filename=None,
    normal_bam=None,
    normal_cram_reference=None,
    table_path: str | os.PathLike[str] | None = None,
    rna_candidates_path: str | os.PathLike[str] | None = None,
    write_rna_candidates_tsv: bool = False,
    output_varcode_effects: str | os.PathLike[str] | None = None,
    output_phase_refined_effects: str | os.PathLike[str] | None = None,
    output_columns: Sequence[str] | None = None,
    sv_review: bool = False,
    retain_rna_assessment: bool | None = None,
    build_candidate_set: bool | None = None,
    build_dataframe: bool = False,
    capture_dna_annotation: bool = False,
) -> IsovarLiveExport:
    """Execute one Isovar run and optionally export the variant table, RNA candidates, and DNA effects.

    Parameters
    ----------
    variants : varcode.VariantCollection, iterable, or path-like
        Somatic variants (small variants and/or structural variants).
    alignment_file : pysam.AlignmentFile, SampleGroup, PooledAlignmentFiles, or path-like
        Tumor RNA alignments.
    config : IsovarRunConfig or None, optional
        Reusable run configuration. Defaults to :class:`IsovarRunConfig`.
    sample_id, source : str or None, optional
        Sample and read-set scope applied consistently from collection through
        every export. Defaults match ``run_isovar`` (inferred from
        ``SampleGroup``/``PooledAlignmentFiles`` or ``"sample"`` and the
        alignment filename).
    rna_candidates_path : path-like or None, optional
        Optional ``.json`` or ``.json.gz`` destination for the replayable
        unified :class:`RNACandidateSet`.
    table_path : path-like or None, optional
        Optional ``.csv`` or ``.tsv`` destination for the per-variant table.
    output_varcode_effects, output_phase_refined_effects : path-like or None, optional
        Optional paths for Varcode ``varcode.dna.v1`` archives (#946).

    Returns
    -------
    IsovarLiveExport
        Live ``IsovarResult`` list, optional ``RNACandidateSet``, optional
        ``DataFrame``, optional ``DNAAnnotation`` objects, and written paths.
    """
    from .main import execute_isovar_run
    from .sample_manifest import PooledAlignmentFiles, SampleGroup

    effective_config = config if config is not None else IsovarRunConfig()
    want_candidates = (
        rna_candidates_path is not None if build_candidate_set is None else bool(build_candidate_set)
    )
    effective_retain_assessment = (
        want_candidates if retain_rna_assessment is None else bool(retain_rna_assessment)
    )

    resolved_sample = sample_id
    if resolved_sample is None and isinstance(alignment_file, (SampleGroup, PooledAlignmentFiles)):
        resolved_sample = alignment_file.sample_id
    if resolved_sample is None and library_counts is not None:
        resolved_sample = library_counts.sample_id
    effective_sample = resolved_sample or "sample"
    effective_source = _default_source_label(alignment_file, source)

    results, dna_annotation, phase_refined_annotation = execute_isovar_run(
        variants=variants,
        alignment_file=alignment_file,
        transcript_id_whitelist=transcript_id_whitelist,
        germline_variants=germline_variants,
        sv_variants=sv_variants,
        sv_genome=sv_genome,
        sample_id=resolved_sample,
        library_ids=library_ids,
        reference_filename=reference_filename,
        library_counts=library_counts,
        retain_rna_assessment=effective_retain_assessment,
        normal_bam=normal_bam,
        normal_cram_reference=normal_cram_reference,
        source=effective_source,
        output_varcode_effects=output_varcode_effects,
        output_phase_refined_effects=output_phase_refined_effects,
        capture_dna_annotation=capture_dna_annotation,
        **effective_config.to_run_isovar_kwargs(),
    )

    candidate_set, dataframe, written = write_live_exports(
        results,
        table_path=table_path,
        rna_candidates_path=rna_candidates_path,
        write_rna_candidates_tsv=write_rna_candidates_tsv,
        sample_id=effective_sample,
        source=effective_source,
        config=effective_config,
        library_ids=library_ids,
        library_counts=library_counts,
        output_columns=output_columns,
        sv_review=sv_review,
        build_candidate_set=want_candidates,
        build_dataframe=build_dataframe,
    )
    if output_varcode_effects is not None:
        written["varcode_effects_json"] = Path(output_varcode_effects).expanduser()
    if output_phase_refined_effects is not None:
        written["phase_refined_effects_json"] = Path(output_phase_refined_effects).expanduser()

    return IsovarLiveExport(
        results=results,
        candidate_set=candidate_set,
        dataframe=dataframe,
        dna_annotation=dna_annotation,
        phase_refined_annotation=phase_refined_annotation,
        written_files=MappingProxyType(written),
    )
