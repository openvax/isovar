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

"""Complete pre-selection Varcode DNA annotation and DNA vs RNA-refined provenance."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
import gzip
from pathlib import Path
from types import MappingProxyType
from typing import Any, Literal

from varcode import (
    DEFAULT_RAISE_ON_ERROR,
    DNAAnnotation,
    MolecularPhaseResolver,
    VariantCollection,
    annotate_variants,
)
from varcode.annotation import orf_scope
from varcode.extra_orfs import prepare_extra_orfs
from varcode.reference_metadata import reference_metadata

from .default_parameters import DEFAULT_NC_ORF_CATALOG
from .ncorf_catalog import is_nc_orf_catalog_disabled, resolve_nc_orf_catalog
from .read_phasing import IsovarReadPhasing

_EMPTY_SETTINGS: Mapping[str, Any] = MappingProxyType({})


def write_dna_annotation_archive(annotation: DNAAnnotation, output_path: str | Path) -> Path:
    """Write a ``varcode.DNAAnnotation`` JSON/JSON.gz archive with home expansion and parent creation (#997)."""
    dest = Path(output_path).expanduser()
    dest.parent.mkdir(parents=True, exist_ok=True)
    payload = annotation.to_json()
    if dest.suffix.lower() == ".gz":
        with gzip.open(dest, "wt", encoding="utf-8") as handle:
            handle.write(payload)
    else:
        dest.write_text(payload, encoding="utf-8")
    return dest


@dataclass(frozen=True, slots=True)
class DNAAnnotationOptions:
    """Resolved Varcode DNA annotation options shared across input and phased passes.

    Parameters
    ----------
    extra_orfs : optional
        Installed ORFdata evidence selection (``"all"``, sequence of evidence
        tags such as ``("ribosome", "ms")``), explicit ``ORFCatalog`` /
        ``TranscriptORF`` collection, or ``None`` (disabled by default).
    annotator : str or varcode.EffectAnnotator or None, optional
        Varcode annotator override. ``None`` uses Varcode's active default.
    raise_on_error : bool or None, optional
        Error handling policy matching :func:`varcode.annotate_variants`:
        ``None`` (default) retains missing-contig variants as ``Failure`` while
        propagating reference mismatches and other annotation errors; ``False``
        retains all annotation errors as ``Failure`` (``--skip-errors``);
        ``True`` raises on every error.
    input_settings : mapping, optional
        JSON-serializable input-loading settings recorded alongside the
        exported DNA archive.
    """

    extra_orfs: Any = None
    annotator: Any = None
    raise_on_error: bool | None = DEFAULT_RAISE_ON_ERROR
    input_settings: Mapping[str, Any] = field(default_factory=lambda: _EMPTY_SETTINGS)

    def __post_init__(self) -> None:
        if self.raise_on_error is not None and type(self.raise_on_error) is not bool:
            raise ValueError(
                f"raise_on_error must be True, False, or None; got {self.raise_on_error!r}"
            )
        if self.input_settings is None:
            object.__setattr__(self, "input_settings", _EMPTY_SETTINGS)
        elif not isinstance(self.input_settings, MappingProxyType):
            object.__setattr__(self, "input_settings", MappingProxyType(dict(self.input_settings)))

    def prepared_extra_orfs(self) -> Any:
        """Prepare ``extra_orfs`` once for reuse across variants and reannotation."""
        return prepare_extra_orfs(self.extra_orfs)

    def with_prepared_extra_orfs(self) -> DNAAnnotationOptions:
        """Return a copy whose ``extra_orfs`` has been prepared once."""
        prepared = self.prepared_extra_orfs()
        if prepared is self.extra_orfs:
            return self
        return DNAAnnotationOptions(
            extra_orfs=prepared,
            annotator=self.annotator,
            raise_on_error=self.raise_on_error,
            input_settings=self.input_settings,
        )

    def to_effect_kwargs(
        self,
        *,
        germline: Any = None,
        phase_resolver: Any = None,
    ) -> dict[str, Any]:
        """Return keyword arguments for ``VariantCollection.effects`` / ``Variant.effects``."""
        kwargs: dict[str, Any] = {"raise_on_error": self.raise_on_error}
        if germline is not None:
            kwargs["germline"] = germline
        if phase_resolver is not None:
            kwargs["phase_resolver"] = phase_resolver
        if self.extra_orfs is not None:
            kwargs["extra_orfs"] = self.prepared_extra_orfs()
        if self.annotator is not None:
            kwargs["annotator"] = self.annotator
        return kwargs

    @classmethod
    def coerce(cls, value: DNAAnnotationOptions | Mapping[str, Any] | None) -> DNAAnnotationOptions:
        """Coerce ``None``, a mapping, or an existing :class:`DNAAnnotationOptions`."""
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if isinstance(value, Mapping):
            allowed = {"extra_orfs", "annotator", "raise_on_error", "input_settings"}
            unknown = set(value) - allowed
            if unknown:
                raise ValueError(
                    "Unknown DNAAnnotationOptions keys: " + ", ".join(sorted(unknown))
                )
            return cls(
                extra_orfs=value.get("extra_orfs"),
                annotator=value.get("annotator"),
                raise_on_error=value.get("raise_on_error", DEFAULT_RAISE_ON_ERROR),
                input_settings=value.get("input_settings") or _EMPTY_SETTINGS,
            )
        raise TypeError(
            f"dna_annotation_options must be DNAAnnotationOptions, a mapping, or None; "
            f"got {type(value).__name__}"
        )


@dataclass(frozen=True, slots=True)
class IsovarRunEffects:
    """Live Isovar results paired with complete pre-selection and phase-refined DNA annotations.

    Parameters
    ----------
    results : list of IsovarResult
        Per-variant Isovar reconstruction results (identical to ``run_isovar``).
    dna_annotation : varcode.DNAAnnotation
        Complete, unfiltered ``stage="input"`` Varcode annotation across every
        input variant (including zero-ALT loci and ``Failure`` records).
    phase_refined_annotation : varcode.DNAAnnotation or None
        Separate ``stage="phase_refined"`` Varcode annotation evaluated with
        RNA read phasing when phasing refined any variant, or ``None`` when no
        phase refinement occurred.
    catalog_comparison : dict
        Comparison between Varcode's DNA ``extra_orfs`` scope and Isovar's RNA
        ``nc_orf_catalog`` scope.
    """

    results: list[Any]
    dna_annotation: DNAAnnotation
    phase_refined_annotation: DNAAnnotation | None = None
    catalog_comparison: dict[str, Any] | None = None


def coerce_variant_collection(variants: Any) -> VariantCollection:
    """Return a ``VariantCollection`` preserving existing source metadata when present."""
    if isinstance(variants, VariantCollection):
        return variants
    if variants is None:
        return VariantCollection([])
    if isinstance(variants, Iterable) and not isinstance(variants, (str, bytes)):
        return VariantCollection(list(variants))
    return VariantCollection([variants])


def rna_nc_orf_catalog_scope(nc_orf_catalog: Any, genome: Any) -> dict[str, Any]:
    """Describe Isovar's RNA ncORF reconstruction catalog scope for one genome."""
    ref = reference_metadata(genome) if genome is not None else {}
    disabled = is_nc_orf_catalog_disabled(nc_orf_catalog)
    requested = (
        None
        if disabled
        else (str(nc_orf_catalog) if isinstance(nc_orf_catalog, (str, Path)) else type(nc_orf_catalog).__qualname__)
    )
    if disabled:
        return {
            "reference_name": ref.get("reference_name"),
            "annotation_version": ref.get("annotation_version"),
            "requested": None,
            "status": "disabled",
            "catalog": None,
        }
    catalog, _ = resolve_nc_orf_catalog(nc_orf_catalog, genome=genome)
    if catalog is None:
        return {
            "reference_name": ref.get("reference_name"),
            "annotation_version": ref.get("annotation_version"),
            "requested": requested,
            "status": "unavailable",
            "catalog": None,
        }
    meta = getattr(catalog, "metadata", None)
    catalog_info: dict[str, Any] = {
        "genome_build": getattr(catalog, "genome_build", None),
        "species": getattr(catalog, "species", None),
        "num_records": len(getattr(catalog, "records", ())),
    }
    if isinstance(meta, Mapping):
        for key in ("name", "source", "release", "version"):
            if key in meta and meta[key] is not None:
                catalog_info[key] = meta[key]
    return {
        "reference_name": ref.get("reference_name"),
        "annotation_version": ref.get("annotation_version"),
        "requested": requested,
        "status": "assessed",
        "catalog": catalog_info,
    }


def catalog_comparison_summary(
    *,
    genomes: Iterable[Any],
    prepared_extra_orfs: Any = None,
    nc_orf_catalog: Any = DEFAULT_NC_ORF_CATALOG,
) -> dict[str, Any]:
    """Compare Varcode's DNA ``extra_orfs`` scope against Isovar's RNA ``nc_orf_catalog`` scope.

    Parameters
    ----------
    genomes : iterable of pyensembl.Genome
        Distinct genome references present across the input variants.
    prepared_extra_orfs : optional
        Prepared Varcode ``extra_orfs`` object (from ``prepare_extra_orfs``) or ``None``.
    nc_orf_catalog : optional
        Isovar RNA ncORF catalog setting (default ``"bundled"``).

    Returns
    -------
    dict
        Structured per-reference comparison with explicit ``differences`` labels
        distinguishing DNA extra-ORF annotation from RNA ncORF reconstruction.
    """
    unique_genomes = list({id(g): g for g in genomes if g is not None}.values())
    dna_scopes: list[dict[str, Any]] = []
    rna_scopes: list[dict[str, Any]] = []
    differences: list[str] = []

    for genome in unique_genomes:
        ref = reference_metadata(genome)
        dna_raw = orf_scope(prepared_extra_orfs, genome)
        dna_entry = {
            "reference_name": ref.get("reference_name"),
            "annotation_version": ref.get("annotation_version"),
            **dna_raw,
        }
        rna_entry = rna_nc_orf_catalog_scope(nc_orf_catalog, genome)
        dna_scopes.append(dna_entry)
        rna_scopes.append(rna_entry)

        dna_status = dna_entry["status"]
        rna_status = rna_entry["status"]
        if dna_status != rna_status:
            differences.append(
                f"dna_extra_orfs_{dna_status}_while_rna_nc_orf_{rna_status}"
            )
        elif dna_status == "assessed":
            if dna_entry.get("evidence") not in (None, "all"):
                differences.append("dna_extra_orfs_evidence_filtered_while_rna_nc_orf_unfiltered")
            if isinstance(nc_orf_catalog, (str, Path)) and str(nc_orf_catalog) != "bundled":
                differences.append("custom_rna_nc_orf_catalog_source")

    return {
        "dna_extra_orfs": dna_scopes,
        "rna_nc_orf_catalog": rna_scopes,
        "differences": list(dict.fromkeys(differences)),
    }


def annotate_input_dna_effects(
    variants: Any,
    *,
    options: DNAAnnotationOptions | Mapping[str, Any] | None = None,
    germline: Any = None,
    phase_resolver: Any = None,
    stage: Literal["input", "phase_refined"] = "input",
    nc_orf_catalog: Any = DEFAULT_NC_ORF_CATALOG,
    output_effects_json: str | Path | None = None,
) -> DNAAnnotation:
    """Run Varcode's complete pre-selection DNA annotation pass and optional JSON archive.

    Delegates directly to :func:`varcode.annotate_variants` so every input
    variant (including zero-ALT loci and ``Failure`` records) retains its full
    transcript/ORF effect graph, settings, and catalog comparison provenance.

    Parameters
    ----------
    variants : varcode.VariantCollection or iterable
        Input somatic variants (small variants and/or structural variants).
    options : DNAAnnotationOptions or mapping or None, optional
        Resolved Varcode DNA annotation options (``extra_orfs``, ``annotator``,
        ``raise_on_error``, ``input_settings``).
    germline : varcode.GermlineContext or None, optional
        Matched patient germline context.
    phase_resolver : optional
        Optional phase resolver (used for ``stage="phase_refined"``).
    stage : {"input", "phase_refined"}, optional
        Annotation stage recorded in the archive (default ``"input"``).
    nc_orf_catalog : optional
        Isovar RNA ncORF catalog setting recorded alongside DNA ``extra_orfs``
        so differences between DNA and RNA catalogs are explicit.
    output_effects_json : str or Path or None, optional
        Optional path written by Varcode's shared ``varcode.dna.v1`` writer.

    Returns
    -------
    varcode.DNAAnnotation
        Complete unfiltered Varcode annotation and resolved settings.
    """
    collection = coerce_variant_collection(variants)
    opts = DNAAnnotationOptions.coerce(options).with_prepared_extra_orfs()
    genomes = [getattr(v, "genome", None) for v in collection]
    comparison = catalog_comparison_summary(
        genomes=genomes,
        prepared_extra_orfs=opts.extra_orfs,
        nc_orf_catalog=nc_orf_catalog,
    )
    merged_input_settings = dict(opts.input_settings)
    merged_input_settings["catalog_comparison"] = comparison
    return annotate_variants(
        collection,
        extra_orfs=opts.extra_orfs,
        germline=germline,
        phase_resolver=phase_resolver,
        annotator=opts.annotator,
        raise_on_error=opts.raise_on_error,
        stage=stage,
        input_settings=merged_input_settings,
        output_effects_json=output_effects_json,
    )


def annotate_phase_refined_dna_effects(
    variants: Any,
    results: Iterable[Any],
    *,
    options: DNAAnnotationOptions | Mapping[str, Any] | None = None,
    germline: Any = None,
    nc_orf_catalog: Any = DEFAULT_NC_ORF_CATALOG,
    output_effects_json: str | Path | None = None,
) -> DNAAnnotation:
    """Re-annotate input variants with Isovar RNA read phasing as a separate ``phase_refined`` pass.

    Reuses the exact same ``DNAAnnotationOptions`` (``extra_orfs``,
    ``annotator``, ``raise_on_error``, ``germline``) as the input pass while
    keeping ``stage="phase_refined"`` distinct from the original DNA baseline.
    """
    resolver = MolecularPhaseResolver(IsovarReadPhasing(list(results)))
    return annotate_input_dna_effects(
        variants,
        options=options,
        germline=germline,
        phase_resolver=resolver,
        stage="phase_refined",
        nc_orf_catalog=nc_orf_catalog,
        output_effects_json=output_effects_json,
    )


def run_isovar_with_dna_effects(
    variants,
    alignment_file,
    *,
    dna_annotation_options: DNAAnnotationOptions | Mapping[str, Any] | None = None,
    output_varcode_effects: str | Path | None = None,
    output_phase_refined_effects: str | Path | None = None,
    **run_isovar_kwargs: Any,
) -> IsovarRunEffects:
    """Run ``run_isovar`` while capturing complete pre-selection and phase-refined Varcode archives.

    Computes the unfiltered ``stage="input"`` :class:`varcode.DNAAnnotation`
    once before transcript selection or RNA phasing, reuses those exact effects
    during Isovar reconstruction without recomputing a second DNA annotation,
    and attaches a separate ``stage="phase_refined"`` archive whenever RNA
    phasing refines any predicted effect (or when
    ``output_phase_refined_effects`` is requested).
    """
    from .main import execute_isovar_run

    results, dna_annotation, phase_refined_annotation = execute_isovar_run(
        variants=variants,
        alignment_file=alignment_file,
        dna_annotation_options=dna_annotation_options,
        output_varcode_effects=output_varcode_effects,
        output_phase_refined_effects=output_phase_refined_effects,
        capture_dna_annotation=True,
        **run_isovar_kwargs,
    )
    assert dna_annotation is not None
    catalog_comparison = (dna_annotation.settings.get("input") or {}).get("catalog_comparison")
    return IsovarRunEffects(
        results=results,
        dna_annotation=dna_annotation,
        phase_refined_annotation=phase_refined_annotation,
        catalog_comparison=catalog_comparison,
    )
