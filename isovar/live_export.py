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
import hashlib
import json
import math
from numbers import Real
import os
from pathlib import Path
from types import MappingProxyType
from typing import Any

from varcode import (
    DEFAULT_GERMLINE_OVERLAP,
    DEFAULT_GERMLINE_WINDOW_BP,
    DNAAnnotation,
    Variant,
)
from varcode.structural_variant import StructuralVariant

from .cli.validation import alignment_index_paths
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
from .ncorf_catalog import is_nc_orf_catalog_disabled
from .phasing import (
    locus_error_rates,
    validate_locus_error_rates,
    validate_phasing_rates,
)
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .rna_candidates import (
    RNACandidateSet,
    candidates_from_result,
    rna_candidates_tsv_path,
    write_rna_candidates,
)
from .variant_library_counts import VariantLibraryCounts
from .variant_nomination import validate_skip_non_coding_bam_fetch

PHASING_CALIBRATION_SCHEMA = "isovar.phasing_calibration.v1"
PHASING_CALIBRATION_FALLBACK_POLICY = "floor_with_phasing_error_rate"

_EMPTY_THRESHOLDS: Mapping[str, Any] = MappingProxyType(dict(DEFAULT_FILTER_THRESHOLDS))


def _canonical_calibration_digest(record: Mapping[str, Any]) -> str:
    body = {k: v for k, v in record.items() if k != "sha256"}
    payload = json.dumps(body, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _variant_reference_name(variant: Any) -> str | None:
    ref_name = getattr(variant, "reference_name", None)
    if isinstance(ref_name, str) and ref_name:
        return ref_name
    genome = getattr(variant, "genome", None)
    genome_ref = getattr(genome, "reference_name", None) if genome is not None else None
    if isinstance(genome_ref, str) and genome_ref:
        return genome_ref
    return None


def serialize_phasing_calibration(
    phasing_error_rates: Mapping[Any, tuple[float, float]] | None,
    *,
    phasing_error_rate: float = PHASING_ERROR_RATE,
) -> dict[str, Any]:
    """Serialize validated per-locus phasing error rates with deterministic identity (#1008).

    Parameters
    ----------
    phasing_error_rates : mapping or None
        Mapping from ``varcode.Variant`` to ``(ref_to_alt, alt_to_ref)``
        externally calibrated error probabilities in ``[0, 1)``.
    phasing_error_rate : float, optional
        Global scalar fallback floor in ``(0, 1)`` applied to both directions
        and to uncalibrated loci via ``max(phasing_error_rate, rate)``.

    Returns
    -------
    dict
        Deterministic, versioned, SHA-256-addressed calibration record holding
        both calibrated and effective (floored) directional rates per locus.
    """
    validate_phasing_rates(phasing_error_rate, 0.5)
    validated = validate_locus_error_rates(phasing_error_rates)
    floor = float(phasing_error_rate)
    by_key: dict[tuple[str | None, str, int, str, str], dict[str, Any]] = {}
    for variant, (ref_to_alt, alt_to_ref) in validated.items():
        contig = getattr(variant, "contig", None)
        start = getattr(variant, "start", None)
        ref = getattr(variant, "ref", None)
        alt = getattr(variant, "alt", None)
        if (
            contig is None
            or isinstance(start, bool)
            or not isinstance(start, int)
            or not isinstance(ref, str)
            or not isinstance(alt, str)
        ):
            raise ValueError(
                f"phasing_error_rates key {variant!r} must provide contig, int start, ref, and alt"
            )
        reference = _variant_reference_name(variant)
        eff_ra, eff_ar = locus_error_rates(variant, validated, floor)
        entry = {
            "reference": reference,
            "contig": str(contig),
            "start": int(start),
            "ref": ref,
            "alt": alt,
            "ref_to_alt": float(ref_to_alt),
            "alt_to_ref": float(alt_to_ref),
            "effective_ref_to_alt": float(eff_ra),
            "effective_alt_to_ref": float(eff_ar),
        }
        canonical_key = (reference, entry["contig"], entry["start"], entry["ref"], entry["alt"])
        existing = by_key.get(canonical_key)
        if existing is not None and existing != entry:
            raise ValueError(
                f"Conflicting phasing_error_rates entries for canonical locus {canonical_key!r}"
            )
        by_key[canonical_key] = entry

    loci = [
        by_key[key]
        for key in sorted(
            by_key,
            key=lambda item: (item[0] or "", item[1], item[2], item[3], item[4]),
        )
    ]
    record: dict[str, Any] = {
        "schema": PHASING_CALIBRATION_SCHEMA,
        "fallback_policy": PHASING_CALIBRATION_FALLBACK_POLICY,
        "phasing_error_rate": floor,
        "loci": loci,
    }
    record["sha256"] = _canonical_calibration_digest(record)
    return record


def validate_phasing_calibration_record(record: Mapping[str, Any]) -> dict[str, Any]:
    """Validate structure, numeric bounds, fallback math, and SHA-256 of a calibration record."""
    if not isinstance(record, Mapping):
        raise ValueError("locus_error_rates_calibration must be a mapping")
    if record.get("schema") != PHASING_CALIBRATION_SCHEMA:
        raise ValueError(
            f"Unsupported phasing calibration schema {record.get('schema')!r}; "
            f"expected {PHASING_CALIBRATION_SCHEMA!r}"
        )
    if record.get("fallback_policy") != PHASING_CALIBRATION_FALLBACK_POLICY:
        raise ValueError(
            f"Unsupported phasing calibration fallback_policy {record.get('fallback_policy')!r}"
        )
    floor = record.get("phasing_error_rate")
    if isinstance(floor, bool) or not isinstance(floor, Real) or not math.isfinite(float(floor)):
        raise ValueError(f"Invalid phasing calibration phasing_error_rate {floor!r}")
    floor_val = float(floor)
    validate_phasing_rates(floor_val, 0.5)
    raw_loci = record.get("loci")
    if not isinstance(raw_loci, list):
        raise ValueError("Phasing calibration loci must be a list")

    seen_keys: set[tuple[str | None, str, int, str, str]] = set()
    validated_loci: list[dict[str, Any]] = []
    for entry in raw_loci:
        if not isinstance(entry, Mapping):
            raise ValueError("Each phasing calibration locus entry must be a mapping")
        reference = entry.get("reference")
        if reference is not None and (not isinstance(reference, str) or not reference):
            raise ValueError(f"Invalid phasing calibration reference {reference!r}")
        contig = entry.get("contig")
        start = entry.get("start")
        ref = entry.get("ref")
        alt = entry.get("alt")
        if (
            not isinstance(contig, str)
            or not contig
            or isinstance(start, bool)
            or not isinstance(start, int)
            or not isinstance(ref, str)
            or not isinstance(alt, str)
        ):
            raise ValueError(f"Malformed phasing calibration locus coordinates: {entry!r}")
        rates: dict[str, float] = {}
        for rate_name in (
            "ref_to_alt",
            "alt_to_ref",
            "effective_ref_to_alt",
            "effective_alt_to_ref",
        ):
            val = entry.get(rate_name)
            if (
                isinstance(val, bool)
                or not isinstance(val, Real)
                or not math.isfinite(float(val))
                or not (0.0 <= float(val) < 1.0)
            ):
                raise ValueError(
                    f"Phasing calibration {rate_name} must be in [0, 1), got {val!r}"
                )
            rates[rate_name] = float(val)
        expected_eff_ra = max(floor_val, rates["ref_to_alt"])
        expected_eff_ar = max(floor_val, rates["alt_to_ref"])
        if not math.isclose(rates["effective_ref_to_alt"], expected_eff_ra, rel_tol=1e-12, abs_tol=1e-15):
            raise ValueError(
                f"Phasing calibration effective_ref_to_alt {rates['effective_ref_to_alt']!r} "
                f"disagrees with max(floor={floor_val!r}, ref_to_alt={rates['ref_to_alt']!r})"
            )
        if not math.isclose(rates["effective_alt_to_ref"], expected_eff_ar, rel_tol=1e-12, abs_tol=1e-15):
            raise ValueError(
                f"Phasing calibration effective_alt_to_ref {rates['effective_alt_to_ref']!r} "
                f"disagrees with max(floor={floor_val!r}, alt_to_ref={rates['alt_to_ref']!r})"
            )
        key = (reference, contig, start, ref, alt)
        if key in seen_keys:
            raise ValueError(f"Duplicate phasing calibration locus {key!r}")
        seen_keys.add(key)
        validated_loci.append(
            {
                "reference": reference,
                "contig": contig,
                "start": start,
                "ref": ref,
                "alt": alt,
                **rates,
            }
        )

    expected_digest = _canonical_calibration_digest(record)
    recorded_digest = record.get("sha256")
    if not isinstance(recorded_digest, str) or recorded_digest != expected_digest:
        raise ValueError(
            "Phasing calibration sha256 mismatch: calibration record does not match its digest"
        )
    return {
        "schema": PHASING_CALIBRATION_SCHEMA,
        "fallback_policy": PHASING_CALIBRATION_FALLBACK_POLICY,
        "phasing_error_rate": floor_val,
        "loci": validated_loci,
        "sha256": recorded_digest,
    }


def phasing_error_rates_from_metadata(
    phasing_metadata: Mapping[str, Any],
    *,
    effective: bool = True,
    genomes: Sequence[Any] = (),
) -> dict[Any, tuple[float, float]]:
    """Recover per-locus directional phasing error rates from exported ``run_settings["phasing"]``.

    Parameters
    ----------
    phasing_metadata : mapping
        Either ``candidate_set.metadata["run_settings"]["phasing"]`` or a
        calibration dict directly.
    effective : bool, optional
        When True (default), return the effective (floor-applied) directional
        rates ``(effective_ref_to_alt, effective_alt_to_ref)``. When False,
        return the raw calibrated directional rates ``(ref_to_alt, alt_to_ref)``.
    genomes : sequence, optional
        Optional genome objects keyed by ``reference_name`` for custom
        references not registered in PyEnsembl.

    Returns
    -------
    dict
        Mapping from reconstructed ``varcode.Variant`` to ``(ref_to_alt, alt_to_ref)``.
    """
    if not isinstance(phasing_metadata, Mapping):
        raise ValueError("phasing_metadata must be a mapping")
    raw_calibration = (
        phasing_metadata["locus_error_rates_calibration"]
        if "locus_error_rates_calibration" in phasing_metadata
        else phasing_metadata
    )
    calibration = validate_phasing_calibration_record(raw_calibration)
    genomes_by_ref = {
        getattr(g, "reference_name"): g
        for g in genomes
        if g is not None and getattr(g, "reference_name", None)
    }
    ra_key = "effective_ref_to_alt" if effective else "ref_to_alt"
    ar_key = "effective_alt_to_ref" if effective else "alt_to_ref"
    restored: dict[Any, tuple[float, float]] = {}
    for entry in calibration["loci"]:
        ref_name = entry["reference"]
        genome = genomes_by_ref.get(ref_name, ref_name)
        kwargs = {"genome": genome} if genome is not None else {}
        variant = Variant(
            entry["contig"],
            entry["start"],
            entry["ref"],
            entry["alt"],
            normalize_contig_names=False,
            convert_ucsc_contig_names=False,
            **kwargs,
        )
        restored[variant] = (entry[ra_key], entry[ar_key])
    return restored


_NON_PATH_VARIANT_TYPES = (Variant, StructuralVariant)


def _path_identity(path: Path) -> tuple[Any, ...]:
    expanded = os.path.expanduser(os.fspath(path))
    if os.path.exists(expanded):
        st = os.stat(expanded)
        return ("inode", st.st_dev, st.st_ino)
    return ("path", os.path.normcase(os.path.realpath(os.path.abspath(expanded))))


def resolve_effective_sample_id(
    sample_id: str | None,
    *,
    alignment_file: Any = None,
    library_counts: Any = None,
) -> tuple[str | None, str]:
    """Resolve ``(explicit_or_inferred_sample_id, effective_sample_id)`` consistently."""
    resolved = sample_id.strip() if isinstance(sample_id, str) and sample_id.strip() else sample_id
    if resolved is None:
        from .sample_manifest import PooledAlignmentFiles, SampleGroup

        if isinstance(alignment_file, (SampleGroup, PooledAlignmentFiles)):
            resolved = alignment_file.sample_id
        elif library_counts is not None:
            resolved = library_counts.sample_id
    return resolved, (resolved or "sample")


def expand_sample_template_paths(
    value: Any,
    sample_ids: Sequence[str] | None = None,
) -> list[Any]:
    """Expand ``{sample_id}`` templates across one or more sample identifiers while preserving originals."""
    if value is None:
        return []
    if isinstance(value, (str, os.PathLike)):
        raw = os.path.expanduser(os.fspath(value))
        results: list[Any] = [raw]
        if "{sample_id}" in raw and sample_ids:
            for sid in sample_ids:
                results.append(raw.replace("{sample_id}", str(sid)))
        return results
    if isinstance(value, (list, tuple, set)):
        expanded: list[Any] = []
        for item in value:
            expanded.extend(expand_sample_template_paths(item, sample_ids))
        return expanded
    if isinstance(value, Mapping):
        expanded = []
        for item in value.values():
            expanded.extend(expand_sample_template_paths(item, sample_ids))
        return expanded
    return [value]


def planned_live_export_paths(
    *,
    table_path: str | os.PathLike[str] | None = None,
    rna_candidates_path: str | os.PathLike[str] | None = None,
    write_rna_candidates_tsv: bool = False,
    output_varcode_effects: str | os.PathLike[str] | None = None,
    output_phase_refined_effects: str | os.PathLike[str] | None = None,
) -> dict[str, Path]:
    """Compute every concrete destination file path (including derived sidecars) before writing (#1007)."""
    planned: dict[str, Path] = {}
    if rna_candidates_path is not None:
        out_path = Path(os.fspath(rna_candidates_path)).expanduser()
        extension = out_path.suffix.lower()
        if extension in (".csv", ".tsv"):
            planned[f"rna_candidates_{extension[1:]}"] = out_path
        else:
            planned["rna_candidates_json"] = out_path
            if write_rna_candidates_tsv:
                planned["rna_candidates_tsv"] = rna_candidates_tsv_path(out_path)
    if table_path is not None and os.fspath(table_path) != "-":
        planned["table"] = Path(os.fspath(table_path)).expanduser()
    if output_varcode_effects is not None:
        planned["varcode_effects_json"] = Path(os.fspath(output_varcode_effects)).expanduser()
    if output_phase_refined_effects is not None:
        planned["phase_refined_effects_json"] = Path(
            os.fspath(output_phase_refined_effects)
        ).expanduser()
    return planned


def collect_protected_export_inputs(
    *,
    variants: Any = None,
    alignment_file: Any = None,
    germline_variants: Any = None,
    sv_variants: Any = None,
    reference_filename: Any = None,
    normal_bam: Any = None,
    normal_cram_reference: Any = None,
    nc_orf_catalog: Any = None,
    sample_ids: Sequence[str] | None = None,
    extra_inputs: Any = None,
) -> list[Path]:
    """Collect known existing input files and their sidecar indexes so exports never clobber them."""
    raw_candidates: list[str] = []

    def add_pathlike(obj: Any) -> None:
        if obj is None or isinstance(obj, _NON_PATH_VARIANT_TYPES):
            return
        if isinstance(obj, (str, os.PathLike)):
            text = os.fspath(obj)
            if text:
                raw_candidates.append(text)
            return
        if isinstance(obj, bytes):
            decoded = obj.decode("utf-8", errors="replace")
            if decoded:
                raw_candidates.append(decoded)
            return
        if isinstance(obj, (list, tuple, set)):
            for item in obj:
                if not isinstance(item, _NON_PATH_VARIANT_TYPES):
                    add_pathlike(item)
            return
        if isinstance(obj, Mapping):
            for item in obj.values():
                if not isinstance(item, _NON_PATH_VARIANT_TYPES):
                    add_pathlike(item)
            return
        if hasattr(obj, "sources"):
            add_pathlike(obj.sources)
        else:
            for attr in ("filename", "path", "reference_filename", "source_path"):
                val = getattr(obj, attr, None)
                if val is not None:
                    add_pathlike(val)
        single_alignment = getattr(obj, "alignment_file", None)
        if single_alignment is not None:
            add_pathlike(single_alignment)
        samples = getattr(obj, "samples", None)
        if samples is not None and not isinstance(samples, (str, bytes)):
            for sample in samples:
                add_pathlike(sample)
        libraries = getattr(obj, "libraries", None)
        if libraries is not None:
            for lib in libraries:
                add_pathlike(lib)
        alignments = getattr(obj, "alignment_files", None)
        if alignments is not None:
            for aln in alignments:
                add_pathlike(aln)

    expanded_normal_bam = expand_sample_template_paths(normal_bam, sample_ids)
    expanded_normal_cram = expand_sample_template_paths(normal_cram_reference, sample_ids)

    for source_obj in (
        variants,
        alignment_file,
        germline_variants,
        sv_variants,
        reference_filename,
        expanded_normal_bam,
        expanded_normal_cram,
        nc_orf_catalog,
        extra_inputs,
    ):
        add_pathlike(source_obj)

    protected: list[Path] = []
    seen: set[str] = set()
    for raw in raw_candidates:
        expanded = os.path.expanduser(raw)
        if os.path.isfile(expanded):
            if expanded not in seen:
                seen.add(expanded)
                protected.append(Path(expanded))
            for idx_path in alignment_index_paths(expanded):
                if idx_path not in seen:
                    seen.add(idx_path)
                    protected.append(Path(idx_path))
    return protected


def validate_live_export_paths(
    planned_paths: Mapping[str, Path],
    *,
    protected_inputs: Sequence[str | os.PathLike[str]] = (),
) -> None:
    """Reject colliding output destinations (including derived sidecars) or input overwrites (#1007).

    Parameters
    ----------
    planned_paths : mapping of str to Path
        Complete destination set returned by :func:`planned_live_export_paths`.
    protected_inputs : sequence of path-like, optional
        Known input files (and their indexes) that no output may overwrite.

    Raises
    ------
    ValueError
        If any destination is a directory, if two outputs resolve to the same
        file (via expansion, realpath, symlinks, or hardlinks), or if any
        output would overwrite a protected input file.
    """
    seen_identities: dict[tuple[Any, ...], tuple[str, Path]] = {}
    expanded_outputs: list[tuple[str, Path, tuple[Any, ...]]] = []
    for label, raw_path in planned_paths.items():
        path = Path(os.fspath(raw_path)).expanduser()
        if path.is_dir():
            raise ValueError(f"Live export output {label!r} is a directory, not a file: {path}")
        identity = _path_identity(path)
        existing = seen_identities.get(identity)
        if existing is not None:
            other_label, other_path = existing
            raise ValueError(
                f"Live export outputs must be distinct files: "
                f"{other_label!r} ({other_path}) collides with {label!r} ({path})"
            )
        seen_identities[identity] = (label, path)
        expanded_outputs.append((label, path, identity))

    if not expanded_outputs or not protected_inputs:
        return

    input_by_identity: dict[tuple[Any, ...], Path] = {}
    input_by_realpath: dict[str, Path] = {}
    for raw_input in protected_inputs:
        expanded = os.path.expanduser(os.fspath(raw_input))
        if not os.path.exists(expanded):
            continue
        inp_path = Path(expanded)
        input_by_identity.setdefault(_path_identity(inp_path), inp_path)
        input_by_realpath.setdefault(
            os.path.normcase(os.path.realpath(os.path.abspath(expanded))),
            inp_path,
        )

    for label, out_path, out_ident in expanded_outputs:
        clobbered = input_by_identity.get(out_ident)
        if clobbered is None:
            out_real = os.path.normcase(os.path.realpath(os.path.abspath(os.fspath(out_path))))
            clobbered = input_by_realpath.get(out_real)
        if clobbered is not None:
            raise ValueError(
                f"Live export output {label!r} ({out_path}) would overwrite input file {clobbered}"
            )


@dataclass(frozen=True, slots=True)
class ExportOutputPlan:
    """Validated, immutable plan mapping planned outputs against protected inputs.

    Validates all output collisions and input-overwrite guards on construction
    in ``O(O + I)`` time so run entry points enforce I/O safety before parsing
    VCFs, mutating local input bindings, or writing any artifact.
    """

    outputs: Mapping[str, Path]
    protected_inputs: tuple[Path, ...] = ()

    def __post_init__(self) -> None:
        frozen_outputs = MappingProxyType(dict(self.outputs))
        frozen_inputs = tuple(self.protected_inputs)
        object.__setattr__(self, "outputs", frozen_outputs)
        object.__setattr__(self, "protected_inputs", frozen_inputs)
        validate_live_export_paths(frozen_outputs, protected_inputs=frozen_inputs)

    @classmethod
    def for_run(
        cls,
        outputs: Mapping[str, Path],
        *,
        variants: Any = None,
        alignment_file: Any = None,
        germline_variants: Any = None,
        sv_variants: Any = None,
        reference_filename: Any = None,
        normal_bam: Any = None,
        normal_cram_reference: Any = None,
        nc_orf_catalog: Any = None,
        sample_ids: Sequence[str] | None = None,
        extra_inputs: Any = None,
    ) -> "ExportOutputPlan":
        """Build and immediately validate an output plan from raw run inputs."""
        if not outputs:
            return cls(outputs={}, protected_inputs=())
        protected = collect_protected_export_inputs(
            variants=variants,
            alignment_file=alignment_file,
            germline_variants=germline_variants,
            sv_variants=sv_variants,
            reference_filename=reference_filename,
            normal_bam=normal_bam,
            normal_cram_reference=normal_cram_reference,
            nc_orf_catalog=nc_orf_catalog,
            sample_ids=sample_ids,
            extra_inputs=extra_inputs,
        )
        return cls(outputs=outputs, protected_inputs=tuple(protected))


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
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS
    num_workers: int = DEFAULT_NUM_WORKERS
    germline_window_bp: int | None = DEFAULT_GERMLINE_WINDOW_BP
    germline_overlap: str = DEFAULT_GERMLINE_OVERLAP
    dna_annotation_options: DNAAnnotationOptions | None = None
    skip_non_coding_bam_fetch: bool = False

    def __post_init__(self) -> None:
        validate_skip_non_coding_bam_fetch(self.skip_non_coding_bam_fetch)
        if not isinstance(self.filter_thresholds, MappingProxyType):
            object.__setattr__(
                self,
                "filter_thresholds",
                MappingProxyType(dict(self.filter_thresholds)),
            )
        object.__setattr__(self, "filter_flags", tuple(self.filter_flags))
        validate_phasing_rates(self.phasing_error_rate, self.max_p_value_for_phasing)
        if self.phasing_error_rates is not None:
            object.__setattr__(
                self,
                "phasing_error_rates",
                MappingProxyType(validate_locus_error_rates(self.phasing_error_rates)),
            )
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
        nc_disabled = is_nc_orf_catalog_disabled(self.nc_orf_catalog)
        return {
            "max_protein_sequences_per_variant": limit,
            "retains_all_protein_sequences": not limit,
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
        phasing_calibration = serialize_phasing_calibration(
            self.phasing_error_rates,
            phasing_error_rate=self.phasing_error_rate,
        )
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
                "has_calibrated_locus_rates": bool(phasing_calibration["loci"]),
                "locus_error_rates_calibration": phasing_calibration,
            },
            "sv_source_profile": self.sv_source_profile,
            "sv_options": dict(self.sv_options) if self.sv_options else {},
            "germline_window_bp": self.germline_window_bp,
            "germline_overlap": self.germline_overlap,
        }
        if self.skip_non_coding_bam_fetch:
            meta["skip_non_coding_bam_fetch"] = True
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
        if self.skip_non_coding_bam_fetch:
            kwargs["skip_non_coding_bam_fetch"] = True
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
            skip_non_coding_bam_fetch=getattr(args, "skip_non_coding_bam_fetch", False),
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
                "retains_all_protein_sequences": not limit,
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
    from .dataframe_helpers import isovar_results_to_dataframe

    planned_paths = planned_live_export_paths(
        table_path=table_path,
        rna_candidates_path=rna_candidates_path,
        write_rna_candidates_tsv=write_rna_candidates_tsv,
    )
    validate_live_export_paths(planned_paths)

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
        dataframe = isovar_results_to_dataframe(results)
        if library_counts is not None and "library_sample_id" not in dataframe.columns:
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

    effective_config = config if config is not None else IsovarRunConfig()

    resolved_sample, effective_sample = resolve_effective_sample_id(
        sample_id,
        alignment_file=alignment_file,
        library_counts=library_counts,
    )
    effective_source = _default_source_label(alignment_file, source)

    planned_paths = planned_live_export_paths(
        table_path=table_path,
        rna_candidates_path=rna_candidates_path,
        write_rna_candidates_tsv=write_rna_candidates_tsv,
        output_varcode_effects=output_varcode_effects,
        output_phase_refined_effects=output_phase_refined_effects,
    )
    ExportOutputPlan.for_run(
        planned_paths,
        variants=variants,
        alignment_file=alignment_file,
        germline_variants=germline_variants,
        sv_variants=sv_variants,
        reference_filename=reference_filename,
        normal_bam=normal_bam,
        normal_cram_reference=normal_cram_reference,
        nc_orf_catalog=effective_config.nc_orf_catalog,
        sample_ids=(effective_sample,),
    )

    want_candidates = (
        rna_candidates_path is not None if build_candidate_set is None else bool(build_candidate_set)
    )
    effective_retain_assessment = (
        want_candidates if retain_rna_assessment is None else bool(retain_rna_assessment)
    )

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
