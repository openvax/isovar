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

"""Link RNA-supported transcript paths to compatible DNA hypotheses across variant classes (#948).

Separates four concerns cleanly:

1. :class:`ObservedTranscriptPath` — ordered oriented genomic blocks, inserted
   sequences, observed extent, explicit uncovered gaps vs reference-completed
   sequence, junctions, partner gene/transcript IDs, and phase.
2. :class:`ScopedRNAObservation` — sample, library, source, hashed evidence
   identity, measurement unit, scope, and separate junction vs assembled
   sequence support (preserving zero vs missing values and deduplicating
   repeated alignments by fragment identity).
3. :class:`DNAHypothesisLink` — competitive coverage-aware assessment of
   proposed DNA hypotheses (``supported``, ``contradicted``,
   ``indistinguishable``, ``no_coverage``, ``unexamined``) alongside the
   original DNA hypothesis and ``0..N`` compatible :class:`VariantNomination`
   links.
4. :class:`LinkedProductConsequence` — protein consequence delegated to
   :func:`varcode.path_consequence.transcript_consequence` given a resolved
   path, frame, and baseline, keeping frame-unresolved paths available for
   review without fabricating protein output.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass, field, replace
from hashlib import sha256
from typing import Any

from varcode import MutantTranscript, Variant
from varcode.effect_hypotheses import ClassifiedOutcome, RealizedTranscriptProduct
from varcode.path_consequence import transcript_consequence

from .contig_resolution import reference_contig_key
from .rna_evidence import canonical_json, content_identifier
from .rna_path_geometry import path_positions, position_runs
from .rna_validation import validate_evidence_scope, validate_interval
from .sv_rna_reconciliation import product_positions
from .variant_nomination import VariantNomination

HYPOTHESIS_STATUSES: frozenset[str] = frozenset(
    ("supported", "contradicted", "indistinguishable", "no_coverage", "unexamined")
)
SUPPORT_KINDS: frozenset[str] = frozenset(("junction", "assembled_sequence"))
FRAME_STATUSES: frozenset[str] = frozenset(("resolved", "unresolved", "ambiguous", "noncoding"))


def _canonical_contig(name: str, reference_name: str | None) -> str:
    return reference_contig_key(name, reference_name=reference_name)


def _normalize_block(block: Sequence[Any] | Mapping[str, Any]) -> tuple[int, int, str, int, int, str]:
    if isinstance(block, Mapping):
        try:
            q_start = block["query_start"]
            q_end = block["query_end"]
            contig = block["contig"]
            r_start = block["reference_start"]
            r_end = block["reference_end"]
            strand = block["strand"]
        except KeyError as error:
            raise ValueError(f"Transcript path block mapping missing {error}: {block!r}") from error
    else:
        if len(block) != 6:
            raise ValueError(f"Transcript path block must have 6 fields, got {block!r}")
        q_start, q_end, contig, r_start, r_end, strand = block
    if any(type(v) is not int for v in (q_start, q_end, r_start, r_end)):
        raise ValueError(f"Block coordinates must be integers: {block!r}")
    if q_start < 0 or q_end <= q_start or r_start < 0 or (r_end - r_start) != (q_end - q_start):
        raise ValueError(f"Invalid gapless block interval: {block!r}")
    if not isinstance(contig, str) or not contig or strand not in ("+", "-"):
        raise ValueError(f"Invalid block contig/strand: {block!r}")
    return (q_start, q_end, contig, r_start, r_end, strand)


def _normalize_fragment_key(fragment: Sequence[Any]) -> tuple[Any, ...]:
    if isinstance(fragment, str):
        return (fragment,)
    parts = []
    for item in fragment:
        if isinstance(item, list):
            parts.append(tuple(item))
        else:
            parts.append(item)
    return tuple(parts)


def _json_fragment_key(fragment: tuple[Any, ...]) -> list[Any]:
    out = []
    for item in fragment:
        if isinstance(item, tuple):
            out.append(list(item))
        else:
            out.append(item)
    return out


def nomination_strategy(nomination: VariantNomination) -> str:
    """Return the reconstruction strategy label carried by a :class:`VariantNomination`."""
    if nomination.has_dual_routes:
        return "dual"
    if nomination.supports_local_assembly:
        return "local_assembly"
    if nomination.supports_junction_reconstruction:
        return "junction_reconstruction"
    return "unresolved"


@dataclass(frozen=True, slots=True)
class ObservedTranscriptPath:
    """Structural description of one observed RNA transcript path.

    Independent of any proposed DNA cause and independent of sample/library
    read counts. Explicitly separates observed sequence extent, uncovered gaps,
    and reference-completed sequence.
    """

    path_id: str
    sequence: str
    blocks: tuple[tuple[int, int, str, int, int, str], ...] = ()
    inserted_sequences: tuple[tuple[int, int, str], ...] = ()
    observed_extent: tuple[int, int] = (0, 0)
    uncovered_gaps: tuple[tuple[int, int], ...] = ()
    reference_completed: bool = False
    junctions: tuple[dict[str, Any], ...] = ()
    gene_ids: tuple[str, ...] = ()
    gene_names: tuple[str, ...] = ()
    transcript_ids: tuple[str, ...] = ()
    phase: tuple[tuple[str, str], ...] = ()
    reference_name: str | None = None
    frame_status: str = "unresolved"
    translation_observed: bool = False
    full_length_observed: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.path_id, str) or not self.path_id.strip():
            raise ValueError("ObservedTranscriptPath.path_id must be a nonempty string")
        if not isinstance(self.sequence, str) or not self.sequence:
            raise ValueError("ObservedTranscriptPath.sequence must be a nonempty string")
        seq_upper = self.sequence.upper()
        if set(seq_upper) - set("ACGTN"):
            raise ValueError("ObservedTranscriptPath.sequence must contain A/C/G/T/N bases")
        object.__setattr__(self, "sequence", seq_upper)
        blocks = tuple(_normalize_block(b) for b in self.blocks)
        for q_start, q_end, *_ in blocks:
            if q_end > len(seq_upper):
                raise ValueError("Transcript path block extends beyond sequence length")
        object.__setattr__(self, "blocks", blocks)
        ins = []
        for entry in self.inserted_sequences:
            if len(entry) != 3:
                raise ValueError(f"Inserted sequence entry must be (start, end, bases): {entry!r}")
            s, e, bases = entry
            validate_interval((s, e), len(seq_upper), name="inserted_sequence", allow_empty=False)
            if not isinstance(bases, str) or len(bases) != e - s:
                raise ValueError(f"Inserted sequence length disagrees with interval: {entry!r}")
            ins.append((s, e, bases.upper()))
        object.__setattr__(self, "inserted_sequences", tuple(ins))
        extent = (
            (0, len(seq_upper))
            if self.observed_extent == (0, 0)
            else validate_interval(self.observed_extent, len(seq_upper), name="observed_extent", allow_empty=False)
        )
        object.__setattr__(self, "observed_extent", extent)
        gaps = tuple(
            validate_interval(g, len(seq_upper), name="uncovered_gap", allow_empty=False)
            for g in self.uncovered_gaps
        )
        object.__setattr__(self, "uncovered_gaps", gaps)
        if self.frame_status not in FRAME_STATUSES:
            raise ValueError(f"Unknown frame_status {self.frame_status!r}")
        if any(type(v) is not bool for v in (self.reference_completed, self.translation_observed, self.full_length_observed)):
            raise ValueError("Boolean path flags must be booleans")
        object.__setattr__(self, "junctions", tuple(deepcopy(dict(j)) for j in self.junctions))
        object.__setattr__(self, "gene_ids", tuple(dict.fromkeys(g for g in self.gene_ids if g)))
        object.__setattr__(self, "gene_names", tuple(dict.fromkeys(g for g in self.gene_names if g)))
        object.__setattr__(self, "transcript_ids", tuple(dict.fromkeys(t for t in self.transcript_ids if t)))
        object.__setattr__(self, "phase", tuple((str(v), str(s)) for v, s in self.phase))

    def base_positions(self) -> tuple[tuple[str, int, str] | None, ...]:
        """Return 0-based ``(contig, pos, strand)`` placement per sequence base, or ``None``."""
        if not self.blocks:
            return (None,) * len(self.sequence)
        return path_positions({"sequence": self.sequence, "blocks": list(self.blocks)})

    def to_dict(self) -> dict[str, Any]:
        return {
            "path_id": self.path_id,
            "sequence": self.sequence,
            "blocks": [list(b) for b in self.blocks],
            "inserted_sequences": [list(i) for i in self.inserted_sequences],
            "observed_extent": list(self.observed_extent),
            "uncovered_gaps": [list(g) for g in self.uncovered_gaps],
            "reference_completed": self.reference_completed,
            "junctions": [deepcopy(j) for j in self.junctions],
            "gene_ids": list(self.gene_ids),
            "gene_names": list(self.gene_names),
            "transcript_ids": list(self.transcript_ids),
            "phase": [list(p) for p in self.phase],
            "reference_name": self.reference_name,
            "frame_status": self.frame_status,
            "translation_observed": self.translation_observed,
            "full_length_observed": self.full_length_observed,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ObservedTranscriptPath:
        if not isinstance(data, Mapping):
            raise ValueError("ObservedTranscriptPath payload must be a JSON object")
        return cls(
            path_id=data["path_id"],
            sequence=data["sequence"],
            blocks=tuple(tuple(b) for b in data.get("blocks", ())),
            inserted_sequences=tuple(tuple(i) for i in data.get("inserted_sequences", ())),
            observed_extent=tuple(data.get("observed_extent", (0, len(data["sequence"])))),
            uncovered_gaps=tuple(tuple(g) for g in data.get("uncovered_gaps", ())),
            reference_completed=data.get("reference_completed", False),
            junctions=tuple(dict(j) for j in data.get("junctions", ())),
            gene_ids=tuple(data.get("gene_ids", ())),
            gene_names=tuple(data.get("gene_names", ())),
            transcript_ids=tuple(data.get("transcript_ids", ())),
            phase=tuple((p[0], p[1]) for p in data.get("phase", ())),
            reference_name=data.get("reference_name"),
            frame_status=data.get("frame_status", "unresolved"),
            translation_observed=data.get("translation_observed", False),
            full_length_observed=data.get("full_length_observed", False),
        )


def observed_path_id(
    sequence: str,
    blocks: Sequence[Sequence[Any]] = (),
    inserted_sequences: Sequence[Sequence[Any]] = (),
    reference_name: str | None = None,
) -> str:
    """Compute a deterministic content-addressed path identifier."""
    payload = {
        "reference_name": reference_name,
        "sequence": sequence.upper(),
        "blocks": [list(_normalize_block(b)) for b in blocks],
        "inserted_sequences": [list(i) for i in inserted_sequences],
    }
    return "path:" + sha256(canonical_json(payload).encode()).hexdigest()[:24]


@dataclass(frozen=True, slots=True)
class ScopedRNAObservation:
    """Sample- and library-scoped RNA observation supporting a path or junction.

    Preserves explicit ``0`` vs ``None`` (missing) counts, separates junction
    support from assembled-sequence support, and deduplicates repeated
    alignment records by library-scoped fragment identity.
    """

    observation_id: str
    sample_id: str
    source: str
    library_id: str | None = None
    evidence_set_id: str | None = None
    measurement_unit: str = "fragments"
    scope: str = "assembled_sequence"
    support_kind: str = "assembled_sequence"
    reads: int | None = None
    fragments: int | None = None
    umis: int | None = None
    cells: int | None = None
    fragment_ids: tuple[tuple[Any, ...], ...] = ()
    covered_intervals: tuple[tuple[int, int], ...] = ()

    def __post_init__(self) -> None:
        validate_evidence_scope(self.sample_id, self.source)
        if not isinstance(self.observation_id, str) or not self.observation_id.strip():
            raise ValueError("ScopedRNAObservation.observation_id must be a nonempty string")
        if self.library_id is not None and (not isinstance(self.library_id, str) or not self.library_id.strip()):
            raise ValueError("ScopedRNAObservation.library_id must be a nonempty string or None")
        if self.evidence_set_id is not None and (
            not isinstance(self.evidence_set_id, str) or not self.evidence_set_id.strip()
        ):
            raise ValueError("ScopedRNAObservation.evidence_set_id must be a nonempty string or None")
        if self.support_kind not in SUPPORT_KINDS:
            raise ValueError(
                f"ScopedRNAObservation.support_kind must be one of {sorted(SUPPORT_KINDS)}, "
                f"got {self.support_kind!r}"
            )
        if not isinstance(self.measurement_unit, str) or not self.measurement_unit.strip():
            raise ValueError("ScopedRNAObservation.measurement_unit must be a nonempty string")
        if not isinstance(self.scope, str) or not self.scope.strip():
            raise ValueError("ScopedRNAObservation.scope must be a nonempty string")
        for name in ("reads", "fragments", "umis", "cells"):
            val = getattr(self, name)
            if val is not None and (type(val) is not int or val < 0):
                raise ValueError(f"ScopedRNAObservation.{name} must be a nonnegative int or None")
        if self.reads is not None and self.fragments is not None:
            if self.fragments > self.reads or bool(self.fragments) != bool(self.reads):
                raise ValueError("ScopedRNAObservation reads and fragments disagree")
        dedup_frags = tuple(sorted({_normalize_fragment_key(f) for f in self.fragment_ids}, key=repr))
        object.__setattr__(self, "fragment_ids", dedup_frags)
        intervals = tuple(sorted({(int(a), int(b)) for a, b in self.covered_intervals}))
        object.__setattr__(self, "covered_intervals", intervals)

    def to_dict(self) -> dict[str, Any]:
        return {
            "observation_id": self.observation_id,
            "sample_id": self.sample_id,
            "source": self.source,
            "library_id": self.library_id,
            "evidence_set_id": self.evidence_set_id,
            "measurement_unit": self.measurement_unit,
            "scope": self.scope,
            "support_kind": self.support_kind,
            "reads": self.reads,
            "fragments": self.fragments,
            "umis": self.umis,
            "cells": self.cells,
            "fragment_ids": [_json_fragment_key(f) for f in self.fragment_ids],
            "covered_intervals": [list(span) for span in self.covered_intervals],
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ScopedRNAObservation:
        if not isinstance(data, Mapping):
            raise ValueError("ScopedRNAObservation payload must be a JSON object")
        return cls(
            observation_id=data["observation_id"],
            sample_id=data["sample_id"],
            source=data["source"],
            library_id=data.get("library_id"),
            evidence_set_id=data.get("evidence_set_id"),
            measurement_unit=data.get("measurement_unit", "fragments"),
            scope=data.get("scope", "assembled_sequence"),
            support_kind=data.get("support_kind", "assembled_sequence"),
            reads=data.get("reads"),
            fragments=data.get("fragments"),
            umis=data.get("umis"),
            cells=data.get("cells"),
            fragment_ids=tuple(_normalize_fragment_key(f) for f in data.get("fragment_ids", ())),
            covered_intervals=tuple((int(a), int(b)) for a, b in data.get("covered_intervals", ())),
        )


def make_scoped_observation(
    *,
    sample_id: str,
    source: str,
    path_id: str,
    support_kind: str,
    scope: str,
    library_id: str | None = None,
    evidence_set_id: str | None = None,
    measurement_unit: str = "fragments",
    reads: int | None = None,
    fragments: int | None = None,
    umis: int | None = None,
    cells: int | None = None,
    fragment_ids: Iterable[Sequence[Any]] = (),
    covered_intervals: Iterable[tuple[int, int]] = (),
) -> ScopedRNAObservation:
    """Create a deterministically identified :class:`ScopedRNAObservation`."""
    dedup_frags = tuple(sorted({_normalize_fragment_key(f) for f in fragment_ids}, key=repr))
    if fragments is None and dedup_frags:
        fragments = len(dedup_frags)
    if reads is None and fragments is not None and dedup_frags:
        reads = len(dedup_frags)
    intervals = tuple(sorted({(int(a), int(b)) for a, b in covered_intervals}))
    obs_id = content_identifier(
        "obs",
        [
            sample_id,
            source,
            library_id,
            path_id,
            support_kind,
            scope,
            measurement_unit,
            evidence_set_id,
            [_json_fragment_key(f) for f in dedup_frags],
            [list(span) for span in intervals],
        ],
    )
    return ScopedRNAObservation(
        observation_id=obs_id,
        sample_id=sample_id,
        source=source,
        library_id=library_id,
        evidence_set_id=evidence_set_id,
        measurement_unit=measurement_unit,
        scope=scope,
        support_kind=support_kind,
        reads=reads,
        fragments=fragments,
        umis=umis,
        cells=cells,
        fragment_ids=dedup_frags,
        covered_intervals=intervals,
    )


@dataclass(frozen=True, slots=True)
class DNAHypothesisLink:
    """Assessment of one proposed DNA/transcript hypothesis against an observed RNA path."""

    hypothesis_id: str
    status: str
    nomination_id: str | None = None
    variant_description: str | None = None
    reconstruction_strategy: str | None = None
    transcript_ids: tuple[str, ...] = ()
    covered_regions: tuple[dict[str, Any], ...] = ()
    initial_dna_hypothesis: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not isinstance(self.hypothesis_id, str) or not self.hypothesis_id.strip():
            raise ValueError("DNAHypothesisLink.hypothesis_id must be a nonempty string")
        if self.status not in HYPOTHESIS_STATUSES:
            raise ValueError(
                f"DNAHypothesisLink.status must be one of {sorted(HYPOTHESIS_STATUSES)}, "
                f"got {self.status!r}"
            )
        object.__setattr__(self, "transcript_ids", tuple(dict.fromkeys(t for t in self.transcript_ids if t)))
        object.__setattr__(self, "covered_regions", tuple(deepcopy(dict(r)) for r in self.covered_regions))
        object.__setattr__(
            self,
            "initial_dna_hypothesis",
            deepcopy(dict(self.initial_dna_hypothesis or {})),
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "hypothesis_id": self.hypothesis_id,
            "status": self.status,
            "nomination_id": self.nomination_id,
            "variant_description": self.variant_description,
            "reconstruction_strategy": self.reconstruction_strategy,
            "transcript_ids": list(self.transcript_ids),
            "covered_regions": [deepcopy(r) for r in self.covered_regions],
            "initial_dna_hypothesis": deepcopy(self.initial_dna_hypothesis),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> DNAHypothesisLink:
        if not isinstance(data, Mapping):
            raise ValueError("DNAHypothesisLink payload must be a JSON object")
        return cls(
            hypothesis_id=data["hypothesis_id"],
            status=data["status"],
            nomination_id=data.get("nomination_id"),
            variant_description=data.get("variant_description"),
            reconstruction_strategy=data.get("reconstruction_strategy"),
            transcript_ids=tuple(data.get("transcript_ids", ())),
            covered_regions=tuple(dict(r) for r in data.get("covered_regions", ())),
            initial_dna_hypothesis=dict(data.get("initial_dna_hypothesis") or {}),
        )


@dataclass(frozen=True, slots=True)
class LinkedProductConsequence:
    """Varcode-computed protein consequence linked to an observed transcript path."""

    path_id: str
    frame_status: str
    amino_acids: str | None = None
    nucleotide_sequence: str | None = None
    altered_protein_intervals: tuple[tuple[int, int], ...] = ()
    novel_residues: tuple[tuple[int, int], ...] = ()
    novel_junctions: tuple[int, ...] = ()
    ambiguous_residues: tuple[tuple[int, int], ...] = ()
    ambiguous_junctions: tuple[int, ...] = ()
    baseline_transcript_ids: tuple[str, ...] = ()
    skipped_variants: tuple[str, ...] = ()
    unresolved_variants: tuple[str, ...] = ()
    already_present_variants: tuple[str, ...] = ()
    germline_variants: tuple[str, ...] = ()
    somatic_variants: tuple[str, ...] = ()
    candidate_id: str | None = None
    translation_observed: bool = False

    def __post_init__(self) -> None:
        if self.frame_status not in FRAME_STATUSES:
            raise ValueError(f"Unknown frame_status {self.frame_status!r}")
        if type(self.translation_observed) is not bool:
            raise ValueError("translation_observed must be a bool")
        object.__setattr__(
            self,
            "altered_protein_intervals",
            tuple((int(a), int(b)) for a, b in self.altered_protein_intervals),
        )
        object.__setattr__(
            self,
            "novel_residues",
            tuple((int(a), int(b)) for a, b in self.novel_residues),
        )
        object.__setattr__(self, "novel_junctions", tuple(int(j) for j in self.novel_junctions))
        object.__setattr__(
            self,
            "ambiguous_residues",
            tuple((int(a), int(b)) for a, b in self.ambiguous_residues),
        )
        object.__setattr__(
            self,
            "ambiguous_junctions",
            tuple(int(j) for j in self.ambiguous_junctions),
        )
        for field_name in (
            "baseline_transcript_ids",
            "skipped_variants",
            "unresolved_variants",
            "already_present_variants",
            "germline_variants",
            "somatic_variants",
        ):
            object.__setattr__(self, field_name, tuple(str(x) for x in getattr(self, field_name)))

    def to_dict(self) -> dict[str, Any]:
        return {
            "path_id": self.path_id,
            "frame_status": self.frame_status,
            "amino_acids": self.amino_acids,
            "nucleotide_sequence": self.nucleotide_sequence,
            "altered_protein_intervals": [list(i) for i in self.altered_protein_intervals],
            "novel_residues": [list(i) for i in self.novel_residues],
            "novel_junctions": list(self.novel_junctions),
            "ambiguous_residues": [list(i) for i in self.ambiguous_residues],
            "ambiguous_junctions": list(self.ambiguous_junctions),
            "baseline_transcript_ids": list(self.baseline_transcript_ids),
            "skipped_variants": list(self.skipped_variants),
            "unresolved_variants": list(self.unresolved_variants),
            "already_present_variants": list(self.already_present_variants),
            "germline_variants": list(self.germline_variants),
            "somatic_variants": list(self.somatic_variants),
            "candidate_id": self.candidate_id,
            "translation_observed": self.translation_observed,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> LinkedProductConsequence:
        if not isinstance(data, Mapping):
            raise ValueError("LinkedProductConsequence payload must be a JSON object")
        return cls(
            path_id=data["path_id"],
            frame_status=data["frame_status"],
            amino_acids=data.get("amino_acids"),
            nucleotide_sequence=data.get("nucleotide_sequence"),
            altered_protein_intervals=tuple(
                (int(a), int(b)) for a, b in data.get("altered_protein_intervals", ())
            ),
            novel_residues=tuple((int(a), int(b)) for a, b in data.get("novel_residues", ())),
            novel_junctions=tuple(int(j) for j in data.get("novel_junctions", ())),
            ambiguous_residues=tuple((int(a), int(b)) for a, b in data.get("ambiguous_residues", ())),
            ambiguous_junctions=tuple(int(j) for j in data.get("ambiguous_junctions", ())),
            baseline_transcript_ids=tuple(data.get("baseline_transcript_ids", ())),
            skipped_variants=tuple(data.get("skipped_variants", ())),
            unresolved_variants=tuple(data.get("unresolved_variants", ())),
            already_present_variants=tuple(data.get("already_present_variants", ())),
            germline_variants=tuple(data.get("germline_variants", ())),
            somatic_variants=tuple(data.get("somatic_variants", ())),
            candidate_id=data.get("candidate_id"),
            translation_observed=data.get("translation_observed", False),
        )


@dataclass(frozen=True, slots=True)
class TranscriptPathRecord:
    """Complete link record pairing one observed transcript path with observations, DNA links, and products."""

    path: ObservedTranscriptPath
    observations: tuple[ScopedRNAObservation, ...] = ()
    compatible_nominations: tuple[dict[str, Any], ...] = ()
    hypothesis_assessments: tuple[DNAHypothesisLink, ...] = ()
    products: tuple[LinkedProductConsequence, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.path, ObservedTranscriptPath):
            raise TypeError("TranscriptPathRecord.path must be an ObservedTranscriptPath")
        obs_by_id: dict[str, ScopedRNAObservation] = {}
        for obs in self.observations:
            if not isinstance(obs, ScopedRNAObservation):
                raise TypeError("observations must contain ScopedRNAObservation objects")
            prior = obs_by_id.get(obs.observation_id)
            if prior is not None and prior != obs:
                raise ValueError(f"Conflicting RNA observation {obs.observation_id!r}")
            obs_by_id[obs.observation_id] = obs
        object.__setattr__(
            self,
            "observations",
            tuple(obs_by_id[k] for k in sorted(obs_by_id)),
        )
        noms_by_key: dict[str, dict[str, Any]] = {}
        for nom in self.compatible_nominations:
            row = deepcopy(dict(nom))
            noms_by_key[canonical_json(row)] = row
        object.__setattr__(
            self,
            "compatible_nominations",
            tuple(noms_by_key[k] for k in sorted(noms_by_key)),
        )
        hyps_by_id: dict[str, DNAHypothesisLink] = {}
        for link in self.hypothesis_assessments:
            if not isinstance(link, DNAHypothesisLink):
                raise TypeError("hypothesis_assessments must contain DNAHypothesisLink objects")
            hyps_by_id[link.hypothesis_id] = link
        object.__setattr__(
            self,
            "hypothesis_assessments",
            tuple(hyps_by_id[k] for k in sorted(hyps_by_id)),
        )
        object.__setattr__(self, "products", tuple(self.products))

    def to_dict(self) -> dict[str, Any]:
        return {
            "path": self.path.to_dict(),
            "observations": [o.to_dict() for o in self.observations],
            "compatible_nominations": [deepcopy(n) for n in self.compatible_nominations],
            "hypothesis_assessments": [h.to_dict() for h in self.hypothesis_assessments],
            "products": [p.to_dict() for p in self.products],
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> TranscriptPathRecord:
        if not isinstance(data, Mapping):
            raise ValueError("TranscriptPathRecord payload must be a JSON object")
        return cls(
            path=ObservedTranscriptPath.from_dict(data["path"]),
            observations=tuple(ScopedRNAObservation.from_dict(o) for o in data.get("observations", ())),
            compatible_nominations=tuple(dict(n) for n in data.get("compatible_nominations", ())),
            hypothesis_assessments=tuple(
                DNAHypothesisLink.from_dict(h) for h in data.get("hypothesis_assessments", ())
            ),
            products=tuple(LinkedProductConsequence.from_dict(p) for p in data.get("products", ())),
        )


def merge_transcript_path_records(
    left: Sequence[TranscriptPathRecord | Mapping[str, Any]],
    right: Sequence[TranscriptPathRecord | Mapping[str, Any]],
) -> tuple[dict[str, Any], ...]:
    """Deterministically merge transcript-path records by ``path_id`` without double-counting observations."""
    by_path_id: dict[str, TranscriptPathRecord] = {}
    for seq in (left, right):
        for item in seq:
            rec = item if isinstance(item, TranscriptPathRecord) else TranscriptPathRecord.from_dict(item)
            pid = rec.path.path_id
            existing = by_path_id.get(pid)
            if existing is None:
                by_path_id[pid] = rec
                continue
            if existing.path.to_dict() != rec.path.to_dict():
                raise ValueError(f"Conflicting ObservedTranscriptPath structure for {pid!r}")
            merged_products_by_key = {
                canonical_json(p.to_dict()): p
                for p in (*existing.products, *rec.products)
            }
            by_path_id[pid] = TranscriptPathRecord(
                path=existing.path,
                observations=existing.observations + rec.observations,
                compatible_nominations=existing.compatible_nominations + rec.compatible_nominations,
                hypothesis_assessments=existing.hypothesis_assessments + rec.hypothesis_assessments,
                products=tuple(merged_products_by_key[k] for k in sorted(merged_products_by_key)),
            )
    return tuple(by_path_id[k].to_dict() for k in sorted(by_path_id))


def _unique_substring_offset(sequence: str, needle: str) -> int | None:
    if not needle:
        return None
    pos = sequence.find(needle)
    if pos < 0 or sequence.find(needle, pos + 1) >= 0:
        return None
    return pos


def _normalize_hypothesis(item: Any, reference_name: str | None) -> dict[str, Any]:
    """Normalize dict, MutantTranscript, RealizedTranscriptProduct, or ClassifiedOutcome hypotheses."""
    if isinstance(item, Mapping):
        hid = item.get("hypothesis_id")
        if not isinstance(hid, str) or not hid:
            raise ValueError("Each hypothesis mapping requires a nonempty 'hypothesis_id'")
        seq = item.get("sequence")
        blocks = tuple(_normalize_block(b) for b in item.get("blocks", ())) if item.get("blocks") else ()
        origins = None
        if seq and blocks:
            origins = tuple(
                (_canonical_contig(p[0], reference_name), p[1], p[2]) if p else None
                for p in path_positions({"sequence": seq, "blocks": list(blocks)})
            )
        tids = tuple(
            t
            for t in (
                *(item.get("transcript_ids") or ()),
                *((item["transcript_id"],) if item.get("transcript_id") else ()),
            )
            if t
        )
        return {
            "hypothesis_id": hid,
            "sequence": seq.upper() if isinstance(seq, str) else None,
            "origins": origins,
            "nomination_id": item.get("nomination_id"),
            "variant_description": item.get("variant_description"),
            "reconstruction_strategy": item.get("reconstruction_strategy"),
            "transcript_ids": tuple(dict.fromkeys(tids)),
            "unexamined": bool(item.get("unexamined", False)),
            "initial": {
                k: deepcopy(v)
                for k, v in item.items()
                if k not in ("sequence", "blocks")
            },
        }
    if isinstance(item, ClassifiedOutcome):
        product = item.mutant
        tx = getattr(product, "transcript", None)
        seq = product.cdna_sequence
        origins = (
            tuple(
                (_canonical_contig(p[0], reference_name), p[1], p[2]) if p else None
                for p in product_positions(product)
            )
            if product.base_origins
            else None
        )
        hid = content_identifier(
            "outcome",
            [
                getattr(tx, "id", None),
                [[str(v), s] for v, s in item.hypothesis.phase],
                sha256(seq.encode()).hexdigest() if seq else None,
            ],
        )
        return {
            "hypothesis_id": hid,
            "sequence": seq.upper() if seq else None,
            "origins": origins,
            "nomination_id": None,
            "variant_description": str(getattr(item.effect, "variant", "") or "") or None,
            "reconstruction_strategy": None,
            "transcript_ids": (tx.id,) if tx is not None else (),
            "unexamined": False,
            "initial": {
                "kind": "varcode_classified_outcome",
                "effect_type": type(item.effect).__name__,
                "description": getattr(item.effect, "short_description", None),
                "phase": [[str(v), s] for v, s in item.hypothesis.phase],
                "phase_probability": item.hypothesis.phase_probability,
                "transcript_id": getattr(tx, "id", None),
            },
        }
    if isinstance(item, RealizedTranscriptProduct):
        tx = item.transcript
        seq = item.cdna_sequence
        origins = (
            tuple(
                (_canonical_contig(p[0], reference_name), p[1], p[2]) if p else None
                for p in product_positions(item)
            )
            if item.base_origins
            else None
        )
        hid = content_identifier(
            "product",
            [getattr(tx, "id", None), sha256(seq.encode()).hexdigest() if seq else None],
        )
        return {
            "hypothesis_id": hid,
            "sequence": seq.upper() if seq else None,
            "origins": origins,
            "nomination_id": None,
            "variant_description": None,
            "reconstruction_strategy": None,
            "transcript_ids": (tx.id,) if tx is not None else (),
            "unexamined": False,
            "initial": {
                "kind": "varcode_product",
                "transcript_id": getattr(tx, "id", None),
                "start_codon_present": item.start_codon_present,
            },
        }
    if isinstance(item, MutantTranscript):
        tx = item.reference_transcript
        seq = item.cdna_sequence
        tids = []
        if tx is not None:
            tids.append(tx.id)
        for seg in item.reference_segments or ():
            src = getattr(seg, "source", None)
            src_id = getattr(src, "id", None) if src is not None else None
            if src_id:
                tids.append(src_id)
        hid = content_identifier(
            "mutant_transcript",
            [tuple(dict.fromkeys(tids)), sha256(seq.encode()).hexdigest() if seq else None],
        )
        return {
            "hypothesis_id": hid,
            "sequence": seq.upper() if seq else None,
            "origins": None,
            "nomination_id": None,
            "variant_description": None,
            "reconstruction_strategy": None,
            "transcript_ids": tuple(dict.fromkeys(tids)),
            "unexamined": False,
            "initial": {
                "kind": "varcode_mutant_transcript",
                "transcript_ids": list(dict.fromkeys(tids)),
                "is_complete": item.is_complete,
            },
        }
    raise TypeError(f"Unsupported hypothesis type: {type(item).__name__}")


def _compare_observed_span(
    hyp_seq: str | None,
    hyp_origins: tuple[Any, ...] | None,
    obs_seq: str,
    obs_origins: tuple[Any, ...],
    flank: int,
) -> str:
    """Compare one covered observed RNA interval against one hypothesis sequence."""
    if not hyp_seq or not obs_seq:
        return "unexamined"
    if "N" in obs_seq:
        return "unexamined"
    pos = hyp_seq.find(obs_seq)
    if pos >= 0:
        if hyp_origins is not None and any(obs_origins):
            while pos >= 0:
                if hyp_origins[pos : pos + len(obs_seq)] == obs_origins:
                    return "compatible"
                pos = hyp_seq.find(obs_seq, pos + 1)
            return "contradicted"
        return "compatible"

    eff_flank = min(flank, len(obs_seq) // 2)
    if eff_flank < 1:
        return "unexamined"
    left = _unique_substring_offset(hyp_seq, obs_seq[:eff_flank])
    right = _unique_substring_offset(hyp_seq, obs_seq[-eff_flank:])
    if left is not None and right is not None and right >= left:
        if hyp_origins is not None and any(obs_origins):
            if (
                obs_origins[:eff_flank] != hyp_origins[left : left + eff_flank]
                or obs_origins[-eff_flank:] != hyp_origins[right : right + eff_flank]
            ):
                return "unexamined"
        return "contradicted"
    if left is not None or right is not None:
        # One unique shared anchor flank extends into a conflicting downstream/upstream
        # segment (for example, an observed exon extension that diverges from the
        # alternative hypothesis beyond a shared junction).
        if left is not None and left + len(obs_seq) <= len(hyp_seq):
            if hyp_origins is None or not any(obs_origins) or (
                obs_origins[:eff_flank] == hyp_origins[left : left + eff_flank]
            ):
                if hyp_seq[left : left + len(obs_seq)] != obs_seq:
                    return "contradicted"
        if right is not None and right + eff_flank >= len(obs_seq):
            start = right + eff_flank - len(obs_seq)
            if start >= 0 and (
                hyp_origins is None
                or not any(obs_origins)
                or obs_origins[-eff_flank:] == hyp_origins[right : right + eff_flank]
            ):
                if hyp_seq[start : start + len(obs_seq)] != obs_seq:
                    return "contradicted"
    return "unexamined"


def local_variant_matches_path(
    variant: Any,
    sequence: str,
    canon_positions: Sequence[tuple[str, int, str] | None],
    reference_name: str | None,
) -> bool:
    """Return whether ``sequence`` and ``canon_positions`` carry ``variant``'s ALT allele."""
    from .dna import reverse_complement_dna

    v_contig = _canonical_contig(variant.contig, reference_name)
    ref = str(variant.ref or "").upper()
    alt = str(variant.alt or "").upper()
    v_start0 = int(variant.start) - 1
    seq_upper = sequence.upper()
    n = len(canon_positions)

    if len(ref) == len(alt) and ref:
        # SNV or MNV occupying contiguous genomic coordinates [v_start0, v_start0 + L).
        span = len(ref)
        alt_rc = reverse_complement_dna(alt)
        for idx in range(n - span + 1):
            pos = canon_positions[idx]
            if pos is None or pos[0] != v_contig:
                continue
            strand = pos[2]
            if strand == "+" and pos[1] == v_start0:
                if all(
                    canon_positions[idx + k] == (v_contig, v_start0 + k, "+")
                    for k in range(span)
                ) and seq_upper[idx : idx + span] == alt:
                    return True
            elif strand == "-" and pos[1] == v_start0 + span - 1:
                if all(
                    canon_positions[idx + k] == (v_contig, v_start0 + span - 1 - k, "-")
                    for k in range(span)
                ) and seq_upper[idx : idx + span] == alt_rc:
                    return True
        return False

    if not ref and alt:
        # Pure insertion between 0-based coordinates (v_start0) and (v_start0 + 1).
        left_plus, right_plus = (v_contig, v_start0, "+"), (v_contig, v_start0 + 1, "+")
        left_minus, right_minus = (v_contig, v_start0 + 1, "-"), (v_contig, v_start0, "-")
        alt_rc = reverse_complement_dna(alt)
        ins_len = len(alt)
        for idx in range(n - ins_len - 1):
            pos = canon_positions[idx]
            if pos is None or pos[0] != v_contig:
                continue
            end_idx = idx + 1 + ins_len
            if pos == left_plus and canon_positions[end_idx] == right_plus:
                if (
                    all(p is None for p in canon_positions[idx + 1 : end_idx])
                    and seq_upper[idx + 1 : end_idx] == alt
                ):
                    return True
            elif pos == left_minus and canon_positions[end_idx] == right_minus:
                if (
                    all(p is None for p in canon_positions[idx + 1 : end_idx])
                    and seq_upper[idx + 1 : end_idx] == alt_rc
                ):
                    return True
        return False

    if ref:
        # Deletion or unequal-length delins replacing 0-based [v_start0, v_start0 + len(ref)).
        v_end0 = v_start0 + len(ref)
        left_plus, right_plus = (v_contig, v_start0 - 1, "+"), (v_contig, v_end0, "+")
        left_minus, right_minus = (v_contig, v_end0, "-"), (v_contig, v_start0 - 1, "-")
        alt_rc = reverse_complement_dna(alt) if alt else ""
        mid_len = len(alt)
        for idx in range(n - mid_len - 1):
            pos = canon_positions[idx]
            if pos is None or pos[0] != v_contig:
                continue
            end_idx = idx + 1 + mid_len
            if pos == left_plus and canon_positions[end_idx] == right_plus:
                if seq_upper[idx + 1 : end_idx] == alt:
                    return True
            elif pos == left_minus and canon_positions[end_idx] == right_minus:
                if seq_upper[idx + 1 : end_idx] == alt_rc:
                    return True
    return False


def match_nominations_to_path(
    path: ObservedTranscriptPath,
    nominations: Sequence[VariantNomination],
    *,
    max_intron_distance: int = 500_000,
) -> tuple[dict[str, Any], ...]:
    """Link an :class:`ObservedTranscriptPath` to ``0..N`` compatible :class:`VariantNomination` records."""
    ref_name = path.reference_name
    positions = path.base_positions()
    canon_positions = tuple(
        (_canonical_contig(p[0], ref_name), p[1], p[2]) if p is not None else None
        for p in positions
    )
    matched: list[dict[str, Any]] = []

    for nom in nominations:
        strategy = nomination_strategy(nom)
        variant = nom.variant
        desc = getattr(variant, "short_description", None) or str(variant)

        # 1. Local literal variant match: path covers the variant's genomic coordinates with ALT.
        if nom.local_variant is not None and any(canon_positions):
            if local_variant_matches_path(
                nom.local_variant, path.sequence, canon_positions, ref_name
            ):
                matched.append(
                    {
                        "record_id": nom.record_id,
                        "variant": desc,
                        "strategy": strategy,
                        "match_basis": "local_allele_overlap",
                    }
                )
                continue

        # 2. Structural breakend / junction nomination match.
        if nom.geometry is not None and nom.geometry.junctions and path.blocks:
            found_basis: str | None = None
            # Build partner boundary pairs from explicit junctions or adjacent non-collinear blocks.
            block_pairs: list[tuple[tuple[int, int, str, int, int, str], tuple[int, int, str, int, int, str]]] = []
            for left_b, right_b in zip(path.blocks, path.blocks[1:]):
                if left_b[2] != right_b[2] or left_b[5] != right_b[5]:
                    block_pairs.append((left_b, right_b))
                else:
                    # Same contig & strand: check non-collinear or large skip/duplication.
                    if left_b[5] == "+" and right_b[3] != left_b[4]:
                        block_pairs.append((left_b, right_b))
                    elif left_b[5] == "-" and left_b[3] != right_b[4]:
                        block_pairs.append((left_b, right_b))

            for left_b, right_b in block_pairs:
                d_contig = _canonical_contig(left_b[2], ref_name)
                a_contig = _canonical_contig(right_b[2], ref_name)
                d_strand = left_b[5]
                a_strand = right_b[5]
                d_edge = left_b[4] if d_strand == "+" else left_b[3]
                a_edge = right_b[3] if a_strand == "+" else right_b[4]

                for end1, end2 in nom.geometry.junctions:
                    for b_donor, b_acceptor in ((end1, end2), (end2, end1)):
                        bd_left = b_donor.keeps == "left"
                        ba_left = b_acceptor.keeps == "left"
                        bd_strand = "+" if bd_left else "-"
                        ba_strand = "-" if ba_left else "+"
                        bd_pos = b_donor.position if bd_left else b_donor.position - 1
                        ba_pos = b_acceptor.position if ba_left else b_acceptor.position - 1
                        if (
                            _canonical_contig(b_donor.contig, ref_name) != d_contig
                            or _canonical_contig(b_acceptor.contig, ref_name) != a_contig
                            or bd_strand != d_strand
                            or ba_strand != a_strand
                        ):
                            continue
                        if d_edge == bd_pos and a_edge == ba_pos:
                            found_basis = "exact_breakpoint"
                            break
                        # Intronic breakend spliced to exonic donor/acceptor boundaries on the kept side.
                        d_dist = (bd_pos - d_edge) if d_strand == "+" else (d_edge - bd_pos)
                        a_dist = (a_edge - ba_pos) if a_strand == "+" else (ba_pos - a_edge)
                        if 0 <= d_dist <= max_intron_distance and 0 <= a_dist <= max_intron_distance:
                            found_basis = "spliced_breakpoint_compatible"
                    if found_basis == "exact_breakpoint":
                        break
                if found_basis == "exact_breakpoint":
                    break

            if found_basis is not None:
                matched.append(
                    {
                        "record_id": nom.record_id,
                        "variant": desc,
                        "strategy": strategy,
                        "match_basis": found_basis,
                    }
                )

    return tuple(matched)


def reconcile_observed_path_hypotheses(
    path: ObservedTranscriptPath,
    hypotheses: Iterable[Any],
    *,
    observations: Sequence[ScopedRNAObservation] = (),
    nominations: Sequence[VariantNomination] = (),
    flank: int = 8,
    unexamined_ids: Iterable[str] = (),
    products: Sequence[LinkedProductConsequence] = (),
) -> TranscriptPathRecord:
    """Competitively reconcile proposed DNA hypotheses against one observed transcript path.

    Guarantees:
    - Order invariance: reordering ``hypotheses`` leaves statuses and support unchanged.
    - Deduplication invariance: duplicate alignments / identical observations are counted once.
    - Explicit five-state classification: ``supported``, ``contradicted``,
      ``indistinguishable``, ``no_coverage``, and ``unexamined``.
    - Initial DNA hypotheses are preserved verbatim alongside the RNA assessment.
    """
    unexamined_set = set(unexamined_ids)
    normalized = [_normalize_hypothesis(h, path.reference_name) for h in hypotheses]
    ids = [h["hypothesis_id"] for h in normalized]
    if len(set(ids)) != len(ids):
        raise ValueError("Hypothesis IDs must be unique")
    normalized.sort(key=lambda h: h["hypothesis_id"])

    obs_dedup_by_id: dict[str, ScopedRNAObservation] = {}
    for obs in observations:
        prior = obs_dedup_by_id.get(obs.observation_id)
        if prior is not None and prior != obs:
            raise ValueError(f"Conflicting ScopedRNAObservation {obs.observation_id!r}")
        obs_dedup_by_id[obs.observation_id] = obs
    dedup_observations = tuple(obs_dedup_by_id[k] for k in sorted(obs_dedup_by_id))

    # Determine distinct covered intervals across observations (or path extent when none specified).
    covered_map: dict[tuple[int, int], list[ScopedRNAObservation]] = {}
    for obs in dedup_observations:
        spans = obs.covered_intervals or (path.observed_extent,)
        for lo, hi in spans:
            if 0 <= lo < hi <= len(path.sequence):
                covered_map.setdefault((lo, hi), []).append(obs)
    if not covered_map:
        covered_map[path.observed_extent] = []

    positions = path.base_positions()
    canon_positions = tuple(
        (_canonical_contig(p[0], path.reference_name), p[1], p[2]) if p is not None else None
        for p in positions
    )

    per_hyp_regions: dict[str, list[dict[str, Any]]] = {h["hypothesis_id"]: [] for h in normalized}
    for (lo, hi), span_obs in sorted(covered_map.items()):
        obs_seq = path.sequence[lo:hi]
        obs_origins = canon_positions[lo:hi]
        unique_frags = {
            f
            for o in span_obs
            for f in o.fragment_ids
        }
        total_frags = (
            len(unique_frags)
            if unique_frags
            else sum(o.fragments for o in span_obs if o.fragments is not None)
        )
        has_coverage = bool(span_obs) and (
            total_frags > 0
            or any((o.reads or 0) > 0 for o in span_obs)
        )
        evidence_ids = sorted({o.observation_id for o in span_obs})

        raw_statuses: dict[str, str] = {}
        for hyp in normalized:
            hid = hyp["hypothesis_id"]
            if hyp["unexamined"] or hid in unexamined_set or hyp["sequence"] is None:
                raw_statuses[hid] = "unexamined"
            elif not has_coverage:
                raw_statuses[hid] = "no_coverage"
            else:
                raw_statuses[hid] = _compare_observed_span(
                    hyp["sequence"],
                    hyp["origins"],
                    obs_seq,
                    obs_origins,
                    flank,
                )

        compatible_ids = [hid for hid, st in raw_statuses.items() if st == "compatible"]
        for hyp in normalized:
            hid = hyp["hypothesis_id"]
            raw = raw_statuses[hid]
            if raw == "compatible":
                # Compatible with 2+ alternatives over this covered region -> indistinguishable;
                # uniquely compatible -> supported!
                region_status = "indistinguishable" if len(compatible_ids) > 1 else "supported"
            else:
                region_status = raw
            per_hyp_regions[hid].append(
                {
                    "interval": [lo, hi],
                    "status": region_status,
                    "evidence_ids": evidence_ids,
                    "supporting_fragments": total_frags,
                }
            )

    links: list[DNAHypothesisLink] = []
    for hyp in normalized:
        hid = hyp["hypothesis_id"]
        regions = per_hyp_regions[hid]
        states = {r["status"] for r in regions}
        if hyp["unexamined"] or hid in unexamined_set or hyp["sequence"] is None:
            overall = "unexamined"
        elif "contradicted" in states:
            overall = "contradicted"
        elif "supported" in states:
            overall = "supported"
        elif "indistinguishable" in states:
            overall = "indistinguishable"
        elif "no_coverage" in states:
            overall = "no_coverage"
        else:
            overall = "unexamined"
        links.append(
            DNAHypothesisLink(
                hypothesis_id=hid,
                status=overall,
                nomination_id=hyp["nomination_id"],
                variant_description=hyp["variant_description"],
                reconstruction_strategy=hyp["reconstruction_strategy"],
                transcript_ids=hyp["transcript_ids"],
                covered_regions=tuple(regions),
                initial_dna_hypothesis=hyp["initial"],
            )
        )

    compatible_noms = match_nominations_to_path(path, nominations)
    return TranscriptPathRecord(
        path=path,
        observations=dedup_observations,
        compatible_nominations=compatible_noms,
        hypothesis_assessments=tuple(links),
        products=tuple(products),
    )


def assess_path_consequence_with_varcode(
    path_model: Any,
    *,
    path_id: str,
    variants: Iterable[Variant] = (),
    germline_variants: Iterable[Variant] = (),
    skip_exons: Iterable[int] = (),
    peptide_lengths: Iterable[int] = (),
    candidate_id: str | None = None,
) -> LinkedProductConsequence:
    """Ask Varcode for the protein consequence of one resolved transcript path, frame, and baseline.

    Delegates directly to :func:`varcode.path_consequence.transcript_consequence`.
    When Varcode cannot justify a coding frame or protein (for example, partial
    sequence without a mapped start codon), returns ``frame_status="unresolved"``
    and ``amino_acids=None`` so the path stays available for review without
    fabricating protein sequence.
    """
    comparison = transcript_consequence(
        path_model,
        variants=variants,
        germline_variants=germline_variants,
        skip_exons=skip_exons,
        peptide_lengths=peptide_lengths,
    )
    (diff,) = comparison.paths
    product = diff.product
    ev = product.evidence or {}
    amino = product.protein_sequence
    frame_status = "resolved" if amino is not None else "unresolved"
    baselines = tuple(
        p.transcript.id
        for p in comparison.normals
        if p.transcript is not None
    )
    germline_desc = tuple(str(v) for v in ev.get("germline_variants", ()))
    all_var_desc = tuple(str(v) for v in ev.get("variants", ()))
    germline_set = set(germline_desc)
    somatic_desc = tuple(v for v in all_var_desc if v not in germline_set)

    return LinkedProductConsequence(
        path_id=path_id,
        frame_status=frame_status,
        amino_acids=amino,
        nucleotide_sequence=product.cdna_sequence,
        altered_protein_intervals=tuple(diff.altered_protein_intervals),
        novel_residues=tuple(diff.novel_residues),
        novel_junctions=tuple(diff.novel_junctions),
        ambiguous_residues=tuple(diff.ambiguous_residues),
        ambiguous_junctions=tuple(diff.ambiguous_junctions),
        baseline_transcript_ids=baselines,
        skipped_variants=tuple(str(v) for v in ev.get("skipped_variants", ())),
        unresolved_variants=tuple(str(v) for v in ev.get("unresolved_variants", ())),
        already_present_variants=tuple(str(v) for v in ev.get("already_present_variants", ())),
        germline_variants=germline_desc,
        somatic_variants=somatic_desc,
        candidate_id=candidate_id,
        translation_observed=False,
    )


def link_fusion_to_nominations(
    fusion_result: Mapping[str, Any],
    *,
    nominations: Sequence[VariantNomination] = (),
    hypotheses: Iterable[Any] = (),
    sample_id: str | None = None,
    source: str | None = None,
    flank: int = 8,
    max_intron_distance: int = 500_000,
) -> tuple[TranscriptPathRecord, ...]:
    """Adapt a supplied fusion reconstruction (with 0..N DNA nominations) into :class:`TranscriptPathRecord`s.

    A supplied RNA fusion can enter with no DNA call (``nominations=()``), and
    replaying the same fusion later with a compatible genomic
    :class:`VariantNomination` preserves the exact same observation IDs and
    support counts (counted once) while adding the genomic nomination link.
    """
    provenance = fusion_result.get("provenance") or {}
    rec_sample, rec_source = validate_evidence_scope(
        fusion_result.get("sample_id"),
        provenance.get("source"),
    )
    if sample_id is not None and sample_id != rec_sample:
        raise ValueError(f"Supplied sample_id {sample_id!r} disagrees with fusion sample_id {rec_sample!r}")
    if source is not None and source != rec_source:
        raise ValueError(f"Supplied source {source!r} disagrees with fusion source {rec_source!r}")

    ref_name = fusion_result.get("reference_name")
    raw_observations = list((fusion_result.get("evidence") or {}).get("observations") or ())
    records: list[TranscriptPathRecord] = []

    for path_row in fusion_result.get("paths") or ():
        seq = path_row["sequence"]
        raw_blocks = tuple(_normalize_block(b) for b in path_row.get("blocks", ()))
        junctions = tuple(deepcopy(dict(j)) for j in path_row.get("junctions", ()))
        inserted: list[tuple[int, int, str]] = []
        for j in junctions:
            interval = j.get("query_interval")
            if isinstance(interval, (list, tuple)) and len(interval) == 2:
                lo, hi = int(interval[0]), int(interval[1])
                if hi > lo:
                    inserted.append((lo, hi, seq[lo:hi]))
        translations = path_row.get("translations") or ()
        compat = path_row.get("compatible_transcripts") or {}
        partner_tids = tuple(
            dict.fromkeys(
                t
                for t in (
                    *(compat.get("donor") or ()),
                    *(compat.get("acceptor") or ()),
                    *(tid for tr in translations for tid in (tr.get("transcript_ids") or ())),
                    *(
                        af.get("transcript_id")
                        for tr in translations
                        for af in (tr.get("acceptor_frames") or ())
                    ),
                )
                if t
            )
        )
        raw_frame_status = path_row.get("frame_status")
        if raw_frame_status == "ambiguous":
            frame_status = "ambiguous"
        elif translations:
            frame_status = "resolved"
        else:
            frame_status = "unresolved"
        raw_pid = path_row.get("path_id")
        pid = (
            observed_path_id(seq, raw_blocks, inserted, ref_name)
            if not raw_pid or raw_pid == "supplied"
            else str(raw_pid)
        )
        obs_path = ObservedTranscriptPath(
            path_id=pid,
            sequence=seq,
            blocks=raw_blocks,
            inserted_sequences=tuple(inserted),
            observed_extent=(0, len(seq)),
            uncovered_gaps=(),
            reference_completed=False,
            junctions=junctions,
            transcript_ids=partner_tids,
            reference_name=ref_name,
            frame_status=frame_status,
            translation_observed=False,
            full_length_observed=bool(
                translations
                and all(
                    tr.get("complete_5prime") is True and tr.get("ends_with_stop_codon") is True
                    for tr in translations
                )
            ),
        )

        # Group observations by library, separating junction support from assembled-sequence support.
        by_lib: dict[str | None, list[Mapping[str, Any]]] = {}
        for o in raw_observations:
            by_lib.setdefault(o.get("library_id"), []).append(o)
        if not by_lib:
            by_lib[None] = []
        scoped_obs: list[ScopedRNAObservation] = []
        j_intervals = tuple(
            (int(j["query_interval"][0]), int(j["query_interval"][1]))
            for j in junctions
            if isinstance(j.get("query_interval"), (list, tuple)) and len(j["query_interval"]) == 2
        )
        for lib_id, lib_rows in sorted(by_lib.items(), key=lambda kv: kv[0] or ""):
            # Deduplicate physical read/fragment identities so duplicated alignment records count once.
            junction_rows = [
                o
                for o in lib_rows
                if o.get("directly_spans_junction", o.get("spans_junction", False))
            ]
            junction_frags = {
                (o["sample_id"], o.get("library_id"), o["fragment_id"])
                for o in junction_rows
            }
            junction_reads = {
                (
                    o["sample_id"],
                    o.get("library_id"),
                    o["fragment_id"],
                    o.get("read_id"),
                    o.get("mate_number", 0),
                )
                for o in junction_rows
            }
            seq_frags = {
                (o["sample_id"], o.get("library_id"), o["fragment_id"])
                for o in lib_rows
            }
            seq_reads = {
                (
                    o["sample_id"],
                    o.get("library_id"),
                    o["fragment_id"],
                    o.get("read_id"),
                    o.get("mate_number", 0),
                )
                for o in lib_rows
            }
            scoped_obs.append(
                make_scoped_observation(
                    sample_id=rec_sample,
                    source=rec_source,
                    library_id=lib_id,
                    path_id=pid,
                    support_kind="junction",
                    scope="fusion_junction_span",
                    measurement_unit="fragments",
                    reads=len(junction_reads),
                    fragments=len(junction_frags),
                    fragment_ids=junction_frags,
                    covered_intervals=j_intervals or ((0, len(seq)),),
                )
            )
            scoped_obs.append(
                make_scoped_observation(
                    sample_id=rec_sample,
                    source=rec_source,
                    library_id=lib_id,
                    path_id=pid,
                    support_kind="assembled_sequence",
                    scope="fusion_assembled_sequence",
                    measurement_unit="fragments",
                    reads=len(seq_reads),
                    fragments=len(seq_frags),
                    fragment_ids=seq_frags,
                    covered_intervals=((0, len(seq)),),
                )
            )

        reconciled = reconcile_observed_path_hypotheses(
            obs_path,
            hypotheses,
            observations=tuple(scoped_obs),
            nominations=nominations,
            flank=flank,
        )
        # Apply custom max_intron_distance if needed.
        if nominations and max_intron_distance != 500_000:
            reconciled = replace(
                reconciled,
                compatible_nominations=match_nominations_to_path(
                    obs_path, nominations, max_intron_distance=max_intron_distance
                ),
            )
        records.append(reconciled)

    return tuple(records)


def observed_path_from_varcode_product(
    product: RealizedTranscriptProduct,
    *,
    path_id: str | None = None,
    reference_name: str | None = None,
    transcript_ids: Sequence[str] = (),
    gene_ids: Sequence[str] = (),
    gene_names: Sequence[str] = (),
    phase: Sequence[tuple[str, str]] = (),
    uncovered_gaps: Sequence[tuple[int, int]] = (),
    reference_completed: bool = False,
) -> ObservedTranscriptPath:
    """Construct an :class:`ObservedTranscriptPath` from a Varcode ``RealizedTranscriptProduct``."""
    seq = product.cdna_sequence
    if not seq:
        raise ValueError("RealizedTranscriptProduct requires a nonempty cdna_sequence")
    raw_positions = product_positions(product) if product.base_origins else ()
    blocks = tuple(_normalize_block(b) for b in position_runs(raw_positions)) if raw_positions else ()
    inserted: list[tuple[int, int, str]] = []
    if raw_positions:
        start = None
        for idx, pos in enumerate(raw_positions):
            if pos is None:
                if start is None:
                    start = idx
            elif start is not None:
                inserted.append((start, idx, seq[start:idx]))
                start = None
        if start is not None:
            inserted.append((start, len(seq), seq[start:]))
    junctions: list[dict[str, Any]] = []
    for left_b, right_b in zip(blocks, blocks[1:]):
        if left_b[2] != right_b[2] or left_b[5] != right_b[5] or (
            left_b[5] == "+" and right_b[3] != left_b[4]
        ) or (left_b[5] == "-" and left_b[3] != right_b[4]):
            junctions.append(
                {
                    "query_interval": [left_b[1], right_b[0]],
                    "left": {"contig": left_b[2], "position": left_b[4] if left_b[5] == "+" else left_b[3], "strand": left_b[5]},
                    "right": {"contig": right_b[2], "position": right_b[3] if right_b[5] == "+" else right_b[4], "strand": right_b[5]},
                    "relation": "chimeric_join" if left_b[2] != right_b[2] else "splice_or_indel_join",
                }
            )
    ref = reference_name or getattr(getattr(product.transcript, "genome", None), "reference_name", None)
    tids = list(transcript_ids)
    gids = list(gene_ids)
    gnames = list(gene_names)
    if product.transcript is not None:
        tids.append(product.transcript.id)
        if getattr(product.transcript, "gene_id", None):
            gids.append(product.transcript.gene_id)
        if getattr(product.transcript, "gene_name", None):
            gnames.append(product.transcript.gene_name)
    pid = path_id or observed_path_id(seq, blocks, inserted, ref)
    return ObservedTranscriptPath(
        path_id=pid,
        sequence=seq,
        blocks=blocks,
        inserted_sequences=tuple(inserted),
        observed_extent=(0, len(seq)),
        uncovered_gaps=tuple(uncovered_gaps),
        reference_completed=reference_completed,
        junctions=tuple(junctions),
        gene_ids=tuple(gids),
        gene_names=tuple(gnames),
        transcript_ids=tuple(tids),
        phase=tuple(phase),
        reference_name=ref,
        frame_status="resolved" if product.protein_sequence is not None else "unresolved",
        translation_observed=False,
        full_length_observed=bool(product.start_codon_present and product.protein_sequence is not None),
    )


def attach_transcript_paths(
    candidate_set: Any,
    path_records: Sequence[TranscriptPathRecord | Mapping[str, Any]],
) -> Any:
    """Return a copy of ``candidate_set`` carrying validated :class:`TranscriptPathRecord` links."""
    merged = merge_transcript_path_records(
        getattr(candidate_set, "transcript_paths", ()),
        path_records,
    )
    return replace(candidate_set, transcript_paths=merged)
