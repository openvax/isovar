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

"""Opt-in, bounded adapter-profile inference from read samples (#309).

Infers versioned :class:`isovar.ReadEndProfile` configurations from a bounded,
spatially stratified sample of reads when exact adapter sequences are not
supplied. Inference remains strictly separate from trimming:

- Evaluates a versioned catalogue of documented RNA-seq adapters/primers
  (Illumina TruSeq, Nextera, 10x/SMARTer TSO, ONT cDNA SSP/VNP, PacBio
  Iso-Seq) per ``(read_group, mate)`` using error-tolerant full and partial
  terminal matching.
- Validates every candidate on a held-out split of sampled reads and enforces
  biological-insert diversity plus alignment-origin checks so overexpressed
  transcripts, shared transcript starts, poly-A/T tails, and genomic
  adapter-like motifs are rejected rather than mislabelled as technical
  adapters.
- Reports enriched unknown terminal motifs as labelled
  :class:`NovelMotifCandidate` entries without automatically excising them.
- Returns explicit ``insufficient_sample``, ``no_adapter_detected``, and
  ``ambiguous_tie`` outcomes rather than guessing a nearest kit or claiming
  prior trimming.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
import math
import os
from typing import Any, Literal

import pysam

from .default_parameters import READ_END_WINDOW
from .dna import reverse_complement_dna
from .read_end_profiles import (
    DEFAULT_CALIBRATED_ERROR_RATE,
    DEFAULT_MIN_CLIP_BASE_QUALITY,
    UNKNOWN_PROFILE,
    Adapter,
    CalibrationErrorRateSource,
    LibraryCalibration,
    ReadEndProfile,
    ReadLibraryProvenance,
)
from .read_identity import read_group as pysam_read_group, segment_identity

ADAPTER_CATALOGUE_VERSION = "1.1"
ADAPTER_INFERENCE_METHOD_VERSION = "1.2"

_ILLUMINA_DOC = "Illumina Adapter Sequences Document #1000000002694"
_TENX_DOC = "10x Genomics Chromium & Clontech SMARTer technical documentation"
_ONT_DOC = "Oxford Nanopore Technologies Dorado cDNA primer profiles"
_ONT_LIGATION_DOC = "Oxford Nanopore Technologies Ligation Sequencing Kit (LSK109/LSK110/LSK114/PCS109)"
_PACBIO_DOC = "PacBio Iso-Seq / Kinnex Clontech primer documentation"

BUILTIN_ADAPTER_CATALOGUE: tuple[Adapter, ...] = (
    Adapter(
        name="illumina_truseq_r1_3p",
        sequence="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        end="right",
        mate=1,
        min_overlap=10,
        max_error_rate=0.15,
        role="adapter",
        source=_ILLUMINA_DOC,
    ),
    Adapter(
        name="illumina_truseq_r2_3p",
        sequence="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        end="right",
        mate=2,
        min_overlap=10,
        max_error_rate=0.15,
        role="adapter",
        source=_ILLUMINA_DOC,
    ),
    Adapter(
        name="illumina_truseq_universal_3p",
        sequence="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        end="right",
        mate=0,
        min_overlap=10,
        max_error_rate=0.15,
        role="adapter",
        source=_ILLUMINA_DOC,
    ),
    Adapter(
        name="illumina_nextera_3p",
        sequence="CTGTCTCTTATACACATCT",
        end="right",
        mate=0,
        min_overlap=10,
        max_error_rate=0.15,
        role="adapter",
        source=_ILLUMINA_DOC,
    ),
    Adapter(
        name="smarter_10x_tso_5p",
        sequence="AAGCAGTGGTATCAACGCAGAGTACATGGG",
        end="left",
        mate=0,
        min_overlap=10,
        max_error_rate=0.15,
        role="primer",
        source=_TENX_DOC,
    ),
    Adapter(
        name="tenx_read1_5p",
        sequence="CTACACGACGCTCTTCCGATCT",
        end="left",
        mate=1,
        min_overlap=10,
        max_error_rate=0.15,
        role="adapter",
        source=_TENX_DOC,
    ),
    Adapter(
        name="ont_cdna_ssp_5p",
        sequence="TTTCTGTTGGTGCTGATATTGCT",
        end="left",
        mate=0,
        min_overlap=10,
        max_error_rate=0.20,
        role="primer",
        source=_ONT_DOC,
    ),
    Adapter(
        name="ont_cdna_vnp_3p",
        sequence="ACTTGCCTGTCGCTCTATCTTC",
        end="right",
        mate=0,
        min_overlap=10,
        max_error_rate=0.20,
        role="primer",
        source=_ONT_DOC,
    ),
    Adapter(
        name="ont_ligation_5p",
        sequence="TGTACTTCGTTCAGTTACGTATTGCT",
        end="left",
        mate=0,
        min_overlap=12,
        max_error_rate=0.15,
        role="adapter",
        source=_ONT_LIGATION_DOC,
    ),
    Adapter(
        name="pacbio_isoseq_5p",
        sequence="AAGCAGTGGTATCAACGCAGAGTAC",
        end="left",
        mate=0,
        min_overlap=10,
        max_error_rate=0.15,
        role="primer",
        source=_PACBIO_DOC,
    ),
    Adapter(
        name="pacbio_isoseq_3p",
        sequence="GTACTCTGCGTTGATACCACTGCTT",
        end="right",
        mate=0,
        min_overlap=10,
        max_error_rate=0.15,
        role="primer",
        source=_PACBIO_DOC,
    ),
)

InferenceStatus = Literal[
    "supported",
    "no_adapter_detected",
    "insufficient_sample",
    "ambiguous_tie",
]


@dataclass(frozen=True)
class SampledRead:
    """Minimal immutable representation of one sampled read in sequencing orientation."""

    qname: str
    sequence: str
    read_group: str = ""
    mate: int = 0
    left_soft_clip: int = 0
    right_soft_clip: int = 0
    is_mapped: bool = False
    locus_key: str = ""
    has_qualities: bool = True
    aligned_bases: int = 0
    aligned_edits: int | float | None = None
    edit_source: CalibrationErrorRateSource | None = None
    aligned_core_median_quality: int | None = None
    aligned_at_bases: int = 0
    aligned_gc_bases: int = 0


@dataclass(frozen=True)
class AdapterCandidateEvidence:
    """Discovery and held-out validation statistics for one catalogue adapter."""

    adapter: Adapter
    orientation: Literal["+", "-"]
    discovery_hits: int
    discovery_total: int
    heldout_hits: int
    heldout_total: int
    distinct_loci_discovery: int
    distinct_loci_heldout: int
    aligned_only_fraction: float
    mean_error_rate: float
    accepted: bool
    rejection_reason: str | None = None
    matched_end: Literal["left", "right"] | None = None

    @property
    def discovery_rate(self) -> float:
        return self.discovery_hits / self.discovery_total if self.discovery_total else 0.0

    @property
    def heldout_rate(self) -> float:
        return self.heldout_hits / self.heldout_total if self.heldout_total else 0.0

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.adapter.name,
            "sequence": self.adapter.sequence,
            "end": self.adapter.end,
            "mate": self.adapter.mate,
            "role": self.adapter.role,
            "source": self.adapter.source,
            "orientation": self.orientation,
            "discovery_hits": self.discovery_hits,
            "discovery_total": self.discovery_total,
            "discovery_rate": round(self.discovery_rate, 6),
            "heldout_hits": self.heldout_hits,
            "heldout_total": self.heldout_total,
            "heldout_rate": round(self.heldout_rate, 6),
            "distinct_loci_discovery": self.distinct_loci_discovery,
            "distinct_loci_heldout": self.distinct_loci_heldout,
            "aligned_only_fraction": round(self.aligned_only_fraction, 6),
            "mean_error_rate": round(self.mean_error_rate, 6),
            "accepted": self.accepted,
            "rejection_reason": self.rejection_reason,
        }


@dataclass(frozen=True)
class NovelMotifCandidate:
    """Enriched terminal motif absent from the catalogue (labelled only, never auto-trimmed)."""

    sequence: str
    end: Literal["left", "right"]
    mate: int
    discovery_hits: int
    heldout_hits: int
    distinct_loci: int
    status: str = "unvalidated_novel_candidate"

    def to_dict(self) -> dict[str, Any]:
        return {
            "sequence": self.sequence,
            "end": self.end,
            "mate": self.mate,
            "discovery_hits": self.discovery_hits,
            "heldout_hits": self.heldout_hits,
            "distinct_loci": self.distinct_loci,
            "status": self.status,
        }


@dataclass(frozen=True)
class ReadGroupInferenceResult:
    """Inference outcome for one ``(read_group, mate)`` stratum."""

    read_group: str
    mate: int
    status: InferenceStatus
    sampled_reads: int
    discovery_reads: int
    heldout_reads: int
    distinct_loci: int
    selected_adapters: tuple[Adapter, ...]
    candidate_evidence: tuple[AdapterCandidateEvidence, ...]
    tied_candidates: tuple[str, ...]
    novel_candidates: tuple[NovelMotifCandidate, ...]
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "read_group": self.read_group,
            "mate": self.mate,
            "status": self.status,
            "sampled_reads": self.sampled_reads,
            "discovery_reads": self.discovery_reads,
            "heldout_reads": self.heldout_reads,
            "distinct_loci": self.distinct_loci,
            "selected_adapters": [
                {
                    "name": a.name,
                    "sequence": a.sequence,
                    "end": a.end,
                    "mate": a.mate,
                    "role": a.role,
                    "source": a.source,
                }
                for a in self.selected_adapters
            ],
            "tied_candidates": list(self.tied_candidates),
            "candidate_evidence": [c.to_dict() for c in self.candidate_evidence],
            "novel_candidates": [n.to_dict() for n in self.novel_candidates],
            "note": self.note,
        }


@dataclass(frozen=True)
class AdapterInferenceReport:
    """Complete bounded adapter-profile inference result and provenance."""

    catalogue_version: str
    method_version: str
    scope: str
    inspected_records: int
    sampled_reads: int
    distinct_contigs_sampled: int
    groups: tuple[ReadGroupInferenceResult, ...]
    profile_by_read_group: dict[str, ReadEndProfile]
    calibration: LibraryCalibration = LibraryCalibration()

    @property
    def read_end_profile(self) -> ReadEndProfile | dict[str, ReadEndProfile]:
        """Return a ReadEndProfile (or RG mapping) ready for ``ReadCollector``."""
        if len(self.profile_by_read_group) == 1 and "" in self.profile_by_read_group:
            return self.profile_by_read_group[""]
        if not self.profile_by_read_group:
            return UNKNOWN_PROFILE
        return dict(self.profile_by_read_group)

    def to_dict(self) -> dict[str, Any]:
        return {
            "catalogue_version": self.catalogue_version,
            "method_version": self.method_version,
            "scope": self.scope,
            "inspected_records": self.inspected_records,
            "sampled_reads": self.sampled_reads,
            "distinct_contigs_sampled": self.distinct_contigs_sampled,
            "calibration": self.calibration.to_dict(),
            "groups": [g.to_dict() for g in self.groups],
        }


def _has_pure_or_near_homopolymer_edge(edge: str, base: str, min_len: int = 10) -> bool:
    """Fast check for >= min_len terminal homopolymer runs (>= 85% base, no trailing mismatch)."""
    if len(edge) < min_len:
        return False
    prefix = edge[:min_len]
    return prefix.count(base) >= math.ceil(min_len * 0.85)


def calibrate_library_from_reads(
    reads: Sequence[SampledRead],
    *,
    min_reads: int = 10,
) -> LibraryCalibration:
    """Infer empirical error rate, quality floor, and 2-color poly-G gating from sampled reads.

    Uses only sequence, CIGAR, alignment edit tags (``NM`` / STAR ``nM``),
    and aligned-core base qualities — never BAM ``@RG PL`` or instrument strings.
    Falls back to conservative defaults when fewer than ``min_reads`` are available.
    """
    n_reads = len(reads)
    if n_reads < min_reads:
        return LibraryCalibration(sampled_reads=n_reads, error_rate_source="default")

    lengths = sorted(len(r.sequence) for r in reads if r.sequence)
    median_len = lengths[len(lengths) // 2] if lengths else 0

    at_total = sum(r.aligned_at_bases for r in reads)
    gc_total = sum(r.aligned_gc_bases for r in reads)
    if at_total + gc_total < 200:
        for r in reads:
            seq = r.sequence
            step = max(1, len(seq) // 200)
            sample = seq[::step]
            at_total += sample.count("A") + sample.count("T")
            gc_total += sample.count("G") + sample.count("C")
    bg_at = (
        round(min(0.75, max(0.25, at_total / (at_total + gc_total))), 4)
        if at_total + gc_total >= 200
        else 0.50
    )

    core_medians = sorted(
        r.aligned_core_median_quality
        for r in reads
        if r.has_qualities and r.aligned_core_median_quality is not None
    )
    if core_medians:
        aligned_q50: int | None = core_medians[len(core_medians) // 2]
        min_clip_q = min(DEFAULT_MIN_CLIP_BASE_QUALITY, max(3, aligned_q50 // 2))
    else:
        aligned_q50 = None
        min_clip_q = DEFAULT_MIN_CLIP_BASE_QUALITY

    edit_rates: list[float] = []
    source_counts: Counter[CalibrationErrorRateSource] = Counter()
    for r in reads:
        if r.aligned_bases >= 20 and r.aligned_edits is not None and r.edit_source is not None:
            edit_rates.append(min(0.35, max(0.0, r.aligned_edits / r.aligned_bases)))
            source_counts[r.edit_source] += 1

    if len(edit_rates) >= max(3, min_reads // 2):
        edit_rates.sort()
        p50_idx = len(edit_rates) // 2
        p75_idx = min(len(edit_rates) - 1, int(len(edit_rates) * 0.75))
        empirical_err = round(min(0.18, max(0.02, edit_rates[p75_idx])), 4)
        aligned_base_err: float | None = round(min(0.25, max(0.0005, edit_rates[p50_idx])), 5)
        err_source: CalibrationErrorRateSource = source_counts.most_common(1)[0][0]
    elif aligned_q50 is not None:
        raw_phred_err = 10.0 ** (-aligned_q50 / 10.0)
        empirical_err = round(min(0.18, max(0.02, raw_phred_err * 2.0)), 4)
        aligned_base_err = round(min(0.25, max(0.0005, raw_phred_err)), 5)
        err_source = "base_quality"
    else:
        empirical_err = DEFAULT_CALIBRATED_ERROR_RATE
        aligned_base_err = None
        err_source = "default"

    adapter_max_err = round(min(0.22, max(0.12, 0.10 + empirical_err)), 4)

    # Check 3'-end sequencing-orientation soft-clipped poly-G asymmetry (2-color SBS signature).
    clip_3g = clip_3c = clip_5g = clip_5c = 0
    for r in reads:
        if r.right_soft_clip >= 10:
            rc_edge = r.sequence[-r.right_soft_clip :][::-1]
            if _has_pure_or_near_homopolymer_edge(rc_edge, "G"):
                clip_3g += 1
            if _has_pure_or_near_homopolymer_edge(rc_edge, "C"):
                clip_3c += 1
        if r.left_soft_clip >= 10:
            lc_edge = r.sequence[: r.left_soft_clip]
            if _has_pure_or_near_homopolymer_edge(lc_edge, "G"):
                clip_5g += 1
            if _has_pure_or_near_homopolymer_edge(lc_edge, "C"):
                clip_5c += 1
    has_3p_g_enrichment = clip_3g >= 3 and clip_3g > 2 * (clip_3c + clip_5g + clip_5c)
    trim_dark_cycle_poly_g = has_3p_g_enrichment or (median_len < 300)

    return LibraryCalibration(
        empirical_error_rate=empirical_err,
        background_at_fraction=bg_at,
        median_read_length=median_len,
        aligned_core_median_quality=aligned_q50,
        min_clip_base_quality=min_clip_q,
        adapter_max_error_rate=adapter_max_err,
        trim_dark_cycle_poly_g=trim_dark_cycle_poly_g,
        sampled_reads=n_reads,
        error_rate_source=err_source,
        aligned_base_error_rate=aligned_base_err,
    )


def _sampled_read_from_pysam(record: pysam.AlignedSegment) -> SampledRead | None:
    if record.is_secondary or record.is_supplementary or record.is_duplicate or record.is_qcfail:
        return None
    seq = record.query_sequence
    if not seq:
        return None
    seq_bam = seq.upper()
    cigartuples = record.cigartuples or ()
    is_mapped = not record.is_unmapped and record.reference_id >= 0 and record.reference_start >= 0
    if is_mapped:
        # Use query_alignment_start/end so H+S CIGARs (e.g. 10H20S80M) measure real soft clips.
        bam_left_clip = record.query_alignment_start
        bam_right_clip = max(0, len(seq_bam) - record.query_alignment_end)
    else:
        bam_left_clip = cigartuples[0][1] if cigartuples and cigartuples[0][0] == 4 else 0
        bam_right_clip = cigartuples[-1][1] if cigartuples and cigartuples[-1][0] == 4 else 0
    if record.is_reverse:
        seq = reverse_complement_dna(seq_bam)
        left_clip, right_clip = bam_right_clip, bam_left_clip
    else:
        seq = seq_bam
        left_clip, right_clip = bam_left_clip, bam_right_clip

    if record.is_paired:
        if record.is_read1:
            mate = 1
        elif record.is_read2:
            mate = 2
        else:
            mate = 0
    else:
        mate = 0

    aligned_bases = 0
    aligned_edits: int | float | None = None
    edit_source: CalibrationErrorRateSource | None = None
    aligned_at_bases = 0
    aligned_gc_bases = 0
    aligned_core_median_q: int | None = None

    if is_mapped:
        # Group reads within 500 bp on the same contig as one locus for diversity checking.
        locus_key = f"loc:{record.reference_id}:{record.reference_start // 500}"
        aligned_m = sum(length for op, length in cigartuples if op in (0, 7, 8))
        indels = sum(length for op, length in cigartuples if op in (1, 2))
        aligned_bases = aligned_m + indels
        if aligned_bases > 0:
            if record.has_tag("NM"):
                try:
                    aligned_edits = int(record.get_tag("NM"))
                    edit_source = "nm_tag"
                except (TypeError, ValueError):
                    aligned_edits = None
            elif record.has_tag("nM"):
                try:
                    # STAR's nM tag counts mismatches across both mates of a mapped pair.
                    raw_nm = int(record.get_tag("nM"))
                    per_mate_nm = (
                        raw_nm / 2.0
                        if (record.is_paired and not record.mate_is_unmapped)
                        else float(raw_nm)
                    )
                    aligned_edits = per_mate_nm + indels
                    edit_source = "star_nm_tag"
                except (TypeError, ValueError):
                    aligned_edits = None
            elif any(op in (7, 8) for op, _ in cigartuples):
                aligned_edits = (
                    sum(length for op, length in cigartuples if op == 8) + indels
                )
                edit_source = "cigar_ops"
        core_lo = bam_left_clip
        core_hi = len(seq_bam) - bam_right_clip
        if core_hi > core_lo:
            core = seq_bam[core_lo:core_hi]
            step = max(1, len(core) // 200)
            sampled_core = core[::step]
            aligned_at_bases = sampled_core.count("A") + sampled_core.count("T")
            aligned_gc_bases = sampled_core.count("G") + sampled_core.count("C")
    else:
        mid = len(seq) // 2
        core = seq[max(0, mid - 10) : min(len(seq), mid + 10)]
        locus_key = f"insert:{core}"
        core_lo, core_hi = 0, len(seq_bam)

    quals = record.query_qualities
    if quals is not None:
        qslice = quals[core_lo:core_hi] if core_hi > core_lo else quals
        if qslice:
            qstep = max(1, len(qslice) // 200)
            sampled_q = sorted(qslice[::qstep])
            aligned_core_median_q = int(sampled_q[len(sampled_q) // 2])

    return SampledRead(
        qname=record.query_name or "",
        sequence=seq,
        read_group=pysam_read_group(record),
        mate=mate,
        left_soft_clip=left_clip,
        right_soft_clip=right_clip,
        is_mapped=is_mapped,
        locus_key=locus_key,
        has_qualities=quals is not None,
        aligned_bases=aligned_bases,
        aligned_edits=aligned_edits,
        edit_source=edit_source,
        aligned_core_median_quality=aligned_core_median_q,
        aligned_at_bases=aligned_at_bases,
        aligned_gc_bases=aligned_gc_bases,
    )


def sample_reads_for_adapter_inference(
    alignment_file: str | os.PathLike[str] | pysam.AlignmentFile,
    *,
    max_reads: int = 400,
    max_inspected_records: int = 4000,
    regions: Sequence[str] | None = None,
    reference_filename: str | os.PathLike[str] | None = None,
) -> tuple[list[SampledRead], str, int, int]:
    """Sample a bounded, spatially stratified set of reads from a BAM/CRAM.

    Returns ``(sampled_reads, scope, inspected_records, distinct_contigs_sampled)``.
    Never scans an entire alignment file.
    """
    if max_reads < 1 or max_inspected_records < 1:
        raise ValueError("max_reads and max_inspected_records must be positive integers")

    libraries = getattr(alignment_file, "libraries", None)
    if libraries is not None and not isinstance(alignment_file, (str, os.PathLike)):
        libs = list(libraries)
        if not libs:
            return [], "pooled_empty", 0, 0
        n_libs = len(libs)
        base_reads, rem_reads = divmod(max_reads, n_libs)
        base_insp, rem_insp = divmod(max_inspected_records, n_libs)
        all_sampled: list[SampledRead] = []
        total_inspected = 0
        max_contigs = 0
        for idx, (_lib_id, lib_bam) in enumerate(libs):
            lib_read_quota = max(1, base_reads + (1 if idx < rem_reads else 0))
            lib_insp_quota = max(1, base_insp + (1 if idx < rem_insp else 0))
            sub_reads, _sub_scope, sub_insp, sub_contigs = sample_reads_for_adapter_inference(
                lib_bam,
                max_reads=lib_read_quota,
                max_inspected_records=lib_insp_quota,
                regions=regions,
                reference_filename=reference_filename,
            )
            all_sampled.extend(sub_reads)
            total_inspected += sub_insp
            max_contigs = max(max_contigs, sub_contigs)
        return all_sampled[:max_reads], "pooled_libraries", total_inspected, max_contigs

    owns_handle = isinstance(alignment_file, (str, os.PathLike))
    if owns_handle:
        from .alignment_open import open_alignment_file

        bam = open_alignment_file(
            os.fspath(alignment_file),
            reference_filename=None if reference_filename is None else os.fspath(reference_filename),
            alignment_file_cls=pysam.AlignmentFile,
        )
    else:
        bam = alignment_file
    saved_offset: int | None = None
    if not owns_handle:
        try:
            saved_offset = bam.tell()
        except Exception:
            saved_offset = None
    try:
        sampled: list[SampledRead] = []
        seen_segments: set[Any] = set()
        seen_contigs: set[int] = set()
        inspected = 0

        def _collect_from_iter(iterator, quota: int) -> None:
            nonlocal inspected
            taken = 0
            for record in iterator:
                if inspected >= max_inspected_records or len(sampled) >= max_reads or taken >= quota:
                    break
                inspected += 1
                seg_id = segment_identity(record)
                if seg_id in seen_segments:
                    continue
                item = _sampled_read_from_pysam(record)
                if item is None:
                    continue
                seen_segments.add(seg_id)
                if item.is_mapped and record.reference_id >= 0:
                    seen_contigs.add(record.reference_id)
                sampled.append(item)
                taken += 1

        has_index = False
        try:
            has_index = bool(bam.has_index())
        except Exception:
            has_index = False

        if regions:
            per_region = max(1, math.ceil(max_reads / len(regions)))
            for region in regions:
                if len(sampled) >= max_reads or inspected >= max_inspected_records:
                    break
                _collect_from_iter(bam.fetch(region=region), per_region)
            return sampled, "regional_subset", inspected, len(seen_contigs)

        if has_index:
            mapped_contigs: list[tuple[str, int]] = []
            try:
                for stat in bam.get_index_statistics():
                    if stat.mapped > 0:
                        mapped_contigs.append((stat.contig, int(stat.mapped)))
            except Exception:
                mapped_contigs = []
            if not mapped_contigs and getattr(bam, "references", None):
                # Indexed CRAM (.crai) does not expose per-contig idxstats counts;
                # stratify across declared reference contigs directly via indexed fetch.
                mapped_contigs = [(contig, 1) for contig in bam.references[:24]]

            if mapped_contigs:
                # Sample evenly across mapped contigs (capped at 24 contigs) with dynamic
                # remaining-quota redistribution so sparse/CRAM contigs don't starve sampling.
                chosen = mapped_contigs[:24]
                for idx, (contig, _) in enumerate(chosen):
                    if len(sampled) >= max_reads or inspected >= max_inspected_records:
                        break
                    remaining_reads = max_reads - len(sampled)
                    remaining_contigs = len(chosen) - idx
                    per_contig = max(1, math.ceil(remaining_reads / remaining_contigs))
                    _collect_from_iter(bam.fetch(contig), per_contig)
                # Top up from contigs that actually yielded reads first (works reliably on
                # both indexed BAM and indexed CRAM where bam.reset() cannot rewind after fetch).
                if len(sampled) < max_reads and inspected < max_inspected_records and seen_contigs:
                    populated = [bam.references[rid] for rid in sorted(seen_contigs)]
                    for idx, contig in enumerate(populated):
                        if len(sampled) >= max_reads or inspected >= max_inspected_records:
                            break
                        remaining_reads = max_reads - len(sampled)
                        remaining_contigs = len(populated) - idx
                        top_up = max(1, math.ceil(remaining_reads / remaining_contigs))
                        _collect_from_iter(bam.fetch(contig), top_up)
                # Fill any remaining quota from unmapped/remaining records if present.
                if len(sampled) < max_reads and inspected < max_inspected_records:
                    try:
                        _collect_from_iter(bam.fetch("*"), max_reads - len(sampled))
                    except Exception:
                        pass
                if len(sampled) < max_reads and inspected < max_inspected_records:
                    try:
                        bam.reset()
                    except Exception:
                        pass
                    try:
                        _collect_from_iter(bam.fetch(until_eof=True), max_reads - len(sampled))
                    except Exception:
                        pass
                scope = "genome_stratified" if len(seen_contigs) >= 2 else "regional_subset"
                return sampled, scope, inspected, len(seen_contigs)

        _collect_from_iter(bam.fetch(until_eof=True), max_reads)
        return sampled, "unindexed_head", inspected, len(seen_contigs)
    finally:
        if owns_handle:
            bam.close()
        elif saved_offset is not None:
            try:
                bam.seek(saved_offset)
            except Exception:
                pass


def _match_terminal_motif(
    sequence: str,
    motif: str,
    *,
    end: Literal["left", "right"],
    end_window: int,
    min_overlap: int,
    max_error_rate: float,
) -> tuple[int, int, int, int] | None:
    """Return ``(start, end, errors, overlap)`` in ``sequence`` coords if matched, else None."""
    import edlib  # ty: ignore[import-not-found]

    seq_len = len(sequence)
    if seq_len < min_overlap:
        return None
    win_len = min(seq_len, max(end_window, len(motif) + 12))
    if end == "left":
        win_offset = 0
        window = sequence[:win_len]
    else:
        win_offset = seq_len - win_len
        window = sequence[win_offset:]

    # 1. Full motif infix match inside the terminal window (tolerating substitutions/indels).
    max_edits = int(math.floor(len(motif) * max_error_rate))
    res = edlib.align(motif, window, mode="HW", task="locations", k=max_edits)
    dist = res["editDistance"]
    if 0 <= dist <= max_edits and res["locations"]:
        start_w, end_w = res["locations"][0]
        if start_w is not None and end_w is not None:
            return win_offset + start_w, win_offset + end_w + 1, dist, len(motif)

    # 2. Partial terminal overlap anchored at the read end via bounded SHW
    #    (catches 1-bp indel partials while bounding target length to overlap + budget).
    max_partial = min(len(motif) - 1, len(window))
    window_rev = window[::-1] if end == "right" else None
    for overlap in range(max_partial, min_overlap - 1, -1):
        budget = int(math.floor(overlap * max_error_rate))
        if end == "right":
            assert window_rev is not None
            pres = edlib.align(
                motif[:overlap][::-1],
                window_rev[: overlap + budget],
                mode="SHW",
                task="locations",
                k=budget,
            )
            pdist = pres["editDistance"]
            if 0 <= pdist <= budget and pres["locations"]:
                consumed = min(loc[1] for loc in pres["locations"] if loc[1] is not None) + 1
                if consumed <= len(window):
                    return seq_len - consumed, seq_len, pdist, overlap
        else:
            pres = edlib.align(
                motif[len(motif) - overlap :],
                window[: overlap + budget],
                mode="SHW",
                task="locations",
                k=budget,
            )
            pdist = pres["editDistance"]
            if 0 <= pdist <= budget and pres["locations"]:
                consumed = min(loc[1] for loc in pres["locations"] if loc[1] is not None) + 1
                if consumed <= len(window):
                    return 0, consumed, pdist, overlap
    return None


def _hit_is_aligned_only(read: SampledRead, hit_start: int, hit_end: int) -> bool:
    """True if a hit on a mapped read lies strictly inside CIGAR-aligned bases (not soft clips)."""
    if not read.is_mapped:
        return False
    aligned_start = read.left_soft_clip
    aligned_end = len(read.sequence) - read.right_soft_clip
    return hit_start >= aligned_start and hit_end <= aligned_end


def _is_low_complexity_or_polya(seq: str) -> bool:
    """Reject homopolymers, 2-base-dominated runs, and short tandem repeats."""
    n = len(seq)
    if not n:
        return True
    counts = Counter(seq)
    most = counts.most_common(2)
    if most[0][1] / n >= 0.70:
        return True
    if len(most) == 2 and (most[0][1] + most[1][1]) / n >= 0.85:
        return True
    # Reject short tandem repeats (period 1..7, e.g. dinucleotide, trinucleotide, or 7-mer repeats).
    max_period = min(7, n // 2)
    for period in range(2, max_period + 1):
        comparable = n - period
        if comparable >= period:
            matches = sum(seq[i] == seq[i - period] for i in range(period, n))
            if matches / comparable >= 0.75:
                return True
    return False


def _explained_by_known_sequences(motif: str, known_sequences: set[str], min_piece: int = 8) -> bool:
    """Return True if >= 70% of ``motif`` is covered by known adapters (e.g. stacked adapter junctions)."""
    if not known_sequences or not motif:
        return False
    if any(motif in known or known in motif for known in known_sequences):
        return True
    n = len(motif)
    covered = [False] * n
    for known in known_sequences:
        if len(known) < min_piece:
            continue
        for start in range(0, n - min_piece + 1):
            if motif[start : start + min_piece] not in known:
                continue
            # Extend right while substring remains in known.
            end = start + min_piece
            while end < n and motif[start : end + 1] in known:
                end += 1
            for idx in range(start, end):
                covered[idx] = True
    return sum(covered) / n >= 0.70


def _discover_novel_terminal_motifs(
    discovery_reads: Sequence[SampledRead],
    heldout_reads: Sequence[SampledRead],
    *,
    mate: int,
    matched_sequences: set[str],
    min_split_hits: int,
    min_distinct_loci: int,
    end_window: int = READ_END_WINDOW,
    kmer_size: int = 12,
) -> tuple[NovelMotifCandidate, ...]:
    """Find enriched soft-clipped terminal motifs absent from the known catalogue.

    Novel motifs are returned as labelled candidates only and are never
    automatically promoted into active trimming profiles.
    """
    candidates: list[NovelMotifCandidate] = []
    for end in ("left", "right"):
        kmer_loci: dict[str, set[str]] = defaultdict(set)
        kmer_clips: dict[str, list[str]] = defaultdict(list)

        for read in discovery_reads:
            clip_len = read.left_soft_clip if end == "left" else read.right_soft_clip
            if read.is_mapped:
                if clip_len < kmer_size:
                    continue
                clip = read.sequence[:clip_len] if end == "left" else read.sequence[-clip_len:]
            else:
                if len(read.sequence) < kmer_size:
                    continue
                clip = read.sequence[:40] if end == "left" else read.sequence[-40:]
            if _is_low_complexity_or_polya(clip):
                continue
            seen_in_read: set[str] = set()
            for idx in range(0, len(clip) - kmer_size + 1):
                km = clip[idx : idx + kmer_size]
                if km in seen_in_read or "N" in km or _is_low_complexity_or_polya(km):
                    continue
                seen_in_read.add(km)
                kmer_loci[km].add(read.locus_key)
                kmer_clips[km].append(clip)

        # Pick strongest diverse seed k-mer not already explained by a known catalogue adapter.
        ranked = sorted(
            (
                (len(clips), len(kmer_loci[km]), km)
                for km, clips in kmer_clips.items()
                if len(clips) >= min_split_hits and len(kmer_loci[km]) >= min_distinct_loci
            ),
            reverse=True,
        )
        for _disc_count, _n_loci, seed in ranked[:5]:
            if any(seed in known or known in seed for known in matched_sequences):
                continue
            # Build a conservative fixed-base consensus around the seed, stopping at variable barcode/UMI bases.
            aligned_clips = kmer_clips[seed]
            seed_offsets = [c.index(seed) for c in aligned_clips]
            # Extend right and left while consensus base frequency >= 0.70.
            consensus = list(seed)
            for step in range(1, 20):
                col = [
                    c[off + kmer_size - 1 + step]
                    for c, off in zip(aligned_clips, seed_offsets)
                    if off + kmer_size - 1 + step < len(c)
                ]
                if len(col) < max(2, len(aligned_clips) // 2):
                    break
                base, cnt = Counter(col).most_common(1)[0]
                if base not in "ACGT" or cnt / len(col) < 0.70:
                    break
                consensus.append(base)
            for step in range(1, 20):
                col = [
                    c[off - step]
                    for c, off in zip(aligned_clips, seed_offsets)
                    if off - step >= 0
                ]
                if len(col) < max(2, len(aligned_clips) // 2):
                    break
                base, cnt = Counter(col).most_common(1)[0]
                if base not in "ACGT" or cnt / len(col) < 0.70:
                    break
                consensus.insert(0, base)
            motif = "".join(consensus)
            if _is_low_complexity_or_polya(motif) or _explained_by_known_sequences(
                motif, matched_sequences
            ):
                continue

            # Validate on held-out split across diverse biological inserts.
            held_hits = 0
            all_loci: set[str] = set(kmer_loci[seed])
            for read in heldout_reads:
                clip_len = read.left_soft_clip if end == "left" else read.right_soft_clip
                if read.is_mapped and clip_len < kmer_size:
                    continue
                hit = _match_terminal_motif(
                    read.sequence,
                    motif,
                    end=end,
                    end_window=end_window,
                    min_overlap=kmer_size,
                    max_error_rate=0.15,
                )
                if hit is not None and not _hit_is_aligned_only(read, hit[0], hit[1]):
                    held_hits += 1
                    all_loci.add(read.locus_key)
            if held_hits >= min_split_hits and len(all_loci) >= min_distinct_loci:
                candidates.append(
                    NovelMotifCandidate(
                        sequence=motif,
                        end=end,
                        mate=mate,
                        discovery_hits=len(aligned_clips),
                        heldout_hits=held_hits,
                        distinct_loci=len(all_loci),
                    )
                )
                matched_sequences.add(motif)
                break
    return tuple(candidates)


def infer_adapter_profiles_from_reads(
    reads: Iterable[SampledRead],
    *,
    catalogue: Sequence[Adapter] = BUILTIN_ADAPTER_CATALOGUE,
    scope: str = "read_iterable",
    inspected_records: int | None = None,
    distinct_contigs_sampled: int = 0,
    end_window: int = READ_END_WINDOW,
    min_reads_per_group: int = 20,
    min_support_fraction: float = 0.05,
    min_split_hits: int = 3,
    min_distinct_loci: int = 2,
    max_aligned_only_fraction: float = 0.80,
    tie_tolerance: float = 0.02,
    check_reverse_complement: bool = True,
) -> AdapterInferenceReport:
    """Infer bounded, held-out-validated :class:`ReadEndProfile`s from sampled reads.

    Parameters
    ----------
    reads : iterable of SampledRead
        Bounded sample of reads (e.g. from :func:`sample_reads_for_adapter_inference`).
    catalogue : sequence of Adapter, optional
        Versioned adapter/primer catalogue to test (default ``BUILTIN_ADAPTER_CATALOGUE``).
    min_reads_per_group : int
        Minimum sampled reads in a ``(read_group, mate)`` stratum before attempting
        inference (default ``20``; fewer yields ``status="insufficient_sample"``).
    min_support_fraction : float
        Minimum held-out hit rate required to accept a catalogue adapter (default ``0.05``).
    min_split_hits : int
        Minimum hits required in BOTH discovery and held-out splits (default ``3``).
    min_distinct_loci : int
        Minimum distinct biological loci/inserts required to avoid mistaking an
        overexpressed transcript or shared TSS for a technical adapter (default ``2``).
    max_aligned_only_fraction : float
        Reject a candidate if at least this fraction of its mapped-read hits fall
        strictly inside CIGAR-aligned bases rather than soft clips (default ``0.80``).
    tie_tolerance : float
        Held-out rate margin within which two non-equivalent adapters on the same
        ``(end, mate)`` are flagged as ``ambiguous_tie`` instead of guessing.
    """
    all_reads = list(reads)
    library_calibration = calibrate_library_from_reads(all_reads)
    reads_by_rg: dict[str, list[SampledRead]] = defaultdict(list)
    grouped: dict[tuple[str, int], list[SampledRead]] = defaultdict(list)
    for read in all_reads:
        reads_by_rg[read.read_group].append(read)
        grouped[(read.read_group, read.mate)].append(read)

    group_results: list[ReadGroupInferenceResult] = []
    adapters_by_rg: dict[str, list[Adapter]] = defaultdict(list)
    both_orient_by_rg: dict[str, bool] = defaultdict(bool)
    all_rgs = sorted({rg for rg, _ in grouped} or {""})

    for (rg, mate) in sorted(grouped.keys()):
        greads = sorted(grouped[(rg, mate)], key=lambda r: (r.locus_key, r.qname))
        total_loci = len({r.locus_key for r in greads})
        if len(greads) < min_reads_per_group:
            group_results.append(
                ReadGroupInferenceResult(
                    read_group=rg,
                    mate=mate,
                    status="insufficient_sample",
                    sampled_reads=len(greads),
                    discovery_reads=0,
                    heldout_reads=0,
                    distinct_loci=total_loci,
                    selected_adapters=(),
                    candidate_evidence=(),
                    tied_candidates=(),
                    novel_candidates=(),
                    note=(
                        f"Only {len(greads)} reads sampled (< min_reads_per_group="
                        f"{min_reads_per_group}); no kit assigned."
                    ),
                )
            )
            continue

        # Deterministic 50/50 split stratified across sorted loci.
        discovery = greads[0::2]
        heldout = greads[1::2]
        evidence_rows: list[AdapterCandidateEvidence] = []
        passing_by_end_role: dict[tuple[str, str], list[AdapterCandidateEvidence]] = defaultdict(list)

        for adapter in catalogue:
            if adapter.mate != 0 and mate != 0 and adapter.mate != mate:
                continue
            opposite_end: Literal["left", "right"] = "left" if adapter.end == "right" else "right"
            orientations: list[tuple[Literal["+", "-"], Literal["left", "right"], str]] = [
                ("+", adapter.end, adapter.sequence)
            ]
            if check_reverse_complement:
                rc = reverse_complement_dna(adapter.sequence)
                # For unpaired/full-length cDNA reads (mate == 0), also test physical
                # reverse-complement read orientation (RC on the opposite end).
                if mate == 0:
                    orientations.append(("-", opposite_end, rc))
                if rc != adapter.sequence:
                    orientations.append(("-", adapter.end, rc))

            best_row: AdapterCandidateEvidence | None = None
            best_edge_dist: float = float("inf")
            for orient, test_end, motif_seq in orientations:
                disc_hits = 0
                disc_loci: set[str] = set()
                held_hits = 0
                held_loci: set[str] = set()
                mapped_hits = 0
                aligned_only_hits = 0
                err_rates: list[float] = []
                edge_distances: list[int] = []

                for split_idx, split_reads in ((0, discovery), (1, heldout)):
                    for read in split_reads:
                        hit = _match_terminal_motif(
                            read.sequence,
                            motif_seq,
                            end=test_end,
                            end_window=end_window,
                            min_overlap=adapter.min_overlap,
                            max_error_rate=adapter.max_error_rate,
                        )
                        if hit is None:
                            continue
                        h_start, h_end, errs, ov = hit
                        err_rates.append(errs / max(1, ov))
                        edge_distances.append(
                            h_start if test_end == "left" else max(0, len(read.sequence) - h_end)
                        )
                        if read.is_mapped:
                            mapped_hits += 1
                            if _hit_is_aligned_only(read, h_start, h_end):
                                aligned_only_hits += 1
                        if split_idx == 0:
                            disc_hits += 1
                            disc_loci.add(read.locus_key)
                        else:
                            held_hits += 1
                            held_loci.add(read.locus_key)

                if disc_hits == 0 and held_hits == 0:
                    continue

                aligned_frac = aligned_only_hits / mapped_hits if mapped_hits else 0.0
                mean_err = sum(err_rates) / len(err_rates) if err_rates else 0.0
                mean_edge_dist = (
                    sum(edge_distances) / len(edge_distances) if edge_distances else float("inf")
                )
                held_rate = held_hits / len(heldout) if heldout else 0.0
                disc_rate = disc_hits / len(discovery) if discovery else 0.0

                rejection: str | None = None
                if disc_hits < min_split_hits or disc_rate < min_support_fraction:
                    rejection = "below_discovery_threshold"
                elif held_hits < min_split_hits or held_rate < min_support_fraction:
                    rejection = "failed_heldout_validation"
                elif len(disc_loci | held_loci) < min_distinct_loci:
                    rejection = "single_locus_or_overexpressed_transcript"
                elif mapped_hits > 0 and aligned_frac >= max_aligned_only_fraction:
                    rejection = "genomic_or_transcript_sequence"

                row = AdapterCandidateEvidence(
                    adapter=adapter,
                    orientation=orient,
                    discovery_hits=disc_hits,
                    discovery_total=len(discovery),
                    heldout_hits=held_hits,
                    heldout_total=len(heldout),
                    distinct_loci_discovery=len(disc_loci),
                    distinct_loci_heldout=len(held_loci),
                    aligned_only_fraction=aligned_frac,
                    mean_error_rate=mean_err,
                    accepted=(rejection is None),
                    rejection_reason=rejection,
                    matched_end=test_end,
                )
                if best_row is None or (
                    row.accepted,
                    row.heldout_rate,
                    -round(mean_edge_dist, 1),
                    row.matched_end == adapter.end,
                    -row.mean_error_rate,
                ) > (
                    best_row.accepted,
                    best_row.heldout_rate,
                    -round(best_edge_dist, 1),
                    best_row.matched_end == adapter.end,
                    -best_row.mean_error_rate,
                ):
                    best_row = row
                    best_edge_dist = mean_edge_dist

            if best_row is not None:
                evidence_rows.append(best_row)
                if best_row.accepted:
                    passing_by_end_role[(adapter.end, adapter.role)].append(best_row)

        def _effective_matched_seq(cand: AdapterCandidateEvidence) -> str:
            return (
                reverse_complement_dna(cand.adapter.sequence)
                if cand.orientation == "-"
                else cand.adapter.sequence
            )

        selected_rows: list[tuple[AdapterCandidateEvidence, Adapter]] = []
        tied_names: list[str] = []
        for (_end, _role), passing in sorted(passing_by_end_role.items()):
            # Deduplicate identical matched sequences (e.g., TruSeq R1 vs TruSeq Universal).
            by_seq: dict[str, AdapterCandidateEvidence] = {}
            for cand in passing:
                eff_seq = _effective_matched_seq(cand)
                prev = by_seq.get(eff_seq)
                # Prefer mate-specific and canonical-end matches when matched sequence is identical.
                if prev is None or (
                    cand.adapter.mate == mate,
                    cand.matched_end == cand.adapter.end,
                ) > (
                    prev.adapter.mate == mate,
                    prev.matched_end == prev.adapter.end,
                ):
                    by_seq[eff_seq] = cand
            deduped = sorted(
                by_seq.values(),
                key=lambda c: (
                    c.heldout_rate,
                    c.matched_end == c.adapter.end,
                    len(_effective_matched_seq(c)),
                    -c.mean_error_rate,
                ),
                reverse=True,
            )
            top = deduped[0]
            top_eff_seq = _effective_matched_seq(top)
            competitors = [
                c
                for c in deduped[1:]
                if abs(top.heldout_rate - c.heldout_rate) <= tie_tolerance
                and _effective_matched_seq(c) not in top_eff_seq
                and top_eff_seq not in _effective_matched_seq(c)
            ]
            if competitors:
                tied_names.extend([top.adapter.name] + [c.adapter.name for c in competitors])
            else:
                # When matched as RC on the opposite end (physical reverse-strand cDNA),
                # keep the canonical (sequence, end) and enable both_orientations=True so
                # ReadEndProfile matches both forward on ``end`` and RC on the opposite end.
                # When matched as RC on the SAME end (e.g. 3' primer stored in oligo
                # orientation), emit RC on ``end`` with both_orientations=True.
                same_end_rc = (
                    top.orientation == "-"
                    and (top.matched_end is None or top.matched_end == top.adapter.end)
                )
                matched_seq = (
                    reverse_complement_dna(top.adapter.sequence)
                    if same_end_rc
                    else top.adapter.sequence
                )
                chosen_adapter = Adapter(
                    name=top.adapter.name,
                    sequence=matched_seq,
                    end=top.adapter.end,
                    mate=mate,
                    min_overlap=top.adapter.min_overlap,
                    max_error_rate=top.adapter.max_error_rate,
                    role=top.adapter.role,
                    source=top.adapter.source,
                )
                selected_rows.append((top, chosen_adapter))

        # Drop an opposite-end-RC-only match when a canonical-end winner on that same
        # physical end already explains the overlapping motif (e.g. RC(smarter_10x_tso_5p)
        # overlapping pacbio_isoseq_3p at the 3' end of Kinnex arrays).
        canonical_by_end: dict[str, list[str]] = defaultdict(list)
        for cand, _ad in selected_rows:
            if cand.matched_end is None or cand.matched_end == cand.adapter.end:
                canonical_by_end[cand.adapter.end].append(_effective_matched_seq(cand))
        selected: list[Adapter] = []
        for cand, chosen_adapter in selected_rows:
            eff_end = cand.matched_end or cand.adapter.end
            if eff_end != cand.adapter.end:
                eff_seq = _effective_matched_seq(cand)
                if any(
                    eff_seq in canon_seq or canon_seq in eff_seq
                    for canon_seq in canonical_by_end.get(eff_end, ())
                ):
                    continue
            selected.append(chosen_adapter)
            if cand.orientation == "-":
                both_orient_by_rg[rg] = True

        matched_seqs = {a.sequence for a in selected} | {
            reverse_complement_dna(a.sequence) for a in selected
        }
        novel = _discover_novel_terminal_motifs(
            discovery,
            heldout,
            mate=mate,
            matched_sequences=matched_seqs,
            min_split_hits=min_split_hits,
            min_distinct_loci=min_distinct_loci,
            end_window=end_window,
        )

        if tied_names:
            status: InferenceStatus = "ambiguous_tie"
            note = (
                f"Ambiguous held-out tie among {', '.join(sorted(set(tied_names)))}; "
                "no adapter automatically selected."
            )
            selected = []
        elif selected:
            status = "supported"
            note = "Validated on held-out read sample across diverse biological inserts."
            adapters_by_rg[rg].extend(selected)
        else:
            status = "no_adapter_detected"
            note = (
                "No catalogue adapter passed held-out validation. Absence of detected "
                "adapters does not establish prior trimming."
            )

        group_results.append(
            ReadGroupInferenceResult(
                read_group=rg,
                mate=mate,
                status=status,
                sampled_reads=len(greads),
                discovery_reads=len(discovery),
                heldout_reads=len(heldout),
                distinct_loci=total_loci,
                selected_adapters=tuple(selected),
                candidate_evidence=tuple(
                    sorted(evidence_rows, key=lambda c: (-c.heldout_rate, c.adapter.name))
                ),
                tied_candidates=tuple(sorted(set(tied_names))),
                novel_candidates=novel,
                note=note,
            )
        )

    profile_by_rg: dict[str, ReadEndProfile] = {}
    for rg in all_rgs:
        rg_reads = reads_by_rg.get(rg, ())
        rg_cal = calibrate_library_from_reads(rg_reads) if rg_reads else library_calibration
        if rg_cal.sampled_reads < 10 and library_calibration.sampled_reads >= 10:
            rg_cal = library_calibration
        effective_cal: LibraryCalibration | None = (
            rg_cal if rg_cal.sampled_reads >= 10 else None
        )
        rg_adapters = tuple(adapters_by_rg.get(rg, ()))
        if rg_adapters:
            profile_by_rg[rg] = ReadEndProfile(
                name=f"inferred_{rg or 'default'}",
                version=ADAPTER_INFERENCE_METHOD_VERSION,
                adapters=rg_adapters,
                both_orientations=bool(both_orient_by_rg.get(rg, False)),
                end_window=end_window,
                provenance=ReadLibraryProvenance(
                    sources=(
                        f"isovar.adapter_profile_inference:{ADAPTER_INFERENCE_METHOD_VERSION}",
                        f"catalogue:{ADAPTER_CATALOGUE_VERSION}",
                        f"scope:{scope}",
                    ),
                ),
                calibration=effective_cal,
            )
        elif effective_cal is not None:
            profile_by_rg[rg] = ReadEndProfile(
                name="unknown",
                version=ADAPTER_INFERENCE_METHOD_VERSION,
                adapters=(),
                end_window=end_window,
                provenance=ReadLibraryProvenance(
                    sources=(
                        f"isovar.adapter_profile_inference:{ADAPTER_INFERENCE_METHOD_VERSION}",
                        f"scope:{scope}",
                    ),
                ),
                calibration=effective_cal,
            )
        else:
            profile_by_rg[rg] = UNKNOWN_PROFILE

    return AdapterInferenceReport(
        catalogue_version=ADAPTER_CATALOGUE_VERSION,
        method_version=ADAPTER_INFERENCE_METHOD_VERSION,
        scope=scope,
        inspected_records=len(all_reads) if inspected_records is None else inspected_records,
        sampled_reads=len(all_reads),
        distinct_contigs_sampled=distinct_contigs_sampled,
        groups=tuple(group_results),
        profile_by_read_group=profile_by_rg,
        calibration=library_calibration,
    )


def infer_adapter_profiles_from_alignment(
    alignment_file: str | os.PathLike[str] | pysam.AlignmentFile,
    *,
    max_reads: int = 400,
    max_inspected_records: int = 4000,
    regions: Sequence[str] | None = None,
    reference_filename: str | os.PathLike[str] | None = None,
    **inference_kwargs,
) -> AdapterInferenceReport:
    """Sample a bounded subset of reads from ``alignment_file`` and infer adapter profiles."""
    sampled, scope, inspected, n_contigs = sample_reads_for_adapter_inference(
        alignment_file,
        max_reads=max_reads,
        max_inspected_records=max_inspected_records,
        regions=regions,
        reference_filename=reference_filename,
    )
    return infer_adapter_profiles_from_reads(
        sampled,
        scope=scope,
        inspected_records=inspected,
        distinct_contigs_sampled=n_contigs,
        **inference_kwargs,
    )


def calibrate_alignment_by_read_group(
    alignment_file: str | os.PathLike[str] | pysam.AlignmentFile,
    *,
    max_reads: int = 200,
    max_inspected_records: int = 2000,
    regions: Sequence[str] | None = None,
    reference_filename: str | os.PathLike[str] | None = None,
) -> tuple[dict[str, LibraryCalibration], LibraryCalibration | None]:
    """Infer lightweight per-read-group :class:`LibraryCalibration` values from ``alignment_file``.

    Samples a bounded read subset (preserving the caller's stream position on open
    handles) and returns ``(calibration_by_read_group, default_calibration)`` for
    automatic ``max_error_rate="auto"`` RNA consensus without requiring full adapter
    discovery.
    """
    sampled, _scope, _inspected, _n_contigs = sample_reads_for_adapter_inference(
        alignment_file,
        max_reads=max_reads,
        max_inspected_records=max_inspected_records,
        regions=regions,
        reference_filename=reference_filename,
    )
    if not sampled:
        return {}, None
    default_cal = calibrate_library_from_reads(sampled)
    by_rg_reads: dict[str, list[SampledRead]] = defaultdict(list)
    for item in sampled:
        by_rg_reads[item.read_group].append(item)
    by_rg: dict[str, LibraryCalibration] = {}
    for rg, greads in by_rg_reads.items():
        if not rg:
            continue
        rg_cal = calibrate_library_from_reads(greads)
        by_rg[rg] = rg_cal if rg_cal.sampled_reads >= 5 else default_cal
    return by_rg, default_cal
