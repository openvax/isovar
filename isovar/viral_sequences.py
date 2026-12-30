"""Observed viral-associated RNA paths without a mutation or transcript GTF."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Sequence
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import pysam
from pyensembl import Genome

from .antigen_reference import (
    GDC_REFERENCE,
    gdc_viral_panel,
    validate_alignment_reference,
)
from .contig_resolution import canonical_reference_name, resolve_declared_reference_context
from .file_identity import file_sha256 as digest
from .read_collector import ReadCollector
from .rna_library import RnaLibraryIndex, original_library_context
from .rna_path_geometry import position_runs, reverse_path
from .rna_reconstruction import discover_rna_paths, support_rna_paths
from .variant_library_counts import VariantLibraryCounts
from .viral_coding import viral_coding_predictions, viral_coding_references


def _discover_viruses(
    groups,
    regions,
    collector,
    max_discovery_reads,
    max_paths,
    min_overlap,
    *,
    max_error_rate: float | str | None = 0.0,
    min_allele_support: int = 2,
    min_allele_fraction: float = 0.20,
    calibration_by_read_group=None,
    default_calibration=None,
):
    # The shared placement index selects complete templates per contig without
    # rescanning the original library or depending on its physical record order.
    candidates, discovery, reasons = {}, [], Counter()
    for contig in sorted(regions):
        paths, counts = discover_rna_paths(
            groups,
            {contig: regions[contig]},
            collector,
            max_discovery_reads,
            max_paths,
            min_overlap,
            max_error_rate=max_error_rate,
            min_allele_support=min_allele_support,
            min_allele_fraction=min_allele_fraction,
            calibration_by_read_group=calibration_by_read_group,
            default_calibration=default_calibration,
        )
        reasons.update(counts['observation_rejections'])
        discovery.append(dict(contig=contig, paths=len(paths), **{
            key: counts[key] for key in ('target_segments', 'eligible_observed_segments',
                                        'selected_segments', 'distinct_observations', 'truncated', 'limitations')}))
        for sequence, positions in paths:
            key = sequence, positions
            rev_seq, rev_pos = reverse_path(sequence, positions)
            rev_key = (rev_seq, tuple(rev_pos))
            if key in candidates or rev_key in candidates:
                continue
            names = sorted({p[0] for p in positions if p is not None})
            candidates[key] = dict(
                id="isovar_viral_" + sha256(repr(key).encode()).hexdigest()[:24],
                sequence=sequence, placements=positions, coding=[], origin="observed_assembly",
                viral_contigs=sorted(set(names).intersection(regions)),
                other_contigs=sorted(set(names).difference(regions)),
                rna_strand="unknown", transcript_completeness="unknown",
                coding_status="unannotated", orientation="canonical_reference_orientation")
    return sorted(candidates.values(), key=lambda row: row["id"]), dict(
        scope="per_viral_contig", template_order="read_group_query_name", max_discovery_reads=max_discovery_reads, max_paths=max_paths,
        peak_discovery_observations=max((r["distinct_observations"] for r in discovery), default=0),
        min_overlap=min_overlap, contigs=discovery, truncated=any(r["truncated"] for r in discovery),
        observation_rejections=dict(reasons))


def _contig_support(contigs, candidates, support, discovery):
    counts = {name: dict(aligned_fragments=0, aligned_segments=0, unambiguous_contig_fragments=0,
                         sequence_assigned_fragments=0) for name in contigs}
    by_id = {row["id"]: row for row in candidates}
    for witness in support["witnesses"]:
        segments = defaultdict(set)
        for record in witness["records"]:
            if record["contig"] in counts and not record["sam_flag"] & 4:
                segments[record["contig"]].add(record["sam_flag"] & 192 if record["sam_flag"] & 1 else 0)
        assigned = {name for cid in witness["compatible_sequences"] for name in by_id[cid]["viral_contigs"]}
        for name, identities in segments.items():
            row = counts[name]
            row["aligned_fragments"] += 1
            row["aligned_segments"] += len(identities)
            row["unambiguous_contig_fragments"] += (
                len(segments) == 1 and not witness["competing_placement_outside_targets"])
            row["sequence_assigned_fragments"] += name in assigned
    searches = {row["contig"]: row for row in discovery["contigs"]}
    return [dict(contig=name, **counts[name],
                 unassigned_fragments=counts[name]["aligned_fragments"] - counts[name]["sequence_assigned_fragments"],
                 sequence_ids=[c["id"] for c in candidates if name in c["viral_contigs"]],
                 status=("no_eligible_alignments" if not counts[name]["aligned_fragments"] else
                         "discovery_truncated" if searches[name]["truncated"] else
                         "sequences_reconstructed" if any(name in c["viral_contigs"] for c in candidates) else
                         "aligned_but_not_reconstructed")) for name in sorted(contigs)]


def reconstruct_viral_sequences(
        bam: pysam.AlignmentFile, *, genome_fasta: str | Path, sample_id: str, source: str,
        contigs: Iterable[str] | None = None, reference_profile: str | None = GDC_REFERENCE,
        reference_name: str | None = None,
        max_discovery_reads: int = 10000, max_paths: int = 256, min_overlap: int = 30,
        scratch_dir: str | Path | None = None, reference_cache: str | Path | None = None,
        read_collector: ReadCollector | None = None, library_index: RnaLibraryIndex | None = None,
        read_filter_identity: str | None = None,
        library_counts: VariantLibraryCounts | None = None,
        max_error_rate: float | str | None = 0.0,
        min_allele_support: int = 2,
        min_allele_fraction: float = 0.20) -> dict[str, Any]:
    """Recover viral-associated nucleotide paths from the complete declared input.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        RNA aligned competitively to the supplied human/viral reference. All
        available mates and alternative placements should remain in the input.
    genome_fasta : str or Path
        Local alignment reference, used for identity checks, never gap filling.
    sample_id, source : str
        Sample and input-library identities retained with original witnesses.
    contigs : iterable of str, optional
        Viral contig names. Defaults to GDC's complete published viral panel.
        Must be supplied explicitly for a custom reference.
    reference_profile : str or None
        GDC_REFERENCE checks the exact combined dictionary and viral DNA MD5s.
        None selects a custom reference; missing BAM M5 remains unverified.
    reference_name : str or None, optional
        Explicit assembly context (for example ``GRCh38`` or ``GRCh37``) for a
        custom combined human/viral reference. Preserves assembly-dependent
        BAM/FASTA alias rules and allows sharing a verified ``library_index``
        with compatible tasks; defaults to ``None`` (never assumes ``GRCh38``).
    max_discovery_reads, max_paths, min_overlap : int
        Per-contig discovery limits and minimum exact overlap. The subsequent
        support pass always considers the full declared input.
    scratch_dir, reference_cache : str or Path, optional
        Temporary disk-index location and PyEnsembl genomic-FASTA cache root.
    read_collector : ReadCollector, optional
        Shared record/sequence policy for discovery and support; defaults to
        ReadCollector.for_rna_paths(). Original mate identities remain separate;
        the small-variant merge_overlapping_fragments override is unsupported.
    library_index : RnaLibraryIndex, optional
        Caller-owned index of the same BAM/reference/eligibility policy. Reuse
        avoids rescanning the full library for each reconstruction task.
    read_filter_identity : str, optional
        Stable custom-filter identity required when reusing a library index.
    library_counts : VariantLibraryCounts, optional
        Precomputed whole-library denominators (for example from
        :meth:`VariantLibraryCounts.from_flagstat`) used to attach uniform
        ``reads_per_million`` / ``fragments_per_million`` (and ``aligned_*``
        rates) to reconstructed viral sequences and contigs without rescanning
        the BAM/CRAM.

    Returns
    -------
    dict
        Observed sequences, mappings, fragment support and original witnesses.
        The canonical sequence orientation does not establish RNA strand or
        transcript ends. No unannotated ORFs, protein abundance or viral absence
        are inferred. Exact overlaps retain both alleles and sequencing errors.
        Available sequence-qualified ORFdata CDSs anchor coding predictions;
        these do not establish initiation, actual RNA strand or protein expression.
    """
    if not sample_id or not source:
        raise ValueError("Explicit sample_id and source are required")
    if library_counts is not None:
        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError("library_counts must be a VariantLibraryCounts instance or None")
        if library_counts.sample_id != sample_id:
            raise ValueError(
                "library_counts sample_id %r disagrees with sample_id %r"
                % (library_counts.sample_id, sample_id)
            )
    samples = {r["SM"] for r in bam.header.to_dict().get("RG", []) if r.get("SM")}
    if len(samples) > 1:
        raise ValueError("The BAM declares multiple samples; reconstruct each sample separately")
    from .rna_consensus import parse_max_error_rate

    for name, value in (("max_discovery_reads", max_discovery_reads), ("max_paths", max_paths), ("min_overlap", min_overlap), ("min_allele_support", min_allele_support)):
        if type(value) is not int or value < 1:
            raise ValueError("%s must be a positive integer" % name)
    resolved_max_error_rate = parse_max_error_rate(max_error_rate)
    use_consensus = resolved_max_error_rate is None or resolved_max_error_rate > 0.0
    if isinstance(min_allele_fraction, bool) or not isinstance(min_allele_fraction, (int, float)) or not 0.0 < float(min_allele_fraction) <= 0.5:
        raise ValueError("min_allele_fraction must be in (0.0, 0.5]")
    panel = gdc_viral_panel() if reference_profile == GDC_REFERENCE else None
    if reference_profile not in (None, GDC_REFERENCE):
        raise ValueError("Unknown alignment reference profile")
    effective_reference = (
        resolve_declared_reference_context(reference_name, "GRCh38")
        if panel is not None
        else canonical_reference_name(reference_name)
    )
    if contigs is None:
        if panel is None:
            raise ValueError("Declare viral contigs explicitly for a custom reference")
        contigs = [r["name"] for r in panel["contigs"]]
    if isinstance(contigs, str):
        raise ValueError("contigs must be a collection of names, not one string")
    contigs = list(contigs)
    if not contigs or any(not isinstance(c, str) or not c for c in contigs):
        raise ValueError("Select at least one viral contig")
    contigs = sorted(set(contigs))
    if panel and set(contigs).difference(r["name"] for r in panel["contigs"]):
        raise ValueError("Selected contig is not in GDC's published viral panel")
    lengths = dict(zip(bam.references, bam.lengths))
    if set(contigs).difference(lengths):
        hint = (
            " (or use --alignment-reference custom --contig NAME for a custom reference)"
            if panel is not None
            else ""
        )
        raise ValueError(
            "Selected viral contigs are missing from the BAM; competitive realignment is required"
            + hint
        )
    fasta_path = Path(genome_fasta).expanduser().resolve()
    if not fasta_path.is_file():
        raise ValueError("A local alignment FASTA is required")
    with Genome(reference_name=effective_reference or "custom", annotation_name="unannotated",
                genome_fasta_path_or_url=str(fasta_path), cache_directory_path=reference_cache) as genome:
        identity = validate_alignment_reference(bam, genome, profile=reference_profile, contigs=contigs)
        coding_models, coding_reference = viral_coding_references(genome, contigs)
    identity["files"] = dict(genome_fasta=dict(path=str(fasta_path), sha256=digest(fasta_path)))
    if panel:
        identity["viral_panel"] = panel
    regions = {name: [(0, lengths[name], "+")] for name in contigs}
    collector = read_collector if read_collector is not None else ReadCollector.for_rna_paths()
    collector = collector.resolve_for_alignment(bam)
    if not collector.merge_overlapping_fragments:
        raise ValueError('merge_overlapping_fragments is not a control for original RNA paths')
    cal_by_rg, default_cal = collector.calibrations_by_read_group()
    if resolved_max_error_rate is None and not cal_by_rg and default_cal is None:
        from .adapter_profile_inference import calibrate_alignment_by_read_group

        cal_by_rg, default_cal = calibrate_alignment_by_read_group(bam)
    with TemporaryDirectory(dir=scratch_dir, prefix="isovar-viral-") as directory, original_library_context(
            bam, collector, directory, library_index=library_index,
            reference_name=effective_reference, read_filter_identity=read_filter_identity) as groups:
        statistics = groups.statistics
        candidates, discovery = _discover_viruses(
            groups,
            regions,
            collector,
            max_discovery_reads,
            max_paths,
            min_overlap,
            max_error_rate=resolved_max_error_rate,
            min_allele_support=min_allele_support,
            min_allele_fraction=min_allele_fraction,
            calibration_by_read_group=cal_by_rg,
            default_calibration=default_cal,
        )
        covered_contigs = {r.transcript.contig for r in coding_models}
        for candidate in candidates:
            candidate["coding"] = viral_coding_predictions(
                candidate["id"], candidate["sequence"], candidate["placements"], coding_models)
            candidate["coding_status"] = (
                "reference_anchored_prediction" if candidate["coding"] else
                "no_coding_overlap" if set(candidate["viral_contigs"]).intersection(covered_contigs)
                else "unavailable_reference")
        support = support_rna_paths(
            groups,
            candidates,
            regions,
            collector,
            bam.header.to_dict(),
            sample_id,
            source,
            label="sequence",
            max_error_rate=resolved_max_error_rate,
            calibration_by_read_group=cal_by_rg,
            default_calibration=default_cal,
        )
        counts = _contig_support(contigs, candidates, support, discovery)
    for row in candidates:
        row["mapping"] = [list(run) for run in position_runs(row.pop("placements"))]
        if library_counts is not None:
            row.update(
                library_counts.normalize_counts(
                    reads=row["supporting_segments"],
                    fragments=row["supporting_fragments"],
                )
            )
            compat_rates = library_counts.normalize_counts(fragments=row["compatible_fragments"])
            uniq_rates = library_counts.normalize_counts(fragments=row["unique_fragments"])
            row["compatible_fragments_per_million"] = compat_rates["fragments_per_million"]
            row["compatible_aligned_fragments_per_million"] = compat_rates[
                "aligned_fragments_per_million"
            ]
            row["unique_fragments_per_million"] = uniq_rates["fragments_per_million"]
            row["unique_aligned_fragments_per_million"] = uniq_rates[
                "aligned_fragments_per_million"
            ]
    if library_counts is not None:
        for row in counts:
            row.update(
                library_counts.normalize_counts(
                    reads=row["aligned_segments"],
                    fragments=row["aligned_fragments"],
                )
            )
    payload = dict(schema="isovar.viral_sequences.v1", sample_id=sample_id, source=source,
                collection=dict(collector.collection_parameters(), read_filter_identity=read_filter_identity),
                reference=identity, coding_reference=coding_reference, selected_contigs=contigs,
                input=dict(records=statistics['records_scanned'], unique_records=statistics['unique_records'],
                           eligible_segments=statistics['eligible_segments'], excluded_records=statistics['excluded_records'], header=bam.header.to_dict()),
                discovery=discovery, sequences=candidates, contigs=counts, support=support,
                limitations=["error_tolerant_consensus_reconstruction" if use_consensus else "exact_overlap_reconstruction",
                             "RNA_strand_and_transcript_ends_unknown",
                             "coding_reference_is_a_source_CDS_subset", "protein_predictions_are_not_expression_evidence",
                             "no_viral_absence_or_tumor_origin_claim",
                             "fragment_counts_are_not_molecule_counts", "unreported_alignments_not_recovered",
                             "overlap_assembly_does_not_establish_end_to_end_phase"])
    if library_counts is not None:
        payload["library_counts"] = library_counts.to_dict()
    return payload


def write_viral_fasta(result, path):
    """Export only observed sequence paths, including explicitly partial paths."""
    with Path(path).open("w") as out:
        for row in result["sequences"]:
            out.write(">%s viral_contigs=%s rna_strand=unknown transcript_completeness=unknown\n%s\n" % (
                row["id"], ",".join(row["viral_contigs"]), row["sequence"]))


def rescue_viral_from_unmapped(
    bam: pysam.AlignmentFile | str | Path,
    *,
    viral_fasta: str | Path,
    sample_id: str,
    source: str,
    contigs: Iterable[str] | None = None,
    host_competitor_sequences: Sequence[str] = (),
    library_counts: VariantLibraryCounts | None = None,
    threads: int = 1,
    k: int = 19,
    max_error_rate: float = 0.08,
    min_aligned_bases: int = 25,
    min_base_quality: int = 10,
    min_competitive_margin: int = 1,
    reference_filename: str | Path | None = None,
    max_unmapped_records: int | None = None,
) -> dict[str, Any]:
    """Fish viral reads from ``bam.fetch('*')`` on human-only or combined BAMs (#839).

    Streams unplaced/both-unmapped records once through a unified
    :class:`isovar.unmapped_rescue.RescueBaitIndex` compiled from
    ``viral_fasta`` without scanning mapped human alignments. Automatically
    computes fast htslib ``flagstat`` whole-library denominators (``N_total``
    and ``N_aligned``) when ``library_counts`` is not supplied, and explicitly
    reports ``status="unassessed"`` with ``unmapped_records_unavailable=True``
    whenever unmapped records were stripped from the BAM/CRAM.
    """
    from .unmapped_rescue import rescue_unmapped_tail, viral_rescue_targets_from_fasta

    if not sample_id or not source:
        raise ValueError("Explicit sample_id and source are required")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError(f"threads must be a positive integer, got {threads!r}")
    if library_counts is not None:
        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError("library_counts must be a VariantLibraryCounts instance or None")
        if library_counts.sample_id != sample_id:
            raise ValueError(
                "library_counts sample_id %r disagrees with sample_id %r"
                % (library_counts.sample_id, sample_id)
            )
    else:
        try:
            library_counts = VariantLibraryCounts.from_flagstat(
                bam,
                sample_id,
                threads=threads,
                reference_filename=reference_filename,
            )
        except (OSError, ValueError):
            library_counts = None

    targets = viral_rescue_targets_from_fasta(viral_fasta, contigs=contigs)
    report = rescue_unmapped_tail(
        bam,
        targets,
        k=k,
        max_error_rate=max_error_rate,
        min_aligned_bases=min_aligned_bases,
        min_base_quality=min_base_quality,
        min_competitive_margin=min_competitive_margin,
        competitor_sequences=host_competitor_sequences,
        library_counts=library_counts,
        reference_filename=reference_filename,
        max_unmapped_records=max_unmapped_records,
    )
    target_summaries = report.target_summary()
    contig_rows = []
    for target in targets:
        row = dict(
            target_summaries.get(
                target.target_id,
                {
                    "target_id": target.target_id,
                    "target_kind": "viral",
                    "rescued_reads": 0,
                    "rescued_fragments": 0,
                    "origins": [],
                },
            )
        )
        row["contig"] = target.target_id
        if library_counts is not None and "reads_per_million" not in row:
            row.update(library_counts.normalize_counts(reads=0, fragments=0))
        contig_rows.append(row)

    limitations = ["unmapped_rescue_not_full_realignment"]
    if report.unmapped_records_unavailable:
        limitations.append("unmapped_records_unavailable")
    if not report.competitive_host_verification_performed:
        limitations.append("competitive_host_verification_not_performed")

    payload: dict[str, Any] = {
        "schema": "isovar.viral_unmapped_rescue.v1",
        "sample_id": sample_id,
        "source": source,
        "status": report.status,
        "reason": report.reason,
        "unmapped_records_unavailable": report.unmapped_records_unavailable,
        "selected_contigs": [t.target_id for t in targets],
        "contigs": contig_rows,
        "report": report.to_dict(),
        "limitations": limitations,
    }
    if library_counts is not None:
        payload["library_counts"] = library_counts.to_dict()
    return payload
