"""Observed RNA between annotated exons flanking an unresolved complex SV."""

from collections import defaultdict

from varcode.errors import InvalidContigError

from .contig_resolution import require_resolved_contig, UnresolvedContigError
from .default_parameters import (
    SV_BREAKPOINT_WINDOW, SV_MAX_EXTENSION_SEGMENTS, SV_MAX_PATHS, SV_MAX_QUERIES, SV_MAX_QUERY_BASES,
    SV_MAX_READ_GROUPS, SV_MAX_RECORDS, SV_MAX_SCANNED_RECORDS, SV_MIN_ALTERNATIVE_FRACTION,
    SV_MIN_ALTERNATIVE_FRAGMENTS, SV_MIN_ANCHOR_BASES, SV_MIN_LOCAL_VARIANT_FRACTION,
    SV_MIN_OVERLAP, SV_TIMEOUT_SECONDS,
)
from .read_collector import ReadCollector
from .read_identity import sam_record_id
from .rna_observation import RnaObservationStore
from .rna_path_assembly import extend_path_both_directions
from .rna_path_geometry import merge_intervals, position_runs
from .sv_rna_collection import SVBudgetExceeded, SVSearchBudget


def exon_anchor(runs, exon, contig, strand, minimum, upstream):
    """Return the query start of a contiguous exonic anchor nearest the span."""
    for q, _, chrom, low, high, orientation in (reversed(runs) if upstream else runs):
        if chrom != contig or orientation != strand:
            continue
        a, b = max(low, exon.start - 1), min(high, exon.end)
        if b - a >= minimum:
            start = q + (a - low if strand == "+" else high - b)
            return start + (b - a - minimum if upstream else 0)
    return None


def reconstruct_cpx_rna(
        bam, variant, *, read_collector=None, min_anchor_bases=SV_MIN_ANCHOR_BASES,
        min_overlap=SV_MIN_OVERLAP, max_paths=SV_MAX_PATHS,
        max_scanned_records=SV_MAX_SCANNED_RECORDS, max_read_groups=SV_MAX_READ_GROUPS,
        max_query_bases=SV_MAX_QUERY_BASES, timeout_seconds=SV_TIMEOUT_SECONDS):
    """Reconstruct observed RNA between the outside exons of a reported CPX span.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed RNA alignments for one library.
    variant : varcode.StructuralVariant
        Genome-bound CPX record with a reported span and no resolved adjacency.
    read_collector : ReadCollector, optional
        Alignment and base eligibility settings.
    min_anchor_bases, min_overlap : int
        Contiguous placed bases required on each flank and exact overlap for extension.
    max_paths, max_scanned_records, max_read_groups, max_query_bases, timeout_seconds : int
        Limits shared across the transcript models of one event.

    Returns
    -------
    dict
        Strand-oriented observed sequences with zero-based half-open placement
        runs and exact full-span fragment counts. A path may be ordinary splicing.
        Neither a DNA adjacency nor a coding consequence is inferred.
    """
    if getattr(variant, "sv_type", None) != "CPX" or variant.junctions:
        raise ValueError("Expected a complex SV without a resolved adjacency")
    for value in (min_anchor_bases, min_overlap, max_paths):
        if type(value) is not int or value < 1:
            raise ValueError("Anchor, overlap and path limits must be positive integers")
    budget = SVSearchBudget(SV_BREAKPOINT_WINDOW, max_scanned_records, max_read_groups,
                            max_query_bases, timeout_seconds)
    collector = read_collector or ReadCollector()
    limits = set()
    paths = {}
    result = dict(status="unassessed", paths=[], limitations=[], event_linkage="unresolved")
    try:
        contig = require_resolved_contig(collector.resolve_variant_contig(variant, bam), bam)
        # Share collection and assembly when isoforms have the same outer exons.
        pairs = defaultdict(list)
        regions = set()
        for context in variant.exon_contexts():
            budget.check()
            if len(context.flanking_exons) != 2:
                limits.add("missing_flanking_exon")
                continue
            left, right = context.flanking_exons
            strand = context.transcript.strand
            pairs[strand, left, right].append(context.transcript.id)
            for exon in (left, *context.overlapping_exons, right):
                low, high = exon.start - 1, exon.end
                regions.add((low, min(high, low + budget.flank)))
                regions.add((max(low, high - budget.flank), high))
        if not pairs:
            return dict(result, limitations=sorted(limits | {"no_flanking_exon_pair"}), budget=budget.summary())
        records = {}
        intervals = merge_intervals(regions)
        if len(intervals) > SV_MAX_QUERIES:
            raise SVBudgetExceeded("query_limit")
        for start, end in intervals:
            budget.check()
            for read in bam.fetch(contig, start, end):
                budget.scan()
                if read.query_name and read.get_overlap(start, end):
                    records[sam_record_id(read)] = read
                    if len(records) > SV_MAX_RECORDS:
                        raise SVBudgetExceeded("record_limit")
        store = RnaObservationStore(records.values(), collector, SV_MAX_EXTENSION_SEGMENTS,
                                    bam.header.to_dict(), "sample", "rna")
        for identity in sorted(store.groups):
            budget.build_group(store.groups[identity])
            store.build(identity)
        # Give direct observations across all exon pairs priority over assembly.
        seeds = []
        for (strand, left, right), transcripts in pairs.items():
            for obs in store.observations.values():
                budget.check()
                runs = position_runs(obs.positions)
                a = exon_anchor(runs, left, contig, strand, min_anchor_bases, True)
                if a is None:
                    continue
                b = exon_anchor(runs, right, contig, strand, min_anchor_bases, False)
                if b is not None and b >= a + min_anchor_bases:
                    key = obs.sequence[a:b + min_anchor_bases], obs.positions[a:b + min_anchor_bases]
                    if key not in paths and len(paths) >= max_paths:
                        limits.add("path_limit")
                        continue
                    entry = paths.setdefault(key, (set(), set()))
                    entry[0].update(transcripts)
                    entry[1].add(obs.fragment)
                elif len(seeds) < SV_MAX_EXTENSION_SEGMENTS:
                    seeds.append((obs, strand, left, right, transcripts))
                else:
                    limits.add("seed_segment_limit")
        for seed, strand, left, right, transcripts in seeds:
            budget.check()
            if len(paths) >= max_paths:
                limits.add("path_limit")
                break
            for sequence, placements, _, _ in extend_path_both_directions(
                    seed.sequence, seed.positions, store, min_overlap,
                    (SV_MIN_ALTERNATIVE_FRAGMENTS, SV_MIN_ALTERNATIVE_FRACTION, SV_MIN_LOCAL_VARIANT_FRACTION),
                    max_paths - len(paths), [], limits, check_budget=budget.check, seed_observation=seed):
                runs = position_runs(placements)
                a = exon_anchor(runs, left, contig, strand, min_anchor_bases, True)
                b = exon_anchor(runs, right, contig, strand, min_anchor_bases, False)
                if a is not None and b is not None and b >= a + min_anchor_bases:
                    key = sequence[a:b + min_anchor_bases], placements[a:b + min_anchor_bases]
                    paths.setdefault(key, (set(), set()))[0].update(transcripts)
        if store.limited:
            limits.add("extension_segment_limit")
        products: list[dict] = [
            dict(sequence=seq, blocks=position_runs(positions), transcript_ids=sorted(tids),
                 spanning_fragments=len(fragments))
            for (seq, positions), (tids, fragments) in paths.items()]
        products.sort(key=lambda p: (-p["spanning_fragments"], p["sequence"], p["blocks"]))
        budget.check()
        result["paths"] = products
        result["status"] = ("flanks_connected" if paths else "no_spanning_path" if store.observations
                            else "no_eligible_reads" if records else "no_coverage")
    except SVBudgetExceeded as exc:
        limits.add(str(exc))
    except (InvalidContigError, UnresolvedContigError):
        limits.add("unresolved_contig")
    result.update(budget=budget.summary(), limitations=sorted(limits))
    return result
