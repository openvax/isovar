"""Observed RNA paths anchored by retained exons or oriented DNA ends."""

from collections import OrderedDict, defaultdict
from functools import partial
from hashlib import sha256
import json
import os

import pysam
from pyensembl import EnsemblRelease, Transcript
from pyensembl.common import file_fingerprint
from pyensembl.sequence_data import lookup_sequence_with_version_fallback
from pyensembl.versioned_ids import parse_gencode_fasta_id, split_versioned_id
from varcode.errors import InvalidContigError

from .contig_resolution import require_resolved_contig, UnresolvedContigError
from .default_parameters import (
    SV_BREAKPOINT_WINDOW, SV_MAX_BREAKPOINT_SHIFT, SV_MAX_EXTENSION_SEGMENTS, SV_MAX_PATHS, SV_MAX_QUERIES, SV_MAX_QUERY_BASES,
    SV_MAX_READ_GROUPS, SV_MAX_RECORDS, SV_MAX_SCANNED_RECORDS, SV_MIN_ALTERNATIVE_FRACTION,
    SV_MIN_ALTERNATIVE_FRAGMENTS, SV_MIN_ANCHOR_BASES, SV_MIN_LOCAL_VARIANT_FRACTION,
    SV_MIN_OVERLAP, SV_TIMEOUT_SECONDS,
)
from .fusion import FusionBreakpoint
from .read_collector import ReadCollector
from .read_identity import segment_identity
from .rna_observation import RnaObservation, RnaObservationStore
from .rna_path_assembly import extend_path_both_directions
from .rna_path_geometry import path_breaks, path_insertion_breaks, position_runs, reverse_position
from .sv_rna_collection import PooledIndexedAlignments, SVBudgetExceeded, SVSearchBudget, collect_sv_records
from .sv_rna_event import OrientedAdjacency


# Reuse completed local lookups without retaining a transcriptome or writing
# another index. Key by (path, fingerprint) tuple so cDNA and protein FASTAs
# occupy separate LRU slots instead of evicting one another (#1027). Entries
# contain raw records, so each model still gets its own version preference.
recent_fasta: OrderedDict = OrderedDict()
MAX_PREFETCH_IDS = 2048
_MAX_FASTA_CACHE_GROUPS = 8
_MAX_FASTA_CACHE_BYTES = 8_000_000


def selected_fasta_records(paths, transcript_ids, budget, prefetch_transcript_ids=()):
    """Stream installed FASTAs once for a group of Ensembl IDs."""
    wanted = {split_versioned_id(tid)[0] for tid in transcript_ids}
    sources = tuple(
        (os.fspath(path), json.dumps(file_fingerprint(path), sort_keys=True))
        for path in paths
    )
    cached = recent_fasta.get(sources)
    if cached is not None:
        cached_covered, cached_records, cached_latest, cached_bytes = cached
        if wanted <= cached_covered:
            recent_fasta.move_to_end(sources)
            return cached_records, cached_latest
        to_scan = set(wanted) - cached_covered
    else:
        cached_covered = set()
        cached_records = {}
        cached_latest = {}
        cached_bytes = 0
        to_scan = set(wanted)
    for tid in prefetch_transcript_ids:
        budget.check()
        bare = split_versioned_id(tid)[0]
        if bare not in cached_covered:
            to_scan.add(bare)
            if len(to_scan) >= MAX_PREFETCH_IDS:
                break
    records, latest = {}, {}
    conflicts = set()
    for path in paths:
        budget.check()
        with pysam.FastxFile(path, persist=False) as fasta:
            for i, record in enumerate(fasta):
                if i % 1024 == 0:
                    budget.check()
                name = record.name
                if not name:
                    continue
                if "|" in name and parse_gencode_fasta_id(name) is not None:
                    name = name.partition("|")[0]
                bare, version = split_versioned_id(name)
                if bare not in to_scan:
                    continue
                sequence = record.sequence
                if not sequence:
                    continue
                if records.setdefault(name, sequence) != sequence:
                    conflicts.add(bare)
                if version is not None and (bare not in latest or version > latest[bare][0]):
                    latest[bare] = (version, name)
    budget.check()
    if sources != tuple(
        (os.fspath(path), json.dumps(file_fingerprint(path), sort_keys=True))
        for path in paths
    ):
        raise ValueError("Reference FASTA changed during comparison")
    # Never resolve a conflicting ID by file order or let a prefetched
    # conflict prevent comparison of unrelated models.
    if conflicts:
        records = {k: v for k, v in records.items() if split_versioned_id(k)[0] not in conflicts}
        for bare in conflicts:
            latest.pop(bare, None)
    new_bytes = sum(map(len, records.values()))
    if cached is not None:
        merged_covered = cached_covered | to_scan
        merged_records = {**cached_records, **records}
        merged_latest = {**cached_latest, **latest}
        merged_bytes = cached_bytes + new_bytes
        if len(merged_covered) <= MAX_PREFETCH_IDS and merged_bytes <= _MAX_FASTA_CACHE_BYTES:
            recent_fasta[sources] = (merged_covered, merged_records, merged_latest, merged_bytes)
            recent_fasta.move_to_end(sources)
        elif len(to_scan) <= MAX_PREFETCH_IDS and new_bytes <= _MAX_FASTA_CACHE_BYTES:
            # Rotate stale entries out instead of freezing the cache permanently (#1062).
            recent_fasta[sources] = (to_scan, records, latest, new_bytes)
            recent_fasta.move_to_end(sources)
        return merged_records, merged_latest
    if len(to_scan) <= MAX_PREFETCH_IDS and new_bytes <= _MAX_FASTA_CACHE_BYTES:
        recent_fasta[sources] = (to_scan, records, latest, new_bytes)
        recent_fasta.move_to_end(sources)
        while len(recent_fasta) > _MAX_FASTA_CACHE_GROUPS:
            recent_fasta.popitem(last=False)
    return records, latest


def cpx_cdna(transcripts, budget, prefetch_transcript_ids=()):
    """Get uncached Ensembl cDNAs without loading the full sequence dictionary."""
    pending = [tx for tx in transcripts if type(tx) is Transcript
               and type(tx.genome) is EnsemblRelease and "sequence" not in vars(tx)]
    if not pending:
        return {}
    # All models come from the same genome-bound variant. Leave custom
    # accessors and explicitly supplied sequences to the transcript itself.
    try:
        budget.check()
        records, latest = selected_fasta_records(
            pending[0].genome.transcript_sequences.fasta_paths,
            (tx.id for tx in pending), budget, prefetch_transcript_ids)
    except (OSError, ValueError):
        return {tx.id: None for tx in pending}
    result = {}
    for tx in pending:
        budget.check()
        try:
            sequence = lookup_sequence_with_version_fallback(records, tx.id, version=tx.transcript_version)
        except (ValueError, FileNotFoundError):
            result[tx.id] = None
            continue
        # SequenceData also aliases bare IDs to the newest FASTA version.
        # An explicitly versioned ID must never borrow a different version.
        if sequence is None and tx.id in latest:
            sequence = records[latest[tx.id][1]]
        result[tx.id] = sequence
    return result


def compare_cpx_transcript(sequence, blocks, transcript, contig, cdna_by_id=None):
    """Compare a placed RNA interval to one ordinary, same-strand transcript.

    Parameters
    ----------
    sequence : str
        Observed RNA bases in transcript order.
    blocks : list
        Zero-based, half-open placement runs from `position_runs`.
    transcript : pyensembl.Transcript
        An annotated model at the reported locus.
    contig : str
        Alignment name resolved for this locus.
    cdna_by_id : dict, optional
        Preselected cDNAs. A missing record is represented by None.

    Returns
    -------
    str
        One of exact_match, sequence_only_match, sequence_difference
        or unassessed. These concern only the interval between the observed
        endpoints, never the expression of the entire transcript.
    """
    if (not blocks or blocks[0][0] != 0 or blocks[-1][1] != len(sequence)
            or set(sequence) - set("ACGT") or not hasattr(transcript, "spliced_offset")):
        return "unassessed"
    # PyEnsembl accepts one-based genomic positions and returns offsets
    # into the strand-oriented spliced sequence. Require both outer bases.
    reverse = transcript.strand == "-"
    # Outer flanking anchors must belong to the host contig and transcript strand;
    # internal blocks may be inverted (DEL/INV, DUP/INV) or from another contig (#987).
    if any(block[2] != contig or block[5] != transcript.strand for block in (blocks[0], blocks[-1])):
        return "unassessed"
    _, _, _, first_low, first_high, _ = blocks[0]
    _, _, _, last_low, last_high, _ = blocks[-1]
    try:
        start = transcript.spliced_offset(first_high if reverse else first_low + 1)
        last = transcript.spliced_offset(last_low + 1 if reverse else last_high)
        if cdna_by_id is not None and transcript.id in cdna_by_id:
            cdna = cdna_by_id[transcript.id]
        else:
            cdna = getattr(transcript, "sequence", None)
    except (ValueError, FileNotFoundError):
        # An endpoint may be intronic in this isoform, or the annotation
        # may have no local transcript FASTA.
        return "unassessed"
    if not cdna or len(cdna) != sum(b - a + 1 for a, b in transcript.exon_intervals):
        return "unassessed"
    if last < start:
        # Intragenic tandem duplication revisiting an earlier exon (#987):
        # verify both outer anchor slices map cleanly inside cDNA with ACGT bases.
        try:
            first_end = transcript.spliced_offset(first_low + 1 if reverse else first_high)
            last_start = transcript.spliced_offset(last_high if reverse else last_low + 1)
        except ValueError:
            return "unassessed"
        if first_end < start or last < last_start:
            return "unassessed"
        anchor_ref = (cdna[start:first_end + 1] + cdna[last_start:last + 1]).upper()
        if set(anchor_ref) - set("ACGT"):
            return "unassessed"
        return "sequence_difference"
    reference = cdna[start:last + 1].upper()
    if set(reference) - set("ACGT"):
        return "unassessed"
    if reference != sequence:
        return "sequence_difference"
    # Equal strings can use different internal exons. Check both ends
    # of every contiguous block and account for every observed base.
    covered = 0
    for a, b, chrom, low, high, strand in blocks:
        if a != covered or chrom != contig or strand != transcript.strand:
            return "sequence_only_match"
        try:
            first_offset = transcript.spliced_offset(high if reverse else low + 1)
            last_offset = transcript.spliced_offset(low + 1 if reverse else high)
        except ValueError:
            return "sequence_only_match"
        if (first_offset, last_offset) != (start + a, start + b - 1):
            return "sequence_only_match"
        covered = b
    return "exact_match"


def cpx_translation(path, transcript, cdna):
    """Translate a differing interval from its exact upstream coding anchor.

    Parameters
    ----------
    path : dict
        Strand-oriented CPX path that differs from this transcript.
    transcript : pyensembl.Transcript
        Model contributing both flanking exons.
    cdna : str
        The same spliced record used for the nucleotide comparison.

    Returns
    -------
    dict or None
        Observed and reference local translations, or None for an unresolved
        frame. Offsets count bases from the start of the observed RNA.
    """
    from varcode.effects.codon_tables import codon_table_for_transcript

    from .genetic_code import translate_cdna_with_initiator
    from .reference_coding_sequence_key import reading_frame_to_offset

    first, last = path["blocks"][0], path["blocks"][-1]
    sequence = path["sequence"]
    reverse = transcript.strand == "-"
    try:
        starts = transcript.start_codon_spliced_offsets
        stops = transcript.stop_codon_spliced_offsets
        if len(starts) != 3 or len(stops) != 3:
            return None
        start = transcript.spliced_offset(first[4] if reverse else first[3] + 1)
        end = transcript.spliced_offset(last[3] + 1 if reverse else last[4]) + 1
        anchor_end = transcript.spliced_offset(first[3] + 1 if reverse else first[4]) + 1
        if (not start < anchor_end <= stops[0]
                or (stops[0] - starts[0]) % 3 or anchor_end - start != first[1]
                or cdna[start:anchor_end].upper() != sequence[:first[1]]):
            return None
        offset = (starts[0] - start if start <= starts[0]
                  else reading_frame_to_offset((start - starts[0]) % 3))
        if offset + 3 > first[1]:
            return None
        table = codon_table_for_transcript(transcript)
        if (cdna[starts[0]:starts[0]+3].upper() not in table.start_codons
                or cdna[stops[0]:stops[0]+3].upper() not in table.stop_codons):
            return None
        options = dict(translation_table=table.ncbi_id, starts_at_reference_start=start + offset == starts[0])
        amino, stop = translate_cdna_with_initiator(sequence[offset:], **options)
        non_monotonic = len(path["blocks"]) > 1 and end <= anchor_end
        ref_end = stops[0] + 3 if (non_monotonic or end <= start + offset) else end
        reference, ref_stop = translate_cdna_with_initiator(cdna[start + offset:ref_end].upper(), **options)
    except (AttributeError, ValueError, FileNotFoundError):
        # Models without annotated boundaries or a usable genetic code cannot vote.
        return None
    if not amino or not reference or (ref_stop and start + offset + 3 * len(reference) != stops[0]):
        return None
    return dict(transcript_id=transcript.id, translation_table=table.ncbi_id,
                coding_start=offset, coding_end=offset + len(amino) * 3,
                amino_acids=amino, reference_amino_acids=reference,
                ends_with_stop_codon=stop, reference_ends_with_stop_codon=ref_stop)


def annotate_cpx_proteins(path, models, cdna, budget):
    """Keep per-model translations separate from evidence linking RNA to DNA."""
    path.update(protein_status="unassessed", protein_candidates=[],
                unresolved_frame_ids=[], unchanged_protein_ids=[])
    if path["reference_match_ids"] or path["sequence_only_match_ids"]:
        path["protein_status"] = "ordinary_sequence"
        return
    if not path["sequence_difference_ids"]:
        return
    if path["spanning_fragments"] < SV_MIN_ALTERNATIVE_FRAGMENTS:
        path["protein_status"] = "insufficient_spanning_fragments"
        return
    candidates, unresolved, unchanged = [], [], []
    for tid in path["sequence_difference_ids"]:
        budget.check()
        tx = models[tid]
        if tid not in path["transcript_ids"]:
            unresolved.append(tid)
            continue
        record = cdna[tid] if tid in cdna else tx.sequence
        product = cpx_translation(path, tx, record)
        if product is None:
            unresolved.append(tid)
        elif (product["amino_acids"] == product["reference_amino_acids"]
              and product["ends_with_stop_codon"] == product["reference_ends_with_stop_codon"]):
            unchanged.append(tid)
        else:
            candidates.append(product)
    budget.check()
    path.update(protein_candidates=candidates, unresolved_frame_ids=unresolved,
                unchanged_protein_ids=unchanged,
                protein_status=("partial_candidate" if candidates else "unresolved_frame"
                                if unresolved or path["unassessed_reference_ids"] else "unchanged"))


_UNSET = object()


class PrefetchedTranscript(Transcript):
    """Transcript subclass initialized with preselected cDNA/protein sequences."""

    def __init__(self, transcript: Transcript, *, sequence=_UNSET, protein_sequence=_UNSET):
        super().__init__(
            transcript.transcript_id,
            transcript.transcript_name,
            transcript.contig,
            transcript.start,
            transcript.end,
            transcript.strand,
            transcript.biotype,
            transcript.gene_id,
            transcript.genome,
            support_level=transcript.support_level,
            ccds_id=transcript.ccds_id,
            tags=getattr(transcript, "_tags", None),
        )
        if sequence is not _UNSET:
            self.sequence = sequence
        if protein_sequence is not _UNSET:
            self.protein_sequence = protein_sequence


def local_reference_panel(models, cdna, budget):
    """Use preselected cDNA for comparison without loading a transcriptome."""
    from varcode import RealizedTranscriptProduct, transcript_product
    from varcode.product_comparison import NormalPanel

    # Varcode consults annotated protein sequences for selenocysteine.
    # Select just those records, using the same sparse lookup as the RNA.
    pending = [tx for _, tx in models if type(tx) is Transcript and type(tx.genome) is EnsemblRelease
               and "protein_sequence" not in vars(tx) and tx.protein_id]
    pending_ids = {tx.id for tx in pending}
    proteins = {}
    if pending:
        try:
            records, latest = selected_fasta_records(
                pending[0].genome.protein_sequences.fasta_paths, (tx.protein_id for tx in pending), budget)
            for tx in pending:
                seq = lookup_sequence_with_version_fallback(
                    records, tx.protein_id, version=tx.protein.protein_version)
                if seq is None and tx.protein_id in latest:
                    seq = records[latest[tx.protein_id][1]]
                proteins[tx.id] = seq
        except (OSError, ValueError):
            pass  # Missing records below leave this comparison open.
    products = []
    for tid, tx in models:
        budget.check()
        try:
            overrides = {}
            if tid in cdna:
                overrides["sequence"] = cdna[tid]
            if tid in pending_ids:
                protein_sequence = proteins.get(tid)
                if not protein_sequence:
                    products.append(RealizedTranscriptProduct(tx, None, None))
                    continue
                overrides["protein_sequence"] = protein_sequence
            transcript_view = PrefetchedTranscript(tx, **overrides) if overrides else tx
            if getattr(transcript_view, "genome", None) is not None and transcript_view.sequence:
                products.append(transcript_product(transcript_view))
                continue
        except (ValueError, FileNotFoundError):
            # A partial model cannot establish absence from this isoform.
            pass
        products.append(RealizedTranscriptProduct(tx, None, None))
    return NormalPanel(tuple(products))


def compare_cpx_paths(paths, transcripts, contig, budget, prefetch_transcript_ids=()):
    """Annotate paths and report a timeout without losing reconstructed RNA."""
    from .rna_path_geometry import path_positions
    from .sv_rna_reconciliation import peptide_report

    timed_out = False
    panels = {}
    by_strand = {strand: sorted(models.items()) for strand, models in transcripts.items()}
    strands = {p["blocks"][0][-1] for p in paths}
    try:
        cdna = cpx_cdna((tx for s in strands for tx in transcripts.get(s, {}).values()),
                        budget, prefetch_transcript_ids)
    except SVBudgetExceeded:
        timed_out = True
        cdna = {}
    for path in paths:
        groups = defaultdict(list)
        strand = path["blocks"][0][-1]
        for tid, tx in by_strand.get(strand, ()):
            status = "unassessed"
            if not timed_out:
                try:
                    budget.check()
                    status = compare_cpx_transcript(path["sequence"], path["blocks"], tx, contig, cdna)
                    budget.check()
                except SVBudgetExceeded:
                    timed_out = True
                    status = "unassessed"
            groups[status].append(tid)
        best = (
            "unassessed"
            if not any(groups.values())
            else next(
                (s for s in ("exact_match", "sequence_only_match", "unassessed") if groups[s]),
                "no_sequence_match",
            )
        )
        path.update(reference_status=best, reference_match_ids=groups["exact_match"],
                    sequence_only_match_ids=groups["sequence_only_match"],
                    sequence_difference_ids=groups["sequence_difference"],
                    unassessed_reference_ids=groups["unassessed"])
        try:
            annotate_cpx_proteins(path, transcripts.get(strand, {}), cdna, budget)
            if path["protein_candidates"]:
                if strand not in panels:
                    panels[strand] = local_reference_panel(by_strand[strand], cdna, budget)
                panel = panels[strand]
                path["normal_transcript_ids"] = [tid for tid, _ in by_strand[strand]]
                path["incomplete_normal_proteins"] = list(panel.incomplete)
                positions = path_positions(path)
                # Normalize host contig aliases while preserving foreign-contig insertions (#987).
                name = next(iter(transcripts[strand].values())).contig
                positions = [(name if p[0] == contig else p[0], p[1], p[2]) if p else None for p in positions]
                for candidate in path["protein_candidates"]:
                    budget.check()
                    candidate.update(peptide_report(panel, path["sequence"], positions, candidate, (9,)))
                budget.check()
        except SVBudgetExceeded:
            timed_out = True
    return timed_out


def retained_intervals(boundaries, contig, strand):
    """Retained parts in transcript order, nearest the edit first."""
    return tuple((contig, strand,
                  edge.exon.start - 1 if edge.keeps == "left" else edge.position - 1,
                  edge.position if edge.keeps == "left" else edge.exon.end, edge.exon_number)
                 for edge in boundaries)


def exon_anchor(runs, boundaries, minimum, upstream):
    """Find the first retained piece supported by contiguous observed bases."""
    for contig, strand, low, high, number in boundaries:
        for q, _, chrom, start, end, orientation in (reversed(runs) if upstream else runs):
            if chrom != contig or orientation != strand:
                continue
            a, b = max(low, start), min(high, end)
            if b - a >= minimum:
                first = q + (a - start if strand == "+" else end - b)
                return first + (b - a - minimum if upstream else 0), number
    return None


def path_anchors(runs, upstream, downstream, minimum):
    """Select anchors identically for direct observations and overlap paths."""
    left = exon_anchor(runs, upstream, minimum, True)
    right = exon_anchor(runs, downstream, minimum, False)
    # A different placed partner can be observed even without a matching
    # transcript model. A clip, mate position or SA tag alone is insufficient.
    def external(run, known, other, after):
        _, _, chrom, lo, hi, strand = run
        if (chrom, strand) != known[0][:2]:
            return True
        # Require a distinct run beyond the outer annotated boundary.
        if not other or other[-1][4] is None:
            return False
        return lo >= other[-1][3] if after == (strand == "+") else hi <= other[-1][2]

    if left and not right:
        for run in runs:
            a, b = run[:2]
            if a >= left[0] + minimum and b - a >= minimum and external(run, upstream, downstream, True):
                right = a, None
                break
    if right and not left:
        for run in reversed(runs):
            a, b = run[:2]
            if b <= right[0] and b - a >= minimum and external(run, downstream, upstream, False):
                left = b - minimum, None
                break
    return left, right


def near_event_join(event, left, right, kind, unplaced):
    """Screen an observed discontinuity against both oriented DNA ends."""
    relation, offsets = event.relation(left, right, unplaced, kind)
    return bool(relation and event.near_breakpoint(*offsets, unplaced))


def adaptive_link_plan(records, *, collector, events, budget):
    """Follow breakpoint-adjacent fragments first, including their alternatives.

    Use aligned block edges, not a long intron spanning the whole event.
    When even the local groups exceed the budget, defer unrelated links.
    A custom read filter runs only in the observation store.
    """
    cuts = {(end.contig, end.position) for event in events for end in (event.donor, event.acceptor)}
    priority = set()
    groups = defaultdict(list)
    for read in records:
        budget.check()
        identity = segment_identity(read)
        if collector.read_filter is None:
            if collector.alignment_filter_reason(read) is not None:
                continue
            groups[identity].append(read)
        if any(abs(edge - cut) <= SV_MAX_BREAKPOINT_SHIFT
               for block in read.get_blocks() for edge in block
               for contig, cut in cuts if read.reference_name == contig):
            priority.add(identity[:2])
    return priority, budget.observation_limit(groups.values())


def event_groups(store, events, budget):
    """Screen single placements by CIGAR before constructing per-base observations.

    A linked split can be visible only after grouping its original records.
    Keep such segments whole, including every competing placement.
    """
    split = []
    for identity in sorted(store.groups):
        budget.check()
        records = store.groups[identity]
        if len(records) > 1:
            split.append(identity)
            continue
        read, = records
        if any(near_event_join(event, a, b, kind, len(inserted))
               for event in events
               for left, right, kind, inserted in event.alignment_joins(read, store.collector)
               for a, b in ((left, right), (reverse_position(right), reverse_position(left)))):
            yield identity
    yield from split


def collect_anchored_paths(paths, store, chains, budget, minimum, min_overlap, max_paths, limits,
                           events, direct_only):
    """Share each seed extension across models and retain original witnesses."""
    seeds: dict[tuple, RnaObservation] = {}
    thresholds = (SV_MIN_ALTERNATIVE_FRAGMENTS, SV_MIN_ALTERNATIVE_FRACTION, SV_MIN_LOCAL_VARIANT_FRACTION)

    def admit(sequence, positions, runs, direct=None, voters=(), priority=False):
        anchored = connected = False
        for upstream, downstream in (events if priority else chains):
            budget.check()
            if priority:
                event = events[upstream, downstream]
                joins = [(i, j) for i, j, kind in event.observation_breaks(direct)
                         if near_event_join(event, positions[i], positions[j], kind, j - i - 1)]
                if not joins:
                    continue
            left, right = path_anchors(runs, upstream, downstream, minimum)
            anchored |= bool(left or right)
            if not (left and right and left[0] + minimum <= right[0]):
                continue
            connected = True
            a, b = left[0], right[0] + minimum
            if priority and not any(a <= i and j < b for i, j in joins):
                continue
            tids = chains[upstream, downstream]
            key = sequence[a:b], positions[a:b]
            if key not in paths and len(paths) >= max_paths:
                limits.add("path_limit")
                continue
            row = paths.setdefault(key, dict(anchors=set(), direct=set(), contributors=set(), kinds=defaultdict(set)))
            row["anchors"].update((tid, left[1], right[1]) for tid in tids)
            if direct is not None:
                row["direct"].add(direct.fragment)
                for i, j, kind in direct.breaks:
                    if a <= i and j < b:
                        row["kinds"][i-a, j-a].add(kind)
            else:
                row["contributors"].update(store.observations[k].fragment for k in voters)
        return anchored and not connected

    # Reserve slots for *observed* event joins before admitting regional
    # splice paths. A CIGAR hit alone never establishes a spanning fragment.
    identities = event_groups(store, events.values(), budget) if direct_only else sorted(store.groups)
    for identity in identities:
        budget.build_group(store.groups[identity])
        observations = store.build(identity)
        if events:
            for obs in observations:
                admit(obs.sequence, obs.positions, store.observation_runs(obs), obs, priority=True)
    if direct_only:
        return  # Never build extensions or count partial matches from an incomplete store.

    for observation in store.observations.values():
        budget.check()
        if admit(observation.sequence, observation.positions, store.observation_runs(observation), observation):
            # Preserve distinct placements of a segment, but do not assemble
            # the same seed again for each isoform or identical read.
            key = observation.comparison_key
            if len(store.built[observation.identity]) > 2:
                # An alternative placement of this segment cannot extend itself.
                key = (key, observation.identity)
            if len(seeds) < SV_MAX_EXTENSION_SEGMENTS:
                seeds.setdefault(key, observation)
            elif key not in seeds:
                limits.add("seed_segment_limit")
    # Terminal overlap branches consume the same event allowance even if
    # they fail to reach a second anchor. Do not reset it for each read.
    remaining = max_paths - len(paths)
    for seed in seeds.values():
        budget.check()
        if remaining <= 0:
            limits.add("path_limit")
            break
        for sequence, placements, voters, _ in extend_path_both_directions(
                seed.sequence, seed.positions, store, min_overlap, thresholds,
                remaining, [], limits, check_budget=budget.check, seed_observation=seed):
            if (sequence, placements) == seed.comparison_key:
                continue
            remaining -= 1
            admit(sequence, placements, position_runs(placements), voters=voters | {seed.key})
    if store.limited:
        limits.add("extension_segment_limit")


def anchored_path(sequence, positions, evidence, flank, complex_span):
    """Record a local interval once, independently of the number of nominations."""
    from varcode.product_comparison import intervals

    fragments = [list(f) for f in sorted(evidence["direct"])]
    anchors = sorted(evidence["anchors"], key=lambda item: repr(item))
    junctions = []
    for i, j in sorted(path_breaks(positions) + path_insertion_breaks(positions)):
        kinds = sorted(evidence["kinds"][i, j])
        splice = "observed_splice" if complex_span else "splice_ambiguous_event_junction"
        relation = (splice if kinds == ["N"] else
                    "observed_junction" if kinds else "assembled_junction")
        junctions.append(dict(
            relation=relation, kinds=kinds, query_interval=[i + 1, j],
            window_sequence=sequence[max(0, i+1-flank):j+flank],
            exact_sequence_support=dict(complete_fragments=fragments)))
    blocks = position_runs(positions)
    return dict(
        path_id=sha256(repr((sequence, blocks)).encode()).hexdigest()[:24],
        sequence=sequence, blocks=blocks, junctions=junctions,
        unplaced_intervals=list(intervals(i for i, p in enumerate(positions) if p is None)),
        transcript_ids=sorted({tid for tid, _, _ in anchors if tid is not None}),
        anchors=[dict(transcript_id=tid, upstream_exon=a, downstream_exon=b) for tid, a, b in anchors],
        spanning_fragments=len(fragments), spanning_fragment_ids=fragments,
        assembly_fragment_ids=[list(f) for f in sorted(evidence["contributors"])],
        event_linkage="unresolved")


def retain_cpx_matches(products, paths, store, budget, limit, flank):
    """Keep exact local matches from acquired observations before releasing the store.

    The extension index can restrict its voters, so recount against all
    acquired observations, including partial matches. Publish only complete
    sets. A timeout or match limit must never produce truncated counts.
    """
    from .rna_path_geometry import PathPositions, PlacementIndex
    from .rna_reconstruction import matching_observation_intervals

    placements = {i: PathPositions(pos) for i, (_, pos) in enumerate(paths)}
    index = PlacementIndex(placements)
    pending = [[] for _ in products]
    for observation in store.observations.values():
        budget.check()
        hits = index.overlapping(observation.positions, 0, len(observation.sequence))
        for i in sorted({i for i, _ in hits}):
            for a, b in matching_observation_intervals(products[i]["sequence"], placements[i], observation):
                if not limit:
                    for path in products:
                        path["path_match_limit_reached"] = True
                    return
                limit -= 1
                pending[i].append(dict(fragment_id=list(observation.fragment), mate=observation.identity[2],
                                       path_interval=[a, b]))
    for path, matches in zip(products, pending, strict=True):
        path["exact_matches"] = matches
        path["path_match_limit_reached"] = False
        for i, join in enumerate(path["junctions"]):
            left, right = join["query_interval"]
            join["junction_index"] = i
            join["exact_sequence_support"]["interval"] = [
                max(0, left - flank), min(len(path["sequence"]), right + flank)]


def reconstruct_cpx_rna(
        bam, variant, *, read_collector=None, min_anchor_bases=SV_MIN_ANCHOR_BASES,
        min_overlap=SV_MIN_OVERLAP, max_paths=SV_MAX_PATHS,
        max_scanned_records=SV_MAX_SCANNED_RECORDS, max_read_groups=SV_MAX_READ_GROUPS,
        max_query_bases=SV_MAX_QUERY_BASES, timeout_seconds=SV_TIMEOUT_SECONDS,
        max_records=SV_MAX_RECORDS, max_queries=SV_MAX_QUERIES,
        prefetch_transcript_ids=(), record_id=None, sample_id="sample", source="rna", max_path_matches=0):
    """Reconstruct observed RNA between supported anchors around a nominated edit.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed alignment or a technical library pool.
    variant : varcode.Variant or varcode.StructuralVariant
        Genome-bound allele, oriented junction or reported complex span.
    record_id, sample_id, source : str, optional
        Nomination and alignment provenance retained for reconciliation.
    read_collector : ReadCollector, optional
        Alignment and base eligibility settings.
    min_anchor_bases, min_overlap : int
        Contiguous placed bases required on each flank and exact overlap for extension.
    max_paths, max_scanned_records, max_read_groups, max_query_bases, timeout_seconds, max_queries, max_records : int
        Limits shared across the transcript models of one event.
    prefetch_transcript_ids : iterable of str, optional
        Additional IDs from the same release to retain during a FASTA scan
        for subsequent events. These do not participate in this comparison.
    max_path_matches : int
        Total optional read intervals for initiation evidence within the
        acquired records. Zero disables retention. Overflow discards all
        optional matches without changing the reconstructed sequences.

    Returns
    -------
    dict
        Strand-oriented observed sequences with zero-based half-open placement
        runs and exact full-span fragment counts. Each path records local
        agreement with ordinary transcripts separately from the flanking
        transcript IDs used in reconstruction. `reference_status` prefers
        `exact_match` over `sequence_only_match`. It is `no_sequence_match`
        only if every model differs, otherwise `unassessed`. The four ID
        lists preserve each model's outcome, including tied local matches.
        `protein_candidates` contains partial, model-specific translations
        of directly supported altered intervals. DNA linkage stays unresolved.
        For oriented events, directly observed joins can survive incomplete
        remote or observation searches. Check ``search_status`` and
        ``limitations`` before interpreting counts or missing alternatives.
    """
    from varcode import allele_junctions
    from .sample_manifest import PooledAlignmentFiles

    if type(max_path_matches) is not int or max_path_matches < 0:
        raise ValueError("max_path_matches must be a nonnegative integer")
    for value in (min_anchor_bases, min_overlap, max_paths, max_queries, max_records):
        if type(value) is not int or value < 1:
            raise ValueError("Anchor, overlap and path limits must be positive integers")
    budget = SVSearchBudget(SV_BREAKPOINT_WINDOW, max_scanned_records, max_read_groups,
                            max_query_bases, timeout_seconds)
    collector = read_collector or ReadCollector()
    if collector.read_end_profile == "auto":
        collector = collector.resolve_for_alignment(bam)
    limits = set()
    if isinstance(bam, PooledAlignmentFiles):
        sample_id = bam.sample_id
        reference_bam = bam.libraries[0][1]
        header = {"headers_by_library": bam.headers_by_library}
        bam = PooledIndexedAlignments(bam, None, collector)
    else:
        reference_bam = bam
        header = bam.header.to_dict()
    result = dict(status="unassessed", search_status="unassessed", paths=[], limitations=[], event_linkage="unresolved",
                  event_id=record_id or "local", event_provenance=dict(
                      record_id=record_id, contig=variant.contig, start=getattr(variant, "start", None),
                      end=getattr(variant, "end", None), sv_type=getattr(variant, "sv_type", None)),
                  reference_name=getattr(getattr(variant, "genome", None), "reference_name", None),
                  sample_id=sample_id, source=source,
                  parameters=dict(junction_flank=min_anchor_bases, min_overlap=min_overlap,
                                  max_records=max_records, max_paths=max_paths, max_queries=max_queries),
                  reference_models=[])
    try:
        def resolve(name):
            resolution = (collector.resolve_variant_contig(variant, reference_bam) if name == variant.contig
                          else collector.resolve_contig(reference_bam, name))
            return require_resolved_contig(resolution, reference_bam)

        contig = resolve(variant.contig)
        models = defaultdict(dict)
        chains = defaultdict(set)
        events = {}
        regions = set()
        for context in variant.exon_contexts():
            budget.check()
            tx = context.transcript
            chrom = resolve(tx.contig)
            models[tx.strand][tx.id] = tx
            sides = (retained_intervals(context.upstream_boundaries, chrom, tx.strand),
                     retained_intervals(context.downstream_boundaries, chrom, tx.strand))
            if not all(sides):
                limits.add("missing_flanking_exon")
                if not getattr(variant, "junctions", ()):
                    continue
            chains[sides].add(tx.id)
            # Query retained ends, never the interior of a deleted exon.
            # A long exon only needs the edge facing the event.
            for index, boundaries in enumerate(sides):
                for _, strand, a, b, _ in boundaries:
                    if (index == 0) == (strand == "+"):
                        a = max(a, b - budget.flank)
                    else:
                        b = min(b, a + budget.flank)
                    regions.add((chrom, a, b))
        # Oriented DNA ends are search hints. Keep either transcript
        # orientation when annotation permits it, without synthesizing bases.
        if getattr(variant, "sv_type", None) != "CPX":
            for join in allele_junctions(variant):
                for view in (join, join.reversed()):
                    strand = "+" if view.first.keeps == "left" else "-"
                    if models and strand not in models:
                        continue
                    sides = []
                    ends = []
                    for index, end in enumerate((view.first, view.second)):
                        chrom = resolve(end.contig)
                        strand = "+" if (end.keeps == "left") == (index == 0) else "-"
                        low, high = ((max(0, end.position - budget.flank), end.position)
                                     if end.keeps == "left" else
                                     (end.position - 1, end.position - 1 + budget.flank))
                        regions.add((chrom, low, high))
                        cut = end.position if end.keeps == "left" else end.position - 1
                        ends.append(FusionBreakpoint(chrom, cut, strand))
                        sides.append(((chrom, strand, low, high, None),))
                    chains[tuple(sides)].add(None)
                    events[tuple(sides)] = OrientedAdjacency(*ends, SV_MAX_BREAKPOINT_SHIFT, (), 0)
        if not chains:
            return dict(result, limitations=sorted(limits | {"no_flanking_exon_pair"}), budget=budget.summary())
        lengths = dict(zip(bam.references, bam.lengths))
        regions = [(c, a, min(b, lengths[c])) for c, a, b in regions if a < lengths[c]]
        plan_links = (partial(adaptive_link_plan, collector=collector, events=events.values(), budget=budget)
                      if events else None)
        records, audit = collect_sv_records(bam, regions, [], max_records, max_queries, budget=budget,
                                            plan_links=plan_links)
        result["acquisition"] = audit
        limits.update(audit["limitations"])
        direct_only = "incomplete_fragment_links" in limits
        if (not all(row["complete"] for row in audit["region_queries"])
                or (limits & {"record_limit", "query_limit"} and not direct_only)):
            return dict(result, limitations=sorted(limits), budget=budget.summary())
        store = RnaObservationStore(records, collector, SV_MAX_EXTENSION_SEGMENTS, header, sample_id, source)
        store.sequence_overlaps = True
        if events and not direct_only:
            limit = budget.observation_limit(store.groups.values())
            if limit:
                direct_only = True
                limits.add(limit)
        paths = {}
        try:
            collect_anchored_paths(paths, store, chains, budget, min_anchor_bases, min_overlap,
                                   max_paths, limits, events, direct_only)
        except SVBudgetExceeded as exc:
            # The deadline ends discovery. Retain observations already admitted.
            limits.add(str(exc))
        complex_span = getattr(variant, "sv_type", None) == "CPX"
        products = [anchored_path(seq, positions, evidence, min_anchor_bases, complex_span)
                    for (seq, positions), evidence in paths.items()]
        result["paths"] = sorted(products, key=lambda p: (-p["spanning_fragments"], p["sequence"], p["blocks"]))
        result["status"] = ("flanks_connected" if paths else "no_spanning_path" if store.observations
                            else "no_eligible_reads" if records else "no_coverage")
        if "timeout" in limits or any(reason.endswith("_limit") for reason in limits):
            if not paths:
                result["status"] = "unassessed"
        else:
            result["search_status"] = "complete"
        if compare_cpx_paths(result["paths"], models, contig, budget, prefetch_transcript_ids):
            limits.add("reference_comparison_timeout")
        if max_path_matches and products and direct_only:
            limits.add("path_matches_unassessed")
        elif max_path_matches and products:
            try:
                retain_cpx_matches(products, paths, store, budget, max_path_matches, min_anchor_bases)
            except SVBudgetExceeded:
                limits.add("path_match_timeout")
                for path in products:
                    path["path_match_timeout"] = True
    except SVBudgetExceeded as exc:
        limits.add(str(exc))
    except (InvalidContigError, UnresolvedContigError):
        limits.add("unresolved_contig")
    result.update(budget=budget.summary(), limitations=sorted(limits))
    return result


def cpx_path_rows(variant, record_id, result, *, proteins=False):
    """Tabulate paths from one reconstructed CPX call, retaining status-only rows."""
    rows = []
    for number, path in enumerate(result["paths"] or [{}], 1):
        row = dict(
            record_id=record_id, contig=variant.contig, start=variant.start, end=variant.end,
            status=result["status"], search_status=result["search_status"],
            event_linkage=result["event_linkage"], path_id=path.get("path_id", ""),
            assembly_fragments=len(path.get("assembly_fragment_ids", ())) if path else None,
            transcript_ids=";".join(path.get("transcript_ids", ())),
            sequence=path.get("sequence", ""), spanning_fragments=path.get("spanning_fragments"),
            blocks=";".join(f"{i}-{j}={c}:{a}-{b}{strand}"
                            for i, j, c, a, b, strand in path.get("blocks", ())),
            limitations=";".join(result["limitations"]),
            reference_status=path.get("reference_status", "unassessed"),
            reference_match_ids=";".join(path.get("reference_match_ids", ())),
            sequence_only_match_ids=";".join(path.get("sequence_only_match_ids", ())),
            sequence_difference_ids=";".join(path.get("sequence_difference_ids", ())),
            unassessed_reference_ids=";".join(path.get("unassessed_reference_ids", ())))
        if not proteins:
            rows.append(row)
            continue
        row.update(path_number=number if path else None,
                   protein_status=path.get("protein_status", "unassessed"),
                   unresolved_frame_ids=";".join(path.get("unresolved_frame_ids", ())),
                   unchanged_protein_ids=";".join(path.get("unchanged_protein_ids", ())))
        empty = dict.fromkeys(("transcript_id", "translation_table", "coding_start", "coding_end",
                               "amino_acids", "reference_amino_acids", "ends_with_stop_codon",
                               "reference_ends_with_stop_codon"))
        for candidate in path.get("protein_candidates") or [empty]:
            peptides = candidate.get("candidate_peptides") or ()
            fields = {key: candidate.get(key) for key in empty}
            rows.append(dict(row, **fields,
                             normal_transcript_ids=";".join(path.get("normal_transcript_ids", ())),
                             novel_ninemers=";".join(p["sequence"] for p in peptides if p["status"] == "novel"),
                             ambiguous_ninemers=";".join(p["sequence"] for p in peptides if p["status"] == "ambiguous")))
    return rows
