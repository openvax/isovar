"""Observed RNA between annotated exons flanking an unresolved complex SV."""

from collections import defaultdict, deque

import pysam
from pyensembl import EnsemblRelease, Transcript
from pyensembl.common import file_fingerprint
from pyensembl.sequence_data import lookup_sequence_with_version_fallback
from pyensembl.versioned_ids import parse_gencode_fasta_id, split_versioned_id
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


# Reuse completed local lookups without retaining a transcriptome or writing
# another index. Entries contain raw records, so each model still gets its
# own version preference.
recent_cdna = deque(maxlen=2)
MAX_PREFETCH_IDS = 2048


def selected_cdna_records(paths, transcript_ids, budget, prefetch_transcript_ids=()):
    """Stream installed transcript FASTAs once for a group of Ensembl IDs."""
    wanted = {split_versioned_id(tid)[0] for tid in transcript_ids}
    sources = [(path, file_fingerprint(path)) for path in paths]
    for files, covered, records, latest in tuple(recent_cdna):
        if files == sources and wanted <= covered:
            return records, latest
    for tid in prefetch_transcript_ids:
        budget.check()
        wanted.add(split_versioned_id(tid)[0])
        if len(wanted) >= MAX_PREFETCH_IDS:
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
                if bare not in wanted:
                    continue
                sequence = record.sequence
                if not sequence:
                    continue
                if records.setdefault(name, sequence) != sequence:
                    conflicts.add(bare)
                if version is not None and (bare not in latest or version > latest[bare][0]):
                    latest[bare] = (version, name)
    budget.check()
    if sources != [(path, file_fingerprint(path)) for path in paths]:
        raise ValueError("Transcript FASTA changed during comparison")
    # Never resolve a conflicting ID by file order or let a prefetched
    # conflict prevent comparison of unrelated models.
    if conflicts:
        records = {k: v for k, v in records.items() if split_versioned_id(k)[0] not in conflicts}
        for bare in conflicts:
            latest.pop(bare, None)
    if len(wanted) <= MAX_PREFETCH_IDS and sum(map(len, records.values())) <= 8_000_000:
        recent_cdna.append((sources, wanted, records, latest))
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
        records, latest = selected_cdna_records(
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
    _, _, _, first_low, first_high, _ = blocks[0]
    _, _, _, last_low, last_high, _ = blocks[-1]
    try:
        start = transcript.spliced_offset(first_high if reverse else first_low + 1)
        last = transcript.spliced_offset(last_low + 1 if reverse else last_high)
        if last < start:
            return "unassessed"
        if cdna_by_id is not None and transcript.id in cdna_by_id:
            cdna = cdna_by_id[transcript.id]
        else:
            cdna = getattr(transcript, "sequence", None)
    except (ValueError, FileNotFoundError):
        # An endpoint may be intronic in this isoform, or the annotation
        # may have no local transcript FASTA.
        return "unassessed"
    if not cdna or len(cdna) != len(transcript):
        return "unassessed"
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
        reference, ref_stop = translate_cdna_with_initiator(cdna[start+offset:end].upper(), **options)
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


def compare_cpx_paths(paths, transcripts, contig, budget, prefetch_transcript_ids=()):
    """Annotate paths and report a timeout without losing reconstructed RNA."""
    timed_out = False
    by_strand = {strand: sorted(models.items()) for strand, models in transcripts.items()}
    strands = {p["blocks"][0][-1] for p in paths}
    try:
        cdna = cpx_cdna((tx for s in strands for tx in transcripts[s].values()),
                        budget, prefetch_transcript_ids)
    except SVBudgetExceeded:
        timed_out = True
        cdna = {}
    for path in paths:
        groups = defaultdict(list)
        strand = path["blocks"][0][-1]
        for tid, tx in by_strand[strand]:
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
        best = next((s for s in ("exact_match", "sequence_only_match", "unassessed") if groups[s]),
                    "no_sequence_match")
        path.update(reference_status=best, reference_match_ids=groups["exact_match"],
                    sequence_only_match_ids=groups["sequence_only_match"],
                    sequence_difference_ids=groups["sequence_difference"],
                    unassessed_reference_ids=groups["unassessed"])
        try:
            annotate_cpx_proteins(path, transcripts[strand], cdna, budget)
        except SVBudgetExceeded:
            timed_out = True
    return timed_out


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
        max_query_bases=SV_MAX_QUERY_BASES, timeout_seconds=SV_TIMEOUT_SECONDS,
        prefetch_transcript_ids=()):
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
    prefetch_transcript_ids : iterable of str, optional
        Additional IDs from the same release to retain during a FASTA scan
        for subsequent events. These do not participate in this comparison.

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
        models = defaultdict(dict)
        regions = set()
        for context in variant.exon_contexts():
            budget.check()
            tx = context.transcript
            models[tx.strand][tx.id] = tx
            if len(context.flanking_exons) != 2:
                limits.add("missing_flanking_exon")
                continue
            left, right = context.flanking_exons
            pairs[tx.strand, left, right].append(tx.id)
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
        if compare_cpx_paths(products, models, contig, budget, prefetch_transcript_ids):
            limits.add("reference_comparison_timeout")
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
            status=result["status"], event_linkage=result["event_linkage"],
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
            rows.append(dict(row, **candidate))
    return rows
