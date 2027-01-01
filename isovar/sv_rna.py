"""Reconstruct RNA paths around one nominated structural variant.

Starting from an oriented DNA adjacency and annotated transcript models, this
module retrieves regional alignments, seeds candidate paths at unannotated RNA
junctions, extends them through exact, coordinate-anchored overlaps and
transfers reading frames from exact collinear CDS anchors.

Results are exploratory candidates, not the validated supplied-fusion schema.
RNA sequence support, reading frame and linkage to the nominated event are
independent evidence axes. A reference base never fills an unobserved RNA
base, an SA tag never substitutes for its record, and a branch that reads
cannot resolve is kept rather than decided by choosing one read.

Coordinates are 0-based. Each path base has one ``(contig, position, strand)``
placement in the path's 5'->3' orientation, or ``None`` when no single observed
placement exists (insertions, soft clips, junction homology).
"""

from collections import defaultdict
from dataclasses import asdict, dataclass, field, fields, replace
from functools import cache
from hashlib import sha256
from statistics import median_low
from typing import TYPE_CHECKING, Any

from .rna_observation import ObservationIndex, admits_soft_clips
from .rna_observation import RnaObservation as RnaObservation
from .rna_path_assembly import extend_path_both_directions, supported_alternatives
from .rna_path_geometry import interval_contains, merge_intervals, position_runs
from .sv_rna_witnesses import count_sv_junction_windows, splice_overlaps, sv_junction_windows
from .sv_rna_collection import RecordDeduplicator, SVSearchBudget, collect_sv_records
from .sv_rna_event import (
    MIN_RETAINED_INTRON_OVERHANG,
    OrientedAdjacency,
    SvObservationStore,
    coding_splice_donors,
    contains_seed,
    retained_intron_seeds,
    sv_path_seeds,
)
from .sv_rna_result import build_sv_path_result

if TYPE_CHECKING:
    from .rna_library import RnaLibraryIndex

from .default_parameters import (
    FUSION_PEPTIDE_LENGTHS,
    SV_ANNOTATED_JUNCTION_TOLERANCE,
    SV_ASSEMBLE,
    SV_BREAKPOINT_WINDOW,
    SV_INCLUSION_MAPQ_255_IS_UNIQUE,
    SV_INCLUSION_MIN_BASE_QUALITY,
    SV_INCLUSION_MIN_MAPPING_QUALITY,
    SV_INCLUSION_MIN_SPLICE_ANCHOR_BASES,
    SV_MAX_BREAKPOINT_SHIFT,
    SV_MAX_EXTENSION_SEGMENTS,
    SV_MAX_ORF_CANDIDATES,
    SV_MAX_PATHS,
    SV_MAX_QUERIES,
    SV_MAX_RECORDS,
    SV_MIN_ALTERNATIVE_FRACTION,
    SV_MIN_ALTERNATIVE_FRAGMENTS,
    SV_MIN_ANCHOR_BASES,
    SV_MIN_LOCAL_VARIANT_FRACTION,
    SV_MIN_ORF_AMINO_ACIDS,
    SV_MIN_OVERLAP,
)
from .fusion import FusionBreakpoint, FusionReference
from .read_collector import ReadCollector
from .read_metadata import record_evidence
from .rna_path_geometry import reverse_position
from .sv_rna_orfs import exploratory_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, LINKAGE_STATUSES
from .transcript_path_frames import TranscriptPathModel as TranscriptPathModel
from .transcript_path_frames import reference_panel, sv_frame_evidence


@dataclass(slots=True)
class _SvConfig:
    """Validated configuration for one ``reconstruct_sv_rna`` invocation."""

    event_id: Any
    reference_name: Any
    donor: Any
    acceptor: Any
    regions: Any
    references: Any
    sample_id: Any
    source: Any
    event_provenance: Any
    read_collector: Any
    min_anchor_bases: int
    min_overlap: int
    min_alternative_fragments: int
    min_alternative_fraction: float
    min_local_variant_fraction: float
    max_records: int
    max_queries: int
    max_paths: int
    max_extension_segments: int
    assemble: bool
    include_regional_candidates: bool
    include_retained_introns: bool
    exon_anchored_clips: bool
    breakpoint_window: int
    max_breakpoint_shift: int
    annotated_junction_tolerance: int
    peptide_lengths: Any
    min_orf_amino_acids: int
    max_orf_candidates: int
    inclusion_min_splice_anchor_bases: int
    inclusion_min_base_quality: int
    inclusion_min_mapping_quality: int
    inclusion_mapq_255_is_unique: bool
    dense_support: bool
    scratch_dir: Any
    max_evidence_groups: Any
    library_index: Any
    read_filter_identity: Any
    budget: SVSearchBudget | None = None

    def check_budget(self):
        if self.budget is not None:
            self.budget.check()

    @property
    def admits_soft_clips(self) -> bool:
        return admits_soft_clips(self.read_collector)

    @property
    def thresholds(self) -> tuple[int, float, float]:
        return (
            self.min_alternative_fragments,
            self.min_alternative_fraction,
            self.min_local_variant_fraction,
        )

    @property
    def inclusion_thresholds(self) -> dict[str, Any]:
        return dict(
            min_splice_anchor_bases=self.inclusion_min_splice_anchor_bases,
            min_base_quality=self.inclusion_min_base_quality,
            min_mapping_quality=self.inclusion_min_mapping_quality,
            mapq_255_is_unique=self.inclusion_mapq_255_is_unique,
        )

    def dense_options(self) -> dict[str, Any]:
        return {item.name: getattr(self, item.name) for item in fields(self)}

    def parameters_dict(self) -> dict[str, Any]:
        return dict(
            min_anchor_bases=self.min_anchor_bases,
            min_overlap=self.min_overlap,
            min_alternative_fragments=self.min_alternative_fragments,
            min_alternative_fraction=self.min_alternative_fraction,
            min_local_variant_fraction=self.min_local_variant_fraction,
            max_records=self.max_records,
            max_queries=self.max_queries,
            max_paths=self.max_paths,
            max_extension_segments=self.max_extension_segments,
            assemble=self.assemble,
            include_regional_candidates=self.include_regional_candidates,
            include_retained_introns=self.include_retained_introns,
            exon_anchored_clips=self.exon_anchored_clips,
            breakpoint_window=self.breakpoint_window,
            max_breakpoint_shift=self.max_breakpoint_shift,
            annotated_junction_tolerance=self.annotated_junction_tolerance,
            peptide_lengths=self.peptide_lengths,
            genetic_code=1,
            min_orf_amino_acids=self.min_orf_amino_acids,
            max_orf_candidates=self.max_orf_candidates,
            inclusion=dict(self.inclusion_thresholds),
            read_collection=self.read_collector.collection_parameters(),
        )


@dataclass(slots=True)
class _SvCollected:
    """Regional alignments, observation store, and classified junctions."""

    models: list[Any]
    annotated: set[Any]
    event: OrientedAdjacency
    anchored: Any
    exonic: Any
    splice_donors: Any
    acquisition: dict[str, Any]
    header: dict[str, Any]
    store: SvObservationStore
    inclusion_splices: list[dict[str, Any]] | None
    mapq_255_excluded: bool
    now: Any
    lazy: Any
    competing: Any


@dataclass(slots=True)
class _SeedSearchState:
    """Mutable state accumulated while seeding and extending SV candidate paths."""

    paths: dict[Any, Any] = field(default_factory=dict)
    pruned: list[Any] = field(default_factory=list)
    notes: set[str] = field(default_factory=set)
    seed_rows: list[dict[str, Any]] = field(default_factory=list)
    pending: list[tuple[dict[str, Any], Any, Any]] = field(default_factory=list)
    reconstruction_scopes: defaultdict[Any, set[str]] = field(
        default_factory=lambda: defaultdict(set)
    )
    end_reasons: defaultdict[Any, set[Any]] = field(
        default_factory=lambda: defaultdict(set)
    )

    # Bin collinear runs, not individual bases. Paths in a bin retain
    # discovery order, including alternative sequences at the same placement.
    bins: defaultdict = field(default_factory=lambda: defaultdict(dict))
    bin_width = 256

    def index_path(self, path):
        """Index every possible location of a placed seed anchor."""
        for q, _, contig, low, high, strand in position_runs(path[1]):
            for b in range(low // self.bin_width, (high - 1) // self.bin_width + 1):
                self.bins[contig, strand, b].setdefault(path, []).append((q, low, high))

    def remove_path(self, path):
        """Remove a dense candidate before replacing it with a pending path."""
        for _, _, contig, low, high, strand in position_runs(path[1]):
            for b in range(low // self.bin_width, (high - 1) // self.bin_width + 1):
                self.bins[contig, strand, b].pop(path, None)
        del self.paths[path], self.reconstruction_scopes[path], self.end_reasons[path]

    def containing_paths(self, core):
        """Route by the first placed base and verify every asserted base and placement."""
        for i, pos in enumerate(core[1]):
            if pos is None:
                continue
            contig, base, strand = pos
            for path, runs in self.bins.get((contig, strand, base // self.bin_width), {}).items():
                for q, low, high in runs:
                    if low <= base < high:
                        offset = q - i + (base - low if strand == "+" else high - 1 - base)
                        if contains_seed(path, core, offset=offset):
                            yield path
                            break
            return
        yield from (path for path in self.paths if contains_seed(path, core))


@dataclass(slots=True)
class _SvPathResults:
    """Scored candidate paths together with cited observations and SAM records."""

    results: list[dict[str, Any]]
    used: dict[Any, Any]
    cited_reads: dict[str, Any]


def _validate_sv_rna_inputs(config: _SvConfig) -> _SvConfig:
    """Validate ``reconstruct_sv_rna`` parameters and normalize derived inputs."""
    if not isinstance(config.dense_support, bool):
        raise ValueError("dense_support must be True or False")
    if config.budget is not None and config.dense_support:
        raise ValueError("Integrated SV search budgets do not apply to dense support")
    if config.scratch_dir is not None and not config.dense_support:
        raise ValueError("scratch_dir requires dense_support")
    if not config.dense_support and (
            config.library_index is not None or config.read_filter_identity is not None):
        raise ValueError("library_index and read_filter_identity require dense_support")
    if config.max_evidence_groups is not None:
        if not config.dense_support:
            raise ValueError("max_evidence_groups requires dense_support")
        if type(config.max_evidence_groups) is not int or config.max_evidence_groups < 1:
            raise ValueError("max_evidence_groups must be a positive integer")
    if (not all((config.event_id, config.reference_name, config.sample_id, config.source))
            or not isinstance(config.event_provenance, dict) or not config.event_provenance):
        raise ValueError("SV reconstruction requires event, reference, sample, source and event provenance")
    has_donor = isinstance(config.donor, FusionBreakpoint)
    has_acceptor = isinstance(config.acceptor, FusionBreakpoint)
    if (
        (config.donor is not None and not has_donor)
        or (config.acceptor is not None and not has_acceptor)
        or not (has_donor or has_acceptor)
    ):
        raise TypeError("Expected oriented FusionBreakpoint inputs")
    for value in (
        config.min_anchor_bases, config.min_overlap, config.min_alternative_fragments,
        config.max_records, config.max_queries, config.max_paths,
        config.max_extension_segments, config.breakpoint_window,
        config.min_orf_amino_acids, config.max_orf_candidates,
        config.inclusion_min_splice_anchor_bases, config.inclusion_min_base_quality,
        config.inclusion_min_mapping_quality,
    ):
        if type(value) is not int or value < 1:
            raise ValueError("SV evidence thresholds and search limits must be positive integers")
    if not isinstance(config.inclusion_mapq_255_is_unique, bool):
        raise ValueError("inclusion_mapq_255_is_unique must be True or False")
    for value in (config.max_breakpoint_shift, config.annotated_junction_tolerance):
        if type(value) is not int or value < 0:
            raise ValueError("Breakpoint shift and annotated-junction tolerance must be nonnegative integers")
    for value in (config.min_alternative_fraction, config.min_local_variant_fraction):
        if isinstance(value, bool) or not 0 <= value <= 1:
            raise ValueError("Alternative-support fractions must be between 0 and 1")
    if config.min_anchor_bases < 3:
        raise ValueError("A frame anchor needs at least one codon")
    lengths = tuple(sorted(set(config.peptide_lengths)))
    if not lengths or any(type(n) is not int or n < 1 for n in lengths):
        raise ValueError("Peptide lengths must be positive integers")
    if type(config.include_regional_candidates) is not bool:
        raise ValueError("include_regional_candidates must be a boolean")
    if type(config.include_retained_introns) is not bool:
        raise ValueError("include_retained_introns must be a boolean")
    if type(config.exon_anchored_clips) is not bool:
        raise ValueError("exon_anchored_clips must be a boolean")
    references = tuple(config.references)
    if any(not isinstance(r, FusionReference) or r.reference_name != config.reference_name
           for r in references):
        raise ValueError("Matching, explicitly versioned reference models are required")
    if len({(r.annotation, r.transcript_id) for r in references}) != len(references):
        raise ValueError("Duplicate reference transcript identity")
    collector = ReadCollector() if config.read_collector is None else config.read_collector
    if config.exon_anchored_clips and (
            not references or not admits_soft_clips(collector)):
        raise ValueError("Exon-anchored clips require reference models and soft_clips 'auto' or 'raw'")
    return replace(
        config,
        peptide_lengths=lengths,
        references=references,
        read_collector=collector,
        regions=tuple(config.regions) if config.dense_support else config.regions,
    )


def _collect_inclusion_splices(store: SvObservationStore, config: _SvConfig):
    """Collect MAPQ-gated splice junctions for intronic ORF inclusion assessment."""
    inclusion_splices, mapq_255_excluded = defaultdict(set), False
    for identity, members in store.groups.items():
        config.check_budget()
        for read in members:
            if read.mapping_quality == 255 and not config.inclusion_mapq_255_is_unique:
                mapq_255_excluded = True
                continue
            if read.mapping_quality != 255 and read.mapping_quality < config.inclusion_min_mapping_quality:
                continue
            for left, right, kind, _ in store.record_gaps(read):
                if kind == "N":
                    inclusion_splices[left, right].add(identity[:2])
                    inclusion_splices[reverse_position(right), reverse_position(left)].add(identity[:2])
    splices = [dict(left=list(left), right=list(right), fragments=len(fragments))
               for (left, right), fragments in sorted(inclusion_splices.items())]
    return splices, mapq_255_excluded


def extend_intron_records(bam, config, records, acquisition, donors):
    """Extend a complete acquisition only for the nominated coding donors.

    A reciprocal view can reuse this extension only if it independently
    nominates the same donors after classification of the initial records.
    """
    search = config.budget.completed_search if config.budget is not None else None
    if search is not None and search.introns is not None:
        previous, queries, extended = search.introns
        if previous == donors:
            config.check_budget()
            acquisition.update(queries=queries, records=len(extended))
            return extended

    lengths = dict(zip(bam.references, bam.lengths))
    # Only complete unfiltered regional queries establish coverage.
    # A fragment-specific mate/SA hop can miss unrelated intron reads.
    covered = defaultdict(list)
    if config.budget is not None:
        for contig, start, end in acquisition["searched_regions"]:
            covered[contig].append((start, end))
    record_map = None
    queries = acquisition["queries"]
    limitations = set(acquisition["limitations"])
    for left_pos, _intron_pos in donors:
        contig, base, strand = left_pos
        if contig not in lengths:
            continue
        if strand == "+":
            q_start, q_end = base + 1, min(lengths[contig], base + 1 + 500)
        else:
            q_start, q_end = max(0, base - 500), base
        if config.budget is not None:
            config.check_budget()
            # A long spliced alignment can nominate a donor well outside
            # the window that retrieved it. Never expand the search there.
            window = next(((a, b) for c, a, b in acquisition["breakpoint_windows"]
                           if c == contig and a <= base < b), None)
            if window is None:
                continue
            q_start = max(q_start, window[0])
            q_end = min(q_end, window[1])
        if q_start >= q_end:
            continue
        count = len(records) if record_map is None else len(record_map)
        if queries >= config.max_queries or count >= config.max_records:
            limitations.add("query_limit" if queries >= config.max_queries else "record_limit")
            break
        queries += 1  # Preserve the logical query cap even on a hit.
        if any(a <= q_start and q_end <= b for a, b in covered[contig]):
            continue
        if record_map is None:
            if search is not None:
                record_map = search.records.copy()
            else:
                record_map = RecordDeduplicator()
                for existing in records:
                    record_map.add(existing)
        for read in bam.fetch(contig, q_start, q_end):
            if config.budget is not None:
                config.budget.scan()
            if read.query_name is None:
                continue
            if len(record_map) >= config.max_records:
                if record_map.contains(read):
                    continue
                limitations.add("record_limit")
                break
            if not record_map.add(read):
                continue
            if search is not None:
                search.record_objs.add(id(read))
        else:
            if config.budget is not None:
                covered[contig] = merge_intervals(covered[contig] + [(q_start, q_end)])
    acquisition.update(queries=queries, limitations=sorted(limitations))
    if record_map is not None and len(record_map) > len(records):
        acquisition["records"] = len(record_map)
        records = list(record_map.values())
    if search is not None and not limitations & {"query_limit", "record_limit"}:
        search.introns = (donors, queries, records)
    return records


def _collect_sv_observations(bam, config: _SvConfig) -> _SvCollected:
    """Acquire regional alignments, build the observation store, and classify junctions."""
    models = [TranscriptPathModel(r) for r in config.references]
    annotated = set().union(*(m.junctions() for m in models))
    event = OrientedAdjacency(
        config.donor, config.acceptor, config.max_breakpoint_shift,
        annotated, config.annotated_junction_tolerance,
    )
    spans = defaultdict(list)
    exon_spans = defaultdict(list)
    for r in config.references:
        spans[r.contig, r.strand].append((r.exons[0][0], r.exons[-1][1]))
        exon_spans[r.contig, r.strand].extend(r.exons)
    if config.exon_anchored_clips or config.include_retained_introns:
        exon_spans = {key: merge_intervals(intervals) for key, intervals in exon_spans.items()}

    def anchored(position):
        """Within an annotated gene span, on its strand."""
        return any(a <= position[1] < b for a, b in spans.get((position[0], position[2]), ()))

    def exonic(position):
        return interval_contains(exon_spans.get((position[0], position[2]), ()), position[1])

    breakpoints = tuple(b for b in (config.donor, config.acceptor) if b is not None)
    records, acquisition = collect_sv_records(
        bam, config.regions, config.references, config.max_records, config.max_queries,
        breakpoints, config.breakpoint_window, budget=config.budget,
    )
    splice_donors = (
        coding_splice_donors(models, exonic)
        if (records and config.include_retained_introns and config.include_regional_candidates and models)
        else frozenset()
    )
    header = ({"headers_by_library": bam.headers_by_library}
              if hasattr(bam, "headers_by_library") else bam.header.to_dict())
    store = SvObservationStore(
        records,
        config.read_collector,
        config.max_extension_segments,
        header,
        config.sample_id,
        config.source,
        budget=config.budget,
        sequence_overlaps=config.exon_anchored_clips,
        track_insertions=event.is_insertion,
    )
    now, lazy, competing = store.classify(
        event, annotated, anchored,
        exonic if config.exon_anchored_clips else None,
        splice_donors=splice_donors or None,
    )
    # On-demand short-read intron flank fetch: only when a coding exon donor
    # already shows >= min_alternative_fragments exon-overlapping readthrough
    # fragments, fetch up to 500 bp into that intron so short reads can tile
    # downstream to a stop codon without adding I/O on normal loci (#823).
    active_donors = [
        donor_key
        for donor_key, ids in lazy.get("regional_retained_intron", {}).items()
        if len({i[:2] for i in ids}) >= config.min_alternative_fragments
    ]
    if active_donors and not (set(acquisition["limitations"]) & {"query_limit", "record_limit"}):
        extended = extend_intron_records(bam, config, records, acquisition, sorted(active_donors))
        if len(extended) > len(records):
            records = extended
            store = SvObservationStore(
                records,
                config.read_collector,
                config.max_extension_segments,
                header,
                config.sample_id,
                config.source,
                budget=config.budget,
                sequence_overlaps=config.exon_anchored_clips,
                track_insertions=event.is_insertion,
            )
            now, lazy, competing = store.classify(
                event, annotated, anchored,
                exonic if config.exon_anchored_clips else None,
                splice_donors=splice_donors or None,
            )
    mapq_255_excluded = (
        False
        if config.inclusion_mapq_255_is_unique
        else any(read.mapping_quality == 255 for members in store.groups.values() for read in members)
    )
    return _SvCollected(
        models=models, annotated=annotated, event=event,
        anchored=anchored, exonic=exonic, splice_donors=splice_donors, acquisition=acquisition,
        header=header, store=store, inclusion_splices=None,
        mapq_255_excluded=mapq_255_excluded, now=now, lazy=lazy, competing=competing,
    )


def _extend_seed_paths(
        core: tuple[str, tuple[Any, ...]],
        seed: dict[str, Any],
        row: dict[str, Any],
        *,
        store: SvObservationStore,
        config: _SvConfig,
        state: _SeedSearchState,
) -> None:
    """Extend one accepted seed across regional and/or seed-spanning scopes."""
    core_sequence, core_positions = core
    spanning = [o for o, _ in seed["observations"]]
    # Regional assembly must not erase a seed-spanning reconstruction:
    # e.g. a 3' extender can occupy an upstream placement and the cycle
    # guard then prevents recovering the witnessed 5' sequence. Keep
    # both hypotheses when neither contains the other, without letting
    # one long junction read veto a well-supported regional isoform.
    scopes = ("regional", "seed_spanning") if config.assemble else ("seed_spanning",)
    for scope in scopes:
        config.check_budget()
        if scope == "regional":
            index = store
        else:
            # A single unambiguous geometry with identical flanks can only
            # regenerate the observed read. A shared core alone is insufficient.
            obs, start = seed["observations"][0]
            end = start + len(core_sequence)
            if (config.assemble and start > 0 and end < len(obs.sequence)
                    and core_positions[0] is not None and core_positions[-1] is not None
                    and all(i == start and o.comparison_key == obs.comparison_key
                            for o, i in seed["observations"])
                    and len({o.identity for o in spanning}) == len(spanning)):
                placed = [p[:2] for p in obs.positions if p is not None]
                if len(set(placed)) == len(placed):
                    matches = list(state.containing_paths(obs.comparison_key))
                    if matches:
                        for existing in matches:
                            state.paths[existing][0].append(row)
                            state.paths[existing][1].update(o.key for o in spanning)
                            state.reconstruction_scopes[existing].add(scope)
                        continue
            mirrors = {o.key: m for o in spanning for m in store.built[o.identity]
                       if m.key[:-1] == o.key[:-1] and m.key != o.key}
            index = ObservationIndex(spanning + [mirrors[o.key] for o in spanning])
        scope_pruned = []
        for sequence, positions, voters, ends in extend_path_both_directions(
                core_sequence, core_positions, index, config.min_overlap, config.thresholds,
                max(1, config.max_paths - len(state.paths)), scope_pruned, state.notes,
                check_budget=config.budget.check if config.budget is not None else None):
            path = sequence, positions
            represented = list(state.containing_paths(path))
            if represented:
                for existing in represented:
                    state.paths[existing][0].append(row)
                    state.paths[existing][1].update(voters)
                    state.reconstruction_scopes[existing].add(scope)
                continue
            if path not in state.paths and len(state.paths) >= config.max_paths:
                state.notes.add("path_limit")
                break
            state.index_path(path)
            rows, contributors = state.paths.setdefault(path, ([], set()))
            rows.append(row)
            contributors.update(voters)
            state.reconstruction_scopes[path].add(scope)
            state.end_reasons[path].update(ends.items())
        # Both scopes can prune exactly the same alternative. These
        # are descriptions of decisions, not additional evidence.
        for branch in scope_pruned:
            if branch not in state.pruned:
                state.pruned.append(branch)


def _deferred_seeds(collected, config, state, relation, key, ids):
    """Materialize a single supported junction in priority order."""
    cap = (config.max_extension_segments if relation == "splice_ambiguous_event_junction"
           else collected.store.cap)
    if len(ids) > cap:
        state.notes.add("seed_segment_limit")
    chosen = sorted(ids)[:cap]
    observations = [o for identity in chosen for o in collected.store.build(identity)]
    if relation == "regional_retained_intron":
        return retained_intron_seeds(observations, key)
    return sv_path_seeds(observations, collected.event, collected.annotated, collected.anchored,
                         collected.competing, key=key)


def _seed_and_extend_paths(collected: _SvCollected, config: _SvConfig) -> _SeedSearchState:
    """Seed candidate paths from event/regional junctions and extend through overlaps."""
    store = collected.store
    # Limit repeated work on deep long-read windows. The shared budget
    # charges each read once, but each extension may revisit it many times.
    # Reserve one path's share for a ranked window. Never cap event seeds.
    regional_bases_left = None
    typical_length = 0
    if config.budget is not None and len(store.groups) > config.max_extension_segments:
        typical_length = median_low(
            max(r.query_length or 0 for r in group) for group in store.groups.values()
        )
        if typical_length > 1000:
            regional_bases_left = config.budget.max_query_bases
            store.cap = min(store.cap, max(
                config.min_alternative_fragments, 1,
                regional_bases_left // config.max_paths // typical_length,
            ))
    initial = [o for identity in sorted(collected.now) for o in store.build(identity)]
    first = sv_path_seeds(
        initial, collected.event, collected.annotated, collected.anchored, collected.competing,
        deferred=collected.lazy,
        exonic=collected.exonic if config.exon_anchored_clips else None,
        exon_clipped=store.exon_clipped,
    )
    queue = [(relation, key, ids)
             for relation in ("splice_ambiguous_event_junction", "regional_novel_junction", "regional_retained_intron")
             for key, ids in sorted(collected.lazy[relation].items(),
                                    key=lambda item: (-len({i[:2] for i in item[1]}), repr(item[0])))
             if len({i[:2] for i in ids}) >= config.min_alternative_fragments]
    if config.budget is not None and not collected.event.is_single_breakend:
        # A frequent distant splice can spend every path slot before a
        # supported skip beside both breakpoints is even built. Preserve
        # support order within each tier, without reclassifying any join.
        def near_splice(row):
            relation, (left, right), _ = row
            if relation != "splice_ambiguous_event_junction":
                return False
            for a, b in ((left, right), (reverse_position(right), reverse_position(left))):
                _, offsets = collected.event.relation(a, b, 0, kind="N")
                if offsets and collected.event.near_breakpoint(*offsets, 0):
                    return True
            return False

        queue.sort(key=near_splice, reverse=True)
    state = _SeedSearchState(notes=set(collected.acquisition["limitations"]))
    strongest, seen = {}, set()
    if not config.include_regional_candidates:
        state.seed_rows.extend(dict(relation=relation, left=list(left), right=list(right),
                                    fragments=len({i[:2] for i in ids}), unexplored=True, paths=[],
                                    reason="regional_candidate_search_disabled")
                               for relation, (left, right), ids in queue
                               if relation in ("regional_novel_junction", "regional_retained_intron"))
        queue = [row for row in queue if row[0] not in ("regional_novel_junction", "regional_retained_intron")]
    if not config.references:
        state.notes.add("reference_models_unavailable")
    if collected.mapq_255_excluded:
        state.notes.add("mapq_255_excluded_from_inclusion")

    def batches():
        """(seeds, gated): event seeds first; other joins are built only if reached."""
        remaining = regional_bases_left
        yield first, False
        for k, (relation, key, ids) in enumerate(queue):
            config.check_budget()
            if len(state.paths) >= config.max_paths:
                state.notes.add("path_limit")
                for rel, join, seg_ids in queue[k:]:
                    row = dict(relation=rel, left=list(join[0]), right=list(join[1]),
                               fragments=len({i[:2] for i in seg_ids}), unexplored=True, paths=[])
                    state.seed_rows.append(row)
                    if (config.dense_support and config.assemble and rel != "regional_retained_intron"
                            and len(state.pending) < config.max_paths):
                        state.pending.append((row, join, seg_ids))
                return
            if remaining is not None and relation in ("regional_novel_junction", "regional_retained_intron"):
                remaining -= min(len(ids), store.cap) * typical_length
                if remaining < 0:
                    state.notes.add("regional_seed_base_limit")
                    state.seed_rows.append(dict(
                        relation=relation, left=list(key[0]), right=list(key[1]),
                        fragments=len({i[:2] for i in ids}), unexplored=True, paths=[],
                        reason="regional_seed_base_limit",
                    ))
                    continue
            yield _deferred_seeds(collected, config, state, relation, key, ids), True

    thresholds = config.thresholds
    for batch, gated in batches():
        for (core_sequence, core_positions), seed in batch:
            config.check_budget()
            core = (core_sequence, core_positions)
            if core in seen:
                continue
            seen.add(core)
            fragments = len(seed["fragments"])
            is_retained_intron = seed["relation"] == "regional_retained_intron"
            if is_retained_intron:
                left_pos = core_positions[MIN_RETAINED_INTRON_OVERHANG - 1]
                right_pos = core_positions[MIN_RETAINED_INTRON_OVERHANG]
                unplaced_bases = ""
            else:
                left_pos = core_positions[0]
                right_pos = core_positions[-1]
                unplaced_bases = core_sequence[1:-1]
            row = dict(relation=seed["relation"], kinds=sorted(seed["kinds"]),
                       left=list(left_pos) if left_pos else None,
                       right=list(right_pos) if right_pos else None,
                       unplaced_bases=unplaced_bases, fragments=fragments,
                       reads=len({o.identity for o, _ in seed["observations"]}), paths=[])
            if seed["relation"] == "exon_anchored_clip_partner_unplaced":
                row["core_sequence"] = core_sequence
            state.seed_rows.append(row)
            # Joins at or across the event may rest on one fragment; ordinary
            # splices and regional joins need support.
            if gated and fragments < config.min_alternative_fragments:
                row["below_min_fragments"] = True
                continue
            # Seeds come strongest first. A base variant of a seeded junction is
            # pruned like a weak extension branch (only against a supported
            # best). Another placement of the nominated adjacency (a different
            # junction-base assignment or noisy near-miss) is the same event:
            # it seeds only if it is itself supported.
            variant = "adjacency" if seed["near_breakpoint"] else core_positions
            if variant in strongest:
                best, best_positions = strongest[variant]
                strong = supported_alternatives({("", None): best, ("", "this"): fragments}, *thresholds)
                if ("", "this") not in strong and (("", None) in strong or core_positions != best_positions):
                    row["minor_variant_of_seeded_junction"] = True
                    continue
            strongest.setdefault(variant, (fragments, core_positions))
            if any(state.containing_paths(core)):
                row["represented_by_earlier_path"] = True
                continue
            if len(state.paths) >= config.max_paths:
                state.notes.add("path_limit")
                row["unexplored"] = True
                continue
            _extend_seed_paths(core, seed, row, store=store, config=config, state=state)
    if store.limited:
        state.notes.add("extension_segment_limit")
    if store.cap < config.max_extension_segments and (
        store.limited or "seed_segment_limit" in state.notes
    ):
        state.notes.add("long_read_segment_limit")
    return state


def _cover_pending_junctions(collected, state, config, results, max_read_length):
    """Trade surplus dense assemblies for distinct, naturally ended splice paths."""
    ordinary = ("splice_ambiguous_event_junction", "regional_novel_junction")
    # Keep every nominated path, the first assembly of each seed, every
    # potential full-read witness, annotated translation and exploratory ORF.
    slots = [
        path for (path, (rows, _)), result in zip(state.paths.items(), results, strict=True)
        if result["event_linkage"]["status"] in ordinary and len(path[0]) > max_read_length
        and not result["translations"] and not result["exploratory_orfs"]["candidates"]
        and all(r["relation"] in ordinary and r["paths"][0] != result["path_id"] for r in rows)
    ]
    if not slots:
        return False
    spanning = replace(config, assemble=False)
    changed = False
    for row, key, ids in state.pending:
        if not slots:
            break
        batch = _deferred_seeds(collected, config, state, row["relation"], key, ids)
        if not batch:
            continue
        core, seed = batch[0]
        if len(seed["fragments"]) < config.min_alternative_fragments:
            continue
        if any(state.containing_paths(core)):
            continue
        # Do not give the assembler a one-path cap. That can stop a path
        # at a two-base fork and make it look fully witnessed.
        one = _SeedSearchState()
        _extend_seed_paths(core, seed, row, store=collected.store, config=spanning, state=one)
        path = next((p for p in one.paths
                     if all(reason == "observations_end" for _, reason in one.end_reasons[p])), None)
        if path is None:
            continue
        removed = slots.pop()
        state.remove_path(removed)
        row.pop("unexplored")
        row.update(left=list(core[1][0]), right=list(core[1][-1]), unplaced_bases=core[0][1:-1],
                   kinds=sorted(seed["kinds"]), fragments=len(seed["fragments"]),
                   reads=len({o.identity for o, _ in seed["observations"]}))
        state.index_path(path)
        state.paths[path] = one.paths[path]
        state.reconstruction_scopes[path] = one.reconstruction_scopes[path]
        state.end_reasons[path] = one.end_reasons[path]
        state.notes.update(one.notes)
        changed = True
    if changed:
        state.notes.add("regional_alternatives_limited")
        for row in state.seed_rows:
            row["paths"].clear()
    return changed


def _build_sv_path_results(
        collected: _SvCollected,
        state: _SeedSearchState,
        config: _SvConfig,
) -> _SvPathResults:
    """Score paths in discovery order and gather cited original reads."""
    store = collected.store
    event = collected.event
    inclusion_thresholds = config.inclusion_thresholds
    adjacency = [entry for (left, right), entries in store.joins.items() for entry in entries
                 if event.relation(left, right, entry[2] - entry[1] - 1, kind=entry[3])[0] == "breakpoint_junction"]
    clip_support = defaultdict(list)
    for o in store.observations.values():
        for i, j, assignment in event.clips(o.positions, len(o.sequence)):
            clip_support["donor" if assignment[0] == 0 else "acceptor"].append((o, i, j, "clip"))
    refs_key = config.references
    peptide_cache = (
        config.budget.peptide_report_cache.setdefault(refs_key, {})
        if config.budget is not None
        else {}
    )

    @cache
    def normal_panel():
        if config.budget is not None:
            cached_panel = config.budget.frame_panel_cache.get(refs_key)
            if cached_panel is None:
                cached_panel = reference_panel(collected.models)
                config.budget.frame_panel_cache[refs_key] = cached_panel
            return cached_panel
        return reference_panel(collected.models)

    @cache
    def inclusion_splices():
        if collected.inclusion_splices is None:
            collected.inclusion_splices, _ = _collect_inclusion_splices(store, config)
        return collected.inclusion_splices

    results, used, junction_cache, witness_groups = [], {}, {}, {}
    for (sequence, positions), (rows, voters) in state.paths.items():
        config.check_budget()
        result, evidence = build_sv_path_result(
            sequence, positions, voters, store, event, collected.annotated, adjacency, clip_support,
            lambda *path: sv_frame_evidence(
                *path, collected.models, config.min_anchor_bases,
                set(), config.peptide_lengths, normal_panel=normal_panel,
                allow_retained_introns=bool(collected.splice_donors),
                peptide_cache=peptide_cache,
            ),
            lambda *path: exploratory_orfs(
                *path, config.references, store.cell_umi.support,
                config.min_orf_amino_acids, config.max_orf_candidates,
                lineage=store.lineage.support, competing_splices=inclusion_splices,
                inclusion_thresholds=inclusion_thresholds,
                witness_groups=witness_groups,
                check_budget=config.budget.check if config.budget is not None else None,
            ),
            junction_cache=junction_cache,
            splice_donors=collected.splice_donors,
            deletion=config.event_provenance.get("sv_type") == "DEL",
        )
        windows = sv_junction_windows(result, positions, collected.annotated, config.min_anchor_bases,
                                      scope="built_direct_observations")
        links = list(splice_overlaps(sequence, positions, windows, collected.models, store.joins, config.min_overlap))
        if links:
            result["sequence_evidence"]["splice_overlaps"] = links
            for link in links:
                for key in (link["splice_observation"], link["junction_observation"]):
                    evidence[key] = store.observations[key]
        if not config.dense_support:
            for junction in result["junctions"]:
                support = windows.get(tuple(junction["query_interval"]))
                if support:
                    config.check_budget()
                    count_sv_junction_windows(sequence, positions, support,
                                              [evidence[key] for key in junction["direct_observations"]])
                    junction["path_support"] = support
        results.append(result)
        result["reconstruction_scopes"] = sorted(state.reconstruction_scopes[sequence, positions])
        # One path can be reached from several seeds or scopes, so an end can
        # have more than one reason; a natural end is not a truncation.
        result["end_reasons"] = {end: sorted(r for e, r in state.end_reasons[sequence, positions] if e == end)
                                 for end in ("5prime", "3prime")}
        for row in rows:
            if result["path_id"] not in row["paths"]:
                row["paths"].append(result["path_id"])
        used.update(evidence)
    record_ids = {rid for o in used.values() for rid in o.records}
    cited_reads = {rid: r for identity in {o.identity for o in used.values()}
                   for r in store.groups[identity] if (rid := store.record_id(r)) in record_ids}
    return _SvPathResults(results=results, used=used, cited_reads=cited_reads)


def _build_sv_result(
        config: _SvConfig,
        collected: _SvCollected,
        state: _SeedSearchState,
        path_results: _SvPathResults,
) -> dict[str, Any]:
    """Assemble the serialized ``isovar.sv_rna_candidates.v5`` result dictionary."""
    store = collected.store
    results = path_results.results
    rank = {status: i for i, status in enumerate(LINKAGE_STATUSES)}
    results.sort(key=lambda r: (rank.get(r["event_linkage"]["status"], len(rank)),
                                -max([j["direct_support"]["fragments"] for j in r["junctions"]], default=0),
                                r["sequence"], r["path_id"]))
    best = next((s for s in LINKAGE_STATUSES if s in {r["event_linkage"]["status"] for r in results}), None)
    return dict(
        schema="isovar.sv_rna_candidates.v5",
        status=("event_linked_candidates" if best in EVENT_LINKED_RELATIONS
                else "splice_ambiguous_candidates" if best == "splice_ambiguous_event_junction"
                else "regional_candidates_only" if results else "no_candidate_paths"),
        event_id=config.event_id, reference_name=config.reference_name,
        sample_id=config.sample_id, source=config.source,
        alignment_metadata=dict(read_groups=collected.header.get("RG", []),
                                programs=collected.header.get("PG", [])),
        read_lineage=dict(scope="eligible_records_within_input_read_group", reads=store.lineage.evidence()),
        cell_umi_evidence=store.cell_umi.evidence(),
        event_provenance=config.event_provenance,
        donor=asdict(config.donor) if config.donor is not None else None,
        acceptor=asdict(config.acceptor) if config.acceptor is not None else None,
        reference_models=[dict(transcript_id=r.transcript_id, annotation=r.annotation, contig=r.contig,
                               strand=r.strand, sequence_sha256=sha256(r.sequence.encode()).hexdigest())
                          for r in config.references],
        acquisition=collected.acquisition, limitations=sorted(state.notes),
        parameters={
            **config.parameters_dict(),
            **({"effective_max_extension_segments": store.cap}
               if store.cap < config.max_extension_segments else {}),
        },
        seeds=state.seed_rows,
        competing_annotated_junctions=[dict(left=list(left), right=list(right), fragments=len(fragments))
                                       for (left, right), fragments in sorted(collected.competing.items())],
        pruned_branches=state.pruned, paths=results,
        observations={key: dict(identity=list(o.identity), records=list(o.records), reverse_complement=o.reverse_complement,
                                original_query_interval=list(o.query_interval),
                                missing_qualities=o.missing_qualities, secondary=o.secondary)
                      for key, o in sorted(path_results.used.items())},
        observation_counts=dict(eligible_reads=len(store.groups), built_reads=len(store.built)),
        excluded_records=dict(store.excluded), read_path_notes=dict(store.reasons),
        record_evidence={rid: record_evidence(read) for rid, read in sorted(path_results.cited_reads.items())},
        original_records={rid: read.to_string() for rid, read in sorted(path_results.cited_reads.items())})


def reconstruct_sv_rna(bam, *, event_id, reference_name, donor, acceptor, regions, references,
                       sample_id, source, event_provenance, read_collector=None,
                       min_anchor_bases=SV_MIN_ANCHOR_BASES, min_overlap=SV_MIN_OVERLAP,
                       min_alternative_fragments=SV_MIN_ALTERNATIVE_FRAGMENTS,
                       min_alternative_fraction=SV_MIN_ALTERNATIVE_FRACTION,
                       min_local_variant_fraction=SV_MIN_LOCAL_VARIANT_FRACTION, max_records=SV_MAX_RECORDS,
                       max_queries=SV_MAX_QUERIES, max_paths=SV_MAX_PATHS,
                       max_extension_segments=SV_MAX_EXTENSION_SEGMENTS, assemble=SV_ASSEMBLE,
                       include_regional_candidates=True, include_retained_introns=True,
                       exon_anchored_clips=False,
                       breakpoint_window=SV_BREAKPOINT_WINDOW, max_breakpoint_shift=SV_MAX_BREAKPOINT_SHIFT,
                       annotated_junction_tolerance=SV_ANNOTATED_JUNCTION_TOLERANCE,
                       peptide_lengths=FUSION_PEPTIDE_LENGTHS,
                       min_orf_amino_acids=SV_MIN_ORF_AMINO_ACIDS, max_orf_candidates=SV_MAX_ORF_CANDIDATES,
                       inclusion_min_splice_anchor_bases=SV_INCLUSION_MIN_SPLICE_ANCHOR_BASES,
                       inclusion_min_base_quality=SV_INCLUSION_MIN_BASE_QUALITY,
                       inclusion_min_mapping_quality=SV_INCLUSION_MIN_MAPPING_QUALITY,
                       inclusion_mapq_255_is_unique=SV_INCLUSION_MAPQ_255_IS_UNIQUE,
                       dense_support=False, scratch_dir=None, max_evidence_groups=None,
                       library_index: "RnaLibraryIndex | None" = None, read_filter_identity: str | None = None,
                       budget: SVSearchBudget | None = None):
    """Reconstruct RNA paths for one nominated, oriented DNA adjacency.

    Paths start at unannotated RNA junctions (and, when soft-clipped bases are
    used, unaligned sequence at a breakpoint) and extend through exact overlaps
    anchored by shared placements. With ``assemble=False`` only observations
    containing the seed junction contribute, so every base is observed in a
    read which also spans that junction. Frames are transferred from exact,
    collinear annotated CDS anchors into downstream observed sequence.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed alignments from one sample/library source. Missing QUAL is kept.
    donor, acceptor : FusionBreakpoint
        Nominated oriented adjacency, retained-partner boundaries as in
        ``FusionTranscript``. It need not be an RNA junction.
    regions : iterable of (str, int, int)
        Additional genomic search intervals. Annotated exons and
        ``breakpoint_window`` bases around each breakpoint are always searched.
    references : iterable of FusionReference
        All candidate transcript models. Peptide novelty is relative to them.
        An explicitly empty iterable permits intergenic exploratory ORFs;
        annotated splice, start and frame assessment is then unavailable and
        reported in ``limitations``. No reference sequence is substituted.
    sample_id, source : str
        Sample and alignment-source identity.
    event_provenance : dict
        A known ``sv_type="DEL"`` marks forward joins supported only by
        CIGAR N as splice-ambiguous, even outside annotated splice sites.
        Caller-supplied DNA event evidence, retained verbatim.
    read_collector : ReadCollector, optional
        Read filters, soft-clip use and read-end handling.
    min_anchor_bases : int
        Exact collinear transcript match required to transfer a frame.
    min_overlap : int
        Overlap required to extend a path with another observation.
    min_alternative_fragments : int
        Fragments needed for an unattributed junction to seed a path, and for
        an extension branch to outweigh (and prune) a weaker alternative.
    min_alternative_fraction : float
        An alternative extension branch, or a sequence variant of an already
        seeded junction, is also pruned when its fragments are below this
        fraction of the best-supported alternative. Pruning is reported.
    min_local_variant_fraction : float
        A base or small-indel alternative (placed within 20 bases of the best,
        or a variant of a seeded junction's bases) also needs this fraction of
        the best's support, so systematic long-read errors do not fork paths.
    max_records, max_queries, max_paths : int
        Resource limits; reaching one is reported in ``limitations``.
    max_evidence_groups : int or None
        Optional dense-discovery limit on distinct exact structural/allelic
        groups. The independent ``max_records`` budget still applies; all
        eligible original records remain available to the support recount.
    max_extension_segments : int
        Segments built to extend one path end; those reaching furthest are
        used. Reaching it is reported as ``extension_segment_limit``.
        For budgeted windows deeper than this limit with median read length
        above 1 kb, a path's share of query bases can reduce it further
        (``long_read_segment_limit``).
    assemble : bool
        Extend through overlapping observations which do not span the seed.
        Also retain seed-spanning reconstructions not contained in a regional
        assembly, subject to the same path limit.
    include_regional_candidates : bool
        Also seed paths at novel regional junctions unrelated to the nominated
        event (default True). False still collects regional context, extends
        event paths through overlaps and assesses competing ordinary splices;
        skipped regional seeds remain explicit in the result.
    exon_anchored_clips : bool
        Also seed paths from terminal soft clips on versioned reference exons
        and extend them through exact sequence-only overlaps. Requires supplied
        reference models and ``soft_clips`` of ``"auto"`` or ``"raw"``. This exploratory mode
        can find mature junctions away from DNA breakpoints; a bridge alone
        does not establish event causation or a resolved isoform.
    breakpoint_window : int
        Bases searched to either side of each nominated breakpoint.
    max_breakpoint_shift : int
        Junction bases an aligner may place past a breakpoint (homology, not
        verified against a genome) while the join still counts as the
        breakpoint junction.
    annotated_junction_tolerance : int
        Unannotated joins within this many bases of an annotated junction are
        treated as alignment wobble and seed no ordinary-splicing or regional
        path (joins at the nominated adjacency are always used).
    peptide_lengths : iterable of int
    min_orf_amino_acids, max_orf_candidates : int
        Minimum length and per-path cap for separate exploratory ATG ORFs.
        Candidates are ordered by start offset; truncation is explicit.
    inclusion_min_splice_anchor_bases, inclusion_min_base_quality, inclusion_min_mapping_quality : int
        Gates for linking an intronic ORF start to an observed splice
        (priority 3); the MAPQ gate also selects the competing splices used
        for intron retention. See ``annotate_orf_inclusion``.
    inclusion_mapq_255_is_unique : bool
        Treat MAPQ 255 as a unique alignment, as STAR writes it (the default),
        in those gates. False treats it as unavailable, per the SAM
        specification; excluded 255 records are then reported as
        ``mapq_255_excluded_from_inclusion``.
    dense_support : bool
        False (default) searches a bounded set of regional reads. True uses
        temporary disk space to search large inputs: automatically group reads
        by full sequence and alignment, share repeated calculations within
        max_records, then count candidate support across all eligible original
        reads. Exon-anchored clip seeds, when enabled, are recounted separately
        from direct junctions. Grouping needs no separate tuning. Discovery and intron-competition
        limits remain explicit. An optional evidence-group cap can further
        bound the set of exact structural/allelic hypotheses searched.
    scratch_dir : str or pathlib.Path, optional
        Optional location for temporary files when dense_support is True.
        None uses the system temporary directory. Set an existing directory on
        another disk when more space is needed; this does not change results.
        A temporary original-record index is built here unless ``library_index``
        is supplied. Discovery work remains private to the current event view.
    budget : SVSearchBudget, optional
        Shared scan, group, query-base and elapsed time limits for integrated
        breakpoint-window discovery. Raises SVBudgetExceeded when exhausted.
        Standalone regional and dense audits use their own search bounds.
    library_index : RnaLibraryIndex, optional
        Open context from ``prepare_rna_library(...).open()`` for this same BAM
        and read eligibility policy. Reuse it across dense event views to avoid
        repeated whole-library preparation. Only complete original templates are
        acquired; exact CIGAR/sequence evidence is still checked for each event.
        Requires ``dense_support=True``. The caller owns its lifetime.
    read_filter_identity : str, optional
        Version/provenance of custom original-record eligibility, matching the
        reusable index. Includes custom predicates and overridden collector
        eligibility methods; update it when behavior or closed-over data changes.

    Returns
    -------
    dict
        JSON-serializable exploratory candidates with independent sequence,
        frame and event-linkage evidence, original records and limitations.
        When present, sequence_evidence["splice_overlaps"] gives two-fragment
        examples from discovery, separate from single-observation counts.
        This is not the validated supplied-fusion result consumed by Vaxrank.
    """
    if read_collector is not None and read_collector.read_end_profile == "auto":
        read_collector = read_collector.resolve_for_alignment(bam)
    config = _validate_sv_rna_inputs(_SvConfig(
        event_id=event_id, reference_name=reference_name, donor=donor, acceptor=acceptor,
        regions=regions, references=references, sample_id=sample_id, source=source,
        event_provenance=event_provenance, read_collector=read_collector,
        min_anchor_bases=min_anchor_bases, min_overlap=min_overlap,
        min_alternative_fragments=min_alternative_fragments,
        min_alternative_fraction=min_alternative_fraction,
        min_local_variant_fraction=min_local_variant_fraction,
        max_records=max_records, max_queries=max_queries, max_paths=max_paths,
        max_extension_segments=max_extension_segments, assemble=assemble,
        include_regional_candidates=include_regional_candidates,
        include_retained_introns=include_retained_introns,
        exon_anchored_clips=exon_anchored_clips,
        breakpoint_window=breakpoint_window,
        max_breakpoint_shift=max_breakpoint_shift,
        annotated_junction_tolerance=annotated_junction_tolerance,
        peptide_lengths=peptide_lengths,
        min_orf_amino_acids=min_orf_amino_acids,
        max_orf_candidates=max_orf_candidates,
        inclusion_min_splice_anchor_bases=inclusion_min_splice_anchor_bases,
        inclusion_min_base_quality=inclusion_min_base_quality,
        inclusion_min_mapping_quality=inclusion_min_mapping_quality,
        inclusion_mapq_255_is_unique=inclusion_mapq_255_is_unique,
        dense_support=dense_support, scratch_dir=scratch_dir,
        max_evidence_groups=max_evidence_groups,
        library_index=library_index, read_filter_identity=read_filter_identity,
        budget=budget,
    ))
    if config.dense_support:
        from .sv_rna_dense import reconstruct_dense_sv_rna

        return reconstruct_dense_sv_rna(bam, config)
    return discover_sv_rna(bam, config)


def discover_sv_rna(bam, config, *, max_read_length=None):
    """Discover paths on an indexed library or its dense representatives."""

    config.check_budget()
    collected = _collect_sv_observations(bam, config)
    state = _seed_and_extend_paths(collected, config)
    path_results = _build_sv_path_results(collected, state, config)
    if (max_read_length and state.pending
            and _cover_pending_junctions(collected, state, config, path_results.results, max_read_length)):
        # Additional segments are now visible to all paths. Refresh witnesses
        # and citations before dense support recounts the original library.
        path_results = _build_sv_path_results(collected, state, config)
    result = _build_sv_result(config, collected, state, path_results)
    config.check_budget()
    return result


SV_RNA_INPUT_KEYS = frozenset((
    "event_id", "reference_name", "sample_id", "donor", "acceptor", "regions", "references", "event_provenance"))


def sv_rna_input_from_dict(data):
    """Decode the explicit JSON input used by ``isovar sv-rna``.

    Returns keyword arguments for ``reconstruct_sv_rna`` (other than the BAM,
    source and evidence parameters). Raises ValueError for a missing key or
    an unexpected field, at any level.
    """
    unknown = set(data) - SV_RNA_INPUT_KEYS
    if unknown:
        raise ValueError("Unexpected SV RNA input keys: %s" % ", ".join(sorted(unknown)))
    try:
        return _sv_rna_input_from_dict(data)
    except KeyError as error:
        raise ValueError("SV RNA input is missing %s" % error) from error
    except TypeError as error:
        raise ValueError("Invalid SV RNA input: %s" % error) from error


def _sv_rna_input_from_dict(data):
    return dict(
        event_id=data["event_id"], reference_name=data["reference_name"], sample_id=data["sample_id"],
        donor=FusionBreakpoint(**data["donor"]), acceptor=FusionBreakpoint(**data["acceptor"]),
        regions=[tuple(region) for region in data.get("regions", [])],
        references=[FusionReference(**r) for r in data["references"]],
        event_provenance=data["event_provenance"])

# Stable public entry points; shared implementations have category-neutral homes.
