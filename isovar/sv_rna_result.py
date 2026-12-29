"""Assemble SV result evidence from shared observed RNA paths."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict
from hashlib import sha256

from .dna import reverse_complement_dna
from .fusion import FusionBlock
from .rna_path_geometry import (
    PathSpans,
    next_position,
    path_breaks,
    path_insertion_breaks,
    position_runs,
    reverse_position,
)
from .sv_rna_event import MIN_RETAINED_INTRON_OVERHANG, is_forward_splice
from .sv_rna_relations import LINKAGE_STATUSES


def _junction_summary(direct, segments, kinds, left, right, store):
    """Candidate-independent junction evidence, shared after discovery is frozen."""
    evidence = {o.key: o for o, *_ in direct}
    unbuilt = segments - {o.identity for o in evidence.values()}
    junction_sequences = Counter(o.sequence[a + 1:b] for o, a, b, _ in direct)
    if unbuilt:
        kinds |= store.gap_kinds.get((left, right), set()) | store.gap_kinds.get((reverse_position(right), reverse_position(left)), set())
        junction_sequences.update(inserted for identity, inserted in store.gaps.get((left, right), {}).items()
                                  if identity in unbuilt)
        junction_sequences.update(reverse_complement_dna(inserted) for identity, inserted in
                                  store.gaps.get((reverse_position(right), reverse_position(left)), {}).items() if identity in unbuilt)
    equivalent = {}
    for o in evidence.values():
        equivalent.setdefault(o.comparison_key, o)
    return dict(evidence=evidence, spanning=list(equivalent.values()), kinds=sorted(kinds),
                direct_support=store.cell_umi.support(segments),
                direct_read_lineage=store.lineage.support(segments),
                direct_observations=sorted(evidence),
                direct_junction_sequences=[list(item) for item in sorted(
                    junction_sequences.items(), key=lambda item: (-item[1], item[0]))])


def build_sv_path_result(sequence, positions, voters, store, event, annotated, adjacency, clip_support, frame_evidence,
                 orf_evidence, junction_cache=None, linked_intervals=None, splice_donors=None, deletion=False):
    """Serialize one path with junction, sequence and frame evidence.

    Parameters
    ----------
    sequence : str
        Observed RNA bases in path orientation.
    positions : sequence of Position or None
        One placement per observed query base; unknown placements remain None.
    voters : iterable[str]
        Original observation keys contributing to this discovery path.
    store : SvObservationStore
        Original observations, labels, lineage and join lookup.
    event : OrientedAdjacency
        Nominated adjacency policy.
    annotated : set of tuple
        Known reference joins.
    adjacency : sequence
        Direct original observations of the nominated junction.
    clip_support : mapping
        Original clipped observations by retained partner.
    frame_evidence, orf_evidence : callable
        Frame and ORF adapters consuming observed path evidence.
    junction_cache : dict, optional
        Candidate-independent summaries for one frozen observation scope.
    deletion : bool
        Whether the nominated allele is a deletion.
    linked_intervals : dict, optional
        Streamed half-open co-observed path intervals for those summaries.

    Returns
    -------
    tuple[dict, dict]
        Native path result and the original observations it cites.

    Notes
    -----
    Direct support for a junction is every segment whose own observed path
    makes that join, whatever its other bases (so noisy long reads count).
    All assignments of the nominated adjacency's junction bases support its
    breakpoint junction. Counts include single records not yet built, whose
    CIGAR makes the join; built observations are cited individually.
    Returns the result and the observations it cites.
    """
    junction_cache = {} if junction_cache is None else junction_cache
    span = PathSpans(sequence, positions)
    rows = []
    breaks = [(i, j, None) for i, j in path_breaks(positions)]
    if event.is_insertion:
        ins_breaks = [(i, j, "I") for i, j in path_insertion_breaks(positions)]
        if ins_breaks:
            breaks.extend(ins_breaks)
            breaks.sort()
    for i, j, break_kind in breaks:
        left, right = positions[i], positions[j]
        relation, assignment = event.relation(left, right, j - i - 1, kind=break_kind)
        if break_kind == "I" and relation is None:
            continue
        is_annotated = j == i + 1 and (left, right) in annotated
        if relation is None and is_annotated:
            continue  # Ordinary annotated splicing.
        key = (left, right, relation)
        if key not in junction_cache:
            if relation == "breakpoint_junction":
                direct, segments = adjacency, {o.identity for o, *_ in adjacency}
            else:
                direct, segments = store.join_support(left, right)
            kinds = {kind for *_, kind in direct}
            if segments - {o.identity for o, *_ in direct}:
                kinds |= store.gap_kinds.get((left, right), set()) | store.gap_kinds.get((reverse_position(right), reverse_position(left)), set())
            junction_cache[key] = _junction_summary(direct, segments, kinds, left, right, store)
        summary = junction_cache[key]
        # Apply the same policy to bounded discovery and streamed support.
        # CIGAR deletions are reported only as placements of the adjacency.
        # An assembled join without direct witnesses has unknown kind; absence
        # of a crossing read does not make the join a CIGAR deletion.
        kinds = set(summary['kinds'])
        if (not kinds and relation is None) or (
                kinds == {"D"} and not event.relation(left, right, j - i - 1, kind="D")[0]):
            continue
        # A forward CIGAR N can reproduce the exact deletion coordinates
        # by splicing alone. Classify after pooling the direct witnesses so
        # a D or split alignment at the same join remains informative.
        if (deletion and relation == "breakpoint_junction" and kinds == {"N"}
                and j == i + 1 and is_forward_splice(left, right)):
            relation = "splice_ambiguous_event_junction"
        rows.append((i, j, relation or "regional_novel_junction", assignment, is_annotated, summary))
    for i, j, assignment in event.clips(positions, len(sequence)):
        side = "donor" if assignment[0] == 0 else "acceptor"
        key = ('clip', side)
        if key not in junction_cache:
            direct = clip_support[side]
            junction_cache[key] = _junction_summary(
                direct, {o.identity for o, *_ in direct}, {"clip"}, None, None, store)
        rows.append((i, j, "breakpoint_clip_partner_unplaced", assignment, False, junction_cache[key]))
    if splice_donors:
        n_pos = len(positions)
        for i in range(MIN_RETAINED_INTRON_OVERHANG - 1, n_pos - MIN_RETAINED_INTRON_OVERHANG):
            pair = (positions[i], positions[i + 1])
            if pair not in splice_donors:
                continue
            segments = set(store.retained_introns.get(pair, ()))
            if not segments:
                continue
            # Require contiguous genomic progression across both exon and intron
            # overhangs so 1-3 bp junction-homology placements past an exon end
            # are never misclassified as retained introns.
            win = positions[i - MIN_RETAINED_INTRON_OVERHANG + 1 : i + 1 + MIN_RETAINED_INTRON_OVERHANG]
            if any(p is None for p in win) or any(
                win[k + 1] != next_position(win[k]) for k in range(len(win) - 1)
            ):
                continue
            key = ("retained_intron", pair[0], pair[1])
            if key not in junction_cache:
                for identity in sorted(segments & store.deferred):
                    store.build(identity)
                direct = []
                for identity in sorted(segments):
                    for obs in store.built.get(identity, ()):
                        obs_pos = obs.positions
                        for k in range(len(obs_pos) - 1):
                            if obs_pos[k] == pair[0] and obs_pos[k + 1] == pair[1]:
                                direct.append((obs, k, k + 1, "retained_intron"))
                                break
                junction_cache[key] = _junction_summary(
                    direct, segments, {"retained_intron"}, pair[0], pair[1], store
                )
            rows.append((i, i + 1, "regional_retained_intron", None, False, junction_cache[key]))
    junctions, evidence = [], {}
    for i, j, relation, assignment, is_annotated, summary in sorted(rows, key=lambda row: row[:2]):
        evidence.update(summary['evidence'])
        # Bases co-observed with the join in single reads; annotated splices are context only.
        spans = ([] if is_annotated else linked_intervals.get(id(summary), []) if linked_intervals is not None
                 else [q for q in (span(o) for o in summary['spanning']) if q])
        clip = relation == "breakpoint_clip_partner_unplaced"
        junctions.append(dict(
            # Half-open: the unplaced bases between the partners (empty for a direct join).
            query_interval=[i + 1, j], left=positions[i] and list(positions[i]),
            right=positions[j] and list(positions[j]), unplaced_bases=sequence[i + 1:j],
            forward_splice_geometry=bool(positions[i] and positions[j] and is_forward_splice(positions[i], positions[j])),
            kinds=summary['kinds'], annotated=is_annotated, relation=relation, breakpoint_assignment=assignment,
            direct_support=summary['direct_support'],
            direct_read_lineage=summary['direct_read_lineage'],
            direct_observations=summary['direct_observations'],
            direct_junction_sequences=None if clip else summary['direct_junction_sequences'],
            linked_interval=[min(min(q) for q in spans), max(max(q) for q in spans)] if spans else None))
    departures = {q: j["relation"] for j in junctions if not j["annotated"]
                  for q in range(j["query_interval"][0],
                                 len(sequence) if j["right"] is None else j["query_interval"][1] + 1)}
    frame = frame_evidence(sequence, positions, departures)
    relations = {j["relation"] for j in junctions if not j["annotated"]}
    status = next((s for s in LINKAGE_STATUSES if s in relations), "no_novel_junction")
    voting = [store.observations[key] for key in sorted(voters)]
    evidence.update((o.key, o) for o in voting)
    segments = {o.identity for o in voting}
    return dict(
        path_id=sha256(repr((sequence, positions)).encode()).hexdigest()[:24],
        sequence=sequence,
        blocks=[asdict(FusionBlock(a, b, contig, low, high, strand)) for a, b, contig, low, high, strand in position_runs(positions)],
        unplaced_intervals=_intervals(q for q, p in enumerate(positions) if p is None),
        junctions=junctions,
        event_linkage=dict(status=status, junctions=[k for k, j in enumerate(junctions)
                                                     if j["relation"] == status and not j["annotated"]],
                           somatic_causation_proven=False),
        sequence_evidence=dict(
            voting_support=store.cell_umi.support(segments),
            voting_observations=sorted(voters),
            missing_quality_reads=len({o.identity for o in voting if o.missing_qualities}),
            secondary_reads=len({o.identity for o in voting if o.secondary}),
            assembly_phase="hypothesis_not_proven_long_range_phase"),
        exploratory_orfs=orf_evidence(sequence, positions, junctions, evidence),
        **frame), evidence


def _intervals(indices):
    result = []
    for q in indices:
        if result and result[-1][1] == q:
            result[-1][1] = q + 1
        else:
            result.append([q, q + 1])
    return result


def sv_path_rows(result, *, junctions_only=False):
    """Summarize every retained SV RNA path for a source-separated table.

    Parameters
    ----------
    result : dict
        Output of reconstruct_sv_rna for one oriented adjacency.
    junctions_only : bool, default False
        Emit only junction rows, skipping sequence, translation and status
        rows. Used for portable RNA candidate sets.

    Returns
    -------
    list of dict
        One sequence row per path, followed by its junctions and annotated
        translation candidates. The path ID joins these records without
        repeating the full RNA per junction or assigning every protein to
        every junction. Empty searches retain one status row by default
        and return an empty list with ``junctions_only=True``.
    """
    base = dict(row_type="status", event_id=result["event_id"], status=result.get("status", ""),
                limitations=";".join(result.get("limitations", ())), path_number="", path_id="",
                event_linkage="", frame_status="", sequence="", blocks="", relation="",
                query_start="", query_end="", unplaced_bases="", direct_fragments="",
                support_scope="", anchor_bases="", upstream_splice="", downstream_splice="",
                transcript_ids="", amino_acids="", ends_with_stop_codon="", departure_relations="")
    for name in ("junction", "upstream", "downstream", "both"):
        base[name + "_fragments"] = ""
        base[name + "_unassessed"] = ""
        base[name + "_observation"] = ""
    for side in ("upstream", "downstream"):
        for field in ("overlap_bases", "splice_read", "junction_read", "splice_transcripts"):
            base[side + "_" + field] = ""
    rows = []
    for number, path in enumerate(result["paths"], 1):
        common = dict(base, row_type="path", path_number=number, path_id=path["path_id"],
                      event_linkage=path.get("event_linkage", {}).get("status", ""), frame_status=path["frame_status"])
        if not junctions_only:
            blocks = ";".join(
                "{query_start}-{query_end}={contig}:{reference_start}-{reference_end}{strand}".format(**block)
                for block in path["blocks"])
            rows.append(dict(common, sequence=path["sequence"], blocks=blocks))
        for junction in path["junctions"]:
            start, end = junction["query_interval"]
            support = junction.get("path_support", {})
            row = dict(common, row_type="junction", relation=junction["relation"], query_start=start, query_end=end,
                       unplaced_bases=junction.get("unplaced_bases", ""),
                       direct_fragments=junction.get("direct_support", {}).get("fragments"),
                       support_scope=support.get("scope"), anchor_bases=support.get("anchor_bases"),
                       upstream_splice=support.get("upstream_splice"), downstream_splice=support.get("downstream_splice"))
            for name, window in support.get("windows", {}).items():
                row[name + "_fragments"] = window.get("fragments")
                row[name + "_unassessed"] = window.get("unassessed")
                row[name + "_observation"] = window.get("example_observation")
            for link in path.get("sequence_evidence", {}).get("splice_overlaps", ()):
                if link["junction_interval"] != junction["query_interval"]:
                    continue
                prefix = link["side"] + "_"
                lo, hi = link["overlap_interval"]
                row[prefix + "overlap_bases"] = hi - lo
                for role in ("splice", "junction"):
                    observation = result["observations"][link[role + "_observation"]]
                    row[prefix + role + "_read"] = observation["identity"][1]
                row[prefix + "splice_transcripts"] = ";".join(link["transcript_ids"])
            rows.append(row)
        if junctions_only:
            continue
        for product in path["translations"]:
            rows.append(dict(common, row_type="translation", query_start=product["translation_start"],
                             query_end=product["translation_end"], amino_acids=product["amino_acids"],
                             transcript_ids=";".join(product["transcript_ids"]),
                             ends_with_stop_codon=product["ends_with_stop_codon"],
                             departure_relations=";".join(sorted({f["departure_relation"] for f in product["frame_evidence"]}))))
    if not rows and not junctions_only:
        rows.append(base)
    return rows
