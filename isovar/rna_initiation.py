"""Single-read evidence for proposed translation starts on observed RNA paths."""

from __future__ import annotations

import csv
from collections.abc import Iterable, Iterator
from typing import Any, TextIO

from .genetic_code import genetic_code_by_id
from .orf_start import initiation_prediction
from .rna_path_geometry import path_positions
from .sv_rna_path_support import PathMatch, interval_spots


def rna_initiation_evidence(
    path: dict,
    sites: Iterable[tuple[int, int | None]] | None = None,
    *,
    translation_table: int = 1,
) -> Iterator[dict[str, Any]]:
    """Measure start and ORF support on one oriented RNA path.

    Parameters
    ----------
    path : dict
        One path from ``assess_sv_rna_paths``. Its exact matches are scoped
        to one source and subject to that assessment's minimum match length.
    sites : iterable of (int, int or None), optional
        Zero-based offsets of the first bases of each proposed start and its
        first in-frame stop. None as the stop means the path ends first.
        By default use the assessment's exploratory ORFs and complete CDS starts.
        Explicit sites may include non-AUGs or upstream and internal ORFs.
    translation_table : int
        NCBI genetic code used to check the proposed stop boundaries.

    Yields
    ------
    dict
        One record per distinct site. Fragment IDs are (read group, query
        name) within this source. Each interval requires a contiguous exact
        match on one read end. Support is compatible with the sequence,
        including possible alternative placements. It cannot establish
        initiation, translation, RNA polarity or a full-length transcript.
    """
    if "exact_matches" not in path:
        raise ValueError("Expected an assessed RNA path with exact_matches")
    sequence = path["sequence"].upper().replace("U", "T")
    size = len(sequence)
    if sites is None:
        sites = []
        for entry in path.get("exploratory_orfs", ()):
            candidate = entry["candidate"]
            start, end = candidate["query_interval"]
            sites.append((start, end - 3 if candidate["ends_with_stop_codon"] else None))
        for entry in path.get("proteins", ()):
            candidate = entry["candidate"]
            if candidate.get("complete_5prime"):
                stop = candidate["translation_end"] - 3 if candidate["ends_with_stop_codon"] else None
                sites.append((candidate["translation_start"], stop))

    # Check all supplied boundaries in one pass, even for overlapping ORFs.
    stops: dict[int, int | None] = {}
    for start, stop in sites:
        if type(start) is not int or not 0 <= start <= size - 3:
            raise ValueError("Start must identify a complete codon on the RNA path")
        if set(sequence[start:start + 3]) - set("ACGT"):
            raise ValueError("Ambiguous start codon on the RNA path")
        if stop is not None and type(stop) is not int:
            raise ValueError("Stop must be an integer offset or None")
        if start in stops and stops[start] != stop:
            raise ValueError("Conflicting stops for one start on the same RNA path")
        stops[start] = stop
    if not stops:
        return
    code = genetic_code_by_id(translation_table)
    next_stop: list[int | None] = [None, None, None]
    for offset in range(size - 3, min(stops) - 1, -1):
        if sequence[offset:offset + 3] in code.stop_codons:
            next_stop[offset % 3] = offset
        if offset in stops and (offset == next_stop[offset % 3] or stops[offset] != next_stop[offset % 3]):
            raise ValueError(f"Expected the first in-frame stop for start at {offset}")

    positions = path_positions(path)
    junctions: list[dict[str, Any]] = []
    for junction in path.get("junctions", ()):
        left, right = junction["query_interval"]
        a, b = junction["exact_sequence_support"]["interval"]
        if not 0 <= a <= left <= right <= b <= size or a == b:
            raise ValueError("Junction window outside RNA path")
        junctions.append(dict(
            junction_index=junction["junction_index"], relation=junction["relation"],
            interval=(a, b), query_interval=(left, right),
            fragments=[tuple(f) for f in junction["exact_sequence_support"]["complete_fragments"]],
        ))

    # Sweep once over start-sorted matches. Only placements covering the
    # triplet can support a larger context, a joint link or the whole ORF.
    matches = sorted(path["exact_matches"], key=lambda m: m["path_interval"][0])
    for match in matches:
        left, right = match["path_interval"]
        if not 0 <= left < right <= size:
            raise ValueError("Exact match outside RNA path")
    cursor = 0
    active: list[PathMatch] = []
    for start, stop in sorted(stops.items()):
        active = [m for m in active if m.end >= start + 3]
        while cursor < len(matches) and matches[cursor]["path_interval"][0] <= start:
            match = matches[cursor]
            cursor += 1
            left, right = match["path_interval"]
            if right >= start + 3:
                rg, name = match["fragment_id"]
                active.append(PathMatch((rg, name), match["mate"], left, right))
        coding_end = stop if stop is not None else start + (size - start) // 3 * 3
        end = coding_end + (3 if stop is not None else 0)
        contexts = {}
        for label, before, after in (("codon", 0, 0), ("context_11nt", 6, 2), ("context_203nt", 100, 100)):
            a, b = start - before, start + 3 + after
            contexts[label + "_fragments"] = (
                interval_spots(active, a, b)
                if a >= 0 and b <= size and not set(sequence[a:b]) - set("ACGT") else None
            )
        joins = []
        for junction in junctions:
            left, right = junction["query_interval"]
            a, b = junction["interval"]
            # Require one continuous match, never a union of mates or alignments.
            joins.append(dict(
                **junction, crosses=start < left and right < coding_end,
                with_start=interval_spots(active, min(start, a), max(start + 3, b)),
            ))
        yield dict(
            path_id=path["path_id"], start=start, codon=sequence[start:start + 3],
            start_positions=tuple(positions[start:start + 3]), stop=stop,
            observed_end=end, amino_acid_count=(coding_end - start) // 3, translation_table=translation_table,
            initiation_efficiency=initiation_prediction(sequence, start) if translation_table == 1 else None,
            **contexts, through_stop_fragments=interval_spots(active, start, end) if stop is not None else None,
            junctions=joins, initiation_observed=False, translation_observed=False,
        )


def write_rna_initiation_tsv(snapshots: Iterable[dict], output: TextIO) -> None:
    """Stream one row per proposed start from existing SV audit snapshots.

    Parameters
    ----------
    snapshots : iterable of dict
        Source-specific snapshots from ``run_sv_rna_audit``. Unassessed events
        and paths without retained starts get explicit status rows.
    output : text stream
        Open TSV destination. Counts are per site and cannot be summed
        across alternative sites or paths.

    Returns
    -------
    None
        Write counts only. Use ``rna_initiation_evidence`` to inspect identities.
    """
    fields = (
        "event_id", "source_id", "view_id", "path_id", "status", "site_status", "limitations",
        "candidate_limit_reached", "min_path_match", "start", "codon", "stop", "observed_end", "amino_acid_count",
        "start_contig", "start_position_1based", "start_strand", "noderer",
        "codon_fragments", "context_11nt_fragments", "context_203nt_fragments", "through_stop_fragments",
        "junction_indices", "junction_relations", "junction_fragments", "start_to_junction_fragments",
        "crossed_junction_indices", "translation_observed",
    )
    writer = csv.DictWriter(output, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for snapshot in snapshots:
        assessment = snapshot.get("assessment", {})
        run = {key: snapshot[key] for key in ("event_id", "source_id", "view_id", "status")}
        run["limitations"] = ",".join(snapshot.get("limitations", assessment.get("limitations", ())))
        if not assessment.get("paths"):
            writer.writerow(dict(run, site_status="unassessed" if not assessment else "no_retained_path"))
            continue
        original = {p["path_id"]: p for p in snapshot["reconstruction"]["paths"]}
        for path in assessment["paths"]:
            native = original[path["path_id"]]
            base = dict(run, path_id=path["path_id"], min_path_match=assessment["parameters"]["min_path_match"],
                        candidate_limit_reached=native.get("exploratory_orfs", {}).get("candidate_limit_reached"))
            found = False
            for site in rna_initiation_evidence(path):
                found = True
                row = dict(base, site_status="retained")
                for field in ("start", "codon", "stop", "observed_end", "amino_acid_count", "translation_observed"):
                    row[field] = site[field]
                first = site["start_positions"][0]
                if first is not None:
                    row.update(start_contig=first[0], start_position_1based=first[1] + 1, start_strand=first[2])
                row["noderer"] = (site["initiation_efficiency"] or {}).get("efficiency")
                for field in ("codon_fragments", "context_11nt_fragments", "context_203nt_fragments",
                              "through_stop_fragments"):
                    if site[field] is not None:
                        row[field] = len(site[field])
                joins = site["junctions"]
                row.update(
                    junction_indices=",".join(str(j["junction_index"]) for j in joins),
                    junction_relations=",".join(j["relation"] for j in joins),
                    junction_fragments=",".join(str(len(j["fragments"])) for j in joins),
                    start_to_junction_fragments=",".join(str(len(j["with_start"])) for j in joins),
                    crossed_junction_indices=",".join(str(j["junction_index"]) for j in joins if j["crosses"]),
                )
                writer.writerow(row)
            if not found:
                writer.writerow(dict(base, site_status="no_retained_start"))
