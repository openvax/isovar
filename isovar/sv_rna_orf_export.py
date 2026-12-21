"""Portable exploratory SV ORFs with source-scoped, deduplicated RNA evidence."""

import csv
import json
from collections import defaultdict
from copy import deepcopy
from functools import cache, cmp_to_key
from hashlib import sha256
from pathlib import Path
from urllib.parse import quote

from .cell_umi import missing_label_row
from .default_parameters import (
    SV_MIN_ALTERNATIVE_FRACTION,
    SV_MIN_ALTERNATIVE_FRAGMENTS,
    SV_MIN_LOCAL_VARIANT_FRACTION,
)
from .json_files import write_json
from .orf_start import initiation_prediction, summarize_orf_start_evidence
from .read_lineage import summarize_lineage_rows
from .rna_validation import extract_coding_sequence, validate_translation
from .rna_evidence import (
    SUPPORT_COLUMNS,
    evidence_set,
    rna_support,
    support_columns,
)
from .rna_evidence import (
    canonical_json as _canonical,
)
from .rna_evidence import (
    content_identifier as _identifier,
)


class WitnessPool:
    """Own normalized witnesses while sharing only equal nested JSON values.

    Notes
    -----
    Use one pool per export/projection. Values returned by share and unique may
    share nested containers and must be treated as read-only. Deduplication uses
    whole JSON equality, never just a read name or path-local coordinate.
    """

    def __init__(self):
        self.strings, self.containers = {}, {}

    def share(self, value):
        if isinstance(value, str):
            return self.strings.setdefault(value, value)
        if isinstance(value, (dict, list)):
            key = _canonical(value)
            if key not in self.containers:
                self.containers[key] = ({self.share(k): self.share(v) for k, v in value.items()}
                                        if isinstance(value, dict) else [self.share(v) for v in value])
            return self.containers[key]
        return value

    def unique(self, rows):
        # A row's coordinates can differ across paths even when its observation
        # identity and interval/link values are shared. Do not pool whole rows.
        return [{self.share(k): self.share(v) for k, v in json.loads(key).items()}
                for key in sorted({_canonical(row) for row in rows})]


def _occurrence_parts(entry):
    prefix, witnesses, suffix = entry
    yield prefix
    for index, witness in enumerate(witnesses):
        if index:
            yield ","
        yield _canonical(witness)
    yield suffix


def _compare_parts(left, right):
    """Lexicographically compare complete text, independent of chunk splits."""
    left = (part for part in left if part)
    right = (part for part in right if part)
    a, b = next(left, ""), next(right, "")
    while a and b:
        count = min(len(a), len(b))
        if a[:count] != b[:count]:
            return -1 if a[:count] < b[:count] else 1
        a, b = a[count:], b[count:]
        if not a:
            a = next(left, "")
        if not b:
            b = next(right, "")
    return bool(a) - bool(b)


def _unique_occurrences(rows):
    """Preserve full canonical JSON order without serializing complete rows."""
    unique = {}
    for row in rows:
        metadata = json.loads(_canonical({k: v for k, v in row.items() if k != "witnesses"}))
        before = {k: v for k, v in metadata.items() if k < "witnesses"}
        after = {k: v for k, v in metadata.items() if k > "witnesses"}
        prefix = _canonical(before)[:-1] + ("," if before else "") + '\"witnesses\":['
        suffix = "]" + ("," if after else "") + _canonical(after)[1:]
        entry = (prefix, row["witnesses"], suffix)
        checksum = sha256()
        for part in _occurrence_parts(entry):
            checksum.update(part.encode())
        bucket = unique.setdefault(checksum.digest(), [])
        # Hashes narrow comparisons; they never replace complete value checks.
        if not any(_compare_parts(_occurrence_parts(entry), _occurrence_parts(old)) == 0
                   for old, _ in bucket):
            bucket.append((entry, dict(metadata, witnesses=row["witnesses"])))
    entries = [pair for bucket in unique.values() for pair in bucket]
    entries.sort(key=cmp_to_key(lambda a, b: _compare_parts(_occurrence_parts(a[0]), _occurrence_parts(b[0]))))
    return [row for _, row in entries]


def _support(result, keys, labels, lineage, get_observation):
    scope = [result["sample_id"], result["source"]]
    observations = [get_observation(key) for key in keys]
    identities = sorted({tuple(o["identity"]) for o in observations})
    lineage_rows = [lineage.get(identity, dict(identity=list(identity), signal_group=None,
                                              status="metadata_unavailable")) for identity in identities]
    ids = evidence_set(scope, identities)
    signal_ids = sorted({_identifier("signal", [scope, row["signal_group"]]) for row in lineage_rows
                         if row["signal_group"] is not None})
    orientations = defaultdict(set)
    for o in observations:
        orientations[tuple(o["identity"][:2])].add(o["reverse_complement"])
    orientation_counts = dict(original_query=0, reverse_complement=0, mixed=0)
    for directions in orientations.values():
        key = "mixed" if len(directions) > 1 else "reverse_complement" if True in directions else "original_query"
        orientation_counts[key] += 1
    return dict(
        scope="union_of_full_interval_junction_linked_witnesses_within_input",
        **rna_support(identities, lambda identity: labels.get(identity) or missing_label_row(identity)),
        **{key: ids[key] for key in ("evidence_scope", "read_ids", "fragment_ids", "evidence_set_id")},
        signal_group_ids=signal_ids, read_lineage=summarize_lineage_rows(lineage_rows),
        fragment_query_orientations=orientation_counts,
        missing_quality_reads=len({tuple(o["identity"]) for o in observations if o["missing_qualities"]}))


def _occurrence(path, candidate, pool):
    row = {key: deepcopy(candidate[key]) for key in (
        "query_interval", "annotated_start", "start_context", "reference_comparisons", "crossed_junctions")}
    row.update({key: deepcopy(path[key]) for key in (
        "path_id", "frame_status", "unresolved_models")})
    row["reconstruction_scopes"] = deepcopy(path["reconstruction_scopes"])
    row["end_reasons"] = deepcopy(path["end_reasons"])
    row["start_evidence"] = deepcopy(candidate["start_evidence"])
    # Older v5 inputs lack the prediction. Use the actual path for every occurrence.
    row["start_evidence"]["initiation_efficiency"] = initiation_prediction(
        path["sequence"], candidate["query_interval"][0])
    for key in ("reference_orf_annotations", "reference_orf_lookup", "reference_uorf_annotations", "reference_uorf_lookup"):
        if key in candidate:
            row[key] = deepcopy(candidate[key])
    row["junctions"] = []
    crossings = {c["junction_index"]: c for c in candidate["junction_crossings"]}
    for index in candidate["crossed_junctions"]:
        junction = path["junctions"][index]
        geometry = {key: deepcopy(junction[key]) for key in (
            "query_interval", "left", "right", "unplaced_bases", "forward_splice_geometry",
            "kinds", "annotated", "relation", "breakpoint_assignment") if key in junction}
        geometry.update(deepcopy(crossings[index]))
        row["junctions"].append(geometry)
    row["witnesses"] = pool.unique(candidate["full_interval_support"]["witnesses"])
    row["orf_candidate_limit_reached"] = path["exploratory_orfs"]["candidate_limit_reached"]
    return row


def _flags(candidate, result):
    flags = {"initiation_unobserved", "translation_unobserved", "peptide_novelty_unassessed",
             "rna_strand_unresolved", "interval_base_quality_unassessed"}
    support, occurrences = candidate["rna_support"], candidate["occurrences"]
    if candidate["initiation_efficiency"] is None:
        flags.add("initiation_context_unavailable_or_conflicting")
    if candidate["start_evidence_summary"]["status"] != "consistent":
        flags.add("start_tier_" + candidate["start_evidence_summary"]["status"])
    if not any(o["annotated_start"] for o in occurrences):
        flags.add("no_annotated_start_in_supplied_models")
    if any(o["frame_status"] != "translated" for o in occurrences):
        flags.add("annotated_path_frame_unresolved_or_ambiguous")
    if not candidate["ends_with_stop_codon"]:
        flags.add("partial_orf")
    if support["fragments"] < 2:
        flags.add("no_full_fragment_witness" if not support["fragments"] else "single_full_fragment_witness")
    if support["missing_quality_reads"]:
        flags.add("missing_base_qualities")
    lineage = support["read_lineage"]
    if support["unknown_library_reads"]:
        flags.add("library_scope_unresolved")
    if support["unlabeled_reads"]:
        flags.add("cell_umi_labels_unresolved")
    if lineage["unresolved_reads"]:
        flags.add("signal_lineage_unresolved")
    if support["reads"] - lineage["unresolved_reads"] > lineage["signal_groups"]:
        flags.add("shared_signal_ancestry")
    directions = support["fragment_query_orientations"]
    if support["fragments"] and directions["reverse_complement"] == support["fragments"]:
        flags.add("reverse_complement_support_only")
    if directions["mixed"] or directions["original_query"] and directions["reverse_complement"]:
        flags.add("mixed_read_orientations")
    for occurrence in occurrences:
        if occurrence["orf_candidate_limit_reached"]:
            flags.add("orf_candidate_limit_reached")
        if any(reason != "observations_end" for reasons in occurrence["end_reasons"].values()
               for reason in reasons):
            flags.add("path_end_truncated")
        for junction in occurrence["junctions"]:
            if junction.get("unplaced_bases"):
                flags.add("unplaced_junction_sequence")
            if junction["termination_only"]:
                flags.add("termination_only_junction_crossing")
            if junction["relation"] in ("splice_ambiguous_event_junction", "breakpoint_clip_partner_unplaced"):
                flags.add(junction["relation"])
    flags.update("reconstruction_limit:" + note for note in result["limitations"])
    defaults = dict(min_alternative_fragments=SV_MIN_ALTERNATIVE_FRAGMENTS,
                    min_alternative_fraction=SV_MIN_ALTERNATIVE_FRACTION,
                    min_local_variant_fraction=SV_MIN_LOCAL_VARIANT_FRACTION)
    if any(key in result["parameters"] and result["parameters"][key] != value for key, value in defaults.items()):
        flags.add("nondefault_branch_thresholds")
    return sorted(flags)


def export_sv_rna_orfs(result):
    """Export every exploratory ATG ORF from one SV reconstruction.

    Parameters
    ----------
    result : dict
        An ``isovar.sv_rna_candidates.v5`` result. Not modified.

    Returns
    -------
    dict
        ``isovar.sv_rna_orfs.v4`` sequences, occurrences, evidence and warnings.
        Exact nucleotide alternatives remain distinct even if their peptides
        agree. Candidate identity excludes sample/source; evidence identity
        includes them and excludes event. Hashes are references, not guarantees
        of anonymization or evidence independence across source aliases.
        Each occurrence has its own ``rna_support``; the candidate-level
        support remains the deduplicated union across all its occurrences.
    """
    if result.get("schema") != "isovar.sv_rna_candidates.v5":
        raise ValueError("SV ORF export requires isovar.sv_rna_candidates.v5")
    groups, pool = {}, WitnessPool()
    for path in result["paths"]:
        for candidate in path["exploratory_orfs"]["candidates"]:
            aa, stop = candidate["amino_acids"], candidate["ends_with_stop_codon"]
            try:
                dna = extract_coding_sequence(path["sequence"], candidate["query_interval"])
                validate_translation(dna, aa, stop, start=True, require_atg=True)
            except ValueError as error:
                raise ValueError("ORF sequence, interval and translation disagree") from error
            key = _identifier("sv_orf", [result["event_id"], result["reference_name"], dna, aa, stop])
            if key not in groups:
                groups[key] = dict(candidate_id=key, nucleotide_sequence=dna, amino_acids=aa,
                                   nucleotide_sequence_id=_identifier("nt", dna), protein_sequence_id=_identifier("aa", aa),
                                   ends_with_stop_codon=stop, initiation_observed=False, translation_observed=False,
                                   peptide_novelty_assessed=False, occurrences=[])
            groups[key]["occurrences"].append(_occurrence(path, candidate, pool))
    candidates = []
    labels = {tuple(row["identity"]): row for row in result["cell_umi_evidence"]["reads"]} if groups else {}
    lineage = {tuple(row["identity"]): row for row in result["read_lineage"]["reads"]} if groups else {}

    @cache
    def get_observation(key):
        return result["observations"][key]

    @cache
    def support_for_observations(keys):
        return _support(result, keys, labels, lineage, get_observation)

    for key in sorted(groups):
        candidate = groups[key]
        candidate["occurrences"] = _unique_occurrences(candidate["occurrences"])
        candidate_keys = set()
        for occurrence in candidate["occurrences"]:
            keys = frozenset(w["observation"] for w in occurrence["witnesses"])
            candidate_keys.update(keys)
            occurrence["rna_support"] = dict(
                support_for_observations(keys),
                scope="full_interval_junction_linked_witnesses_for_occurrence")
        candidate["rna_support"] = support_for_observations(frozenset(candidate_keys))
        candidate["start_evidence_summary"] = summarize_orf_start_evidence(
            o["start_evidence"] for o in candidate["occurrences"])
        # Identical coding sequences can have different upstream flanks.
        predictions = [o["start_evidence"]["initiation_efficiency"] for o in candidate["occurrences"]]
        candidate["initiation_efficiency"] = predictions[0] if all(
            p == predictions[0] for p in predictions) else None
        candidate["uncertainty_flags"] = _flags(candidate, result)
        candidates.append(candidate)
    # Stable ties retain candidate ID order. Never change path admission or start tiers.
    candidates.sort(key=lambda c: (
        -c["rna_support"]["fragments"],
        c["start_evidence_summary"]["priority"] or float("inf"),
        -c["initiation_efficiency"]["efficiency"] if c["initiation_efficiency"] else float("inf"),
    ))
    export = {key: deepcopy(result[key]) for key in (
        "event_id", "reference_name", "sample_id", "source", "event_provenance", "donor", "acceptor",
        "reference_models", "parameters", "limitations")}
    for key in ("discovery", "support_acquisition", "inclusion_competing_splice_scope", "uorf_catalogue_metadata", "orf_catalogue_metadata"):
        if key in result:
            export[key] = deepcopy(result[key])
    export.update(schema="isovar.sv_rna_orfs.v4", reconstruction_schema=result["schema"], candidates=candidates,
                  interval_convention="zero_based_half_open",
                  evidence_identity_policy="sha256_of_domain_and_canonical_json; sample/source scoped; event excluded",
                  interpretation="Exploratory sequences; no inferred initiation, translation, presentation, "
                                 "independent molecules, abundance or independence across source aliases.")
    return export


def sv_rna_orf_output_paths(prefix):
    """Append format suffixes, preserving any dots in the supplied prefix."""
    return {kind: Path(str(Path(prefix).expanduser()) + suffix) for kind, suffix in (
        ("json", ".json"), ("tsv", ".tsv"), ("protein", ".protein.fasta"), ("nucleotide", ".nucleotide.fasta"))}


def write_sv_rna_orfs(export, prefix):
    """Write an exported result as JSON, TSV, protein FASTA and DNA FASTA.

    Unknown numeric values remain null in JSON and blank in TSV. DNA includes
    an observed terminal stop; protein excludes it. All alternatives are kept.
    Existing files are replaced. Returns the output paths keyed by format.
    """
    if export.get("schema") != "isovar.sv_rna_orfs.v4":
        raise ValueError("Expected an isovar.sv_rna_orfs.v4 export")
    paths = sv_rna_orf_output_paths(prefix)
    for path in paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    write_json(paths["json"], export)
    columns = ["schema", "candidate_id", "event_id", "reference_name", "sample_id", "source", "amino_acids",
               "nucleotide_sequence", "ends_with_stop_codon", *SUPPORT_COLUMNS, "signal_groups",
               "original_query_fragments", "reverse_complement_fragments", "mixed_orientation_fragments",
               "missing_quality_reads", "evidence_set_id", "uncertainty_flags",
               "start_tier_status", "start_tier", "start_priority", "start_evidence_json",
               "reference_uorf_annotations_json", "reference_orf_annotations_json",
               "initiation_efficiency", "initiation_lower_bound", "initiation_upper_bound",
               "initiation_model", "initiation_context"]
    with paths["tsv"].open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for candidate in export["candidates"]:
            support = candidate["rna_support"]
            row = {key: export[key] for key in ("schema", "event_id", "reference_name", "sample_id", "source")}
            row.update({key: candidate[key] for key in (
                "candidate_id", "amino_acids", "nucleotide_sequence", "ends_with_stop_codon")})
            row.update(support_columns(support), missing_quality_reads=support["missing_quality_reads"],
                       evidence_set_id=support["evidence_set_id"])
            row.update(signal_groups=support["read_lineage"]["signal_groups"],
                       original_query_fragments=support["fragment_query_orientations"]["original_query"],
                       reverse_complement_fragments=support["fragment_query_orientations"]["reverse_complement"],
                       mixed_orientation_fragments=support["fragment_query_orientations"]["mixed"],
                       uncertainty_flags=";".join(candidate["uncertainty_flags"]))
            if prediction := candidate.get("initiation_efficiency"):
                row.update({f"initiation_{k}": v for k, v in prediction.items()})
            summary = candidate["start_evidence_summary"]
            row.update(start_tier_status=summary["status"], start_tier=summary["tier"],
                       start_priority=summary["priority"],
                       start_evidence_json=_canonical([dict(path_id=o["path_id"],
                                                           start_evidence=o["start_evidence"])
                                                       for o in candidate["occurrences"]]))
            for prefix in ("reference_orf", "reference_uorf"):
                row[prefix + "_annotations_json"] = _canonical([
                    dict(path_id=o["path_id"], annotations=o.get(prefix + "_annotations"),
                         lookup=o.get(prefix + "_lookup", "not_assessed"))
                    for o in candidate["occurrences"]])
            writer.writerow(row)
    for kind, field in (("protein", "amino_acids"), ("nucleotide", "nucleotide_sequence")):
        with paths[kind].open("w") as handle:
            for candidate in export["candidates"]:
                handle.write(">" + candidate["candidate_id"] + " event=" + quote(export["event_id"], safe="") + "\n")
                sequence = candidate[field]
                handle.write("\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + "\n")
    return paths
