"""Shared validation for RNA intervals, translations, and scoped RNA support.

Every RNA reconstruction family in Isovar (small variants, ncORFs, structural
variants, fusions, viral sequences, and antigen isoforms) shares the same
fundamental invariants:

- 0-based, half-open coding/query intervals bounded by the observed RNA
  sequence;
- deterministic translation agreement between observed nucleotides, amino
  acids, stop status, start status, and declared genetic code;
- source-scoped, non-inflated read/fragment support accounting.

Keeping these checks in one module avoids per-family validation drift across
``proteome``, ``rna_proteome``, ``protein_hypotheses``, ``sv_rna_orf_export``,
and unified candidate adapters.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from .genetic_code import translate_cdna_with_initiator
from .rna_evidence import content_identifier


def validate_json_rows(value: Any, name: str) -> list[Mapping[str, Any]]:
    """Validate that ``value`` is a list of JSON-object mappings."""
    if not isinstance(value, list) or any(not isinstance(row, Mapping) for row in value):
        raise ValueError(f"{name} must be an array of JSON objects")
    return value


def index_unique_rows(rows: Sequence[Mapping[str, Any]], field: str) -> dict[str, Mapping[str, Any]]:
    """Index mappings by a required, nonempty, unique string ``field``."""
    result: dict[str, Mapping[str, Any]] = {}
    for row in rows:
        key = row.get(field)
        if not isinstance(key, str) or not key or key in result:
            raise ValueError(f"Missing or duplicate {field}")
        result[key] = row
    return result


def validate_evidence_scope(sample_id: Any, source: Any) -> tuple[str, str]:
    """Validate nonempty ``sample_id`` and ``source`` evidence-scope strings."""
    if any(not isinstance(value, str) or not value.strip() for value in (sample_id, source)):
        raise ValueError("Isovar sample_id and source must be nonempty strings")
    return sample_id, source


def validate_interval(
    interval: Any,
    length: int,
    *,
    name: str = "interval",
    allow_empty: bool = True,
) -> tuple[int, int]:
    """Validate a 0-based, half-open ``[start, end]`` interval against ``length``."""
    if (
        not isinstance(interval, (list, tuple))
        or len(interval) != 2
        or any(type(bound) is not int for bound in interval)
    ):
        raise ValueError(f"Invalid {name}")
    start, end = interval
    valid = (0 <= start <= end <= length) if allow_empty else (0 <= start < end <= length)
    if not valid:
        raise ValueError(f"Invalid {name}")
    return start, end


def extract_coding_sequence(
    sequence: Any,
    interval: Any,
    *,
    name: str = "RNA coding interval",
) -> str:
    """Validate and slice a nonempty coding interval from an observed RNA string."""
    if not isinstance(sequence, str):
        raise ValueError(f"Invalid {name}")
    start, end = validate_interval(interval, len(sequence), name=name, allow_empty=False)
    return sequence[start:end]


def validate_translation(
    sequence: Any,
    protein: Any,
    stop: Any,
    *,
    table: int = 1,
    start: bool = False,
    require_atg: bool = False,
    allow_trailing_partial_codon: bool = False,
    allow_truncated: bool = False,
    start_codon: str | None = None,
    recoded: Mapping[int, str] | None = None,
) -> None:
    """Verify that observed nucleotides translate to ``protein`` and ``stop``.

    Parameters
    ----------
    sequence : str
        Observed coding nucleotide sequence (in coding orientation).
    protein : str
        Expected amino-acid sequence (excluding any terminal stop).
    stop : bool
        Whether translation ended at an observed in-frame stop codon.
    table : int, optional
        NCBI genetic code table ID (default 1).
    start : bool, optional
        Whether codon 0 is an observed initiating start codon (default False).
    require_atg : bool, optional
        Require ``sequence`` to start with ``"ATG"`` (used for exploratory SV ORFs).
    allow_trailing_partial_codon : bool, optional
        Permit 1 or 2 observed trailing bases of an incomplete terminal codon
        when ``stop`` is False (for example, ORFdata-anchored partial viral CDSs).
    allow_truncated : bool, optional
        Permit ``protein`` to be a prefix of the translated sequence (for example,
        when capped by ``protein_sequence_length``).
    start_codon : str or None, optional
        Optional source-declared non-standard initiating start codon (e.g. ``"GTG"``).
    recoded : mapping of int to str or None, optional
        Optional mapping from 0-based codon index to amino acid for decoded
        internal stop codons (e.g. viral stop readthrough or selenocysteine).
    """
    if (
        not isinstance(sequence, str)
        or not isinstance(protein, str)
        or not protein
        or type(stop) is not bool
        or type(start) is not bool
    ):
        raise ValueError("A protein candidate needs nucleotide/protein sequences and stop status")
    if require_atg and not sequence.startswith("ATG"):
        raise ValueError("Exploratory SV ORFs must retain their ATG start")
    if start and start_codon is not None:
        if len(sequence) < 3 or sequence[:3].upper() != start_codon.upper():
            raise ValueError("RNA coding sequence does not begin with declared start_codon")

    expected_length = 3 * (len(protein) + int(stop))

    if recoded or (start and start_codon and start_codon not in ("ATG", "TTG", "CTG")):
        from orfdata import ReferenceContext, TranscriptORF
        from orfdata.rna import SourceRNA

        ctx = ReferenceContext(10239, "viruses", "observed", "isovar", "1")
        rna = SourceRNA("validate-coding", sequence, ctx, "validation")
        try:
            checked = TranscriptORF.at(
                rna,
                0,
                orf_id="validate-coding",
                source="validation",
                start_codon=start_codon if start else None,
                recoded=dict(recoded) if recoded else None,
                translation_table=table,
                start_complete=start,
            )
        except KeyError as error:
            raise ValueError(f"Invalid nucleotide codon in RNA coding sequence: {error}") from error
        if allow_truncated:
            if checked.protein_sequence[: len(protein)] != protein or (
                stop and not (checked.stop_complete and checked.protein_sequence == protein)
            ):
                raise ValueError("RNA coding sequence and protein translation disagree")
            return
        if checked.protein_sequence != protein or checked.stop_complete != stop:
            raise ValueError("RNA coding sequence and protein translation disagree")
        if allow_trailing_partial_codon and not stop:
            if len(sequence) not in (expected_length, expected_length + 1, expected_length + 2):
                raise ValueError("RNA coding interval and protein length disagree")
        elif len(sequence) != expected_length or len(checked.coding_sequence) != expected_length:
            raise ValueError("RNA coding interval and protein length disagree")
        return
    if allow_truncated:
        try:
            amino, observed_stop = translate_cdna_with_initiator(
                sequence,
                translation_table=table,
                starts_at_reference_start=start,
            )
        except KeyError as error:
            raise ValueError(f"Invalid nucleotide codon in RNA coding sequence: {error}") from error
        if amino[: len(protein)] != protein or (
            stop and not (observed_stop and amino == protein)
        ):
            raise ValueError("RNA coding sequence and protein translation disagree")
        return

    if allow_trailing_partial_codon and not stop:
        if len(sequence) not in (expected_length, expected_length + 1, expected_length + 2):
            raise ValueError("RNA coding interval and protein length disagree")
        coding = sequence[:expected_length]
    else:
        if len(sequence) != expected_length:
            raise ValueError("RNA coding interval and protein length disagree")
        coding = sequence

    try:
        amino, observed_stop = translate_cdna_with_initiator(
            coding,
            translation_table=table,
            starts_at_reference_start=start,
        )
    except KeyError as error:
        raise ValueError(f"Invalid nucleotide codon in RNA coding sequence: {error}") from error
    if amino != protein or observed_stop != stop:
        raise ValueError("RNA coding sequence and protein translation disagree")


def validate_rna_evidence_set(
    evidence_id: Any,
    payload: Any,
    sample_id: str,
    source: str,
) -> None:
    """Validate a scoped RNA evidence-set record without fabricating reads."""
    if not isinstance(payload, Mapping):
        raise ValueError("RNA evidence must be a JSON object")
    scope = payload.get("evidence_scope")
    if not isinstance(scope, (tuple, list)) or list(scope) != [sample_id, source]:
        raise ValueError("RNA evidence scope does not match sample_id and source")
    for unit in ("read", "fragment"):
        ids, count = payload.get(unit + "_ids"), payload.get(unit + "s")
        if (
            not isinstance(ids, (tuple, list))
            or any(not isinstance(value, str) or not value for value in ids)
            or len(set(ids)) != len(ids)
            or type(count) is not int
            or count != len(ids)
        ):
            raise ValueError(f"RNA evidence {unit} identities and counts disagree")
    expected = content_identifier("evidence", sorted(payload["read_ids"]))
    if evidence_id != expected or payload.get("evidence_set_id") != evidence_id:
        raise ValueError("RNA evidence set identity disagrees with its recorded reads")
    if payload["fragments"] > payload["reads"] or bool(payload["fragments"]) != bool(payload["reads"]):
        raise ValueError("RNA evidence read and fragment counts disagree")


def validate_rna_support_counts(
    support: Any,
    *,
    name: str = "RNA support",
    expected_scope: str | None = None,
) -> Mapping[str, Any]:
    """Validate read/fragment count invariants on an RNA support mapping."""
    if not isinstance(support, Mapping):
        raise ValueError(f"{name} must be a JSON object")
    if expected_scope is not None and support.get("scope") != expected_scope:
        raise ValueError(f"{name} scope does not match {expected_scope!r}")
    reads = support.get("reads")
    fragments = support.get("fragments")
    if type(reads) is not int or type(fragments) is not int or reads < 0 or fragments < 0:
        raise ValueError(f"{name} reads and fragments must be nonnegative integers")
    if fragments > reads or bool(fragments) != bool(reads):
        raise ValueError(f"{name} read and fragment counts disagree")
    return support


def junction_target_intervals(
    junctions: Sequence[Mapping[str, Any]],
    coding_start: int,
    protein_length: int,
) -> tuple[tuple[int, int], ...]:
    """Return merged 0-based amino-acid intervals spanned by non-terminal junctions.

    A clean inter-codon boundary maps to a zero-width boundary ``(k, k)`` so
    downstream epitope windows require residues on both sides of the junction.
    A split codon or untemplated insertion interval ``[start, end)`` maps to the
    full affected/inserted amino-acid span ``(lo // 3, (hi + 2) // 3)``.
    Junctions marked ``termination_only=True`` are excluded.
    """
    pairs: set[tuple[int, int]] = set()
    limit = 3 * protein_length
    for junction in junctions:
        if junction.get("termination_only"):
            continue
        interval = junction.get("query_interval")
        if not isinstance(interval, (list, tuple)) or len(interval) != 2:
            continue
        raw_start, raw_end = interval
        if type(raw_start) is not int or type(raw_end) is not int:
            continue
        start_off = min(raw_start, raw_end) - coding_start
        end_off = max(raw_start, raw_end) - coding_start
        if start_off == end_off:
            if 0 < start_off < limit:
                pairs.add((start_off // 3, (start_off + 2) // 3))
        else:
            lo = max(0, start_off)
            hi = min(limit, end_off)
            if lo < hi:
                pairs.add((lo // 3, (hi + 2) // 3))
    merged: list[tuple[int, int]] = []
    for low, high in sorted(pairs):
        if merged and low <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(high, merged[-1][1]))
        else:
            merged.append((low, high))
    return tuple(merged)
