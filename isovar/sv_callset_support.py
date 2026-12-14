"""Reusable exon-involvement annotation and RNA support summaries for complete SV call sets (#550).

Per-event ``isovar sv-rna`` JSON exports do not provide a whole-call-set
denominator. This module ingests nominated SV call sets (from VCFs via
:func:`isovar.sv_sources.read_sv_source`, TSV tables, or structured records),
annotates exon involvement according to event geometry (full span for
intrachromosomal DEL/DUP/INV, flanks for INS, breakpoints for TRA/BND, with
unresolved partner coordinates kept explicitly ``"unknown"``), and joins
original RNA breakpoint-screen counts separately from validated event-linked
junction fragments without conflating support units or pooling distinct call
sets.
"""

from __future__ import annotations

from collections import Counter
import csv
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable, Literal, Mapping, Sequence

from pyensembl import Genome
from varcode import ContigResolver

from .contig_resolution import resolve_reference_contig
from .evidence_report import READ_BINS, read_bin
from .file_identity import file_sha256
from .sv_rna_relations import ADJACENCY_JOIN_RELATIONS
from .sv_sources import SVSourceRecord, SourceProfile, read_sv_source

SCHEMA = "isovar.sv_callset_support.v1"

SV_EVENT_CLASSES = ("DEL", "DUP", "INV", "INS", "TRA", "BND", "UNKNOWN")
_INTRACHROMOSOMAL_SPAN_CLASSES = frozenset(("DEL", "DUP", "INV"))
_BREAKPOINT_CLASSES = frozenset(("TRA", "BND"))
_CLASS_ALIASES = {
    "DEL": "DEL",
    "DELETION": "DEL",
    "DUP": "DUP",
    "DUP:TANDEM": "DUP",
    "DUPLICATION": "DUP",
    "INV": "INV",
    "INVERSION": "INV",
    "INS": "INS",
    "INSERTION": "INS",
    "TRA": "TRA",
    "TRANSLOCATION": "TRA",
    "BND": "BND",
    "BREAKEND": "BND",
}

ExonInvolvementState = Literal["true", "false", "unknown"]


def normalize_sv_event_class(raw_class: str | None) -> str:
    """Normalize an SV class label without inventing a class for missing values."""
    if raw_class is None:
        return "UNKNOWN"
    text = str(raw_class).strip().upper()
    if text.startswith("<") and text.endswith(">"):
        text = text[1:-1].strip()
    if not text or text == ".":
        return "UNKNOWN"
    if text in _CLASS_ALIASES:
        return _CLASS_ALIASES[text]
    prefix = text.split(":", 1)[0]
    return _CLASS_ALIASES.get(prefix, "UNKNOWN")


@dataclass(frozen=True)
class SVCall:
    """One nominated SV record from a complete call set."""

    record_id: str
    event_class: str
    contig: str
    start: int
    end: int | None = None
    mate_contig: str | None = None
    mate_position: int | None = None
    call_set_id: str = ""
    reference_name: str = ""
    source_state: str = "nominated"
    notes: tuple[str, ...] = ()

    def __post_init__(self):
        if not self.record_id or not str(self.record_id).strip():
            raise ValueError("SVCall requires a non-empty record_id")
        if not self.contig or not str(self.contig).strip():
            raise ValueError(f"SVCall {self.record_id!r} requires a non-empty contig")
        if isinstance(self.start, bool) or not isinstance(self.start, int) or self.start < 1:
            raise ValueError(f"SVCall {self.record_id!r} start must be a positive 1-based integer")
        if self.end is not None and (isinstance(self.end, bool) or not isinstance(self.end, int) or self.end < 1):
            raise ValueError(f"SVCall {self.record_id!r} end must be a positive 1-based integer or None")
        if self.mate_position is not None and (
            isinstance(self.mate_position, bool)
            or not isinstance(self.mate_position, int)
            or self.mate_position < 1
        ):
            raise ValueError(
                f"SVCall {self.record_id!r} mate_position must be a positive 1-based integer or None"
            )
        object.__setattr__(self, "event_class", normalize_sv_event_class(self.event_class))
        object.__setattr__(self, "notes", tuple(self.notes))


def _parse_optional_int(value: Any) -> int | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text in (".", "NA", "nan", "None"):
        return None
    parsed = int(text)
    return parsed if parsed >= 1 else None


def _parse_optional_str(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text in (".", "NA", "None"):
        return None
    return text


def _sv_record_from_source_record(
    source_record: SVSourceRecord,
    *,
    call_set_id: str,
    reference_name: str,
) -> SVCall:
    columns = source_record.original_row.split("\t")
    contig = columns[0]
    start = int(columns[1])
    raw_id = source_record.record_id
    record_id = raw_id if raw_id and raw_id != "." else f"line_{source_record.line_number}"
    raw_alt = source_record.interpreted_alt or (columns[4] if len(columns) > 4 else "")
    info_fields: dict[str, str] = {}
    if len(columns) > 7 and columns[7] != ".":
        for entry in columns[7].split(";"):
            k, sep, v = entry.partition("=")
            if k and sep:
                info_fields[k] = v

    event_class = normalize_sv_event_class(info_fields.get("SVTYPE") or raw_alt)
    end: int | None = None
    mate_contig: str | None = None
    mate_position: int | None = None

    variant = source_record.variant
    if variant is not None:
        sv_type_val = getattr(variant, "sv_type", None)
        if sv_type_val:
            event_class = normalize_sv_event_class(sv_type_val)
        mate_contig_val = getattr(variant, "mate_contig", None)
        if mate_contig_val:
            mate_contig = str(mate_contig_val)
        mate_start_val = getattr(variant, "mate_start", None)
        if mate_start_val is not None:
            mate_position = int(mate_start_val)
        end_val = getattr(variant, "end", None)
        if end_val is not None:
            end = int(end_val)
        if end is None and mate_contig == contig and mate_position is not None:
            end = mate_position
    else:
        raw_end = info_fields.get("END")
        if raw_end is not None and raw_end.isdigit():
            end = int(raw_end)
        raw_chr2 = _parse_optional_str(info_fields.get("CHR2"))
        if raw_chr2 is not None:
            mate_contig = raw_chr2
        raw_end2 = _parse_optional_int(info_fields.get("END2") or info_fields.get("POS2"))
        if raw_end2 is not None:
            mate_position = raw_end2
        elif mate_contig is not None and end is not None and mate_contig != contig:
            mate_position = end
            end = None

    return SVCall(
        record_id=record_id,
        event_class=event_class,
        contig=contig,
        start=start,
        end=end,
        mate_contig=mate_contig,
        mate_position=mate_position,
        call_set_id=call_set_id,
        reference_name=reference_name,
        source_state=source_record.state,
        notes=tuple(source_record.reasons),
    )


def load_sv_vcf(
    vcf_path: str | Path,
    *,
    reference_name: str,
    call_set_id: str | None = None,
    profile: SourceProfile = "standard",
    sha256: str | None = None,
) -> list[SVCall]:
    """Load a complete nominated SV VCF via :func:`isovar.sv_sources.read_sv_source`.

    Unresolved and symbolic records stay in the returned inventory with their
    missing coordinates explicit (never dropped or repaired silently).
    """
    path = Path(vcf_path)
    label = call_set_id or path.name
    expected_sha = sha256 if sha256 is not None else file_sha256(path)
    source_records = read_sv_source(
        path, reference_name=reference_name, profile=profile, sha256=expected_sha
    )
    seen: Counter[str] = Counter()
    records: list[SVCall] = []
    for sr in source_records:
        rec = _sv_record_from_source_record(sr, call_set_id=label, reference_name=reference_name)
        seen[rec.record_id] += 1
        if seen[rec.record_id] > 1:
            rec = SVCall(
                record_id=f"{rec.record_id}#{sr.line_number}",
                event_class=rec.event_class,
                contig=rec.contig,
                start=rec.start,
                end=rec.end,
                mate_contig=rec.mate_contig,
                mate_position=rec.mate_position,
                call_set_id=rec.call_set_id,
                reference_name=rec.reference_name,
                source_state=rec.source_state,
                notes=rec.notes,
            )
        records.append(rec)
    return records


def load_sv_tsv(
    tsv_path: str | Path,
    *,
    reference_name: str = "",
    call_set_id: str | None = None,
) -> list[SVCall]:
    """Load nominated SV calls from a portable TSV table.

    Recognized columns:
    - ``record_id`` (or ``event_id`` / ``id``)
    - ``event_class`` (or ``svtype`` / ``sv_type`` / ``class``)
    - ``contig`` (or ``chrom`` / ``chr1``)
    - ``start`` (or ``pos`` / ``pos1``)
    - optional: ``end``, ``mate_contig`` (or ``chr2``), ``mate_position`` (or ``pos2`` / ``end2``),
      ``reference_name``, ``call_set_id``, ``source_state``.
    """
    path = Path(tsv_path)
    default_call_set = call_set_id or path.name
    records: list[SVCall] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"{path}: empty SV call-set TSV")
        for line_num, row in enumerate(reader, start=2):
            rec_id = (
                _parse_optional_str(row.get("record_id") or row.get("event_id") or row.get("id"))
                or f"row_{line_num}"
            )
            ev_class = row.get("event_class") or row.get("svtype") or row.get("sv_type") or row.get("class")
            contig = _parse_optional_str(row.get("contig") or row.get("chrom") or row.get("chr1"))
            start = _parse_optional_int(row.get("start") or row.get("pos") or row.get("pos1"))
            if contig is None or start is None:
                raise ValueError(f"{path}: row {line_num} missing required contig/start coordinates")
            records.append(
                SVCall(
                    record_id=rec_id,
                    event_class=normalize_sv_event_class(ev_class),
                    contig=contig,
                    start=start,
                    end=_parse_optional_int(row.get("end")),
                    mate_contig=_parse_optional_str(row.get("mate_contig") or row.get("chr2")),
                    mate_position=_parse_optional_int(
                        row.get("mate_position") or row.get("pos2") or row.get("end2")
                    ),
                    call_set_id=_parse_optional_str(row.get("call_set_id")) or default_call_set,
                    reference_name=_parse_optional_str(row.get("reference_name")) or reference_name,
                    source_state=_parse_optional_str(row.get("source_state")) or "nominated",
                )
            )
    return records


def _exons_in_interval(genome: Genome, resolved_contig: str, start_1based: int, end_1based: int):
    lo = max(1, min(start_1based, end_1based))
    hi = max(lo, max(start_1based, end_1based))
    return list(genome.exons_at_locus(resolved_contig, lo, hi))


def _gene_names_for_exons(genome: Genome, exons) -> list[str]:
    names: set[str] = set()
    for exon in exons:
        gname = getattr(exon, "gene_name", None)
        if gname:
            names.add(str(gname))
            continue
        gid = getattr(exon, "gene_id", None)
        if gid:
            try:
                gene = genome.gene_by_id(gid)
                names.add(gene.name or gid)
            except ValueError:
                names.add(str(gid))
    return sorted(names)


def annotate_sv_exons(
    records: Iterable[SVCall],
    genome: Genome,
    *,
    resolver: ContigResolver | None = None,
    ins_flank: int = 1,
    breakpoint_flank: int = 0,
) -> list[dict[str, Any]]:
    """Annotate exon involvement across a complete SV call set.

    Rules by SV class:
    - Intrachromosomal ``DEL``/``DUP``/``INV``: checks the **full span**
      ``[min(start, end), max(start, end)]``. If ``end`` is missing, returns
      ``"true"`` only when the local coordinate already overlaps an exon and
      ``"unknown"`` otherwise.
    - ``INS``: checks the insertion flanks ``[start - ins_flank, start + ins_flank]``.
    - ``TRA``/``BND`` (and interchromosomal rearrangements): checks nominated
      breakpoints. Unresolved partner coordinates stay explicitly ``"unknown"``
      (never silently treated as non-exonic).

    Parameters
    ----------
    records : iterable of SVCallRecord
    genome : pyensembl.Genome
    resolver : varcode.ContigResolver, optional
        Contig resolver for ``genome``; constructed once if omitted.
    ins_flank : int
        Flanking bases around ``INS`` coordinates (default 1).
    breakpoint_flank : int
        Flanking bases around ``TRA``/``BND`` breakpoint coordinates (default 0).

    Returns
    -------
    list of dict
        Annotated call records preserving input order, provenance, tri-state
        ``exon_involved`` (``"true"`` / ``"false"`` / ``"unknown"``), and
        explicit ``unknown_reasons``.
    """
    if isinstance(ins_flank, bool) or not isinstance(ins_flank, int) or ins_flank < 0:
        raise ValueError("ins_flank must be a nonnegative integer")
    if isinstance(breakpoint_flank, bool) or not isinstance(breakpoint_flank, int) or breakpoint_flank < 0:
        raise ValueError("breakpoint_flank must be a nonnegative integer")

    contig_resolver = resolver or ContigResolver(
        genome.contigs(), reference_name=genome.reference_name
    )
    annotated: list[dict[str, Any]] = []

    for rec in records:
        local_res = resolve_reference_contig(contig_resolver, rec.contig)
        local_contig = local_res.resolved_name
        unknown_reasons: list[str] = []
        overlapping_exons = []
        local_state: ExonInvolvementState
        partner_state: Literal["true", "false", "unknown", "not_applicable"] = "not_applicable"
        exon_involved: ExonInvolvementState
        annotation_mode: str

        ev_class = rec.event_class
        is_interchromosomal = (
            rec.mate_contig is not None
            and rec.mate_contig != rec.contig
            and (
                local_contig is None
                or resolve_reference_contig(contig_resolver, rec.mate_contig).resolved_name
                != local_contig
            )
        )

        if ev_class in _INTRACHROMOSOMAL_SPAN_CLASSES and not is_interchromosomal:
            span_end = rec.end if rec.end is not None else (
                rec.mate_position if (rec.mate_contig in (None, rec.contig)) else None
            )
            if local_contig is None:
                annotation_mode = "unresolved"
                local_state = "unknown"
                partner_state = "unknown"
                exon_involved = "unknown"
                unknown_reasons.append(f"unresolved_local_contig:{rec.contig}")
            elif span_end is None:
                annotation_mode = "unresolved"
                local_exons = _exons_in_interval(
                    genome, local_contig, rec.start - breakpoint_flank, rec.start + breakpoint_flank
                )
                overlapping_exons.extend(local_exons)
                local_state = "true" if local_exons else "false"
                partner_state = "unknown"
                unknown_reasons.append("missing_end_coordinate")
                exon_involved = "true" if local_exons else "unknown"
            else:
                annotation_mode = "full_span"
                span_exons = _exons_in_interval(genome, local_contig, rec.start, span_end)
                overlapping_exons.extend(span_exons)
                local_state = "true" if span_exons else "false"
                partner_state = "not_applicable"
                exon_involved = local_state

        elif ev_class == "INS":
            annotation_mode = "insertion_flanks"
            if local_contig is None:
                local_state = "unknown"
                exon_involved = "unknown"
                unknown_reasons.append(f"unresolved_local_contig:{rec.contig}")
            else:
                flank_exons = _exons_in_interval(
                    genome, local_contig, max(1, rec.start - ins_flank), rec.start + ins_flank
                )
                overlapping_exons.extend(flank_exons)
                local_state = "true" if flank_exons else "false"
                exon_involved = local_state

        elif ev_class in _BREAKPOINT_CLASSES or is_interchromosomal:
            annotation_mode = "breakpoints"
            if local_contig is None:
                local_state = "unknown"
                unknown_reasons.append(f"unresolved_local_contig:{rec.contig}")
            else:
                local_exons = _exons_in_interval(
                    genome,
                    local_contig,
                    max(1, rec.start - breakpoint_flank),
                    rec.start + breakpoint_flank,
                )
                overlapping_exons.extend(local_exons)
                local_state = "true" if local_exons else "false"

            if rec.mate_contig is None or rec.mate_position is None:
                partner_state = "unknown"
                unknown_reasons.append("missing_partner_coordinate")
            else:
                partner_res = resolve_reference_contig(contig_resolver, rec.mate_contig)
                if partner_res.resolved_name is None:
                    partner_state = "unknown"
                    unknown_reasons.append(f"unresolved_partner_contig:{rec.mate_contig}")
                else:
                    partner_exons = _exons_in_interval(
                        genome,
                        partner_res.resolved_name,
                        max(1, rec.mate_position - breakpoint_flank),
                        rec.mate_position + breakpoint_flank,
                    )
                    overlapping_exons.extend(partner_exons)
                    partner_state = "true" if partner_exons else "false"

            if local_state == "true" or partner_state == "true":
                exon_involved = "true"
            elif local_state == "unknown" or partner_state == "unknown":
                exon_involved = "unknown"
            else:
                exon_involved = "false"

        else:
            annotation_mode = "unresolved"
            local_state = "unknown"
            partner_state = "unknown"
            exon_involved = "unknown"
            unknown_reasons.append("unknown_event_class")

        unique_exon_ids = {
            getattr(ex, "exon_id", getattr(ex, "id", (ex.contig, ex.start, ex.end)))
            for ex in overlapping_exons
        }
        row = asdict(rec)
        row["notes"] = list(rec.notes)
        row.update(
            annotation_mode=annotation_mode,
            exon_involved=exon_involved,
            local_exon_involved=local_state,
            partner_exon_involved=partner_state,
            overlapping_exon_count=(
                None if exon_involved == "unknown" and not unique_exon_ids else len(unique_exon_ids)
            ),
            overlapping_gene_names=_gene_names_for_exons(genome, overlapping_exons),
            unknown_reasons=unknown_reasons,
        )
        annotated.append(row)

    return annotated


def _validated_junction_fragments_from_sv_result(result: Mapping[str, Any]) -> int:
    """Extract max direct event-linked junction fragments from one sv-rna result."""
    best = 0
    for path in result.get("paths", ()):
        if path.get("event_linkage", {}).get("status") not in ADJACENCY_JOIN_RELATIONS:
            continue
        for junction in path.get("junctions", ()):
            if junction.get("relation") in ADJACENCY_JOIN_RELATIONS:
                frags = int(junction.get("direct_support", {}).get("fragments", 0))
                if frags > best:
                    best = frags
    return best


def _class_distribution(
    rows: Sequence[Mapping[str, Any]],
    field: str,
    *,
    unit: str,
    scope: str,
) -> dict[str, Any]:
    values_by_class: dict[str, list[int]] = {}
    unmeasured_by_class: dict[str, int] = {}
    for row in rows:
        ev_class = str(row["event_class"])
        value = row.get(field)
        if value is None:
            unmeasured_by_class[ev_class] = unmeasured_by_class.get(ev_class, 0) + 1
        else:
            values_by_class.setdefault(ev_class, []).append(int(value))

    present_classes = [c for c in SV_EVENT_CLASSES if c in values_by_class]
    bin_counts = {
        cls: Counter(read_bin(v) for v in values_by_class[cls]) for cls in present_classes
    }
    bins_all = {
        label: {cls: int(bin_counts[cls][label]) for cls in present_classes}
        for label in READ_BINS
    }
    bins_positive = {
        label: {cls: int(bin_counts[cls][label]) for cls in present_classes}
        for label in READ_BINS[1:]
    }
    measured_count = sum(len(v) for v in values_by_class.values())
    positive_count = sum(1 for vals in values_by_class.values() for v in vals if v > 0)
    return dict(
        field=field,
        unit=unit,
        scope=scope,
        classes=present_classes,
        measured_records=measured_count,
        positive_records=positive_count,
        unmeasured_records=sum(unmeasured_by_class.values()),
        unmeasured_by_class=dict(sorted(unmeasured_by_class.items())),
        values_by_class={cls: list(values_by_class[cls]) for cls in present_classes},
        bins_all_records=bins_all,
        bins_positive_only=bins_positive,
    )


def sv_callset_report(
    annotated_records: Sequence[Mapping[str, Any]],
    *,
    sample_id: str,
    call_set_id: str,
    reference_name: str,
    annotation: str,
    source_file: str | None = None,
    breakpoint_screen_support: Mapping[str, int | None] | None = None,
    screen_support_unit: str = "split_alignment_candidate_fragments",
    screen_source: str = "",
    validated_junction_support: Mapping[str, int | None] | None = None,
    sv_rna_results: Sequence[Mapping[str, Any]] = (),
    validated_support_unit: str = "validated_event_linked_junction_fragments",
    validated_source: str = "",
) -> dict[str, Any]:
    """Join annotated SV call records with RNA support without conflating units.

    Split-alignment / breakpoint-screen candidate counts stay strictly separate
    from validated event-linked junction fragments (from ``isovar sv-rna``).
    Unmeasured records remain ``None`` rather than being coerced to ``0``.
    Class-stratified distributions are emitted both with zeros (all measured
    records) and without zeros (positive support only).
    """
    if not sample_id or not str(sample_id).strip():
        raise ValueError("sample_id must be a non-empty string")
    if not call_set_id or not str(call_set_id).strip():
        raise ValueError("call_set_id must be a non-empty string")

    validated_map: dict[str, int | None] = dict(validated_junction_support or {})
    for sv_res in sv_rna_results:
        eid = str(sv_res["event_id"])
        frags = _validated_junction_fragments_from_sv_result(sv_res)
        existing = validated_map.get(eid)
        validated_map[eid] = frags if existing is None else max(existing, frags)

    screen_map: dict[str, int | None] = dict(breakpoint_screen_support or {})
    has_screen = breakpoint_screen_support is not None
    has_validated = validated_junction_support is not None or bool(sv_rna_results)

    joined_records: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for raw in annotated_records:
        rec = dict(raw)
        rid = str(rec["record_id"])
        if rid in seen_ids:
            raise ValueError(f"Duplicate record_id {rid!r} in SV call set {call_set_id!r}")
        seen_ids.add(rid)

        screen_val = screen_map.get(rid) if has_screen else None
        if screen_val is not None:
            if isinstance(screen_val, bool) or not isinstance(screen_val, int) or screen_val < 0:
                raise ValueError(f"Invalid screen support for {rid!r}: {screen_val!r}")
        val_junc = validated_map.get(rid) if has_validated else None
        if val_junc is not None:
            if isinstance(val_junc, bool) or not isinstance(val_junc, int) or val_junc < 0:
                raise ValueError(f"Invalid validated junction support for {rid!r}: {val_junc!r}")

        rec["breakpoint_screen_support"] = screen_val
        rec["validated_event_linked_junction_fragments"] = val_junc
        joined_records.append(rec)

    exon_true = [r for r in joined_records if r["exon_involved"] == "true"]
    exon_false = [r for r in joined_records if r["exon_involved"] == "false"]
    exon_unknown = [r for r in joined_records if r["exon_involved"] == "unknown"]

    by_class_counts: dict[str, dict[str, int]] = {}
    for cls in SV_EVENT_CLASSES:
        cls_rows = [r for r in joined_records if r["event_class"] == cls]
        if not cls_rows:
            continue
        by_class_counts[cls] = dict(
            total=len(cls_rows),
            exon_involved_true=sum(r["exon_involved"] == "true" for r in cls_rows),
            exon_involved_false=sum(r["exon_involved"] == "false" for r in cls_rows),
            exon_involved_unknown=sum(r["exon_involved"] == "unknown" for r in cls_rows),
        )

    distributions: dict[str, dict[str, Any]] = {}
    if has_screen:
        distributions["exon_involved_breakpoint_screen"] = _class_distribution(
            exon_true,
            "breakpoint_screen_support",
            unit=screen_support_unit,
            scope="exon_involved_sv",
        )
        distributions["all_records_breakpoint_screen"] = _class_distribution(
            joined_records,
            "breakpoint_screen_support",
            unit=screen_support_unit,
            scope="all_sv_records",
        )
    if has_validated:
        distributions["exon_involved_validated_junction"] = _class_distribution(
            exon_true,
            "validated_event_linked_junction_fragments",
            unit=validated_support_unit,
            scope="exon_involved_sv",
        )
        distributions["all_records_validated_junction"] = _class_distribution(
            joined_records,
            "validated_event_linked_junction_fragments",
            unit=validated_support_unit,
            scope="all_sv_records",
        )

    return dict(
        schema=SCHEMA,
        sample_id=sample_id,
        call_set_id=call_set_id,
        source=call_set_id,
        source_file=str(source_file) if source_file is not None else None,
        reference_name=reference_name,
        annotation=annotation,
        support_units=dict(
            breakpoint_screen=dict(
                assessed=has_screen,
                unit=screen_support_unit if has_screen else None,
                source=screen_source or None,
                equates_to_validated_event_linked_junction=False,
            ),
            validated_event_linked_junction=dict(
                assessed=has_validated,
                unit=validated_support_unit if has_validated else None,
                source=validated_source or None,
            ),
        ),
        summary=dict(
            total_records=len(joined_records),
            exon_involved_true=len(exon_true),
            exon_involved_false=len(exon_false),
            exon_involved_unknown=len(exon_unknown),
            by_class=by_class_counts,
        ),
        distributions=distributions,
        records=joined_records,
    )


def write_sv_callset_tsv(report: Mapping[str, Any], path: str | Path) -> Path:
    """Write the per-record annotated SV call-set table with separate support columns."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "sample_id",
        "call_set_id",
        "reference_name",
        "record_id",
        "event_class",
        "contig",
        "start",
        "end",
        "mate_contig",
        "mate_position",
        "source_state",
        "annotation_mode",
        "exon_involved",
        "local_exon_involved",
        "partner_exon_involved",
        "overlapping_exon_count",
        "overlapping_gene_names",
        "unknown_reasons",
        "breakpoint_screen_support",
        "validated_event_linked_junction_fragments",
    ]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for rec in report.get("records", ()):
            writer.writerow(
                dict(
                    sample_id=report["sample_id"],
                    call_set_id=report["call_set_id"],
                    reference_name=report["reference_name"],
                    record_id=rec["record_id"],
                    event_class=rec["event_class"],
                    contig=rec["contig"],
                    start=rec["start"],
                    end="" if rec.get("end") is None else rec["end"],
                    mate_contig=rec.get("mate_contig") or "",
                    mate_position="" if rec.get("mate_position") is None else rec["mate_position"],
                    source_state=rec.get("source_state", ""),
                    annotation_mode=rec.get("annotation_mode", ""),
                    exon_involved=rec.get("exon_involved", "unknown"),
                    local_exon_involved=rec.get("local_exon_involved", "unknown"),
                    partner_exon_involved=rec.get("partner_exon_involved", "unknown"),
                    overlapping_exon_count=(
                        "" if rec.get("overlapping_exon_count") is None else rec["overlapping_exon_count"]
                    ),
                    overlapping_gene_names=",".join(rec.get("overlapping_gene_names", ())),
                    unknown_reasons=";".join(rec.get("unknown_reasons", ())),
                    breakpoint_screen_support=(
                        ""
                        if rec.get("breakpoint_screen_support") is None
                        else rec["breakpoint_screen_support"]
                    ),
                    validated_event_linked_junction_fragments=(
                        ""
                        if rec.get("validated_event_linked_junction_fragments") is None
                        else rec["validated_event_linked_junction_fragments"]
                    ),
                )
            )
    return out_path


def write_sv_callset_pdf(path: str | Path, reports: Sequence[Mapping[str, Any]]) -> Path:
    """Render source-separated exon-involved SV support plots as a vector PDF.

    Each supplied report keeps its own call-set provenance, exon-involvement
    denominator (true / false / unknown), and distinct RNA support units
    (never pooling across call sets or equating split-alignment candidates with
    validated event-linked junction fragments).
    """
    from html import escape

    from reportlab.lib import colors
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    from . import __version__
    from .evidence_pdf import GRAY, NAVY, PALE, TEAL, sv_callset_support_figures

    if not reports:
        raise ValueError("Provide at least one SV call-set support report")

    styles = getSampleStyleSheet()
    for name, parent, size, leading, color in (
        ("Title", "Title", 17, 21, NAVY),
        ("Body", "Normal", 8.5, 12, NAVY),
        ("Section", "Heading2", 11.5, 14, TEAL),
        ("Cell", "Normal", 7.5, 10, NAVY),
    ):
        styles.add(
            ParagraphStyle(
                name="SVCallset" + name,
                parent=styles[parent],
                fontSize=size,
                leading=leading,
                textColor=color,
                spaceAfter=6 if name != "Cell" else 0,
                keepWithNext=name == "Section",
            )
        )

    def p(text: Any, style: str = "Body") -> Paragraph:
        return Paragraph(escape(str(text)), styles["SVCallset" + style])

    story: list[Any] = [
        p("Exon-involved SV support distributions by call set", "Title"),
        p(
            "Each source call set retains its own denominator and RNA support unit. "
            "Exon involvement spans full intrachromosomal DEL/DUP/INV intervals, INS flanks, "
            "and TRA/BND breakpoints; unresolved partner coordinates remain explicitly unknown. "
            "Split-alignment breakpoint-screen candidates are never equated to validated "
            "event-linked junction fragments."
        ),
    ]

    for report in reports:
        summary = report["summary"]
        header = f"{report['sample_id']} | {report['call_set_id']} ({report['reference_name']} / {report['annotation']})"
        story.append(p(header, "Section"))
        story.append(
            p(
                f"{summary['total_records']:,} nominated SV records: "
                f"{summary['exon_involved_true']:,} exon-involved, "
                f"{summary['exon_involved_false']:,} non-exonic, "
                f"{summary['exon_involved_unknown']:,} unknown exon involvement."
            )
        )
        rows = [[p(h, "Cell") for h in ("SV class", "Total", "Exon-involved", "Non-exonic", "Unknown")]]
        for cls, counts in summary["by_class"].items():
            rows.append(
                [
                    p(cls, "Cell"),
                    p(f"{counts['total']:,}", "Cell"),
                    p(f"{counts['exon_involved_true']:,}", "Cell"),
                    p(f"{counts['exon_involved_false']:,}", "Cell"),
                    p(f"{counts['exon_involved_unknown']:,}", "Cell"),
                ]
            )
        if len(rows) > 1:
            tbl = Table(rows, colWidths=(90, 90, 110, 110, 112), repeatRows=1, hAlign="LEFT")
            tbl.setStyle(
                TableStyle(
                    [
                        ("BACKGROUND", (0, 0), (-1, 0), PALE),
                        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, PALE]),
                        ("LINEBELOW", (0, 0), (-1, 0), 0.8, TEAL),
                        ("LEFTPADDING", (0, 0), (-1, -1), 5),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
                        ("TOPPADDING", (0, 0), (-1, -1), 3),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
                    ]
                )
            )
            story.append(tbl)
            story.append(Spacer(1, 8))

        figs = sv_callset_support_figures(report)
        if figs:
            for fig in figs:
                story.append(fig)
                story.append(Spacer(1, 6))
        else:
            story.append(p("No measured exon-involved RNA support values were supplied for this call set."))

    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.setFillColor(GRAY)
        canvas.drawString(50, 30, f"ISOVAR {__version__} | SV call-set support")
        canvas.drawRightString(562, 30, f"page {doc.page}")
        canvas.restoreState()

    doc = SimpleDocTemplate(
        str(out_path),
        pagesize=letter,
        leftMargin=50,
        rightMargin=50,
        topMargin=48,
        bottomMargin=48,
        title="Exon-involved SV support distributions",
        author="Isovar SV call-set support",
        invariant=1,
    )
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return out_path
