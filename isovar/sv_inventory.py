"""Multi-source SV inventory reconciliation using oriented, sequence-aware adjacencies (#587).

Keeps DNA benchmark call sets, DNA read-based callers, DNA assembly-filtered
callers, and pangenome-filtered callers strictly separate while reconciling
equivalent oriented breakend adjacencies across sources. Ambiguous matches
and unresolved source definitions remain explicit rather than silently merged
or repaired.
"""

from __future__ import annotations

from collections import Counter
import csv
from dataclasses import asdict, dataclass
from hashlib import sha256 as _sha256
from pathlib import Path
from typing import Any, Literal, Sequence

from .file_identity import file_sha256
from .sv_callset_support import normalize_sv_event_class
from .sv_sources import SVSourceRecord, SourceProfile, read_sv_source

SCHEMA = "isovar.sv_inventory_reconciliation.v1"

EvidenceClass = Literal[
    "dna_benchmark",
    "dna_read",
    "dna_assembly_filtered",
    "dna_pangenome_filtered",
    "rna_polished",
    "rna_original",
]
_EVIDENCE_CLASSES = frozenset(
    (
        "dna_benchmark",
        "dna_read",
        "dna_assembly_filtered",
        "dna_pangenome_filtered",
        "rna_polished",
        "rna_original",
    )
)


def _canonical_contig(contig: str) -> str:
    text = str(contig).strip()
    lower = text.lower()
    if lower in ("mt", "chrm", "m", "chrmt"):
        return "MT"
    if lower.startswith("chr") and len(text) > 3:
        return text[3:]
    return text


def _canonical_keeps(direction: str) -> Literal["left", "right"]:
    if direction in ("left", "+"):
        return "left"
    if direction in ("right", "-"):
        return "right"
    raise ValueError(f"Unsupported breakend orientation: {direction!r}")


@dataclass(frozen=True)
class SVSource:
    """Provenance and checksum pin for one nominated SV source call set."""

    source_id: str
    path: str | Path
    reference_name: str
    evidence_class: EvidenceClass
    caller: str
    platform: str
    culture: str = ""
    library: str = ""
    normal_id: str = ""
    source_url: str = ""
    license: str = ""
    sha256: str | None = None
    profile: SourceProfile = "standard"
    format: Literal["vcf", "nanomonsv"] = "vcf"
    is_baseline: bool = False

    def __post_init__(self):
        if not self.source_id or not str(self.source_id).strip():
            raise ValueError("SVSource requires a non-empty source_id")
        if self.evidence_class not in _EVIDENCE_CLASSES:
            raise ValueError(f"Unknown evidence_class: {self.evidence_class!r}")
        if self.format not in ("vcf", "nanomonsv"):
            raise ValueError(f"Unsupported SVSource format: {self.format!r}")
        p = Path(self.path)
        actual_sha = file_sha256(p)
        if self.sha256 is not None:
            if len(self.sha256) != 64 or self.sha256 != actual_sha:
                raise ValueError(
                    f"Checksum mismatch for SVSource {self.source_id!r}: "
                    f"expected {self.sha256}, got {actual_sha}"
                )
        else:
            object.__setattr__(self, "sha256", actual_sha)


@dataclass(frozen=True)
class UnavailableSource:
    """Published source whose coordinates or files are unavailable (never invented)."""

    source_id: str
    citation: str
    reason: str
    reported_count: int | None = None
    notes: str = ""


@dataclass(frozen=True)
class SVAdjacency:
    """Canonical oriented breakend pair (or sequence-resolved insertion) in GRCh coordinates."""

    contig_a: str
    pos_a: int
    keeps_a: Literal["left", "right"]
    contig_b: str
    pos_b: int
    keeps_b: Literal["left", "right"]
    event_class: str
    inserted_seq: str = ""
    raw_contig_a: str = ""
    raw_contig_b: str = ""

    @classmethod
    def canonical(
        cls,
        contig_a: str,
        pos_a: int,
        keeps_a: str,
        contig_b: str,
        pos_b: int,
        keeps_b: str,
        *,
        event_class: str,
        inserted_seq: str = "",
    ) -> "SVAdjacency":
        """Build a canonically ordered breakend pair so (A, B) and (B, A) match."""
        ca = _canonical_contig(contig_a)
        cb = _canonical_contig(contig_b)
        ka = _canonical_keeps(keeps_a)
        kb = _canonical_keeps(keeps_b)
        end_a = (ca, int(pos_a), ka, str(contig_a))
        end_b = (cb, int(pos_b), kb, str(contig_b))
        seq = str(inserted_seq or "").upper()
        if seq in ("---", ".", "N"):
            seq = ""
        if end_b[:3] < end_a[:3]:
            end_a, end_b = end_b, end_a
        return cls(
            contig_a=end_a[0],
            pos_a=end_a[1],
            keeps_a=end_a[2],
            contig_b=end_b[0],
            pos_b=end_b[1],
            keeps_b=end_b[2],
            event_class=normalize_sv_event_class(event_class),
            inserted_seq=seq,
            raw_contig_a=end_a[3],
            raw_contig_b=end_b[3],
        )

    @property
    def is_insertion(self) -> bool:
        return self.event_class == "INS"

    def key_string(self) -> str:
        base = (
            f"{self.contig_a}:{self.pos_a}:{self.keeps_a}|"
            f"{self.contig_b}:{self.pos_b}:{self.keeps_b}|{self.event_class}"
        )
        if self.inserted_seq:
            base += f"|ins={len(self.inserted_seq)}:{self.inserted_seq[:16]}"
        return base

    def matches(
        self,
        other: "SVAdjacency",
        *,
        tolerance_bp: int = 50,
        ins_tolerance_bp: int = 50,
        max_ins_len_ratio: float = 1.5,
    ) -> int | None:
        """Return max endpoint delta in bp if compatible in orientation & class, else None.

        Never collapses opposite breakend orientations, different contigs, or
        insertions against non-insertions.
        """
        if self.contig_a != other.contig_a or self.contig_b != other.contig_b:
            return None
        if self.is_insertion != other.is_insertion:
            return None
        if self.is_insertion:
            delta = abs(self.pos_a - other.pos_a)
            if delta > ins_tolerance_bp:
                return None
            if self.inserted_seq and other.inserted_seq:
                la, lb = len(self.inserted_seq), len(other.inserted_seq)
                if max(la, lb) / max(1, min(la, lb)) > max_ins_len_ratio:
                    return None
            return delta
        if self.keeps_a != other.keeps_a or self.keeps_b != other.keeps_b:
            return None
        delta_a = abs(self.pos_a - other.pos_a)
        delta_b = abs(self.pos_b - other.pos_b)
        if delta_a <= tolerance_bp and delta_b <= tolerance_bp:
            return max(delta_a, delta_b)
        return None


@dataclass(frozen=True)
class SourceObservation:
    """One interpreted adjacency (or unresolved definition) from a specific SVSource."""

    source_id: str
    evidence_class: EvidenceClass
    record_id: str
    line_number: int
    state: Literal["resolved_adjacency", "unresolved", "invalid"]
    reasons: tuple[str, ...]
    adjacency: SVAdjacency | None
    is_baseline: bool
    source_record: SVSourceRecord | None = None


def _adjacencies_from_vcf_record(rec: SVSourceRecord) -> list[SVAdjacency]:
    variant = rec.variant
    if variant is None or not variant.junctions:
        return []
    sv_type = normalize_sv_event_class(getattr(variant, "sv_type", None))
    cols = rec.original_row.split("\t")
    ref = cols[3] if len(cols) > 3 else ""
    alt = rec.interpreted_alt or (cols[4] if len(cols) > 4 else "")
    ins_seq = ""
    if sv_type == "INS" and set(alt.upper()) <= set("ACGTN") and len(alt) > len(ref):
        ins_seq = alt[len(ref) :]
    elif (ins_val := getattr(variant, "inserted_sequence", None)):
        ins_seq = str(ins_val)

    if sv_type == "INS":
        # Represent insertion as a single canonical insertion site with sequence length/prefix.
        first_end = variant.junctions[0][0]
        return [
            SVAdjacency.canonical(
                first_end.contig,
                first_end.position,
                "left",
                first_end.contig,
                first_end.position + 1,
                "right",
                event_class="INS",
                inserted_seq=ins_seq,
            )
        ]

    seen: dict[str, SVAdjacency] = {}
    for end_a, end_b in variant.junctions:
        if end_a.keeps not in ("left", "right") or end_b.keeps not in ("left", "right"):
            continue
        adj = SVAdjacency.canonical(
            end_a.contig,
            end_a.position,
            end_a.keeps,
            end_b.contig,
            end_b.position,
            end_b.keeps,
            event_class=sv_type,
            inserted_seq=ins_seq,
        )
        seen.setdefault(adj.key_string(), adj)
    return list(seen.values())


def _load_nanomonsv_observations(source: SVSource) -> list[SourceObservation]:
    path = Path(source.path)
    obs: list[SourceObservation] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for line_num, row in enumerate(reader, start=2):
            rec_id = (row.get("SV_ID") or f"line_{line_num}").strip()
            filt = (row.get("Is_Filter") or "PASS").strip()
            if filt and filt != "PASS":
                obs.append(
                    SourceObservation(
                        source_id=source.source_id,
                        evidence_class=source.evidence_class,
                        record_id=rec_id,
                        line_number=line_num,
                        state="unresolved",
                        reasons=(f"filtered:{filt}",),
                        adjacency=None,
                        is_baseline=source.is_baseline,
                    )
                )
                continue
            try:
                c1 = row["Chr_1"].strip()
                p1 = int(row["Pos_1"])
                d1 = row["Dir_1"].strip()
                c2 = row["Chr_2"].strip()
                p2 = int(row["Pos_2"])
                d2 = row["Dir_2"].strip()
                ins_seq = (row.get("Inserted_Seq") or "").strip()
                if ins_seq in ("---", "."):
                    ins_seq = ""
                ev_class = normalize_sv_event_class(row.get("SV_Type"))
                adj = SVAdjacency.canonical(
                    c1, p1, d1, c2, p2, d2, event_class=ev_class, inserted_seq=ins_seq
                )
                obs.append(
                    SourceObservation(
                        source_id=source.source_id,
                        evidence_class=source.evidence_class,
                        record_id=rec_id,
                        line_number=line_num,
                        state="resolved_adjacency",
                        reasons=(),
                        adjacency=adj,
                        is_baseline=source.is_baseline,
                    )
                )
            except (KeyError, ValueError) as exc:
                obs.append(
                    SourceObservation(
                        source_id=source.source_id,
                        evidence_class=source.evidence_class,
                        record_id=rec_id,
                        line_number=line_num,
                        state="invalid",
                        reasons=(str(exc),),
                        adjacency=None,
                        is_baseline=source.is_baseline,
                    )
                )
    return obs


def _literal_sv_adjacency(rec: SVSourceRecord) -> SVAdjacency | None:
    """Decode literal ACGTN sequence-resolved large DEL/INS VCF rows (e.g. Severus/Sniffles2/Delly).

    Symbolic-only parser ``parse_symbolic_alt`` returns ``None`` for sequence-resolved
    literal alleles such as ``REF=<100bp>, ALT=C`` or ``REF=N, ALT=<150bp>``.
    """
    cols = rec.original_row.split("\t")
    if len(cols) < 8:
        return None
    contig = cols[0].strip()
    try:
        pos = int(cols[1])
    except ValueError:
        return None
    if pos < 1:
        return None
    ref = cols[3].strip().upper()
    alt = (rec.interpreted_alt or cols[4]).strip().upper()
    if not ref or not alt or "," in alt:
        return None
    if not (set(ref) <= set("ACGTN") and set(alt) <= set("ACGTN")):
        return None
    info_svtype = ""
    if cols[7] != ".":
        for item in cols[7].split(";"):
            k, sep, v = item.partition("=")
            if sep and k == "SVTYPE":
                info_svtype = normalize_sv_event_class(v)
                break
    # Sequence-resolved deletion: REF is anchor + deleted bases, ALT is anchor (or shorter replacement).
    if len(ref) > len(alt) and (info_svtype == "DEL" or (len(ref) - len(alt)) >= 50):
        # Trim shared prefix bases (standard VCF anchor) conservatively.
        prefix = 0
        while prefix < len(alt) and prefix < len(ref) and ref[prefix] == alt[prefix]:
            prefix += 1
        left_retained = pos + max(0, prefix - 1)
        right_retained = pos + len(ref)
        inserted = alt[prefix:]
        return SVAdjacency.canonical(
            contig,
            left_retained,
            "left",
            contig,
            right_retained,
            "right",
            event_class="DEL",
            inserted_seq=inserted,
        )
    # Sequence-resolved insertion: ALT is anchor + inserted bases.
    if len(alt) > len(ref) and (info_svtype == "INS" or (len(alt) - len(ref)) >= 50):
        prefix = 0
        while prefix < len(ref) and prefix < len(alt) and ref[prefix] == alt[prefix]:
            prefix += 1
        anchor_pos = pos + max(0, prefix - 1)
        inserted = alt[prefix:]
        return SVAdjacency.canonical(
            contig,
            anchor_pos,
            "left",
            contig,
            anchor_pos + 1,
            "right",
            event_class="INS",
            inserted_seq=inserted,
        )
    return None


def load_sv_source_adjacencies(source: SVSource) -> list[SourceObservation]:
    """Load oriented adjacencies and explicit unresolved rows from one SVSource."""
    if source.format == "nanomonsv":
        return _load_nanomonsv_observations(source)

    assert source.sha256 is not None
    records = read_sv_source(
        source.path,
        sha256=source.sha256,
        reference_name=source.reference_name,
        profile=source.profile,
    )
    obs: list[SourceObservation] = []
    for rec in records:
        if rec.state != "resolved_adjacency" or rec.variant is None:
            literal_adj = (
                _literal_sv_adjacency(rec)
                if rec.state == "unresolved" and "not_a_resolved_structural_allele" in rec.reasons
                else None
            )
            if literal_adj is not None:
                obs.append(
                    SourceObservation(
                        source_id=source.source_id,
                        evidence_class=source.evidence_class,
                        record_id=rec.record_id,
                        line_number=rec.line_number,
                        state="resolved_adjacency",
                        reasons=(),
                        adjacency=literal_adj,
                        is_baseline=source.is_baseline,
                        source_record=rec,
                    )
                )
                continue
            obs.append(
                SourceObservation(
                    source_id=source.source_id,
                    evidence_class=source.evidence_class,
                    record_id=rec.record_id,
                    line_number=rec.line_number,
                    state=rec.state,
                    reasons=rec.reasons,
                    adjacency=None,
                    is_baseline=source.is_baseline,
                    source_record=rec,
                )
            )
            continue
        adjacencies = _adjacencies_from_vcf_record(rec)
        if not adjacencies:
            obs.append(
                SourceObservation(
                    source_id=source.source_id,
                    evidence_class=source.evidence_class,
                    record_id=rec.record_id,
                    line_number=rec.line_number,
                    state="unresolved",
                    reasons=("no_oriented_junction_extracted",),
                    adjacency=None,
                    is_baseline=source.is_baseline,
                    source_record=rec,
                )
            )
            continue
        for idx, adj in enumerate(adjacencies, 1):
            suffix = "" if len(adjacencies) == 1 else f":j{idx}"
            obs.append(
                SourceObservation(
                    source_id=source.source_id,
                    evidence_class=source.evidence_class,
                    record_id=f"{rec.record_id}{suffix}",
                    line_number=rec.line_number,
                    state="resolved_adjacency",
                    reasons=(),
                    adjacency=adj,
                    is_baseline=source.is_baseline,
                    source_record=rec,
                )
            )
    return obs


def reconcile_sv_inventory(
    sources: Sequence[SVSource],
    *,
    tolerance_bp: int = 50,
    ins_tolerance_bp: int = 50,
    unavailable_sources: Sequence[UnavailableSource] = (),
) -> dict[str, Any]:
    """Reconcile nominated SV sources using oriented, sequence-aware adjacencies.

    Baseline sources are seeded first so every non-baseline observation is
    tested against baseline oriented adjacencies as well as other expanded
    sources. Ambiguous multi-cluster matches are preserved explicitly rather
    than arbitrarily collapsed.
    """
    if isinstance(tolerance_bp, bool) or not isinstance(tolerance_bp, int) or tolerance_bp < 0:
        raise ValueError("tolerance_bp must be a nonnegative integer")
    if (
        isinstance(ins_tolerance_bp, bool)
        or not isinstance(ins_tolerance_bp, int)
        or ins_tolerance_bp < 0
    ):
        raise ValueError("ins_tolerance_bp must be a nonnegative integer")

    source_ids = [s.source_id for s in sources]
    if len(set(source_ids)) != len(source_ids):
        raise ValueError("Duplicate source_id in SV inventory sources")

    # Seed baseline sources before expanded sources for deterministic anchor representatives.
    ordered_sources = sorted(sources, key=lambda s: (not s.is_baseline, s.source_id))
    per_source_stats: list[dict[str, Any]] = []
    clusters: list[dict[str, Any]] = []
    unresolved_records: list[dict[str, Any]] = []
    ambiguous_observations: list[dict[str, Any]] = []

    for src in ordered_sources:
        observations = load_sv_source_adjacencies(src)
        state_counts = Counter(o.state for o in observations)
        per_source_stats.append(
            dict(
                source_id=src.source_id,
                evidence_class=src.evidence_class,
                is_baseline=src.is_baseline,
                caller=src.caller,
                platform=src.platform,
                culture=src.culture,
                library=src.library,
                normal_id=src.normal_id,
                reference_name=src.reference_name,
                path=str(src.path),
                sha256=src.sha256,
                source_url=src.source_url,
                license=src.license,
                profile=src.profile,
                format=src.format,
                counts=dict(sorted(state_counts.items())),
                total_observations=len(observations),
            )
        )
        for obs in observations:
            if obs.state != "resolved_adjacency" or obs.adjacency is None:
                unresolved_records.append(
                    dict(
                        source_id=obs.source_id,
                        evidence_class=obs.evidence_class,
                        is_baseline=obs.is_baseline,
                        record_id=obs.record_id,
                        line_number=obs.line_number,
                        state=obs.state,
                        reasons=list(obs.reasons),
                    )
                )
                continue

            adj = obs.adjacency
            matches: list[tuple[int, int]] = []
            for idx, cluster in enumerate(clusters):
                delta = cluster["_rep"].matches(
                    adj, tolerance_bp=tolerance_bp, ins_tolerance_bp=ins_tolerance_bp
                )
                if delta is not None:
                    matches.append((delta, idx))

            if not matches:
                clusters.append(
                    dict(
                        _rep=adj,
                        members=[dict(obs=obs, delta_bp=0, match_status="seed")],
                    )
                )
            elif len(matches) == 1:
                delta, idx = matches[0]
                clusters[idx]["members"].append(
                    dict(
                        obs=obs,
                        delta_bp=delta,
                        match_status="exact" if delta == 0 else "within_tolerance",
                    )
                )
            else:
                matches.sort(key=lambda pair: (pair[0], pair[1]))
                best_delta, best_idx = matches[0]
                candidate_keys = [clusters[idx]["_rep"].key_string() for _, idx in matches]
                clusters[best_idx]["members"].append(
                    dict(
                        obs=obs,
                        delta_bp=best_delta,
                        match_status="ambiguous_multi_match",
                        ambiguous_candidate_keys=candidate_keys,
                    )
                )
                ambiguous_observations.append(
                    dict(
                        source_id=obs.source_id,
                        record_id=obs.record_id,
                        adjacency=adj.key_string(),
                        candidate_cluster_keys=candidate_keys,
                        deltas_bp=[d for d, _ in matches],
                    )
                )

    events: list[dict[str, Any]] = []
    for cluster in clusters:
        rep: SVAdjacency = cluster["_rep"]
        members = cluster["members"]
        supporting_sources = sorted({m["obs"].source_id for m in members})
        baseline_sources = sorted({m["obs"].source_id for m in members if m["obs"].is_baseline})
        expanded_sources = sorted({m["obs"].source_id for m in members if not m["obs"].is_baseline})
        evidence_classes = sorted({m["obs"].evidence_class for m in members})
        has_ambiguous = any(m["match_status"] == "ambiguous_multi_match" for m in members)
        in_baseline = bool(baseline_sources)
        event_id = "svinv_" + _sha256(rep.key_string().encode()).hexdigest()[:16]
        events.append(
            dict(
                event_id=event_id,
                canonical_key=rep.key_string(),
                event_class=rep.event_class,
                contig_a=rep.raw_contig_a or rep.contig_a,
                pos_a=rep.pos_a,
                keeps_a=rep.keeps_a,
                contig_b=rep.raw_contig_b or rep.contig_b,
                pos_b=rep.pos_b,
                keeps_b=rep.keeps_b,
                inserted_seq_len=len(rep.inserted_seq),
                inserted_seq_prefix=rep.inserted_seq[:32],
                in_baseline=in_baseline,
                novel_to_baseline=not in_baseline,
                has_ambiguous_match=has_ambiguous,
                num_supporting_sources=len(supporting_sources),
                supporting_sources=supporting_sources,
                baseline_sources=baseline_sources,
                expanded_sources=expanded_sources,
                evidence_classes=evidence_classes,
                has_dna_benchmark_support="dna_benchmark" in evidence_classes,
                has_dna_read_support="dna_read" in evidence_classes,
                has_dna_assembly_support="dna_assembly_filtered" in evidence_classes,
                has_dna_pangenome_support="dna_pangenome_filtered" in evidence_classes,
                members=[
                    dict(
                        source_id=m["obs"].source_id,
                        evidence_class=m["obs"].evidence_class,
                        is_baseline=m["obs"].is_baseline,
                        record_id=m["obs"].record_id,
                        line_number=m["obs"].line_number,
                        delta_bp=m["delta_bp"],
                        match_status=m["match_status"],
                        event_class=m["obs"].adjacency.event_class,
                        pos_a=m["obs"].adjacency.pos_a,
                        pos_b=m["obs"].adjacency.pos_b,
                    )
                    for m in members
                ],
            )
        )

    events.sort(
        key=lambda e: (
            e["in_baseline"],
            -e["num_supporting_sources"],
            e["contig_a"],
            e["pos_a"],
            e["contig_b"],
            e["pos_b"],
        )
    )

    summary = dict(
        total_reconciled_events=len(events),
        baseline_events=sum(e["in_baseline"] for e in events),
        novel_to_baseline_events=sum(e["novel_to_baseline"] for e in events),
        novel_multi_source_events=sum(
            e["novel_to_baseline"] and e["num_supporting_sources"] >= 2 for e in events
        ),
        novel_with_assembly_support=sum(
            e["novel_to_baseline"] and e["has_dna_assembly_support"] for e in events
        ),
        novel_with_read_and_assembly_support=sum(
            e["novel_to_baseline"]
            and e["has_dna_read_support"]
            and e["has_dna_assembly_support"]
            for e in events
        ),
        unresolved_source_rows=len(unresolved_records),
        ambiguous_matches=len(ambiguous_observations),
        unavailable_sources=len(unavailable_sources),
        by_class=dict(sorted(Counter(e["event_class"] for e in events).items())),
        novel_by_class=dict(
            sorted(Counter(e["event_class"] for e in events if e["novel_to_baseline"]).items())
        ),
    )

    return dict(
        schema=SCHEMA,
        tolerance_bp=tolerance_bp,
        ins_tolerance_bp=ins_tolerance_bp,
        sources=per_source_stats,
        unavailable_sources=[asdict(u) for u in unavailable_sources],
        summary=summary,
        events=events,
        unresolved_records=unresolved_records,
        ambiguous_observations=ambiguous_observations,
    )


def write_sv_inventory_tsv(report: dict[str, Any], path: str | Path) -> Path:
    """Write a portable per-event TSV from a reconciled SV inventory report."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "event_id",
        "event_class",
        "contig_a",
        "pos_a",
        "keeps_a",
        "contig_b",
        "pos_b",
        "keeps_b",
        "inserted_seq_len",
        "in_baseline",
        "novel_to_baseline",
        "num_supporting_sources",
        "supporting_sources",
        "evidence_classes",
        "has_dna_read_support",
        "has_dna_assembly_support",
        "has_dna_pangenome_support",
        "has_ambiguous_match",
    ]
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for ev in report.get("events", ()):
            writer.writerow(
                dict(
                    event_id=ev["event_id"],
                    event_class=ev["event_class"],
                    contig_a=ev["contig_a"],
                    pos_a=ev["pos_a"],
                    keeps_a=ev["keeps_a"],
                    contig_b=ev["contig_b"],
                    pos_b=ev["pos_b"],
                    keeps_b=ev["keeps_b"],
                    inserted_seq_len=ev["inserted_seq_len"],
                    in_baseline=ev["in_baseline"],
                    novel_to_baseline=ev["novel_to_baseline"],
                    num_supporting_sources=ev["num_supporting_sources"],
                    supporting_sources=",".join(ev["supporting_sources"]),
                    evidence_classes=",".join(ev["evidence_classes"]),
                    has_dna_read_support=ev["has_dna_read_support"],
                    has_dna_assembly_support=ev["has_dna_assembly_support"],
                    has_dna_pangenome_support=ev["has_dna_pangenome_support"],
                    has_ambiguous_match=ev["has_ambiguous_match"],
                )
            )
    return out
