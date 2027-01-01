"""Prepare validated SV nominations for the existing RNA audit workflow."""

from collections.abc import Mapping
from dataclasses import asdict, dataclass
from functools import lru_cache
from typing import Any
from weakref import WeakKeyDictionary

from pyensembl import Genome
from varcode import ContigResolver
from varcode.structural_variant import Breakend
from varcode.sv_allele_parser import breakend_local_side

from .contig_resolution import resolve_reference_contig
from .dna import reverse_complement_dna
from .fusion import FusionBreakpoint, FusionReference
from .sv_rna_reconciliation import hypotheses_from_varcode
from .sv_sources import SVSourceRecord


_CONNECTION_TYPE_SIDES: dict[str, tuple[str, str]] = {
    "3to5": ("left", "right"),
    "5to3": ("right", "left"),
    "3to3": ("left", "left"),
    "5to5": ("right", "right"),
}
_STRANDS_SIDES: dict[str, tuple[str, str]] = {
    "+-": ("left", "right"),
    "-+": ("right", "left"),
    "++": ("left", "left"),
    "--": ("right", "right"),
}
_DNA_BASES = frozenset("ACGT")


@dataclass(frozen=True)
class ResolvedSVGeometry:
    """Actionable reconstruction geometry derived from a ``StructuralVariant``.

    Separates oriented paired junctions, single-breakend loci, sequence-resolved
    literal insertions, and explicit provenance limitations without mutating
    source records or fabricating unobserved DNA coordinates.
    """

    junctions: tuple[tuple[Breakend, Breakend], ...] = ()
    single_breakends: tuple[Breakend, ...] = ()
    literal_insertion_sequence: str | None = None
    limitations: tuple[str, ...] = ()

    @property
    def is_actionable(self) -> bool:
        return bool(self.junctions or self.single_breakends or self.literal_insertion_sequence)


def _info_scalar_string(info: Mapping[str, Any], key: str) -> str | None:
    value = info.get(key)
    if isinstance(value, (list, tuple)):
        if len(value) != 1:
            return None
        value = value[0]
    if not isinstance(value, str):
        return None
    stripped = value.strip()
    if not stripped or stripped == ".":
        return None
    return stripped


def _info_copy_number(info: Mapping[str, Any]) -> int | None:
    for key in ("copy_number", "CN"):
        value = info.get(key)
        if isinstance(value, (list, tuple)):
            if len(value) != 1:
                continue
            value = value[0]
        if isinstance(value, bool):
            continue
        if isinstance(value, int):
            return value
        if isinstance(value, str) and value.strip().isdigit():
            return int(value.strip())
    return None


def _inferred_breakend_sides(info: Mapping[str, Any]) -> tuple[str, str] | None:
    for key in ("connection_type", "CT"):
        raw = _info_scalar_string(info, key)
        if raw is not None:
            mapped = _CONNECTION_TYPE_SIDES.get(raw.lower())
            if mapped is not None:
                return mapped
    for key in ("STRANDS", "strands"):
        raw = _info_scalar_string(info, key)
        if raw is not None:
            token = raw.split(":", 1)[0].strip()
            mapped = _STRANDS_SIDES.get(token)
            if mapped is not None:
                return mapped
    return None


def resolve_sv_adjacencies(
    variant: Any,
    *,
    vcf_info: Mapping[str, Any] | None = None,
) -> ResolvedSVGeometry:
    """Resolve actionable breakend, insertion, or CNV reconstruction geometry.

    Supports:
    - Oriented junctions from varcode (``DEL``, ``DUP``, ``INV``, paired ``BND``)
    - Symbolic ``<TRA>`` / ``<BND>`` with ``CHR2`` + ``POS2``/``END`` using
      Delly ``CT`` (``3to5``/``5to3``/``3to3``/``5to5``) or ``STRANDS``
      (``+-``/``-+``/``++``/``--``), or evaluating candidate orientations when
      unoriented
    - Single breakends (``T.``, ``.T``, ``ACGT.``, ``.ACGT``) with known local
      retained side and RNA-discovered partner
    - Symbolic ``<INS>`` (both sequence-resolved via ``alt_assembly`` /
      ``INSSEQ`` / ``SVINSSEQ`` and RNA-discovered insertion-site events)
    - Copy-number calls (``<CN0>``/``<CN1>`` deletion, ``<CN3>+`` tandem
      duplication hypothesis, untyped ``<CNV>`` with ``end > start``; copy-
      neutral ``<CN2>`` is skipped)
    """
    merged_info: dict[str, Any] = {}
    if isinstance(vcf_info, Mapping):
        merged_info.update(vcf_info)
    variant_info = getattr(variant, "info", None)
    if isinstance(variant_info, Mapping):
        merged_info.update(variant_info)

    raw_junctions = tuple(getattr(variant, "junctions", ()) or ())
    if raw_junctions:
        if all(
            getattr(end, "keeps", None) in ("left", "right")
            for pair in raw_junctions
            for end in pair
        ):
            return ResolvedSVGeometry(junctions=raw_junctions)
        inferred = _inferred_breakend_sides(merged_info)
        resolved_pairs: list[tuple[Breakend, Breakend]] = []
        expanded_unknown = False
        for first, second in raw_junctions:
            k1 = first.keeps if first.keeps in ("left", "right") else (inferred[0] if inferred else None)
            k2 = second.keeps if second.keeps in ("left", "right") else (inferred[1] if inferred else None)
            k1_options = (k1,) if k1 in ("left", "right") else ("left", "right")
            k2_options = (k2,) if k2 in ("left", "right") else ("left", "right")
            if len(k1_options) > 1 or len(k2_options) > 1:
                expanded_unknown = True
            for s1 in k1_options:
                for s2 in k2_options:
                    pair = (first._replace(keeps=s1), second._replace(keeps=s2))
                    if pair not in resolved_pairs:
                        resolved_pairs.append(pair)
        limitations = ("unoriented_breakend_all_orientations_evaluated",) if expanded_unknown else ()
        return ResolvedSVGeometry(junctions=tuple(resolved_pairs), limitations=limitations)

    sv_type = getattr(variant, "sv_type", None)
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    end = getattr(variant, "end", start)
    if contig is None or start is None:
        return ResolvedSVGeometry()

    if sv_type == "BND":
        alt = getattr(variant, "symbolic_alt", None) or getattr(variant, "alt", None)
        local_side = breakend_local_side(alt)
        if local_side in ("left", "right"):
            return ResolvedSVGeometry(
                single_breakends=(Breakend(contig, int(start), local_side),),
                limitations=("single_breakend_partner_unplaced",),
            )
        return ResolvedSVGeometry()

    if sv_type == "INS":
        raw_seq = (
            getattr(variant, "alt_assembly", None)
            or _info_scalar_string(merged_info, "INSSEQ")
            or _info_scalar_string(merged_info, "SVINSSEQ")
        )
        literal_seq = None
        if isinstance(raw_seq, str):
            upper = raw_seq.strip().upper()
            if upper and set(upper) <= _DNA_BASES:
                literal_seq = upper
        ins_junction = (
            (Breakend(contig, int(start), "left"), Breakend(contig, int(start) + 1, "right")),
        )
        limitations = () if literal_seq else ("unresolved_insertion_sequence_rna_discovery",)
        return ResolvedSVGeometry(
            junctions=ins_junction,
            literal_insertion_sequence=literal_seq,
            limitations=limitations,
        )

    if sv_type == "CNV":
        if end is None or int(end) <= int(start):
            return ResolvedSVGeometry()
        cn = _info_copy_number(merged_info)
        if cn == 2:
            return ResolvedSVGeometry()
        del_j = (Breakend(contig, int(start), "left"), Breakend(contig, int(end) + 1, "right"))
        dup_j = (Breakend(contig, int(start) + 1, "right"), Breakend(contig, int(end), "left"))
        if cn in (0, 1):
            return ResolvedSVGeometry(junctions=(del_j,))
        if cn is not None and cn >= 3:
            return ResolvedSVGeometry(
                junctions=(dup_j,),
                limitations=("cnv_gain_tandem_duplication_hypothesis",),
            )
        return ResolvedSVGeometry(
            junctions=(del_j, dup_j),
            limitations=("untyped_cnv_deletion_and_tandem_duplication_hypotheses",),
        )

    return ResolvedSVGeometry()


@dataclass(frozen=True)
class SVSourceView:
    """One oriented nomination, in the original source contig vocabulary."""

    view_id: str
    donor: FusionBreakpoint | None
    acceptor: FusionBreakpoint | None
    regions: tuple[tuple[str, int, int], ...]
    inserted_sequence: str = ""

    def to_dict(self, reference_name: str) -> dict[str, Any]:
        """Return the audit's existing input schema, without RNA evidence."""
        return dict(
            reference_name=reference_name,
            donor=asdict(self.donor) if self.donor is not None else None,
            acceptor=asdict(self.acceptor) if self.acceptor is not None else None,
            regions=[list(region) for region in self.regions],
        )


@dataclass(frozen=True)
class PreparedSVSourceRecord:
    """Reference hypotheses and nomination views; never observed RNA or protein."""

    reference_name: str
    annotation: str
    references: tuple[FusionReference, ...]
    hypotheses: tuple[dict[str, Any], ...]
    views: tuple[SVSourceView, ...]
    limitations: tuple[str, ...]
    gene_names: tuple[str, ...]
    nominal_igv: tuple[str, ...]
    annotation_flank: int

    def reference_payload(self) -> dict[str, Any]:
        """Serialize reference models for an ordinary SV audit manifest."""
        return dict(models=[asdict(model) for model in self.references],
                    limitations=list(self.limitations), annotation=self.annotation,
                    reference_name=self.reference_name,
                    selection=f'all transcripts of genes overlapping a {self.annotation_flank}bp breakpoint window')


def breakend_to_fusion_breakpoint(end: Breakend, donor: bool) -> FusionBreakpoint:
    """Convert a retained 1-based base to the corresponding interbase boundary."""
    left = end.keeps == 'left'
    return FusionBreakpoint(end.contig, end.position if left else end.position - 1,
                            ('+' if left else '-') if donor else ('-' if left else '+'))


_REFERENCE_MODEL_CACHE_MAX_PER_GENOME = 16384
_REFERENCE_MODEL_CACHE: WeakKeyDictionary[Any, dict[tuple[str, str, str, str], tuple[FusionReference | None, str | None]]] = WeakKeyDictionary()


def _reference_model(transcript: Any, source_contig: str, reference_name: str,
                     annotation: str, *, genome: Any = None) -> tuple[FusionReference | None, str | None]:
    cache: dict[tuple[str, str, str, str], tuple[FusionReference | None, str | None]] | None = None
    cache_key: tuple[str, str, str, str] | None = None
    tx_id = getattr(transcript, "id", None)
    if genome is not None and isinstance(tx_id, str):
        try:
            cache = _REFERENCE_MODEL_CACHE.get(genome)
            if cache is None:
                cache = {}
                _REFERENCE_MODEL_CACHE[genome] = cache
            cache_key = (tx_id, source_contig, reference_name, annotation)
            cached = cache.get(cache_key)
            if cached is not None:
                return cached
        except TypeError:
            cache = None
            cache_key = None

    sequence = transcript.sequence
    upper_sequence = sequence.upper() if sequence else ""
    if not upper_sequence or not _DNA_BASES.issuperset(upper_sequence):
        result: tuple[FusionReference | None, str | None] = (
            None,
            transcript.id + ': missing_or_ambiguous_cdna',
        )
    else:
        raw_intervals = getattr(transcript, "exon_intervals", None)
        if raw_intervals is not None:
            exons = tuple(sorted((start - 1, end) for start, end in raw_intervals))
        else:
            exons = tuple(sorted((exon.start - 1, exon.end) for exon in transcript.exons))
        complete = (transcript.contains_start_codon and transcript.contains_stop_codon
                    and transcript.start_codon_complete and transcript.stop_codon_complete)
        if complete:
            try:
                result = (
                    FusionReference(
                        transcript_id=transcript.id, reference_name=reference_name, annotation=annotation,
                        contig=source_contig, strand=transcript.strand, exons=exons, sequence=upper_sequence,
                        cds_start=transcript.first_start_codon_spliced_offset,
                        cds_end=transcript.last_stop_codon_spliced_offset + 1),
                    None,
                )
            except ValueError as error:
                result = (
                    FusionReference(
                        transcript_id=transcript.id, reference_name=reference_name, annotation=annotation,
                        contig=source_contig, strand=transcript.strand, exons=exons, sequence=upper_sequence,
                    ),
                    transcript.id + ': CDS validation: ' + str(error),
                )
        else:
            result = (
                FusionReference(
                    transcript_id=transcript.id, reference_name=reference_name, annotation=annotation,
                    contig=source_contig, strand=transcript.strand, exons=exons, sequence=upper_sequence),
                None,
            )
    if cache is not None and cache_key is not None and len(cache) < _REFERENCE_MODEL_CACHE_MAX_PER_GENOME:
        cache[cache_key] = result
    return result


def prepare_sv_source_record(record: SVSourceRecord, genome: Genome,
                             resolver: ContigResolver, *, annotation: str,
                             annotation_flank: int = 10000, region_flank: int = 500,
                             geometry: ResolvedSVGeometry | None = None,
                             include_hypotheses: bool = True) -> PreparedSVSourceRecord:
    """Prepare one resolved source through the shared reference/hypothesis flow.

    Parameters
    ----------
    record : SVSourceRecord
        A resolved adjacency from ``read_sv_source``. Unresolved inputs raise
        ValueError; retain them explicitly as unassessed manifest events.
    genome : pyensembl.Genome
        Explicit annotation context; sequence downloads are the caller's concern.
    resolver : varcode.ContigResolver
        Reuse one resolver built from this genome's contigs across the inventory.
    annotation : str
        Reproducible annotation label, for example ``Ensembl 87``.
    annotation_flank, region_flank : int
        Nonnegative bases on either side of the nominated retained base, for
        transcript selection and regional RNA acquisition, respectively.
    include_hypotheses : bool
        Include DNA-effect hypotheses for comparison reports. RNA discovery
        uses the breakends and transcript models independently of those effects.
    geometry : ResolvedSVGeometry or None, optional
        Optional resolved breakend geometry overriding ``variant.junctions``
        (used for unoriented ``<TRA>``, single breakends, ``<INS>``, and
        ``<CNV>`` events).

    Returns
    -------
    PreparedSVSourceRecord
        Both orientations of every adjacency, ordinary reference models and all
        Varcode hypotheses. Missing annotation contigs remain explicit limitations
        and do not remove RNA nominations on custom, viral or decoy contigs.
        Source aliases are preserved; no liftover, RNA support or translation is
        inferred. Breakpoints remain nominal; confidence intervals are retained
        in the accompanying original source interpretation.
    """
    variant = record.variant
    if variant is None:
        raise ValueError('Preparing an SV source requires a resolved adjacency')
    if (genome.reference_name != variant.reference_name
            or resolver.reference_name != genome.reference_name):
        raise ValueError('SV source preparation assembly mismatch')
    if not annotation:
        raise ValueError('SV source preparation requires an annotation label')
    for value in (annotation_flank, region_flank):
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError('SV source flanks must be nonnegative integers')
    junctions = tuple(variant.junctions) if geometry is None else geometry.junctions
    single_breakends = () if geometry is None else geometry.single_breakends
    extra_limitations = () if geometry is None else geometry.limitations
    ends = tuple(dict.fromkeys([*(end for pair in junctions for end in pair), *single_breakends]))
    resolved = {end.contig: resolve_reference_contig(resolver, end.contig) for end in ends}
    limitations = [f'annotation_contig_unresolved:{name}: {resolution.diagnostic}'
                   for name, resolution in resolved.items() if resolution.resolved_name is None]
    limitations.extend(extra_limitations)
    transcripts: dict[str, tuple[Any, str]] = {}
    gene_names: set[str] = set()
    for end in ends:
        contig = resolved[end.contig].resolved_name
        if contig is None:
            continue
        window_genes = genome.genes_at_locus(
            contig, max(1, end.position - annotation_flank), end.position + annotation_flank
        )
        point_start = max(1, end.position - 1)
        point_end = end.position + 1
        need_point_query = annotation_flank < 1
        for gene in window_genes:
            for transcript in gene.transcripts:
                if transcript.id in transcripts and transcripts[transcript.id][1] != end.contig:
                    raise ValueError('One annotation transcript maps to conflicting source contig aliases')
                transcripts[transcript.id] = (transcript, end.contig)
            if not need_point_query and gene.name:
                g_start = getattr(gene, "start", None)
                g_end = getattr(gene, "end", None)
                if isinstance(g_start, int) and isinstance(g_end, int):
                    if g_start <= point_end and g_end >= point_start:
                        gene_names.add(gene.name)
                else:
                    need_point_query = True
        if need_point_query:
            gene_names.update(
                gene.name
                for gene in genome.genes_at_locus(contig, point_start, point_end)
                if gene.name
            )
    references = []
    for identifier in sorted(transcripts):
        transcript, source_contig = transcripts[identifier]
        model, limitation = _reference_model(
            transcript, source_contig, genome.reference_name, annotation, genome=genome
        )
        if model is not None:
            references.append(model)
        if limitation is not None:
            limitations.append(limitation)
    if not references:
        limitations.append('No usable reference transcripts in breakpoint windows; exon-anchored clip seeding unavailable')
    hypotheses = (() if not include_hypotheses or any(value.resolved_name is None for value in resolved.values()) else
                  tuple(hypotheses_from_varcode(record.for_annotation(genome, resolver).effects())))
    views = []
    for index, (first, second) in enumerate(junctions, 1):
        forward_ins = ""
        get_ins = getattr(variant, "junction_inserted_sequence", None)
        if callable(get_ins):
            try:
                raw_ins = get_ins((first, second))
            except (TypeError, ValueError):
                raw_ins = None
            if isinstance(raw_ins, str) and raw_ins and set(raw_ins.upper()) <= _DNA_BASES:
                forward_ins = raw_ins.upper()
        for orientation, (left, right) in (('forward', (first, second)), ('reverse', (second, first))):
            regions = tuple((end.contig, max(0, end.position - 1 - region_flank),
                             end.position + region_flank) for end in (left, right))
            view_ins = (
                forward_ins
                if orientation == "forward"
                else (reverse_complement_dna(forward_ins) if forward_ins else "")
            )
            views.append(SVSourceView(f'{index}-{orientation}', breakend_to_fusion_breakpoint(left, True),
                                      breakend_to_fusion_breakpoint(right, False), regions,
                                      inserted_sequence=view_ins))
    for index, end in enumerate(single_breakends, 1):
        region = ((end.contig, max(0, end.position - 1 - region_flank), end.position + region_flank),)
        views.append(SVSourceView(f'single-{index}-donor', breakend_to_fusion_breakpoint(end, True), None, region))
        views.append(SVSourceView(f'single-{index}-acceptor', None, breakend_to_fusion_breakpoint(end, False), region))
    return PreparedSVSourceRecord(genome.reference_name, annotation, tuple(references), hypotheses,
                                  tuple(views), tuple(limitations), tuple(sorted(gene_names)),
                                  tuple(dict.fromkeys(f'{end.contig}:{end.position}-{end.position}' for end in ends)),
                                  annotation_flank)


def annotation_label(genome) -> str:
    """Return a concise reproducible annotation label for ``genome``."""
    release = getattr(genome, "release", None)
    if release is not None:
        return f"Ensembl {release}"
    ref_name = getattr(genome, "reference_name", None)
    return str(ref_name) if ref_name else "unknown"


@lru_cache(maxsize=64)
def _cached_bam_contig_resolver(
    references: tuple[str, ...],
    reference_name: str | None,
) -> ContigResolver:
    return ContigResolver(references, reference_name=reference_name)


def build_bam_contig_resolver(alignment_file, genome) -> ContigResolver | None:
    """Build a ``ContigResolver`` over ``alignment_file.references`` when available."""
    references = getattr(alignment_file, "references", None)
    if not references:
        return None
    ref_tuple = tuple(str(ref) for ref in references)
    return _cached_bam_contig_resolver(
        ref_tuple,
        getattr(genome, "reference_name", None),
    )


def resolve_bam_contig(contig: str, bam_resolver: ContigResolver | None) -> str | None:
    """Resolve ``contig`` to a BAM header contig name, or None when absent."""
    if bam_resolver is None:
        return contig
    return resolve_reference_contig(bam_resolver, contig).resolved_name


def resolve_transcripts(transcript_ids, genome) -> tuple[Any, ...]:
    """Resolve Ensembl transcript IDs against ``genome``, deduplicating version suffixes."""
    transcripts = []
    seen = set()
    for tid in transcript_ids or ():
        base_tid = str(tid).split(".")[0]
        if base_tid in seen:
            continue
        seen.add(base_tid)
        try:
            transcripts.append(genome.transcript_by_id(base_tid))
        except Exception:
            continue
    return tuple(transcripts)


def sv_variant_for_result(record: SVSourceRecord, genome, resolver: ContigResolver):
    """Return a genome-bound StructuralVariant for ``IsovarResult`` and ``DataFrameBuilder``."""
    try:
        return record.for_annotation(genome, resolver)
    except Exception:
        return record.variant


def adapt_prepared_references(
    prepared_references,
    bam_resolver: ContigResolver | None,
    transcript_id_whitelist=None,
) -> list[FusionReference]:
    """Resolve prepared reference transcript contigs to BAM header names once per event."""
    refs: list[FusionReference] = []
    contig_cache: dict[str, str | None] = {}
    for model in prepared_references:
        if transcript_id_whitelist is not None and model.transcript_id not in transcript_id_whitelist:
            continue
        model_contig = model.contig
        if model_contig in contig_cache:
            bam_contig = contig_cache[model_contig]
        else:
            bam_contig = resolve_bam_contig(model_contig, bam_resolver)
            contig_cache[model_contig] = bam_contig
        if bam_contig is None:
            continue
        refs.append(model.with_contig(bam_contig))
    return refs
