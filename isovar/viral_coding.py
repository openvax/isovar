"""Apply ORFdata coding references to observed RNA without donating sequence."""

from hashlib import sha256
from pathlib import Path
from typing import Any

import orfdata
from orfdata import TranscriptORF
from orfdata.rna import SourceRNA
from orfdata.viral import viral_orfs, viral_references
from varcode import ContigResolver

from .antigen_reference import contig_in_reference
from .rna_path_geometry import reverse_path


def viral_coding_references(genome, contigs):
    """Load exact-sequence ORFdata models and report unavailable coverage."""
    available = {ref.sequence_sha256: ref for ref in viral_references()}
    fasta = genome.fasta
    resolver = ContigResolver(fasta.keys(), reference_name=genome.reference_name)
    models, coverage = [], []
    for contig in contigs:
        fasta_contig = contig_in_reference(contig, resolver)
        sequence = str(fasta[fasta_contig]).upper()
        fingerprint = sha256(sequence.encode("ascii")).hexdigest()
        source = available.get(fingerprint)
        row = dict(contig=contig, sequence_sha256=fingerprint,
                   status="available" if source else "unavailable",
                   reason=None if source else "no_sequence_qualified_ORFdata_reference")
        if source:
            loaded = viral_orfs(sequence, contig=contig)
            models.extend(loaded)
            row.update(reference=source.to_dict(), coding_models=len(loaded))
        else:
            row["coding_models"] = 0
        coverage.append(row)
    return models, dict(provider="orfdata", version=orfdata.__version__, contigs=coverage,
                        scope="source_CDS_subset_not_complete_transcript_annotation")


def model_coding_positions(model) -> list[tuple[str, int, str]]:
    """Return 0-based oriented genomic positions for each coding base of ``model``.

    Follows ``model._rna_offsets`` when present so programmed ribosomal
    frameshifts (re-read bases for ``-1``/``-2`` or skipped bases for ``+1``/``+2``)
    produce exact codon-aligned reference coordinates before and after the shift.
    """
    rna_offsets = model.__dict__.get("_rna_offsets")
    if rna_offsets is None:
        rna_offsets = range(model.start, model.end)
    genomic = model.genomic_positions
    contig = model.transcript.contig
    strand = model.transcript.strand
    return [(contig, genomic[offset] - 1, strand) for offset in rna_offsets]


def _rna_rel_to_coding_offset(
    rel: int,
    applied_frameshifts: list[tuple[int, int]],
) -> int:
    """Convert an observed RNA offset (relative to ``query``) into coding-sequence offset."""
    shift_before = 0
    for obs_fs_offset, shift in applied_frameshifts:
        fs_rna_rel = obs_fs_offset + shift_before
        if rel >= fs_rna_rel + shift:
            shift_before += shift
        else:
            break
    return rel - shift_before


def project_viral_coding_exceptions(
    model,
    coding_positions: list[tuple[str, int, str]],
    observed_sequence: str,
    observed_positions: list[tuple[str, int, str] | None],
    query: int,
    anchor_codon: int,
) -> tuple[list[tuple[int, int]], dict[int, str], list[dict[str, Any]]]:
    """Project programmed frameshifts, decoded stops, and recoding events onto observed RNA.

    Returns ``(applied_frameshifts, applied_recoded, exceptions)``. Never invents
    a frameshift or readthrough event when the slippage site or recoded stop codon
    is uncovered or disrupted in the observed RNA path.
    """
    obs_len = len(observed_positions)
    pos_triplet_to_rel: dict[tuple[tuple[str, int, str] | None, ...], int] = {}
    for rel in range(obs_len - query - 2):
        trip = tuple(observed_positions[query + rel : query + rel + 3])
        if None not in trip and trip not in pos_triplet_to_rel:
            pos_triplet_to_rel[trip] = rel

    ref_pos_to_max_idx: dict[tuple[str, int, str], int] = {}
    for idx, pos in enumerate(coding_positions):
        ref_pos_to_max_idx[pos] = idx
    max_observed_ref_idx = max(
        (ref_pos_to_max_idx[p] for p in observed_positions[query:] if p in ref_pos_to_max_idx),
        default=-1,
    )

    applied_frameshifts: list[tuple[int, int]] = []
    applied_recoded: dict[int, str] = {}
    exceptions: list[dict[str, Any]] = []
    anchor_offset = 3 * anchor_codon

    # 1. Programmed ribosomal frameshifts (-2, -1, +1, +2)
    cumulative_shift = 0
    for fs_offset, shift in sorted(getattr(model, "frameshifts", ()) or ()):
        if fs_offset <= anchor_offset:
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    shift=shift,
                    status="upstream_of_observed_anchor",
                )
            )
            continue
        if fs_offset < 3 or fs_offset + 3 > len(coding_positions):
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    shift=shift,
                    status="altered_at_slippage_site",
                )
            )
            continue
        pre_triplet = tuple(coding_positions[fs_offset - 3 : fs_offset])
        post_triplet = tuple(coding_positions[fs_offset : fs_offset + 3])
        pre_rel = pos_triplet_to_rel.get(pre_triplet)
        if pre_rel is None:
            status = "uncovered" if max_observed_ref_idx < fs_offset else "altered_at_slippage_site"
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    shift=shift,
                    status=status,
                )
            )
            continue
        pre_end_rel = pre_rel + 3
        obs_fs_offset = pre_end_rel - cumulative_shift
        post_rel = pre_end_rel + shift
        if query + post_rel + 3 > obs_len:
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    shift=shift,
                    status="uncovered",
                )
            )
            continue
        obs_post_triplet = tuple(observed_positions[query + post_rel : query + post_rel + 3])
        if obs_fs_offset > 0 and obs_fs_offset % 3 == 0 and post_rel >= 0 and obs_post_triplet == post_triplet:
            applied_frameshifts.append((obs_fs_offset, shift))
            cumulative_shift += shift
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    observed_coding_offset=obs_fs_offset,
                    shift=shift,
                    status="applied",
                )
            )
        else:
            exceptions.append(
                dict(
                    kind="programmed_frameshift",
                    reference_coding_offset=fs_offset,
                    shift=shift,
                    status="altered_at_slippage_site",
                )
            )

    # 2. Decoded internal stop codons (stop readthrough / selenocysteine)
    stop_codons = {codon for codon, aa in model.genetic_code.codons.items() if aa == "*"}
    for ref_codon_idx, ref_codon, residue in getattr(model, "decoded_stop_codons", ()) or ():
        if ref_codon_idx < anchor_codon:
            exceptions.append(
                dict(
                    kind="decoded_stop_codon",
                    reference_codon_index=ref_codon_idx,
                    codon=ref_codon,
                    residue=residue,
                    status="upstream_of_observed_anchor",
                )
            )
            continue
        ref_start = 3 * ref_codon_idx
        if ref_start + 3 > len(coding_positions):
            continue
        ref_triplet = tuple(coding_positions[ref_start : ref_start + 3])
        rel = pos_triplet_to_rel.get(ref_triplet)
        if rel is None:
            status = "uncovered" if max_observed_ref_idx < ref_start + 2 else "altered_at_recoded_codon"
            exceptions.append(
                dict(
                    kind="decoded_stop_codon",
                    reference_codon_index=ref_codon_idx,
                    codon=ref_codon,
                    residue=residue,
                    status=status,
                )
            )
            continue
        obs_c_off = _rna_rel_to_coding_offset(rel, applied_frameshifts)
        obs_codon = observed_sequence[query + rel : query + rel + 3].upper()
        if obs_c_off >= 0 and obs_c_off % 3 == 0:
            obs_codon_idx = obs_c_off // 3
            if obs_codon in stop_codons:
                applied_recoded[obs_codon_idx] = residue
                exceptions.append(
                    dict(
                        kind="decoded_stop_codon",
                        reference_codon_index=ref_codon_idx,
                        observed_codon_index=obs_codon_idx,
                        codon=obs_codon,
                        residue=residue,
                        status="applied",
                    )
                )
            else:
                exceptions.append(
                    dict(
                        kind="decoded_stop_codon",
                        reference_codon_index=ref_codon_idx,
                        observed_codon_index=obs_codon_idx,
                        codon=obs_codon,
                        residue=residue,
                        status="sense_codon_in_observed_rna",
                    )
                )
        else:
            exceptions.append(
                dict(
                    kind="decoded_stop_codon",
                    reference_codon_index=ref_codon_idx,
                    codon=obs_codon,
                    residue=residue,
                    status="out_of_frame_in_observed_rna",
                )
            )

    # 3. Other explicit ORFdata RecodingEvents (e.g. ribosome skipping, RNA edits)
    handled_kinds = {"programmed_frameshift", "decoded_stop_codon", "selenocysteine", "stop_readthrough"}
    for event in getattr(model, "recoding_events", ()) or ():
        if event.kind in handled_kinds:
            continue
        exceptions.append(
            dict(
                kind=event.kind,
                reference_coding_offset=event.coding_offset,
                shift=event.shift,
                codon_index=event.codon_index,
                codon=event.codon,
                residue=event.residue,
                cis_element=event.cis_element,
                source=event.source,
                status="unmodeled_exception",
            )
        )

    return applied_frameshifts, applied_recoded, exceptions


def project_viral_mature_products(
    model,
    coding_positions: list[tuple[str, int, str]],
    predicted: TranscriptORF,
    observed_positions: list[tuple[str, int, str] | None],
) -> list[dict[str, Any]]:
    """Project precursor polyprotein ``ProteinProduct`` cleavages onto observed RNA translation.

    Never fabricates amino acids beyond observed RNA coverage. Distinguishes
    ``complete_product``, ``partial_product``, and ``truncated_by_early_stop``.
    """
    products = tuple(getattr(model, "products", ()) or ())
    if not products:
        return []
    protein = predicted.protein_sequence
    if not protein:
        return []
    pred_offsets = predicted.__dict__.get("_rna_offsets")
    if pred_offsets is None:
        pred_offsets = tuple(range(predicted.start, predicted.end))

    obs_triplet_to_aa: dict[tuple[tuple[str, int, str] | None, ...], int] = {}
    for aa_idx in range(len(protein)):
        base_idx = 3 * aa_idx
        if base_idx + 3 > len(pred_offsets):
            break
        trip = tuple(observed_positions[pred_offsets[base_idx + j]] for j in range(3))
        if None not in trip and trip not in obs_triplet_to_aa:
            obs_triplet_to_aa[trip] = aa_idx

    num_ref_aa = len(model.protein_sequence)
    ref_triplets = [
        tuple(coding_positions[3 * i : 3 * i + 3])
        for i in range(min(num_ref_aa, len(coding_positions) // 3))
    ]

    projected: list[dict[str, Any]] = []
    for prod in products:
        if prod.start < 0 or prod.end > len(ref_triplets) or prod.start >= prod.end:
            continue
        ref_aa = model.protein_sequence[prod.start : prod.end]
        obs_start = obs_triplet_to_aa.get(ref_triplets[prod.start])
        obs_end_last = obs_triplet_to_aa.get(ref_triplets[prod.end - 1])
        if obs_start is not None and obs_end_last is not None and obs_start <= obs_end_last:
            slice_lo, slice_hi = obs_start, obs_end_last + 1
            prod_aa = protein[slice_lo:slice_hi]
            status = "complete_product"
            matches_ref: bool | None = prod_aa == ref_aa
        else:
            matching_aa = [
                obs_triplet_to_aa[ref_triplets[i]]
                for i in range(prod.start, prod.end)
                if ref_triplets[i] in obs_triplet_to_aa
            ]
            if not matching_aa:
                continue
            slice_lo = min(matching_aa)
            last_matched = max(matching_aa)
            if obs_end_last is None:
                # Preserve frameshift / mutant tails up to the next downstream
                # reference cleavage boundary (or observed translation end) (#1062).
                next_ref_aa = next(
                    (
                        obs_triplet_to_aa[ref_triplets[i]]
                        for i in range(prod.end, len(ref_triplets))
                        if ref_triplets[i] in obs_triplet_to_aa
                        and obs_triplet_to_aa[ref_triplets[i]] > last_matched
                    ),
                    None,
                )
                slice_hi = next_ref_aa if next_ref_aa is not None else len(protein)
            else:
                slice_hi = last_matched + 1
            prod_aa = protein[slice_lo:slice_hi]
            if (
                obs_start is not None
                and obs_end_last is None
                and predicted.stop_complete
                and slice_hi == len(protein)
            ):
                status = "truncated_by_early_stop"
                matches_ref = False
            else:
                status = "partial_product"
                matches_ref = None
        projected.append(
            dict(
                product_id=prod.product_id,
                name=prod.name,
                kind=prod.kind,
                precursor_protein_id=model.orf_id,
                precursor_start=slice_lo,
                precursor_end=slice_hi,
                amino_acids=prod_aa,
                reference_amino_acids=ref_aa,
                status=status,
                matches_reference=matches_ref,
                source=prod.source,
            )
        )
    return projected


def annotate_viral_coding_architecture(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Annotate overlapping CDS and polycistronic co-predictions on each orientation."""
    for row in rows:
        row["overlapping_coding_ids"] = []
        row["polycistronic_coding_ids"] = []
    for i, left in enumerate(rows):
        for j, right in enumerate(rows):
            if i == j or left["orientation"] != right["orientation"]:
                continue
            if max(left["query_start"], right["query_start"]) < min(
                left["query_end"], right["query_end"]
            ):
                left["overlapping_coding_ids"].append(right["id"])
            else:
                left["polycistronic_coding_ids"].append(right["id"])
    for row in rows:
        row["overlapping_coding_ids"] = sorted(set(row["overlapping_coding_ids"]))
        row["polycistronic_coding_ids"] = sorted(set(row["polycistronic_coding_ids"]))
    return rows


def _reference_path_status(observed, reference_positions, positions_by_coord):
    matches = [q for q, p in enumerate(observed) if p in positions_by_coord]
    if not matches:
        return "unplaced"
    first, last = matches[0], matches[-1]
    span = last - first + 1
    obs_slice = list(observed[first : last + 1])
    for low in positions_by_coord[observed[first]]:
        high = low + span - 1
        if high >= len(reference_positions):
            continue
        if obs_slice != reference_positions[low : high + 1]:
            continue
        if high < len(reference_positions) - 1 and last < len(observed) - 1:
            continue
        return "compatible_at_observed_positions"
    return "altered"


def viral_coding_predictions(sequence_id, sequence, positions, models):
    """Translate observed RNA from source-placed frames, preserving viral coding exceptions.

    Handles standard CDSs, spliced viral CDSs, overlapping reading frames,
    polycistronic viral transcripts, non-ATG source start codons, programmed
    ribosomal frameshifts (``-2``/``-1``/``+1``/``+2``), decoded internal stop
    codons (readthrough / selenocysteine), and cleaved mature polyprotein
    products from ORFdata ``TranscriptORF`` models. Unmodeled ``RecodingEvent``
    entries remain explicitly flagged under ``coding_exceptions``.

    Source association anchors a frame; it does not establish a complete
    source transcript, the actual RNA strand, initiation or protein expression.
    Alternative splice/indel paths remain marked rather than assigned the
    source's original protein. Both orientations are considered explicitly.
    """
    readings: dict[tuple[Any, ...], dict[str, Any]] = {}
    size = len(sequence)
    reverse_sequence, reverse_positions = reverse_path(sequence, positions)
    views = [("+", sequence, list(positions)),
             ("-", reverse_sequence, list(reverse_positions))]
    models_by_locus: dict[tuple[str, str], list[Any]] = {}
    for model in models:
        models_by_locus.setdefault((model.transcript.contig, model.transcript.strand), []).append(model)
    for orientation, observed_sequence, observed_positions in views:
        observed_loci = {(p[0], p[2]) for p in observed_positions if p is not None}
        matching_models = [
            model
            for locus in observed_loci
            for model in models_by_locus.get(locus, ())
        ]
        for model in matching_models:
            coding_positions = model_coding_positions(model)
            num_codons = len(coding_positions) // 3
            anchorable_codons = num_codons - (1 if model.stop_complete else 0)
            codon_by_triplet: dict[tuple[tuple[str, int, str], ...], int] = {}
            for k in range(anchorable_codons):
                trip = tuple(coding_positions[3 * k : 3 * k + 3])
                if trip not in codon_by_triplet:
                    codon_by_triplet[trip] = k

            positions_by_coord: dict[tuple[str, int, str], list[int]] = {}
            for i, p in enumerate(coding_positions):
                positions_by_coord.setdefault(p, []).append(i)
            for query in range(size - 2):
                triplet = tuple(observed_positions[query : query + 3])
                anchor_codon = codon_by_triplet.get(triplet)
                if anchor_codon is None:
                    continue
                offset = 3 * anchor_codon
                complete_start = (
                    anchor_codon == 0
                    and bool(model.start_complete)
                    and observed_sequence[query : query + 3].upper() == model.start_codon
                )
                applied_frameshifts, applied_recoded, exceptions = project_viral_coding_exceptions(
                    model,
                    coding_positions,
                    observed_sequence,
                    observed_positions,
                    query,
                    anchor_codon,
                )
                rna = SourceRNA(
                    id=sequence_id + ":" + orientation,
                    sequence=observed_sequence,
                    reference=model.context,
                    source="Isovar observed RNA path",
                    biotype="observed_RNA_fragment",
                )
                predicted = TranscriptORF.at(
                    rna,
                    query,
                    orf_id=sequence_id + ":" + model.orf_id + ":" + orientation,
                    source="Observed RNA; frame anchored by " + model.source,
                    start_codon=model.start_codon if complete_start else None,
                    recoded=applied_recoded or None,
                    translation_table=model.genetic_code.table_id,
                    start_complete=complete_start,
                    frameshifts=applied_frameshifts or None,
                )
                end = predicted.end
                protein = predicted.protein_sequence
                if not protein:
                    break
                low, high = (query, end) if orientation == "+" else (size - end, size - query)
                fs_key = tuple(applied_frameshifts)
                recoded_key = tuple(sorted(applied_recoded.items()))
                nonstandard_start = (
                    model.start_codon
                    if complete_start and model.start_codon not in model.genetic_code.start_codons
                    else None
                )
                key = (
                    low,
                    high,
                    orientation,
                    protein,
                    complete_start,
                    predicted.stop_complete,
                    fs_key,
                    recoded_key,
                    nonstandard_start,
                )
                identifier = "isovar_viral_orf_" + sha256(repr((sequence_id, key)).encode()).hexdigest()[:24]
                row = readings.setdefault(
                    key,
                    dict(
                        id=identifier,
                        query_start=low,
                        query_end=high,
                        orientation=orientation,
                        amino_acids=protein,
                        coding_sequence=predicted.coding_sequence,
                        complete_start=complete_start,
                        observed_stop=predicted.stop_complete,
                        status="complete_CDS" if complete_start and predicted.stop_complete else "partial_CDS",
                        translation_table=model.genetic_code.table_id,
                        evidence="reference_anchored_prediction_from_observed_RNA",
                        applied_frameshifts=[list(fs) for fs in applied_frameshifts],
                        applied_recoded={str(k): v for k, v in sorted(applied_recoded.items())},
                        start_codon=model.start_codon if complete_start else None,
                        coding_exceptions=[],
                        mature_products=[],
                        reference_orfs=[],
                    ),
                )
                pred_rna_offsets = predicted.__dict__.get("_rna_offsets") or tuple(range(query, end))
                obs_coding_positions = [observed_positions[idx] for idx in pred_rna_offsets]
                association = dict(
                    protein_id=model.orf_id,
                    gene_name=model.gene_name,
                    source=model.source,
                    reference_context=model.context.to_dict(),
                    reference_key=model.context.key,
                    coding_blocks=[list(block) for block in model.coding_blocks],
                    reference_amino_acids=model.protein_sequence,
                    protein_matches_reference=(protein == model.protein_sequence)
                    if complete_start and predicted.stop_complete
                    else None,
                    anchor=dict(
                        query_offset=query,
                        reference_coding_offset=offset,
                        coordinates="0-based-oriented-RNA",
                    ),
                    coding_path=_reference_path_status(
                        obs_coding_positions, coding_positions, positions_by_coord
                    ),
                    start_status="observed_source_start"
                    if complete_start
                    else "source_start_altered"
                    if offset == 0
                    else "source_start_uncovered",
                    stop_status=(
                        "source_stop"
                        if obs_coding_positions[-3:] == coding_positions[-3:]
                        else "alternative_stop"
                    )
                    if predicted.stop_complete
                    else "stop_uncovered_or_lost",
                )
                row["reference_orfs"].append(association)
                for exc in exceptions:
                    tagged = dict(exc, reference_protein_id=model.orf_id)
                    if tagged not in row["coding_exceptions"]:
                        row["coding_exceptions"].append(tagged)
                for prod_row in project_viral_mature_products(
                    model, coding_positions, predicted, observed_positions
                ):
                    if prod_row not in row["mature_products"]:
                        row["mature_products"].append(prod_row)
                break
    ordered = sorted(
        readings.values(),
        key=lambda row: (row["query_start"], row["query_end"], row["orientation"], row["amino_acids"]),
    )
    return annotate_viral_coding_architecture(ordered)


def write_viral_proteins(result, path, *, min_amino_acids=8, include_mature_products=False):
    """Export complete and partial predicted coding products with explicit status.

    Parameters
    ----------
    result : dict
        Result from ``reconstruct_viral_sequences``.
    path : str or pathlib.Path
        Output protein FASTA, empty when no coding products meet ``min_amino_acids``.
    min_amino_acids : int, optional
        Minimum amino-acid length to write to FASTA (default 8). Shorter coding
        fragments remain in ``result["sequences"][...]["coding"]``.
    include_mature_products : bool, optional
        When True, also export projected polyprotein mature cleavage products
        from ``coding["mature_products"]`` meeting ``min_amino_acids``.
    """
    if type(min_amino_acids) is not int or min_amino_acids < 1:
        raise ValueError("min_amino_acids must be a positive integer")
    with Path(path).open("w") as handle:
        for sequence in result["sequences"]:
            supporting = sequence.get("supporting_fragments", 0)
            for coding in sequence["coding"]:
                amino_acids = coding["amino_acids"]
                if len(amino_acids) >= min_amino_acids:
                    sources = ",".join(sorted({r["protein_id"] for r in coding["reference_orfs"]}))
                    handle.write(
                        ">%s sequence_id=%s status=%s orientation=%s length=%d supporting_fragments=%d reference_ORF_anchors=%s\n%s\n"
                        % (
                            coding["id"],
                            sequence["id"],
                            coding["status"],
                            coding["orientation"],
                            len(amino_acids),
                            supporting,
                            sources,
                            amino_acids,
                        )
                    )
                if include_mature_products:
                    for product in coding.get("mature_products", ()):
                        prod_aa = product["amino_acids"]
                        if len(prod_aa) < min_amino_acids:
                            continue
                        handle.write(
                            ">%s:%s sequence_id=%s status=%s kind=%s orientation=%s length=%d supporting_fragments=%d precursor=%s\n%s\n"
                            % (
                                coding["id"],
                                product["product_id"],
                                sequence["id"],
                                product["status"],
                                product["kind"],
                                coding["orientation"],
                                len(prod_aa),
                                supporting,
                                product["precursor_protein_id"],
                                prod_aa,
                            )
                        )
