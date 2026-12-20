"""Source-separated landscapes and sequence exemplars from cohort results."""

import csv
import gzip
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from html import escape
from pathlib import Path
from typing import Any

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.platypus import (
    Flowable,
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from .json_files import read_json
from .protein_reporting import best_supported_translation, protein_comparison_status
from .protein_window_comparison import aligned_protein_columns
from .rna_evidence import content_identifier
from .sv_rna_audit import file_sha256, write_json
from .sv_rna_relations import ADJACENCY_JOIN_RELATIONS

INK = "#223743"
MUTANT = "#d26928"
GERMLINE = "#773f9c"
COSOMATIC = "#187eaa"
UNKNOWN = "#687780"
TEAL = "#128681"
PALE = "#edf4f4"


def _counts(row):
    event = row["protein_hypotheses"]["events"][0]
    return event, event["allele_support"]["alt"]["fragments"]


def _provenance_rows(value: object, label: str = "Source") -> list[tuple[str, str]]:
    """Flatten presentation metadata without dumping a nested JSON paragraph.

    Full values remain in the native receipt. Checksum display uses the same
    16-character identifiers as the report's input inventory; paths and URLs
    remain visible. Tables may split between rows across pages.
    """
    if isinstance(value, dict) and value:
        return [row for key, child in sorted(value.items(), key=lambda item: str(item[0]))
                for row in _provenance_rows(child, str(key) if label == "Source" else label + " / " + str(key))]
    if isinstance(value, (list, tuple)) and value:
        if all(not isinstance(item, (dict, list, tuple)) for item in value) and len(value) <= 4:
            return [(label, ", ".join(str(item) for item in value))]
        return [row for index, child in enumerate(value, 1)
                for row in _provenance_rows(child, label + " / " + str(index))]
    text = str(value) if value is not None else "Not supplied"
    field = label.rsplit(" / ", 1)[-1].lower()
    checksum = field in {"sha256", "sha-256", "sha_256"} or field.endswith("_sha256")
    if checksum and len(text) == 64 and all(character in "0123456789abcdefABCDEF" for character in text):
        text = text[:16] + " (SHA-256 prefix)"
    return [(label, text)]


def _unframed_rna_description(event: dict) -> str:
    """Explain retained local RNA separately from missing coding products."""
    assessment = event.get("rna_assessment")
    if assessment is None:
        return "Local RNA assembly outcomes were not recorded in this result."
    candidates = assessment["rna_candidates"]
    if candidates:
        longest = max(len(row["sequence"]) for row in candidates)
        text = (f"{len(candidates)} local ALT RNA contexts retained; longest {longest} nt. "
                "These are alternative contexts from the same reads, not independent molecules. ")
    else:
        text = ("No ALT observations supplied. " if assessment["assembly_state"] == "no_alt_reads" else
                "ALT observations did not yield RNA passing the configured coverage and assembly policy. ")
    reasons = {
        "no_coding_reference_context": "No usable ordinary-CDS frame was supplied at this allele.",
        "no_reference_path_compatible_reads": "Observed RNA paths conflict with every supplied coding transcript path.",
        "no_retained_compatible_rna": "No coding-path-compatible RNA context passed the assembly policy.",
        "no_retained_rna_frame_match": "No retained RNA context passed the reference-frame matching policy.",
        "rna_frame_candidates": "Frame candidates exist before protein selection; no protein survived selection.",
        "no_alt_reads": "No protein frame was assessed.",
    }
    return text + reasons[assessment["frame_state"]]


def _ncorf_count(counts: Counter, key: str) -> str:
    """Display observed outcomes without turning unassessed scope into zero."""
    assessed, value = counts["nc_catalogue_assessed"], counts[key]
    if not assessed:
        return f"{value:,} (scope unknown)" if value else "Not assessed"
    return f"{value:,}" if assessed == counts["nominated"] else f"{value:,} (partial)"


def _ncorf_scope_description(counts: Counter) -> str:
    """Describe catalogue overlap and binding scope independently of RNA depth."""
    assessed = counts["nc_catalogue_assessed"]
    if not assessed:
        return "ncORF catalogue assessment was not available; overlap and changed-ncORF screening remain unassessed. "
    return (f"ncORF catalogue overlap evaluated for {assessed:,}/{counts['nominated']:,} nominations; "
            f"{counts['nc_overlap']:,} overlap coding blocks. "
            f"{counts['nc_unresolved_models']:,} overlapping model bindings remain unresolved. ")


def _collect(result, highlights=()):
    counts, categories, depths = Counter(), Counter(), defaultdict(list)
    examples = defaultdict(list)
    if result.get("status") not in ("completed", "completed_with_errors", "in_progress"):
        return counts, categories, depths, examples
    path = Path(result["output"]) / result["results"]
    if file_sha256(path) != result["result_sha256"]:
        raise ValueError("Report input digest mismatch: " + str(path))
    counts["nominated"] = result["nominated_alleles"]
    with gzip.open(path, "rt") as stream:
        for line in stream:
            row = json.loads(line)
            counts["processed"] += 1
            if row["status"] != "assessed":
                counts["unresolved_chromosomes" if row["status"] == "unresolved_chromosome" else "errors"] += 1
                continue
            event, alt = _counts(row)
            category = row["category"]
            counts["dna_categorized"] += row.get("annotation", {}).get("category") == category
            categories[category] += 1
            depths[category].append(alt)
            counts["alt"] += alt > 0
            counts["alt20"] += alt >= 20
            proteins = event["protein_hypotheses"]
            counts["protein"] += bool(proteins)
            counts["exon"] += row["exon_overlap"]
            changed = [p for p in proteins if protein_comparison_status(p, focal=True) == "amino_acid_divergent"]
            context_states = Counter(protein_comparison_status(p) for p in proteins)
            for state, count in context_states.items():
                counts[state + "_contexts"] += count
                counts[state + "_calls"] += bool(count)
            counts["origin_conflicts"] += bool(row["nomination"].get("origin_conflict"))
            counts["changed_protein"] += bool(changed) and not row["nomination"].get("origin_conflict", False)
            eligible = not row["nomination"].get("origin_conflict", False)
            counts["changed_protein_span20"] += eligible and any(
                t["coding_support"]["allele_observation_span_support"]["fragments"] >= 20
                for protein in changed for t in protein["translations"]
                if t["reference_comparison"]["focal_amino_acid_change"])
            counts["changed_protein_single20"] += eligible and any(
                t["coding_support"]["single_read_span_support"]["fragments"] >= 20
                for protein in changed for t in protein["translations"]
                if t["reference_comparison"]["focal_amino_acid_change"])
            nc_scope = row.get("nc_orfs", {})
            nc = nc_scope.get("result")
            catalog_assessed = (nc_scope.get("status") in ("assessed", "no_alt_reads")
                                and nc_scope.get("overlapping_models") is not None)
            counts["nc_catalogue_assessed"] += catalog_assessed
            counts["nc_overlap"] += catalog_assessed and bool(nc_scope["overlapping_models"])
            counts["nc_unresolved_models"] += len(nc_scope.get("unresolved_models", []))
            changed_nc = [p for p in nc["protein_candidates"] if p["focal_amino_acid_change"]] if nc else []
            counts["changed_nc"] += bool(changed_nc) and not row["nomination"].get("origin_conflict", False)
            counts["changed_nc_span20"] += eligible and any(
                p["coding_support"]["allele_observation_span_support"]["fragments"] >= 20 for p in changed_nc)
            # The full export keeps witnesses and every alternative. Exemplar
            # selection needs only the selected protein/translation, not its
            # potentially large evidence-set ledger.
            chosen = next(iter(changed), proteins[0] if proteins else None)
            compact_proteins = []
            if chosen:
                best = best_supported_translation(chosen)
                compact_proteins = [dict(chosen, translations=[best],
                    model_comparison_status=protein_comparison_status(chosen),
                    model_focal_comparison_status=protein_comparison_status(chosen, focal=True),
                    model_translation_count=len(chosen["translations"]))]
            displayed = dict(row, protein_hypotheses=dict(events=[dict(
                event, protein_hypotheses=compact_proteins)]), nc_orfs={})
            v = row['nomination']
            key = f"{str(v['contig']).removeprefix('chr')}:{v['start']}:{v['ref']}>{v['alt']}"
            if key in highlights:
                examples['Highlighted loci'].append((alt, displayed, None))
            if alt:
                examples["Normal-call overlap" if row["nomination"].get("origin_conflict") else
                         category if changed else "ALT without changed protein"].append((alt, displayed, None))
            if changed_nc:
                candidate = max(changed_nc, key=lambda p: (
                    p["coding_support"]["allele_observation_span_support"]["fragments"],
                    p["coding_support"]["minimum_fragment_depth"]))
                reference = next(m["reference"] for m in nc["models"]
                                 if m["model_id"] == candidate["model_id"])
                candidate = dict(candidate, reference_evidence=reference.get("evidence", {}),
                                 reference_source=reference.get("source", ""))
                if not row["nomination"].get("origin_conflict"):
                    examples["ncORF"].append((candidate["coding_support"]["minimum_fragment_depth"], displayed, candidate))
            # Bound report memory, without discarding any analysis export.
            for key in examples:
                if key != 'Highlighted loci' and len(examples[key]) > 20:
                    examples[key] = sorted(examples[key], key=lambda r: -r[0])[:10]
    return counts, categories, depths, examples


def _landscape(sample, analyses, directory, index=1):
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.2, max(3.2, 1.6 + len(analyses) * .42)), layout="constrained")
    ax = figure.subplots()
    labels = []
    for i, (result, counts, _, _, _) in enumerate(analyses):
        labels.append(result["source_id"] + " / " + result["pass_id"])
        for offset, key, label, color in [(-.23, "nominated", "Nominated", "#a4b6bd"),
                                         (0, "alt", "RNA ALT", TEAL),
                                         (.23, "changed_protein", "Changed protein context", MUTANT)]:
            value = counts[key]
            ax.barh(i + offset, value, height=.21, color=color, label=label if i == 0 else None)
            ax.annotate(f"{value:,}", (value, i + offset), xytext=(3, 0),
                        textcoords="offset points", fontsize=7, va="center", color=INK)
    ax.set_yticks(range(len(labels)), labels, fontsize=7)
    ax.invert_yaxis()
    maximum = max((counts['nominated'] for _, counts, _, _, _ in analyses), default=0)
    scale = _count_axis(ax, maximum)
    ax.set_xlabel("Variant counts within each library" + scale, fontsize=8)
    ax.set_title(sample + " | RNA evidence funnel", loc="left", fontsize=12, color=INK)
    ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -.28),
              borderaxespad=0, ncol=3)
    ax.spines[["top", "right"]].set_visible(False)
    prefix = directory / ("landscape_" + str(index))
    for extension in ("svg", "pdf", "png"):
        figure.savefig(str(prefix) + "." + extension, dpi=180, facecolor="white")
    return Path(str(prefix) + ".png"), figure.get_size_inches()



def _count_axis(axes, maximum, *, vertical=False):
    """Readable integer counts for sparse panels; compact log ticks for large ones."""
    from matplotlib.ticker import MaxNLocator, NullLocator

    axis = axes.yaxis if vertical else axes.xaxis
    set_scale = axes.set_yscale if vertical else axes.set_xscale
    set_limits = axes.set_ylim if vertical else axes.set_xlim
    if maximum <= 20:
        set_scale('linear')
        axis.set_major_locator(MaxNLocator(nbins=5, integer=True, min_n_ticks=2))
        set_limits(0, max(1, maximum * 1.2))
        suffix = ''
    else:
        set_scale('symlog', linthresh=1)
        values = sorted({0, 1, 10 ** (int(math.log10(maximum)) // 2), int(maximum)})
        axis.set_ticks(values, labels=[f'{value:,}' for value in values])
        set_limits(0, maximum * 2)
        suffix = ' (log scale above 1)'
    axis.set_minor_locator(NullLocator())
    return suffix


def _set_count_ticks(axis, low: int, high: int) -> None:
    """Use at most three integer labels; minor log labels must not collide."""
    from matplotlib.ticker import NullLocator

    values = sorted({low, math.isqrt(low * high), high})
    labels = [f"{value:,}" if value < 1_000_000 else f"{value:.2g}" for value in values]
    axis.set_ticks(values, labels=labels)
    axis.set_minor_locator(NullLocator())


def _category_landscape(result, categories, depths, directory):
    import numpy as np
    from matplotlib.figure import Figure

    fig = Figure(figsize=(7.2, 3.6), layout="constrained")
    left, right = fig.subplots(1, 2)
    labels = list(categories)
    positions = np.arange(len(labels))
    for offset, values, color, label in [
            (-.18, [categories[k] for k in labels], '#a4b6bd', 'Evaluated'),
            (.18, [sum(n >= 20 for n in depths[k]) for k in labels], TEAL, 'ALT >=20 fragments')]:
        bars = left.barh(positions + offset, values, height=.32, color=color, label=label)
        left.bar_label(bars, labels=[f'{value:,}' for value in values], padding=3, fontsize=7)
    left.set_yticks(positions, labels, fontsize=7)
    scale = _count_axis(left, max(categories.values(), default=0))
    left.set_xlabel("Calls" + scale, fontsize=8)
    left.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -.22),
                borderaxespad=0, ncol=2)
    palette = [INK, MUTANT, TEAL, GERMLINE, COSOMATIC]
    for color, label in zip(palette, labels):
        values, frequencies = np.unique([n for n in depths[label] if n > 0], return_counts=True)
        if len(values):
            at_or_above = np.cumsum(frequencies[::-1])[::-1]
            right.step(values, at_or_above, where="pre", label=label,
                       color=color, linewidth=1.4, marker="o", markersize=3.5)
    right.set_xscale("log")
    right.set_yscale("log")
    right.set_xlabel("Minimum RNA ALT fragments", fontsize=8)
    right.set_ylabel("Calls at or above support", fontsize=8)
    if right.lines:
        right.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -.22),
                     borderaxespad=0, ncol=2)
        maximum = max(int(max(line.get_ydata())) for line in right.lines)
        right.set_ylim(.8, max(1.25, maximum * 1.15))
        _set_count_ticks(right.yaxis, 1, maximum)
        observed_depths = {depth for line in right.lines for depth in line.get_xdata()}
        _set_count_ticks(right.xaxis, int(min(observed_depths)), int(max(observed_depths)))
        if len(observed_depths) == 1:
            depth = observed_depths.pop()
            right.set_xlim(depth / 1.5, depth * 1.5)
    else:
        right.text(.5, .5, "No positive RNA ALT support", ha="center", va="center",
                   transform=right.transAxes, color=UNKNOWN, fontsize=9)
        right.set_axis_off()
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7)
    fig.suptitle(result["source_id"] + " | variant landscape", fontsize=11, color=INK, x=.02, ha="left")
    prefix = directory / (result["source_id"] + "-" + result["pass_id"] + "-categories")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(str(prefix) + "." + ext, dpi=180, facecolor="white")
    return Path(str(prefix) + ".png")

class SequencePanel(Flowable):
    """Aligned residues, explicit focal gaps and exact original-RNA depth."""

    def __init__(self, columns, interval, depth, *, origins=None):
        super().__init__()
        self.columns, self.interval, self.depth = columns, interval, depth
        self.origins = origins or {}
        self.width, self.height = 510, 97

    def draw(self):
        canvas = self.canv
        canvas.setFillColor(colors.HexColor(PALE))
        canvas.roundRect(0, 0, self.width, self.height - 3, 5, fill=1, stroke=0)
        canvas.setFont("Helvetica", 7)
        canvas.setFillColor(colors.HexColor(UNKNOWN))
        for label, y in (("REF", 68), ("RNA", 49), ("Depth", 16)):
            canvas.drawString(8, y, label)
        positions = [c["position"] for c in self.columns if c["position"] is not None]
        if positions:
            canvas.drawString(45, 81, f"RNA protein-window residues {min(positions) + 1}-{max(positions) + 1}")
        canvas.setFont("Courier", 8.4)
        left, step = 45, 5.15
        begin, end = self.interval
        codons = [min(self.depth[i:i + 3]) for i in range(0, len(self.depth), 3) if self.depth[i:i + 3]]
        maximum = max(codons, default=0)
        for i, column in enumerate(self.columns):
            position = column["position"]
            canvas.setFillColor(colors.HexColor(INK))
            canvas.drawString(left + step * i, 68, column["reference"])
            same = column["protein"] == column["reference"]
            origin = self.origins.get(str(position), "unclassified")
            focal = (position is not None and begin <= position < end) or column["focal_deletion"]
            if column["protein"] == "*" and position == begin:
                focal = True
            color = (INK if same else MUTANT if focal else
                     GERMLINE if origin == "germline_variant" else
                     COSOMATIC if origin == "co_somatic_variant" else UNKNOWN)
            canvas.setFillColor(colors.HexColor(color))
            if column["focal_deletion"]:
                canvas.setStrokeColor(colors.HexColor(MUTANT))
                canvas.setLineWidth(1.6)
                x = left + step * i + step / 2
                canvas.line(x, 45, x, 59)
            else:
                canvas.drawString(left + step * i, 49, column["protein"])
            if position is not None and position < len(codons):
                count = codons[position]
                canvas.setFillColor(colors.HexColor(TEAL if count else UNKNOWN))
                height = 16 * math.log1p(count) / math.log1p(maximum) if maximum else 0
                canvas.rect(left + step * i, 14, step - .5, height, fill=1, stroke=0)
        canvas.setFont("Helvetica", 6.5)
        canvas.setFillColor(colors.HexColor(UNKNOWN))
        canvas.drawString(left, 4, f"Exact fragments per codon; min {min(codons, default=0)}, max {maximum}; log height")


class FusionSequencePanel(Flowable):
    """Two parental comparisons keep ordinary acceptor residues neutral."""

    def __init__(self, protein, parents, depth, junction, first, acceptor_in_frame=None):
        super().__init__()
        self.protein, self.parents, self.depth = protein, parents, depth
        self.junction, self.first = junction, first
        self.acceptor_in_frame = acceptor_in_frame
        self.width, self.height = 510, 110

    def draw(self):
        c = self.canv
        c.setFillColor(colors.HexColor(PALE))
        c.roundRect(0, 0, 510, 105, 5, fill=1, stroke=0)
        c.setFillColor(colors.HexColor(UNKNOWN))
        c.setFont('Helvetica', 7)
        c.drawString(45, 94, f'Fusion protein residues {self.first + 1}-{self.first + len(self.protein)}')
        for label, y in [('REF D', 79), ('REF A', 62), ('RNA', 45), ('Depth', 15)]:
            c.drawString(7, y, label)
        c.setFont('Courier', 8.4)
        maximum = max(self.depth, default=0)
        for i, amino in enumerate(self.protein):
            q = self.first + i
            donor, acceptor = (p[q] if q < len(p) else ' ' for p in self.parents)
            for aa, y in [(donor, 79), (acceptor, 62)]:
                c.setFillColor(colors.HexColor(INK))
                c.drawString(45 + 5.15 * i, y, aa)
            changed = amino not in (donor, acceptor)
            begin, end = self.junction
            focal = (q * 3 < end and (q + 1) * 3 > begin or
                     self.acceptor_in_frame is False and (q + 1) * 3 > end)
            c.setFillColor(colors.HexColor(MUTANT if changed and focal else UNKNOWN if changed else INK))
            c.drawString(45 + 5.15 * i, 45, amino)
            if q < len(self.depth):
                count = self.depth[q]
                c.setFillColor(colors.HexColor(TEAL))
                height = 16 * math.log1p(count) / math.log1p(maximum) if maximum else 0
                c.rect(45 + 5.15 * i, 12, 4.6, height, fill=1, stroke=0)
        for edge in sorted(set(self.junction)):
            boundary = edge / 3 - self.first
            if 0 <= boundary <= len(self.protein):
                c.setStrokeColor(colors.HexColor(MUTANT))
                c.setDash(2, 2)
                x = 45 + 5.15 * boundary
                c.line(x, 39, x, 89)
                c.setDash()
        c.setFont('Helvetica', 6.5)
        c.setFillColor(colors.HexColor(UNKNOWN))
        c.drawString(45, 3, 'Exact observed fragments per codon; no reference-filled sequence')


def _fusion_comparisons(result, supplied, depth, whole_fragments):
    """Project parental codons onto observed RNA without filling insertions."""
    from .fusion import FusionReference
    from .genetic_code import translate_cdna

    path = result['paths'][0]
    junction_start, junction_end = path['junctions'][0]['query_interval']
    refs = {(r['annotation'], r['transcript_id']): FusionReference(**r) for r in supplied['references']}
    id_counts = Counter(ref.transcript_id for ref in refs.values())

    def reference_name(ref):
        suffix = '--' + content_identifier('annotation', ref.annotation)[-12:] if id_counts[ref.transcript_id] > 1 else ''
        return 'reference_' + ref.transcript_id + suffix

    panels, fasta = [], []
    for number, translation in enumerate(path['translations'], 1):
        protein = translation['amino_acids']
        donor_frame = translation['frame_evidence'][0]
        donor = refs[(donor_frame['annotation'], donor_frame['transcript_id'])]
        acceptor_frames = translation['acceptor_frames']
        acceptors = [ref for ref in refs.values() if acceptor_frames and
                     ref.transcript_id == acceptor_frames[0]['transcript_id'] and ref.cds_start is not None]
        # Legacy acceptor-frame records do not identify the annotation. Do not
        # arbitrarily pick among references with the same transcript ID.
        acceptor = acceptors[0] if len(acceptors) == 1 else None
        acceptor_status = 'available' if acceptor else 'ambiguous' if acceptors else 'unavailable'
        donor_protein, _ = translate_cdna(
            donor.sequence[donor.cds_start:donor.cds_end], translation_table=donor.genetic_code)
        acceptor_protein = ''
        if acceptor is not None:
            acceptor_protein, _ = translate_cdna(
                acceptor.sequence[acceptor.cds_start:acceptor.cds_end], translation_table=acceptor.genetic_code)
            acceptor_start = acceptor.spliced_offset(path['junctions'][0]['right'][1]) - acceptor.cds_start
        q0 = translation['translation_start']
        donor_start = donor_frame['donor_reference_offset'] - donor.cds_start
        parent_donor, parent_acceptor = [], []
        for i in range(len(protein)):
            q = q0 + 3 * i
            d = (donor_start + q) // 3
            parent_donor.append(donor_protein[d] if q < junction_start and 0 <= d < len(donor_protein) else ' ')
            # A split codon must compare to the first contributing acceptor
            # base, not an extrapolated upstream codon absent from this path.
            if acceptor is not None:
                a = (acceptor_start + max(q, junction_end) - junction_end) // 3
                aa = acceptor_protein[a] if q + 3 > junction_end and 0 <= a < len(acceptor_protein) else ' '
            else:
                aa = ' '
            parent_acceptor.append(aa)
        codons = [min(depth[q:q + 3]) for q in range(q0, translation['translation_end'], 3)]
        panels.append(dict(translation=translation, parents=(parent_donor, parent_acceptor), depth=codons,
                           junction=[junction_start - q0, junction_end - q0], whole_fragments=whole_fragments,
                           donor=donor.transcript_id, donor_annotation=donor.annotation,
                           acceptor=acceptor.transcript_id if acceptor else None, acceptor_status=acceptor_status,
                           acceptor_annotation=acceptor.annotation if acceptor else None,
                           acceptor_in_frame=acceptor_frames[0]['in_frame'] if acceptor else None))
        fasta.extend([(f'fusion_{number}', protein), (reference_name(donor), donor_protein)])
        if acceptor is not None:
            fasta.append((reference_name(acceptor), acceptor_protein))
    return panels, dict(fasta)


def _fusion_display(result, supplied, directory):
    from matplotlib.figure import Figure

    path = result['paths'][0]
    sequence = path['sequence']
    coverage = [set() for _ in sequence]
    whole = set()
    for read in result['evidence']['observations']:
        start, end = read['cdna_start'], read['cdna_start'] + len(read['sequence'])
        if sequence[start:end] != read['sequence']:
            raise ValueError('Fusion observation does not reproduce its reported placement')
        fragment = (read['sample_id'], read['library_id'], read['fragment_id'])
        for q in range(start, end):
            coverage[q].add(fragment)
        if start == 0 and end == len(sequence):
            whole.add(fragment)
    depth = [len(v) for v in coverage]
    junctions = sorted(set(path['junctions'][0]['query_interval']))
    fig = Figure(figsize=(7.2, 3.2), layout='constrained')
    ax = fig.subplots()
    ax.step(range(len(depth)), depth, color=TEAL, linewidth=1.4, where='mid', label='Fragment depth')
    ax.fill_between(range(len(depth)), depth, color=TEAL, alpha=.15, step='mid')
    for i, junction in enumerate(junctions):
        ax.axvline(junction, color=MUTANT, linewidth=1.6, label='Fusion junction' if i == 0 else None)
    scale = _count_axis(ax, max(depth, default=0), vertical=True)
    ax.set_xlabel('Observed fusion cDNA position (nt)', fontsize=8)
    ax.set_ylabel('Exact original fragments' + scale, fontsize=8)
    ax.set_title(result['event_id'].replace('--', ' / ') + ' | observed RNA coverage', loc='left', fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(0, -.22),
              borderaxespad=0, ncol=2)
    ax.spines[['top', 'right']].set_visible(False)
    prefix = directory / 'coverage'
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(str(prefix) + '.' + ext, dpi=180, facecolor='white')
    panels, fasta = _fusion_comparisons(result, supplied, depth, len(whole))
    with (directory / 'proteins.fasta').open('w') as handle:
        for name, sequence in fasta.items():
            handle.write('>' + name + '\n' + '\n'.join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + '\n')
    return Path(str(prefix) + '.png'), panels


def _sv_path_figure(candidate, assessment, directory, identifier):
    """Show exact path matching without equating tiling with joint phase."""
    import numpy as np
    from matplotlib.figure import Figure
    from .rna_path_geometry import merge_intervals

    length = len(candidate['sequence'])
    intervals = defaultdict(list)
    for match in assessment.get('exact_matches', []):
        intervals[tuple(match['fragment_id'])].append(match['path_interval'])
    changes = np.zeros(length + 1, dtype=int)
    for spans in intervals.values():
        for start, end in merge_intervals(spans):
            changes[max(0, start)] += 1
            changes[min(length, end)] -= 1
    depth = np.cumsum(changes[:-1])
    figure = Figure(figsize=(7.2, 2.7), layout='constrained')
    blocks, coverage = figure.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [1, 2]})
    for index, block in enumerate(candidate['blocks']):
        a, b = block['query_start'], block['query_end']
        blocks.broken_barh([(a, b - a)], (.3, .3), facecolors=TEAL)
        if index in (0, len(candidate['blocks']) - 1):
            label = f"{block['contig']}:{block['reference_start'] + 1}-{block['reference_end']} ({block['strand']})"
            blocks.text(a if index == 0 else b, .78, label, fontsize=6.5,
                        ha='left' if index == 0 else 'right', color=INK)
    blocks.set_ylim(0, 1)
    blocks.axis('off')
    coverage.fill_between(np.arange(length), depth, color=TEAL, alpha=.8)
    for junction in candidate['junctions']:
        if junction['relation'] in ADJACENCY_JOIN_RELATIONS:
            a, b = junction['query_interval']
            for ax in (blocks, coverage):
                ax.axvline(a, color=MUTANT, linewidth=1)
                if b > a:
                    ax.axvspan(a, b, color=MUTANT, alpha=.2)
    coverage.set_yscale('symlog', linthresh=1)
    coverage.set_ylim(bottom=0)
    coverage.set_ylabel('Exact matching fragments', fontsize=8)
    coverage.set_xlabel('Position in the selected RNA path (nt)', fontsize=8)
    coverage.tick_params(labelsize=7)
    coverage.spines[['top', 'right']].set_visible(False)
    prefix = directory / identifier
    for extension in ('png', 'svg', 'pdf'):
        figure.savefig(str(prefix) + '.' + extension, dpi=180, facecolor='white')
    return Path(str(prefix) + '.png')


def _build_cohort_styles():
    """Create shared ReportLab paragraph styles, table builder, and page footer."""
    styles = getSampleStyleSheet()
    for name, size, leading in [("Body", 9, 13), ("Small", 7.5, 10), ("Cell", 7.2, 9.5)]:
        styles.add(ParagraphStyle(name="Cohort" + name, fontName="Helvetica", fontSize=size,
                                  leading=leading, textColor=colors.HexColor(INK), spaceAfter=7))
    styles["Title"].textColor = colors.HexColor(INK)
    styles["Heading2"].textColor = colors.HexColor(TEAL)
    styles["Heading2"].keepWithNext = True

    def paragraph(text, style="Body"):
        return Paragraph(str(text), styles["Cohort" + style])

    def table(headers, rows, widths, *, split_rows=False):
        values = [[paragraph("<b>" + escape(str(x)) + "</b>", "Cell") for x in headers]]
        values.extend([[paragraph(escape(str(x)), "Cell") for x in row] for row in rows])
        result = Table(values, colWidths=widths, repeatRows=1, hAlign="LEFT", splitInRow=int(split_rows))
        result.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(PALE)),
            ("LINEBELOW", (0, 0), (-1, 0), .7, colors.HexColor(TEAL)),
            ("LINEBELOW", (0, 1), (-1, -1), .3, colors.HexColor("#d3dddd")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ]))
        return result

    def footer(canvas, doc):
        canvas.setStrokeColor(colors.HexColor("#ccd9db"))
        canvas.line(42, 36, 570, 36)
        canvas.setFont("Helvetica", 7)
        canvas.setFillColor(colors.HexColor(UNKNOWN))
        canvas.drawString(42, 24, "RNA-supported sequence hypotheses; translation and presentation are not established.")
        canvas.drawRightString(570, 24, str(doc.page))

    return styles, paragraph, table, footer


@dataclass(slots=True)
class _CohortReportContext:
    """Shared styling and sample metadata passed across cohort PDF section builders."""

    manifest: dict[str, Any]
    summary: dict[str, Any]
    sample: dict[str, Any]
    sample_id: str
    figures: Path
    p: Any
    table: Any
    styles: Any


def _fusion_panel_story(panel, ctx: _CohortReportContext):
    """Build narrative and wrapped sequence-panel flowables for one fusion candidate."""
    p = ctx.p
    translation = panel['translation']
    protein = translation['amino_acids']
    items = [p(f"<b>{len(protein)} aa</b>; " +
               ('annotated start observed' if translation['complete_5prime'] else 'partial 5-prime sequence') +
               ('; observed stop.' if translation['ends_with_stop_codon'] else '; stop not reached.') +
               f" Minimum coding depth: {min(panel['depth'], default=0)} fragments per codon. "
               f"{panel['whole_fragments']} original fragments individually span the entire assembled cDNA. "
               "A fully tiled coding candidate is not a single observed full-length molecule.")]
    acceptor_label = (panel['acceptor'] + ' (' + panel['acceptor_annotation'] + ')' if panel['acceptor'] else
                      'ambiguous (transcript ID occurs in multiple annotations)' if panel['acceptor_status'] == 'ambiguous' else
                      'unavailable (no supported coding acceptor model)')
    if panel['acceptor_in_frame'] is False:
        acceptor_label += ' (shifted reading frame)'
    items.append(p('REF D: ' + escape(panel['donor'] + ' (' + panel['donor_annotation'] + ')') + '; REF A: ' +
                   escape(acceptor_label) +
                   '. Each available parental protein is shown only on its contributing side. Dashed boundaries mark '
                   'the novel adjacency or inserted interval; matching parental residues remain neutral. Available parental proteins '
                   'and the complete candidate are in the companion FASTA.', 'Small'))
    if panel['acceptor_in_frame'] is False:
        items.append(p('Reference rows follow source codons; a split reference codon can span two '
                       'columns when the reading frames differ.', 'Small'))
    for start in range(0, len(protein), 80):
        items.append(FusionSequencePanel(protein[start:start + 80], panel['parents'],
                                         panel['depth'], panel['junction'], start,
                                         acceptor_in_frame=panel['acceptor_in_frame']))
        items.append(Spacer(1, 7))
    return items


def _fusion_section(ctx: _CohortReportContext, task, data, heading, fusion_summary):
    """Render one supplied-fusion section for the cohort PDF."""
    p = ctx.p
    story = []
    counts = fusion_summary(data)
    if counts['translated_candidates']:
        story.append(PageBreak())
    block = [heading]
    if not data['paths']:
        block.append(p('No retained RNA path. ' + escape('; '.join(data.get('reasons', [])))))
        story.append(KeepTogether(block))
        return story
    j = data['paths'][0]['junctions'][0]
    coords = ' | '.join(f"chr{point[0].removeprefix('chr')}:{point[1] + 1}-{point[1] + 1}"
                        for point in (j['left'], j['right']))
    block.extend([
        p(f"{counts['direct_junction_fragments']:,} direct-junction fragments; "
          f"{counts['translated_candidates']} coding candidates. Original RNA library: " +
          escape(task['source_id'])),
        p(escape(data['reference_name'] + ' IGV anchors: ' + coords), 'Small'),
    ])
    descriptor = ctx.manifest['files'][task['input']]
    input_path = Path(ctx.summary['manifest']).parent / descriptor['path']
    if file_sha256(input_path) != descriptor['sha256']:
        raise ValueError('Fusion reference input digest mismatch')
    task_figures = ctx.figures / 'fusions' / task['id']
    task_figures.mkdir(parents=True, exist_ok=True)
    plot, panels = _fusion_display(data, read_json(input_path), task_figures)
    block.append(Image(str(plot), width=510, height=226))
    if not panels:
        block.append(p('Coding frame unresolved; no protein sequence is inferred. ' +
                       escape('; '.join(data.get('reasons', []))), 'Small'))
    story.append(KeepTogether(block))
    for panel in panels:
        story.extend(_fusion_panel_story(panel, ctx))
    return story


def _select_strongest_sv_runs(runs, path):
    """Pick the strongest supported candidate path per (event_id, source_id)."""
    strongest = {}
    for row in (r for r in runs if r['paths_with_direct_junction']):
        snapshot = read_json(path.parent / row['artifact'])
        reconstruction = snapshot['reconstruction']
        supported = sorted(reconstruction['paths'], key=lambda x: -max(
            (j['direct_support'].get('fragments', 0) for j in x['junctions']
             if j['relation'] in ADJACENCY_JOIN_RELATIONS), default=0))
        if not supported:
            continue
        candidate = supported[0]
        assessed = next(p for p in snapshot['assessment']['paths'] if p['path_id'] == candidate['path_id'])
        count = max((j['direct_support'].get('fragments', 0) for j in candidate['junctions']
                     if j['relation'] in ADJACENCY_JOIN_RELATIONS), default=0)
        score = (any(p['event_linked'] for p in assessed['proteins']), count)
        key = (row['event_id'], row['source_id'])
        if key not in strongest or score > strongest[key][0]:
            strongest[key] = (score, row, candidate, assessed, reconstruction.get('reference_name', ''))
    return sorted(strongest.values(), key=lambda x: (-x[0][0], -x[0][1], x[1]['event_id']))[:5]


def _sv_candidate_block(ctx: _CohortReportContext, display_index, selected_run, annotations, task):
    """Render one selected SV candidate path with coverage plot and caption."""
    p = ctx.p
    _, row, candidate, assessed, reference_name = selected_run
    junctions = [j for j in candidate['junctions'] if j['relation'] in ADJACENCY_JOIN_RELATIONS]
    coord = [
        f"chr{point[0].removeprefix('chr')}:{point[1] + 1}-{point[1] + 1}"
        for j in junctions for point in (j.get('left'), j.get('right')) if point
    ]
    transcripts = sorted({t for model in candidate.get('reference_readings', [])
                          for t in model.get('transcript_ids', [])})
    count = max((j['direct_support'].get('fragments', 0) for j in junctions), default=0)
    locus = annotations.get(row['event_id'], {})
    title = (' / '.join(locus.get('genes', [])) or 'Unassigned gene') + ' | ' + row['event_id']
    block = [
        p('<b>' + escape(title) + '</b>'),
        p('Nominated GRCh38 event: ' + escape(' | '.join(locus.get('nominal_igv', []))), 'Small'),
        p(escape(row['source_id'] + ' / ' + row['view_id']) + f'; strongest event-linked junction: {count} fragments. '
          + 'Frame state: ' + escape(candidate['frame_status']), 'Small'),
        p(escape(reference_name + ' IGV: ' + ' | '.join(dict.fromkeys(coord))), 'Small'),
        p('Reference reading models: ' + escape(', '.join(transcripts) or 'unresolved') +
          '. All retained paths and alternatives remain in the SV audit export.', 'Small'),
    ]
    plot = _sv_path_figure(candidate, assessed, ctx.figures, task['id'] + '-path-' + str(display_index + 1))
    block.extend([
        Image(str(plot), width=510, height=191),
        p('Orange marks the event-associated junction. Coverage counts exact sequence matches '
          'from distinct fragments at each position; tiling does not establish long-range phase. '
          f"{len(assessed['full_sequence_support']['complete_fragments'])} fragments span the entire selected path; "
          f"{len(assessed['exact_exon_anchors'])} exact reference-exon anchors. "
          'Orientation views are consolidated for display only.', 'Small'),
    ])
    return KeepTogether(block)


def _sv_audit_section(ctx: _CohortReportContext, task, data, path, heading):
    """Render one SV audit summary table and top candidate path figures."""
    p, table = ctx.p, ctx.table
    story = [PageBreak(), heading]
    runs = data['runs']
    annotations = {}
    if task.get('locus_annotations'):
        descriptor = ctx.manifest['files'][task['locus_annotations']]
        annotation_path = Path(ctx.summary['manifest']).parent / descriptor['path']
        if file_sha256(annotation_path) != descriptor['sha256']:
            raise ValueError('SV locus annotation digest mismatch')
        annotations = read_json(annotation_path)
    if data.get('status') == 'in_progress':
        story.append(p('<b>Interim SV snapshot.</b> Only completed event/source/orientation views are shown.'))
    by_source = defaultdict(list)
    for row in runs:
        by_source[row['source_id']].append(row)
    rows = []
    for source, values in by_source.items():
        ids = {r['event_id'] for r in values}
        linked = {r['event_id'] for r in values if r['paths_with_direct_junction']}
        coding = {r['event_id'] for r in values if r['paths_with_event_linked_protein']}
        unavailable = {r['event_id'] for r in values if r['status'] in ('unavailable', 'unassessed')}
        rows.append((source, len(ids), len(linked), len(coding), len(unavailable)))
    story.extend([
        p('Source VCF records and orientation views remain separate. Different records can describe '
          'the same biological event. Direct junction, exon linkage and coding frame are independent evidence states.'),
        table(('Source', 'Records', 'Direct junction', 'Event-linked protein', 'Unassessed'),
              rows, (170, 70, 90, 95, 85)),
    ])
    selected = _select_strongest_sv_runs(runs, path)
    for display_index, selected_run in enumerate(selected):
        story.append(_sv_candidate_block(ctx, display_index, selected_run, annotations, task))
    return story


def sv_path_section(ctx, path, task, heading):
    """Show the strongest junction witnesses, with all alternatives retained in TSV."""
    p, table = ctx.p, ctx.table
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    first = rows[0]
    note = f"{task['source_id']} / {first['event_id']} / {first['status'].replace('_', ' ')}"
    if first["limitations"]:
        note += ". Limits include " + first["limitations"].replace("_", " ").replace(";", ", ")
    story = [heading, p(escape(note), "Small")]
    if first["row_type"] == "status":
        return [KeepTogether(story)]
    paths = {r["path_number"]: r for r in rows if r["row_type"] == "path"}
    joins = [r for r in rows if r["row_type"] == "junction"]

    def window_cell(row, name):
        count = row[name + "_fragments"]
        reason = row[name + "_unassessed"]
        if count or reason:
            return count or reason.replace("_", " ")
        return "—" if row["support_scope"] else "N/A"

    ranked = sorted(joins, key=lambda r: (
        not (r["support_scope"] and r["relation"] in ADJACENCY_JOIN_RELATIONS),
        r["relation"] != "splice_ambiguous_event_junction", not bool(r["support_scope"]),
        -int(r["both_fragments"] or 0),
        -max(int(r[x + "_fragments"] or 0) for x in ("upstream", "downstream")),
        -int(r["junction_fragments"] or 0), -int(r["direct_fragments"])))
    shown = ranked[:6]
    if joins:
        caption = f"Showing {len(shown)} of {len(joins)} junctions on {len(paths)} retained paths. "
        if len(joins) > len(shown):
            # Count windows, never add overlapping fragment counts across paths.
            outcomes = Counter()
            for row in joins:
                if row["junction_fragments"]:
                    outcomes["Exact match" if int(row["junction_fragments"]) else "No match"] += 1
                elif row["junction_unassessed"]:
                    outcomes[row["junction_unassessed"].replace("_", " ").capitalize()] += 1
            if outcomes:
                summary = " · ".join(f"{reason} {n}" for reason, n in outcomes.most_common())
                caption += f"<b>Local windows across all paths</b> &nbsp; {escape(summary)}.<br/>"
        story.append(p(caption + "Direct counts cover the join. Exact counts require one read matching sequence "
                       "and placement. Upstream, downstream and both include the nearest annotated splices. "
                       "Zero means no match in scope. A dash marks a missing splice. N/A means no assessment "
                       "was reported. Counts can overlap.", "Small"))
        story.append(table(("Path", "Junction", "Direct", "Exact", "Upstream", "Downstream", "Both"),
            [(r["path_number"], r["relation"].replace("_", " "), r["direct_fragments"],
              *(window_cell(r, key) for key in ("junction", "upstream", "downstream", "both")))
             for r in shown], (34, 131, 41, 76, 76, 76, 76), split_rows=True))
        contexts = []
        for row in shown:
            sequence = paths[row["path_number"]]["sequence"]
            a, b = int(row["query_start"]), int(row["query_end"])
            middle = sequence[a:b]
            if len(middle) > 48:
                middle = middle[:20] + "…" + middle[-20:]
            region = sequence[max(0, a - 24):a] + "[" + middle + "]" + sequence[b:b + 24]
            contexts.append((row["path_number"], region, row["frame_status"].replace("_", " ")))
        story.append(table(("Path", "RNA around the join [unplaced bases]", "Frame"),
                           contexts, (34, 338, 138), split_rows=True))
    story = [KeepTogether(story)]
    products = [r for r in rows if r["row_type"] == "translation"]
    if products:
        story.append(p(f"Showing {min(3, len(products))} of {len(products)} annotated translations. "
                       "Regional changes may occur independently of this event.", "Small"))
        story.append(table(("Path", "Transcript", "Predicted translation", "Departure"),
            [(r["path_number"], r["transcript_ids"], r["amino_acids"],
              r["departure_relations"].replace("_", " ")) for r in products[:3]],
            (34, 116, 237, 123), split_rows=True))
    return story


def _additional_sections(ctx: _CohortReportContext):
    from .antigen_report import fusion_summary, isoform_summary, viral_summary

    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = []
    for entry in ctx.summary.get('additional', []):
        task = entry['task']
        if task.get('sample_id') != ctx.sample_id:
            continue
        heading = Paragraph(escape(task.get("title", task["id"])), styles["Heading2"])
        if entry['status'] != 'recorded':
            story.append(KeepTogether([heading, p('This analysis has not completed. '
                'No absence conclusion is available. ' + escape(entry.get('reason', '')))]))
            continue
        path = Path(entry['path'])
        if file_sha256(path) != entry['sha256']:
            raise ValueError('Additional report input digest mismatch')
        family = entry['family']
        if family == "sv_rna":
            story.extend(sv_path_section(ctx, path, task, heading))
            continue
        if family == "cpx_rna":
            with path.open(newline="") as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            paths = {row["path_number"]: row for row in rows}
            note = p(escape(f"{task['source_id']} / {task['record_id']}") +
                     ". Count fragments once per path. DNA linkage remains unresolved.", "Small")
            status = table(("Path", "RNA status", "Fragments", "Reference", "Protein status"),
                [(key or "—", row["status"].replace("_", " "), row["spanning_fragments"] or "—",
                  row["reference_status"].replace("_", " "), row["protein_status"].replace("_", " "))
                 for key, row in paths.items()], (42, 105, 55, 128, 180))
            story.append(KeepTogether([heading, note, status]))
            if any(row["limitations"] for row in rows):
                story.append(p(escape(rows[0]["limitations"].replace(";", ", ").replace("_", " ")), "Small"))
            products = [row for row in rows if row["amino_acids"]]
            if products:
                story.append(table(("Path / model", "RNA interval", "Partial translation", "Reference"),
                    [(row["path_number"] + " / " + row["transcript_id"],
                      f"{row['coding_start']}–{row['coding_end']}", row["amino_acids"], row["reference_amino_acids"])
                     for row in products], (115, 65, 165, 165), split_rows=True))
            if any(row["sequence"] for row in rows):
                story.append(table(("Path", "Observed RNA in transcript order"),
                    [(key, row["sequence"]) for key, row in paths.items()], (42, 468), split_rows=True))
            continue
        if family == "prior_assessments":
            story.append(KeepTogether([heading,
                p('Prior assessment retained with its original source scope; this is not a new whole-library screen.'),
                p(escape(task.get('summary') or 'See the source artifact listed in the cohort table.'))]))
            continue
        data = read_json(path)
        if family == 'fusions':
            story.extend(_fusion_section(ctx, task, data, heading, fusion_summary))
        elif family == 'sv_audits':
            story.extend(_sv_audit_section(ctx, task, data, path, heading))
        elif family == 'variant_rna_paths':
            from .variant_path_report import variant_path_sections

            story.extend(variant_path_sections(data, task, ctx.figures, p, table, styles))
        elif family in ('viral', 'isoforms'):
            counts = viral_summary(data) if family == 'viral' else isoform_summary(data)
            metrics = [(key.replace("_", " ").capitalize(), value) for key, value in counts.items()
                       if isinstance(value, (int, float))]
            story.extend([heading, table(("Measure", "Count or status"), metrics, (340, 170))])
    return story


def _source_coverage_section(ctx: _CohortReportContext, sources, results):
    """Build title, scope, interim status, and source-coverage table."""
    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = [
        Paragraph(escape(ctx.sample.get("title", ctx.sample_id)) + "<br/>RNA evidence report", styles["Title"]),
        p(escape(ctx.manifest.get("description", "Source-separated Isovar cohort analysis."))),
        p("<b>Scope.</b> Each library and analysis pass retains its own denominator. Alternative "
          "transcripts, processing products and sensitivity passes are not independent replication."),
        Paragraph("Source coverage", styles["Heading2"]),
    ]
    pending = [r for r in ctx.manifest.get("pending_inputs", []) if r.get("sample_id") == ctx.sample_id]
    if pending or any(r.get("status") == "in_progress" for r in results):
        story.append(p("<b>Interim report.</b> Processing and source acquisition are still in progress. "
                       "The figures count only evaluated observations; pending data cannot establish absence."))
    for item in pending:
        story.append(p(escape(item.get("source", "Additional sources") + ": " + item["state"]), "Small"))
    source_rows = []
    for source in sources:
        matching = [r for r in results if r["source_id"] == source["source_id"]]
        states = [r["pass_id"] + " / " + r["status"] for r in matching]
        states.extend(entry["family"].replace("_", " ") + " / " + entry["task"]["id"] + " / " + entry["status"]
                      for entry in ctx.summary.get("additional", [])
                      if entry["task"]["source_id"] == source["source_id"])
        if source.get("unavailable_reason"):
            states.append(source["unavailable_reason"])
        source_rows.append((source.get("label", source["source_id"]), source["library_id"],
                            ", ".join(states) or "Not yet run", source["scope"]))
    story.append(table(("RNA source", "Library", "Analysis state", "Input scope"),
                       source_rows, (130, 90, 170, 120), split_rows=True))
    return story


def _summary_tables_section(ctx: _CohortReportContext, analyses):
    """Build the RNA evidence funnel figures and per-pass summary tables."""
    if not analyses:
        return []
    p, table = ctx.p, ctx.table
    story = []
    for index in range(0, len(analyses), 8):
        path, size = _landscape(ctx.sample_id, analyses[index:index + 8], ctx.figures, index=index // 8 + 1)
        story.append(Image(str(path), width=510, height=510 * size[1] / size[0]))
    story.extend([
        p("Counts remain per library and pass. A protein context is a reconstructed "
          "local sequence; it is not automatically a complete mutant protein."),
        table(("Source / pass", "Calls", "ALT", "ALT >=20", "Changed protein", "Changed ncORF", "Errors"),
              [(r["source_id"] + " / " + r["pass_id"], c["nominated"], c["alt"], c["alt20"],
                c["changed_protein"], _ncorf_count(c, "changed_nc"), c["errors"])
               for r, c, _, _, _ in analyses], (150, 55, 50, 60, 55, 85, 55)),
        p("<b>At least 20 supporting fragments.</b> ALT support counts the focal allele. "
          "Exact spans additionally support the displayed coding path; single-read spans exclude merged mates."),
        table(("Source / pass", "ALT", "Changed protein spans", "Single-read spans", "Changed ncORF spans"),
              [(r["source_id"] + " / " + r["pass_id"], c["alt20"],
                c["changed_protein_span20"], c["changed_protein_single20"], _ncorf_count(c, "changed_nc_span20"))
               for r, c, _, _, _ in analyses], (170, 55, 95, 95, 95)),
        p("<b>Reference comparisons of retained protein contexts.</b> A context with "
          "conflicting or unavailable reference comparisons remains unresolved. "
          "Reference divergence and a focal-allele change are separate measurements."),
        table(("Source / pass", "Reference-identical", "Divergent", "Unresolved"),
              [(r["source_id"] + " / " + r["pass_id"], c["reference_identical_contexts"],
                c["amino_acid_divergent_contexts"], c["unresolved_contexts"])
               for r, c, _, _, _ in analyses], (210, 100, 100, 100)),
    ])
    return story


def _exemplar_candidate_details(ctx: _CohortReportContext, row, event, alt, nc_candidate, intro):
    """Extract display fields and append model-specific intro paragraphs for one exemplar."""
    p = ctx.p
    if nc_candidate is not None:
        candidate = nc_candidate
        intro.append(p(escape(candidate["orf_id"] + " | " + candidate["sequence_extent"]), "Small"))
        evidence = candidate["reference_evidence"]
        studies = evidence.get("ribosome_studies", [])
        summaries = evidence.get("summaries", [])
        evidence_sources = sorted({s.get("source", "") for s in summaries} - {""})
        intro.append(p("Reference ORF: " + escape(candidate["reference_source"] +
            ("; Ribo-seq: " + ", ".join(studies) if studies else "")) +
            ("; catalogue evidence: " + escape(", ".join(evidence_sources)) if evidence_sources else "") +
            f"; {len(evidence.get('peptides', []))} imported peptide evidence records. "
            "These support the reference ORF in other experiments; mutant translation is untested.", "Small"))
        v = row["nomination"]
        return dict(
            candidate=candidate, comparison=candidate,
            protein=candidate["protein_sequence"], interval=candidate["mutation_interval"],
            reference=candidate["reference_protein_window"], stop=candidate["ends_with_stop_codon"],
            coverage=candidate["coding_support"], contributors=candidate["rna_support"]["fragments"],
            delta=len(v["ref"]) - len(v["alt"]),
        )
    proteins = event["protein_hypotheses"]
    if not proteins:
        intro.append(p(("RNA ALT is observed" if alt else "No RNA ALT support was observed under these settings") +
                       "; no protein sequence was reconstructed.", "Small"))
        intro.append(p(escape(_unframed_rna_description(event)), "Small"))
        intro.append(p("The full result retains ncORF model outcomes and original RNA evidence. "
                       "RNA depth alone does not establish initiation or translation.", "Small"))
        return None
    candidate = next((x for x in proteins if
        protein_comparison_status(x, focal=True) == "amino_acid_divergent"), proteins[0])
    translation = best_supported_translation(candidate)
    comparison = translation["reference_comparison"]
    intro.append(p(escape(", ".join(candidate["transcript_ids"])) + " | " +
                   escape(candidate["n_terminus"] + "; " + candidate["c_terminus"]), "Small"))
    if "model_translation_count" in candidate:
        intro.append(p(f"Across {candidate['model_translation_count']} retained translation models: "
            "annotation comparison " + escape(candidate["model_comparison_status"]) +
            "; focal comparison " + escape(candidate["model_focal_comparison_status"]) + ".", "Small"))
    if candidate.get("model_focal_comparison_status") == "unresolved":
        intro.append(p("The focal comparison across retained reference models is unresolved; "
                       "this alignment shows one path, not a resolved model choice.", "Small"))
    return dict(
        candidate=candidate, comparison=comparison,
        protein=candidate["amino_acids"], interval=candidate["mutation_interval"],
        reference=comparison["reference_protein_window"] if comparison else "",
        stop=candidate["ends_with_stop_codon"], coverage=translation["coding_support"],
        contributors=candidate["rna_support"]["fragments"],
        delta=comparison["reference_allele_length"] - comparison["observed_allele_length"],
    )


def _exemplar_story(ctx: _CohortReportContext, category, exemplar_index, row, nc_candidate):
    """Build flowables for one small-variant or ncORF exemplar."""
    p, styles = ctx.p, ctx.styles
    event, alt = _counts(row)
    title = ("/".join(row["gene_names"]) or "Unassigned gene") + " | " + row["igv"]
    intro = [p("<b>" + escape(title) + "</b>"),
             p(escape(event["variant"]["description"]) + f" | {alt:,} ALT fragments", "Small")]
    if exemplar_index == 0:
        intro.insert(0, Paragraph(escape(category) + " exemplars", styles["Heading2"]))
    prediction = event.get('reference_prediction')
    if prediction:
        intro.append(p('Annotation prediction: ' + escape(prediction['effect_class'] + ' ' +
            (prediction.get('description') or '')), 'Small'))
    if row["nomination"].get("origin_conflict"):
        intro.append(p("<b>Normal-call overlap:</b> " + escape(row["nomination"]["origin_conflict"]) +
                       ". Tumor specificity is unresolved.", "Small"))
    if row['nomination'].get('normal_evidence_status'):
        intro.append(p(escape(row['nomination']['normal_evidence_status']), 'Small'))

    details = _exemplar_candidate_details(ctx, row, event, alt, nc_candidate, intro)
    if details is None:
        return [KeepTogether(intro)]

    coverage = details["coverage"]
    comparison = details["comparison"]
    protein = details["protein"]
    interval = details["interval"]
    spans = coverage["allele_observation_span_support"]["fragments"]
    single = coverage["single_read_span_support"]["fragments"]
    strength = ("High coverage of the displayed interval" if spans >= 20 else
                "Limited full-window support" if spans >= 2 else
                "Single-fragment full-window support" if spans == 1 else
                "Tiling only: no exact full-window observation")
    intro.append(p("<b>" + strength + "</b>", "Small"))
    intro.append(p(f"{len(protein)} aa; {details['contributors']:,} context contributors; "
                   f"{spans:,} exact spans for the displayed nucleotide path, "
                   f"including {single:,} single-original-read spans.", "Small"))
    paired = coverage.get("paired_template_span_support")
    if paired is not None:
        intro.append(p(f"{paired['fragments']:,} merged paired-template spans; "
                       "these count observed mate sequence, not the unsequenced insert.", "Small"))
    columns = aligned_protein_columns(
        details["reference"], protein, interval, allele_length_delta=details["delta"],
        frameshift=details["candidate"]["frameshift"], stop=details["stop"],
        reference_stop=comparison.get("reference_stop_in_context", False))
    sequence_panels = [SequencePanel(columns[start:start + 80], interval,
                                     coverage["fragment_depth"],
                                     origins=comparison.get("amino_acid_origins"))
                       for start in range(0, len(columns), 80)]
    if comparison and comparison["focal_amino_acid_change"] is False:
        intro.append(p("The focal allele does not change this displayed amino-acid context.", "Small"))
    elif comparison and comparison["focal_amino_acid_change"] is None:
        intro.append(p("The focal amino-acid comparison remains unresolved.", "Small"))
    items = [KeepTogether(intro + sequence_panels[:1])]
    for panel in sequence_panels[1:]:
        items.append(panel)
        items.append(Spacer(1, 7))
    return items


def _analysis_section(ctx: _CohortReportContext, analysis_index, analysis):
    """Build the per-pass landscape, category breakdown, and exemplar sections."""
    result, counts, categories, depths, examples = analysis
    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = []
    if analysis_index and counts['processed'] > 1:
        story.append(PageBreak())
    story.extend([
        Paragraph(escape(result["source_id"] + " / " + result["pass_id"]), styles["Heading2"]),
        p(f"{counts['processed']:,}/{counts['nominated']:,} nominations evaluated; {counts['alt']:,} RNA ALT-supported. " +
          _ncorf_scope_description(counts) +
          f"{counts['unresolved_chromosomes']:,} nominations have unresolved chromosomes: "
          "their RNA support is unmeasured and excluded from depth distributions."),
    ])
    if counts['processed'] > 1:
        story.extend([
            Image(str(_category_landscape(result, categories, depths, ctx.figures)), width=510, height=255),
            p("Variant categories use the DNA allele and its selected annotation effect, independently of RNA "
              "support. Other non-SNV includes indels without resolved coding consequences. "
              "Unprocessed calls have no inferred support state." if counts["dna_categorized"] == sum(categories.values()) else
              "These saved categories include older RNA-dependent assignments. Recompute the analysis "
              "to obtain DNA categories independent of RNA support.", "Small"),
            table(("Variant category", "Evaluated calls"), sorted(categories.items()), (330, 180)),
        ])
    displayed_variants = set()
    category_order = (
        "SNV", "Frameshift", "In-frame indel", "Other non-SNV",
        "ncORF", "ALT without changed protein", "Normal-call overlap", "Highlighted loci",
    )
    for category in category_order:
        selected = sorted(examples.get(category, []), key=lambda row: -row[0])[:3 if category == "SNV" else 5]
        if category == 'Highlighted loci':
            selected = [entry for entry in selected if entry[1]['igv'] not in displayed_variants]
        for exemplar_index, (_, row, nc_candidate) in enumerate(selected):
            displayed_variants.add(row['igv'])
            story.extend(_exemplar_story(ctx, category, exemplar_index, row, nc_candidate))
    return story


def _reproducibility_and_provenance_sections(ctx: _CohortReportContext, sources, results):
    """Build interpretation notes, source provenance, matched-normal scopes, inputs, and inventory."""
    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = [
        Spacer(1, 12), Paragraph("Evidence interpretation and reproducibility", styles["Heading2"]),
        p(f'<font color="{MUTANT}">&#9632;</font> Focal difference / deletion boundary &nbsp; '
          f'<font color="{GERMLINE}">&#9632;</font> Supplied germline &nbsp; '
          f'<font color="{COSOMATIC}">&#9632;</font> Co-somatic &nbsp; '
          f'<font color="{UNKNOWN}">&#9632;</font> Unclassified difference'),
        p("Reference-matching residues remain neutral. Context contributors need not span the "
          "displayed coding window. Exact allele-observation spans can use overlapping merged mates; "
          "single-original-read spans are reported separately. Coverage is measured on the selected "
          "nucleotide path; it is not summed over alternatives."),
        p("Reference ORF translation evidence comes from other experiments and does not establish "
          "translation of this sample's mutant sequence. No unobserved RNA sequence is filled from reference."),
        p("The cohort TSV lists source results and their checksums. To regenerate reports from verified "
          "outputs, run cohort-report with the original manifest and --render-only."),
    ]
    if any(row["family"] == "sv_rna" for row in ctx.summary.get("additional", [])
           if row["task"].get("sample_id") == ctx.sample_id):
        story.append(p("Each SV paths table retains the RNA, placements, annotated translations and an example "
                       "observation for each nonzero exact count. Local RNA matches alone cannot establish "
                       "somatic causation or protein expression."))
    for index, source in enumerate(sources):
        if index == 0:
            story.extend([
                Paragraph("Source provenance", styles["Heading2"]),
                p("Source fields are listed below. Full provenance and complete checksums remain in the "
                  "cohort manifest and recorded receipts.", "Small"),
            ])
        source_label = p("<b>" + escape(source.get("label", source["source_id"])) + "</b>", "Small")
        source_label.keepWithNext = True
        story.append(source_label)
        story.append(table(("Field", "Recorded value"), _provenance_rows(source["provenance"]),
                           (170, 340), split_rows=True))
    story.extend(_matched_normal_sections(ctx, results))
    story.extend(_inputs_and_inventory_sections(ctx, results))
    return story


def _matched_normal_sections(ctx: _CohortReportContext, results):
    """Build matched-normal evidence scope tables when recorded in small-variant results."""
    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = []
    normal_scopes = {result['matched_normal_scope']['receipt_sha256']: result['matched_normal_scope']
                     for result in results if result.get('matched_normal_scope')}
    for digest, scope in normal_scopes.items():
        story.extend([
            Paragraph('Matched-normal evidence scope', styles['Heading2']),
            p(escape(scope['interpretation']), 'Small'),
            p('Assessment receipt: ' + escape(scope['receipt_input']) + ' [' + digest[:16] + ']. '
              'Unavailable territory and absent variant-only calls do not establish reference. '
              'Caller products from the same library are not independent specimens.', 'Small'),
            table(('Allele state', 'Nominations'), sorted(scope['allele_states'].items()), (410, 100)),
        ])
        selected = [row for row in scope['source_inventory'] if row['selected']]
        if selected:
            story.append(table(('Source / specimen / library', 'Caller / evidence', 'Confidence policy'),
                [(row['source_id'] + '\n' + row['specimen_id'] + '\n' + row['library_id'],
                  row['caller'] + '\n' + row['evidence_kind'],
                  row['policy']['genotype_quality_field'] + ' >= ' + str(row['policy']['minimum_genotype_quality']) +
                  '; DP / indel ' + row['policy'].get('indel_depth_field', 'DP') +
                  ' / block MIN_DP >= ' + str(row['policy']['minimum_depth']) +
                  ('; unfiltered accepted' if row['policy']['allow_unfiltered'] else '; PASS required'))
                 for row in selected], (230, 130, 150)))
        excluded = Counter(row['selection_reason'] for row in scope['source_inventory'] if not row['selected'])
        if excluded:
            story.append(table(('Excluded or unavailable product: reason', 'Files'), sorted(excluded.items()), (450, 60)))
        story.append(p(f"{scope['background_alleles']:,} genotype-indexed background alleles; "
                       f"query flank {scope['background_flank']:,} bases; "
                       f"{scope.get('background_region_count', 0):,} explicitly requested background regions. "
                       'Region overlap selects complete observed genotype records; it does not establish '
                       'reference confidence throughout those regions. The pinned normal receipt contains '
                       'every source ID, exact VCF sample, processing relationship, acquisition interval, '
                       'file/index digest, rejected record and background-allele provenance.', 'Small'))
    return story


def _inputs_and_inventory_sections(ctx: _CohortReportContext, results):
    """Build pinned input digest tables and optional complete source inventory."""
    p, table, styles = ctx.p, ctx.table, ctx.styles
    story = []
    input_keys = set()
    for result in results:
        input_keys.update(result.get('identity', {}).get('inputs', {}))
    for entry in ctx.summary.get('additional', []):
        if entry['task'].get('sample_id') == ctx.sample_id and entry['status'] == 'recorded':
            input_keys.update(entry['identity']['inputs'])
            if entry['task'].get('locus_annotations'):
                input_keys.add(entry['task']['locus_annotations'])
    if input_keys:
        story.extend([
            Paragraph('Reference and analysis inputs', styles['Heading2']),
            p('SHA-256 prefixes identify the pinned files. Full digests, original source records '
              'and paths are retained in the cohort manifest and per-source receipts.', 'Small'),
            table(('Input', 'Description', 'SHA-256 prefix'),
                  [(key, ctx.manifest['files'][key].get('description', Path(ctx.manifest['files'][key]['path']).name),
                    ctx.manifest['files'][key]['sha256'][:16]) for key in sorted(input_keys)], (150, 260, 100)),
        ])
    if ctx.sample.get('source_inventory'):
        descriptor = ctx.manifest['files'][ctx.sample['source_inventory']]
        inventory_path = Path(ctx.summary['manifest']).parent / descriptor['path']
        if file_sha256(inventory_path) != descriptor['sha256']:
            raise ValueError('Source inventory digest mismatch')
        inventory = read_json(inventory_path)
        story.extend([Paragraph('Complete source inventory', styles['Heading2']),
                      p(escape(inventory['scope']), 'Small')])
        for kind in dict.fromkeys(row['kind'] for row in inventory['sources']):
            selected = [row for row in inventory['sources'] if row['kind'] == kind]
            story.append(Paragraph(escape(kind) + f' ({len(selected)} files)', styles['Heading2']))
            story.append(table(('Source / source identifier', 'Timepoint', 'Assessment state'),
                [(row['label'] + ' [' + row['source_id'][:12] + ']', row.get('timepoint', ''), row['state'])
                 for row in selected], (250, 55, 205)))
        story.append(p('Original URLs, full source IDs, available checksums and snapshot identities are in the '
                       'pinned source-inventory JSON beside the cohort manifest.', 'Small'))
    return story


def write_cohort_reports(manifest, summary, output):
    """Render per-sample PDFs and standalone figures without rerunning analysis."""
    output = Path(output)
    directory = output / "pdf"
    directory.mkdir(exist_ok=True)
    styles, p, table, footer = _build_cohort_styles()

    paths = []
    for sample in manifest["samples"]:
        sample_id = sample["sample_id"]
        source_ids = set(sample.get("source_ids", [s["source_id"] for s in summary["sources"]
                                                   if s["sample_id"] == sample_id]))
        sources = [s for s in summary["sources"] if s["source_id"] in source_ids]
        results = [r for r in summary["small_variants"] if r["source_id"] in source_ids]
        analyses = [(r, *_collect(r, sample.get('highlight_variants', []))) for r in results
                    if r.get('status') in ('completed', 'completed_with_errors', 'in_progress')]
        figures = output / "figures" / sample_id
        figures.mkdir(parents=True, exist_ok=True)
        write_json(figures / "summary.json", [dict(source_id=r["source_id"], pass_id=r["pass_id"],
                   counts=dict(c), categories=dict(categories)) for r, c, categories, _, _ in analyses])
        report = directory / (sample_id + "_RNA_evidence.pdf")
        ctx = _CohortReportContext(
            manifest=manifest,
            summary=dict(summary, additional=[entry for entry in summary.get("additional", [])
                                              if entry["task"]["source_id"] in source_ids]),
            sample=sample,
            sample_id=sample_id,
            figures=figures,
            p=p,
            table=table,
            styles=styles,
        )
        story = _source_coverage_section(ctx, sources, results)
        story.extend(_summary_tables_section(ctx, analyses))
        for analysis_index, analysis in enumerate(analyses):
            story.extend(_analysis_section(ctx, analysis_index, analysis))
        story.extend(_additional_sections(ctx))
        story.extend(_reproducibility_and_provenance_sections(ctx, sources, results))
        doc = SimpleDocTemplate(str(report), pagesize=letter, leftMargin=42, rightMargin=42,
                                topMargin=42, bottomMargin=48, title=sample_id + " RNA evidence", invariant=1)
        doc.build(story, onFirstPage=footer, onLaterPages=footer)
        paths.append(report)
    write_json(output / "report_files.json", [dict(path=str(p.relative_to(output)), sha256=file_sha256(p)) for p in paths])
    return paths
