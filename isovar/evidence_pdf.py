"""Vector figures shared by source audits and the VCF/BAM evidence command.

ReportLab is optional; callers import this module only when writing a PDF.
"""

from collections import Counter
from html import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.platypus import (
    Flowable, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle,
)

from .evidence_report import AA_BINS, READ_BINS, aa_bin, read_bin, variant_type


NAVY = colors.HexColor("#18334b")
TEAL = colors.HexColor("#0f706d")
ORANGE = colors.HexColor("#ba5a29")
GRAY = colors.HexColor("#526373")
PALE = colors.HexColor("#eaf1f4")
BAR_COLORS = (TEAL, ORANGE, NAVY, GRAY, colors.HexColor("#7e5fa0"),
              colors.HexColor("#558b2f"))


class EvidenceFunnel(Flowable):
    """Nested counts for one variant class; widths are schematic."""

    def __init__(self, counts=None, *, stages=None, width=512):
        super().__init__()
        self.counts = counts
        self.width = width
        if stages is not None:
            self.stages = tuple(stages)
        elif counts is not None:
            self.stages = (
                ("Small variants in DNA source", counts["total"]),
                ("Any annotated exon involved", counts["exonic"]),
                ("Exonic with tumor RNA ALT reads", counts["exonic_alt"]),
                ("Exonic with local protein context", counts["exonic_product"]),
                ("Exonic focal amino-acid change", counts["exonic_changed_product"]),
            )
        else:
            raise ValueError("Provide counts or stages")
        if not self.stages or any(a[1] < b[1] or b[1] < 0
                                  for a, b in zip(self.stages, self.stages[1:])):
            raise ValueError("Funnel stages must be nonnegative nested counts")
        self.height = 11 + len(self.stages) * 40

    def draw(self):
        c = self.canv
        total = self.stages[0][1]
        for index, (label, value) in enumerate(self.stages):
            box_width = self.width - index * 60
            left = (self.width - box_width) / 2
            bottom = self.height - 36 - index * 40
            c.setFillColor(TEAL if index == len(self.stages) - 1
                           else NAVY if index == 0 else PALE)
            c.roundRect(left, bottom, box_width, 33, 7, fill=1, stroke=0)
            dark = index in (0, len(self.stages) - 1)
            c.setFillColor(colors.white if dark else NAVY)
            c.setFont("Helvetica-Bold", 9)
            c.drawString(left + 12, bottom + 19, label)
            c.setFont("Helvetica", 8.2)
            pct = 100 * value / total if total else 0
            c.drawString(left + 12, bottom + 7, f"{value:,}  /  {pct:.1f}% of input")
            if index < len(self.stages) - 1:
                c.setStrokeColor(GRAY)
                c.line(self.width / 2, bottom - 3, self.width / 2, bottom - 7)
        c.setFillColor(GRAY)
        c.setFont("Helvetica-Oblique", 7)
        c.drawString(0, 2, "Boxes show subset order; widths are schematic, not scaled to count.")


class ProteinComparisonFlowable(Flowable):
    """Draw two local protein windows anchored at the mutation boundary."""

    def __init__(self, reference, mutant, mutation_start, mutation_end,
                 *, point_change=False, width=512):
        super().__init__()
        if not 0 <= mutation_start <= mutation_end <= len(mutant):
            raise ValueError("Invalid mutant protein mutation interval")
        if reference[:mutation_start] != mutant[:mutation_start]:
            raise ValueError("Reference and mutant do not share the reported prefix")
        if point_change and (len(reference) != len(mutant) or
                             reference[mutation_end:] != mutant[mutation_end:]):
            raise ValueError("Point-change reference and mutant flanks disagree")
        if point_change and reference[mutation_start:mutation_end] == mutant[
                mutation_start:mutation_end]:
            raise ValueError("Point-change example has no amino-acid divergence")
        self.reference = reference
        self.mutant = mutant
        self.mutation_start = mutation_start
        self.mutation_end = mutation_end
        self.point_change = point_change
        self.width = width
        self.height = 47

    def draw(self):
        c = self.canv
        c.setFillColor(PALE)
        c.roundRect(0, 0, self.width, self.height, 5, fill=1, stroke=0)
        font, size = "Courier-Bold", 9
        advance = 5.4
        x0 = 53
        c.setStrokeColor(colors.HexColor("#b9cbd2"))
        boundary = x0 + self.mutation_start * advance - 2
        c.line(boundary, 5, boundary, 42)
        for label, sequence, y, highlight in (
                ("REF", self.reference, 28, ORANGE),
                ("MUT", self.mutant, 10, TEAL)):
            c.setFont("Helvetica-Bold", 8)
            c.setFillColor(highlight)
            c.drawString(10, y, label)
            c.setFont(font, size)
            padded = sequence.ljust(max(len(self.reference), len(self.mutant)), "-")
            for index, residue in enumerate(padded):
                changed = self.mutation_start <= index < (
                    self.mutation_end if self.point_change else len(sequence))
                c.setFillColor(GRAY if residue == "-" else highlight if changed else NAVY)
                c.drawString(x0 + index * advance, y, residue)


class BinnedBars(Flowable):
    """Compact vector histogram with count labels and optional two-class bars."""

    def __init__(self, title, bins, values, *, classes=None, width=512):
        super().__init__()
        self.title = title
        self.bins = tuple(bins)
        self.values = values
        self.classes = classes
        self.width = width
        self.height = 37 + len(self.bins) * 24 + (16 if classes else 0)

    def draw(self):
        c = self.canv
        c.setFillColor(NAVY)
        c.setFont("Helvetica-Bold", 9.5)
        c.drawString(0, self.height - 12, self.title)
        if self.classes:
            count_left = 265
            column_width = (self.width - count_left) / len(self.classes)
            c.setFont("Helvetica-Bold", 7)
            for index, (name, color) in enumerate(zip(self.classes, BAR_COLORS)):
                center = count_left + (index + 0.5) * column_width
                c.setFillColor(color)
                c.drawCentredString(center, self.height - 29, name)
        top = self.height - (42 if self.classes else 28)
        bar_left, bar_width = (76, 175) if self.classes else (105, self.width - 225)
        maximum = max((sum(self.values.get(label, ())) if self.classes
                       else self.values.get(label, 0) for label in self.bins), default=0)
        for index, label in enumerate(self.bins):
            y = top - index * 24
            c.setFillColor(GRAY)
            c.setFont("Helvetica", 7.7)
            c.drawRightString(bar_left - 9, y + 2, label)
            c.setFillColor(PALE)
            c.roundRect(bar_left, y - 3, bar_width, 13, 3, fill=1, stroke=0)
            if self.classes:
                values = self.values.get(label, ())
                scale = bar_width / maximum if maximum else 0
                offset = 0
                for class_index, (number, color) in enumerate(zip(values, BAR_COLORS)):
                    c.setFillColor(color)
                    c.rect(bar_left + offset, y - 3, number * scale, 13, fill=1, stroke=0)
                    offset += number * scale
                    center = count_left + (class_index + 0.5) * column_width
                    c.setFont("Helvetica-Bold", 7)
                    c.drawCentredString(center, y + 1, f"{number:,}")
            else:
                value = self.values.get(label, 0)
                c.setFillColor(TEAL)
                c.rect(bar_left, y - 3, bar_width * value / maximum if maximum else 0,
                       13, fill=1, stroke=0)
                c.setFillColor(NAVY)
                c.setFont("Helvetica", 7.4)
                c.drawRightString(self.width, y + 2, f"{value:,}")


def read_support_figures(reads_by_class, *, scope="variant", width=512):
    """Distributions of ALT reads by type, with and without zero-support calls."""
    return support_by_class_figures(
        reads_by_class, ("SNV", "insertion", "deletion", "replacement"),
        title=f"ALT reads per {scope}", width=width)


def support_by_class_figures(values_by_class, class_order, *, title, width=512):
    """Paired binned distributions in the supplied evidence unit and classes."""
    classes = tuple(name for name in class_order if name in values_by_class)
    counts = {name: Counter(read_bin(n) for n in values_by_class.get(name, ()))
              for name in classes}
    figures = []
    for suffix, bins in (("all records", READ_BINS),
                         ("positive support only", READ_BINS[1:])):
        values = {label: tuple(counts[name][label] for name in classes) for label in bins}
        figures.append(BinnedBars(f"{title}: {suffix}", bins, values,
                                  classes=classes, width=width))
    return figures


def viral_support_figures(contigs, *, width=512):
    """Count selected viral contigs by aligned and sequence-assigned fragments."""
    figures = []
    for field, label in (("aligned_fragments", "aligned"),
                         ("sequence_assigned_fragments", "sequence-assigned")):
        counts = Counter(read_bin(int(row[field])) for row in contigs)
        for suffix, bins in (("all selected contigs", READ_BINS),
                             ("positive support only", READ_BINS[1:])):
            figures.append(BinnedBars(
                f"Viral contigs by {label} fragments: {suffix}", bins, counts,
                width=width))
    return figures


def sv_callset_support_figures(report, *, width=512):
    """Class-stratified exon-involved SV support distributions, keeping units separate.

    Emits paired ``all records`` (including zeros) and ``positive support only``
    (excluding zeros) vector bar charts for each assessed support unit in a
    ``isovar.sv_callset_support.v1`` report without equating breakpoint-screen
    candidates to validated event-linked junction fragments.
    """
    from .sv_callset_support import SV_EVENT_CLASSES

    figures = []
    distributions = report.get("distributions", {})
    call_set = report.get("call_set_id") or report.get("source") or "SV call set"
    for key, label in (
        ("exon_involved_breakpoint_screen", "breakpoint-screen candidates"),
        ("exon_involved_validated_junction", "validated event-linked junctions"),
    ):
        dist = distributions.get(key)
        if not dist or not dist.get("values_by_class"):
            continue
        unit = dist.get("unit") or label
        title = f"{call_set} exon-involved SVs ({unit.replace('_', ' ')})"
        figures.extend(
            support_by_class_figures(
                dist["values_by_class"], SV_EVENT_CLASSES, title=title, width=width
            )
        )
    return figures


def altered_aa_figures(aa_counts, *, width=512, marked=False):
    """Verified differences, or explicitly requested marked spans, in top contexts."""
    counts = Counter(aa_bin(n) for n in aa_counts)
    label = "Marked AA positions" if marked else "Verified residue differences"
    return [
        BinnedBars(label + ": all ALT-observed calls", AA_BINS,
                   counts, width=width),
        BinnedBars(label + ": excluding one-residue calls",
                   tuple(label for label in AA_BINS if label != "1"),
                   counts, width=width),
    ]


def write_generic_report(path, calls, annotations, summary, sources, self_scores,
                         *, catalog_assessed=False):
    """Write a portable, vector-figure PDF for one VCF and RNA alignment set."""
    from . import __version__

    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name="EvidenceTitle", parent=styles["Title"],
                              fontName="Helvetica-Bold", fontSize=19, leading=23,
                              textColor=NAVY, spaceAfter=10))
    styles.add(ParagraphStyle(name="EvidenceBody", parent=styles["Normal"],
                              fontSize=8.5, leading=12, textColor=NAVY,
                              spaceAfter=8))
    styles.add(ParagraphStyle(name="EvidenceSection", parent=styles["Heading2"],
                              fontSize=12, leading=15, textColor=TEAL,
                              spaceBefore=10, spaceAfter=7))
    styles.add(ParagraphStyle(name="EvidenceCell", parent=styles["Normal"],
                              fontSize=8, leading=10, textColor=NAVY))
    p = lambda value, style="EvidenceBody": Paragraph(escape(str(value)), styles[style])

    def table(headers, rows, widths):
        content = [[p(value, "EvidenceCell") for value in headers]]
        content.extend([[p(value, "EvidenceCell") for value in row] for row in rows])
        result = Table(content, colWidths=widths, repeatRows=1, hAlign="LEFT")
        result.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), PALE),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, PALE]),
            ("LINEBELOW", (0, 0), (-1, 0), 1, TEAL),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 6),
            ("RIGHTPADDING", (0, 0), (-1, -1), 6),
            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ]))
        return result

    counts = summary["counts"]
    title = f"{sources['sample_id']}: variant and RNA evidence"
    story = [Spacer(1, 8), p(title, "EvidenceTitle"),
             p(f"DNA variant set: {sources['dna_source']} | RNA alignment: {sources['rna_source']}"),
             p("Counts refer to loaded small-variant alleles and this RNA read set. "
               "Reference annotation, observed ALT reads and local Isovar protein "
               "contexts are distinct evidence layers. Annotation is not assessed "
               "for unresolved chromosome rows; these remain in the input total."),
             p("Variant-to-RNA funnel", "EvidenceSection"), EvidenceFunnel(counts),
             p("Outcome counts", "EvidenceSection"),
             table(("Measure", "Count", "Interpretation"), (
                 ("Loaded small variants", f"{counts['total']:,}", "VCF alleles retained by the loader"),
                 ("Any annotated exon", f"{counts['exonic']:,}", "At least one changed base or insertion flank"),
                 ("Reference coding effect", f"{counts['coding']:,}", "Any coding-sequence-changing Varcode effect"),
                 ("RNA ALT-observed", f"{counts['alt']:,}", "Original allele-spanning read evidence"),
                 ("Unresolved chromosome", f"{counts['unresolved_chromosomes']:,}", "RNA support not measured; see per-call diagnostics"),
                 ("Local protein context", f"{counts['product']:,}", "At least one translated local window"),
                 ("Focal amino-acid change", f"{counts['focal_changed_calls']:,}", "Focal-allele counterfactual differs on the same RNA"),
             ), (190, 67, 255)), PageBreak(),
             p("RNA alternate-read support by variant type", "EvidenceSection")]
    story.extend(read_support_figures(summary["reads_by_class"]))
    story.extend((p("The first panel includes assessed calls with zero ALT reads. "
                    "Unresolved chromosomes are excluded because support was not measured. The second "
                    "conditions on positive ALT support. Bars count variants, with "
                    "classes shown in legend order."),))
    if counts["exonic"] < counts["total"] - counts["unresolved_chromosomes"]:
        story.extend((PageBreak(), p("RNA alternate-read support: exon-involved variants", "EvidenceSection")))
        story.extend(read_support_figures(summary["exonic_reads_by_class"], scope="exon-involved variant"))
    else:
        story.append(p("Every assessed call is exon-involved; the plots above also describe that subset."))
    story.extend((p("An exon-involved call intersects any annotated exon at a "
                    "changed reference base, or at an insertion flank. Both "
                    "panels retain SNVs, insertions, deletions and replacements. "
                    "This VCF/BAM command does not interpret symbolic SVs."), PageBreak(),
                  p("Verified reference differences in local contexts", "EvidenceSection")))
    story.extend(altered_aa_figures(summary["aa_counts"]))
    story.extend((p("One top-ranked local context is counted per ALT-observed call. "
                    "Counts include verified substituted, inserted and deleted residues. "
                    "Zero can be a synonymous context; stop changes are separate. "
                    "Missing or conflicting comparisons remain unresolved. The second panel "
                    "excludes one-residue differences. Marked mutation spans are retained "
                    "separately in TSV/JSON; they are not changed-residue counts."),
                  table(("Reference comparison", "Contexts", "Calls with this state"),
                        [(label, counts[state + "_contexts"], counts[state + "_calls"])
                         for state, label in (("reference_identical", "Reference-identical"),
                                              ("amino_acid_divergent", "Amino-acid-divergent"),
                                              ("unresolved", "Unresolved"))], (250, 100, 162)),
                  p("Calls can have alternative contexts in different states and are not added. "
                    "Reference divergence alone does not attribute differences to the focal variant. "
                    "Neither comparison establishes observed translation."), PageBreak(),
                  p("Mutation classes and examples", "EvidenceSection")))
    story.append(table(("Category", "Count", "Scope"), (
        ("DNA-predicted frameshift", f"{counts['frameshift']:,}",
         "Top Varcode effect; %s calls have RNA ALT support" % counts["frameshift_alt"]),
        ("ncORF coding-block overlap", f"{counts['ncorf']:,}" if catalog_assessed else
         "not assessed", "Reference candidate; mutant ncORF translation not called"),
        ("Productive SV", "not assessed", "This command accepts small-variant VCF alleles"),
    ), (190, 95, 227)))

    def example_table(heading, chosen, *, score=False):
        story.append(p(heading, "EvidenceSection"))
        if not chosen:
            story.append(p("No qualifying local product was observed or scored."))
            return
        rows = []
        for call in chosen[:3]:
            ident = call["call_id"]
            protein = summary["top"][ident]
            measure = (f"{int(call['alt_reads']):,} ALT reads; "
                       f"{protein.get('contributor_fragments', '?')} contributors; "
                       f"{protein.get('window_fragments', '?')} exact window fragments "
                       f"({protein.get('single_read_fragments', '?')} single-read, "
                       f"{protein.get('paired_template_fragments', '?')} merged-pair)")
            if score:
                novel, total = self_scores[ident]
                measure += f"; {novel}/{total} novel 9-mers"
            sequence = protein["protein_sequence"]
            annotation = annotations[ident]
            label = " | ".join(str(value) for value in (annotation.get("gene"), annotation.get("top_effect"), ident) if value)
            rows.append((label, variant_type(call), measure,
                         sequence[:29] + ("..." if len(sequence) > 29 else "")))
        story.append(table(("Gene / effect / call", "Type", "Support / self screen", "Local sequence"),
                           rows, (150, 45, 125, 192)))

    translated = [call for call in calls if call["call_id"] in summary["top"]]
    translated.sort(key=lambda call: (-int(call["alt_reads"]), call["call_id"]))
    example_table("Highest RNA ALT support with local products", translated)
    scored = [call for call in translated if call["call_id"] in self_scores
              and self_scores[call["call_id"]][1]]
    scored.sort(key=lambda call: (
        -self_scores[call["call_id"]][0] / self_scores[call["call_id"]][1],
        -self_scores[call["call_id"]][0],
        -int(call["alt_reads"]), call["call_id"]))
    if self_scores:
        example_table("Least reference-self-like local contexts", scored, score=True)
    else:
        story.append(p("Reference-self comparison", "EvidenceSection"))
        story.append(p("Not assessed. Supply --self-fasta to screen exact "
                       "mutation-overlapping 9-mers."))
    example_table("Highest supported non-SNV local products",
                  [call for call in translated if call["class"] != "SNV"])
    story.append(p("Self comparison, when requested, measures distinct "
                   "mutation-overlapping 9-mers absent from the supplied reference "
                   "protein FASTA. It is not patient-specific self, MHC binding, "
                   "presentation, or immunogenicity. Local products are not "
                   "full-length mutant isoforms."))
    if sources.get("self_fasta_sha256"):
        story.append(p("Reference protein FASTA: %s | SHA-256: %s" % (
            sources["self_fasta"], sources["self_fasta_sha256"])))

    story.extend((p("Per-call RNA evidence", "EvidenceSection"),
                  p("Read counts describe original sequenced segments; fragments group mates. "
                    "A dash means unmeasured or unavailable. Zero means assessed without support.")))
    def measured(value):
        return "-" if value is None or value == "" else str(value)
    rows = []
    for call in calls:
        annotation = annotations[call["call_id"]]
        name = " | ".join(str(value) for value in (annotation.get("gene"), annotation.get("top_effect")) if value) or "-"
        rows.append((name, call["call_id"],
                     measured(call.get("alt_reads")) + " / " + measured(call.get("alt_fragments")),
                     measured(call.get("ref_reads")) + " / " + measured(call.get("other_reads")),
                     call["rna_status"].replace("_", " ") + "; " + measured(call.get("protein_count")) + " local proteins"))
    story.append(table(("Gene / top effect", "Call", "ALT reads / fragments", "REF / other reads", "RNA / protein outcome"),
                       rows, (115, 112, 85, 75, 125)))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.setFillColor(GRAY)
        canvas.drawString(50, 30, f"ISOVAR {__version__} | {sources['sample_id']}")
        canvas.drawRightString(562, 30, f"page {doc.page}")
        canvas.restoreState()

    document = SimpleDocTemplate(str(path), pagesize=letter, leftMargin=50,
                                 rightMargin=50, topMargin=48, bottomMargin=48,
                                 title=title, author="Isovar evidence report", invariant=1)
    document.build(story, onFirstPage=footer, onLaterPages=footer)
