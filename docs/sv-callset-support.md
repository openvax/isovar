# Complete SV call-set exon involvement and RNA support

Per-event `isovar sv-rna` JSON exports validate individual nominated structural
variants, but they do not supply a whole-call-set denominator for exon-involved
SV distributions. `isovar.sv_callset_support` provides a reusable workflow to
ingest complete nominated SV call sets, annotate exon involvement by SV class,
join RNA support without conflating measurement units, and render paired
all-records and positive-only vector figures.

## Exon-involvement semantics

`annotate_sv_exons(records, genome)` returns a tri-state
`exon_involved` classification (`"true"`, `"false"`, or `"unknown"`):

| Event class | Geometry tested | Missing partner / unresolved contig |
| --- | --- | --- |
| Intrachromosomal `DEL`, `DUP`, `INV` | Full interval `[min(start, end), max(start, end)]` | `"true"` if local coordinate overlaps an exon, else `"unknown"` |
| `INS` | Flanks `[start - ins_flank, start + ins_flank]` | `"unknown"` if contig is unresolved |
| `TRA`, `BND` (or interchromosomal) | Local and partner breakpoints (`± breakpoint_flank`) | `"true"` if resolved endpoint hits an exon, else `"unknown"` |

Unresolved partner coordinates or unmapped contigs are never silently coerced
to `"false"`; their `unknown_reasons` are preserved in both JSON and TSV
exports.

## Keeping support units and call sets separate

`sv_callset_report(...)` joins two distinct RNA support channels
without equating them:

- **Breakpoint-screen candidates** (`breakpoint_screen_support`, e.g.,
  `split_alignment_candidate_fragments`): whole-run split-alignment or
  discordant-mate candidate counts.
- **Validated event-linked junction fragments**
  (`validated_event_linked_junction_fragments`, joined directly from
  `isovar.sv_rna_candidates.v5` exports or an explicit mapping): direct
  junction-spanning fragments verified on event-linked RNA paths.

Unmeasured records stay `null` (blank in TSV) rather than `0`. For each
assessed unit, class-stratified distributions are emitted both **with zeros**
(`bins_all_records`) and **without zeros** (`bins_positive_only`).

## Example

```python
from isovar import (
    annotate_sv_exons,
    load_sv_vcf,
    sv_callset_report,
    write_sv_callset_pdf,
    write_sv_callset_tsv,
)
from isovar.json_files import write_json

records = load_sv_vcf("somatic_svs.vcf", reference_name="GRCh38", call_set_id="caller_A")
annotated = annotate_sv_exons(records, genome)
report = sv_callset_report(
    annotated,
    sample_id="tumor_1",
    call_set_id="caller_A",
    reference_name="GRCh38",
    annotation="Ensembl 87",
    breakpoint_screen_support={"SV1": 4, "SV2": 0},
    sv_rna_results=[sv1_rna_result],
)
write_json("caller_A_sv_support.json", report)
write_sv_callset_tsv(report, "caller_A_sv_support.tsv")
write_sv_callset_pdf("caller_A_sv_support.pdf", [report])
```

Saved `isovar.sv_callset_support.v1` JSON files can also be passed to
`isovar antigen-report --sv-callset-result caller_A_sv_support.json` (repeated
once per source call set) to include class-stratified exon-involved SV support
plots alongside small variants, per-event SVs, fusions, viral panels, and CTA
isoforms.
