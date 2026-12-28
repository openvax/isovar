# Collecting and counting RNA reads

Isovar collects the RNA reads that overlap each variant with a `ReadCollector`.
Create one to change which reads are used. The defaults are shown:

```python
from isovar import run_isovar, ReadCollector

read_collector = ReadCollector(
    min_mapping_quality=1,
    use_duplicate_reads=False,
    use_secondary_alignments=True,
    # Use biological soft clips (auto), trimming adapters and poly-A/T tails.
    soft_clips="auto",
    trim_adapters=True,
    trim_poly_a=True,
    # Merge overlapping mates of one fragment into a single observation.
    merge_overlapping_fragments=True,
    # Keep reads without QUAL; their base qualities stay unknown.
    use_reads_without_base_qualities=True,
    # Optional predicate on each original pysam record.
    read_filter=None)

isovar_results = run_isovar(
    variants="cancer-mutations.vcf",
    alignment_file="tumor-rna.bam",
    read_collector=read_collector)
```

Unmapped reads, reads that failed vendor QC and records without a sequence are
always skipped. MAPQ is compared as a number, so STAR's 255 for a unique
alignment passes the default minimum of 1.
[Read eligibility across platforms](read-processing-audit.md) lists every rule,
the matching command-line options, and how quality tags from each platform are
treated.

## Contig names and unmeasured loci

`ReadCollector` uses Varcode's `ContigResolver` and reuses its index per open
alignment header and declared assembly. `variant.original_contig` is queried
first: an exact source name wins even if another alias is also in the header.
Canonical chromosome and mitochondrial aliases, plus supported versioned UCSC
scaffolds, use the shared spelling rules. Assembly-specific aliases require an
explicit reference context. Name resolution never establishes sequence identity
or performs liftover. Alternative loci stay separate from primary chromosomes;
viral, decoy and custom names can match exactly without a human gene model.
No viral-accession synonyms or accession-version substitutions are guessed.

```python
resolution = read_collector.resolve_variant_contig(variant, alignment_file)
# For a raw input name, including a custom/viral target:
resolution = read_collector.resolve_contig(
    alignment_file, "NC_007605.1", reference_name="GRCh38")
print(resolution.status, resolution.resolved_name, resolution.candidates)
```

The statuses are `exact`, `alias`, `ambiguous`, `missing` and
`reference_unavailable`. Direct collection raises `isovar.UnresolvedContigError`
for the last three, with `.resolution`, `.source` and JSON-ready `.to_dict()`
diagnostics. This also applies to germline phasing and cell-label collection;
unavailable background or labels must not look like measured reference support.
Empty `ReadEvidence` is reserved for a resolved locus with no eligible reads.
The cohort and evidence-report commands retain `unresolved_chromosome` rows
with unmeasured counts and exclude them from RNA-depth distributions.

Under GRCh37/hg19/b37/NCBI37 the mitochondrion has two sequences: hg19's
`chrM`/`M` (NC_001807) and the rCRS `MT`/`chrMT` (NC_012920). They never match
each other by name, so an `MT` variant does not read an hg19 `chrM`. GENCODE's
GRCh37 names the rCRS `chrM`, which by name is hg19's. Set
`ReadCollector(match_mitochondrion_by_length=True)` (`--match-mitochondrion-by-length`
on the command line) to read the BAM header's lengths instead: a `chrM` or `M`
of 16,569 bp is the rCRS and matches `MT`, and one of 16,571 bp is hg19's. This
is off by default, and falls back to names for a reader adapter that lists no
lengths. `collection_parameters()` records the setting when it is on.

The collector retains at most eight immutable header/assembly indexes, not
open file handles. Reopening an input creates a new context; querying a closed
handle fails. Reader adapters without a header must keep their `references`
vocabulary immutable for their lifetime. Create a new adapter if it changes.

## How reads are counted

- A read is one sequenced segment: one mate of a pair, or one long read. Its
  secondary and supplementary alignment records are not extra reads.
- A fragment is one sequenced template, so both mates of a pair count once.
  Fragment counts such as `num_alt_fragments` are usually the ones to filter on.
  Names are scoped by read group, and only complementary primary mates in the
  same read group are merged.
- A read whose alternative alignments support different alleles counts as
  other, not ref or alt, and cannot extend an assembly.
- None of these is a molecule count: Isovar does no UMI deduplication. The
  `*_read_names` properties are plain names for display.

## The RNA support record

Every support in the JSON exports (`protein-hypotheses`,
`allele-interpretations`, `sv-rna`, the SV ORF export and `fusion`) is one RNA
support record:

| Field | Meaning |
|---|---|
| `reads` | Sequenced segments: a mate, a single-end read or a long read |
| `fragments` | Templates: both mates of a pair count once, so this equals `reads` for single-end or long reads |
| `umis` | Distinct cell barcode and UMI pairs, within one library |
| `cells` | Distinct cell barcodes, within one library; a barcode without a UMI still counts |
| `umis_complete`, `cells_complete` | Whether there are reads and every one contributed, with a known library, so that the count is exact |
| `unlabeled_reads`, `unknown_library_reads` | Reads without a usable cell/UMI label, or whose library is unknown |
| `label_statuses` | Reads by label status |

The UMI and cell fields are null unless cell/UMI labels were assessed
(`--cell-umi-labels`; see [cell/UMI evidence](cell-umi-evidence.md)).

Tables use the same names, with a prefix where needed:

- `num_alt_reads`, `num_alt_umis` and `alt_umis_complete` in `allele-counts`;
- `protein_reads` and `translation_cells` in the `protein-hypotheses` TSV;
- bare `reads`, `umis` and so on in the SV ORF TSV.

`isovar plot` figure data count the read objects drawn, not this record.

## Overlapping mates, insertions and soft clips

Where overlapping mates disagree at a base, the higher-quality base wins. This
can change allele support as well as the assembled sequence. Mates stay
separate when their alignments conflict, or when a disagreement has equal or
missing qualities.

A read that ends at an insertion supports the reference allele only if both
flanking reference bases are aligned.

`soft_clips` controls how terminal soft-clipped bases are used: `"auto"`
(default) uses biological soft clips (ALT-matched large indels and complex
variants, annotated splices, SV and exon-anchored clips, and anchor-locked
multi-fragment consensus flanks) while dropping singleton junk and short
(<6 bp) terminal overhangs; `"none"` uses strictly aligned bases only; `"raw"`
keeps terminal soft clips without consensus, length, or low-quality gating.
Technical end trimming is controlled separately via `trim_adapters` (default
`True`) and `trim_poly_a` (default `True`), both of which apply to soft-clipped
ends without modifying aligned bases. Keeping soft clips does not realign them.

Terminal homopolymer tail detection uses the shared LLR + X-drop
`homopolymer_tail_match` scanner across both soft-clip screening and
`ReadEndProfile` annotation. On terminal soft clips, `trim_poly_a=True` strips
whole-clip pure A/T runs (`>= 5 bp`) and mixed A/T tails meeting the `15.0`-bit
LLR threshold; under `soft_clips="auto"`, Illumina 2-color dark-cycle poly-G
tails (`>= 19.0` bits, restricted to the 3′ sequencing end: right `G` on
forward reads, left `C` on reverse reads) are also stripped on short-read
libraries. When `read_end_profile="auto"` is enabled, `LibraryCalibration`
adapts error tolerance, base composition, low-quality clip floor, and 2-color
poly-G gating directly from the sampled alignments without guessing from
`@RG PL`; see
[homopolymer tail thresholds](read-end-inference.md#homopolymer-tail-thresholds).

## Optional read annotations

- [Adapter and poly-A trimming](read-end-inference.md): `trim_adapters` and
  `trim_poly_a` default to `True` on terminal soft clips (disable with
  `--no-trim-adapters` / `--no-trim-poly-a`). Explicit kit profiles, bounded
  auto-inference (`read_end_profile="auto"` / `--read-end-profile auto`), and
  per-read annotations (`infer_read_ends`) are opt-in.
  Original BAM records and aligned or inserted bases are never modified.
- [Base-quality assessments](base-quality.md) report focal-allele support that
  meets an explicit threshold alongside raw counts. Missing qualities remain
  unknown, and reconstruction uses the same pipeline across platforms.
- [Partial-read support scores](partial-read-support.md) divide each
  fragment's support among compatible RNA and protein hypotheses, and report
  per-cell summaries alongside raw counts.
- [Cell/UMI evidence](cell-umi-evidence.md) counts the cell barcodes and UMIs
  behind each allele and protein.
