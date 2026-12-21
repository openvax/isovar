# Reading and filtering results

This page explains what `run_isovar` returns, what each result and table column
means, and how filters mark results. Read it after the
[quick start](README.md#quick-start), before relying on Isovar's output.

## Reading the results

`run_isovar` returns one `IsovarResult` per input variant, in input order. Each
holds the RNA evidence at that variant's locus and any mutant protein sequences
assembled for it.

| `IsovarResult` property | Table column | Meaning |
|---|---|---|
| `variant` | `variant`, `chr`, `pos`, `ref`, `alt` | The input variant |
| `top_protein_sequence` | `protein_sequence` and other `protein_sequence_*` columns | The top-ranked mutant protein assembled from RNA, or none |
| | `initiation_efficiency`, `reference_initiation_efficiency`, `initiation_efficiency_delta`, `initiation_model` | [AUG predictions](rna-candidates.md#interpret-aug-predictions) for the top protein when its RNA contexts agree |
| `sorted_protein_sequences` | | Every protein kept, ranked; one by default |
| `num_alt_reads`, `num_alt_fragments`, `fraction_ref_reads`, ... | Same names | Read evidence for the ref, alt and other alleles |
| `predicted_effect` | `predicted_effect` | Varcode's selected comparison with its retained alternatives and supplied patient-baseline evidence |
| `has_protein_changing_predicted_effect` | Same name | Whether any retained candidate predicts a protein change; unknown if unresolved and none is known to change |
| `passes_all_filters`, `filter_values` | `passes_all_filters`, `filter:<name>` | Filter outcomes |

By default Isovar aims for 49 residues of protein: 2K−1 for peptide size
K = 25, enough to contain every 25-mer overlapping a single changed residue.
The actual length depends on RNA coverage.
[Protein context selection](protein-selection.md)
explains the target and how the top protein is chosen.

A read is one sequenced segment, such as one mate of a pair; a fragment is one
template, so both mates of a pair count once. Fragment counts are usually the
ones to filter on. Neither is a molecule count; see
[collecting and counting RNA reads](read-collection.md).

## Locating a mutation in a peptide

Slice the RNA-derived `protein_sequence` with `protein_sequence_mutation_start_idx`
and `protein_sequence_mutation_end_idx`. These zero-based, end-exclusive offsets
belong to the local peptide. Equal offsets mark a deletion junction. Each
translation in `result.top_protein_sequence.translations` retains its cDNA
sequence and the transcripts in its reference context.

For the full DNA-predicted product, `result.predicted_mutant_protein_interval`
requires every retained outcome to agree on the mutant sequence and explicit
`aa_mutation_start_offset` / `aa_mutation_end_offset` interval within that
sequence. The export splits that pair into `predicted_mutant_protein_start_idx`
and `predicted_mutant_protein_end_idx`. Both cells are empty when the product
or its explicit placement is unresolved (including start-loss, silent/intronic
calls, unphased germline-indel alternatives, or splice outcomes without explicit
amino-acid offsets).

The existing `predicted_effect_aa_mutation_start_offset` and
`predicted_effect_aa_mutation_end_offset` describe Varcode's selected effect.
A splice alternative can yield a different product even if those offsets are
known. RNA-derived coordinates remain available independently.

## Support counts versus transcript abundance

The ordinary variant workflow (`run_isovar` / `isovar run`) reports observed
locus-level read and fragment support, not normalized gene or transcript
expression. Columns such as `num_alt_reads`, `num_alt_fragments`, and
`num_supporting_fragments` (or legacy protein-support read counts) measure how
many eligible RNA segments or templates at that locus support the allele or
reconstructed protein sequence; they are **not** RPKM, FPKM, or TPM values and
do not divide by library size or effective transcript length.

### Counts per million for one library

When the BAM or CRAM represents one complete library, pass its sample ID to
`isovar run --library-cpm` (or `--library-cpm` on `isovar viral-rna` and
`isovar isoforms reconstruct`, or `--bam` on `isovar rna-candidates`). Use the
same ID as the SAM read-group sample (`@RG SM`) when present.

```sh
isovar run --vcf somatic.vcf --bam tumor-rna.bam --library-cpm tumor --output tumor.csv
```

By default (`--library-cpm-method auto`), Isovar uses compiled htslib
`flagstat` (`VariantLibraryCounts.from_flagstat` / `LibraryCounts.from_flagstat`)
in O(1) memory across complete pure paired-end (`read1 == read2`) and pure
single-end BAM/CRAM libraries. This reports both whole-library denominators
without conflating them:

- **`N_total`** (`library_total_reads`, `library_total_fragments`): all QC-pass
  primary sequenced reads/fragments (mapped + unmapped), invariant to whether
  viral or SV contigs were present in the aligner reference index. Primary
  `reads_per_million` and `fragments_per_million` (e.g. `alt_reads_per_million`,
  `alt_fragments_per_million`) divide by `N_total` when `flagstat` is used.
- **`N_aligned`** (`library_aligned_reads`, `library_aligned_fragments`),
  `library_unmapped_reads`, `library_mapping_rate`, and
  `library_unmapped_records_unavailable` (flagged `True` when unmapped records
  were stripped from the BAM): reported alongside `N_total`, with
  `aligned_reads_per_million` and `aligned_fragments_per_million` rates.

Incomplete or regional paired-end extracts (`read1 != read2`), mixed
paired/single-end files, and stricter alignment eligibility filters
(`--min-mapping-quality > 1`, `--library-cpm-method exact`, or `--library-cache`)
automatically use exact per-read template deduplication
(`VariantLibraryCounts.from_alignment` / `from_rna_library`), which applies
mapping quality, duplicate, secondary, QC, and missing-quality rules across the
whole aligned file and reports `library_denominator_basis = "aligned"`.

In Python, compute denominators once per BAM/CRAM and reuse `library_counts`
across all target classes without rescanning:

```python
from isovar import (
    LibraryCounts,
    reconstruct_antigen_isoforms,
    reconstruct_candidates,
    reconstruct_viral_sequences,
    run_isovar,
)

counts = LibraryCounts.from_flagstat("tumor-rna.bam", sample_id="tumor", threads=4)
results = run_isovar("somatic.vcf", "tumor-rna.bam", library_counts=counts)
```

`counts.to_sampling_profile("tumor-rna.bam")` also estimates empirical read and
insert geometries from a bounded sample so `normalize_rna_feature_support` can
compute effective-length densities (`per_effective_kb_per_million`) without a
hand-crafted `library.json`.

The output retains raw counts, sample ID, alignment path, read groups, counting
method, denominator basis, and collection policy. Mixed or partially labelled
`@RG SM` sample labels and multi-library `@RG LB` headers are rejected. An
empty eligible library has zero denominators and empty rate cells. Omit
`--library-cpm` when the complete library size is unknown, including for a
regional BAM extract. These rates measure locus or target support per library
and do not estimate UMI abundance or differential expression.

### Other measures of RNA support

- For **competitive transcript abundance (TPM)** across full reconstructed and
  annotated isoforms, use the separate
  [antigen isoform quantification](antigen-isoforms.md#estimate-abundance-with-salmon)
  workflow (`isovar isoforms quantify`), which runs Salmon against a complete
  competing transcriptome.
- For **local RNA feature counts and effective-length normalization** across
  antigen categories, see [common RNA feature support](rna-feature-support.md)
  (`isovar rna-features`).
- Optional [base-quality evidence](base-quality.md) and
  [cell/UMI evidence](cell-umi-evidence.md) add provenance categories alongside
  raw read and fragment counts without replacing them with library-normalized
  abundance.

## Filtering results

`run_isovar` evaluates filters on each result; a failing result is kept, with
`False` in its `filter_values` dictionary and in `passes_all_filters`. In the
DataFrame and CSV each filter becomes a `filter:<name>` column. Filters never
remove a result or a row.

`filter_thresholds` maps names like `'min_num_alt_reads'` or
`'max_fraction_other_fragments'` to numbers. The text after `min_` or `max_`
names a numeric property of `IsovarResult`, and most read-evidence properties
follow the pattern `{num|fraction}_{ref|alt|other}_{reads|fragments}`. For
example, this requires at least 10 alt reads and at most 25% of fragments
supporting other alleles:

```python
from isovar import run_isovar

isovar_results = run_isovar(
    variants="cancer-mutations.vcf",
    alignment_file="tumor-rna.bam",
    filter_thresholds={"min_num_alt_reads": 10, "max_fraction_other_fragments": 0.25})

for isovar_result in isovar_results:
    print(isovar_result.variant, isovar_result.passes_all_filters)
```

`filter_flags` names boolean properties of `IsovarResult`; prefix one with
`not_` to negate it, as in `not_protein_sequence_matches_predicted_mutation_effect`.

Omitting either argument applies the defaults in
[`default_parameters.py`](https://github.com/openvax/isovar/blob/master/isovar/default_parameters.py):
`DEFAULT_FILTER_THRESHOLDS`, and `DEFAULT_FILTER_FLAGS`, which are
`has_protein_changing_predicted_effect`,
`has_mutant_protein_sequence_from_rna` and `protein_sequence_contains_mutation`.
Passing a value replaces the corresponding defaults; to change one threshold,
copy `DEFAULT_FILTER_THRESHOLDS` and update it.

`predicted_effect_modifies_protein_sequence` continues to describe the selected
comparison alone. The default candidate-aware filter also considers alternatives
when that preferred result is intronic or synonymous. Unknown change status
fails this positive filter. See [prediction comparisons](reference-annotation.md#prediction-comparisons).
