# Multiple samples and technical libraries

Isovar keeps **biological samples** (for example, distinct time points,
treatments, or patients) strictly separate from **technical libraries**
(for example, multiple sequencing runs, lanes, or RNA modalities prepared from
the same biological sample).

- **Biological replicates and time points are never pooled by default.**
  Allele counts, cDNA assemblies, and RNA phasing evidence stay isolated per
  `sample_id`, while output tables retain stable `variant`, `chr`, `pos`,
  `ref`, and `alt` columns alongside `sample_id` and `library_ids` for direct
  cross-sample comparisons.
- **Technical libraries from one sample are pooled only when explicitly
  grouped** under the same `sample_id` (via `SampleManifest`, `SampleGroup`,
  `PooledAlignmentFiles`, or `--rna-combine-alignment-files`).
- **Reference compatibility is validated before pooling.** Libraries with
  conflicting declared reference names, mismatched contig lengths, or disjoint
  contig vocabularies raise `ValueError`.
- **Alignment, read-group, and fragment provenance are library-scoped.**
  Every pooled read scopes its segment identity as
  `((library_id, read_group), qname, mate_bits)`. Identical QNAMEs or read
  groups appearing in different BAM/CRAM files are never merged as mates,
  never collapsed during read/fragment counting, and never falsely phased
  across libraries.

## Python API

### Separate biological samples (never pooled)

```python
from isovar import (
    SampleManifest,
    run_isovar_samples,
    sample_results_to_dataframe,
)

manifest = SampleManifest.from_separate_samples(
    ["baseline.bam", "treated_24h.bam"],
    sample_ids=["baseline", "treated_24h"],
    reference_name="GRCh38",
)
results_by_sample = run_isovar_samples(variants, manifest)
df = sample_results_to_dataframe(results_by_sample)
```

### Technical libraries pooled for one sample

```python
from isovar import SampleManifest, run_isovar_samples

manifest = SampleManifest.from_pooled_libraries(
    "patient_01",
    ["illumina_lane1.bam", "illumina_lane2.bam"],
    library_ids=["lane1", "lane2"],
    reference_name="GRCh38",
)
results_by_sample = run_isovar_samples(variants, manifest)
```

You can also pass a single `SampleGroup` directly to `run_isovar(variants, sample_group)`.
The original one-file API `run_isovar(variants, "sample.bam")` remains unchanged.

### Mixed manifest (TSV, CSV, or JSON)

A manifest can declare multiple biological samples where each sample has one or
more technical libraries. Relative BAM/CRAM paths are resolved relative to the
manifest file's directory.

TSV example (`samples.tsv`):

```tsv
sample_id	library_id	bam	reference
timepoint_0	tp0_illumina	tp0/illumina.bam	GRCh38
timepoint_1	tp1_illumina	tp1/illumina.bam	GRCh38
timepoint_1	tp1_longread	tp1/pacbio.bam	GRCh38
```

JSON example (`samples.json`):

```json
{
  "samples": [
    {
      "sample_id": "timepoint_0",
      "reference": "GRCh38",
      "libraries": [{"library_id": "tp0_illumina", "path": "tp0/illumina.bam"}]
    },
    {
      "sample_id": "timepoint_1",
      "reference": "GRCh38",
      "libraries": [
        {"library_id": "tp1_illumina", "path": "tp1/illumina.bam"},
        {"library_id": "tp1_longread", "path": "tp1/pacbio.bam"}
      ]
    }
  ]
}
```

Load and run:

```python
from isovar import SampleManifest, run_isovar_samples

manifest = SampleManifest.load("samples.tsv")
results_by_sample = run_isovar_samples(variants, manifest)
```

## Command-line usage

Both `isovar run` and `isovar allele-counts` accept `--sample-manifest` or
repeated `--bam` flags. Passing multiple `--bam` files without an explicit
grouping flag is rejected rather than silently pooling samples:

```sh
# Separate biological samples / time points (never pooled)
isovar run --vcf somatic.vcf \
    --bam t0.bam --bam t1.bam --rna-multiple-samples \
    --output results_by_sample.csv

# Technical libraries belonging to one sample (pooled with provenance)
isovar run --vcf somatic.vcf \
    --bam lane1.bam --bam lane2.bam --rna-combine-alignment-files \
    --sample-id patient_01 \
    --output pooled_results.csv

# Manifest with both separate samples and per-sample pooled technical libraries
isovar run --vcf somatic.vcf --sample-manifest samples.tsv --output results.csv
isovar allele-counts --vcf somatic.vcf --sample-manifest samples.tsv --output counts.csv
```

With `--rna-combine-alignment-files`, `--sample-id` scopes table rows,
evidence and `{sample_id}` templates for matched-normal inputs and RNA exports.
`--pooled-sample-id` also sets this ID. Supplying conflicting IDs is an error.
If neither is given the pooled ID is `sample`. Omit both flags with a
manifest or `--rna-multiple-samples`.

## Raw counts versus normalized expression

Multi-sample and pooled outputs report **raw read and fragment counts** rather
than cross-sample normalized expression. Comparing library-size-normalized
counts across samples or treatments requires an explicit per-sample count unit
and denominator policy (see `VariantLibraryCounts`). Raw pooled counts should
not be interpreted as differential expression without explicit library-size
denominators.
