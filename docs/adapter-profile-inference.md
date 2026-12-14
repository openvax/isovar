# Bounded adapter-profile inference

When exact adapter or primer sequences are not supplied, Isovar provides an
opt-in, bounded inference workflow (`#309`) that samples representative reads
from a BAM/CRAM and builds a versioned `ReadEndProfile` compatible with the
existing CIGAR-safe read-end matcher (`read-end-inference.md`).

## Design principles

- **Opt-in and separate from trimming.** Defaults stay off. Inference produces
  a `ReadEndProfile` and a structured `AdapterInferenceReport`; enabling
  trimming still requires explicit `--trim-adapters` / `trim_adapters=True`.
- **Bounded, spatially stratified sampling.** For indexed BAM/CRAM inputs,
  `sample_reads_for_adapter_inference` spreads a bounded quota (default
  `max_reads=400`, `max_inspected_records=4000`) across mapped contigs rather
  than reading only the first records on `chr1`, and deduplicates by
  `segment_identity` so supplementary/secondary alignments never double-count.
- **Discovery + held-out validation.** Each `(read_group, mate)` stratum is
  deterministically split 50/50 into discovery and held-out reads. Catalogue
  candidates must generalize to held-out reads across diverse biological
  inserts/loci and must not lie predominantly inside reference-aligned CIGAR
  bases (protecting overexpressed transcripts, shared transcript starts,
  biological poly-A/T tails, and genomic adapter-like motifs).
- **Explicit uncertainty.** Insufficient samples (`insufficient_sample`),
  ambiguous kit ties (`ambiguous_tie`), and clean/pre-trimmed inputs
  (`no_adapter_detected`) are reported explicitly—never forced to a nearest
  kit, and absence of detected adapters is never claimed as proof of prior
  trimming.
- **Novel terminal motifs stay labelled candidates.** Enriched soft-clipped
  motifs absent from the versioned catalogue are emitted in
  `novel_candidates` (`NovelMotifCandidate`) without being automatically added
  to active trimming profiles.

## Python API

```python
from isovar import ReadCollector, infer_adapter_profiles_from_alignment

report = infer_adapter_profiles_from_alignment("tumor_rna.bam")
collector = ReadCollector(
    read_end_profile=report.read_end_profile,
    infer_read_ends=True,
    trim_adapters=False,  # opt-in separately if desired
)
```

## CLI usage

```sh
isovar run --vcf somatic.vcf --bam tumor_rna.bam \
    --infer-adapter-profile --output results.csv
```
