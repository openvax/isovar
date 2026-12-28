# Bounded adapter-profile inference

When exact adapter or primer sequences are not supplied, Isovar provides an
opt-in, bounded inference workflow (`#309`) that samples representative reads
from a BAM/CRAM and builds a versioned `ReadEndProfile` compatible with the
existing CIGAR-safe read-end matcher (`read-end-inference.md`).

## Design principles

- **Opt-in profile inference, orthogonal trimming.** Profile inference is off
  by default and produces a validated `ReadEndProfile` and
  `AdapterInferenceReport`. Adapter trimming (`--trim-adapters` /
  `--no-trim-adapters`, default on) is controlled independently, and novel
  unvalidated motifs are never added to active trimming profiles.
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
- **Empirical library calibration (`LibraryCalibration`).** From the same
  bounded read sample, `calibrate_library_from_reads` measures aligned error
  rate (from `NM`, STAR `nM`, CIGAR `=`/`X`/`I`/`D`, or aligned-core `QUAL`),
  AT/GC base composition, aligned-core median base quality, read-length regime,
  and 3′-end soft-clipped G asymmetry without consulting `@RG PL` or instrument
  metadata. The resulting `LibraryCalibration` is attached to both
  `AdapterInferenceReport.calibration` and the resolved `ReadEndProfile`
  (participating in `ReadEndProfile.fingerprint`), adapting LLR homopolymer
  tail scoring, adapter error tolerance, low-quality clip floor, and 2-color
  poly-G gating automatically per library.
- **Novel terminal motifs stay labelled candidates.** Enriched soft-clipped
  motifs absent from the versioned catalogue are emitted in
  `novel_candidates` (`NovelMotifCandidate`) without being automatically added
  to active trimming profiles.

## Python API

Pass `read_end_profile="auto"` directly to `ReadCollector` (resolved once per
BAM/CRAM in `run_isovar`, `read_evidence_for_variant`, `read_evidence_generator`,
`reconstruct_sv_rna`, or explicitly via `collector.resolve_for_alignment(bam)`),
or inspect the full `AdapterInferenceReport` directly:

```python
from isovar import ReadCollector, infer_adapter_profiles_from_alignment

# Automatic per-BAM resolution inside ReadCollector / run_isovar:
collector = ReadCollector(read_end_profile="auto")
resolved = collector.resolve_for_alignment("tumor_rna.bam")
print(resolved.adapter_inference_report)

# Or run inference directly for annotation-only inspection:
report = infer_adapter_profiles_from_alignment("tumor_rna.bam")
collector = ReadCollector(
    read_end_profile=report.read_end_profile,
    infer_read_ends=True,
    trim_adapters=False,
)
```

## CLI usage

```sh
isovar run --vcf somatic.vcf --bam tumor_rna.bam \
    --read-end-profile auto --output results.csv
```
