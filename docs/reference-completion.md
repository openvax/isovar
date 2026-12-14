# Reference-completion hypotheses

RNA reads covering a somatic variant often assemble only a local coding window
around the mutation rather than the full transcript from start codon to stop
codon. Matching a local reference window does **not** establish the patient's
unobserved transcript ends or a unique isoform.

Isovar therefore keeps RNA-derived `ProteinSequence` and `Translation` objects
strictly observed, and exposes **reference completion** as separate, opt-in
`ReferenceCompletionHypothesis` objects:

- **Original RNA sequences are never overwritten** and observed read/fragment
  counts are never increased.
- **Observed versus assumed intervals stay explicit** in both cDNA coordinates
  (`observed_cdna_interval`, `assumed_five_prime_cdna_interval`,
  `assumed_three_prime_cdna_interval`) and amino-acid coordinates
  (`observed_aa_interval`, `assumed_five_prime_aa_interval`,
  `assumed_three_prime_aa_interval`).
- **All compatible transcript/frame alternatives are preserved**—never
  collapsed to one arbitrary isoform.
- **Incompatible terminal mappings, reading-frame conflicts, and missing
  annotations are excluded with explicit reasons** in
  `ReferenceCompletionReport.exclusions`.
- **Downstream scoring and export can identify inferred continuations** via
  `is_reference_completed`, `evidence_origin`
  (`"reference_completed_hypothesis"` vs. `"observed_rna_complete"`), and the
  JSON `"reference_completion": true/false` field.

## Python API

```python
from isovar import reference_completion_hypotheses, run_isovar

results = run_isovar(variants, "tumor_rna.bam")
for result in results:
    report = result.reference_completion_hypotheses()
    for hyp in report.hypotheses:
        print(
            hyp.transcript_id,
            hyp.evidence_origin,
            hyp.protein_completeness,
            hyp.observed_aa_interval,
            hyp.assumed_five_prime_aa_interval,
            hyp.assumed_three_prime_aa_interval,
        )
    for excl in report.exclusions:
        print("Excluded:", excl.transcript_id, excl.reason, excl.detail)
```

`reference_completion_hypotheses(...)` accepts a `Translation`,
`ProteinSequence`, `IsovarResult`, or an iterable of them. Pass
`include_already_complete=False` to emit only hypotheses that actually add
assumed 5' or 3' reference sequence.

## Protein-hypothesis export & CLI

```sh
isovar protein-hypotheses \
    --vcf somatic.vcf \
    --bam tumor_rna.bam \
    --sample-id patient_01 \
    --include-reference-completion \
    --output hypotheses.json
```

When `--include-reference-completion` (or
`export_protein_hypotheses(..., include_reference_completion=True)`) is passed,
each JSON event keeps its RNA-only `protein_hypotheses` untouched and attaches
separate `reference_completion_hypotheses` and `reference_completion_exclusions`
lists.
