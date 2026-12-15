# Unified RNA Candidate Model

Isovar reconstructs RNA-backed targets across six biological families:

| `kind` | Biological family | Native reconstructor / schema | `target_intervals` semantics |
|---|---|---|---|
| `variant` | Canonical SNVs / indels | `run_isovar` / `isovar.protein_hypotheses.v2` (and annotated `variant_rna_orfs`) | 0-based half-open mutant residue span |
| `ncorf` | Noncanonical ORFs / uORFs | `reconstruct_variant_orfs` / `isovar.variant_rna_orfs.v1`, `v2` | 0-based half-open mutant residue span (when focal AA changes) |
| `sv` | Structural variants | `reconstruct_sv_rna` / `isovar.sv_rna_candidates.v5`, `isovar.sv_rna_orfs.v4` | Split-codon or inter-codon junction boundaries (excluding termination-only) |
| `fusion` | Fusions | `reconstruct_fusion` / `isovar.fusion_rna.v3` | Split-codon or inter-codon junction boundaries |
| `viral` | Viral RNA sequences | `reconstruct_viral_sequences` / `isovar.viral_sequences.v1` | Full protein `(0, len(amino_acids))` |
| `antigen_isoform` | CTA / targeted antigen isoforms | `reconstruct_antigen_isoforms` / `isovar.antigen_isoforms.v1` | Full protein `(0, len(amino_acids))` |

All six families normalize into one typed record — `RNACandidate` — collected inside
a source-scoped `RNACandidateSet`.

## Quick Start

```python
from isovar import candidates_from_result, reconstruct_candidates

# Normalize any existing Isovar result (IsovarResult list, JSON dict, or mixed list)
candidate_set = candidates_from_result(result)

for candidate in candidate_set:
    print(
        candidate.candidate_id,
        candidate.kind,
        candidate.amino_acids,
        candidate.target_intervals,
        candidate.completeness,
        candidate.rna_support.fragments,
    )

# Filter by family
viral_candidates = candidate_set.by_kind("viral")

# Convert directly into an ORFdata Proteome snapshot
proteome = candidate_set.to_proteome(reference=reference_context)
```

`reconstruct_candidates(...)` provides a single high-level entry point that
dispatches to any combination of small-variant, ncORF, SV, fusion, viral, and
antigen-isoform reconstructors and merges their normalized outputs into one
`RNACandidateSet`.

## Biological Invariants

- **No silent reference-filling**: RNA gaps, missing start codons, and missing
  stop codons remain explicit (`completeness` is `"complete"`, `"partial"`, or
  `"unknown"`, with `partial` and `ambiguous` booleans).
- **Verified translations**: Every `RNACandidate` verifies that
  `nucleotide_sequence` translates to `amino_acids` with `ends_with_stop_codon`
  under `translation_table`.
- **Source-scoped RNA support**: `RNASupport` carries read, fragment, UMI, and
  cell counts together with `evidence_set_id` and `scope`. Candidate sets from
  different `(sample_id, source)` scopes are never silently pooled.
- **Explicit unresolved outcomes**: Variants, ORF models, SVs, fusions, viral
  contigs, or isoforms with zero candidates or search limitations are preserved
  in `candidate_set.unresolved` and `candidate_set.limitations`.

## Canonical Exchange Format (`isovar.rna_candidates.v1`)

`isovar.rna_candidates.v1` is the single canonical serialized format replacing
per-family `.v1`–`.v5` JSON dispatch tables in downstream packages:

```python
from isovar import export_rna_candidates, load_rna_candidates, write_rna_candidates

# Write lossless JSON or JSON.gz plus a flat companion TSV across all families
paths = write_rna_candidates(result, "sample.rna_candidates.json.gz")

# Reload with full translation, interval, and evidence-set validation
restored = load_rna_candidates(paths["json"])
```

From the command line:

```sh
isovar rna-candidates --input variants.json --input isoforms.json \
  --output sample.rna_candidates.json.gz --output-fasta sample.candidates.fasta
```

### SV Consolidation & Legacy Schema Retirement

- **Single SV representation**: `isovar.rna_candidates.v1` merges both
  annotated-frame SV translations (`origin.sv_mode == "annotated_frame"`) and
  exploratory ATG ORFs (`origin.sv_mode == "exploratory_orf"`) into one
  canonical candidate list, retiring the redundant `sv_rna_candidates.v5` vs
  `sv_rna_orfs.v4` split for downstream consumers.
- **Legacy schema registry (`isovar.LEGACY_SCHEMA_REGISTRY`)**:
  - `isovar.protein_hypotheses.v1` — retired.
  - `isovar.variant_rna_orfs.v1` — deprecated (emits `DeprecationWarning`;
    scheduled for removal in `2.0.0`).
  - Per-family schemas (`protein_hypotheses.v2`, `variant_rna_orfs.v2`,
    `sv_rna_candidates.v5`, `sv_rna_orfs.v4`, `fusion_rna.v3`,
    `viral_sequences.v1`, `antigen_isoforms.v1`) — deprecated for cross-package
    exchange; scheduled for removal from compatibility shims in `2.0.0` once
    Topiary and Vaxrank migrate exclusively to `isovar.rna_candidates.v1`.
