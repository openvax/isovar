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

## Read SV junction support after replay

Isovar 2.20.1, 2026-12-21

`RNACandidateSet.sv_path_rows` contains the junction rows from each native SV
view, including paths without a protein. The exchange file stores each
junction once. Annotated translations and exploratory ORFs on the same
path share this evidence. Match both `event_id` and `path_id` in the
candidate's `origin`. Reciprocal orientations can share a path ID.

To read the junctions as a separate table after loading an exchange file, use

```python
import pandas as pd
from isovar import load_rna_candidates

candidates = load_rna_candidates("sample.rna_candidates.json.gz")
junctions = pd.DataFrame(candidates.sv_path_rows)
junctions.to_csv("junctions.tsv", sep="\t", index=False)
```

Use `sv_path_rows(view, junctions_only=True)` for the same rows directly
from a native reconstruction. A zero in `upstream_fragments` means the
exact window was assessed and had no spanning fragments. A missing count
with `upstream_unassessed` gives the reason it could not be assessed.
[Splice overlap witnesses](sv-rna.md#trace-an-rna-junction-to-an-annotated-splice-on-two-reads)
describe a separate two-fragment observation. Never add these witnesses
to the direct or exact-window counts. Older candidate files without the
junction table load with an empty tuple. Reconvert the native SV result
to recover its evidence.

## Interpret AUG predictions

For small variants, Isovar scores the 11 RNA bases from −6 through +5 around
the annotated or supplied start. The A of AUG is +1.
[ORFdata](https://github.com/openvax/orfdata) looks up that sequence in
[Noderer et al. (2014), Table S2](https://doi.org/10.15252/msb.20145136).
The units describe relative mammalian reporter activity. Values can exceed
100 and do not establish initiation or protein expression in the sample.

| Column | Meaning |
|---|---|
| `initiation_efficiency` | Prediction for the reconstructed RNA |
| `reference_initiation_efficiency` | Prediction after restoring only the focal reference allele on that RNA |
| `initiation_efficiency_delta` | Observed sequence score minus restored sequence score |
| `initiation_model` | `noderer2014` for scored contexts |

An edit beyond +5 normally gives a delta of zero. A blank means the prediction
is unavailable. Isovar requires the complete, unambiguous AUG window and
standard nuclear code in a recognized mammal (human, mouse, rat, dog, cat,
cattle, rhesus macaque or chimpanzee). A local coding window that starts
with an internal AUG does not qualify. No missing RNA bases are filled in.

`isovar run` reports the top protein. `isovar rna-candidates` reports each
protein and `isovar protein-hypotheses` reports each contributing translation.
A protein needs agreement across all its translations, including the exact
windows. Use `protein_initiation(protein)` or `translation_initiation(translation)`
in Python for the predictions with their sequence windows and 95% bounds.
The same records are in `candidate.origin`. A higher observed score breaks
ties after support, context and transcript consensus. Unscored proteins
follow scored ones on such ties. Scoring adds no filter or extra cap.

For supplied ORFs, `reconstruct_variant_orfs` also uses
[Varcode](https://github.com/openvax/varcode) to report a separate
`dna_initiation` comparison on the reference transcript for variants in the
start window. This can describe a 5′ UTR change or start loss in an unresolved
model without creating a protein. It never substitutes for RNA evidence.
[Exploratory SV ORFs](sv-rna.md) retain their single sequence prediction in
the table and leave the reference and delta blank.

## Serialization & CLI

For a table alone, choose a `.tsv` or `.csv` output. This writes one row per
candidate and skips the exchange file. The input must already contain the
predictions. Older results without these annotations have blank cells.

```sh
isovar rna-candidates --input variants.json.gz --output candidates.tsv
```

Use `write_rna_candidates(result, "candidates.csv")` to write the table
directly from Python. Choose the exchange format to retain unresolved
models, evidence identities and the full structured annotations.


`RNACandidateSet` serializes directly as plain typed JSON / JSON.gz (with no
versioned `"schema"` string dispatch) plus an optional flat companion TSV across
all six target families:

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

Annotated-frame SV translations (`origin.sv_mode == "annotated_frame"`) and
exploratory ATG ORFs (`origin.sv_mode == "exploratory_orf"`) are consolidated
into one `RNACandidateSet`, removing the separate SV candidate/ORF split for
downstream consumers.
