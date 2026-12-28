# Varcode, Isovar, Topiary, and Vaxrank

Four OpenVax libraries share the work of turning tumor sequencing into ranked
epitope and vaccine candidates. Each layer owns one stage of the biological
model so sequence structure, RNA evidence, peptide prediction, and vaccine
selection stay independent and auditable.

| Library | Responsibility |
|---|---|
| **[Varcode](https://github.com/openvax/varcode)** | Genomic alterations, transcript hypotheses, phasing, patient baselines, and translated protein consequences (`transcript_consequence`). |
| **Isovar** | Observed RNA transcript paths, sequence reconstruction, scoped read/fragment evidence, and reconciliation against DNA hypotheses. |
| **[Topiary](https://github.com/openvax/topiary)** | Protein fragments, altered target intervals, peptide enumeration, MHC binding/presentation prediction, and epitope ranking. |
| **[Vaxrank](https://github.com/openvax/vaxrank)** | Antigen selection, evidence policy enforcement, and vaccine sequence construction. |

## Transcript paths, RNA observations, and DNA links

A transcript path describes ordered, oriented genomic segments, inserted
sequences, junctions, partner transcript identifiers, and phase. An RNA
observation records which parts of that path a given sample and library
actually support. Keeping those two concepts separate lets one partially
observed RNA path fit zero, one, or several compatible DNA hypotheses:

- **Small variants, SVs, and fusions share one link model.** `VariantNomination`
  routes genomic variants by the reconstruction strategy they require (local
  assembly, breakpoint-junction reconstruction, or both), and
  `TranscriptPathRecord` carries the resulting links across live and saved
  `RNACandidateSet` exports (`isovar.transcript_path_evidence`).
- **A supplied RNA fusion needs no DNA call to enter.** It can be analyzed with
  `nominations=()` and later replayed with a compatible genomic
  `VariantNomination`; identical read/fragment observations deduplicate by
  evidence identity and are counted once while the DNA link is added.
- **Covered regions are assessed competitively.** Each covered interval records
  whether proposed DNA hypotheses are `supported`, `contradicted`, or
  `indistinguishable`, while `no_coverage` and `unexamined` alternatives remain
  explicit alongside the original DNA hypotheses.
- **Varcode computes protein consequences.** Given a resolved path, frame, and
  patient baseline, Isovar delegates protein consequence calculation to
  `varcode.path_consequence.transcript_consequence`
  (`assess_path_consequence_with_varcode`). Paths without a justified reading
  frame stay available for review with `frame_status="unresolved"` and no
  fabricated protein; junction support alone does not establish translation or
  full-length expression.
- **Support stays scoped and unit-labeled.** `ScopedRNAObservation` records
  sample, library, source, hashed evidence identity, measurement unit, and
  scope, distinguishing junction support from assembled-sequence support and
  preserving `0` separately from missing (`None`).

## How RNA reconstruction should work

These steps describe the complete workflow for structural variants, tracked in
[#305](https://github.com/openvax/isovar/issues/305). `run_isovar` handles small
variants and nominated SVs; [`isovar sv-rna`](sv-rna.md) runs the nominated-SV
audit directly, and [Available today](#available-today) lists what exists now.

1. **Collect anchored evidence.** Include relevant aligned sequence, usable soft
   clips, observed supplementary alignments, mates, and long reads. A clipped
   tail alone is not a partner assignment.
2. **Assemble alternative paths.** Preserve supported isoform/haplotype branches;
   keep uncovered gaps and reference-completed sequence distinguishable from
   directly observed RNA. Accept external assemblies through the same downstream
   checks.
3. **Compare competing explanations.** Reconcile assemblies with Varcode's
   hypotheses, normal transcripts, and other genomic matches. Allow a supported
   assembly to introduce a junction absent from the original candidate list.
4. **Check the original reads.** Validate sequence and junction support. Count
   read segments, fragments, and independently established molecules separately;
   supplementary or alternative records are not additional molecules.
5. **Return sequence and uncertainty.** Delegate protein consequence calculation
   to Varcode where the frame is justified. Keep unresolved frame/sequence
   results and multiple compatible proteins rather than choosing an isoform
   because it appeared first.

Every result should keep:

- the nucleotide-level structure, reference and annotation, and transcript IDs;
- sample and library identity, and read and fragment provenance;
- support, conflicts, how complete the sequence is, and what the frame assumes.

Grouping identical proteins must keep the structures and evidence behind each.

Five hypothesis states must stay distinct: *supported*, *contradicted* within
an observed region, *indistinguishable* over the covered region, *no coverage*,
and *unexamined*. A long read may resolve a branch that shorter reads cannot,
and several expressed paths can coexist. When a resource limit stops a search,
the unexamined hypotheses must be reported as unexamined, not as unsupported.

Technical sequence must not become fusion evidence merely because it aligns
somewhere. Default variant reconstruction screens terminal soft clips with
`soft_clips="auto"` (`trim_adapters=True`, `trim_poly_a=True`), and explicit
profiles or bounded held-out inference (`read_end_profile="auto"`) are
available ([read-end inference](read-end-inference.md)); per-kit calibration
remains tracked in [#838](https://github.com/openvax/isovar/issues/838).
High base quality does not establish biological origin, and missing qualities do
not by themselves reject an otherwise usable observation.

## Available today

- `run_isovar` reconstructs local RNA context for small variants and nominated
  SVs and keeps protein alternatives in `IsovarResult.sorted_protein_sequences`.
  `top_protein_sequence` is a selection convenience, not a unique biological
  answer.
- [Protein hypothesis export](protein-hypotheses.md) uses
  `export_protein_hypotheses` / `isovar protein-hypotheses`, and live runs can
  write a unified replayable `RNACandidateSet` via `run_isovar_with_exports` /
  `isovar run --output-rna-candidates` alongside pre-selection Varcode DNA
  effects (`--output-effects-json`).
- **Transcript path evidence links** (`isovar.transcript_path_evidence`) connect
  observed RNA paths (`ObservedTranscriptPath`), scoped RNA support
  (`ScopedRNAObservation`), compatible `VariantNomination` records and competing
  DNA hypotheses (`reconcile_observed_path_hypotheses`), and Varcode protein
  consequences (`assess_path_consequence_with_varcode`), and persist inside
  `RNACandidateSet.transcript_paths` for Topiary and Vaxrank.
- [Nominated-SV RNA paths](sv-rna.md) use `reconstruct_sv_rna` / `isovar sv-rna`.
  From a BAM and annotated models, they recover junction-seeded paths,
  including spliced joins whose DNA breakpoint is intronic. They transfer
  annotated frames into novel downstream sequence and label sequence, frame,
  and event linkage separately, and `--predictions` compares supplied protein
  predictions with those paths.
- [Supplied fusion RNA](fusion.md) uses `reconstruct_fusion` / `isovar fusion-rna`.
  It validates externally supplied sequence, mappings, and read support and
  retains compatible reference/frame interpretations without requiring a DNA
  call. `link_fusion_to_nominations` links a supplied fusion to zero or more
  compatible genomic nominations while preserving deduplicated observations.
- Small-variant results attribute edits in the assembled cDNA to supplied
  somatic and matched-germline variants
  ([#297](https://github.com/openvax/isovar/issues/297); see
  [other variants in the assembled RNA](assembly-and-translation.md#other-variants-in-the-assembled-rna)).
  Sequence reconstruction and identifying the origin of each edit are different
  tasks.

RNA supports an RNA sequence, not direct protein translation. Local junction
support can justify a partial protein without resolving a full mature
transcript. Transfer structures and evidence to Varcode for consequence
prediction; Topiary builds fragments and enumerates peptides from those altered
intervals; Vaxrank applies evidence policies and constructs the vaccine.

## Cross-library abundance and translation handoff

Across the OpenVax stack ([ORFdata](https://github.com/openvax/orfdata),
Isovar, Topiary, Vaxrank, and [OncoRef](https://github.com/openvax/oncoref)),
RNA observations, mRNA abundance, per-transcript translation models, nascent
synthesis flux, and steady-state protein measurements stay separated under
explicit, fully expanded field names. Abbreviated `te` / `TE` identifiers are
avoided across all schemas and exports because `TE` collides with transposable
elements in cancer immunology.

| Stage | Owner | Standard fields | Biological meaning |
|---|---|---|---|
| 1. RNA support and transcript reconstruction | Isovar | `reads`, `fragments`, `umis`, `cells`, reconstructed spliced transcripts | Observed RNA support and sequence hypotheses (`isovar.antigen_isoforms`, `isovar.rna_initiation`, `RNACandidateSet`, `from_rna_result`). Does not establish translation or steady-state protein presence. |
| 2. mRNA abundance (linear TPM) | Isovar (Salmon wrapper) / upstream quantification | `tpm`, `gene_tpm`, `transcript_tpm`, `peptide_tpm`, `alt_tpm` | Transcript- or locus-level linear mRNA abundance in transcripts per million (`peptide_tpm` summed across transcripts whose ORF encodes the peptide). |
| 3. Per-transcript translation efficiency (scale-prefixed) | ORFdata | `ln_translation_efficiency_residual`, `ln_translation_efficiency`, `log2_translation_efficiency`, `linear_translation_rate` | Scale-explicit translation scores before combining with mRNA abundance: natural-log compositional regression residual (units `"ln_compositional_regression_residual"`, also accepting `orfdata 0.85.x` `"compositional_regression_residual"`), natural-log translation efficiency (units `"ln_translation_efficiency"`), classical Ribo-seq `log2(RPF / mRNA)` (units `"log2_translation_efficiency"`), or direct linear `RPF / mRNA` / pulse-SILAC (units `"linear_translation_rate"`). Polysome Mean Ribosome Load (units `"linear_mean_ribosome_load"`) stays linear and is never exponentiated. |
| 4. Per-mRNA linear translation multiplier | ORFdata / Topiary | `translation_rate`, `relative_translation_weight` | Turnover-free linear multiplier per mRNA (neutral `1.0`): calibrated proteins translated per mRNA (`linear_translation_rate`, `exp(alpha * ln_translation_efficiency)`, or `2^(alpha * log2_translation_efficiency)`) or dimensionless `exp(ln_translation_efficiency_residual)`. |
| 5. Nascent protein synthesis rate | Topiary / Vaxrank | `protein_synthesis_rate`, `alt_protein_synthesis_rate`, `relative_protein_synthesis_rate` | Turnover-free mRNA abundance times linear multiplier, summed per coding transcript. `relative_protein_synthesis_rate` is weighted TPM for ranking and is never labeled as calibrated copies per cell per hour. |
| 6. Steady-state protein abundance | MS proteomics / ORFdata / Vaxrank | `protein_abundance` | Measured steady-state protein level incorporating turnover and half-life (`protein_synthesis_rate * protein_half_life`); missing (`NaN`) is distinct from `0.0`. |

Isovar hands reconstructed spliced transcripts, coding hypotheses, and scoped
RNA support (`isovar.antigen_isoforms`, `isovar.rna_initiation`,
`RNACandidateSet`, and `from_rna_result`) to ORFdata and downstream ranking
layers. Optional Salmon quantification in `isovar.antigen_isoforms` attaches
stage 2 `transcript_tpm` and `peptide_tpm` estimates; downstream ORFdata
models score reconstructed transcript sequences with scale-prefixed stage 3
fields (`ln_translation_efficiency_residual`, `ln_translation_efficiency`,
`log2_translation_efficiency`, or `linear_translation_rate`), and Topiary or
Vaxrank combine those linear multipliers with mRNA abundance for stage 5
`protein_synthesis_rate` or `relative_protein_synthesis_rate` while keeping
stage 6 `protein_abundance` strictly for steady-state MS proteomics.

## Other library guides

- [Varcode: hypotheses and coding consequences](https://openvax.github.io/varcode/library_roles/).
- [Topiary: protein fragments and epitope prediction](https://github.com/openvax/topiary).
- [Vaxrank: candidate evaluation and evidence](https://openvax.github.io/vaxrank/library-responsibilities/).
- [Fusion assembly and read-back validation methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6802306/).
