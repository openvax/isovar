# CTA and other antigen isoforms

`isovar isoforms` reconstructs RNA at selected genes without a
nominated mutation. It keeps competing transcripts and sequence alleles,
reports ambiguous fragment assignments, and groups complete encoded protein
sequences. Select a versioned OncoRef CTA catalogue or supply explicit genes.
Expression alone does not establish cancer-testis specificity or expression in
malignant cells.

## Where CTA membership comes from

`--gene-set oncoref-cta` uses the installed OncoRef
`antigens.table("CTA", species="human")` catalogue. OncoRef owns
the evidence and selection policy; Isovar keeps every nominated gene locus,
including all loci in a protein-equivalence group, then loads every available
transcript from your supplied annotation. It does not collapse a gene to its
canonical protein or apply Vaxrank's target-admission exclusions.

The result's `target_selection` records the OncoRef package version, policy,
reference and snapshot identifiers, selected decisions, source inventory,
gene mapping and unavailable transcripts. Sources retain their owner-defined
status; an available literature resource is not necessarily used in the policy.
This catalogue differs from OncoRef's historical `cta.cta_gene_ids()` API used
by existing Vaxrank expression admission. A package upgrade is not an implicit
change to Vaxrank admission policy.

Missing stable IDs are reported, with a warning; they are never guessed from
similar symbols. Explicit `--gene` symbols are resolved against your annotation.
If no selected locus/model is available, preparation fails. The human catalogue
accepts GRCh37/GRCh38 stable IDs; no coordinate liftover is implied.

## Reconstruct a panel

Use the FASTA used for alignment and a matching, versioned GTF. For new human
analyses, the preferred combined alignment reference is GDC **GRCh38.d1.vd1**;
see [reference annotation](reference-annotation.md#combined-human-and-viral-reference).
GENCODE's comprehensive primary-assembly annotation retains more isoforms than
the basic subset. Use `--annotation-name` and `--annotation-version` to identify
the annotation independently of the assembly. You may omit the version
when the GTF header unambiguously declares a GENCODE release. A genome
build alone cannot identify an annotation release. For a custom panel,
supply the provider name explicitly. If the header cannot identify a
provider, Isovar warns and records `unknown`.

```sh
isovar isoforms reconstruct \
    --bam tumor-rna.bam --sample-id tumor-1 \
    --gene-set oncoref-cta \
    --discovery-partition gene \
    --genome-fasta GRCh38.d1.vd1.fa \
    --gtf gencode.v50.primary_assembly.annotation.gtf.gz \
    --annotation-version 50 \
    --output-dir tumor-1-isoforms
```

You can omit `--sample-id` when every alignment read group declares the
same sample (`SM`). An absent or mixed sample label requires an explicit ID.

To reconstruct an explicit panel, replace `--gene-set oncoref-cta` with repeated
`--gene` arguments, such as `--gene PRAME --gene MAGEA4`. The two selection modes
are mutually exclusive. These example genes do not define the CTA catalogue.
Include related loci when reads could map to both. Contig matching uses the shared
Varcode resolver: exact names take precedence, ambiguous aliases remain
unavailable with structured diagnostics, and viral/decoy names retain their
original identities. BAM secondary placements,
mates and declared unreported alternatives remain part of the attribution.
`--alignment-reference custom --assembly GRCh37 --annotation-name Ensembl`
supports another assembly/reference; set its actual annotation version too.
Custom BAM/FASTA validation resolves each BAM contig against the FASTA with the
same resolver and records both names in `reference.alignment_contig_resolutions`.
It rejects missing or ambiguous names, mismatched lengths/checksums, and mappings
that collapse distinct BAM contigs onto one FASTA entry. Target contigs without
BAM `M5` remain sequence-identity-unverified; accepting a name alias does not
establish sequence equivalence. The named GDC profile still requires its exact
published dictionary.
Transcript sequence extraction uses the resolved FASTA spelling while returned
models retain the BAM contig name used for RNA evidence.

The command writes:

- `isoforms.json`: sequences, coding interpretations, reference identities,
  per-base coverage, original read witnesses, and complete-input support.
- `transcripts.fa`: full annotated competitors and reconstructed paths reaching
  annotated transcript boundaries. A reference competitor can contain uncovered
  sequence; its origin and coverage are explicit in the JSON.
- `proteins.fa`: complete coding hypotheses with RNA coverage over every coding
  base. The JSON distinguishes a whole-CDS read witness from overlap assembly.

Observed partial sequences remain in `partial_sequences`; they are never filled
with reference bases to make full transcripts. `protein_groups` combines identical
complete amino-acid sequences while retaining all transcript identities and
counting each compatible fragment once. An encoded sequence is not proof of
translation or antigen presentation.

Each whole-read assembly seed retains its original placement choice through
both extension directions. Alternative alignments of the same sequenced
segment cannot extend one another into a longer RNA sequence. They remain
separate hypotheses; independently observed overlaps can still extend a path.
Discovery retains original parent identities even when sequences and placements
are identical, so sharing geometry cannot hide an independent overlap witness.

The default discovery budget is 10,000 target read segments and 256 assembled
paths across the panel. For a large catalogue, `--discovery-partition gene`
applies those budgets independently to each gene, preventing an abundant early
locus from consuming another locus's budget. `discovery.genes` then records
counts and truncation separately for every gene; these memberships are not
summed as unique read counts. Both modes combine their retained paths for one
joint support pass, keeping shared/paralog fragment assignments ambiguous.
The later support pass checks the complete declared input, even when
discovery stops early. Increase `--max-discovery-reads` or `--max-paths` when the
result reports truncation. A truncated search cannot establish a dominant
isoform. Disk-backed indexing avoids retaining background alignments; the
in-memory report still grows with its retained target witnesses.
Annotation indexes are shared across samples in PyEnsembl's cache. Use
`--reference-cache` to choose another cache root; annotation file contents
select a separate child directory, preventing stale or same-basename indexes.
`support.fragments_without_full_transcript_assignment` also counts fragments
assigned only to partial sequence, which cannot be quantified as a full isoform.

## Shared read policy and library reuse

`ReadCollector.for_rna_paths()` supplies the same default policy for literal
variant paths, CTA/antigen isoforms and viral reconstruction: include secondary
placements, MAPQ-zero reads and missing qualities; exclude duplicate-marked
records and soft-clipped bases. Both discovery and full-input support use the
same collector, and `collection` records the effective settings/profile digest.

The reconstruction CLI accepts the common `--min-mapping-quality`,
`--use-duplicate-reads`, `--drop-secondary-alignments`, `--require-base-qualities`,
`--soft-clips`, `--infer-read-ends`, `--read-end-profile`,
`--trim-adapters`/`--no-trim-adapters`, and `--trim-poly-a`/`--no-trim-poly-a` options. Adapter profiles are explicit;
see [technical-sequence evidence](read-end-inference.md). Original read records
remain unchanged. Original mate/segment identities are retained; small-variant
mate-merging overrides are not controls for this path workflow and are rejected.

Use `--library-cache DIRECTORY` to reuse an original BAM index. The Python API
accepts `read_collector`, `library_index` (an open `RnaLibraryIndex`) and
`read_filter_identity` for a custom eligibility predicate. Build the index with
`prepare_rna_library(..., read_collector=collector, reference_name=...)` using
the same policy/reference. Reuse validates the original source, header,
reference context and eligibility; sequence policies are applied again to the
original reads. Ownership of a supplied index stays with the caller. Persistent
indexes require a local seekable BAM; uncached input also supports SAM/CRAM.

Cohort `viral` and `isoforms` tasks accept the same `read_collection` mapping,
including a profile from the manifest's verified file registry. Tasks sharing a
source, reference context and policy reuse an index within the cohort run.
Separate libraries keep separate identities. Put read options in
`read_collection`, not `parameters`; changed settings invalidate result reuse.

## Estimate abundance with Salmon

Reconstruction support counts are not transcript abundance. For short reads,
the optional second command runs installed Salmon against your **full competing
transcriptome**, replacing the selected reference entries with the reconstructed
competitors. Shared reads are not assigned to each transcript independently.

```sh
isovar isoforms quantify \
    --input tumor-1-isoforms/isoforms.json \
    --transcriptome gencode.v50.transcripts.fa.gz \
    --reads1 tumor_R1.fastq.gz --reads2 tumor_R2.fastq.gz \
    --threads 4 --output-dir tumor-1-abundance
```

Omit `--reads2` for unpaired short reads. This command is not a long-read
quantifier. Run samples/libraries separately; do not concatenate related signal
products and treat them as independent observations.

The output includes `isoforms.json`, the augmented FASTA, Salmon's index and
`quant/quant.sf`, logs, commands, version, and input checksums. Target transcript
IDs and sequences must agree with the supplied background. Existing output
directories are rejected. No program or reference is downloaded automatically.
The integration was exercised with Salmon 2.8.0.

`quantification.genes` reports within-gene fractions and the top estimated
isoform when it has distinguishing fragment evidence and discovery completed.
Indistinguishable transcript groups remain unresolved even if Salmon assigns
them different values. The top estimate does not assert statistically significant
dominance; no inferential confidence interval is computed by this wrapper.
`quantification.proteins` sums transcript TPM for identical complete proteins,
separating RNA-covered coding sequence from uncovered reference hypotheses.
Alternative unresolved coding interpretations are not each given the full
transcript abundance.

The denominator is the supplied competitive transcriptome. A regional panel
alone cannot establish whole-transcriptome TPM. Keep background paralogs and
other transcripts in the FASTA, and use reads from the declared sample/library.
The reconstruction and quantification input identities are recorded separately.

Salmon output provides stage 2 linear mRNA abundance (`transcript_tpm` and
`peptide_tpm`, alongside `tpm` / `gene_tpm` / `alt_tpm` in downstream tables).
It is neither nascent protein synthesis rate nor steady-state protein abundance.
When reconstructed spliced transcripts are passed downstream,
[ORFdata](https://github.com/openvax/orfdata) computes scale-prefixed
per-transcript translation models (`ln_translation_efficiency_residual`,
`ln_translation_efficiency`, `log2_translation_efficiency`, or
`linear_translation_rate`, converted to linear `relative_translation_weight`
or `translation_rate`), and [Topiary](https://github.com/openvax/topiary) or
[Vaxrank](https://github.com/openvax/vaxrank) combine those with mRNA
abundance into `relative_protein_synthesis_rate` or `protein_synthesis_rate`,
strictly separate from mass-spectrometry `protein_abundance` (where missing
`NaN` is not `0.0`). See the
[cross-library abundance and translation handoff](library-responsibilities.md#cross-library-abundance-and-translation-handoff)
for the complete six-stage vocabulary.

## Consensus tiling and long-read quantification

Antigen isoform, viral RNA, and literal-allele RNA discovery all share one
read-length-agnostic splice-graph consensus engine (`assemble_consensus_rna_paths`),
controlled by a single `--max-error-rate` knob (`max_error_rate` in Python):

- `--max-error-rate 0.0` (default): strict exact mode retaining every observed
  base difference verbatim without error collapsing.
- `--max-error-rate auto` (`max_error_rate="auto"` or `None`): calibrated
  consensus mode deriving per-read-group tolerances automatically from
  `LibraryCalibration.aligned_base_error_rate` (auto-calibrating from the open
  BAM when no `--read-end-profile` was supplied).
- `--max-error-rate 0.05` (any float in `(0, 0.5)`): explicit error-tolerant
  consensus and support matching up to that edit rate.

Across short reads, 5′-truncated ONT direct-RNA, 3′-truncated ONT cDNA, PacBio
Iso-Seq / Kinnex, and hybrid short+long pools, the engine tiles splice-compatible
overlapping observations into maximal splice chains (never bridging uncovered
zero-depth gaps and keeping `whole_path_segments` distinct from tiled coverage).
Consensus separates three evidence layers: independent fragment counts
(`--min-allele-support`), per-read-group empirical calibration (without
double-counting Phred scores when inferred from base qualities), and per-base
Phred log-likelihood weights with explicit handling of missing qualities and
indels. Credible low-frequency alleles supported by `>= --min-allele-support`
high-quality independent fragments remain preserved even below
`--min-allele-fraction`. Explicit SAM `CIGAR N` vs `D` breaks are honored,
unlinked segregating sites remain unphased, and competing-paralog / shared-exon
ties stay preserved. Exact and error-tolerant compatible fragment counts remain
reported separately.

While discovery and support attribution handle hybrid short+long libraries
uniformly, abundance quantification remains intentionally separate between
short-read Salmon (`quantify_antigen_isoforms`) and long-read EM
(`quantify_long_read_isoforms`) because those technologies have distinct
sampling processes, fragment-length distributions, and library denominators.

```sh
isovar isoforms reconstruct \
    --bam tumor-ont.bam --sample-id tumor-1 \
    --gene-set oncoref-cta --max-error-rate auto --library-cpm \
    --genome-fasta GRCh38.d1.vd1.fa \
    --gtf gencode.v50.primary_assembly.annotation.gtf.gz \
    --annotation-version 50 \
    --output-dir tumor-1-ont-isoforms

isovar isoforms quantify-long-reads \
    --input tumor-1-ont-isoforms/isoforms.json \
    --output-dir tumor-1-ont-abundance
```

`quantify_long_read_isoforms` (`isovar isoforms quantify-long-reads`) runs
expectation-maximization (EM) directly over `support.equivalence_classes`
without short-read fragment-length bias. When a whole-library fragment
denominator is supplied (`--total-library-fragments` or embedded
`library_counts` from `--library-cpm`), it emits whole-library `transcript_tpm`
and `peptide_tpm` (`normalization_scope="declared_library_fragments"`);
otherwise it reports within-panel relative abundance explicitly under
`normalization_scope="reconstructed_panel_only"`. Indistinguishable isoform
groups stay unresolved, and partial-only fragments are reported separately.

## Python

```python
import pysam
from isovar import prepare_antigen_reference, reconstruct_antigen_isoforms, quantify_antigen_isoforms

with pysam.AlignmentFile("tumor.bam") as bam:
    prepared = prepare_antigen_reference(
        bam, gene_set="oncoref-cta",
        genome_fasta="GRCh38.d1.vd1.fa",
        gtf="gencode.v50.primary_assembly.annotation.gtf.gz",
        annotation_version=50, reference_cache="annotation-cache")
    result = reconstruct_antigen_isoforms(
        bam, targets=prepared.targets, sample_id="tumor-1", source="RNA-library-1",
        reference_identity=prepared.identity, discovery_partition="gene")
    result["target_selection"] = prepared.target_selection

quantify_antigen_isoforms(
    result, transcriptome="gencode.v50.transcripts.fa.gz",
    reads1="tumor_R1.fastq.gz", reads2="tumor_R2.fastq.gz",
    output_dir="tumor-1-abundance")
```

`IsoformTarget` wraps the existing `FusionReference` sequence/exon/CDS model
with gene identity. Callers with explicit local/viral models can construct it
directly. CDS end includes the stop codon; exon intervals are zero-based and
half-open. Coding hypotheses currently use the standard genetic code and an
annotated start/frame. Unsupported reference CDS models are retained without
inventing an ORF; ambiguous reference bases make that transcript unavailable.

## Current boundaries

By default (`max_error_rate=0.0`), `reconstruct_antigen_isoforms` preserves
every observed base difference verbatim without collapsing errors. Pass
`--max-error-rate auto` (`max_error_rate="auto"` or `None`) or an explicit
nonzero rate (for example `0.05`) for noisy ONT, PacBio, or hybrid reads to
separate random sequencing errors from well-supported phased alleles. Overlap
assembly is not end-to-end phasing across uncovered gaps, and reaching annotated
ends does not prove a physical RNA molecule's transcription start or
polyadenylation site.

[`isovar viral-rna`](viral-sequences.md) recovers observed viral nucleotide paths
from GDC alignments without a GTF. GENCODE does not annotate those viral
transcripts; annotated transcript/protein interpretation uses versioned,
sequence-matched ORFdata viral models (including overlapping CDSs,
polycistronic transcripts, non-ATG starts, programmed ribosomal frameshifts,
stop readthrough, and projected polyprotein cleavage products when declared by
the reference model).

Methods: [GENCODE formats](https://www.gencodegenes.org/pages/data_format.html),
[Salmon's primary paper](https://www.nature.com/articles/nmeth.4197), and
[Salmon CLI documentation](https://combine-lab.github.io/salmon/reference/cli/).
