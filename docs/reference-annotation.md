# Choosing the reference annotation

Isovar takes transcript models, reading frames and gene names from a
[PyEnsembl](https://github.com/openvax/pyensembl) annotation. Install the
Ensembl release that matches your alignments before the first run, for example:

```sh
pyensembl install --release 75 --species human
```

Align the RNA to the same assembly as the annotation.

## Mitochondrial coordinates on GRCh37/hg19

The hg19 `chrM` sequence (NC_001807) differs from the rCRS sequence
(NC_012920) named `MT` by Ensembl and `chrMT` by UCSC. They cannot be
interchanged at the same coordinate. See [UCSC's mitochondrial reference
guidance](https://genome.ucsc.edu/FAQ/FAQgenes.html).

For `GRCh37`, `hg19`, `b37` and `NCBI37`, Isovar resolves aliases only within
`M`/`chrM` and within `MT`/`chrMT`, case-insensitively. An exact name still
takes precedence. If only the other sequence is present, read collection
raises `UnresolvedContigError`; this is unassessed evidence, not zero coverage.
Other builds retain their existing aliases.
Matched-normal allele identities use the same distinction, so background
calls on these two sequences cannot share a key at the same numeric position.

Varcode 11.8.0 also keeps hg19 `chrM` separate during annotation. Use a matching
custom annotation or explicitly validated coordinates on the required
reference. Some GRCh37 references, including GENCODE's, call the rCRS `chrM`;
reconcile those source names explicitly after checking the actual reference.
Isovar does not infer sequence identity from a name or length, apply a fixed
coordinate offset, or perform mitochondrial liftover.

## On the command line

`--genome` names an assembly such as `GRCh38` or `hg19`, and the most recent
Ensembl release installed for it is used. To choose the release, add it after
the assembly: `--genome GRCh38:93` or `GRCh38.93` (as in Ensembl's file names)
uses Ensembl 93. A release that does not provide the assembly, such as
`GRCh38:75`, is an error.

## From Python

Pass the same name (`genome="GRCh38:93"`) or a PyEnsembl genome when loading
the variants:

```python
import pyensembl
import varcode
from isovar import run_isovar

variants = varcode.load_vcf(
    "cancer-mutations.vcf", genome=pyensembl.EnsemblRelease(93))
isovar_results = run_isovar(variants=variants, alignment_file="tumor-rna.bam")
```

A `pyensembl.Genome` built from your own GTF and transcript FASTA files works
the same way, and gene and transcript names then come from that annotation.

## Inspecting and verifying alignment compatibility

Compatibility between a BAM, a VCF, and a transcript annotation depends on
whether they share the same underlying genomic coordinate system and contig
sequences — not simply whether files are labelled Ensembl, GENCODE, UCSC, or
RefSeq. Before running Isovar, inspect the BAM header and verify contig names,
lengths, and (when present) MD5 checksums:

```sh
samtools view -H tumor-rna.bam | grep '^@SQ' | head
```

Pin the matching assembly and release explicitly (for example
`--genome GRCh38:93` or a local `pyensembl.Genome` built from your exact GTF
and genomic FASTA). When a BAM omits `@SQ` `M5` checksums or uses a custom
annotation without verified digests, Isovar treats sequence identity as
unverified rather than assuming compatibility from contig names alone.

!!! warning "Do not pass transcriptome-coordinate BAMs to genomic variant workflows"
    `run_isovar`, `isovar run`, and the variant table commands expect
    **genomic-coordinate** alignments (for example STAR `Aligned.sortedByCoord.out.bam`),
    not transcriptome-coordinate alignments (such as `Aligned.toTranscriptome.out.bam`
    or alignments against a cDNA/RefSeq transcript FASTA). A transcript FASTA
    uses per-transcript coordinates rather than genomic chromosome coordinates,
    so genomic variant positions cannot be fetched from it.

## Inspecting excluded reference contexts

When building coding reference contexts for a variant, an overlapping transcript
can be excluded for distinct reasons:

- `spans_splice_junction`: the variant's reference bases match the overlapping
  exon sequence, but the edit extends across an exon/intron boundary. Isovar
  does not clip the edit to exons or assume an unchanged splice path; use an
  explicit RNA-path workflow such as `isovar variant-rna-paths` or
  `isovar sv-rna` to reconstruct the spliced RNA sequence.
- `reference_sequence_mismatch`: the variant's reference allele disagrees with
  the transcript's exonic sequence (for example an incompatible assembly or
  incorrect REF allele).
- `no_exonic_reference_bases`: none of the variant's affected reference bases
  (or insertion anchor) fall in an exon of that transcript.
- `variant_before_or_in_start_codon` / `variant_in_three_prime_utr`: the variant
  lies outside the coding interval after the start codon.

Call `reference_contexts_and_exclusions_for_variant(variant)` (or
`ReferenceSequenceKey.from_variant_and_transcript_with_reason`) to inspect
structured `ExcludedReferenceContext` records alongside built contexts without
silently losing the variant:

```python
from isovar import reference_contexts_and_exclusions_for_variant

contexts, exclusions = reference_contexts_and_exclusions_for_variant(variant)
for item in exclusions:
    print(item.transcript_id, item.reason, item.exonic_overlap_bases, item.variant_ref_length)
```

## Prediction comparisons

Isovar requires Varcode 13.0.2 or later (below 14) and uses its default transcript-model
annotator. A selected ordinary effect can carry protein-changing alternatives
even when its own classification is intronic or synonymous. Isovar keeps the
original result and all candidate evidence when selecting potentially coding
transcripts or requiring an available candidate protein. This uses Varcode's
shared traversal for both ordinary effects and legacy outcome containers.

`IsovarResult.predicted_effect_modifies_protein_sequence` describes only the
selected comparison. `has_protein_changing_predicted_effect` considers all
terminal comparisons and drives the default positive filter: True if any is
changed, None if none is changed but some are unresolved, otherwise False.
Neither flag establishes RNA support or translation.

RNA/protein agreement compares the observed window with each candidate's own
mutant product and patient baseline. A matching candidate gives True; a negative
result requires every candidate to be comparable and nonmatching. Unresolved
alternatives otherwise give None. Scalar trimmed protein windows are available
only when all comparisons agree. Missing sequence is never filled from the
annotation, and phase or RNA evidence is not converted into a probability.

The prediction object retains its original candidate graph, including realized
outcomes' baseline/mutant products and provenance. Consumers needing those
details can use `varcode.iter_candidate_paths(result.predicted_effect)`; the
flat selected-effect columns are not an exhaustive candidate export. Supplied
RNA models remain observations; Isovar performs read collection and assembly.

## Combined human and viral reference

For **new human alignments**, Isovar recommends GDC's **GRCh38.d1.vd1** combined
reference. It contains the GRCh38 no-alt analysis set, decoys and a viral panel.
It is the default checked profile of `isovar isoforms reconstruct` and
[`isovar viral-rna`](viral-sequences.md). The latter recovers observed viral
nucleotide paths directly, without requiring a human GTF. Existing
`run`/VCF genome selection remains explicit: a new preferred reference cannot
change the coordinates or identity of an existing BAM.

Download the FASTA from [GDC reference files](https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files).
The published archive MD5 is `3ffbcfe2d05d43206f57f81ebb251dc9`. Its viral panel
is an identified snapshot, not a catalogue of every current viral strain.

Keep three identities separate:

| Identity | Example | Purpose |
|---|---|---|
| Human assembly | GRCh38 | Human coordinates |
| Alignment reference | GRCh38.d1.vd1 | Exact human, decoy and viral sequences |
| Transcript annotation | GENCODE 50 | Exons, transcript IDs and coding frames |

For new CTA analyses, use the comprehensive GENCODE primary-assembly GTF for
the selected release. GDC's published STAR indexes instead use their stated
older annotation (v36 or v22); reproducing those alignments requires those exact
inputs. Using a newer annotation for interpretation does not retroactively
change the alignment's annotation. Missing patch/alternate-contig transcript
models are reported rather than silently mapped onto a primary chromosome.

PyEnsembl's existing custom `Genome` supports this arrangement. The convenience
factory adds no new reference type or annotation parser:

```python
from isovar import gdc_genome

genome = gdc_genome(
    genome_fasta="GRCh38.d1.vd1.fa",
    gtf="gencode.v50.primary_assembly.annotation.gtf.gz",
    annotation_version=50,
    transcript_fasta="gencode.v50.transcripts.fa.gz",
    protein_fasta="gencode.v50.pc_translations.fa.gz",
    cache_directory="reference-cache",
)
genome.index()
# This is a normal pyensembl.Genome; pass it to varcode.load_vcf(genome=...).
```

The transcript/protein FASTAs support the existing variant workflow. The new
[antigen isoform workflow](antigen-isoforms.md) derives its reference transcripts
directly from GTF exons and genomic DNA, so those FASTAs are optional there.
Always pair annotation and transcript/protein FASTAs from the same release.
The helper selects a cache directory from the annotation file checksums, so
identical inputs can share indexes across samples and changed sources cannot
silently reuse stale models. `cache_directory` chooses the root of this cache.

`validate_alignment_reference` checks GDC's packaged dictionary of 2,779 contigs,
BAM/FASTA lengths, any BAM M5 checksums, and the DNA MD5 of requested target
contigs. The dictionary's source archive and digest are recorded with the
package. It does not claim to have sequence-verified unrequested contigs. For a
custom reference without BAM M5, sequence identity remains explicitly unverified.

Viral contigs retain their GDC names (for example `chrEBV` and `HPV16`); do not
rename a different viral accession to one of these names without checking the
sequence. Viral transcript/CDS annotation must be supplied separately. A
human-only BAM cannot establish viral absence, and adding an annotation cannot
recover reads discarded before that BAM was written.
