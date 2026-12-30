# Internal design

This page explains how `run_isovar` turns reads into protein sequences, first
as five steps and then as the objects that carry data between them. Read it if
you want to understand a result in detail or work on Isovar's code.

## How it works

For each variant, Isovar:

1. collects the RNA reads that overlap it,
2. keeps the reads that carry the mutant allele,
3. assembles overlapping mutant reads into longer cDNA sequences,
4. places those sequences in the reading frames of annotated transcripts, and
5. translates them into mutant protein sequences.

## Objects

![Isovar's data flow, from variants and RNA reads to protein sequences](images/isovar_design.png)

Isovar's inputs are one or more somatic variant call (VCF) files and a BAM file
of aligned tumor RNA reads. These objects carry the information from one stage
to the next:

1. [`VariantNomination`](https://github.com/openvax/isovar/blob/master/isovar/variant_nomination.py): an immutable,
   uniform representation of any variant input (SNV, MNV, short indel, bounded
   or long literal indel, symbolic structural variant, breakend, or
   `SVSourceRecord`). `nominate_variants()` normalizes inputs once into
   nominations carrying explicit local-locus and/or breakpoint-junction
   reconstruction routes, preserving VCF record IDs and INFO metadata.
2. [`LocusRead`](https://github.com/openvax/isovar/blob/master/isovar/locus_read.py): a read overlapping a variant locus.
   It keeps the quality and alignment details used for filtering (for example
   MAPQ > 0), which later stages drop.
3. [`AlleleRead`](https://github.com/openvax/isovar/blob/master/isovar/allele_read.py): a filtered read reduced to its
   cDNA sequence before, at and after the variant locus.
4. [`ReadEvidence`](https://github.com/openvax/isovar/blob/master/isovar/read_evidence.py): the `AlleleRead`s at one locus,
   grouped into ref reads (agreeing with the reference), alt reads (agreeing
   with the mutation) and other reads (any other allele). The alt reads are
   used to determine a mutant coding sequence; the ref and other groups are kept
   for filtering.
5. [`VariantSequence`](https://github.com/openvax/isovar/blob/master/isovar/variant_sequence.py): a longer candidate coding
   sequence that `VariantSequenceCreator` assembles from overlapping alt reads,
   together with the reads used to build it. At high-depth loci, dense support
   sets are stored as a `ReadSupportMask` backed by a shared locus
   `ReadPoolIndex` so genomic span extraction and fragment/segment support
   counts resolve via bitwise operations without unpacking individual reads.
6. [`ReferenceContext`](https://github.com/openvax/isovar/blob/master/isovar/reference_context.py): the cDNA upstream of
   the variant and which of the {0, +1, +2} reading frames it is translated in.
   Isovar collapses the Ensembl transcripts overlapping the locus into one or
   more of these.
7. [`VariantORF`](https://github.com/openvax/isovar/blob/master/isovar/variant_orf.py),
   [`Translation`](https://github.com/openvax/isovar/blob/master/isovar/translation.py), and `SVTranslation`: a
   `VariantSequence` or reconstructed structural RNA path (anchored against
   versioned [`FusionReference`](https://github.com/openvax/isovar/blob/master/isovar/fusion.py)
   models) placed in the reading frame of a reference transcript and translated
   into a protein fragment. Both `Translation` and `SVTranslation` expose the
   same `reading_frame_keys` contract for frame-diverse ranking.
8. [`ProteinSequence`](https://github.com/openvax/isovar/blob/master/isovar/protein_sequence.py): distinct variant
   sequences and reference contexts can give the same translation, so
   `ProteinSequenceCreator` groups equivalent translations into one
   `ProteinSequence`. `TranscriptAssemblyEdit` records the transcript-relative
   edits observed in its assemblies.
9. [`IsovarResult`](https://github.com/openvax/isovar/blob/master/isovar/isovar_result.py): a variant and the
   `ProteinSequence` objects associated with it, since one locus can have reads
   that assemble into several incompatible coding sequences. Protein sequences
   are ranked by the configured context/support preference, and the top one is
   `top_protein_sequence`. Allele-support properties such as
   `num_alt_fragments` and `fraction_ref_reads` remain separate from the
   selected protein's compatible support.
