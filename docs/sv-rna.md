# RNA paths around a nominated SV

`isovar sv-rna` asks: *given a structural variant called from DNA, what RNA
sequences do the reads actually show around it, and could any of them encode a
new protein?* It searches an indexed RNA BAM around the supplied breakpoints,
assembles the RNA paths the reads support, and reports each path's junctions,
reading frames and candidate proteins, together with the evidence behind them.

A reconstruction target can be a single breakend, even if the partner is
unknown. Each breakend specifies a breakpoint position and which side is
retained. A [genomic adjacency](sv-source-validation.md) identifies the two
DNA ends that join. In an RNA alignment, a reference skip (CIGAR `N`, see
[SAM §1.4](https://samtools.github.io/hts-specs/SAMv1.pdf)) can represent a
splice junction. Ordinary splicing can explain such a skip even when its
endpoints lie close to both DNA breakpoints.

Use it when you have an SV call but not a fusion transcript. If you already have
a sequence-resolved fusion transcript from another tool, validate it with
[`isovar fusion-rna`](fusion.md) instead. Both commands produce the same
[RNA path format](#the-rna-path-format), so downstream code can read either.

For inventories, [prepare and reuse the original library index](rna-library-index.md)
or run `isovar sv-audit`, which shares indexes across dense event views.

Transcript coordinates and coding-anchor readings use the
[shared observed-path frame layer](transcript-path-frames.md). SV-specific seed
and event-linkage rules remain in reconstruction; the frame layer is reusable
without constructing an artificial SV event.

The output is **exploratory**. It shows what the RNA supports; it does not prove
the SV causes the RNA, that a protein is made, or that any peptide is presented.

## Quick start

```sh
isovar sv-rna --bam rna.bam --input event.json --output candidates.json
```

`event.json` names the event and the transcript models to compare against:

```json
{
  "event_id": "GENE1--GENE2",
  "reference_name": "GRCh38",
  "sample_id": "tumor-1",
  "donor":    {"contig": "1", "position": 2500, "strand": "+"},
  "acceptor": {"contig": "2", "position": 5500, "strand": "+"},
  "regions": [["1", 2400, 2600]],
  "references": [
    {"transcript_id": "ENST00000000001", "reference_name": "GRCh38", "annotation": "Ensembl 115",
     "contig": "1", "strand": "+", "exons": [[1000, 1100], [2000, 2150]],
     "sequence": "GAGGCACGACCA...", "cds_start": 20, "cds_end": 200}
  ],
  "event_provenance": {"caller": "manta", "version": "1.6", "somatic_basis": "absent in matched normal"}
}
```

- `donor` and `acceptor` are the breakpoints: the last retained base boundary
  of each partner, oriented so the donor is 5′ of the join. Coordinates are
  0-based.
- `references` lists every transcript model that might be involved, with
  exons, spliced sequence and CDS. Include noncoding isoforms too, so they can
  compete. Use `"references": []` for an intergenic event. Junctions and
  start-codon ORFs are still found, but annotated frames and splice assessment
  are unavailable, and the result says `reference_models_unavailable`.
- `regions` (optional) adds search intervals. Both breakpoint neighbourhoods
  and the reference exons are always searched.
- `event_provenance` is required and is copied into the output verbatim:
  record where the DNA call came from and why it is considered somatic.

Unknown keys are rejected, so a misspelled field fails immediately. From Python,
`isovar.sv_rna.sv_rna_input_from_dict(data)` decodes the same document and
`isovar.reconstruct_sv_rna(bam, source=..., **inputs)` runs the reconstruction.
All the usual RNA read options apply, such as `--min-mapping-quality`,
`--soft-clips`, `--trim-adapters`/`--no-trim-adapters`, and `--read-end-profile`.

For SV discovery, a low MAPQ on a supplementary alignment may describe an
ambiguous placement of a real clipped sequence against the unrearranged
reference. To keep these candidates, use `--min-mapping-quality 0` with
`--soft-clips auto` (default) or `--soft-clips raw`, then
inspect original read sequence, junction agreement, alternative placements
and normal splice explanations. MAPQ is
alignment-placement provenance, not a direct measure of whether the RNA bases
were sequenced. This is specific to exploratory SV reconstruction: SNVs and
other small, reference-like alleles still benefit from mapping-quality and
base-quality filters. As the candidate RNA departs farther from the reference
through a large rearrangement, cryptic exon or altered splice, MAPQ on its
clipped partner becomes less informative than an exon anchor, repeated
junction sequence, read overlaps and competing placements. Low MAPQ by itself
does not establish an SV-specific path. The
[SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf)
defines clipping and supplementary records; their actual records, rather than
SA tags alone, are needed to reconstruct a query.

The optional `--exon-anchored-clips` mode also starts from a terminal soft clip
beside a supplied reference exon. Use it with `--soft-clips auto`
(default) or `--soft-clips raw`; for exploratory SV searches,
`--min-mapping-quality 0` retains uncertain partner
placements. It joins read clouds through an exact 12-base clipped seed only
when the whole shared sequence meets `--min-overlap` (20 bases by default),
then checks every base and any jointly placed coordinate. A single clipped
sequence can have more than one placement; unresolved alternatives remain
separate paths or unplaced bases. A consensus coordinate is assigned only when
the recruited reads agree, so an ordinary annotated splice can compete with
the proposed SV path.

This mode also works with `--dense-support`. Discovery gives observed exon
clips priority over ordinary regional context, using the same versioned exon
and terminal-clip criteria as bounded mode. Retained clip seeds carry
`complete_input_support`: distinct original fragments with the exact observed
clip core and exon anchor across the full eligible input, plus read IDs, raw
MAPQs and quality availability. That count supports the *clip seed*, not a
fully phased junction or protein. A reached discovery cap remains explicit.

The bridge is an assembly hypothesis. In particular, a reconstructed join can
have zero `direct_support` even when reads on either side overlap in sequence.
`voting_support` counts reads that helped assemble the path, not independent
long-range phase or a directly sequenced junction. Transfer of a coding frame
still needs an exact reference CDS anchor, and protein expression is not
measured. Read-through and unrearranged transcripts require comparison, as in
[MINTIE](https://link.springer.com/article/10.1186/s13059-021-02507-8) and
[FusionInspector](https://pmc.ncbi.nlm.nih.gov/articles/PMC10261907/).

The HCC1395 EIF3K–CYP39A1 example
replays original Illumina and ONT RNA reads around a published fusion. The
source-derived `sv-rna` test recovers a local junction-spanning partial protein;
the sequence-resolved `isovar fusion-rna` replay uses an exact original-read overlap
chain to produce a 531-amino-acid coding candidate. Its full coding path is
supported base by base, while protein expression remains unmeasured. The
[small pinned fixture](https://github.com/openvax/isovar/blob/master/tests/data/hcc1395_eif3k_cyp39a1/README.md) runs
without live annotation or data downloads.

## Reading the result

Start at the top-level `status`:

| `status` | Meaning |
|---|---|
| `event_linked_candidates` | At least one path has a junction that reproduces or is compatible with the nominated adjacency |
| `splice_ambiguous_candidates` | The best paths cross the event, but ordinary splicing or read-through could also explain them |
| `regional_candidates_only` | Only unannotated junctions near the event that do not cross it |
| `no_candidate_paths` | No path was assembled. This is not evidence against the event: check `limitations` and `acquisition` |

Then look at each entry in `paths`. A path is one assembled RNA sequence:

- `sequence` is the RNA sequence in 5′→3′ path orientation.
- `junctions` lists every non-reference join in it, with its `relation` to the
  event (below) and its direct read support.
- `frame_status` and `translations` give proteins from annotated reading
  frames carried across the junction.
- `exploratory_orfs` lists start-codon-to-stop ORFs that cross an
  event-related junction, in any frame.
- `end_reasons` says whether each end of the path is a real end of the
  observed RNA or was cut short by a limit.

### Junction relations

Each junction's `relation` says how it relates to the nominated event, strongest first:

| `relation` | Meaning |
|---|---|
| `breakpoint_junction` | The RNA join reproduces the DNA adjacency, allowing up to `--max-breakpoint-shift` (10) homologous bases to sit on either side |
| `event_compatible_junction` | Donor side joined to acceptor side, but not exactly at the breakpoint, as when splicing removes an intronic breakpoint |
| `breakpoint_clip_partner_unplaced` | Unaligned (soft-clipped) sequence starting exactly at a breakpoint; active under `--soft-clips auto` (default) or `raw` |
| `splice_ambiguous_event_junction` | Crosses the event, but splicing or read-through of the unrearranged genome could make the same join (for example adjacent genes on one strand) |
| `regional_novel_junction` | An unannotated join near the event that does not cross it |

Annotated junctions that happen to cross the event are listed in
`competing_annotated_junctions` and never become candidates.
`somatic_causation_proven` is always false: RNA cannot establish that the SV caused the join.

A forward splice inside a tandem duplication does not cross its backward
adjacency. It remains ordinary annotated splicing or a regional novel join.
CIGAR deletions count as event junctions only when they place the nominated
adjacency at its breakpoints; incidental alignment indels are omitted from
junction and protein linkage. The same rules apply during seeding and reporting.

Audit summaries distinguish `paths_with_direct_junction` (the literal breakpoint)
from `paths_with_event_compatible_junction` (for example, an RNA splice connecting
the two partners after removing intronic breakpoints). Both require direct
fragment support. `paths_with_event_linked_protein` excludes splice-ambiguous
crossings, which remain exploratory hypotheses.

### How to judge a candidate

Isovar reports sequence, frame and event linkage as separate kinds of evidence.
Check each on its own:

1. **Is the junction real?** `direct_support` counts the reads and fragments
   whose *own* alignment makes that join (with UMIs and cells for single-cell data). One or two fragments is thin evidence.
   `direct_junction_sequences` shows every junction-base variant seen.
2. **Is it linked to the event?** Prefer `breakpoint_junction` and
   `event_compatible_junction`; treat `splice_ambiguous_event_junction` with care.
3. **Is the wider sequence observed, or assembled?** Bases far from the junction
   come from overlapping reads (`sequence_evidence`), not necessarily from one
   molecule. `linked_interval` marks the bases seen in the same reads as the junction.
4. **Is the protein justified?** `frame_status` below. For an exploratory ORF,
   `full_interval_support` counts reads that contain the *entire* ORF and a crossed
   junction. This is an optional long-range phase measure, **not a requirement**
   for a partial ORF inferred from a reference frame anchor and overlapping
   original RNA reads. Inspect direct junction, local branch and frame evidence
   separately; zero full-interval reads does not invalidate an assembly.
5. **Was anything cut short?** Any reason in `end_reasons` other than
   `observations_end` means that end was truncated. Also check the top-level
   `limitations` (for example `record_limit`, `path_limit`).

Counts of reads, fragments, UMIs, cells and ONT signal groups are
different units. None of them is a count of independent RNA molecules.

## The RNA path format

`isovar sv-rna` (schema `isovar.sv_rna_candidates.v5`) and `isovar fusion-rna`
(schema `isovar.fusion_rna.v3`) share these fields. Every interval is 0-based
and half-open (`[start, end)`) in path coordinates.

| Level | Fields |
|---|---|
| Result | `schema`, `event_id`, `reference_name`, `sample_id`, `status`, `paths`, `parameters` |
| Path | `path_id`, `sequence`, `junctions`, `frame_status`, `translations` |
| Junction | `query_interval`: the unplaced bases between the two partners (empty for a direct join); `left`/`right`: the placed bases on either side as `[contig, position, strand]`; `unplaced_bases`; `relation`; `direct_support`, the [RNA support record](read-collection.md#the-rna-support-record) of reads spanning the join |
| Translation | `translation_start`, `translation_end`, `amino_acids`, `ends_with_stop_codon`, `complete_5prime`, `transcript_ids`, `frame_evidence`, `candidate_peptides` (`sequence`, `protein_interval`), `translation_observed` (always false) |

`path["sequence"][start:end]` for a junction's `query_interval` equals its
`unplaced_bases`. Each tool adds fields of its own; see below and the
[fusion guide](fusion.md).

## Frames and translations

A frame is transferred from each exact, collinear match to an annotated CDS of
at least `--min-anchor-bases` (18) and read through the observed sequence to the
first stop or the end of the path. The protein after the junction need not match
any annotated ORF. A substitution keeps the frame. A reading is reported only
when it leaves its transcript model at a reported junction or breakpoint clip.

| `frame_status` | Meaning |
|---|---|
| `translated` | One protein, and no competing noncoding model shares the frame anchor |
| `ambiguous` | Several proteins, or a noncoding model shares the anchor: do not pick one silently |
| `reference_protein_only` | The frame reads straight through the reference; no junction changes it |
| `unresolved` | Only noncoding or UTR anchors |
| `departs_elsewhere_only` | A coding anchor exists, but every reading leaves its model at an indel, a sequencing error or another splice before a reported junction (counted in `readings_departing_elsewhere`) |
| `no_gene_anchor` | No exact coding anchor |

`complete_5prime` is true only when the annotated start codon itself is in the
RNA; otherwise the protein assumes the annotated upstream frame. Identical
proteins from several models are grouped, with every model's `frame_evidence`.
`candidate_peptides` lists windows of `--peptide-lengths` (8–11) absent from the
supplied reference proteins. That is not proteome-wide novelty.

## Exploratory ORFs

`exploratory_orfs` looks beyond annotated frames. It lists every observed ATG
whose ORF crosses an event-related junction, in start order. The defaults keep
ORFs of at least `--min-orf-amino-acids` (15) and at most
`--max-orf-candidates` (100) per path; `candidate_limit_reached` reports
truncation. Non-ATG starts are not searched. An ORF without a stop is partial.

For each candidate:

- `junction_crossings` says which boundary of the junction the ORF crosses:
  `donor_to_unplaced`, `unplaced_to_acceptor`, or `flank_to_flank` for a direct
  join. `termination_only` is set when only the stop codon crosses; such an ORF
  may add no new amino acids. Unplaced bases can be an insertion, homology or
  clipped sequence.
- `start_context` shows the bases around the ATG, including −3 and +4.
  `start_evidence.initiation_efficiency` gives the [Noderer 2014](https://doi.org/10.15252/msb.20145136)
  prediction from ORFdata for six upstream bases, AUG and two downstream
  bases. Values are relative mammalian reporter units with 95% bounds and
  can exceed 100. Ambiguity or missing bases leave this field null.
  The model supplies no evidence of sample-specific translation.
- `reference_comparisons` translates from the same ATG in each supplied
  model and reports the shared amino-acid prefix. A partial RNA ORF can differ
  from a complete reference ORF simply because it is truncated.
- `start_evidence` ranks where the start lies, per transcript: 1 for the
  annotated CDS start, 2 for a 5′-UTR ATG, 3 for an intronic ATG with a
  splice-linked inclusion witness, and 4 for anything else. Models that disagree
  leave the overall priority null. Priorities are an annotation prior, not a
  probability of translation. See [ORF start evidence](orf-start-evidence.md).
- `full_interval_support` counts only observations that contain the whole
  ORF, including its stop when present, and also make a crossed junction, with
  compatible placements on both sides. Two partial reads never add up to a full
  witness. `witnesses[]` lists the observation IDs and intervals, including a
  wider `junction_links` interval when the ORF starts or stops inside unplaced
  junction bases.

`isovar.annotate_orf_start` and `isovar.summarize_orf_start_evidence` expose the
start annotation outside reconstruction; see `examples/osteosarc_sv_orfs.py` for
a runnable Osteosarc example comparing candidate sequence support with
initiation context.

## Link an intronic start to an observed transcript path

An ATG inside an intron could be real if the RNA shows that intron segment
spliced into a mature transcript. Intronic `start_evidence` assessments carry a
`splice_inclusion` record for this. Starts in other regions have none and keep
`splice_inference="not_assessed"`. `isovar.annotate_orf_inclusion` runs the same
assessment on retained observations.

An intronic start reaches priority 3 only when one full-ORF witness links it to
both the event and a qualifying CIGAR `N` splice:

- **Cryptic donor or acceptor use**: the start's own aligned segment joins an
  annotated exon boundary. Two such joins on one observation suggest exonization.
- **Retained intron**: the segment spans both exon/intron boundaries, the same
  observation has another annotated splice, and other reads splice this intron out.
- **Rearranged intronic segment**: joined to an annotated partner exon that has its
  own linked annotated splice. A rearrangement alone does not prove maturation.

The linked interval must match the original read sequence and placements, with:
- at least `--inclusion-min-splice-anchor-bases` (8) bases on each side of the splice;
- MAPQ of at least `--inclusion-min-mapping-quality` (20);
- every base at `--inclusion-min-base-quality` (Q20) or higher.

The same MAPQ gate selects the competing splices used for intron retention.
Missing base qualities fail the gate, reported as unavailable rather than low. MAPQ 255 counts as a unique alignment, as
STAR writes it. For aligners that use 255 as the SAM specification's
"unavailable", pass `--inclusion-mapq-255-unavailable`; 255 then fails the gate,
and `limitations` lists `mapq_255_excluded_from_inclusion`. The gates used are
recorded in `parameters.inclusion` and in each assessment's `thresholds`.
Matched-normal comparison and splice-predictor scores are not performed and are
reported as `not_assessed`.

## How the reconstruction works

1. **Retrieve.** Search both breakpoint neighbourhoods (`--breakpoint-window`,
   1000 bases each side) first. The two windows take turns admitting records, so
   depth at one breakpoint cannot use up the budget before the other is sampled.
   Next, follow the reads' supplementary (`SA`) and mate locations, then the
   reference exons and extra regions. SA tags are only retrieval hints. Unmapped
   mates and genome-wide alternative placements are not examined. `acquisition`
   records every query and whether it finished.
2. **Build observations.** Each sequenced segment (read group, read name, mate)
   becomes one observation. Supplementary pieces are joined only when their SA
   tags reciprocally confirm the same path; secondary placements stay separate.
   Hard-clipped bases are unavailable. Bases two pieces place differently
   (junction homology) are kept but unplaced. A CIGAR `N` shorter than 21 bases is
   treated as a deletion (STAR's `alignIntronMin`).
3. **Seed.** Paths start at unannotated junctions: CIGAR `N` gaps or
   supplementary splits. Under `--soft-clips auto` (default) or `raw`,
   clipped sequence exactly at a breakpoint also seeds. Joins at or across the
   event may rest on one
   fragment. Other joins need `--min-alternative-fragments` (2). Joins within
   `--annotated-junction-tolerance` (5) bases of an annotated junction are
   treated as aligner wobble.
4. **Extend.** Paths grow in both directions through exact overlaps of at least
   `--min-overlap` (30) bases that share a genomic placement with the path. Where
   reads disagree:
   - An alternative is pruned when the best has at least
     `--min-alternative-fragments` fragments and the alternative has under
     `--min-alternative-fraction` (0.1) of its support.
   - A base or small-indel alternative also needs `--min-local-variant-fraction`
     (0.5) of the best. This way systematic long-read errors (often 20–40% of reads)
     do not fork paths, but a heterozygous allele does.
   - Real alternatives, such as splice choices, fork into separate paths.

   Pruned branches are listed in `pruned_branches`. `--no-assembly` uses only
   reads that span the seed junction. With assembly, paths built from regional
   overlaps and from junction-spanning reads alone are both kept
   (`reconstruction_scopes`), so a witnessed flank is not lost when regional
   extension goes elsewhere.
5. **Translate and explore**, as described above.

Per-base observations are built lazily, and `--max-extension-segments` (200)
bounds the reads built to extend one path end. On Sid ONT T1, TPST1–CRCP (8,000
records) takes about 5 s and 0.3 GB, and the 65,000-record ATP5MG–KMT2A region
takes about 45 s and 1 GB.

## Options

| Option | Default | What it controls |
|---|---|---|
| `--breakpoint-window` | 1000 | Bases searched on each side of each breakpoint |
| `--max-breakpoint-shift` | 10 | Homologous junction bases allowed past a breakpoint |
| `--min-overlap` | 30 | Exact overlap needed to extend a path |
| `--min-anchor-bases` | 18 | Exact CDS match needed to transfer a frame |
| `--min-alternative-fragments` | 2 | Support needed to seed an unattributed join or prune an alternative |
| `--min-alternative-fraction` | 0.1 | Alternatives below this fraction of the best are pruned |
| `--min-local-variant-fraction` | 0.5 | Base/small-indel alternatives also need this fraction of the best |
| `--annotated-junction-tolerance` | 5 | Unannotated joins this close to annotated ones are wobble |
| `--no-assembly` | off | Only use reads spanning the seed junction |
| `--max-records`, `--max-queries`, `--max-paths` | 10000, 1000, 100 | Resource limits; reaching one is reported in `limitations` |
| `--max-evidence-groups` | unset | Optional distinct exact-group cap for dense discovery; the record cap still applies |
| `--max-extension-segments` | 200 | Reads built to extend one path end |
| `--peptide-lengths` | 8 9 10 11 | Candidate peptide lengths |
| `--min-orf-amino-acids`, `--max-orf-candidates` | 15, 100 | Exploratory ORF length and per-path cap |
| `--inclusion-min-splice-anchor-bases`, `--inclusion-min-base-quality`, `--inclusion-min-mapping-quality` | 8, 20, 20 | Splice-linked inclusion gates |
| `--inclusion-mapq-255-unavailable` | off | Treat MAPQ 255 as unavailable in the inclusion gate |

`parameters` records every threshold used, `parameters.read_collection` every
read-collection setting (including trimming and read-end profile SHA-256s), and
`parameters.inclusion` the inclusion gates. Records without a read name are
skipped and reported as `unnamed_records_skipped`.

## Export exploratory ORFs

Add `--orf-output-prefix sample.orfs` to also write `sample.orfs.json`,
`sample.orfs.tsv`, `sample.orfs.protein.fasta` and `sample.orfs.nucleotide.fasta`.
Existing files are replaced. From Python, use `isovar.export_sv_rna_orfs(result)`
and `isovar.write_sv_rna_orfs(export, prefix)`. The export (schema
`isovar.sv_rna_orfs.v4`) keeps every hypothesis, including partial ORFs and
ORFs without a full witness:

- Identical sequences found on several paths become one candidate, with each
  path listed as an occurrence. Synonymous alternatives stay separate.
- Candidate support (`rna_support`, the same record as everywhere else) is
  recomputed from the union of original reads, never by adding path counts.
- Each `occurrences[].rna_support` counts only that placement's full-interval,
  junction-linked witnesses. It includes read/fragment counts and scoped IDs,
  cell/UMI completeness, signal lineage, query orientation and missing-quality
  counts. An occurrence with no full witness has zero support even when another
  occurrence of the same sequence is supported. Overlapping placements may
  share reads; their counts are not additive.
- The nucleotide FASTA includes an observed stop codon; the protein FASTA does not.
- `start_evidence_summary` agrees with every occurrence's start tier, or reports
  `ambiguous` with no priority.
- The deduplicated export orders candidates by descending full-interval
  fragment count, then ascending start priority, then descending predicted
  initiation efficiency. Missing values sort last within a tie. Candidate
  ID breaks remaining ties. A longer ORF requires a longer RNA witness,
  so fragment counts alone cannot identify the start used by a ribosome.
  Path discovery, per-path order, limits and candidate IDs are unchanged.
- A candidate has a prediction only when every occurrence agrees on the
  full 11-base sequence. Check each occurrence when flanks differ. The TSV
  includes `initiation_context`, `initiation_model`, `initiation_efficiency`,
  `initiation_lower_bound` and `initiation_upper_bound` with blanks for
  unavailable results. The per-occurrence prediction is also available
  in the exploratory RNA candidate's `origin` dictionary.

`uncertainty_flags` lists what to check before using a candidate:

| Flag | Meaning |
|---|---|
| `partial_orf` | No stop codon before the path ends |
| `no_full_fragment_witness`, `single_full_fragment_witness` | Zero or one read contains the whole ORF |
| `no_annotated_start_in_supplied_models` | No supplied model starts at this ATG |
| `annotated_path_frame_unresolved_or_ambiguous` | The path's annotated frame is not a single translation |
| `start_tier_ambiguous` | Transcript models disagree about the start's origin |
| `path_end_truncated` | A path end was cut short by a limit |
| `missing_base_qualities` | A witness lacks QUAL |
| `library_scope_unresolved`, `cell_umi_labels_unresolved`, `signal_lineage_unresolved`, `shared_signal_ancestry` | Label or lineage evidence is incomplete, or witnesses share an ONT signal |
| `unplaced_junction_sequence`, `termination_only_junction_crossing`, `splice_ambiguous_event_junction`, `breakpoint_clip_partner_unplaced` | The crossed junction has these properties |
| `orf_candidate_limit_reached` | The path had more ORFs than `--max-orf-candidates` |
| `rna_strand_unresolved`, `initiation_unobserved`, `translation_unobserved`, `peptide_novelty_unassessed`, `interval_base_quality_unassessed` | Always present: what RNA reconstruction cannot establish |
| `reverse_complement_support_only`, `mixed_read_orientations` | Orientation of supporting reads relative to the sequencer's input (not RNA strand) |
| `reconstruction_limit:…`, `nondefault_branch_thresholds` | A search limit was reached, or pruning thresholds were changed |

These are prompts for review, not automatic rejections. IDs are full SHA-256
hashes of canonical JSON: candidate IDs hash the event, reference, sequence,
protein and stop status; read and fragment IDs are scoped to the sample and
source. Hashes are references, not anonymization.

Occurrence support is an additive field in v4 exports produced by Isovar 1.62.2
and later. The Python API and CLI JSON output share this contract; the TSV stays
one row per candidate with union support. Older exports without the field cannot
establish placement support from the candidate union when there are multiple
occurrences. Missing support means unavailable, not zero. Consumers should use
the explicit occurrence record or recover support from the original v5
reconstruction's observation ledger. `isovar.union_rna_support` can combine the
scoped occurrence read sets without double-counting their overlap.

## Compare with predicted proteins

```sh
isovar sv-rna --bam rna.bam --input event.json --output candidates.json \
  --predictions predictions.json
```

`predictions.json` lists proteins predicted from DNA, for example by Varcode:

```json
{"event_id": "GENE1--GENE2", "reference_name": "GRCh38",
 "source": {"annotator": "varcode", "version": "9.4.2", "ensembl_release": 95},
 "predictions": [{"prediction_id": "model-1", "amino_acids": "MAK...", "complete": true}]}
```

`event_id` and `reference_name` must match the event. Each prediction needs a
unique `prediction_id` and `amino_acids`, which may be `null` for an unresolved
prediction. Other fields are kept.

The output's `prediction_comparison` (schema
`isovar.sv_rna_prediction_comparison.v3`) compares every event-linked
annotated-frame translation and exploratory ORF with each prediction. Statuses
distinguish identical sequences from exact fragments and from no match.
A shorter complete ORF is not called a fragment of a longer prediction.
Junction-only support is never reported as whole-protein support.
Splice-ambiguous and regional-only occurrences cannot contribute event-linked
protein hypotheses or inflate their witness counts.

## Read evidence you can filter on

`record_evidence` holds, for every cited original record, its MAPQ, whether it
has base qualities, lengths and selected native tags. `original_records` holds
the SAM text, and `alignment_metadata` the RG and PG header lines. Absent tags
and MAPQ 255 are `null` in `mapping_quality`; the raw value is kept.

| Field | Meaning |
|---|---|
| `mapping_quality`, `mapping_quality_raw`, `sam_flag` | Alignment placement confidence (null for 255), the original value, and SAM flags |
| `base_qualities_available`, `original_base_qualities_tag_present` | Whether QUAL is stored, and whether an `OQ` tag exists (never substituted for QUAL) |
| `qs`, `dx`, `pi`, `sp` | ONT mean read Q, duplex status (1 duplex, 0 simplex, −1 simplex parent of a duplex), split-read parent and signal offset |
| `NM`, `mg` | Edit distance and gap-compressed identity (%) |
| `AS`, `NH`, `HI`, `nM` | Alignment score, number of alignments and index, STAR mismatches |
| `ms`, `s1`, `s2`, `dv`, `de`, `rl`, `tp` | minimap2 scores, divergence, repetitive seed length and alignment type |
| `rm` | pbmm2 trimmed overlapping query matches |
| `rq`, `np`, `ec` | PacBio predicted accuracy, passes and effective coverage |
| `ic`, `is`, `im` | Iso-Seq consensus inputs and associated reads (not molecule counts) |
| `CB`, `UB`, `XM`, `RG`, `rc`, `ff` | Cell barcode, UMI, Iso-Seq XM, read group, Iso-Seq real-cell flag, CCS failure bits |
| `CR`, `CY`, `UR`, `UY`, `RX`, `QX`, `MI`, `PG` | Raw barcode/UMI bases and qualities, molecular barcode, molecule ID, producing program |

These are native, producer-specific fields, not interchangeable quality scales.
For example, CCS writes `rq=-1` for unpolished reads. To apply your own policy,
join each witness's `observations[id].records` to `record_evidence`, filter, and
recount distinct fragments. Aggregate counts do not survive arbitrary filtering.
`isovar.read_metadata.record_evidence(read)` extracts the same fields from any
pysam record. To filter reads before reconstruction, pass a predicate:

```python
from isovar import ReadCollector

# Keep uniquely aligned reads; keep reads without an NH tag too.
collector = ReadCollector(read_filter=lambda read: not read.has_tag("NH") or read.get_tag("NH") == 1)
```

The result records that a custom filter was used; describe it in
`event_provenance` so the run can be reproduced.

Each junction's `direct_support`, each path's `sequence_evidence.voting_support`
and each ORF's `full_interval_support` are RNA support records, so they count
UMIs and cells as well as reads and fragments. ONT signal lineage sits beside
them (`direct_read_lineage`, `read_lineage`). See
[cell/UMI evidence](cell-umi-evidence.md) and [ONT read lineage](ont-read-lineage.md).
`umis_complete` is false when there are no supporting reads or any lacks a resolved label or library.

## Regression data

Synthetic tests cover both strands, spliced and exact breakpoints, homology,
SA-only claims, distant mates, secondary placements, read-group collisions,
missing QUAL, deep noisy coverage, forks and limits. Original reads cover:

- **ATP5MG–KMT2A** (Sid, STAR): reproduces the validated `MAQFVRNLVEKTPALVNG*`
  translation and its noncoding ambiguity. With soft clips, a read-through TruSeq
  adapter makes a second path until the adapter profile trims it. In every Sid
  long-read product this join lies between annotated splice sites of adjacent
  genes on one strand, so RNA alone cannot tell it from read-through.
- **BCR–ABL1** (K562 Iso-Seq): without the SA partners no placed junction is
  invented; with soft clips, breakpoint-clip paths include the validated junction peptides.
- **TPST1–CRCP, FOXO3, PARD3B** (Sid ONT split reads): the breakpoint junction is
  recovered, including PARD3B's 12-nt insertion; no coding frame crosses it.
- **Sid T1 long reads** ([fixtures](https://github.com/openvax/isovar/blob/master/tests/data/fusions/long-read/README.md)):
  PacBio TPST1–CRCP reads with 8 nt of homology (20 fragments), and noisy ONT FOXO3
  reads (12 fragments, 8 cell/UMI labels with unknown library scope).

Out of scope: whole-genome clip realignment, consensus calling, complex
multi-breakend events, automatic adapter-kit inference
([#309](https://github.com/openvax/isovar/issues/309)), initiation inference,
germline/co-somatic attribution ([#297](https://github.com/openvax/isovar/issues/297))
and Vaxrank ranking. Reconciling these paths with Varcode's SV hypotheses is
[#305](https://github.com/openvax/isovar/issues/305).

## Reproduce the osteosarc comparison

From a checkout with Varcode ≥9.4.2 and Ensembl 95 installed:

```sh
python -m examples.osteosarc_sv_validation output-directory
```

This reconstructs TPST1–CRCP, PARD3B–CDKN2B-AS1/CDKN2B and FOXO3–STRADA/CCDC47,
the three strongest named rearrangement leads in the audited catalogue, from
selected original PacBio/ONT records in both orientations, and compares them with
Varcode's predictions from the T1 DNA calls. It writes one reconstruction and
comparison JSON per event and orientation plus `protein_comparison.csv`. To use a
full indexed T1 alignment instead, pass `--bam PATH_OR_URL` (and `--source URL`
for a local copy). Gene-pair labels do not assert a coding fusion.

The long-read and three-fusion reads come from osteosarc's openvax-v1 bundle
(Sid test reads, via `osteosarc`). The other fixture tools live with the
tests: `tests/data/fusions/build_osteosarc.py`, `audit_three_fusions.py`, and
`validation-events.json` with its generator `build_validation_events.py`.

Sources: [SAM](https://samtools.github.io/hts-specs/SAMv1.pdf) and
[SAM tags](https://samtools.github.io/hts-specs/SAMtags.pdf),
[Dorado](https://software-docs.nanoporetech.com/dorado/latest/basecaller/sam_spec/),
[CCS](https://ccs.how/faq/reads-bam.html), [Iso-Seq](https://isoseq.how/isoseq-tags.html),
[minimap2](https://github.com/lh3/minimap2/blob/master/minimap2.1),
[pbmm2](https://github.com/PacificBiosciences/pbmm2),
[fusion reconstruction assessment](https://pmc.ncbi.nlm.nih.gov/articles/PMC6802306/),
[NCBI translation tables](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi),
[Kozak 1986](https://pubmed.ncbi.nlm.nih.gov/3943125/).

## Dense inputs: discovery and complete-input support

`--dense-support` (Python: `dense_support=True`) scans the entire original
alignment file, including records outside the nominated regions. A bounded
discovery pass reconstructs candidate paths; a second pass then counts support
for those paths from every original eligible segment.

```bash
isovar sv-rna --input event.json --bam original-regional.bam --output dense.json \
    --dense-support
```

Start with this command; grouping is automatic. `--max-records` limits the
candidate search. For a dense input with many distinct alleles or placements,
`--max-evidence-groups N` additionally keeps the highest-priority N exact groups
for discovery. Both limits are optional and independent; the entire original
input is still scanned for support of retained paths. `--scratch-dir` chooses
where temporary files are stored; set it when another disk has more space.

The temporary SQLite spool and discovery BAM require scratch space proportional
to the whole input, and are removed on success or failure. Without
`--scratch-dir`, the system temporary directory is used. Only the bounded
discovery records and retained candidate witnesses are held in memory;
witness-heavy results and their JSON can still be large. Use an original
regional BAM to avoid unnecessarily scanning a whole-genome alignment file.

### Which records discovery uses

Discovery groups actual records by segment on disk. Placed event junctions get
first priority, followed by breakpoint and exon-anchored clips, and representative bundles are
reserved for distinct full-sequence/placement groups. A late event need not
fall within the first `--max-records` records.

When dense assembly fills `--max-paths`, Isovar checks up to that many
deferred splice junctions using only observations spanning each junction.
It can replace a secondary regional assembly with a naturally ended path for
an unrepresented junction. It keeps the first assembly of each seed, all
event-linked paths, annotated translations, exploratory ORFs and paths short
enough to be spanned by an original read. The report retains `path_limit`
and adds `regional_alternatives_limited` when a replacement occurs.
Complete-input support is recounted for the retained set. A regional splice
alone provides no evidence of somatic causation.

Grouping is automatic. Different names, qualities and cell/UMI labels do not
consume another group, but even a single sequence difference, another placement
or partial coverage remains distinct. Each group contributes original
representatives before the remaining record budget is spent on copies.
`discovery` reports eligible, budgeted, selected and omitted group and raw-record
counts, with separate `group_limit_reached` and `record_limit_reached` flags.
`discovery_group_limit` in `limitations` means some groups were not searched;
it is not evidence that their RNA is absent. This is a computation budget, not
molecular deduplication or a probability assigned to any candidate.

Within the budget, every original still votes: equalizing common and rare
groups would distort allele proportions. Instead, a bounded cache shares
coordinate calculations across reads with the same alignment structure, while
retaining each read's sequence, qualities and identity. Grouping changes which
records may be selected under a tight cap; discovery votes remain explicitly
bounded and the policy is recorded. Complete-input support still uses all
originals.

Supplementary and alternative records of a selected segment stay together; an
SA tag alone still supplies no observed partner
([SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf)).

### Complete-input support

After bounded reconstruction, a separate pass visits all original eligible
segments to count support for the fixed candidate paths:

- `junctions[].direct_support` counts the complete input's observed junctions,
  retaining alternative junction-base sequences. A shared junction does not
  establish the complete candidate sequence.
- `paths[].event_junction_window_support` counts exact original observations
  covering the nominated join with 12 bases on each side. Its `specificity`
  records whether this short sequence distinguishes retained alternatives.
  `paths[].event_local_support` extends both flanks through 12, 24, 48, 96,
  then at most 150 bases until the window sequence differs from every other
  retained event path. Its witness must match the whole interval and compatible
  placements in one original observation. `shared_or_unresolved` means no
  distinguishing window was available under that bound;
  `no_competing_retained_path` means there was no alternative to test.
  `unique_among_retained_paths` is limited to the paths discovery retained;
  it does not prove a complete isoform. Exact matching can miss noisy long
  reads, and a one-read sequence difference can be a sequencing error. The
  window, witnesses, original IDs, and matching policy appear
  in the JSON. These fields are present for dense-support event paths.
- `paths[].full_interval_support` requires one exact, placement-compatible
  observation spanning the **entire path and its junction**. The exploratory
  ORFs' `full_interval_support` uses the same rule for each ORF interval.
  Partial context reads do not become complete witnesses. This strict count
  describes single-read phase, not whether the path or partial ORF can be
  assembled and supported by overlapping reads.
- Original SAM records, query intervals, missing QUAL, cell/UMI evidence and
  producer-aware signal ancestry remain available. Visible conflicting mate
  labels remain unresolved, including mates outside the discovery regions.
- `sequence_evidence.voting_support` and seed counts remain discovery counts.
  `voting_observations` identifies the retained voters; their labels and ancestry
  consult the complete input, including distant visible mates and parents.
  ORF start/inclusion assessments and competing annotated splices also remain
  scoped to discovery records; their scope is recorded explicitly.
- `support_acquisition` describes the complete-input pass and its exclusions
  and segment-build notes. `discovery` reports selected and omitted regional
  records, distinct groups, and groups represented by the selected originals.
  `groups_complete` means every group has a representative; it does not mean
  exhaustive hypothesis search.
  `discovery_record_limit`, query/path/extension limits and any
  `support_segment_grouping_limit` remain explicit. ORF exports retain both
  discovery and support-pass metadata.

Complete support for a returned candidate does not make hypothesis discovery
exhaustive. A `no_candidate_paths` result with discovery limits remains
unassessed evidence, not absence of an event or expression. Counts remain
input-scoped segments, fragments and labels, not independent molecules.

Support-pass completion refers to the supplied alignment file. It cannot recover
original reads omitted during upstream acquisition, filtering or processing.

### COLO829 stress test with 547,228 original alignments

Use Isovar 2.10.1 to reproduce the historical candidate and witness digests
below. Starting in 2.11.0, dense assembly can redistribute slots when the
path cap is reached. See [which records discovery uses](#which-records-discovery-uses).

For [#568](https://github.com/openvax/isovar/issues/568), we nominated SV3 at
CNIH3 and deliberately included 7 Mb of background. All six runs found 418,584
eligible evidence groups. Each support pass examined all 547,228 records.
The [six-row measurement table](sv-groups-568.tsv) includes counts of omitted
groups and records, the full SHA-256 digests of the sorted candidate sequences
and full-interval witnesses, and each search limitation.

| Record limit | Group limit | Groups retained | Records retained | Paths | Paths with full witnesses | Seconds | Peak RSS (MiB) | Scratch (MiB) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50,000 | none | 42,106 | 50,000 | 98 | 14 | 99.92 | 467.1 | 195.7 |
| 100,000 | none | 82,712 | 100,000 | 100 | 1 | 122.36 | 628.0 | 206.6 |
| 250,000 | none | 195,189 | 250,000 | 100 | 0 | 172.18 | 1,096.0 | 237.5 |
| 50,000 | 5,000 | 5,000 | 7,445 | 22 | 4 | 84.76 | 317.8 | 186.3 |
| 100,000 | 5,000 | 5,000 | 7,445 | 22 | 4 | 91.58 | 381.1 | 186.3 |
| 250,000 | 5,000 | 5,000 | 7,445 | 22 | 4 | 88.48 | 312.0 | 186.3 |

The 5,000-group limit bound discovery first in all three runs and both digests
were identical. Without it each record budget bound discovery and produced a
different sequence digest. At 100k and 250k, additional groups competed for
the same 100 path slots and both runs hit the extension segment limit. At
250k the query limit also bound. Larger record budgets can therefore displace
previously witnessed candidates. Full-interval support counts only reads that
span a retained path. Zero such witnesses at 250k leaves support for omitted
paths unknown and says nothing about absence of the SV3 junction.

#### Reproduction

Use the [SRR8615617 full STAR CRAM](colo829-expanded-sv-audit-587.md) from
COLO829 tumor RNA, aligned with STAR 2.7.10b (`--chimOutType WithinBAM HardClip`),
MAPQ ≥30 and `markdup -r`. Extract every alignment overlapping the following
one-based interval using samtools 1.21 and the GRCh38 Ensembl 115 FASTA.
The script uses the bundled Ensembl 87 CNIH3 transcripts for the nomination.
Run each setting in a fresh process from the checkout. These measurements
used the 2.9.1 dense engine on macOS arm64, Python 3.12.6 and pysam 0.24.1.
RSS is the process high-water mark and scratch is sampled every half second.

```bash
samtools view --no-PG -T "$ref" -b -o dense.bam "$cram" chr1:221000001-228000000
samtools index dense.bam
for n in 50000 100000 250000
do
    python -m examples.benchmark_sv_groups dense.bam --records "$n"
    python -m examples.benchmark_sv_groups dense.bam --records "$n" --groups 5000
done
```

| Input | SHA-256 |
|---|---|
| STAR CRAM | `2e08e7a16726e9d8bc322dfe7bbb5d67c38db83b2b1db70d5f8df8674459b682` |
| GRCh38 FASTA (.gz) | `51fab4e54e7a0bb1120e649f89d482137a902c7251baccfad092d111b4f8da24` |
| dense.bam | `5682898c48a9d4b27e84fd0c6b6d5b3f3adb6e88cc739965ef4a844afc33f19c` |
| ensembl87_cnih3_models.json.gz | `0c72b579f7f6ce331c6b354b4b14d06f1c1cbc869c5d23f08c1e211726ff9b5a` |

## Unified structural-variant reconstruction in `run_isovar` and CLI

As of Isovar 2.21.0 (2026-12-21), `run_isovar()`, `isovar run` and
`isovar protein-sequences` can use both local alleles and oriented junctions
for the same indel. The original input allele stays on the result. Isovar
keeps each nomination separate, including two VCF records for the same edit.

For example, a padded 500 bp deletion at POS 100 and a precise `<DEL>`
with POS 100 and END 600 both join retained bases 100 and 601. Isovar tries
local translation first if it has the deleted sequence. A symbolic deletion
requires a complete reference lookup for bases 101 through 600. A confidence
interval with nonzero offsets or an imprecise call prevents this local step.
When local translation succeeds, Isovar keeps its support counts and stops.
Otherwise the junction search can recover split alignments and spliced RNA.
For a deletion nomination, a forward join witnessed only by CIGAR `N`
remains splice-ambiguous even when it matches the breakpoint exactly and
the splice sites are absent from the annotation. The junction audit keeps
the observed skip. A CIGAR `D` or a split alignment at the same join is
evaluated separately from this splice-only case.

Pure literal insertions and deletions of at least 50 bases with a retained
left anchor qualify for this fallback. Shorter literals use local assembly.
Deletions longer than 1,000 bases use bounded breakpoint windows directly.
The cutoffs select work to attempt. All junctions still require RNA evidence
and the existing search limits apply. A stopped search reports `unassessed`.

For deletions, technical libraries in a single tumor sample can share a
junction search. Isovar streams indexed windows from each library under
one event budget. A segment overlapping both windows counts once. Matching
read names and read groups in distinct libraries remain separate. Other
junction searches still require one alignment input per run.

Strict audit validation (`isovar sv-source` / `read_sv_source()`) retains its
exact pinned `resolved_adjacency` / `unresolved` / `invalid` provenance rules
([#575](https://github.com/openvax/isovar/issues/575)). Inside unified
reconstruction (`run_sv_variants()` / `resolve_sv_adjacencies()`), Isovar
resolves a broader set of caller representations without fabricating unobserved
DNA coordinates or sequence:

| SV class / VCF representation | Callers | Reconstruction path |
| --- | --- | --- |
| `<DEL>` | Manta, Delly, Sniffles2, Severus | Local assembly for exact bounded alleles with reference sequence, then oriented junctions if needed |
| `<DUP>`, `<DUP:TANDEM>`, `<INV>`, paired `BND` (`T[2:2001[`) | Manta, Delly, Sniffles2, PBSV, GRIDSS, Severus | Oriented breakend junctions via `reconstruct_sv_rna()` |
| Sequence-resolved literal indels (`REF=A`, `ALT=ACGT...`) | Sniffles2, PBSV, Manta, Mutect2 | Local assembly for bounded alleles, with junction fallback for eligible indels |
| Symbolic `<INS>` with `INFO/INSSEQ` or `INFO/SVINSSEQ` (`alt_assembly`) | Manta, Sniffles2, PBSV, CuteSV, DRAGEN | Literal insertion reconstruction (including screened soft-clip rescue), with SV-RNA insertion-site fallback for intronic/long events |
| Sequence-unresolved `<INS>` / `<INS:ME:*>` (no `INSSEQ`/`SVINSSEQ`) | Manta, Sniffles2, SURVIVOR, MELT | RNA-driven insertion-site discovery via CIGAR `I` spans, breakpoint soft clips, and retained introns (`unresolved_insertion_sequence_rna_discovery`) |
| Symbolic `<TRA>` / `<BND>` with `CHR2` + `POS2`/`END` | Delly (`CT`), Sniffles2/LUMPY (`STRANDS`), CuteSV | Oriented junction from `CT` (`3to5`/`5to3`/`3to3`/`5to5`) or `STRANDS` (`+-`/`-+`/`++`/`--`); evaluates all 4 kept-side orientations when unoriented (`unoriented_breakend_all_orientations_evaluated`) |
| Single breakends (`T.`, `.T`, `ACGT.`, `.ACGT`) | GRIDSS, Severus, SvABA | Single-ended `reconstruct_sv_rna()` recovering breakpoint soft clips, chimeric `SA:` split-read partners discovered from RNA, and retained introns (`single_breakend_partner_unplaced`) |
| `<CN0>`, `<CN1>`, `<CN3>`+, untyped `<CNV>` (`END > POS`) | GATK gCNV, DRAGEN CNV, CNVkit, Control-FREEC | Deletion junction for `<CN0>`/`<CN1>`, tandem-duplication hypothesis for `<CN3>`+, both hypotheses for untyped `<CNV>`; copy-neutral `<CN2>` is skipped with a warning |

Under the default `ReadCollector()` (`soft_clips="auto"`, `trim_adapters=True`,
`trim_poly_a=True`), `reconstruct_sv_rna()` and `run_sv_variants()` trim
technical tails and short overhangs before accepting a soft clip at an exact
breakpoint. A poly(A/T) overhang alone cannot supply a novel insertion or
protein. A reciprocal alignment can still place those bases. Inspect each
view’s `read_path_notes` for `poly_a_or_t_clip_screened` and
`terminal_soft_clip_screened`. These count screening decisions within that view.
The same alignment can occur in multiple views. Explicit `soft_clips="raw"`
admits terminal clips without consensus/length/low-Q gating (still applying
`trim_adapters` and `trim_poly_a` unless disabled). `soft_clips="none"`
excludes all soft clips. For a processed read,
[check the genomic end for internal priming](read-end-inference.md#check-for-internal-priming-after-tail-removal)
even when no clip remains.

### Unmapped junction reads and reading frames

For paired breakpoints, Isovar screens unmapped mates near the junction.
Set `sv_options={"rescue_unmapped_tail": True}` to also scan unplaced reads.
Both scans count toward the event scan budget. Exact, fully spanning reads
that pass the wild-type competition check can supply a path even when there
is no mapped split read. The path must pass the same adjacency classification
and annotated coding-anchor rules as a mapped path. Approximate hits alone
cannot establish a translated frame. No missing RNA bases are supplied by a
transcript. The integrated result keeps these paths in each view's
`rescued_paths`, separate from mapped observations. A budget stop returns an
unassessed event without partial protein calls.

The protein limit reserves one representative per supported annotated frame.
Frames use the oriented adjacency and the coding phase at the departure.
Multiple transcript IDs in the same frame do not consume extra reserved slots.
The top protein remains first, even when it is exploratory. The full list can
exceed the requested limit when several frames are supported.

### Remaining SV limitations and upstream work

- **Multi-breakpoint chromothripsis / chained rearrangements:** each SV record
  is currently evaluated independently; chained multi-junction transcripts that
  skip an intervening short segment require either paired breakends or shared
  `SA:` RNA paths spanning the combined locus.
- **Dispersed (non-tandem) copy-number gains:** `<CN3>`+ and untyped `<CNV>`
  evaluate a tandem-duplication junction hypothesis; a dispersed insertion into
  a distant chromosome will not match that junction and therefore produces no
  spurious chimeric protein unless called as a breakend or insertion.
- **Opaque `<BND>` records without mate or local side:** a bare `<BND>` with no
  `CHR2`/`POS2`/`END` and no single-breakend ALT (`T.`/`.T`) has neither an
  adjacency nor a retained side and is skipped with a warning.
- **Upstream `varcode` orientation and `INS` classification:** decoding `CT`
  and `STRANDS` directly in `StructuralVariant.junctions` and classifying
  coding effects on sequence-resolved `INS` (`alt_assembly`) are tracked
  upstream in [openvax/varcode#879](https://github.com/openvax/varcode/issues/879).

## RNA-resolved coding status on structural variants

`IsovarResult` exposes first-class RNA-resolved coding properties across the
standard `isovar run` table and `RNACandidateSet` exports (replacing the
retired `--sv-review` flag):

- `result.rna_resolved_coding_candidates` (`isovar.rna_resolved_sv_coding_candidates(result)`)
  returns a tuple of qualifying `RNACandidate` paths.
- `result.has_rna_resolved_protein_change` (table column
  `has_rna_resolved_protein_change`) is `True` when at least one path qualifies.
- `result.rna_resolved_coding_status` (table column `sv_rna_coding_status` on
  SV rows) reports `"rna_confirmed_protein_change"`,
  `"no_confirmed_coding_change"`, `"unassessed"` (on a budget stop), or `None`
  for non-SV and literal-assembled variants.
- `RNACandidateSet` exports mark each SV candidate with
  `origin["rna_resolved_coding_change"]` (`True` or `False`).

Because `isovar run` keeps one schema for small variants and structural
variants, `--library-cpm` and `--output-rna-candidates` work uniformly across
all variant classes. For candidate-level multi-path tables and replayable JSON,
use `isovar rna-candidates` or `isovar run --output-rna-candidates`.

A path qualifies only under a strict direct-evidence bar: an annotated CDS
reading frame (`exact_collinear_CDS_anchor` with complete 5' start), a stop
codon, one fully placed direct adjacency join (`ADJACENCY_JOIN_RELATIONS`,
without unplaced inserted bases; regional retained-intron and exploratory-ORF
paths never qualify), direct read and fragment counts meeting the run's minima
(at least one of each), and a Varcode `MutantTranscript` comparison confirming
`modifies_protein_sequence is True` against every anchor transcript. Breakpoint
transcripts are gathered symmetrically across both breakends so reciprocal
breakend mates receive identical RNA-resolved coding status regardless of
single-breakend DNA effect asymmetry. The DNA prediction, event filters, and
protein ranking remain unchanged. RNA alone cannot demonstrate translation or
SV causation.

## Assemble RNA across a complex interval

A complex SV (CPX) may report a span without specifying which ends join.
Use `isovar cpx-rna` with an indexed RNA alignment and a VCF. The command
selects complex records and writes a TSV by default.

```bash
isovar cpx-rna --vcf calls.vcf --genome GRCh38 --bam tumor.bam -o paths.tsv
```

### Follow observed exon boundaries

Isovar 2.25.2, 2026-12-21

In Python, pass an open alignment or a technical library pool and a
genome-bound Varcode call to `isovar.reconstruct_cpx_rna(bam, variant)`.
The same function accepts literal edits and structural calls. Varcode
15.10 supplies ordered retained exon boundaries and oriented junctions.
Isovar searches up to 1,000 bases at each retained edge, merging overlapping
queries across transcript models. The window size does not limit allele length.

Direct reads and paths extended by exact placed overlaps use the nearest
supported anchor on each side. A read can skip the nearest exon, include
a cryptic exon or reach a different partner by a split alignment. A mate
location or supplementary alignment tag prompts a bounded lookup. Only
observations supply bases and placements. `anchors` records the exon
numbers for each nomination. `unplaced_intervals` keeps bases without
a genomic placement explicit.

`blocks` gives zero-based half-open query and genomic intervals with strand.
The VCF start and end remain one-based. `spanning_fragments` counts distinct
read-group and query-name pairs within a library with the entire reported
sequence and placement on one segment. A path assembled across overlaps
can have zero. Inspect `spanning_fragment_ids` and `assembly_fragment_ids`
separately. A fragment can participate in both.
The same fragment may support several transcript models or placements.
Ordinary exon joins can connect the flanks. Event linkage stays unresolved
even if an observed RNA interval has an annotated reading frame.

When a call specifies oriented breakpoints, Isovar gives the first path
slots to reads with an observed junction near both ends. Other direct
paths and overlap extensions share the remaining slots. An interval-only
complex call supplies no expected join, so all direct paths have equal
priority.

A result can have `status=flanks_connected` and `search_status=unassessed`.
This means that reads connect the flanks but the search stopped early.
Isovar checks whether all local read groups fit before building per-base
observations. A projected `query_base_limit` or `read_group_limit` can
trigger a smaller search for direct joins. The budget reports actual
work, so the charged total can be below the limit.

If a mate or supplementary lookup is deferred or interrupted, Isovar
withholds the whole affected fragment. The acquisition report counts
these fragments in `unassessed_link_fragments`. An incomplete regional
scan cannot supply paths. When only direct joins were assessed, counts
cover those observations alone. A request for optional match intervals
then returns `path_matches_unassessed` in `limitations`.

Check `limitations` for truncated searches. A sample without eligible reads,
a region without coverage and a search without a spanning path have separate
statuses. None establishes absence of expression.

### Compare complex paths with ordinary transcripts

Isovar 2.12.1, 2026-12-19

The Python result and the TSV keep one row per path. `transcript_ids`
lists the models whose flanking exons anchored reconstruction. Isovar
separately compares the observed interval with **every same-strand model**
returned by [Varcode](https://github.com/openvax/varcode) at the locus.
Several models may agree over this interval and differ elsewhere.

Isovar maps both observed ends to the model's
[spliced cDNA](https://rest.ensembl.org/documentation/info/sequence_id)
using [PyEnsembl](https://github.com/openvax/pyensembl). For a sequence
match, it also checks that every base has a placement and both ends of
every contiguous block project to the expected cDNA offsets in strand
order. The comparison never adds bases to the observed path.

| Path field | What the listed transcripts explain |
| --- | --- |
| `reference_match_ids` | The bases and all placements agree. |
| `sequence_only_match_ids` | The bases agree, but some placements differ or are missing. |
| `sequence_difference_ids` | The anchored cDNA interval differs in length or bases. |
| `unassessed_reference_ids` | An endpoint is unavailable, sequence is missing, inconsistent or ambiguous, or comparison ran out of time. |

`reference_status` reports `exact_match` if any model agrees on both bases
and placements, then `sequence_only_match` if only the bases agree. With
neither kind of match, `no_sequence_match` requires a difference from every
model. Otherwise the status is `unassessed`. A status row with no RNA path
also has an unassessed comparison.

A match can explain the local RNA by ordinary splicing. A difference may
reflect sequencing error, an alternative alignment or another allele.
Neither outcome establishes a link to the DNA event. Compare
`spanning_fragments` separately and count each path's support only once,
even if multiple transcripts match.

For an installed Ensembl release, Isovar streams the transcript FASTA files
when the first path needs comparison. It keeps only the requested records
and uses the annotation's transcript version when available. The CLI batches
requests in input order. The last two completed selections can be
reused if the files are unchanged, up to 2,048 IDs and eight million bases
per selection. A new selection requires another sequential scan. This
[reduces first-use memory](https://github.com/openvax/isovar/issues/875)
without creating an index. Missing cDNA stays unassessed. If the shared
deadline expires, `reference_comparison_timeout` preserves completed RNA
paths and marks unfinished models unassessed.

The [public STAR control](https://github.com/openvax/isovar/tree/master/tests/data/real_rna)
uses an intronic test interval in ZNF141 with Ensembl release 87. Five
fragments span the same 36 bases, which match four annotated transcripts.
A fifth model lacks one endpoint. This test nominates a location only and
makes no claim of a complex variant in the sample.

The `--proteins` table includes `normal_transcript_ids`, `novel_ninemers`
and `ambiguous_ninemers`. These labels apply only to the assessed panel.
Use [product comparison](sv-rna-audit.md#compare-observed-paths-with-predictions)
to include patient haplotypes and alternative isoforms.

### Partial translations of differing CPX paths

Isovar 2.13.0, 2026-12-19

`isovar cpx-rna --proteins` writes one row per candidate transcript and
retains a status row for each path without a candidate. The default table
keeps one row per path. In Python, read `protein_candidates` and
`protein_status` on each path. Count `spanning_fragments` once per path,
even when several models or frames explain it.

An ordinary cDNA sequence match takes precedence. A differing path needs
two distinct fragments spanning the entire interval and a model contributing
both flanks. Its first placed block must match the spliced record exactly
and contain a complete coding triplet. Isovar uses the annotated start,
stop and [genetic code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)
to set the frame, then decodes complete observed codons to the first stop
or the end of coverage. The reference uses the same outer endpoints.
`coding_start` and `coding_end` are zero-based, half-open offsets on the
observed RNA and exclude the stop. A frame can remain unresolved for one
transcript while another yields a candidate. Identical translations are
listed separately in `unchanged_protein_ids`.

These partial sequences are hypotheses. They do not establish protein
expression, the DNA rearrangement, or the novelty of a peptide.

## Which splices were seen with the nominated join?

Isovar 2.17.2, 2026-12-20

Isovar reports `path_support` on unannotated `breakpoint_junction`,
`event_compatible_junction` and `splice_ambiguous_event_junction` entries.
An exact match describes the observed RNA. Ordinary splicing can produce
a splice-ambiguous join, so even a positive count leaves its link to the
DNA event unresolved. Direct counts describe the join, including alternate
placements at a breakpoint. Several RNA paths can share the same fragments.

Each `path_support.windows` entry tests a specific RNA interval.

| Window | Required evidence in one observation |
| --- | --- |
| `junction` | The local join and its flanks, including any intervening bases |
| `upstream` | The join through the nearest preceding annotated splice |
| `downstream` | The join through the nearest following annotated splice |
| `both` | Both of those splices and the intervening join |

Each interval adds `min_anchor_bases` placed bases at its outer edges (18 by
default). Sequence and placement must match across the whole interval.
An annotated splice must be an observed skip or split alignment.
A deletion alone cannot establish splicing. The same original read end can
have several records under the [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf).
Only an eligible observation assembled from actual records qualifies.
An SA tag, opposite mates or an overlap chain cannot fill a missing span.

The count uses distinct read-group and query-name pairs within a library.
Each nonzero count includes a reproducible example observation ID. Counts
can overlap across windows and paths. The scope distinguishes built
direct observations in bounded discovery from a dense recount of eligible
direct observations. A zero means no exact witness within that scope. A
short or unplaced flank or ambiguous sequence gives an unassessed reason.
A window requiring a splice absent from the path is omitted.

In the Sid T1 PacBio TPST1–CRCP fixture, 20 fragments cross the breakpoint
and 18 match the local sequence and placement. The three retained paths
have 2, 15 and 2 exact witnesses through their next splice. These counts
do not resolve the entire transcript, establish somatic causation or show
translation. RNA surrounding a CPX span with no nominated adjacency still
has unresolved event linkage.

Use `isovar.sv_path_rows(result)` for a compact table of retained RNA paths,
junctions and annotated translations. The [cohort workflow](cohort-reports.md)
writes these rows directly.

## Compare an observed junction across libraries

Isovar 2.26.0, 2026-12-21

Use `assess_sv_rna_junction` when a first library supplies a retained RNA
path and a second aligner may place the same bases differently. Select the
path by ID and the junction by its zero-based index. Use a fresh budget and
one indexed BAM or CRAM on the same assembly per comparison.

```python
import pandas as pd
from isovar import SVSearchBudget, assess_sv_rna_junction

check = assess_sv_rna_junction(
    result, target_bam, references, source="SMAFI23EHXSO",
    path_id=path["path_id"], junction_index=0,
    budget=SVSearchBudget(flank=10_000),
    junction_flank=150, anchor_bases=100,
)
print(check["sequence_fragments"], check["exact_placement_fragments"])
if check["witnesses"]:
    pd.DataFrame(check["witnesses"]).to_csv("witnesses.tsv", sep="\t", index=False)
```

Isovar scans the union of the DNA breakpoint windows. For paths from
`reconstruct_cpx_rna`, it centers the windows on the two observed RNA
boundaries flanking the selected junction. A single
eligible alignment must contain the complete query window in either
orientation. Only exact sequence hits incur the placement construction
budget. Every fetched record counts against the scan limit, including
repeated fetches across disjoint regions. The read group limit also caps
the number of witness rows. An exhausted budget raises `SVBudgetExceeded`.
A failed assessment cannot be read as zero support.

Each count uses distinct read group and query name pairs in the comparison
library. Alternative alignments can produce multiple witness rows. Both
anchors must agree on the same occurrence. An exact placement also
requires all central positions, including unplaced bases, to agree.
`window_skips` lists reference intervals of intron-sized CIGAR skips
between aligned query bases in the match. A deletion with identical
coordinates can agree on positions without showing a splice.

`annotated_skip_fragments` counts matches with an annotated skip inside
the window. `regional_annotated_splice_fragments` includes any such splice
anywhere on eligible alignments fetched in the region. It can include
distant exons. `exon_linked_fragments` requires an overlapping aligned
block on the matching record. These counts can overlap. They are
unavailable without reference models. No frame is transferred.
An unaligned read or a remote mate outside the search is unevaluated.

### Check a soft-clipped sequence against a known junction

Use an independently observed path. Choose a zero-based, half-open
`query_interval` on that path to include unequal flanks. Each flank must
include at least `anchor_bases` bases. The outer anchors must be placed on
the path. Under the default `soft_clips="auto"`, clips passing terminal
screening are checked; pass `soft_clips="raw"` to admit clips without low-Q
gating (and `trim_adapters=False, trim_poly_a=False` for untouched clips) or
`soft_clips="none"` to exclude clips.

```python
from isovar import ReadCollector, SVSearchBudget, assess_sv_rna_junction

# The central skip on the 55-base adaptive COLO829 SV3 path.
check = assess_sv_rna_junction(
    kinnex_result, star_cram, references, source="SRR8615617-STAR",
    path_id=path["path_id"], junction_index=1, query_interval=(0, 55),
    anchor_bases=18, min_base_quality=20, budget=SVSearchBudget(flank=1000),
    read_collector=ReadCollector(soft_clips="raw"),
)
print(check["compatible_clip_fragments"], check["exact_placement_fragments"])
```

| Count | Required evidence |
| --- | --- |
| `clipped_fragments` | An exact match on one eligible segment with at least one soft-clipped base |
| `quality_clipped_fragments` | The same match with recorded quality of at least Q20 by default at every base |
| `compatible_clip_fragments` | The quality-checked match survives terminal screening, agrees with at least one entire outer anchor and passes the competition checks below |

Screening checks for adapters, low-quality ends and low-complexity tails.
Configured trimming applies even to the raw match count. Multiple eligible
occurrences on one segment, a secondary alignment, MAPQ zero or an
[`NH` tag](https://samtools.github.io/hts-specs/SAMtags.pdf) above one
flag placement ambiguity. A match in either orientation of a supplied
transcript also excludes a clip. Without transcript models,
`reference_match_ids` and `compatible_clip_fragments` are unknown.

The check preserves `path_search_status` from discovery. It follows
neither mates nor supplementary alignment tags to other loci, so
`remote_placements_assessed` stays false. A compatible clip contributes
no exact placement. It cannot establish a reading frame.

In the [SV3 replay](https://github.com/openvax/isovar/issues/914), four
tumor Kinnex fragments placed the 55-base path. The full STAR CRAM took
4,684 local record scans. Three fragments matched the shorter interval
`[16, 43)` with two-base outer anchors, and two matched all 55 bases.
Only one passed Q20 for either interval. It retained an 18-base anchor
and had a minimum quality of Q32 across the 55 bases. No STAR record
placed both sides. Neither window occurred in the 14 supplied Ensembl 87
CNIH3 transcripts or the two lower-coverage Kinnex controls. The regional
realignment of the same Illumina reads has different placements. Keep
its counts separate.

### COLO829 SV3

The selected-site SRR8615617 Illumina reconstruction placed 19 bases
between two genomic blocks. With 150 bases on either side, four tumor
Kinnex reads match all 319 bases and both outer 100-base anchors. All four
use a 3,222-base reference skip from boundary 224595097 to 224598319 on
GRCh38 chr1, with nearby edits. None matches all placements or aligns
to a supplied Ensembl 87 CNIH3 exon. This evidence cannot establish
a CNIH3 protein, a causal DNA event or tumor specificity.

| Kinnex FLNC source | Scans at 10 kb | Exact sequences | Both anchors | Exact placements |
| --- | ---: | ---: | ---: | ---: |
| COLO829T SMAFI23EHXSO | 7,306 | 4 | 4 | 0 |
| COLO829BL SMAFIVHPE43Y | 11 | 0 | 0 | 0 |
| COLO829BLT50 SMAFIRL5GX2A | 313 | 0 | 0 | 0 |

The tumor scan examined 15,216,731 query bases and built placement
evidence for 16,749. A 1 kb flank found the same four reads. The controls
had much lower regional coverage. This targeted comparison requires a
previously observed sequence. For discovery from Kinnex reads alone,
see the next section. The targeted comparison is described in [Isovar #885](https://github.com/openvax/isovar/issues/885).

### Discover the SV3 sequence without the Illumina path

For an explicitly budgeted two-breakpoint search, Isovar tries
supported, unannotated splice-ambiguous junctions near both breakpoints
before more distant ambiguous splices. It uses the existing
`max_breakpoint_shift` on both sides and preserves support order within
each group. Direct event seeds still run first. Proximity changes search
order only. It supplies no evidence of a rearrangement.

In the COLO829T Kinnex FLNC replay (SMAFI23EHXSO), the four-read skip
previously ranked 43rd among 65 deferred ambiguous joins. The search used
CNIH3 Ensembl 87 models, GRCh38 chr1 boundaries 224595102 and 224598323,
`include_regional_candidates=False`, `ReadCollector(soft_clips="raw")`,
and `SVSearchBudget(flank=10000)`. The default limits of 100 paths, 200
extension segments and 5,000,000 query bases remained in effect. Only after
discovery did we compare each path to the 319-base Illumina window.

| Isovar | Flank | Record scans | Query bases built | Matching paths |
| --- | ---: | ---: | ---: | ---: |
| 2.17.0 | 10 kb | 25,692 | 4,999,550 | Unassessed |
| 2.17.0, diagnostic 9 million base limit | 10 kb | 25,692 | 6,135,856 | 22 |
| 2.17.1 | 10 kb | 25,692 | 4,175,357 | 22 |
| 2.17.0 | 1 kb | 6,099 | 3,928,157 | 2 |
| 2.17.1 | 1 kb | 6,099 | 2,414,262 | 2 |

The 10 kb replay retained all 100 paths from the diagnostic run, with the
same original observations, competing splice evidence and limits. The 22
matching paths share **four original reads**. All remain splice-ambiguous
and none has an annotated translation.

In 2.17.2 all 22 local junction windows report `unplaced_flank`. At least
one base in the required flanks lacks a placement, so the exact count
is unknown. The same limitation applies to 21 upstream windows. One path
lacks an upstream splice, and none of the 22 has a downstream splice.
The four sequence matches remain separate evidence.

The path and segment limits still leave alternatives unexplored.
An exhausted search remains unassessed.

In 2.17.1, budgeted extension can check a single untrimmed alignment
against the current path before building a per-base observation. The
search ranks and caps segments first. A mismatch leaves its slot unused
and another branch can reconsider the read. A read with a mismatch can
still directly support a retained junction. Building that evidence counts
against the same budget. The optimization reduces observation construction,
while the BAM scan count stays the same. See [Isovar #888](https://github.com/openvax/isovar/issues/888).

## Trace an RNA junction to an annotated splice on two reads

Isovar 2.18.0, 2026-12-20

A single read may cover the SV junction and stop before reaching the
nearest annotated splice. Look for two different fragments that overlap
between those joins. The junction rows from `sv_path_rows(result)` and
the cohort TSV give one example per side when available.

| Upstream column | Meaning |
| --- | --- |
| `upstream_overlap_bases` | Length of the exact overlap on this path |
| `upstream_splice_read` | Query name of the original read crossing the annotated splice |
| `upstream_junction_read` | Query name of the original read crossing the event junction |
| `upstream_splice_transcripts` | Supplied transcript IDs matching the splice anchor |

The corresponding `downstream_` columns describe the other side. A blank
means no example was reported. For precise identities, use the observation
keys in the path's `sequence_evidence["splice_overlaps"]` to look up
`result["observations"]`. Each link records the side, splice offset, event
interval, covered interval and shared interval in zero-based, half-open
RNA coordinates. The path row contains the sequence once.

Both anchor windows must fit on the path without overlapping. The splice
read must show a reference skip or split alignment. Its anchor must match
a supplied transcript in sequence, placement and orientation for
`min_anchor_bases` on both sides. The junction read must match the
observed join including any unplaced bases. To find placed outer anchors
around nearby insertions, this check extends the window until it has
`min_anchor_bases` consecutive placed bases on each side. Every base and
placement in the covered interval must agree with the path. The overlap
between joins must include at least `min_overlap` placed bases.

Isovar checks observations already built during discovery, including
when dense support is enabled. It keeps the two furthest extensions from
distinct fragments at each end. One fragment can exclude at most one
partner at the other end. This bounds the comparison to four pairs per
side without fetching more reads. Mates and alternative placements of one
fragment cannot supply both ends. An example supports an assembled
sequence hypothesis. It leaves single-read counts, phase, event linkage
and reading-frame decisions unchanged.

### COLO829 SV3 splice evidence

In the 10 kb tumor Kinnex replay, 21 of the 22 paths containing the
319-base Illumina sequence have an upstream two-fragment example.
All 21 use **the same junction read** and together use nine different
splice reads. The examples are alternatives. Their counts cannot be
added as independent support.

| GRCh38 chr1 skip boundaries | Paths | Exact overlap in bases |
| --- | ---: | ---: |
| 224566264 to 224583163 | 2 | 1,084 or 1,087 |
| 224583267 to 224588360 | 3 | 1,082 or 1,084 |
| 224587420 to 224588360 | 16 | 1,082 or 1,084 |

On path `5f2942ced710590cb69c78af`, the last 1,087 bases of Kinnex
read `95753954` match the first 1,087 bases of read `36836605` at
RNA offsets [1198, 2285). The first read crosses the annotated splice
at offset 227. The second contains the entire 319-base window including
`CTATAGTAGAACTTCTTTT`. Together they reconstruct the first 7,551
bases of this path. The [original records](https://github.com/openvax/isovar/tree/master/tests/data/colo829_whole_run)
retain the full query names and alternative junction sequences.

The splice matches Ensembl 87 CNIH3 transcripts ENST00000471578,
ENST00000481095, ENST00000489556 and ENST00000492470. None supplies a
CDS at that splice. The same splice occurs in the noncoding RefSeq
[NR_136294.2](https://www.ncbi.nlm.nih.gov/nuccore/NR_136294.2).
The five [CNIH3 coding RefSeq models](https://www.ncbi.nlm.nih.gov/gene/149111)
and [GENCODE v49](https://www.gencodegenes.org/human/release_49.html)
supply no overlapping coding exon for these paths. All four junction
reads lack a direct CNIH3 exon anchor in the supplied models. Neither
the 37- nor the 162-amino-acid exploratory ORF has an established frame.
An intact mature transcript and translation remain unresolved
in [Isovar #563](https://github.com/openvax/isovar/issues/563).
