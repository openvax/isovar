# Unified structural-variant RNA audit

`isovar sv-audit` runs the existing RNA reconstruction, assesses **every retained
path** against the original library, then reconciles local RNA evidence with
Varcode hypotheses, ordinary transcripts, and competing original alignments.
The same workflow accepts validated supplied-fusion inputs. Reports consume its
snapshots; they do not infer frames independently.

Dense views share an [original-template library index](rna-library-index.md)
automatically. Add `--library-cache rna-indexes` to retain verified indexes
across runs. Cache location does not change source separation or evidence budgets.

```sh
python -m isovar sv-audit --manifest manifest.json --output-dir results
python -m isovar sv-audit --manifest manifest.json --output-dir results --resume
```

The public Python functions are `assess_sv_rna_paths(result, bam, references)`,
`hypotheses_from_varcode(effects)`, `reconcile_sv_rna_hypotheses(assessment,
hypotheses)`, and `run_sv_rna_audit(manifest_path, output_dir)`. Assessment accepts
original FASTQ ends through `raw_reads=(read_group, query_name, mate, sequence)`;
these add sequence evidence, never genomic placements. Thresholds and budgets
are recorded in every result.

## Check RNA support for each proposed start

Isovar 2.24.0, 2026-12-21

Add `--initiation-tsv` to write `report.initiation.tsv`. A selected event
report uses the same suffix. On verified resume, the table uses the exact
matches in existing snapshots and requires no new read search.

```sh
isovar sv-audit --manifest manifest.json --output-dir results --resume --initiation-tsv
```

Each row identifies one source, view, path and start. The default sites are
retained exploratory ORFs and translations with an observed CDS start.
A partial frame whose start lies outside the assembly supplies no start site.
Check `candidate_limit_reached` and `limitations` before interpreting a short
list. An unassessed event and a path with no retained start have status rows.

| Field | Interpretation |
|---|---|
| `start`, `stop` | Zero-based offsets of the first base of each codon on the oriented path |
| `observed_end` | Exclusive end including the stop, or the end of the last complete codon |
| `start_position_1based` | First base on the genome when placed, including reverse-strand paths |
| `noderer` | Relative mammalian AUG reporter estimate from [ORFdata](https://github.com/openvax/orfdata) |
| `codon_fragments` | Distinct fragments covering the start triplet within an exact match of at least `min_path_match` bases |
| `context_11nt_fragments`, `context_203nt_fragments` | Fragments spanning positions −6 through +5 or 100 bases on each side of the triplet |
| `through_stop_fragments` | Fragments with one read end covering the entire ORF including its stop |
| `junction_fragments`, `start_to_junction_fragments` | Counts for each junction window alone and in a continuous match with the start, in `junction_indices` order |
| `crossed_junction_indices` | Junctions with coding bases on both sides before the stop |

Blank counts mean the required interval is unavailable. A zero means no
qualifying exact match. Counts describe sequence compatibility within the
source and can include reads with competing placements. Do not sum across
paths or starts. A 203-base match measures context coverage only.

In Python, inspect the fragment identities or supply additional candidates
without changing the reconstruction. Pass a path from
`assess_sv_rna_paths` and its own start and stop offsets. Use `None` when
the assembly ends before the stop.

```python
from isovar import rna_initiation_evidence

for site in rna_initiation_evidence(path):
    print(site["start"], site["codon"], site["through_stop_fragments"])

sites = [(first_start, first_stop), (second_start, None)]
evidence = list(rna_initiation_evidence(path, sites))
```

On the [COLO829 Kinnex SV3 subset](https://github.com/openvax/isovar/tree/v2.23.0/tests/data/colo829_whole_run),
four fragments carry both start windows. Four span the 37-amino-acid ORF
through its stop and three span the 162-amino-acid alternative. This
difference does not establish which start is used. Both remain conditional
on the RNA path and its orientation.

## Select translation initiation sites (TIS) across an observed path

Isovar 2.34.5, 2026-12-25

Use `--initiation-tsv ranked` to evaluate competing translation initiation
sites (TIS) with
[ORFdata](https://github.com/openvax/orfdata/blob/v0.81.0/docs/initiation-models.md)
on each retained path. With the flag alone the existing table of retained
starts is unchanged. Neither option changes the default protein calls.
Annotated coding starts (`annotation_anchor`), model-predicted TIS
(`leading_initiation`), and start-specific experimental evidence stay separate.

```sh
isovar sv-audit --manifest manifest.json --output-dir results --resume --initiation-tsv ranked
```

Rows stay in path order. `rank` and `tier` describe the **whole path**,
including upstream ORFs. Check `selection_status`, `access_uncertain`
and `leading_start` before interpreting rank 1. An unresolved choice can
still have a deterministic display order. `frame_start` is the preferred
start retaining an anchored reading frame. `canonical_output` is a
qualitative prediction that requires a paired baseline. The audit has
no paired baseline by default. `noderer_unavailable` explains blank scores.

The three junction fields answer different questions.

| Field | Question |
|---|---|
| `start_to_junction_fragments` | How many original fragments continuously match the start and each junction window? |
| `crossed_junction_indices` | Which junctions have translated bases on both sides? |
| `coding_window_indices` | Which entire audit windows lie in coding bases before the stop? |

For a different window, use zero-based, half-open offsets on **that path**.
The model evaluates all starts before selecting the subset. A zero-width
interval requires coding bases on both sides of the join. Incomplete
products can be candidates. Check `stop_complete` if a stop is required.

```python
from isovar import assess_rna_initiation

result = assess_rna_initiation(path)
if result.selection is not None:
    print(result.selection.leading_initiation)
    print(result.selection.frame_preserving)
    print(result.selection.canonical_output)
    window = tuple(path["junctions"][-1]["exact_sequence_support"]["interval"])
    for site in result.ranked_candidates(window):
        print(site.start_offset, site.codon, site.aa_length, site.stop_complete)
    for row in result.evidence(window):
        print(row["ranking"].rank, row["through_stop_fragments"])
else:
    print(result.status)
```

On the COLO829 SV3 fixtures, the provisional whole-path leads stop before
the event. Eleven candidates cover the default 24-base audit window.
Ten cover the entire 55-base SV3 sequence used in the
[SV3 regression](https://github.com/openvax/isovar/blob/v2.25.0/tests/test_rna_initiation_model.py).
The 37- and 162-amino-acid AUG products come first and second in either
subset. They share a model tier. Neither the ordering nor the shared
fragments establish endogenous translation.

### Compare a verified complete RNA with a normal product

Pass one oriented path at a time. `transcript` must contain exactly
the observed sequence. It can supply CDS boundaries, genetic code, a
frame anchor, and position-specific `StartEvidence` with assay provenance.
Set end completeness only with independent evidence. The optional
`extra_scorers` argument accepts ORFdata TIS site scorers. In
[ORFdata 0.81.0](https://github.com/openvax/orfdata/pull/276), TITER
(`orfdata.translation_initiation.titer_site_scorer`) defaults to reporting-only experimental
evidence (`affects_selection=False`): disagreements are recorded as
`experimental_model_conflict:...` in `leading_initiation.model_conflicts`
without overriding the baseline leading TIS. Pass `affects_selection=True`
when opting in to let TITER disagreements turn a provisional lead into
`unresolved_alternatives`. A read spanning the entire reconstructed segment does not establish a complete leader.

An upstream edit can change access to a retained TIS while leaving
its local sequence intact. For example, BRCA2 exon 2 skipping changes
the route to the c.323 AUG. The 203-base context scored by the optional
TITER model stays the same. Inspect `route_changed` and `score_deltas`
separately on the paired candidate. [ORFdata 0.76.1](https://github.com/openvax/orfdata/pull/266)
preserves ties between scores that differ only by numerical roundoff.

```python
from orfdata.translation_initiation import TranscriptInput
from varcode import transcript_product

normal = transcript_product(reference_transcript)
observed = TranscriptInput(path["sequence"], five_prime_complete=True,
                           three_prime_complete=True)
result = assess_rna_initiation(path, transcript=observed, reference=normal)
if result.comparison is not None:
    print(result.comparison.gained_candidates(aug_only=True))
    print(result.comparison.lost_candidates(aug_only=True))
    choices = result.selection
    offsets = [choices.leading_initiation.primary_offset,
               choices.frame_preserving.best_offset]
    starts = [s for s in offsets if s is not None]
    if starts:
        differences = result.compare_products(starts)
        print(differences.groups("protein"))
else:
    print(result.status)
```

Use the matching [Varcode](https://github.com/openvax/varcode) normal
isoform or phased haplotype from the same assembly. Additional DNA
`predictions` and `normals` can be passed to `compare_products`. Only
nominated starts are translated. An output change can coexist with an
unchanged canonical protein. Unverified ends, a partial baseline or
ambiguous origins leave the path assessment available without calling
unseen sequence a deletion. `max_bases` defaults to 100,000 per sequence.
An over-budget path returns `path_base_limit` without a model. An
over-budget reference returns `reference_base_limit` with the observed
path model. Neither sequence is truncated.

For literal alleles or adaptive exon-anchored assemblies, pass a path from
`reconstruct_variant_rna_paths` or `reconstruct_cpx_rna`. The former
uses the declared input library. The latter is restricted to observations
acquired by the event search. Check its search status and limitations.
To call `result.evidence()`, set a positive `max_path_matches` during
reconstruction to retain original match intervals. The limit covers the
entire run. Overflow discards those optional intervals and sets
`path_match_limit_reached` on every observed path. A timeout during collection on an adaptive path
sets `path_match_timeout`. Ordinary coverage and
ORF selection remain available. Retention is off by default. Reference
competitors cannot be substituted for observed assemblies.

## Compare observed paths with predictions

Isovar 2.23.0, 2026-12-21

Pass a saved structural assessment or a freshly reconstructed result to
the same function. For the [hypothetical VPS13B skip](https://github.com/openvax/varcode/blob/v15.10.0/docs/structural_variants.md#compare-transcript-products),
`bam` is the open indexed RNA alignment, `call` is record 7619 and `tx`
is transcript ENST00000357162 from the same release.

```python
from isovar import reconstruct_cpx_rna, reconcile_sv_rna_hypotheses
from varcode import transcript_product

rna = reconstruct_cpx_rna(bam, call, record_id="7619", min_anchor_bases=24)
report = reconcile_sv_rna_hypotheses(
    rna, products=[transcript_product(tx, skip_exons=[3])], normals=[tx]
)
comparison = report["product_comparison"]
```

`observed_paths` and `evidence` keep the original placements and witnesses.
Count a fragment once per path, even if several hypotheses match it.
`comparison["paths"]` retains tied product offsets, partial matches and
sequence matches with conflicting placements. Its zero-based half-open
intervals refer to the observed RNA or the indicated product. Only a
reading frame supported independently on the observed interval can
supply its partial translation. `comparison["predictions"]` contains
differences for modeled products, including sequence beyond that interval.

With synthetic exon 2 to 4 reads and a single reference transcript, the
join creates seven new spanning nine-mers despite no new individual
residues. Supplying a normal isoform with the same join removes that
novelty. This example does not establish that the sample expresses the skip.

Supply Varcode `ClassifiedOutcome` objects for paired baselines, or pass a
`GermlineContext` as `germline=` to model the normal transcripts on patient
haplotypes. Already materialized normal products are used as supplied.
`normal_products` records the panel and phase assumptions. Missing
sequence or sparse coverage can leave novelty uncertain. Matched-normal
RNA evidence remains separate. Absence of a normal RNA observation
cannot establish tumor specificity.

## Evidence and interpretation

Each path has separate junction witnesses, local branch support, exon/CDS links,
exact collinear annotated anchors, annotated-frame proteins, exploratory ORFs,
and full-interval sequence support. Exon alignments are stored once; path links
refer to `exon_alignment_id` in `assessment.exon_alignments`. Same-end exon clips and opposite mates are
separate links. Reference models retain strand and assembly. Original fragment
identity is `(read_group, query_name)` within a source; copied alignments do not
add fragments. This is not a claim of independent biological molecules.

An exon-linked read matching shared downstream reference sequence cannot
transfer its frame to an upstream event branch. Only the existing library's
annotated-frame or supplied-fusion validation produces annotated protein
candidates. Completeness requires an annotated 5′ start and a terminal stop;
otherwise the candidate remains partial. Exploratory ATGs retain separate
initiation and translation uncertainty. A read-overlap chain proves local
sequence tiling, not a mature full-length isoform. Its `chain_search` reports
`found`, `no_chain_within_read_limit`, or `search_limit`, with the evaluated
state count and explicit budgets.

Reconciliation uses original reads that exactly cover each junction or local
branch window. Exact query matches are **sequence compatibility**, without a
new base-quality or mapping-quality confidence model. Core placement support,
MAPQ, flags, clip qualities and original provenance remain available separately.
Absence of an exact match can reflect errors, incomplete coverage or an
unexamined placement and does not prove absence.

| Evidence state | Meaning |
|---|---|
| `supported` | The observed local window matches and distinguishes the hypothesis from at least one informative alternative. |
| `contradicted_by_informative_evidence` | The hypothesis has both unique collinear exact flanks, but its intervening sequence differs from an observed window. |
| `mixed_support_and_contradiction` | Different observed windows support and conflict with the hypothesis; coexisting isoforms remain possible. |
| `indistinguishable_in_observed_RNA` | Observed sequence matches but does not discriminate among examined hypotheses. |
| `insufficient_RNA` | No informative original window establishes local compatibility or conflict. |
| `unassessed` | No materialized candidate sequence is available. |

All candidates survive reconciliation, including Varcode candidates without
cDNA. Predicted complete transcript loss keeps its empty cDNA and
`predicted_empty_transcript` state; local RNA cannot validate that absence. Local alignment alternatives carry original sequences, placements, MAPQ
and read identity; they do not imply a whole transcript or protein. A shared
window can match multiple transcripts. Reconciliation does not infer initiation,
observed translation, normal/tumor specificity, or somatic causation.

## Manifest and reproducibility

The schema is `isovar.sv_rna_audit_manifest.v1`. The committed
COLO829 manifest
is a full example. Its sections are:

- `files`: identifiers mapped to relative paths, SHA-256, and source descriptions.
- `sources`: source, sample, library, culture, role and provenance; either a BAM
  or an explicit `unavailable_reason`. Optional original FASTQ declares its
  name convention and read group. Different processed copies of one library
  remain identifiable and must never be summed as independent evidence.
- `events`: source-defined IDs, complete provenance and source IDs; oriented
  `views` or an explicit `unassessed_reason` for unresolved definitions.
- Each view names reference-model and optional hypothesis files, explicit
  donor/acceptor/regions inputs, and optional reconstruction budget overrides.
  `supplied_fusion` names an existing `isovar fusion-rna` input; sample, event,
  assembly and reference models must agree. Its validated evidence remains in
  the reconstruction result; additional BAM sequence support remains separate.
- `parameters`, `read_collection`, `assessment`: explicit common budgets and
  policies, using the existing library API arguments.

Every input file is verified before computation. The runner records installed
sequence-library versions, all isovar Python source digests, BAM-index digests,
and the exact manifest. Each immutable compressed event/source/view snapshot
has a receipt. Resume verifies the implementation, inputs, parameters and output
hash; changed runs require a new output directory. `--event-id` selects explicit
events and records that restriction in the report, which is written as
`report-events-<digest>.json` and `.tsv` so it never replaces the complete
`report.json` and `report.tsv`. Reports include unassessed and no-candidate
runs, not just positives.

The report fixtures are bounded extracts of original data. Their limits are
part of the evidence. They do not establish that unretained exons, alternative
placements, other libraries, or other cultures lack a candidate.

## Scientific references

The coordinate and alignment model follows the
[SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf) and
[VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf).
[Varcode](https://github.com/openvax/varcode) owns the VCF adjacency and
consequence semantics; the cohort preparation preserves original rows and
keeps unresolved definitions explicit. Competitive ordinary-transcript and
alternative-placement assessment follows the rationale in
[FusionInspector](https://pmc.ncbi.nlm.nih.gov/articles/PMC10261907/).
