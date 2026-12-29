# Technical-sequence evidence and RNA eligibility

Read ends can contain technical adapters or primers, and biological poly-A/T
tail candidates. These are distinct annotations: a soft clip, a high base quality
or an A-rich run does not establish technical origin. Isovar marks supplied
technical motifs and candidate tails over unchanged reads and can optionally
trim eligible terminal sequence or mark internal barriers in a derived view.

- Read-end annotation and profile-based trimming are opt-in. Variant
  reconstruction separately screens soft clips by default.
- Terminal trimming preserves aligned bases and CIGAR insertions. Explicit
  internal profiles can additionally withhold a spanning inference across an
  unresolved technical motif; the original bases and insertion hypothesis remain.
- The BAM records themselves are never modified.

## Quick start

Describe your library's adapters in a profile using the actual sequences from
the kit you used, or pass `--read-end-profile auto` for bounded held-out
inference against the built-in adapter catalogue:

```json
{
  "name": "explicit-library",
  "version": "1",
  "adapters": [
    {"name": "R2", "sequence": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", "mate": 2}
  ]
}
```

Use the common RNA policy flags on read-consuming commands, including
`isovar viral-rna` and `isovar isoforms reconstruct`. Commands that only load saved
results or quantify existing transcripts do not recollect reads. For example:

```sh
isovar run --vcf variants.vcf --bam rna.bam --output results.csv \
    --read-end-profile library.json --trim-adapters --trim-poly-a \
    --soft-clips raw
```

| Option | Effect |
|---|---|
| `--infer-read-ends` | Annotate candidate adapter and poly-A/T ends on `ReadSequenceView` |
| `--read-end-profile FILE.json \| auto` | Use this library's explicit adapters (and internal motifs), or `auto` for bounded held-out adapter inference from the alignment file; also turns on annotation |
| `--trim-adapters` / `--no-trim-adapters` | Trim known adapters from terminal soft clips (default on), plus configured kit/internal motifs when `--read-end-profile` is supplied |
| `--trim-poly-a` / `--no-trim-poly-a` | Trim poly-A/T tails from terminal soft clips (default on; preserves aligned bases) |

For variant reconstruction, keep the default `--soft-clips auto` (with
`--trim-adapters` and `--trim-poly-a` on) to use biological soft clips while
excluding technical tails, singleton junk, and short (<6 bp) terminal overhangs.
`--soft-clips raw` keeps terminal soft clips without consensus/length/low-Q
gating (still respecting `--trim-adapters` / `--trim-poly-a`; pair with
`--no-trim-adapters --no-trim-poly-a` for completely untouched clips). Use
`--soft-clips none` for strictly aligned bases only.

## The profile

| Setting | Level | Meaning |
|---|---|---|
| `name`, `version` | library | Identify the profile; recorded with every annotated read |
| `adapters[].name`, `sequence` | adapter | The literal technical motif, in A/C/G/T |
| `adapters[].role`, `source` | adapter | `adapter`, `primer` or `linker`, and its sequence source |
| `provenance` | library | Supplied platform/instrument, preparation, kit/revision, library state, processing steps and source receipts |
| `adapters[].mate` | adapter | Match only on mate 1 or 2 |
| `adapters[].end` | adapter | For terminal motifs, match at the `left` or `right` end |
| `adapters[].placement`, `min_internal_flank` | adapter | `terminal` (default), or full `internal` motif with available sequence on both sides (default 12 bases) |
| `expected_adapter_order` | library | Optional explicit motif-name order; absent anchors are never invented |
| `adapters[].min_overlap`, `max_error_rate` | adapter | How short and how noisy a match may be |
| `end_window` | library | Bases searched at each read end (default 200) |
| `min_poly_a_length`, `max_poly_a_error_rate` | library | How long and how clean a tail must be |
| `both_orientations` | library | Search both read orientations, for cDNA libraries whose reads can come from either strand |

For libraries mixing read groups, map read group IDs to profiles:
`{"read_groups": {"RG-ID": PROFILE}}`. Read groups not listed get the empty
`unknown` profile, so no adapters are searched in them.

Keep variable barcode and UMI stretches out of adapter sequences, since they are
not informative adapter bases. There is no built-in catalogue of manufacturer
kits. The thresholds are heuristics, not calibrated probabilities.

## Source provenance and FASTA profiles

`ReadLibraryProvenance` records supplied facts, with unknown fields left as null.
`ReadProcessingStep(tool, operation, version, source)` records upstream processing
without inferring that every read was successfully trimmed. Neither `PL` nor an
instrument name selects a kit. Provenance and motif roles enter the profile
fingerprint; existing inline JSON profiles remain supported.

A profile can instead reference a FASTA file relative to the JSON file:

```json
{
  "name": "custom-preparation", "version": "1",
  "provenance": {"preparation": "custom", "sources": ["sample-sheet.tsv"]},
  "adapter_fasta": {
    "path": "primers.fa", "sha256": "SHA256_OF_ORIGINAL_FASTA_BYTES",
    "defaults": {"role": "primer", "end": "right", "mate": 2,
                 "min_overlap": 12, "max_error_rate": 0.1}
  }
}
```

The first FASTA header token becomes the motif name. Duplicate IDs, ambiguous
bases, empty inputs, FASTQ and changed checksums are errors. The example's
thresholds are explicit configuration, not a calibration for a named kit. All
entries share `defaults`; use inline adapters for differing mate/end policies.
The same declaration works inside a per-read-group profile map. The Python API
is `read_end_profile_from_fasta(path, sha256=digest, profile=fields,
adapter_defaults=settings)`. Role and placement are independent: a linker can
be declared terminal or internal. FASTA order alone does not enable an order claim;
set `expected_adapter_order` explicitly using the declared motif names.

## Python

```python
from isovar import Adapter, ReadEndProfile, ReadCollector, infer_read_ends

profile = ReadEndProfile(
    name="explicit-library", version="1",
    adapters=(Adapter("R2", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", mate=2),))
collector = ReadCollector(
    soft_clips="raw", read_end_profile=profile,
    trim_adapters=True, trim_poly_a=True)
view = collector.read_sequence_view(pysam_read)
print(view.annotations, view.sequence)
# view.original_sequence / original_qualities retain the input unchanged.
# view.original_interval(a, b) maps retained offsets to original SAM SEQ.
# view.sequenced_interval(a, b) also accounts for strand and hard clips.

# Unaligned sequences are supported without a BAM or reference genome:
view = infer_read_ends("GCTACGTCGCTG" + "A" * 26, trim_poly_a=True)
assert view.sequence == "GCTACGTCGCTG"
```

`ReadCollector(infer_read_ends=True)` annotates without trimming or a profile.
For mixed libraries, pass `read_end_profile={"read-group-ID": profile}`.

## How ends are recognized

- **Adapters** are matched allowing substitutions, insertions, deletions and a
  partial match at the read end. Adapter matching is orientation-aware. Every
  equally good adapter start is found. If they imply different cut points,
  the read is left untrimmed.
- **Poly-A/T tails** are A/T-rich runs at a read end, interruptions allowed. The
  first `min_poly_a_length` bases, and each following window of that length,
  must be A/T within the error rate. The scan stops at the first window that
  fails, so a distant tail cannot pull the cut point through the read body.
  A tail does not prove polyadenylation, the original tail length or that the
  transcript is complete.
- **Terminal trimming** keeps one contiguous body. Internal eligibility returns
  separate original-query intervals and never stitches across a candidate join.
- **Alleles** are read from the original alignment. Sequence, qualities and
  reference positions are then sliced together, and missing qualities stay
  missing. The read's sequence, qualities, CIGAR, MD, SA tags and identity are
  not edited.
- **Coordinates** are recorded in the original SAM orientation, with a
  reversible map to the retained sequence and to sequencing orientation.
  Hard-clipped bases stay unavailable.

Some cases are deliberately left untrimmed: short low-complexity matches,
conflicting cut points with equal scores, and tails that fill the whole search
window. Upstream `pt` tags, including failure states, are kept separately and
are not used to invent sequence or place a cut. `upstream_poly_a_status` separates
`estimate`, `estimation_failed`, `invalid_tag` and `not_reported`; malformed tags
do not discard the RNA read.

### Homopolymer tail thresholds

Soft-clip screening (`isovar.soft_clip_screening`) and read-end inference
(`isovar.read_end_inference`) share the same log-likelihood ratio (LLR) and
X-drop scanner, `isovar.homopolymer_tail_match`, while applying different
evidence thresholds for soft-clip-bounded ends versus full-read scanning:

| Path | Bases | Scoring / threshold | Where applied |
|---|---|---|---|
| Soft-clip poly-A/T (`poly_a_tail_length`) | `A`, `T` | LLR `>= 15.0` bits (or `>= 5 bp` whole-clip pure run) | Terminal soft clips under `soft_clips="auto"` and unprofiled / unknown-auto `soft_clips="raw"` when `trim_poly_a=True`, plus `ClipReference.three_prime_end` |
| Soft-clip 2-color dark-cycle (`dark_cycle_gc_tail_length`) | `G` on forward 3′ right clips, `C` on reverse 3′ left clips | LLR `>= 19.0` bits | Terminal soft clips under `soft_clips="auto"` (`trim_low_quality=True`) on short-read libraries or libraries with empirical 3′-G soft-clip enrichment; disabled on calibrated long-read libraries |
| Full-read / profile poly-A/T (`poly_a_matches`) | `A`, `T` | Calibrated `ReadEndProfile`: LLR `>= 21.5` bits using `LibraryCalibration`; explicit uncalibrated `ReadEndProfile`: `min_poly_a_length=12`, `max_poly_a_error_rate=0.10` | `infer_read_ends`, `read_sequence_view_from_alignment`, and `soft_clips="raw"` with an explicit or matched auto `ReadEndProfile` |

Under LLR + X-drop scoring, matching bases add `log2((1 - error_rate) / background_freq)`
bits and mismatches subtract `log2((1 - background_freq) / error_rate)` bits;
extension stops once the score drops more than `xdrop_bits` below its running
peak, and the returned cut always ends on a matching base. When
`read_end_profile="auto"` resolves a BAM/CRAM, `calibrate_library_from_reads`
estimates `LibraryCalibration` directly from the same 400-read sample (aligned
error rate from `NM`/`nM`/CIGAR/`QUAL`, AT/GC base composition, aligned-core
median quality floor, read-length regime, and 3′-end G soft-clip asymmetry,
never `@RG PL` or instrument names) and records it in `ReadEndProfile.fingerprint`.
Higher-error ONT libraries tolerate noisier poly-A/T tails and lower their
clip quality floor (`min(10, max(3, median_q // 2))`), while high-accuracy
Illumina/PacBio libraries apply stricter mismatch penalties and skip 2-color
poly-G trimming on long reads.

## Internal motifs and genomic competitors

Declare internal placement only for a source-backed library hypothesis:

```python
from isovar import Adapter, ReadEndProfile, ReadCollector

profile = ReadEndProfile(
    name="supplied-linkers", version="1",
    adapters=(Adapter("linker-A", sequence=actual_linker_sequence,
                      role="linker", placement="internal", source=sequence_source),))
collector = ReadCollector(read_end_profile=profile, trim_adapters=True,
                          soft_clips="raw")
view = collector.read_sequence_view(original_read)
pieces = [view.original_sequence[start:end] for start, end in view.usable_intervals]
# Keep pieces separate. Joining this list would fabricate a biological junction.
```

Internal matching requires a full motif, tolerates substitutions and indels, and
reports equally scoring overlapping boundaries. Disjoint flanks are searched
again so a perfect occurrence cannot hide a noisier distant copy. Partial ends
and low-complexity motifs do not establish an internal join. The finite
`expected_adapter_order`, when supplied, is compared in motif orientation:
`consistent`, `inconsistent`, `ambiguous` or `insufficient_evidence` is separate
from origin and sequence eligibility. It neither reorders reads nor proves that
all expected anchors were sequenced.

Every technical or tail annotation reports a placement-specific origin state:

| State | Evidence and consequence |
|---|---|
| `reference_supported` | The whole motif lies in an exact supplied reference interval or a consistent CIGAR `=`/MD identity claim; retain the genomic competitor as usable sequence. |
| `alignment_competitor` | M/X placement, an insertion hypothesis or partial reference coverage overlaps the motif; preserve the competing explanation, without claiming exact genomic identity. |
| `reference_unavailable` | No relevant exact reference/placement evidence was supplied; this is not evidence against genomic origin. |

CIGAR/MD evidence is explicitly labelled as an **input claim**. Its MD grammar,
length and equality consistency are checked; missing, malformed and contradictory
claims remain limitations. Exact identity cannot cross an insertion or a D/N
reference gap. `GenomicQueryEvidence` also accepts caller-verified exact query
intervals with named sources; the caller must verify their assembly, orientation
and query. It is never a substitute for a genome-wide search.

Tail trimming checks the proposed removed query interval after protecting the
aligned body. Exact or partial supplied reference/placement evidence in that
interval prevents the cut. An aligned A-rich body can overlap a tail candidate
without preventing removal of its unaligned extension when that extension has
no supplied competitor. Both cases retain the complete candidate annotation;
neither establishes biological tail origin or excludes internal priming.
Placement evidence is reassessed for each call, even when the sequence match
comes from the cache. With no candidates the evidence callback is not invoked.

With `trim_adapters=True`, unresolved internal motifs are `barrier_intervals`:
they cannot establish a spanning witness by themselves. This is conservative
withholding of inference, not a claim that these bases are confirmed adapters.
`view.sequence` keeps its original contiguous-body meaning and includes internal
candidates; `usable_intervals` is the eligibility contract. With trimming off,
annotations are additive and eligibility is unchanged. Terminal cuts keep their
existing alignment/insertion safeguards, and poly-A/T remains a separate category.

The same intervals govern local allele assembly, SV observations, CIGAR shortcut
counts and original-read path assessment. Local assembly uses the one interval
containing the allele. SV reconstruction keeps derived pieces under the same
original identity; it cannot switch incompatible parent observations between
extension directions. Alternative paths remain separate and share the path
budget. No synthetic molecule or concatenated flank sequence is created.

Pass the same `read_collector` to `collect_path_evidence`, `route_path_evidence`
and `assess_sv_rna_paths`; the SV audit does this automatically. Raw FASTQ ends use
the same RG/mate profile. Evidence scope pins the sequence-policy fingerprint,
so reuse with a different policy raises. Assessment preserves original-library
denominators and alternative alignments (including withheld genomic competitors, labelled
`sequence_policy_eligible=False`), reports relevant `read_sequence_views`
in original query coordinates, and requires exact witnesses to fit one usable
interval. This sequence policy is independent of alignment acquisition filters.

## Which reads are examined

Local assembly examines collected reads after its usual read and overlap
filters. SV assessment can examine the original source through the shared
library index and routing pass. This is derived evidence, not BAM preprocessing.
Reads supporting the reference and the alternate allele are treated alike;
end inference does not classify mutation support. Terminal searches look at most
`end_window` bases from each end; an explicitly internal motif searches the
available query between its required flanks. A collector reuses exact sequence/profile/mate/orientation matches across variants
and placements. Its cache holds at most 1,024 entries and one million sequence
bases. Original identity and lineage remain attached separately; cached matches
never add molecules. Each view applies the current alignment's qualities, CIGAR
bounds, hard clips and upstream tags afresh. Direct `infer_read_ends` calls can
supply a `ReadEndInferenceCache` explicitly, with configurable bounds.

## Where the annotations go

Each collected observation's `source_read_views` records the source alignment
and its view, with the profile name, version and configuration SHA-256. These
survive compact collection and conversion to alleles. Merged mates keep one view
per mate, not an invented mapping from the merged sequence to one original read.
Views are recorded before allele-level N cleanup and do not give coordinates in
a merged or assembled sequence. The CSV outputs do not include annotations; read
them through the Python API.

## Not handled

- Auto-trimming novel, uncatalogued motifs (`--read-end-profile auto` runs
  bounded held-out inference against the built-in adapter catalogue and leaves
  novel motifs labelled-only)
- Estimating tails from raw signal
- Exhaustive whole-genome competition for unplaced clips. Input CIGAR/MD claims
  and explicitly supplied reference evidence are available; missing context
  does not establish a negative genomic result.
- Calling true technical origin or translation from a motif match, expected order
  or a poly-A candidate alone; a processed read can legitimately lack all of them.
- Inferring variable barcode/UMI positions from an unknown kit. Original tags and
  read/consensus-family provenance stay separate from literal motif matching.

## References

- [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf): query and
  CIGAR orientation, soft and hard clipping.
- [Cutadapt matching](https://cutadapt.readthedocs.io/en/stable/guide.html#adapter-search-parameters):
  partial matches and overlap-relative error tolerance.
- [Edlib](https://github.com/Martinsos/edlib), which supplies the error-tolerant
  matcher: infix and anchored-prefix edit-distance alignment. Tied starts are
  recovered explicitly before trim points are chosen.
- [Dorado poly-A estimation](https://software-docs.nanoporetech.com/dorado/latest/basecaller/polya_estimation/):
  A/T orientation, and estimated lengths distinct from the basecalled sequence.
- [PacBio BAM specification](https://pacbiofileformats.readthedocs.io/en/13.0/BAM.html):
  parent and segment query intervals are zero-based and end-exclusive.
- [Skera adapters](https://skera.how/adapters.html): supplied linker sequences and
  their order depend on the actual preparation. Internal MAS-8 barrier
  sensitivity and FLNC negative-control specificity are measured directly on
  real unsegmented PacBio Kinnex v2 8-fold HiFi arrays below.
- [pysam aligned pairs](https://pysam.readthedocs.io/en/latest/api.html#pysam.AlignedSegment.get_aligned_pairs):
  MD-derived reference claims and SAM query offsets.
- [Iso-Seq workflow](https://isoseq.how/clustering/cli-workflow.html): primers and
  tails may have been removed upstream, so their absence in SEQ is not
  biological absence.

## Cohort and SV audit manifests

Use the same inline profile definition under `read_collection.read_end_profile`,
or reference a profile JSON through the manifest's checksum-verified `files`:

```json
{"read_collection": {"read_end_profile": {"file_id": "library-profile"},
                     "trim_adapters": true}}
```

The `library-profile` file entry uses the normal `path` and `sha256` fields.
Any FASTA path inside that JSON is relative to the JSON file and has its own
required digest. Both profile loading and FASTA verification occur before resume
reuses results. The cohort task's input identity includes the profile file.

Cohort tasks already select one source. SV audit sources may supply their own
`read_collection` settings, overriding manifest defaults for that source only.
Use separate source profiles when libraries have different preparations, even if
they reuse a read-group name. An omitted override inherits the explicit manifest
default; no metadata inference selects another kit. Unknown read groups within a
profile map remain unknown.

`ReadCollector.from_dict(settings, files=verified_paths)` is the shared Python
entry point for these serialized settings. The normal constructor continues to
accept typed profiles and mappings of RG to typed profile. Neither loader mutates
the caller's settings.

## Independent clip competition

Isovar 2.27.0, 2026-12-22

Use one batch of nominated reads for a regional audit. Supply a local indexed
FASTA, its expected SHA-256 and its release name. Reopen the BAM or repeat
the region fetch before collecting evidence if the input was an iterator.

```python
from isovar import ClipReference, ReadCollector, clip_queries

baseline = ReadCollector(read_end_profile=profile)
reference = ClipReference(
    fasta_path, clip_queries(reads, baseline), name="GRCh38.115",
    sha256sum=expected_sha256, genome=genome,
)
collector = ReadCollector(read_end_profile=profile, clip_reference=reference,
                          trim_adapters=True, trim_poly_a=True)
view = collector.read_sequence_view(read)
```

The provider scans reference chunks with overlapping ends once per batch.
It searches both strands for unambiguous clips and candidate motifs of
12–512 bases, excluding homopolymers. At 20 bases or longer a single
substitution is allowed. An exact half seeds each near match and the full
interval is checked. The search does not cover gapped matches. A transcriptome
FASTA can supply spliced competitors. Omit `genome` for that search.

`view.genomic_evidence.external_matches` retains one best witness per
matched interval with query start/end, target name, target start, strand
and substitution count. Coordinates are zero-based and half-open.
`no_reference_match` applies only to a searched interval without another
alignment explanation. Unsearched sequence remains unresolved. The reference
digest and query-set identity participate in the collection policy. Sequence
matches can be reused, while each placement gets its own genomic context.

### Candidate tails

For a genome FASTA, pass the matching PyEnsembl annotation. The annotation's
`tail_context` distinguishes a templated tract, internal priming risk and
a polyadenylation candidate. It preserves `unassessed` for ambiguous geometry
and `reference_unavailable` for missing context. A matching local genomic tract
protects the clip. A homopolymer elsewhere in the genome cannot do that.

For a right A tail or left T tail adjacent to an alignment, examine the
downstream 20 genomic bases in transcript order. Six consecutive A bases
or at least 14 A bases suggest [internal priming](https://doi.org/10.1093/nargab/lqac035)
inside a transcript. With a non-A-rich flank, an annotated transcript end
or an upstream AATAAA or ATTAAA motif supports a polyadenylation candidate.
These are review flags. They cannot establish the library's priming chemistry
or validate a cleavage site. An upstream `pt` length or failed estimate is
kept separately.

### Check for internal priming after tail removal

An oligo(dT) primer can bind a genomic A-rich tract in fragmented precursor
RNA. This can make an intronic fragment look like the end of a mature
transcript even when library processing removed the entire tail. Genuine
[intronic cleavage](https://pmc.ncbi.nlm.nih.gov/articles/PMC10227441/)
is also possible. Review nominated ends in transcript orientation.
A read's SAM reverse flag alone cannot identify the transcript strand.

```python
from isovar import ClipReference

reference = ClipReference(
    fasta_path, (), name="GRCh38.115", sha256sum=expected_sha256, genome=genome,
)
site = reference.three_prime_end(read, strand="+")
if site.intronic and site.context == "internal_priming_risk":
    print(read.query_name, site.position, site.downstream_a_count)
```

An empty query set skips the whole-genome clip search. The indexed FASTA
provides local sequence. Position is the last aligned genomic base in
transcript order, one-based. `intronic` is true only when the site is inside
same-strand transcripts and outside all their annotated exons.

`context` reports the genomic site even for a fully aligned read.
`matching_clip_bases` counts the exact genomic prefix of the adjacent clip.
`candidate_tail_bases` counts the remaining clip if it has at least five
pure As or at least eight bases with 85% As overall and in the eight
bases closest to the cut. This is a heuristic informed
by [short soft-clipped tails](https://pmc.ncbi.nlm.nih.gov/articles/PMC10495540/).
A zero means no visible candidate survived that comparison. Missing context
leaves counts unavailable. An internal priming flag calls for caution when
interpreting the end. It leaves aligned bases and variant evidence intact.

In COLO829 tumor Kinnex RNA, 13 selected reads ended at chr1 position
224597152, immediately before a tract with 16 As in 20 bases. All 13
raised the internal priming flag with Ensembl 87. Four reads carrying SV3
ended near an AATAAA signal with no visible tail. Four separate Illumina
reads from SRR8615617 carried 5–7 clipped As at 224598772. The short reads
support a candidate site without establishing linkage to the mutant allele.
These selected examples do not estimate a library-wide error rate.

### Real-read checks

The [regression panel](https://github.com/openvax/isovar/blob/master/tests/data/read_ends/regression.tsv)
pins eleven Illumina, ONT (including Kit14 `SQK-PCS114`, `SQK-PCB114-24`, and
direct-RNA `SQK-RNA004` from `ont-open-data/UHRR_HG002_2026.06`), and PacBio
(Iso-Seq and Kinnex) alignment subsets.
Running `tests/test_clip_reference.py` challenges all 6,536 mapped records with
sequence across three modes (the built-in adapter catalogue profile, default
`ReadCollector()` with `soft_clips="auto"`, and
`ReadCollector(read_end_profile="auto")`) and verifies that zero records lose
aligned bases and original BAM records remain unchanged.

### Independent terminal sequence checks

Isovar 2.39.1, 2026-12-29. The [benchmark](https://github.com/openvax/isovar/blob/master/tests/data/read_ends/benchmark.py)
compares both explicit `ReadEndProfile` and `read_end_profile="auto"` trimming
(and internal MAS-8 barrier detection) against boundaries obtained independently
of the Isovar motif matcher using checksum-pinned 4 MiB prefixes of public
files fetched via `datacache`. These are selected pairs, arrays, or alignments
with usable comparators; their rates cannot be extrapolated blindly to whole
libraries or untested kits.

| Library and kit | Mode | Orientation / scope | Positive | Detected | Exact / clean | Overtrimmed | Negative | Negative trimmed |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SRR29091014` (Illumina TruSeq) | explicit / auto | R1 / R1+mate | 10,440 | 10,362 | 10,360 | 0 | 18,002 | 1 / 0 |
| `SRR29091014` (Illumina TruSeq) | explicit / auto | R2 / R2+mate | 10,440 | 10,409 | 10,407 | 0 | 18,002 | 2 / 0 |
| `SRR30246354` (Illumina Nextera XT) | explicit / auto | R1 / R1+mate | 3,635 | 3,621 | 3,621 | 0 | 17,721 | 1 / 0 |
| `SRR30246354` (Illumina Nextera XT) | explicit / auto | R2 / R2+mate | 3,635 | 3,633 | 3,633 | 0 | 17,721 | 4 / 0 |
| `SRR40335151` (Illumina KAPA HyperPrep) | explicit / auto | R1 / R1+mate | 24,098 | 24,060 | 24,060 | 0 | 23,644 | 1 / 0 |
| `SRR40335151` (Illumina KAPA HyperPrep) | explicit / auto | R2 / R2+mate | 24,098 | 24,023 | 24,023 | 0 | 23,644 | 0 / 0 |
| `Revio-UHRR` (PacBio Kinnex v1) | explicit | forward | 151 | 150 | 151 | 0 | 151 | 0 |
| `Revio-UHRR` (PacBio Kinnex v1) | explicit | reverse | 98 | 95 | 95 | 0 | 98 | 0 |
| `RevioSPRQNx-UHRR-8fold` (PacBio Kinnex v2 MAS-8) | explicit | internal joins | 2,751 | 2,750 | 2,750 | 0 | 3,169 | 0 |
| `HG002-PCB114-24` (ONT `SQK-PCB114-24`) | explicit / auto | aligned clips | 1,406 | 1,397 | 1,397 | 0 | 239 | 0 |
| `HG002-RNA004` (ONT `SQK-RNA004`) | explicit | aligned clips | 352 | 119 | 119 | 0 | 80 | 4 |
| `HG002-RNA004` (ONT `SQK-RNA004`) | auto | aligned clips | 352 | 136 | 136 | 0 | 80 | 1 |

**Illumina (TruSeq, Nextera XT, KAPA HyperPrep).**
[GSM8292297](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8292297)
(`SRR29091014`, TruSeq stranded mRNA, 2x151),
[GSE274944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274944)
(`SRR30246354`, Smart-seq2 + Nextera XT, 2x100), and
[GSM9992497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9992497)
(`SRR40335151`, KAPA HyperPrep mRNA, 2x150) provide independent insert lengths
via unique, ungapped, perfect reverse-complement overlap of at least 50 bases
containing all four nucleotides, using the principle of
[overlap-based adapter detection](https://pmc.ncbi.nlm.nih.gov/articles/PMC3532080/).
A short pair leaves at least 12 bases of expected read-through; a negative pair
has a longer insert than either read. On all three chemistries,
`read_end_profile="auto"` inferred the exact kit adapters (`illumina_truseq_r1_3p`
/ `illumina_truseq_r2_3p` on TruSeq and KAPA HyperPrep; `illumina_nextera_3p` on
both mates of Nextera XT) and matched the explicit profile on every pair, while
paired `mate_sequence` protection eliminated all single-end false cuts (`0`
negative cuts across 118,734 negative ends).

**PacBio Kinnex (terminal primers and v2 MAS-8 internal linkers).** The
[Revio UHRR release](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/)
provides segmented reads and FLNC reads processed by Lima 2.9.0 and Refine 4.1.0
for terminal primer checks (`DATA-Revio-UHRR`), plus unsegmented 8-fold
concatenated HiFi reads (`DATA-Kinnex_v2-RevioSPRQNx-UHRR_SIRV_8fold`) paired
with independent Skera+Lima+Refine FLNC transcripts and `mas8_primers.fasta`
(`MAS-Seq_Adapter_v3`). Across 418 shared ZMWs (2,751 adjacent inter-FLNC
joins), configuring internal MAS-8 linkers (`B` through `H`,
`placement="internal"`, `max_error_rate=0.10`) with terminal `A`/`Q` detected
2,750/2,751 internal joins strictly inside the inter-FLNC gaps, preserved
3,169/3,169 FLNC segments intact inside single `usable_intervals`, and triggered
0/3,169 false internal barriers on the FLNC transcripts.

**ONT Kit14 cDNA (`SQK-PCS114`, `SQK-PCB114-24`) and direct RNA (`SQK-RNA004`).**
Matched HG002 PromethION R10.4.1 cDNA (`tm=none`) and RNA004 direct-RNA
(`tm=adapter,primer`) alignments from `ont-open-data/UHRR_HG002_2026.06` check
terminal clip detection, calibrated poly(A) rescue, and aligned-base
preservation. On `SQK-PCS114` and `SQK-PCB114-24`, `read_end_profile="auto"`
inferred `ont_cdna_ssp_5p` and `ont_cdna_vnp_3p`, surfaced the Kit14
flanking/barcode sequence as a labelled-only novel motif, disabled 2-color
poly-G trimming, and matched explicit trimming (`1,397/1,406` clipped reads, `0`
aligned conflicts, `0/239` unclipped cuts). On `SQK-RNA004`,
`read_end_profile="auto"` returned `no_adapter_detected` (zero false adapter
calls) and rescued additional real poly(A) tails (`136` vs `119`) while reducing
short-clip cuts (`1` vs `4`) with `0` aligned conflicts.

Compact checksum-pinned extracts of all new panels (`nextera_pairs.tsv`,
`kapa_pairs.tsv`, `kinnex_v2_mas8.json.gz`, `ont_pcs114_hg002.bam`,
`ont_pcb114_hg002.bam`, and `ont_rna004_hg002.bam`) run offline in
`tests/test_read_end_inference.py` and `tests/test_clip_reference.py`.

### Protect raw paired inserts

Isovar 2.17.0, 2026-12-20

When you have both untrimmed FASTQ sequences from the same inward-facing
pair, supply the opposite end in its original sequencing orientation.

```python
from isovar import infer_read_ends, paired_insert_length

length = paired_insert_length(r1, r2)
view = infer_read_ends(r1, profile=profile, mate=1, mate_sequence=r2, trim_adapters=True)
```

For R2, exchange the sequences and pass `mate=2`. The same option is
available on `ReadCollector.raw_sequence_view`. Keep the mates paired by
original identity. Isovar does not fetch or infer missing mates.

A unique perfect overlap of at least 50 bases containing A, C, G and T
supplies an insert length. A proposed 3′ adapter cut inside that insert
is suppressed. The motif stays visible in the annotations. The overlap
alone never authorizes a cut. Without a conclusive overlap,
`paired_insert_length` returns `None` and single-end matching applies.
This option leaves BAM processing, primers, internal linkers and tail
inference unchanged.

In SRR29091014 the three affected inserts measured 180, 190 and 251
bases. Mate evidence prevented all three cuts across 36,004 negative
ends. Detection and exact-boundary counts on the 10,440 short pairs
were unchanged for both mates. The benchmark labels and the protection
rule both use perfect overlap. This checks consistency on those pairs.
It cannot independently estimate performance on noisy or unpaired reads.
