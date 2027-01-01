# Performance, benchmarking, and parallel execution

Isovar provides two distinct concurrency controls that operate on different
parts of the pipeline:

| Control | Scope | What it parallelizes | What it does **not** parallelize |
| --- | --- | --- | --- |
| `decompression_threads` / `--num-rna-decompression-threads` | Per BAM/CRAM handle (htslib; positive integer or `"auto"`) | BGZF / CRAM block decompression during BAM/CRAM I/O (bounded per worker when `num_workers > 1`) | Python read filtering, mate merging, cDNA assembly, translation, [Varcode](https://github.com/openvax/varcode) effects, and phasing |
| `num_workers` / `--num-workers` (default `1`, opt-in) | Bounded `ProcessPoolExecutor` | Phase 1 per-variant read collection, assembly, translation, ncORF assessment, and filtering across contig-aware chunks, plus multi-event structural variant RNA reconstruction | Global germline evidence, cross-variant phasing, and final result assembly (kept global so output is identical across worker counts) |

## Skip RNA collection at selected small variants

By default Isovar collects reads at every small variant. Use
`isovar run --skip-non-coding-bam-fetch` or
`run_isovar(..., skip_non_coding_bam_fetch=True)` to restrict collection to
coding sequence, start and stop codons, and enabled noncanonical open reading
frames (ncORFs). The index merges [PyEnsembl](https://github.com/openvax/pyensembl)
intervals once per contig per run, using the
[Ensembl GTF coordinate convention](https://www.ensembl.org/info/website/upload/gff.html).
Insertions touching either coding flank remain eligible. Unresolved contigs,
explicit structural variants and edits larger than the breakpoint window
retain the usual collection policy.

Python callers can independently pass `gene_tpm`, a mapping of annotation gene
IDs to transcripts per million. A coding locus is skipped only when **every**
overlapping coding gene has explicit zero TPM. An enabled ncORF overlap
always retains collection. Each skipped row keeps its input position and DNA
annotation and reports `rna_fetch_skip_reason` as `non_coding` or
`zero_expression`. Its empty read lists represent unassessed RNA. Skipping
can remove evidence for phasing, splice changes and matched-normal comparisons.
Leave both options off when those observations matter.

## Exact semantics under worker parallelism

When `num_workers > 1`:

- Variants are partitioned into at most `min(num_workers, len(variants))`
  chunks, grouping same-contig variants together so windowed BAM fetches stay
  local while tagging each variant with its original input index.
- Each worker opens its own read-only BAM/CRAM handle with CPU-bounded htslib
  decompression threads (`max(1, min(decompression_threads, available_cpus // pool_workers))`,
  or `max(1, min(4, available_cpus // pool_workers))` when `decompression_threads="auto"`)
  via `isovar.resolve_worker_decompression_threads`. This limit is set when the pool
  opens and applies per handle. A pool with more workers than CPUs still uses one
  thread per handle.
- Independent structural variants on the same genome share the first
  dispatch with small-variant batches. The pool starts the heaviest junction
  first and alternates between the two queues. Reciprocal breakends share
  reconstruction. Indels that need local evidence wait for that evidence.
- Original input order is restored before Phase 2 (`germline_read_evidence`,
  `annotate_phased_variants`, and `refine_predicted_effects_with_phasing`),
  preserving cross-variant phasing, `PhaseGroup`s, fragment identities, and
  competing paths identically across `num_workers=1`, `2`, `4`, …
- If inputs are not picklable (for example, an in-memory mock alignment handle
  or a custom `lambda` `read_filter`), `run_isovar` logs a warning and falls
  back cleanly to `num_workers=1`.
- Both `run_isovar` and standalone SV worker pools bound initial pool size and
  active in-flight concurrency through `isovar.adaptive_worker_budget` on both
  macOS and Linux, automatically scaling down when available memory (including
  Linux cgroup v2 limits), OS memory pressure (`kern.memorystatus_vm_pressure_level`
  on macOS or Linux memory PSI), swap saturation, or 1-minute CPU load average
  indicate host strain.

## Long-read junction discovery

In a budgeted structural variant search, a window with more eligible read
groups than `max_extension_segments` and a median read length above 1 kb
uses a smaller pool of candidate extenders when needed. The limit is the
query-base budget divided by the path limit and median read length, rounded
down and bounded by the fragment threshold and requested segment cap.
Inspect `effective_max_extension_segments` in the result parameters and
`long_read_segment_limit` in the limitations. These limits can change which
paths are explored. Direct junction support still includes eligible original
alignments that establish the join.

Deferred regional seeds share an allowance of `max_query_bases` estimated
from their segment counts and the median read length. Isovar marks remaining
regional seeds as unexplored with `regional_seed_base_limit`. The nominated
event and competing splice junctions retain priority. Time, record and
query-base limits still apply to the entire search.

## High-depth repeated-work optimizations

Isovar avoids repeated per-read and per-sequence work across both small-variant
and structural-variant stages before reaching for multi-process parallelism:

1. **Per-read CIGAR/sequence hoisting in windowed BAM fetches**:
   `ReadCollector._collect_windowed_variant_batch` decodes filters, CIGAR
   blocks, splice junctions, insertions, sequence, base qualities, and
   `source_alignments` once per fetched BAM record instead of once per
   `(read, variant)` pair, with lazy transcript/splice-clip lookup deferred
   until a locus actually has terminal soft clips.
2. **Typed locus read-pool indexing**: dense support sets at a locus share one
   immutable `ReadPoolIndex` on `ReadSupportMask`, holding
   `ReadPoolIdentityIndex` (bitwise segment and fragment counting in O(1)) and
   locus-relative `ContiguousDeltaSpans` / `DisjointDeltaSpans` tables (O(1)
   genomic placement spans without per-base tuple expansion). Retagging reads
   for transcript groups via `ReadSupportMask.with_pool` preserves the shared
   index so `ProteinSequence` computes exact support counts through
   `ReadSupportMask.combined_support_counts` without unpacking individual reads.
3. **Run-based aligned reading-frame matching**: `aligned_reference_prefix()`
   normalizes both span-based and custom placement inputs into contiguous
   `PrefixAlignment` (`AlignedPrefixRun`) segments and projects them through
   `SplicedCoordinates.overlap_genomic_run()` so positive- and negative-strand
   transcripts share one frame-checking loop.
4. **Single-pass sorted mate merging and pigeonhole adapter prefiltering**:
   `merge_locus_read_pair()` merges overlapping primary mates in O(N + M) via
   one two-pointer pass, and `prepare_adapter_entries()` precomputes typed
   `PreparedAdapter`, `AdapterOverlapBand`, and `AdapterSeedChunk` seed tables
   to skip unnecessary fuzzy alignments on biological soft clips.
5. **Structural-variant handle reuse, pre-screening, and cached transcript
   geometry**: SV RNA collection reuses open `pysam.AlignmentFile` handles and
   cached BAM `ContigResolver` instances, deduplicates records structurally
   before computing SHA-256 provenance IDs, screens candidate alignments on
   their aligned cores (`can_extend_alignment`), and stores splice junctions
   directly on `FusionReference.junctions` alongside zero-revalidation
   `FusionReference.with_contig()` contig adaptation.
6. **Fast-pathing uncontested fragments during phasing**: `phasing_support()`
   skips fragments observed at only one variant before building placement
   tables, and shared fragments where every segment has a single unique
   placement skip pairwise conflict checks while conflicting placements
   continue through `compatible_phasing_alignments()`.
7. **Unified columnar RNA tiling, consensus, and O(#exons) path matching**:
   `rna_consensus` preserves cached `PathPositions` runs throughout discovery
   and support, tiles splice-compatible partial and full-length components
   through a transitively reduced DAG (`tile_splice_components`), projects exon
   runs onto a `ClusterBackbone` in O(log #exons), accumulates per-fragment
   allele votes and base qualities in chunked `(L, 5)` NumPy `bincount` passes
   (`ColumnarVotes`), indexes containment filtering by all touched
   `(contig, strand)` keys (`prune_contained_paths`), and matches noisy
   observations against `CandidateMatchIndex` in O(#exons) with early
   intron-set rejection.

## Reproducible stage benchmarks (`isovar 1.111.0`)

Historical single-process vs worker-pool scaling measurements from
`isovar 1.111.0` (Apple Silicon, macOS, Python 3.12.6, `pyensembl 2.45.0`,
`varcode 14.7.13`, Ensembl GRCh37 release 75, `nc_orf_catalog=False`),
illustrating why worker startup overhead dominates small variant sets:

### Regime A: High-depth single exon (20 SNVs @ 3,000× depth, 60,000 read-variant overlaps)

- Reference pin: GRCh37 `ENST00000269305` (`TP53`, interior coding exon, 20
  SNVs spaced 5 bp apart, 3,000 reads with cis-phased pairs).
- Per-stage wall times (serial):
  - Read collection (`read_evidence_generator`): **734.5 ms**
  - Reference contexts (`reference_contexts_for_variant`): **3,038.9 ms**
  - Assembly (`reads_to_variant_sequences`): **12.5 ms**
  - Translation (`sorted_protein_sequences_for_variant`): **163.9 ms**
  - Phasing (`annotate_phased_variants`): **285.3 ms**
- End-to-end `run_isovar`:
  - `num_workers=1`: **1,962.2 ms** (peak traced memory: **242.1 MB**)
  - `num_workers=2`: **7,436.9 ms** (exact equivalence with `1w`: **True**)
  - `num_workers=4`: **7,333.9 ms** (exact equivalence with `1w`: **True**)

### Regime B: Ordinary multi-chromosome panel (60 SNVs across 4 chromosomes @ 150× depth)

- Reference pins: GRCh37 `ENST00000269305` (`TP53`, chr17), `ENST00000288602`
  (`BRAF`, chr7), `ENST00000256078` (`KRAS`, chr12), `ENST00000263967`
  (`PIK3CA`, chr3); 15 SNVs per gene, 150× depth per locus.
- End-to-end `run_isovar`:
  - `num_workers=1`: **190.8 ms** (peak traced memory: **31.8 MB**)
  - `num_workers=2`: **5,945.6 ms** (exact equivalence with `1w`: **True**)
  - `num_workers=4`: **6,046.4 ms** (exact equivalence with `1w`: **True**)

### Practical guidance

On platforms using `spawn` multiprocessing (such as macOS), starting worker
processes and importing `isovar`/`varcode`/`pyensembl` incurs ~5–6 s of fixed
overhead. Keep the default `num_workers=1` for small and medium variant sets
(tens to low hundreds of loci at ordinary depth), and enable `--num-workers N`
when serial Phase-1 runtime exceeds ~15–20 s (large multi-hundred/thousand
variant cohorts or very deep / long-read BAMs).
