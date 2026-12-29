# Performance, benchmarking, and parallel execution

Isovar provides two distinct concurrency controls that operate on different
parts of the pipeline:

| Control | Scope | What it parallelizes | What it does **not** parallelize |
| --- | --- | --- | --- |
| `decompression_threads` / `--num-rna-decompression-threads` | Single process (htslib) | BGZF / CRAM block decompression during BAM/CRAM I/O | Python read filtering, mate merging, cDNA assembly, translation, varcode effects, and phasing |
| `num_workers` / `--num-workers` (default `1`, opt-in) | Bounded `ProcessPoolExecutor` | Phase 1 per-variant read collection, assembly, translation, ncORF assessment, and filtering across contig-aware chunks | Phase 2 global germline evidence, cross-variant phasing, and SV reconstruction (kept global so output is identical across worker counts) |

## Exact semantics under worker parallelism

When `num_workers > 1`:

- Variants are partitioned into at most `min(num_workers, len(variants))`
  chunks, grouping same-contig variants together so windowed BAM fetches stay
  local while tagging each variant with its original input index.
- Each worker opens its own read-only BAM/CRAM handle with
  `decompression_threads=1` to prevent `num_workers × decompression_threads`
  CPU oversubscription.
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

## High-depth repeated-work optimizations

Before relying on worker processes, `isovar 1.111.0` eliminates three major
single-process hotspots measured at high depth (`#89`):

1. **Per-read CIGAR/sequence hoisting in windowed BAM fetches**
   (`ReadCollector._collect_windowed_variant_batch`): filters, CIGAR blocks,
   splice junctions, insertions, sequence, base qualities, and
   `source_alignments` are decoded once per fetched BAM record instead of once
   per `(read, variant)` pair.
2. **Layout deduplication in `VariantSequence.aligned_positions()`**: identical
   `(len(read.prefix), read.reference_blocks)` layouts are deduplicated before
   expanding per-base genomic placements.
3. **Fast-pathing uncontested fragments in `phasing_support()`**: fragments
   observed at only one variant are skipped before building placement tables,
   and shared fragments where every segment has a single unique placement skip
   pairwise conflict checks while conflicting placements continue through
   `compatible_phasing_alignments()`.

## Reproducible stage benchmarks (`isovar 1.111.0`)

Measured on Apple Silicon (macOS, Python 3.12.6, `pyensembl 2.45.0`,
`varcode 14.7.13`, Ensembl GRCh37 release 75) with `nc_orf_catalog=False`,
separating wall time (un-traced) from `tracemalloc` peak memory:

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
