# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for small-variant translation, caching, and worker ncORF speedups (#1100)."""

from types import SimpleNamespace

from pyensembl import EnsemblRelease
import pytest
from varcode import Variant

from isovar import run_isovar
from isovar.aligned_reference_prefix import SplicedCoordinates, aligned_reference_prefix
from isovar.allele_read import AlleleRead
from isovar.dna import reverse_complement_dna
from isovar.ncorf_catalog import (
    resolve_nc_orf_catalog,
    subset_nc_orf_catalog_for_variants,
)
from isovar.reference_context import ReferenceContext
from isovar.variant_helpers import base0_interval_for_variant
from isovar.variant_orf_helpers import exon_5p_distance_for_context
from isovar.variant_sequence import (
    ReadSupportMask,
    VariantSequence,
    build_read_pool_layout_masks,
)

from .testing_helpers import data_path


def _naive_aligned_reference_prefix(variant_sequence, reference_context):
    reverse = reference_context.strand == "-"
    prefix = (
        reverse_complement_dna(variant_sequence.suffix)
        if reverse
        else variant_sequence.prefix
    )
    reference = reference_context.sequence_before_variant_locus
    placements = variant_sequence.aligned_positions()
    last = len(variant_sequence) - 1
    mappings = {}
    for q in range(len(prefix)):
        observed = placements[last - q if reverse else q]
        if len(observed) > 1:
            return None
        if observed:
            (mappings[q],) = observed
    g_start, g_end = base0_interval_for_variant(reference_context.variant)
    results = set()
    for transcript in reference_context.transcripts:
        spliced = SplicedCoordinates(transcript, reverse)
        reference_start = spliced.boundary(g_end if reverse else g_start) - len(reference)
        pairs = {}
        for q, g in mappings.items():
            r = None if g is None else spliced.base(g)
            if r is not None and 0 <= r - reference_start < len(reference):
                pairs[q] = r - reference_start
        if not pairs:
            return None
        q_start = min(pairs)
        r_start = pairs[q_start]
        if any(q not in mappings for q in range(q_start, len(prefix))):
            return None
        ordered = sorted(pairs.items())
        if any(r1 <= r0 for (_, r0), (_, r1) in zip(ordered, ordered[1:])):
            return None
        mismatches = sum(prefix[q] != reference[r] for q, r in ordered)
        mismatches += len(prefix) - q_start - len(pairs)
        mismatches += len(reference) - r_start - len(pairs)
        codon = reference_context.offset_to_first_complete_codon
        if reference_context.contains_start_codon and r_start <= codon:
            start_queries = [q for q, r in ordered if codon <= r < codon + 3]
            if (
                len(start_queries) != 3
                or start_queries != list(range(start_queries[0], start_queries[0] + 3))
                or prefix[start_queries[0]:start_queries[0] + 3] != reference[codon:codon + 3]
            ):
                return None
            offset = start_queries[0] - q_start
        else:
            offset = (codon - r_start) % 3
        results.add((prefix[q_start:], reference[r_start:], offset, mismatches))
    return next(iter(results)) if len(results) == 1 else None


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("contains_start", [False, True])
@pytest.mark.parametrize("case", ["spliced", "with_insertion", "gap_after_start", "disrupted_start"])
def test_aligned_reference_prefix_matches_naive_across_edge_cases(strand, contains_start, case):
    # Two-exon transcript: exon1=[100,106) (1-based 101..106), exon2=[200,210) (1-based 201..210)
    # Variant at 1-based 207 (0-based [206, 207)) on '+' or 1-based 103 (0-based [102, 103)) on '-'
    exons_1based = ((101, 106), (201, 210))
    tx1 = SimpleNamespace(id="T1", exon_intervals=exons_1based, contig="1", genome=None)
    tx2 = SimpleNamespace(id="T2", exon_intervals=exons_1based, contig="1", genome=None)

    if strand == "+":
        variant = SimpleNamespace(contig="1", start=207, ref="G", alt="A", is_structural=False)
        ref_before = "ATGCCCTTTAAA"  # 12 bp: 6 from exon1 (100..105) + 6 from exon2 (200..205)
        if case == "spliced":
            read = AlleleRead(
                prefix="ATGCCCTTTAAA",
                allele="A",
                suffix="GGG",
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 16, 200, 210)),
            )
        elif case == "with_insertion":
            read = AlleleRead(
                prefix="ATGCCCTTTTAAA",
                allele="A",
                suffix="GGG",
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 9, 200, 203), (10, 17, 203, 210)),
            )
        elif case == "gap_after_start":
            read = AlleleRead(
                prefix="ATGCCCTTTAAA",
                allele="A",
                suffix="GGG",
                name="r1",
                reference_blocks=((0, 4, 100, 104), (6, 16, 200, 210)),
            )
        else:  # disrupted_start
            read = AlleleRead(
                prefix="CTGCCCTTTAAA",
                allele="A",
                suffix="GGG",
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 16, 200, 210)),
            )
    else:
        variant = SimpleNamespace(contig="1", start=103, ref="G", alt="A", is_structural=False)
        # On '-' strand, transcript prefix before 102 is RC of genomic 103..105 (3 bp) + 200..209 (10 bp) = 13 bp
        ref_before = "ATGCCCTTTAAAG"
        # Genomic suffix in '+' coords is RC of ref_before
        genomic_suffix = reverse_complement_dna(ref_before)
        if case == "spliced":
            read = AlleleRead(
                prefix="CC",
                allele="A",
                suffix=genomic_suffix,
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 16, 200, 210)),
            )
        elif case == "with_insertion":
            read = AlleleRead(
                prefix="CC",
                allele="A",
                suffix=genomic_suffix[:5] + "T" + genomic_suffix[5:],
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 8, 200, 202), (9, 17, 202, 210)),
            )
        elif case == "gap_after_start":
            read = AlleleRead(
                prefix="CC",
                allele="A",
                suffix=genomic_suffix,
                name="r1",
                reference_blocks=((0, 6, 100, 106), (8, 16, 202, 210)),
            )
        else:
            bad_suffix = reverse_complement_dna("CTGCCCTTTAAAG")
            read = AlleleRead(
                prefix="CC",
                allele="A",
                suffix=bad_suffix,
                name="r1",
                reference_blocks=((0, 6, 100, 106), (6, 16, 200, 210)),
            )

    vs = VariantSequence(read.prefix, read.allele, read.suffix, [read])
    ctx = ReferenceContext(
        strand=strand,
        sequence_before_variant_locus=ref_before,
        sequence_at_variant_locus="G",
        sequence_after_variant_locus="CCC",
        offset_to_first_complete_codon=0,
        contains_start_codon=contains_start,
        overlaps_start_codon=False,
        contains_five_prime_utr=False,
        amino_acids_before_variant="MPFK",
        variant=variant,
        transcripts=(tx1, tx2),
        translation_table=1,
    )
    expected = _naive_aligned_reference_prefix(vs, ctx)
    actual = aligned_reference_prefix(vs, ctx)
    assert actual == expected
    # Second call hits cached mappings & deduplicated spliced coords cleanly
    assert aligned_reference_prefix(vs, ctx) == expected
    assert vs._prefix_mapping_cache is not None
    assert ctx._spliced_coords_cache is not None
    assert len(ctx._spliced_coords_cache[1]) == 1  # tx1 and tx2 deduplicated
    assert exon_5p_distance_for_context(ctx) == exon_5p_distance_for_context(ctx)
    assert ctx._exon_5p_dist_cache is not None


def test_read_support_mask_layout_masks_and_consensus_cache_match_frozenset():
    r1 = AlleleRead("ACGTACGT", "A", "TTGG", name="r1", reference_blocks=((0, 13, 100, 113),))
    r2 = AlleleRead("ACGTACGT", "A", "TTGG", name="r2", reference_blocks=((0, 13, 100, 113),))
    r3 = AlleleRead("GTACGT", "A", "TTGG", name="r3", reference_blocks=((0, 11, 102, 113),))
    r_conflict = AlleleRead("ACGTACGT", "A", "TTGG", name="r4", reference_blocks=((0, 13, 500, 513),))

    pool = (r1, r2, r3, r_conflict)
    layout_masks = build_read_pool_layout_masks(pool)

    # Single-delta masked support (r1, r2, r3) matches frozenset support identically
    vs_fs = VariantSequence("ACGTACGT", "A", "TTGG", [r1, r2, r3])
    vs_mask = VariantSequence._from_validated(
        "ACGTACGT",
        "A",
        "TTGG",
        ReadSupportMask(pool, 0b0111, layout_masks),
        None,
    )
    assert vs_mask.aligned_positions() == vs_fs.aligned_positions()
    # Non-disputed consensus call populates _consensus_cache
    assert vs_mask.filter_to_consensus_alignment(reverse=False) is vs_mask
    assert vs_mask._consensus_cache is not None and vs_mask._consensus_cache[1] is vs_mask

    # Disputed 50/50 split caches None
    vs_split = VariantSequence._from_validated(
        "ACGTACGT",
        "A",
        "TTGG",
        ReadSupportMask(pool, 0b1001, layout_masks),
        None,
    )
    vs_split_fs = VariantSequence("ACGTACGT", "A", "TTGG", [r1, r_conflict])
    assert vs_split.aligned_positions() == vs_split_fs.aligned_positions()
    assert vs_split.filter_to_consensus_alignment(reverse=False) is None
    assert vs_split._consensus_cache is not None and vs_split._consensus_cache[1] is None

    # Empty upstream prefix skips aligned_positions and caches self immediately
    vs_empty_prefix = VariantSequence("", "A", "TTGG", [r1])
    assert vs_empty_prefix.filter_to_consensus_alignment(reverse=False) is vs_empty_prefix
    assert vs_empty_prefix._aligned_positions_cache is None


def test_subset_nc_orf_catalog_for_variants_and_parallel_parity():
    genome = EnsemblRelease(87)
    # DYNLL2 dORF variant overlaps c17norep133; BRAF V600E does not overlap any bundled ncORF
    dorf_var = Variant("17", 58089866, "G", "A", genome=genome)
    braf_var = Variant("7", 140753336, "A", "T", genome=genome)
    catalog, index = resolve_nc_orf_catalog("bundled", genome=genome)
    assert catalog is not None and index is not None

    # Non-overlapping variant produces None (workers skip loading orfdata completely)
    assert subset_nc_orf_catalog_for_variants(catalog, index, [braf_var]) is None

    # Overlapping variant produces a tiny subset catalog preserving exact record(s)
    sub = subset_nc_orf_catalog_for_variants(catalog, index, [dorf_var, braf_var])
    assert sub is not None
    assert 1 <= len(sub.records) < 20
    assert any(r.orf_id == "c17norep133" for r in sub.records)

    # End-to-end num_workers=2 matches serial nc_orf_result identically
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")
    serial = run_isovar([dorf_var, braf_var], bam, num_workers=1)
    parallel = run_isovar([dorf_var, braf_var], bam, num_workers=2)
    assert [r.nc_orf_result for r in parallel] == [r.nc_orf_result for r in serial]
    assert parallel[0].nc_orf_result is not None
    assert parallel[0].nc_orf_result["status"] == "assessed"
    assert parallel[1].nc_orf_result is None
