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

"""Regression tests for openvax/isovar#842 (high-depth assembly corruption and runtime)."""

from itertools import permutations
from pathlib import Path
import random
from types import SimpleNamespace

import pysam
from varcode import Variant

from isovar import ProteinSequenceCreator, ReadCollector, ReadEvidence, run_isovar
from isovar.aligned_reference_prefix import aligned_reference_prefix
from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import get_single_allele_from_reads, trim_low_quality_flanks
from isovar.assembly import collapse_substrings, iterative_overlap_assembly
from isovar.dna import reverse_complement_dna
from isovar.reference_context import ReferenceContext
from isovar.reference_context_helpers import reference_contexts_for_variant
from isovar.variant_sequence import VariantSequence
from isovar.variant_sequence_helpers import (
    initial_variant_sequences_from_reads,
    trim_variant_sequences,
)

from .genomes_for_testing import grch38


def test_collapse_substrings_prioritizes_high_support_over_alphabetical_error():
    """#842: equal-length 1-read errors sorting earlier alphabetically must not steal clean reads."""
    clean_prefix = "GAGAGTGGCGGGGTCGGCGCAGTTGGGCTC"
    error_prefix = "GAGAGTGGCGGGGTCAGCGCAGTTGGGCTC"  # G->A sorts before clean_prefix
    suffix = "CGCCGTGGAGCAGCAGCAGCTCCGCCACTC"

    clean_long = VariantSequence(
        prefix=clean_prefix,
        alt="",
        suffix=suffix,
        reads={f"clean_{i}" for i in range(50)},
    )
    error_long = VariantSequence(
        prefix=error_prefix,
        alt="",
        suffix=suffix,
        reads={"err_0"},
    )
    short_clean = VariantSequence(
        prefix="GCGCAGTTGGGCTC",
        alt="",
        suffix=suffix,
        reads={f"short_{i}" for i in range(200)},
    )

    expected = None
    for ordered in permutations([clean_long, error_long, short_clean]):
        collapsed = collapse_substrings(ordered)
        by_prefix = {seq.prefix: len(seq.reads) for seq in collapsed}
        if expected is None:
            expected = by_prefix
        assert by_prefix == expected

    assert expected == {clean_prefix: 250, error_prefix: 1}


def test_greedy_merge_high_depth_clean_tiles_beat_longer_overlap_single_read_errors():
    """#842: support-weighted overlap prevents 1-read errors from hijacking high-depth clean contigs."""
    rng = random.Random(842)
    bases = "ACGT"
    true_prefix = "".join(rng.choice(bases) for _ in range(100))
    true_suffix = "".join(rng.choice(bases) for _ in range(100))

    # 3,000 100-bp reads with 0.5% random per-base error -> >1,000 collapsed sequences.
    reads = []
    for i in range(3000):
        p_len = rng.randint(10, 90)
        s_len = 100 - p_len
        p = list(true_prefix[-p_len:])
        s = list(true_suffix[:s_len])
        for j in range(len(p)):
            if rng.random() < 0.005:
                p[j] = rng.choice([b for b in bases if b != p[j]])
        for j in range(len(s)):
            if rng.random() < 0.005:
                s[j] = rng.choice([b for b in bases if b != s[j]])
        reads.append(AlleleRead("".join(p), "", "".join(s), f"r{i}"))

    initial = initial_variant_sequences_from_reads(
        reads,
        max_nucleotides_before_variant=75,
        max_nucleotides_after_variant=74,
    )
    assembled = iterative_overlap_assembly(
        initial,
        min_overlap_size=30,
        preserve_candidate_sequences=True,
    )
    trimmed = trim_variant_sequences(assembled, min_variant_sequence_coverage=2)

    full_length = [
        seq for seq in trimmed
        if len(seq.prefix) == 75 and len(seq.suffix) == 74
    ]
    assert full_length
    best = max(full_length, key=lambda seq: len(seq.reads))
    assert best.prefix == true_prefix[-75:]
    assert best.suffix == true_suffix[:74]
    assert len(best.reads) >= 1500


def _simple_context():
    prefix = "A" * 30
    suffix = "CCCTTTGGG" * 3
    variant = Variant("1", 130, "T", "G", "GRCh38")
    context = ReferenceContext(
        strand="+",
        sequence_before_variant_locus=prefix,
        sequence_at_variant_locus="T",
        sequence_after_variant_locus=suffix,
        offset_to_first_complete_codon=0,
        contains_start_codon=False,
        overlaps_start_codon=False,
        contains_five_prime_utr=False,
        amino_acids_before_variant="K" * 10,
        variant=variant,
        transcripts=[SimpleNamespace(id="TX", name="TX", strand="+", exon_intervals=((100, 157),))],
    )
    return prefix, suffix, context


def test_consensus_alignment_filter_threshold_and_fragment_dedup():
    """#842: rare shifted reads are filtered out at >=85% distinct-fragment consensus; genuine splits stay None."""
    prefix, suffix, context = _simple_context()
    clean_blocks = ((0, 58, 99, 157),)
    shifted_blocks = ((0, 15, 99, 114), (15, 58, 115, 158))

    # 5 vs 1 (83.3% < 85%) -> rejected as ambiguous.
    reads_5v1 = [
        AlleleRead(prefix, "G", suffix, name=f"c{i}", reference_blocks=clean_blocks)
        for i in range(5)
    ] + [AlleleRead(prefix, "G", suffix, name="shift0", reference_blocks=shifted_blocks)]
    vs_5v1 = VariantSequence(prefix, "G", suffix, reads_5v1)
    assert aligned_reference_prefix(vs_5v1, context) is None
    assert vs_5v1.filter_to_consensus_alignment(reverse=False, min_coverage=2) is None

    # 6 vs 1 (85.7% >= 85%) -> filters out only the shifted outlier read and resolves cleanly.
    reads_6v1 = reads_5v1 + [
        AlleleRead(prefix, "G", suffix, name="c5", reference_blocks=clean_blocks)
    ]
    vs_6v1 = VariantSequence(prefix, "G", suffix, reads_6v1)
    # Direct aligned_reference_prefix on the unfiltered mixed sequence remains strict.
    assert aligned_reference_prefix(vs_6v1, context) is None
    filtered_6v1 = vs_6v1.filter_to_consensus_alignment(reverse=False, min_coverage=2)
    assert filtered_6v1 is not None
    assert len(filtered_6v1.reads) == 6
    assert "shift0" not in filtered_6v1.read_names
    # A locus with many transcript contexts must not allocate a full support
    # set per transcript. A stricter coverage or consensus policy must still run.
    for _ in range(20):
        assert vs_6v1.filter_to_consensus_alignment(reverse=False, min_coverage=2) is filtered_6v1
    assert vs_6v1.filter_to_consensus_alignment(reverse=False, min_coverage=7) is None
    assert vs_6v1.filter_to_consensus_alignment(reverse=False, min_consensus_numerator=19) is None
    assert "_consensus_cache" not in vs_6v1.__getstate__()
    assert aligned_reference_prefix(filtered_6v1, context) == (prefix, prefix, 0, 0)

    # 10 vs 5 (66.7% < 85%) -> genuine competing alignment still rejected.
    reads_10v5 = [
        AlleleRead(prefix, "G", suffix, name=f"c{i}", reference_blocks=clean_blocks)
        for i in range(10)
    ] + [
        AlleleRead(prefix, "G", suffix, name=f"s{i}", reference_blocks=shifted_blocks)
        for i in range(5)
    ]
    assert VariantSequence(prefix, "G", suffix, reads_10v5).filter_to_consensus_alignment(
        reverse=False, min_coverage=2
    ) is None

    # Duplicate mates of the same fragment must only count once (5 distinct fragments vs 1 -> rejected).
    paired_5v1 = [
        AlleleRead(
            prefix, "G", suffix, name="shared_frag",
            reference_blocks=clean_blocks,
            source_alignments=((("", "shared_frag", 0x40), (0, 99, "58M", False)),),
        ),
        AlleleRead(
            prefix, "G", suffix, name="shared_frag",
            reference_blocks=clean_blocks,
            source_alignments=((("", "shared_frag", 0x80), (0, 99, "58M", False)),),
        ),
    ] + [
        AlleleRead(
            prefix, "G", suffix, name=f"f{i}",
            reference_blocks=clean_blocks,
            source_alignments=((("", f"f{i}", 0), (0, 99, "58M", False)),),
        )
        for i in range(4)
    ] + [
        AlleleRead(
            prefix, "G", suffix, name="shift_frag",
            reference_blocks=shifted_blocks,
            source_alignments=((("", "shift_frag", 0), (0, 99, "15M1D43M", False)),),
        )
    ]
    assert VariantSequence(prefix, "G", suffix, paired_5v1).filter_to_consensus_alignment(
        reverse=False, min_coverage=2
    ) is None

    # Dominant observed CIGAR insertion (10 reads with 1-bp insertion vs 1 shifted read)
    # still transfers the observed frameshifted frame (#265 + #842).
    ins_prefix = prefix[:15] + "C" + prefix[15:]
    ins_blocks = ((0, 15, 99, 114), (16, 59, 114, 157))
    flat_blocks = ((0, 59, 98, 157),)
    reads_ins = [
        AlleleRead(ins_prefix, "G", suffix, name=f"ins{i}", reference_blocks=ins_blocks)
        for i in range(10)
    ] + [
        AlleleRead(ins_prefix, "G", suffix, name="flat0", reference_blocks=flat_blocks)
    ]
    filtered_ins = VariantSequence(ins_prefix, "G", suffix, reads_ins).filter_to_consensus_alignment(
        reverse=False, min_coverage=2
    )
    assert filtered_ins is not None
    assert len(filtered_ins.reads) == 10
    assert aligned_reference_prefix(filtered_ins, context) == (ins_prefix, prefix, 0, 1)


def test_single_alignment_shifted_read_does_not_corrupt_cdkn2a_to_a_to_p():
    """#842: 1 alignment-shifted read out of 201 must not annihilate true AELLLLHGGAQL in favor of GGGGTC error."""
    variant = Variant("9", 21971154, "CCG", "C", grch38)
    contexts = reference_contexts_for_variant(variant, context_size=120)
    p16 = next(ctx for ctx in contexts if "AELLLLHG" in ctx.amino_acids_before_variant)
    gp = reverse_complement_dna(p16.sequence_after_variant_locus)[-75:]
    gs = reverse_complement_dna(p16.sequence_before_variant_locus)[:75]

    reads = [
        AlleleRead(
            prefix=gp[-75:],
            allele="",
            suffix=gs[:52],
            name=f"clean_{i}",
            reference_blocks=((0, 75, 21971154 - 75, 21971154), (75, 127, 21971156, 21971208)),
        )
        for i in range(200)
    ]
    # 1 clean-sequence read with a 1-bp shifted reference block at suffix[3]
    reads.append(
        AlleleRead(
            prefix=gp[-15:],
            allele="",
            suffix=gs[:15],
            name="shifted_outlier",
            reference_blocks=(
                (0, 15, 21971154 - 15, 21971154),
                (15, 18, 21971156, 21971159),
                (18, 30, 21971160, 21971172),
            ),
        )
    )
    # 5 sequencing-error reads carrying C->G at prefix[-3] (GGGGTC -> A->P, AELLLLHGGPQL)
    err_prefix = gp[-27:-3] + "G" + gp[-2:]
    for i in range(5):
        reads.append(
            AlleleRead(
                prefix=err_prefix,
                allele="",
                suffix=gs[:48],
                name=f"err_p_{i}",
                reference_blocks=((0, 27, 21971154 - 27, 21971154), (27, 75, 21971156, 21971156 + 48)),
            )
        )

    evidence = ReadEvidence(
        ref_reads=[],
        alt_reads=reads,
        other_reads=[],
        trimmed_base1_start=21971155,
        trimmed_ref="CG",
        trimmed_alt="",
    )
    proteins = ProteinSequenceCreator().sorted_protein_sequences_for_variant(variant, evidence)
    assert proteins
    top = proteins[0]
    assert top.amino_acids == "VMMMGSARVAELLLLHGGAQLRRPRHSHPTRARRCPGGLPGH"
    assert "AELLLLHGGAQL" in top.amino_acids
    assert "AELLLLHGGA" in top.amino_acids
    assert top.num_supporting_fragments == 200


def test_colo829_cdkn2a_bundled_bam_preserves_both_frames_and_clean_collapse():
    """#842: bundled COLO829 CDKN2A retains full 41-aa p16INK4a + p14ARF without alphabetical read theft."""
    bam_path = Path(__file__).parent / "data" / "colo829_whole_run" / "SRR8615617.all_sites.grch38.bam"
    variant = Variant("9", 21971154, "CCG", "C", grch38)

    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        ev = ReadCollector().read_evidence_for_variant(variant, af)

    trimmed = trim_low_quality_flanks(ev.alt_reads, 10)
    _, vreads = get_single_allele_from_reads(trimmed)
    init30 = initial_variant_sequences_from_reads(vreads, 30, 30)
    collapsed30 = collapse_substrings(init30)
    ranked30 = sorted(collapsed30, key=lambda seq: -len(seq.reads))
    assert ranked30[0].prefix == "GAGAGTGGCGGGGTCGGCGCAGTTGGGCTC"
    assert len(ranked30[0].reads) >= 5000
    assert len(ranked30[1].reads) < 100

    result, = run_isovar(variants=[variant], alignment_file=str(bam_path), nc_orf_catalog=None)
    assert len(result.sorted_protein_sequences) == 2
    p16, p14 = result.sorted_protein_sequences
    assert p16.amino_acids == "MMMGSARVAELLLLHGGAQLRRPRHSHPTRARRCPGGLPGH"
    assert "AELLLLHGGAQL" in p16.amino_acids
    assert "AELLLLHGGA" in p16.amino_acids
    assert p14.amino_acids == "HDDGQRPSGGAAAAPRRSPTAPTPPLSPDPCTTLPGRASWT"
