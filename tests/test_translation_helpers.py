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

import pytest

from isovar.translation_helpers import find_mutant_amino_acid_interval


@pytest.mark.parametrize("codon_offset", [0, 1, 7])
@pytest.mark.parametrize("frame", range(3))
@pytest.mark.parametrize("n_ref,n_alt", [
    (n_ref, n_alt)
    for n_ref in range(10)
    for n_alt in range(10)
    if n_ref or n_alt
])
def test_mutation_interval_covers_affected_codons(codon_offset, frame, n_ref, n_alt):
    """#208: enumerate codons, independently of the interval arithmetic.

    Cover substitutions, insertions, deletions and delins at every codon
    position, including incomplete leading codons and untranslated prefixes.
    """
    coding_prefix_length = 12 + frame
    variant_start = codon_offset + coding_prefix_length
    cdna = "T" * codon_offset + "A" * coding_prefix_length + "C" * n_alt + "G" * 36
    n_amino_acids = (len(cdna) - codon_offset) // 3
    frameshift = (n_alt - n_ref) % 3 != 0

    if frameshift:
        expected_end = n_amino_acids
    else:
        affected_codons = {
            (coding_prefix_length + i) // 3 for i in range(n_alt)
        }
        # An in-frame deletion either joins two partial codons into one
        # affected codon, or leaves a zero-width junction between codons.
        if not n_alt and frame:
            affected_codons.add(coding_prefix_length // 3)
        expected_end = max(affected_codons) + 1 if affected_codons else 4

    assert find_mutant_amino_acid_interval(
        cdna_sequence=cdna,
        cdna_first_codon_offset=codon_offset,
        cdna_variant_start_offset=variant_start,
        cdna_variant_end_offset=variant_start + n_alt,
        n_ref=n_ref,
        n_amino_acids=n_amino_acids,
    ) == (4, expected_end, frameshift)


def test_pre_codon_and_straddling_exon_boundary_variant_intervals():
    """#1020: Variants before or straddling cdna_first_codon_offset never mark wild-type codons mutant."""
    # Phase-1 exon pos-2 SNV: cdna = "AA" + "GGGAAA" (offset_to_first_complete_codon=2, variant=[1, 2)).
    # Variant base sits wholly before the first complete codon -> 0 mutant codons in local translation.
    assert find_mutant_amino_acid_interval(
        cdna_sequence="AAGGGAAA",
        cdna_first_codon_offset=2,
        cdna_variant_start_offset=1,
        cdna_variant_end_offset=2,
        n_ref=1,
        n_amino_acids=2,
    ) == (0, 0, False)

    # Straddling 4-bp non-frameshift MNV [1, 5) with offset=2: only 3 bases [2, 5) enter codon 0.
    assert find_mutant_amino_acid_interval(
        cdna_sequence="ACCCCTTTAAA",
        cdna_first_codon_offset=2,
        cdna_variant_start_offset=1,
        cdna_variant_end_offset=5,
        n_ref=4,
        n_amino_acids=3,
    ) == (0, 1, False)

    # Straddling 2-bp non-frameshift MNV [1, 3) with offset=2: base 2 enters codon 0.
    assert find_mutant_amino_acid_interval(
        cdna_sequence="ACCGGAAA",
        cdna_first_codon_offset=2,
        cdna_variant_start_offset=1,
        cdna_variant_end_offset=3,
        n_ref=2,
        n_amino_acids=2,
    ) == (0, 1, False)

    # Pre-codon 1-bp deletion [1, 1) with n_ref=1 IS a frameshift: all translated codons shift frame.
    assert find_mutant_amino_acid_interval(
        cdna_sequence="AGGGAAA",
        cdna_first_codon_offset=2,
        cdna_variant_start_offset=1,
        cdna_variant_end_offset=1,
        n_ref=1,
        n_amino_acids=1,
    ) == (0, 1, True)

    # Upstream premature stop before a downstream frameshift never produces an inverted interval.
    assert find_mutant_amino_acid_interval(
        cdna_sequence="ATGTAAGGGCCC",
        cdna_first_codon_offset=0,
        cdna_variant_start_offset=9,
        cdna_variant_end_offset=10,
        n_ref=0,
        n_amino_acids=1,
    ) == (3, 3, True)
