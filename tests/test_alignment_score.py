# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

from isovar.alignment_score import alignment_score

def test_alignment_score_same_strings():
    assert alignment_score("", "") == 0
    assert alignment_score("a", "a") == 0
    assert alignment_score("WUZZLE", "WUZZLE") == 0

def test_alignment_score_strings_of_different_length():
    assert alignment_score("ab", "a") == 1
    assert alignment_score("a", "ab") == 1
    assert alignment_score("WUZZLE", "WUZZLE?") == 1
    assert alignment_score("SNUZZLE", "UZZLE") == 2


def test_alignment_score_totally_different_strings():
    assert alignment_score("", "a") == 1
    assert alignment_score("", "ab") == 2
    assert alignment_score("WUZZLE", "HEAVY") == 6
    assert alignment_score("DOG", "CATCATCAT") == 9
    assert alignment_score("a", "") == 1
    assert alignment_score("ab", "") == 2
    assert alignment_score("WUZZLE", "HEAVY") == 6
    assert alignment_score("CATCATCAT", "DOG") == 9


def test_alignment_min_subsequence_length():
    # if matching subsequence isn't long enough then misalignment score
    # will be sum of two sequence lengths
    assert alignment_score("aaa", "aaa", min_subsequence_length=10) == 6


def test_alignment_score_matches_brute_force_reference():
    import random

    def brute_force(a, b, min_subsequence_length=1):
        n_a, n_b = len(a), len(b)
        if n_a > n_b:
            a, b = b, a
            n_a, n_b = n_b, n_a
        best = n_a + n_b
        for start_a in range(n_a - min_subsequence_length + 1):
            for end_a in range(start_a + min_subsequence_length, n_a + 1):
                sub_a = a[start_a:end_a]
                n_sub = len(sub_a)
                for start_b in range(n_b - n_sub + 1):
                    sub_b = b[start_b : start_b + n_sub]
                    mismatches = sum(x != y for x, y in zip(sub_a, sub_b))
                    score = (n_a - n_sub) + (n_b - n_sub) + mismatches
                    if score < best:
                        best = score
        return best

    rng = random.Random(42)
    alphabet = "ACDEF"
    for _ in range(200):
        a = "".join(rng.choices(alphabet, k=rng.randint(0, 12)))
        b = "".join(rng.choices(alphabet, k=rng.randint(0, 14)))
        for min_len in (1, 2, 4, 8):
            assert alignment_score(a, b, min_subsequence_length=min_len) == brute_force(
                a, b, min_subsequence_length=min_len
            )


def test_alignment_score_long_sv_protein_sequences():
    # Regression for #968: full-length SV/fusion proteins (~1,000 aa) previously
    # hung inside the O(N^4) quadruple loop during IsovarResult.to_record().
    base = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIA" * 15)[:1000]
    assert "C" not in base
    mutated = base[:400] + "CCCCCC" + base[406:]
    assert alignment_score(base, mutated) == 6
    assert alignment_score(base, base) == 0
    assert alignment_score(base[50:], base[:-30]) == 80
    # Left-shifted overlap with internal mismatches exercising both NumPy flanks.
    shifted = "CCCCC" + mutated[:-10]
    assert alignment_score(base, shifted) == 5 + 10 + 6
    # Worst-case non-matching 1,000-aa pair exercising all diagonals without early exit.
    assert alignment_score("A" * 1000, "C" * 1000) == 1000
    # Non-ASCII fallback path above the 64-char threshold.
    uni_a = "αβγδε" * 20
    uni_b = "αβγδε" * 10 + "Ωβγδε" + "αβγδε" * 9
    assert alignment_score(uni_a, uni_b) == 1
