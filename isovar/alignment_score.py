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


"""
Sequence alignment helpers
"""

import numpy as np


def alignment_score(a, b, min_subsequence_length=1):
    """
    Number of mismatches between two input sequences, allowing
    for trimming of ends of sequences but not insertions or deletions
    within the sequences. Number of trimmed amino acids from each sequence
    count toward the mismatch total.

    Parameters
    ----------
    a : str

    b : str

    min_subsequence_length : int
        Only consider subsequences which are at least this long.

    Returns
    -------
    int
    """
    n_a = len(a)
    n_b = len(b)

    # Swap so `a` is the shorter (or equal-length) sequence.
    if n_a > n_b:
        a, b = b, a
        n_a, n_b = n_b, n_a

    total_len = n_a + n_b
    min_len = max(1, min_subsequence_length)
    if n_a == 0 or min_len > n_a:
        return total_len

    # Lower bound is n_b - n_a, achieved whenever `a` is an exact substring of `b`.
    if a in b:
        return n_b - n_a

    # For any fixed diagonal offset d = start_b - start_a, extending an aligned
    # subsequence by 1 residue reduces (n_trimmed_a + n_trimmed_b) by 2 while
    # adding at most 1 mismatch (net change -2 or -1). Thus the optimal
    # subsequence on any diagonal with maximal overlap >= min_len is always the
    # full maximal overlap on that diagonal.
    #
    # Visit diagonals in non-increasing order of overlap length so branch-and-bound
    # can stop once no remaining diagonal can beat `best_score`.
    use_numpy = n_b > 64 and a.isascii() and b.isascii()
    arr_a = np.frombuffer(a.encode("ascii"), dtype=np.uint8) if use_numpy else None
    arr_b = np.frombuffer(b.encode("ascii"), dtype=np.uint8) if use_numpy else None

    best_score = total_len
    max_shift = n_a - min_len

    # 1. Full-length overlaps: d in [0, n_b - n_a], overlap == n_a.
    full_trim = n_b - n_a
    for d in range(n_b - n_a + 1):
        if arr_a is not None and arr_b is not None:
            mismatches = int(np.count_nonzero(arr_a != arr_b[d : d + n_a]))
        else:
            mismatches = sum(
                a_char != b_char
                for a_char, b_char in zip(a, b[d : d + n_a])
            )
        score = full_trim + mismatches
        if score < best_score:
            best_score = score

    # 2. Shrinking overlaps on both flanks: shift k = 1 .. n_a - min_len.
    # Both d = -k and d = (n_b - n_a) + k have identical overlap length (n_a - k)
    # and minimum possible score (total_len - 2 * overlap).
    for k in range(1, max_shift + 1):
        overlap = n_a - k
        min_possible = total_len - 2 * overlap
        if min_possible >= best_score:
            break

        # Left flank: d = -k -> a[k : k + overlap] vs b[0 : overlap]
        if arr_a is not None and arr_b is not None:
            mismatches_left = int(np.count_nonzero(arr_a[k:] != arr_b[:overlap]))
        else:
            mismatches_left = sum(
                a_char != b_char
                for a_char, b_char in zip(a[k:], b[:overlap])
            )
        score_left = min_possible + mismatches_left
        if score_left < best_score:
            best_score = score_left

        # Right flank: d = (n_b - n_a) + k -> a[0 : overlap] vs b[n_b - overlap :]
        start_b = n_b - overlap
        if arr_a is not None and arr_b is not None:
            mismatches_right = int(np.count_nonzero(arr_a[:overlap] != arr_b[start_b:]))
        else:
            mismatches_right = sum(
                a_char != b_char
                for a_char, b_char in zip(a[:overlap], b[start_b:])
            )
        score_right = min_possible + mismatches_right
        if score_right < best_score:
            best_score = score_right

    return best_score
