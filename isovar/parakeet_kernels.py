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

"""Optional Parakeet-compiled CIGAR coalescing, locus projection, and allele kernels (#1088).

Imported lazily only when the optional ``parakeet`` package (>=2.3) is installed.
Every kernel operates over canonical NumPy arrays from
``parakeet.alignment.AlignmentBatch`` / ``CigarGeometry`` using ``parakeet.jit``
and ``parakeet.parfor`` so core CIGAR walks, overlap checks, splice-skip tests,
and locus query-span projections execute in compiled native code.
"""

from __future__ import annotations

import importlib
from typing import Any

import numpy as np

_parakeet: Any = importlib.import_module("parakeet")
jit = _parakeet.jit
parfor = _parakeet.parfor


@jit
def coalesce_blocks_count(blk_offs, blk_qs, blk_qe, blk_rs, blk_re):
    """Count coalesced contiguous aligned blocks per read (merging adjacent M/=/X ops)."""
    n = len(blk_offs) - 1
    out = np.empty(n, dtype=np.int64)

    def row_fn(row):
        b0 = blk_offs[row]
        b1 = blk_offs[row + 1]
        c = np.int64(0)
        has_prev = False
        prev_qe = np.int64(0)
        prev_re = np.int64(0)
        for bi in range(b0, b1):
            cur_qs = blk_qs[bi]
            cur_qe = blk_qe[bi]
            cur_rs = blk_rs[bi]
            cur_re = blk_re[bi]
            if cur_qe <= cur_qs:
                continue
            if has_prev and prev_qe == cur_qs and prev_re == cur_rs:
                prev_qe = cur_qe
                prev_re = cur_re
            else:
                c += 1
                has_prev = True
                prev_qe = cur_qe
                prev_re = cur_re
        out[row] = c

    parfor(row_fn, n)
    return out


@jit
def coalesce_blocks_fill(blk_offs, blk_qs, blk_qe, blk_rs, blk_re, out_offs):
    """Fill coalesced contiguous (query_start, query_end, ref_start, ref_end) block arrays."""
    n = len(blk_offs) - 1
    total = out_offs[n]
    out_qs = np.empty(total, dtype=np.int64)
    out_qe = np.empty(total, dtype=np.int64)
    out_rs = np.empty(total, dtype=np.int64)
    out_re = np.empty(total, dtype=np.int64)

    def row_fn(row):
        b0 = blk_offs[row]
        b1 = blk_offs[row + 1]
        op = out_offs[row]
        has_prev = False
        prev_qs = np.int64(0)
        prev_qe = np.int64(0)
        prev_rs = np.int64(0)
        prev_re = np.int64(0)
        for bi in range(b0, b1):
            cur_qs = blk_qs[bi]
            cur_qe = blk_qe[bi]
            cur_rs = blk_rs[bi]
            cur_re = blk_re[bi]
            if cur_qe <= cur_qs:
                continue
            if has_prev and prev_qe == cur_qs and prev_re == cur_rs:
                prev_qe = cur_qe
                prev_re = cur_re
            else:
                if has_prev:
                    out_qs[op] = prev_qs
                    out_qe[op] = prev_qe
                    out_rs[op] = prev_rs
                    out_re[op] = prev_re
                    op += 1
                prev_qs = cur_qs
                prev_qe = cur_qe
                prev_rs = cur_rs
                prev_re = cur_re
                has_prev = True
        if has_prev:
            out_qs[op] = prev_qs
            out_qe[op] = prev_qe
            out_rs[op] = prev_rs
            out_re[op] = prev_re

    parfor(row_fn, n)
    return out_qs, out_qe, out_rs, out_re


@jit
def project_isovar_loci_count(
    eligible,
    ref_start,
    ref_end,
    blk_offs,
    blk_rs,
    blk_re,
    locus_starts,
    locus_ends,
):
    """Count (read, locus) hits whose aligned blocks overlap ``[max(0, ls-1), le+1)``."""
    n = len(ref_start)
    nl = len(locus_starts)
    counts = np.empty(n, dtype=np.int64)

    def row_fn(row):
        counts[row] = np.int64(0)
        if not eligible[row]:
            return
        rs = ref_start[row]
        re = ref_end[row]
        b0 = blk_offs[row]
        b1 = blk_offs[row + 1]
        if rs < 0 or re <= rs or b0 >= b1:
            return
        c = np.int64(0)
        for li in range(nl):
            ls = locus_starts[li]
            le = locus_ends[li]
            v_before = ls - 1 if ls > 0 else np.int64(0)
            v_after = le + 1
            if rs >= v_after or re <= v_before:
                continue
            ov = False
            for bi in range(b0, b1):
                brs = blk_rs[bi]
                if brs >= v_after:
                    break
                if blk_re[bi] > v_before:
                    ov = True
                    break
            if ov:
                c += 1
        counts[row] = c

    parfor(row_fn, n)
    return counts


@jit
def project_isovar_loci_fill(
    eligible,
    ref_start,
    ref_end,
    blk_offs,
    blk_qs,
    blk_qe,
    blk_rs,
    blk_re,
    jnc_offs,
    jnc_rs,
    jnc_re,
    ins_offs,
    ins_rp,
    ins_qs,
    ins_qe,
    locus_starts,
    locus_ends,
    hit_offs,
    max_bp_shift,
):
    """Project eligible reads onto loci with exact Isovar splice-skip and span semantics."""
    n = len(ref_start)
    nl = len(locus_starts)
    total = hit_offs[n]
    out_read = np.empty(total, dtype=np.int64)
    out_locus = np.empty(total, dtype=np.int64)
    out_ov_splice = np.empty(total, dtype=np.bool_)
    out_ev_skip = np.empty(total, dtype=np.bool_)
    out_qs = np.empty(total, dtype=np.int64)
    out_qe = np.empty(total, dtype=np.int64)
    out_missing = np.empty(total, dtype=np.bool_)
    out_ins_qs = np.empty(total, dtype=np.int64)
    out_ins_qe = np.empty(total, dtype=np.int64)

    def row_fn(row):
        h0 = hit_offs[row]
        h1 = hit_offs[row + 1]
        if h0 >= h1 or not eligible[row]:
            return
        rs = ref_start[row]
        re = ref_end[row]
        b0 = blk_offs[row]
        b1 = blk_offs[row + 1]
        j0 = jnc_offs[row]
        j1 = jnc_offs[row + 1]
        i0 = ins_offs[row]
        i1 = ins_offs[row + 1]
        hp = h0
        for li in range(nl):
            ls = locus_starts[li]
            le = locus_ends[li]
            v_before = ls - 1 if ls > 0 else np.int64(0)
            v_after = le + 1
            if rs >= v_after or re <= v_before:
                continue
            ov = False
            for bi in range(b0, b1):
                brs = blk_rs[bi]
                if brs >= v_after:
                    break
                if blk_re[bi] > v_before:
                    ov = True
                    break
            if not ov:
                continue

            is_ins = ls == le
            ov_splice = False
            ev_skip = False
            for ji in range(j0, j1):
                js = jnc_rs[ji]
                je = jnc_re[ji]
                if is_ins:
                    if js <= ls and ls <= je:
                        ov_splice = True
                else:
                    if ls < je and le > js:
                        ov_splice = True
                    d_s = js - ls if js >= ls else ls - js
                    d_e = je - le if je >= le else le - je
                    if d_s <= max_bp_shift and d_e <= max_bp_shift:
                        ev_skip = True

            qs = np.int64(-1)
            qe = np.int64(-1)
            missing = False
            ins_s = np.int64(-1)
            ins_e = np.int64(-1)

            if not ov_splice:
                if is_ins:
                    for ii in range(i0, i1):
                        if ins_rp[ii] == ls:
                            if ins_s < 0:
                                ins_s = ins_qs[ii]
                            ins_e = ins_qe[ii]
                    if ins_s >= 0:
                        qs = ins_s
                        qe = ins_e
                    else:
                        before = np.int64(-1)
                        after = np.int64(-1)
                        target_b = ls - 1
                        for bi in range(b0, b1):
                            brs = blk_rs[bi]
                            bre = blk_re[bi]
                            if brs <= target_b and target_b < bre:
                                before = blk_qs[bi] + (target_b - brs)
                            if brs <= ls and ls < bre:
                                after = blk_qs[bi] + (ls - brs)
                            if brs > ls:
                                break
                        if before >= 0 and after == before + 1:
                            qs = after
                            qe = after
                else:
                    s_pos = np.int64(-1)
                    prev_s = np.int64(-1)
                    e_pos = np.int64(-1)
                    prev_e = np.int64(-1)
                    t_sm1 = ls - 1
                    t_em1 = le - 1
                    for bi in range(b0, b1):
                        brs = blk_rs[bi]
                        bre = blk_re[bi]
                        if brs > le:
                            break
                        if brs <= t_sm1 and t_sm1 < bre:
                            prev_s = blk_qs[bi] + (t_sm1 - brs)
                        if brs <= ls and ls < bre:
                            s_pos = blk_qs[bi] + (ls - brs)
                        if brs <= t_em1 and t_em1 < bre:
                            prev_e = blk_qs[bi] + (t_em1 - brs)
                        if brs <= le and le < bre:
                            e_pos = blk_qs[bi] + (le - brs)
                    if s_pos >= 0:
                        qs = s_pos
                    elif prev_s >= 0:
                        qs = prev_s + 1
                    else:
                        missing = True
                    if not missing:
                        if e_pos >= 0:
                            qe = e_pos
                        elif prev_e >= 0:
                            qe = prev_e + 1
                        else:
                            missing = True
                    if missing:
                        qs = np.int64(-1)
                        qe = np.int64(-1)

            out_read[hp] = row
            out_locus[hp] = li
            out_ov_splice[hp] = ov_splice
            out_ev_skip[hp] = ev_skip
            out_qs[hp] = qs
            out_qe[hp] = qe
            out_missing[hp] = missing
            out_ins_qs[hp] = ins_s
            out_ins_qe[hp] = ins_e
            hp += 1

    parfor(row_fn, n)
    return (
        out_read,
        out_locus,
        out_ov_splice,
        out_ev_skip,
        out_qs,
        out_qe,
        out_missing,
        out_ins_qs,
        out_ins_qe,
    )


@jit
def classify_decoded_alleles(
    locus_idx,
    valid_mask,
    base_vals,
    base_offs,
    ref_vals,
    ref_offs,
    alt_vals,
    alt_offs,
):
    """Classify decoded ASCII allele slices into -1 (unresolved), 0 (REF), 1 (ALT), 2 (OTHER)."""
    m = len(locus_idx)
    out = np.empty(m, dtype=np.int8)

    def row_fn(k):
        if not valid_mask[k]:
            out[k] = np.int8(-1)
            return
        li = locus_idx[k]
        b0 = base_offs[k]
        b1 = base_offs[k + 1]
        blen = b1 - b0

        r0 = ref_offs[li]
        r1 = ref_offs[li + 1]
        if blen == (r1 - r0):
            eq_ref = True
            for j in range(blen):
                bv = base_vals[b0 + j]
                if bv >= 97 and bv <= 122:
                    bv = bv - np.uint8(32)
                if bv != ref_vals[r0 + j]:
                    eq_ref = False
                    break
            if eq_ref:
                out[k] = np.int8(0)
                return

        a0 = alt_offs[li]
        a1 = alt_offs[li + 1]
        if blen == (a1 - a0):
            eq_alt = True
            for j in range(blen):
                bv = base_vals[b0 + j]
                if bv >= 97 and bv <= 122:
                    bv = bv - np.uint8(32)
                if bv != alt_vals[a0 + j]:
                    eq_alt = False
                    break
            if eq_alt:
                out[k] = np.int8(1)
                return

        out[k] = np.int8(2)

    parfor(row_fn, m)
    return out
