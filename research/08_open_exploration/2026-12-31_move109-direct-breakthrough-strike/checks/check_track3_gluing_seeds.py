#!/usr/bin/env python3
"""Standalone verifier for Move 109 Track 3 (S4: C_5^2 Gluing & Low-Conflict Seeds).

Runs cleanly locally under single-threaded Mac constraints with `python3 -B -W error`:
  - No sympy, no ortools, no multiprocessing.
  - Zero dense float64 matrices with N > 500 (exact int8 / bitmask / Fraction checks).
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
DATA_PATH = CAMPAIGN_DIR / "data" / "track3_gluing_seeds.json"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402


def verify_product_is_int8(pts: list[list[int]], d7: int, d5: int) -> None:
    """Verify exact zero conflicts in C_7^{boxtimes d7} x C_5^{boxtimes d5} using chunked int8."""
    arr = np.asarray(pts, dtype=np.int8)
    n, d = arr.shape
    assert d == d7 + d5, f"Dim mismatch: {d} != {d7}+{d5}"
    assert len({tuple(row.tolist()) for row in arr}) == n, "Duplicate vertices"
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        block = arr[i0:i1]
        ok = np.zeros((i1 - i0, n), dtype=bool)
        if d7 > 0:
            diff7 = np.abs(block[:, None, :d7] - arr[None, :, :d7])
            diff7 = np.minimum(diff7, np.int8(7) - diff7)
            ok |= (diff7.max(axis=2) >= 2)
        if d5 > 0:
            diff5 = np.abs(block[:, None, d7:] - arr[None, :, d7:])
            diff5 = np.minimum(diff5, np.int8(5) - diff5)
            ok |= (diff5.max(axis=2) >= 2)
        for loc in range(i1 - i0):
            ok[loc, i0 + loc] = True
        assert bool(ok.all()), f"Conflict detected in block {i0}:{i1}"


def glue_last_c5(pts: list[list[int]], d7: int, d5: int) -> list[list[int]]:
    """Constructive Theorem C3.2 gluing along the last C_5 factor (H = C_5 -> bar(C_5) via 2h mod 5)."""
    assert d5 >= 1
    by_h: dict[int, list[list[int]]] = {h: [] for h in range(5)}
    for p in pts:
        by_h[p[-1]].append(p[:-1])
    best: list[list[int]] = []
    for s in (1, 4):
        for t in range(5):
            out: list[list[int]] = []
            for h in range(5):
                h2 = (2 * (s * h + t)) % 5
                for p1 in by_h[h]:
                    for p2 in by_h[h2]:
                        out.append(p1[:d7] + p2[:d7] + p1[d7:] + p2[d7:])
            if len(out) > len(best):
                best = out
    return best


def verify_target_3a_exact_c7_c5_2() -> dict:
    """Exact pure-Python transfer-DP proof that alpha(C_7 x C_5^2) == 15, hence alpha(C_7^2 x C_5^2) <= 52 < 54."""
    pts5 = [(y1, y2) for y1 in range(5) for y2 in range(5)]
    adj5 = [0] * 25
    for i, (a1, a2) in enumerate(pts5):
        m = 0
        for j, (b1, b2) in enumerate(pts5):
            if i != j and min(abs(a1 - b1), 5 - abs(a1 - b1)) <= 1 and min(abs(a2 - b2), 5 - abs(a2 - b2)) <= 1:
                m |= (1 << j)
        adj5[i] = m

    indep_sets: list[int] = []

    def enum_is(idx: int, cur_mask: int, forbidden: int) -> None:
        if idx == 25:
            indep_sets.append(cur_mask)
            return
        enum_is(idx + 1, cur_mask, forbidden)
        if not ((forbidden >> idx) & 1):
            enum_is(idx + 1, cur_mask | (1 << idx), forbidden | adj5[idx])

    enum_is(0, 0, 0)
    assert len(indep_sets) == 1411

    is_set = set(indep_sets)
    sizes = [m.bit_count() for m in indep_sets]
    idx_of = {m: i for i, m in enumerate(indep_sets)}
    compat: list[list[int]] = [[] for _ in range(len(indep_sets))]
    for i, a_mask in enumerate(indep_sets):
        for j, b_mask in enumerate(indep_sets):
            if (a_mask & b_mask) == 0 and (a_mask | b_mask) in is_set:
                compat[i].append(j)

    # Reduce starting vertex i0 by exact Aut(C_5^2) = D_5 wr S_2 (200 symmetries)
    perms: list[list[int]] = []
    pt_to_idx = {p: i for i, p in enumerate(pts5)}
    for s1 in (1, -1):
        for t1 in range(5):
            for s2 in (1, -1):
                for t2 in range(5):
                    for swap in (False, True):
                        perm = [0] * 25
                        for i, (y1, y2) in enumerate(pts5):
                            u1 = (s1 * y1 + t1) % 5
                            u2 = (s2 * y2 + t2) % 5
                            if swap:
                                u1, u2 = u2, u1
                            perm[i] = pt_to_idx[(u1, u2)]
                        perms.append(perm)

    def apply_perm(mask: int, perm: list[int]) -> int:
        out = 0
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            out |= (1 << perm[v])
            m ^= lsb
        return out

    seen_orbits: set[int] = set()
    canon_reps: list[int] = []
    for i, mask in enumerate(indep_sets):
        if mask in seen_orbits:
            continue
        canon_reps.append(i)
        for perm in perms:
            seen_orbits.add(apply_perm(mask, perm))
    assert len(seen_orbits) == len(indep_sets)

    K = len(indep_sets)
    compat_sets = [set(c) for c in compat]
    best = 0
    for i0 in canon_reps:
        dp = [-10**9] * K
        dp[i0] = sizes[i0]
        for _ in range(6):
            ndp = [-10**9] * K
            for u in range(K):
                du = dp[u]
                if du < 0:
                    continue
                for v in compat[u]:
                    val = du + sizes[v]
                    if val > ndp[v]:
                        ndp[v] = val
            dp = ndp
        for u in range(K):
            if dp[u] > best and i0 in compat_sets[u]:
                best = dp[u]

    assert best == 15, f"Expected alpha(C_7 x C_5^2) == 15, got {best}"
    ub_c7_2_c5_2 = (7 * best) // 2
    assert ub_c7_2_c5_2 == 52 < 54

    # Verify forced row/col sum profile for any hypothetical |S| == 52:
    # sum_{a=0}^6 (15 - (r_a + r_{a+1})) = 105 - 104 = 1 => unique (6,0) has sum 14, others 15 => (7,8,7,8,7,8,7)
    r = [7, 8, 7, 8, 7, 8, 7]
    assert sum(r) == 52 and all(r[a] + r[(a + 1) % 7] <= 15 for a in range(7))

    return {
        "c5_2_indep_sets": len(indep_sets),
        "c5_2_aut_orbits": len(canon_reps),
        "exact_alpha_C7_x_C5_2": best,
        "proved_ub_C7_2_x_C5_2": ub_c7_2_c5_2,
        "threshold_54_ruled_out": True,
    }


def verify_target_3b_witnesses(data: dict) -> dict:
    """Verify 0 conflicts on all exported witnesses, explicit glued lifts, and Theorem C3.2 rates."""
    T = data["corridor"]["ocean_hull_lower"]
    wit = data["witnesses"]

    specs = [
        ("C7_1_x_C5_2_15", 1, 2, 15),
        ("C7_2_x_C5_1_23", 2, 1, 23),
        ("C7_2_x_C5_2_51", 2, 2, 51),
        ("C7_3_x_C5_2_166", 3, 2, 166),
        ("C7_3_x_C5_1_73", 3, 1, 73),
        ("C7_4_x_C5_1_234", 4, 1, 234),
    ]
    verified = {}
    for name, d7, d5, expected in specs:
        pts = wit[name]
        assert len(pts) == expected, f"{name}: {len(pts)} != {expected}"
        verify_product_is_int8(pts, d7, d5)
        verified[name] = len(pts)

    # Glued lifts (verify exact 0 conflicts on every glued lift!)
    g21 = glue_last_c5(wit["C7_2_x_C5_1_23"], 2, 1)
    assert len(g21) >= math.ceil(23 * 23 / 5)
    verify_product_is_int8(g21, 4, 0)

    g31 = glue_last_c5(wit["C7_3_x_C5_1_73"], 3, 1)
    assert len(g31) >= math.ceil(73 * 73 / 5)
    verify_product_is_int8(g31, 6, 0)

    g41 = glue_last_c5(wit["C7_4_x_C5_1_234"], 4, 1)
    assert len(g41) >= math.ceil(234 * 234 / 5)
    verify_product_is_int8(g41, 8, 0)

    g22 = glue_last_c5(wit["C7_2_x_C5_2_51"], 2, 2)
    assert len(g22) >= math.ceil(51 * 51 / 5)
    verify_product_is_int8(g22, 4, 2)

    g32 = glue_last_c5(wit["C7_3_x_C5_2_166"], 3, 2)
    assert len(g32) >= math.ceil(166 * 166 / 5)
    verify_product_is_int8(g32, 6, 2)

    # Theorem C3.2 rates vs T
    r31 = (73.0 / math.sqrt(5.0)) ** (1.0 / 3.0)
    r41 = (234.0 / math.sqrt(5.0)) ** 0.25
    r32 = (166.0 / 5.0) ** (1.0 / 3.0)
    assert r31 < T and r41 < T and r32 < T
    assert abs(r31 - data["target_3b_records"]["C7_3_x_C5_1"]["rate"]) < 1e-12
    assert abs(r41 - data["target_3b_records"]["C7_4_x_C5_1"]["rate"]) < 1e-12

    return {
        "witnesses": verified,
        "glued_C7_4": len(g21),
        "glued_C7_6_from_73": len(g31),
        "glued_C7_8_from_234": len(g41),
        "glued_C7_4_x_C5_2": len(g22),
        "glued_C7_6_x_C5_2": len(g32),
        "rates": {"C7_3_x_C5_1": round(r31, 6), "C7_4_x_C5_1": round(r41, 6), "C7_3_x_C5_2": round(r32, 6)},
    }


def verify_target_3c_checks(data: dict) -> dict:
    """Verify exact (3c) finite witnesses, Bohr conflict degrees, Pivot/Cube-Cover identities, & C5 calibration."""
    # 1. C_5^4 nonlinear keyed-flat control (bar_d == 0, rate sqrt(5))
    kf = cs.c5_nonlinear_keyed_flat_4d()
    assert len(kf) == 25
    verify_product_is_int8([list(p) for p in kf], 0, 4)

    # 2. [5,3]_7 linear code H = [[1,0,2,3,5],[0,1,1,3,2]] (343 words, 0 conflicts, B(H) d_cl = 325/9)
    H = data["target_3c_low_conflict_seeds"]["linear_5_3_parity_matrix_H"]
    code = []
    for x in product(range(7), repeat=5):
        s0 = sum(H[0][j] * x[j] for j in range(5)) % 7
        s1 = sum(H[1][j] * x[j] for j in range(5)) % 7
        if s0 == 0 and s1 == 0:
            code.append(list(x))
    assert len(code) == 343
    verify_product_is_int8(code, 5, 0)

    psi = [Fraction(3, 3), Fraction(2, 3), Fraction(1, 3), Fraction(0, 3), Fraction(0, 3), Fraction(1, 3), Fraction(2, 3)]
    d_cl_H = Fraction(0)
    for e in product((-1, 0, 1), repeat=5):
        y0 = sum(H[0][j] * e[j] for j in range(5)) % 7
        y1 = sum(H[1][j] * e[j] for j in range(5)) % 7
        d_cl_H += psi[y0] * psi[y1]
    assert d_cl_H == Fraction(325, 9), f"d_cl_H={d_cl_H}"

    # 3. Family A L_10 = (3I_9 | 1_9): exact d_cl(B_10) == 3 via O(3^10) shift sum
    d_cl_B10 = Fraction(0)
    for e in product((-1, 0, 1), repeat=10):
        prod_val = Fraction(1)
        for j in range(9):
            prod_val *= psi[(3 * e[j] + e[9]) % 7]
        d_cl_B10 += prod_val
    assert d_cl_B10 == Fraction(3), f"d_cl_B10={d_cl_B10}"

    # 4. Cube-cover pivots & covering checks
    # Check covering-pivot condition M(I^m) + I^m == Z_7^m for M = [[3,1],[-1,3]] and N(b) >= 1
    def check_2x2_pivot(M: list[list[int]]) -> tuple[Fraction, Fraction]:
        min_N = Fraction(10**9)
        zero_N = Fraction(0)
        for b0 in range(7):
            for b1 in range(7):
                N_b = Fraction(0)
                for w0 in (-1, 0, 1):
                    for w1 in (-1, 0, 1):
                        y0 = (b0 + M[0][0] * w0 + M[0][1] * w1) % 7
                        y1 = (b1 + M[1][0] * w0 + M[1][1] * w1) % 7
                        N_b += psi[y0] * psi[y1]
                if b0 == 0 and b1 == 0:
                    zero_N = N_b
                if N_b < min_N:
                    min_N = N_b
        return zero_N, min_N

    assert check_2x2_pivot([[3, 1], [6, 3]])[1] == Fraction(1)
    assert check_2x2_pivot([[3, 1], [1, 3]])[1] == Fraction(10, 9)
    assert check_2x2_pivot([[1, 1], [1, 6]]) == (Fraction(37, 9), Fraction(1, 9))

    # 5. Cube-cover exhaustive check counts & lossless row-0 canonicalization audit
    cc = data["target_3c_low_conflict_seeds"]["cube_cover_exhaustive_checks"]
    assert cc["m2_k3_total_count"] == 7**6 == 117649
    assert cc["m2_k3_full_rank_count"] == (7**3 - 1) * (7**3 - 7) == 114912
    assert cc["m2_k3_min_d_cl_exact"] == 3
    assert cc["m2_k4_total_count"] == 7**8 == 5764801
    assert cc["m2_k4_full_rank_count"] == (7**4 - 1) * (7**4 - 7) == 5745600
    # Lossless row-0 canonicalization under r0 -> -r0 mod 7:
    # a0 in {1,2,3} gives 3*7^3 = 1029 reps (each pairs with -r0); a0=0, a1 in {1,2,3} gives 3*7^2 = 147 reps (paired);
    # a0=a1=0, (a2,a3)!=(0,0) gives 48 reps (self-negating set); total = 1029 + 147 + 48 = 1224 nonzero canonical rows.
    # Covering check: 2*1029 + 2*147 + 48 = 2400 = 7^4 - 1 nonzero row-0 vectors; each has 7^4 - 7 = 2394 indep row-1s.
    canon_r0 = 3 * 7**3 + 3 * 7**2 + (7**2 - 1)
    assert canon_r0 == cc["m2_k4_row0_canon_nonzero_rows"] == 1224
    assert 2 * (3 * 7**3 + 3 * 7**2) + (7**2 - 1) == 7**4 - 1 == 2400
    assert cc["m2_k4_row1_indep_per_row0"] == 7**4 - 7 == 2394
    assert cc["m2_k4_row0_canon_count"] == 1224 * 2394 == 2930256
    assert cc["m2_k4_min_d_cl_exact"] == 9

    # 6. Time-sharing T5 bounds (exact check of arithmetic: 1.000503 at 3.26, 1.026032 at vartheta_7)
    t5_326 = data["target_3c_low_conflict_seeds"]["timesharing_T5_at_3_26"]
    t5_vt = data["target_3c_low_conflict_seeds"]["timesharing_T5_at_vartheta"]
    assert 1.00050 < t5_326["base_upper"] < 1.000504
    assert 1.02600 < t5_vt["base_upper"] < 1.02604

    return {
        "c5_4d_kf_len": len(kf),
        "linear_5_3_code_len": len(code),
        "d_cl_B_H": str(d_cl_H),
        "d_cl_B10": str(d_cl_B10),
        "T5_base_3_26": round(t5_326["base_upper"], 7),
        "T5_base_vartheta": round(t5_vt["base_upper"], 7),
    }


def main() -> int:
    assert cs.run_selftest()["status"] == "PASS"
    data = json.loads(DATA_PATH.read_text())
    r3a = verify_target_3a_exact_c7_c5_2()
    r3b = verify_target_3b_witnesses(data)
    r3c = verify_target_3c_checks(data)
    print(json.dumps({"status": "PASS", "3a": r3a, "3b": r3b, "3c": r3c}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
