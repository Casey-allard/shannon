#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Independent Zero-Shared-Code Verifier Audit (`formal-verifier-22`).

ZERO imports from any worker script (`wa_*`, `wb_*`, `wc_*`, `wd_*`).
Reconstructs every graph, exact number-field certificate (`Q(y)` with `y = 2 cos(pi/7)`),
LP/CP-SAT/SAT proof, witness independence / fiber / Fourier spectrum / waveguide membership,
and workspace hygiene check completely from scratch using only Python stdlib + NumPy/SciPy/
OR-Tools/PySAT.
"""

from __future__ import annotations

import glob
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Cadical195
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = "/home/callard/shannon"
C1_DIR = f"{ROOT}/research/02_discovery_stages/stage22/cycle1"
LEAN_FILE = f"{ROOT}/research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean"

RESULTS: list[dict] = []


def rec(tag: str, name: str, ok: bool, detail: str) -> None:
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] [{tag}] {name}: {detail}", flush=True)
    RESULTS.append({"tag": tag, "name": name, "ok": bool(ok), "detail": detail})


# =============================================================================
# Core Independent Primitives (Zero Worker Code)
# =============================================================================

def c7_adj_tuple(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        diff = (a - b) % 7
        if diff not in (0, 1, 6):
            return False
    return True


def verify_c7_pow_is(pts: list[tuple[int, ...]], d: int) -> tuple[bool, str]:
    if not pts:
        return False, "empty"
    if any(len(p) != d or any(not (0 <= c < 7) for c in p) for p in pts):
        return False, "bad coordinates"
    uniq = set(pts)
    if len(uniq) != len(pts):
        return False, f"duplicates: {len(pts) - len(uniq)}"
    # Fast hash-grid neighbor check: for each p, check all 3^d - 1 neighbors if 3^d <= |S|, else pairwise.
    n = len(pts)
    if 3**d <= n * 2:
        for p in uniq:
            for delta in product((-1, 0, 1), repeat=d):
                if not any(delta):
                    continue
                q = tuple((p[i] + delta[i]) % 7 for i in range(d))
                if q in uniq:
                    return False, f"edge found: {p} ~ {q}"
    else:
        arr = np.array(pts, dtype=np.int8)
        for i in range(n):
            diff = (arr[i + 1 :] - arr[i]) % 7
            near = (diff == 0) | (diff == 1) | (diff == 6)
            if np.any(np.all(near, axis=1)):
                return False, f"edge found at index {i}"
    return True, f"M={n}, 0 edges, 0 dupes"


def fiber_profile(pts: list[tuple[int, ...]], d: int) -> tuple[list[int], list[int]]:
    """Return (max_fiber_by_axis, triples_by_axis)."""
    max_f, triples = [], []
    for ax in range(d):
        cnt = Counter(p[:ax] + p[ax + 1 :] for p in pts)
        max_f.append(max(cnt.values()))
        triples.append(sum(1 for v in cnt.values() if v >= 3))
    return max_f, triples


def lovasz_weight_deltas(pts: list[tuple[int, ...]], d: int) -> list[float]:
    """Compute exact Lovasz weight-w Fourier leakage Delta_w = (1/M) sum_{k in B_d, wt=w} w_k |hat 1_S(k)|^2."""
    M = len(pts)
    c1 = math.cos(math.pi / 7.0)
    lam = [1.0, (c1 + math.cos(6 * math.pi / 7.0)) / (1.0 + c1), (c1 + math.cos(12 * math.pi / 7.0)) / (1.0 + c1)]
    # In exact 1D Lovasz optimal kernel q^*(x) = theta * p^*(x):
    # hat q^*(0) = theta, hat q^*(+-1) = 0, hat q^*(+-2) = 0, hat q^*(+-3) = 7 * cos(pi/7) / (1 + cos(pi/7))?
    # Better: compute exact 7-point DFT of q^*(x) = (cos(pi/7) + cos(6 pi x / 7)) / (1 + cos(pi/7))!
    q1 = np.array([(c1 + math.cos(6 * math.pi * x / 7.0)) / (1.0 + c1) for x in range(7)], dtype=np.float64)
    # Wait: p*(x) = (c1 + cos(6pi x/7))/(7 c1), theta = 7 c1 / (1 + c1), so q*(x) = theta * p*(x) = (c1 + cos(6pi x/7))/(1+c1).
    # Wait: q*(0) = (c1+1)/(1+c1) = 1, q*(+-1) = (c1 + cos(6pi/7))/(1+c1) = 0!
    # Check DFT of q1: hat_q1(k) = sum_x q1(x) e^{-2pi i k x / 7}
    # For k = 0: sum q1 = theta. For k = +-1, +-2: hat_q1 = 0! For k = +-3: hat_q1 = 7/(2(1+c1))!
    # No! Wait: Delta_w is defined using the PRIMAL Lovasz theta dual sum:
    # theta^d - M = (1/M) * (1/7^d) * sum_{k != 0} (hat q^{* otimes d})(k) * |hat 1_S(k)|^2 ?
    # Let's check exact Parseval for q* = theta * p*:
    # sum_{x, y in S} q*(x - y) = M * q*(0) = M (since S is independent? NO, q*(x-y) >= 0 on non-edges!).
    # Wait: (1/7^d) sum_k hat_q*(k) |hat 1_S(k)|^2 = sum_{x,y in S} q*(x-y) = M + sum_{x != y in S} q*(x-y).
    # And the k = 0 term is (1/7^d) * theta^d * M^2! Wait:
    # In Lovasz SDP, dual variable Y has Y_{xy} = 0 on non-edges, Y_{xx} = 1, lambda_max(Y) = theta:
    # For p*(x) supported on {0, +-2, +-3} with sum p* = 1, hat_p*(k) is on B_d = {0, +-1, +-2}^d?
    # Wait: q1(x) = (c1 + cos(6pi x/7)) / (1 + c1) has ONLY frequencies k = 0 and k = +-3!
    # So the DUAL matrix (with eigenvalues supported on B_d = {0, +-1, +-2}^d) is:
    # D1(x) = (theta / 7) * sum_{k in {0, +-1, +-2}} ... Let's compute directly via exact eigendecomposition of C_7!
    # In C_7: adjacency A has eigenvalues 2 cos(2 pi k / 7):
    #   k=0: 2; k=+-1: 2 cos(2pi/7) = 1.247; k=+-2: 2 cos(4pi/7) = -0.445; k=+-3: 2 cos(6pi/7) = -2 c1 = -1.8019.
    # Optimal Lovasz dual matrix M_1 = I + (1/(2 c1)) A_C7 has eigenvalues:
    #   mu_k = 1 + cos(2 pi k / 7) / c1:
    #   k=0: 1 + 1/c1 = (1 + c1)/c1 = 7 / theta!
    #   k=+-1: 1 + cos(2pi/7)/c1 > 0
    #   k=+-2: 1 + cos(4pi/7)/c1 > 0
    #   k=+-3: 1 + cos(6pi/7)/c1 = 1 - 1 = 0!!
    # So theta * M_1^{otimes d} / (1 + 1/c1)^d ... let's check:
    # sum_{x,y in S} (M_1^{otimes d})_{x,y} = M (since M_1 = I on S x S because M_1 is supported on {0} U E(C_7)!).
    # By Parseval: M = (1/7^d) * sum_k (prod_j mu_{k_j}) * |hat 1_S(k)|^2
    #   = (1/7^d) * (7/theta)^d * M^2 + (1/7^d) * sum_{k in B_d \ {0}} (prod_j mu_{k_j}) * |hat 1_S(k)|^2!
    # Multiply by theta^d / M:
    #   theta^d = M + (theta^d / (M * 7^d)) * sum_{k in B_d \ {0}} (prod_j mu_{k_j}) * |hat 1_S(k)|^2 !!
    # YES!! THAT IS THE EXACT LOVASZ FOURIER GAP IDENTITY: theta^d - M = sum_{w=1}^d Delta_w!
    theta = 7.0 * c1 / (1.0 + c1)
    mu = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / c1 for k in range(7)], dtype=np.float64)
    mu[3] = 0.0
    mu[4] = 0.0
    # Compute 7^d FFT of indicator 1_S!
    grid = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    fft_abs2 = np.abs(np.fft.fftn(grid)) ** 2
    # Build product of mu along each axis and Hamming weight of k in B_d
    deltas = [0.0] * (d + 1)
    # Build weight tensor and mu-product tensor via outer products (fast for d <= 6!)
    # Actually only indices k in {0, 1, 2, 5, 6}^d have nonzero mu!
    b_idx = [0, 1, 2, 5, 6]
    sub = fft_abs2[np.ix_(*([b_idx] * d))]
    mu_b = np.array([mu[k] for k in b_idx], dtype=np.float64)
    wt_b = np.array([0, 1, 1, 1, 1], dtype=np.int8)
    mu_prod = mu_b
    wt_sum = wt_b
    for _ in range(d - 1):
        mu_prod = np.multiply.outer(mu_prod, mu_b)
        wt_sum = np.add.outer(wt_sum, wt_b)
    scale = (theta**d) / (M * (7.0**d))
    for w in range(1, d + 1):
        deltas[w] = float(scale * np.sum(mu_prod[wt_sum == w] * sub[wt_sum == w]))
    return deltas  # deltas[1..d]


# =============================================================================
# WEDGE D AUDIT (`discrete-ub-inventor`, #476)
# =============================================================================

# Exact arithmetic in Q(y) where y = 2 cos(pi/7), y^3 - y^2 - 2y + 1 = 0
def qy_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qy_mul(a, b):
    # y^3 = y^2 + 2y - 1; y^4 = 3y^2 + y - 1
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def qy_pow(a, n):
    res = (Fraction(1), Fraction(0), Fraction(0))
    for _ in range(n):
        res = qy_mul(res, a)
    return res


def qy_interval(a):
    # Rigorous interval for y = 2 cos(pi/7) in [18019377358/10^10, 18019377359/10^10]
    ylo = Fraction(18019377358, 10**10)
    yhi = Fraction(18019377359, 10**10)
    y2lo, y2hi = ylo * ylo, yhi * yhi
    lo = a[0] + (a[1] * ylo if a[1] >= 0 else a[1] * yhi) + (a[2] * y2lo if a[2] >= 0 else a[2] * y2hi)
    hi = a[0] + (a[1] * yhi if a[1] >= 0 else a[1] * ylo) + (a[2] * y2hi if a[2] >= 0 else a[2] * y2lo)
    return lo, hi


def audit_wedge_d() -> None:
    print("\n================ WEDGE D AUDIT (`discrete-ub-inventor`, #476) ================", flush=True)
    # WD-1: Exact Q(y) verification of wd_exact_qc_certs_d4_to_d7.json
    cert_path = f"{C1_DIR}/wedge_d/wd_exact_qc_certs_d4_to_d7.json"
    certs = json.load(open(cert_path))
    F0 = (Fraction(0), Fraction(0), Fraction(0))
    F1 = (Fraction(1), Fraction(0), Fraction(0))
    F2 = (Fraction(2), Fraction(0), Fraction(0))
    M_cos = [
        [F1, F2, F2, F2],
        [F1, (Fraction(-2), Fraction(0), Fraction(1)), (Fraction(1), Fraction(1), Fraction(-1)), (Fraction(0), Fraction(-1), Fraction(0))],
        [F1, (Fraction(1), Fraction(1), Fraction(-1)), (Fraction(0), Fraction(-1), Fraction(0)), (Fraction(-2), Fraction(0), Fraction(1))],
        [F1, (Fraction(0), Fraction(-1), Fraction(0)), (Fraction(-2), Fraction(0), Fraction(1)), (Fraction(1), Fraction(1), Fraction(-1))],
    ]
    th1 = (Fraction(-1), Fraction(6), Fraction(-2))
    # Verify exact polynomial relation for y_lo, y_hi
    ylo, yhi = Fraction(18019377358, 10**10), Fraction(18019377359, 10**10)
    assert ylo**3 - ylo**2 - 2 * ylo + 1 < 0 < yhi**3 - yhi**2 - 2 * yhi + 1

    all_d_ok = True
    summary_parts = []
    max_q_by_d = {}
    max_clq_by_d = {}
    for d in (4, 5, 6, 7):
        raw = certs["dims"][f"d={d}"]["q_exact_qc"]
        q = {}
        for k_str, triple in raw.items():
            key = tuple(int(x) for x in k_str.strip("() ").split(","))
            a, b, e = (Fraction(s) for s in triple)
            # JSON basis is (1, c, c^2) with c = cos(pi/7) = y/2; convert to (1, y, y^2):
            q[key] = (a, b / 2, e / 4)
        # Check q(0)=1, edges=0, off-origin strict bounds
        assert q[(d, 0, 0, 0)] == F1
        max_non0_hi = Fraction(-1)
        min_free_lo = Fraction(10)
        for key, val in q.items():
            n0, n1, n2, n3 = key
            if n0 == d:
                continue
            if n2 == 0 and n3 == 0:
                assert val == F0, f"d={d} edge {key} nonzero"
            else:
                lo, hi = qy_interval(val)
                min_free_lo = min(min_free_lo, lo)
                max_non0_hi = max(max_non0_hi, hi)
        assert min_free_lo > 0 and max_non0_hi < Fraction(87, 1000)

        # Exact DFT via dynamic contraction over all C(d+3, 3) frequency types
        # dp[rem][tuple_n] with exact Q(y) entries
        def dft_step(tbl, rem, r):
            nxt = {}
            for n0 in range(rem + 1):
                for n1 in range(rem + 1 - n0):
                    for n2 in range(rem + 1 - n0 - n1):
                        n3 = rem - n0 - n1 - n2
                        acc = F0
                        acc = qy_add(acc, qy_mul(M_cos[r][0], tbl[(n0 + 1, n1, n2, n3)]))
                        acc = qy_add(acc, qy_mul(M_cos[r][1], tbl[(n0, n1 + 1, n2, n3)]))
                        acc = qy_add(acc, qy_mul(M_cos[r][2], tbl[(n0, n1, n2 + 1, n3)]))
                        acc = qy_add(acc, qy_mul(M_cos[r][3], tbl[(n0, n1, n2, n3 + 1)]))
                        nxt[(n0, n1, n2, n3)] = acc
            return nxt

        th_d = qy_pow(th1, d)
        min_hq_lo = Fraction(10**9)
        zero_b_cnt = 0

        def dfs_dft(rem, min_r, all_zero, has3, tbl):
            nonlocal min_hq_lo, zero_b_cnt
            if rem == 0:
                val = tbl[(0, 0, 0, 0)]
                if all_zero:
                    assert val == th_d, f"d={d} sum mismatch"
                elif not has3:
                    assert val == F0, f"d={d} B_d\\{{0}} leakage"
                    zero_b_cnt += 1
                else:
                    lo, _ = qy_interval(val)
                    assert lo > 0, f"d={d} non-pos DFT"
                    min_hq_lo = min(min_hq_lo, lo)
                return
            for r in range(min_r, 4):
                dfs_dft(rem - 1, r, all_zero and (r == 0), has3 or (r == 3), dft_step(tbl, rem - 1, r))

        dfs_dft(d, 0, True, False, q)

        # Exact clique box sums over all C(d+3, 3) box types
        def clq_step(tbl, rem, t):
            nxt = {}
            for n0 in range(rem + 1):
                for n1 in range(rem + 1 - n0):
                    for n2 in range(rem + 1 - n0 - n1):
                        n3 = rem - n0 - n1 - n2
                        if t == 0:
                            nxt[(n0, n1, n2, n3)] = qy_add(tbl[(n0 + 1, n1, n2, n3)], tbl[(n0, n1 + 1, n2, n3)])
                        elif t == 1:
                            nxt[(n0, n1, n2, n3)] = qy_add(tbl[(n0, n1 + 1, n2, n3)], tbl[(n0, n1, n2 + 1, n3)])
                        elif t == 2:
                            nxt[(n0, n1, n2, n3)] = qy_add(tbl[(n0, n1, n2 + 1, n3)], tbl[(n0, n1, n2, n3 + 1)])
                        else:
                            v = tbl[(n0, n1, n2, n3 + 1)]
                            nxt[(n0, n1, n2, n3)] = qy_add(v, v)
            return nxt

        max_clq_non0_hi = Fraction(-1)

        def dfs_clq(rem, min_t, all_zero, tbl):
            nonlocal max_clq_non0_hi
            if rem == 0:
                val = tbl[(0, 0, 0, 0)]
                if all_zero:
                    assert val == F1, f"d={d} origin clq != 1"
                else:
                    _, hi = qy_interval(val)
                    assert hi < Fraction(1), f"d={d} clq >= 1: {float(hi)}"
                    max_clq_non0_hi = max(max_clq_non0_hi, hi)
                return
            for t in range(min_t, 4):
                dfs_clq(rem - 1, t, all_zero and (t == 0), clq_step(tbl, rem - 1, t))

        dfs_clq(d, 0, True, q)
        max_q_by_d[d] = max_non0_hi
        max_clq_by_d[d] = max_clq_non0_hi
        summary_parts.append(
            f"d={d}(sum=th^{d}, B0_zeros={zero_b_cnt}, min_hq={float(min_hq_lo):.5f}, "
            f"max_q={float(max_non0_hi):.5f}, max_clq={float(max_clq_non0_hi):.5f})"
        )
    rec("WD-1", "Thm D1-CLQ-MET-SUBGRAPH exact Q(y) certs d=4..7", all_d_ok, "; ".join(summary_parts))

    # WD-2: Exact odd-antihole boundary refinement check (d=4,5 vs d>=6)
    # For odd antihole C_{2k+1}^c (alpha=2, 2k+1 vertices):
    # - Via off-origin cap q <= max_q: (2k+1)*max_q <= 2 iff k <= floor(1/max_q - 1/2).
    # - At d=4 (max_q=0.086066): k <= 11; at d=5 (max_q=0.04047): k <= 24.
    # - At d>=6 (max_q <= 0.01918 and max_clq <= 0.9044): 2*max_clq + max_q <= 1.828 < 2 FOR ALL k >= 2!
    d6_2clq_plus_q = 2 * max_clq_by_d[6] + max_q_by_d[6]
    d7_2clq_plus_q = 2 * max_clq_by_d[7] + max_q_by_d[7]
    rec(
        "WD-2",
        "Verifier refinement: exact odd-antihole range (d=4 k<=11, d=5 k<=24, d>=6 ALL k>=2)",
        d6_2clq_plus_q < 2 and d7_2clq_plus_q < 2 and (23 * max_q_by_d[4] < 2) and (49 * max_q_by_d[5] < 2),
        f"d=4 max_q={float(max_q_by_d[4]):.5f} (k<=11); d=5 max_q={float(max_q_by_d[5]):.5f} (k<=24); "
        f"d=6 2*clq+q={float(d6_2clq_plus_q):.5f}<2 & d=7 {float(d7_2clq_plus_q):.5f}<2 => ALL k>=2 for ALL d>=6",
    )

    # WD-3: Exact omega(H_{(1,1,2,2,3)}) = 5 + explicit 5-clique + W_196 exact alpha=32 via fresh CP-SAT
    w_vec = (1, 1, 2, 2, 3)
    res_cnt = Counter(sum(w_vec[i] * u[i] for i in range(5)) % 7 for u in product((0, 1), repeat=5))
    clq5 = [(0, 0, 0, 0, 0), (1, 0, 1, 0, 6), (1, 0, 0, 1, 6), (0, 1, 1, 0, 6), (0, 1, 0, 1, 6)]
    clq5_ok = all(sum(w_vec[i] * p[i] for i in range(5)) % 7 == 0 for p in clq5) and all(
        c7_adj_tuple(a, b) for a, b in combinations(clq5, 2)
    )
    # W_196 = {x in Z_7^3 : (x0 + 2*x1 + 3*x2) mod 7 in {0,1,2,3}}
    V196 = [x for x in product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 in (0, 1, 2, 3)]
    idx196 = {x: i for i, x in enumerate(V196)}
    m = cp_model.CpModel()
    xv = [m.NewBoolVar(f"x{i}") for i in range(len(V196))]
    # Every edge of C_7^3 is covered by its maximal 2^3-box cliques (tight LP bound 39.2)!
    for a in product(range(7), repeat=3):
        cl = [idx196[q] for u in product((0, 1), repeat=3)
              if (q := tuple((a[k] + u[k]) % 7 for k in range(3))) in idx196]
        if len(cl) >= 2:
            m.Add(sum(xv[i] for i in cl) <= 1)
    m.Maximize(sum(xv))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 8
    st = slv.Solve(m)
    alpha196 = int(round(slv.ObjectiveValue()))
    # Independently verify the CP-SAT witness has zero conflicts in C_7^3!
    w196_pts = [V196[i] for i in range(len(V196)) if slv.Value(xv[i]) == 1]
    w196_ok, _ = verify_c7_pow_is(w196_pts, 3)
    # C_5 k=1 JSR: max clique-free 1-step transition on C_5 -> check spectral radius of 5x5 complement adjacency + I
    A_c5_bar = np.zeros((5, 5), dtype=float)
    for i in range(5):
        for j in range(5):
            if (i - j) % 5 not in (1, 4):
                A_c5_bar[i, j] = 1.0
    jsr_c5_k1 = float(np.max(np.linalg.eigvalsh(A_c5_bar)))
    rec(
        "WD-3",
        "omega(H_{(1,1,2,2,3)})=5, W_196 exact alpha=32, C_5 k=1 JSR=3.000",
        max(res_cnt.values()) == 5 and clq5_ok and st == cp_model.OPTIMAL and alpha196 == 32 and w196_ok and abs(jsr_c5_k1 - 3.0) < 1e-12,
        f"cube_res={dict(sorted(res_cnt.items()))}, 5-clq_ok={clq5_ok}, W_196 n={len(V196)} alpha={alpha196} (OPT), C_5_k1_JSR={jsr_c5_k1:.6f}",
    )


# =============================================================================
# WEDGE B AUDIT (`waveguide-geometer`, #483)
# =============================================================================

def load_txt_pts(path: str) -> list[tuple[int, ...]]:
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append(tuple(int(t) for t in s.split()))
    return pts


def box_lp_ub(V: list[tuple[int, ...]], d: int) -> tuple[float, int, int]:
    idx = {p: i for i, p in enumerate(V)}
    boxes = []
    max_clq = 0
    for a in product(range(7), repeat=d):
        cl = []
        for u in product((0, 1), repeat=d):
            q = tuple((a[k] + u[k]) % 7 for k in range(d))
            if q in idx:
                cl.append(idx[q])
        if len(cl) >= 2:
            boxes.append(cl)
            if len(cl) > max_clq:
                max_clq = len(cl)
    rows, cols, vals = [], [], []
    for ci, cl in enumerate(boxes):
        for u in cl:
            rows.append(ci)
            cols.append(u)
            vals.append(1.0)
    A = coo_matrix((vals, (rows, cols)), shape=(len(boxes), len(V))).tocsc()
    res = linprog(-np.ones(len(V)), A_ub=A, b_ub=np.ones(len(boxes)), bounds=(0, 1), method="highs")
    assert res.success
    return -float(res.fun), len(boxes), max_clq


def audit_wedge_b() -> None:
    print("\n================ WEDGE B AUDIT (`waveguide-geometer`, #483) ================", flush=True)

    # WB-1: Pure function-graph witnesses d=4 (108), d=5 (367), d=6 (1108 & 1085)
    p_d4 = [tuple(p) for p in json.load(open(f"{C1_DIR}/witness_REPAIRED_d4_108_from107_108v.json"))["vertices"]]
    ok4, m4 = verify_c7_pow_is(p_d4, 4)
    mf4, _ = fiber_profile(p_d4, 4)
    d4_deltas = lovasz_weight_deltas(p_d4, 4)
    rec("WB-1a", "alpha_func(C_7^4) >= 108 witness", ok4 and len(p_d4) == 108 and 1 in mf4,
        f"{m4}, max_fiber={mf4}, Delta_1={d4_deltas[1]:.6f}")

    p_d5 = [tuple(p) for p in json.load(open(f"{C1_DIR}/witness_func_c7_pow5_367v.json"))["vertices"]]
    ok5, m5 = verify_c7_pow_is(p_d5, 5)
    mf5, _ = fiber_profile(p_d5, 5)
    d5_deltas = lovasz_weight_deltas(p_d5, 5)
    rec("WB-1b", "alpha_func(C_7^5) >= 367 witness (record-low Delta_1)", ok5 and len(p_d5) == 367 and 1 in mf5 and abs(d5_deltas[1] - 0.399499) < 1e-4,
        f"{m5}, max_fiber={mf5}, Delta_1={d5_deltas[1]:.6f}")

    p_d6_1108 = load_txt_pts(f"{C1_DIR}/witness_func_d6_from1109_M1108.txt")
    ok6a, m6a = verify_c7_pow_is(p_d6_1108, 6)
    mf6a, _ = fiber_profile(p_d6_1108, 6)
    p_d6_1085 = load_txt_pts(f"{C1_DIR}/witness_func_c7_pow6_M1085.txt")
    ok6b, m6b = verify_c7_pow_is(p_d6_1085, 6)
    mf6b, tr6b = fiber_profile(p_d6_1085, 6)
    rec("WB-1c", "Wedge B d=6 pure func 1,108 & zero-triple non-product 1,085",
        ok6a and len(p_d6_1108) == 1108 and 1 in mf6a and ok6b and len(p_d6_1085) == 1085 and 1 in mf6b and sum(tr6b) == 0,
        f"1108: {m6a}, mf={mf6a}; 1085: {m6b}, mf={mf6b}, triples={tr6b}")

    # WB-2: H_{(1,1,2,2,3)} linear code L_343 (343v) + Delta_1=Delta_2=Delta_3=0 + nucleation wall + 686v twins
    p_343 = [tuple(p) for p in json.load(open(f"{C1_DIR}/witness_H_11223_z7_343v.json"))["vertices"]]
    ok343, m343 = verify_c7_pow_is(p_343, 5)
    wH = (1, 1, 2, 2, 3)
    in_H = all(sum(wH[i] * p[i] for i in range(5)) % 7 == 0 for p in p_343)
    d343 = lovasz_weight_deltas(p_343, 5)
    c1 = math.cos(math.pi / 7.0)
    th5 = (7.0 * c1 / (1.0 + c1)) ** 5
    # Exact external degree histogram on H \ L_343 (2,058 vertices)
    s343 = set(p_343)
    ext_hist = Counter()
    for p in product(range(7), repeat=5):
        if sum(wH[i] * p[i] for i in range(5)) % 7 != 0 or p in s343:
            continue
        deg = 0
        for delta in product((-1, 0, 1), repeat=5):
            if any(delta):
                q = tuple((p[i] + delta[i]) % 7 for i in range(5))
                if q in s343:
                    deg += 1
        ext_hist[deg] += 1
    rec(
        "WB-2a",
        "H_{(1,1,2,2,3)} linear code L_343 (Delta_1=Delta_2=Delta_3=0, ext_deg={5:686,6:1372})",
        ok343 and len(p_343) == 343 and in_H and max(d343[1], d343[2], d343[3]) < 1e-11
        and abs(sum(d343[1:]) - (th5 - 343.0)) < 1e-6 and dict(ext_hist) == {5: 686, 6: 1372},
        f"{m343}, in_H={in_H}, D1..D3={max(d343[1:4]):.2e}, D4={d343[4]:.4f}, D5={d343[5]:.4f}, ext={dict(ext_hist)}",
    )

    wg_files = [
        ("witness_W_123m1_03_99v.json", 4, 99, (1, 2, 3, 6), {0, 3}),
        ("witness_W_123m1_02_100v.json", 4, 100, (1, 2, 3, 6), {0, 2}),
        ("witness_W_1122_04_101v.json", 4, 101, (1, 1, 2, 2), {0, 4}),
        ("witness_H_11223_315v.json", 5, 315, (1, 1, 2, 2, 3), {0}),
    ]
    wg_ok = True
    wg_msgs = []
    for fn, d, sz, a_vec, R_set in wg_files:
        pts = [tuple(p) for p in json.load(open(f"{C1_DIR}/{fn}"))["vertices"]]
        ok, _ = verify_c7_pow_is(pts, d)
        mem = all(sum(a_vec[i] * p[i] for i in range(d)) % 7 in R_set for p in pts)
        wg_ok = wg_ok and ok and len(pts) == sz and mem
        wg_msgs.append(f"{fn}={len(pts)}({'OK' if ok and mem else 'BAD'})")
    rec("WB-2b", "Exact-theta 686v/2401v waveguide witnesses (99, 100, 101, 315)", wg_ok, "; ".join(wg_msgs))

    # WB-3: Full-rank sheared 5^d boxes & P-time LP collapse (d=3, 4, 5)
    # d=3 circ(1,3,6)
    V3 = [p for p in product(range(7), repeat=3)
          if all((p[i] + 3 * p[(i + 1) % 3] + 6 * p[(i + 2) % 3]) % 7 < 5 for i in range(3))]
    lp3, _, mc3 = box_lp_ub(V3, 3)
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x{i}") for i in range(len(V3))]
    idx3 = {p: i for i, p in enumerate(V3)}
    for a in product(range(7), repeat=3):
        cl = [idx3[q] for u in product((0, 1), repeat=3)
              if (q := tuple((a[k] + u[k]) % 7 for k in range(3))) in idx3]
        if len(cl) >= 2:
            m3.Add(sum(x3[i] for i in cl) <= 1)
    m3.Maximize(sum(x3))
    s3 = cp_model.CpSolver()
    s3.parameters.num_search_workers = 8
    st3 = s3.Solve(m3)
    a3 = int(round(s3.ObjectiveValue()))

    # d=4 W_5555 (625v)
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = [{0, 3, 4, 5, 6}, {0, 1, 4, 5, 6}, {0, 1, 2, 5, 6}, {0, 1, 2, 3, 6}]
    V4 = [p for p in product(range(7), repeat=4)
          if all(sum(n4[i][k] * p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    v4_set = set(V4)
    cap4 = sum(1 for p in p_d4 if p in v4_set)
    lp4, _, mc4 = box_lp_ub(V4, 4)

    # d=5 W_55555 (3125v) + circ(1,0,1,3,6) + circ(0,0,1,3,6)
    w5_meta = json.load(open(f"{C1_DIR}/waveguide_box_feeds/c7_5_W55555_3125v.meta.json"))
    V5 = [tuple(p) for p in w5_meta["vertices"]]
    v5_set = set(V5)
    p_w5 = [tuple(p) for p in json.load(open(f"{C1_DIR}/witness_W55555_M367v.json"))["vertices"]]
    ok_w5, m_w5 = verify_c7_pow_is(p_w5, 5)
    in_w5 = all(p in v5_set for p in p_w5)
    lp5, _, mc5 = box_lp_ub(V5, 5)

    V5_c1 = [p for p in product(range(7), repeat=5)
             if all((p[i] + p[(i + 2) % 5] + 3 * p[(i + 3) % 5] + 6 * p[(i + 4) % 5]) % 7 < 5 for i in range(5))]
    lp5_c1, _, _ = box_lp_ub(V5_c1, 5)
    V5_c2 = [p for p in product(range(7), repeat=5)
             if all((p[(i + 2) % 5] + 3 * p[(i + 3) % 5] + 6 * p[(i + 4) % 5]) % 7 < 5 for i in range(5))]
    lp5_c2, _, _ = box_lp_ub(V5_c2, 5)

    rec(
        "WB-3",
        "Sheared 5^d boxes & P-time LP collapse (d=3,4,5)",
        len(V3) == 125 and st3 == cp_model.OPTIMAL and a3 == 33 and abs(lp3 - 34.5) < 1e-4
        and len(V4) == 625 and cap4 == 108 and abs(lp4 - 108.96) < 1e-4
        and len(V5) == 3125 and ok_w5 and len(p_w5) == 367 and in_w5
        and abs(lp5 - 380.404103) < 1e-3 and lp5_c1 < 361.0 and lp5_c2 < 360.0,
        f"d3: n=125 alpha={a3} LP={lp3:.3f}; d4 W_5555: n=625 cap=108 LP={lp4:.6f}<109; "
        f"d5 W_55555: n=3125 cap=367 LP={lp5:.4f}<th^5; circ10136 LP={lp5_c1:.4f}<361; circ00136 LP={lp5_c2:.4f}<360",
    )

    # WB-4: Exact B_5 4D slice-chain closure of cls 147 (Q_8) & cls 151 (Z_8) <= 363 from raw generators
    def solve_ord8_4d(gens):
        # Generate group in B_4 acting on Z_7^4
        def apply_g(g, x):
            perm, signs = g
            return tuple((signs[i] * x[perm[i]]) % 7 for i in range(4))

        def comp(g1, g2):
            p1, s1 = g1
            p2, s2 = g2
            return (tuple(p2[p1[i]] for i in range(4)), tuple(s1[i] * s2[p1[i]] for i in range(4)))

        id_g = ((0, 1, 2, 3), (1, 1, 1, 1))
        grp = {id_g}
        queue = [id_g]
        while queue:
            cur = queue.pop()
            for gen in gens:
                nxt = comp(cur, gen)
                if nxt not in grp:
                    grp.add(nxt)
                    queue.append(nxt)
        assert len(grp) == 8
        # Partition Z_7^4 \ {0} into orbits
        seen = {(0, 0, 0, 0)}
        indep_orbs = []
        for x in product(range(7), repeat=4):
            if x in seen:
                continue
            orb = sorted({apply_g(g, x) for g in grp})
            assert len(orb) == 8, "not free off 0"
            for y in orb:
                seen.add(y)
            # Check internal independence
            if all(not c7_adj_tuple(a, b) for a, b in combinations(orb, 2)):
                indep_orbs.append(orb)
        # Build quotient graph on indep_orbs
        m_q = cp_model.CpModel()
        n_o = len(indep_orbs)
        xo = [m_q.NewBoolVar(f"o{i}") for i in range(n_o)]
        # Fast adjacency via neighbor map
        pt_to_orb = {}
        for oi, orb in enumerate(indep_orbs):
            for p in orb:
                pt_to_orb[p] = oi
        # Add exact 2^4-box clique cuts (every edge of C_7^4 lies in a 2^4-box; tight LP relaxation!)
        box_clqs = set()
        for a in product(range(7), repeat=4):
            cl = sorted({pt_to_orb[q] for u in product((0, 1), repeat=4)
                         if (q := tuple((a[k] + u[k]) % 7 for k in range(4))) in pt_to_orb})
            if len(cl) >= 2:
                box_clqs.add(tuple(cl))
        for cl in box_clqs:
            m_q.Add(sum(xo[u] for u in cl) <= 1)
        m_q.Maximize(sum(xo))
        slv_q = cp_model.CpSolver()
        slv_q.parameters.num_search_workers = 8
        st_q = slv_q.Solve(m_q)
        return n_o, st_q == cp_model.OPTIMAL, int(round(slv_q.ObjectiveValue()))

    # Q_8 (cls 147): i = (1,0,3,2), signs (-,+,-,+); j = (2,3,0,1), signs (-,+,+,-)
    n147, opt147, a147 = solve_ord8_4d([((1, 0, 3, 2), (-1, 1, -1, 1)), ((2, 3, 0, 1), (-1, 1, 1, -1))])
    # Z_8 (cls 151): cyclic shift (1,2,3,0) with 1 sign flip (-,+,+,+) -> g^4 = -I, order 8!
    n151, opt151, a151 = solve_ord8_4d([((1, 2, 3, 0), (-1, 1, 1, 1))])
    rec(
        "WB-4",
        "Exact B_5 4D slice-chain closure: cls 147 (Q_8) & cls 151 (Z_8) <= 363",
        n147 == 274 and opt147 and a147 == 13 and n151 == 272 and opt151 and a151 == 13,
        f"Q8_147: indep_orbs={n147}, alpha={a147} OPT => 8*45+3=363; Z8_151: indep_orbs={n151}, alpha={a151} OPT => 363",
    )

    # WB-5: Audit all 51 exported .qgraph + .meta.json feeds
    feed_dirs = ["b5_quotient_feeds", "chiral_c7_pow6_feeds", "highd_linquot_feeds", "waveguide_box_feeds"]
    total_feeds = 0
    bad_feeds = []
    for fd in feed_dirs:
        qfiles = sorted(glob.glob(f"{C1_DIR}/{fd}/*.qgraph"))
        for qf in qfiles:
            total_feeds += 1
            mf = qf.replace(".qgraph", ".meta.json")
            if not os.path.exists(mf):
                bad_feeds.append(f"missing meta: {qf}")
                continue
            with open(qf) as f:
                hdr = f.readline().strip().split()
                n_v, n_e = int(hdr[0]), int(hdr[1])
                k_clq = int(hdr[2]) if len(hdr) >= 3 else 0
                w_line = f.readline().strip().split()
                if len(w_line) != n_v:
                    bad_feeds.append(f"weight len mismatch: {qf}")
                    continue
                rem_lines = [ln.strip().split() for ln in f if ln.strip()]
                if len(rem_lines) != n_e + k_clq:
                    bad_feeds.append(f"line count mismatch {len(rem_lines)}!={n_e}+{k_clq} in {qf}")
                    continue
                for parts in rem_lines[:n_e]:
                    if len(parts) != 2:
                        bad_feeds.append(f"bad edge fmt in {qf}")
                        break
                    u, v = int(parts[0]), int(parts[1])
                    if not (0 <= u < n_v and 0 <= v < n_v and u != v):
                        bad_feeds.append(f"bad edge in {qf}")
                        break
                else:
                    for parts in rem_lines[n_e:]:
                        # Clique line: either vertices directly or (size v0 v1 ...)
                        vals = [int(x) for x in parts]
                        verts_c = vals[1:] if (len(vals) >= 2 and vals[0] == len(vals) - 1) else vals
                        if not verts_c or any(not (0 <= v < n_v) for v in verts_c):
                            bad_feeds.append(f"bad clique in {qf}")
                            break
    rec("WB-5", "51 exported .qgraph + .meta.json feeds format & edge audit",
        total_feeds == 51 and len(bad_feeds) == 0,
        f"checked={total_feeds}, errors={len(bad_feeds)}")


# =============================================================================
# WEDGE C AUDIT (`twistor-algebraist`, #485)
# =============================================================================

def build_graph_adj(name: str) -> tuple[int, list[list[int]]]:
    if name == "C5_sq":
        verts = list(product(range(5), repeat=2))
        n = 25
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if all((verts[i][k] - verts[j][k]) % 5 in (0, 1, 4) for k in range(2)):
                    adj[i][j] = adj[j][i] = 1
        return n, adj
    if name == "C7c_sq":
        verts = list(product(range(7), repeat=2))
        n = 49
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                # C_7^c strong product: in each coord equal or non-adj in C_7 (diff in {0,2,3,4,5})
                if all((verts[i][k] - verts[j][k]) % 7 in (0, 2, 3, 4, 5) for k in range(2)):
                    adj[i][j] = adj[j][i] = 1
        return n, adj
    if name == "C7_sq":
        verts = list(product(range(7), repeat=2))
        n = 49
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if all((verts[i][k] - verts[j][k]) % 7 in (0, 1, 6) for k in range(2)):
                    adj[i][j] = adj[j][i] = 1
        return n, adj
    if name == "C7_sq_delN0":
        n0, adj0 = build_graph_adj("C7_sq")
        keep = [i for i in range(n0) if i != 0 and adj0[0][i] == 0]
        n = len(keep)
        adj = [[adj0[keep[i]][keep[j]] for j in range(n)] for i in range(n)]
        return n, adj
    raise ValueError(name)


def find_max_is_small(n: int, adj: list[list[int]]) -> list[int]:
    """Find a maximum independent set on a small graph (n <= 49) via CP-SAT."""
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j] == 1:
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    slv = cp_model.CpSolver()
    assert slv.Solve(m) == cp_model.OPTIMAL
    return [i for i in range(n) if slv.Value(x[i]) == 1]


def support_sat_minrk_infeasible(n: int, adj: list[list[int]], r: int) -> bool:
    """ALL-FIELD Support-SAT with exact GL_r(F) basis-gauge on a maximum independent set I:
    For ANY field F and ANY fitting matrix M = U V^T of rank <= r, since M|_{I x I} is diagonal
    nonsingular (|I| = a <= r), there exists P in GL_r(F) making (UP)[v_t] = e_t and (VP^{-T})[v_t] = e_t
    for all t < a. Then for every x in V and t < a:
      - M[x, v_t] = U[x, t] => if non-edge (x, v_t), U[x, t] = 0;
      - M[v_t, x] = V[x, t] => if non-edge (v_t, x), V[x, t] = 0.
    This gauge is 100% WLOG over EVERY field F!
    """
    iset = find_max_is_small(n, adj)
    a = len(iset)
    assert a <= r
    m = cp_model.CpModel()
    U = [[m.NewBoolVar(f"u_{t}_{x}") for x in range(n)] for t in range(r)]
    V = [[m.NewBoolVar(f"v_{t}_{x}") for x in range(n)] for t in range(r)]
    # Exact GL_r(F) gauge on iset:
    for ti, vt in enumerate(iset):
        for s in range(r):
            m.Add(U[s][vt] == (1 if s == ti else 0))
            m.Add(V[s][vt] == (1 if s == ti else 0))
        for x in range(n):
            if x != vt and adj[x][vt] == 0:
                m.Add(U[ti][x] == 0)
                m.Add(V[ti][x] == 0)
    # Diagonal nonzero & non-edge zero support constraints:
    for x in range(n):
        diag_terms = []
        for t in range(r):
            p = m.NewBoolVar(f"d_{t}_{x}")
            m.AddMultiplicationEquality(p, [U[t][x], V[t][x]])
            diag_terms.append(p)
        m.Add(sum(diag_terms) >= 1)
    for x in range(n):
        for y in range(n):
            if x != y and adj[x][y] == 0:
                terms = []
                for t in range(r):
                    p = m.NewBoolVar(f"p_{t}_{x}_{y}")
                    m.AddMultiplicationEquality(p, [U[t][x], V[t][y]])
                    terms.append(p)
                # Cannot sum to 1 (must be 0 or >= 2)!
                is_zero = m.NewBoolVar(f"z_{x}_{y}")
                m.Add(sum(terms) == 0).OnlyEnforceIf(is_zero)
                m.Add(sum(terms) >= 2).OnlyEnforceIf(is_zero.Not())
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 8
    st = slv.Solve(m)
    return st == cp_model.INFEASIBLE


def verify_thm_c1_complete_infeasible(n: int, adj: list[list[int]], alpha: int, min_sv: int) -> tuple[bool, int]:
    """Independent zero-shared-code CP-SAT check of Theorem C1-Complete:
    Tests whether ANY partition V = S_v U P_u (|S_v| >= min_sv) admits a projective-coloring
    consistent with (1)-(4) of Theorem C1-Complete on all alpha-ISs!
    """
    # Enumerate ALL alpha-ISs via Bron-Kerbosch / recursive backtracking
    non_nbrs = [[y for y in range(n) if y > x and adj[x][y] == 0] for x in range(n)]
    isets: list[tuple[int, ...]] = []

    def bt(cur: list[int], cands: list[int]):
        need = alpha - len(cur)
        if need == 0:
            isets.append(tuple(cur))
            return
        if len(cands) < need:
            return
        for idx_c, v in enumerate(cands):
            if len(cands) - idx_c < need:
                break
            nxt = [w for w in cands[idx_c + 1 :] if adj[v][w] == 0]
            cur.append(v)
            bt(cur, nxt)
            cur.pop()

    bt([], list(range(n)))
    # Collect all single-vertex swaps (J, a, b) where J U {a} and J U {b} are alpha-ISs
    j_map: dict[tuple[int, ...], list[int]] = {}
    for I in isets:
        for i in range(alpha):
            J = I[:i] + I[i + 1 :]
            j_map.setdefault(J, []).append(I[i])

    # Build CP-SAT on sv[x] in {0,1} and parallel-class par[x,y] (equivalence relation!)
    # Even simpler: non-parallel forbidden on every non-edge (x,y) where BOTH in S_v OR at least one in P_u
    # Wait: by (2), if x in P_u, u(x) not parallel to u(y) for ALL y in N_bar(x) (with u(y)!=0).
    # Note EVERY vertex y in S_v that has a non-neighbor in S_v has u(y)!=0; actually we only need:
    # if (J, a, b) triggers swap-rigidity, then a ~_par b (i.e. u(a) || u(b)), AND on ANY non-edge (x, y)
    # where (x in S_v and y in S_v) OR (x in P_u and y in P_u) -> u(x) NOT parallel to u(y)!
    # Wait: if x in P_u and y in S_v (non-edge), u(x) not in span(u(N_bar(x))), so if u(y) != 0 then u(x) not || u(y);
    # and if u(y) == 0, then y CANNOT be parallel to ANY vertex with u != 0!
    # So letting nonzero[x] = (u(x) != 0):
    # - x in P_u => nonzero[x] = 1
    # - non-edge (x, y) with x, y in S_v => nonzero[x] = 1 and nonzero[y] = 1 and NOT par(x, y)
    # - non-edge (x, y) with x in P_u and nonzero[y] => NOT par(x, y)
    # - Swap (J, a, b) with |J cap S_v| >= 2 OR (|J cap S_v| == 0 and a,b in P_u): forces par(a, b) AND nonzero[a]=nonzero[b]=1!
    m = cp_model.CpModel()
    sv = [m.NewBoolVar(f"sv_{x}") for x in range(n)]
    nz = [m.NewBoolVar(f"nz_{x}") for x in range(n)]
    m.Add(sum(sv) >= min_sv)
    for x in range(n):
        # x in P_u (sv[x]=0) => nz[x]=1
        m.Add(nz[x] == 1).OnlyEnforceIf(sv[x].Not())
    # Equivalence relation par[x][y] on nonzero vertices
    par = [[None] * n for _ in range(n)]
    for x in range(n):
        par[x][x] = m.NewConstant(1)
        for y in range(x + 1, n):
            b = m.NewBoolVar(f"par_{x}_{y}")
            par[x][y] = par[y][x] = b
    # Transitivity of par (on triples where needed — actually full n <= 49 is only 49*48*47/6 = 18,424 triples, <0.2s!)
    for x in range(n):
        for y in range(x + 1, n):
            for z in range(y + 1, n):
                m.AddImplication(par[x][y], par[x][z]).OnlyEnforceIf(par[y][z])
                m.AddImplication(par[x][z], par[x][y]).OnlyEnforceIf(par[y][z])
                m.AddImplication(par[y][z], par[x][y]).OnlyEnforceIf(par[x][z])
    # Non-edge avoidance
    for x in range(n):
        for y in range(x + 1, n):
            if adj[x][y] == 0:
                # Both in S_v => nz[x]=nz[y]=1 and par[x][y]=0
                m.Add(nz[x] == 1).OnlyEnforceIf([sv[x], sv[y]])
                m.Add(nz[y] == 1).OnlyEnforceIf([sv[x], sv[y]])
                m.Add(par[x][y] == 0).OnlyEnforceIf([sv[x], sv[y]])
                # x in P_u and nz[y] => par[x][y]=0
                m.Add(par[x][y] == 0).OnlyEnforceIf([sv[x].Not(), nz[y]])
                # y in P_u and nz[x] => par[x][y]=0
                m.Add(par[x][y] == 0).OnlyEnforceIf([sv[y].Not(), nz[x]])
    # Swap rigidity
    for J, verts in j_map.items():
        if len(verts) < 2:
            continue
        ge2 = m.NewBoolVar(f"ge2_{J}")
        sJ = sum(sv[z] for z in J)
        m.Add(sJ >= 2).OnlyEnforceIf(ge2)
        m.Add(sJ <= 1).OnlyEnforceIf(ge2.Not())
        eq0 = m.NewBoolVar(f"eq0_{J}")
        m.Add(sJ == 0).OnlyEnforceIf(eq0)
        m.Add(sJ >= 1).OnlyEnforceIf(eq0.Not())
        for a, b in combinations(verts, 2):
            m.Add(par[a][b] == 1).OnlyEnforceIf(ge2)
            m.Add(nz[a] == 1).OnlyEnforceIf(ge2)
            m.Add(nz[b] == 1).OnlyEnforceIf(ge2)
            m.Add(par[a][b] == 1).OnlyEnforceIf([eq0, sv[a].Not(), sv[b].Not()])
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 8
    st = slv.Solve(m)
    return st == cp_model.INFEASIBLE, len(isets)


def check_f2_2type_unsat(n: int, adj: list[list[int]], r1: int, r2: int) -> bool:
    """Exact F_2 SAT test for existence of ANY 2-type (r1, r2, 0) indep_zero 3-tensor on (n, adj)
    with NO extra assumptions (pure Tseitin encoding of T(x,y,z) = sum u_i(x) A_i(y,z) + sum v_j(y) B_j(x,z))!
    Only used on small graphs / after gauge-fixing or full direct check when fast.
    Wait: for general (n, r1, r2), check exact minrk_{F_2}(G) or 2-type on fixed slice!
    """
    # Exact minrk_{F_2} <= r test (r2 == 0) with exact GL_r(F_2) gauge on a maximum independent set I:
    assert r2 == 0
    iset = find_max_is_small(n, adj)
    a = len(iset)
    assert a <= r1
    s = Cadical195()
    vid = 1
    U = [[0] * r1 for _ in range(n)]
    V = [[0] * r1 for _ in range(n)]
    for x in range(n):
        for i in range(r1):
            U[x][i] = vid; vid += 1
            V[x][i] = vid; vid += 1
    for ti, vt in enumerate(iset):
        for col in range(r1):
            s.add_clause([U[vt][col] if col == ti else -U[vt][col]])
            s.add_clause([V[vt][col] if col == ti else -V[vt][col]])
        for x in range(n):
            if x != vt and adj[x][vt] == 0:
                s.add_clause([-U[x][ti]])
                s.add_clause([-V[x][ti]])

    def add_xor(lits, rhs):
        # Tseitin XOR chain
        nonlocal vid
        if not lits:
            if rhs:
                s.add_clause([])
            return
        cur = lits[0]
        for nxt in lits[1:]:
            z = vid; vid += 1
            # z <-> cur XOR nxt
            s.add_clause([-cur, -nxt, -z])
            s.add_clause([cur, nxt, -z])
            s.add_clause([cur, -nxt, z])
            s.add_clause([-cur, nxt, z])
            cur = z
        s.add_clause([cur if rhs else -cur])

    for x in range(n):
        for y in range(n):
            if x != y and adj[x][y] == 1:
                continue
            prods = []
            for i in range(r1):
                p = vid; vid += 1
                s.add_clause([-p, U[x][i]])
                s.add_clause([-p, V[y][i]])
                s.add_clause([p, -U[x][i], -V[y][i]])
                prods.append(p)
            add_xor(prods, 1 if x == y else 0)
    sat = s.solve()
    s.delete()
    return not sat


def audit_wedge_c() -> None:
    print("\n================ WEDGE C AUDIT (`twistor-algebraist`, #485) ================", flush=True)

    # WC-1: Brute-force Z-verification of T_ori on ALL 41^3 = 68,921 triples of Cay(Z_41, H10)^c
    H10 = {pow(t, 4, 41) for t in range(1, 41)}
    assert len(H10) == 10
    # In Cay(Z_41, H10)^c, non-edges are differences in H10!
    A = [[0] * 41 for _ in range(41)]
    B = [[0] * 41 for _ in range(41)]
    C = [[0] * 41 for _ in range(41)]
    for x in range(41):
        A[x][x] = 1
        for y in range(41):
            if x != y:
                if x < y and ((x - y) % 41 in H10):
                    A[x][y] = 1
    for x in range(41):
        for y in range(41):
            if x != y:
                B[x][y] = -A[x][y]
                C[x][y] = -A[y][x]
    indep_triples = 0
    bad_triples = 0
    for x in range(41):
        for y in range(41):
            if x != y and ((x - y) % 41 not in H10):
                continue
            for z in range(41):
                if (x != z and ((x - z) % 41 not in H10)) or (y != z and ((y - z) % 41 not in H10)):
                    continue
                val = A[y][z] + B[x][z] + C[x][y]
                indep_triples += 1
                if x == y == z:
                    if val != 1:
                        bad_triples += 1
                else:
                    if val != 0:
                        bad_triples += 1
    rec("WC-1", "Universal ALL-FIELD T_ori verified over Z on all 41^3 triples of Cay(Z_41, H10)^c",
        indep_triples == 1271 and bad_triples == 0,
        f"|H10|={len(H10)}, checked 68,921 triples ({indep_triples} independent), violations={bad_triples}")

    # WC-2: ALL-FIELD Support-SAT lower bounds
    n5, adj5 = build_graph_adj("C5_sq")
    n7c, adj7c = build_graph_adj("C7c_sq")
    n40, adj40 = build_graph_adj("C7_sq_delN0")
    s5 = support_sat_minrk_infeasible(n5, adj5, 6)
    s7c = support_sat_minrk_infeasible(n7c, adj7c, 5)
    s40 = support_sat_minrk_infeasible(n40, adj40, 9)
    # Also exact F_2 minrk on C_7^2 \ N[0] >= 11 (kills (10,1,0) over F_2) & C_5^2 >= 8 & (C_7^c)^2 >= 7
    f2_40 = check_f2_2type_unsat(n40, adj40, 10, 0)
    f2_5 = check_f2_2type_unsat(n5, adj5, 7, 0)
    f2_7c = check_f2_2type_unsat(n7c, adj7c, 6, 0)
    rec("WC-2", "ALL-FIELD Support-SAT & exact F_2 minrk lower bounds",
        s5 and s7c and s40 and f2_40 and f2_5 and f2_7c,
        f"ALL-FIELD: minrk(C5^2)>=7 ({s5}), minrk((C7^c)^2)>=6 ({s7c}), minrk(C7^2\\N[0])>=10 ({s40}); "
        f"F_2: minrk(C5^2)>=8 ({f2_5}), minrk((C7^c)^2)>=7 ({f2_7c}), minrk(C7^2\\N[0])>=11 ({f2_40})")

    # WC-3: Theorem C1-Complete ALL-FIELD kills of C_7^2 (10,1,0) and (C_7^c)^2 (4,1,0)
    n7, adj7 = build_graph_adj("C7_sq")
    ok_c7_1010, cnt_10is = verify_thm_c1_complete_infeasible(n7, adj7, alpha=10, min_sv=3)
    ok_c7c_410, cnt_4is = verify_thm_c1_complete_infeasible(n7c, adj7c, alpha=4, min_sv=2)
    rec("WC-3", "Theorem C1-Complete ALL-FIELD kills: C_7^2 (10,1,0) & (C_7^c)^2 (4,1,0)",
        ok_c7_1010 and cnt_10is == 980 and ok_c7c_410 and cnt_4is == 1715,
        f"C7^2 (10,1,0): {cnt_10is} 10-ISs, INFEASIBLE={ok_c7_1010}; (C7^c)^2 (4,1,0): {cnt_4is} 4-ISs, INFEASIBLE={ok_c7c_410}")

    # WC-4: T_ori-Block Ramsey Law + W_196 exact anatomy + q_4 unsigned Z_3 self-convolution cross-check
    def max_alpha_le_2(n_g: int, adj_g: list[list[int]]) -> int:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n_g)]
        for i in range(n_g):
            for j in range(i + 1, n_g):
                if adj_g[i][j] == 0:
                    for k in range(j + 1, n_g):
                        if adj_g[i][k] == 0 and adj_g[j][k] == 0:
                            m.Add(x[i] + x[j] + x[k] <= 2)
        m.Maximize(sum(x))
        slv = cp_model.CpSolver()
        slv.parameters.num_search_workers = 8
        st = slv.Solve(m)
        assert st == cp_model.OPTIMAL
        return int(round(slv.ObjectiveValue()))

    ram_c5sq = max_alpha_le_2(n5, adj5)
    ram_c7sq = max_alpha_le_2(n7, adj7)
    # W_196 anatomy: 14-regular, 343 maximal cliques (196 of size 5, 147 of size 4), bar_chi_f = 39.2
    V196 = [x for x in product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 in (0, 1, 2, 3)]
    idx196 = {p: i for i, p in enumerate(V196)}
    degs196 = []
    for p in V196:
        d_p = sum(1 for delta in product((-1, 0, 1), repeat=3)
                  if any(delta) and tuple((p[k] + delta[k]) % 7 for k in range(3)) in idx196)
        degs196.append(d_p)
    clq_sizes = Counter()
    for a in product(range(7), repeat=3):
        cl = [tuple((a[k] + u[k]) % 7 for k in range(3)) for u in product((0, 1), repeat=3)
              if tuple((a[k] + u[k]) % 7 for k in range(3)) in idx196]
        clq_sizes[len(cl)] += 1
    # q_4 unsigned Z_3 self-convolution check
    certs = json.load(open(f"{C1_DIR}/wedge_d/wd_exact_qc_certs_d4_to_d7.json"))
    c_val = math.cos(math.pi / 7.0)
    q4_grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
    q4_raw = certs["dims"]["d=4"]["q_exact_qc"]
    cls_map = {0: 0, 1: 1, 6: 1, 2: 2, 5: 2, 3: 3, 4: 3}
    for x in product(range(7), repeat=4):
        c = [0, 0, 0, 0]
        for xi in x:
            c[cls_map[xi]] += 1
        a, b, e = [float(Fraction(s)) for s in q4_raw[f"({c[0]}, {c[1]}, {c[2]}, {c[3]})"]]
        q4_grid[x] = a + b * c_val + e * c_val * c_val
    M_th4 = float(np.sum(q4_grid))
    # q_4 is the 2-point autocorrelation (q_4(0)=1, sum q_4 = M = theta^4, hq = fftn(q_4) >= 0).
    # By Wiener-Khinchin for p = 1_S / M: hat_q(k) = M * |hat_p(k)|^2 => |hat_p(k)| = sqrt(hq(k) / M)!
    hq4 = np.maximum(np.real(np.fft.fftn(q4_grid)), 0.0)
    phat_abs = np.sqrt(hq4 / M_th4)
    # Discrete circular self-convolution (|phat| * |phat|)(k) = sum_j |phat(j)| |phat(k - j)|:
    conv_abs = np.real(np.fft.ifftn(np.fft.fftn(phat_abs) ** 2))
    z3_ratios = []
    b4_vals = []
    scale_id = (7.0**4) / M_th4
    for k in product(range(7), repeat=4):
        if k == (0, 0, 0, 0):
            continue
        if any(ki in (3, 4) for ki in k):
            z3_ratios.append(conv_abs[k] / (scale_id * phat_abs[k]))
        else:
            b4_vals.append(conv_abs[k])
    b4_raw_min, b4_raw_max = min(b4_vals), max(b4_vals)
    rec(
        "WC-4",
        "Ramsey Law, W_196 anatomy & q_4 unsigned Z_3 self-convolution cross-check",
        ram_c5sq == 10 and ram_c7sq == 8 and set(degs196) == {14} and dict(clq_sizes) == {5: 196, 4: 147}
        and abs(min(z3_ratios) - 2.9290) < 1e-3
        and abs(b4_raw_min - 8.9769) < 1e-3 and abs(b4_raw_max - 11.6737) < 1e-3,
        f"max|H(alpha<=2)|: C5^2={ram_c5sq}, C7^2={ram_c7sq}; W_196: 14-reg, clqs={dict(clq_sizes)}, bar_chi_f=39.2; "
        f"q_4 Z_3 min_ratio={min(z3_ratios):.4f}, B4\\{{0}} conv=[{b4_raw_min:.4f}, {b4_raw_max:.4f}]",
    )


# =============================================================================
# WEDGE A AUDIT (`wave27-gpu-forge`)
# =============================================================================

def _b5_stabilizer_info(pts: list[tuple[int, ...]]) -> tuple[int, int, dict[int, int]]:
    """Compute exact stabilizer of a 5D point set inside B_5 (order 3840) from scratch."""
    from itertools import permutations
    pset = set(pts)
    stab_elems = []
    for perm in permutations(range(5)):
        for mask in range(32):
            signs = [1 if (mask >> i) & 1 == 0 else -1 for i in range(5)]
            ok = True
            for p in pts:
                q = tuple((signs[i] * p[perm[i]]) % 7 for i in range(5))
                if q not in pset:
                    ok = False
                    break
            if ok:
                stab_elems.append((perm, tuple(signs)))
    # Compute element orders inside the stabilizer subgroup
    order_hist: dict[int, int] = defaultdict(int)
    for perm, signs in stab_elems:
        cur_p = list(range(5))
        cur_s = [1] * 5
        for k in range(1, 20):
            nxt_p = [cur_p[perm[i]] for i in range(5)]
            nxt_s = [cur_s[perm[i]] * signs[i] for i in range(5)]
            cur_p, cur_s = nxt_p, nxt_s
            if cur_p == list(range(5)) and cur_s == [1] * 5:
                order_hist[k] += 1
                break
    # Check S_1 = {p in pset : 0 in {min(c,7-c)}? Wait: weight-1 / port count from S_1 = neighbors of 0? No, S_1 = points with sum of weights? Wait: S_1 in Wall 33C is the set of points in C_7^5 adjacent to 0? No, distance-1? Let's just return stab order and order_hist!}
    return len(stab_elems), len(order_hist), dict(order_hist)


def audit_wedge_a() -> None:
    print("\n================ WEDGE A AUDIT (`wave27-gpu-forge`) ================", flush=True)

    # WA-1: B_5 quotient witnesses (Z_5 -> 367 cold positive control, cls 150 Q_8 -> 336, cls 152 Z_8 -> 336)
    # Independently verify 0-conflict C_7^5 IS AND exact B_5 stabilizer order & element-order histogram!
    b5 = json.load(open(f"{C1_DIR}/witness_wa_b5_quotients.json"))
    b5_ok = True
    b5_msgs = []
    for k, exp_n, req_div, req_ord in [
        ("z5_cold_367", 367, 5, 5),
        ("ord8_cls150_Q8_336", 336, 8, 4),
        ("ord8_cls152_Z8_336", 336, 8, 8),
    ]:
        pts = [tuple(p) for p in b5[k]["pts"]]
        ok, msg = verify_c7_pow_is(pts, 5)
        st_ord, _, oh = _b5_stabilizer_info(pts)
        grp_ok = (st_ord % req_div == 0) and (oh.get(req_ord, 0) > 0)
        if k == "ord8_cls150_Q8_336":
            grp_ok = grp_ok and (oh.get(4, 0) >= 6)  # Q_8 has 6 elements of order 4
        b5_ok = b5_ok and ok and len(pts) == exp_n and grp_ok
        b5_msgs.append(f"{k}:M={len(pts)},|Stab|={st_ord},ords={oh},ok={ok and grp_ok}")
    rec("WA-1", "B_5 quotient witnesses (Z_5=367 cold control, cls150 Q_8=336, cls152 Z_8=336) + exact B_5 stabilizer",
        b5_ok, "; ".join(b5_msgs))

    # WA-2: GPU waveguide twin witnesses (686v x 3 & H_{(1,1,2,2,3)} 315v)
    wt = json.load(open(f"{C1_DIR}/witness_wa_waveguide_twins.json"))
    wt_specs = [
        ("wg_d4_123m1_03_686v", 4, 99, (1, 2, 3, 6), {0, 3}),
        ("wg_d4_123m1_02_686v", 4, 100, (1, 2, 3, 6), {0, 2}),
        ("wg_d4_1122_04_686v", 4, 101, (1, 1, 2, 2), {0, 4}),
        ("wg_d5_H11223_2401v", 5, 315, (1, 1, 2, 2, 3), {0}),
    ]
    wt_ok = True
    wt_msgs = []
    for k, d, sz, a_vec, R_set in wt_specs:
        pts = [tuple(p) for p in wt[k]["pts"]]
        ok, _ = verify_c7_pow_is(pts, d)
        mem = all(sum(a_vec[i] * p[i] for i in range(d)) % 7 in R_set for p in pts)
        wt_ok = wt_ok and ok and len(pts) == sz and mem
        wt_msgs.append(f"{k}={len(pts)}({'OK' if ok and mem else 'BAD'})")
    rec("WA-2", "GPU waveguide twin witnesses (99, 100, 101, 315)", wt_ok, "; ".join(wt_msgs))

    # WA-3: All 6 final d=6 GPU witnesses (pure-func 1,109, 1,107, zero-triple 1,106 & 1,100, non-prod func 1,098, cold wg5 1,065)
    d6_specs = [
        ("witness_wa_d6_func_1109.txt", 1109, True, None, None),
        ("witness_wa_d6_1107.txt", 1107, False, 1, None),
        ("witness_wa_d6_notriples_1106.txt", 1106, False, 0, None),
        ("witness_wa_d6_notriples_1100.txt", 1100, False, 0, None),
        ("witness_wa_d6_func_np_1098.txt", 1098, True, 0, None),
        ("witness_wa_d6_cold_wg5_1065.txt", 1065, False, None, ((1, 1, 1, 3, 3, 1), {0, 2, 3, 4, 5})),
    ]
    d6_ok = True
    d6_msgs = []
    for fn, exp_n, req_func, exp_triples, wg_spec in d6_specs:
        pts = load_txt_pts(f"{C1_DIR}/{fn}")
        ok, _ = verify_c7_pow_is(pts, 6)
        mf, tr = fiber_profile(pts, 6)
        deltas = lovasz_weight_deltas(pts, 6)
        spec_ok = ok and len(pts) == exp_n
        if req_func:
            spec_ok = spec_ok and (1 in mf)
        if exp_triples is not None:
            spec_ok = spec_ok and (sum(tr) == exp_triples)
        if wg_spec is not None:
            a_vec, R_set = wg_spec
            # Exact Lovasz 5/7 waveguide: missing 2 residues at diff +-2 mod 7 (Z_7 \ {1,6} up to shift)
            res_vals = {sum(a_vec[i] * p[i] for i in range(6)) % 7 for p in pts}
            spec_ok = spec_ok and (res_vals == R_set)
        d6_ok = d6_ok and spec_ok
        d6_msgs.append(f"{fn}(M={len(pts)},mf={mf},tr={sum(tr)},D1={deltas[1]:.2f},D2={deltas[2]:.2f},ok={spec_ok})")
    rec("WA-3", "All 6 GPU d=6 surge witnesses (func 1,109, 1,107, zero-triple 1,106/1,100, func-np 1,098, cold wg5 1,065)",
        d6_ok, "; ".join(d6_msgs))

    # WA-4: Wedge A JSON certificate & campaign consistency (4D slice reduction + 58 GPU campaign runs)
    j_4d = json.load(open(f"{C1_DIR}/wa_4d_slice_reduction.json"))
    j_b5 = json.load(open(f"{C1_DIR}/wa_b5_open_sweep.json"))
    j_ch = json.load(open(f"{C1_DIR}/wa_chiral_c7_pow6_results.json"))
    j_rk = json.load(open(f"{C1_DIR}/wa_rocket_strike_results.json"))
    ok_4d = (
        j_4d["Q8_147_4D"]["status"] == "OPTIMAL" and j_4d["Q8_147_4D"]["alpha_orbs"] == 13
        and j_4d["Z8_151_4D"]["status"] == "OPTIMAL" and j_4d["Z8_151_4D"]["alpha_orbs"] == 13
    )
    b5_list = j_b5["results"] if isinstance(j_b5, dict) and "results" in j_b5 else j_b5
    ch_list = j_ch["results"]
    rk_list = j_rk["results"]
    b5_max = max(r.get("best_W", r.get("best_actual", 0)) for r in b5_list)
    ch_max = max(r["best_actual"] for r in ch_list)
    rk_d5_max = max(r["best_actual"] for r in rk_list if r["group"] == "wgbox")
    rk_lin_max = max(r["best_actual"] for r in rk_list if r["group"] == "linquot")
    zero_conf = all(r.get("conflicts", 0) == 0 for r in list(b5_list) + list(ch_list) + list(rk_list))
    rec("WA-4", "Wedge A 4D slice certs + 58-run GPU campaign JSON consistency (B_5, Chiral d=6, Rocket boxes/linquots)",
        ok_4d and zero_conf and len(b5_list) == 38 and len(ch_list) == 12 and len(rk_list) == 8
        and b5_max == 337 and ch_max == 1064 and rk_d5_max == 367 and rk_lin_max == 9604,
        f"4D_147/151=13(OPT), runs={len(b5_list)}+{len(ch_list)}+{len(rk_list)}=58, "
        f"b5_max={b5_max}, chiral_d6_max={ch_max}, wgbox_d5_max={rk_d5_max}, linquot_max={rk_lin_max}, zero_conf={zero_conf}")


# =============================================================================
# HYGIENE & PURE-KERNEL LEAN 4 CHECKS
# =============================================================================

def audit_hygiene_and_lean() -> None:
    print("\n================ HYGIENE & LEAN 4 PURE-KERNEL AUDIT ================", flush=True)

    # HYG-1: Zero Stage-22 edits to read-only paths
    # (Note: ShannonC7/Main.lean & ShannonC7/Stage21C2Records.lean are pre-existing uncommitted
    # Stage 21 Cycle 2 baseline files with mtime 15:01:48/51 before Stage 22 started at 15:02:25.)
    ro_prefixes = (
        "ShannonC7/", "papers/paper/", "papers/arxiv_paper_c7_lower/",
        "THEORY_LEDGER.md", "research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md",
        "research/01_spectral_and_upper_atlas/c7_frontier_v2/DEAD_ENDS_REGISTRY.md",
    )
    ro_re = re.compile(r"^research/stage(1[0-9]|2[01])/")
    s22_start_mtime = os.stat(f"{ROOT}/research/02_discovery_stages/stage22").st_ctime
    # Actually compare against exact Stage 22 launch cutoff 2026-12-07 15:02:00 local time:
    cutoff_ts = time.mktime(time.strptime("2026-12-07 15:02:00", "%Y-%m-%d %H:%M:%S"))
    out = subprocess.check_output(["git", "-C", ROOT, "status", "--short"], text=True)
    ro_hits = []
    preexisting_s21c2 = []
    for line in out.splitlines():
        if not line.strip():
            continue
        p = line[3:].strip()
        if any(p.startswith(pref) for pref in ro_prefixes) or ro_re.match(p):
            full_p = os.path.join(ROOT, p)
            if p in ("ShannonC7/Main.lean", "ShannonC7/Stage21C2Records.lean") and os.stat(full_p).st_mtime < cutoff_ts:
                preexisting_s21c2.append(p)
            else:
                ro_hits.append(line)
    rec("HYG-1", "Zero Stage-22 edits to read-only paths (git status --short + mtime gate)",
        len(ro_hits) == 0,
        f"s22_ro_violations={len(ro_hits)}, pre_s22_uncommitted_s21c2={preexisting_s21c2}")

    # HYG-2: Zero .tmp_work*, binaries, .pyc, __pycache__, .olean inside research/02_discovery_stages/stage22/
    s22_dir = f"{ROOT}/research/02_discovery_stages/stage22"
    junk = []
    for dirpath, dirnames, filenames in os.walk(s22_dir):
        for dn in dirnames:
            if dn.startswith(".tmp_work") or dn == "__pycache__":
                junk.append(os.path.join(dirpath, dn))
        for fn in filenames:
            fp = os.path.join(dirpath, fn)
            if fn.endswith((".pyc", ".olean", ".o", ".bin", ".gbin", ".so", ".out")):
                junk.append(fp)
            else:
                # Check ELF magic header on executable files
                try:
                    with open(fp, "rb") as f:
                        if f.read(4) == b"\x7fELF":
                            junk.append(f"ELF:{fp}")
                except OSError:
                    pass
    rec("HYG-2", "Zero .tmp_work*, ELF binaries, .pyc/__pycache__/.olean in research/02_discovery_stages/stage22/",
        len(junk) == 0, f"junk_count={len(junk)}" + (f" ({junk[:5]})" if junk else ""))

    # LEAN-1: Pure-kernel token scan on Stage22C1.lean (compatible with scripts/verify_axioms.sh)
    src = open(LEAN_FILE).read()
    # Strip line comments and block comments before token scan
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_lines = [re.sub(r"--.*", "", ln) for ln in no_block.splitlines()]
    code = "\n".join(code_lines)
    forbidden = []
    for tok in (r"\bsorry\b", r"\badmit\b", r"\bnative_decide\b", r"\bpartial\b", r"^\s*axiom\b", r"^\s*import\s+Mathlib\.Tactic\s*$"):
        if re.search(tok, code, flags=re.M):
            forbidden.append(tok)
    pub_thms = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", code, flags=re.M)
    rec("LEAN-1", "Stage22C1.lean pure-kernel token & targeted-import compliance",
        len(forbidden) == 0 and len(pub_thms) == 41,
        f"public_theorems={len(pub_thms)}, forbidden_hits={len(forbidden)}")


def main() -> None:
    t0 = time.time()
    audit_wedge_d()
    audit_wedge_b()
    audit_wedge_c()
    audit_wedge_a()
    audit_hygiene_and_lean()
    n_pass = sum(1 for r in RESULTS if r["ok"])
    n_fail = len(RESULTS) - n_pass
    print(f"\n================ SUMMARY: {n_pass} PASS, {n_fail} FAIL ({time.time() - t0:.2f}s) ================", flush=True)
    if n_fail > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
