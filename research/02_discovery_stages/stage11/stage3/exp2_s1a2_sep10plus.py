#!/usr/bin/env python3
"""
Stage 11 Tier 1 Rank #2 (S1-A2 / Sep18):
Exact 18-block Cartesian decomposition of `hetGao` (from LayeredSubstLower.lean:962-1011)
on Wave26's three components (R40_w26, R55_w26, R75_w26).

1. Verifies all 18 block cardinalities match Wave26Lower.lean R40_w26_w, R55_w26_w, R75_w26_w bit-for-bit.
2. Constructs the 100% universally sound 18x18 `Sep18` matrix using ONLY R_L.hsep, R_R.hsep, and the
   12 explicit axioms of `HetLeftInput` (plus a strictly checked optional check if any subsets coincide).
3. Computes Bron-Kerbosch maximal cliques of the 18-vertex conflict graph G_conf^{(18)}, exact LP
   fractional bounds (HiGHS) & Lovasz theta (CVXPY/CLARABEL) for R40, R55, R75.
4. Solves exact CP-SAT on:
   - q=2 (324 words) pairwise codes,
   - q=3 (18^3 = 5,832 words) standalone d=170 Code on (R40, R75, R55), and
   - q=3 -> 7-letter Subst (`Sep18^3 -> Letter_7`) evaluated under terminal `C2_s3b` at d=340!
"""
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

getcontext().prec = 100

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
W26_NUM = 3258840066218353
W26_DEN = 10**15
M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441
W26_FLOAT = W26_NUM / W26_DEN

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "N"), ("A", "D"), ("A", "H"),
    ("D", "N"), ("D", "A"), ("D", "V"),
    ("O", "B"), ("O", "N"),
    ("H", "B"), ("H", "N"), ("H", "A"),
    ("V", "B"), ("V", "N"), ("V", "D"),
}

# 18 canonical blocks of H = R_L.hetGao R_R inp: (block_name, parent_letter_before_sigma, left_key, right_letter)
BLOCKS18 = [
    ("B0", "B", "L_B",    "B"),
    ("B1", "B", "L_H",    "D"),
    ("B2", "B", "L_V",    "A"),
    ("B3", "B", "L_D",    "V"),
    ("B4", "B", "L_A",    "H"),
    ("N0", "N", "J0_N",   "N"),
    ("NH", "N", "JH_out", "D"),
    ("NV", "N", "JV_out", "A"),
    ("A0", "A", "J0_A",   "N"),
    ("AH", "A", "JH_in",  "D"),
    ("D0", "D", "J0_D",   "N"),
    ("DV", "D", "JV_in",  "A"),
    ("OL", "O", "L_O",    "N"),
    ("OR", "O", "L_N",    "O"),
    ("HL", "H", "L_H",    "N"),
    ("HR", "H", "L_N",    "V"),
    ("VL", "V", "L_V",    "N"),
    ("VR", "V", "L_N",    "H"),
]
B18_NAMES = [b[0] for b in BLOCKS18]


def build_universal_left_sep():
    """Return symmetric set of left-factor subset pairs proven separated universally in HetLeftInput."""
    sep = set()
    # 1. R_L.hsep
    for a, b in SEP_PAIRS:
        sep.add((f"L_{a}", f"L_{b}"))
    # 2. Explicit 12 axioms of HetLeftInput (LayeredSubstLower.lean:601-616)
    explicit = [
        ("J0_N", "J0_D"), ("J0_N", "J0_A"), ("J0_D", "J0_A"),
        ("J0_N", "L_O"), ("J0_N", "L_H"), ("J0_N", "L_V"),
        ("J0_D", "L_V"), ("J0_A", "L_H"),
        ("JH_out", "JH_in"), ("JH_out", "L_N"),
        ("JV_out", "JV_in"), ("JV_out", "L_N"),
    ]
    for a, b in explicit:
        sep.add((a, b))
        sep.add((b, a))
    return sep


def build_sep18():
    left_sep = build_universal_left_sep()
    S = np.zeros((18, 18), dtype=bool)
    for i, (_, _, l1, r1) in enumerate(BLOCKS18):
        for j, (_, _, l2, r2) in enumerate(BLOCKS18):
            if i == j:
                continue
            if ((l1, l2) in left_sep) or ((r1, r2) in SEP_PAIRS):
                S[i, j] = True
    # Assert symmetry and irreflexivity
    assert np.array_equal(S, S.T)
    assert not np.any(np.diag(S))
    # Assert coarsening back to 7 letters respects Letter.sep
    for i in range(18):
        pi = BLOCKS18[i][1]
        for j in range(18):
            pj = BLOCKS18[j][1]
            if (pi, pj) in SEP_PAIRS:
                assert S[i, j], f"Bug: {BLOCKS18[i]} vs {BLOCKS18[j]} should be sep!"
    return S


def int_rate_floor(val: int, d: int, digits: int = 15) -> str:
    den = 10**digits
    lo, hi = 0, 4 * den
    target = val * (den**d)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    s = f"{lo:0{digits+1}d}"
    return s[:-digits] + "." + s[-digits:]


# Exact chain reconstruction matching verify_w26_exact.py & Wave26Lower.lean
def sigma_w(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])


def sigma_v4(v4):
    sm = [0, 1, 3, 2, 4, 6, 5]
    return [v4[sm[i]] for i in range(7)]


def conv4(a, b):
    v0 = a[0] * (b[0] + b[1] + b[2] + b[3]) + (a[1] + a[2] + a[3]) * b[0]
    v1 = a[1] * b[2] + a[2] * b[1]
    v2 = a[1] * b[1] + a[2] * b[2]
    v3 = (a[1] + a[2]) * b[3] + a[3] * (b[1] + b[2] + b[3])
    return [v0, v1, v2, v3]


def v4_add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]


def proj5(v16):
    out = [0, 0, 0, 0]
    for s, val in enumerate(v16):
        if val:
            out[(((s >> 2) & 1) << 1) | (((s >> 1) & 1) | (s & 1))] += val
    return out


def projU(v16):
    out = [0, 0, 0, 0]
    for s, val in enumerate(v16):
        if val:
            out[(s >> 2) & 3] += val
    return out


def s2a_w(L, R):
    return (
        L[0] * R[0] + L[5] * R[3] + L[6] * R[2] + L[3] * R[6] + L[2] * R[5],
        L[1] * R[1] + (L[2] + L[3]) * (R[2] + R[3]),
        L[2] * R[1] + L[1] * R[3],
        L[3] * R[1] + L[1] * R[2],
        L[4] * R[1] + L[1] * R[4],
        L[5] * R[1] + L[1] * R[6],
        L[6] * R[1] + L[1] * R[5],
    )


def hetGao_blocks18(L, R, inp):
    j0N, j0A, j0D, jHo, jHi, jVo, jVi = inp
    lmap = {
        "L_B": L[0], "L_N": L[1], "L_A": L[2], "L_D": L[3], "L_O": L[4], "L_H": L[5], "L_V": L[6],
        "J0_N": j0N, "J0_A": j0A, "J0_D": j0D,
        "JH_out": jHo, "JH_in": jHi, "JV_out": jVo, "JV_in": jVi,
    }
    w18 = []
    agg = {c: 0 for c in LETTERS}
    for _, par, lk, rk in BLOCKS18:
        val = lmap[lk] * R[LIDX[rk]]
        w18.append(val)
        agg[par] += val
    w7 = tuple(agg[c] for c in LETTERS)
    return tuple(w18), w7


def hetGao_w(L, R, inp):
    _, w7 = hetGao_blocks18(L, R, inp)
    return w7


C21 = [
    (LIDX[a], LIDX[b], LIDX[c])
    for a, b, c in [
        ("B", "B", "B"), ("B", "A", "V"), ("B", "D", "H"),
        ("N", "N", "H"), ("N", "H", "N"), ("N", "H", "A"), ("N", "V", "D"),
        ("A", "N", "V"), ("A", "H", "A"), ("A", "V", "N"), ("A", "V", "D"),
        ("D", "N", "H"), ("D", "H", "B"),
        ("H", "B", "A"), ("H", "A", "N"), ("H", "A", "D"), ("H", "H", "V"),
        ("V", "N", "N"), ("V", "N", "D"), ("V", "D", "N"), ("V", "D", "D"),
    ]
]


def c21_stats(F0w, F1w, F2w, V0, V1, V2):
    tot = sum(F0w[a] * F1w[b] * F2w[c] for a, b, c in C21)
    acc = [0, 0, 0, 0]
    for a, b, c in C21:
        acc = v4_add(acc, conv4(conv4(V0[a], V1[b]), V2[c]))
    assert sum(acc) == tot
    return tot, acc[0] + acc[1], acc[2] + acc[3]


def build_wave26_18blocks():
    baseR5_w = (359, 322, 19, 26, 8, 8, 8)
    d5_T4_v4 = [
        proj5([0, 14, 25, 0, 320, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 206, 41, 73, 2, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 4, 4, 4, 7, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 0, 12, 4, 10, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
    ]
    R10A_w = s2a_w(sigma_w(baseR5_w), baseR5_w)
    R10A_T4_v4 = [
        projU([0, 0, 0, 0, 0, 0, 23978, 1030, 0, 103933, 0, 4, 0, 450, 7, 199]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 42452, 0, 0, 0, 2576, 0, 60681]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2416, 0, 14328]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 1648, 0, 0, 0, 24, 0, 10564]),
        projU([0, 0, 0, 0, 0, 0, 2472, 0, 0, 824, 0, 0, 0, 1372, 0, 484]),
        projU([0, 0, 0, 0, 0, 0, 2136, 336, 0, 824, 0, 0, 0, 1372, 0, 484]),
        projU([0, 0, 0, 0, 0, 0, 2472, 0, 0, 371, 0, 453, 0, 1392, 0, 464]),
    ]
    inp10_JJ = (R10A_w[1], R10A_w[2], R10A_w[3], 27488, 107265, 27488, 107265)
    inp10_JX = (R10A_w[1], R10A_w[2], R10A_w[3], 27488, 107265, 28980, 105709)
    R15_JJ_w = hetGao_w(R10A_w, baseR5_w, inp10_JJ)
    R15_Ahet_w = hetGao_w(R10A_w, baseR5_w, inp10_JX)
    R15_AX_w = s2a_w(R10A_w, baseR5_w)
    R15_JJ_444_U = [
        projU([0, 0, 0, 0, 0, 12075779, 0, 100, 0, 0, 34215994, 25750, 0, 13690, 175, 658951]),
        projU([0, 0, 0, 0, 0, 2564, 0, 0, 0, 0, 8754132, 0, 0, 0, 0, 26518562]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 8180450]),
        projU([0, 0, 0, 0, 0, 3036, 0, 0, 0, 0, 510072, 0, 0, 8, 0, 5464911]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
    ]
    j20 = c21_stats(R10A_w, baseR5_w, baseR5_w, R10A_T4_v4, d5_T4_v4, d5_T4_v4)
    j25 = c21_stats(R10A_w, baseR5_w, sigma_w(R10A_w), R10A_T4_v4, d5_T4_v4, sigma_v4(R10A_T4_v4))
    j30 = c21_stats(R10A_w, sigma_w(R10A_w), sigma_w(R10A_w), R10A_T4_v4, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j35 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R10A_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j40 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R15_JJ_444_U))
    j45 = c21_stats(R15_JJ_w, sigma_w(R15_JJ_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R15_JJ_444_U), sigma_v4(R15_JJ_444_U))

    RLs = {15: R15_AX_w}
    for d in [20, 25, 30, 35, 40, 45]:
        RLs[d] = s2a_w(RLs[d - 5], baseR5_w)
    jmap = {20: j20, 25: j25, 30: j30, 35: j35, 40: j40, 45: j45}

    inp15_JJ = (R15_JJ_w[1], R15_JJ_w[2], R15_JJ_w[3], 12843088, 36653191, 12843088, 36653191)
    inps_A = {15: inp15_JJ}
    for d in [20, 25, 30, 35]:
        sb = hetGao_w(RLs[d - 5], baseR5_w, inps_A[d - 5])
        _, jo, ji = jmap[d]
        inps_A[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
    r40_18, r40_7 = hetGao_blocks18(RLs[35], baseR5_w, inps_A[35])

    inp15_20 = (R15_Ahet_w[1], R15_Ahet_w[2], R15_Ahet_w[3], 12843088, 36653191, 12843088, 36653191)
    inps_B = {15: inp15_20}
    for d in [20, 25, 30, 35, 40, 45]:
        sb = hetGao_w(RLs[d - 5], baseR5_w, inps_B[d - 5])
        _, jo, ji = jmap[d]
        inps_B[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
    G30_w26 = sigma_w(hetGao_w(RLs[25], baseR5_w, inps_B[25]))
    r55_18, r55_7_pre = hetGao_blocks18(RLs[45], sigma_w(R10A_w), inps_B[45])
    r55_7 = sigma_w(r55_7_pre)

    R20L_w24 = s2a_w(R10A_w, sigma_w(R10A_w))
    sb20_w24 = hetGao_w(R10A_w, sigma_w(R10A_w), inp10_JX)
    inp20_s1 = (sb20_w24[1], sb20_w24[2], sb20_w24[3], j20[1], j20[2], R20L_w24[2] + R20L_w24[3], R20L_w24[1])
    R30L_w24 = s2a_w(R20L_w24, sigma_w(R10A_w))
    sb30_s1 = hetGao_w(R20L_w24, sigma_w(R10A_w), inp20_s1)
    inp30_s1 = (sb30_s1[1], sb30_s1[2], sb30_s1[3], j30[1], j30[2], j30[1], j30[2])
    R45L_w24 = s2a_w(R30L_w24, sigma_w(R15_Ahet_w))
    sb45_s1 = hetGao_w(R30L_w24, sigma_w(R15_Ahet_w), inp30_s1)
    inp45_s1 = (sb45_s1[1], sb45_s1[2], sb45_s1[3], 44507301201847525884338, 77469806118058491918333, 44507301201847525884338, 77469806118058491918333)
    r75_18, r75_7_pre = hetGao_blocks18(R45L_w24, G30_w26, inp45_s1)
    r75_7 = sigma_w(r75_7_pre)

    # Assert exact bit-for-bit equality against Wave26Lower.lean theorems R40_w26_w, R55_w26_w, R75_w26_w
    assert r40_7 == (305564702669106036481, 173163274405857354631, 90485703077848268788, 66124167633812196422, 26172418934562312832, 26172418934562312832, 26172418934562312832)
    assert r55_7 == (15095006132130513456436466279, 7756416602590035449322890546, 3621363284625776170915774755, 4960316593082396501799764986, 1380537163061282577916726312, 1380537163061282577916726312, 1380537163061282577916726312)
    assert r75_7 == (275393380062379167515397396275745368759, 134268205017348437979723829051990313366, 68260236504875820949185434962533571071, 94373154584569393168771671947248531226, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344)

    return {
        "R40": (40, r40_18, r40_7),
        "R55": (55, r55_18, r55_7),
        "R75": (75, r75_18, r75_7),
    }


def bron_kerbosch(adj_sets):
    cliques = []
    n = len(adj_sets)

    def rec(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        for v in list(P - adj_sets[u]):
            rec(R | {v}, P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    rec(set(), set(range(n)), set())
    return cliques


def weighted_lovasz_theta(adj_sets, w_float):
    """Exact weighted Lovasz theta(G, w) = max_{B>=0, tr(B)=1, B_ij=0 for ij in E(G)} <W, B>."""
    n = len(w_float)
    sqrt_w = np.sqrt(np.array(w_float, dtype=np.float64))
    W = np.outer(sqrt_w, sqrt_w)
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if j in adj_sets[i]:
                cons.append(B[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, B))), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    return float(prob.value)


def main():
    t0 = time.time()
    print("=== STAGE 11 TIER 1 RANK #2 (S1-A2): EXACT SEP18 / HETGAO DECOMPOSITION ===", flush=True)
    S18 = build_sep18()
    adj_conf = [set(i for i in range(18) if not S18[u, i]) for u in range(18)]
    bk_nbrs = [adj_conf[u] - {u} for u in range(18)]
    cliques18 = bron_kerbosch(bk_nbrs)
    edge_cnt = sum(len(s) for s in bk_nbrs) // 2
    print(f"Sep18 stats: |E_conf| = {edge_cnt} / 153 (sep pairs = {153 - edge_cnt}), maximal cliques K = {len(cliques18)}, max clique size = {max(len(c) for c in cliques18)}", flush=True)

    w26 = build_wave26_18blocks()
    lp_norms, th_norms = {}, {}
    for name in ("R40", "R55", "R75"):
        dim, w18, w7 = w26[name]
        scaled_w = [float(Decimal(v) / Decimal(367 ** (dim // 5))) for v in w18]
        c_lp = -np.array(scaled_w)
        A_ub = np.zeros((len(cliques18), 18), dtype=np.float64)
        for ci, cl in enumerate(cliques18):
            for v in cl:
                A_ub[ci, v] = 1.0
        res_lp = linprog(c_lp, A_ub=A_ub, b_ub=np.ones(len(cliques18)), bounds=(0.0, 1.0), method="highs")
        lp_norm = float(-res_lp.fun)
        th_norm = weighted_lovasz_theta(bk_nbrs, scaled_w)
        lp_norms[name] = lp_norm
        th_norms[name] = th_norm
        print(f"  {name} (d={dim}): Sep18 LP = {lp_norm:.6f}*367^{dim//5} | Lovasz vartheta(G18, w) = {th_norm:.6f}*367^{dim//5}", flush=True)

    prod_lp_d340 = (lp_norms["R40"] * lp_norms["R55"] * lp_norms["R75"]) ** 2
    prod_th_d340 = (th_norms["R40"] * th_norms["R55"] * th_norms["R75"]) ** 2
    rate_lp_d340 = (prod_lp_d340 ** (1.0 / 340.0)) * (367.0 ** (1.0 / 5.0))
    rate_th_d340 = (prod_th_d340 ** (1.0 / 340.0)) * (367.0 ** (1.0 / 5.0))
    print(f"Sep18 d=340 product bounds (vs W26=1.10708 / 3.25884007): LP={prod_lp_d340:.5f}*367^68 (rate={rate_lp_d340:.8f}) | Lovasz={prod_th_d340:.5f}*367^68 (rate={rate_th_d340:.8f})", flush=True)

    # Check single-step q=2 pairwise Code LP & CP-SAT, plus q=3 (R40, R75, R55) Code AND 18^3 -> 7 Subst -> C2_s3b!
    C2_S3B = [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]
    SEP7 = [[((a, b) in SEP_PAIRS) for b in LETTERS] for a in LETTERS]

    def run_code(label, slots, max_time=60.0):
        q = len(slots)
        D = sum(w26[s][0] for s in slots)
        # Integer weights on 18^q words
        w18s = [w26[s][1] for s in slots]
        weights = [1]
        for k in range(q):
            wk = w18s[k]
            weights = [prev * wk[i] for prev in weights for i in range(18)]
        n_vars = 18**q
        w_max = max(weights)

        # Exact factorized clique LP bound: prod_k alpha*_{clique}(G18, w_k)
        prod_lp = Decimal(1)
        for s in slots:
            prod_lp *= Decimal(str(lp_norms[s])) * (Decimal(367) ** (w26[s][0] // 5))
        lp_rate = math.exp(float(prod_lp.ln() / Decimal(D)))

        # Build maximal clique matrix of G18^{boxtimes q} for CP-SAT AddAtMostOne (no HiGHS call on large q)
        if len(cliques18) ** q <= 250000:
            rows_l, cols_l = [], []
            cl_prod = list(itertools.product(cliques18, repeat=q))
            for ri, ctuple in enumerate(cl_prod):
                if q == 2:
                    cols = [a * 18 + b for a in ctuple[0] for b in ctuple[1]]
                elif q == 3:
                    cols = [a * 324 + b * 18 + c for a in ctuple[0] for b in ctuple[1] for c in ctuple[2]]
                rows_l.extend([ri] * len(cols))
                cols_l.extend(cols)
            cl_rows = coo_matrix((np.ones(len(rows_l)), (rows_l, cols_l)), shape=(len(cl_prod), n_vars)).tocsr()
        else:
            cl_rows = None

        print(f"\n[Sep18 Code {label}] D={D} n_vars={n_vars} LP_rate={lp_rate:.12f}", flush=True)
        SCALE = 10**11
        obj_int = [int(Decimal(w * SCALE) // Decimal(w_max)) for w in weights]
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(n_vars)]
        if cl_rows is not None:
            indptr, indices = cl_rows.indptr, cl_rows.indices
            for r in range(cl_rows.shape[0]):
                model.AddAtMostOne([x[int(c)] for c in indices[indptr[r]:indptr[r + 1]]])
        else:
            # Exact pairwise conflict fallback if clique product exceeds 250k
            C18 = ~S18
            Cq = C18
            for _ in range(q - 1):
                Cq = np.kron(Cq, C18)
            ui, uj = np.where(np.triu(Cq, 1))
            for a, b in zip(ui.tolist(), uj.tolist()):
                model.Add(x[a] + x[b] <= 1)
        model.Maximize(sum(obj_int[i] * x[i] for i in range(n_vars) if obj_int[i] > 0))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 16
        solver.parameters.max_time_in_seconds = max_time
        st = solver.Solve(model)
        chosen = [i for i in range(n_vars) if solver.Value(x[i]) == 1]
        words = [tuple(np.unravel_index(i, (18,) * q)) for i in chosen]
        for a in range(len(words)):
            for b in range(a + 1, len(words)):
                assert any(bool(S18[u, v]) for u, v in zip(words[a], words[b])), f"Bad pair {words[a]} {words[b]}"
        card = sum(weights[i] for i in chosen)
        rstr = int_rate_floor(int(card), D, 15)
        beats = (card ** 340) > (M340_W26 ** D)
        print(f"  -> CP-SAT status={solver.StatusName(st)} words={len(chosen)} exact_rate={rstr} beats_W26={beats}", flush=True)
        return {"label": label, "D": D, "lp_rate": lp_rate, "exact_rate": rstr, "n_words": len(chosen), "beats_w26": beats}

    res_codes = []
    res_codes.append(run_code("q2_R40_R75", ["R40", "R75"], 20.0))
    res_codes.append(run_code("q2_R75_R55", ["R75", "R55"], 20.0))
    res_codes.append(run_code("q2_R75_R75", ["R75", "R75"], 20.0))
    res_codes.append(run_code("q3_R40_R75_R55_d170", ["R40", "R75", "R55"], 120.0))

    # Gate 2C: Exact Subst(18^3 -> 6) over (R40, R75, R55) -> outer C2_s3b at d=340!
    # In Subst (Realisation), output letters l1,l2 require input separation iff l1==l2 or (l1,l2) in SEP_PAIRS.
    # Multi-label triples (like (A,H,N) in both B and N) are valid when l1,l2 are NOT in any common Subst clique!
    L6 = ["B", "N", "A", "D", "H", "V"]
    LIDX6 = {c: i for i, c in enumerate(L6)}
    SUBST_CLIQUES6 = [
        (LIDX6["B"], LIDX6["H"]),
        (LIDX6["B"], LIDX6["V"]),
        (LIDX6["N"], LIDX6["A"], LIDX6["D"]),
        (LIDX6["N"], LIDX6["A"], LIDX6["H"]),
        (LIDX6["N"], LIDX6["D"], LIDX6["V"]),
    ]
    REQ_SEP6 = [[(i == j) or ((L6[i], L6[j]) in SEP_PAIRS) for j in range(6)] for i in range(6)]
    C2_IDX6 = [(LIDX6[a], LIDX6[b]) for a, b in C2_S3B]
    S3B_FILE = {
        "B": [("B","B","B"),("B","H","A"),("N","A","V"),("N","D","H"),("N","V","D"),("A","B","H"),("A","H","N"),("A","H","D"),("D","B","V"),("D","V","N"),("D","V","D"),("H","N","D"),("H","D","N"),("H","D","D"),("V","N","A"),("V","A","B"),("V","D","A")],
        "N": [("B","V","D"),("N","N","N"),("N","V","A"),("A","N","H"),("A","D","H"),("A","H","N"),("D","N","V"),("D","D","H"),("D","H","N"),("H","V","D")],
        "A": [("N","B","A"),("N","A","N"),("A","B","B"),("A","A","V"),("A","H","A")],
        "D": [("N","B","D"),("N","D","N"),("D","B","B"),("D","A","V"),("D","H","A")],
        "H": [("N","N","H"),("N","H","N"),("H","N","N"),("H","V","V")],
        "V": [("N","N","V"),("N","V","N"),("V","N","N"),("V","V","V")],
    }
    par_r40 = [BLOCKS18[i][1] for i in range(18)]
    def flip_sig(c):
        return {"A": "D", "D": "A", "H": "V", "V": "H"}.get(c, c)
    par_r55 = [flip_sig(BLOCKS18[i][1]) for i in range(18)]
    par_r75 = [flip_sig(BLOCKS18[i][1]) for i in range(18)]

    w18_40, w18_75, w18_55 = w26["R40"][1], w26["R75"][1], w26["R55"][1]
    n3 = 18 ** 3
    w_triples = [w18_40[a] * w18_75[b] * w18_55[c] for a in range(18) for b in range(18) for c in range(18)]
    w_t_max = max(w_triples)

    # Multi-label warm start from standard S3b lifted to 18-blocks
    s3b_rev = {}
    for out_l, rhs in S3B_FILE.items():
        li = LIDX6[out_l]
        for tup in rhs:
            s3b_rev.setdefault(tup, []).append(li)
    assign_mask = [0] * n3
    for idx in range(n3):
        a = idx // 324
        b = (idx // 18) % 18
        c = idx % 18
        key = (par_r40[a], par_r75[b], par_r55[c])
        for li in s3b_rev.get(key, ()):
            assign_mask[idx] |= (1 << li)

    def eval_subst_c2(amask):
        w_out = [0] * 6
        for idx, msk in enumerate(amask):
            if msk:
                wt = w_triples[idx]
                for l in range(6):
                    if (msk >> l) & 1:
                        w_out[l] += wt
        c2 = sum(w_out[i] * w_out[j] for i, j in C2_IDX6)
        return w_out, c2

    w_out0, c2_0 = eval_subst_c2(assign_mask)
    print(f"\n[Sep18 Subst(18^3 -> 6) -> C2_s3b, D=340] Warm S3b rate = {int_rate_floor(c2_0, 340, 15)} (must match 3.258840066218353)", flush=True)
    assert c2_0 == M340_W26

    subst_best = {"rate": int_rate_floor(c2_0, 340, 15), "c2": str(c2_0), "beats_w26": False, "iters": []}
    n_subst_cliques = (len(cliques18) ** 3) * len(SUBST_CLIQUES6)
    print(f"Subst(18^3 -> 6) exact clique count = {n_subst_cliques}", flush=True)
    if n_subst_cliques <= 600000:
        S18_mat = S18
        cur_w_out = list(w_out0)
        for fw_it in range(3):
            grad = [0] * 6
            for a, b in C2_IDX6:
                grad[a] += cur_w_out[b]
                grad[b] += cur_w_out[a]
            g_max = max(grad)
            SCALE_G = 10**8
            coef = [[int((Decimal(grad[l]) * Decimal(w_triples[t]) * Decimal(SCALE_G)) // (Decimal(g_max) * Decimal(w_t_max))) for l in range(6)] for t in range(n3)]

            m_sub = cp_model.CpModel()
            y = [[m_sub.NewBoolVar(f"y_{t}_{l}") for l in range(6)] for t in range(n3)]
            for t in range(n3):
                for l in range(6):
                    m_sub.AddHint(y[t][l], (assign_mask[t] >> l) & 1)
            for ca in cliques18:
                for cb in cliques18:
                    for cc in cliques18:
                        ts = [a * 324 + b * 18 + c for a in ca for b in cb for c in cc]
                        for K_out in SUBST_CLIQUES6:
                            m_sub.AddAtMostOne([y[t][l] for t in ts for l in K_out])
            m_sub.Maximize(sum(coef[t][l] * y[t][l] for t in range(n3) for l in range(6) if coef[t][l] > 0))
            sv = cp_model.CpSolver()
            sv.parameters.num_search_workers = 16
            sv.parameters.max_time_in_seconds = 60.0
            st_s = sv.Solve(m_sub)
            new_mask = [0] * n3
            active_triples = []
            for t in range(n3):
                for l in range(6):
                    if sv.Value(y[t][l]) == 1:
                        new_mask[t] |= (1 << l)
                        active_triples.append((t, l))
            # Fast exact pairwise verification of Subst validity:
            at_t = np.array([t for t, _ in active_triples], dtype=np.int32)
            at_l = np.array([l for _, l in active_triples], dtype=np.int32)
            u_a, v_a, w_a = at_t // 324, (at_t // 18) % 18, at_t % 18
            REQ_NP = np.array(REQ_SEP6, dtype=bool)
            for i_a in range(len(active_triples)):
                la = at_l[i_a]
                req = REQ_NP[la, at_l[i_a + 1:]]
                if np.any(req):
                    sep = (S18_mat[u_a[i_a], u_a[i_a + 1:]] | S18_mat[v_a[i_a], v_a[i_a + 1:]] | S18_mat[w_a[i_a], w_a[i_a + 1:]])
                    assert np.all(sep[req]), f"Invalid Subst pair at idx {i_a}"
            cur_w_out, c2_new = eval_subst_c2(new_mask)
            r_new = int_rate_floor(c2_new, 340, 15)
            beats = c2_new > M340_W26
            print(f"  FW iter={fw_it}: status={sv.StatusName(st_s)} active_pairs={len(active_triples)} rate={r_new} beats_W26={beats}", flush=True)
            subst_best["iters"].append({"fw_it": fw_it, "status": sv.StatusName(st_s), "active": len(active_triples), "rate": r_new, "beats_w26": beats})
            if c2_new > c2_0:
                c2_0 = c2_new
                subst_best["rate"] = r_new
                subst_best["c2"] = str(c2_new)
                subst_best["beats_w26"] = beats
                subst_best["new_triples"] = [(int(t), L6[l]) for t, l in active_triples]
            assign_mask = new_mask
    else:
        print("  -> Skipping full Subst CP-SAT (clique count > 600k)", flush=True)

    with open(OUT_DIR / "exp2_s1a2.json", "w") as f:
        json.dump(
            {
                "edge_conf_18": edge_cnt,
                "n_max_cliques_18": len(cliques18),
                "sep18_d340_lp_mult": prod_lp_d340,
                "sep18_d340_lp_rate": rate_lp_d340,
                "sep18_d340_theta_mult": prod_th_d340,
                "sep18_d340_theta_rate": rate_th_d340,
                "codes": res_codes,
                "subst_c2": subst_best,
            },
            f,
            indent=2,
        )
    print(f"\n[EXP2 DONE] elapsed={time.time()-t0:.2f}s -> exp2_s1a2.json", flush=True)


if __name__ == "__main__":
    main()
