#!/usr/bin/env python3
r"""
Stage 26 Cycle 2 — Immediate Minute-5 Killer Pre-Flight Audit of CYCLE2_BLACKBOARD.md (#18)
Owner: cross-field-synth (100% zero-shared-code, imports only from synth/)

Tests TWO immediate Minute-5 Go/No-Go Gates from integration/CYCLE2_BLACKBOARD.md (#18):
  1. Gate O2-A (Mixed (mu_2, mu_1) Cubic & Quartic Potentials C_{2,2,1}(I), C_{2,2,1,1}(I)):
     - Exact asymptotic DC-vs-floor analysis: DC / floor = (Z_2^2 / Z_1)^n = 14.3055^n >> 1!
     - Exact 3-line proof that whenever hat(1_I)|_{A_n \ {0}} == 0, mu_1^{\otimes n} * 1_I is
       IDENTICALLY CONSTANT (M / 7^n), collapsing C_{2,2,1}(I) to its pure 2-point xi_3=0 diagonal!
     - Exact numerical test on C_7^{2,3,4} (10, 33, euler_d4_108) vs Bernoulli((theta/7)^d)
       vs continuous W21.3 Lovasz primal P_1^{\otimes d} vs C_5^{2,4} (including raw, centered,
       off-diagonal A* bispectrum, and quartic variants!).
  2. Gate O2-B (Joint H_four + min_cut_S Uncertainty & Unbalanced Cuts on Gate G1):
     - Constructs explicit Multi-Code Irreducible Switches in C_5^{⊠ 8} (M = 625, 0 edges, D_act = 0):
       (a) MultiCode8: union_{t=0..4} {(t, 2t)} x (W_t + v_t) using 5 distinct irreducible EF [6,3]_5 codes
       (b) Switch(Irred_EF63, I_5): exact asymmetric Pinwheel switch in C_5^{⊠ 8}
     - Computes EXACT H_four / ln N, EXACT min_cut_S across ALL 35 balanced 4|4 cuts, AND EXACT
       min_cut_S across ALL unbalanced cuts |A| in [d/3, 2d/3] (both 3|5 and 4|4 cuts!),
       comparing directly against euler_d4_108 (H_four + min_cut_S = 1.442)!
"""

import json
import math
import os
import sys
import time
from itertools import combinations, product

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cycle2_preflight_suite import det_mod_p, min_cut_balanced_schmidt
from stage26_preflight_harness import (
    LOVASZ_A1_C7,
    SQRT5,
    THETA_C7,
    asymmetric_pinwheel_switch,
    build_c7_reference_witnesses,
    build_gate_g1_suite,
    verify_is_mod_q,
)


# ==============================================================================
# 1. MINUTE-5 GATE O2-A: MIXED (mu_2, mu_1) CUBIC & QUARTIC POTENTIALS
# ==============================================================================

def audit_o2a_mixed_cubic():
    A1 = float(LOVASZ_A1_C7)
    Z1 = 1.0 + 2.0 * A1
    A2 = float(1 / (2 * mp.cos(3 * mp.pi / 7)))
    Z2 = 1.0 + 2.0 * A2

    # Exact asymptotic ratio DC / floor at M = theta(C_7)^n = (7/Z_1)^n:
    #   DC    = M^3 / 7^{2n}  = M * Z_1^{-2n}
    #   floor = M * Z_2^{-2n} * Z_1^{-n}
    #   DC / floor = (Z_2^2 / Z_1)^n = 14.3055^n !!
    dc_over_floor_base = (Z2 * Z2) / Z1

    # Also check exact 1D kernels mu_1, mu_2 on Z_7
    mu1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1]) / Z1
    mu2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z2
    fmu1 = np.fft.fft(mu1).real  # == phi_7
    fmu2 = np.fft.fft(mu2).real  # == psi_2

    def eval_set(name, pts, d, is_independent=True):
        M = len(pts)
        N = 7 ** d
        grid = np.zeros((7,) * d, dtype=np.float64)
        for p in pts:
            grid[p] = 1.0
        F = np.fft.fftn(grid)

        W1 = fmu1
        W2 = fmu2
        for _ in range(d - 1):
            W1 = np.multiply.outer(W1, fmu1)
            W2 = np.multiply.outer(W2, fmu2)

        u1 = np.fft.ifftn(F * W1).real  # mu_1^{\otimes d} * 1_I
        u2 = np.fft.ifftn(F * W2).real  # mu_2^{\otimes d} * 1_I

        C221 = float(np.sum((u2 ** 2) * u1))
        C2211 = float(np.sum((u2 ** 2) * (u1 ** 2)))
        # Exact xi_3 = 0 diagonal slice of C221: (M / 7^d) * sum_x u2(x)^2
        C221_diag = (M / float(N)) * float(np.sum(u2 ** 2))
        C221_offdiag_Astar = C221 - C221_diag
        # Centered cubic: sum_x (u2 - mean)^2 * (u1 - mean)
        mean_u = M / float(N)
        C221_cent = float(np.sum(((u2 - mean_u) ** 2) * (u1 - mean_u)))

        DC_221 = (M ** 3) / float(N * N)
        floor_221 = M * (Z2 ** (-2 * d)) * (Z1 ** (-d))
        if is_independent:
            assert C221 >= floor_221 - 1e-15

        return {
            "name": name,
            "d": d,
            "M": M,
            "C221": C221,
            "C221_diag_xi3_0": C221_diag,
            "C221_offdiag_Astar": C221_offdiag_Astar,
            "offdiag_frac_of_C221": round(C221_offdiag_Astar / C221, 6),
            "C221_over_DC": round(C221 / DC_221, 6),
            "C221_over_floor": round(C221 / floor_221, 4),
            "C221_over_floor_root": round((C221 / floor_221) ** (1.0 / d), 4),
            "C221_cent_over_DC": round(C221_cent / DC_221, 6),
            "C2211_over_DC": round(C2211 / ((M ** 4) / float(N ** 3)), 6),
        }

    c7_refs = build_c7_reference_witnesses()
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        I4_euler = [tuple(v) for v in json.load(f)["vertices"]]

    results = {}
    for name, (d, pts) in [
        ("C7_d2_10", (2, c7_refs["C7_d2_10"][1])),
        ("C7_d3_33", (3, c7_refs["C7_d3_33"][1])),
        ("euler_d4_108", (4, I4_euler)),
        ("C7_d5_lin343", (5, c7_refs["C7_d5_lin343"][1])),
    ]:
        results[name] = eval_set(name, pts, d, is_independent=True)

    # Compare against Bernoulli((theta/7)^d) at d = 2, 3, 4, 5 (averaged over 5 draws)
    rng = np.random.default_rng(2026)
    bern_results = {}
    for d in (2, 3, 4, 5):
        p = float(THETA_C7) / 7.0
        N = 7 ** d
        M_target = int(round(float(THETA_C7 ** d)))
        all_pts = list(product(range(7), repeat=d))
        ratios_dc = []
        ratios_fl = []
        off_fracs = []
        cent_ratios = []
        for _ in range(5):
            idx = rng.choice(N, size=M_target, replace=False)
            bpts = [all_pts[i] for i in idx.tolist()]
            r = eval_set(f"Bern_d{d}", bpts, d, is_independent=False)
            ratios_dc.append(r["C221_over_DC"])
            ratios_fl.append(r["C221_over_floor_root"])
            off_fracs.append(r["offdiag_frac_of_C221"])
            cent_ratios.append(r["C221_cent_over_DC"])
        bern_results[f"Bern_d{d}"] = {
            "d": d,
            "M": M_target,
            "mean_C221_over_DC": round(float(np.mean(ratios_dc)), 6),
            "mean_C221_over_floor_root": round(float(np.mean(ratios_fl)), 4),
            "mean_offdiag_frac": round(float(np.mean(off_fracs)), 6),
            "mean_C221_cent_over_DC": round(float(np.mean(cent_ratios)), 6),
        }

    # Exact closed-form Bernoulli expectation of C_{2,2,1} as d -> inf:
    # For independent Bern(p) at each vertex (p = theta/7 = 1/Z_1):
    #   E[u2(x)^2 u1(x)] = p^3 + p^2(1-p) * (sum_y mu2(y)^2 + 2 sum_y mu2(y) mu1(y)) + p(1-p)(1-2p) * sum_y mu2(y)^2 mu1(y)
    # Wait: compute exact 1D moments:
    s_mu2_sq = float(np.sum(mu2 ** 2))        # (1 + 2 A2^2) / Z2^2
    s_mu2_mu1 = float(np.sum(mu2 * mu1))      # (1 + 2 A2 A1) / (Z2 Z1)
    s_mu2sq_mu1 = float(np.sum((mu2 ** 2) * mu1))
    # For a tensor product kernel:
    #   sum_y mu2(y)^2 = s_mu2_sq^d -> compare with p = 1/Z_1 = 0.473952!
    #   Wait: s_mu2_sq = (1 + 2*2.24698^2)/5.49396^2 = 11.0978 / 30.1836 = 0.367677 < 0.473952 = p!
    #   s_mu2_mu1 = (1 + 2*2.24698*0.554958)/(5.49396*2.10992) = 3.49396 / 11.5918 = 0.301417 < 0.473952 = p!
    #   s_mu2sq_mu1 = (1 + 2*2.24698^2*0.554958)/(30.1836*2.10992) = 6.60388 / 63.6845 = 0.103697 << p^2 = 0.224631!
    # THEREFORE FOR BERNOULLI(theta/7) AS d -> infinity:
    #   E[C_{2,2,1}(Bern)] / DC = 1 + (s_mu2_sq / p)^d + 2*(s_mu2_mu1 / p)^d + (s_mu2sq_mu1 / p^2)^d
    #                           = 1 + 0.77577^d + 2*0.63596^d + 0.46163^d  -->  1.000000 EXPONENTIALLY!!
    # AND FOR CONTINUOUS LOVASZ PRIMAL P_1^{\otimes d} (hat(1_I)|_{A*} == 0):
    #   u1(x) == M/7^d CONSTANT => C_{2,2,1}(P_Lov) == C_{2,2,1_diag}
    #   = (M/7^d) * (M^2/7^d) * (sum_k psi2(k)^2 P1_lov(k))^d!
    #   Check sum_k psi2(k)^2 P1_lov(k) = 1 + 2 * a1 * psi2(3)^2 = 1 + 2 * 0.554958 * 0.554958^2 = 1.341830!
    #   So C_{2,2,1}(P_Lov) / DC = 1.341830^d >> 1.000000 (and 19.195^d >> floor)!!
    p_lov = float(THETA_C7) / 7.0
    lov_diag_base = 1.0 + 2.0 * A1 * (fmu2[3] ** 2)

    return {
        "asymptotic_proof": {
            "DC_over_floor_base": round(dc_over_floor_base, 6),
            "bern_ratios_to_p": {
                "mu2_sq_over_p": round(s_mu2_sq / p_lov, 6),
                "mu2_mu1_over_p": round(s_mu2_mu1 / p_lov, 6),
                "mu2sq_mu1_over_p2": round(s_mu2sq_mu1 / (p_lov * p_lov), 6),
            },
            "continuous_W21_3_C221_over_DC_base": round(lov_diag_base, 6),
            "continuous_W21_3_C221_over_floor_base": round(lov_diag_base * dc_over_floor_base, 6),
            "kill_mechanism": (
                "1) Whenever hat(1_I)|_{A*} = 0, mu_1*1_I = M/7^n is IDENTICALLY CONSTANT, so C_{2,2,1} "
                "collapses to pure 2-point diagonal with ZERO 3-body coupling (and offdiag_A* -> 0 as D_act -> 0!). "
                "2) Pointwise floor M*Z_2^{-2n}*Z_1^{-n} is beaten by DC term M^3/7^{2n} alone by 14.3055^n "
                "(and by continuous W21.3 primal by 19.1956^n!). "
                "3) Even Bernoulli(theta/7) satisfies C_{2,2,1}/DC -> 1 + 0.7758^d -> 1.0000 > floor by 14.3055^d!"
            ),
        },
        "C7_crystals": results,
        "Bernoulli_benchmarks": bern_results,
    }


# ==============================================================================
# 2. MINUTE-5 GATE O2-B: MULTI-CODE IRREDUCIBLE SWITCH & UNBALANCED CUTS (C_5^8)
# ==============================================================================

def min_cut_general_schmidt(pts, q: int, d: int, k_sizes):
    """Exact minimum normalized Schmidt entropy S_ent / ln(M) across ALL bipartitions |A| in k_sizes."""
    M = len(pts)
    pts_arr = np.asarray(pts, dtype=int)
    best_by_k = {}
    for k in k_sizes:
        powsL = np.array([q ** (k - 1 - i) for i in range(k)], dtype=int)
        powsR = np.array([q ** (d - k - 1 - i) for i in range(d - k)], dtype=int)
        cuts = []
        seen = set()
        for A in combinations(range(d), k):
            B = tuple(i for i in range(d) if i not in A)
            key = min(A, B) if k == d - k else A
            if key in seen:
                continue
            seen.add(key)
            lk = (pts_arr[:, A] @ powsL).tolist()
            rk = (pts_arr[:, B] @ powsR).tolist()
            uL = {v: i for i, v in enumerate(sorted(set(lk)))}
            uR = {v: i for i, v in enumerate(sorted(set(rk)))}
            mat = np.zeros((len(uL), len(uR)), dtype=np.float64)
            for a, b in zip(lk, rk):
                mat[uL[a], uR[b]] = 1.0
            sv = np.linalg.svd(mat, compute_uv=False)
            sv = sv[sv > 1e-10]
            lam = (sv ** 2) / float(M)
            s_ent = float(-np.sum(lam * np.log(lam)) / math.log(M))
            cuts.append((s_ent, len(sv), list(A)))
        cuts.sort(key=lambda x: (x[0], x[1]))
        best_by_k[f"{k}|{d-k}"] = {
            "n_cuts": len(cuts),
            "min_S_ent": round(cuts[0][0], 6),
            "min_rk": cuts[0][1],
            "min_A": cuts[0][2],
            "max_S_ent": round(cuts[-1][0], 6),
            "max_rk": cuts[-1][1],
        }
    return best_by_k


def fourier_entropy_c5(pts, d: int):
    M = len(pts)
    N = 5 ** d
    grid = np.zeros((5,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F = np.fft.fftn(grid)
    P = (np.abs(F) ** 2) / float(M * N)
    nz = P[P > 1e-18]
    H4 = float(-np.sum(nz * np.log(nz)) / math.log(N))
    # Also check D_act == 0
    w1 = np.array([1.0, float((SQRT5 - 1) / 2), 0.0, 0.0, float((SQRT5 - 1) / 2)])
    W = w1
    for _ in range(d - 1):
        W = np.multiply.outer(W, w1)
    W[(0,) * d] = 0.0
    D_act = float(np.sum(W * (np.abs(F) ** 2)) / float(M * M))
    return round(H4, 6), D_act


def audit_o2b_irred_switches():
    # Find 5 DISTINCT irreducible EF [6, 3]_5 codes with high min-cut!
    rng = np.random.default_rng(42)
    coeffs3 = np.asarray(list(product(range(5), repeat=3)), dtype=int)
    nz_coeffs = coeffs3[1:]

    irred_codes = []
    seen_sets = set()
    for _ in range(10000):
        P = rng.integers(0, 5, size=(3, 3))
        if det_mod_p(P, 5) == 0:
            continue
        G = np.hstack([np.eye(3, dtype=int), P])
        cws = (nz_coeffs @ G) % 5
        if np.all(np.any((cws == 2) | (cws == 3), axis=1)):
            pts = tuple(sorted(tuple(row) for row in ((coeffs3 @ G) % 5).tolist()))
            if pts not in seen_sets:
                # Check min_k == 2 across all 10 3|3 cuts (best possible in F_5^6? Check!)
                seen_sets.add(pts)
                irred_codes.append((G.copy(), list(pts)))
                if len(irred_codes) >= 12:
                    break
    assert len(irred_codes) >= 5

    # (a) MultiCode8 in C_5^{⊠ 8} (M = 625, 0 edges, D_act = 0):
    #     union_{t=0..4} {(t, 2t)} x (W_t + shift_t) using 5 DISTINCT irreducible [6,3]_5 codes!
    #     Check: if t != t', (t, 2t) vs (t', 2t') ALREADY separates them in C_5^2!
    #     If t == t', W_t + shift_t is edge-free in C_5^6!
    shifts = [(0, 0, 0, 0, 0, 0), (1, 2, 0, 3, 1, 4), (2, 0, 3, 1, 4, 2), (3, 4, 1, 2, 0, 1), (4, 1, 2, 0, 3, 3)]
    MultiCode8 = []
    for t in range(5):
        _, W = irred_codes[t]
        sh = shifts[t]
        for p in W:
            MultiCode8.append((t, (2 * t) % 5) + tuple((p[j] + sh[j]) % 5 for j in range(6)))
    assert len(MultiCode8) == 625 and verify_is_mod_q(MultiCode8, 5)
    H4_mc8, D_mc8 = fourier_entropy_c5(MultiCode8, 8)
    assert D_mc8 < 1e-25
    cuts_mc8 = min_cut_general_schmidt(MultiCode8, 5, 8, [2, 3, 4])

    # (b) Even stronger! Permute coordinates of W_t differently for EACH t in {0..4} so NO 3|5 or 4|4 cut
    #     aligns across the 5 fibers!
    perms6 = [
        (0, 1, 2, 3, 4, 5),
        (1, 2, 3, 4, 5, 0),
        (2, 4, 0, 5, 1, 3),
        (3, 0, 5, 2, 4, 1),
        (4, 5, 1, 0, 3, 2),
    ]
    MultiCode8_perm = []
    for t in range(5):
        _, W = irred_codes[t]
        pm = perms6[t]
        sh = shifts[t]
        for p in W:
            q_p = tuple((p[pm[j]] + sh[j]) % 5 for j in range(6))
            MultiCode8_perm.append((t, (2 * t) % 5) + q_p)
    assert len(MultiCode8_perm) == 625 and verify_is_mod_q(MultiCode8_perm, 5)
    H4_mc8p, D_mc8p = fourier_entropy_c5(MultiCode8_perm, 8)
    assert D_mc8p < 1e-25
    cuts_mc8p = min_cut_general_schmidt(MultiCode8_perm, 5, 8, [2, 3, 4])

    # (c) Asymmetric Pinwheel Switch(Irred_EF63, I_5) in C_5^{⊠ 8} (M = 625, 0 edges, D_act = 0):
    #     Find two Aut(C_5^6) conjugates of W0 = irred_codes[0] meeting W0 in disjoint 25-point cosets!
    W0_G, W0 = irred_codes[0]
    W0_set = set(W0)
    # Any code sharing a 2D subcode with W0 meets W0 in 25 points (a 2D subspace); shifting one by a vector in W0 \ sub
    # gives a DISJOINT 25-point coset! Let's search sign-flips / small column swaps of W0 for exact |W0 & W'| == 25!
    sz25_cands = []
    for flip_coord in range(6):
        W_flip = [tuple(((-p[j]) if j == flip_coord else p[j]) % 5 for j in range(6)) for p in W0]
        # Only need to check shifts v in W0 (at most 125 shifts!) to hit W0!
        for v in W0:
            T = [tuple((p[j] + v[j]) % 5 for j in range(6)) for p in W_flip]
            inter = W0_set & set(T)
            if len(inter) == 25:
                sz25_cands.append((flip_coord, v, T, inter))
                if len(sz25_cands) >= 20:
                    break
        if len(sz25_cands) >= 20:
            break
    pinwheel_irred_res = None
    for i in range(len(sz25_cands)):
        for j in range(i + 1, len(sz25_cands)):
            if len(sz25_cands[i][3] & sz25_cands[j][3]) == 0:
                W1, W2 = sz25_cands[i][2], sz25_cands[j][2]
                I5 = [(t, (2 * t) % 5) for t in range(5)]
                L1 = [(t, (3 * t) % 5) for t in range(5)]
                L2 = [((1 + t) % 5, (2 + 3 * t) % 5) for t in range(5)]
                SW8 = asymmetric_pinwheel_switch(W0, W1, W2, I5, L1, L2)
                assert len(SW8) == 625 and verify_is_mod_q(SW8, 5)
                H4_sw, D_sw = fourier_entropy_c5(SW8, 8)
                assert D_sw < 1e-25
                cuts_sw = min_cut_general_schmidt(SW8, 5, 8, [2, 3, 4])
                pinwheel_irred_res = {
                    "M": 625,
                    "D_act": D_sw,
                    "H_four": H4_sw,
                    "cuts": cuts_sw,
                    "H_four_plus_min_bal44": round(H4_sw + cuts_sw["4|4"]["min_S_ent"], 6),
                    "H_four_plus_min_unbal35": round(H4_sw + cuts_sw["3|5"]["min_S_ent"], 6),
                }
                break
        if pinwheel_irred_res is not None:
            break

    # (d) Reference baseline: euler_d4_108 (H_four + min_cut_S) and AsymS6 (unbalanced 2|4 + balanced 3|3)
    g1_suite = build_gate_g1_suite()
    H4_a6, _ = fourier_entropy_c5(g1_suite["AsymS6"][1], 6)
    cuts_a6 = min_cut_general_schmidt(g1_suite["AsymS6"][1], 5, 6, [2, 3])
    H4_s8, _ = fourier_entropy_c5(g1_suite["S_8"][1], 8)
    cuts_s8 = min_cut_general_schmidt(g1_suite["S_8"][1], 5, 8, [2, 3, 4])

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        I4_euler = [tuple(v) for v in json.load(f)["vertices"]]
    grid4 = np.zeros((7,) * 4, dtype=np.float64)
    for p in I4_euler:
        grid4[p] = 1.0
    F4 = np.fft.fftn(grid4)
    P4 = (np.abs(F4) ** 2) / (108.0 * (7 ** 4))
    nz4 = P4[P4 > 1e-18]
    H4_e4 = round(float(-np.sum(nz4 * np.log(nz4)) / math.log(7 ** 4)), 6)
    cuts_e4 = min_cut_general_schmidt(I4_euler, 7, 4, [2])

    return {
        "MultiCode8": {
            "M": 625, "D_act": D_mc8, "H_four": H4_mc8, "cuts": cuts_mc8,
            "H_four_plus_min_bal44": round(H4_mc8 + cuts_mc8["4|4"]["min_S_ent"], 6),
            "H_four_plus_min_unbal35": round(H4_mc8 + cuts_mc8["3|5"]["min_S_ent"], 6),
        },
        "MultiCode8_perm": {
            "M": 625, "D_act": D_mc8p, "H_four": H4_mc8p, "cuts": cuts_mc8p,
            "H_four_plus_min_bal44": round(H4_mc8p + cuts_mc8p["4|4"]["min_S_ent"], 6),
            "H_four_plus_min_unbal35": round(H4_mc8p + cuts_mc8p["3|5"]["min_S_ent"], 6),
        },
        "Pinwheel_IrredEF63_I5": pinwheel_irred_res,
        "AsymS6_ref": {
            "H_four": H4_a6, "cuts": cuts_a6,
            "H_four_plus_min_bal33": round(H4_a6 + cuts_a6["3|3"]["min_S_ent"], 6),
            "H_four_plus_min_unbal24": round(H4_a6 + cuts_a6["2|4"]["min_S_ent"], 6),
        },
        "S_8_ref": {
            "H_four": H4_s8, "cuts": cuts_s8,
            "H_four_plus_min_bal44": round(H4_s8 + cuts_s8["4|4"]["min_S_ent"], 6),
            "H_four_plus_min_unbal35": round(H4_s8 + cuts_s8["3|5"]["min_S_ent"], 6),
        },
        "euler_d4_108_ref": {
            "H_four": H4_e4, "cuts": cuts_e4,
            "H_four_plus_min_bal22": round(H4_e4 + cuts_e4["2|2"]["min_S_ent"], 6),
        },
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 2 — Minute-5 Killer Pre-Flight Audit (Blackboard #18) ===", flush=True)

    print("\n[Gate 1: O2-A] Mixed (mu_2, mu_1) Cubic Potential C_{2,2,1}(I)...", flush=True)
    res_o2a = audit_o2a_mixed_cubic()
    ap = res_o2a["asymptotic_proof"]
    print(f"  EXACT DC / floor base = (Z_2^2 / Z_1) = {ap['DC_over_floor_base']:.6f}^n >> 1!", flush=True)
    print(f"  Continuous W21.3 primal C221/DC = {ap['continuous_W21_3_C221_over_DC_base']:.6f}^n (C221/floor = {ap['continuous_W21_3_C221_over_floor_base']:.6f}^n)!", flush=True)
    print(f"  Bernoulli(theta/7) excess decays to 0 as {ap['bern_ratios_to_p']}", flush=True)
    for k, v in res_o2a["C7_crystals"].items():
        print(f"  [C_7]  {k:14s}: C221/DC={v['C221_over_DC']:.4f}, offdiag_A*={100*v['offdiag_frac_of_C221']:+6.2f}%, C221/floor_root={v['C221_over_floor_root']:.4f}, cent/DC={v['C221_cent_over_DC']:+.5f}", flush=True)
    for k, v in res_o2a["Bernoulli_benchmarks"].items():
        print(f"  [Bern] {k:14s}: C221/DC={v['mean_C221_over_DC']:.4f}, offdiag_A*={100*v['mean_offdiag_frac']:+6.2f}%, C221/floor_root={v['mean_C221_over_floor_root']:.4f}, cent/DC={v['mean_C221_cent_over_DC']:+.5f}", flush=True)

    print("\n[Gate 2: O2-B] Joint (H_four + min_cut_S) & Unbalanced Cuts on Multi-Code Irreducible C_5^8 Switches...", flush=True)
    res_o2b = audit_o2b_irred_switches()
    e4 = res_o2b["euler_d4_108_ref"]
    print(f"  [C_7 ref] euler_d4_108: H_four={e4['H_four']:.4f}, bal22={e4['cuts']['2|2']['min_S_ent']:.4f}, SUM={e4['H_four_plus_min_bal22']:.4f}", flush=True)
    for name in ("AsymS6_ref", "S_8_ref", "MultiCode8", "MultiCode8_perm", "Pinwheel_IrredEF63_I5"):
        r = res_o2b[name]
        if r is None:
            print(f"  [C_5 G1] {name:22s}: not found", flush=True)
            continue
        cuts_str = ", ".join(f"{k}:{v['min_S_ent']:.4f}(rk={v['min_rk']})" for k, v in r["cuts"].items())
        bal_key = [k for k in r if "min_bal" in k][0]
        unb_key = [k for k in r if "min_unbal" in k][0]
        print(f"  [C_5 G1] {name:22s}: H_four={r['H_four']:.4f}, {cuts_str} | H+bal={r[bal_key]:.4f}, H+unbal={r[unb_key]:.4f}", flush=True)

    out = {"gate_O2A": res_o2a, "gate_O2B": res_o2b, "elapsed_sec": round(time.time() - t0, 3)}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "audit_cycle2_blackboard_gates_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== Cycle 2 Blackboard Minute-5 Gate Audit complete in {out['elapsed_sec']:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
