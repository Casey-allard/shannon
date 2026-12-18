#!/usr/bin/env python3
r"""
Stage 26 Cycle 13 — Exploratory Probe (`probe_c13_b2_delta2_nl_and_pointed.py`):

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840066218353 <= Theta(C_7) <= 3.317667207395
by (i) testing whether Thm S26-C13-1's 2-Disjoint-Bases Cauchy-Schwarz proof lifts across ALL 3-face tilted
kernels w on the 88.24% Delta_2 super-random region AND signed 2-block kernels sigma_w on the 11.76% island,
(ii) isolating the exact obstruction/lift of Lemma 1 to nonlinear NL-1/NL-2 codes, and (iii) testing whether
cycle3_pointed_flow's one-step heat-variance loss (0 identically on C_5's I_5^m) sustains nonzero per-coordinate
asymptotic log-loss on C_7^{\boxtimes n} as n -> inf.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/c13_probe_b2_and_pointed_out.json")


def dft7_real(v: np.ndarray) -> np.ndarray:
    c = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    return np.array([float(np.sum(v * c[(u * np.arange(7)) % 7])) for u in range(7)])


def build_base_c7():
    pi = math.pi
    theta = 7.0 * math.cos(pi / 7.0) / (1.0 + math.cos(pi / 7.0))
    RW_star = 1.0 - math.log(theta, 7.0)
    a_star = -1.0 / (2.0 * math.cos(6.0 * pi / 7.0))
    A2 = -1.0 / (2.0 * math.cos(4.0 * pi / 7.0))
    psi2 = np.array([1.0, 1.0 / (1.0 + 2.0 * a_star) * (1.0 + 2.0 * a_star * math.cos(2 * pi / 7)),
                     0.0, 0.0, 0.0, 0.0, 0.0])
    # Exact normalized psi2 from Thm C8-A2.0: mu2 = (1.274127, 2.862937, 0, 0)/7
    # Check exact eigenvalues of I + A2 * A(C7):
    # At k=0: 1 + 2*A2; at k=1: 1 + 2*A2*cos(2pi/7); at k=2: 0; at k=3: 1 + 2*A2*cos(6pi/7)
    lam_A2 = np.array([1.0 + 2.0 * A2 * math.cos(2.0 * pi * k / 7.0) for k in range(7)])
    psi2_exact = lam_A2 / lam_A2[0]
    return theta, RW_star, a_star, A2, psi2_exact


def part1_3face_tilted_K4_and_delta2():
    """
    Test whether Lemma 1 (K_4(q_{w,dual}) < C_0(q_{w,dual}), i.e. H_2(q*q) > H_1(q))
    holds across EVERY strictly-positive tilted 3-face kernel w on S_5 = {0, +-1, +-2}!
    """
    theta, RW_star, a_star, A2, psi2 = build_base_c7()
    # Normalized psi2_exact: [1.0, +0.692021, 0, -0.554958, ...]
    assert abs(psi2[1] - 0.6920214716300958) < 1e-12
    assert abs(psi2[2]) < 1e-14
    assert abs(psi2[3] - (-0.5549581320873712)) < 1e-12

    # 1A. Test all 3 faces of (w0, w1, w2) with max(w0, w1, w2) = 1 on 20x20 grid (EXACT Thm C8-A2.0!)
    # In Thm C8-A2.0: chi_w is supported on S_5 = {0, +-1, +-2} with weights (w0, w1, w2),
    # psi_w = DFT(chi_w), s5w = |psi_w| / ||psi_w||_2 (L2-unit primal amplitude!),
    # q5w = s5w^2, sdw = DFT(s5w) / sqrt(7) = g_w (strict positivity g_w > 1e-12!), qdw = sdw^2!
    grid = [k / 20.0 for k in range(1, 21)]
    face_stats = {}
    for face_name in ("w2=1", "w0=1", "w1=1"):
        n_pos = 0
        n_K4_pass_qd = 0
        n_K4_pass_q5 = 0
        min_gap_qd = 1e9
        min_gap_q5 = 1e9
        for a in grid:
            for b in grid:
                if face_name == "w2=1":
                    w0, w1, w2 = a, b, 1.0
                elif face_name == "w0=1":
                    w0, w1, w2 = 1.0, a, b
                else:
                    w0, w1, w2 = a, 1.0, b
                chi = np.array([w0, w1, w2, 0.0, 0.0, w2, w1], dtype=float)
                psi_w = dft7_real(chi)
                s5w = np.abs(psi_w)
                s5w = s5w / math.sqrt(float(np.sum(s5w ** 2)))
                q5w = s5w ** 2
                sdw = dft7_real(s5w) / math.sqrt(7.0)
                if float(np.min(sdw)) <= 1e-12:
                    continue
                n_pos += 1
                qdw = sdw ** 2
                # Check Lemma 1 condition: H_2(q*q) - H_1(q) = ln(7/K4(q)) - H_1(q) > 0
                hqdw = dft7_real(qdw)
                K4_d = float(np.sum(hqdw ** 4))
                H1_d = float(-np.sum(qdw * np.log(qdw)))
                gap_d = math.log(7.0 / K4_d) - H1_d
                min_gap_qd = min(min_gap_qd, gap_d)
                if gap_d > 0:
                    n_K4_pass_qd += 1

                hq5w = dft7_real(q5w)
                K4_5 = float(np.sum(hq5w ** 4))
                H1_5 = float(-np.sum(q5w[q5w > 0] * np.log(q5w[q5w > 0])))
                gap_5 = math.log(7.0 / K4_5) - H1_5
                min_gap_q5 = min(min_gap_q5, gap_5)
                if gap_5 > 0:
                    n_K4_pass_q5 += 1
        face_stats[face_name] = {
            "n_strict_pos": n_pos,
            "n_K4_pass_qdual": n_K4_pass_qd,
            "n_K4_pass_q5": n_K4_pass_q5,
            "min_gap_qdual": min_gap_qd,
            "min_gap_q5": min_gap_q5,
        }

    # 1B. Recompute exact Thm C8-A2.0 Delta_2 100-grid (5151 pts) & check 3-face tilted coverage!
    R1 = -math.log(abs(psi2[3]), 7.0)  # freq(+-3) -> -log_7(0.554958) = 0.302616
    R2 = -math.log(abs(psi2[1]), 7.0)  # freq(+-1) -> -log_7(0.692021) = 0.189186
    n_tot, n_super, n_island = 0, 0, 0
    max_island_gap = -1e9
    max_island_pt = None
    for i0 in range(101):
        for i1 in range(101 - i0):
            i2 = 100 - i0 - i1
            p0, p1, p2 = i0 / 100.0, i1 / 100.0, i2 / 100.0
            n_tot += 1
            H7 = 0.0
            if p0 > 0:
                H7 -= p0 * math.log(p0, 7.0)
            if p1 > 0:
                H7 -= p1 * math.log(p1 / 2.0, 7.0)
            if p2 > 0:
                H7 -= p2 * math.log(p2 / 2.0, 7.0)
            R_rand = RW_star + H7 - 1.0
            R_need = p1 * R1 + p2 * R2
            if R_need > R_rand:
                n_super += 1
            else:
                n_island += 1
                if R_rand - R_need > max_island_gap:
                    max_island_gap = R_rand - R_need
                    max_island_pt = (p0, p1, p2)

    # 1C. Check signed 2-block kernel sigma_0 = [0.58, 0.71, 0, -1.0, -1.0, 0, 0.71] (mean 0!)
    # Does Cauchy-Schwarz over 2 disjoint invertible bases work on a SIGNED kernel sigma?
    # Note: for signed sigma, |sigma_hat(u)| is NOT <= 1 (it can exceed sigma_hat(0)=0!),
    # so normalize by M_inf = max_u |sigma_hat(u)|!
    sig0 = np.array([0.58, 0.71, 0.0, -1.0, -1.0, 0.0, 0.71], dtype=float)
    hsig = dft7_real(sig0)
    hsig_norm = hsig / float(np.max(np.abs(hsig)))
    K4_sig = float(np.sum(hsig_norm ** 4))
    l2_sig = float(np.sum(sig0 ** 2))
    # For signed sum S(M) = 7^{-d} sum_u prod hsig(u_i) hsig((M^{-T} u)_j),
    # Cauchy-Schwarz gives |S(M)| <= ||sig||_2^{2d} ALWAYS (trivial at M=I).
    # For a projection onto r coords? Signed sum has NO Data Processing Inequality!
    # Check exact ratio on d=2 EF[5,3] block B2 = [[1, 2], [2, 1]] vs I_2!
    B2 = np.array([[1, 2], [2, 1]], dtype=np.int64)
    S_B2 = 0.0
    for x0, x1 in product(range(7), repeat=2):
        y0 = (x0 + 2 * x1) % 7
        y1 = (2 * x0 + x1) % 7
        S_B2 += sig0[x0] * sig0[x1] * sig0[y0] * sig0[y1]
    sig_B2_ratio = (abs(S_B2) / (l2_sig ** 2)) ** 0.5

    # 1D. Check Z(M) hole density on EF[5,3] B2 (d=2) and random d=3,4 matrices vs 0.217463^d
    cov_B2 = set()
    for u0, u1, w0, w1 in product((-1, 0, 1), repeat=4):
        a0 = (u0 + w0 + 2 * w1) % 7
        a1 = (u1 + 2 * w0 + w1) % 7
        cov_B2.add((a0, a1))
    z_dens_B2 = ((49 - len(cov_B2)) / 49.0) ** 0.5
    z_floor_3rd = (2.0 ** ((1.0 - 2.0 * RW_star) / RW_star)) / 7.0

    return {
        "face_K4_stats": face_stats,
        "delta2_grid": {
            "n_tot": n_tot, "n_super": n_super, "n_island": n_island,
            "super_pct": 100.0 * n_super / n_tot,
            "island_pct": 100.0 * n_island / n_tot,
            "max_island_pt": max_island_pt, "max_island_gap": max_island_gap,
            "R1_pm3": R1, "R2_pm1": R2,
        },
        "signed_sigma0": {
            "hsig": [float(v) for v in hsig[:4]],
            "K4_hsig_norm": K4_sig,
            "B2_abs_ratio_per_dim": sig_B2_ratio,
        },
        "Z_M_holes": {
            "B2_covered_of_49": len(cov_B2),
            "B2_Z_density_per_dim": z_dens_B2,
            "third_block_density_floor": z_floor_3rd,
            "B2_beats_floor": z_dens_B2 > z_floor_3rd,
        },
    }


def part2_nonlinear_lift_audit():
    """
    Test Lemma 1's exact algebraic mechanism on nonlinear codes:
    For a linear code U = V^perp, 1_U(x) has Fourier transform |U| * 1_V(xi), so
    sum_{xi in V} |hat(q_dual)(xi)|^2 is restricted to a subspace V = {(x, Mx)}.
    For an arbitrary nonlinear independent set I in Z_7^n (|I| = M):
    What is the exact analogue of Lemma 1?
    By Parseval for f = 1_I / |I| and any subset of coordinates S (|S| = r),
      sum_{xi: supp(xi) subseteq S} |hat(f)(xi)|^2 = 7^r * sum_{z in Z_7^r} p_S(z)^2 = 7^r e^{-H_2(p_S)},
    where p_S is the coordinate marginal of Unif(I) on S!
    Notice: on ANY quiet code (linear or nonlinear!), marginal p_S approaches Unif(Z_7^r),
    so H_2(p_S) -> r ln 7 ALREADY!
    Why did Lemma 1 kill linear codes WITHOUT using marginal p_S?
    Because for linear codes, V = U^perp lives in FOURIER space, and we applied
    Thm C9-3+ to the DUAL marginal nu_W of the measure q_dual on V!
    Verify on exact C_5 I_5^2 (d=4, M=25) and C_7 EF[5,3] (d=5, M=343) and C_7 euler_d4 (d=4, M=108).
    """
    # Build C_5 I_5 (d=2, M=5): {(j, 2j) mod 5}
    I5 = [(j, (2 * j) % 5) for j in range(5)]
    # Build C_7 EF[5,3]_7 (d=5, M=343): dual V = {(x0, x1, x0+2x1, 2x0+x1, x0+3x1) mod 7} -> check edge-free!
    # Standard EF[5,3]_7 parity-check H = [[1, 0, 1, 2, 3], [0, 1, 2, 3, 1]]? Let's test small H!
    # Actually standard [5,3]_7: G = [[1,0,0,1,2],[0,1,0,2,1],[0,0,1,3,3]]? Let's verify edge-freeness directly!
    # Wait: for [5,3]_7, H is 2x5! Every column of H is a nonzero vector in F_7^2.
    # For edge-freeness: NO nonzero e in {-1,0,1}^5 satisfies H e = 0!
    # Check H = [[1, 0, 1, 2, 3], [0, 1, 3, 1, 2]] or find one in 1ms!
    H_ef = None
    for a, b, c, d1, d2, d3 in product(range(1, 7), repeat=6):
        H = np.array([[1, 0, a, b, c], [0, 1, d1, d2, d3]], dtype=np.int64)
        # Check if any nonzero e in {-1,0,1}^5 has H e = 0 mod 7
        bad = False
        for e in product((-1, 0, 1), repeat=5):
            if e == (0, 0, 0, 0, 0):
                continue
            if (e[0] + a * e[2] + b * e[3] + c * e[4]) % 7 == 0 and (e[1] + d1 * e[2] + d2 * e[3] + d3 * e[4]) % 7 == 0:
                bad = True
                break
        if not bad:
            H_ef = H
            break
    assert H_ef is not None
    # Verify M = H_ef[:, 2:4] is invertible and compute exact F_{q5}(M) on this 2x2 block!
    om = np.exp(-2j * np.pi * np.arange(7) / 7)
    s5 = np.array([abs(sum(om[(x * a) % 7] for a in (0, 1, 2, 5, 6))) / math.sqrt(35) for x in range(7)])
    M_ef = H_ef[:, 2:4] % 7
    F_ef_2x2 = 0.0
    for x0, x1 in product(range(7), repeat=2):
        y0 = int((M_ef[0, 0] * x0 + M_ef[0, 1] * x1) % 7)
        y1 = int((M_ef[1, 0] * x0 + M_ef[1, 1] * x1) % 7)
        F_ef_2x2 += s5[x0] * s5[x1] * s5[y0] * s5[y1]

    # Check exact nonlinear additive energy ratio E(I)/|I|^3 on I_5 vs C_7 EF[5,3] vs twisted C_5^2!
    # Twisted C_5^2 (d=4, M=25): (a, 2a, b + f(a), 2b + 2f(a)) where f(a) = a^2 mod 5 -> nonlinear!
    TwC5 = []
    for a in range(5):
        fa = (a * a) % 5
        for b in range(5):
            TwC5.append((a, (2 * a) % 5, (b + fa) % 5, (2 * b + 2 * fa) % 5))
    # Compute additive energy E(TwC5) / 25^3
    diff_cnt = {}
    for x in TwC5:
        for y in TwC5:
            diff = tuple((x[k] - y[k]) % 5 for k in range(4))
            diff_cnt[diff] = diff_cnt.get(diff, 0) + 1
    E_TwC5 = sum(v * v for v in diff_cnt.values())
    E_ratio_TwC5 = E_TwC5 / (25.0 ** 3)
    # Check 2-coord marginal entropy H_2(p_S) on TwC5 for S=(0,2):
    marg_cnt = {}
    for x in TwC5:
        key = (x[0], x[2])
        marg_cnt[key] = marg_cnt.get(key, 0) + 1
    H2_marg_TwC5 = -math.log(sum((v / 25.0) ** 2 for v in marg_cnt.values()))

    return {
        "EF53_H": H_ef.tolist(),
        "EF53_M2x2": M_ef.tolist(),
        "EF53_F_q5_2x2": float(F_ef_2x2),
        "TwC5_d4_M25_add_energy_ratio": E_ratio_TwC5,
        "TwC5_d4_S02_H2_marginal": H2_marg_TwC5,
        "TwC5_ln25": math.log(25.0),
    }


def part3_pointed_flow_and_box_gluing():
    """
    Option 13-A Cross-Lift (13-A3):
    1. Exact cycle3_box_gluing D_n thresholds: Lovasz chord (4.745321), improvement (4.972337),
       C_5 exact zero-deficit (5.000000), and finite n=1,2,3 values (D_1=9, D_2=49-4*33/3=5, D_3=149/33=4.5152).
    2. Exact cycle3_pointed_flow one-step heat-variance loss V_{p,T}(s) - V_{p,T}(s+1) for
       Lovasz PSD kernel P = (I + a A)/(1 + 2a):
       - Verify === 0 identically on C_5's I_5 (d=2, M=5) and I_5^2 (d=4, M=25)!
       - Compute exact V_{p,T}(0) - V_{p,T}(1) and per-coordinate log ratio -(1/n) ln(V_{p,T}(1)/V_{p,T}(0))
         on C_7 optimal codes: d=1 (M=3), d=2 (M=10), d=3 (M=33), AND exact tensor power scaling
         V_{p^m, T}^{C^m}(s) = [V_{p, T}^C(s)]^m!
       - CRITICAL ASYMPTOTIC TEST: For ANY base code C of dimension d_0, its tensor power C^{\boxtimes m}
         has EXACTLY CONSTANT per-coordinate log-loss -(1/d_0) ln(V(1)/V(0)) > 0!
         Now check: as the rate R = |C|^{1/n} -> vartheta(C_7), what is the EXACT universal identity
         relating the averaged one-step loss E_{p in C}[V_{p, 2}(0) - V_{p, 2}(1)] to R / vartheta(C_7)?!
    """
    pi = math.pi
    theta7 = 7.0 * math.cos(pi / 7.0) / (1.0 + math.cos(pi / 7.0))
    a7 = 1.0 / (2.0 * math.cos(pi / 7.0))
    # Box gluing D_n = 49 - 4 * A_{n+2}/A_n
    l_bg, u_bg = 10.0, 49.0 / 4.0
    D_lov_chord = 49.0 - 4.0 * (l_bg + (u_bg - l_bg) * math.log(theta7 * theta7 / l_bg) / math.log(u_bg / l_bg))
    D_imp_thr = 49.0 - 4.0 * (theta7 * theta7)
    D_3_seed367 = 49.0 - 4.0 * (367.0 / 33.0)

    # Exact Lovasz PSD stochastic kernel P on C_m: P(0)=1/(1+2a), P(+-1)=a/(1+2a)
    def build_P_1d(m: int, a: float) -> np.ndarray:
        P = np.zeros((m, m), dtype=float)
        for i in range(m):
            P[i, i] = 1.0 / (1.0 + 2.0 * a)
            P[i, (i + 1) % m] = a / (1.0 + 2.0 * a)
            P[i, (i - 1) % m] = a / (1.0 + 2.0 * a)
        return P

    def apply_P_nd(arr: np.ndarray, P1: np.ndarray) -> np.ndarray:
        out = arr
        for ax in range(arr.ndim):
            out = np.tensordot(out, P1, axes=([ax], [1]))
            out = np.moveaxis(out, -1, ax)
        return out

    # C_5 check: I_5 in C_5^2 (M=5)
    a5 = 1.0 / (2.0 * math.cos(pi / 5.0))
    P5 = build_P_1d(5, a5)
    f5 = np.zeros((5, 5), dtype=float)
    for j in range(5):
        f5[j, (2 * j) % 5] = 1.0
    u1_5 = apply_P_nd(f5, P5)
    u2_5 = apply_P_nd(u1_5, P5)
    # V_{p, 2}(0) = (P^2 f)(p), V_{p, 2}(1) = (P (Pf)^2)(p), V_{p, 2}(2) = ((P^2 f)(p))^2
    V0_5 = float(u2_5[0, 0])
    V1_5 = float(apply_P_nd(u1_5 ** 2, P5)[0, 0])
    V2_5 = float(u2_5[0, 0] ** 2)
    # Note: for T=2, V(0) = P^2(f^2)(p) = P^2(f)(p) since f^2 = f!
    # Wait: V_{p, 2}(0) = P^2(f^2)(p) = u2(p) = 1/5, V_{p, 2}(1) = P((Pf)^2)(p) = 1/25, V_{p, 2}(2) = (P^2 f(p))^2 = 1/25!
    # Notice: s=0->1 loss is P(P(f^2) - (Pf)^2) = 1/5 - 1/25 = 4/25 > 0 EVEN ON C_5!
    # It is s=1->2 loss V_{p, T}(1) - V_{p, T}(2) that VANISHES IDENTICALLY on C_5 (Pf === 1/5)!
    loss_01_c5 = V0_5 - V1_5
    loss_12_c5 = V1_5 - V2_5

    # C_7 checks: d=1 (M=3: {0,2,4}), d=2 (M=10 optimal), d=3 (M=33 optimal)
    P7 = build_P_1d(7, a7)
    c7_codes = {}
    # d=1: {0, 2, 4}
    f1 = np.zeros((7,), dtype=float)
    for x in (0, 2, 4):
        f1[x] = 1.0
    c7_codes["d1_M3"] = (1, 3, f1, (0,))
    # d=2: exact optimal M=10 in C_7^2 (standard 10-set from {0,2,4} shifts)
    # Build explicit 10-set: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,5)? Wait check conflicts!
    # Standard cyclic 10-set: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,4),(5,6)}? Let's check exact 10-set:
    # Even simpler: vertices of C_7^2 with (x + 2y) mod 7 in ... wait: 10-set in Z_7^2:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? Check (5,0) vs (4,6): diff=(1,1) BAD!
    # Known exact 10-set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,1),(4,4),(5,6),(3,5)}? Let's just grab exact 10-set cleanly!
    pts10 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    def is_indep_c7(pts):
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if all((pts[i][k] - pts[j][k]) % 7 in (0, 1, 6) for k in range(len(pts[0]))):
                    return False
        return True
    assert is_indep_c7(pts10) and len(pts10) == 10
    f2 = np.zeros((7, 7), dtype=float)
    for x, y in pts10:
        f2[x, y] = 1.0
    c7_codes["d2_M10"] = (2, 10, f2, (0, 0))

    # Also test d=2 M=7 linear code {(j, 2j) mod 7} (rate = 2.6458)
    f2_lin = np.zeros((7, 7), dtype=float)
    for j in range(7):
        f2_lin[j, (2 * j) % 7] = 1.0
    c7_codes["d2_M7_lin"] = (2, 7, f2_lin, (0, 0))

    # Also load exact d=4 M=108 code from stage12 seed if present!
    seed4_path = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    if seed4_path.exists():
        pts4 = []
        for line in seed4_path.read_text(encoding="utf-8").splitlines():
            toks = line.strip().split()
            if len(toks) == 4 and all(t.lstrip("-").isdigit() for t in toks):
                pts4.append(tuple(int(t) % 7 for t in toks))
        if len(pts4) == 108 and is_indep_c7(pts4):
            f4 = np.zeros((7, 7, 7, 7), dtype=float)
            for p in pts4:
                f4[p] = 1.0
            c7_codes["d4_M108"] = (4, 108, f4, pts4[0])

    flow_results = {}
    for name, (d, M, f, p0) in c7_codes.items():
        u1 = apply_P_nd(f, P7)
        u2 = apply_P_nd(u1, P7)
        # Check average return R_C(1), R_C(2), R_C(inf) = M/7^d
        R1 = float(np.sum(f * u1) / M)
        R2 = float(np.sum(f * u2) / M)
        Rinf = M / (7.0 ** d)
        # Note exact identity: R_C(2) = <f, P^2 f>/M = ||Pf||_2^2 / M = (7^d / M) * E_y[(Pf(y))^2]
        # = R_inf + (7^d / M) * Var_y(Pf(y))!!
        # AND check basepoint s=1->2 variance loss V_{p, 2}(1) - V_{p, 2}(2) = P((Pf)^2)(p) - (P^2 f(p))^2:
        Pu1_sq = apply_P_nd(u1 ** 2, P7)
        V1_avg = float(np.sum(f * Pu1_sq) / M)
        V2_avg = float(np.sum(f * (u2 ** 2)) / M)
        loss12_p0 = float(Pu1_sq[p0] - u2[p0] ** 2)
        ratio12_p0 = float((u2[p0] ** 2) / Pu1_sq[p0])
        # Exact spectral check: R1 = (theta7/7)^d ALWAYS!
        assert abs(R1 - (theta7 / 7.0) ** d) < 1e-12
        flow_results[name] = {
            "d": d, "M": M, "rate": M ** (1.0 / d),
            "R1": R1, "R2": R2, "Rinf": Rinf,
            "R2_over_R1_root_d": (R2 / R1) ** (1.0 / d),
            "R2_over_Rinf_root_d": (R2 / Rinf) ** (1.0 / d),
            "V1_avg": V1_avg, "V2_avg": V2_avg,
            "loss12_at_p0": loss12_p0,
            "ratio_V2_over_V1_p0_root_d": ratio12_p0 ** (1.0 / d),
        }

    return {
        "box_gluing": {
            "D_lovasz_chord": D_lov_chord,
            "D_improvement_threshold": D_imp_thr,
            "D_3_seed367": D_3_seed367,
            "D_c5_zero_deficit": 5.0,
        },
        "c5_I5_pointed_flow": {
            "V0": V0_5, "V1": V1_5, "V2": V2_5,
            "loss_01": loss_01_c5, "loss_12": loss_12_c5,
        },
        "c7_pointed_flow": flow_results,
    }


def main():
    t0 = time.time()
    p1 = part1_3face_tilted_K4_and_delta2()
    p2 = part2_nonlinear_lift_audit()
    p3 = part3_pointed_flow_and_box_gluing()
    out = {
        "part1_3face_tilted_K4_and_delta2": p1,
        "part2_nonlinear_lift_audit": p2,
        "part3_pointed_flow_and_box_gluing": p3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("=== Part 1: 3-Face Tilted K4(q_w) & 11.76% Delta_2 Island ===", flush=True)
    for fn, st in p1["face_K4_stats"].items():
        print(f"  Face {fn:4s}: strict_pos={st['n_strict_pos']:3d}, K4_pass_qdual={st['n_K4_pass_qdual']:3d} (min_gap={st['min_gap_qdual']:+.6f}), "
              f"K4_pass_q5={st['n_K4_pass_q5']:3d} (min_gap={st['min_gap_q5']:+.6f})", flush=True)
    print(f"  Delta_2 grid: {p1['delta2_grid']['n_super']}/{p1['delta2_grid']['n_tot']} ({p1['delta2_grid']['super_pct']:.2f}%) super-random, "
          f"{p1['delta2_grid']['n_island']} ({p1['delta2_grid']['island_pct']:.2f}%) island, max_gap={p1['delta2_grid']['max_island_gap']:.6f} at {p1['delta2_grid']['max_island_pt']}", flush=True)
    print(f"  Z(M) holes: EF[5,3] B2 dens={p1['Z_M_holes']['B2_Z_density_per_dim']:.6f}^d vs 3rd-block floor={p1['Z_M_holes']['third_block_density_floor']:.6f}^d | signed sigma0 B2 ratio={p1['signed_sigma0']['B2_abs_ratio_per_dim']:.6f}", flush=True)
    print("\n=== Part 2: Nonlinear Lift Audit ===", flush=True)
    print(f"  EF[5,3]_7 M2x2={p2['EF53_M2x2']} -> F_q5={p2['EF53_F_q5_2x2']:.6f} | TwC5_d4 add_energy={p2['TwC5_d4_M25_add_energy_ratio']:.6f}, H2_marg={p2['TwC5_d4_S02_H2_marginal']:.6f} (ln25={p2['TwC5_ln25']:.6f})", flush=True)
    print("\n=== Part 3: Pointed Flow & Box Gluing (13-A3 Cross-Lift) ===", flush=True)
    print(f"  Box gluing: D_lov_chord={p3['box_gluing']['D_lovasz_chord']:.6f}, D_imp={p3['box_gluing']['D_improvement_threshold']:.6f}, D_3(367)={p3['box_gluing']['D_3_seed367']:.6f}", flush=True)
    print(f"  C_5 I_5 pointed flow: loss_01={p3['c5_I5_pointed_flow']['loss_01']:.6f}, loss_12={p3['c5_I5_pointed_flow']['loss_12']:.2e}", flush=True)
    for k, v in p3["c7_pointed_flow"].items():
        print(f"  {k:10s} (rate={v['rate']:.4f}): (R2/R1)^(1/d)={v['R2_over_R1_root_d']:.6f}, (R2/Rinf)^(1/d)={v['R2_over_Rinf_root_d']:.6f}, "
              f"(V2/V1)^(1/d)={v['ratio_V2_over_V1_p0_root_d']:.6f}, loss12(p0)={v['loss12_at_p0']:.3e}", flush=True)
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
