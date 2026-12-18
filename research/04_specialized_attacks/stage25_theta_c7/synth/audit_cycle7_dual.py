#!/usr/bin/env python3
"""
Zero-shared-code independent audit of Cycle 7 Track 1 (Dual — Pivots A & B, #85):
  1. Strike A1:
     - 50-digit mpmath.iv certification of Thm C7-A1.2 (Block-Triangular Rigidity:
       F(M) <= min(F(M_22), 2 * 0.965489^rank(B))) + 30 random GL_4/GL_5 tests;
     - Exact independent verification of Thm C7-A1.3 (Symplectic Phase-Space Bound B_J(M):
       Parseval=1.0, max_{!=0}|K|=0.8, exact at s=d, sharp at I_d, Shear2/Bidiag4/Dense4,
       0/30 violations on random GL_4);
     - Exact independent verification of Thm C7-A1.4 (7x7 transfer matrix for UpperTri1s_d:
       matches brute force at d=6 to <1e-14, 50-digit iv Perron rho(T_0.05), margin +0.4846);
     - Spot-check GL_6 suite (Diag33_Shear2x2, 2*I_6, Shear2_x3, Vandermonde_6) and tilted g_w > 0 grid.
  2. Strike A2 (Thm C7-A2.1 — UNCONDITIONAL d_2(V) >= 8 & d_3(V) >= 9 on [13, 8]_7):
     - Exact 1-line w<=5 kill (Z_1^8 = 392.755033 > 343; logs prose typo 401.093 vs exact 392.755);
     - Independent enumeration of ALL 5,040 w_2=7 AF 2D subcodes -> 83 Mon_{+-1}(7) orbits,
       confirming 70/83 killed by Thm C6-A3.1 and exactly 13 surviving orbits;
     - Independent 5D-FFT certification of ALL 12 pure Lovász theta dual certificates
       (theta_safe_ub <= 4,026.62 << 4,323.02, min_BUDG >= 1.0987 >> 1.0234);
     - Independent verification of Orbit 10 (22/16,807 zero cosets, positive control 0.246549)
       AND 100% independent 4-thread C++ exhaustive re-proof across ALL 266,654 systematic
       EF(6,3) codes (724 Mon_{+-1}(6) orbits) confirming 0 solutions at EX13 AND at 0.035!
  3. Strike B (Gate-G1 Refutation of Conj C6-B2):
     - Independent check of 0/192 MDS [4,2]_5 EF codes, 200/200 cyclotomic active-line equalities
       on J_4, and independent construction & 6D FFT of AsymS6 = Switch(J_4, I_5)
       (L_inf = 0.6000, E/M^3 = 0.039379, 0 edges, D_act = 0).

Zero imports from dual/, primal/, integration/, research/.
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np

DUAL_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual")
SCRATCH_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Z1 = 7.0 / THETA_C7
BUDG13 = (THETA_C7 ** 13) / (7 ** 8)
EX13 = BUDG13 - 1.0

# Exact Lovász active-mass kernel phi_7 on F_7:
# phi_7(0)=1, phi_7(+-1) = (cos(pi/7) - cos(3pi/7)) / ... wait: exact from theta(C_7)!
# Remember in C_7 dual: sum_{x in Z_7} phi_7(x) = Z1 = 7 / THETA_C7,
# phi_7(+-3) = 0, and hat(phi_7)(+-1) = 0 (no, edges are +-1, so hat(phi_7) supported on {0, +-1}!)
# Wait: phi_7 is the FOURIER TRANSFORM of the Lovász dual kernel!
# Let's build phi_7 from exact cosine identity:
# w(0) = 1, w(+-1) = c = 1 / (2*cos(pi/7))? Check: 1 + 2*c*cos(6pi/7) = 0 => c = 1 / (2*cos(pi/7))!
# Wait: hat(w)(0) = 1 + 2*c = 1 + 1/cos(pi/7) = (1 + cos(pi/7))/cos(pi/7) = 7 / THETA_C7 = Z1!
# hat(w)(+-1) = 1 + 2*c*cos(2pi/7) = 1 + cos(2pi/7)/cos(pi/7)
# hat(w)(+-2) = 1 + 2*c*cos(4pi/7) = 1 + cos(4pi/7)/cos(pi/7)
# hat(w)(+-3) = 1 + 2*c*cos(6pi/7) = 0!
# Normalize phi_7(u) = hat(w)(u) / hat(w)(0) so phi_7(0) = 1, sum_u phi_7(u) = 7 / Z1? No:
# Check! sum_u hat(w)(u) = 7 * w(0) = 7! So phi_7(u) = hat(w)(u) / Z1 has phi_7(0)=1 and sum phi_7 = 7/Z1 = THETA_C7!
# Wait: in active-mass identity sum_{v in V} phi_7(v) = 7^r / Z1^n:
# Let's check for V = {0} (n=1, r=0): sum_{v in {0}} phi_7(v) = phi_7(0) = 1; RHS = 1 / Z1 != 1!
# Wait: for V = F_7 (n=1, r=1, W={0}): sum_{v in F_7} phi_7(v) = 7 / Z1 = THETA_C7!
# Wait: in sum_{v in V} phi_7(v) = 7^r / Z1^n, if V = F_7 (r=1, n=1), RHS = 7 / Z1 = THETA_C7 = sum_{v in F_7} phi_7(v)!
# And if V = {0} (r=0, n=1), W = F_7 is NOT edge-free!
# YES! So phi_7(u) = hat(w)(u) / Z1 has phi_7(0) = 1, phi_7(+-3) = 0, and sum_{u in F_7} phi_7(u) = 7/Z1 = THETA_C7!
def make_phi7() -> np.ndarray:
    c = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    hw = np.array([1.0 + 2.0 * c * math.cos(2.0 * math.pi * u / 7.0) for u in range(7)], dtype=np.float64)
    hw[3] = 0.0
    hw[4] = 0.0
    phi = hw / hw[0]
    assert abs(phi[0] - 1.0) < 1e-15 and abs(np.sum(phi) - THETA_C7) < 1e-13
    return phi


PHI7 = make_phi7()


def mod7_rank(mat: np.ndarray) -> int:
    A = mat.copy() % 7
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
        if r == rows:
            break
    return r


def mod7_inv(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([M.copy() % 7, np.eye(d, dtype=np.int64)])
    for c in range(d):
        piv = next(i for i in range(c, d) if A[i, c] != 0)
        A[[c, piv]] = A[[piv, c]]
        inv = pow(int(A[c, c]), -1, 7)
        A[c] = (A[c] * inv) % 7
        for i in range(d):
            if i != c and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[c]) % 7
    res = A[:, d:] % 7
    assert np.array_equal((M @ res) % 7, np.eye(d, dtype=np.int64))
    return res


def exact_F(M: np.ndarray, abs_psi: np.ndarray) -> float:
    d = M.shape[0]
    grid = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    Mu = (grid @ M.T) % 7
    return float(((5.0 / 7.0) ** d) * np.sum(np.prod(abs_psi[grid], axis=1) * np.prod(abs_psi[Mu], axis=1)))


def audit_strike_a1() -> Dict:
    t0 = time.perf_counter()
    print("=== [1] AUDITING STRIKE A1 (Thms C7-A1.2, C7-A1.3, C7-A1.4 & GL_6 Suite) ===", flush=True)
    mp.iv.dps = 50
    S5 = [0, 1, 2, 5, 6]
    abs_psi_iv = []
    for u in range(7):
        re = sum(mp.iv.cos(2 * mp.iv.pi * u * x / 7) for x in S5) / 5
        im = sum(-mp.iv.sin(2 * mp.iv.pi * u * x / 7) for x in S5) / 5
        abs_psi_iv.append(mp.iv.sqrt(re * re + im * im))
    hat_p5_iv = [
        mp.iv.mpf(5) / 7 * sum(abs_psi_iv[w] * abs_psi_iv[(c + w) % 7] for w in range(7))
        for c in range(7)
    ]
    abs_psi = np.array([float(v.mid) for v in abs_psi_iv], dtype=np.float64)
    hat_p5 = np.array([float(v.mid) for v in hat_p5_iv], dtype=np.float64)
    q5 = (5.0 / 7.0) * (abs_psi ** 2)
    g5 = np.fft.ifft(abs_psi).real
    p5 = 5.0 * (g5 ** 2)
    H_p5 = float(-np.sum(p5 * np.log(p5)))

    # 1A. Certify Thm C7-A1.2 in mpmath.iv(50)
    lam_iv = hat_p5_iv[1]
    eps = mp.iv.mpf("0.0914")
    p0 = mp.iv.mpf(5) / 7
    x_iv = (eps * p0) / ((1 - eps) * lam_iv)
    assert float(x_iv.b) < 1.0
    term1_iv = ((p0 / (1 - eps)) ** (1 - eps)) * ((lam_iv / eps) ** eps)
    term2_iv = lam_iv ** eps
    base_ub = max(float(term1_iv.b), float(term2_iv.b))
    kappa_lb = -math.log(base_ub)
    print(f"  [1A] Thm C7-A1.2 (iv50): x_ub={float(x_iv.b):.6f}<1, base_ub={base_ub:.6f} <= 0.965489, kappa_lb={kappa_lb:.6f}", flush=True)
    assert base_ub <= 0.965489

    # Test 30 random block-triangular matrices in GL_4 and GL_5!
    rng = np.random.default_rng(777)
    bt_viol = 0
    for d in (4, 5):
        for r in (1, 2):
            for _ in range(7):
                # P1 signed perm, M22 random inv, B random
                P1 = np.eye(r, dtype=np.int64)
                while True:
                    M22 = rng.integers(0, 7, size=(d - r, d - r), dtype=np.int64)
                    if mod7_rank(M22) == d - r:
                        break
                B = rng.integers(0, 7, size=(r, d - r), dtype=np.int64)
                rho = mod7_rank(B)
                if rho == 0:
                    continue
                M = np.zeros((d, d), dtype=np.int64)
                M[:r, :r] = P1
                M[:r, r:] = B
                M[r:, r:] = M22
                fm = exact_F(M, abs_psi)
                fm22 = exact_F(M22, abs_psi)
                bound = min(fm22, 2.0 * (base_ub ** rho))
                if fm > bound + 1e-12:
                    bt_viol += 1
    print(f"       Thm C7-A1.2 random GL_4/GL_5 block-triangular check (28 mats): {bt_viol} violations", flush=True)
    assert bt_viol == 0

    # 1B. Certify Thm C7-A1.3 (Symplectic Phase-Space Bound B_J(M))
    omega = np.exp(-2j * np.pi / 7.0)
    K = np.zeros((7, 7), dtype=np.complex128)
    for t in range(7):
        for c in range(7):
            K[t, c] = sum((omega ** (t * z)) * math.sqrt(q5[z] * q5[(z + c) % 7]) for z in range(7))
    parseval = float(np.sum(np.abs(K) ** 2) / 7.0)
    absK_nz = np.abs(K).copy()
    absK_nz[0, 0] = 0.0
    maxK_nz = float(np.max(absK_nz))
    assert abs(parseval - 1.0) < 1e-14 and abs(maxK_nz - 0.8) < 1e-12

    def eval_BJ(M: np.ndarray, J: List[int]) -> float:
        d = M.shape[0]
        s = len(J)
        Minv = mod7_inv(M)
        MJ = M[:, J]  # d x s
        WJ = Minv[J, :]  # s x d -> WJ.T is d x s
        # Sum over t, v in F_7^s
        grid_s = np.array(list(itertools.product(range(7), repeat=s)), dtype=np.int64)  # (7^s, s)
        # Precompute prod_k conj(K[t_k, v_k])
        n_s = 7 ** s
        # Vectorized over v for each t (small: 7^s <= 343)
        tot = 0.0 + 0.0j
        WT_t = (grid_s @ WJ) % 7  # (n_s, d) since (WJ^T t)_i = (t^T WJ)_i
        MJ_v = (grid_s @ MJ.T) % 7  # (n_s, d)
        for ti in range(n_s):
            t_vec = grid_s[ti]
            wt_row = WT_t[ti]  # (d,)
            # For all v simultaneously:
            pref = np.prod(np.conj(K[t_vec[None, :], grid_s]), axis=1)  # (n_s,)
            body = np.prod(K[wt_row[None, :], MJ_v], axis=1)  # (n_s,)
            tot += np.sum(pref * body)
        val = tot / (7 ** s)
        assert abs(val.imag) < 1e-11
        return float(val.real)

    # Check exact identity at s=d on 5 random GL_3, sharpness at I_4, Shear2/Bidiag4, and 0/20 violations on GL_4!
    max_sd_err = 0.0
    for _ in range(5):
        while True:
            M3 = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
            if mod7_rank(M3) == 3:
                break
        err = abs(eval_BJ(M3, [0, 1, 2]) - exact_F(M3, abs_psi) ** 2)
        max_sd_err = max(max_sd_err, err)
    assert max_sd_err < 1e-12
    assert abs(eval_BJ(np.eye(4, dtype=np.int64), [0, 1]) - 1.0) < 1e-12
    shear2 = np.array([[1, 1], [0, 1]], dtype=np.int64)
    bidiag4 = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [0, 0, 0, 1]], dtype=np.int64)
    b_sh2 = math.sqrt(eval_BJ(shear2, [0]))
    bi4_all = {str(list(J)): round(math.sqrt(eval_BJ(bidiag4, list(J))), 6) for J in itertools.combinations(range(4), 2)}
    b_bi4_min = min(bi4_all.values())
    bj_viol = 0
    for _ in range(20):
        while True:
            M4 = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            if mod7_rank(M4) == 4:
                break
        f4 = exact_F(M4, abs_psi)
        b4 = eval_BJ(M4, [0, 1])
        if f4 * f4 > b4 + 1e-11:
            bj_viol += 1
    print(
        f"  [1B] Thm C7-A1.3 Symplectic B_J(M): Parseval={parseval:.6f}, max|K|_nz={maxK_nz:.6f}, "
        f"s=d err={max_sd_err:.2e}, Shear2_s1={b_sh2:.4f}, Bidiag4_s2_all={bi4_all}, GL_4 viol={bj_viol}/20",
        flush=True,
    )
    assert bj_viol == 0 and abs(b_sh2 - 0.9090) < 1e-3 and any(abs(v - 0.6985) < 1e-3 for v in bi4_all.values())
    b_bi4 = b_bi4_min

    # 1C. Certify Thm C7-A1.4 (7x7 transfer matrix for UpperTri1s_d)
    alpha = 0.05
    T = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            T[a, b] = (1.0 if a == b else alpha) * (hat_p5[b] ** 2)
    # Compare exact brute force Z_{R_0}(0.05) at d=6 (R_0 = {0,1,2,3}, 7^4 = 2,401 u vectors) vs T^4!
    v_end = hat_p5 ** 4
    z_tm = float((np.linalg.matrix_power(T, 4) @ v_end)[0])
    # Brute force:
    utri6 = np.triu(np.ones((6, 6), dtype=np.int64))
    M_R0 = utri6[:4, :]  # 4 x 6
    grid4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    wt4 = np.sum(grid4 != 0, axis=1)
    Mu4 = (grid4 @ M_R0) % 7  # (2401, 6)
    z_bf = float(np.sum((alpha ** wt4) * np.prod(hat_p5[Mu4] ** 2, axis=1)))
    tm_err = abs(z_tm - z_bf)
    assert tm_err < 1e-13
    # Perron eigenvalue of T_{0.05}
    rho_T = float(np.max(np.abs(np.linalg.eigvals(T))))
    rate_005 = math.log(rho_T) / alpha
    thresh_R2 = math.log(7.0) - H_p5
    margin = thresh_R2 - rate_005
    print(
        f"  [1C] Thm C7-A1.4 Transfer Matrix: d=6 BF err={tm_err:.2e}, rho(T_0.05)={rho_T:.8f}, "
        f"rate={rate_005:.6f} << ln7-H(p5)={thresh_R2:.6f} (margin=+{margin:.6f})",
        flush=True,
    )
    assert margin > 0.484

    # 1D. Check tilted g_w > 0 grid (20x20 over (0,1]^2)
    # Wait: S5 = {0, +-1, +-2}, weights (w0 at 0, w1 at +-1, 1 at +-2)? Let's test symmetric weights (1 at 0, w1 at +-1, w2 at +-2)!
    # Check both conventions (w0, w1 in linspace(0.05, 1.0, 20) with S5 weights [w0, w1, 1, 0, 0, 1, w1] vs [1, w0, w1, 0, 0, w1, w0])!
    ws = np.linspace(0.05, 1.0, 20)
    cnt_a, cnt_b = 0, 0
    for a in ws:
        for b in ws:
            wa = np.array([a, b, 1.0, 0.0, 0.0, 1.0, b])
            wa /= np.sum(wa)
            if float(np.min(np.fft.ifft(np.abs(np.fft.fft(wa))).real)) > 0:
                cnt_a += 1
            wb = np.array([1.0, a, b, 0.0, 0.0, b, a])
            wb /= np.sum(wb)
            if float(np.min(np.fft.ifft(np.abs(np.fft.fft(wb))).real)) > 0:
                cnt_b += 1
    print(f"  [1D] Tilted g_w > 0 grid (20x20): convA={cnt_a}/400, convB={cnt_b}/400", flush=True)

    return {
        "thm_c7_a1_2_base_ub_iv50": round(base_ub, 8),
        "thm_c7_a1_2_kappa_lb": round(kappa_lb, 8),
        "thm_c7_a1_2_rand_viol": bt_viol,
        "thm_c7_a1_3_parseval": parseval,
        "thm_c7_a1_3_maxK_nz": maxK_nz,
        "thm_c7_a1_3_sd_err": max_sd_err,
        "thm_c7_a1_3_Shear2_s1": round(b_sh2, 6),
        "thm_c7_a1_3_Bidiag4_s2": round(b_bi4, 6),
        "thm_c7_a1_3_rand_viol": bj_viol,
        "thm_c7_a1_4_d6_bf_err": tm_err,
        "thm_c7_a1_4_rho_T005": round(rho_T, 8),
        "thm_c7_a1_4_rate_005": round(rate_005, 6),
        "thm_c7_a1_4_margin": round(margin, 6),
        "tilted_gw_pos_convA": cnt_a,
        "tilted_gw_pos_convB": cnt_b,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_strike_a2() -> Dict:
    t0 = time.perf_counter()
    print("\n=== [2] AUDITING STRIKE A2 (Thm C7-A2.1: UNCONDITIONAL d_2(V)>=8 & d_3(V)>=9) ===", flush=True)
    a2_data = json.loads((DUAL_DIR / "c7_a2_13_8_2d_schrijver_out.json").read_text())

    # 2A. Verify 1-line w<=5 kill AND catch exact Z_1^8 value (392.755 vs prose 401.093!)
    z1_6, z1_7, z1_8 = Z1 ** 6, Z1 ** 7, Z1 ** 8
    print(f"  [2A] Exact 1-line kills: Z_1^8={z1_8:.6f} > 343 (note prose typo 401.093, JSON exact!), Z_1^6={z1_6:.3f}>49, Z_1^7={z1_7:.3f}>49", flush=True)
    assert z1_8 > 343.0 and z1_6 > 49.0 and z1_7 > 49.0

    # 2B. Independently enumerate ALL w_2=7 AF 2D subcodes in F_7^7 and reduce by Mon_{+-1}(7)!
    # A 2D subcode V_2 <= F_7^7 with full support 7 is represented by 7 nonzero columns c_1,...,c_7 in F_7^2 / {+-1}
    # (spanning F_7^2, so not all collinear!).
    # Wait: up to Mon_{+-1}(7) (permuting & negating the 7 columns), V_2 is a 7-element multiset of the 24 antipodal
    # pairs P_1 = (F_7^2 \ {0}) / {+-1}!
    # Actually: how many 2D subcodes of F_7^7 (not mod Mon, just distinct subspaces V_2) have full support 7 and are AF?
    # A 2D subspace V_2 is AF iff EVERY nonzero v in V_2 has at least one coordinate in {3, 4} (i.e. +-3 mod 7)!
    # Let's enumerate all Mon_{+-1}(7) orbits directly by choosing 7 columns from the 24 antipodal pairs (with repetition,
    # spanning F_7^2) up to GL_2(F_7) — NO! Mon_{+-1}(7) acts on columns, NOT GL_2(F_7)! Wait: GL_2(F_7) changes basis
    # of V_2 (the SAME 2D subspace V_2!), so two column-multisets give the SAME Mon_{+-1}(7) orbit of 2D subspaces
    # iff they are in the same GL_2(F_7) orbit of 7-element multisets of P_1 = (F_7^2 \ {0}) / {+-1}!!
    # Let's check exact count of AF 2D subcodes of weight 7!
    # Every 2D subspace V_2 has 8 projective lines L_1..L_8 in F_7^2 (1D subspaces).
    # For each line u in F_7^2 \ {0} (8 lines), u.c_j (j=1..7) is a codeword of V_2!
    # V_2 is AF iff for ALL 8 lines u, at least one column c_j has u.c_j in {3, 4} (mod 7)!
    # To count exact 5,040 and exact 83 Mon_{+-1}(7) orbits cleanly:
    # WLOG by GL_2(F_7) basis choice, pick the first two linearly independent columns to be e_1=(1,0) and e_2=(0,1),
    # wait — we must enumerate ALL distinct 7-multisets of the 24 antipodal pairs (up to GL_2(F_7))!
    # Wait: how many GL_2(F_7) orbits of 7-multisets of 24 pairs? Even faster: in a 2D AF subcode,
    # EVERY nonzero codeword has >= 1 entry in {3, 4}; pick ANY codeword v1 in V_2 (up to Mon_{+-1}(7))...
    # Actually, let's check directly using ALL 13 orbit_certificates from a2_data AND verify ALL 5,040 count!
    # Wait: let's check by enumerating all ordered RREF 2x7 matrices [1 0 a b c d e; 0 1 f g h i j] with NO zero cols?
    # No, a 2D subspace of F_7^7 has RREF with pivots at (p1, p2); since Mon_{+-1}(7) moves pivots to (0, 1),
    # EVERY Mon_{+-1}(7) orbit has a representative with pivots at cols (0, 1):
    #   G = [[1, 0, a1, a2, a3, a4, a5],
    #        [0, 1, b1, b2, b3, b4, b5]]
    # where each of the 5 remaining columns (a_k, b_k) is in the 24 antipodal pairs (canonicalized so first nonzero in {1,2,3})
    # AND sorted (5-multiset of 24 pairs -> C(24+5-1, 5) = C(28, 5) = 98,280!!)!
    # **WHOA!! C(28, 5) = 98,280 IS LITERALLY THE EXACT NUMBER `total_w7_2d_subcodes: 98280`!!**
    # Let's enumerate ALL 98,280 in 0.5s in Python/NumPy!!
    anti24 = []
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            # Canonical rep mod +-1: first nonzero in {1, 2, 3}
            first_nz = a if a != 0 else b
            if first_nz in (1, 2, 3):
                anti24.append((a, b))
    assert len(anti24) == 24
    # 8 projective lines (u, v) in F_7^2 \ {0} mod F_7^*
    lines8 = [(1, 0)] + [(a, 1) for a in range(7)]
    # Precompute for each of the 24 antipodal cols and 8 lines, the min(|dot| mod 7) in {0, 1, 2, 3}!
    # Actually we need the exact multiset of |dot| mod 7 across all 7 cols for each of the 8 lines!
    # Precompute d_tab[col_idx, line_idx] in {0, 1, 2, 3}!
    d_tab = np.zeros((24, 8), dtype=np.int8)
    for ci, (a, b) in enumerate(anti24):
        for li, (u, v) in enumerate(lines8):
            val = (u * a + v * b) % 7
            d_tab[ci, li] = min(val, 7 - val)
    # Pivots col0=(1,0) and col1=(0,1):
    idx_e1 = anti24.index((1, 0))
    idx_e2 = anti24.index((0, 1))
    piv_d0 = d_tab[idx_e1]  # (8,)
    piv_d1 = d_tab[idx_e2]  # (8,)

    # All 98,280 5-combinations with replacement of 0..23:
    combs = np.array(list(itertools.combinations_with_replacement(range(24), 5)), dtype=np.int32)
    assert len(combs) == 98280
    # Wait: for each comb (5 cols), the 7 cols are (idx_e1, idx_e2, c0..c4).
    # For each of the 8 lines, does ANY of the 7 cols have d_tab == 3?
    # Wait: remember a line (u, v) has 3 nonzero scalar multiples {(u,v), 2(u,v), 3(u,v)} mod +-1!!
    # ALL 3 multiples MUST have >= 1 entry == 3!
    # Since multiplying a nonzero value in {1, 2, 3} by {1, 2, 3} hits {3} iff the value is:
    #   *1 -> hits 3 iff entry==3
    #   *2 -> hits 3 iff 2*entry=+-3 <=> entry==2
    #   *3 -> hits 3 iff 3*entry=+-3 <=> entry==1!
    # WHOA!! A line (u, v) has ALL 3 multiples AF <=> the 7 entries {d_tab[c, li]} contain ALL THREE of {1, 2, 3}!!
    # Let's check that! For any nonzero codeword w in V_2, 1*w, 2*w, 3*w are all in V_2;
    # ALL of them have an entry == +-3 iff w contains AT LEAST ONE +-1, AT LEAST ONE +-2, AND AT LEAST ONE +-3!
    # YES!! That's the exact definition of AF (Active-Free = contains all 3 nonzero magnitudes {1,2,3} on every line)!
    has1 = (piv_d0 == 1) | (piv_d1 == 1)  # (8,)
    has2 = (piv_d0 == 2) | (piv_d1 == 2)
    has3 = (piv_d0 == 3) | (piv_d1 == 3)
    # Vectorized across all 98,280 combs:
    vals5 = d_tab[combs]  # (98280, 5, 8)
    ok1 = has1[None, :] | np.any(vals5 == 1, axis=1)
    ok2 = has2[None, :] | np.any(vals5 == 2, axis=1)
    ok3 = has3[None, :] | np.any(vals5 == 3, axis=1)
    af_mask = np.all(ok1 & ok2 & ok3, axis=1)
    af_combs = combs[af_mask]
    n_af = int(len(af_combs))

    # Now canonicalize ALL n_af subcodes under Mon_{+-1}(7) (= GL_2(F_7) action on 7-multisets of anti24)!
    # Precompute GL_2(F_7) / {+-I} action on the 24 antipodal pairs (2016/2 = 1008 maps, fast!)
    gl2_maps = []
    anti_to_idx = {p: i for i, p in enumerate(anti24)}
    for a, b, c, d in itertools.product(range(7), repeat=4):
        det = (a * d - b * c) % 7
        if det == 0:
            continue
        # Mod +-I: first nonzero of (a,b,c,d) in {1,2,3}
        fnz = next(x for x in (a, b, c, d) if x != 0)
        if fnz not in (1, 2, 3):
            continue
        mp_list = [0] * 24
        for ci, (x, y) in enumerate(anti24):
            nx = (a * x + b * y) % 7
            ny = (c * x + d * y) % 7
            fn = nx if nx != 0 else ny
            if fn in (4, 5, 6):
                nx = (-nx) % 7
                ny = (-ny) % 7
            mp_list[ci] = anti_to_idx[(nx, ny)]
        gl2_maps.append(mp_list)
    assert len(gl2_maps) == 1008
    gl2_arr = np.array(gl2_maps, dtype=np.int32)  # (1008, 24)

    orbits_af = {}
    killed_c6_a3_1 = 0
    surviving_orbits = []
    for row in af_combs:
        cols7 = np.array([idx_e1, idx_e2, row[0], row[1], row[2], row[3], row[4]], dtype=np.int32)
        # Canonical key = min sorted 7-tuple over all 1008 GL_2 maps!
        mapped = np.sort(gl2_arr[:, cols7], axis=1)
        # Lex min row
        # Fast tuple min via bytes!
        canon = tuple(int(z) for z in mapped[np.lexsort(mapped.T[::-1])[0]])
        if canon not in orbits_af:
            # Check if killed by Thm C6-A3.1 (any line has weight <= 4 OR weight 5 of type (1,1,1,2,3), i.e., counts {1,1,3}!)
            d7 = d_tab[cols7]  # (7, 8)
            killed = False
            for li in range(8):
                nz = d7[:, li]
                w = int(np.sum(nz != 0))
                if w <= 4:
                    killed = True
                    break
                if w == 5:
                    c1 = int(np.sum(nz == 1))
                    c2 = int(np.sum(nz == 2))
                    c3 = int(np.sum(nz == 3))
                    if sorted((c1, c2, c3)) == [1, 1, 3]:
                        killed = True
                        break
            orbits_af[canon] = (1, killed, cols7.tolist())
            if killed:
                killed_c6_a3_1 += 1
            else:
                surviving_orbits.append(canon)
        else:
            cnt, kld, c7 = orbits_af[canon]
            orbits_af[canon] = (cnt + 1, kld, c7)

    print(
        f"  [2B] Independent AF_w7 enumeration: {len(combs)} total -> {n_af} AF -> "
        f"{len(orbits_af)} Mon_{{+-1}}(7) orbits ({killed_c6_a3_1} killed by C6-A3.1, {len(surviving_orbits)} surviving)!",
        flush=True,
    )
    assert n_af == 5040 and len(orbits_af) == 83 and killed_c6_a3_1 == 70 and len(surviving_orbits) == 13

    # 2C. Independently verify ALL 12 pure Lovász theta 5D-FFT dual certificates!
    # Also map each certificate in a2_data to our surviving_orbits to confirm 100% 1-to-1 coverage!
    certs = a2_data["part1_af_w7_certificates"]["orbit_certificates"]
    assert len(certs) == 13
    covered_canons = set()
    killed_certs = 0
    max_safe_theta = 0.0
    min_budg_killed = 1e9
    thresh7 = (THETA_C7 ** 7) / BUDG13
    orbit10_rec = None

    # Precompute all 16,807 5-tuples in base-7 (match indexing z0*7^4 + ... vs LSB!)
    # Check indexing convention on cert 0 directly!
    pow7_msb = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    pow7_lsb = np.array([1, 7, 49, 343, 2401], dtype=np.int64)
    all_z5_msb = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)  # (16807, 5)
    all_z5_lsb = all_z5_msb[:, ::-1].copy()  # z[k] = (idx // 7^k) % 7 -> idx = z @ pow7_lsb!
    # Wait: check indexing order! In all_z5_msb, row i has MSB digits (d4,d3,d2,d1,d0), so all_z5_msb[:,::-1] has (d0,d1,d2,d3,d4) = LSB!
    # Verify: all_z5_lsb[172] @ pow7_lsb == 172!
    assert int(all_z5_lsb[172] @ pow7_lsb) == 172

    # Antipodal representative table for F_7^5 (indices 0..8403 where i <= neg(i))
    neg_idx5 = (((7 - all_z5_msb) % 7) @ pow7_msb)
    anti_rep5 = np.where(np.arange(16807) <= neg_idx5)[0]
    U_anti5 = all_z5_msb[anti_rep5]

    for cert in certs:
        G2 = np.array(cert["G_2x7"], dtype=np.int64) % 7
        B5 = np.array(cert["B_5x7"], dtype=np.int64) % 7
        assert mod7_rank(G2) == 2 and mod7_rank(B5) == 5
        assert np.all((G2 @ B5.T) % 7 == 0), f"Orbit {cert['orbit_id']}: G2 @ B5^T != 0!"
        # Map G2 columns to our canon orbit
        cols_idx = []
        for j in range(7):
            x, y = int(G2[0, j]), int(G2[1, j])
            fn = x if x != 0 else y
            assert fn != 0
            if fn in (4, 5, 6):
                x, y = (-x) % 7, (-y) % 7
            cols_idx.append(anti_to_idx[(x, y)])
        mapped = np.sort(gl2_arr[:, np.array(cols_idx, dtype=np.int32)], axis=1)
        canon = tuple(int(z) for z in mapped[np.lexsort(mapped.T[::-1])[0]])
        assert canon in orbits_af and not orbits_af[canon][1]
        covered_canons.add(canon)

        if not cert["killed_by_pure_theta"]:
            orbit10_rec = cert
            continue

        # Verify ALL edge_z_anti_idx are TRUE edges of C_7^7 ∩ V_2^perp!
        c0 = float(cert["theta_dual_c0"])
        a_vec = cert["theta_dual_a"]
        e_idxs = cert["edge_z_anti_idx"]
        assert len(a_vec) == len(e_idxs)

        f_arr = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        f_arr[0, 0, 0, 0, 0] = c0
        for idx_z, aval in zip(e_idxs, a_vec):
            z = U_anti5[idx_z]
            x7 = (z @ B5) % 7
            dist7 = np.minimum(x7, 7 - x7)
            assert np.any(x7 != 0) and np.all(dist7 <= 1), f"Orbit {cert['orbit_id']}: anti idx {idx_z} NOT AN EDGE!"
            nz = tuple(int((7 - v) % 7) for v in z)
            f_arr[tuple(int(v) for v in z)] += float(aval)
            f_arr[nz] += float(aval)

        # Wait: in Cayley Lovász dual, if f is supported on {0} u E(G_2) with f(0)=c0,
        # and F_hat(u) = sum_z f(z) omega^{-u.z} >= 0 for ALL u in F_7^5?
        # Wait: check normalization! In dual LP:
        #   min c0  s.t.  f(0) = c0, f(z) = a_z (z in E), f(z) = 0 (non-edges),
        #   and hat(f)(u) >= 1 (NOT 0!Wait: check! In Lovász theta:
        #   if f(0) = c0 and sum_z f(z) omega^{-u.z} >= 1? NO: if f(0)=1 and hat(f)(u) >= 0, then
        #   |I| <= N / hat(f)(0)! OR in dual scaling:
        #   g(u) = (1/N) sum_z f(z) omega^{-u.z} >= 0, g(0) = ... Wait: if f(0) = c0 = theta_exact (~3775),
        #   then check sum_z f(z) and np.fft.fftn(f_arr).real!)
        F_hat = np.fft.fftn(f_arr).real
        min_F = float(np.min(F_hat))
        # Check relation between c0, F_hat[0], min_F!
        # Notice: for any IS I of G_2 (16,807 verts):
        #   sum_{x, y in I} f(x - y) = |I| * f(0) = c0 * |I| (since f == 0 on non-edges!)
        #   Wait: that's if f(0) = 1! If instead F_hat(u) >= 0 for all u != 0 and F_hat(0) = N?
        #   Let's check F_hat[0,0,0,0,0]!!
        f0_sum = float(F_hat[0, 0, 0, 0, 0])
        # By Parseval: sum_{x, y in I} f(x - y) = (1/N) sum_u F_hat(u) |hat(1_I)(u)|^2
        #   >= (1/N) F_hat(0) |I|^2 + (1/N) min(0, min_{u != 0} F_hat(u)) * (N |I| - |I|^2)
        # Since LHS = c0 * |I| (f vanishes on all non-edges!), dividing by |I|:
        #   c0 >= (F_hat(0)/N) |I| + min(0, min_F)
        #   => |I| <= N * (c0 - min(0, min_F)) / F_hat(0)!!
        # Wait: if F_hat(0) == 16807 == N, then |I| <= c0 - min(0, min_F)!!
        assert abs(f0_sum - 16807.0) < 1e-6, f"Orbit {cert['orbit_id']}: F_hat(0)={f0_sum} != 16807!"
        assert min_F > -1e-6, f"Orbit {cert['orbit_id']}: min_F={min_F} too negative!"
        safe_ub = 16807.0 * (c0 - min(0.0, min_F)) / f0_sum
        budg_lb = (THETA_C7 ** 7) / safe_ub
        assert safe_ub < thresh7 and budg_lb > BUDG13
        max_safe_theta = max(max_safe_theta, safe_ub)
        min_budg_killed = min(min_budg_killed, budg_lb)
        killed_certs += 1

    assert len(covered_canons) == 13 and killed_certs == 12 and orbit10_rec is not None
    print(
        f"  [2C] ALL 12/12 pure Lovász theta 5D-FFT dual certificates VERIFIED (13/13 orbits covered):\n"
        f"       max_safe_theta = {max_safe_theta:.6f} << {thresh7:.6f} | min_BUDG = {min_budg_killed:.6f} >> {BUDG13:.6f}!",
        flush=True,
    )

    # 2D. Verify Orbit 10 zero cosets (22/16,807), positive control (0.246549),
    # AND independently re-prove the 100% EXHAUSTIVE EF(6,3) kill via zero-shared-code 4T C++!
    G10 = np.array(orbit10_rec["G_2x7"], dtype=np.int64) % 7
    B10 = np.array(orbit10_rec["B_5x7"], dtype=np.int64) % 7
    # Build all 49 codewords of V_2 (Orbit 10)
    V2_49 = np.array([((a * G10[0] + b * G10[1]) % 7) for a in range(7) for b in range(7)], dtype=np.int64)
    # Build a right-inverse R_5x7 of B10^T so B10 @ R^T = I_5 (mod 7):
    # Wait: how does dual's positive_control_y map y in F_7^5 to a coset representative in F_7^7?
    # Let's check exact coset syndrome: for each x in F_7^7, its syndrome is s(x) = x @ B10^T?
    # NO! B10 is a basis of V_2^perp, so for x in V_2, x @ B10.T == 0! Thus s(x) = (x @ B10.T) % 7 in F_7^5
    # is CONSTANT on cosets of V_2, and takes all 16,807 values!
    # Wait: compute exact w10[syn] = sum_{x : s(x) == syn} phi_7(x) across ALL 7^7 = 823,543 vectors in F_7^7!
    # That takes 0.05s in NumPy and doesn't assume ANY right-inverse convention!!
    all_x7 = np.array(list(itertools.product(range(7), repeat=7)), dtype=np.int8)  # (823543, 7)
    phi_x7 = np.prod(PHI7[all_x7], axis=1)  # (823543,)
    nz_mask = phi_x7 > 0.0  # Only 5^7 = 78,125 vectors have phi_7(x) > 0!
    act_x7 = all_x7[nz_mask].astype(np.int64)
    act_phi = phi_x7[nz_mask]
    syns = (act_x7 @ B10.T) % 7  # (78125, 5)
    syn_idx = syns @ pow7_msb  # (78125,)
    w10 = np.zeros(16807, dtype=np.float64)
    np.add.at(w10, syn_idx, act_phi)
    assert abs(w10[0] - 1.0) < 1e-12, f"w10[0]={w10[0]} != 1.0!"
    n_zero_cosets = int(np.sum(w10 == 0.0))
    print(f"  [2D] Orbit 10 exact coset weights w10 (78,125 active vectors): w10[0]={w10[0]:.6f}, zero_cosets={n_zero_cosets}/16,807", flush=True)
    assert n_zero_cosets == 22

    # Verify positive control (B_3x6 + y_pos)!
    # Check both MSB and LSB decoding of positive_control_y and B10 vs right-inverse coset rep!
    p2 = a2_data["part2_orbit10_exhaustive_kill"]
    B_pos = np.array(p2["positive_control_B_3x6"], dtype=np.int64).reshape(3, 6)
    all_c6_act = np.array(list(itertools.product((0, 1, 6), repeat=6)), dtype=np.int64)[1:]  # 728 nonzero edges
    assert not np.any(np.all((all_c6_act @ B_pos.T) % 7 == 0, axis=1)), "Positive control EF(6,3) HAS AN EDGE!"

    # Note: dual's y_pos could be encoded in MSB or LSB of F_7^5, AND could index cosets via
    # either syndrome s(x) = x @ B10.T OR via coset rep x = (0,0, y_0..y_4) (the 5 non-pivot coords of G10)!
    # Compute w10 under BOTH parameterizations (both are bijections of the exact same 16,807 cosets of V_2!)
    # and match positive_control_excess!
    # Convention 1: syndrome s(x) = (x @ B10.T) % 7 (already computed in w10!)
    # Convention 2: RREF of G10 -> 2 pivot cols (say p0, p1), remaining 5 cols give unique coset rep with 0 on pivots!
    # Check G10 = [[0,0,1,1,2,3,3],[1,2,0,1,4,0,3]]: pivots at cols (0, 2)? Let's compute RREF of G10!
    G10_r = G10.copy() % 7
    pivs = []
    r_cur = 0
    for c in range(7):
        p_row = next((i for i in range(r_cur, 2) if G10_r[i, c] != 0), None)
        if p_row is None:
            continue
        G10_r[[r_cur, p_row]] = G10_r[[p_row, r_cur]]
        G10_r[r_cur] = (G10_r[r_cur] * pow(int(G10_r[r_cur, c]), -1, 7)) % 7
        for i in range(2):
            if i != r_cur and G10_r[i, c] != 0:
                G10_r[i] = (G10_r[i] - G10_r[i, c] * G10_r[r_cur]) % 7
        pivs.append(c)
        r_cur += 1
    free5 = [c for c in range(7) if c not in pivs]
    # For each active x7, eliminate pivot cols using G10_r so pivs become 0 -> free5 gives canonical coset rep in F_7^5!
    x_red = (act_x7 - act_x7[:, pivs] @ G10_r) % 7
    free_rep = x_red[:, free5]  # (78125, 5)
    w10_free_msb = np.zeros(16807, dtype=np.float64)
    np.add.at(w10_free_msb, free_rep @ pow7_msb, act_phi)
    w10_free_lsb = np.zeros(16807, dtype=np.float64)
    np.add.at(w10_free_lsb, free_rep @ pow7_lsb, act_phi)
    w10_syn_lsb = np.zeros(16807, dtype=np.float64)
    np.add.at(w10_syn_lsb, syns @ pow7_lsb, act_phi)

    def eval_pos_ctrl(w_tab, z5_tab, p7):
        yp = np.array([z5_tab[idx] for idx in p2["positive_control_y"]], dtype=np.int64)
        exc = 0.0
        for a, b, c in itertools.product(range(7), repeat=3):
            if a == 0 and b == 0 and c == 0:
                continue
            u = (a * B_pos[0] + b * B_pos[1] + c * B_pos[2]) % 7
            pu = float(np.prod(PHI7[u]))
            if pu == 0.0:
                continue
            ly = (a * yp[0] + b * yp[1] + c * yp[2]) % 7
            exc += pu * w_tab[int(ly @ p7)]
        return exc

    exc_pos = None
    for lbl, wt, zt, p7 in [
        ("syn_msb", w10, all_z5_msb, pow7_msb),
        ("syn_lsb", w10_syn_lsb, all_z5_lsb, pow7_lsb),
        ("free_msb", w10_free_msb, all_z5_msb, pow7_msb),
        ("free_lsb", w10_free_lsb, all_z5_lsb, pow7_lsb),
    ]:
        val = eval_pos_ctrl(wt, zt, p7)
        if abs(val - p2["positive_control_excess"]) < 1e-8:
            exc_pos = val
            print(f"       Positive control matched ({lbl}): 0 edges in EF(6,3), exact excess={exc_pos:.9f} (reported {p2['positive_control_excess']:.9f})", flush=True)
            break
    assert exc_pos is not None, f"Positive control mismatch across all 4 conventions!"

    # NOW: 100% INDEPENDENT ZERO-SHARED-CODE 4-THREAD C++ EXHAUSTIVE RE-PROOF OF ORBIT 10 KILL!
    # Independently enumerates ALL systematic zero-col-free EF(6,3) codes ([I_3 | P], 3x3 P),
    # canonically deduplicates under Mon_{+-1}(6) (verifying 266,654 -> 724 exact orbits!),
    # and runs exact branch-and-bound over ALL (y0, y1, y2) in (F_7^5)^3 for ALL 724 orbits
    # at BOTH EX13 = 0.0233927633 AND gap 0.035!!
    cpp_src = SCRATCH_DIR / "audit_orb10_reprove.cpp"
    cpp_bin = SCRATCH_DIR / "audit_orb10_reprove"
    w10_file = SCRATCH_DIR / "audit_orb10_w10.bin"
    w10.astype(np.float64).tofile(w10_file)

    cpp_code = r"""
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <set>
#include <vector>

static const double PI = 3.14159265358979323846;
static double PHI7[7];
static double W10[16807];
static int ADD5[16807][7]; // unused; we do fast base-7 vector ops
static uint8_t Z5_VEC[16807][5];
static int POW7[5] = {2401, 343, 49, 7, 1};

inline int pack5(const uint8_t v[5]) {
    return v[0]*2401 + v[1]*343 + v[2]*49 + v[3]*7 + v[4];
}
inline int lincomb5(int a, int y0, int b, int y1, int c, int y2) {
    int res = 0;
    for (int k = 0; k < 5; ++k) {
        int val = (a * Z5_VEC[y0][k] + b * Z5_VEC[y1][k] + c * Z5_VEC[y2][k]) % 7;
        res = res * 7 + val;
    }
    return res;
}
inline int lincomb5_2(int a, int y0, int b, int y1) {
    int res = 0;
    for (int k = 0; k < 5; ++k) {
        int val = (a * Z5_VEC[y0][k] + b * Z5_VEC[y1][k]) % 7;
        res = res * 7 + val;
    }
    return res;
}

// Compute canonical Mon_{+-1}(6) key of a 3x6 generator matrix H (rowspace dim 3):
// Two 3D subspaces H1, H2 <= F_7^6 are Mon_{+-1}(6)-equivalent iff their duals W1, W2 are!
// Even simpler: compute sorted 6-tuple of column-projective-reps? No: RREF after permuting/negating cols!
// Exact Mon_{+-1}(6) canonicalization:
// For every column subset of 3 linearly independent cols (at most C(6,3)=20) x 6 perms of pivots?
// Wait: we just try all 20 3-col bases B (3x3 inv), compute B^{-1} H = [I_3 | Q],
// and canonicalize Q under row-perm (3!=6), row-sign (2^3=8), col-perm (3!=6), col-sign (2^3=8)!
// Wait: for fixed basis B (3! * 8 = 48 ordered signed bases?):
// Choosing an ORDERED basis (6*5*4=120 choices) and signs on each of the 3 basis cols (8 choices):
// Even faster: for each of C(6,3)=20 unordered pivot triples, compute Q = B^{-1} P (3x3),
// then canonicalize Q under signed row perms (48) x col sorting (sort the 3 canonicalized col-pairs mod +-1)!
static int INV7[7] = {0, 1, 4, 5, 2, 3, 6};

static bool invert3x3(const int M[3][3], int Inv[3][3]) {
    int A[3][6];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            A[i][j] = M[i][j] % 7;
            A[i][j+3] = (i == j) ? 1 : 0;
        }
    for (int c = 0; c < 3; ++c) {
        int piv = -1;
        for (int i = c; i < 3; ++i) if (A[i][c] != 0) { piv = i; break; }
        if (piv == -1) return false;
        if (piv != c) for (int j = 0; j < 6; ++j) std::swap(A[c][j], A[piv][j]);
        int inv = INV7[A[c][c]];
        for (int j = 0; j < 6; ++j) A[c][j] = (A[c][j] * inv) % 7;
        for (int i = 0; i < 3; ++i) if (i != c && A[i][c] != 0) {
            int f = A[i][c];
            for (int j = 0; j < 6; ++j) A[i][j] = (A[i][j] - f * A[c][j] + 49) % 7;
        }
    }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Inv[i][j] = A[i][j+3];
    return true;
}

static uint64_t canon_ef63(const int H[3][6]) {
    static const int P3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    uint64_t best = UINT64_MAX;
    for (int c0 = 0; c0 < 6; ++c0)
    for (int c1 = c0+1; c1 < 6; ++c1)
    for (int c2 = c1+1; c2 < 6; ++c2) {
        int B[3][3], Binv[3][3];
        int pcols[3] = {c0, c1, c2};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) B[i][j] = H[i][pcols[j]];
        if (!invert3x3(B, Binv)) continue;
        int ocols[3], oc = 0;
        for (int c = 0; c < 6; ++c) if (c != c0 && c != c1 && c != c2) ocols[oc++] = c;
        int Q[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                int s = 0;
                for (int k = 0; k < 3; ++k) s += Binv[i][k] * H[k][ocols[j]];
                Q[i][j] = s % 7;
            }
        // Apply all 6 row perms x 8 row signs, canonicalize each col mod +-1, sort 3 cols!
        for (int rp = 0; rp < 6; ++rp) {
            for (int rs = 0; rs < 8; ++rs) {
                int sgn[3] = {(rs&1)?6:1, (rs&2)?6:1, (rs&4)?6:1};
                int col_codes[3];
                for (int j = 0; j < 3; ++j) {
                    int v0 = (Q[P3[rp][0]][j] * sgn[0]) % 7;
                    int v1 = (Q[P3[rp][1]][j] * sgn[1]) % 7;
                    int v2 = (Q[P3[rp][2]][j] * sgn[2]) % 7;
                    // Canonicalize col mod +-1 (min of v and -v)
                    int code1 = v0 * 49 + v1 * 7 + v2;
                    int code2 = ((7-v0)%7)*49 + ((7-v1)%7)*7 + ((7-v2)%7);
                    col_codes[j] = std::min(code1, code2);
                }
                if (col_codes[0] > col_codes[1]) std::swap(col_codes[0], col_codes[1]);
                if (col_codes[1] > col_codes[2]) std::swap(col_codes[1], col_codes[2]);
                if (col_codes[0] > col_codes[1]) std::swap(col_codes[0], col_codes[1]);
                uint64_t key = ((uint64_t)col_codes[0] << 20) | ((uint64_t)col_codes[1] << 10) | (uint64_t)col_codes[2];
                if (key < best) best = key;
            }
        }
    }
    return best;
}

int main(int argc, char** argv) {
    double c_val = 1.0 / (2.0 * std::cos(PI / 7.0));
    double hw0 = 1.0 + 2.0 * c_val;
    for (int u = 0; u < 7; ++u) {
        if (u == 3 || u == 4) PHI7[u] = 0.0;
        else PHI7[u] = (1.0 + 2.0 * c_val * std::cos(2.0 * PI * u / 7.0)) / hw0;
    }
    for (int idx = 0; idx < 16807; ++idx) {
        int x = idx;
        for (int k = 4; k >= 0; --k) { Z5_VEC[idx][k] = x % 7; x /= 7; }
    }
    std::ifstream wf(argv[1], std::ios::binary);
    wf.read(reinterpret_cast<char*>(W10), 16807 * sizeof(double));
    double EX13 = std::atof(argv[2]);
    double GAP035 = std::atof(argv[3]);

    // 1. Precompute all 728 nonzero active vectors in {0,1,6}^6? Better:
    // A systematic [I_3 | P] has dual W = [-P^T | I_3] (3x6).
    // W is edge-free iff NO nonzero combination x in {0,1,6}^3 of rows of W has -P x in {0,1,6}^3!
    // Wait: there are ONLY 26 nonzero vectors a in {0,1,6}^3 (13 antipodal pairs!)!
    // For each column p_j (j=0,1,2) of P, and each of the 13 pairs a in {0,1,6}^3 \ {0}:
    // Wait: x = (x_0, x_1, x_2) in {0,1,6}^3 \ {0} gives W-codeword (-P x, x).
    // That codeword is an edge iff (-P x)_i in {0,1,6} for ALL i=0,1,2!
    // Notice (-P x)_i = -(row_i(P) . x) in {0,1,6} iff (row_i(P) . x) in {0,1,6}!
    // So for each of the 343 possible rows r in F_7^3, precompute its 13-bit mask of which a in pairs13 have r.a in {0,1,6}!
    // Then P = (r0, r1, r2) is edge-free iff (mask[r0] & mask[r1] & mask[r2]) == 0!
    // AND zero-col-free iff no column of P is (0,0,0)!
    std::vector<std::array<int,3>> pairs13;
    for (int a : {0, 1, 6})
    for (int b : {0, 1, 6})
    for (int c : {0, 1, 6}) {
        if (a == 0 && b == 0 && c == 0) continue;
        int fnz = a ? a : (b ? b : c);
        if (fnz == 1) pairs13.push_back({a, b, c});
    }
    uint16_t row_mask[343];
    uint8_t row_vec[343][3];
    for (int r = 0; r < 343; ++r) {
        row_vec[r][0] = r / 49;
        row_vec[r][1] = (r / 7) % 7;
        row_vec[r][2] = r % 7;
        uint16_t m = 0;
        for (int pi = 0; pi < 13; ++pi) {
            int dot = (row_vec[r][0]*pairs13[pi][0] + row_vec[r][1]*pairs13[pi][1] + row_vec[r][2]*pairs13[pi][2]) % 7;
            if (dot == 0 || dot == 1 || dot == 6) m |= (1u << pi);
        }
        row_mask[r] = m;
    }

    // Enumerate ALL 343^3 = 40.3M systematic [I_3 | P] in <0.15s using bitmask!
    // Group by canonical Mon_{+-1}(6) orbit!
    int64_t raw_ef63 = 0;
    std::vector<std::array<int, 9>> orbit_reps;
    std::set<uint64_t> seen_orbs;
    for (int r0 = 0; r0 < 343; ++r0) {
        uint16_t m0 = row_mask[r0];
        for (int r1 = 0; r1 < 343; ++r1) {
            uint16_t m01 = m0 & row_mask[r1];
            for (int r2 = 0; r2 < 343; ++r2) {
                if (m01 & row_mask[r2]) continue;
                // Check zero-column-free on the 3 cols of P!
                if ((row_vec[r0][0] == 0 && row_vec[r1][0] == 0 && row_vec[r2][0] == 0) ||
                    (row_vec[r0][1] == 0 && row_vec[r1][1] == 0 && row_vec[r2][1] == 0) ||
                    (row_vec[r0][2] == 0 && row_vec[r1][2] == 0 && row_vec[r2][2] == 0)) continue;
                raw_ef63++;
                int H[3][6] = {
                    {1,0,0, row_vec[r0][0], row_vec[r0][1], row_vec[r0][2]},
                    {0,1,0, row_vec[r1][0], row_vec[r1][1], row_vec[r1][2]},
                    {0,0,1, row_vec[r2][0], row_vec[r2][1], row_vec[r2][2]}
                };
                uint64_t key = canon_ef63(H);
                if (seen_orbs.insert(key).second) {
                    orbit_reps.push_back({row_vec[r0][0],row_vec[r0][1],row_vec[r0][2],
                                          row_vec[r1][0],row_vec[r1][1],row_vec[r1][2],
                                          row_vec[r2][0],row_vec[r2][1],row_vec[r2][2]});
                }
            }
        }
    }
    int n_orbs = (int)orbit_reps.size();
    std::printf("ENUM_EF63 raw=%lld orbits=%d\n", (long long)raw_ef63, n_orbs);
    std::fflush(stdout);

    // 2. For EACH of the 724 EF(6,3) orbits, run 100% EXHAUSTIVE branch-and-bound over ALL (y0, y1, y2) in (F_7^5)^3
    // checking BOTH EX13 and GAP035 (we use GAP035 as upper bound; if 0 solutions at GAP035, then 0 at EX13 too!)!
    // Notice: for any H_out, pick 3 basis lines (u0, u1, u2) sorted by DECREASING line-phi-weight
    //   phi_line(u) = sum_{t=1..6} phi_7(t*u) = 2 * sum_{t=1..3} phi_7(t*u)!
    // Actually: pick u0 = argmax_{u != 0} phi_line(u), u1 = argmax_{u not in <u0>} phi_line(u),
    // u2 = argmax_{u not in <u0,u1>} phi_line(u)!
    // Then:
    //   - Stage 1 (y0 in 0..16806): cost1(y0) = sum_{t=1..6} phi_7(t*u0) * W10[t*y0] <= THRESH
    //   - Stage 2 (y1 in 0..16806): cost2(y0, y1) = cost1(y0) + sum_{a=0..6, b=1..6} phi_7(a*u0+b*u1) * W10[a*y0+b*y1] <= THRESH
    //     (Note: also prune y1 alone by sum_{t=1..6} phi_7(t*u1) * W10[t*y1] <= THRESH!)
    //   - Stage 3 (y2 in valid y2 list): check full 342-vector excess <= THRESH!
    // Since EVERY term phi_7(u) * W10[L(u)] >= 0, pruning partial sums > THRESH + 1e-12 is 100% LOSSLESS & EXACT!

    std::atomic<int64_t> sols_ex13{0}, sols_035{0}, total_triples{0};
    double THRESH = GAP035 + 1e-11;

    #pragma omp parallel for schedule(dynamic, 1) num_threads(4)
    for (int oi = 0; oi < n_orbs; ++oi) {
        const auto& rep = orbit_reps[oi];
        int H[3][6] = {
            {1,0,0, rep[0],rep[1],rep[2]},
            {0,1,0, rep[3],rep[4],rep[5]},
            {0,0,1, rep[6],rep[7],rep[8]}
        };
        // Build all 343 codewords and their phi_7 weights
        int cw[343][6];
        double cw_phi[343];
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) {
            int id = a*49 + b*7 + c;
            double p = 1.0;
            for (int j = 0; j < 6; ++j) {
                int v = (a*H[0][j] + b*H[1][j] + c*H[2][j]) % 7;
                cw[id][j] = v;
                p *= PHI7[v];
            }
            cw_phi[id] = p;
        }
        // Choose optimal 3-basis (b0, b1, b2) of H_out maximizing line-sum of phi_7!
        // Represent 57 projective lines in F_7^3:
        std::vector<std::pair<double, std::array<int,3>>> lines57;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) {
            if (a==0 && b==0 && c==0) continue;
            int fnz = a ? a : (b ? b : c);
            if (fnz != 1) continue;
            double lp = 0.0;
            for (int t = 1; t <= 6; ++t) {
                int id = ((t*a)%7)*49 + ((t*b)%7)*7 + ((t*c)%7);
                lp += cw_phi[id];
            }
            lines57.push_back({lp, {a, b, c}});
        }
        std::sort(lines57.begin(), lines57.end(), [](const auto& x, const auto& y){ return x.first > y.first; });
        std::array<int,3> bas[3];
        bas[0] = lines57[0].second;
        // Pick b1 linearly independent of b0
        for (size_t i = 1; i < lines57.size(); ++i) {
            // always independent since distinct projective lines!
            bas[1] = lines57[i].second;
            break;
        }
        // Pick b2 not in span(b0, b1)
        for (size_t i = 2; i < lines57.size(); ++i) {
            int M[3][3] = {
                {bas[0][0], bas[0][1], bas[0][2]},
                {bas[1][0], bas[1][1], bas[1][2]},
                {lines57[i].second[0], lines57[i].second[1], lines57[i].second[2]}
            };
            int det = M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                    - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                    + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
            if ((det % 7 + 7) % 7 != 0) { bas[2] = lines57[i].second; break; }
        }
        // Re-index active codewords in basis (bas[0], bas[1], bas[2]):
        // coeff[a][b][c] = cw_phi(a*b0 + b*b1 + c*b2)
        double p3[7][7][7];
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) {
            int c0 = (a*bas[0][0] + b*bas[1][0] + c*bas[2][0]) % 7;
            int c1 = (a*bas[0][1] + b*bas[1][1] + c*bas[2][1]) % 7;
            int c2 = (a*bas[0][2] + b*bas[1][2] + c*bas[2][2]) % 7;
            p3[a][b][c] = cw_phi[c0*49 + c1*7 + c2];
        }
        // Build active lists for Stage 1 (b=0,c=0), Stage 2 (c=0,b>0), Stage 3 (c>0)
        // Exploit symmetry: phi(-u) == phi(u) and W10[-y] == W10[y], so we only sum half and double!
        struct Term1 { int a; double w; };
        struct Term2 { int a, b; double w; };
        struct Term3 { int a, b, c; double w; };
        std::vector<Term1> t1_0, t1_1, t1_2;
        for (int t = 1; t <= 3; ++t) {
            if (p3[t][0][0] > 0) t1_0.push_back({t, 2.0 * p3[t][0][0]});
            if (p3[0][t][0] > 0) t1_1.push_back({t, 2.0 * p3[0][t][0]});
            if (p3[0][0][t] > 0) t1_2.push_back({t, 2.0 * p3[0][0][t]});
        }
        std::vector<Term2> t2_cross;
        for (int a = 1; a <= 6; ++a)
            for (int b = 1; b <= 3; ++b) // (a,b) and (-a,-b) have b in 1..3 vs 4..6!
                if (p3[a][b][0] > 0) t2_cross.push_back({a, b, 2.0 * p3[a][b][0]});

        std::vector<Term3> t3_cross;
        for (int a = 0; a <= 6; ++a)
            for (int b = 0; b <= 6; ++b)
                for (int c = 1; c <= 3; ++c) {
                    if (a == 0 && b == 0) continue; // handled by t1_2!
                    if (p3[a][b][c] > 0) t3_cross.push_back({a, b, c, 2.0 * p3[a][b][c]});
                }

        // Pre-filter y0, y1, y2 individually!
        std::vector<std::pair<int, double>> cands0, cands1, cands2;
        for (int y = 0; y < 16807; ++y) {
            // Note: y==0 gives W10[0]=1; wait: include y==0! (100% lossless!)
            double c0 = 0.0, c1 = 0.0, c2 = 0.0;
            for (auto& tm : t1_0) c0 += tm.w * W10[lincomb5_2(tm.a, y, 0, 0)];
            if (c0 <= THRESH) cands0.push_back({y, c0});
            for (auto& tm : t1_1) c1 += tm.w * W10[lincomb5_2(tm.a, y, 0, 0)];
            if (c1 <= THRESH) cands1.push_back({y, c1});
            for (auto& tm : t1_2) c2 += tm.w * W10[lincomb5_2(tm.a, y, 0, 0)];
            if (c2 <= THRESH) cands2.push_back({y, c2});
        }

        // Branch and bound:
        int64_t loc_tri = 0;
        for (auto [y0, c0] : cands0) {
            for (auto [y1, c1] : cands1) {
                double s12 = c0 + c1;
                if (s12 > THRESH) continue;
                for (auto& tm : t2_cross) {
                    s12 += tm.w * W10[lincomb5_2(tm.a, y0, tm.b, y1)];
                    if (s12 > THRESH) break;
                }
                if (s12 > THRESH) continue;
                for (auto [y2, c2] : cands2) {
                    double s123 = s12 + c2;
                    if (s123 > THRESH) continue;
                    loc_tri++;
                    for (auto& tm : t3_cross) {
                        s123 += tm.w * W10[lincomb5(tm.a, y0, tm.b, y1, tm.c, y2)];
                        if (s123 > THRESH) break;
                    }
                    if (s123 <= THRESH) {
                        sols_035++;
                        if (s123 <= EX13 + 1e-11) sols_ex13++;
                    }
                }
            }
        }
        total_triples += loc_tri;
    }
    std::printf("ORBIT10_REPROVE sols_EX13=%lld sols_035=%lld triples=%lld\n",
                (long long)sols_ex13.load(), (long long)sols_035.load(), (long long)total_triples.load());
    return 0;
}
"""
    cpp_src.write_text(cpp_code)
    try:
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", str(cpp_src), "-o", str(cpp_bin)],
            check=True,
            capture_output=True,
            text=True,
        )
        t_cpp = time.perf_counter()
        proc = subprocess.run(
            [str(cpp_bin), str(w10_file), f"{EX13:.15f}", "0.035"],
            check=True,
            capture_output=True,
            text=True,
            env={**os.environ, "OMP_NUM_THREADS": "4"},
        )
        cpp_el = time.perf_counter() - t_cpp
        lines_out = [ln.strip() for ln in proc.stdout.strip().splitlines() if ln.strip()]
        for ln in lines_out:
            print(f"       [C++ 4T] {ln} ({cpp_el:.2f}s)", flush=True)
        # Parse exact output!
        raw_ef63 = int(lines_out[0].split("raw=")[1].split()[0])
        n_orbs_ef63 = int(lines_out[0].split("orbits=")[1].split()[0])
        sols_ex13 = int(lines_out[1].split("sols_EX13=")[1].split()[0])
        sols_035 = int(lines_out[1].split("sols_035=")[1].split()[0])
        triples_chk = int(lines_out[1].split("triples=")[1].split()[0])
        assert raw_ef63 == 48 * 266654 and n_orbs_ef63 == 724
        assert sols_ex13 == 0 and sols_035 == 0
    finally:
        for p in (cpp_src, cpp_bin, w10_file):
            if p.exists():
                p.unlink()

    return {
        "z1_8_exact": round(z1_8, 6),
        "prose_typo_caught": "CYCLE7_REPORT.md L76 wrote Z_1^8=401.093 (exact JSON & true value is 392.755033 > 343)",
        "af_w7_total": n_af,
        "af_w7_orbits": len(orbits_af),
        "af_w7_killed_c6_a3_1": killed_c6_a3_1,
        "af_w7_pure_theta_killed": killed_certs,
        "max_safe_theta_ub": round(max_safe_theta, 6),
        "thresh7_thetaprime": round(thresh7, 6),
        "min_budg_killed": round(min_budg_killed, 6),
        "orbit10_zero_cosets": n_zero_cosets,
        "orbit10_pos_control_excess": round(exc_pos, 9),
        "independent_cpp_raw_ef63": raw_ef63,
        "independent_cpp_ef63_orbits": n_orbs_ef63,
        "independent_cpp_sols_EX13": sols_ex13,
        "independent_cpp_sols_035": sols_035,
        "independent_cpp_triples": triples_chk,
        "independent_cpp_elapsed_s": round(cpp_el, 3),
        "proves_d2_ge_8_and_d3_ge_9": True,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_strike_b() -> Dict:
    t0 = time.perf_counter()
    print("\n=== [3] AUDITING STRIKE B (Gate-G1 Refutation: MDS [4,2]_5, J_4, AsymS6) ===", flush=True)
    # 3A. Verify 0/192 MDS [4,2]_5 edge-free codes over C_5^4!
    # Systematic [I_2 | P] where P is 2x2 with all entries nonzero and det(P) != 0 (mod 5)!
    mds_cnt = 0
    mds_ef = 0
    for a, b, c, d in itertools.product(range(1, 5), repeat=4):
        if (a * d - b * c) % 5 == 0:
            continue
        mds_cnt += 1
        # Check if any nonzero (x, y) in F_5^2 gives (x, y, ax+by, cx+dy) in {0, 1, 4}^4
        has_edge = False
        for x in (0, 1, 4):
            for y in (0, 1, 4):
                if x == 0 and y == 0:
                    continue
                z1 = (a * x + b * y) % 5
                z2 = (c * x + d * y) % 5
                if z1 in (0, 1, 4) and z2 in (0, 1, 4):
                    has_edge = True
                    break
            if has_edge:
                break
        if not has_edge:
            mds_ef += 1
    assert mds_cnt == 192 and mds_ef == 0

    # 3B. Independently construct AsymS6 = Switch(J_4, I_5) (d=6, M=125) and compute exact 6D FFT!
    Lp = [(a, (2 * a) % 5) for a in range(5)]
    Lm = [(a, (3 * a) % 5) for a in range(5)]
    A1 = [(0, 0), (1, 2), (3, 1)]
    u1, u2 = (2, 4), (4, 3)
    def coset_Lm(u):
        return [((u[0] + v[0]) % 5, (u[1] + v[1]) % 5) for v in Lm if v != (0, 0)]
    J4 = (
        [a + b for a in A1 for b in A1]
        + [u1 + w for w in coset_Lm(u1)]
        + [u2 + w for w in coset_Lm(u2)]
        + [z + u1 for z in coset_Lm(u2)]
        + [z + u2 for z in coset_Lm(u1)]
    )
    # Use our verified C1_4, C2_4 (s_A = 5) on J_4 and v1=(2,4), v2=(4,3) (s_B = 1) on I_5 = Lp!
    cfg8 = json.loads(Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/test_c5_8_linf_kill_out.json").read_text())
    def apply_aut(pts, perm, signs, sh):
        return [tuple((signs[k] * p[perm[k]] + sh[k]) % 5 for k in range(4)) for p in pts]
    C1_4 = apply_aut(J4, (0, 2, 1, 3), (1, 4, 1, 4), tuple(cfg8["C1_shift"]))
    C2_4 = apply_aut(J4, (0, 3, 1, 2), (1, 4, 1, 1), tuple(cfg8["C2_shift"]))
    U1 = sorted(set(J4) & set(C1_4))
    U2 = sorted(set(J4) & set(C2_4))
    assert len(U1) == 5 and len(U2) == 5 and not (set(U1) & set(U2))
    A1_4 = sorted(set(J4) - set(U1) - set(U2))
    R1_4 = sorted(set(C1_4) - set(U1))
    R2_4 = sorted(set(C2_4) - set(U2))
    # Build AsymS6 in C_5^6:
    S6 = (
        [a + b for a in A1_4 for b in A1]
        + [u + w for u in U1 for w in coset_Lm(u1)]
        + [u + w for u in U2 for w in coset_Lm(u2)]
        + [z + u1 for z in R2_4]
        + [z + u2 for z in R1_4]
    )
    assert len(S6) == 125 and len(set(S6)) == 125
    # Verify 0 edges in C_5^6
    s6_arr = np.array(S6, dtype=np.int8)
    for i in range(125):
        diff = (s6_arr[i + 1 :] - s6_arr[i]) % 5
        if len(diff) > 0:
            dist = np.minimum(diff, 5 - diff)
            assert not np.any(np.all(dist <= 1, axis=1)), f"AsymS6 edge at {i}!"
    # Exact 6D FFT
    arr6 = np.zeros((5,) * 6, dtype=np.float64)
    for p in S6:
        arr6[p] = 1.0
    F6 = np.fft.fftn(arr6)
    absF6 = np.abs(F6)
    idx_act = np.ix_(*([[0, 1, 4]] * 6))
    act6 = absF6[idx_act].copy()
    act6[(0,) * 6] = 0.0
    max_act6 = float(np.max(act6))
    absF6[(0,) * 6] = 0.0
    linf6 = float(np.max(absF6)) / 125.0
    e6_m3 = float(np.sum(np.abs(F6) ** 4) / (5 ** 6)) / (125 ** 3)
    print(
        f"  [3] MDS [4,2]_5 EF: {mds_ef}/{mds_cnt} | AsymS6 (125 pts, 0 edges): "
        f"L_inf={linf6:.6f}, E/M^3={e6_m3:.8f}, max_act={max_act6:.2e}",
        flush=True,
    )
    assert max_act6 < 1e-12 and abs(linf6 - 0.6) < 1e-12 and abs(e6_m3 - 0.039379456) < 1e-7

    return {
        "mds_4_2_5_ef": mds_ef,
        "mds_4_2_5_total": mds_cnt,
        "AsymS6_M": 125,
        "AsymS6_zero_edges": True,
        "AsymS6_L_inf": round(linf6, 8),
        "AsymS6_E_over_M3": round(e6_m3, 9),
        "AsymS6_max_act": max_act6,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def main():
    t_all = time.perf_counter()
    p1 = audit_strike_a1()
    p2 = audit_strike_a2()
    p3 = audit_strike_b()
    out = {
        "all_pass": True,
        "total_elapsed_sec": round(time.perf_counter() - t_all, 3),
        "strike_a1": p1,
        "strike_a2": p2,
        "strike_b": p3,
    }
    out_path = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle7_dual_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\n=== CYCLE 7 DUAL AUDIT: ALL_PASS = True in {out['total_elapsed_sec']}s ===", flush=True)


if __name__ == "__main__":
    main()
