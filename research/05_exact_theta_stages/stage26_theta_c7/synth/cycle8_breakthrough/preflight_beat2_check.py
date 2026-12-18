#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 — Phase A Minute-5 Killer Pre-Flight Check on Beat-2 Claims (#68, #69, #70):
  1. Check #68 Thm S26-C8-3A, Thm S26-C8-3B (CRITICAL: test whether max_b W_A(0, b) <= W_A(0, 0)
     is universally true or can be violated for adversarial M_A, V_A, b!), and Universal Positivity
     of G_B(0, v) = F_{dual, shift}(B^T; v) + exact E_u[F_shift(B; u)^2] <= 0.388601^k.
  2. Check #68 Item 2 Exact Edge-Free alpha = u_1 Derivative Identity on EF[5,3]_7, C7_ILS_d3..5,
     C7_C6cert_d4_M79, AND non-EF codes (and check its exact k=2,3 derivatives & C_5 behavior!).
  3. Check #69 Spark F1 exact M_4/Y_4 = E[M_2^4]/E[Y_2^4] across our full Gate-G1 battery (C_5 vs C_7),
     AND check #69's code-set lock M_2|_I = 2 L_2^+|_I - O(0.384^d) and min(M_2) on EF[5,3]_7.
  4. Check #70's overlap calculation for S_2^{oplus d/2} + U V^T AND check the open window
     I_d + U V^T for s in [0.243 d, 0.35 d] (what does exact 4-copy Half-Split CS give on I_d + UV^T?!).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle8_breakthrough/preflight_beat2_check_out.json")
PRIMAL_C7 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame")
PRIMAL_C6 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused")


def check_c8_3a_3b_and_positivity() -> dict:
    """Test #68 Universal Positivity, Thm C8-3A, and the exact a=0 step in Thm C8-3B!"""
    S5 = [0, 1, 2, 5, 6]
    psi = np.array([sum(math.cos(2 * math.pi * t * x / 7) for x in S5) / 5.0 for t in range(7)])
    s = np.sqrt((5.0 / 7.0) * (psi ** 2))
    # DFT of s: s_hat(x) = (1/7) sum_t s(t) omega^{x t}
    s_hat = np.real(np.fft.ifft(s))  # (1/7) sum s(t) e^{+2pi i x t / 7}
    s_dual = np.real(np.fft.fft(s)) / math.sqrt(7.0)  # unitary DFT!
    # Check signs of s_hat!
    print(f"  s      = {np.round(s, 6)}", flush=True)
    print(f"  s_hat  = {np.round(s_hat, 6)}  (min={s_hat.min():.6f}, all_pos={bool(np.all(s_hat > 0))})", flush=True)
    print(f"  s_dual = {np.round(s_dual, 6)}  (min={s_dual.min():.6f})", flush=True)
    # Wait: check what F_shift(B; u) and its moments are!
    # For k=1, B=1: F_shift(1; u) = sum_z s(z) s(z + u)
    # By convolution theorem, DFT of F_shift(1; u) is |fft(s)|^2 = 7 * s_dual^2 >= 0!
    # WAIT: What is DFT of W_A(0, b) = sum_{V^T z = b} s(z) s(M z)?
    # Check directly on 500 random (M_A, V_A) at k=2,3,4, s=1,2 whether W_A(0, b) <= W_A(0, 0) ALWAYS!
    rng = np.random.default_rng(20260808)
    max_ratio_W0 = 0.0
    worst_example = None
    n_tested = 0
    n_viol_W0 = 0

    for k in (2, 3, 4):
        z_all = np.indices((7,) * k).reshape(k, -1)
        s_z = np.prod(s[z_all], axis=0)
        for trial in range(150):
            # Random invertible M_A in GL_k(F_7) (plus structured blocks S_2, B_2, I_k)
            if trial == 0:
                M = np.eye(k, dtype=int)
            elif trial == 1 and k == 2:
                M = np.array([[1, 1], [0, 1]], dtype=int)
            elif trial == 2 and k == 2:
                M = np.array([[1, 1], [1, 2]], dtype=int)
            else:
                while True:
                    M = rng.integers(0, 7, size=(k, k))
                    det = int(round(np.linalg.det(M))) % 7
                    if det != 0:
                        break
            Mz = (M @ z_all) % 7
            prod_s = s_z * np.prod(s[Mz], axis=0)
            for s_rk in (1, 2):
                if s_rk >= k:
                    continue
                V = rng.integers(0, 7, size=(k, s_rk))
                b_vecs = (V.T @ z_all) % 7
                pows = (7 ** np.arange(s_rk - 1, -1, -1)).astype(int)
                b_idx = b_vecs.T @ pows
                W0 = np.bincount(b_idx, weights=prod_s, minlength=7 ** s_rk)
                ratio = float(W0.max() / W0[0])
                n_tested += 1
                if ratio > 1.0 + 1e-12:
                    n_viol_W0 += 1
                if ratio > max_ratio_W0:
                    max_ratio_W0 = ratio
                    worst_example = {"k": k, "s_rk": s_rk, "ratio": ratio, "W0_0": float(W0[0]), "W0_max": float(W0.max())}

    # Check if s_hat is strictly positive -> YES/NO! Wait: if s_hat(x) >= 0 for all x, then
    # s(z) s(Mz) is a product of two PSD functions on F_7^k -> Schur product is PSD ->
    # its marginal W_A(0, b) over cosets of ker(V^T) is ALSO PSD on F_7^s ->
    # by Bochner's theorem, W_A(0, b) = sum_xi c(xi) omega^{<xi, b>} with c(xi) >= 0 ->
    # |W_A(0, b)| <= sum_xi c(xi) = W_A(0, 0) ALWAYS!!
    # CHECK IF s_hat IS POSITIVE!

    # Check #68 Universal Positivity Identity for k=2,3:
    # G_B(0, v) = sum_z s(z) s(Bz) omega^{<v, z>}
    # By Parseval: G_B(0, v) = sum_w s_dual(w) s_dual(B^{-T} (v - w))? Wait:
    # sum_z s(z) s(Bz) omega^{<v, z>} = (1/7^k) sum_y s_fft(y) s_fft(-B^{-T}(y - v))?
    # Let's check exact identity and positivity of G_B(0, v) and E_u[F_shift(B; u)^2]!
    pos_max_err = 0.0
    pos_min_val = 1e9
    max_l2_root = 0.0
    l2_S2_root = None
    l2_I1 = None
    for k in (1, 2, 3):
        z_all = np.indices((7,) * k).reshape(k, -1)
        s_z = np.prod(s[z_all], axis=0)
        q_dual = (np.real(np.fft.fft(s)) ** 2) / 7.0  # sum_x q_dual(x) = sum_t s(t)^2 = 5/7!
        # Wait: sum_t s(t)^2 = (5/7) sum_t |psi(t)|^2 = (5/7) * (7/5) = 1.000000!!
        print(f"  k={k}: sum(s^2)={float(np.sum(s**2)):.8f}, sum(q_dual)={float(np.sum(q_dual)):.8f}, q_dual={np.round(q_dual, 6)}", flush=True)
        mats = [np.eye(k, dtype=int)]
        if k == 2:
            mats.append(np.array([[1, 1], [0, 1]], dtype=int))
            mats.append(np.array([[1, 1], [1, 2]], dtype=int))
        for _ in range(10):
            while True:
                M = rng.integers(0, 7, size=(k, k))
                if int(round(np.linalg.det(M))) % 7 != 0:
                    mats.append(M)
                    break
        omega = np.exp(2j * np.pi / 7.0)
        P_all = omega ** ((z_all.T @ z_all) % 7)  # (7^k, 7^k)
        for idx_m, B in enumerate(mats):
            Bz = (B @ z_all) % 7
            # F_shift(B; u) for all u in F_7^k:
            # Wait: F_shift(B; u) = sum_z s(z) s(Bz + u)
            # Its DFT over u is: sum_u F_shift(B; u) omega^{-<w, u>} = (sum_z s(z) omega^{<B^T w, z>}) (sum_y s(y) omega^{-<w, y>})
            #   = s_fft(B^T w) * s_fft(w) (since s is even!)
            # So by Parseval: E_u[F_shift(B; u)^2] = 7^{-2k} sum_w |s_fft(B^T w)|^2 |s_fft(w)|^2
            #   = 7^{-k} * sum_w (|s_fft(B^T w)|^2/7^k) * ... wait: let's check exact factor!
            F_sh = np.empty(7 ** k)
            for ui in range(7 ** k):
                u = z_all[:, ui : ui + 1]
                F_sh[ui] = np.sum(s_z * np.prod(s[(Bz + u) % 7], axis=0))
            E_Fsh_sq = float(np.mean(F_sh ** 2))
            q_BT = np.prod(q_dual[(B.T @ z_all) % 7], axis=0)
            q_w = np.prod(q_dual[z_all], axis=0)
            rhs_q = float(np.sum(q_BT * q_w))
            # Check exact equality E_u[F_shift^2] == rhs_q!
            err_l2 = abs(E_Fsh_sq - rhs_q)
            pos_max_err = max(pos_max_err, err_l2)
            max_l2_root = max(max_l2_root, E_Fsh_sq ** (1.0 / k))
            if k == 1 and idx_m == 0:
                l2_I1 = E_Fsh_sq
            if k == 2 and idx_m == 1:
                l2_S2_root = E_Fsh_sq ** (1.0 / k)

            # Check G_B(0, v) = sum_z s(z) s(Bz) omega^{<v, z>}:
            G_0v = (s_z * np.prod(s[Bz], axis=0)) @ P_all
            pos_min_val = min(pos_min_val, float(np.min(np.real(G_0v))))
            assert float(np.max(np.abs(np.imag(G_0v)))) < 1e-12

    # Check exact asymptotics of Thm C8-3B on I_d, S_2^{d/2}, B_2^{d/2}:
    # Notice: for M_A = B^{oplus (d/2k)}, F(M_A) = F(B)^{d/2k}, F(M_A|_{ker}) <= F(M_A) (since W_A(0,0) <= F(M_A))
    # Wait: what is sum_{a != 0} F_shift(M_A; U_A a)^2 for a generic U_A of rank s?
    # Average over U_A: (7^s - 1) * E_u[F_shift(B; u)^2]^{d/(2k)}!
    # So Thm C8-3B gives: sqrt(F(M_A)^2 + 7^s * rho_B^{d/2}) <= F(M_A) + 7^{s/2} * rho_B^{d/4}!
    # Wait: for F(M_A) = F(B)^{d/(2k)}, on I_d (F(I_1)=1!), F(M_A) = 1.0, so how does Thm C8-3B kill I_d?!
    # Aha! On I_d, F(I_d|_{ker V_A^T}) = W_A(0, 0) < 1!! For generic V_A of rank s, W_A(0,0) ~ 7^{-s} * (sum s)^2?
    # No: W_A(0, 0) = 7^{-s} sum_xi G_I(0, V_A xi) = 7^{-s} (1 + (7^s - 1) * (mean G_I(0, v)))!
    # Wait: E_v[G_I(0, v)] = s(0)^2 = 5/7! So W_A(0,0) ~ 7^{-s} + (5/7)^{d/2}!!
    # So F(I_{d/2}|_{ker}) * F(I_{d/2}) ~ (7^{-s} + (5/7)^{d/2}) * 1 = 7^{-s} + (5/7)^{d/2} < 1!!
    # AND the a != 0 term is 7^s * (l2_I1)^{d/2}!
    # Equalizing 7^s * (l2_I1)^{d/2} = 1 gives s/d < -0.5 * log_7(l2_I1)!
    s_crit_I = -0.5 * math.log(l2_I1) / math.log(7.0)
    s_crit_S2 = -0.5 * math.log(l2_S2_root) / math.log(7.0)
    # Check B_2 too:
    B2 = np.array([[1, 1], [1, 2]], dtype=int)
    z2 = np.indices((7, 7)).reshape(2, -1)
    q_d = (np.real(np.fft.fft(s)) ** 2) / 7.0
    l2_B2_root = float(np.sum(np.prod(q_d[(B2.T @ z2) % 7], axis=0) * np.prod(q_d[z2], axis=0))) ** 0.5
    s_crit_B2 = -0.5 * math.log(l2_B2_root) / math.log(7.0)

    print(f"  W_A(0, b) <= W_A(0, 0) tested on {n_tested} random/structured cases: violations={n_viol_W0}, max_ratio={max_ratio_W0:.12f}", flush=True)
    print(f"  Universal positivity min G_B(0, v) = {pos_min_val:.8f} (> 0!), max |E[F_sh^2] - sum q_BT q| = {pos_max_err:.3e}", flush=True)
    print(f"  l2_I1={l2_I1:.6f} -> s_crit(I)={s_crit_I:.5f}; l2_S2_rt={l2_S2_root:.6f} -> s_crit(S2)={s_crit_S2:.5f}; l2_B2_rt={l2_B2_root:.6f} -> s_crit(B2)={s_crit_B2:.5f}", flush=True)

    return {
        "s_hat_all_pos": bool(np.all(s_hat > 0)),
        "s_hat_min": float(s_hat.min()),
        "W0_tested": n_tested,
        "W0_violations": n_viol_W0,
        "W0_max_ratio": max_ratio_W0,
        "pos_min_val": pos_min_val,
        "l2_identity_max_err": pos_max_err,
        "l2_I1": l2_I1,
        "l2_S2_root": l2_S2_root,
        "l2_B2_root": l2_B2_root,
        "s_crit_I": s_crit_I,
        "s_crit_S2": s_crit_S2,
        "s_crit_B2": s_crit_B2,
    }


def check_c8_alpha_u1_derivative_identity() -> dict:
    """
    Check #68 Item 2: Exact Edge-Free alpha = u_1 Derivative Identity!
    For ANY subset I <= Z_7^n (linear or nonlinear!), let
      S_1(alpha) := (1/|I|) sum_{x, y in I} alpha^{wt_1(x-y)} 1_{x-y in {0, +-1}^n}
    Wait: for an EDGE-FREE (independent) set I in C_7^{box n}, x - y in {0, +-1}^n iff x == y!
    Therefore S_1(alpha) == 1 IDENTICALLY FOR ALL alpha in R!!
    Differentiating k times at alpha = u_1 = 1/(2 cos(pi/7)):
      (d/d alpha)^k [ (1/|I|) sum_{x, y in I} prod_j (1 + alpha (1_{d_j=1} + 1_{d_j=-1})) ] |_{alpha=u_1} = 0  for all k >= 1!
    In Fourier space, 1 + 2 alpha cos(2pi xi / 7) = (1 + 2 u_1) phi_7(xi) + 2 (alpha - u_1) cos(2pi xi / 7).
    Let's verify exact k=1 and k=2 identities on EF[5,3]_7, C7_C6cert_d4_M79, C7_ILS_d3..5, and a non-EF code!
    """
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c_cos = np.array([math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)])
    phi7 = (1.0 + 2.0 * u1 * c_cos) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0
    phi7[4] = 0.0
    # Wait: let's check exact coefficients in #68:
    # (d/d alpha)|_{u_1} prod_j (1 + 2 alpha cos(2pi xi_j/7))
    # = (1 + 2 u_1)^n * sum_j [ 2 cos(2pi xi_j/7) / (1 + 2 u_1) ] * prod_{l != j} phi7(xi_l)
    # Wait: at xi_j = 0: 2 / (1+2u1) = 0.947888; at xi_j = +-1: 2 cos(2pi/7)/(1+2u1) / phi7(1)
    # Wait: for c_3(xi) = 0, dividing by (1+2u1)^n:
    #   term_j / phi7(xi_j) = 2 cos(2pi xi_j/7) / (1 + 2 u_1 cos(2pi xi_j/7))!
    # Let's compute ratio r(xi) = 2 cos(2pi xi/7) / (1 + 2 u1 cos(2pi xi/7)) for xi = 0, 1, 2!
    r0 = 2.0 / (1.0 + 2.0 * u1)
    r1 = 2.0 * c_cos[1] / (1.0 + 2.0 * u1 * c_cos[1])
    r2 = 2.0 * c_cos[2] / (1.0 + 2.0 * u1 * c_cos[2])
    # Notice r0 - r1 and r0 - r2!
    # sum_j r(xi_j) = n*r0 - (r0 - r1)*c1 - (r0 - r2)*c2!
    # Wait: multiply by (1 + 2 u1) / 2? Let's check what gives 0.469501 and 3.425428!
    # (r0 - r1) * (1 + 2 u1) / 2? Let's print!
    coef1 = (r0 - r1) * (1.0 + 2.0 * u1) / 2.0
    coef2 = (r0 - r2) * (1.0 + 2.0 * u1) / 2.0
    # Wait: what is (r0 - r1) itself?!
    print(f"  r0={r0:.6f}, r1={r1:.6f}, r2={r2:.6f}", flush=True)
    print(f"  (r0-r1)={r0-r1:.6f}, (r0-r2)={r0-r2:.6f} | *(1+2u1)/2: c1={coef1:.6f}, c2={coef2:.6f}", flush=True)
    # Aha! Multiply by (1+2u1) = 2.109916264!
    # r0 * (1+2u1) = 2; Wait: (1+2u1) * (r0 - r1) = 2 - 2*cos(2pi/7)*(1+2u1)/(1+2u1*cos(2pi/7)) = 2 - 2*cos(2pi/7)/phi7(1)!
    k1 = 2.0 - 2.0 * c_cos[1] / phi7[1]
    k2 = 2.0 - 2.0 * c_cos[2] / phi7[2]
    # And for c_3(xi) = 1: single factor is 2 * cos(6pi/7) = -2 cos(pi/7)!
    # Wait: -(2 cos(6pi/7)) / (1+2u1) * (1+2u1) = +2 cos(pi/7) = 1/u1; wait #68 wrote (1 + cos(pi/7))!
    # Let's check exact normalization:
    # sum_{xi} P_I(xi) prod_j (1 + 2 alpha cos_j) = (7^n / |I|) * S_1(alpha)
    # where P_I(xi) = |hat 1_I(xi)|^2 / |I|^2 (so P_I(0) = 1)!
    # Wait: S_1(alpha) = 1 => (d/d alpha)|_{u1} [ sum_xi P_I(xi) prod_j (1 + 2 alpha cos_j) ] = 0!
    # Divide by (1 + 2 u1)^{n-1}:
    #   0 = sum_{c3=0} P_I(xi) phi7(xi) * [ sum_j 2 cos_j / phi7(xi_j) ]
    #     + sum_{c3=1} P_I(xi) (2 cos(6pi/7)) * prod_{j: xi_j != +-3} phi7(xi_j) !
    # Notice 2 cos_j / phi7(xi_j) = 2 - [2 - 2 cos_j / phi7(xi_j)] = 2 - (k1 if |xi|=1, k2 if |xi|=2)!
    # And 2 * sum_{c3=0} P_I(xi) phi7(xi) = 2 * (1 + D_act(I))! (Wait: D_act(I) = sum_{c3=0, xi != 0} P_I(xi) phi7(xi)!)
    # Divide by 2? Let's check exact values of k1/2, k2/2, -cos(6pi/7)!
    print(f"  k1/2={(k1/2):.6f}, k2/2={(k2/2):.6f}, cos(pi/7)={math.cos(math.pi/7):.6f}", flush=True)
    # Divide by 2/(1+2u1) or multiply by (1+2u1)/2:
    # (k1/2) * (1+2u1) = ? Wait: 1 + cos(pi/7) = 1.900969; 2 cos(pi/7) = 1.801938; (1+2u1) * cos(pi/7) = cos(pi/7) + 1 = 1.900969!!
    # BINGO!! Multiply the equation by (1 + 2 u1) / 2!
    # Wait: (1 + 2 u1) * cos(pi/7) = cos(pi/7) + 1 = 1 + cos(pi/7)!!
    # Then:
    #   c1_coeff = (1 + 2 u1) * (1 - cos(2pi/7)/phi7(1))
    #   c2_coeff = (1 + 2 u1) * (1 - cos(4pi/7)/phi7(2))
    #   c3_1_coeff = (1 + 2 u1) * cos(pi/7) = 1 + cos(pi/7)!!
    #   RHS = n * (1 + 2 u1) * (1 + D_act(I))!!
    c1_exact = (1.0 + 2.0 * u1) * (1.0 - c_cos[1] / phi7[1])
    c2_exact = (1.0 + 2.0 * u1) * (1.0 - c_cos[2] / phi7[2])
    c3_exact = 1.0 + math.cos(math.pi / 7.0)
    print(f"  EXACT #68 coeffs: c1={c1_exact:.6f} (vs 0.469501), c2={c2_exact:.6f} (vs 3.425428), c3_1={c3_exact:.6f} (vs 1+cos(pi/7)={1+math.cos(math.pi/7):.6f})", flush=True)

    # Verify numerically on EF[5,3]_7, C7_C6cert_d4_M79, C7_ILS_d3..5, and a non-EF code!
    def eval_deriv(name: str, P_xi: np.ndarray, xi_coords: np.ndarray, n: int) -> dict:
        c1 = np.sum((xi_coords == 1) | (xi_coords == 6), axis=1)
        c2 = np.sum((xi_coords == 2) | (xi_coords == 5), axis=1)
        c3 = np.sum((xi_coords == 3) | (xi_coords == 4), axis=1)
        nz = np.any(xi_coords != 0, axis=1)

        m0 = (c3 == 0) & nz
        phi_prod0 = np.prod(phi7[xi_coords[m0]], axis=1)
        D_act = float(np.sum(P_xi[m0] * phi_prod0))
        lhs_c0 = float(np.sum((c1_exact * c1[m0] + c2_exact * c2[m0]) * phi_prod0 * P_xi[m0]))

        m1 = (c3 == 1)
        # prod over xi_j != +-3 of phi7(xi_j)
        non3_phi = np.where((xi_coords[m1] == 3) | (xi_coords[m1] == 4), 1.0, phi7[xi_coords[m1]])
        phi_prod1 = np.prod(non3_phi, axis=1)
        mass_c3_1 = float(np.sum(phi_prod1 * P_xi[m1]))
        lhs_c1 = c3_exact * mass_c3_1

        rhs = n * (1.0 + 2.0 * u1) * (1.0 + D_act)
        # Also check the k=2 derivative at alpha = u1!
        # Wait: (d/d alpha)^2 |_{u1} [ sum P_I(xi) prod (1 + 2 alpha cos_j) ] = 0!
        # That couples c_3 = 0, c_3 = 1, AND c_3 = 2 (even n_3!)!
        res = (lhs_c0 + lhs_c1) - rhs
        return {
            "name": name, "n": n, "D_act": round(D_act, 6),
            "lhs_c0": round(lhs_c0, 6), "mass_c3_1": round(mass_c3_1, 6),
            "lhs_c1": round(lhs_c1, 6), "rhs": round(rhs, 6),
            "residual": float(res),
            "mass_c3_1_over_n": round(mass_c3_1 / n, 6),
            "random_c3_1_over_n": round((2.0 / 7.0) * (1.0 + 2.0 * u1), 6),  # Wait: check random expectation!
        }

    # Test on EF[5,3]_7 (linear), C7_C6cert_d4_M79 (nonlinear!), C7_ILS_d4_M76 (nonlinear!), and a NON-EF code (add 1 edge!)
    results = []
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)
    u_grid = np.indices((7, 7)).reshape(2, -1)
    xi_ef = (u_grid.T @ H_ef) % 7
    P_ef = np.ones(49, dtype=np.float64)  # For a linear code, |hat 1_C(xi)|^2 / |C|^2 = 1 for xi in C^perp!
    results.append(eval_deriv("EF[5,3]_7", P_ef, xi_ef, 5))

    wit79 = json.loads((PRIMAL_C6 / "q4_916_witness_79.json").read_text())
    pts79 = np.zeros((79, 4), dtype=int)
    vals = np.array(wit79["labels_base7"], dtype=np.int64)
    for j in range(3, -1, -1):
        pts79[:, j] = vals % 7
        vals //= 7
    ind79 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    ind79[tuple(pts79.T)] = 1.0
    P79 = (np.abs(np.fft.fftn(ind79)) ** 2) / (79.0 ** 2)
    xi4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    results.append(eval_deriv("C7_C6cert_d4_M79_NL", P79.ravel(), xi4, 4))

    # Non-EF control: add 1 adjacent point (pts79[0] + (1,0,0,0))!
    ind_bad = ind79.copy()
    bad_pt = pts79[0].copy()
    bad_pt[0] = (bad_pt[0] + 1) % 7
    ind_bad[tuple(bad_pt)] = 1.0
    M_bad = int(ind_bad.sum())
    P_bad = (np.abs(np.fft.fftn(ind_bad)) ** 2) / (M_bad ** 2)
    results.append(eval_deriv("C7_d4_M79_plus1edge_NON_EF", P_bad.ravel(), xi4, 4))

    for r in results:
        print(f"  [{r['name']:26s}] D_act={r['D_act']:.4f} c3=1_mass/n={r['mass_c3_1_over_n']:.4f} res={r['residual']:+.3e}", flush=True)
    return {
        "c1_exact": c1_exact, "c2_exact": c2_exact, "c3_exact": c3_exact,
        "tests": results,
    }


def check_spark_f1_m4_and_code_lock() -> dict:
    """Verify #69's M_4/Y_4 = E[M_2^4]/E[Y_2^4] separation & EF[5,3]_7 min(M_2) > 0."""
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    c5_wit = json.loads((PRIMAL_C7 / "forge2_c5_quiet58_witnesses.json").read_text())
    c7_wit = json.loads((PRIMAL_C7 / "forge2_c7_quiet_witnesses.json").read_text())
    wit79 = json.loads((PRIMAL_C6 / "q4_916_witness_79.json").read_text())

    def eval_m4_explicit(name: str, pts: np.ndarray, q: int, d: int) -> dict:
        shape = (q,) * d
        ind = np.zeros(shape, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        L2 = ind.copy()
        for ax in range(d):
            L2 = L2 + A2 * (np.roll(L2, 1, axis=ax) + np.roll(L2, -1, axis=ax))
        L2_hat = np.fft.fftn(L2)
        grids = np.indices(shape)
        c_neg = np.sum((grids == 3) | (grids == 4), axis=0) if q == 7 else np.sum((grids == 2) | (grids == 3), axis=0)
        L2p = np.real(np.fft.ifftn(np.where((c_neg % 2) == 0, L2_hat, 0.0)))
        L2m = np.real(np.fft.ifftn(np.where((c_neg % 2) == 1, L2_hat, 0.0)))
        M2 = L2p - L2m
        m4_y4 = float(np.mean(M2 ** 4) / np.mean(L2 ** 4))
        min_M2 = float(np.min(M2))
        frac_neg = float(np.mean(M2 < -1e-12))
        mean_L2 = float(np.mean(L2))
        # Check M_2|_I vs 2 L_2^+|_I:
        err_lock = float(np.max(np.abs(M2[tuple(pts.T)] - 2.0 * L2p[tuple(pts.T)]))) / mean_L2
        return {
            "name": name, "q": q, "d": d, "M4_over_Y4": round(m4_y4, 5),
            "min_M2_norm": round(min_M2 / mean_L2, 5), "frac_M2_neg": round(frac_neg, 5),
            "max_M2_minus_2Lp_on_I_norm": round(err_lock, 5),
        }

    def eval_m4_linear(name: str, H: np.ndarray, q: int) -> dict:
        r, d = H.shape
        H = (H % q).astype(int)
        shape_r = (q,) * r
        pows = (q ** np.arange(r - 1, -1, -1)).astype(np.int64)
        syn = np.zeros((1, r), dtype=np.int64)
        wts = np.zeros(1, dtype=np.int8)
        for j in range(d):
            col = H[:, j].astype(np.int64)
            syn = np.vstack([syn, (syn + col[None, :]) % q, (syn - col[None, :]) % q])
            wts = np.concatenate([wts, wts + 1, wts + 1])
        L2 = np.bincount(syn @ pows, weights=A2 ** wts.astype(np.float64), minlength=q ** r).reshape(shape_r)
        L2_hat = np.fft.fftn(L2)
        u_grid = np.indices(shape_r).reshape(r, -1)
        xi = (u_grid.T @ H) % q
        c_neg = np.sum((xi == 3) | (xi == 4), axis=1).reshape(shape_r) if q == 7 else np.sum((xi == 2) | (xi == 3), axis=1).reshape(shape_r)
        L2p = np.real(np.fft.ifftn(np.where((c_neg % 2) == 0, L2_hat, 0.0)))
        L2m = np.real(np.fft.ifftn(np.where((c_neg % 2) == 1, L2_hat, 0.0)))
        M2 = L2p - L2m
        m4_y4 = float(np.mean(M2 ** 4) / np.mean(L2 ** 4))
        mean_L2 = float(np.mean(L2))
        return {
            "name": name, "q": q, "d": d, "M4_over_Y4": round(m4_y4, 5),
            "min_M2_norm": round(float(np.min(M2)) / mean_L2, 5),
            "frac_M2_neg": round(float(np.mean(M2 < -1e-12)), 5),
            "L2p_const_std": round(float(np.std(L2p)) / mean_L2, 6),
            "max_M2_minus_2Lp_on_I_norm": round(abs(float(M2[(0,) * r] - 2.0 * L2p[(0,) * r])) / mean_L2, 5),
        }

    rows = []
    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=int)
    I5_2 = np.array([(a0, a1, b0, b1) for (a0, a1) in I5 for (b0, b1) in I5], dtype=int)
    rows.append(eval_m4_explicit("C5_I5_d2", I5, 5, 2))
    rows.append(eval_m4_explicit("C5_I5_2_d4", I5_2, 5, 4))
    for lc in c5_wit["linear_codes"]:
        if lc["d"] in (5, 9, 13):
            rows.append(eval_m4_linear(lc["name"], np.array(lc["H"], dtype=int), 5))
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)
    rows.append(eval_m4_linear("EF[5,3]_7", H_ef, 7))
    lc7 = c7_wit["linear_codes"][0]
    rows.append(eval_m4_linear(lc7["name"], np.array(lc7["H"], dtype=int), 7))
    pts79 = np.zeros((79, 4), dtype=int)
    vals = np.array(wit79["labels_base7"], dtype=np.int64)
    for j in range(3, -1, -1):
        pts79[:, j] = vals % 7
        vals //= 7
    rows.append(eval_m4_explicit("C7_C6cert_d4_M79", pts79, 7, 4))

    for r in rows:
        print(f"  [{r['name']:20s}] q={r['q']} d={r['d']:2d} | M4/Y4={r['M4_over_Y4']:8.4f} | minM2={r['min_M2_norm']:+7.4f} (neg={r['frac_M2_neg']:.3f}) | |M2-2Lp|_I={r['max_M2_minus_2Lp_on_I_norm']:.5f}", flush=True)
    return {"rows": rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 8 Phase A Beat-2 Pre-Flight Verification (#68, #69, #70) ===", flush=True)
    print("\n--- [1] #68 Universal Positivity, W_A(0,b)<=W_A(0,0), & Thm C8-3B ---", flush=True)
    r1 = check_c8_3a_3b_and_positivity()
    print("\n--- [2] #68 Exact Edge-Free alpha = u_1 Derivative Identity ---", flush=True)
    r2 = check_c8_alpha_u1_derivative_identity()
    print("\n--- [3] #69 Spark F1 M_4/Y_4 Separation & EF[5,3]_7 Lock ---", flush=True)
    r3 = check_spark_f1_m4_and_code_lock()
    elapsed = round(time.perf_counter() - t0, 2)
    out = {"elapsed_sec": elapsed, "c8_3a_3b": r1, "alpha_u1_deriv": r2, "spark_f1_m4": r3}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\n=== COMPLETE in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
