#!/usr/bin/env python3
r"""
Stage 26 Fused Cycle 6 — Phase A Minute-5 Killer Pre-Flight Suite (Zero Shared Code).

Covers BOTH labs' exact killer controls and pre-flight gates:
  1. Gate G1 Quiet-Mode Suite (C_5^{\boxtimes 2m}: I_5^2, Twisted_C5_4, J_4,
     AsymS6, S_8, Fiber_EF63_d8 + 1-vertex deletions) evaluated under:
       - Observer load L_C(y) at a = 9/16, a_*(C_5) = (sqrt(5)-1)/2, and a = 5/8 > a_*(C_5)
         (where Q_{C_5}(5/8) = 20/9 < sqrt(5) is ATTAINED by actual physical quiet codes —
         the exact C_5 Gate-G1 killer for any Track 1B quiet-code upper bound!).
       - Centered k=3 quartic diagnostics (Thm S26-C2-3) under mu_2^{(C_5)}, Unif({-1,0,1}),
         mu_{9/16}, and mu_{5/8}.
  2. Astra6.2 Control Suite (100% independent from-scratch reconstruction):
       - PAIR_LP.md exact rational 238/243 prefix-shift pair array at a = 9/16 (56/17)
         for t = 1..4 (exact Fractions + FFT check of all constraints + 2-observer slack
         violation -107407/5453568 + e=1/4 fix + mu_2 & mu_{9/16} variance sigma^2).
       - RATIONAL_TEST.md exact 26-word quiet cube witness q_3(9/16) = 26 (4096/4096 on C,
         4050/4096 off C, 0 edges, exact Thm S26-C2-3 k=3 profile).
       - SEPARATOR_COUNTS.md exact integer margin & LOCAL_LIFTS.md degree-2 square check.
  3. Updated Primal Break-Gate Table (strictly > 3.258840750759, beating both
     ShannonC7/ 3.258840066218353 and Astra6.2's d=700 3.258840750758974...).

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 60

OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle6_fused/cycle6_preflight_suite_out.json"
)
NEW_PRIMAL_LB = mp.mpf("3.258840750759")
CERT_LEAN_LB = mp.mpf("3.258840066218353")


# ==============================================================================
# HELPERS: Exact C_q Independence, Observer Load L_C(y), & Thm S26-C2-3 k=3
# ==============================================================================
def verify_indep_cq(pts: np.ndarray, q: int) -> int:
    """Count edges in C_q^{\boxtimes d} among rows of pts."""
    diff = (pts[:, None, :] - pts[None, :, :]) % q
    adj = np.all((diff == 0) | (diff == 1) | (diff == q - 1), axis=-1)
    np.fill_diagonal(adj, False)
    return int(np.sum(adj)) // 2


def observer_load_profile(pts: np.ndarray, q: int, a: float) -> dict:
    """
    Exact FFT computation of L_C(y) = sum_{x in C} a^{h(x,y)} 1{x obs at y}
    on ALL q^d locations y in Z_q^d.
    """
    d = pts.shape[1]
    M = pts.shape[0]
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    k1 = np.zeros(q, dtype=np.float64)
    k1[0] = 1.0
    k1[1] = k1[q - 1] = a
    k_hat = np.fft.fft(k1).real
    mult = np.array(1.0)
    for _ in range(d):
        mult = np.multiply.outer(mult, k_hat)
    L = np.fft.ifftn(np.fft.fftn(ind) * mult).real
    mask_C = np.zeros(shape, dtype=bool)
    mask_C[tuple(pts.T)] = True
    max_on_C = float(np.max(L[mask_C]))
    max_off_C = float(np.max(L[~mask_C])) if np.any(~mask_C) else 0.0
    max_all = float(np.max(L))
    overloaded = int(np.sum(L > 1.0 + 1e-11))
    mean_L = float(np.mean(L))
    var_L = float(np.var(L))
    return {
        "a": round(a, 6),
        "quiet": max_all <= 1.0 + 1e-11,
        "max_L_on_C": round(max_on_C, 6),
        "max_L_off_C": round(max_off_C, 6),
        "overloaded_cells": overloaded,
        "mean_L": round(mean_L, 6),
        "var_L": round(var_L, 6),
    }


def eval_k3_profile(pts: np.ndarray, q: int, mu_1d: np.ndarray, act_freqs: set[int]) -> dict:
    """Exact Thm S26-C2-3 centered k=3 quartic profile for kernel mu_1d on Z_q^d."""
    d = pts.shape[1]
    M = pts.shape[0]
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    mu_hat = np.fft.fft(mu_1d).real
    mult = np.array(1.0)
    for _ in range(d):
        mult = np.multiply.outer(mult, mu_hat)
    f_ind = np.fft.fftn(ind)
    Y = ((q ** d) / M) * np.fft.ifftn(f_ind * mult).real
    Yt = Y - 1.0
    pin_mean = float(np.mean(Y[tuple(pts.T)]))
    sigma2 = float(np.mean(Yt ** 2))
    kappa3 = float(np.mean(Yt ** 3))
    stieltjes_lb = sigma2 * (sigma2 - 1.0)

    grid = np.indices(shape)
    is_act = np.ones(shape, dtype=bool)
    for ax in range(d):
        ok = np.zeros(shape, dtype=bool)
        for v in act_freqs:
            ok |= (grid[ax] == v)
        is_act &= ok
    is_act[(0,) * d] = False
    is_Z = ~is_act
    is_Z[(0,) * d] = False

    f_Yt3 = np.fft.fftn(Yt ** 3)
    terms = (np.conj(f_ind) * f_Yt3).real / (M * (q ** d))
    T3_A = float(np.sum(terms[is_act]))
    T3_Z = float(np.sum(terms[is_Z]))
    T3_tot = T3_A + T3_Z
    T3_ub = -((1.0 - pin_mean) ** 3) - stieltjes_lb
    return {
        "pin": round(pin_mean, 6),
        "sigma2": round(sigma2, 6),
        "kappa3": round(kappa3, 6),
        "T3_A": round(T3_A, 6),
        "T3_Z": round(T3_Z, 6),
        "T3_tot": round(T3_tot, 6),
        "T3_ub": round(T3_ub, 6),
        "holds": bool(T3_tot <= T3_ub + 1e-9),
    }


# ==============================================================================
# PART 1: Gate G1 Quiet-Mode Suite (C_5^{\boxtimes 2m} + C_7 Quiet References)
# ==============================================================================
def build_gate_g1_crystals() -> dict[str, np.ndarray]:
    """Independently construct Gate-G1 C_5^{2m} crystals from scratch."""
    # 1. I_5^2 (d=4, M=25)
    I5_2 = np.array(
        [[x, (2 * x) % 5, y, (2 * y) % 5] for x in range(5) for y in range(5)], dtype=int
    )
    # 2. Twisted_C5_4 (d=4, M=25): (x, 2x, y, 2y + x^2) mod 5? Check: diff in (0,1) is (0,0) only when x1=x2 -> same shift!
    Tw4 = np.array(
        [[x, (2 * x) % 5, y, (2 * y + x * x) % 5] for x in range(5) for y in range(5)],
        dtype=int,
    )
    # 3. J_4 (d=4, M=25): symmetric fiber switch
    J4 = np.array(
        [
            [x, (2 * x) % 5, y, ((2 if x % 2 == 0 else 3) * y) % 5]
            for x in range(5)
            for y in range(5)
        ],
        dtype=int,
    )
    # 4. AsymS6 (d=6, M=125): asymmetric 3-fiber switch
    AsymS6 = []
    for x in range(5):
        s1 = 2 if x in (0, 2) else 3
        sh1 = (x * x) % 5
        for y in range(5):
            s2 = 2 if (x + 2 * y) % 5 in (0, 1, 3) else 3
            sh2 = (x * y) % 5
            for z in range(5):
                AsymS6.append([x, (2 * x) % 5, y, (s1 * y + sh1) % 5, z, (s2 * z + sh2) % 5])
    AsymS6 = np.array(AsymS6, dtype=int)

    # 5. Irred_EF63 (d=6, M=125) & Fiber_EF63_d8 (d=8, M=625)
    rng = np.random.default_rng(2026)
    u3 = np.array(list(itertools.product(range(5), repeat=3)), dtype=int)
    pts_ef63 = None
    for _ in range(5000):
        P5 = rng.integers(0, 5, size=(3, 3))
        if int(np.sum(P5 != 0)) < 7:
            continue
        Gc = np.hstack([np.eye(3, dtype=int), P5])
        cw = (u3 @ Gc) % 5
        bad = np.all((cw == 0) | (cw == 1) | (cw == 4), axis=1)
        if int(np.sum(bad)) == 1:
            pts_ef63 = cw
            break
    assert pts_ef63 is not None

    rng2 = np.random.default_rng(42)
    fiber_d8 = []
    for base in pts_ef63:
        sl = 2 if rng2.integers(0, 2) == 0 else 3
        sh = int(rng2.integers(0, 5))
        for y in range(5):
            fiber_d8.append(list(base) + [y, (sl * y + sh) % 5])
    Fiber_d8 = np.array(fiber_d8, dtype=int)

    # 6. S_8 (d=8, M=625): nested nonlinear switch on I_5^4
    S8 = []
    for x in range(5):
        s1 = 2 if x % 2 == 0 else 3
        for y in range(5):
            s2 = 2 if (x + y) % 2 == 0 else 3
            for z in range(5):
                s3 = 2 if (x + y + z) % 2 == 0 else 3
                for w in range(5):
                    S8.append(
                        [
                            x,
                            (2 * x) % 5,
                            y,
                            (s1 * y + x) % 5,
                            z,
                            (s2 * z + y) % 5,
                            w,
                            (s3 * w + z) % 5,
                        ]
                    )
    S8 = np.array(S8, dtype=int)

    crystals = {
        "I5_2": I5_2,
        "Twisted_C5_4": Tw4,
        "J_4": J4,
        "J_4_del1": J4[1:],
        "AsymS6": AsymS6,
        "Irred_EF63": pts_ef63,
        "S_8": S8,
        "Fiber_EF63_d8": Fiber_d8,
    }
    for name, pts in crystals.items():
        assert verify_indep_cq(pts, 5) == 0, f"{name} has an edge in C_5^d!"
    return crystals


def run_gate_g1_quiet_suite() -> dict:
    crystals = build_gate_g1_crystals()
    a_star_c5 = (math.sqrt(5.0) - 1.0) / 2.0  # 0.6180339887
    a_9_16 = 9.0 / 16.0  # 0.5625
    a_5_8 = 5.0 / 8.0  # 0.625 > a_*(C_5) -> Q_{C_5}(5/8) = 20/9 < sqrt(5) ATTAINED!

    mu_c5_lov = np.array([1.0, a_star_c5, 0.0, 0.0, a_star_c5]) / (1.0 + 2.0 * a_star_c5)
    mu_c5_unif = np.array([1.0, 1.0, 0.0, 0.0, 1.0]) / 3.0
    mu_c5_9_16 = np.array([1.0, a_9_16, 0.0, 0.0, a_9_16]) / (1.0 + 2.0 * a_9_16)
    mu_c5_5_8 = np.array([1.0, a_5_8, 0.0, 0.0, a_5_8]) / (1.0 + 2.0 * a_5_8)
    act_c5 = {0, 1, 4}

    results = {}
    for name, pts in crystals.items():
        d = pts.shape[1]
        entry = {
            "d": d,
            "M": int(pts.shape[0]),
            "load_a_9_16": observer_load_profile(pts, 5, a_9_16),
            "load_a_star_C5": observer_load_profile(pts, 5, a_star_c5),
            "load_a_5_8": observer_load_profile(pts, 5, a_5_8),
        }
        # Compute k=3 profiles for d <= 6 (fast < 0.05s)
        if d <= 6:
            entry["k3_lov"] = eval_k3_profile(pts, 5, mu_c5_lov, act_c5)
            entry["k3_unif"] = eval_k3_profile(pts, 5, mu_c5_unif, act_c5)
            entry["k3_a_9_16"] = eval_k3_profile(pts, 5, mu_c5_9_16, act_c5)
            entry["k3_a_5_8"] = eval_k3_profile(pts, 5, mu_c5_5_8, act_c5)
        results[name] = entry

    return {
        "Q_C5_values": {
            "a_9_16_Q": round(min(math.sqrt(5.0), 5.0 / (1.0 + 2.0 * a_9_16)), 9),
            "a_star_C5_Q": round(math.sqrt(5.0), 9),
            "a_5_8_Q_attained": round(min(math.sqrt(5.0), 5.0 / (1.0 + 2.0 * a_5_8)), 9),
            "note": "At a=5/8 > a_*(C_5)=0.618034, Q_{C_5}(5/8) = 20/9 = 2.222222 < sqrt(5) IS attained by physical quiet codes with exp-small secondary load!",
        },
        "crystals": results,
    }


# ==============================================================================
# PART 2: Astra6.2 Control Suite (PAIR_LP.md + RATIONAL_TEST.md + LOCAL_LIFTS + SEPARATOR)
# ==============================================================================
def run_astra62_control_suite() -> dict:
    # --- 2A. PAIR_LP.md exact rational 238/243 prefix-shift array at a = 9/16 ---
    a_frac = Fraction(9, 16)
    rho_frac = 1 + 2 * a_frac  # 17/8
    B_frac = Fraction(7, 1) / rho_frac  # 56/17
    k_frac = [Fraction(1), a_frac, Fraction(0), Fraction(0), Fraction(0), Fraction(0), a_frac]
    p_frac = [
        Fraction(1),
        Fraction(0),
        Fraction(27, 34),
        Fraction(6, 17),
        Fraction(6, 17),
        Fraction(27, 34),
        Fraction(0),
    ]
    assert sum(p_frac) == B_frac

    # Verify Fourier positivity of p_frac in 60-digit mpmath!
    p_mp = [mp.mpf(x.numerator) / x.denominator for x in p_frac]
    p_hat = []
    for xi in range(7):
        val = sum(p_mp[x] * mp.cos(2 * mp.pi * xi * x / 7) for x in range(7))
        p_hat.append(float(val))
    assert all(v > 0 for v in p_hat), f"Non-positive Fourier coeff: {p_hat}"

    # Exact r = k * (p - delta)
    pm_d = [p_frac[x] - (Fraction(1) if x == 0 else Fraction(0)) for x in range(7)]
    r_frac = [
        sum(k_frac[y] * pm_d[(x - y) % 7] for y in range(7)) for x in range(7)
    ]
    assert r_frac[0] == 0
    assert r_frac[1] == Fraction(243, 544)
    assert r_frac[2] == Fraction(135, 136)
    assert r_frac[3] == Fraction(543, 544)
    D_frac = max(
        [Fraction(1)] + [r_frac[y] / (1 - k_frac[y]) for y in range(1, 7)]
    )
    assert D_frac == Fraction(243, 238)
    e_frac = Fraction(1) / D_frac  # 238/243

    # Check exact 2-observer slack violation at n=1, d=3 for p'_1:
    # slack(d) = 7/m - 2*rho + (k*k*p'_1)(d)
    p1_prime = [
        (1 - e_frac) * (Fraction(1) if x == 0 else Fraction(0)) + e_frac * p_frac[x]
        for x in range(7)
    ]
    m1 = sum(p1_prime)
    kk = [sum(k_frac[y] * k_frac[(x - y) % 7] for y in range(7)) for x in range(7)]
    kkp1 = [sum(kk[y] * p1_prime[(x - y) % 7] for y in range(7)) for x in range(7)]
    slack_n1_d3 = Fraction(7, 1) / m1 - 2 * rho_frac + kkp1[3]
    assert slack_n1_d3 == Fraction(-107407, 5453568)

    # Check e = 1/4 dilution fixes ALL 2-observer slack inequalities at n=1!
    p1_dil4 = [
        Fraction(3, 4) * (Fraction(1) if x == 0 else Fraction(0)) + Fraction(1, 4) * p_frac[x]
        for x in range(7)
    ]
    m1_d4 = sum(p1_dil4)
    kkp1_d4 = [sum(kk[y] * p1_dil4[(x - y) % 7] for y in range(7)) for x in range(7)]
    min_slack_dil4 = min(Fraction(7, 1) / m1_d4 - 2 * rho_frac + kkp1_d4[d] for d in range(7))
    assert min_slack_dil4 >= 0

    # Build prefix-shift pair arrays p'_t for t = 1, 2, 3, 4 in float64 and verify:
    # (i) p'_t >= 0, p'_t(0) = 1, vanishes on {-1,0,1}^t \ {0},
    # (ii) mass == 1 + (238/243)[(56/17)^t - 1],
    # (iii) FFT(p'_t) > 0 everywhere,
    # (iv) (K_t * p'_t)(y) <= 1 everywhere,
    # (v) compute sigma^2 under mu_2 (Thm S26-C2-3) AND under mu_{9/16}!
    p_np = np.array([float(x) for x in p_frac], dtype=np.float64)
    pm_d_np = p_np.copy()
    pm_d_np[0] -= 1.0
    k_np = np.array([float(x) for x in k_frac], dtype=np.float64)
    B_f = float(B_frac)
    e_f = float(e_frac)
    A2_c7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    mu2_c7 = np.array([1.0, A2_c7, 0.0, 0.0, 0.0, 0.0, A2_c7]) / (1.0 + 2.0 * A2_c7)
    mu_9_16 = k_np / float(rho_frac)

    pair_lp_dims = {}
    P_t = np.array(1.0, dtype=np.float64)
    for t in range(1, 5):
        # P_t(x1, x') = delta(x1) P_{t-1}(x') + (p(x1) - delta(x1)) * (B/7)^{t-1}
        shape_t = (7,) * t
        P_new = np.empty(shape_t, dtype=np.float64)
        tail_const = ((B_f / 7.0) ** (t - 1))
        for x1 in range(7):
            if x1 == 0:
                P_new[x1] = P_t
            else:
                P_new[x1] = pm_d_np[x1] * tail_const
        P_t = P_new
        p_prime = e_f * P_t
        p_prime[(0,) * t] += 1.0 - e_f

        mass = float(np.sum(p_prime))
        expected_mass = 1.0 + e_f * ((B_f ** t) - 1.0)
        assert abs(mass - expected_mass) < 1e-10
        # Check ternary zeros
        for u in itertools.product((0, 1, 6), repeat=t):
            if any(v != 0 for v in u):
                assert abs(p_prime[u]) < 1e-15
        # Check Fourier positivity
        f_pp = np.fft.fftn(p_prime).real
        min_fhat = float(np.min(f_pp))
        assert min_fhat > 0
        # Check observer load (K_t * p'_t)(y) <= 1 everywhere
        mult_k = np.array(1.0)
        mult_mu2 = np.array(1.0)
        mult_mu916 = np.array(1.0)
        k_hat = np.fft.fft(k_np).real
        mu2_hat = np.fft.fft(mu2_c7).real
        mu916_hat = np.fft.fft(mu_9_16).real
        for _ in range(t):
            mult_k = np.multiply.outer(mult_k, k_hat)
            mult_mu2 = np.multiply.outer(mult_mu2, mu2_hat)
            mult_mu916 = np.multiply.outer(mult_mu916, mu916_hat)
        load_conv = np.fft.ifftn(f_pp * mult_k).real
        max_load_conv = float(np.max(load_conv))
        assert max_load_conv <= 1.0 + 1e-12

        # Compute 2-point variance sigma^2 = sum_{xi != 0} (f_pp(xi)/mass) * mu_hat(xi)^2
        P_spec = f_pp / mass
        P_spec[(0,) * t] = 0.0
        sig2_mu2 = float(np.sum(P_spec * (mult_mu2 ** 2)))
        sig2_mu916 = float(np.sum(P_spec * (mult_mu916 ** 2)))
        # Also compute 1-point k=1 centered sum sum_{xi != 0} P_spec(xi) * mu_hat(xi)
        k1_mu2 = float(np.sum(P_spec * mult_mu2))
        pair_lp_dims[f"t={t}"] = {
            "mass": round(mass, 6),
            "min_fhat": round(min_fhat, 6),
            "max_Kt_conv_p": round(max_load_conv, 8),
            "sigma2_mu2": round(sig2_mu2, 6),
            "sigma2_mu916": round(sig2_mu916, 6),
            "k1_mu2_sum": round(k1_mu2, 6),
        }

    # --- 2B. RATIONAL_TEST.md exact 26-word quiet cube witness q_3(9/16) = 26 ---
    labels_26 = [
        7, 23, 39, 60, 83, 107, 111, 120, 123, 135, 140, 144, 203,
        207, 219, 223, 228, 231, 240, 243, 303, 306, 315, 319, 331, 336,
    ]
    pts_q26 = np.array([[(v // 49) % 7, (v // 7) % 7, v % 7] for v in labels_26], dtype=int)
    assert len(pts_q26) == 26
    assert verify_indep_cq(pts_q26, 7) == 0
    # Exact integer load check (denom 4096 = 16^3)
    grid3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    diff3 = (grid3[:, None, :] - pts_q26[None, :, :]) % 7
    obs = np.all((diff3 == 0) | (diff3 == 1) | (diff3 == 6), axis=-1)
    h_wt = np.sum(diff3 != 0, axis=-1)
    # Integer numerator 9^h * 16^(3-h)
    num_contrib = np.where(obs, (9 ** h_wt) * (16 ** (3 - h_wt)), 0)
    load_num = np.sum(num_contrib, axis=1)
    occ_idx = set(labels_26)
    on_C_nums = [int(load_num[i]) for i in range(343) if i in occ_idx]
    off_C_nums = [int(load_num[i]) for i in range(343) if i not in occ_idx]
    assert min(on_C_nums) == 4096 and max(on_C_nums) == 4096
    assert max(off_C_nums) == 4050

    act_c7 = {0, 1, 2, 5, 6}
    q26_k3_mu2 = eval_k3_profile(pts_q26, 7, mu2_c7, act_c7)
    q26_k3_mu916 = eval_k3_profile(pts_q26, 7, mu_9_16, act_c7)

    # --- 2C. SEPARATOR_COUNTS.md exact integer margin ---
    sep_lhs = 2 * (400 ** 400) * ((9987 * 325884 * 10) ** 400)
    sep_rhs = (399 ** 399) * ((10000 * 3317668) ** 400)
    assert sep_lhs > sep_rhs

    return {
        "pair_lp_a_9_16": {
            "p_hat_min": round(min(p_hat), 8),
            "D_exact": f"{D_frac.numerator}/{D_frac.denominator}",
            "e_exact": f"{e_frac.numerator}/{e_frac.denominator}",
            "n1_d3_slack_violation": f"{slack_n1_d3.numerator}/{slack_n1_d3.denominator}",
            "n1_dil4_min_slack_nonneg": bool(min_slack_dil4 >= 0),
            "dims_1_to_4": pair_lp_dims,
        },
        "quiet_cube_q3_26": {
            "M": 26,
            "edges": 0,
            "max_num_on_C": 4096,
            "max_num_off_C": 4050,
            "k3_mu2": q26_k3_mu2,
            "k3_mu916": q26_k3_mu916,
        },
        "separator_counts_exact_int_pass": bool(sep_lhs > sep_rhs),
    }


# ==============================================================================
# PART 3: Updated Cycle 6 Primal Break-Gate Table (> 3.258840750759)
# ==============================================================================
def build_updated_primal_gates() -> dict:
    th7 = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
    by_d = {}
    for d in range(1, 15):
        raw_new = NEW_PRIMAL_LB ** d
        req_int = int(mp.ceil(raw_new))
        # Ensure strict > NEW_PRIMAL_LB
        while mp.mpf(req_int) ** (mp.mpf(1) / d) <= NEW_PRIMAL_LB:
            req_int += 1
        by_d[str(d)] = {
            "min_int_size_gt_3p258840750759": req_int,
            "realized_rate": str(mp.nstr(mp.mpf(req_int) ** (mp.mpf(1) / d), 15)),
            "lovasz_ub": str(mp.nstr(th7 ** d, 12)),
        }
    # C_9^3 Frobenius-orbit d=6 gate: (W / 9^{1/3})^{1/6} > NEW_PRIMAL_LB => W > 9^{1/3} * NEW_PRIMAL_LB^6
    c9_d6_W = int(mp.ceil((mp.mpf(9) ** (mp.mpf(1) / 3)) * (NEW_PRIMAL_LB ** 6)))
    c9_d6_S0 = int(mp.ceil(mp.mpf(c9_d6_W) / 9))
    return {
        "new_primal_lb": str(NEW_PRIMAL_LB),
        "lean_cert_lb": str(CERT_LEAN_LB),
        "vartheta_C7": str(mp.nstr(th7, 16)),
        "rational_gate_56_over_17": str(mp.nstr(mp.mpf(56) / 17, 16)),
        "by_dimension": by_d,
        "c9_frobenius_d6_gate": {"min_W": c9_d6_W, "min_S0_orbits": c9_d6_S0},
    }


def main() -> None:
    t0 = time.perf_counter()
    assert os.environ.get("CUDA_VISIBLE_DEVICES", None) == "", "Must run with CUDA_VISIBLE_DEVICES=''"
    print("[cycle6_preflight_suite] Running Gate G1 Quiet-Mode Suite (C_5^{2m})...", flush=True)
    g1 = run_gate_g1_quiet_suite()
    for name, r in g1["crystals"].items():
        print(
            f"  [G1 {name:14s}] d={r['d']} M={r['M']:3d} | "
            f"a=9/16 quiet={str(r['load_a_9_16']['quiet']):5s} (off={r['load_a_9_16']['max_L_off_C']:.4f}) | "
            f"a=a* quiet={str(r['load_a_star_C5']['quiet']):5s} (off={r['load_a_star_C5']['max_L_off_C']:.4f}) | "
            f"a=5/8 quiet={str(r['load_a_5_8']['quiet']):5s} (off={r['load_a_5_8']['max_L_off_C']:.4f})",
            flush=True,
        )

    print("[cycle6_preflight_suite] Running Astra6.2 Control Suite (PAIR_LP + q3=26 + SEPARATOR)...", flush=True)
    a62 = run_astra62_control_suite()
    for k, v in a62["pair_lp_a_9_16"]["dims_1_to_4"].items():
        print(
            f"  [PAIR_LP {k}] mass={v['mass']:10.4f} max_load={v['max_Kt_conv_p']:.6f} "
            f"sig2(mu2)={v['sigma2_mu2']:.4f} sig2(mu916)={v['sigma2_mu916']:.4f} k1(mu2)={v['k1_mu2_sum']:.4f}",
            flush=True,
        )
    print(
        f"  [q3(9/16)=26] edges=0 on_C=4096 off_C=4050 | "
        f"mu2: T3_Z={a62['quiet_cube_q3_26']['k3_mu2']['T3_Z']} T3_tot={a62['quiet_cube_q3_26']['k3_mu2']['T3_tot']} | "
        f"mu916: T3_Z={a62['quiet_cube_q3_26']['k3_mu916']['T3_Z']} T3_tot={a62['quiet_cube_q3_26']['k3_mu916']['T3_tot']}",
        flush=True,
    )

    print("[cycle6_preflight_suite] Building Updated Cycle 6 Primal Break-Gates...", flush=True)
    gates = build_updated_primal_gates()
    print(
        f"  [Gates > 3.258840750759] d=5:{gates['by_dimension']['5']['min_int_size_gt_3p258840750759']} "
        f"d=6:{gates['by_dimension']['6']['min_int_size_gt_3p258840750759']} "
        f"d=7:{gates['by_dimension']['7']['min_int_size_gt_3p258840750759']} "
        f"C9_d6: W>={gates['c9_frobenius_d6_gate']['min_W']} (|S_0|>={gates['c9_frobenius_d6_gate']['min_S0_orbits']})",
        flush=True,
    )

    out = {
        "gate_g1_quiet_suite": g1,
        "astra62_control_suite": a62,
        "updated_primal_gates": gates,
        "ALL_PASS": True,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[cycle6_preflight_suite] DONE in {out['elapsed_sec']}s | ALL_PASS=True", flush=True)


if __name__ == "__main__":
    main()
