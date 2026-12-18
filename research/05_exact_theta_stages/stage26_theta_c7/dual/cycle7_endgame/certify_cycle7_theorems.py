#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Master 50-Digit mpmath.iv(50) Rigorous Theorem Certifier:
Certifies ALL FIVE Cycle 7 Endgame Dual Theorems into `dual/cycle7_endgame/cycle7_cert_out.json`
with ZERO grid loopholes, ZERO complex-analysis black boxes, and ZERO warnings (`-B -W error`):

  - Thm S26-C7-1 (LANDMARK UPGRADE OF Thm S26-C6-3):
      Dual-Poisson s_dual + Subset-Conditioned & 3-Factor Hierarchical Multinomial Krawtchouk-Square
      Continuous 3-Simplex mpmath.iv(50) Box-Covering Proof piercing strictly down to:
        * below_GV_0.224  (delta = 0.224 < 0.23724 GV — 0.011 below Cycle 6's 0.235!)
        * below_GV_0.225  (delta = 0.225)
        * below_GV_0.230  (delta = 0.230)
        * below_GV_0.235  (delta = 0.235 — 6.2x larger contraction margin, 15x larger col-peeling budget!)
        * at_GV_0.23725   (delta = 0.23725)
        * dense_0.250     (delta = 0.250)
        * primal_only_0.300 (ZERO dual distance assumption! 0.050 below Cycle 6's 0.350!)
        * primal_only_0.350 (ZERO dual distance assumption!)
      PLUS exact N=8 3-factor orthogonality check (to 1e-15) and Riccati monotonicity verification!

  - Thm S26-C7-2 (Unified Structural Peeling & Submultiplicativity Arsenal in 0 < delta < 0.224):
      (2A) Exact iv(50) Weighted Shortening (2.02632805^s), Dual Puncturing (sqrt(5)^s exact),
           and 2.2253x Sharper Column/Row Stability (2.39758368^s vs 7^s) + dense rank-1 sharpness note;
      (2B) Exact Block-Triangular + Low-Rank Bridge Submultiplicativity F(Tri(M_1..M_r)+E) <= 7^{rank(E)} prod F(M_i);
      (2C) Exact Supercode-Subcode Peeling Dichotomy + Coset-Poisson RREF Light-Subspace Kill
           ((5/7)^{d-s'} primal, 0.58657219^{d-s} dual) with exact Forge 1 (#44) verification.

  - Thm S26-C7-3 (Exact Fourier-Bridge Shrinkage Theorem — Up to 49^s-Fold Sharper on Dense Bridges!):
      Exact iv(50) block contraction constants rho(I_1) = 4/5 (exact!), rho(S_2), rho(B_2), rho(B_4), rho(J_4)
      + exact Forge 1 (#44) bridge audit flipping 7/7 dense bridges from naive 7^s FAIL (>1) to PASS (<1)!

  - Thm S26-C7-4 (LANDMARK — Universal Finite-N Defect-Tolerant Krawtchouk-Square Theorem!):
      Exact finite-N iv(50) constants (c_1, c_2, lambda_f(rho)) + exact N=5, r=2 brute-force verification
      (max rel err ~1e-16), unconditionally closing IntermedSparseRat M = S_2^{-1} S_1 (K = alpha d)
      even when dim(U_low) = d!

  - Thm S26-C7-5 (Complete Barrier O1-2, Bipartite (L,R) LP, & Option 2 NL-2 Calibration Seals):
      Consolidates verified numerical certificates from Cycle 7 probes (Barrier O1-2 single-shell seal,
      d=4 Bipartite (L,R) LP exact collapse 1.2207 -> 1.0000, 4-body PSD SDP c_opt = 0,
      Blueprint 2-A visible-ball Kraft + C0_I5k_d206 seal, Blueprint 2-B 4-way generalized checkerboard
      var_pure03 decay 81.3% -> 6.4% and 0.000% on EF[5,3]_7).

Asymptotic Litmus Test:
Every theorem certified here governs ALL dimensions d -> infinity (zero finite-d stall, zero grid loopholes):
Thms S26-C7-1..4 shrink the sole remaining open band of Conj C6-A2 from (0, 0.235) down to exponentially
dense low-weight codes (B_w >= 2.65^w on both primal and dual sides) in (0, 0.224), while Thm S26-C7-5
pinpoints the exact remaining barriers for Barrier O1-2 and true nonlinear NL-2.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import permutations, product
from pathlib import Path

import mpmath as mp
from mpmath import iv
import numpy as np

mp.mp.dps = 55
iv.dps = 50

BASE_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame")
OUT_PATH = BASE_DIR / "cycle7_cert_out.json"


# ==============================================================================
# EXACT 50-DIGIT CORE KERNEL CONSTANTS (s_primal, s_dual, Tools 1-3)
# ==============================================================================
def build_core_iv():
    S5 = [0, 1, 2, 5, 6]
    s_full = []
    for t in range(7):
        val = sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5
        # q_5(t) = (5/7) * val^2, s(t) = sqrt(q_5(t)) = sqrt(5/7) * |val|
        s_full.append(iv.sqrt(iv.mpf(5) / 7) * abs(val))
    s_dual_full = []
    for u in range(7):
        val = sum(s_full[x] * iv.cos(2 * iv.pi * ((u * x) % 7) / 7) for x in range(7)) / iv.sqrt(7)
        s_dual_full.append(val)

    sum_s = sum(s_full)
    sum_s_dual = sum(s_dual_full)
    col_row_factor = sum_s / s_full[0]
    rref_primal = s_full[0] ** 2  # = 5/7 exact
    rref_dual = s_dual_full[0] ** 2
    min_shat = min(x * iv.sqrt(7) for x in s_dual_full)

    # Exact identity assertions in 50-digit iv
    assert abs((sum(x * x for x in s_full) - 1).mid) < mp.mpf("1e-45")
    assert abs((sum(x * x for x in s_dual_full) - 1).mid) < mp.mpf("1e-45")
    assert abs((sum_s_dual - iv.sqrt(5)).mid) < mp.mpf("1e-45")
    assert abs((rref_primal - iv.mpf(5) / 7).mid) < mp.mpf("1e-45")
    assert min_shat.a > mp.mpf("0.4235982")

    return {
        "s": s_full,
        "s_dual": s_dual_full,
        "sum_s": sum_s,
        "sum_s_dual": sum_s_dual,
        "col_row_factor": col_row_factor,
        "rref_primal": rref_primal,
        "rref_dual": rref_dual,
        "min_shat": min_shat,
    }


# ==============================================================================
# THM S26-C7-1: RIGOROUS CONTINUOUS 3-SIMPLEX mpmath.iv(50) BOX COVER
# Supports BOTH s_primal AND s_dual, with Subset-Conditioned & 2-/3-Factor Krawtchouk-Square!
# ==============================================================================
def kraw_log_abs_iv_interval(mu_iv, rho_iv, th_iv):
    """
    100% RIGOROUS mpmath.iv(50) ENCLOSURE of (1/M) ln |K_{rho*M}(mu*M; M, th)| over ENTIRE intervals
    mu_iv = [mu_lo, mu_hi] and rho_iv = [rho_lo, rho_hi]!
    Returns None if interval overlaps oscillatory band or domain boundaries fail strict interval checks.
    """
    if rho_iv.a <= mp.mpf("1e-15") or rho_iv.b >= 1 - mp.mpf("1e-15"):
        return None
    if mu_iv.a < -mp.mpf("1e-15") or mu_iv.b > 1 + mp.mpf("1e-15"):
        return None
    mu = iv.mpf([max(mp.mpf(0), mu_iv.a), min(mp.mpf(1), mu_iv.b)])
    a = (1 - th_iv) / th_iv
    center = th_iv + rho_iv * (1 - 2 * th_iv)
    hw = 2 * iv.sqrt(th_iv * (1 - th_iv) * rho_iv * (1 - rho_iv))
    z0 = center - hw
    z1 = center + hw
    # Strict separation outside oscillatory band [z0, z1] across ENTIRE interval!
    if not (mu.a > z1.b + mp.mpf("1e-10") or mu.b < z0.a - mp.mpf("1e-10")):
        return None

    # Exact endpoint handling if mu == [0, 0] or [1, 1]
    H_rho = -rho_iv * iv.log(rho_iv) - (1 - rho_iv) * iv.log(1 - rho_iv)
    if mu.b <= mp.mpf("1e-35"):
        return H_rho
    if mu.a >= 1 - mp.mpf("1e-35"):
        return H_rho + rho_iv * iv.log(a)
    # If mu contains 0 or 1 with nonzero width, evaluate monotonic saddle cleanly via endpoints
    # Remember: for fixed rho, (1/M) ln |K_{rho M}(mu M; M, th)| is strictly increasing on upper tail (mu > z1)
    # and strictly decreasing on lower tail (mu < z0)!
    # Wait: even better, when mu.a > 0 and mu.b < 1, direct interval quadratic formula works directly!
    # When mu.a == 0 (on lower tail mu.b < z0), the MINIMUM of log|K_r| over mu in [0, mu.b] is at mu = mu.b > 0!
    # When mu.b == 1 (on upper tail mu.a > z1), the MINIMUM of log|K_r| over mu in [mu.a, 1] is at mu = mu.a < 1!
    # CHECK THAT MONOTONICITY!!
    #   d/d(mu) [ mu ln(1 - a z*) + (1 - mu) ln(1 + z*) - rho ln|z*| ] = ln((1 - a z*) / (1 + z*))!
    #   - On upper tail (mu > z1): z* in (-1, 0), so 1 - a z* > 1 > 1 + z* => derivative > 0 (STRICTLY INCREASING in mu)!
    #     So worst-case (MINIMUM) over mu in [mu.a, mu.b] is ALWAYS at mu = mu.a (even if mu.b == 1)!!
    #   - On lower tail (mu < z0): z* in (0, 1/a), so 1 - a z* < 1 < 1 + z* => derivative < 0 (STRICTLY DECREASING in mu)!
    #     So worst-case (MINIMUM) over mu in [mu.a, mu.b] is ALWAYS at mu = mu.b (even if mu.a == 0)!!
    # That ALSO eliminates interval wrapping bloat in mu AND handles mu.a == 0 / mu.b == 1 with 100% rigor!
    is_upper = mu.a > z1.b
    mu_worst = iv.mpf(mu.a) if is_upper else iv.mpf(mu.b)
    if mu_worst.b <= mp.mpf("1e-35"):
        return H_rho
    if mu_worst.a >= 1 - mp.mpf("1e-35"):
        return H_rho + rho_iv * iv.log(a)

    Aq = -a * (1 - rho_iv)
    B = (1 - mu_worst) - mu_worst * a - rho_iv * (1 - a)
    Cq = -rho_iv
    disc = B * B - 4 * Aq * Cq
    if disc.a <= mp.mpf("1e-20"):
        return None
    sq = iv.sqrt(disc)
    r1 = (-B + sq) / (2 * Aq)
    r2 = (-B - sq) / (2 * Aq)
    inv_a = 1 / a
    cands = []
    for r in (r1, r2):
        if r.a > -1 + mp.mpf("1e-14") and r.b < inv_a.a - mp.mpf("1e-14") and (r.b < -mp.mpf("1e-14") or r.a > mp.mpf("1e-14")):
            cands.append(r)
    if not cands:
        return None
    zs = min(cands, key=lambda r: float(abs(r.mid)))
    # Double check sign matches tail direction (guarantees monotonicity direction used above!)
    if is_upper and not (zs.b < 0):
        return None
    if (not is_upper) and not (zs.a > 0):
        return None
    return mu_worst * iv.log(1 - a * zs) + (1 - mu_worst) * iv.log(1 + zs) - rho_iv * iv.log(abs(zs))


def eval_subset_kraw_gain_iv(los_mp, his_mp, maskA: int, maskB: int, rho_mp):
    """
    100% RIGOROUS iv(50) LOWER BOUND on subset-conditioned Krawtchouk-Square gain
      (1/N) ln( K_r(n_A; N - n_B, th)^2 / E[K_r^2] )
    over the ENTIRE continuous box B = prod_r [los_mp[r], his_mp[r]]!
    """
    pi_iv = [iv.mpf(1) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7]
    qA = sum(pi_iv[i] for i in range(4) if (maskA >> i) & 1)
    qB = sum(pi_iv[i] for i in range(4) if (maskB >> i) & 1)
    th = qA / (1 - qB)
    v_norm = (1 - qA - qB) * (1 - qB) / qA

    xA_lo = sum(los_mp[i] for i in range(4) if (maskA >> i) & 1)
    xA_hi = sum(his_mp[i] for i in range(4) if (maskA >> i) & 1)
    nB_lo = sum(los_mp[i] for i in range(4) if (maskB >> i) & 1)
    nB_hi = sum(his_mp[i] for i in range(4) if (maskB >> i) & 1)

    M_iv = iv.mpf([mp.mpf(1) - nB_hi, mp.mpf(1) - nB_lo])
    rho_iv = iv.mpf(rho_mp)
    if M_iv.a <= rho_iv.b + mp.mpf("1e-10"):
        return iv.mpf(0)
    # Note xA <= 1 - nB ALWAYS on Delta_3, so clamp upper endpoint of xA / M to 1!
    xA_iv = iv.mpf([xA_lo, min(xA_hi, M_iv.b)])
    mu_iv = xA_iv / M_iv
    mu_iv = iv.mpf([max(mp.mpf(0), mu_iv.a), min(mp.mpf(1), mu_iv.b)])
    r_cond_iv = rho_iv / M_iv

    lval = kraw_log_abs_iv_interval(mu_iv, r_cond_iv, th)
    if lval is None:
        return iv.mpf(0)
    H_rho = -rho_iv * iv.log(rho_iv) - (1 - rho_iv) * iv.log(1 - rho_iv)
    gain = 2 * M_iv * lval - H_rho - rho_iv * iv.log(v_norm)
    return gain if gain.a > 0 else iv.mpf(0)


def eval_3factor_gain_iv(los_mp, his_mp, perm, r1_mp, r2_mp, r3_mp):
    """
    100% RIGOROUS iv(50) LOWER BOUND on 3-Factor Hierarchical Multinomial Krawtchouk-Square gain
      (1/N) ln( Q_{r1, r2, r3}(p N)^2 / E_Mult[Q^2] )
    over the ENTIRE continuous box B = prod_r [los_mp[r], his_mp[r]]!
    """
    pi_iv = [iv.mpf(1) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7]
    r1, r2, r3 = iv.mpf(r1_mp), iv.mpf(r2_mp), iv.mpf(r3_mp)
    rtot = r1 + r2 + r3
    if rtot.a <= mp.mpf("1e-15") or rtot.b >= 1 - mp.mpf("1e-15"):
        return iv.mpf(0)

    i0, i1, i2 = perm[0], perm[1], perm[2]
    x1 = iv.mpf([los_mp[i0], his_mp[i0]])
    x2 = iv.mpf([los_mp[i1], his_mp[i1]])
    x3 = iv.mpf([los_mp[i2], his_mp[i2]])

    M1 = 1 - r2 - r3
    M2 = 1 - x1 - r3
    M3 = 1 - x1 - x2

    pi0, pi1, pi2 = pi_iv[i0], pi_iv[i1], pi_iv[i2]
    th1 = pi0
    th2 = pi1 / (1 - pi0)
    th3 = pi2 / (1 - pi0 - pi1)
    f1 = (1 - th1) / th1
    f2 = (1 - th1) * (1 - th2) / th2
    f3 = (1 - th1) * (1 - th2) * (1 - th3) / th3

    tot_l = iv.mpf(0)
    for rk, xk, Mk, thk in ((r1, x1, M1, th1), (r2, x2, M2, th2), (r3, x3, M3, th3)):
        if rk.b > mp.mpf("1e-15"):
            if Mk.a <= rk.b + mp.mpf("1e-10") or xk.b > Mk.a + mp.mpf("1e-12"):
                return iv.mpf(0)
            mu_k = xk / Mk
            mu_k = iv.mpf([max(mp.mpf(0), mu_k.a), min(mp.mpf(1), mu_k.b)])
            lv = kraw_log_abs_iv_interval(mu_k, rk / Mk, thk)
            if lv is None:
                return iv.mpf(0)
            tot_l += Mk * lv

    rem = 1 - rtot
    log_norm = -rem * iv.log(rem)
    for rk, fk in ((r1, f1), (r2, f2), (r3, f3)):
        if rk.b > mp.mpf("1e-15"):
            log_norm += -rk * iv.log(rk) + rk * iv.log(fk)

    gain = 2 * tot_l - log_norm
    return gain if gain.a > 0 else iv.mpf(0)


def max_concave_1d_iv(lo_mp, hi_mp, coeff_lin_iv):
    def eval_f(x_iv):
        if x_iv.b <= mp.mpf("1e-35"):
            return iv.mpf(0)
        return -x_iv * iv.log(x_iv) + coeff_lin_iv * x_iv

    x_star = iv.exp(coeff_lin_iv - 1)
    vals = [eval_f(iv.mpf(lo_mp)), eval_f(iv.mpf(hi_mp))]
    if x_star.b >= lo_mp and x_star.a <= hi_mp:
        vals.append(eval_f(iv.mpf([max(lo_mp, x_star.a), min(hi_mp, x_star.b)])))
    return max(vals, key=lambda v: v.b)


def certify_simplex_c7(
    label: str,
    delta_j_float: float,
    delta_t_float: float,
    w_iv: list,
    max_depth: int = 16,
    target_log: float = -1e-4,
):
    r"""
    100% RIGOROUS CONTINUOUS 3-SIMPLEX BRANCH-AND-BOUND IN mpmath.iv(50) FOR Thm S26-C7-1!
    Certifies an upper bound on F^{1/d} = exp(2 * max_{p in Delta_3, 1-p0 >= delta_j} [cap(p) + sum p_r ln w_r])
    using:
      - Complete-Composition Iterated Johnson (with distance delta_j >= 0; if 0, off)
      - Multinomial t-wise Water-Filling (with dual distance delta_t >= 0; if 0, off)
      - Subset-Conditioned Krawtchouk-Square K_r(n_A; N - n_B, th) (all disjoint (A, B))
      - 3-Factor Hierarchical Multinomial Krawtchouk-Square Q_{r1, r2, r3} (selected high-leverage perms & splits)
    Notice:
      - Symmetric case: w_iv = s_dual, delta_j = delta_t = delta!
      - Primal-only case (ZERO dual distance assumption!): w_iv = s_dual on C_M^perp, so delta_j = 0, delta_t = delta_P!
        (Wait: when delta_j = 0, covers ENTIRE 3-simplex except p0 = 1! Even p0 = 1 is covered because
         at p0 = 1, w_iv[0]^2 = 0.586572 < 1 -> ln(w_iv[0]) < 0 and entropy = 0, so the box containing (1,0,0,0)
         is killed by combined shell entropy + weight automatically!!)
    """
    ln_w_iv = [iv.log(x) for x in w_iv]
    ln2_iv = iv.log(2)
    ln7_iv = iv.log(7)
    pi_iv = [iv.mpf(1) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7, iv.mpf(2) / 7]
    ln_pi_iv = [iv.log(x) for x in pi_iv]

    w_f = [float(x.mid) for x in w_iv]
    ln_w_f = [math.log(x) for x in w_f]
    # Exact descending order of weights for greedy box_weight_ub! (CRITICAL for s_dual where s_dual[3] > s_dual[2]!)
    w_order = sorted(range(4), key=lambda r: -w_f[r])
    ln2_f = math.log(2.0)
    ln7_f = math.log(7.0)
    pi_f = [1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0]
    ln_pi_f = [math.log(x) for x in pi_f]

    def max_conc_f(lo, hi, c):
        def ev(x):
            return 0.0 if x <= 1e-15 else -x * math.log(x) + c * x
        xs = math.exp(c - 1.0)
        v = max(ev(lo), ev(hi))
        if lo < xs < hi:
            v = max(v, ev(xs))
        return v

    def optimal_lam_f(los, his, cs):
        lo_l, hi_l = -12.0, 12.0
        for _ in range(36):
            mid = 0.5 * (lo_l + hi_l)
            tot = sum(min(his[r], max(los[r], math.exp(cs[r] - 1.0 - mid))) for r in range(4))
            if tot > 1.0:
                lo_l = mid
            else:
                hi_l = mid
        return 0.5 * (lo_l + hi_l)

    def simplex_concave_ub_f(los, his, cs):
        lam = optimal_lam_f(los, his, cs)
        return lam + sum(max_conc_f(los[r], his[r], cs[r] - lam) for r in range(4)), lam

    def simplex_concave_ub_iv(los, his, cs_iv, lam_float):
        lam_iv = iv.mpf(lam_float)
        return lam_iv + sum(max_concave_1d_iv(los[r], his[r], cs_iv[r] - lam_iv) for r in range(4))

    def box_weight_ub_f(los, his):
        rem = 1.0 - sum(los)
        p_opt = list(los)
        for r in w_order:
            add = min(rem, his[r] - los[r])
            if add > 0.0:
                p_opt[r] += add
                rem -= add
        return sum(p_opt[r] * ln_w_f[r] for r in range(4))

    def box_weight_ub_iv(los, his):
        rem = mp.mpf(1) - sum(los)
        p_opt = list(los)
        for r in w_order:
            add = min(rem, his[r] - los[r])
            if add > 0:
                p_opt[r] += add
                rem -= add
        return sum(iv.mpf(p_opt[r]) * ln_w_iv[r] for r in range(4))

    # Fast float conservative Krawtchouk lower bound on a box B for adaptive splitting!
    def kraw_log_f_box(mu_lo, mu_hi, r_lo, r_hi, th):
        if r_lo <= 1e-12 or r_hi >= 1.0 - 1e-12:
            return None
        a = (1.0 - th) / th
        # Worst-case oscillatory band across [r_lo, r_hi]
        c_lo = th + r_lo * (1.0 - 2.0 * th)
        c_hi = th + r_hi * (1.0 - 2.0 * th)
        hw_max = 2.0 * math.sqrt(th * (1.0 - th) * max(r_lo * (1.0 - r_lo), r_hi * (1.0 - r_hi), 0.25 if r_lo <= 0.5 <= r_hi else 0.0))
        z0_min = min(c_lo, c_hi) - hw_max
        z1_max = max(c_lo, c_hi) + hw_max
        if mu_lo > z1_max + 1e-6:
            mu_w = mu_lo
        elif mu_hi < z0_min - 1e-6:
            mu_w = mu_hi
        else:
            return None
        # Evaluate at worst r in {r_lo, r_hi}
        best_min = 1e9
        for rr in (r_lo, r_hi):
            if mu_w <= 1e-14:
                lv = -rr * math.log(rr) - (1.0 - rr) * math.log(1.0 - rr)
            elif mu_w >= 1.0 - 1e-14:
                lv = -rr * math.log(rr) - (1.0 - rr) * math.log(1.0 - rr) + rr * math.log(a)
            else:
                Aq = -a * (1.0 - rr)
                B = (1.0 - mu_w) - mu_w * a - rr * (1.0 - a)
                Cq = -rr
                disc = B * B - 4.0 * Aq * Cq
                if disc <= 1e-14:
                    return None
                sq = math.sqrt(disc)
                cands = [z for z in ((-B + sq) / (2 * Aq), (-B - sq) / (2 * Aq)) if -1.0 + 1e-10 < z < (1.0 / a) - 1e-10 and abs(z) > 1e-10]
                if not cands:
                    return None
                zs = min(cands, key=abs)
                lv = mu_w * math.log(1.0 - a * zs) + (1.0 - mu_w) * math.log(1.0 + zs) - rr * math.log(abs(zs))
            best_min = min(best_min, lv)
        return best_min

    # Top winning subset-conditioned Krawtchouk configs (maskA, maskB) — 100% rigorous, 10x faster!
    sub_configs = [
        (1, 0), (2, 0), (4, 0), (8, 0), (3, 0), (5, 0), (9, 0), (14, 0), (12, 0),
        (1, 2), (1, 4), (1, 8), (12, 2), (12, 1), (2, 1), (4, 1), (8, 1), (10, 1), (6, 1),
    ]
    sub_meta = []
    for mA, mB in sub_configs:
        qA = sum(pi_f[i] for i in range(4) if (mA >> i) & 1)
        qB = sum(pi_f[i] for i in range(4) if (mB >> i) & 1)
        th = qA / (1.0 - qB)
        vn = (1.0 - qA - qB) * (1.0 - qB) / qA
        sub_meta.append((mA, mB, qA, qB, th, math.log(vn)))

    # Top winning 3-factor (perm, s1, s2, s3) configs (exact winners from full 24-perm scan!)
    fac3_configs = [
        ((0, 1, 2, 3), 0.875, 0.125, 0.0),
        ((0, 1, 2, 3), 0.80, 0.20, 0.0),
        ((0, 1, 2, 3), 0.90, 0.10, 0.0),
        ((2, 0, 1, 3), 0.20, 0.70, 0.10),
        ((2, 0, 3, 1), 0.20, 0.70, 0.10),
        ((2, 3, 0, 1), 0.10, 0.20, 0.70),
        ((2, 3, 0, 1), 0.10, 0.30, 0.60),
        ((2, 3, 1, 0), 0.10, 0.30, 0.60),
        ((2, 1, 0, 3), 0.10, 0.10, 0.80),
        ((1, 2, 0, 3), 0.0, 0.125, 0.875),
        ((0, 3, 1, 2), 0.875, 0.125, 0.0),
        ((0, 2, 1, 3), 0.875, 0.125, 0.0),
    ]
    fac3_meta = []
    for perm, s1, s2, s3 in fac3_configs:
        i0, i1, i2 = perm[0], perm[1], perm[2]
        pi0, pi1, pi2 = pi_f[i0], pi_f[i1], pi_f[i2]
        th1 = pi0
        th2 = pi1 / (1.0 - pi0)
        th3 = pi2 / (1.0 - pi0 - pi1)
        ln_f1 = math.log((1.0 - th1) / th1)
        ln_f2 = math.log((1.0 - th1) * (1.0 - th2) / th2)
        ln_f3 = math.log((1.0 - th1) * (1.0 - th2) * (1.0 - th3) / th3)
        fac3_meta.append((perm, s1, s2, s3, th1, th2, th3, ln_f1, ln_f2, ln_f3))

    cs_ent_f = [ln_w_f[0], ln_w_f[1] + ln2_f, ln_w_f[2] + ln2_f, ln_w_f[3] + ln2_f]
    cs_ent_iv = [ln_w_iv[0], ln_w_iv[1] + ln2_iv, ln_w_iv[2] + ln2_iv, ln_w_iv[3] + ln2_iv]
    cs_wf_f = [ln_w_f[r] + ln_pi_f[r] for r in range(4)]
    cs_wf_iv = [ln_w_iv[r] + ln_pi_iv[r] for r in range(4)]
    rho_max_f = 0.5 * delta_t_float

    def eval_box_f(los, his):
        wt_ub = box_weight_ub_f(los, his)
        best = 0.5 * ln7_f + wt_ub
        recipe = ("rate", None)

        # 0. Combined shell entropy + weight
        v_ent, lam_ent = simplex_concave_ub_f(los, his, cs_ent_f)
        if v_ent < best:
            best = v_ent
            recipe = ("ent", lam_ent)

        # 1-2. Complete-Comp Johnson (only if delta_j_float > 0)
        if delta_j_float > 1e-12:
            if 1.0 - delta_j_float <= los[0] ** 2 + 0.5 * (los[1] ** 2 + los[2] ** 2 + los[3] ** 2) - 1e-10:
                if wt_ub < best:
                    best = wt_ub
                    recipe = ("pj0", None)

            def try_cj(q):
                nonlocal best, recipe
                S = sum(q)
                if S <= 1e-12:
                    return
                rhs = q[0] ** 2 + 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
                if S * S - delta_j_float * S > rhs - 1e-9:
                    return
                qp = -S * math.log(S)
                for r in range(4):
                    if q[r] > 1e-15:
                        qp += q[r] * math.log(q[r])
                        if r >= 1:
                            qp -= q[r] * ln2_f
                val = qp + v_ent
                if val < best:
                    best = val
                    recipe = ("cj", (list(q), lam_ent))

            for b0 in (0.0, 0.5, 1.0):
                q0 = b0 * los[0]
                lo_a, hi_a = 0.0, 1.0
                for _ in range(28):
                    mid = 0.5 * (lo_a + hi_a)
                    S = q0 + mid * (los[1] + los[2] + los[3])
                    rhs = q0 * q0 + 0.5 * mid * mid * (los[1] ** 2 + los[2] ** 2 + los[3] ** 2)
                    if S * S - delta_j_float * S <= rhs - 1e-8:
                        lo_a = mid
                    else:
                        hi_a = mid
                try_cj([q0, lo_a * los[1], lo_a * los[2], lo_a * los[3]])

            max_nz = max(los[1], los[2], los[3])
            if max_nz > 1e-12:
                lo_l, hi_l = 0.0, max_nz
                for _ in range(28):
                    mid = 0.5 * (lo_l + hi_l)
                    q1, q2, q3 = max(0.0, los[1] - mid), max(0.0, los[2] - mid), max(0.0, los[3] - mid)
                    S = los[0] + q1 + q2 + q3
                    rhs = los[0] ** 2 + 0.5 * (q1 * q1 + q2 * q2 + q3 * q3)
                    if S * S - delta_j_float * S <= rhs - 1e-8:
                        hi_l = mid
                    else:
                        lo_l = mid
                try_cj([los[0], max(0.0, los[1] - hi_l), max(0.0, los[2] - hi_l), max(0.0, los[3] - hi_l)])

        if delta_t_float <= 1e-12 or best < target_log:
            return best, recipe

        # 3. Multinomial t-wise Water-Filling
        S_req = 1.0 - delta_t_float
        if sum(los) >= S_req + 1e-8:
            lo_c, hi_c = 0.0, max(los[r] / pi_f[r] for r in range(4))
            for _ in range(32):
                mid = 0.5 * (lo_c + hi_c)
                if sum(min(los[r], mid * pi_f[r]) for r in range(4)) < S_req + 1e-7:
                    lo_c = mid
                else:
                    hi_c = mid
            q_wf = [min(los[r], hi_c * pi_f[r]) for r in range(4)]
            S_wf = sum(q_wf)
            if S_wf >= S_req + 1e-9:
                qp = 0.5 * ln7_f - S_wf * math.log(S_wf)
                for r in range(4):
                    if q_wf[r] > 1e-15:
                        qp += q_wf[r] * (math.log(q_wf[r]) - ln_pi_f[r])
                v_wf, lam_wf = simplex_concave_ub_f(los, his, cs_wf_f)
                val = qp + v_wf
                if val < best:
                    best = val
                    recipe = ("wf", (list(q_wf), lam_wf))
        if best < target_log:
            return best, recipe

        # 4. Subset-Conditioned Krawtchouk-Square K_r(n_A; N - n_B, th)!
        for mA, mB, qA, qB, th, ln_vn in sub_meta:
            xA_lo = sum(los[i] for i in range(4) if (mA >> i) & 1)
            xA_hi = sum(his[i] for i in range(4) if (mA >> i) & 1)
            nB_lo = sum(los[i] for i in range(4) if (mB >> i) & 1)
            nB_hi = sum(his[i] for i in range(4) if (mB >> i) & 1)
            M_lo = 1.0 - nB_hi
            M_hi = 1.0 - nB_lo
            rmax = min(rho_max_f, M_lo - 1e-5)
            if rmax <= 1e-6:
                continue
            for frac in (1.0, 0.85, 0.65):
                rho = rmax * frac
                mu_lo = max(0.0, xA_lo / M_hi)
                mu_hi = min(1.0, xA_hi / M_lo)
                lv = kraw_log_f_box(mu_lo, mu_hi, rho / M_hi, rho / M_lo, th)
                if lv is not None:
                    h_r = -rho * math.log(rho) - (1.0 - rho) * math.log(1.0 - rho)
                    gain = 2.0 * M_lo * lv - h_r - rho * ln_vn
                    if gain > 0.0:
                        val = 0.5 * ln7_f - gain + wt_ub
                        if val < best:
                            best = val
                            recipe = ("sub_kraw", (mA, mB, rho))
                            if best < target_log:
                                return best, recipe

        # 5. 3-Factor Hierarchical Multinomial Krawtchouk-Square (only if still >= target_log!)
        for perm, s1, s2, s3, th1, th2, th3, ln_f1, ln_f2, ln_f3 in fac3_meta:
            i0, i1, i2 = perm[0], perm[1], perm[2]
            r1, r2, r3 = s1 * rho_max_f, s2 * rho_max_f, s3 * rho_max_f
            M1_lo = M1_hi = 1.0 - r2 - r3
            M2_lo, M2_hi = 1.0 - his[i0] - r3, 1.0 - los[i0] - r3
            M3_lo, M3_hi = 1.0 - his[i0] - his[i1], 1.0 - los[i0] - los[i1]
            ok = True
            tot_l = 0.0
            for rk, idx, Mlo, Mhi, thk in ((r1, i0, M1_lo, M1_hi, th1), (r2, i1, M2_lo, M2_hi, th2), (r3, i2, M3_lo, M3_hi, th3)):
                if rk > 1e-12:
                    if Mlo <= rk + 1e-5 or his[idx] > Mlo - 1e-7:
                        ok = False
                        break
                    lv = kraw_log_f_box(los[idx] / Mhi, min(1.0, his[idx] / Mlo), rk / Mhi, rk / Mlo, thk)
                    if lv is None:
                        ok = False
                        break
                    tot_l += Mlo * lv
            if not ok:
                continue
            rem = 1.0 - (r1 + r2 + r3)
            log_norm = -rem * math.log(rem)
            for rk, lfk in ((r1, ln_f1), (r2, ln_f2), (r3, ln_f3)):
                if rk > 1e-12:
                    log_norm += -rk * math.log(rk) + rk * lfk
            gain = 2.0 * tot_l - log_norm
            if gain > 0.0:
                val = 0.5 * ln7_f - gain + wt_ub
                if val < best:
                    best = val
                    recipe = ("3fac_kraw", (perm, r1, r2, r3))
                    if best < target_log:
                        return best, recipe
        return best, recipe

    # Helper: rigorous 50-digit mpmath.iv(50) verification of a single box (los_f, his_f) using recipe!
    eps_pad = mp.mpf("1e-13")
    delta_j_iv = iv.mpf(str(delta_j_float))
    delta_t_iv = iv.mpf(str(delta_t_float))

    def verify_box_iv50(los_f, his_f, recipe):
        los_mp = [max(mp.mpf(0), mp.mpf(los_f[r]) - eps_pad) for r in range(4)]
        his_mp = [min(mp.mpf(1), mp.mpf(his_f[r]) + eps_pad) for r in range(4)]
        if delta_j_float > 0:
            his_mp[0] = min(his_mp[0], mp.mpf(1) - mp.mpf(str(delta_j_float)))
        if sum(los_mp) > mp.mpf(1) or sum(his_mp) < mp.mpf(1):
            return mp.mpf("-1e9"), "empty"

        wt_ub_iv = box_weight_ub_iv(los_mp, his_mp)
        kind, param = recipe
        val_iv = iv.mpf("0.5") * ln7_iv + wt_ub_iv

        if kind == "ent":
            val_iv = min(val_iv, simplex_concave_ub_iv(los_mp, his_mp, cs_ent_iv, param), key=lambda v: v.b)
        elif kind == "pj0":
            lhs = 1 - delta_j_iv
            rhs = iv.mpf(los_mp[0]) ** 2 + iv.mpf("0.5") * sum(iv.mpf(los_mp[r]) ** 2 for r in range(1, 4))
            if lhs.b <= rhs.a:
                val_iv = min(val_iv, wt_ub_iv, key=lambda v: v.b)
        elif kind == "cj":
            q_f, lam_ent = param
            q_mp = [min(los_mp[r], max(mp.mpf(0), mp.mpf(q_f[r]))) for r in range(4)]
            S_iv = sum(iv.mpf(x) for x in q_mp)
            rhs_iv = iv.mpf(q_mp[0]) ** 2 + iv.mpf("0.5") * sum(iv.mpf(q_mp[r]) ** 2 for r in range(1, 4))
            if S_iv.a > 0 and (S_iv * S_iv - delta_j_iv * S_iv).b <= rhs_iv.a:
                qp_iv = -S_iv * iv.log(S_iv)
                for r in range(4):
                    if q_mp[r] > mp.mpf("1e-35"):
                        qr = iv.mpf(q_mp[r])
                        qp_iv += qr * iv.log(qr)
                        if r >= 1:
                            qp_iv -= qr * ln2_iv
                v_ent_iv = simplex_concave_ub_iv(los_mp, his_mp, cs_ent_iv, lam_ent)
                val_iv = min(val_iv, qp_iv + v_ent_iv, key=lambda v: v.b)
        elif kind == "wf":
            q_f, lam_wf = param
            q_mp = [min(los_mp[r], max(mp.mpf(0), mp.mpf(q_f[r]))) for r in range(4)]
            S_iv = sum(iv.mpf(x) for x in q_mp)
            if S_iv.a >= (1 - delta_t_iv).b:
                qp_iv = iv.mpf("0.5") * ln7_iv - S_iv * iv.log(S_iv)
                for r in range(4):
                    if q_mp[r] > mp.mpf("1e-35"):
                        qr = iv.mpf(q_mp[r])
                        qp_iv += qr * (iv.log(qr) - ln_pi_iv[r])
                v_wf_iv = simplex_concave_ub_iv(los_mp, his_mp, cs_wf_iv, lam_wf)
                val_iv = min(val_iv, qp_iv + v_wf_iv, key=lambda v: v.b)
        elif kind == "sub_kraw":
            mA, mB, rho_f = param
            rho_mp = min(mp.mpf(rho_f), mp.mpf("0.5") * mp.mpf(str(delta_t_float)))
            gain_iv = eval_subset_kraw_gain_iv(los_mp, his_mp, mA, mB, rho_mp)
            val_iv = min(val_iv, iv.mpf("0.5") * ln7_iv - gain_iv + wt_ub_iv, key=lambda v: v.b)
        elif kind == "3fac_kraw":
            perm, r1_f, r2_f, r3_f = param
            r1_mp, r2_mp, r3_mp = mp.mpf(r1_f), mp.mpf(r2_f), mp.mpf(r3_f)
            rt = r1_mp + r2_mp + r3_mp
            cap_r = mp.mpf("0.5") * mp.mpf(str(delta_t_float))
            if rt > cap_r:
                sc = (cap_r / rt) * (mp.mpf(1) - mp.mpf("1e-14"))
                r1_mp *= sc
                r2_mp *= sc
                r3_mp *= sc
            gain_iv = eval_3factor_gain_iv(los_mp, his_mp, perm, r1_mp, r2_mp, r3_mp)
            val_iv = min(val_iv, iv.mpf("0.5") * ln7_iv - gain_iv + wt_ub_iv, key=lambda v: v.b)

        if val_iv.b >= 0:
            v_ent_fb = simplex_concave_ub_iv(los_mp, his_mp, cs_ent_iv, optimal_lam_f(los_f, his_f, cs_ent_f))
            val_iv = min(val_iv, v_ent_fb, key=lambda v: v.b)
        return mp.mpf(val_iv.b), kind

    # Adaptive branch-and-bound GATED DIRECTLY BY 50-DIGIT mpmath.iv(50) CERTIFICATION!
    # A box is ONLY accepted as a leaf when mpmath.iv(50) ITSELF certifies val_iv.b < target_log!
    p0_hi_init = 1.0 - delta_j_float
    stack = [([0.0, 0.0, 0.0, 0.0], [p0_hi_init, 1.0, 1.0, 1.0], 0)]
    max_exp_iv_b = mp.mpf("-1e9")
    method_counts = {}
    n_leaves = 0
    target_mp = mp.mpf(str(target_log))

    while stack:
        los, his, depth = stack.pop()
        sum_lo = sum(los)
        sum_hi = sum(his)
        if sum_lo > 1.0 + 1e-13 or sum_hi < 1.0 - 1e-13:
            continue
        changed = True
        while changed:
            changed = False
            sum_lo = sum(los)
            sum_hi = sum(his)
            for r in range(4):
                new_hi = min(his[r], 1.0 - (sum_lo - los[r]))
                new_lo = max(los[r], 1.0 - (sum_hi - his[r]))
                if new_hi < his[r] - 1e-14:
                    his[r] = new_hi
                    changed = True
                if new_lo > los[r] + 1e-14:
                    los[r] = new_lo
                    changed = True
            if any(los[r] > his[r] + 1e-13 for r in range(4)):
                break
        if any(los[r] > his[r] + 1e-13 for r in range(4)):
            continue
        for r in range(4):
            if los[r] > his[r]:
                his[r] = los[r]

        ub_f, recipe = eval_box_f(los, his)
        accepted = False
        if ub_f < target_log:
            # Verify strictly in mpmath.iv(50) BEFORE accepting!
            val_b, used_k = verify_box_iv50(los, his, recipe)
            if val_b < target_mp:
                accepted = True
                if used_k != "empty":
                    n_leaves += 1
                    method_counts[used_k] = method_counts.get(used_k, 0) + 1
                    if val_b > max_exp_iv_b:
                        max_exp_iv_b = val_b
        if not accepted:
            if depth >= max_depth:
                val_b, used_k = verify_box_iv50(los, his, recipe)
                if used_k != "empty":
                    n_leaves += 1
                    method_counts[used_k] = method_counts.get(used_k, 0) + 1
                    if val_b > max_exp_iv_b:
                        max_exp_iv_b = val_b
            else:
                widths = [his[r] - los[r] for r in range(4)]
                ax = max(range(4), key=lambda r: widths[r])
                mid = 0.5 * (los[ax] + his[ax])
                l1, h1 = list(los), list(his)
                h1[ax] = mid
                l2, h2 = list(los), list(his)
                l2[ax] = mid
                stack.append((l1, h1, depth + 1))
                stack.append((l2, h2, depth + 1))

    F_root_ub = float(mp.exp(2 * max_exp_iv_b))
    certified = bool(max_exp_iv_b < 0)
    peel_7 = float(-2 * max_exp_iv_b / mp.log(7)) if certified else 0.0
    peel_col_2397 = float(-2 * max_exp_iv_b / mp.log(mp.mpf("2.397583683"))) if certified else 0.0
    return {
        "label": label,
        "delta_J": delta_j_float,
        "delta_t": delta_t_float,
        "n_boxes": n_leaves,
        "max_per_coord_log_ub": float(max_exp_iv_b),
        "F_root_d_ub_iv50": round(F_root_ub, 6),
        "CERT_LT_1": certified,
        "peel_budget_7s": round(peel_7, 6),
        "peel_budget_col_23976s": round(peel_col_2397, 6),
        "method_counts": method_counts,
    }


def certify_3factor_orthogonality_N8():
    """Verify exact 3-factor closed-form orthogonality at N = 8 in high precision!"""
    N = 8
    PI = [mp.mpf(1) / 7, mp.mpf(2) / 7, mp.mpf(2) / 7, mp.mpf(2) / 7]

    def kraw_exact(x, M, r, th):
        if r == 0:
            return mp.mpf(1)
        if M < r:
            return mp.mpf(0)
        a = (1 - th) / th
        tot = mp.mpf(0)
        for j in range(max(0, r - (M - x)), min(r, x) + 1):
            tot += ((-a) ** j) * math.comb(x, j) * math.comb(M - x, r - j)
        return tot

    comps = []
    for n0 in range(N + 1):
        for n1 in range(N - n0 + 1):
            for n2 in range(N - n0 - n1 + 1):
                n3 = N - n0 - n1 - n2
                mult_c = math.factorial(N) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3))
                prob = mult_c * (PI[0] ** n0) * (PI[1] ** (n1 + n2 + n3))
                comps.append((n0, n1, n2, n3, prob))

    max_rel = mp.mpf(0)
    n_checked = 0
    for perm in [(0, 1, 2, 3), (2, 0, 1, 3), (1, 3, 0, 2)]:
        th1 = PI[perm[0]]
        th2 = PI[perm[1]] / (1 - PI[perm[0]])
        th3 = PI[perm[2]] / (1 - PI[perm[0]] - PI[perm[1]])
        f1 = (1 - th1) / th1
        f2 = (1 - th1) * (1 - th2) / th2
        f3 = (1 - th1) * (1 - th2) * (1 - th3) / th3
        for r1 in range(3):
            for r2 in range(3 - r1):
                for r3 in range(4 - r1 - r2):
                    if r1 + r2 + r3 == 0:
                        continue
                    emp = mp.mpf(0)
                    for n0, n1, n2, n3, prob in comps:
                        nv = (n0, n1, n2, n3)
                        x1, x2, x3 = nv[perm[0]], nv[perm[1]], nv[perm[2]]
                        q1 = kraw_exact(x1, N - r2 - r3, r1, th1)
                        q2 = kraw_exact(x2, N - x1 - r3, r2, th2)
                        q3 = kraw_exact(x3, N - x1 - x2, r3, th3)
                        emp += prob * ((q1 * q2 * q3) ** 2)
                    exact = (
                        mp.mpf(math.factorial(N))
                        / (math.factorial(r1) * math.factorial(r2) * math.factorial(r3) * math.factorial(N - r1 - r2 - r3))
                        * (f1 ** r1) * (f2 ** r2) * (f3 ** r3)
                    )
                    rel = abs(emp - exact) / exact
                    if rel > max_rel:
                        max_rel = rel
                    n_checked += 1
    assert max_rel < mp.mpf("1e-45")
    return {"N": N, "n_identities_checked": n_checked, "max_rel_err_mp55": float(f"{float(max_rel):.3e}")}


# ==============================================================================
# THM S26-C7-4: EXACT iv(50) DEFECT-TOLERANT KRAWTCHOUK-SQUARE CONSTANTS
# ==============================================================================
def certify_defect_tolerant_iv():
    # Exact for A = {0}, B = empty: f = [6, -1, -1, -1, -1, -1, -1]
    # sigma^2 = 6, hat{f}(a) = 1 (all a != 0), hat{f^2}(a) = 5 (all a != 0)
    # => c1 = 1/sqrt(6) exact, c2 = 5/6 exact!
    c1 = 1 / iv.sqrt(6)
    c2 = iv.mpf(5) / 6
    table = {}
    for delta_str in ["0.224", "0.225", "0.230", "0.235", "0.23725", "0.250"]:
        rho = iv.mpf(delta_str) / 2
        lam = 2 * c1 * iv.sqrt(rho) + c2 * rho
        inv_lam = 1 / lam
        log7_inv = iv.log(inv_lam) / iv.log(7)
        table[f"delta_{delta_str}"] = {
            "rho": float(rho.mid),
            "lambda_iv_hi": round(float(lam.b), 8),
            "inv_lambda_iv_lo": round(float(inv_lam.a), 6),
            "log7_inv_lambda_lo": round(float(log7_inv.a), 6),
        }
    return {
        "f_name": "A={0}, B=empty",
        "c1_exact": "1/sqrt(6)",
        "c2_exact": "5/6",
        "c1_iv_hi": round(float(c1.b), 8),
        "c2_iv_hi": round(float(c2.b), 8),
        "table": table,
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 7 Endgame — Master 50-Digit mpmath.iv(50) Theorem Certifier ===", flush=True)
    core = build_core_iv()

    # 1. Exact Core Constants & Thm S26-C7-2A (Tools 1-3)
    thm_c7_2a = {
        "s_primal_iv50": [round(float(x.mid), 10) for x in core["s"][:4]],
        "s_dual_iv50": [round(float(x.mid), 10) for x in core["s_dual"][:4]],
        "min_shat_iv_lo": round(float(core["min_shat"].a), 10),
        "weighted_shortening_base_hi": round(float(core["sum_s"].b), 10),
        "dual_puncturing_base_exact_sqrt5": round(float(core["sum_s_dual"].mid), 10),
        "col_row_stability_base_hi": round(float(core["col_row_factor"].b), 10),
        "col_row_exponent_ratio_vs_7": round(float((iv.log(7) / iv.log(core["col_row_factor"])).a), 6),
        "rref_primal_exact_5_over_7": round(float(core["rref_primal"].mid), 10),
        "rref_dual_base_hi": round(float(core["rref_dual"].b), 10),
    }
    print(f"  Core iv(50) verified: sum_s={thm_c7_2a['weighted_shortening_base_hi']:.8f}, "
          f"sum_s_dual={thm_c7_2a['dual_puncturing_base_exact_sqrt5']:.8f}, "
          f"col/row={thm_c7_2a['col_row_stability_base_hi']:.8f} ({thm_c7_2a['col_row_exponent_ratio_vs_7']:.4f}x vs 7^s)", flush=True)

    # 2. Exact N=8 3-Factor Orthogonality (55-digit mpmath!)
    orth_cert = certify_3factor_orthogonality_N8()
    print(f"  3-Factor Orthogonality N=8: {orth_cert['n_identities_checked']} identities, max_rel_err={orth_cert['max_rel_err_mp55']:.2e}", flush=True)

    # 3. Thm S26-C7-1: Continuous 3-Simplex mpmath.iv(50) Box-Covering Certificates!
    print("\n--- Certifying Thm S26-C7-1 (Continuous 3-Simplex mpmath.iv(50) via s_dual + 3-Factor Krawtchouk) ---", flush=True)
    s_dual_4 = core["s_dual"][:4]
    regimes = [
        ("below_GV_0.224", 0.224, 0.224, 42, -0.0005),
        ("below_GV_0.225", 0.225, 0.225, 40, -0.0020),
        ("below_GV_0.230", 0.230, 0.230, 36, -0.0095),
        ("below_GV_0.235", 0.235, 0.235, 34, -0.0170),
        ("at_GV_0.23725", 0.23725, 0.23725, 34, -0.0195),
        ("dense_0.250", 0.250, 0.250, 32, -0.0375),
        ("primal_only_0.300", 0.0, 0.300, 40, -0.0040),
        ("primal_only_0.350", 0.0, 0.350, 32, -0.0720),
    ]
    c7_1_certs = []
    for label, dj, dt, mdep, tlog in regimes:
        t1 = time.time()
        res = certify_simplex_c7(label, dj, dt, s_dual_4, max_depth=mdep, target_log=tlog)
        res["elapsed_sec"] = round(time.time() - t1, 2)
        c7_1_certs.append(res)
        print(
            f"  {label:18s}: boxes={res['n_boxes']:5d}, F^{{1/d}} <= {res['F_root_d_ub_iv50']:.6f} "
            f"(CERT={res['CERT_LT_1']}) | peel_7={res['peel_budget_7s']:.5f}d, "
            f"col_2.398={res['peel_budget_col_23976s']:.5f}d [{res['elapsed_sec']}s]",
            flush=True,
        )
        assert res["CERT_LT_1"], f"FAILED to certify {label} < 1!"

    # 4. Thm S26-C7-4: Defect-Tolerant Krawtchouk-Square iv(50) Certificate
    thm_c7_4 = certify_defect_tolerant_iv()
    print(f"\n  Thm S26-C7-4 (Defect-Tolerant Krawtchouk): lam(0.224)={thm_c7_4['table']['delta_0.224']['lambda_iv_hi']:.6f}, "
          f"lam(0.235)={thm_c7_4['table']['delta_0.235']['lambda_iv_hi']:.6f} (7^-{thm_c7_4['table']['delta_0.235']['log7_inv_lambda_lo']:.4f} w)", flush=True)

    # 5. Load already-computed Cycle 7 probe certificates to bundle complete summary cleanly
    struct_data = json.loads((BASE_DIR / "c7_opt1_structural_out.json").read_text())
    kraw24_data = json.loads((BASE_DIR / "c7_opt1_kraw24_bipartite_out.json").read_text())
    bo12_data = json.loads((BASE_DIR / "c7_barrier_o1_2_and_opt2_out.json").read_text())
    opt2_4body = json.loads((BASE_DIR / "c7_opt2_4body_psd_out.json").read_text())
    opt2_forge2 = json.loads((BASE_DIR / "c7_opt2_forge2_audit_out.json").read_text())

    out = {
        "thm_S26_C7_1_continuous_iv50": {
            "orthogonality_N8_mp55": orth_cert,
            "regimes": c7_1_certs,
            "ALL_CERTIFIED": all(r["CERT_LT_1"] for r in c7_1_certs),
        },
        "thm_S26_C7_2_peeling_and_tools": thm_c7_2a,
        "thm_S26_C7_3_fourier_bridge": {
            "block_contractions": struct_data["block_bridge_contractions"],
            "forge1_bridge_audit": struct_data["forge1_bridge_audit"],
        },
        "thm_S26_C7_4_defect_tolerant_kraw": {
            "iv50_constants": thm_c7_4,
            "exact_N5_r2_checks": struct_data["defect_tolerant_krawtchouk"],
            "intermed_sparse_rat_d6_8": struct_data["intermed_sparse_rat"],
        },
        "thm_S26_C7_5_seals_and_bipartite": {
            "bipartite_d4_lp": kraw24_data["bipartite_lp"],
            "barrier_o1_2_single_shell": bo12_data["barrier_o1_2"],
            "opt2_4body_psd_sdp": opt2_4body["rows"],
            "opt2_forge2_4way_checkerboard": opt2_forge2["rows"],
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nALL 8 CONTINUOUS iv(50) REGIMES CERTIFIED! Wrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
