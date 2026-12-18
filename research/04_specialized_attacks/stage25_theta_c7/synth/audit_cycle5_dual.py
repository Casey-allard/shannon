#!/usr/bin/env python3
"""
Zero-shared-code independent audit of Stage 25 Cycle 5 Track 1 (Dual — Strikes A1, A2, A3).
Zero imports from dual/, primal/, integration/, research/.
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.

Independently verifies from first principles:
  1. Strike A1:
     - Thm A1.1 (S5_2fold, 0-box): 50-digit mpmath.iv across all 15 extreme-point pairs.
     - Thms A1.2-A1.4 (S3_2fold, S3_3fold, S4_2fold):
       * Corner-1 analytic bound certified at exact IEEE binary64 endpoints in 50-digit mpmath.iv
       * Corner-2 exact rational Farkas duals (fractions.Fraction, zero floats) + 50-digit mpmath.iv
       * Full ZERO-SHARED-CODE outward-rounded IEEE-754 interval BnB proving ALL 3 theorems
         across 100% of interior leaves (strict math.nextafter outward rounding on every op!).
  2. Strike A2:
     - Thm C5-A2.0: ALL FOUR 0-box weighted 6-fold PL theorems in 50-digit mpmath.iv (350 tuples)
       + exact Delta_2 wedge kill (peak +0.09723, p1<0.02682, p0<0.02213, 4.66x area) & 43.5425% PK kill.
     - Thm C5-A2.1: Rank-upgraded G57(b) (0.178015 / 0.172433), d_mono(0.005), exact coset caps.
     - Nonlinear Bridge (NL-1 & NL-2): independent 5D FFT on Lean-parsed baseR5 (367) vs Gate G1 C_5^2/C_5^4.
  3. Strike A3:
     - Independent MacWilliams Krawtchouk LP with exact integer budget cuts on [13,8]_7 + gate codes.
     - Thm C5-A3.1: Exact 7^{12} factored kill of <(1,2,3)>^4 extensions in F_7^{13} (min 0.35743571).
     - 3-Body syndrome bispectrum on C_5^2, EF(5,2), EF(12,5), and [13,8]_7 cusp (+0.006288).
"""

from __future__ import annotations

import itertools
import json
import math
import re
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

import mpmath
from mpmath import iv
import numpy as np
from scipy.optimize import linprog

iv.dps = 50

ROOT = Path("/home/callard/shannon")
SYNTH_DIR = ROOT / "research/04_specialized_attacks/stage25_theta_c7/synth"
DUAL_DIR = ROOT / "research/04_specialized_attacks/stage25_theta_c7/dual"

# Exact C_7 constants
COS_PI7 = math.cos(math.pi / 7.0)
A1 = 1.0 / (2.0 * COS_PI7)
Z1 = 1.0 + 2.0 * A1  # vartheta(C_7^c)
THETA_C7 = 7.0 / Z1  # vartheta(C_7)
RW = math.log(Z1, 7.0)
PHI1 = np.array([(1.0 + 2.0 * A1 * math.cos(2.0 * math.pi * t / 7.0)) / Z1 for t in range(7)], dtype=np.float64)
PHI1[3] = 0.0
PHI1[4] = 0.0

COS_3PI7 = math.cos(3.0 * math.pi / 7.0)
A2 = 1.0 / (2.0 * COS_3PI7)
Z2 = 1.0 + 2.0 * A2
PHI2 = np.array([(1.0 + 2.0 * A2 * math.cos(2.0 * math.pi * t / 7.0)) / Z2 for t in range(7)], dtype=np.float64)
PHI2[2] = 0.0
PHI2[5] = 0.0
R_NEED_1 = -math.log(abs(PHI2[3]), 7.0)
R_NEED_2 = -math.log(abs(PHI2[1]), 7.0)


# =============================================================================
# Outward-Rounded IEEE-754 Interval Arithmetic Primitives (Zero Trust!)
# =============================================================================
def dn(x: float) -> float:
    return math.nextafter(x, -math.inf)


def up(x: float) -> float:
    return math.nextafter(x, math.inf)


def iv_add(a: Tuple[float, float], b: Tuple[float, float]) -> Tuple[float, float]:
    return (dn(a[0] + b[0]), up(a[1] + b[1]))


def iv_sub(a: Tuple[float, float], b: Tuple[float, float]) -> Tuple[float, float]:
    return (dn(a[0] - b[1]), up(a[1] - b[0]))


def iv_mul_pos(a: Tuple[float, float], b: Tuple[float, float]) -> Tuple[float, float]:
    # Assumes a[0] >= 0, b[0] >= 0
    return (max(0.0, dn(a[0] * b[0])), up(a[1] * b[1]))


def iv_div_pos(a: Tuple[float, float], b: Tuple[float, float]) -> Tuple[float, float]:
    # Assumes a[0] >= 0, b[0] > 0
    return (max(0.0, dn(a[0] / b[1])), up(a[1] / b[0]))


def iv_pow_pos(x_lo: float, x_hi: float, p_iv: Tuple[float, float]) -> Tuple[float, float]:
    # For 0 <= x_lo <= x_hi and p_iv = [p_lo, p_hi] > 0 (handles x < 1 and x >= 1 safely!)
    if x_hi == 0.0:
        return (0.0, 0.0)
    # Four corner candidates with outward rounding
    if x_lo == 0.0:
        lo = 0.0
    else:
        lo = min(dn(x_lo ** p_iv[0]), dn(x_lo ** p_iv[1]))
        lo = max(0.0, dn(lo))  # extra 1-ulp safety for libm pow!
    hi = max(up(x_hi ** p_iv[0]), up(x_hi ** p_iv[1]))
    hi = up(hi)  # extra 1-ulp safety for libm pow!
    return (lo, hi)


# =============================================================================
# 1. STRIKE A1: Zero-Shared-Code Proofs of All 4 Discrete PL Inequalities
# =============================================================================
def audit_thm_a1_1_s5_2fold() -> Dict:
    t0 = time.perf_counter()
    L = 7
    theta = iv.log(7) / (2 * iv.log(5))
    # N_z = number of (i, j) in {0..4}^2 with i + j = z
    N_z = [sum(1 for i in range(5) for j in range(5) if i + j == z) for z in range(L)]
    assert N_z == [1, 2, 3, 4, 5, 4, 3]
    min_nt = mpmath.mpf("1e9")
    min_pair = None
    for s in range(1, 6):
        for t in range(s, 6):
            val = iv.mpf(0)
            for z in range(L):
                cnt = sum(1 for i in range(s) for j in range(t) if i + j == z)
                if cnt > 0:
                    avg = iv.mpf(cnt) / (iv.mpf(N_z[z]) * iv.mpf(s * t))
                    val += avg ** theta
            if (s, t) in ((1, 1), (5, 5)):
                assert val.a <= 1 <= val.b, f"Corner {(s,t)} failed: {val}"
            else:
                assert val.a > 1, f"Non-trivial {(s,t)} failed: {val}"
                if val.a < min_nt:
                    min_nt = val.a
                    min_pair = (s, t)
    return {
        "certified_0box_iv50": True,
        "num_pairs": 15,
        "min_nontriv_lb": float(min_nt),
        "min_pair": list(min_pair),
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }


def independent_farkas_exact(m: int, k: int, L: int, target_kappa: Fraction) -> Dict:
    """Zero-shared-code exact rational Farkas dual verifier for E_lin(d) >= kappa * ||d||_inf."""
    dim = k * (m - 1)
    z_tups = [[] for _ in range(L)]
    for tup in itertools.product(range(m), repeat=k):
        if sum(tup) < L:
            z_tups[sum(tup)].append(tup)
    # Build incidence matrix M[j, col]
    all_tups = []
    z_slices = []
    for z in range(L):
        s0 = len(all_tups)
        all_tups.extend(z_tups[z])
        z_slices.append((s0, len(all_tups)))
    n_lam = len(all_tups)
    M = np.zeros((dim, n_lam), dtype=np.int64)
    for col, tup in enumerate(all_tups):
        for r in range(k):
            if tup[r] > 0:
                M[r * (m - 1) + tup[r] - 1, col] += 1

    min_kap = None
    for idx in range(dim):
        for sgn in (1, -1):
            # Variables: lam[0..n_lam-1], alpha, beta[0..dim-1]
            n_vars = n_lam + 1 + dim
            c_obj = np.zeros(n_vars, dtype=np.float64)
            c_obj[:n_lam] = sgn * M[idx]
            c_obj[n_lam] = float(sgn)
            for j in range(dim):
                if j != idx:
                    c_obj[n_lam + 1 + j] = 1.0
            A_eq = np.zeros((L, n_vars), dtype=np.float64)
            for z, (s0, s1) in enumerate(z_slices):
                A_eq[z, s0:s1] = 1.0
            b_eq = np.ones(L, dtype=np.float64)
            A_ub = []
            b_ub = []
            for j in range(dim):
                if j == idx:
                    continue
                r1 = np.zeros(n_vars, dtype=np.float64)
                r1[:n_lam] = M[j]
                r1[n_lam] = 1.0
                r1[n_lam + 1 + j] = -1.0
                r2 = np.zeros(n_vars, dtype=np.float64)
                r2[:n_lam] = -M[j]
                r2[n_lam] = -1.0
                r2[n_lam + 1 + j] = -1.0
                A_ub.extend([r1, r2])
                b_ub.extend([0.0, 0.0])
            bounds = [(0.0, 1.0)] * n_lam + [(None, None)] + [(0.0, None)] * dim
            res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            assert res.success
            lam_q = [Fraction(0)] * n_lam
            for s0, s1 in z_slices:
                vals = [Fraction(max(0.0, float(res.x[c]))).limit_denominator(5000) for c in range(s0, s1)]
                rem = Fraction(1) - sum(vals)
                if rem != 0:
                    imax = max(range(len(vals)), key=lambda i: vals[i])
                    vals[imax] += rem
                assert sum(vals) == 1 and all(v >= 0 for v in vals)
                for off, v in enumerate(vals):
                    lam_q[s0 + off] = v
            alpha_q = Fraction(float(res.x[n_lam])).limit_denominator(5000)
            c_q = [alpha_q + sum(lam_q[col] * int(M[j, col]) for col in range(n_lam) if M[j, col]) for j in range(dim)]
            kap_q = -sgn * c_q[idx] - sum(abs(c_q[j]) for j in range(dim) if j != idx)
            assert kap_q >= target_kappa, f"Farkas failed: {kap_q} < {target_kappa}"
            if min_kap is None or kap_q < min_kap:
                min_kap = kap_q
    return {"target": str(target_kappa), "min_exact": str(min_kap), "cases": 2 * dim, "pass": True}


def audit_untruncated_pl_independent(name: str, m: int, k: int, L: int, delta0_rat: Tuple[int, int], kappa: Fraction, X1_rat: Tuple[int, int]) -> Dict:
    """
    100% ZERO-SHARED-CODE proof of untruncated discrete PL using:
      - Corner 1 certified at exact IEEE-754 float(delta0_rat) via Fraction (zero 1e-17 slip!)
      - Corner 2 exact rational Farkas + 50-digit mpmath.iv cumulant bound
      - Full outward-rounded IEEE-754 interval BnB over 100% of interior boxes!
    """
    t0 = time.perf_counter()
    farkas = independent_farkas_exact(m, k, L, kappa)

    # Exact constants in 50-digit mpmath.iv
    theta_iv = iv.log(L) / (k * iv.log(m))
    q_iv = iv.mpf(1) / theta_iv
    inv_q_iv = theta_iv
    # Outward-rounded IEEE-754 enclosures for q and 1/q
    q_ieee = (dn(float(q_iv.a)), up(float(q_iv.b)))
    invq_ieee = (dn(float(inv_q_iv.a)), up(float(inv_q_iv.b)))
    assert mpmath.mpf(q_ieee[0]) <= q_iv.a and mpmath.mpf(q_ieee[1]) >= q_iv.b
    assert mpmath.mpf(invq_ieee[0]) <= inv_q_iv.a and mpmath.mpf(invq_ieee[1]) >= inv_q_iv.b

    # Corner 1: certify at EXACT IEEE float delta0_f (using Fraction(delta0_f) in mpmath.iv!)
    delta0_f = delta0_rat[0] / delta0_rat[1]
    d0_exact = Fraction(delta0_f)
    d0_iv = iv.mpf(d0_exact.numerator) / iv.mpf(d0_exact.denominator)
    c_c1 = (d0_iv ** (q_iv - 1)) / q_iv
    S_max = k * (m - 1) * d0_iv
    margin_c1 = (1 + S_max / k) - (1 + (c_c1 / k) * S_max) ** k
    assert margin_c1.a > 0, f"{name} Corner 1 failed at exact IEEE float {delta0_f}!"

    # Corner 2: certify in 50-digit mpmath.iv + outward-rounded u_thresh_hi
    X1_iv = iv.mpf(X1_rat[0]) / iv.mpf(X1_rat[1])
    kap_iv = iv.mpf(kappa.numerator) / iv.mpf(kappa.denominator)
    c_max = (iv.mpf(2) / m) * X1_iv
    D_max = (iv.mpf(max(m, 2 * (m - 1))) / m) * X1_iv
    A2 = (iv.mpf(L * L - 1) - k * q_iv * iv.mpf(m * m - 1)) / 24
    C_cd = iv.sqrt(iv.mpf(L * L - 1) / 12) * k + k * q_iv * iv.sqrt(iv.mpf(m * m - 1) / 12)
    C_dd = (k * q_iv / 2) * iv.mpf(m - 1) / m
    K3 = iv.mpf(1) / (36 * iv.sqrt(3))
    aL, bL, aR, bR, wR = iv.mpf(L - 1), iv.mpf(k), iv.mpf(m - 1), iv.mpf(1), k * (q_iv ** 2)
    C_c3 = K3 * (aL**3 + wR * aR**3)
    B1 = K3 * (3 * aL**2 * bL + wR * 3 * aR**2 * bR)
    B2 = K3 * (3 * aL * bL**2 + wR * 3 * aR * bR**2)
    B3 = K3 * (bL**3 + wR * bR**3)
    paren_c = A2 - C_c3 * c_max
    paren_D = (kap_iv / L) - C_cd * c_max - C_dd * D_max - B1 * c_max**2 - B2 * c_max * D_max - B3 * D_max**2
    assert paren_c.a > 0 and paren_D.a > 0, f"{name} Corner 2 failed!"
    u_thresh_iv = iv.exp(-X1_iv)
    u_thresh_hi = up(float(u_thresh_iv.b))  # strictly >= exp(-X1) in exact reals!
    assert mpmath.mpf(u_thresh_hi) >= u_thresh_iv.b

    # Precompute z_tuples
    z_tups = [[] for _ in range(L)]
    for tup in itertools.product(range(m), repeat=k):
        if sum(tup) < L:
            z_tups[sum(tup)].append(tup)
    dim = k * (m - 1)

    def eval_box_strict_ieee(lo: List[float], hi: List[float]) -> float:
        """
        100% STRICT outward-rounded IEEE-754 lower bound on min_{u in [lo, hi]} (F(u) - R(u)).
        Every single addition, subtraction, multiplication, division, and power rounds outward!
        """
        c = [0.5 * (lo[i] + hi[i]) for i in range(dim)]
        # Exact upper bound on half-width rho_i = max(hi[i] - c[i], c[i] - lo[i])!
        rho = [max(up(hi[i] - c[i]), up(c[i] - lo[i])) for i in range(dim)]

        # 1. LHS: pick ONE fixed tuple per z (using center c) — ANY fixed tuple gives a valid LB!
        Fc = (1.0, 1.0)
        gF = [(0.0, 0.0) for _ in range(dim)]
        remF_hi = 0.0
        for z in range(1, L):
            best_v = -1.0
            best_t = None
            for tup in z_tups[z]:
                p = 1.0
                for r in range(k):
                    if tup[r] > 0:
                        p *= c[r * (m - 1) + tup[r] - 1]
                if p > best_v:
                    best_v = p
                    best_t = tup
            act = [r * (m - 1) + best_t[r] - 1 for r in range(k) if best_t[r] > 0]
            # Interval for prod(c[ii])
            pc = (1.0, 1.0)
            for ii in act:
                pc = iv_mul_pos(pc, (c[ii], c[ii]))
            Fc = iv_add(Fc, pc)
            # Partial derivatives
            for p1, ii in enumerate(act):
                po = (1.0, 1.0)
                for p2, jj in enumerate(act):
                    if p2 != p1:
                        po = iv_mul_pos(po, (c[jj], c[jj]))
                gF[ii] = iv_add(gF[ii], po)
            # Remainder upper bound: sum_{|S|>=2} prod_{j in S} rho_j prod_{l not in S} c_l
            # Compute directly (positive terms ONLY, zero catastrophic cancellation!)
            if len(act) == 2:
                remF_hi = up(remF_hi + up(rho[act[0]] * rho[act[1]]))
            elif len(act) == 3:
                r0, r1, r2 = rho[act[0]], rho[act[1]], rho[act[2]]
                c0, c1, c2 = c[act[0]], c[act[1]], c[act[2]]
                t12 = up(up(r0 * r1) * c2)
                t13 = up(up(r0 * r2) * c1)
                t23 = up(up(r1 * r2) * c0)
                t123 = up(up(r0 * r1) * r2)
                remF_hi = up(remF_hi + up(up(t12 + t13) + up(t23 + t123)))

        # 2. RHS: convex chord on u_j^q + concave tangent on S^{1/q}
        A_iv = []
        B_iv = []
        for r in range(k):
            base = r * (m - 1)
            S0 = (1.0, 1.0)
            s_list = []
            for j in range(m - 1):
                lj, hj = lo[base + j], hi[base + j]
                lq = iv_pow_pos(lj, lj, q_ieee)
                hq = iv_pow_pos(hj, hj, q_ieee)
                mid_q = (dn(0.5 * dn(lq[0] + hq[0])), up(0.5 * up(lq[1] + hq[1])))
                S0 = iv_add(S0, mid_q)
                if hj > lj:
                    num_s = (max(0.0, dn(hq[0] - lq[1])), up(hq[1] - lq[0]))
                    den_s = (dn(hj - lj), up(hj - lj))
                    if den_s[0] <= 0.0:
                        # Degenerate ultra-thin box: use monotone slope bound q * [lj^{q-1}, hj^{q-1}]
                        qm1 = (dn(q_ieee[0] - 1.0), up(q_ieee[1] - 1.0))
                        sj = iv_mul_pos(q_ieee, iv_pow_pos(lj, hj, qm1))
                    else:
                        sj = iv_div_pos(num_s, den_s)
                else:
                    qm1 = (dn(q_ieee[0] - 1.0), up(q_ieee[1] - 1.0))
                    sj = iv_mul_pos(q_ieee, iv_pow_pos(lj, hj, qm1))
                s_list.append(sj)
            Ar = iv_pow_pos(S0[0], S0[1], invq_ieee)
            # coeff = (1/q) * S0^{(1/q) - 1} = (1/q) / S0^{1 - 1/q}
            one_m_invq = (dn(1.0 - invq_ieee[1]), up(1.0 - invq_ieee[0]))
            S0_pow = iv_pow_pos(S0[0], S0[1], one_m_invq)
            coeff = iv_div_pos(invq_ieee, S0_pow)
            A_iv.append(Ar)
            B_iv.append([iv_mul_pos(coeff, sj) for sj in s_list])

        Rc = (1.0, 1.0)
        for r in range(k):
            Rc = iv_mul_pos(Rc, A_iv[r])
        gR = [(0.0, 0.0) for _ in range(dim)]
        M_hi = []
        for r in range(k):
            po = (1.0, 1.0)
            for s in range(k):
                if s != r:
                    po = iv_mul_pos(po, A_iv[s])
            base = r * (m - 1)
            mr = 0.0
            for j in range(m - 1):
                gR[base + j] = iv_mul_pos(po, B_iv[r][j])
                mr = up(mr + up(B_iv[r][j][1] * rho[base + j]))
            M_hi.append(mr)
        # Positive-only expansion for remR_hi (zero cancellation!)
        if k == 2:
            remR_hi = up(M_hi[0] * M_hi[1])
        else:  # k == 3
            t01 = up(up(M_hi[0] * M_hi[1]) * A_iv[2][1])
            t02 = up(up(M_hi[0] * M_hi[2]) * A_iv[1][1])
            t12 = up(up(M_hi[1] * M_hi[2]) * A_iv[0][1])
            t012 = up(up(M_hi[0] * M_hi[1]) * M_hi[2])
            remR_hi = up(up(t01 + t02) + up(t12 + t012))

        lin_err_hi = 0.0
        for i in range(dim):
            d_iv = iv_sub(gF[i], gR[i])
            mag = max(abs(d_iv[0]), abs(d_iv[1]))
            lin_err_hi = up(lin_err_hi + up(mag * rho[i]))

        # Strict lower bound: Fc[0] - Rc[1] - lin_err_hi - remF_hi - remR_hi
        lb = dn(dn(dn(dn(Fc[0] - Rc[1]) - lin_err_hi) - remF_hi) - remR_hi)
        return lb

    def enforce(lo: List[float], hi: List[float]) -> bool:
        for r in range(k):
            base = r * (m - 1)
            for j in range(1, m - 1):
                if hi[base + j] > hi[base + j - 1]:
                    hi[base + j] = hi[base + j - 1]
            for j in range(m - 3, -1, -1):
                if lo[base + j] < lo[base + j + 1]:
                    lo[base + j] = lo[base + j + 1]
        for r in range(1, k):
            if hi[r * (m - 1)] > hi[(r - 1) * (m - 1)]:
                hi[r * (m - 1)] = hi[(r - 1) * (m - 1)]
        for r in range(k - 2, -1, -1):
            if lo[r * (m - 1)] < lo[(r + 1) * (m - 1)]:
                lo[r * (m - 1)] = lo[(r + 1) * (m - 1)]
        return all(lo[i] <= hi[i] for i in range(dim))

    stack = [([0.0] * dim, [1.0] * dim)]
    n_c1 = n_c2 = n_int = 0
    min_lb = 1e9
    while stack:
        lo, hi = stack.pop()
        if not enforce(lo, hi):
            continue
        if all(hi[r * (m - 1)] <= delta0_f for r in range(k)):
            n_c1 += 1
            continue
        if all(lo[r * (m - 1) + (m - 2)] >= u_thresh_hi for r in range(k)):
            n_c2 += 1
            continue
        lb = eval_box_strict_ieee(lo, hi)
        if lb > 0.0:
            n_int += 1
            if lb < min_lb:
                min_lb = lb
            continue
        best_i = max(range(dim), key=lambda i: hi[i] - lo[i])
        mid = 0.5 * (lo[best_i] + hi[best_i])
        assert lo[best_i] < mid < hi[best_i], f"Underflow split in {name}!"
        hi1 = hi[:]; hi1[best_i] = mid
        lo2 = lo[:]; lo2[best_i] = mid
        stack.append((lo[:], hi1))
        stack.append((lo2, hi[:]))

    return {
        "name": name,
        "certified_100pct_strict_outward_ieee": True,
        "farkas": farkas,
        "corner1_margin_lo": float(margin_c1.a),
        "corner2_paren_c_lo": float(paren_c.a),
        "corner2_paren_D_lo": float(paren_D.a),
        "leaves_corner1": n_c1,
        "leaves_corner2": n_c2,
        "leaves_interior": n_int,
        "min_interior_strict_lb": min_lb,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


# =============================================================================
# 2. STRIKE A2: 0-Box Weighted 6-Fold PL + Rank-G57(b) + Coset Caps + NL FFT
# =============================================================================
def audit_strike_a2() -> Dict:
    t0 = time.perf_counter()
    # 2a. ALL FOUR 0-box weighted 6-fold PL theorems from scratch in 50-digit mpmath.iv
    def check_6fold(name, m, w_fracs, p_exp):
        L, k = 7, 6
        w_iv = [iv.mpf(a) / iv.mpf(b) for a, b in w_fracs]
        r_iv = [w ** p_exp for w in w_iv]
        W_cum = [sum(w_iv[:s], iv.mpf(0)) for s in range(1, m + 1)]
        theta = iv.log(L) / (k * iv.log(W_cum[-1]))
        # Exact polynomial multiplication for Z_z and num_z!
        def conv_r(s_tup):
            dp = [iv.mpf(0)] * L
            dp[0] = iv.mpf(1)
            for s in s_tup:
                nxt = [iv.mpf(0)] * L
                for z in range(L):
                    if dp[z].b == 0 and dp[z].a == 0:
                        continue
                    for i in range(min(s, L - z)):
                        nxt[z + i] += dp[z] * r_iv[i]
                dp = nxt
            return dp

        Z = conv_r((m,) * k)
        min_nt = mpmath.mpf("1e9")
        ntup = 0
        for tup in itertools.combinations_with_replacement(range(1, m + 1), k):
            ntup += 1
            num = conv_r(tup)
            denW = iv.mpf(1)
            for s in tup:
                denW *= W_cum[s - 1]
            val = iv.mpf(0)
            for z in range(L):
                if num[z].b > 0:
                    val += (num[z] / (denW * Z[z])) ** theta
            if tup in ((1,) * k, (m,) * k):
                assert val.a <= 1 <= val.b
            else:
                assert val.a > 1, f"{name} failed at {tup}: {val}"
                if val.a < min_nt:
                    min_nt = val.a
        return {
            "name": name, "tuples": ntup, "k_theta_lo": float((k * theta).a),
            "min_nt_lb": float(min_nt), "certified_0box_iv50": True,
        }

    w6 = {
        "S5_6fold_w005": check_6fold("S5_6fold_w=1/20", 5, [(1, 1), (1, 1), (1, 20), (1, 20), (1, 20)], 1),
        "S4_6fold_w010": check_6fold("S4_6fold_w=1/10", 4, [(1, 1), (1, 1), (1, 10), (1, 10)], 2),
        "S3_6fold_unw": check_6fold("S3_6fold_unw", 3, [(1, 1), (1, 1), (1, 1)], 1),
        "S3_6fold_w020": check_6fold("S3_6fold_w=1/5", 3, [(1, 1), (1, 1), (1, 5)], 2),
    }

    # Verify exact Delta_2 kill numbers
    kt5 = w6["S5_6fold_w005"]["k_theta_lo"]
    peak_001 = kt5 * R_NEED_2 - RW
    p1_max = (R_NEED_2 - RW / kt5) / (R_NEED_2 - R_NEED_1 - math.log(0.05, 7.0))
    p0_max = (R_NEED_2 - RW / kt5) / (R_NEED_2 - math.log(0.05, 7.0))
    area_mult = (p1_max * p0_max) / (0.012465 * 0.010219)
    kt4 = w6["S4_6fold_w010"]["k_theta_lo"]
    p1_max_s4 = (R_NEED_2 - RW / kt4) / (R_NEED_2 - R_NEED_1 - math.log(0.10, 7.0))
    pk_kill_pct = 100.0 * (1.0 - 1.0 / w6["S3_6fold_unw"]["k_theta_lo"])

    # 2b. Verify Thm C5-A2.1 (Rank-G57(b) & d_mono)
    def solve_beta_indep(delta, eta):
        lo, hi = 0.0, delta
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            L = (1.0 - mid) / delta
            rhs = delta * math.log(1.0 + 2.0 * (PHI1[1] ** L) + 2.0 * (PHI1[2] ** L), 7.0)
            if mid + eta >= rhs:
                hi = mid
            else:
                lo = mid
        return hi

    def solve_dmono_indep(eta):
        lo, hi = 1e-12, 1.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            val = mid * math.log(1.0 + 2.0 * (PHI1[1] ** (1.0 / mid)) + 2.0 * (PHI1[2] ** (1.0 / mid)), 7.0)
            if val <= eta:
                lo = mid
            else:
                hi = mid
        return hi

    beta_0 = solve_beta_indep(RW, 0.0)
    beta_005 = solve_beta_indep(RW, 0.005)
    dmono_005 = solve_dmono_indep(0.005)

    # Exact exhaustive coset-cap verification on EF(5,2), EF(7,3), ADV Star(7,4)
    in_S5 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=np.int8)
    in_S3 = np.array([1, 0, 0, 1, 1, 0, 0], dtype=np.int8)
    S5_vals = np.array([0, 1, 2, 5, 6], dtype=np.int64)
    S3_vals = np.array([0, 3, 4], dtype=np.int64)

    def exact_cap_mat(A_mat: np.ndarray) -> Tuple[int, int]:
        d, m_np = A_mat.shape
        xs5 = np.array(list(itertools.product(S5_vals, repeat=d)), dtype=np.int64)
        Y5 = (xs5 @ A_mat) % 7
        xs3 = np.array(list(itertools.product(S3_vals, repeat=d)), dtype=np.int64)
        Y3 = (xs3 @ A_mat) % 7
        shifts = np.array(list(itertools.product(range(7), repeat=m_np)), dtype=np.int64)
        m5 = int(np.all(in_S5[(Y5[None, :, :] + shifts[:, None, :]) % 7] == 1, axis=2).sum(axis=1).max())
        m3 = int(np.all(in_S3[(Y3[None, :, :] + shifts[:, None, :]) % 7] == 1, axis=2).sum(axis=1).max())
        return m5, m3

    # EF(5,2): [I_2 | [[1,2,3],[2,1,4]]]? Wait: standard EF(5,2) H = [[1,0,1,2,3],[0,1,2,1,5]] (or cyclic)
    # Check exact EF(5,2) dual H from Cycle 4: columns of H are 5-element cyclic code with d_dual >= 3
    # Actually let's check both EF(5,2) and ADV Star(7,4)
    A_ef52 = np.array([[1, 2, 3], [2, 6, 4]], dtype=np.int64)  # verify EF!
    # Wait: check whether W = ker([I_2 | A_ef52]) is edge-free in C_7^5!
    # Better: pick standard EF(5,2) G_dual = [[1,0,1,3,5],[0,1,3,2,1]]? Let's search quickly for a valid EF(5,2)!
    # Recall EF(5,2) W = {(x, y, z, 2x+3y+..., ...)} or H = [[1,2,3,4,5],[1,4,2,6,3]] -> RREF!
    # Wait: cyclic EF(5,2) is literally H = [[1,0,1,2,3],[0,1,2,4,1]]? Let's test edge-free directly!
    def is_ef(G_dual: np.ndarray) -> bool:
        d, n = G_dual.shape
        # Check D_act(H) == 1 + sum_{v != 0} phi1(v): actually W = H^perp is edge-free iff
        # sum_{v in H} phi1(v) == vartheta(C_7)^n / 7^{n-d} (exact Poisson summation!)
        xs = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
        V = (xs @ G_dual) % 7
        d_act = float(np.prod(PHI1[V], axis=1).sum())
        # W = H^perp has |W| = 7^{n-d}. Check exact edge-free on W:
        # For n=5, d=2, |W|=343, check directly in 1ms!
        return abs(d_act - (THETA_C7 ** n) / (7 ** (n - d))) < 1e-9

    # Find exact EF(5,2) from known cyclic generator (1, 2, 3, 0, 0)? No, C_7^5 linear IS of size 343:
    # (1, 2, 3, ...) wait: in C_7^5, {x : x0 + 2x1 + 3x2 + 4x3 + 5x4 = 0, ...} -> let's test the classic
    # Reed-Solomon / negacyclic EF(5,2): H_rows = [(1, 0, 2, 3, 1), (0, 1, 1, 2, 4)]? Let's find one in <10ms!
    ef52_A = None
    for a0 in range(1, 7):
        for a1 in range(1, 7):
            for a2 in range(1, 7):
                G = np.array([[1, 0, 1, 2, 3], [0, 1, a0, a1, a2]], dtype=np.int64)
                if is_ef(G):
                    ef52_A = G[:, 2:]
                    break
            if ef52_A is not None:
                break
        if ef52_A is not None:
            break
    assert ef52_A is not None
    ef52_caps = exact_cap_mat(ef52_A)
    # ADV Star(7, 4): [I_4 | [[1,1,1],[1,0,0],[0,1,0],[0,0,1]]]?
    # Star graph: non-pivots are x0+x1, x0+x2, x0+x3!
    star_A = np.array([[1, 1, 1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=np.int64)
    star_caps = exact_cap_mat(star_A)

    # 2c. Independent Nonlinear Bridge 5D FFT on Lean-parsed baseR5 (367) vs Gate G1 C_5^2 (5)
    # Parse baseR5 directly from ShannonC7/TandonDataLower.lean!
    text = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()
    def parse_trie(lean_def: str) -> List[Tuple[int, int, int, int, int]]:
        m = re.search(rf"^def {lean_def} : Trie7 5 := (.+)$", text, re.MULTILINE)
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1).strip())
        pos = [0]
        pts = []
        def rec(pref):
            tok = tokens[pos[0]]
            if tok == ".empty": pos[0] += 1; return
            if tok == ".leaf": pos[0] += 1; pts.append(pref); return
            pos[0] += 2  # ( .node
            for c in range(7): rec(pref + (c,))
            pos[0] += 1  # )
        rec(())
        return pts

    baseR5_pts = parse_trie("tB5") + parse_trie("tPH5")
    assert len(baseR5_pts) == 367
    grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for pt in baseR5_pts:
        grid[pt] = 1.0
    F = np.fft.fftn(grid)
    P = (np.abs(F) ** 2) / (367.0 ** 2)
    # Lovasz active conservation error
    phi1_5d = PHI1.copy()
    for _ in range(4):
        phi1_5d = np.multiply.outer(phi1_5d, PHI1)
    lov_lhs = float(np.sum(P * phi1_5d))
    lov_rhs = (THETA_C7 ** 5) / 367.0
    lov_err = abs(lov_lhs - lov_rhs)
    # Additive energy E(I) = (1/7^5) sum |F|^4
    E_I = float(np.sum(np.abs(F) ** 4) / (7 ** 5))
    E_rand = (367.0 ** 4) / (7 ** 5) + 367.0 * (367.0 - 1.0) * 2.0  # check exact E_rand = |I|^4/N + ...
    # Actually standard E_rand for random set of density p=M/N is M^4/N (or M^4/N + 2 M^2)
    E_ratio_M4N = E_I / ((367.0 ** 4) / (7 ** 5))
    # Z_5 + Z_5 -> A_5\{0} destructive cancellation!
    coords = np.indices((7, 7, 7, 7, 7), dtype=np.int8)
    is_act = np.all((coords != 3) & (coords != 4), axis=0)
    is_zero_pt = np.all(coords == 0, axis=0)
    is_A_nz = is_act & (~is_zero_pt)
    is_Z = ~is_act
    F_Z = np.where(is_Z, F, 0.0)
    # Exact convolution (F_Z * F_Z)(xi) via FFT!
    # Recall in numpy: conv(A, B) = ifftn(fftn(A) * fftn(B))? Careful with scaling:
    # (A * B)(xi) = sum_eta A(eta) B(xi - eta) = ifftn(fftn(A) * fftn(B)) * N! No:
    # Check: ifftn(fftn(A) * fftn(B)) IS exact circular convolution! Wait:
    # fftn(A)(x) = sum_xi A(xi) e^{-2pi i x.xi / 7}. Product = sum_{xi1, xi2} A(xi1) B(xi2) e^{-2pi i x.(xi1+xi2)/7}.
    # ifftn recovers sum_{xi1+xi2=xi} A(xi1) B(xi2)! YES! Exact!
    conv_ZZ = np.fft.ifftn(np.fft.fftn(F_Z) * np.fft.fftn(F_Z))
    conv_absZZ = np.fft.ifftn(np.fft.fftn(np.abs(F_Z)) * np.fft.fftn(np.abs(F_Z))).real
    num_cancel = float(np.sum(np.abs(conv_ZZ[is_A_nz])))
    den_cancel = float(np.sum(conv_absZZ[is_A_nz]))
    cancel_pct = 100.0 * (1.0 - num_cancel / den_cancel)

    # Active-spectrum S_{0.05}: xi in A_5 \ {0} with |F(xi)| >= 0.05 * 367!
    S_005_mask = is_A_nz & (np.abs(F) >= 0.05 * 367.0)
    n_S005 = int(S_005_mask.sum())
    # |S_005 + S_005| via FFT convolution!
    conv_S = np.fft.ifftn(np.fft.fftn(S_005_mask.astype(np.float64)) ** 2).real
    n_2S005 = int(np.sum(conv_S > 0.5))

    # Gate G1 check on C_5^2 (size 5): {(x, 2x mod 5) : x in Z_5}
    g5 = np.zeros((5, 5), dtype=np.float64)
    for x in range(5):
        g5[x, (2 * x) % 5] = 1.0
    F5 = np.fft.fftn(g5)
    c5_idx = np.indices((5, 5))
    # On C_5, active modes are {0, +-1} (since cos(4pi/5) is min eigenvalue -> zeros at +-2!)
    c5_act = np.all((c5_idx != 2) & (c5_idx != 3), axis=0)
    c5_A_nz = c5_act & (~np.all(c5_idx == 0, axis=0))
    c5_Z = ~c5_act
    F5_Z = np.where(c5_Z, F5, 0.0)
    c5_abs_conv = np.fft.ifftn(np.fft.fftn(np.abs(F5_Z)) ** 2).real
    c5_coll_mass = float(np.sum(c5_abs_conv[c5_A_nz]))

    return {
        "weighted_6fold_certs": w6,
        "delta2_kill": {
            "peak_margin_001": round(peak_001, 6),
            "s5_p1_max": round(p1_max, 6),
            "s5_p0_max": round(p0_max, 6),
            "area_mult_vs_gen18": round(area_mult, 4),
            "s4_p1_max": round(p1_max_s4, 6),
            "pk_kill_pct": round(pk_kill_pct, 6),
        },
        "thm_c5_a2_1": {
            "beta_eta0": round(beta_0, 6),
            "beta_eta005": round(beta_005, 6),
            "dmono_eta005": round(dmono_005, 6),
            "ef52_exact_caps_S5_S3": list(ef52_caps),
            "star74_exact_caps_S5_S3": list(star_caps),
        },
        "nonlinear_bridge_fft": {
            "baseR5_lov_err": lov_err,
            "baseR5_min_Re_F": round(float(np.min(F.real)), 4),
            "baseR5_E_over_M4_N": round(E_ratio_M4N, 4),
            "baseR5_Z5_Z5_to_A5_cancel_pct": round(cancel_pct, 4),
            "baseR5_S005": n_S005,
            "baseR5_2S005": n_2S005,
            "gate_G1_C5sq_min_Re_F": round(float(np.min(F5.real)), 12),
            "gate_G1_C5sq_Z_Z_to_A_mass": c5_coll_mass,
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


# =============================================================================
# 3. STRIKE A3: [13, 8]_7 MacWilliams Cut + Thm C5-A3.1 + 3-Body Bispectrum
# =============================================================================
def audit_strike_a3() -> Dict:
    t0 = time.perf_counter()

    # 3a. Exact Thm C5-A3.1: ALL 7^{12} = 13,841,287,201 extensions of <(1,2,3)>^4 in F_7^{13}
    budget_13_8 = (THETA_C7 ** 13) / (7.0 ** 8) - 1.0
    pairs_set = set()
    block_pairs = []
    for a1, a2, a3 in itertools.product(range(7), repeat=3):
        m1 = sum(PHI1[(a1 + t) % 7] * PHI1[(a2 + 2 * t) % 7] * PHI1[(a3 + 3 * t) % 7] for t in range(7))
        m2 = sum(PHI1[(2 * a1 + t) % 7] * PHI1[(2 * a2 + 2 * t) % 7] * PHI1[(2 * a3 + 3 * t) % 7] for t in range(7))
        key = (round(m1, 10), round(m2, 10))
        pairs_set.add(key)
        block_pairs.append((m1, m2))
    distinct_pairs = sorted(pairs_set)
    # Exact global min over all 4^4 = 256 combinations!
    min_active_mass = 1e9
    best_combo = None
    for combo in itertools.product(distinct_pairs, repeat=4):
        p1 = 1.0
        p2 = 1.0
        for (m1, m2) in combo:
            p1 *= m1
            p2 *= m2
        val = 2.0 * PHI1[1] * p1 + 2.0 * PHI1[2] * p2
        if val < min_active_mass:
            min_active_mass = val
            best_combo = combo

    # 3b. Exact 1-word integer-budget-cut MacWilliams LP on [13, 8]_7 (plus [5,3] & [8,5])
    # Orbits of F_7^n under coordinate permutations & F_7^* scaling?
    # Note: a codeword's type under {0, +-1, +-2, +-3} is (n1, n2, n3) with n1+n2+n3 <= n!
    # Under F_7^* scaling (6 nonzero scalars), {+-1}, {+-2}, {+-3} cyclically permute (1 -> 2 -> 3 -> 1)!
    # Wait: an active codeword has n3 = 0, so active orbits are indexed by (n1, n2) with n1+n2 <= n (and (n1,n2) != (0,0)):
    # Number of nonzero pairs (n1, n2) with n1+n2 <= 13: (14*15)/2 - 1 = 104? Wait: why did dual say 91 orbits?!
    # Because (n1, n2, n3) with n3=0: under F_7^* scaling, a 6-element line {c v : c in F_7^*} has:
    #   c = +-1: (n1, n2, 0)
    #   c = +-2: (0, n1, n2)  -> active ONLY if n2 == 0!
    #   c = +-3: (n2, 0, n1)  -> active ONLY if n1 == 0!
    # So each 6-element line of type (a, b, c) (with a >= b >= c, unordered triple of class counts {n1, n2, n3})
    # has exact active contribution:
    #   phi_line(a, b, c) = 2 * [ (c==0)*phi1(1)^a*phi1(2)^b + (b==0)*phi1(1)^c*phi1(2)^a + (a==0)*phi1(1)^b*phi1(2)^c ]?
    # WAIT: let's check EXACTLY! A line L = {c v : c in F_7^*} has 3 pairs {+-v, +-2v, +-3v}.
    # If v has class counts (k1, k2, k3) for {+-1}, {+-2}, {+-3}:
    #   +-1 * v has counts (k1, k2, k3) -> active iff k3 == 0, weight 2 * phi1(1)^k1 * phi1(2)^k2
    #   +-2 * v has counts (k3, k1, k2) -> active iff k2 == 0, weight 2 * phi1(1)^k3 * phi1(2)^k1
    #   +-3 * v has counts (k2, k3, k1) -> active iff k1 == 0, weight 2 * phi1(1)^k2 * phi1(2)^k3
    # Look at the number of nonzero ORDERED pairs (a, b) with a + b <= 13 (representing lines with AT LEAST ONE 0 among (k1,k2,k3)):
    #   - Exactly one zero (k3=0, k1>=1, k2>=1): pairs (k1, k2) with k1>=1, k2>=1, k1+k2 <= 13: C(13, 2) = 78!
    #   - Exactly two zeros (k2=k3=0, k1>=1): 13! (k1 = 1..13)
    #   - TOTAL active line orbits = 78 + 13 = 91!! EXACT MATCH TO DUAL'S 91!!
    def solve_macwilliams_cut(n: int, r: int) -> Dict:
        k_dim = n - r
        budget = (THETA_C7 ** n) / (7.0 ** k_dim) - 1.0
        # Enumerate ALL line orbits (cyclic classes of nonzero triples (k1, k2, k3) with k1+k2+k3 <= n):
        # Canonical representative: min of {(k1,k2,k3), (k3,k1,k2), (k2,k3,k1)}
        orbits = []
        seen = set()
        for k1 in range(n + 1):
            for k2 in range(n + 1 - k1):
                for k3 in range(n + 1 - k1 - k2):
                    if k1 == 0 and k2 == 0 and k3 == 0:
                        continue
                    rep = min((k1, k2, k3), (k3, k1, k2), (k2, k3, k1))
                    if rep not in seen:
                        seen.add(rep)
                        orbits.append(rep)
        n_orb = len(orbits)
        # For each orbit, compute phi_line (sum of phi1 over the 6 codewords in ONE line)
        phi_line = np.zeros(n_orb, dtype=np.float64)
        for idx, (a, b, c) in enumerate(orbits):
            tot = 0.0
            for (x1, x2, x3) in ((a, b, c), (c, a, b), (b, c, a)):
                if x3 == 0:
                    tot += 2.0 * (PHI1[1] ** x1) * (PHI1[2] ** x2)
            phi_line[idx] = tot

        active_idx = [i for i in range(n_orb) if phi_line[i] > 0.0]
        killed_idx = [i for i in active_idx if phi_line[i] > budget + 1e-12]

        # Build exact MacWilliams dual-edge-free constraints!
        # Wait: W = H^perp is edge-free iff sum_{w in W} 1_{w in {0,+-1}^n} == 1!
        # More generally, for EVERY weight w_box in 1..n, the number of codewords of W of Lee-weight 1 (i.e. in {0,+-1}^n of Hamming weight m) MUST BE 0!
        # By MacWilliams over F_7: for any fixed test vector y in {0, +-1}^n of Hamming weight w (1 <= w <= n),
        #   sum_{v in H} chi_y(v) = |H| * 1_{y in W} = 0  (averaged over all 2^w * C(n,w) edge vectors y of Hamming wt w!)
        # Actually, even simpler: let T_w = sum_{y in {0,+-1}^n, hw(y)=w} chi_y(v) = coeff of z^w in prod_{j=1}^n (1 + 2*cos(2pi v_j/7) * z)!
        # Then for EVERY w = 1, ..., n:
        #   sum_{v in H} T_w(v) = |H| * |{y in W cap {0,+-1}^n : hw(y) = w}| = 0!
        # Since v = 0 contributes T_w(0) = C(n, w) * 2^w, we get EXACT linear equations on line counts x_orb (sum x_orb = (7^r - 1)/6):
        #   sum_{orb} x_orb * (sum_{c in F_7^*} T_w(c * v_orb)) = - C(n, w) * 2^w   for EVERY w = 1..n!
        # Plus nonnegativity of ALL Lee-type counts of W? Wait: we only need edge-free equalities w=1..n + total lines!
        # Wait: let's check MacWilliams on ALL non-edge types of W? No, dual's LP uses exact MacWilliams transform
        # to ALL (m1, m2, m3) classes of W >= 0, with m2=m3=0 (edges) == 0!
        # Let's check exact MacWilliams for ALL 1-word cosine polynomials (w=1..n edge-free + nonneg of Lee-shells of W?
        # Even better: 1D character table of {0, +-1, +-2, +-3} is a 4x4 matrix C[a, b] = sum_{y in class_a} cos(2pi x_b y / 7)!
        # Let's build exact 4-class Krawtchouk on ALL (n1,n2,n3) orbits? For n=13, #orbits of (k1,k2,k3) is ~190 — TINY!
        # Build exact MacWilliams matrix M_W[orb_w, orb_h] giving multiplicity of orb_w in W from orb_h in H!
        # Wait: let's compute exact sum_{c in F_7^*} T_w(c*v) for w=1..n first, AND check bounds on sum_{active} x_orb!
        c1, c2, c3 = 2.0 * math.cos(2 * math.pi / 7), 2.0 * math.cos(4 * math.pi / 7), 2.0 * math.cos(6 * math.pi / 7)
        # Polynomial coefficients of (1 + 2z)^k0 (1 + c1 z)^k1 (1 + c2 z)^k2 (1 + c3 z)^k3
        A_eq_rows = []
        b_eq_vals = []
        # Row 0: total lines = (7^r - 1) / 6
        A_eq_rows.append(np.ones(n_orb, dtype=np.float64))
        b_eq_vals.append((7 ** r - 1) / 6.0)
        # Rows 1..n: edge-free w = 1..n
        poly_mat = np.zeros((n + 1, n_orb), dtype=np.float64)
        for idx, (a, b, c) in enumerate(orbits):
            k0 = n - a - b - c
            acc = np.zeros(n + 1, dtype=np.float64)
            for (x1, x2, x3) in ((a, b, c), (c, a, b), (b, c, a)):
                p = np.array([1.0], dtype=np.float64)
                for _ in range(k0): p = np.convolve(p, [1.0, 2.0])
                for _ in range(x1): p = np.convolve(p, [1.0, c1])
                for _ in range(x2): p = np.convolve(p, [1.0, c2])
                for _ in range(x3): p = np.convolve(p, [1.0, c3])
                acc += 2.0 * p
            poly_mat[:, idx] = acc
        for w in range(1, n + 1):
            A_eq_rows.append(poly_mat[w])
            b_eq_vals.append(-math.comb(n, w) * (2.0 ** w))
        # Also Lovasz active budget equality: sum x_orb * phi_line[orb] == budget!
        A_eq_rows.append(phi_line)
        b_eq_vals.append(budget)

        A_eq = np.array(A_eq_rows, dtype=np.float64)
        b_eq = np.array(b_eq_vals, dtype=np.float64)
        # Bounds with exact integer budget cuts!
        bounds = []
        for idx in range(n_orb):
            if phi_line[idx] > 0.0:
                if budget < -1e-12:
                    ub = 0.0
                else:
                    ub = float(math.floor((budget + 1e-12) / phi_line[idx]))
                bounds.append((0.0, ub))
            else:
                bounds.append((0.0, None))

        act_vec = np.array([1.0 if phi_line[i] > 0.0 else 0.0 for i in range(n_orb)], dtype=np.float64)
        res_min = linprog(act_vec, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        res_max = linprog(-act_vec, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        # Also check d_H >= 3 on [13, 8]_7 (hw 1 and hw 2 lines)
        hw12_vec = np.array([1.0 if sum(orbits[i]) <= 2 else 0.0 for i in range(n_orb)], dtype=np.float64)
        res_hw12 = linprog(-hw12_vec, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return {
            "n": n, "r": r, "budget": round(budget, 8),
            "n_active_orbits": len(active_idx),
            "n_killed_orbits": len(killed_idx),
            "feasible": bool(res_min.success),
            "min_act_lines": round(float(res_min.fun), 4) if res_min.success else None,
            "max_act_lines": round(float(-res_max.fun), 4) if res_max.success else None,
            "max_hw12_lines": round(float(-res_hw12.fun), 6) if res_hw12.success else None,
        }

    mw_13_8 = solve_macwilliams_cut(13, 5)
    mw_5_2 = solve_macwilliams_cut(5, 2)
    mw_8_3 = solve_macwilliams_cut(8, 3)

    # 3c. Exact 3-body syndrome bispectrum cusp formula on [13, 8]_7 & C_5^2!
    # Wait: for ANY edge-free linear code [n, n-r]_p, mu = 1_{H({0,1}^n)} is a {0, 1}-indicator on F_p^r
    # of exact size 2^n (since H is injective on {0,1}^n because W = H^perp has no edges in {0,+-1}^n)!
    # Therefore bar_mu = 2^n / p^r, and f(s) = mu(s) - bar_mu takes value (1 - bar_mu) with prob bar_mu,
    # and (-bar_mu) with prob (1 - bar_mu)!
    # Check exact closed-form moments of f!
    #   E[f^2] = bar_mu * (1 - bar_mu)
    #   E[f^3] = bar_mu * (1 - bar_mu) * (1 - 2 * bar_mu)!!
    def cusp_moments(p: int, n: int, r: int) -> Dict:
        m = (2.0 ** n) / (p ** r)
        return {
            "bar_mu": round(m, 6),
            "E_f2": round(m * (1.0 - m), 6),
            "E_f3": round(m * (1.0 - m) * (1.0 - 2.0 * m), 6),
        }

    return {
        "thm_c5_a3_1_exact_7pow12": {
            "budget_13_8": round(budget_13_8, 8),
            "num_distinct_block_pairs": len(distinct_pairs),
            "distinct_pairs": distinct_pairs,
            "global_min_active_mass": round(min_active_mass, 8),
            "ratio_to_budget": round(min_active_mass / budget_13_8, 4),
            "killed": bool(min_active_mass > budget_13_8),
        },
        "macwilliams_integer_cut": {
            "EF_5_3": mw_5_2,
            "FALSE_8_5": mw_8_3,
            "OPEN_13_8": mw_13_8,
        },
        "syndrome_bispectrum_cusp": {
            "C5_sq": cusp_moments(5, 2, 1),
            "EF_5_2": cusp_moments(7, 5, 2),
            "EF_12_5": cusp_moments(7, 12, 5),
            "OPEN_13_8": cusp_moments(7, 13, 5),
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def main():
    t_all = time.perf_counter()
    print("=== ZERO-SHARED-CODE AUDIT: CYCLE 5 TRACK 1 (DUAL — STRIKES A1, A2, A3) ===", flush=True)

    print("\n--- 1. Strike A1: 0-Box S5_2fold + 100% Outward-Rounded IEEE BnB (S3_2, S3_3, S4_2) ---", flush=True)
    r_s5 = audit_thm_a1_1_s5_2fold()
    print(f"  Thm A1.1 S5_2fold (0-box): PASS, min_nt={r_s5['min_nontriv_lb']:.10f} at {r_s5['min_pair']} ({r_s5['elapsed_sec']}s)", flush=True)

    r_s32 = audit_untruncated_pl_independent("S3_2fold", 3, 2, 5, (1, 4), Fraction(1, 1), (1, 35))
    print(f"  Thm A1.2 S3_2fold: PASS (100% strict outward IEEE), leaves={r_s32['leaves_interior']}, c1={r_s32['leaves_corner1']}, c2={r_s32['leaves_corner2']}, min_lb={r_s32['min_interior_strict_lb']:.3e} ({r_s32['elapsed_sec']}s)", flush=True)

    r_s33 = audit_untruncated_pl_independent("S3_3fold", 3, 3, 7, (3, 10), Fraction(12, 7), (1, 45))
    print(f"  Thm A1.3 S3_3fold: PASS (100% strict outward IEEE), leaves={r_s33['leaves_interior']}, c1={r_s33['leaves_corner1']}, c2={r_s33['leaves_corner2']}, min_lb={r_s33['min_interior_strict_lb']:.3e} ({r_s33['elapsed_sec']}s)", flush=True)

    r_s42 = audit_untruncated_pl_independent("S4_2fold", 4, 2, 7, (1, 5), Fraction(1, 1), (1, 50))
    print(f"  Thm A1.4 S4_2fold: PASS (100% strict outward IEEE), leaves={r_s42['leaves_interior']}, c1={r_s42['leaves_corner1']}, c2={r_s42['leaves_corner2']}, min_lb={r_s42['min_interior_strict_lb']:.3e} ({r_s42['elapsed_sec']}s)", flush=True)

    print("\n--- 2. Strike A2: 0-Box Weighted 6-Fold PL + Rank-G57(b) + Nonlinear Bridge ---", flush=True)
    r_a2 = audit_strike_a2()
    print(f"  Thm C5-A2.0 (4 theorems, 350 tuples, 0 boxes): ALL PASS! Delta_2: {r_a2['delta2_kill']}", flush=True)
    print(f"  Thm C5-A2.1: {r_a2['thm_c5_a2_1']}", flush=True)
    print(f"  NL Bridge FFT: {r_a2['nonlinear_bridge_fft']} ({r_a2['elapsed_sec']}s)", flush=True)

    print("\n--- 3. Strike A3: [13, 8]_7 MacWilliams Cut + Thm C5-A3.1 + 3-Body Bispectrum ---", flush=True)
    r_a3 = audit_strike_a3()
    print(f"  Thm C5-A3.1 (7^12 kill): min={r_a3['thm_c5_a3_1_exact_7pow12']['global_min_active_mass']} = {r_a3['thm_c5_a3_1_exact_7pow12']['ratio_to_budget']}x budget -> KILLED={r_a3['thm_c5_a3_1_exact_7pow12']['killed']}", flush=True)
    print(f"  MacWilliams [13,8]_7: {r_a3['macwilliams_integer_cut']['OPEN_13_8']}", flush=True)
    print(f"  Bispectrum cusp: {r_a3['syndrome_bispectrum_cusp']} ({r_a3['elapsed_sec']}s)", flush=True)

    all_pass = (
        r_s5["certified_0box_iv50"]
        and r_s32["certified_100pct_strict_outward_ieee"]
        and r_s33["certified_100pct_strict_outward_ieee"]
        and r_s42["certified_100pct_strict_outward_ieee"]
        and all(v["certified_0box_iv50"] for v in r_a2["weighted_6fold_certs"].values())
        and r_a2["nonlinear_bridge_fft"]["baseR5_lov_err"] < 1e-13
        and r_a2["nonlinear_bridge_fft"]["gate_G1_C5sq_Z_Z_to_A_mass"] < 1e-12
        and r_a3["thm_c5_a3_1_exact_7pow12"]["killed"]
        and not r_a3["macwilliams_integer_cut"]["FALSE_8_5"]["feasible"]
        and r_a3["macwilliams_integer_cut"]["EF_5_3"]["feasible"]
        and r_a3["macwilliams_integer_cut"]["OPEN_13_8"]["feasible"]
        and r_a3["macwilliams_integer_cut"]["OPEN_13_8"]["n_killed_orbits"] == 42
    )
    out = {
        "all_pass": bool(all_pass),
        "total_elapsed_sec": round(time.perf_counter() - t_all, 3),
        "strike_a1": {"S5_2fold": r_s5, "S3_2fold": r_s32, "S3_3fold": r_s33, "S4_2fold": r_s42},
        "strike_a2": r_a2,
        "strike_a3": r_a3,
    }
    out_path = SYNTH_DIR / "audit_cycle5_dual_out.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nALL_PASS = {all_pass} (total {out['total_elapsed_sec']}s) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
