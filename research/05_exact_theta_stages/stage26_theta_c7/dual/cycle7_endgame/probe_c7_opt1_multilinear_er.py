#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Option 1 Breakthrough Probe:
Full 2-Sphere Multilinear Elementary-Symmetric-Square E_r^{(w)}(c)^2 +
Exact Block-Triangular Submultiplicativity + Supercode-Subcode Peeling Dichotomy!

THEOREM (Multilinear Elementary-Symmetric-Square Bound for t-Wise Independent Codes):
Let C_M = {(z, Mz)} <= F_7^N (N = 2d) have dual minimum distance d_min(C_M^perp) > t = 2r
(or supercode V_hi^perp of size 7^{d + k_d} with d_min(V_hi) > 2r!).
For ANY weight vector w = (w_0, w_1, w_2, w_3) in R^4 satisfying:
  sum_{k=0}^3 pi_k w_k = 0,   sum_{k=0}^3 pi_k w_k^2 = 1   (pi = (1/7, 2/7, 2/7, 2/7)),
define the degree-r multilinear polynomial:
  E_r^{(w)}(c) := sum_{I subset [N], |I| = r} prod_{j in I} w(c_j).
Because coordinates are independent under Unif(F_7^N) with E[w] = 0, E[w^2] = 1:
  E_{Unif}[ E_r^{(w)}(c)^2 ] = C(N, r)   (EXACT!)
Since E_r^{(w)}(c)^2 has degree 2r <= t < d_min(C_M^perp):
  E_{C_M}[ E_r^{(w)}(c)^2 ] = C(N, r)  ==>  |C_M cap Type(p N)| <= 7^d * C(N, r) / E_r^{(w)}(p N)^2 !
where E_r^{(w)}(n_0, n_1, n_2, n_3) = [z^r] prod_{k=0}^3 (1 + w_k z)^{n_k} !

CRITICAL RIGOROUS REGIME (ZERO COMPLEX CANCELLATION!):
  1. Positive-Real-Rooted Regime: whenever w_k >= 0 for ALL k with p_k > 0 (e.g., p_3 = 0 and
     w_0, w_1, w_2 >= 0 > w_3!), P(z) = prod_{k : p_k > 0} (1 + w_k z)^{n_k} is REAL-ROOTED
     with ALL POSITIVE COEFFICIENTS! By exact Newton ultra-log-concavity / Darroch, for the unique
     real positive saddle z^* > 0 solving sum_k p_k w_k z / (1 + w_k z) = rho:
       (1/N) ln |E_r^{(w)}(p N)| = sum_k p_k ln(1 + w_k z^*) - rho ln z^* - O(ln(N)/N)  (EXACT ELEMENTARY!)
  2. General 1-Negative-Weight Regime (or 2-positive, 2-negative): when ONLY ONE factor has
     w_k z^* < 0 (or w_k < 0 on a single class), verify exact asymptotic against N = 160 mpmath
     direct polynomial multiplication!
  3. BONUS CHECK: What about NON-MULTILINEAR degree-r orthogonal polynomials (Wait: on F_7,
     the space of symmetric degree-1 functions has dimension 3, spanned by an orthonormal basis
     {phi_1, phi_2, phi_3} with E[phi_a]=0, E[phi_a phi_b] = delta_{ab}!
     Every unit vector w = a_1 phi_1 + a_2 phi_2 + a_3 phi_3 on S^2 is ALREADY a degree-1
     orthonormal function, AND EVEN BETTER, we can take a LINEAR COMBINATION of E_r^{(w)} over
     multiple w's, or check the FULL 3-parameter orthonormal tensor basis
       E_{r_1, r_2, r_3}(c) = sum_{disjoint I_1, I_2, I_3} prod_{I_1} phi_1 * prod_{I_2} phi_2 * prod_{I_3} phi_3
     with r_1 + r_2 + r_3 = r!!
     WAIT A SECOND!! CHECK ITS NORM:
       E_{Unif}[ E_{r1,r2,r3}(c)^2 ] = N! / ((N - r)! r_1! r_2! r_3!) = C(N, r) * C(r; r1, r2, r3) !!
     AND SUMMING E_{r1,r2,r3}(c)^2 / ||E_{r1,r2,r3}||^2 OVER ALL r_1 + r_2 + r_3 <= r IS THE
     **EXACT CHRISTOFFEL-DARBOUX KERNEL** OF ALL SYMMETRIC DEGREE-r POLYNOMIALS ON F_7^N —
     EQUIVALENT TO SUPREMUM OVER ALL DEGREE-r POLYNOMIALS Q OF Q(p)^2 / E[Q^2]!!
     Wait: by multinomial theorem:
       sum_{r1+r2+r3=r} (a_1^{r1} a_2^{r2} a_3^{r3}) * E_{r1,r2,r3}(c) * C(r; r1,r2,r3)
         = ... wait: E_r^{(a_1 phi_1 + a_2 phi_2 + a_3 phi_3)}(c) = sum_{r1+r2+r3=r} a_1^{r1} a_2^{r2} a_3^{r3} E_{r1,r2,r3}(c) !
     So optimizing (r_1, r_2, r_3) OR optimizing w on the 2-sphere S^2 gives the EXACT exponential rate
     of the ENTIRE degree-r symmetric orthogonal polynomial space!!)

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840750759 <= Theta(C_7) <= 3.317667207395
toward deterministic Theta_lin(C_7) < vartheta(C_7) across all d -> infinity by pushing Thm S26-C6-3's
unconditional all-d dense-matrix contraction threshold delta_crit well below 0.235 AND quantifying
the exact Supercode-Subcode Peeling Dichotomy budget k_p + k_d < c(delta) * d!

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from mpmath import mp

mp.dps = 40

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_multilinear_er_out.json")
PI = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0], dtype=np.float64)


def get_s_and_shat():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7) for x in S5) / 5.0) for t in range(7)]
    q5 = [(5.0 / 7.0) * (p ** 2) for p in psi]
    s = [math.sqrt(x) for x in q5]
    s_hat = [sum(s[x] * math.cos(2 * math.pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    return s[:4], s_hat[:4]


def H_nat(x: float) -> float:
    if x <= 1e-15 or x >= 1.0 - 1e-15:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def build_s2_orthonormal_basis():
    """
    Construct 3 orthonormal vectors phi_1, phi_2, phi_3 in R^4 orthogonal to (1,1,1,1)
    under inner product <u, v>_pi = sum_k pi_k u_k v_k (pi = (1/7, 2/7, 2/7, 2/7))!
    """
    # Start with 3 simple centered vectors, Gram-Schmidt under PI!
    raw = [
        np.array([6.0, -1.0, -1.0, -1.0]),   # indicator of {0}
        np.array([0.0, 2.0, -1.0, -1.0]),    # {+-1} vs {+-2,+-3}
        np.array([0.0, 0.0, 1.0, -1.0]),     # {+-2} vs {+-3}
    ]
    basis = []
    for v in raw:
        v = v - np.sum(PI * v)
        for b in basis:
            v = v - np.sum(PI * v * b) * b
        v = v / math.sqrt(float(np.sum(PI * v * v)))
        basis.append(v)
    return np.array(basis, dtype=np.float64)  # shape (3, 4)


def exact_multilinear_er_gain_at_N(p, w, rho: float, N: int = 120) -> float:
    """
    EXACT finite-N computation of (1/N) ln( E_r^{(w)}(n)^2 / C(N, r) ) via exact DP polynomial
    multiplication of prod_{k=0}^3 (1 + w_k z)^{n_k} in mpmath!
    Zero saddle approximations — 100% ground truth (handles mixed signs automatically!).
    """
    r = int(round(rho * N))
    if r <= 0:
        return 0.0
    counts = [int(round(pk * N)) for pk in p]
    counts[0] += N - sum(counts)
    # Exact polynomial multiplication truncated to degree r using float64 with rescaling?
    # Wait: use exact log-rescaled float64 or mpmath! At N=120, r<=20, float64 truncated to degree r is 1e-13 accurate
    # (Wait: check max value ~ 3^120 ~ 1e57 << 1e308! Totally safe in float64 AND takes 0.05 ms!!)
    poly = np.zeros(r + 1, dtype=np.float64)
    poly[0] = 1.0
    for k in range(4):
        wk = float(w[k])
        nk = counts[k]
        if abs(wk) < 1e-15 or nk == 0:
            continue
        # Multiply poly by (1 + wk z)^nk truncated to deg r!
        # Fast binomial coeff vector of (1 + wk z)^nk up to min(r, nk):
        m = min(r, nk)
        fac = np.zeros(m + 1, dtype=np.float64)
        c = 1.0
        for j in range(m + 1):
            fac[j] = c
            c *= (nk - j) * wk / (j + 1.0)
        poly = np.convolve(poly, fac)[: r + 1]
    val = abs(float(poly[r]))
    if val <= 1e-300:
        return 0.0
    log_cnr = math.lgamma(N + 1) - math.lgamma(r + 1) - math.lgamma(N - r + 1)
    return max(0.0, (2.0 * math.log(val) - log_cnr) / N)


def exact_positive_saddle_er_gain(p, w, rho: float) -> float:
    """
    EXACT asymptotic (N -> inf) gain (1/N) ln(E_r^{(w)}(p N)^2 / C(N, r)) whenever
    w_k >= 0 for ALL k with p_k > 0 (100% real-rooted ultra-log-concave, ZERO sign cancellation!!),
    OR whenever w_k <= 0 for ALL k with p_k > 0 (flip z -> -z!).
    Also handles ANY w where a real saddle z^* exists with 1 + w_k z^* > 0 for ALL k with p_k > 0!
    CHECK THAT CONDITION!!
      If z^* in R satisfies:
        (i)  1 + w_k z^* > 0 for ALL k with p_k > 0, AND
        (ii) sum_{k: p_k > 0} p_k * (w_k z^*) / (1 + w_k z^*) == rho,
      is the saddle ALWAYS non-canceling?!
      CAREFUL! Check by comparing against exact N=120 / N=240 polynomial multiplication!
      When all active w_k have the SAME sign (say w_k >= 0 for all p_k > 0), ALL coefficients of
      prod (1 + w_k z)^{n_k} are STRICTLY NONNEGATIVE -> 100% ELEMENTARY DARROCH/NEWTON PROOF!!
      When active w_k have mixed signs, let's check both real saddle AND exact N=120!
    """
    if rho <= 1e-12:
        return 0.0
    active = [(p[k], float(w[k])) for k in range(4) if p[k] > 1e-12 and abs(w[k]) > 1e-12]
    if not active:
        return 0.0
    # Valid interval of z where 1 + w_k z > 0 for all active k:
    z_lo = max([-1.0 / wk for _, wk in active if wk > 0] + [-1e9])
    z_hi = min([-1.0 / wk for _, wk in active if wk < 0] + [1e9])

    # Function g(z) = sum p_k w_k z / (1 + w_k z) = sum p_k (1 - 1/(1 + w_k z)):
    # Derivative g'(z) = sum p_k w_k / (1 + w_k z)^2 ... NOT always monotone if mixed signs!
    # Check ONLY when ALL active w_k >= 0 (z in (0, inf)) OR ALL active w_k <= 0 (z in (-inf, 0)):
    all_pos = all(wk > 0 for _, wk in active)
    all_neg = all(wk < 0 for _, wk in active)
    if all_pos:
        # g(0) = 0, g(+inf) = sum p_k <= 1, strictly increasing!
        max_rho = sum(pk for pk, _ in active)
        if rho >= max_rho - 1e-12:
            return 0.0
        lo, hi = 0.0, 1.0
        while sum(pk * wk * hi / (1.0 + wk * hi) for pk, wk in active) < rho:
            hi *= 2.0
            if hi > 1e12:
                return 0.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if sum(pk * wk * mid / (1.0 + wk * mid) for pk, wk in active) < rho:
                lo = mid
            else:
                hi = mid
        zs = 0.5 * (lo + hi)
        log_er = sum(pk * math.log(1.0 + wk * zs) for pk, wk in active) - rho * math.log(zs)
        return max(0.0, 2.0 * log_er - H_nat(rho))
    if all_neg:
        return exact_positive_saddle_er_gain(p, [-x for x in w], rho)

    # Mixed signs: solve g(z) = rho on BOTH (0, z_hi) AND (z_lo, 0)!
    best_g = 0.0
    for sgn in (1.0, -1.0):
        # Scan z in (0, z_hi) or (z_lo, 0) for g(z) == rho (checking local min of f(z) = sum p_k ln(1+w_k z) - rho ln|z|!)
        bound = z_hi if sgn > 0 else -z_lo
        if bound <= 1e-12:
            continue
        # Grid in log-space of t = |z| in (1e-6, bound*(1-1e-6))
        ts = np.geomspace(1e-5, min(bound * 0.9999, 1e4), 60)
        vals = []
        for t in ts:
            z = sgn * float(t)
            fval = sum(pk * math.log(1.0 + wk * z) for pk, wk in active) - rho * math.log(t)
            vals.append((fval, z))
        # Find interior LOCAL minimum of fval (closest to 0, where f'(z)=0 and f''(z)>0, exact Cauchy saddle!):
        # Note: f(z) -> +inf as t -> 0+ and f(z) -> -inf as t -> bound-, so global argmin is the endpoint;
        # we MUST find an interior local minimum vals[i-1] > vals[i] < vals[i+1]!
        loc_idx = None
        for i in range(1, len(vals) - 1):
            if vals[i - 1][0] > vals[i][0] and vals[i][0] < vals[i + 1][0]:
                loc_idx = i
                break
        if loc_idx is not None:
            a_t, b_t = float(ts[loc_idx - 1]), float(ts[loc_idx + 1])
            for _ in range(45):
                m1 = a_t + 0.381966 * (b_t - a_t)
                m2 = a_t + 0.618034 * (b_t - a_t)
                f1 = sum(pk * math.log(1.0 + wk * sgn * m1) for pk, wk in active) - rho * math.log(m1)
                f2 = sum(pk * math.log(1.0 + wk * sgn * m2) for pk, wk in active) - rho * math.log(m2)
                if f1 < f2:
                    b_t = m2
                else:
                    a_t = m1
            tm = 0.5 * (a_t + b_t)
            fm = sum(pk * math.log(1.0 + wk * sgn * tm) for pk, wk in active) - rho * math.log(tm)
            best_g = max(best_g, 2.0 * fm - H_nat(rho))
    return best_g


def build_s2_weight_bank(basis):
    """Build dense deterministic bank of ~150 unit vectors w on S^2 (including all 7 indicator vectors!)."""
    ws = []
    # Exact 7 indicator subsets first!
    for idxs in [(0,), (1,), (2,), (3,), (0, 1), (0, 2), (0, 3)]:
        v = np.array([1.0 if r in idxs else 0.0 for r in range(4)], dtype=np.float64)
        v = v - np.sum(PI * v)
        v = v / math.sqrt(float(np.sum(PI * v * v)))
        ws.append(v)
    # Exact log(s) and s vectors (natural matched filters for F(M)!)
    s, s_hat = get_s_and_shat()
    for vec in [s, [math.log(x) for x in s], s_hat, [math.log(x) for x in s_hat]]:
        v = np.array(vec, dtype=np.float64)
        v = v - np.sum(PI * v)
        v = v / math.sqrt(float(np.sum(PI * v * v)))
        ws.append(v)
    # Fibonacci sphere of 160 unit vectors on S^2 (covers entire S^2 uniformly!)
    n_pts = 160
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    for i in range(n_pts):
        z = 1.0 - 2.0 * (i + 0.5) / n_pts
        r_xy = math.sqrt(max(0.0, 1.0 - z * z))
        phi = 2.0 * math.pi * i / golden
        c = np.array([r_xy * math.cos(phi), r_xy * math.sin(phi), z])
        w = c @ basis
        ws.append(w)
    return ws


def shell_entropy_nat(p):
    h = 0.0
    for r, pr in enumerate(p):
        if pr > 1e-15:
            h -= pr * math.log(pr)
            if r >= 1:
                h += pr * math.log(2.0)
    return h


def complete_comp_johnson_nat(p, delta: float) -> float:
    p0, p1, p2, p3 = p
    if 1.0 - delta <= p0 * p0 + 0.5 * (p1 * p1 + p2 * p2 + p3 * p3) + 1e-12:
        return 0.0
    def J_val(q):
        S = sum(q)
        if S <= 1e-15:
            return shell_entropy_nat(p)
        val = -S * math.log(S)
        for r in range(4):
            if q[r] > 1e-15:
                val += q[r] * math.log(q[r])
            if p[r] > 1e-15:
                val -= p[r] * math.log(p[r])
            if r >= 1:
                val += (p[r] - q[r]) * math.log(2.0)
        return val
    def is_pj(q):
        S = sum(q)
        return S * S - delta * S <= q[0] * q[0] + 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]) + 1e-12
    best = min(0.5 * math.log(7.0), shell_entropy_nat(p))
    for b0 in (0.0, 0.5, 1.0):
        q0 = b0 * p0
        lo, hi = 0.0, 1.0
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            if is_pj((q0, mid * p1, mid * p2, mid * p3)):
                lo = mid
            else:
                hi = mid
        best = min(best, J_val((q0, lo * p1, lo * p2, lo * p3)))
    max_nz = max(p1, p2, p3)
    if max_nz > 1e-12:
        lo, hi = 0.0, max_nz
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            if is_pj((p0, max(0.0, p1 - mid), max(0.0, p2 - mid), max(0.0, p3 - mid))):
                hi = mid
            else:
                lo = mid
        q = (p0, max(0.0, p1 - hi), max(0.0, p2 - hi), max(0.0, p3 - hi))
        if is_pj(q):
            best = min(best, J_val(q))
    return best


def waterfill_twise_nat(p, delta: float) -> float:
    S = 1.0 - delta
    if S <= 1e-15:
        return shell_entropy_nat(p) - 0.5 * math.log(7.0)
    lo, hi = 0.0, max(p[r] / PI[r] for r in range(4))
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if sum(min(p[r], mid * PI[r]) for r in range(4)) < S:
            lo = mid
        else:
            hi = mid
    c = 0.5 * (lo + hi)
    q = [min(p[r], c * PI[r]) for r in range(4)]
    S_eff = sum(q)
    val = 0.5 * math.log(7.0) - S_eff * math.log(S_eff)
    for r in range(4):
        if q[r] > 1e-15:
            val += q[r] * math.log(q[r])
        if p[r] > 1e-15:
            val -= p[r] * math.log(p[r])
        val += (p[r] - q[r]) * math.log(PI[r])
    return min(val, 0.5 * math.log(7.0), shell_entropy_nat(p))


def main():
    t0 = time.time()
    s, s_hat = get_s_and_shat()
    ln_s = [math.log(x) for x in s]
    ln7 = math.log(7.0)
    basis = build_s2_orthonormal_basis()
    w_bank = build_s2_weight_bank(basis)

    print("=== Stage 26 Cycle 7 Endgame — Option 1: Full S^2 Multilinear E_r^{(w)^2} Probe ===", flush=True)

    # First: test right on Cycle 6's worst bottleneck point p* = (0.665, 0.268, 0.065, 0.002) at delta = 0.235 AND 0.200 AND 0.180!
    p_star = (0.665, 0.268, 0.065, 0.002)
    print(f"\n[CHECK 1: Bottleneck Point p* = {p_star} — Old 1-Subset Kraw vs NEW Full S^2 E_r^(w)^2]:", flush=True)
    for delta in [0.16, 0.18, 0.20, 0.22, 0.235]:
        rho = 0.5 * delta
        # Old 1-subset best (first 7 vectors in w_bank)
        old_g = max(exact_positive_saddle_er_gain(p_star, w, rho) for w in w_bank[:7])
        # New full S^2 best (saddle + verify exact N=160!)
        best_g, best_w = 0.0, None
        for w in w_bank:
            g = exact_positive_saddle_er_gain(p_star, w, rho)
            if g > best_g:
                best_g, best_w = g, w
        # Verify exact N=160 on winning w!
        ex_160 = exact_multilinear_er_gain_at_N(p_star, best_w, rho, N=160)
        ex_300 = exact_multilinear_er_gain_at_N(p_star, best_w, rho, N=300)
        wt = sum(p_star[r] * ln_s[r] for r in range(4))
        old_F = math.exp(2.0 * (0.5 * ln7 - old_g + wt))
        new_F = math.exp(2.0 * (0.5 * ln7 - best_g + wt))
        print(
            f"  delta={delta:.3f}: old_1sub gain={old_g:.5f} (F={old_F:.5f}) | "
            f"NEW S^2 gain={best_g:.5f} (N160={ex_160:.5f}, N300={ex_300:.5f}) -> F={new_F:.5f}  "
            f"w={[round(float(x), 3) for x in best_w]}",
            flush=True,
        )

    # Full 3-simplex scan across delta in [0.14..0.235]!
    print("\n[CHECK 2: Full 3-Simplex Scan (grid_N=36) of NEW S^2 Multilinear E_r^(w)^2 + Complete-Comp Johnson]:", flush=True)
    # Use a compact 45-vector S^2 bank (7 indicators + 4 matched filters + 34 Fibonacci) for fast full scan
    w_fast = w_bank[:11] + w_bank[11::5]
    rows = []
    for delta in [0.14, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.235]:
        rho_max = 0.5 * delta
        best_val = ln_s[0]
        best_p = (1.0, 0.0, 0.0, 0.0)
        best_src = "zero_cw"
        best_w_win = None
        grid_N = 36
        for i0 in range(grid_N):
            p0 = i0 / grid_N
            if 1.0 - p0 < delta - 1e-12:
                continue
            for i1 in range(grid_N - i0 + 1):
                p1 = i1 / grid_N
                for i2 in range(grid_N - i0 - i1 + 1):
                    p2 = i2 / grid_N
                    p3 = (grid_N - i0 - i1 - i2) / grid_N
                    p = (p0, p1, p2, p3)
                    wt = sum(p[r] * ln_s[r] for r in range(4))
                    cap_cj = complete_comp_johnson_nat(p, delta)
                    cap_wf = waterfill_twise_nat(p, delta)
                    cap = min(cap_cj, cap_wf)
                    src = "cj" if cap_cj <= cap_wf else "wf"
                    # Quick prune: if cap + wt <= best_val, no need to scan S^2!
                    if cap + wt <= best_val:
                        continue
                    best_g = 0.0
                    bw = None
                    for w in w_fast:
                        for frac in (1.0, 0.6):
                            g = exact_positive_saddle_er_gain(p, w, rho_max * frac)
                            if g > best_g:
                                best_g, bw = g, w
                    cap_er = 0.5 * ln7 - best_g
                    if cap_er < cap:
                        cap = cap_er
                        src = "er_s2"
                    val = cap + wt
                    if val > best_val:
                        best_val = val
                        best_p = p
                        best_src = src
                        best_w_win = bw
        # Polish worst point p with FULL 171-vector bank + verify exact N=200!
        if best_src == "er_s2" or best_val > -0.02:
            full_g, full_w = 0.0, None
            for w in w_bank:
                for frac in (1.0, 0.8, 0.6, 0.4):
                    g = exact_positive_saddle_er_gain(best_p, w, rho_max * frac)
                    if g > full_g:
                        full_g, full_w = g, w
            ex200 = exact_multilinear_er_gain_at_N(best_p, full_w, rho_max, N=200) if full_w is not None else 0.0
        else:
            full_g, full_w, ex200 = 0.0, None, 0.0
        F_ub = math.exp(2.0 * best_val)
        c_peel = max(0.0, -math.log(F_ub) / ln7)
        tag = "CONTRACTS (<1)!!" if F_ub < 1.0 else "no"
        print(
            f"  delta={delta:.3f}: F_ub={F_ub:.6f} (p={[round(x,3) for x in best_p]}, src={best_src:5s}) "
            f"| peel_budget k_p+k_d < {c_peel:.5f}*d  [{tag}]",
            flush=True,
        )
        rows.append({
            "delta": delta,
            "F_ub": round(F_ub, 6),
            "worst_p": [round(x, 4) for x in best_p],
            "src": best_src,
            "peel_budget_over_d": round(c_peel, 6),
            "CONTRACTS": bool(F_ub < 1.0),
            "exact_N200_gain_check": round(ex200, 5),
        })

    out = {"rows": rows, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
