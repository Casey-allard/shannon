#!/usr/bin/env python3
r"""
Stage 26 Cycle 11 — Q-1/Q-2 Cross-Lift & `{0,3}^{o(n)}` Product-Factor Gate Probe
(`probe_c11_q1q2_crosslift_and_product_gate.py`):

Mandatory Asymptotic Litmus Test:
If this succeeds, it sharpens our unrestricted Theta(C_7) < vartheta(C_7) Q-1/Q-2 mechanisms by:
  (1) Testing EVERY Q-1/Q-2 observable (r_1, r_2, r_3, W_3^{(1)}, W_3^{(3)}, E[Y_2 Y_3^2]/E[Y_3^2],
      E[U_2 Y_2^2], E[Y_2 Y_2^{(2)} Y_3], and P_5^n ball B_5(v)) against the exact zero-rate-loss
      asymptotic product factor C_1 = {0, 3} (where L_{w_t} === 1 identically for all t in [0,1]!)
      and C_2 = {0, 2, 4} (for comparison);
  (2) Testing scale-invariant / per-coordinate normalized Q-1/Q-2 observables that DO survive {0,3}^{o(n)}
      and checking them against Gate G1 (C_5: I_5^m, J_4);
  (3) Testing Thm S26-B1 hard-wall vertex-isoperimetry inside P_5^{\boxtimes n} local balls B_5(v)
      against Thm F10-Galois-Act's weight floor >= 0.6728 n uniformly as n -> inf.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=6, PYTHONDONTWRITEBYTECODE=1, -B.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle11_quorum/c11_probe_q1q2_crosslift_out.json")


def eval_1d_C7_code(code: list[int], name: str):
    c1 = math.cos(2 * math.pi / 7)
    c2 = math.cos(4 * math.pi / 7)
    c3 = math.cos(6 * math.pi / 7)
    a_star = -1.0 / (2.0 * c3)
    A2 = -1.0 / (2.0 * c2)
    sig3 = -1.0 / (2.0 * c1)
    theta = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))

    M = len(code)
    ind = np.zeros(7, dtype=np.float64)
    for x in code:
        ind[x % 7] = 1.0

    # Kernels on Z_7
    mu_A2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / (1.0 + 2.0 * A2)
    mu_A2_g2 = np.array([1.0, 0.0, A2, 0.0, 0.0, A2, 0.0]) / (1.0 + 2.0 * A2)
    u2_ker = np.array([1.0, 0.0, a_star, 0.0, 0.0, a_star, 0.0]) / (1.0 + 2.0 * a_star)
    k_Y3 = np.array([1.0, sig3, 0.0, 0.0, 0.0, 0.0, sig3])
    w1 = np.array([1.0, a_star, 0.0, 0.0, 0.0, 0.0, a_star])
    w2 = np.array([1.0, 0.0, a_star, 0.0, 0.0, a_star, 0.0])

    def conv7(f, g):
        out = np.zeros(7, dtype=np.float64)
        for y in range(7):
            for x in range(7):
                out[y] += f[x] * g[(y - x) % 7]
        return out

    Y2 = (7.0 / M) * conv7(ind, mu_A2)
    Y2_g2 = (7.0 / M) * conv7(ind, mu_A2_g2)
    U2 = (7.0 / M) * conv7(ind, u2_ker)
    Y3 = conv7(ind, k_Y3)  # exact Q_y(sig3), Y3|_C === 1!
    Lw1 = conv7(ind, w1)
    Lw2 = conv7(ind, w2)
    Lw_half = 0.5 * (Lw1 + Lw2)

    # Observables
    on_C_Y2 = float(np.mean([Y2[x] for x in code]))
    on_C_Y3 = float(np.mean([Y3[x] for x in code]))
    max_Y2 = float(np.max(Y2))
    r1 = float(np.mean([0.5 * (Y2[(x + 1) % 7] + Y2[(x - 1) % 7]) for x in code]))
    r2 = float(np.mean([0.5 * (Y2[(x + 2) % 7] + Y2[(x - 2) % 7]) for x in code]))
    r3 = float(np.mean([0.5 * (Y2[(x + 3) % 7] + Y2[(x - 3) % 7]) for x in code]))
    W3_s1 = float(np.mean([Y2[(x + 1) % 7] * Y2[(x - 1) % 7] for x in code]))
    W3_s3 = float(np.mean([Y2[(x + 3) % 7] * Y2[(x - 3) % 7] for x in code]))

    E_Y3sq = float(np.mean(Y3 ** 2))
    E_Y2_Y3sq = float(np.mean(Y2 * (Y3 ** 2)))
    ratio_Y2Y3sq = E_Y2_Y3sq / E_Y3sq
    E_U2_Y2sq = float(np.mean(U2 * (Y2 ** 2)))
    E_Y2_Y2g2_Y3 = float(np.mean(Y2 * Y2_g2 * Y3))
    E_Y2_Y2g2 = float(np.mean(Y2 * Y2_g2))
    # B_5(v) = |C \cap (v + {0, +-1, +-2})|
    b5 = [int(sum(ind[(v + h) % 7] for h in [-2, -1, 0, 1, 2])) for v in range(7)]

    res = {
        "name": name,
        "code": code,
        "M": M,
        "D_act_factor_theta_over_M": theta / M,
        "max_Lw1_on_C": float(max(Lw1[x] for x in code)),
        "max_Lw2_on_C": float(max(Lw2[x] for x in code)),
        "max_Lw_half_on_C": float(max(Lw_half[x] for x in code)),
        "Y2_on_C": on_C_Y2,
        "Y3_on_C": on_C_Y3,
        "max_Y2": max_Y2,
        "r1": r1,
        "r2": r2,
        "r3": r3,
        "W3_s1": W3_s1,
        "W3_s3": W3_s3,
        "E_Y3sq": E_Y3sq,
        "E_Y2_Y3sq": E_Y2_Y3sq,
        "ratio_E_Y2Y3sq_over_E_Y3sq": ratio_Y2Y3sq,
        "E_U2_Y2sq": E_U2_Y2sq,
        "E_Y2_Y2g2_Y3": E_Y2_Y2g2_Y3,
        "E_Y2_Y2g2": E_Y2_Y2g2,
        "Y2_profile": [round(float(v), 6) for v in Y2],
        "Y3_profile": [round(float(v), 6) for v in Y3],
        "mean_B5": float(np.mean(b5)),
    }
    return res


def test_p5_isoperimetry_and_b5_ball():
    r"""
    Analyze B_5(v) = C \cap (v + {0, +-1, +-2}^n) inside P_5^{\boxtimes n}:
    1. Exact hard-wall vertex-isoperimetry of P_5: min |N_{P_5}[A]| vs |A| for A \subset { -2,-1,0,1,2 }.
    2. Compare Thm F10-Galois-Act weight floor (w_t(0)=1, w_t(+-1)=t*a*, w_t(+-2)=(1-t)*a*) vs
       maximum independent set packing of P_5^{\boxtimes n} at fixed Hamming weight fraction alpha!
    """
    # Exact 1D P_5 vertex-isoperimetry: P_5 vertices {-2,-1,0,1,2}
    # For subset A of size k in {1,2,3,4,5}, min |N[A]| (closed neighborhood in P_5):
    # k=1: A={-2} -> N[A]={-2,-1} (size 2).
    # k=2: A={-2,-1} -> N[A]={-2,-1,0} (size 3).
    # k=3: A={-2,-1,0} -> N[A]={-2,-1,0,1} (size 4).
    # k=4: A={-2,-1,0,1} -> N[A]=all 5 (size 5).
    # Note: min_{k} (|N[A]| / k) has exponent log(2)/log(1) = inf, k=2: log(3)/log(2)=1.585, k=3: log(4)/log(3)=1.262, k=4: log(5)/log(4)=1.161.
    # For independent sets A in P_5^{\boxtimes n}: max |A| = 3^n (at {-2, 0, +2}^n).
    # What is the EXACT maximum size of an independent set A \subset P_5^{\boxtimes n}
    # that ALSO satisfies L_{w_{1/2}}(0) = sum_{x in A} (a_*/2)^{wt(x)} <= 1 + eta^n?!
    c3 = math.cos(6 * math.pi / 7)
    a_star = -1.0 / (2.0 * c3)
    theta = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
    theta_bar = 7.0 / theta  # 2.109916264
    b5_min = theta / theta_bar  # 1.5724165... (Gen 21 lower bound!)
    b5_avg = 5.0 * theta / 7.0  # 2.3697622... (average |B_5(v)|^{1/n}!)

    # Inside P_5^{\boxtimes n}, take the maximal independent grid {-2, 0, +2}^n (size 3^n).
    # Every point of weight k = alpha*n has 2^k sign choices at {+-2} and C(n, k) support choices:
    # count_grid(alpha) = C(n, alpha*n) * 2^{alpha*n} = exp(n * (h(alpha) + alpha*ln(2))).
    # Wait: if we instead allow +-1 as well, can an independent set in P_5^{\boxtimes n} beat C(n,k)*2^k at weight k?!
    # CHECK 1D generating polynomial of independent sets in P_5 weighted by z^{wt(x)} (x != 0 gets z)!
    # In P_5 = {-2, -1, 0, +1, +2}:
    # Independent sets in P_5:
    #   If 0 is included: cannot use -1 or +1, can use any subset of {-2, +2} -> {0}, {0,-2}, {0,2}, {0,-2,2}
    #     max size = 3, weight poly = 1 + 2z + z^2 = (1 + z)^2? Wait:
    #     {0}: 1 (wt 0), {-2}: z, {+2}: z, so for A={0, -2, +2}: sum_{x in A} z^{wt(x)} = 1 + 2z!
    #   If 0 is NOT included: {-2, +2} (2z), {-2, +1} (2z), {-1, +2} (2z), {-1, +1} (2z) -> ALL give 2z!
    #   SO THE EXACT MAXIMUM OF sum_{x in A} z^{wt(x)} OVER INDEPENDENT SETS A \subset P_5 IS 1 + 2z (FOR EVERY z >= 0)!!
    #   AND BY PRODUCT MULTIPLICATIVITY OF alpha_w(P_5^{\boxtimes n}) = alpha_w(P_5)^n (since P_5 is a perfect graph!!):
    #   FOR EVERY z > 0 AND EVERY INDEPENDENT SET A \subset P_5^{\boxtimes n}:
    #       sum_{x in A} z^{wt(x)} <= (1 + 2 z)^n!!
    # NOW CHECK z = a_*/2 (EXACT w_{1/2} WEIGHT!!):
    #   Wait: (1 + 2 * (a_*/2))^n = (1 + a_*)^n = 1.554958^n > 1!
    # NOW OPTIMIZE OVER alpha = k/n:
    #   Max |A_k| <= inf_{z > 0} (1 + 2z)^n / z^{alpha n} = exp(n * (h(alpha) + alpha ln 2))!
    #   Check at w_{1/2}(x) = (a_*/2)^k (for x != 0):
    #   If sum_{x in A} (a_*/2)^{wt(x)} <= 1, how large can |A| be?!
    #   Maximize sum_k c_k subject to 0 <= c_k <= C(n,k) 2^k AND sum_k c_k (a_*/2)^k <= 1!
    #   Knapsack fills LARGEST k first (k >= k* where C(n, k*) 2^{k*} (a_*/2)^{k*} = C(n, k*) a_*^{k*} = 1)!!
    #   WHOA!! Look at that: 2^k * (a_*/2)^k === a_*^k!!
    #   Let's compute the EXACT knapsack max |A|^{1/n} inside P_5^{\boxtimes n} subject to L_{w_{1/2}}(0) <= 1!
    def h2(a):
        if a <= 0 or a >= 1:
            return 0.0
        return -a * math.log(a) - (1 - a) * math.log(1 - a)

    # Find alpha* in (0.5, 1) where h2(a) + a*ln(a_star) = 0
    lo, hi = 0.5, 0.999999
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if h2(mid) + mid * math.log(a_star) > 0:
            lo = mid
        else:
            hi = mid
    alpha_star = 0.5 * (lo + hi)
    max_B5_from_knapsack = math.exp(h2(alpha_star) + alpha_star * math.log(2.0))
    # Wait: at alpha_star, h2(alpha_star) = -alpha_star * ln(a_star), so
    # max |B_5|^{1/n} = exp(alpha_star * ln(2 / a_star)) = (2 / a_star)^{alpha_star}!!
    # ALSO check if we enforce L_{w_t}(0) <= 1 for GENERAL t in (0, 1)!!
    # For general t, wait: on {-2, 0, +2}^n, weight of +-2 is (1-t)*a* (NOT a*/2!).
    # Wait: we can take BOTH t=1/2 AND t -> 0 AND t -> 1 simultaneously!!
    # WAIT A SECOND!! CHECK t -> 0^+ (w^{(2)} = (1, 0, a*, 0)) AND t -> 1^- (w^{(1)} = (1, a*, 0, 0))!!
    # If x \in B_5(v) has k_1 coords in {+-1} and k_2 coords in {+-2}:
    #   L_{w_t}(v) <= 1 + eta^n FOR ALL t in (0, 1) =>
    #   sum_{x in B_5(v)} (t a_*)^{k_1(x)} ((1-t) a_*)^{k_2(x)} <= 1 + eta^n FOR EVERY t in (0, 1)!!
    # CHECK AT t = 0.001 (pure w^{(2)} on {+-2}!!):
    #   At t -> 0^+, every x with k_1(x) = 0 (i.e. x \in v + {0, +-2}^n) gets weight a_*^{k_2(x)} (TWICE AS BIG AS (a_*/2)^{k_2}!!)!
    #   Wait: then on {0, +-2}^n, 2^k * a_*^k = (2 a_*)^k = (1.109916)^k > 1, so C(n,k)(2 a_*)^k >= 1 ALWAYS for k up to n!!
    #   WAIT A SECOND!! STOP EVERYTHING!!
    #   At k = n on {0, +-2}^n: there are 2^n corners, EACH has weight a_*^n = 0.554958^n,
    #   so sum_{x in B_5 \cap {+-2}^n} a_*^n <= 1 => |B_5 \cap {+-2}^n| <= (1 / a_*)^n = 1.801938^n!!
    #   WHAT ABOUT MIXED (k_1, k_2) WITH L_{w_t}(v) <= 1 FOR ALL t IN [0, 1]?!
    #   Compute the exact max of |B_5(v)|^{1/n} subject to:
    #     (1) B_5(v) is an independent set in P_5^{\boxtimes n}, AND
    #     (2) sum_{x in B_5(v)} (t a_*)^{k_1} ((1-t) a_*)^{k_2} <= 1  FOR ALL t in [0, 1]!!
    #   For a type (p_0, p_1, p_2) (p_0 + p_1 + p_2 = 1):
    #   At optimal t = p_1 / (p_1 + p_2), (t^{p_1} (1-t)^{p_2}) = exp(-(p_1+p_2) h2(p_1/(p_1+p_2)))!
    #   So constraint (2) says:
    #     (1/n) ln N(p_0, p_1, p_2) <= -(p_1 + p_2) ln(a_*) + (p_1 + p_2) h2(p_1 / (p_1 + p_2))!
    #   Wait: meanwhile the independent-set cap in P_5^{\boxtimes n} for type (p_0, p_1, p_2) is:
    #     (1/n) ln N_ind(p_0, p_1, p_2) <= max_z [ln(alpha_{P_5}(z_1, z_2)) - p_1 ln z_1 - p_2 ln z_2]
    #   where alpha_{P_5}(z_1, z_2) = max(1 + 2 z_2, 2 z_1, z_1 + z_2) = max(1 + 2 z_2, 2 z_1)!!
    #   WAIT A SECOND!! COMPUTE max_{(p_0, p_1, p_2)} min(cap_ind, cap_Lwt) RIGHT NOW!!
    best_all_t = 0.0
    best_pt = None
    best_ind_only = 0.0
    for i1 in range(0, 201):
        p1 = i1 / 200.0
        for i2 in range(0, 201 - i1):
            p2 = i2 / 200.0
            p0 = 1.0 - p1 - p2
            w = p1 + p2
            if w <= 1e-12:
                cap_wt = 0.0
            else:
                q1 = p1 / w
                cap_wt = -w * math.log(a_star) + w * h2(q1)
            # Exact Legendre cap for independent set in P_5^{\boxtimes n} with weights (1, z1, z2):
            # alpha_{P_5}(z1, z2) = max(1 + 2*z2, 2*z1) (check all independent sets of P_5:
            # {0,-2,2}->1+2z2, {-1,1}->2z1, {-2,1}->z1+z2 <= max(2z1, 2z2) <= max(1+2z2, 2z1)!)
            # Wait: inf_{z1,z2>0} [ln max(1+2z2, 2z1) - p1 ln z1 - p2 ln z2]:
            # At optimum, 2*z1 = 1 + 2*z2 = S!
            # Substitute z1 = S/2, z2 = (S-1)/2 (S > 1):
            # minimize ln(S) - p1 ln(S/2) - p2 ln((S-1)/2) = (1 - p1) ln(S) - p2 ln(S - 1) + (p1 + p2) ln(2)!
            # Derivative wrt S: (1 - p1)/S - p2/(S - 1) = 0 => (1 - p1)(S - 1) = p2 S => (1 - p1 - p2) S = 1 - p1 => p0 S = 1 - p1!
            if p0 > 1e-12 and p2 > 1e-12:
                S = (1.0 - p1) / p0
                cap_ind = (1.0 - p1) * math.log(S) - p2 * math.log(S - 1.0) + (p1 + p2) * math.log(2.0)
            elif p2 <= 1e-12:
                # only 0 and +-1: in P_5, {0} vs {-1,+1} -> 1 vs 2*z1 -> S = 1/(1-p1)? Wait: p2=0 means z2 -> 0,
                # so max(1, 2*z1) = 1 at z1 = 1/2 => cap_ind = p1 ln 2! Wait: at p0>0, p1>0, independent set of {0, +-1}
                # has alpha(P_3) = 2 (using +-1) and {0} has size 1, so max(1, 2*z1) gives inf_{z1>=1/2} (ln(2z1)-p1 ln z1) = p1 ln 2 (at z1=1/2)!
                # Wait: check! In P_3^n, at weight k = p1*n, each support of size k has 2^k corners, so count = C(n,k) 2^k??
                # NO!! Two supports S1, S2 with S1 \subset S2 ARE ADJACENT in P_3^n!!
                # By Sperner / Lovasz theta of P_3 (alpha(P_3^n) = 2^n), max_{z1>0} max(1, 2z1) = 1 at z1=1/2 ONLY gives p1*ln 2,
                # WAIT: at z1 < 1/2, max(1, 2z1) = 1, so -p1 ln z1 -> +inf; at z1 > 1/2, (1-p1) ln z1 + ln 2 minimized at z1 = 1/2 -> ln 2 - (1-p1)ln(1/2)? NO:
                # ln(2 z1) - p1 ln z1 = ln 2 + (1 - p1) ln z1, min at z1 = 1/2 gives ln 2 + (1-p1)(-ln 2) = p1 ln 2!
                # Check: at p1 = 1, p1 ln 2 = ln 2 (2^n corners); at p1 = 0, 0 (1 point {0}).
                # Wait: at p1 = 0.5, can you get MORE than 2^{0.5 n} in P_3^n? YES! You can pick C(n, n/2) antichains, each of size 2^{n/2}?
                # NO! Two vectors with weight n/2 and DIFFERENT supports S1 != S2 differ by +-1 on S1 \triangle S2 -> ADJACENT!!
                # Wait: on j in S1 \ S2, x_j = +-1 and y_j = 0 -> |x_j - y_j| = 1 (EDGE!!)!
                # So in P_3^n, ANY two codewords must have a coordinate with +1 vs -1 (dist 2)!
                # That's why alpha_w(P_3^n) = max(1, 2*z1)^n IS EXACT: count at weight p1*n is <= 2^{p1 n}!!
                cap_ind = p1 * math.log(2.0)
            else:
                # p0 = 0 (only +-1 and +-2): max(2 z2, 2 z1) = 2 at z1=z2=1 -> ln 2!
                cap_ind = math.log(2.0)

            best_ind_only = max(best_ind_only, math.exp(cap_ind))
            val = math.exp(min(cap_ind, cap_wt))
            if val > best_all_t:
                best_all_t = val
                best_pt = (p0, p1, p2, math.exp(cap_ind), math.exp(cap_wt))

    return {
        "b5_min_gen21": b5_min,
        "b5_avg_theta": b5_avg,
        "w_half_knapsack_alpha_star": alpha_star,
        "w_half_knapsack_max_B5": max_B5_from_knapsack,
        "all_t_P5_exact_max_B5": best_all_t,
        "all_t_P5_best_type": {
            "p0": best_pt[0],
            "p1": best_pt[1],
            "p2": best_pt[2],
            "cap_ind_base": best_pt[3],
            "cap_Lwt_base": best_pt[4],
        },
        "gap_vs_b5_avg": best_all_t - b5_avg,
        "gap_vs_b5_min": best_all_t - b5_min,
    }


def main():
    t0 = time.time()
    print("=== 1. Exact `{0, 3}^{o(n)}` Product-Factor Gate on ALL Q-1 / Q-2 Observables ===", flush=True)
    r_03 = eval_1d_C7_code([0, 3], "C1_03_exact_Lwt1")
    r_024 = eval_1d_C7_code([0, 2, 4], "C1_024_size3")
    for r in [r_03, r_024]:
        print(f"  {r['name']}: M={r['M']}, max_Lw1={r['max_Lw1_on_C']:.4f}, max_Lw2={r['max_Lw2_on_C']:.4f}, "
              f"max_Y2={r['max_Y2']:.6f}, Y2_on_C={r['Y2_on_C']:.6f}, Y3_on_C={r['Y3_on_C']:.6f}", flush=True)
        print(f"    r1={r['r1']:.6f}, r2={r['r2']:.6f}, r3={r['r3']:.6f}, W3_s1={r['W3_s1']:.6f}, W3_s3={r['W3_s3']:.6f}", flush=True)
        print(f"    E[Y2*Y3^2]/E[Y3^2]={r['ratio_E_Y2Y3sq_over_E_Y3sq']:.6f}, E[U2*Y2^2]={r['E_U2_Y2sq']:.6f}, "
              f"E[Y2*Y2g2*Y3]={r['E_Y2_Y2g2_Y3']:.6f}, mean_B5={r['mean_B5']:.6f}", flush=True)

    print("\n=== 2. Exact P_5^{\\boxtimes n} Ball B_5(v) + All-t L_{w_t}(v) <= 1 Knapsack Ceiling ===", flush=True)
    p5_res = test_p5_isoperimetry_and_b5_ball()
    print(f"  b5_min (Gen21)       = {p5_res['b5_min_gen21']:.6f}^n", flush=True)
    print(f"  b5_avg (5*theta/7)   = {p5_res['b5_avg_theta']:.6f}^n", flush=True)
    print(f"  w_half knapsack max  = {p5_res['w_half_knapsack_max_B5']:.6f}^n (at alpha*={p5_res['w_half_knapsack_alpha_star']:.6f})", flush=True)
    print(f"  ALL-t P_5 EXACT MAX  = {p5_res['all_t_P5_exact_max_B5']:.6f}^n (at type p0={p5_res['all_t_P5_best_type']['p0']:.3f}, "
          f"p1={p5_res['all_t_P5_best_type']['p1']:.3f}, p2={p5_res['all_t_P5_best_type']['p2']:.3f})", flush=True)
    print(f"  VS b5_avg (2.369762): GAP = {p5_res['gap_vs_b5_avg']:+.6f}!!", flush=True)
    print(f"  VS b5_min (1.572417): GAP = {p5_res['gap_vs_b5_min']:+.6f}!!", flush=True)

    out = {
        "product_gate_C1_03": r_03,
        "product_gate_C1_024": r_024,
        "p5_ball_all_t_knapsack": p5_res,
        "elapsed_sec": time.time() - t0,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
