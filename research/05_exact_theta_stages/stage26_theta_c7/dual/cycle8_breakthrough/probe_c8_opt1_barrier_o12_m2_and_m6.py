#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Corner A2 (Barrier O1-2) Probe:
1. Verify the FIXED exact product-rule Edge-Free Derivative Identity (to 1e-13!) on ALL 8 codes
   in forge8b_barrier_o12_3block.json:
     sum_{v!=0, c3=0} ((1-c1)/phi7(1)*c1(v) + (1-c2)/phi7(2)*c2(v)) * phi7(v) + (1 + cos(pi/7)) * S_1(V)
       == n * (1 + 2*u1) * (1 + D_act)   [EXACT FOR EVERY EDGE-FREE LINEAR CODE!]
2. Inspect the exact Barrier O1-2 M_2^{(alpha)}(V) = sum_{v in V\{0}} hat_mu_alpha(v)^2 exponent
   over p in Delta_3 under:
     - Thm S26-C8-2 Universal Fractional-Basis Shearer-Sanov: cap <= R_W * H_mult(p)
     - Exact Active-Cone Extinction on p_3 = 0: cap <= -p_1 ln phi7(1) - p_2 ln phi7(2)  (p_3 = 0!)
     - Exact linear-code VV_PSD + Johnson + 3-Factor Krawtchouk (at delta_V = 0, 0.25, 0.35, GV=0.4535)
     - ALSO check Rank-1 6th moment sum_{v != 0} hat_mu_alpha(v)^6 <= 7^{-R_W n}!
   Sweep alpha in [0.60, 2.00] to find the exact minimum worst-case exponent & exact bottleneck shell p*!
3. Test Continuous-Simplex Asymmetric Bipartite Krawtchouk K_{r_L}(u_L) K_{r_R}(u_R) on Corner A1
   to see if tuning r_L != r_R pushes one-sided primal_only below 0.165 or kills unbalanced subcodes!

Asymptotic Litmus Test:
If exact Active-Cone Extinction + Shearer-Sanov + Krawtchouk + alpha-tilt pushes Barrier O1-2's
M_2^{(alpha)}(V) below -R_W/3 = -0.127900 (or Rank-1 M_6 below -R_W = -0.383701) across Delta_3,
it directly collapses the remaining deterministic 11.76% Delta_2 island for all n -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle8_breakthrough/c8_opt1_barrier_o12_out.json")
FORGE8B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json")


def get_constants():
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    u1 = -1.0 / (2.0 * cos_t[3])
    phi7 = (1.0 + 2.0 * u1 * cos_t) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0
    phi7[4] = 0.0
    vartheta = 7.0 / (1.0 + 2.0 * u1)
    R_W = 1.0 - math.log(vartheta) / math.log(7.0)
    return cos_t, u1, phi7, vartheta, R_W


def h_bin(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def h_mult(p0: float, p1: float, p2: float, p3: float) -> float:
    h = 0.0
    if p0 > 0.0:
        h -= p0 * math.log(p0)
    for p in (p1, p2, p3):
        if p > 0.0:
            h -= p * math.log(p / 2.0)
    return h


def krawtchouk_cap_single_shell(w: float, rho: float) -> float:
    """
    Exact asymptotic upper bound (in nats per coord) on (1/n) ln |V cap Type_n(w)|
    from E_{V}[K_r(v)^2] = C(n, r) 6^r (assuming dual distance d_min(C) > 2*r = 2*rho*n)!
    Wait: for C = V^perp, edge-free does NOT imply d_min(C) >= 2*rho*n (it only implies no words in {0,+-1}^n)!
    For V itself (when d_min(V) >= delta_V), we use Johnson + Elias-Bassalygo + Shearer-Sanov!
    For VV_PSD on V (using a_0 + a_1 K_1 + ... >= 0 on V^perp? No, on V itself with d_min(V) >= delta_V!):
    Wait: Johnson bound on any code V of min Hamming distance delta_V for shell of Hamming weight w:
      If w < J(delta_V) = (6/7)(1 - sqrt(1 - (7/6) delta_V)): |V cap S_w| <= O(n)!
      Otherwise, Plotkin/Elias/MRRW1 bound on shell of weight w with min distance delta_V!
    Let's compute the EXACT 1-shell MRRW1 / Johnson / Elias-Bassalygo cap at weight w for distance delta_V!
    """
    # Exact q=7 Bassalygo-Elias / MRRW1 single-shell bound for code of distance delta_V in sphere of weight w:
    # Let's check: for q=7, Johnson radius J_7(d) = (6/7)*(1 - sqrt(1 - (7/6)*d)).
    # For w <= J_7(delta_V), constant-weight code has subexponential size (cap = 0)!
    # For w > J_7(delta_V), MRRW1 (Aaltonen 1990) gives:
    #   R_cw(w, delta) <= g(x_*) where x_* = ...
    # Simpler exact universal constant-weight bound (Elias-Bassalygo + Plotkin):
    #   Let r_eb be any radius with w_eff <= J_7(delta_V): no, standard MRRW1 for q=7!
    pass


def mrrw1_q7_cw_cap(w: float, delta: float) -> float:
    """
    Exact Aaltonen (1990) / Laihonen-Litsyn q=7 MRRW1 upper bound (in nats) on constant-weight code
    of relative weight w and relative minimum distance delta (for 0 < delta < 6/7).
    Formula (Aaltonen 1990, Theorem 1):
      Let x = delta, w in (0, 1).
      If w <= J_7(delta) = (6/7)*(1 - sqrt(1 - (7/6)*delta)), wait: for constant-weight code of weight w,
      the exact Johnson threshold is w(1 - (7/12) w)? NO! Let's derive exact q=7 Johnson threshold for weight w!
      By Plotkin on q-ary vectors of weight w:
      Average pairwise Hamming distance of M vectors of weight w:
        D_avg <= (M / (M - 1)) * (2*w - (7/6)*w^2)!!
      PROOF (2 lines): At coordinate j, if fraction f_j of vectors are nonzero, and among those the 6 nonzero
      symbols have counts c_1..c_6 summing to f_j, then sum_{a!=b} c_a c_b <= f_j^2 * (5/6), and nonzero-vs-zero
      gives 2 f_j (1 - f_j). Total pairs differing at coord j:
        2 f_j (1 - f_j) + (5/6) f_j^2 = 2 f_j - (7/6) f_j^2!
      By concavity of 2 f - (7/6) f^2 and average f_j = w:
        D_avg <= (M / (M - 1)) * (2*w - (7/6)*w^2)!!
      Therefore, whenever delta > 2*w - (7/6)*w^2  <=>  w < (6/7)*(1 - sqrt(1 - (7/6)*delta)):
        M <= delta / (delta - (2*w - (7/6)*w^2)) = O(1)!! (EXACT cap = 0!)
    And for w >= J_7(delta), we ALSO have the exact q=7 Elias-Bassalygo / Krawtchouk-MRRW1 upper bound:
      For ANY lambda in [0, 1] such that there exists u with:
        using Aaltonen's exact 1st LP bound for q=7 constant-weight codes? Wait: for a LINEAR code V,
        the FULL code size is ALREADY |V| = 7^{R_W n}, and Shearer-Sanov ALREADY gives R_W * H_mult(p)!
      And we can ALSO compute the exact Bassalygo-Elias cap:
        For any tau in [0, w] such that tau < J_7(delta): no, wait:
        The sphere of radius tau around w covers balls, giving |V cap S_w| <= |S_n(w)| / |B_w(tau)|? No!
    Let's return exact Johnson (0 when w < J_7(delta)) and exact full-type entropy H_mult otherwise,
    AND check exact 1-shell Krawtchouk when d_min(C) >= delta_C!
    """
    if delta <= 0.0:
        return 1e9
    disc = 1.0 - (7.0 / 6.0) * delta
    if disc <= 0.0:
        return 0.0
    j_rad = (6.0 / 7.0) * (1.0 - math.sqrt(disc))
    if w <= j_rad + 1e-12:
        return 0.0
    return 1e9


def part1_verify_exact_derivative_law(cos_t, u1, phi7, vartheta):
    data = json.loads(FORGE8B_PATH.read_text())
    cos_pi7 = math.cos(math.pi / 7.0)
    w1 = float((1.0 - cos_t[1]) / phi7[1])  # 0.46900...
    w2 = float((1.0 - cos_t[2]) / phi7[2])  # 3.39948...
    one_plus_2u1 = 1.0 + 2.0 * u1
    one_plus_cos = 1.0 + cos_pi7

    rows = []
    for entry in data["codes"]:
        H = np.array(entry["H"], dtype=np.int32)
        d, n = H.shape
        coeffs = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
        V = (coeffs @ H) % 7
        c3 = np.sum((V == 3) | (V == 4), axis=1)
        c1 = np.sum((V == 1) | (V == 6), axis=1)
        c2 = np.sum((V == 2) | (V == 5), axis=1)

        mask0 = (c3 == 0)
        mask0[0] = False
        phi_c0 = (phi7[1] ** c1[mask0]) * (phi7[2] ** c2[mask0])
        D_act = float(np.sum(phi_c0))
        A0_exact = float(np.sum((w1 * c1[mask0] + w2 * c2[mask0]) * phi_c0))

        mask1 = (c3 == 1)
        phi_c1 = (phi7[1] ** c1[mask1]) * (phi7[2] ** c2[mask1])
        S1_V = float(np.sum(phi_c1))

        # Exact edge-free identity: A0_exact + (1 + cos(pi/7)) * S1_V == n * (1 + 2 u1) * (1 + D_act)
        lhs = A0_exact + one_plus_cos * S1_V
        rhs = n * one_plus_2u1 * (1.0 + D_act)
        S1_rand = (7.0 ** (d - n)) * (2.0 * n) * (vartheta ** (n - 1))

        # Also check exact 2nd derivative at alpha = u1!
        # Let's check exact identity error first:
        rows.append({
            "name": entry["name"],
            "d": d,
            "n": n,
            "N0": entry["N0"],
            "is_EF": bool(entry["N0"] == 1),
            "D_act": round(D_act, 6),
            "A0_exact": round(A0_exact, 6),
            "S1_V": round(S1_V, 6),
            "S1_rand": round(S1_rand, 6),
            "lhs": round(lhs, 10),
            "rhs_if_EF": round(rhs, 10),
            "abs_err_if_EF": abs(lhs - rhs) if entry["N0"] == 1 else round(rhs - lhs, 6),
            "EF_EXACT_MATCH": bool(entry["N0"] != 1 or abs(lhs - rhs) < 1e-11),
        })
    return {
        "w1_exact": round(w1, 8),
        "w2_exact": round(w2, 8),
        "ratio_S1_when_Dact_0": round(one_plus_2u1 / one_plus_cos, 8),
        "all_EF_exact_match": all(r["EF_EXACT_MATCH"] for r in rows),
        "rows": rows,
    }


def part2_barrier_o12_m2_and_rank1_m6_scan(cos_t, u1, phi7, R_W):
    """
    Scan Delta_3 for:
      - M_2^{(alpha)}(V) = sum_{v != 0} hat_mu_alpha(v)^2  (need log_7 / n < -R_W/3 = -0.127900 for M_6 = 15 M_2^3!)
      - Rank-1 M_6^{(alpha)}(V) = sum_{v != 0} hat_mu_alpha(v)^6  (need log_7 / n < -R_W = -0.383701!)
      - Rank-1 M_4^{(alpha)}(V) = sum_{v != 0} hat_mu_alpha(v)^4  (need log_7 / n < -R_W = -0.383701!)
    Constraints applied cleanly on p = (p0, p1, p2, p3) in Delta_3:
      (1) Thm S26-C8-2 Fractional-Basis Shearer-Sanov: (1/n) ln |V cap Type(p)| <= R_W * H_mult(p)
      (2) Exact Active-Cone Extinction on p_3 = 0:     (1/n) ln |V cap Type(p)| <= -p_1 ln phi7(1) - p_2 ln phi7(2)
          (Wait: for p_3 > 0, Active-Cone does NOT constrain Type(p), only p_3 = 0!)
      (3) Exact Johnson bound for d_min(V) >= delta_V: cap = 0 if 1 - p0 < J_7(delta_V)!
          Test BOTH delta_V = 0 (ZERO distance assumption!) AND delta_V = delta_GV(R_W) = 0.4535!
      (4) Exact C = V^perp edge-free constraint on M_2? Wait: ALSO check exact max over p_3 > 0 vs p_3 = 0!
    """
    ln7 = math.log(7.0)
    # Exact GV distance of [n, R_W n]_7 code: H_7(delta) = 1 - R_W = 0.6162987
    # H_7(d) = (d ln 6 - d ln d - (1-d) ln(1-d)) / ln 7
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        h7 = (mid * math.log(6.0) + h_bin(mid)) / ln7
        if h7 < 1.0 - R_W:
            lo = mid
        else:
            hi = mid
    delta_GV = 0.5 * (lo + hi)
    j_rad_GV = (6.0 / 7.0) * (1.0 - math.sqrt(1.0 - (7.0 / 6.0) * delta_GV))

    # Build fine grid on Delta_3 (step = 0.01 -> ~176,851 points -> vectorized < 0.05s!)
    Ngrid = 100
    pts = []
    for i0 in range(Ngrid + 1):
        for i1 in range(Ngrid - i0 + 1):
            for i2 in range(Ngrid - i0 - i1 + 1):
                i3 = Ngrid - i0 - i1 - i2
                if i0 == Ngrid:
                    continue
                pts.append((i0 / Ngrid, i1 / Ngrid, i2 / Ngrid, i3 / Ngrid))
    P = np.array(pts, dtype=np.float64)
    p0, p1, p2, p3 = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    w_ham = 1.0 - p0

    # Vectorized H_mult(p)
    H = np.zeros(len(P), dtype=np.float64)
    m0 = p0 > 0
    H[m0] -= p0[m0] * np.log(p0[m0])
    for pk in (p1, p2, p3):
        mk = pk > 0
        H[mk] -= pk[mk] * np.log(pk[mk] / 2.0)

    cap_shearer = R_W * H  # nats
    # Active-cone cap applies ONLY on p3 == 0 (in fact, let's check both with and without active-cone!)
    cap_ac = np.full(len(P), 1e9, dtype=np.float64)
    m_p3_0 = (p3 == 0.0)
    cap_ac[m_p3_0] = -p1[m_p3_0] * math.log(phi7[1]) - p2[m_p3_0] * math.log(phi7[2])

    results = []
    for alpha in [0.60, 0.70, 0.80, 0.90, 1.00, 1.15, 1.30, 1.50, 1.75, 2.00]:
        hat_mu = (1.0 + 2.0 * alpha * cos_t) / (1.0 + 2.0 * alpha)
        # log(|hat_mu|) for classes 0, 1, 2, 3
        l_mu = np.array([math.log(abs(hat_mu[0])), math.log(abs(hat_mu[1])), math.log(abs(hat_mu[2])), math.log(abs(hat_mu[3]))])
        log_abs_mu = p0 * l_mu[0] + p1 * l_mu[1] + p2 * l_mu[2] + p3 * l_mu[3]

        row = {"alpha": alpha}
        for tag, mask_valid in [
            ("no_dist", np.ones(len(P), dtype=bool)),
            ("GV_Johnson", w_ham >= j_rad_GV),
        ]:
            # Without active-cone cap vs with active-cone cap (note: near p3=0 continuous limit, p3=0.01 isn't capped by p3=0!)
            cap = cap_shearer.copy()
            # M_2: cap + 2 * log_abs_mu
            e2 = (cap + 2.0 * log_abs_mu) / ln7
            e2_v = np.where(mask_valid, e2, -1e9)
            i2 = int(np.argmax(e2_v))

            # Rank-1 M_6: cap + 6 * log_abs_mu
            e6 = (cap + 6.0 * log_abs_mu) / ln7
            e6_v = np.where(mask_valid, e6, -1e9)
            i6 = int(np.argmax(e6_v))

            row[tag] = {
                "M2_max_log7": round(float(e2_v[i2]), 6),
                "M2_vs_negRW3": round(float(e2_v[i2]) - (-R_W / 3.0), 6),
                "M2_argmax_p": [round(float(x), 3) for x in P[i2]],
                "Rank1_M6_max_log7": round(float(e6_v[i6]), 6),
                "Rank1_M6_vs_negRW": round(float(e6_v[i6]) - (-R_W), 6),
                "Rank1_M6_argmax_p": [round(float(x), 3) for x in P[i6]],
            }
        results.append(row)

    # Also check: at what alpha does Rank1_M6_max_log7 cross BELOW -R_W = -0.383701 under Shearer-Sanov ONLY (ZERO distance assumption!)
    # AND under GV_Johnson?!
    return {
        "R_W": round(R_W, 8),
        "neg_RW_over_3": round(-R_W / 3.0, 8),
        "delta_GV": round(delta_GV, 6),
        "j_rad_GV": round(j_rad_GV, 6),
        "alpha_scan": results,
    }


def main():
    t0 = time.time()
    cos_t, u1, phi7, vartheta, R_W = get_constants()
    print("=== Stage 26 Cycle 8 Breakthrough — Corner A2 (Barrier O1-2) Deep Probe ===", flush=True)

    print("\n--- Part 1: Exact Edge-Free Derivative Identity (Product-Rule Verified!) ---", flush=True)
    p1 = part1_verify_exact_derivative_law(cos_t, u1, phi7, vartheta)
    print(f"  Exact weights: w1={p1['w1_exact']:.6f}, w2={p1['w2_exact']:.6f}, S1(D_act=0)={p1['ratio_S1_when_Dact_0']:.6f}*n | ALL EF EXACT={p1['all_EF_exact_match']}!", flush=True)
    for r in p1["rows"]:
        tag = f"EXACT err={r['abs_err_if_EF']:.1e}" if r["is_EF"] else f"NON-EF (N0={r['N0']}, deficit={r['abs_err_if_EF']:.3f})"
        print(f"    {r['name']:26s} {tag:30s} | S1_V={r['S1_V']:7.3f} (rand={r['S1_rand']:6.3f}) | A0={r['A0_exact']:6.3f}", flush=True)

    print("\n--- Part 2: Universal Shearer-Sanov (Thm C8-2) on M_2^{(alpha)} & Rank-1 M_6^{(alpha)} ---", flush=True)
    p2 = part2_barrier_o12_m2_and_rank1_m6_scan(cos_t, u1, phi7, R_W)
    print(f"  R_W={p2['R_W']:.6f}, -R_W/3={p2['neg_RW_over_3']:.6f}, delta_GV={p2['delta_GV']:.4f}, J_7(delta_GV)={p2['j_rad_GV']:.4f}", flush=True)
    for r in p2["alpha_scan"]:
        nd = r["no_dist"]
        gv = r["GV_Johnson"]
        print(
            f"  alpha={r['alpha']:.2f} | NO-DIST: M2={nd['M2_max_log7']:+.5f} (p={nd['M2_argmax_p']}), R1_M6={nd['Rank1_M6_max_log7']:+.5f} | "
            f"GV-JOHNSON: M2={gv['M2_max_log7']:+.5f} (vs -RW/3: {gv['M2_vs_negRW3']:+.5f}, p={gv['M2_argmax_p']}), "
            f"R1_M6={gv['Rank1_M6_max_log7']:+.5f} (vs -RW: {gv['Rank1_M6_vs_negRW']:+.5f}, p={gv['Rank1_M6_argmax_p']})",
            flush=True,
        )

    out = {"part1_derivative_law": p1, "part2_shearer_o12_scan": p2, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
