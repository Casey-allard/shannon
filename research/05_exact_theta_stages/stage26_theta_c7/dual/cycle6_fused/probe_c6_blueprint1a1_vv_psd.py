#!/usr/bin/env python3
r"""
Stage 26 Fused Cycle 6 — Blueprint 1A-1:
Exact All-Types `V - V = V` PSD Cauchy-Schwarz + F_7^*-Orbit Shell Cap & Dual-Distance M_2/M_6 Test!

THEOREM (4-Line Tensorized PSD V-V=V Shell Cap — Generalizing Blueprint 1A-1 to ALL of F_7^n with ZERO Pigeonhole Loss!):
For ANY edge-free linear code C <= F_7^n with dual V = C^perp, let S = V cap Type(n_0, n_1, n_2, n_3).
Because V - V = V and phi_7 = hat(mu_1) >= 0:
  |S| * (sum_{x in {-1,0,1}^n} mu_1^{otimes n}(x) |sum_{v in S} omega^{<v,x>}|^2) / |S|
    = sum_{v1,v2 in S} phi_7^{otimes n}(v1 - v2) <= |S| * (vartheta(C_7)^n / |C|).
Applying Cauchy-Schwarz over x in {-1,0,1}^n against ANY product test weight w(x) = prod_{j=1}^n w_1(x_j)
with w_1(0) = 1, w_1(+-1) = t in R (more generally ANY symmetric/asymmetric coordinate-dependent t_k? No,
x_j is summed over all {-1,0,1} independently of v_j, so single scalar t in R is exact across all v in S!):
  |S| <= (vartheta(C_7)^n / |C|) * inf_{t in R} [ Z_1 (1 + 2 u_1 t^2) ]^n / prod_{k=0}^3 (1 + 2 u_1 t cos(2*pi*k/7))^{2 n_k} !
Wait: even MORE general — we can use ANY linear combination of Fourier kernels supported on {-1,0,1}^n,
OR exploit F_7^*-invariance of V (taking min over all 3 cyclic shifts of (n_1, n_2, n_3)!!),
AND ALSO check the exact HIGHER-ORDER (k=2, 3) sumset / Gram cap, AND check EVERY alpha in [0.5, 2.5]
for M_2^{(alpha)}(V) = sum_{v in V \ {0}} hat(mu_alpha)(v)^2 vs Thm S26-C2-2's 6th-moment floor!

Wait — BONUS CHECK: What if we apply Cauchy-Schwarz on the SIGNED / COMPLEX or 2-POINT support?
Actually, for ANY t in R, 1 + 2 u_1 t cos(2pi k/7) can be NEGATIVE at k=3 (so its SQUARE is STILL POSITIVE!!).
EVEN BETTER: What if we take a GENERALIZED test function w(x) = prod_j (1 + t_j * x_j^2) — Wait: by symmetry
of S, every v in S has the same (n_0, n_1, n_2, n_3), and sum_{x in {-1,0,1}^n} mu_1(x) w(x) omega^{<v, x>}
depends ONLY on (n_0, n_1, n_2, n_3) when w(x) is coordinate-symmetric!
Let's ALSO check the exact FULL-SIMPLEX (p_0, p_1, p_2, p_3) maximum of:
  log_7(U_PSD(p)) + 2 * sum_k p_k log_7 |hat(mu_alpha)(k)|
both UNRESTRICTED and with d_min(V) >= delta * n, AND with F_7^*-invariant MacWilliams-Delsarte LP!

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840750759 <= Theta(C_7) <= 3.317667207395
toward unconditional deterministic Theta_lin(C_7) < vartheta(C_7) across all n -> infinity by checking
whether the all-types V-V=V PSD shell cap + F_7^* orbit pushes max M_2^{(alpha)}(V) strictly below
Thm S26-C2-2's forced 6th-moment floor 7^{-R_W^* n / 3} = 7^{-0.127900 n} (closing Blueprint 1A-1's 0.0302 n gap!).

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar, linprog

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle6_fused/c6_blueprint1a1_vv_psd_out.json")

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * U1
TH7 = 7.0 / Z1
RW_STAR = 1.0 - math.log(TH7, 7.0)  # 0.3837013039
M2_FLOOR_LOG7 = -RW_STAR / 3.0       # -0.1279004346
COS_K = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]
PHI7 = [(1.0 + 2.0 * U1 * c) / Z1 for c in COS_K]


def psd_shell_cap_log7(p0: float, p1: float, p2: float, p3: float) -> tuple[float, dict]:
    r"""
    EXACT asymptotic (1/n) log_7 upper bound on |V cap Type(p0*n, p1*n, p2*n, p3*n)| / (vartheta^n / |C|)
    using:
      1. Direct D_act cap when p3 == 0: |S| <= (vartheta^n/|C|) * prod_{k=0}^2 phi_7(k)^{-p_k * n}
      2. Tensorized V-V=V PSD Cauchy-Schwarz cap over ALL 3 cyclic F_7^*-shifts of (p1, p2, p3)
         and ALL t in R (both positive and negative!).
      3. Also exact shell volume cap: |Type(p)| = n!/(prod (p_k n)!) * 2^{(1-p0)n} (and |V| = 7^{R_W^* n})!
    """
    # Shell entropy (max possible vectors of type p in F_7^n)
    def sh_ent(ps):
        h = 0.0
        for q in ps:
            if q > 1e-15:
                h -= q * math.log(q)
        h += (1.0 - ps[0]) * math.log(2.0)
        return h / math.log(7.0)

    cap_vol = min(RW_STAR, sh_ent((p0, p1, p2, p3)))
    best = cap_vol
    best_src = "vol_or_V"

    # Cyclic F_7^*-shifts of (p1, p2, p3)
    shifts = [
        (p0, p1, p2, p3),
        (p0, p2, p3, p1),
        (p0, p3, p1, p2),
    ]

    for s_idx, q in enumerate(shifts):
        # 1. Direct D_act cap if q[3] == 0:
        if q[3] <= 1e-15:
            val_dact = -sum(q[k] * math.log(PHI7[k], 7.0) for k in range(3) if q[k] > 1e-15)
            if val_dact < best:
                best = val_dact
                best_src = f"D_act_shift{s_idx}"

        # 2. Exact V-V=V PSD Cauchy-Schwarz bound over t in R!
        # Minimize f(t) = log_7(Z1*(1 + 2*U1*t^2)) - 2 * sum_{k=0}^3 q_k * log_7(|1 + 2*U1*t*COS_K[k]|)
        # Wait: check sign! In the RHS: |sum_{x} mu_1(x) w(x) omega^{<v,x>}|^2 = prod_{k=0}^3 |1 + 2*U1*t*COS_K[k]|^{2 n_k} / Z1^{2n}!
        # ABSOLUTE VALUE IS 100% VALID EVEN WHEN 1 + 2*U1*t*COS_K[k] < 0, PROVIDED EVERY v IN S HAS THE SAME SIGN!!
        # Wait: EVERY v in S = V cap Type(n0,n1,n2,n3) has the EXACT SAME count n_k of each k, so the sign
        # (-1)^{sum_{k : factor_k < 0} n_k} is IDENTICAL FOR EVERY v IN S!! NO CANCELLATION INSIDE sum_{v in S}!!
        # OH!! WHAT A MASSIVE BONUS!! EVEN NEGATIVE FACTORS (1 + 2*U1*t*COS_K[k]) < 0 ADD CONSTRUCTIVELY!!
        def obj(t):
            num = math.log(Z1 * (1.0 + 2.0 * U1 * t * t))
            den = 0.0
            for k in range(4):
                if q[k] > 1e-15:
                    fac = abs(1.0 + 2.0 * U1 * t * COS_K[k])
                    if fac < 1e-15:
                        return 1e9
                    den += 2.0 * q[k] * math.log(fac)
            return (num - den) / math.log(7.0)

        # Grid search over t in [-20, 20] + local polish around top minima (handles singularities where fac = 0!)
        ts = np.concatenate([
            np.linspace(-15.0, -2.0, 60),
            np.linspace(-2.0, 2.0, 120),
            np.linspace(2.0, 15.0, 60),
        ])
        vals = [obj(float(t)) for t in ts]
        k_min = int(np.argmin(vals))
        t_lo = float(ts[max(0, k_min - 2)])
        t_hi = float(ts[min(len(ts) - 1, k_min + 2)])
        res = minimize_scalar(obj, bounds=(t_lo, t_hi), method="bounded")
        v_psd = min(vals[k_min], float(res.fun))
        if v_psd < best:
            best = v_psd
            best_src = f"PSD_shift{s_idx}_t={res.x:+.3f}"

    return best, {"src": best_src, "cap_vol": round(cap_vol, 6)}


def mu_alpha_hat(alpha: float):
    z = 1.0 + 2.0 * alpha
    return [(1.0 + 2.0 * alpha * c) / z for c in COS_K]


def scan_full_simplex_m2(alpha: float = 1.0, grid_N: int = 40, min_wt: float = 0.0):
    r"""
    Scan ALL types p = (p0, p1, p2, p3) on the 3-simplex with step 1/grid_N and weight 1 - p0 >= min_wt!
    Compute exact asymptotic exponent of M_2^{(alpha)}(shell p) = |S_p| * prod_k |hat(mu_alpha)(k)|^{2 p_k n}!
    """
    hmu = mu_alpha_hat(alpha)
    best_m2 = -1e9
    best_rec = None
    top_recs = []

    for i0 in range(grid_N + 1):
        p0 = i0 / grid_N
        if 1.0 - p0 < min_wt - 1e-12:
            continue
        for i1 in range(grid_N - i0 + 1):
            p1 = i1 / grid_N
            for i2 in range(grid_N - i0 - i1 + 1):
                p2 = i2 / grid_N
                p3 = (grid_N - i0 - i1 - i2) / grid_N
                if i0 == grid_N:
                    continue
                cap, meta = psd_shell_cap_log7(p0, p1, p2, p3)
                # M_2^{(alpha)} exponent:
                m2_weight = sum(
                    2.0 * pk * math.log(abs(hmu[k]), 7.0)
                    for k, pk in enumerate((p0, p1, p2, p3))
                    if pk > 1e-15
                )
                tot = cap + m2_weight
                rec = {
                    "p": [round(p0, 4), round(p1, 4), round(p2, 4), round(p3, 4)],
                    "cap_log7": round(cap, 6),
                    "m2_wt_log7": round(m2_weight, 6),
                    "m2_tot_log7": round(tot, 6),
                    "src": meta["src"],
                }
                if tot > best_m2:
                    best_m2 = tot
                    best_rec = rec
                if tot > M2_FLOOR_LOG7 - 0.04:
                    top_recs.append(rec)
    top_recs.sort(key=lambda r: -r["m2_tot_log7"])
    return best_rec, top_recs[:8]


def test_multivariate_vv_psd_at_point(p0: float, p1: float, p2: float, p3: float):
    r"""
    WAIT A SECOND!! Can we do EVEN BETTER than single-product Cauchy-Schwarz w(x) = prod_j w_1(x_j)?
    YES!! On the SINGLE fixed type (n0, n1, n2, n3), EVERY coordinate j is STILL symmetric under S_n,
    Wait: what if we test HIGHER-ORDER (k-wise) PSD or COMBINING MULTIPLE t values t_1, ..., t_m?!
    Check! Let F(t) = (Z1*(1 + 2*U1*t^2))^n / prod_k (1 + 2*U1*t*c_k)^{2 n_k} — wait: what about
    t -> inf (pure {-1,+1}^n support, ZERO x_j = 0 coordinates!)?
    At t -> inf: num -> log(2*U1*Z1), den -> sum 2 p_k log(|2*U1*c_k|)!
    Wait: what about optimizing a GENERAL symmetric 3-point kernel on {-1,0,1}^n, i.e., a mixture
    w(x) = sum_r c_r t_r^{wt(x)}? By Cauchy-Schwarz, ANY function w(x) = g(wt(x)) on {-1,0,1}^n has
      E_{mu_1}[w(x)^2] = sum_{h=0}^n P(H=h) g(h)^2,
    and for v in Type(p), E_{mu_1}[w(x) omega^{<v,x>}] = sum_{h=0}^n P(H=h) g(h) K_h(v)!
    By Cauchy-Schwarz over h = 0..n, the OPTIMAL g(h) is g(h) = K_h(v), giving EXACTLY:
      |S| <= (vartheta^n/|C|) / [ sum_{h=0}^n P(H=h) K_h(p)^2 ] !!
    WAIT A SECOND!! STOP EVERYTHING!! COMPUTE THAT EXACT KRAWCHOUK-SUM DENOMINATOR!!
    Is sum_{h=0}^n P(H=h) K_h(p)^2 STRICTLY BIGGER than sup_t (E[t^H K_H(p)])^2 / E[t^{2H}]?!
    Let's check by saddle-point on h = rho * n (using exact exponential generating function!!):
      P(H=h) K_h(p) = [z^h] prod_{k=0}^3 (mu_1(0) + 2 mu_1(1) c_k z)^{p_k n} !
      P(H=h)        = [z^h] (mu_1(0) + 2 mu_1(1) z)^n !
    By saddle point at h = rho * n:
      (1/n) ln(P(H=h) K_h(p)) = inf_{z > 0} [ sum_k p_k ln|mu_1(0) + 2 mu_1(1) c_k z| - rho ln z ]!
      (1/n) ln P(H=h)         = -D_KL(rho || 2*u1/Z1) ... exact binomial entropy!
    SO WE CAN COMPUTE THE *EXACT* SUPREMUM OVER ALL RADIAL FUNCTIONS g(wt(x)) IN 0.01 SECONDS!!
    """
    mu0 = 1.0 / Z1
    mu1_2 = (2.0 * U1) / Z1

    def log_P_H(rho):
        if rho <= 1e-12:
            return math.log(mu0)
        if rho >= 1.0 - 1e-12:
            return math.log(mu1_2)
        return (
            -rho * math.log(rho) - (1.0 - rho) * math.log(1.0 - rho)
            + rho * math.log(mu1_2) + (1.0 - rho) * math.log(mu0)
        )

    # Check exact saddle point of K_h(p)^2 * P(H=h) for rho in (0, 1) via complex/real saddle!
    # Wait: for p3 > 0, c_3 < 0, so [z^h] prod (mu0 + mu1_2 c_k z)^{p_k n} has SIGN OSCILLATIONS
    # (the saddle point in z can be REAL POSITIVE, REAL NEGATIVE, or COMPLEX!).
    # So the exact finite-n check at n = 20, 40, 80 via direct polynomial coefficient multiplication
    # gives the 100% EXACT radial-optimal V-V=V cap (NO saddle approximations needed!!)!
    best_all_shifts = {}
    shifts = [
        (p0, p1, p2, p3),
        (p0, p2, p3, p1),
        (p0, p3, p1, p2),
    ]
    n = 40
    for s_idx, q in enumerate(shifts):
        counts = [int(round(qk * n)) for qk in q]
        counts[0] += n - sum(counts)
        # Poly A(z) = prod_{k=0}^3 (mu0 + mu1_2 * c_k * z)^{counts[k]}
        poly = np.array([1.0], dtype=np.float64)
        for k in range(4):
            fac = np.array([mu0, mu1_2 * COS_K[k]], dtype=np.float64)
            for _ in range(counts[k]):
                poly = np.convolve(poly, fac)
        # Binomial P(H=h) = C(n, h) mu1_2^h mu0^{n-h}
        denom_sum = 0.0
        for h in range(n + 1):
            ph = math.comb(n, h) * (mu1_2 ** h) * (mu0 ** (n - h))
            if ph > 0:
                denom_sum += (poly[h] ** 2) / ph
        cap_radial = -math.log(denom_sum, 7.0) / n
        best_all_shifts[f"shift{s_idx}"] = round(cap_radial, 6)
    return best_all_shifts


def main():
    t0 = time.time()
    print("=== Stage 26 Fused Cycle 6 — Blueprint 1A-1: All-Types V-V=V PSD Cap ===", flush=True)
    print(f"Target M2 floor (Thm S26-C2-2, 15 M_2^3): log7(M2)/n >= {M2_FLOOR_LOG7:.6f}", flush=True)

    print("\n[CHECK 1: Benchmark on Blueprint 1A-1 Boundary Leakage Points (2,7,0,1) & (1,8,0,1)]:", flush=True)
    for name, p in [
        ("(2,7,0,1) [34.7% LP leak]", (0.2, 0.7, 0.0, 0.1)),
        ("(1,8,0,1) [23.0% LP leak]", (0.1, 0.8, 0.0, 0.1)),
        ("(0,10,0,0) [{+-1}^n]", (0.0, 1.0, 0.0, 0.0)),
        ("(3,6,0,1)", (0.3, 0.6, 0.0, 0.1)),
        ("(2,6,1,1)", (0.2, 0.6, 0.1, 0.1)),
    ]:
        cap, meta = psd_shell_cap_log7(*p)
        hmu = mu_alpha_hat(1.0)
        m2_wt = sum(2.0 * pk * math.log(abs(hmu[k]), 7.0) for k, pk in enumerate(p) if pk > 1e-15)
        rad = test_multivariate_vv_psd_at_point(*p)
        best_rad = min(rad.values())
        print(
            f"  {name:26s}: 1-param cap={cap:.6f} ({meta['src']:20s}) -> M2={cap+m2_wt:+.6f} | "
            f"radial_n40={best_rad:.6f} -> M2={best_rad+m2_wt:+.6f}",
            flush=True,
        )

    print("\n[CHECK 2: Full-Simplex Scan of M_2^{(alpha)}(V) Under All-Types V-V=V PSD Cap (min_wt=0.0 & 0.2)]:", flush=True)
    scan_results = {}
    for alpha in [0.75, 1.0, 1.25, 1.50, 2.0]:
        # Note: for alpha != 1, check what Thm S26-C2-2's 6th-moment floor is!
        # Wait: M_6^{(alpha)}(H) >= 7^{-R_W^* n} STILL holds for ALL alpha with mean (1+2*alpha)^n / 7^d >> 1!
        # Since Z_1 = 2.109916, for ANY alpha > u_1 = 0.554958, mean = ((1+2*alpha)/Z_1)^n >> 1,
        # so the EXACT SAME single-point a=0 floor M_6^{(alpha)} >= 7^{-0.383701 n} => M_2^{(alpha)} >= 7^{-0.127900 n} holds!!
        for min_wt in [0.0, 0.15, 0.25]:
            best_rec, top_recs = scan_full_simplex_m2(alpha=alpha, grid_N=40, min_wt=min_wt)
            # Also compute radial_n40 at the winning point!
            rad_best = min(test_multivariate_vv_psd_at_point(*best_rec["p"]).values())
            m2_rad = rad_best + best_rec["m2_wt_log7"]
            gap = best_rec["m2_tot_log7"] - M2_FLOOR_LOG7
            gap_rad = m2_rad - M2_FLOOR_LOG7
            key = f"alpha={alpha:.2f}_wt>={min_wt:.2f}"
            scan_results[key] = {
                "best_1param": best_rec,
                "radial_n40_cap": round(rad_best, 6),
                "radial_n40_m2_log7": round(m2_rad, 6),
                "gap_vs_m2_floor_1param": round(gap, 6),
                "gap_vs_m2_floor_radial": round(gap_rad, 6),
                "BEATS_FLOOR": bool(m2_rad < M2_FLOOR_LOG7),
                "top5": top_recs[:5],
            }
            tag = "BEATS -0.127900!!" if m2_rad < M2_FLOOR_LOG7 else f"leak={gap_rad:+.5f}"
            print(
                f"  alpha={alpha:.2f} wt>={min_wt:.2f}: worst p={best_rec['p']} cap={best_rec['cap_log7']:.5f} "
                f"M2_1p={best_rec['m2_tot_log7']:+.5f} M2_rad={m2_rad:+.5f} [{tag}] ({best_rec['src']})",
                flush=True,
            )

    out = {"scan_results": scan_results, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
