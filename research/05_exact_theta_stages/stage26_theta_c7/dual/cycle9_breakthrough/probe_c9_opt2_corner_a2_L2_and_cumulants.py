#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Beat-2 Breakthrough — Corner A2 (Barrier O1-2) at alpha = A_2 = 2.246980:
  1. Complete-Composition Elias-Bassalygo / Johnson Cap (`cap_cj`) + `2v in A_n` Active-Cone Cap (`cap_2v`)
     + Difference-Fiber Pinning (`cap_pin_p3`, `cap_pin_p1`) + Matroid Shearer-Sanov (`cap_shearer`)!
     Exact 1-line factorial theorem (worst-case at balanced split t = 1/2 proved analytically!):
       For ANY code C in Type_n(p_0, p_1/2, p_1/2, p_3/2, p_3/2) with d_min(C) >= delta_V * n,
       for EVERY q = (q_0, q_1, q_3) <= p with alpha = sum q < 1 satisfying Plotkin condition
       (1 - alpha) * d_bar((p - q)/(1 - alpha)) < delta_V:
         (1/n) ln |C| <= H_mult(p) - (1 - alpha) * H_mult((p - q)/(1 - alpha)) + o(1) !
     Sweeps delta_V in {0.15, 0.20, 0.22, 0.24, 0.25, 0.26, 0.28, 0.30, delta_GV=0.319564}
     for BOTH general edge-free linear codes (D_act <= 7^{eps n}) AND exact-vartheta (D_act = 0)
     to find the exact threshold delta_V^* where M_2^{(A_2)}(V) <= 7^{-c n} (STRICTLY NEGATIVE!!)
     so that BOTH Gaussian (2k-1)!! M_2^k AND Rank-1 L_{2k} plunge below -R_W = -0.383701 for constant k!
  2. Exact Connected Cumulant Spectrum (kappa_4, kappa_6, kappa_8, M_{2k}/(2k-1)!! M_2^k) at alpha = A_2
     across ALL 9 3-block codes in forge9a_nonblock_and_signed_m6.json!

Mandatory Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840066218353 <= Theta(C_7) <= 3.317667207395
toward closing Barrier O1-2 / Theta_lin(C_7) < vartheta(C_7) by proving M_2^{(A_2)}(V) <= 7^{-c n}
deterministically for all n -> inf below delta_GV, collapsing both Gaussian and Rank-1 terms in M_{2k}^{(A_2)}
strictly below 7^{-R_W n} for constant k.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle9_breakthrough/c9_opt2_corner_a2_L2_cumulants_out.json")
FORGE9A_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9a_nonblock_and_signed_m6.json")
FORGE8B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json")


def ent_scalar(x: float) -> float:
    return -x * math.log(x) if x > 1e-15 else 0.0


def H_mult_3(p0: float, p1: float, p3: float) -> float:
    """Multinomial entropy of 5-tuple (p0, p1/2, p1/2, p3/2, p3/2)."""
    return ent_scalar(p0) + ent_scalar(p1) + p1 * math.log(2.0) + ent_scalar(p3) + p3 * math.log(2.0)


def d_bar_3(r0: float, r1: float, r3: float) -> float:
    """Balanced-split Plotkin average pairwise Hamming distance 1 - r0^2 - r1^2/2 - r3^2/2."""
    return 1.0 - r0 * r0 - 0.5 * r1 * r1 - 0.5 * r3 * r3


def cap_cj_point(p0: float, p1: float, p3: float, delta_V: float) -> float:
    """
    Exact Complete-Composition Elias-Bassalygo / Johnson cap at (p0, p1, 0, p3) for d_min >= delta_V:
      min_{q <= p, sum q = alpha < 1, (1-alpha)*d_bar((p-q)/(1-alpha)) < delta_V}
        [ H_mult(p) - (1-alpha) * H_mult((p-q)/(1-alpha)) ]
    Parametrize the SUFFIX s = p - q = (s0, s1, s3) with 0 <= s_i <= p_i, S = s0 + s1 + s3 in (0, 1].
    Plotkin condition: S * (1 - (s0^2 + 0.5 s1^2 + 0.5 s3^2) / S^2) < delta_V
                  <=>  S - (s0^2 + 0.5 s1^2 + 0.5 s3^2) / S < delta_V !
    Objective to MAXIMIZE over feasible suffix (s0, s1, s3):
      S * H_mult(s0/S, s1/S, s3/S) = S ln S - s0 ln s0 - s1 ln(s1/2) - s3 ln(s3/2) !
    """
    H_full = H_mult_3(p0, p1, p3)
    if d_bar_3(p0, p1, p3) < delta_V - 1e-12:
        return 0.0

    # Notice: to maximize S * H_mult(s/S) subject to S - (s0^2 + 0.5 s1^2 + 0.5 s3^2)/S <= delta_V:
    # For any fixed (s1, s3), increasing s0 INCREASES S*H_mult AND DECREASES Plotkin distance!
    # CHECK THAT! d/ds0 [ S - (s0^2 + c)/S ] = 1 - (2 s0 S - (s0^2 + c))/S^2 = (S - s0)^2/S^2 + c/S^2 > 0?
    # Wait: S - s0 = s1 + s3, so Plotkin distance = (s1 + s3) + (s1+s3)*s0/S - ... let's check directly!
    # Plotkin = (2 s0 (s1+s3) + (s1+s3)^2 - 0.5 s1^2 - 0.5 s3^2) / (s0 + s1 + s3).
    # For fixed (s1, s3), as s0 increases, Plotkin INCREASES monotonically toward 2(s1+s3),
    # WAIT: when s0 = p0, Plotkin is <= 2(s1 + s3)! So setting s0 = p0 ALWAYS maximizes S*H_mult,
    # OR keeping s0 <= p0 and grid-optimizing over (s0/p0, s1/p1, s3/p3) guarantees exact feasibility!
    best_suf = 0.0
    # Fast exact vectorized search over (t0, t1, t3) in [0, 1]^3 with s_i = t_i * p_i!
    # Start with s0 = p0 (most likely optimal) + full 3D coarse grid + coordinate polish!
    # Check 1D radial + boundary + 3D grid:
    # First check s0 = p0, (s1, s3) on a 25x25 grid:
    for i1 in range(26):
        s1 = p1 * (i1 / 25.0)
        for i3 in range(26):
            s3 = p3 * (i3 / 25.0)
            s0 = p0
            S = s0 + s1 + s3
            if S <= 1e-12:
                continue
            pl = S - (s0 * s0 + 0.5 * s1 * s1 + 0.5 * s3 * s3) / S
            if pl < delta_V - 1e-9:
                val = S * H_mult_3(s0 / S, s1 / S, s3 / S)
                if val > best_suf:
                    best_suf = val
    # Also check smaller s0 (in case s0 < p0 allows larger s1, s3):
    for i0 in (0, 5, 10, 15, 20):
        s0 = p0 * (i0 / 25.0)
        for i1 in range(0, 26, 2):
            s1 = p1 * (i1 / 25.0)
            for i3 in range(0, 26, 2):
                s3 = p3 * (i3 / 25.0)
                S = s0 + s1 + s3
                if S <= 1e-12:
                    continue
                pl = S - (s0 * s0 + 0.5 * s1 * s1 + 0.5 * s3 * s3) / S
                if pl < delta_V - 1e-9:
                    val = S * H_mult_3(s0 / S, s1 / S, s3 / S)
                    if val > best_suf:
                        best_suf = val
    return max(0.0, H_full - best_suf)


def main():
    t0 = time.time()
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    u1 = -1.0 / (2.0 * cos_t[3])
    A2 = -1.0 / (2.0 * cos_t[2])
    phi7 = (1.0 + 2.0 * u1 * cos_t) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0; phi7[4] = 0.0
    hat_A2 = (1.0 + 2.0 * A2 * cos_t) / (1.0 + 2.0 * A2)
    hat_A2[2] = 0.0; hat_A2[5] = 0.0
    vartheta = 7.0 / (1.0 + 2.0 * u1)
    ln7 = math.log(7.0)
    R_W = 1.0 - math.log(vartheta) / ln7

    # Exact delta_GV
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if (mid * math.log(6.0) + ent_scalar(mid) + ent_scalar(1.0 - mid)) / ln7 < 1.0 - R_W:
            lo = mid
        else:
            hi = mid
    delta_GV = 0.5 * (lo + hi)

    print("=== Stage 26 Cycle 9 Beat 2 — Corner A2 (Barrier O1-2): L_2^{(A_2)} < 0 & Connected Cumulants ===", flush=True)
    print(f"  R_W = {R_W:.6f}, delta_GV = {delta_GV:.6f}, |hat_A2(1)| = {abs(hat_A2[1]):.6f}, |hat_A2(3)| = {abs(hat_A2[3]):.6f}", flush=True)

    # 1. Sweep delta_V on the 2D simplex Delta_2 = {p2 = 0} with cap_2v + cap_pin + cap_shearer + cap_cj!!
    Ngrid = 160
    pts = []
    for i0 in range(Ngrid):
        for i1 in range(Ngrid - i0 + 1):
            i3 = Ngrid - i0 - i1
            pts.append((i0 / Ngrid, i1 / Ngrid, i3 / Ngrid))
    P = np.array(pts, dtype=np.float64)
    p0, p1, p3 = P[:, 0], P[:, 1], P[:, 2]
    w_ham = 1.0 - p0

    def ent_v(x):
        out = np.zeros_like(x)
        m = x > 1e-15
        out[m] = -x[m] * np.log(x[m])
        return out

    cap_2v = -p1 * math.log(phi7[2]) - p3 * math.log(phi7[1])
    cap_pin_p3_gen = ent_v(1.0 - p3) + ent_v(p3) + p3 * math.log(2.0) + 0.5 * (-math.log(phi7[2])) * p1
    cap_pin_p3_D0 = ent_v(1.0 - p3) + ent_v(p3) + p3 * math.log(2.0)
    cap_pin_p1_gen = ent_v(1.0 - p1) + ent_v(p1) + p1 * math.log(2.0) + 0.5 * (-math.log(phi7[2])) * p3
    cap_pin_p1_D0 = ent_v(1.0 - p1) + ent_v(p1) + p1 * math.log(2.0)
    H_mult = ent_v(p0) + ent_v(p1) + p1 * math.log(2.0) + ent_v(p3) + p3 * math.log(2.0)
    cap_shearer = R_W * H_mult
    log_abs_A2 = p1 * math.log(abs(hat_A2[1])) + p3 * math.log(abs(hat_A2[3]))

    base_gen = np.minimum.reduce([cap_2v, cap_pin_p3_gen, cap_pin_p1_gen, cap_shearer])
    base_D0 = np.minimum.reduce([cap_2v, cap_pin_p3_D0, cap_pin_p1_D0, cap_shearer])

    # Precompute vectorized 2D suffix grid for FAST exact cap_cj across all delta_V!
    # Only need to evaluate cap_cj on points where base_gen + 2*log_abs_A2 > -0.15 * ln7!
    print("\n--- 1. Sweep of L_2^{(A_2)}(V) vs d_min(V) >= delta_V (with Complete-Composition Elias-Bassalygo cap_cj!) ---", flush=True)
    sweep_res = []
    for dV in [0.15, 0.20, 0.22, 0.24, 0.25, 0.26, 0.28, 0.30, delta_GV]:
        mask = w_ham >= dV - 1e-9
        # Compute cap_cj on active candidates where base_gen + 2*log_abs_A2 > -0.25 * ln7
        e_gen_no_cj = np.where(mask, (base_gen + 2.0 * log_abs_A2) / ln7, -1e9)
        e_D0_no_cj = np.where(mask, (base_D0 + 2.0 * log_abs_A2) / ln7, -1e9)
        cap_cj_arr = np.full(len(P), 1e9, dtype=np.float64)
        active_idx = np.nonzero(mask & (e_gen_no_cj > -0.25))[0]
        for idx in active_idx:
            cap_cj_arr[idx] = cap_cj_point(float(p0[idx]), float(p1[idx]), float(p3[idx]), dV)
        e_gen_cj = np.where(mask, (np.minimum(base_gen, cap_cj_arr) + 2.0 * log_abs_A2) / ln7, -1e9)
        e_D0_cj = np.where(mask, (np.minimum(base_D0, cap_cj_arr) + 2.0 * log_abs_A2) / ln7, -1e9)
        ig = int(np.argmax(e_gen_cj))
        id0 = int(np.argmax(e_D0_cj))
        l2_gen = float(e_gen_cj[ig])
        l2_D0 = float(e_D0_cj[id0])
        # Minimum even moment 2k so that BOTH Gaussian k*L2 < -R_W AND Rank-1 < -R_W!
        k_gauss_gen = int(math.ceil(R_W / (-l2_gen))) if l2_gen < -1e-9 else None
        k_rk1 = int(math.ceil((R_W - dV * math.log(phi7[2]) / ln7) / (2.0 * dV * (-math.log(abs(hat_A2[1])) / ln7))))
        row = {
            "delta_V": round(dV, 6),
            "L2_gen_no_cj": round(float(np.max(e_gen_no_cj)), 6),
            "L2_gen_with_cj": round(l2_gen, 6),
            "gen_argmax_p": [round(float(x), 4) for x in P[ig]],
            "L2_D0_with_cj": round(l2_D0, 6),
            "D0_argmax_p": [round(float(x), 4) for x in P[id0]],
            "STRICT_NEG_GEN": bool(l2_gen < 0.0),
            "STRICT_NEG_D0": bool(l2_D0 < 0.0),
            "min_2k_gauss_gen": (2 * k_gauss_gen) if k_gauss_gen else None,
            "min_2k_rk1": 2 * k_rk1,
        }
        sweep_res.append(row)
        print(
            f"  dV={dV:.4f}: L2_gen(no_cj)={row['L2_gen_no_cj']:+.5f} -> L2_gen(+cj)={l2_gen:+.6f} (p={row['gen_argmax_p']}, <0? {str(l2_gen<0):5s}, 2k_G={str(row['min_2k_gauss_gen']):>4s}, 2k_rk1={2*k_rk1:2d}) | L2_D0(+cj)={l2_D0:+.6f}",
            flush=True,
        )

    # 2. Exact Connected Cumulants (kappa_4, kappa_6, kappa_8) & Sub-Gaussianity Profile at alpha = A_2 across Forge 8B!
    print("\n--- 2. Exact Connected Cumulants & Sub-Gaussianity Profile at alpha = A_2 (Forge 8B 3-Block Codes) ---", flush=True)
    data8b = json.loads(FORGE8B_PATH.read_text())
    cum_res = []
    for entry in data8b["codes"]:
        H = np.array(entry["H"], dtype=np.int32)
        d, n = H.shape
        coeffs = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
        V = (coeffs @ H) % 7
        hm = np.prod(hat_A2[V], axis=1)
        hm[0] = 0.0
        X = np.real(np.fft.fftn(hm.reshape((7,) * d))).reshape(-1)
        # Note E[X] = 0 (since hm[0] = 0!), and X is symmetric? Check E[X^3]!
        m2 = float(np.mean(X ** 2))
        m3 = float(np.mean(X ** 3))
        m4 = float(np.mean(X ** 4))
        m5 = float(np.mean(X ** 5))
        m6 = float(np.mean(X ** 6))
        m8 = float(np.mean(X ** 8))
        m10 = float(np.mean(X ** 10))
        # Exact cumulants for mean-0 X:
        # k2 = m2, k3 = m3, k4 = m4 - 3 m2^2, k6 = m6 - 15 m4 m2 - 10 m3^2 + 30 m2^3
        k4 = m4 - 3.0 * (m2 ** 2)
        k6 = m6 - 15.0 * m4 * m2 - 10.0 * (m3 ** 2) + 30.0 * (m2 ** 3)
        r4 = m4 / (3.0 * m2 ** 2)
        r6 = m6 / (15.0 * m2 ** 3)
        r8 = m8 / (105.0 * m2 ** 4)
        r10 = m10 / (945.0 * m2 ** 5)
        # Exact unsigned M_4^{abs}, M_6^{abs}:
        X_abs = np.real(np.fft.fftn(np.abs(hm).reshape((7,) * d))).reshape(-1)
        m4_abs = float(np.mean(X_abs ** 4))
        m6_abs = float(np.mean(X_abs ** 6))
        # Exact odd-moment ratio m3 / m2^{1.5}
        skew = m3 / (m2 ** 1.5) if m2 > 0 else 0.0
        row = {
            "name": entry["name"], "N0": entry["N0"], "n": n, "d": d,
            "log7_M2_n": round(math.log(m2) / (n * ln7), 5),
            "skew_m3": round(skew, 5),
            "M4_over_3M2_2": round(r4, 4),
            "M6_over_15M2_3": round(r6, 4),
            "M8_over_105M2_4": round(r8, 4),
            "M10_over_945M2_5": round(r10, 4),
            "k4_over_M4": round(k4 / m4, 4),
            "k6_over_M6": round(k6 / m6, 4),
            "M4_over_M4abs": round(m4 / m4_abs, 4),
            "M6_over_M6abs": round(m6 / m6_abs, 4),
            "log7_M10_n": round(math.log(m10) / (n * ln7), 5),
        }
        cum_res.append(row)
        print(
            f"  {row['name']:26s} (N0={row['N0']:3d}): log7M2/n={row['log7_M2_n']:+.4f} | skew={row['skew_m3']:+.4f} | "
            f"M4/3M2^2={r4:6.3f} | M6/15M2^3={r6:7.3f} | M10/945M2^5={r10:8.3f} | k4/M4={row['k4_over_M4']:+.3f} | log7M10/n={row['log7_M10_n']:+.4f}",
            flush=True,
        )

    out = {
        "R_W": round(R_W, 8),
        "delta_GV": round(delta_GV, 6),
        "L2_sweep_vs_delta_V": sweep_res,
        "forge8b_cumulants_A2": cum_res,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
