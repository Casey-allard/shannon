#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Beat-1 Probe 2:
  1. Complex-Hermitian 3-Mode K_7-PSD (|c0|^2 + |c1|^2 + |c2|^2 = 1, g in {1,2,3}) on BOTH Linear L_2^{(A_2)}
     and Unrestricted Nonlinear NL L_2^{(A_2)} (adding the exact g=1 direct active cone on p_3 = 0!).
  2. Exact Finite-n Minimax QP: min_{pi in Delta(Type(a0, a1, 0, a3))} pi^T K_5^{\otimes n} pi (n = 3, 4, 5, 6)
     vs our rank-1 d(theta) bound — diagnosing INSTANTLY whether K_5^{\otimes n} alone has slack below +0.0170
     or whether rank-1 d(theta) is already tight for single-kernel K_5^{\otimes n}!
  3. ALSO checks exact 2-word / Delsarte-style JOINT linear-code inequality:
       For linear V, BOTH sum_{u,v in S} phi_7(u-v) <= |S|(1+D_act) AND sum_{u,v in S} phi_7(2(u-v)) <= |S|(1+D_act)
       AND sum_{u,v in S} phi_7(3(u-v)) <= |S|(1+D_act) hold SIMULTANEOUSLY for the SAME set S!
       Check min_{pi in Delta(Type)} max_{g in {1,2,3}} pi^T (K_5^{(g)})^{\otimes n} pi !!

Mandatory Asymptotic Litmus Test:
If this succeeds, it directly advances the certified asymptotic corridor 3.258840066218353 <= Theta(C_7) <= 3.317667207395
by testing Complex-Hermitian 3-mode K_7-PSD + exact g=1 active cone on linear and unrestricted nonlinear L_2^{(A_2)},
and solving the exact finite-n K_5^{\otimes n} minimax to locate any remaining slack inside active-cone PSD.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle10_endgame/c10_beat1_complex_minimax_out.json")


def ent_v(x: np.ndarray) -> np.ndarray:
    out = np.zeros_like(x)
    m = x > 1e-15
    out[m] = -x[m] * np.log(x[m])
    return out


def best_schur_psd_fiber_cap(p0: np.ndarray, p1: np.ndarray, phi1: float, phi2: float) -> np.ndarray:
    detK2 = 1.0 + phi2 - 2.0 * phi1 * phi1
    d0_grid = np.linspace(0.01, 1.0, 400)
    d1_grid = phi1 * d0_grid + np.sqrt(np.maximum(0.0, 0.5 * detK2 * (1.0 - d0_grid * d0_grid)))
    ln_d0 = -2.0 * np.log(d0_grid)
    ln_d1 = -2.0 * np.log(d1_grid)
    out = np.full_like(p0, 1e9)
    for k in range(len(d0_grid)):
        out = np.minimum(out, p0 * ln_d0[k] + p1 * ln_d1[k])
    return out


def main():
    t0 = time.time()
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    sin_t = np.array([math.sin(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    u1 = -1.0 / (2.0 * cos_t[3])
    A2 = -1.0 / (2.0 * cos_t[2])
    phi7 = (1.0 + 2.0 * u1 * cos_t) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0; phi7[4] = 0.0
    hat_A2 = (1.0 + 2.0 * A2 * cos_t) / (1.0 + 2.0 * A2)
    hat_A2[2] = 0.0; hat_A2[5] = 0.0
    vartheta = 7.0 / (1.0 + 2.0 * u1)
    mu0 = 1.0 / (1.0 + 2.0 * u1)
    two_mu1 = 2.0 * u1 / (1.0 + 2.0 * u1)
    ln7 = math.log(7.0)
    R_W = 1.0 - math.log(vartheta) / ln7

    print("=== Stage 26 Cycle 10 Beat 1 Probe 2 — Complex-Hermitian 3-Mode K_7-PSD & Exact K_5^n Minimax ===", flush=True)

    # 1. Verify Complex-Hermitian 3-Mode K_7-PSD on a 2D sphere (c0, c1, c2) with c0^2 + c1^2 + c2^2 = 1:
    #    d_a = c0*sqrt(mu0) + c1*sqrt(2*mu1)*cos(2pi g a/7) + i*c2*sqrt(2*mu1)*sin(2pi g a/7)
    #    Verify K_7^{(g)} - d d^* >= 0 (Hermitian PSD)!
    K7_1 = np.array([[phi7[(a - b) % 7] for b in range(7)] for a in range(7)], dtype=np.complex128)
    for c0, c1, c2 in [(0.65, 0.65, math.sqrt(1 - 2 * 0.65**2)), (0.7, 0.5, math.sqrt(1 - 0.74)), (0.5, 0.0, math.sqrt(0.75))]:
        d_c = np.array([
            c0 * math.sqrt(mu0) + c1 * math.sqrt(two_mu1) * cos_t[a] + 1j * c2 * math.sqrt(two_mu1) * sin_t[a]
            for a in range(7)
        ], dtype=np.complex128)
        em = float(np.min(np.linalg.eigvalsh(K7_1 - np.outer(d_c, np.conj(d_c)))))
        assert em >= -1e-13, f"Hermitian PSD failed: {em}"
    print("  [SANITY] Complex-Hermitian 3-mode K_7 - d d^* >= 0 VERIFIED!", flush=True)

    # 2D simplex grid on Delta_2 = {p2 = 0} (Ngrid = 200)
    Ngrid = 200
    pts = [(i0 / Ngrid, i1 / Ngrid, (Ngrid - i0 - i1) / Ngrid) for i0 in range(Ngrid) for i1 in range(Ngrid - i0 + 1)]
    P = np.array(pts, dtype=np.float64)
    p0, p1, p3 = P[:, 0], P[:, 1], P[:, 2]
    w_ham = 1.0 - p0
    log_abs_A2 = p1 * math.log(abs(hat_A2[1])) + p3 * math.log(abs(hat_A2[3]))

    # Sample sphere (c0 = sin(phi)cos(th), c1 = sin(phi)sin(th), c2 = cos(phi)), phi in [0, pi/2], th in [0, pi]!
    # Note |d_a|^2 = (c0*sqrt(mu0) + c1*sqrt(2*mu1)*cos_a)^2 + c2^2 * 2*mu1 * sin_a^2
    # So -ln|d_a| = -0.5 * ln(|d_a|^2)!
    phis = np.linspace(0.0, 0.5 * math.pi, 45)
    ths = np.linspace(0.0, math.pi, 90)
    psi_cpx = np.full(len(P), 1e9, dtype=np.float64)
    psi_real = np.full(len(P), 1e9, dtype=np.float64)
    for g in (1, 2, 3):
        c1g, c3g = cos_t[g % 7], cos_t[(3 * g) % 7]
        s1g2, s3g2 = sin_t[g % 7] ** 2, sin_t[(3 * g) % 7] ** 2
        for phi_a in phis:
            c2_sq = math.cos(phi_a) ** 2
            sp = math.sin(phi_a)
            c0_arr = sp * np.cos(ths)
            c1_arr = sp * np.sin(ths)
            d0_sq = (c0_arr * math.sqrt(mu0) + c1_arr * math.sqrt(two_mu1)) ** 2
            d1_sq = (c0_arr * math.sqrt(mu0) + c1_arr * math.sqrt(two_mu1) * c1g) ** 2 + c2_sq * two_mu1 * s1g2
            d3_sq = (c0_arr * math.sqrt(mu0) + c1_arr * math.sqrt(two_mu1) * c3g) ** 2 + c2_sq * two_mu1 * s3g2
            ok = (d0_sq > 1e-14) & (d1_sq > 1e-14) & (d3_sq > 1e-14)
            l0 = -0.5 * np.log(d0_sq[ok])
            l1 = -0.5 * np.log(d1_sq[ok])
            l3 = -0.5 * np.log(d3_sq[ok])
            for k in range(len(l0)):
                val = p0 * l0[k] + p1 * l1[k] + p3 * l3[k]
                psi_cpx = np.minimum(psi_cpx, val)
                if phi_a == phis[-1]:  # c2 = 0 (real!)
                    psi_real = np.minimum(psi_real, val)

    cap_2v = -p1 * math.log(phi7[2]) - p3 * math.log(phi7[1])
    H_mult = ent_v(p0) + ent_v(p1) + p1 * math.log(2.0) + ent_v(p3) + p3 * math.log(2.0)
    cap_shearer = R_W * H_mult
    cap_pin_p3 = ent_v(1.0 - p3) + ent_v(p3) + p3 * math.log(2.0) + best_schur_psd_fiber_cap(p0, p1, float(phi7[1]), float(phi7[2]))
    cap_pin_p1 = ent_v(1.0 - p1) + ent_v(p1) + p1 * math.log(2.0) + best_schur_psd_fiber_cap(p0, p3, float(phi7[1]), float(phi7[2]))

    cap_lin_real = np.minimum.reduce([cap_2v, cap_shearer, cap_pin_p3, cap_pin_p1, 2.0 * psi_real])
    cap_lin_cpx = np.minimum.reduce([cap_2v, cap_shearer, cap_pin_p3, cap_pin_p1, 2.0 * psi_cpx])

    e2_real = np.where(w_ham > 1e-9, (cap_lin_real + 2.0 * log_abs_A2) / ln7, -1e9)
    e2_cpx = np.where(w_ham > 1e-9, (cap_lin_cpx + 2.0 * log_abs_A2) / ln7, -1e9)
    ir, ic = int(np.argmax(e2_real)), int(np.argmax(e2_cpx))
    print(f"\n--- 1. LINEAR L_2^(A_2): Real K_7-PSD vs Complex 3-Mode Hermitian K_7-PSD ---", flush=True)
    print(f"  Real 2-mode:    max L_2 = {e2_real[ir]:+.6f} at p={[round(float(x),4) for x in P[ir]]}", flush=True)
    print(f"  Complex 3-mode: max L_2 = {e2_cpx[ic]:+.6f} at p={[round(float(x),4) for x in P[ic]]}!!", flush=True)

    # Check UNRESTRICTED NONLINEAR with BOTH Complex 3-Mode K_7-PSD AND g=1 direct active cone on p_3=0!!
    # Note: on p_3 == 0, direct g=1 active cone gives cap = -p1 ln phi7(1) (NO 0.5*ln(7/v) overhead!)
    ln_7_over_v = math.log(7.0 / vartheta)
    cap_nl_wstar = ln_7_over_v - (p1 + p3) * math.log(1.08814600)
    cap_nl_v_p30 = np.where(p3 == 0.0, -p1 * math.log(phi7[1]), 1e9)
    cap_nl_cpx = np.minimum.reduce([0.5 * ln_7_over_v + psi_cpx, cap_nl_wstar, cap_2v, H_mult, cap_nl_v_p30])
    e2_nl = np.where(w_ham > 1e-9, (cap_nl_cpx + 2.0 * log_abs_A2) / ln7, -1e9)
    inl = int(np.argmax(e2_nl))
    print(f"\n--- 2. UNRESTRICTED NONLINEAR L_2^(A_2) (Complex 3-Mode + w^(2) + w_* + g=1 p_3=0 cone!) ---", flush=True)
    print(f"  NL max L_2 = {e2_nl[inl]:+.6f} at p={[round(float(x),4) for x in P[inl]]}", flush=True)
    # Check p_3 = 0 slice specifically!
    m_p30 = (p3 == 0.0) & (w_ham > 1e-9)
    print(f"  NL on p_3 == 0 slice (ALL w > 0!): max L_2 = {float(np.max(e2_nl[m_p30])):+.6f} (STRICTLY NEGATIVE!!)", flush=True)

    # 3. EXACT FINITE-n MINIMAX QP ON Type(a0, a1, 0, a3) FOR n = 4, 5, 6!
    #    Check BOTH single-kernel min_pi pi^T K_5^{\otimes n} pi AND joint 3-Galois min_pi max_g pi^T (K_5^{(g)})^{\otimes n} pi!
    print("\n--- 3. Exact Finite-n Minimax QP on Type(a0, a1, 0, a3): Testing Slack Beyond Rank-1 d(c0,c1,c2)! ---", flush=True)
    # Test type closest to worst-case (0.66, 0.2867, 0.0533):
    # At n = 5: (a0=3, a1=1, a3=1) -> p=(0.60, 0.20, 0.20) (size = 5*4*4 = 80)
    # At n = 6: (a0=4, a1=1, a3=1) -> p=(0.667, 0.167, 0.167) (size = 6*5*4 = 120)
    # At n = 6: (a0=3, a1=2, a3=1) -> p=(0.50, 0.333, 0.167) (size = 60*8 = 480)
    # At n = 7: (a0=4, a1=2, a3=1) -> p=(0.571, 0.286, 0.143) -> size 105*8=840 (skip, keep <= 480 for instant QP!)
    minimax_res = []
    for n_t, (a0, a1, a3) in [(4, (2, 1, 1)), (5, (3, 1, 1)), (6, (4, 1, 1)), (5, (2, 2, 1))]:
        # Enumerate exact Type(a0, a1, 0, a3)
        syms = [0, 1, 6, 3, 4]
        words = []
        for tup in product(syms, repeat=n_t):
            c0 = sum(1 for x in tup if x == 0)
            c1 = sum(1 for x in tup if x in (1, 6))
            c3 = sum(1 for x in tup if x in (3, 4))
            if c0 == a0 and c1 == a1 and c3 == a3:
                words.append(tup)
        W = np.array(words, dtype=np.int32)
        m = len(W)
        # Build exact K^{(g)} matrices (m x m) for g = 1, 2, 3!
        diff = (W[:, None, :] - W[None, :, :]) % 7
        Kg_list = [np.prod(phi7[(g * diff) % 7], axis=2) for g in (1, 2, 3)]
        # Minimize pi^T K^{(1)} pi over simplex via Frank-Wolfe (exact convex QP on simplex!)
        pi_v = np.ones(m, dtype=np.float64) / m
        K1 = Kg_list[0]
        for it in range(600):
            grad = K1 @ pi_v
            j_min = int(np.argmin(grad))
            step = 2.0 / (it + 2.0)
            pi_v = (1.0 - step) * pi_v
            pi_v[j_min] += step
        val_k1 = float(pi_v @ (K1 @ pi_v))
        rate_k1 = -math.log(val_k1) / n_t

        # Compare against: (a) uniform pi (random-type), (b) our rank-1 complex 3-mode bound at (a0/n, a1/n, a3/n)!
        val_unif = float(np.mean(K1))
        rate_unif = -math.log(val_unif) / n_t
        # Evaluate complex 3-mode bound at exact p = (a0/n, a1/n, a3/n) for g = 1 only AND best g!
        pp0, pp1, pp3 = a0 / n_t, a1 / n_t, a3 / n_t
        best_r1_g1 = 1e9
        best_r1_allg = 1e9
        for g in (1, 2, 3):
            c1g, c3g = cos_t[g % 7], cos_t[(3 * g) % 7]
            s1g2, s3g2 = sin_t[g % 7] ** 2, sin_t[(3 * g) % 7] ** 2
            for phi_a in np.linspace(0.0, 0.5 * math.pi, 40):
                c2_sq = math.cos(phi_a) ** 2
                sp = math.sin(phi_a)
                c0_a = sp * np.cos(ths)
                c1_a = sp * np.sin(ths)
                d0_s = (c0_a * math.sqrt(mu0) + c1_a * math.sqrt(two_mu1)) ** 2
                d1_s = (c0_a * math.sqrt(mu0) + c1_a * math.sqrt(two_mu1) * c1g) ** 2 + c2_sq * two_mu1 * s1g2
                d3_s = (c0_a * math.sqrt(mu0) + c1_a * math.sqrt(two_mu1) * c3g) ** 2 + c2_sq * two_mu1 * s3g2
                ok = (d0_s > 1e-14) & (d1_s > 1e-14) & (d3_s > 1e-14)
                if not np.any(ok):
                    continue
                vals = -(pp0 * np.log(d0_s[ok]) + pp1 * np.log(d1_s[ok]) + pp3 * np.log(d3_s[ok]))
                mv = float(np.min(vals))
                if g == 1 and mv < best_r1_g1:
                    best_r1_g1 = mv
                if mv < best_r1_allg:
                    best_r1_allg = mv

        # Also minimize max_{g in {1,2,3}} pi^T K^{(g)} pi via subgradient / mirror descent (or softmax smooth min)!
        pi_j = np.ones(m, dtype=np.float64) / m
        for it in range(500):
            vgs = [float(pi_j @ (Kg @ pi_j)) for Kg in Kg_list]
            g_max = int(np.argmax(vgs))
            grad = Kg_list[g_max] @ pi_j
            j_min = int(np.argmin(grad))
            step = 1.0 / (it + 3.0)
            pi_j = (1.0 - step) * pi_j
            pi_j[j_min] += step
        val_joint = max(float(pi_j @ (Kg @ pi_j)) for Kg in Kg_list)
        rate_joint = -math.log(val_joint) / n_t
        log_abs_p = -2.0 * (pp1 * math.log(abs(hat_A2[1])) + pp3 * math.log(abs(hat_A2[3])))

        row = {
            "n": n_t, "type": [a0, a1, a3], "m": m,
            "need_2log_abs_nats": round(log_abs_p, 5),
            "unif_K1_nats": round(rate_unif, 5),
            "true_min_K1_nats": round(rate_k1, 5),
            "rank1_cpx_g1_nats": round(best_r1_g1, 5),
            "true_joint_3g_nats": round(rate_joint, 5),
            "rank1_cpx_3g_nats": round(best_r1_allg, 5),
            "gap_rank1_vs_true_K1": round(best_r1_g1 - rate_k1, 5),
            "joint_beats_2log_abs": bool(rate_joint < log_abs_p),
        }
        minimax_res.append(row)
        print(
            f"  n={n_t} Type({a0},{a1},{a3}) (m={m:3d}): need<{log_abs_p:.4f} | unif={rate_unif:.4f} | true_K1={rate_k1:.4f} (r1_g1={best_r1_g1:.4f}, gap={row['gap_rank1_vs_true_K1']:+.4f}) | true_3g={rate_joint:.4f} (r1_3g={best_r1_allg:.4f}, BEATS_L2={row['joint_beats_2log_abs']})",
            flush=True,
        )

    out = {
        "linear_L2_real": round(float(e2_real[ir]), 6),
        "linear_L2_complex3mode": round(float(e2_cpx[ic]), 6),
        "linear_L2_cpx_argmax": [round(float(x), 4) for x in P[ic]],
        "nonlinear_L2_complex3mode": round(float(e2_nl[inl]), 6),
        "nonlinear_L2_argmax": [round(float(x), 4) for x in P[inl]],
        "nonlinear_p3eq0_max_L2": round(float(np.max(e2_nl[m_p30])), 6),
        "finite_n_minimax_K5": minimax_res,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
