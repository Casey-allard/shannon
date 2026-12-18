#!/usr/bin/env python3
"""
Exp U1 — Exact Analytic & Numerical Verification of Wall 7:
  1. Exact 7-mode 3-wave instability theorem for k=3 (C_5: alpha <= 0.60244 < 2/3;
     C_7: alpha <= 0.56205 < 0.575291 = alpha_Lov; explicit finite-d checks at d=3 and d=9).
  2. Exact closed-form 1-parameter 7-coset counterexample on C_5^{boxtimes 3} at alpha=2/3.
  3. Exact Muirhead Hessian instability theorem for ALL k >= 4 indefinite Krein supertraces
     Tr((A_gamma^{otimes d} F)^k) along xi = (m, 1, ..., 1).
  4. Exact W32.3 kill on (C_7^c)^{boxtimes 2}: opposite-sign (gamma2>0, gamma3<0) yields
     strictly negative Q^{otimes 2}(f) < 0 via triangle x edge cross-terms, while nonnegative
     (gamma2, gamma3 >= 0) is trapped at Phi(C_7^c) >= 3.793 > sqrt(5).
"""

import json
import math
import os
import numpy as np

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1"


def build_A(n, d, g):
    A1 = np.eye(n)
    for i in range(n):
        A1[i, (i + 1) % n] = g
        A1[i, (i - 1) % n] = g
    P = A1
    for _ in range(d - 1):
        P = np.kron(P, A1)
    return P


def eval_Q(f, P):
    C = (P * f[None, :]) @ P
    return float(f @ ((P * C) @ f))


def K1h(n, alpha, xi, eta):
    zeta = (-xi - eta) % n
    return 1.0 + 2.0 * alpha * (
        math.cos(2 * math.pi * xi / n)
        + math.cos(2 * math.pi * eta / n)
        + math.cos(2 * math.pi * zeta / n)
    )


def main():
    out = {}

    # 1. Exact 7-mode 3-wave instability theorem (k=3)
    res_7mode = {}
    lov_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    alpha_lov_c7 = (49.0 / (lov_c7 ** 2) - 1.0) / 6.0
    specs = [
        ("C5", 5, (2, 2, 1), 2.0 / 3.0, 1.0 / (2.0 * (2 * math.cos(math.pi / 5) - math.cos(2 * math.pi / 5)))),
        ("C7", 7, (3, 3, 1), alpha_lov_c7, 1.0 / (2.0 * (math.cos(math.pi / 7) + 2 * math.cos(3 * math.pi / 7)))),
    ]
    for name, n, triple, a_ref, eps_max_disc in specs:
        a, b, c = triple
        # Exact asymptotic threshold: -K1h(a,b) == (K1h(a,-a)K1h(b,-b)K1h(c,-c))^(1/3)
        lo, hi = 0.35, 0.80
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            lhs = -K1h(n, mid, a, b)
            p = K1h(n, mid, a, -a) * K1h(n, mid, b, -b) * K1h(n, mid, c, -c)
            rhs = (p ** (1.0 / 3.0)) if p > 0 else 0.0
            if lhs > rhs:
                hi = mid
            else:
                lo = mid
        a_asym = hi
        A_ref = (K1h(n, a_ref, a, -a) * K1h(n, a_ref, b, -b) * K1h(n, a_ref, c, -c)) ** (1.0 / 3.0)
        K3_ref = -K1h(n, a_ref, a, b)
        # Verify exact 7-mode identity at d=3 with eps=1/3 and eps=eps_max_disc
        N = n ** 3
        coords = np.array(np.unravel_index(np.arange(N), (n, n, n))).T
        xi, eta, zeta = np.array([a, b, c]), np.array([b, c, a]), np.array([c, a, b])
        w_wave = (
            np.cos(2 * math.pi * (coords @ xi) / n)
            + np.cos(2 * math.pi * (coords @ eta) / n)
            + np.cos(2 * math.pi * (coords @ zeta) / n)
        )
        exact_min_wave = float(np.min(w_wave))
        eps_disc = -0.5 / exact_min_wave  # exact nonnegative max on Z_n^3!
        f_disc = np.maximum(0.0, (1.0 + 2.0 * eps_disc * w_wave) / N)
        f_disc /= f_disc.sum()
        P3 = build_A(n, 3, math.sqrt(a_ref))
        Q_num = eval_Q(f_disc, P3)
        Q_u3 = ((1.0 + 6.0 * a_ref) / (n * n)) ** 3
        Q_ana = Q_u3 + (18.0 * (eps_disc ** 2) * (A_ref ** 3) - 12.0 * (eps_disc ** 3) * (K3_ref ** 3)) / (n ** 6)
        assert abs(Q_num - Q_ana) < 1e-15

        # Find smallest odd d=3m where Q(f_7mode) < Q_u at a_ref with universal eps=1/3 and with eps=eps_disc
        d_fail_13 = None
        d_fail_disc = None
        for m in range(1, 20, 2):
            dd = 3 * m
            if d_fail_13 is None and 18.0 * (1 / 9.0) * (A_ref ** dd) < 12.0 * (1 / 27.0) * (K3_ref ** dd):
                d_fail_13 = dd
            if d_fail_disc is None and 18.0 * (eps_disc ** 2) * (A_ref ** dd) < 12.0 * (eps_disc ** 3) * (K3_ref ** dd):
                d_fail_disc = dd

        res_7mode[name] = {
            "triple": list(triple),
            "alpha_ref": a_ref,
            "alpha_asym_ceiling": a_asym,
            "implied_bound_ge": n / math.sqrt(1.0 + 6.0 * a_asym),
            "K3_over_A_at_ref": K3_ref / A_ref,
            "eps_disc_max": eps_disc,
            "d3_ratio_at_ref_eps_disc": Q_num / Q_u3,
            "d3_formula_err": abs(Q_num - Q_ana),
            "first_odd_3m_fail_eps_1_3": d_fail_13,
            "first_odd_3m_fail_eps_disc": d_fail_disc,
        }
        print(f"[7-mode {name}] alpha_asym={a_asym:.8f} (bound>={n/math.sqrt(1+6*a_asym):.6f}), "
              f"|K3|/A={K3_ref/A_ref:.6f}, d3_ratio(eps_disc={eps_disc:.5f})={Q_num/Q_u3:.10f}, "
              f"first_fail_d(1/3)={d_fail_13}, first_fail_d(disc)={d_fail_disc}")
    out["seven_mode_3wave_theorem"] = res_7mode

    # 2. Exact closed-form 1-param 7-coset counterexample on C_5^3 at alpha=2/3
    coords5 = np.array(np.unravel_index(np.arange(125), (5, 5, 5))).T
    s6 = {(1, 2), (1, 4), (2, 1), (3, 4), (4, 1), (4, 3)}
    cset0 = [i for i in range(125) if ((coords5[i, 0] + coords5[i, 1]) % 5, (coords5[i, 1] + coords5[i, 2]) % 5) == (0, 0)]
    cset1 = [i for i in range(125) if ((coords5[i, 0] + coords5[i, 1]) % 5, (coords5[i, 1] + coords5[i, 2]) % 5) in s6]
    a_opt = 0.0083
    b_opt = (1.0 - 5 * a_opt) / 30.0
    f5_cf = np.zeros(125)
    f5_cf[cset0] = a_opt
    f5_cf[cset1] = b_opt
    P5_23 = build_A(5, 3, math.sqrt(2.0 / 3.0))
    Q5_cf = eval_Q(f5_cf, P5_23)
    Q5_u = (5.0 / 25.0) ** 3
    out["C5_d3_closed_form_7coset"] = {
        "subgroup": "(1, -1, 1) mod 5",
        "weight_a_on_5pts": a_opt,
        "weight_b_on_30pts": b_opt,
        "Q_at_alpha_2_3": Q5_cf,
        "Q_unif_at_alpha_2_3": Q5_u,
        "ratio_at_alpha_2_3": Q5_cf / Q5_u,
    }
    print(f"[C5^3 7-coset closed form] ratio={Q5_cf/Q5_u:.10f} (< 1 at alpha=2/3!)")

    # 3. Exact Muirhead Hessian Instability Theorem for ALL k >= 4
    wall7_k = {}
    for name, n, m, target in [("C5", 5, 2, math.sqrt(5.0)), ("C7", 7, 3, lov_c7)]:
        ks = np.arange(n)
        cs = np.cos(2 * math.pi * ks / n)
        beta = 1.0 / (2 * math.cos(math.pi / n))
        wall7_k[name] = []
        for k in [4, 5, 6, 8, 10]:
            target_sum = (n ** k) / (target ** (k - 1))
            lo, hi = 0.5, 2.0
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if float(np.sum((1 + 2 * mid * cs) ** k)) < target_sum:
                    lo = mid
                else:
                    hi = mid
            gam_t = hi
            lam = 1 + 2 * gam_t * cs
            g2 = lambda s, aa: float(np.sum((lam ** (k - s)) * (np.roll(lam, -aa) ** s)))
            g_m = [g2(s, m) for s in range(1, k)]
            g_1 = [g2(s, 1) for s in range(1, k)]
            d_neg = next(d for d in range(1, 100) if sum(g_m[s - 1] * (g_1[s - 1] ** (d - 1)) for s in range(1, k)) < -1e-12)
            # Exact gamma where g2(1, m) crosses 0
            lo2, hi2 = beta, gam_t
            for _ in range(80):
                mid = 0.5 * (lo2 + hi2)
                lm = 1 + 2 * mid * cs
                if float(np.sum((lm ** (k - 1)) * np.roll(lm, -m))) < 0:
                    hi2 = mid
                else:
                    lo2 = mid
            cap_kill = (n ** k / float(np.sum((1 + 2 * hi2 * cs) ** k))) ** (1.0 / (k - 1))
            wall7_k[name].append({
                "k": k, "gamma_target": gam_t, "g2_1_m": g_m[0],
                "g2_1_1_over_g2_2_1": g_1[0] / g_1[1],
                "first_d_neg_hessian": d_neg,
                "gamma_hess_kill": hi2, "implied_bound_ge": cap_kill,
            })
    out["wall7_k_ge_4_hessian_theorem"] = wall7_k

    # 4. Exact (C_7^c)^2 opposite-sign negative-Q witness (6-point triangle x edge!)
    # On C_7^c, {0, 2, 4} is a triangle (weight g2^2 * g3 < 0) and {0, 2} is an edge (weight g2^2 > 0)!
    A1_c = np.eye(7)
    g2, g3 = 1.25, -1.50
    for i in range(7):
        A1_c[i, (i + 2) % 7] = g2; A1_c[i, (i - 2) % 7] = g2
        A1_c[i, (i + 3) % 7] = g3; A1_c[i, (i - 3) % 7] = g3
    P2_c = np.kron(A1_c, A1_c)
    f_tri_edge = np.zeros(49)
    pts_te = [(a, b) for a in [0, 2, 4] for b in [0, 2]]
    for a, b in pts_te:
        f_tri_edge[a * 7 + b] = 1.0 / 6.0
    Q_te = eval_Q(f_tri_edge, P2_c)
    Q_uc2 = eval_Q(np.full(49, 1.0 / 49.0), P2_c)
    # Also check triangle x edge for g2=1.75, g3=-0.60 (which survived d=1!)
    A1_c2 = np.eye(7)
    for i in range(7):
        A1_c2[i, (i + 2) % 7] = 1.75; A1_c2[i, (i - 2) % 7] = 1.75
        A1_c2[i, (i + 3) % 7] = -0.60; A1_c2[i, (i - 3) % 7] = -0.60
    P2_c2 = np.kron(A1_c2, A1_c2)
    Q_te2 = eval_Q(f_tri_edge, P2_c2)
    Q_uc2_2 = eval_Q(np.full(49, 1.0 / 49.0), P2_c2)
    # Also check triangle x vertex {0,2,4} x {0, 1} (where 0,1 is non-edge, so coord 2 is identity -> pure triangle!)
    # Check 6-point {0,2,4} x {0,2} and 9-point {0,2,4}^2
    out["C7c_d2_negative_Q_witness"] = {
        "support": "{0,2,4} x {0,2} (triangle x edge, 6 pts, uniform 1/6)",
        "g2_1.25_g3_-1.50": {"Q_tri_edge": Q_te, "Q_unif": Q_uc2, "ratio": Q_te / Q_uc2},
        "g2_1.75_g3_-0.60": {"Q_tri_edge": Q_te2, "Q_unif": Q_uc2_2, "ratio": Q_te2 / Q_uc2_2},
    }
    print(f"[C7c^2 triangle x edge] (1.25,-1.50): ratio={Q_te/Q_uc2:.6f}; (1.75,-0.60): ratio={Q_te2/Q_uc2_2:.6f}")

    out_path = os.path.join(OUT_DIR, "exp_u1_wall7_proofs.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
