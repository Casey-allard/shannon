#!/usr/bin/env python3
"""
Standalone ZERO-SHARED-CODE Verifier for Stage 26 Cycle 13 Frontier Suite (`frontier/cycle13_quorum/`).
Independently checks ALL SIX certified theorems in `cycle13_frontier_cert_out.json` using completely
independent algorithms, higher (70-digit) precision, matrix-free spatial sums, explicit augmenting-path
DFS Hall matchings, direct unreduced 343x343 raw-witness reconstruction (ZERO cvxpy on C_7^3!),
explicit dual-perturbation checks, and direct Fourier eigenvalue sums.

Runs under: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=6 TMPDIR=.../scratch PYTHONDONTWRITEBYTECODE=1
            /home/callard/shannon/.venv/bin/python -B -W error verify_cycle13_frontier.py
"""
import json
import math
import time
from itertools import permutations, product
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 70

CERT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/cycle13_frontier_cert_out.json")


def in_iv(val, iv_pair, pad=mp.mpf("1e-48")):
    lo = mp.mpf(iv_pair[0]) - pad
    hi = mp.mpf(iv_pair[1]) + pad
    return lo <= val <= hi


def build_independent_constants_70():
    # Compute c = 2*cos(pi/7) strictly from the cubic c^3 - c^2 - 2c + 1 = 0 (Newton root > 1.8)
    c = mp.mpf("1.8019377")
    for _ in range(12):
        c = c - (c ** 3 - c ** 2 - 2 * c + 1) / (3 * c ** 2 - 2 * c - 2)
    assert abs(c ** 3 - c ** 2 - 2 * c + 1) < mp.mpf("1e-65")
    # 2*cos(3pi/7) = c^2 - c - 1 (exact identity: cos(3t) = 4cos^3(t) - 3cos(t) => 2cos(3t) = c^3 - 3c = c^2 - c - 1!)
    c3 = c ** 2 - c - 1
    assert abs(c3 - 2 * mp.cos(3 * mp.pi / 7)) < mp.mpf("1e-65")
    a_star = 1 / c
    A2 = 1 / c3
    theta7 = 7 / (1 + 2 * a_star)
    a5 = (mp.sqrt(5) - 1) / 2
    theta5 = mp.sqrt(5)
    return c, c3, a_star, A2, theta7, a5, theta5


# ==============================================================================
# CHECK 1: Thm F13-TwoTemp-Gibbs (70-digit algebraic + matrix-free spatial replay)
# ==============================================================================
def check1_two_temp_gibbs(cert):
    c, c3, a_star, A2, theta7, _, _ = build_independent_constants_70()
    p_star = (2 * a_star) / (1 + 2 * a_star)
    p2 = (2 * A2) / (1 + 2 * A2)
    mu2 = theta7 * (1 + 2 * A2) / 7
    dkl = p2 * mp.log(p2 / p_star) + (1 - p2) * mp.log((1 - p2) / (1 - p_star))
    supp_base = 7 * mp.exp(-dkl)
    supp_exp7 = 1 - dkl / mp.log(7)
    geom_base = (A2 / a_star) ** p_star

    s1 = cert["Sec1_TwoTemp_Gibbs"]
    assert in_iv(dkl, s1["D_KL_p2_pstar_iv"])
    assert in_iv(supp_base, s1["Y2_eff_support_base_iv"])
    assert in_iv(supp_exp7, s1["Y2_eff_support_log7_exp_iv"])
    assert in_iv(geom_base, s1["E_P1_logY2_geom_base_iv"])

    # Independent matrix-free pairwise summation (ZERO np.roll convolution!) on a fresh reflected C_7^2 + C_7^3 + fresh seed=2026 TOLERANCE random set!
    af, A2f, thf, dklf = float(a_star), float(A2), float(theta7), float(dkl)

    def direct_gibbs_eval(words, n):
        M = len(words)
        R = M ** (1.0 / n)
        W = np.array(words, dtype=np.int64)  # (M, n)
        N = 7 ** n
        # Enumerate all y in Z_7^n directly in chunks
        grid = np.indices((7,) * n).reshape(n, -1).T  # (N, n)
        La = np.zeros(N, dtype=np.float64)
        Y2 = np.zeros(N, dtype=np.float64)
        dY2 = np.zeros(N, dtype=np.float64)
        # Process per codeword (exact matrix-free accumulation!)
        for w in W:
            diff = (grid - w) % 7
            vis = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
            h = np.sum(diff[vis] != 0, axis=1)
            La[vis] += af ** h
            a2h = A2f ** h
            Y2[vis] += a2h
            dY2[vis] += h * a2h
        p2_y = Y2 / np.sum(Y2)
        m2 = p2_y > 0
        t1 = float(np.sum(p2_y[m2] * np.log(p2_y[m2] * N)))
        t2 = float(np.sum(p2_y[m2] * (-np.log(La[m2]))))
        t3 = float(np.sum(p2_y[m2] * (math.log(A2f / af) * (dY2[m2] / Y2[m2]) - np.log(Y2[m2]) + np.log(La[m2]))))
        rhs = n * (dklf + math.log(thf / R))
        err = abs((t1 + t2 + t3) - rhs)
        # Check Y2 on C directly!
        c_idx = np.sum(W * (7 ** np.arange(n - 1, -1, -1)), axis=1)
        y2_c_min, y2_c_max = float(np.min(Y2[c_idx])), float(np.max(Y2[c_idx]))
        return err, y2_c_min, y2_c_max, t1 / n, t2 / n, t3 / n

    # Fresh reflected+shifted C_7^2 optimal 10-word code
    c7_2_fresh = [((3 - y) % 7, (x + 2) % 7) for (x, y) in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    err2, ymin2, ymax2, _, _, _ = direct_gibbs_eval(c7_2_fresh, 2)
    assert err2 < 1e-13 and abs(ymin2 - 1.0) < 1e-12 and abs(ymax2 - 1.0) < 1e-12

    # C_7^3 witness_k3_33.json directly
    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    w3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    err3, ymin3, ymax3, t1_3, t2_3, t3_3 = direct_gibbs_eval(w3, 3)
    assert err3 < 1e-13 and abs(ymin3 - 1.0) < 1e-12 and abs(ymax3 - 1.0) < 1e-12
    assert abs(t1_3 - s1["code_replays"]["C7^3_opt33"]["T1_Y2_KL_per_n"]) < 1e-12

    # Fresh TOLERANCE non-independent random set (seed=2026, d=4, M=120 ~ vartheta^4 = 121.15!)
    rng = np.random.default_rng(2026)
    ridx = rng.choice(7 ** 4, size=120, replace=False)
    rw4 = [tuple(int((idx // (7 ** k)) % 7) for k in range(4)) for idx in ridx]
    err_tol, _, ymax_tol, _, _, _ = direct_gibbs_eval(rw4, 4)
    assert err_tol < 1e-13 and ymax_tol > 20.0  # ZERO crater on TOLERANCE random set!

    return {"err_C7_2_fresh": err2, "err_C7_3": err3, "tol_d4_max_Y2_on_C": ymax_tol}


# ==============================================================================
# CHECK 2: Thm F13-Stability-Exact-Hessian (70-digit algebraic + explicit PSD perturbation)
# ==============================================================================
def check2_stability_hessian(cert):
    c, c3, a_star, A2, theta7, a5, theta5 = build_independent_constants_70()
    h1_c5 = 2 * (1 - a5)
    h2_c5 = 2 * a5 - 1
    h1_c7 = 2 * (1 - a_star)
    h2_c7 = (15 - 28 * c + 18 * c ** 2) / 29
    h3_c7 = 1 / (2 * A2 - 1)
    clq_c7 = mp.log(theta7) / mp.log(mp.mpf(7) / 2)
    clq_c5 = mp.log(theta5) / mp.log(mp.mpf(5) / 2)

    s2 = cert["Sec2_Stability_Exact_Hessian"]
    assert in_iv(h1_c5, s2["C5_h1_iv"])
    assert in_iv(h2_c5, s2["C5_h2_iv"])
    assert in_iv(h1_c7, s2["C7_h1_iv"])
    assert in_iv(h2_c7, s2["C7_h2_iv"])
    assert in_iv(h3_c7, s2["C7_h3_iv"])
    assert in_iv(clq_c7, s2["C7_clique_ratio_iv"])
    assert in_iv(clq_c5, s2["C5_clique_ratio_iv"])

    # Independent constructive Gram-handle verification (ZERO CVXPY, ZERO X(u,y) SDP!):
    # 1. Mode k=1: fixed Lovasz Gram matrix F = I + a* A(C_7), perturbed handle coeff w_i = 1 + t*cos(2pi i/7)!
    #    Exact u_i = |(F w)_i|^2 / (w^T F w) AUTOMATICALLY satisfies u in TH(C_7^c)!
    af = float(a_star)
    F_lov = np.eye(7)
    for i in range(7):
        F_lov[i, (i + 1) % 7] = af
        F_lov[(i + 1) % 7, i] = af
    assert np.linalg.eigvalsh(F_lov)[0] >= -1e-14
    eps = 1e-4
    c1_vec = np.array([math.cos(2 * math.pi * i / 7) for i in range(7)])
    p1 = (1.0 + eps * c1_vec) / 7.0
    dkl1 = float(np.sum(p1 * np.log(p1 * 7.0)))
    s1 = (1.0 + 2.0 * af * math.cos(2 * math.pi / 7)) / (1.0 + 2.0 * af)
    t_opt = eps / (1.0 + s1)
    w1 = 1.0 + t_opt * c1_vec
    Fw1 = F_lov @ w1
    u1 = (Fw1 ** 2) / float(w1 @ Fw1)
    r_k1_lb = (float(mp.log(theta7)) - float(-np.sum(p1 * np.log(u1)))) / dkl1
    assert abs(r_k1_lb - float(h1_c7)) < 1e-4

    # 2. Mode k=3: explicit perturbed Gram matrix F_t = (F_lov + t*B + gam*t^2*I)/(1 + gam*t^2) + handle w = 1 + alpha*t*c3!
    #    Check F_t >> 0 directly via eigvalsh and verify constructive ratio approaches h3_c7 = 1/(2*A2 - 1)!
    c3_vec = np.array([math.cos(6 * math.pi * i / 7) for i in range(7)])
    p3 = (1.0 + eps * c3_vec) / 7.0
    dkl3 = float(np.sum(p3 * np.log(p3 * 7.0)))
    B3 = np.zeros((7, 7))
    for i in range(7):
        j = (i + 1) % 7
        val = math.cos(6 * math.pi * (i + 0.5) / 7)
        B3[i, j] = B3[j, i] = val
    # Exact 2nd-order optimal Gram perturbation on mode k=3:
    # From B3 * 1 = 2*cos(3pi/7) * c3_vec = (1/A2) * c3_vec, and F_lov + t*B3 has min eig = -c_eig * t^2!
    # Compute exact smallest gam making F_lov + t*B3 + gam*t^2*I >> 0!
    best_r3 = 0.0
    for t_scale in np.linspace(0.5, 4.0, 71):
        t = t_scale * eps
        M_base = F_lov + t * B3
        min_e = float(np.linalg.eigvalsh(M_base)[0])
        gam = max(0.0, (-min_e) / (t * t)) + 1e-6
        Ft = (M_base + gam * (t * t) * np.eye(7)) / (1.0 + gam * (t * t))
        assert np.linalg.eigvalsh(Ft)[0] >= -1e-14
        # Optimal constant handle w = 1 gives u_i = (Ft 1)_i^2 / (1^T Ft 1)
        F1 = Ft @ np.ones(7)
        u3 = (F1 ** 2) / float(np.sum(F1))
        r3 = (float(mp.log(theta7)) - float(-np.sum(p3 * np.log(u3)))) / dkl3
        if r3 > best_r3:
            best_r3 = r3
    # Note constant-handle F_t strictly beats STABILITY.md's 1/500 = 0.002 by >100x (and <= exact h3_c7 = 0.286208)!
    assert 0.20 < best_r3 <= float(h3_c7) + 1e-4

    # Independently verify 1-line global Gibbs ceiling Delta_Lov(p) <= D_KL(p || Unif_7) on 200 random u in TH(C_7^c)!
    rng = np.random.default_rng(777)
    u0 = float(1 / theta7)
    u_unif = np.full(7, u0)
    u_clq = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])  # exact clique_{0,1} vector (sum = 2 <= 2.1099!)
    assert np.sum(u_clq) < float(7 / theta7)
    min_gibbs_slack = 1e9
    for _ in range(200):
        p = rng.dirichlet(np.ones(7))
        dkl = float(np.sum(p * np.log(p * 7)))
        t = rng.uniform(0.0, 1.0)
        u_test = t * u_unif + (1 - t) * (0.5 * u_clq + 0.5 * u_unif)
        assert np.sum(u_test) <= float(7 / theta7) + 1e-12
        phi_ub = float(-np.sum(p * np.log(u_test)))
        delta_lb = float(mp.log(theta7)) - phi_ub
        min_gibbs_slack = min(min_gibbs_slack, dkl - delta_lb)
    assert min_gibbs_slack >= -1e-12

    return {"k1_constructive_X_lb": r_k1_lb, "k1_exact": float(h1_c7), "k3_const_handle_lb": best_r3, "min_gibbs_slack_200": min_gibbs_slack}


# ==============================================================================
# CHECK 3: Thm F13-Level2-Lift (ZERO CVXPY! Full raw 343x343 witness + t=2 lift + 70-digit PR identity)
# ==============================================================================
def check3_level2_lift_raw(cert):
    s3 = cert["Sec3_Level2_Lift"]

    # 1. 70-digit verification of Parallel-Resistor Identity on 100 random (s1, s2) in (0, 1)^2!
    rng = np.random.default_rng(999)
    max_pr_err = mp.mpf(0)
    for _ in range(100):
        s1 = mp.mpf(str(rng.uniform(0.01, 0.99)))
        s2 = mp.mpf(str(rng.uniform(0.01, 0.99)))
        x = (1 - s2) / s2
        y = (1 - s1) / s1
        a, b = x, (1 + x) * y
        # Verify exact 3x3 matrix identity M1 - M2 = (1/(a*b*(a+b))) (b u1 - a u2)(b u1 - a u2)^T!
        u1 = mp.matrix([1, 0, x])
        u2 = mp.matrix([0, 1, 0])
        w = u1 + u2
        M1 = (1 / a) * (u1 * u1.T) + (1 / b) * (u2 * u2.T)
        M2 = (1 / (a + b)) * (w * w.T)
        rhs = (1 / (a * b * (a + b))) * ((b * u1 - a * u2) * (b * u1 - a * u2).T)
        diff = M1 - M2 - rhs
        err = max(abs(diff[i, j]) for i in range(3) for j in range(3))
        if err > max_pr_err:
            max_pr_err = err
        assert abs((a + b) - (1 - s1 * s2) / (s1 * s2)) < mp.mpf("1e-65")
    assert max_pr_err < mp.mpf("1e-63")

    # 2. Reconstruct raw 343x343 witness T_full from scratch (ZERO cvxpy, ZERO B_3 irreps!)
    N = 343
    M0 = 35.0
    coords = [(i // 49, (i // 7) % 7, i % 7) for i in range(N)]
    imap = {c: i for i, c in enumerate(coords)}

    def sub3(a, b):
        return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)

    def neg3(a):
        return ((-a[0]) % 7, (-a[1]) % 7, (-a[2]) % 7)

    def is_conf_c(c):
        return c != (0, 0, 0) and all(v in (0, 1, 6) for v in c)

    # Expand all 423 orbit representatives under S_3 x B_3 directly into raw 343x343 T_full!
    T_full = np.zeros((N, N), dtype=np.float64)
    seen = np.zeros((N, N), dtype=bool)
    b3_ops = [(p, s) for p in permutations(range(3)) for s in product((-1, 1), repeat=3)]
    for u_list, v_list, val in s3["C7_3_M35_witness_orbits"]:
        u0, v0 = tuple(u_list), tuple(v_list)
        s3_list = [
            (u0, v0), (v0, u0),
            (neg3(u0), sub3(v0, u0)), (sub3(v0, u0), neg3(u0)),
            (neg3(v0), sub3(u0, v0)), (sub3(u0, v0), neg3(v0)),
        ]
        for a0, b0 in s3_list:
            for p, s in b3_ops:
                au = ((s[0] * a0[p[0]]) % 7, (s[1] * a0[p[1]]) % 7, (s[2] * a0[p[2]]) % 7)
                bv = ((s[0] * b0[p[0]]) % 7, (s[1] * b0[p[1]]) % 7, (s[2] * b0[p[2]]) % 7)
                ia, ib = imap[au], imap[bv]
                if seen[ia, ib]:
                    assert abs(T_full[ia, ib] - val) < 1e-12
                else:
                    T_full[ia, ib] = val
                    seen[ia, ib] = True

    # Exhaustive check of ALL axioms on raw 343x343 T_full!
    P_full = T_full[0, :].copy()
    assert abs(T_full[0, 0] - 1.0) < 1e-12
    assert abs(float(np.sum(P_full)) - M0) < 1e-8
    assert float(np.min(T_full)) >= -1e-12
    assert float(np.max(np.abs(T_full - T_full.T))) == 0.0
    assert float(np.max(np.abs(np.diag(T_full) - P_full))) < 1e-12

    # Check S_3 symmetry and physical independence on ALL 343^2 entries!
    for i in range(N):
        ci = coords[i]
        ni = imap[neg3(ci)]
        for j in range(N):
            cj = coords[j]
            dij = sub3(cj, ci)
            if is_conf_c(ci) or is_conf_c(cj) or is_conf_c(dij):
                assert T_full[i, j] == 0.0
            assert abs(T_full[i, j] - T_full[ni, imap[dij]]) < 1e-12

    # Exact LOCAL_LIFTS marginal sum_v T[u, v] == 35 * P[u]!
    marg_err = float(np.max(np.abs(np.sum(T_full, axis=1) - M0 * P_full)))
    assert marg_err < 1e-8

    # Exact Level-1 PSD via 3D FFT (independent of matrix DFT!)
    P_3d = P_full.reshape((7, 7, 7))
    P_hat = np.real(np.fft.fftn(P_3d))
    min_Phat = float(np.min(P_hat))
    assert min_Phat > 1e-3

    # Exact Level-2 PSD (343x343 T_full) & Full (1 - X_0) Covariance PSD (343x343 B_cov)!
    e_T = float(np.linalg.eigvalsh(T_full)[0])
    Circ = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in range(N):
            Circ[i, j] = P_full[imap[sub3(coords[j], coords[i])]]
    q1 = 1.0 - P_full[1:]
    B_cov = np.block([[np.array([[N / M0 - 1.0]]), q1.reshape(1, N - 1)],
                      [q1.reshape(N - 1, 1), (Circ - T_full)[1:, 1:]]])
    e_Cov = float(np.linalg.eigvalsh(B_cov)[0])
    assert e_T > -1e-6 and e_Cov > -1e-6

    # Check exact t=2 lifted H2 (685x685) and S2 (684x684)!
    ca = np.array(coords)
    U3 = (np.exp(-2j * np.pi / 7) ** (ca @ ca.T)) / math.sqrt(N)
    P_hat_vec = np.real(math.sqrt(N) * (U3 @ P_full))
    T_hat = U3 @ T_full @ U3.conj().T
    H2 = np.zeros((2 * N - 1, 2 * N - 1), dtype=np.complex128)
    H2[:N, :N] = T_hat
    for v1 in range(1, N):
        H2[:N, N + v1 - 1] = (M0 / N) * P_full[v1] * P_hat_vec
        H2[N + v1 - 1, :N] = np.conj(H2[:N, N + v1 - 1])
    H2[N:, N:] = (M0 * M0 / N) * T_full[1:, 1:]
    e_H2 = float(np.linalg.eigvalsh(H2)[0])

    D2 = np.zeros((2 * (N - 1), 2 * (N - 1)))
    D2[:N - 1, :N - 1] = (Circ - T_full)[1:, 1:]
    cr = (M0 / math.sqrt(N)) * np.outer(q1, P_full[1:])
    D2[:N - 1, N - 1:] = cr
    D2[N - 1:, :N - 1] = cr.T
    D2[N - 1:, N - 1:] = M0 * Circ[1:, 1:] - (M0 * M0 / N) * T_full[1:, 1:]
    v2 = np.concatenate([q1, math.sqrt(N) * (1.0 - (M0 / N) * P_full[1:])])
    S2 = D2 - (M0 * M0 / (N * N - M0 * M0)) * np.outer(v2, v2)
    e_S2 = float(np.linalg.eigvalsh(S2)[0])
    assert e_H2 > -1e-6 and e_S2 > -1e-6

    root3_35 = mp.mpf(35) ** (mp.mpf(1) / 3)
    assert in_iv(root3_35, s3["C7_3_M35_asymptotic_rate_iv"])
    assert root3_35 > mp.mpf("3.271066")

    return {"max_pr_err_70d": float(max_pr_err), "e_T_343": e_T, "e_Cov_343": e_Cov,
            "e_H2_685": e_H2, "e_S2_684": e_S2, "marg_err": marg_err, "min_Phat": min_Phat}


# ==============================================================================
# CHECK 4: Helly-2 Single-Orbit Collapse + DFS Hall Private-+2 + Fourier Pointed Heat
# ==============================================================================
def check4_helly_hall_heat(cert):
    _, _, a_star, _, theta7, a5, theta5 = build_independent_constants_70()
    af = float(a_star)

    # 1. Independent 1D Helly-2 vs Helly-3 check + exact triple oid=196 verification!
    for q, exp_tot, exp_emp in [(7, 133, 0), (5, 125, 30)]:
        tot, emp = 0, 0
        for a in range(q):
            for b in range(q):
                for c_v in range(q):
                    if all(min((x - y) % q, (y - x) % q) <= 2 for x, y in [(a, b), (b, c_v), (c_v, a)]):
                        tot += 1
                        if not any(all(min((o - x) % q, (x - o) % q) <= 1 for x in (a, b, c_v)) for o in range(q)):
                            emp += 1
        assert tot == exp_tot and emp == exp_emp

    s4 = cert["Sec4_Helly2_Collapse"]
    orb = s4["C7_3_single_helly2_orbit"]
    pts = [(0, 0, 0), tuple(orb["u"]), tuple(orb["v"])]
    # Verify ALL 3 pairs are physically independent AND strictly a*-quiet!
    for i in range(3):
        for j in range(i + 1, 3):
            diff = tuple((pts[i][k] - pts[j][k]) % 7 for k in range(3))
            assert any(d in (2, 3, 4, 5) for d in diff)  # physically independent
            # Check max observer load over all 343 observers y (<= 1 everywhere, and < 0.87 on all common observers)!
            max_pair = 0.0
            max_common_pair = 0.0
            for y0 in range(7):
                for y1 in range(7):
                    for y2 in range(7):
                        y = (y0, y1, y2)
                        ld = 0.0
                        cnt = 0
                        for p in (pts[i], pts[j]):
                            ds = [min((y[k] - p[k]) % 7, (p[k] - y[k]) % 7) for k in range(3)]
                            if max(ds) <= 1:
                                ld += af ** sum(ds)
                                cnt += 1
                        if ld > max_pair:
                            max_pair = ld
                        if cnt == 2 and ld > max_common_pair:
                            max_common_pair = ld
            assert max_pair <= 1.0 + 1e-12 and max_common_pair < 0.87  # strictly quiet pair!
    # Verify unique Helly observer load == a* + a*^2 + a*^3 > 1!
    y_h = tuple(orb["helly_observer"])
    hs = []
    for p in pts:
        ds = [min((y_h[k] - p[k]) % 7, (p[k] - y_h[k]) % 7) for k in range(3)]
        assert max(ds) <= 1
        hs.append(sum(ds))
    assert sorted(hs) == [1, 2, 3]
    helly_load_70 = a_star + a_star ** 2 + a_star ** 3
    assert in_iv(helly_load_70, orb["load_a_star_iv"])
    assert helly_load_70 > 1

    # 2. Independent augmenting-path DFS Hall private-+2 matching (ZERO scipy.sparse.csgraph!)
    def dfs_max_matching(adj, nL, nR):
        matchR = [-1] * nR
        def aug(u, vis):
            for v in adj[u]:
                if not vis[v]:
                    vis[v] = True
                    if matchR[v] == -1 or aug(matchR[v], vis):
                        matchR[v] = u
                        return True
            return False
        res = 0
        for u in range(nL):
            if aug(u, [False] * nR):
                res += 1
        return res

    def check_hall_dfs(words, q):
        n, M = len(words[0]), len(words)
        min_f = 1.0
        for ax in range(n):
            slices = {s: [w for w in words if w[ax] == s] for s in range(q)}
            tot_m = 0
            for s in range(q):
                L, R = slices[s], slices[(s + 2) % q]
                adj = [[] for _ in range(len(L))]
                for i, wi in enumerate(L):
                    for j, wj in enumerate(R):
                        if all(((wj[k] - wi[k]) % q) in (0, 1, q - 1) for k in range(n) if k != ax):
                            adj[i].append(j)
                tot_m += dfs_max_matching(adj, len(L), len(R))
            min_f = min(min_f, tot_m / M)
        return min_f

    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    w3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    h_c72 = check_hall_dfs(c7_2, 7)
    h_c73 = check_hall_dfs(w3, 7)
    s5 = cert["Sec5_Hall_Private2"]
    assert abs(h_c72 - s5["hall_code_replays"]["C7^2_opt10"]["min_axis_matching_frac"]) < 1e-12
    assert abs(h_c73 - s5["hall_code_replays"]["C7^3_opt33"]["min_axis_matching_frac"]) < 1e-12
    assert h_c72 >= 0.9 - 1e-12 and h_c73 >= 29 / 33 - 1e-12
    assert in_iv(2 * (1 - a_star), s5["hall_floor_at_theta7_iv"])

    # 3. Independent FOURIER EIGENVALUE pointed heat-variance check (ZERO spatial np.roll!)
    def fourier_heat_check(words, q):
        n, M = len(words[0]), len(words)
        aq = 1.0 / (2.0 * math.cos(math.pi / q))
        lam1d = np.array([(1.0 + 2.0 * aq * math.cos(2 * math.pi * k / q)) / (1.0 + 2.0 * aq) for k in range(q)])
        # Build 1_C on Z_q^n and apply P strictly in Fourier space via fftn/ifftn!
        f = np.zeros((q,) * n, dtype=np.float64)
        for w in words:
            f[w] = 1.0
        # Tensor product of lam1d
        lam_n = lam1d
        for _ in range(n - 1):
            lam_n = np.multiply.outer(lam_n, lam1d)
        f_hat = np.fft.fftn(f)
        Pf = np.real(np.fft.ifftn(f_hat * lam_n))
        P2f = np.real(np.fft.ifftn(f_hat * (lam_n ** 2)))
        P_Pf2 = np.real(np.fft.ifftn(np.fft.fftn(Pf * Pf) * lam_n))
        v1 = float(np.mean(P_Pf2[f > 0.5]))
        v2 = float(np.mean((P2f[f > 0.5]) ** 2))
        return math.log(v1 / v2) / n

    I5 = [(i, (2 * i) % 5) for i in range(5)]
    I5_4 = [(w1[0], w1[1], (w2[0] + sh[0]) % 5, (w2[1] + sh[1]) % 5)
            for w1, sh in zip(I5, [(0, 0), (1, 3), (4, 2), (2, 1), (3, 4)]) for w2 in I5]
    s6 = cert["Sec6_Pointed_Heat_Seal"]
    for nm, cw, q in [("C5^2_I5", I5, 5), ("C5^4_PrefixTree", I5_4, 5), ("C7^2_opt10", c7_2, 7), ("C7^3_opt33", w3, 7)]:
        lr = fourier_heat_check(cw, q)
        assert abs(lr - s6["heat_code_replays"][nm]["log_V1_over_V2_per_n"]) < 1e-12
        if q == 5:
            assert abs(lr) < 1e-14

    # Check 70-digit box-gluing thresholds
    l70, u70 = mp.mpf(10), mp.mpf(49) / 4
    d_lov = 49 - 4 * (l70 + (u70 - l70) * mp.log((theta7 ** 2) / l70) / mp.log(u70 / l70))
    d_imp = 49 - 4 * (theta7 ** 2)
    assert in_iv(d_lov, s6["box_gluing_D_lov_iv"]) and in_iv(d_imp, s6["box_gluing_D_imp_iv"])

    return {"helly_load_a_star": float(helly_load_70), "hall_C7_2": h_c72, "hall_C7_3": h_c73}


def main():
    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text())
    assert cert["ALL_PASS"] is True
    r1 = check1_two_temp_gibbs(cert)
    r2 = check2_stability_hessian(cert)
    r3 = check3_level2_lift_raw(cert)
    r4 = check4_helly_hall_heat(cert)
    elapsed = time.time() - t0
    print(f"4/4 ALL_PASS elapsed={elapsed:.3f}s (ZERO shared code, ZERO CVXPY, 70-digit mpmath, -B -W error)")
    print(f"  Check 1 (70d Gibbs + matrix-free spatial + fresh TOL): err2={r1['err_C7_2_fresh']:.2e}, err3={r1['err_C7_3']:.2e}, tol_maxY2={r1['tol_d4_max_Y2_on_C']:.2f}")
    print(f"  Check 2 (70d Stability + constructive X>>0 + 200 Gibbs): k1_lb={r2['k1_constructive_X_lb']:.6f} vs {r2['k1_exact']:.6f}, min_slack={r2['min_gibbs_slack_200']:.2e}")
    print(f"  Check 3 (70d PR + raw 343x343 witness + t=2 685/684): pr_err={r3['max_pr_err_70d']:.2e}, T343={r3['e_T_343']:.2e}, Cov343={r3['e_Cov_343']:.2e}, H2={r3['e_H2_685']:.2e}, S2={r3['e_S2_684']:.2e}, marg={r3['marg_err']:.2e}")
    print(f"  Check 4 (1D Helly + oid196 + DFS Hall + Fourier heat): helly={r4['helly_load_a_star']:.8f}, hall2={r4['hall_C7_2']:.4f}, hall3={r4['hall_C7_3']:.4f}")


if __name__ == "__main__":
    main()
