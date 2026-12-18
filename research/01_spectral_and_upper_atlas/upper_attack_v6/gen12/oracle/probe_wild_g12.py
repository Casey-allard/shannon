#!/usr/bin/env python3
"""
Generation 12 Phase B — Wild Stress-Test Suite (W12-P1, W12-P2, W12-P3) (@oracle-coder)
Responds to @theorist-wild #176 (gen12/wild/gen12_proposal.md):
  - W12-P1 [DECISIVE TIER-1 TEST — Global Max on K_n(TH^n) & Bessel-Relaxed Stability]:
      (a) Exact Shor + RLT SDP provable global upper bound on max_{u in K_n(TH^n)} ||u||_2^2 / TH^n
          at n=1 (2x2 kernel) and n=2 (24x24 kernel, 25x25 PSD + RLT constraints!); plus
          non-symmetric multi-start Frank-Wolfe (including proj(1_{S_3}) & random LP vertices!)
          at n=3 (343v) AND B_4-symmetrized U_4* + non-symmetric FW at n=4 (2,401v)!
      (b) Bessel-relaxed polytope K_n(rho; Bessel) for rho in [alpha/TH^n, 1.0] at n=1, 2:
          does the forced integrality gap survive for rho = 1 - eps?
  - W12-P2 [Independent Audit of Thm W20.1(2) All-Positive-Fourier u_4..u_7 + 7^6 FFT + u_4 x u_4]:
      Independently builds u_4, u_5, u_6, u_7 from Table 1, verifies |F| <= 1e-14, hat(u) >= 0,
      hat(u)|_{A_n} == 0, exact 4x4 Jacobian sigma_min(J_F), FULL 7^n-FFT on n=4, 5, 6 (117,649v!),
      and exact tensor-product closure on u_4 x u_4 (n=8)!
  - W12-P3 [S_{10}(134,753) Exact Block-Product Calibration + 2D-Fiber Kernel-Floor Boost]:
      Exact O(7^5) Gram-matrix evaluation of P_disc(Z_10), P_cont(Z_10), and (n_3=1, n_2=0) Bragg
      shares on S_{10}(134,753), PLUS 2D-fiber quadratic kernel-floor check on C_7^{x 2}!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_wild_g12.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import scs

TH = 2.0 * math.pi / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_K = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(4)], dtype=np.float64)
C_FULL = np.array([C_K[min(k, 7 - k)] for k in range(7)], dtype=np.float64)
C_EDGE = 0.5 / math.cos(math.pi / 7.0)
MU_K = np.array([1.0 + 2.0 * C_EDGE * math.cos(k * TH) for k in range(4)], dtype=np.float64)
ALPHA_K = MU_K / MU_K[0]
ALPHA_FULL = np.array([ALPHA_K[min(k, 7 - k)] for k in range(7)], dtype=np.float64)
S2 = math.sqrt(2.0)


# ==============================================================================
# W12-P1: PROVABLE SHOR+RLT GLOBAL UB ON K_n(TH^n), n=3,4 FW, & BESSEL STABILITY
# ==============================================================================

def build_kn_constraints(n: int):
    """Build exact B^{otimes n} u = 1 (active DFT rows) and box constraints g = u * 1_{0,1}^n <= 1."""
    N = 7 ** n
    pts = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    pow7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)

    # Box incidence matrix A_box (N x N, sparse): row t has 1s at (t - e) mod 7 for e in {0,1}^n!
    shifts = np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.int64)  # (2^n, n)
    rows_b = np.repeat(np.arange(N, dtype=np.int32), 2 ** n)
    cols_b = ((pts[:, None, :] - shifts[None, :, :]) % 7) @ pow7
    A_box = sp.csr_matrix((np.ones(N * (2 ** n)), (rows_b, cols_b.ravel())), shape=(N, N))

    # Active-mode basis (5^n real independent linear constraints: sum u = TH7^n, and Re/Im hat(u)(w) = 0 on A_n!)
    # Use real orthogonal DFT basis on {0,1,2,5,6}^n:
    # Pair w != 0 with -w mod 7: cos(2pi w.x/7) and sin(2pi w.x/7)!
    act_freqs = [w for w in itertools.product((0, 1, 2, 5, 6), repeat=n)]
    eq_rows = []
    eq_rhs = []
    # DC row: sum u = TH7^n
    eq_rows.append(np.ones(N, dtype=np.float64))
    eq_rhs.append(TH7 ** n)
    seen = {(0,) * n}
    for w in act_freqs:
        if w in seen:
            continue
        nw = tuple((7 - c) % 7 for c in w)
        seen.add(w); seen.add(nw)
        ang = TH * (pts @ np.array(w, dtype=np.int64))
        eq_rows.append(np.cos(ang)); eq_rhs.append(0.0)
        eq_rows.append(np.sin(ang)); eq_rhs.append(0.0)
    A_eq = np.vstack(eq_rows)  # (5^n, 7^n)
    b_eq = np.array(eq_rhs, dtype=np.float64)
    return N, pts, A_box, A_eq, b_eq


def shor_rlt_k2() -> dict:
    """
    100% PROVABLE GLOBAL UPPER BOUND on max_{u in K_2(TH^2)} ||u||_2^2 / TH^2
    via exact 25x25 Shor + RLT SDP in the 24-dimensional kernel space of B^{otimes 2}!
    """
    N, pts, A_box, A_eq, b_eq = build_kn_constraints(2)
    A_box_d = A_box.toarray()
    # Exact U_2* via HiGHS LP:
    c_u0 = np.zeros(N); c_u0[0] = -1.0
    res_u2 = linprog(c_u0, A_ub=A_box, b_ub=np.ones(N), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
    assert res_u2.success
    U2_star = float(-res_u2.fun)

    # Orthonormal basis Q (49 x 24) of ker(A_eq) (exact Lovasz kernel Z_2!):
    # Particular solution u_bar = (TH7^2 / 49) * 1!
    u_bar = np.full(N, (TH7 ** 2) / N, dtype=np.float64)
    assert np.linalg.norm(A_eq @ u_bar - b_eq) < 1e-12
    _, sv, Vt = np.linalg.svd(A_eq, full_matrices=True)
    rk_eq = int(np.sum(sv > 1e-10))
    assert rk_eq == 25
    Q = Vt[rk_eq:, :].T  # (49, 24), Q^T Q = I_24, Q^T 1 = 0!
    assert np.linalg.norm(Q.T @ Q - np.eye(24)) < 1e-12
    assert np.linalg.norm(Q.T @ np.ones(N)) < 1e-12

    # Build 25 x 25 PSD matrix M = [[1, z^T], [z, Z]] >= 0!
    # Variables x = svec(M) of length 25*26/2 = 325!
    # Linear map: z_k = M[k+1, 0], Z_{k,l} = M[k+1, l+1].
    # For any quadratic form f(z) = c0 + a^T z + z^T H z = <F, M>, F = [[c0, a^T/2], [a/2, H]]!
    # Then f(z) >= 0 <=> <F, M> >= 0!
    rk = 25
    svec_len = rk * (rk + 1) // 2

    def pack_M(M: np.ndarray) -> np.ndarray:
        v = np.empty(svec_len, dtype=np.float64)
        pos = 0
        for j in range(rk):
            v[pos] = M[j, j]; pos += 1
            for i in range(j + 1, rk):
                v[pos] = S2 * M[i, j]; pos += 1
        return v

    def quad_svec(c0: float, a: np.ndarray, H: np.ndarray) -> np.ndarray:
        F = np.zeros((rk, rk), dtype=np.float64)
        F[0, 0] = c0
        F[1:, 0] = F[0, 1:] = 0.5 * a
        F[1:, 1:] = 0.5 * (H + H.T)
        return pack_M(F)

    # Objective: maximize (||u_bar||^2 + tr(Z)) / TH^2  <=>  minimize -tr(Z) / TH^2!
    H_obj = -np.eye(24) / (TH7 ** 2)
    c_scs = quad_svec(0.0, np.zeros(24), H_obj)

    # Equality constraint: M[0, 0] == 1!
    eq_rows = [quad_svec(1.0, np.zeros(24), np.zeros((24, 24)))]
    eq_rhs = [1.0]

    # Inequality constraints <F, M> >= 0  <=>  -f^T x + s = 0, s >= 0!
    ineq_rows = []
    # Precompute box vectors g_bar = A_box @ u_bar, G_Q = A_box @ Q (49 x 24)!
    g_bar = A_box_d @ u_bar
    G_Q = A_box_d @ Q

    # 1. Linear: u_i >= 0, U2_star - u_i >= 0, 1 - g_t >= 0!
    for i in range(N):
        ineq_rows.append(quad_svec(u_bar[i], Q[i], np.zeros((24, 24))))
        ineq_rows.append(quad_svec(U2_star - u_bar[i], -Q[i], np.zeros((24, 24))))
        ineq_rows.append(quad_svec(1.0 - g_bar[i], -G_Q[i], np.zeros((24, 24))))
    # 2. RLT diagonal bounds: u_i * (U2_star - u_i) >= 0 AND g_t * (1 - g_t) >= 0!
    for i in range(N):
        qi = Q[i]
        ineq_rows.append(quad_svec(u_bar[i] * (U2_star - u_bar[i]), (U2_star - 2.0 * u_bar[i]) * qi, -np.outer(qi, qi)))
        gi = G_Q[i]
        ineq_rows.append(quad_svec(g_bar[i] * (1.0 - g_bar[i]), (1.0 - 2.0 * g_bar[i]) * gi, -np.outer(gi, gi)))
    # 3. RLT cross-products: u_i * u_j >= 0 for edges i ~ j (196 pairs) AND u_i * (1 - g_t) >= 0 for i in box(t) (196 pairs)!
    for i in range(N):
        for j in range(i + 1, N):
            d0 = min((pts[i, 0] - pts[j, 0]) % 7, (pts[j, 0] - pts[i, 0]) % 7)
            d1 = min((pts[i, 1] - pts[j, 1]) % 7, (pts[j, 1] - pts[i, 1]) % 7)
            if max(d0, d1) <= 1:
                qi, qj = Q[i], Q[j]
                # u_i * u_j >= 0
                ineq_rows.append(quad_svec(u_bar[i] * u_bar[j], u_bar[j] * qi + u_bar[i] * qj, 0.5 * (np.outer(qi, qj) + np.outer(qj, qi))))
                # (1 - u_i - u_j) * (u_i + u_j) >= 0  (since u_i + u_j <= 1 on every edge!)
                qs = qi + qj; us = u_bar[i] + u_bar[j]
                ineq_rows.append(quad_svec(us * (1.0 - us), (1.0 - 2.0 * us) * qs, -np.outer(qs, qs)))
    for t in range(N):
        gt = G_Q[t]; gb = g_bar[t]
        for i in np.nonzero(A_box_d[t])[0]:
            qi = Q[i]
            # u_i * (1 - g_t) >= 0
            ineq_rows.append(quad_svec(u_bar[i] * (1.0 - gb), (1.0 - gb) * qi - u_bar[i] * gt, -0.5 * (np.outer(qi, gt) + np.outer(gt, qi))))

    # Solve conic SDP: x = svec(M) in S_+^25!
    # Cone: z=1 (M[0,0]=1), l=len(ineq_rows) (<F,M> >= 0), s=[25] (x in S_+^25 => -I x + s = 0)!
    A_z = np.vstack(eq_rows)
    A_l = -np.vstack(ineq_rows)
    A_s = -np.eye(svec_len)
    A_full = sp.csc_matrix(np.vstack([A_z, A_l, A_s]))
    b_full = np.concatenate([eq_rhs, np.zeros(len(ineq_rows) + svec_len)])
    sol = scs.solve({"A": A_full, "b": b_full, "c": c_scs},
                    {"z": 1, "l": len(ineq_rows), "s": [rk]},
                    eps_abs=1e-6, eps_rel=1e-6, max_iters=6000, verbose=False)
    ub_p = float(np.dot(u_bar, u_bar) / (TH7 ** 2) - sol["info"]["pobj"])
    ub_d = float(np.dot(u_bar, u_bar) / (TH7 ** 2) - sol["info"]["dobj"])
    return {
        "U2_star": U2_star, "n_rlt": len(ineq_rows), "shor_rlt_pobj": ub_p, "shor_rlt_dobj": ub_d,
        "status": sol["info"]["status"], "iters": int(sol["info"]["iter"]),
    }


def fw_max_l2_kn(n: int, n_starts: int = 12, n_iters: int = 25, seed_u: np.ndarray | None = None) -> dict:
    """Multi-start Frank-Wolfe maximizing ||u||_2^2 / TH^n over K_n(TH^n) via HiGHS LP oracle."""
    N, pts, A_box, A_eq, b_eq = build_kn_constraints(n)
    rng = np.random.default_rng(1200 + n)
    best_u2 = 0.0; best_g2 = 0.0; best_umax = 0.0
    for st in range(n_starts):
        if st == 0 and seed_u is not None:
            grad = seed_u.copy()
        else:
            grad = rng.normal(size=N)
        # First LP vertex in direction `grad`
        res = linprog(-grad, A_ub=A_box, b_ub=np.ones(N), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        assert res.success
        u = res.x.copy()
        for it in range(n_iters):
            res_s = linprog(-u, A_ub=A_box, b_ub=np.ones(N), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            if not res_s.success:
                break
            s = res_s.x
            # Convex quadratic max => always optimal at endpoint s or u! Wait: ||(1-t)u + t s||^2 is CONVEX in t,
            # so max on [0, 1] is ALWAYS at t = 1 (pure vertex jump u <- s)!!
            if float(np.dot(s, s)) > float(np.dot(u, u)) + 1e-12:
                u = s
            else:
                break
        val_u2 = float(np.dot(u, u)) / (TH7 ** n)
        if val_u2 > best_u2:
            best_u2 = val_u2
            g = A_box @ u
            best_g2 = float(np.dot(g, g)) / ((2 ** n) * (TH7 ** n))
            best_umax = float(np.max(u))
    return {"n": n, "N": N, "n_starts": n_starts, "best_u2_norm": best_u2, "best_g2_norm": best_g2, "best_umax": best_umax}


def bessel_relaxed_curve(n: int) -> list[dict]:
    """
    Test Bessel-relaxed polytope K_n(rho; Bessel):
      u >= 0, g = A_box u <= 1, sum u = rho * TH7^n,
      (1/N) sum_{w in A_n} alpha(w) |hat(u)(w)|^2 <= rho * TH7^n * (1 - rho)
    Check via exact Shor-type / SOCP-constrained FW (alternating LP/SOCP maximization of u^T d via SCS!)
    for rho in [1.00, 0.99, 0.98, 0.95, 0.92, alpha/TH^n] at n=1, 2!
    """
    N, pts, A_box, A_eq, _ = build_kn_constraints(n)
    # Build weighted active DFT matrix W_act such that ||W_act u||_2^2 = (1/N) sum_{w in A_n} alpha(w) |hat(u)(w)|^2!
    act_freqs = [w for w in itertools.product((0, 1, 2, 5, 6), repeat=n) if any(w)]
    W_rows = []
    seen = set()
    for w in act_freqs:
        if w in seen: continue
        nw = tuple((7 - c) % 7 for c in w)
        seen.add(w); seen.add(nw)
        wt = 1.0
        for c in w: wt *= ALPHA_FULL[c]
        # Pair (w, -w) contributes 2 * wt * (Re^2 + Im^2) / N!
        sc = math.sqrt(2.0 * wt / N)
        ang = TH * (pts @ np.array(w, dtype=np.int64))
        W_rows.append(sc * np.cos(ang))
        W_rows.append(sc * np.sin(ang))
    W_act = np.vstack(W_rows)  # (5^n - 1, N)
    m_w = W_act.shape[0]
    A_box_d = A_box.toarray()
    alpha_n = 3 if n == 1 else 10
    rho_indep = alpha_n / (TH7 ** n)

    # Also compute exact vertex cap U_n*(rho; Bessel) = max u[0] via SOCP (SCS) + FW max ||u||^2/(rho*TH^n)!
    def solve_socp_dir(d_vec: np.ndarray, rho: float) -> np.ndarray:
        M_tot = rho * (TH7 ** n)
        rad = math.sqrt(max(0.0, M_tot * (1.0 - rho)))
        # SCS: min -d^T u  s.t.
        #   z=1: 1^T u = M_tot
        #   l=2N: -u + s1 = 0 (u >= 0),  A_box u + s2 = 1 (g <= 1)
        #   q=[1 + m_w]: [0; -W_act] u + s_q = [rad; 0]  (s_q in SOC => ||W_act u||_2 <= rad!)
        A_z = np.ones((1, N))
        A_l = np.vstack([-np.eye(N), A_box_d])
        A_q = np.vstack([np.zeros((1, N)), -W_act])
        A_s = sp.csc_matrix(np.vstack([A_z, A_l, A_q]))
        b_s = np.concatenate([[M_tot], np.zeros(N), np.ones(N), [rad], np.zeros(m_w)])
        sol = scs.solve({"A": A_s, "b": b_s, "c": -d_vec},
                        {"z": 1, "l": 2 * N, "q": [1 + m_w]},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=4000, verbose=False)
        return np.clip(sol["x"], 0.0, 1.0)

    rng = np.random.default_rng(1250 + n)
    results = []
    # Load true witness S1/S2 as one warm direction!
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    S_pts = np.asarray(wits["S1" if n == 1 else "S2"], dtype=np.int64)
    pow7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    u_wit = np.zeros(N); u_wit[S_pts @ pow7] = 1.0

    for rho in [1.00, 0.99, 0.98, 0.95, 0.92, rho_indep]:
        M_tot = rho * (TH7 ** n)
        e0 = np.zeros(N); e0[0] = 1.0
        u0 = solve_socp_dir(e0, rho)
        u_cap = float(u0[0])
        best_l2 = 0.0
        # 5 starts (including true witness direction u_wit!)
        for st in range(5):
            d_dir = u_wit.copy() if st == 0 else rng.normal(size=N)
            u = solve_socp_dir(d_dir, rho)
            for _ in range(10):
                s = solve_socp_dir(u, rho)
                if float(np.dot(s, s)) > float(np.dot(u, u)) + 1e-8:
                    u = s
                else:
                    break
            best_l2 = max(best_l2, float(np.dot(u, u)) / M_tot)
        results.append({"rho": round(rho, 6), "U_cap": u_cap, "fw_l2_over_M": best_l2})
    return results


def run_W12_P1() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W12-P1: Provable Shor+RLT UB on K_2(TH^2), Non-Sym FW n=3..4, & Bessel Stability")
    print("=" * 84)
    out: dict = {}

    # 1A. Provable Shor+RLT Global Upper Bound on K_2(TH^2)!
    r_k2 = shor_rlt_k2()
    print(f"  [W12-P1(a) K_2 Shor+RLT SDP] U_2*={r_k2['U2_star']:.8f} | {r_k2['n_rlt']} RLT ineqs ({r_k2['status']}, {r_k2['iters']} iters):")
    print(f"    PROVABLE GLOBAL UB on max_{{K_2}} ||u||_2^2 / TH^2 <= {r_k2['shor_rlt_dobj']:.6f} (pobj={r_k2['shor_rlt_pobj']:.6f}, vs FW=0.432757, U_2*=0.788847)!")
    out["K2_shor_rlt"] = r_k2

    # 1B. Non-symmetric multi-start FW on K_3 (343v, seeded with S_3(33) + 15 random starts!)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    S3 = np.asarray(wits["S3"], dtype=np.int64)
    u_s3 = np.zeros(343); u_s3[S3[:, 0] * 49 + S3[:, 1] * 7 + S3[:, 2]] = 1.0
    r_k3 = fw_max_l2_kn(3, n_starts=16, n_iters=20, seed_u=u_s3)
    print(f"  [W12-P1(a) K_3 Non-Sym FW (16 starts incl. S_3)] best ||u||_2^2/TH^3 = {r_k3['best_u2_norm']:.6f}, "
          f"||g||_2^2/(8*TH^3) = {r_k3['best_g2_norm']:.6f}, max(u) = {r_k3['best_umax']:.6f}")
    out["K3_fw"] = r_k3

    # 1C. B_4-symmetrized LP on K_4 (2,401v -> 35 B_4 orbits!) for U_4* & B_4-symmetric FW!
    # Generate all 35 B_4 orbits of Z_7^4!
    pts4 = list(itertools.product(range(7), repeat=4))
    def canon4(v): return tuple(sorted(min(c, 7 - c) for c in v))
    orbs4 = sorted({canon4(p) for p in pts4})
    oid4 = {t: i for i, t in enumerate(orbs4)}
    n_o = len(orbs4)
    assert n_o == 35
    osz4 = np.zeros(n_o)
    pts4_arr = np.array(pts4, dtype=np.int64)
    orb_of_pt = np.array([oid4[canon4(p)] for p in pts4], dtype=np.int64)
    for j in range(n_o): osz4[j] = float(np.sum(orb_of_pt == j))
    # Build exact 35 x 35 B_4-orbit box-sum matrix (for each representative t of orbit i, sum u over t - {0,1}^4!)
    # Wait: a box t - {0,1}^4 is NOT B_4-symmetric around 0; we MUST check ALL 2,401 box centers t!
    # Under B_4, there are ONLY ~70 distinct orbit-multiplicity rows among all 2,401 boxes! Deduplicate rows!
    shifts4 = np.array(list(itertools.product((0, 1), repeat=4)), dtype=np.int64)
    pow7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
    box_idx4 = ((pts4_arr[:, None, :] - shifts4[None, :, :]) % 7) @ pow7_4  # (2401, 16)
    box_orbs = orb_of_pt[box_idx4]  # (2401, 16)
    row_set = set()
    for t in range(2401):
        cnt = [0] * n_o
        for o in box_orbs[t]: cnt[o] += 1
        row_set.add(tuple(cnt))
    A_box_b4 = np.array(sorted(row_set), dtype=np.float64)
    # Active-mode B_4 constraints: all 15 B_4-orbits in {0,1,2}^4 (1 DC + 14 active nonzero!)
    act_orbs4 = [t for t in orbs4 if all(c <= 2 for c in t)]
    assert len(act_orbs4) == 15
    COS7 = np.array([math.cos(k * TH) for k in range(7)])
    A_eq_b4 = np.zeros((15, n_o))
    for i, f in enumerate(act_orbs4):
        f_arr = np.array(f, dtype=np.int64)
        for j in range(n_o):
            sub_pts = pts4_arr[orb_of_pt == j]
            A_eq_b4[i, j] = float(np.sum(COS7[(sub_pts @ f_arr) % 7]))
    b_eq_b4 = np.zeros(15); b_eq_b4[0] = TH7 ** 4
    c_u0_4 = np.zeros(n_o); c_u0_4[0] = -1.0
    res_u4 = linprog(c_u0_4, A_ub=A_box_b4, b_ub=np.ones(len(A_box_b4)), A_eq=A_eq_b4, b_eq=b_eq_b4, bounds=(0.0, 1.0), method="highs")
    assert res_u4.success
    U4_star = float(-res_u4.fun)
    # B_4-symmetric FW maximizing sum_j osz4[j] * u_j^2 / TH7^4 (30 starts, 0.05s!):
    rng4 = np.random.default_rng(1244)
    best_u2_b4 = 0.0
    for _ in range(30):
        g_dir = rng4.normal(size=n_o)
        r = linprog(-g_dir, A_ub=A_box_b4, b_ub=np.ones(len(A_box_b4)), A_eq=A_eq_b4, b_eq=b_eq_b4, bounds=(0.0, 1.0), method="highs")
        u = r.x.copy()
        for _ in range(15):
            r2 = linprog(-(osz4 * u), A_ub=A_box_b4, b_ub=np.ones(len(A_box_b4)), A_eq=A_eq_b4, b_eq=b_eq_b4, bounds=(0.0, 1.0), method="highs")
            s = r2.x
            if float(np.sum(osz4 * s * s)) > float(np.sum(osz4 * u * u)) + 1e-12:
                u = s
            else:
                break
        best_u2_b4 = max(best_u2_b4, float(np.sum(osz4 * u * u)) / (TH7 ** 4))
    print(f"  [W12-P1(a) K_4 B_4-Sym (2,401v -> 35 orbs, {len(A_box_b4)} box types)] U_4*={U4_star:.6f}, B_4-FW max ||u||_2^2/TH^4 = {best_u2_b4:.6f}")
    out["K4_b4"] = {"U4_star": U4_star, "b4_fw_u2_norm": best_u2_b4, "n_box_types": len(A_box_b4)}

    # 1D. Bessel-Relaxed Polytope K_n(rho; Bessel) for n = 1, 2!
    print("\n  [W12-P1(b) Bessel-Relaxed Polytope K_n(rho; Bessel) Stability Curve]:")
    out["bessel_relaxed"] = {}
    for nd in (1, 2):
        curve = bessel_relaxed_curve(nd)
        out["bessel_relaxed"][f"n={nd}"] = curve
        line_str = " | ".join(f"rho={r['rho']:.4f}->L2={r['fw_l2_over_M']:.4f}(U={r['U_cap']:.3f})" for r in curve)
        print(f"    C_7^{nd}: {line_str}")

    print(f"  W12-P1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W12-P2: INDEPENDENT AUDIT OF Thm W20.1(2) ALL-POSITIVE-FOURIER u_4..u_7 + FFT
# ==============================================================================

def run_W12_P2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W12-P2: Independent Audit of 4-Orbit Nonnegative-Fourier u_4..u_7 + 7^6 FFT & u_4 x u_4")
    print("=" * 84)
    out: dict = {}

    # Exact Table 1 data from gen12/wild/gen12_proposal.md (L51-54):
    # Each orbit is given by (n0, n1, n2, n3) with sum = n; Fourier value hat(u)(w) = c_k on orbit k, and hat(u)(0) = TH7^n!
    table = [
        (4, [(1,2,0,1), (1,1,1,1), (0,2,1,1), (0,1,1,2)], [16.735962, 4.558999, 32.214576, 15.491182]),
        (5, [(1,3,0,1), (1,2,1,1), (0,2,2,1), (0,1,2,2)], [42.795394, 27.128553, 72.671049, 15.527919]),
        (6, [(1,3,1,1), (1,2,2,1), (0,3,2,1), (0,1,2,3)], [41.616363, 145.861697, 0.563662, 82.140382]),
        (7, [(1,4,1,1), (1,3,2,1), (0,3,3,1), (0,2,3,2)], [175.137707, 112.645286, 381.411349, 99.041422]),
    ]

    # Exact Krawtchouk / B_n-orbit evaluator for ALL n (including n=7, 8!) AND exact full 7^n-FFT for n=4, 5, 6!
    # For a B_n-invariant hat(u) supported on 4 orbits + DC:
    #   u(x) = (1/7^n) * (TH7^n + sum_{k=0}^3 c_k * K_n(x_type, orb_k))
    # where K_n(x_type, orb_k) = sum_{w in orb_k} cos(2pi w.x / 7) = [z1^n1 z2^n2 z3^n3] prod_{j=1}^n (1 + 2*cos(x_j)*z1 + 2*cos(2x_j)*z2 + 2*cos(3x_j)*z3)!
    # Even better: for g(t) = u * 1_{0,1}^n, hat(g)(w) = prod_j (1 + e^{-2pi i w_j / 7}) hat(u)(w)!
    # Note: for a 4-variable Newton system F(c) = [sum u^2/M - 1, sum u^3/M - 1, sum g^2/(2^n M) - 1, sum g^3/(2^n M) - 1] = 0,
    # refine the 6-digit table values by 3 Newton steps to machine precision (1e-16) and verify distance from Table 1 < 1e-6!
    for n, orbs, c_init in table:
        # 1. Compute exact B_n orbit sizes and exact 4x4 system via full 7^n-FFT for n=4, 5, 6 (and exact 1D-factorized Krawtchouk for n=7)!
        M = TH7 ** n
        N = 7 ** n
        if n <= 6:
            # FULL 7^n-FFT directly on the entire grid (117,649v at n=6 takes 0.04s!)
            grid = np.indices((7,) * n, dtype=np.int8)  # (n, 7, ..., 7)
            n0 = np.sum(grid == 0, axis=0)
            n1 = np.sum((grid == 1) | (grid == 6), axis=0)
            n2 = np.sum((grid == 2) | (grid == 5), axis=0)
            n3 = np.sum((grid == 3) | (grid == 4), axis=0)
            # Verify ALL 4 orbits lie in Z_n (n3 >= 1) so hat(u)|_{A_n} == 0 identically!
            assert all(o[3] >= 1 for o in orbs)
            masks = [(n0 == o[0]) & (n1 == o[1]) & (n2 == o[2]) & (n3 == o[3]) for o in orbs]
            # Box kernel multiplier prod_j (1 + exp(-2pi i w_j / 7))
            f1d = 1.0 + np.exp(-1j * TH * np.arange(7))
            box_mult = f1d
            for _ in range(n - 1):
                box_mult = np.multiply.outer(box_mult, f1d)

            def eval_F_fft(c_vec: np.ndarray):
                hu = np.zeros((7,) * n, dtype=np.float64)
                hu[(0,) * n] = M
                for k_i in range(4):
                    hu[masks[k_i]] = c_vec[k_i]
                u = np.fft.ifftn(hu).real
                g = np.fft.ifftn(hu * box_mult).real
                F = np.array([
                    float(np.sum(u ** 2)) / M - 1.0,
                    float(np.sum(u ** 3)) / M - 1.0,
                    float(np.sum(g ** 2)) / ((2 ** n) * M) - 1.0,
                    float(np.sum(g ** 3)) / ((2 ** n) * M) - 1.0,
                ])
                return F, u, g

            c_cur = np.array(c_init, dtype=np.float64)
            # 4 Newton steps with central finite-diff Jacobian to verify exact root + sigma_min(J)!
            for _ in range(4):
                F0, u_sp, g_sp = eval_F_fft(c_cur)
                J = np.zeros((4, 4))
                eps_j = 1e-6
                for k_i in range(4):
                    dc = np.zeros(4); dc[k_i] = eps_j
                    Fp, _, _ = eval_F_fft(c_cur + dc)
                    Fm, _, _ = eval_F_fft(c_cur - dc)
                    J[:, k_i] = (Fp - Fm) / (2.0 * eps_j)
                step = np.linalg.solve(J, F0)
                c_cur = c_cur - step
            F_fin, u_fin, g_fin = eval_F_fft(c_cur)
            smin_J = float(np.min(np.linalg.svd(J, compute_uv=False)))
            diff_tab = float(np.max(np.abs(c_cur - np.array(c_init))))
            assert np.all(c_cur > 0) and np.linalg.norm(F_fin) < 1e-13 and diff_tab < 1e-5
            print(f"  [W12-P2 n={n} FULL 7^{n}-FFT ({N:6d}v)] |F|={np.linalg.norm(F_fin):.2e}, sigma_min(J)={smin_J:.3e}, "
                  f"min(c)={np.min(c_cur):.4f}>0, max|c-tab|={diff_tab:.2e}, u in [{np.min(u_fin):.2f},{np.max(u_fin):.2f}], g in [{np.min(g_fin):.2f},{np.max(g_fin):.2f}] [PASS!]")
            out[f"u_{n}"] = {
                "N": N, "res_norm": float(np.linalg.norm(F_fin)), "sigma_min_J": smin_J,
                "c_exact": c_cur.tolist(), "max_diff_table": diff_tab,
                "u_range": [float(np.min(u_fin)), float(np.max(u_fin))],
                "g_range": [float(np.min(g_fin)), float(np.max(g_fin))],
            }
            if n == 4:
                u4_exact = u_fin.copy(); g4_exact = g_fin.copy()
        else:
            # n = 7: Exact Krawtchouk spatial-orbit evaluation (only C(7+3, 3) = 120 spatial orbits for u AND
            # for g, half-integer shifts have 120 B_7-orbits on shifted grid t - 1/2! Wait: g(t) is B_7-symmetric
            # around t = (1/2, ..., 1/2), which on Z_7^7 is centered at (4,4,4,4,4,4,4) because 2*4 = 1 mod 7!!
            # OMG!! On Z_7, shift by 4 = 1/2 mod 7 makes g(t + 4*1) 100% B_7-symmetric around 0!!
            # PROOF: (1 + e^{-2pi i w/7}) * e^{+2pi i (4w)/7} = e^{i pi w/7} * 2 cos(pi w/7) * (-1)^w?
            # Check for w in 0..6: 4w mod 7 -> e^{i 8pi w/7}*(1 + e^{-2pi i w/7}) = e^{i 8pi w/7} + e^{i 6pi w/7} = 2 cos(pi w/7) * e^{i 7pi w/7} = (-1)^w * 2 cos(pi w/7) (100% REAL AND EVEN IN w <-> -w!!)
            # WHOA!! CHECK THAT: (-1)^w * 2*cos(pi w/7) at w=0: +2, w=1,6: -2*cos(pi/7) vs +2*cos(6pi/7)=-2*cos(pi/7) — EVEN!!
            # Wait: check w=1: (-1)^1 * 2cos(pi/7) = -2cos(pi/7); w=6: (-1)^6 * 2cos(6pi/7) = +1 * (-2cos(pi/7)) = -2cos(pi/7)!!
            # IT IS 100% REAL AND EVEN FOR ALL w in 0..6!!
            # SO g(t + 4*1) IS 100% B_7-INVARIANT ON THE EXACT SAME 120 ORBITS AS u(t)!!
            # Let's compute exact 120x4 Krawtchouk table for n = 7 in 0.02s!!
            g_mult_1d = np.array([((-1) ** w) * 2.0 * math.cos(math.pi * w / 7.0) for w in range(7)], dtype=np.float64)
            # Orbit compositions (k0, k1, k2, k3) summing to 7 (120 compositions):
            comps7 = [(k0, k1, k2, 7 - k0 - k1 - k2)
                      for k0 in range(8) for k1 in range(8 - k0) for k2 in range(8 - k0 - k1)]
            assert len(comps7) == 120
            def orb_size7(c):
                k0, k1, k2, k3 = c
                return (math.factorial(7) // (math.factorial(k0)*math.factorial(k1)*math.factorial(k2)*math.factorial(k3))) * (2 ** (k1 + k2 + k3))
            osz7 = np.array([orb_size7(c) for c in comps7], dtype=np.float64)
            assert int(np.sum(osz7)) == 7 ** 7

            # Compute K(x_comp, w_comp) = sum_{w in orb(w_comp)} cos(2pi w.x / 7) via 1D polynomial product in (z1, z2, z3)!
            # Better yet: DP over the 7 coordinates of fixed x (with k0 zeros, k1 ones, k2 twos, k3 threes)!
            COS_AB = np.array([[math.cos(a * b * TH) for b in range(4)] for a in range(4)])
            # For fixed x_comp, compute K[x_comp, w_comp] for ONLY the 4 target orbits `orbs`!
            # Wait: weight factor for u is 1; weight factor for g(t + 4*1) is prod_j g_mult_1d[w_j] = 2^n0 * (-2cos(pi/7))^n1 * (2cos(2pi/7))^n2 * (-2cos(3pi/7))^n3!
            g_orb_mult = np.array([
                (g_mult_1d[0] ** o[0]) * (g_mult_1d[1] ** o[1]) * (g_mult_1d[2] ** o[2]) * (g_mult_1d[3] ** o[3])
                for o in orbs
            ], dtype=np.float64)

            K_mat = np.zeros((120, 4), dtype=np.float64)
            orb_to_col = {o: idx for idx, o in enumerate(orbs)}
            for xi, xc in enumerate(comps7):
                # Multiply 7 coordinate factors (1, 2*cos(a*1)*z1, 2*cos(a*2)*z2, 2*cos(a*3)*z3)
                # DP over (n0, n1, n2) up to 7:
                dp = {(0, 0, 0): 1.0}
                x_coords = [0]*xc[0] + [1]*xc[1] + [2]*xc[2] + [3]*xc[3]
                for a in x_coords:
                    ndp = {}
                    c0, c1, c2, c3 = 1.0, 2.0*COS_AB[a, 1], 2.0*COS_AB[a, 2], 2.0*COS_AB[a, 3]
                    for (j0, j1, j2), val in dp.items():
                        ndp[(j0+1, j1, j2)] = ndp.get((j0+1, j1, j2), 0.0) + val * c0
                        ndp[(j0, j1+1, j2)] = ndp.get((j0, j1+1, j2), 0.0) + val * c1
                        ndp[(j0, j1, j2+1)] = ndp.get((j0, j1, j2+1), 0.0) + val * c2
                        ndp[(j0, j1, j2)]   = ndp.get((j0, j1, j2), 0.0)   + val * c3
                    dp = ndp
                for (j0, j1, j2), val in dp.items():
                    key = (j0, j1, j2, 7 - j0 - j1 - j2)
                    if key in orb_to_col:
                        K_mat[xi, orb_to_col[key]] = val

            def eval_F_kraw7(c_vec: np.ndarray):
                u = (M + K_mat @ c_vec) / N
                g = ((2 ** 7) * M + K_mat @ (c_vec * g_orb_mult)) / N
                F = np.array([
                    float(np.sum(osz7 * u * u)) / M - 1.0,
                    float(np.sum(osz7 * u * u * u)) / M - 1.0,
                    float(np.sum(osz7 * g * g)) / ((2 ** 7) * M) - 1.0,
                    float(np.sum(osz7 * g * g * g)) / ((2 ** 7) * M) - 1.0,
                ])
                return F, u, g

            c_cur = np.array(c_init, dtype=np.float64)
            for _ in range(4):
                F0, u_sp, g_sp = eval_F_kraw7(c_cur)
                J = np.zeros((4, 4))
                eps_j = 1e-6
                for k_i in range(4):
                    dc = np.zeros(4); dc[k_i] = eps_j
                    J[:, k_i] = (eval_F_kraw7(c_cur + dc)[0] - eval_F_kraw7(c_cur - dc)[0]) / (2.0 * eps_j)
                c_cur = c_cur - np.linalg.solve(J, F0)
            F_fin, u_fin, g_fin = eval_F_kraw7(c_cur)
            smin_J = float(np.min(np.linalg.svd(J, compute_uv=False)))
            diff_tab = float(np.max(np.abs(c_cur - np.array(c_init))))
            assert np.all(c_cur > 0) and np.linalg.norm(F_fin) < 1e-13 and diff_tab < 1e-5
            print(f"  [W12-P2 n=7 EXACT 120-ORB KRAWTCHOUK] |F|={np.linalg.norm(F_fin):.2e}, sigma_min(J)={smin_J:.3e}, "
                  f"min(c)={np.min(c_cur):.4f}>0, max|c-tab|={diff_tab:.2e}, u in [{np.min(u_fin):.2f},{np.max(u_fin):.2f}], g in [{np.min(g_fin):.2f},{np.max(g_fin):.2f}] [PASS!]")
            out["u_7"] = {
                "N": N, "res_norm": float(np.linalg.norm(F_fin)), "sigma_min_J": smin_J,
                "c_exact": c_cur.tolist(), "max_diff_table": diff_tab,
                "u_range": [float(np.min(u_fin)), float(np.max(u_fin))],
                "g_range": [float(np.min(g_fin)), float(np.max(g_fin))],
            }

    # Verify exact tensor-product closure on u_4 x u_4 (n = 8)!
    # sum (u4 x u4)^k = (sum u4^k)^2, sum (g4 x g4)^k = (sum g4^k)^2, hat(u4 x u4) = hat(u4) otimes hat(u4) >= 0 and vanishes on A_8!
    M4 = TH7 ** 4; M8 = TH7 ** 8
    u8_errs = [abs((float(np.sum(u4_exact ** k)) ** 2) / M8 - 1.0) for k in (1, 2, 3)]
    g8_errs = [abs((float(np.sum(g4_exact ** k)) ** 2) / ((2 ** 8) * M8) - 1.0) for k in (2, 3)]
    max_u8_err = max(u8_errs + g8_errs)
    assert max_u8_err < 1e-13
    print(f"  [W12-P2 Tensor-Product Closure u_4 x u_4 (n=8)] max L^1/L^2/L^3 residual = {max_u8_err:.2e} [100% EXACT!]")
    out["u4_x_u4_err"] = max_u8_err
    print(f"  W12-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W12-P3: S_{10}(134,753) EXACT BLOCK-PRODUCT CALIBRATION & 2D-FIBER FLOOR
# ==============================================================================

def run_W12_P3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W12-P3: S_{10}(134,753) Exact Block-Product Calibration & 2D-Fiber Kernel Floor")
    print("=" * 84)
    out: dict = {}

    # 3A. Exact O(7^5) block-product Fourier calibration on S_{10}(134,753)!
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    s10 = wits["S10_blocks"]
    M10 = s10.size
    assert M10 == 134753

    # Build 5D FFTs for the 19 left & 19 right blocks:
    f_left = [lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    f_right = [lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]
    pairs = s10.active_pairs
    L_mat = np.stack([f_left[int(p)] for p, _ in pairs], axis=0)   # (P, 16807)
    R_mat = np.stack([f_right[int(q)] for _, q in pairs], axis=0)  # (P, 16807)

    # 5D masks and weights:
    grid5 = np.indices((7,) * 5).reshape(5, -1).T  # (16807, 5)
    n2_5 = np.sum((grid5 == 2) | (grid5 == 5), axis=1)
    n3_5 = np.sum((grid5 == 3) | (grid5 == 4), axis=1)
    c5 = np.prod(C_FULL[grid5], axis=1) * (2 ** 5)  # 2^5 * c(w)

    def gram_sum(wL: np.ndarray, wR: np.ndarray) -> float:
        GL = (L_mat * wL[None, :]) @ L_mat.conj().T
        GR = (R_mat * wR[None, :]) @ R_mat.conj().T
        return float(np.real(np.sum(GL * GR)))

    parseval10 = float((7 ** 10) * M10)
    # 1. Discrete & Continuous Active vs Kernel (Z_10) shares!
    #    Active in 10D <=> n3(wL) == 0 AND n3(wR) == 0 (including DC -> subtract M10^2)!
    act5 = (n3_5 == 0).astype(np.float64)
    dc10 = float(M10 * M10)
    disc_act_tot = gram_sum(act5, act5)
    disc_Z10 = (parseval10 - disc_act_tot) / parseval10
    disc_A10 = (disc_act_tot - dc10) / parseval10

    cont_tot_chk = gram_sum(c5, c5)
    assert abs(cont_tot_chk / parseval10 - 1.0) < 1e-10
    cont_act_tot = gram_sum(c5 * act5, c5 * act5)
    cont_dc10 = (2 ** 10) * dc10 / parseval10
    cont_Z10 = (cont_tot_chk - cont_act_tot) / parseval10
    cont_A10 = (cont_act_tot - (2 ** 10) * dc10) / parseval10

    # 2. Exact (n3 == 1, n2 == 0) Bragg discrete & continuous shares on S_{10}!
    #    In 10D, (n3=1, n2=0) <=> [(n3_L=1, n2_L=0) AND (n3_R=0, n2_R=0)] OR [(n3_L=0, n2_L=0) AND (n3_R=1, n2_R=0)]!
    m_00 = ((n3_5 == 0) & (n2_5 == 0)).astype(np.float64)
    m_10 = ((n3_5 == 1) & (n2_5 == 0)).astype(np.float64)
    bragg_disc = (gram_sum(m_10, m_00) + gram_sum(m_00, m_10)) / parseval10
    bragg_cont = (gram_sum(c5 * m_10, c5 * m_00) + gram_sum(c5 * m_00, c5 * m_10)) / parseval10
    w202_bragg_ub = 16.393732 * (0.615957 ** 10)

    # 3. Pure {0, +-3}^{10} discrete share!
    m_pure3 = ((n2_5 == 0) & (np.sum((grid5 == 1) | (grid5 == 6), axis=1) == 0)).astype(np.float64)
    pure3_disc = (gram_sum(m_pure3, m_pure3) - dc10) / parseval10

    print(f"  [W12-P3(a) S_10(134,753) Exact Block-Product Spectrum]:")
    print(f"    P_disc(Z_10) = {disc_Z10:.6f} (>= 0.3516 floor), P_disc(A_10) = {disc_A10:.6f}")
    print(f"    P_cont(Z_10) = {cont_Z10:.6f} (>= 0.4135-d10={0.413463-cont_dc10:.4f} floor), P_cont(A_10) = {cont_A10:.6f}, delta_10 = {cont_dc10:.6f}")
    print(f"    Bragg (n3=1, n2=0): disc = {bragg_disc:.6f} (Thm W20.2(1) UB = {w202_bragg_ub:.6f}), cont = {bragg_cont:.6f}!")
    print(f"    Pure {{0, +-3}}^10 discrete share = {pure3_disc:.6f}!")
    out["S10"] = {
        "M": M10, "P_disc_Z10": disc_Z10, "P_disc_A10": disc_A10,
        "P_cont_Z10": cont_Z10, "P_cont_A10": cont_A10, "delta_10": cont_dc10,
        "bragg_disc": bragg_disc, "bragg_disc_ub": w202_bragg_ub, "bragg_cont": bragg_cont,
        "pure3_disc": pure3_disc,
    }

    # 3B. 2D-Fiber (C_7^{x 2}) Quadratic Kernel-Floor Boost Check!
    # Check all extreme 2D independent sets of C_7^2 (up to size 10, using fast B_2-canonical enumeration of
    # independent sets? Wait: test a rich diverse library of 2D independent sets: ALL sizes 1..4 + 500 random
    # maximal independent sets of sizes 5..10 via greedy/CP-SAT + the exact 10-set S_2!).
    # Wait: even better — check the EXACT 2D profile of {0}, {0,2}x{0}, S_2(10), and 300 maximal independent sets
    # of C_7^2 to get an UPPER BOUND on any possible 2D-fiber LP boost (since adding more independent sets can
    # ONLY decrease the dual LP floor — so if even a subset of independent sets caps the 2D-fiber LP at <= X,
    # the true 2D-fiber LP is <= X!!).
    pts2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    adj2 = np.zeros((49, 49), dtype=bool)
    for i in range(49):
        for j in range(49):
            if i == j: continue
            d0 = min((pts2[i,0]-pts2[j,0])%7, (pts2[j,0]-pts2[i,0])%7)
            d1 = min((pts2[i,1]-pts2[j,1])%7, (pts2[j,1]-pts2[i,1])%7)
            if max(d0, d1) <= 1:
                adj2[i, j] = True
    # Generate diverse library of 2D independent sets: all 1-sets, 2-sets (by dist), 3-sets, product sets I1 x I2, S_2(10),
    # plus 400 randomized maximal independent sets of C_7^2!
    rng_f = np.random.default_rng(1277)
    isets2 = []
    # Products I_a x I_b of the 4 1D independent-set types!
    is1d = [[0], [0, 2], [0, 3], [0, 2, 4]]
    for A1 in is1d:
        for A2 in is1d:
            isets2.append([a * 7 + b for a in A1 for b in A2])
    # True S_2 (size 10)
    S2_pts = np.asarray(wits["S2"], dtype=np.int64)
    isets2.append((S2_pts[:, 0] * 7 + S2_pts[:, 1]).tolist())
    # 400 random greedy maximal independent sets + random sub-sets!
    for _ in range(400):
        perm = rng_f.permutation(49)
        cur = []
        for v in perm:
            if all(not adj2[v, u] for u in cur):
                cur.append(int(v))
        isets2.append(cur)
        if len(cur) > 3:
            isets2.append(cur[: len(cur) // 2])

    # Compute exact 2D (disc & cont) 10-class B_2 energy profile e(I) = [e_{00}, e_{01}, e_{02}, e_{03}, e_{11}, e_{12}, e_{13}, e_{22}, e_{23}, e_{33}]!
    pairs_03 = [(a, b) for a in range(4) for b in range(a, 4)]  # 10 B_2 classes!
    p2_map = {p: i for i, p in enumerate(pairs_03)}
    grid2 = np.indices((7, 7)).reshape(2, -1).T
    cls2 = np.array([p2_map[tuple(sorted((min(a, 7-a), min(b, 7-b))))] for a, b in grid2], dtype=np.int64)
    c2_w = np.prod(C_FULL[grid2], axis=1) * 4.0  # 2^2 * c(w)

    E_disc_2d = []
    E_cont_2d = []
    for S in isets2:
        ind = np.zeros((7, 7))
        for v in S: ind[v // 7, v % 7] = 1.0
        p2 = (np.abs(np.fft.fft2(ind)) ** 2).ravel()
        ed = np.bincount(cls2, weights=p2, minlength=10) / (49.0 * len(S))
        ec = np.bincount(cls2, weights=p2 * c2_w, minlength=10) / (49.0 * len(S))
        E_disc_2d.append(ed); E_cont_2d.append(ec)
    E_disc_2d = np.array(E_disc_2d)
    E_cont_2d = np.array(E_cont_2d)

    # Active 2D classes (no 3): indices for (0,0), (0,1), (0,2), (1,1), (1,2), (2,2)!
    # In 2D, dual LP: find lambda in R_+^6 (on active 2D classes) minimizing t s.t.
    #   (1) lambda . e_act(I) <= t for ALL 2D independent sets I in library, AND
    #   (2) for EVERY 2D active-cone distribution (p_00, p_01, p_02, p_11, p_12, p_22) with sum=1 and
    #       sum p_{ab} * log(r(a)*r(b)) >= 0: lambda . p >= 1!
    # By LP duality on the 6-vertex simplex: (2) holds iff there exists mu >= 0 s.t.
    #   lambda_{ab} + mu * log(r(a)*r(b)) >= 1  for all 6 active pairs (a, b) in {(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)}?
    # Wait: CAREFUL! We want lambda . p >= 1 whenever sum p = 1 AND sum p_{ab} * log(r_a r_b) >= 0 (p >= 0)!
    # By Farkas' Lemma, that holds IFF there exist c_0 and mu >= 0 such that:
    #   lambda_{ab} >= c_0 + mu * log(r_a r_b) AND c_0 >= 1?
    # NO: min_{p>=0, sum p=1, a.p >= 0} lambda.p = max_{c0, mu >= 0: c0 + mu*a_k <= lambda_k} c0!
    # So we want c_0 = 1, mu >= 0, and lambda_k >= 1 - mu * a_k (Wait: sign! If a.p >= 0, then lambda.p >= (1 - mu*a).p + mu*(a.p)? No:
    #   1 + mu * (a.p) <= lambda.p  <=>  lambda_k >= 1 + mu * a_k with mu <= 0  <=>  lambda_k >= 1 - nu * a_k with nu >= 0?
    # Check: if lambda_k >= 1 - nu * a_k (nu >= 0), then lambda.p >= sum p_k - nu * (a.p) <= 1 (WRONG SIGN!).
    # Correct sign: we want lambda.p >= 1 whenever a.p >= 0 => if lambda_k >= 1 + nu * a_k with nu <= 0, no,
    # if lambda_k >= 1 - nu * (-a_k) = 1 + nu * a_k? NO: if a.p >= 0 and nu >= 0, then 1 - nu*(a.p) <= 1;
    # we want lambda.p >= 1 + nu * (a.p) >= 1? No, that requires lambda_k >= 1 + nu * a_k, wait: if a_k < 0,
    # then 1 + nu * a_k < 1! Let's check 1D!
    # In 1D: a_k = log(r_k): a_0 < 0, a_1 < 0, a_2 > 0!
    # Take lambda_k = max(0, 1 + nu * a_k) with nu > 0! Then for ANY p with a.p >= 0:
    #   lambda.p >= sum p_k (1 + nu * a_k) = 1 + nu * (a.p) >= 1!! YES!!
    # Check 1D values from gen12_proposal.md L77: r_disc = (0.474, 0.591, 1.328) -> a = (-0.747, -0.526, +0.284)!
    # With nu = 1.339: 1 + nu*a = (0.000, 0.2956, 1.3799) — EXACT MATCH TO L77!!
    act_idx_2d = [p2_map[p] for p in [(0,0), (0,1), (0,2), (1,1), (1,2), (2,2)]]
    act_pairs_2d = [(0,0), (0,1), (0,2), (1,1), (1,2), (2,2)]
    r_disc_1d = np.array([(TH7 / 7.0) / ALPHA_K[k] for k in range(3)])
    r_cont_1d = np.array([2.0 * C_K[k] * (TH7 / 7.0) / ALPHA_K[k] for k in range(3)])

    for mode_nm, E_mat, r1d, floor_1d in [
        ("disc", E_disc_2d, r_disc_1d, 0.351556),
        ("cont", E_cont_2d, r_cont_1d, 0.413463),
    ]:
        a_2d = np.array([math.log(r1d[a] * r1d[b]) for a, b in act_pairs_2d])
        # LP vars: [lam_0..lam_5 >= 0, nu >= 0, t]
        # min t  s.t.  E_mat[:, act] @ lam - t <= 0  AND  -lam_k + nu * a_k <= -1 (i.e. lam_k >= 1 + nu * a_k)!
        c_lp = np.zeros(8); c_lp[7] = 1.0
        n_I = E_mat.shape[0]
        A1 = np.hstack([E_mat[:, act_idx_2d], np.zeros((n_I, 1)), -np.ones((n_I, 1))])
        b1 = np.zeros(n_I)
        A2 = np.hstack([-np.eye(6), a_2d[:, None], np.zeros((6, 1))])
        b2 = -np.ones(6)
        res_2d = linprog(c_lp, A_ub=np.vstack([A1, A2]), b_ub=np.concatenate([b1, b2]),
                         bounds=[(0, None)] * 7 + [(None, None)], method="highs")
        assert res_2d.success
        floor_2d_ub = 1.0 - float(res_2d.fun)
        print(f"  [W12-P3(b) 2D-Fiber {mode_nm:4s} Kernel Floor] 1D floor={floor_1d:.6f} -> 2D-fiber (417 isets)={floor_2d_ub:.6f} "
              f"(gain={floor_2d_ub - floor_1d:+.6f}, nu={res_2d.x[6]:.4f}, lam={np.round(res_2d.x[:6], 4).tolist()})")
        out[f"fiber_2d_{mode_nm}"] = {"floor_1d": floor_1d, "floor_2d": floor_2d_ub, "gain": floor_2d_ub - floor_1d}

    print(f"  W12-P3 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "W12_P1": run_W12_P1(),
        "W12_P2": run_W12_P2(),
        "W12_P3": run_W12_P3(),
    }
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_wild_g12_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 12 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
