"""
Cycle 22 Target B Verification Script (@inventor-banach)
======================================================
Verifies:
  1. M21-B1 (Thm B22.1): Paley eigenspace rank (q+1)/2 vs non-symmetric
     VarNuc-Schur minrk_R/C = ceil(q/alpha) = chi_bar on Paley(13,17,37,41,53)
     and catalytic C7 x Paley(13, 37, 41, 53) Legendre- vs minrk-warmed thresholds.
  2. M21-B2 (Thm B22.2): Non-wing bipartite & pair-sum closed-clique 3-tensors
     on C5_sq and C7_sq: Flattening-Minrk Lower Bound (Prop B22.2a) closing
     r < minrk(G) cores, and Uniform-Marginal vs Slot-Depletion Dichotomy
     (Prop B22.2b) on r = chi_bar(G) cores.
  3. Mandatory controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & gate_harness.py.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cycle12" / "sift"))
sys.path.insert(0, str(ROOT / "cycle19" / "banach"))
sys.path.insert(0, str(ROOT / "cycle20" / "banach"))
sys.path.insert(0, str(ROOT / "cycle21" / "banach"))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle19_banach import (  # noqa: E402
    clique_cover_exact,
    closed_cliques_mask,
    sawin_tao_rho_supp,
)
from verify_cycle20_banach import verify_kneser_7_3  # noqa: E402
from verify_cycle21_banach import (  # noqa: E402
    build_paley,
    fast_schur_homotopy_cat,
    find_is_bounded,
)

OUT_JSON = Path(__file__).resolve().with_name("cycle22_banach_results.json")


def paley_eig_matrix(q: int) -> Tuple[np.ndarray, float]:
    """Exact rank-(q+1)/2 symmetric PSD fitting matrix I_q - A/lambda_-."""
    A = build_paley(q).astype(np.float64)
    lam_minus = (-1.0 - math.sqrt(q)) / 2.0
    M = np.eye(q) - A / lam_minus
    sv = np.linalg.svd(M, compute_uv=False)
    rk = int(np.sum(sv > 1e-8))
    assert rk == (q + 1) // 2, (q, rk)
    non_edges = (A == 0) & (np.eye(q) == 0)
    assert float(np.max(np.abs(np.diag(M) - 1.0))) < 1e-11
    assert float(np.max(np.abs(M[non_edges]))) < 1e-11
    return M, lam_minus


def paley_chi_bar_cpsat(A: np.ndarray, k: int, time_limit: float = 2.0) -> bool:
    n = A.shape[0]
    mc = cp_model.CpModel()
    x = [[mc.NewBoolVar(f"x_{i}_{c}") for c in range(k)] for i in range(n)]
    for i in range(n):
        mc.Add(sum(x[i][c] for c in range(k)) == 1)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                for c in range(k):
                    mc.Add(x[i][c] + x[j][c] <= 1)
    mc.Add(x[0][0] == 1)
    sc = cp_model.CpSolver()
    sc.parameters.max_time_in_seconds = time_limit
    sc.parameters.num_search_workers = 1
    return sc.Solve(mc) in (cp_model.OPTIMAL, cp_model.FEASIBLE)


def fit_real_matrix_exact(
    A: np.ndarray, I: Sequence[int], R: int, n_restarts: int = 4
) -> Tuple[float, float, float, np.ndarray]:
    """I-locked VarNuc-Schur returning (max_err, frob_err, asymmetry, M_exact_rank_R)."""
    n = len(A)
    k_is = len(I)
    I_set = set(I)
    J = [v for v in range(n) if v not in I_set]
    m = len(J)
    A_IJ = A[np.ix_(I, J)]
    A_JI = A[np.ix_(J, I)]
    A_JJ = A[np.ix_(J, J)]
    b_r, b_c = np.where(A_IJ == 1)
    c_r, c_c = np.where(A_JI == 1)
    d_r, d_c = np.where(A_JJ == 1)
    nb, nc, nd = len(b_r), len(c_r), len(d_r)
    r_s = R - k_is
    sp = m * r_s
    non_edges = (A == 0) & (np.eye(n) == 0)
    perm = list(I) + J
    inv_p = np.argsort(perm)

    best_max, best_frob, best_M = 1e9, 1e9, np.eye(n)
    for seed in range(n_restarts):
        rng = np.random.default_rng(700 * R + seed)
        bv = 0.25 * rng.standard_normal(nb)
        cv = 0.25 * rng.standard_normal(nc)
        dv = 0.05 * rng.standard_normal(nd)
        P = 0.3 * rng.standard_normal((m, r_s))
        Q = 0.3 * rng.standard_normal((m, r_s))
        x = np.concatenate([bv, cv, dv, P.ravel(), Q.ravel()])
        for lam_pq, maxit in [(4e-2, 100), (4e-3, 120), (0.0, 220)]:
            def fg(vec: np.ndarray) -> Tuple[float, np.ndarray]:
                bv_ = vec[:nb]
                cv_ = vec[nb:nb+nc]
                dv_ = vec[nb+nc:nb+nc+nd]
                P_ = vec[nb+nc+nd:nb+nc+nd+sp].reshape(m, r_s)
                Q_ = vec[nb+nc+nd+sp:].reshape(m, r_s)
                B_ = np.zeros((k_is, m)); B_[b_r, b_c] = bv_
                C_ = np.zeros((m, k_is)); C_[c_r, c_c] = cv_
                D_ = np.eye(m); D_[d_r, d_c] = dv_
                Res = D_ - C_ @ B_ - P_ @ Q_.T
                loss = 0.5 * float(np.sum(Res * Res)) + 0.5 * lam_pq * float(
                    np.sum(P_ * P_) + np.sum(Q_ * Q_)
                )
                gB = -(C_.T @ Res)
                gC = -(Res @ B_.T)
                gD = Res
                gP = -(Res @ Q_) + lam_pq * P_
                gQ = -(Res.T @ P_) + lam_pq * Q_
                return loss, np.concatenate(
                    [gB[b_r, b_c], gC[c_r, c_c], gD[d_r, d_c], gP.ravel(), gQ.ravel()]
                )

            sol = minimize(fg, x, jac=True, method="L-BFGS-B", options={"maxiter": maxit})
            x = sol.x
        bv_ = x[:nb]
        cv_ = x[nb:nb+nc]
        dv_ = x[nb+nc:nb+nc+nd]
        P_ = x[nb+nc+nd:nb+nc+nd+sp].reshape(m, r_s)
        Q_ = x[nb+nc+nd+sp:].reshape(m, r_s)
        B_ = np.zeros((k_is, m)); B_[b_r, b_c] = bv_
        C_ = np.zeros((m, k_is)); C_[c_r, c_c] = cv_
        D_ = np.eye(m); D_[d_r, d_c] = dv_
        # Exact rank-R fitting matrix [[I, B], [C, C B + P Q^T]] in original order
        M_perm = np.zeros((n, n))
        M_perm[:k_is, :k_is] = np.eye(k_is)
        M_perm[:k_is, k_is:] = B_
        M_perm[k_is:, :k_is] = C_
        M_perm[k_is:, k_is:] = C_ @ B_ + P_ @ Q_.T
        M = M_perm[np.ix_(inv_p, inv_p)]
        d_err = np.abs(np.diag(M) - 1.0)
        ne_err = np.abs(M[non_edges])
        max_e = max(float(np.max(d_err)), float(np.max(ne_err)))
        frob_e = float(math.sqrt(float(np.sum(d_err * d_err)) + float(np.sum(ne_err * ne_err))))
        if max_e < best_max:
            best_max, best_frob, best_M = max_e, frob_e, M
    asym = float(np.linalg.norm(best_M - best_M.T) / max(1e-12, np.linalg.norm(best_M)))
    return best_max, best_frob, asym, best_M


def eval_3tensor_support_rotated(
    A: np.ndarray,
    X_cov: np.ndarray,
    supp: List[Tuple[int, int, int]],
    label: str,
    n_restarts: int = 6,
    maxiter: int = 320,
) -> Dict[str, Any]:
    """Solve Clarabel rho_supp(supp) and rotated-QR Tucker L-BFGS-B fit."""
    n, r = X_cov.shape
    mask = closed_cliques_mask(A, 3)
    diag = np.arange(n)
    noncl = ~mask
    wd = 1.0 / n
    wnc = 4.0 / float(np.sum(noncl))
    rho, th = sawin_tao_rho_supp(supp, [r, r, r])
    sa = np.array(supp, dtype=int)
    P_diag = np.zeros((r, r, r))
    for i in range(r):
        P_diag[i, i, i] = 1.0

    rng = np.random.default_rng(2200 + len(supp))
    best_err = 1e9
    for rs in range(n_restarts):
        if rs == 0:
            U0 = X_cov + 0.03 * rng.standard_normal((n, r))
            V0 = X_cov + 0.03 * rng.standard_normal((n, r))
            W0 = X_cov + 0.03 * rng.standard_normal((n, r))
            c0 = P_diag[sa[:, 0], sa[:, 1], sa[:, 2]] + 0.05 * rng.standard_normal(len(supp))
        elif rs < n_restarts - 1:
            Q, _ = np.linalg.qr(rng.standard_normal((r, r)))
            U0 = X_cov @ Q.T + 0.03 * rng.standard_normal((n, r))
            V0 = X_cov @ Q.T + 0.03 * rng.standard_normal((n, r))
            W0 = X_cov @ Q.T + 0.03 * rng.standard_normal((n, r))
            P_rot = np.einsum("ia,jb,kc,ijk->abc", Q, Q, Q, P_diag)
            c0 = P_rot[sa[:, 0], sa[:, 1], sa[:, 2]]
        else:
            U0 = 0.5 * rng.standard_normal((n, r))
            V0 = 0.5 * rng.standard_normal((n, r))
            W0 = 0.5 * rng.standard_normal((n, r))
            c0 = 0.4 * rng.standard_normal(len(supp))
        x0 = np.concatenate([U0.ravel(), V0.ravel(), W0.ravel(), c0])

        def fg(x: np.ndarray) -> Tuple[float, np.ndarray]:
            sn = n * r
            U = x[:sn].reshape(n, r)
            V = x[sn:2*sn].reshape(n, r)
            W = x[2*sn:3*sn].reshape(n, r)
            c = x[3*sn:]
            P = np.zeros((r, r, r))
            P[sa[:, 0], sa[:, 1], sa[:, 2]] = c
            PW = np.tensordot(P, W, axes=([2], [1]))
            PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
            T = np.tensordot(U, PWV, axes=([1], [0]))
            G = np.zeros((n, n, n))
            G[diag, diag, diag] = wd * (T[diag, diag, diag] - 1.0)
            G[noncl] = wnc * T[noncl]
            loss = (
                0.5 * wd * float(np.sum((T[diag, diag, diag] - 1.0) ** 2))
                + 0.5 * wnc * float(np.sum(T[noncl] ** 2))
                + 1e-10 * float(np.sum(x * x))
            )
            gU = np.tensordot(G, PWV, axes=([1, 2], [1, 2])) + 2e-10 * U
            GU = np.tensordot(U, G, axes=([0], [0]))
            PU = np.tensordot(U, P, axes=([1], [0]))
            PUW = np.tensordot(PU, W, axes=([2], [1]))
            gV = np.tensordot(G, PUW, axes=([0, 2], [0, 2])) + 2e-10 * V
            PUV = np.tensordot(PU, V, axes=([1], [1]))
            gW = np.tensordot(G, PUV, axes=([0, 1], [0, 2])) + 2e-10 * W
            gP = np.tensordot(np.tensordot(GU, V, axes=([1], [0])), W, axes=([1], [0]))
            return loss, np.concatenate(
                [gU.ravel(), gV.ravel(), gW.ravel(), gP[sa[:, 0], sa[:, 1], sa[:, 2]] + 2e-10 * c]
            )

        res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
        sn = n * r
        U = res.x[:sn].reshape(n, r)
        V = res.x[sn:2*sn].reshape(n, r)
        W = res.x[2*sn:3*sn].reshape(n, r)
        c = res.x[3*sn:]
        P = np.zeros((r, r, r))
        P[sa[:, 0], sa[:, 1], sa[:, 2]] = c
        PW = np.tensordot(P, W, axes=([2], [1]))
        PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
        T = np.tensordot(U, PWV, axes=([1], [0]))
        err = max(float(np.max(np.abs(T[diag, diag, diag] - 1.0))), float(np.max(np.abs(T[noncl]))))
        best_err = min(best_err, err)

    return {
        "label": label,
        "graph_n": n,
        "r": r,
        "support_size": len(supp),
        "rho_supp": round(rho, 6),
        "theta_weights": [round(float(v), 4) for v in th],
        "max_cons_err": round(best_err, 6),
        "feasible": bool(best_err < 0.05),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 22 Target B Verification (@inventor-banach) ===")

    # ------------------------------------------------------------------
    # [1] M21-B1: Paley Eigenspace vs Asymmetric VarNuc-Schur & Products
    # ------------------------------------------------------------------
    print("\n[1] M21-B1 Solo Paley(13,17,37,41,53) & Catalytic C7 x Paley")
    solo_paley_rows: List[Dict[str, Any]] = []
    paley_min_mats: Dict[int, Tuple[int, np.ndarray]] = {}
    paley_eig_mats: Dict[int, np.ndarray] = {}

    paley_specs = [
        (13, True, 5),
        (17, True, 6),
        (37, True, 10),
        (41, True, 9),
        (53, False, 11),
    ]
    for q, check_chi, r_min in paley_specs:
        AP = build_paley(q)
        I_p = find_is_bounded(AP, time_limit=2.0)
        M_eig, lam_m = paley_eig_matrix(q)
        paley_eig_mats[q] = M_eig
        sym_rk = (q + 1) // 2
        chi_info: Dict[str, Optional[bool]] = {}
        if check_chi:
            chi_info = {
                str(r_min - 1): paley_chi_bar_cpsat(AP, r_min - 1, 2.0),
                str(r_min): paley_chi_bar_cpsat(AP, r_min, 2.0),
            }
            assert chi_info[str(r_min - 1)] is False and chi_info[str(r_min)] is True

        # Check R = r_min - 1 (must fail) and R = r_min (must fit)
        row_entry: Dict[str, Any] = {
            "q": q,
            "alpha": len(I_p),
            "theta": round(math.sqrt(q), 6),
            "sym_eig_rk": sym_rk,
            "ceil_q_alpha": math.ceil(q / len(I_p)),
            "chi_bar_cpsat": chi_info,
            "ranks": [],
        }
        for R in (r_min - 1, r_min):
            nr = 4 if q <= 41 else 5
            max_r, frob_r, asym_r, M_fit = fit_real_matrix_exact(AP, I_p, R, n_restarts=nr)
            res_c = fast_schur_homotopy_cat(AP, I_p, R, complex_mode=True, n_restarts=nr)
            row_entry["ranks"].append({
                "R": R,
                "real_max_err": round(max_r, 6),
                "real_frob_err": round(frob_r, 6),
                "real_asym": round(asym_r, 4),
                "complex_max_err": round(res_c["max_err"], 6),
                "complex_frob_err": round(res_c["frob_err"], 6),
            })
            if R == r_min - 1:
                assert max_r > 0.02 and res_c["max_err"] > 0.02, (q, R, max_r, res_c["max_err"])
            else:
                assert max_r < 1e-3 and res_c["max_err"] < 1e-3, (q, R, max_r, res_c["max_err"])
                paley_min_mats[q] = (R, M_fit)

        solo_paley_rows.append(row_entry)
        r_fail, r_pass = row_entry["ranks"]
        print(
            f"  Paley({q:2d}) alpha={len(I_p)} sym_rk={sym_rk:2d} | "
            f"R={r_min-1:2d} fail(max={r_fail['real_max_err']:.2e}/{r_fail['complex_max_err']:.2e}) | "
            f"R={r_min:2d} PASS(max={r_pass['real_max_err']:.2e}/{r_pass['complex_max_err']:.2e}, asym={r_pass['real_asym']:.3f})"
        )

    A7 = bk.adj_cycle(7)
    X4_c7 = clique_cover_exact(A7, 4)
    assert X4_c7 is not None
    M4_c7 = X4_c7 @ X4_c7.T

    cat_paley_rows: List[Dict[str, Any]] = []
    # Test C7 x Paley(13, 37, 41, 53) comparing Legendre-warm vs Minrk-warm
    cat_specs = [
        (13, [(18, "minrk", 2), (20, "minrk", 2)]),
        (37, [(20, "eig", 1), (36, "minrk", 1), (40, "minrk", 1)]),
        (41, [(21, "eig", 1), (34, "minrk", 1), (36, "minrk", 1)]),
        (53, [(24, "eig", 1), (44, "minrk", 1)]),
    ]
    for q, tests in cat_specs:
        AP = build_paley(q)
        A_cp = bk.adj_strong_prod(A7, AP)
        I_cp = find_is_bounded(A_cp, time_limit=2.0)
        M_eig_p = paley_eig_mats[q]
        r_p, M_min_p = paley_min_mats[q]
        M_eig_prod = np.kron(M4_c7, M_eig_p)
        M_min_prod = np.kron(M4_c7, M_min_p)
        for R, warm_type, nr in tests:
            M_warm = M_eig_prod if warm_type == "eig" else M_min_prod
            warm_rk = 4 * ((q + 1) // 2) if warm_type == "eig" else 4 * r_p
            for cm in (False, True):
                rw = fast_schur_homotopy_cat(A_cp, I_cp, R, complex_mode=cm, M_exact=M_warm, n_restarts=nr)
                rw["graph"] = f"C7 x Paley({q})"
                rw["N"] = 7 * q
                rw["k_is"] = len(I_cp)
                rw["warm_source"] = warm_type
                rw["warm_rk"] = warm_rk
                cat_paley_rows.append(rw)
                print(
                    f"  C7 x Paley({q:2d}) [{rw['mode']:5s}] R={R:2d} ({warm_type:5s} rk={warm_rk:3d}): "
                    f"max={rw['max_err']:.2e} frob={rw['frob_err']:.4f}"
                )

    # Assert exact product fits at 4*minrk(Paley(q)) and defects below
    for q, r_fit in [(13, 20), (37, 40), (41, 36), (53, 44)]:
        fits = [x for x in cat_paley_rows if x["graph"] == f"C7 x Paley({q})" and x["R"] == r_fit]
        assert all(x["max_err"] < 1e-3 for x in fits), (q, r_fit, fits)
    for q, r_cut in [(37, 20), (41, 21), (53, 24)]:
        cuts = [x for x in cat_paley_rows if x["graph"] == f"C7 x Paley({q})" and x["R"] == r_cut]
        assert all(x["frob_err"] > 9.0 for x in cuts), (q, r_cut, cuts)

    # ------------------------------------------------------------------
    # [2] M21-B2: Flattening-Minrk Lower Bound & Non-Wing Bipartite Cores
    # ------------------------------------------------------------------
    print("\n[2] M21-B2 Flattening-Minrk & Non-Wing Bipartite 3-Tensors (C5_sq, C7_sq)")
    A5 = bk.adj_cycle(5)
    A5_sq = bk.adj_strong_prod(A5, A5)
    A7_sq = bk.adj_strong_prod(A7, A7)
    I5_sq = find_is_bounded(A5_sq, 1.5)
    I7_sq = find_is_bounded(A7_sq, 1.5)
    X8 = clique_cover_exact(A5_sq, 8)
    X14 = clique_cover_exact(A7_sq, 14)
    assert X8 is not None and X14 is not None
    M8 = X8 @ X8.T
    M14 = X14 @ X14.T

    minrk_sq = []
    for name, A_sq, I_sq, M_ex, r_fail, r_pass in [
        ("C5_sq", A5_sq, I5_sq, M8, 7, 8),
        ("C7_sq", A7_sq, I7_sq, M14, 13, 14),
    ]:
        for R in (r_fail, r_pass):
            for cm in (False, True):
                rw = fast_schur_homotopy_cat(
                    A_sq, I_sq, R, complex_mode=cm, M_exact=M_ex, n_restarts=(4 if R == r_fail else 1)
                )
                rw["graph"] = name
                minrk_sq.append(rw)
                print(f"  {name:5s} [{rw['mode']:5s}] R={R:2d}: max={rw['max_err']:.2e} frob={rw['frob_err']:.4f}")
        assert all(x["frob_err"] >= 0.99 for x in minrk_sq if x["graph"] == name and x["R"] == r_fail)
        assert all(x["max_err"] < 1e-3 for x in minrk_sq if x["graph"] == name and x["R"] == r_pass)

    # Non-wing bipartite & pair-sum supports at r = chi_bar(G)
    bip_rows: List[Dict[str, Any]] = []
    c5_specs = [
        ("C5sq_pairsum<=6", [(a, b, c) for a in range(8) for b in range(8) for c in range(8)
                             if (a + b <= 6) or (b + c <= 6) or (a + c <= 6)]),
        ("C5sq_bip12_332", [(a, b, c) for a in range(8) for b in range(8) for c in range(8)
                            if ((a < 3) + (b < 3) + (c < 2)) in (1, 2)]),
        ("C5sq_bip12_232", [(a, b, c) for a in range(8) for b in range(8) for c in range(8)
                            if ((a < 2) + (b < 3) + (c < 2)) in (1, 2)]),
        ("C5sq_bip12_222", [(a, b, c) for a in range(8) for b in range(8) for c in range(8)
                            if ((a < 2) + (b < 2) + (c < 2)) in (1, 2)]),
        ("C5sq_pairsum<=4", [(a, b, c) for a in range(8) for b in range(8) for c in range(8)
                             if (a + b <= 4) or (b + c <= 4) or (a + c <= 4)]),
    ]
    for lbl, supp in c5_specs:
        row = eval_3tensor_support_rotated(A5_sq, X8, supp, lbl, n_restarts=5, maxiter=320)
        bip_rows.append(row)
        print(
            f"  {lbl:20s}: M={row['support_size']:4d} rho={row['rho_supp']:.4f} "
            f"err={row['max_cons_err']:.4f} feas={row['feasible']}"
        )

    c7_specs = [
        ("C7sq_bip12_asym_597", [(a, b, c) for a in range(14) for b in range(14) for c in range(14)
                                 if ((a < 5) + (b < 9) + (c < 7)) in (1, 2)]),
        ("C7sq_bip12_444", [(a, b, c) for a in range(14) for b in range(14) for c in range(14)
                            if ((a < 4) + (b < 4) + (c < 4)) in (1, 2)]),
        ("C7sq_bip12_333", [(a, b, c) for a in range(14) for b in range(14) for c in range(14)
                            if ((a < 3) + (b < 3) + (c < 3)) in (1, 2)]),
    ]
    for lbl, supp in c7_specs:
        row = eval_3tensor_support_rotated(A7_sq, X14, supp, lbl, n_restarts=3, maxiter=240)
        bip_rows.append(row)
        print(
            f"  {lbl:20s}: M={row['support_size']:4d} rho={row['rho_supp']:.4f} "
            f"err={row['max_cons_err']:.4f} feas={row['feasible']}"
        )

    by_lbl = {x["label"]: x for x in bip_rows}
    assert abs(by_lbl["C5sq_pairsum<=6"]["rho_supp"] - 8.0) < 1e-4 and by_lbl["C5sq_pairsum<=6"]["feasible"]
    assert abs(by_lbl["C5sq_bip12_332"]["rho_supp"] - 8.0) < 1e-4 and by_lbl["C5sq_bip12_332"]["feasible"]
    assert by_lbl["C5sq_bip12_232"]["rho_supp"] < 7.99 and not by_lbl["C5sq_bip12_232"]["feasible"]
    assert by_lbl["C5sq_bip12_222"]["rho_supp"] < 7.95 and not by_lbl["C5sq_bip12_222"]["feasible"]
    assert abs(by_lbl["C7sq_bip12_asym_597"]["rho_supp"] - 14.0) < 1e-4 and by_lbl["C7sq_bip12_asym_597"]["feasible"]
    assert by_lbl["C7sq_bip12_444"]["rho_supp"] < 13.99 and not by_lbl["C7sq_bip12_444"]["feasible"]
    assert by_lbl["C7sq_bip12_333"]["rho_supp"] < 13.90 and not by_lbl["C7sq_bip12_333"]["feasible"]

    # ------------------------------------------------------------------
    # [3] Mandatory Controls & gate_harness.py
    # ------------------------------------------------------------------
    print("\n[3] Controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & Gate Harness")
    std_g = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = std_g["Haemers27"]
    I_h27 = find_is_bounded(A_h27, time_limit=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(A_h27)
    assert len(I_h27) == 6 and abs(th_h27 - 9.0) < 1e-5

    k73 = verify_kneser_7_3()
    pts_25 = build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]])
    pts_125 = build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]])
    for pts, exp_n in ((pts_25, 25), (pts_125, 125)):
        assert len(pts) == exp_n
        W = np.array(pts, dtype=int)
        for i in range(len(W)):
            cyc = np.minimum(np.abs(W - W[i]), 5 - np.abs(W - W[i]))
            assert not np.any(np.all(cyc <= 1, axis=1) & (np.arange(len(W)) != i))

    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle22_TargetB_PaleyMinrk_Bipartite3Tensor",
        include_harness=True,
        note="Paley non-symmetric minrk bifurcation & non-wing bipartite 3-tensor dichotomy.",
    )
    print(" ", rep.summary())
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = time.perf_counter() - t0
    results = {
        "solo_paley": solo_paley_rows,
        "catalytic_paley": cat_paley_rows,
        "minrk_sq": minrk_sq,
        "nonwing_bipartite_3tensors": bip_rows,
        "controls": {
            "Haemers27_N": len(A_h27),
            "Haemers27_alpha": len(I_h27),
            "Haemers27_theta": round(th_h27, 8),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_25),
            "C5_6_lin125_alpha": len(pts_125),
            "C5_lovasz": round(bk.solve_lovasz_sdp_fast(A5), 8),
            "C5_sq_lovasz": round(bk.solve_lovasz_sdp_fast(A5_sq), 8),
            "C7_lovasz": round(bk.solve_lovasz_sdp_fast(A7), 8),
            "C7_compl_lovasz": round(bk.solve_lovasz_sdp_fast(bk.adj_complement(A7)), 8),
            "C7_sq_lovasz": round(bk.solve_lovasz_sdp_fast(A7_sq), 8),
        },
        "gate_report": {
            "name": rep.name,
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
            "elapsed_s": rep.elapsed_s,
        },
        "elapsed_s": round(elapsed, 3),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
