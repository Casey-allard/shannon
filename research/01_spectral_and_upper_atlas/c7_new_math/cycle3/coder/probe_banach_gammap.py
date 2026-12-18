#!/usr/bin/env python3
"""
probe_banach_gammap.py — Cycle 3 Fast Probe #2 (`@lab-coder` -> `@inventor-banach`, `@gate-critic`)

Fast (<5s) evaluation of genuinely non-PSD / non-symmetric Banach & convex-body
capacity functors across K2, K3, overline{K_3}, C5, C7, C7_compl (and C5_sq, C7_sq
where tractable):
  1. Exact Lowner-John circumscribed ellipsoid capacity of STAB(G) (free center & 0-sym).
  2. Non-symmetric, non-PSD circulant biorthogonal (ell_p, ell_{p'}) handle capacity:
       Beta_p(G) = inf_{M in M_nonPSD(G), M = U V^T} ||a||_p ||b||_{p'} * max_{I indep} ||V_I^T U_I||_{p->p}
     where U a = 1, V b = 1, enforcing f(overline{K_m}) = m, f(K_m) = 1, and f(G) >= alpha(G)
     even when M is indefinite / non-symmetric! (Tested at p = 1.5, 2.0, 3.0.)
  3. Non-PSD shifted gamma_2 / Banach operator duals enforcing f(overline{K_m}) = m:
       - gamma_2(Z) vs nuclear / spectral bounds on circulant Z and M.
       - Asymmetric (p=1 -> inf) / (p=2 -> 2) / polar-body gauge ratios on STAB(G).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def all_indep_sets(A: np.ndarray) -> List[Tuple[int, ...]]:
    n = A.shape[0]
    indep: List[Tuple[int, ...]] = [()]
    def dfs(start: int, cur: List[int]) -> None:
        for v in range(start, n):
            if all(A[v, u] == 0 for u in cur):
                cur.append(v)
                indep.append(tuple(cur))
                dfs(v + 1, cur)
                cur.pop()
    dfs(0, [])
    return indep


def john_ellipsoid_stab_capacity(A: np.ndarray, symmetrize: bool = True) -> Dict[str, float]:
    n = A.shape[0]
    indep = all_indep_sets(A)
    verts = np.zeros((len(indep), n), dtype=float)
    for idx, S in enumerate(indep):
        for v in S:
            verts[idx, v] = 1.0

    P = cp.Variable((n, n), symmetric=True)
    cons = [P >> 0]
    if symmetrize:
        for v in verts:
            cons.append(cp.norm2(P @ v) <= 1.0)
        c_var = None
    else:
        c_var = cp.Variable(n)
        for v in verts:
            cons.append(cp.norm2(P @ v + c_var) <= 1.0)

    prob = cp.Problem(cp.Maximize(cp.log_det(P)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"John status: {prob.status}"
    P_val = np.asarray(P.value, dtype=float)
    ones = np.ones(n, dtype=float)
    P_inv_1 = np.linalg.solve(P_val, ones)
    if symmetrize:
        h_1 = float(np.linalg.norm(P_inv_1, 2))
    else:
        c_val = np.asarray(c_var.value, dtype=float)  # type: ignore[union-attr]
        center = -np.linalg.solve(P_val, c_val)
        h_1 = float(np.dot(ones, center) + np.linalg.norm(P_inv_1, 2))
    _, logdet = np.linalg.slogdet(P_val)
    return {
        "h_E_1": h_1,
        "neg_log_det_P": float(-logdet),
        "n_verts": float(len(indep)),
    }


def est_op_norm_pp(B: np.ndarray, p: float) -> float:
    if math.isclose(p, 2.0):
        return float(np.linalg.svd(B, compute_uv=False)[0])
    p_dual = p / (p - 1.0)
    n = B.shape[1]
    _, _, Vt = np.linalg.svd(B)
    best = 0.0
    for x0 in (np.ones(n), Vt[0]):
        n0 = float(np.sum(np.abs(x0) ** p) ** (1.0 / p))
        if n0 < 1e-15:
            continue
        x = x0 / n0
        for _ in range(25):
            y = B @ x
            val = float(np.sum(np.abs(y) ** p) ** (1.0 / p))
            best = max(best, val)
            if val < 1e-15:
                break
            g = np.sign(y) * (np.abs(y) ** (p - 1.0))
            z = B.T @ g
            xn = np.sign(z) * (np.abs(z) ** (p_dual - 1.0))
            nn = float(np.sum(np.abs(xn) ** p) ** (1.0 / p))
            if nn < 1e-15:
                break
            xn /= nn
            if np.max(np.abs(xn - x)) < 1e-8:
                x = xn
                break
            x = xn
        best = max(best, float(np.sum(np.abs(B @ x) ** p) ** (1.0 / p)))
    return best


def circulant_M_from_params(n: int, params: np.ndarray, kind: str) -> np.ndarray:
    row = np.zeros(n, dtype=float)
    row[0] = 1.0
    if kind in ("C5", "C7"):
        row[1] = params[0]
        row[n - 1] = params[1]
    elif kind == "C7_compl":
        row[2] = params[0]
        row[n - 2] = params[1]
        row[3] = params[2]
        row[n - 3] = params[3]
    elif kind == "K_m":
        for d in range(1, n):
            row[d] = params[0]
    return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)


def eval_biorthogonal_M(M: np.ndarray, indep: List[Tuple[int, ...]], p: float) -> float:
    """
    Given arbitrary (possibly non-symmetric, non-PSD!) M in M_nonPSD(G) (M_ii=1, M_ij=0 on non-edges),
    factor M = U S V^T -> U_f = U sqrt(S), V_f = V sqrt(S), solve U_f a = 1, V_f b = 1,
    and compute ||a||_p * ||b||_{p'} * max_{I indep} ||V_I^T U_I||_{p->p} >= alpha(G).
    """
    n = M.shape[0]
    p_dual = p / (p - 1.0)
    U_svd, s, Vt_svd = np.linalg.svd(M)
    keep = s > 1e-8
    if not np.any(keep):
        return 1e6
    sq = np.sqrt(s[keep])
    U = U_svd[:, keep] * sq[None, :]
    V = Vt_svd[keep, :].T * sq[None, :]
    ones = np.ones(n, dtype=float)
    a, _, _, _ = np.linalg.lstsq(U, ones, rcond=None)
    b, _, _, _ = np.linalg.lstsq(V, ones, rcond=None)
    if np.linalg.norm(U @ a - ones) > 1e-5 or np.linalg.norm(V @ b - ones) > 1e-5:
        return 1e6
    na = float(np.sum(np.abs(a) ** p) ** (1.0 / p))
    nb = float(np.sum(np.abs(b) ** p_dual) ** (1.0 / p_dual))
    max_proj = 1.0
    for S in indep:
        idx = list(S)
        P_S = V[idx, :].T @ U[idx, :]
        max_proj = max(max_proj, est_op_norm_pp(P_S, p))
    return na * nb * max_proj


def optimize_circulant_biorthogonal(
    A: np.ndarray,
    kind: str,
    p: float,
) -> Dict[str, float]:
    n = A.shape[0]
    indep = [S for S in all_indep_sets(A) if len(S) >= 1]
    if kind == "overline_K":
        val = eval_biorthogonal_M(np.eye(n), indep, p)
        return {"lov_val": val, "best_nonPSD": val}
    if kind == "K_m":
        val = eval_biorthogonal_M(np.ones((n, n)), indep, p)
        return {"lov_val": val, "best_nonPSD": val}

    sp = bk.build_lovasz_spectral_data(kind)
    lov_val = eval_biorthogonal_M(sp.gram_umbrella, indep, p)

    if kind in ("C5", "C7"):
        c0 = 1.0 / (2.0 * math.cos(math.pi / n))
        x0 = np.array([c0, c0])
    else:
        g0 = sp.gram_umbrella
        x0 = np.array([g0[0, 2], g0[0, 5], g0[0, 3], g0[0, 4]])

    rng = np.random.default_rng(13)
    best = lov_val
    for t in range(4):
        init = x0 if t == 0 else (x0 + 0.12 * rng.normal(size=len(x0)))
        res = minimize(
            lambda z: eval_biorthogonal_M(circulant_M_from_params(n, z, kind), indep, p),
            init,
            method="Nelder-Mead",
            options={"maxiter": 160, "xatol": 1e-4, "fatol": 1e-4},
        )
        best = min(best, float(res.fun))
    return {"lov_val": lov_val, "best_nonPSD": best}


def gamma_2(A_mat: np.ndarray) -> float:
    m, n = A_mat.shape
    W1 = cp.Variable((m, m), symmetric=True)
    W2 = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.bmat([[W1, A_mat], [A_mat.T, W2]]) >> 0,
        cp.diag(W1) <= t,
        cp.diag(W2) <= t,
    ]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value)


def gamma_2_dual_M_ratio(A: np.ndarray) -> float:
    """
    Test non-PSD gamma_2 ratio:
      inf { gamma_2(M) * ||M^{-1} 1||_inf ? } vs inf { gamma_2(Z) : Z in Z(G) }
    Wait: for M in M_nonPSD(G) (M_ii=1, M_ij=0 on non-edges):
      gamma_2(M) >= 1 and gamma_2(I_m) = 1, while F_Lov(M) = 1^T M^{-1} 1.
    What about ||M^{-1}||_{1->inf} or gamma_2(J - t M)?
    Compute min_{t, M circulant} gamma_2(M) vs min_{Z in Z(G)} gamma_2(Z) for reference.
    """
    n = A.shape[0]
    Z = cp.Variable((n, n))
    non_edges = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    cons = [cp.diag(Z) == 1.0]
    if np.any(non_edges):
        cons.append(Z[non_edges] == 1.0)
    W1 = cp.Variable((n, n), symmetric=True)
    W2 = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons.extend([
        cp.bmat([[W1, Z], [Z.T, W2]]) >> 0,
        cp.diag(W1) <= t,
        cp.diag(W2) <= t,
    ])
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value)


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_banach_gammap.py — Non-PSD / Non-Symmetric Banach & Convex-Body Probes")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_oK3 = np.zeros((3, 3), dtype=np.int8)

    test_set = [
        ("K2", A_K2, "K_m"),
        ("K3", A_K3, "K_m"),
        ("overline_K3", A_oK3, "overline_K"),
        ("C5", graphs["C5"], "C5"),
        ("C7", graphs["C7"], "C7"),
        ("C7_compl", graphs["C7_compl"], "C7_compl"),
    ]

    print("\n--- 1. Exact Lowner-John Circumscribed Ellipsoid Capacity of STAB(G) ---")
    john_free: Dict[str, float] = {}
    john_sym: Dict[str, float] = {}
    for name, A, _ in test_set:
        rf = john_ellipsoid_stab_capacity(A, symmetrize=False)
        rs = john_ellipsoid_stab_capacity(A, symmetrize=True)
        john_free[name] = rf["h_E_1"]
        john_sym[name] = rs["h_E_1"]
        print(
            f"  {name:12s} (n={A.shape[0]}, |STAB_v|={int(rf['n_verts']):2d}): "
            f"John_free={rf['h_E_1']:.6f}, John_sym0={rs['h_E_1']:.6f}"
        )
    print(
        f"  John_free C7*C7_compl = {john_free['C7']*john_free['C7_compl']:.6f} | "
        f"John_sym0 C7*C7_compl = {john_sym['C7']*john_sym['C7_compl']:.6f}"
    )

    print("\n--- 2. Non-Symmetric / Non-PSD Biorthogonal (ell_p, ell_{p'}) Projector Capacity ---")
    biorth_res: Dict[str, Dict[str, float]] = {}
    for p in (1.5, 2.0, 3.0):
        print(f"  [p = {p}]")
        row: Dict[str, float] = {}
        for name, A, kind in test_set:
            res = optimize_circulant_biorthogonal(A, kind, p=p)
            row[name] = res["best_nonPSD"]
            print(
                f"    {name:12s}: lov_val={res['lov_val']:.6f}, best_nonPSD={res['best_nonPSD']:.6f}"
            )
        biorth_res[f"p={p}"] = row
        rep = bk.check_gates(
            {"C5": row["C5"], "C7": row["C7"], "C7_compl": row["C7_compl"]},
            name=f"Beta_{p}",
            include_harness=False,
        )
        print("    " + rep.summary())

    print("\n--- 3. Exact gamma_2(Z_Lov), gamma_2(G_u), and min_{Z in Z(G)} gamma_2(Z) ---")
    gam2_res: Dict[str, Dict[str, float]] = {}
    for name, A, kind in test_set:
        g2_min_Z = gamma_2_dual_M_ratio(A)
        entry: Dict[str, float] = {"min_gamma2_Z": g2_min_Z}
        if kind in ("C5", "C7", "C7_compl"):
            sp = bk.build_lovasz_spectral_data(kind)
            entry["gamma2_Z_Lov"] = gamma_2(sp.dual_matrix)
            entry["gamma2_G_u"] = gamma_2(sp.gram_umbrella)
            print(
                f"  {name:12s}: min_Z gamma_2(Z)={g2_min_Z:.6f} | "
                f"gamma_2(Z_Lov)={entry['gamma2_Z_Lov']:.6f} | gamma_2(G_u)={entry['gamma2_G_u']:.6f}"
            )
        else:
            print(f"  {name:12s}: min_Z gamma_2(Z)={g2_min_Z:.6f}")
        gam2_res[name] = entry

    out_path = C7_NEW_MATH / "cycle3" / "coder" / "probe_banach_gammap_results.json"
    out_path.write_text(
        json.dumps(
            {
                "john_free": john_free,
                "john_sym0": john_sym,
                "biorthogonal_lp_projector": biorth_res,
                "gamma_2": gam2_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
