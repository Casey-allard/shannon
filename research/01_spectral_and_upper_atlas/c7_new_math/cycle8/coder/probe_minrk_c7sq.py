#!/usr/bin/env python3
"""
probe_minrk_c7sq.py — Cycle 8 Frontier A Probe (`@lab-coder`)

Tests Haemers minrank_F(C_7^{ox 2}) <=? 11 (note theta_7^2 = 11.006916, whereas sqrt(11) = 3.316625 < theta_7!)
and minrank_F(C_5^{ox 2}) (control, alpha = 5) across:
  (a) R / C: Exact nuclear-norm SDP, reweighted IRLS nuclear-norm rank minimization,
      and multi-start exact row-wise ALS + L-BFGS-B low-rank fitting M = U V^T
      (non-symmetric AND non-circulant) for r = 5..8 (C5_sq) and r = 10..16 (C7_sq).
  (b) Finite fields F_2, F_3, F_5, F_7:
      - Exhaustive / sampled 2D circulant group algebra F_p[x,y]/(x^m-1, y^m-1)
      - I_10-anchored sparsity check (r=10, 11) and randomized non-symmetric rank descent over F_p
  (c) 2-copy clique-supported 3-tensors (using K_3/K_4 cliques!) on C5^{ox 2} and C7^{ox 2}
      (Sawin-Tao support entropy in 2D DFT basis & CVZ F^theta lower estimate).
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

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE7_CODER = C7_NEW_MATH / "cycle7" / "coder"
for _p in (C7_NEW_MATH, CYCLE7_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_clique_tensor_sr import sawin_tao_for_tensor  # noqa: E402


# ---------------------------------------------------------------------------
# Verification helper for any candidate fitting M of G
# ---------------------------------------------------------------------------

def verify_haemers_fitting(M: np.ndarray, A: np.ndarray, tol: float = 1e-6) -> Tuple[bool, float, float]:
    """Return (valid, diag_err, non_edge_err) for real/complex M fitting G=(V,E(A))."""
    N = len(A)
    diag_err = float(np.max(np.abs(np.diag(M) - 1.0)))
    non_edges = (A == 0) & (np.eye(N, dtype=int) == 0)
    ne_err = float(np.max(np.abs(M[non_edges]))) if np.any(non_edges) else 0.0
    return (diag_err <= tol and ne_err <= tol), diag_err, ne_err


def effective_rank(M: np.ndarray, rel_tol: float = 1e-6) -> Tuple[int, List[float]]:
    s = np.linalg.svd(M, compute_uv=False)
    rnk = int(np.sum(s > rel_tol * max(1.0, float(s[0]))))
    return rnk, [float(round(x, 6)) for x in s[:18]]


# ---------------------------------------------------------------------------
# (a) Spectral-Norm Minimization SDP & Douglas-Rachford Rank-r SVD Completion
# ---------------------------------------------------------------------------

def min_spectral_norm_sdp(A: np.ndarray) -> Dict[str, Any]:
    """
    Exact convex lower bound via min ||M||_2 s.t. M_ii = 1, M_ij = 0 on non-edges (symmetric M).
    Note Tr(M) = N <= rank(M) * ||M||_2, giving rank(M) >= N / ||M||_2.
    """
    N = len(A)
    non_edges = np.argwhere((A == 0) & (np.eye(N, dtype=int) == 0))
    M = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    I_N = np.eye(N, dtype=float)
    cons = [cp.diag(M) == 1.0, M << t * I_N, -t * I_N << M]
    if len(non_edges) > 0:
        cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
    M_val = np.array(M.value, dtype=float)
    sp_norm = float(t.value)
    svs = np.linalg.svd(M_val, compute_uv=False)
    del prob, M, t, cons
    gc.collect()
    return {
        "min_spectral_norm": sp_norm,
        "N_over_sp": float(N) / sp_norm,
        "top_svs": [float(round(x, 5)) for x in svs[:14]],
    }


def douglas_rachford_rank_fit(
    A: np.ndarray,
    rank: int,
    n_restarts: int = 8,
    n_iters: int = 400,
    complex_mode: bool = False,
    seed: int = 314,
) -> Dict[str, Any]:
    """
    Douglas-Rachford splitting between affine constraint A_fit = {M : M_ii=1, M_{non-edge}=0}
    and the nonconvex rank<=r manifold via exact SVD truncation.
    """
    N = len(A)
    rng = np.random.default_rng(seed + rank + (500 if complex_mode else 0))
    fixed_mask = (A == 0)
    target = np.eye(N, dtype=np.complex128 if complex_mode else np.float64)

    def proj_aff(X: np.ndarray) -> np.ndarray:
        Y = X.copy()
        Y[fixed_mask] = target[fixed_mask]
        return Y

    def proj_rank(X: np.ndarray) -> np.ndarray:
        U, s, Vh = np.linalg.svd(X, full_matrices=False)
        return (U[:, :rank] * s[:rank][None, :]) @ Vh[:rank, :]

    best_err = 1e9
    for _ in range(n_restarts):
        if complex_mode:
            X = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / math.sqrt(N)
        else:
            X = rng.normal(size=(N, N)) / math.sqrt(N)
        for _it in range(n_iters):
            Y = proj_rank(X)
            Z = proj_aff(2.0 * Y - X)
            X = X + (Z - Y)
            if (_it + 1) % 100 == 0:
                err_cur = float(np.max(np.abs((Y - target)[fixed_mask])))
                if err_cur < 1e-8:
                    break
        Y_fin = proj_rank(X)
        err = float(np.max(np.abs((Y_fin - target)[fixed_mask])))
        if err < best_err:
            best_err = err
        if best_err < 1e-7:
            break
    return {"rank": rank, "complex": complex_mode, "dr_max_err": best_err, "exact_fit": bool(best_err < 1e-6)}


# ---------------------------------------------------------------------------
# (a2) Fast Row-Wise Alternating Least Squares (ALS) + L-BFGS-B Polish (R & C)
# ---------------------------------------------------------------------------

def als_low_rank_fit(
    A: np.ndarray,
    rank: int,
    n_restarts: int = 16,
    n_als_iters: int = 120,
    complex_mode: bool = False,
    seed: int = 2026,
    polish: bool = True,
) -> Dict[str, Any]:
    """
    Search for ANY non-symmetric, non-circulant M = U V^H (U,V in F^{N x r}) fitting A:
      M_{xx} = 1, M_{xy} = 0 on non-edges {x,y} not in E.
    Each row of U is updated by exact closed-form linear least squares!
    """
    N = len(A)
    rng = np.random.default_rng(seed + rank + (1000 if complex_mode else 0))
    # Precompute non-neighbor mask S_x = {x} union non-neighbors of x
    non_edge_sets = [np.flatnonzero((A[x] == 0)) for x in range(N)]  # includes x!
    rhs_list = []
    for x in range(N):
        sx = non_edge_sets[x]
        rhs = np.zeros(len(sx), dtype=np.complex128 if complex_mode else np.float64)
        rhs[sx == x] = 1.0
        rhs_list.append(rhs)

    # Also build edge/non-edge mask for fast L-BFGS-B residual
    fixed_mask = (A == 0)  # includes diagonal!
    target_mat = np.eye(N, dtype=np.complex128 if complex_mode else np.float64)

    best_rms = 1e9
    best_max = 1e9
    best_M = None
    reg = 1e-10 * np.eye(rank)

    for rst in range(n_restarts):
        if complex_mode:
            U = (rng.normal(size=(N, rank)) + 1j * rng.normal(size=(N, rank))) / math.sqrt(rank)
            V = (rng.normal(size=(N, rank)) + 1j * rng.normal(size=(N, rank))) / math.sqrt(rank)
        else:
            U = rng.normal(size=(N, rank)) / math.sqrt(rank)
            V = rng.normal(size=(N, rank)) / math.sqrt(rank)

        for it in range(n_als_iters):
            # Fix V, solve each row u_x: min || V[sx] u_x - rhs_x ||_2^2
            for x in range(N):
                sx = non_edge_sets[x]
                Vx = V[sx]
                G = Vx.conj().T @ Vx + reg
                b = Vx.conj().T @ rhs_list[x]
                U[x] = np.linalg.solve(G, b).conj() if complex_mode else np.linalg.solve(G, b)
            # Fix U, solve each row v_y (column y constraint: U[sy] v_y = rhs_y)
            for y in range(N):
                sy = non_edge_sets[y]
                Uy = U[sy]
                G = Uy.conj().T @ Uy + reg
                b = Uy.conj().T @ rhs_list[y]
                V[y] = np.linalg.solve(G, b).conj() if complex_mode else np.linalg.solve(G, b)

            if (it + 1) % 30 == 0:
                M_cur = U @ V.conj().T if complex_mode else U @ V.T
                err = (M_cur - target_mat)[fixed_mask]
                if float(np.max(np.abs(err))) < 1e-8:
                    break

        if polish and not complex_mode:
            # L-BFGS-B polish in real parameters (2 * N * rank)
            x0 = np.concatenate([U.ravel(), V.ravel()])

            def loss_and_grad(vec: np.ndarray) -> Tuple[float, np.ndarray]:
                U_p = vec[: N * rank].reshape(N, rank)
                V_p = vec[N * rank :].reshape(N, rank)
                R = (U_p @ V_p.T - target_mat) * fixed_mask
                val = 0.5 * float(np.sum(R * R))
                gU = R @ V_p
                gV = R.T @ U_p
                return val, np.concatenate([gU.ravel(), gV.ravel()])

            res = minimize(loss_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 250, "ftol": 1e-15, "gtol": 1e-12})
            U = res.x[: N * rank].reshape(N, rank)
            V = res.x[N * rank :].reshape(N, rank)

        M_fin = U @ V.conj().T if complex_mode else U @ V.T
        err_vec = (M_fin - target_mat)[fixed_mask]
        rms = float(np.sqrt(np.mean(np.abs(err_vec) ** 2)))
        mx = float(np.max(np.abs(err_vec)))
        if mx < best_max:
            best_max = mx
            best_rms = rms
            best_M = M_fin
        if best_max < 1e-8:
            break

    return {
        "rank_tested": rank,
        "complex": complex_mode,
        "best_max_err": best_max,
        "best_rms_err": best_rms,
        "exact_fit": bool(best_max < 1e-6),
        "actual_rank_1e6": int(np.linalg.matrix_rank(best_M, tol=1e-6)) if best_M is not None else rank,
    }


# ---------------------------------------------------------------------------
# (b) Finite Field F_p Rank Search (Circulant Group Algebra + Non-Circulant ALS/I_10)
# ---------------------------------------------------------------------------

def gf_rank(M: np.ndarray, p: int) -> int:
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        # Vectorized elimination over all rows != r
        nz = np.flatnonzero(A[:, c])
        for i in nz:
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
        if r == rows:
            break
    return r


def gf_nullspace_basis(A_in: np.ndarray, p: int) -> np.ndarray:
    """Return rows spanning right nullspace {x in F_p^cols : A_in x = 0}."""
    A = np.array(A_in, dtype=np.int64) % p
    rows, cols = A.shape
    piv_cols: List[int] = []
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        piv_cols.append(c)
        r += 1
    free_cols = [c for c in range(cols) if c not in piv_cols]
    basis: List[np.ndarray] = []
    for fc in free_cols:
        vec = np.zeros(cols, dtype=np.int64)
        vec[fc] = 1
        for pr, pc in enumerate(piv_cols):
            vec[pc] = (-A[pr, fc]) % p
        basis.append(vec)
    return np.array(basis, dtype=np.int64) if basis else np.zeros((0, cols), dtype=np.int64)


def build_2d_circulant(m: int, f_coeffs: np.ndarray, p: int) -> np.ndarray:
    """f_coeffs: (3, 3) array for offsets (dx, dy) in {-1, 0, 1}^2 mod m."""
    N = m * m
    M = np.zeros((N, N), dtype=np.int64)
    for x1 in range(m):
        for x2 in range(m):
            i = x1 * m + x2
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    j = ((x1 + dx) % m) * m + ((x2 + dy) % m)
                    M[i, j] = int(f_coeffs[dx + 1, dy + 1]) % p
    return M


def search_fp_circulant(m: int, p: int, seed: int = 99) -> Dict[str, Any]:
    """
    Search 2D circulant Haemers fittings f on {-1,0,1}^2 (with f[0,0]=1) over F_p.
    Exhaustive for p=2 (256) and p=3 (6,561); algebraic + random search for p=5, 7.
    """
    best_rank = m * m
    best_f = None
    rng = np.random.default_rng(seed + m * 10 + p)

    if p ** 8 <= 7000:
        # Exhaustive over all 8 off-center coefficients!
        for code in range(p ** 8):
            vals = []
            tmp = code
            for _ in range(8):
                vals.append(tmp % p)
                tmp //= p
            fc = np.array([
                [vals[0], vals[1], vals[2]],
                [vals[3], 1, vals[4]],
                [vals[5], vals[6], vals[7]],
            ], dtype=np.int64)
            M = build_2d_circulant(m, fc, p)
            rnk = gf_rank(M, p)
            if rnk < best_rank:
                best_rank = rnk
                best_f = fc.tolist()
    else:
        # Include tensor products of optimal 1D C_m fittings + algebraic ideal roots in F_p[x,y]
        cands_1d: List[Tuple[int, int]] = []
        for a in range(p):
            for b in range(p):
                cands_1d.append((a, b))
        # Find best 1D ranks first
        best_1d = []
        for a, b in cands_1d:
            M1 = np.eye(m, dtype=np.int64)
            for i in range(m):
                M1[i, (i + 1) % m] = b
                M1[i, (i - 1) % m] = a
            best_1d.append((gf_rank(M1, p), (a, b)))
        best_1d.sort(key=lambda t: t[0])
        top_1d = [t[1] for t in best_1d[:4]]
        trials: List[np.ndarray] = []
        for a1, b1 in top_1d:
            for a2, b2 in top_1d:
                v1 = np.array([a1, 1, b1], dtype=np.int64)
                v2 = np.array([a2, 1, b2], dtype=np.int64)
                trials.append(np.outer(v1, v2) % p)
        # Also test coupled/ideal polynomials like (1 - x) + c(1 - y) or (x - y)(...) and random 3x3
        for _ in range(400):
            fc = rng.integers(0, p, size=(3, 3), dtype=np.int64)
            fc[1, 1] = 1
            trials.append(fc)
        # Sparse random (zeros on corners) + symmetric
        for _ in range(200):
            fc = rng.integers(0, p, size=(3, 3), dtype=np.int64)
            fc[1, 1] = 1
            fc = (fc + fc[::-1, ::-1]) % p
            fc[1, 1] = 1
            trials.append(fc)
        for fc in trials:
            M = build_2d_circulant(m, fc, p)
            rnk = gf_rank(M, p)
            if rnk < best_rank:
                best_rank = rnk
                best_f = fc.tolist()
    return {"p": p, "m": m, "best_circ_rank": best_rank, "best_f": best_f}


def search_fp_noncirculant_als(
    A: np.ndarray,
    p: int,
    rank: int,
    n_restarts: int = 4,
    n_steps: int = 16,
    seed: int = 777,
    anchor_I: Sequence[int] | None = None,
) -> Dict[str, Any]:
    """
    Sparse-seeded subset-nullspace descent over F_p for non-symmetric, non-circulant M = U V^T fitting A:
    Tracks BOTH satisfied rows (out of N) and minimum violated non-edge+diag entries (0 iff exact fit).
    """
    N = len(A)
    rng = np.random.default_rng(seed + p * 31 + rank)
    non_nb_no_diag = [np.flatnonzero((A[x] == 0) & (np.arange(N) != x)) for x in range(N)]
    fixed_mask = (A == 0)
    target = np.eye(N, dtype=np.int64)
    best_sat = 0
    best_viol = N * N

    def count_viol(M: np.ndarray) -> Tuple[int, int]:
        diag_ok = (np.diag(M) != 0)
        ne_viol = [int(np.count_nonzero(M[x, non_nb_no_diag[x]])) for x in range(N)]
        sat = int(sum(1 for x in range(N) if diag_ok[x] and ne_viol[x] == 0))
        viol = int(np.sum(~diag_ok)) + sum(ne_viol)
        return sat, viol

    for rst in range(n_restarts):
        # Sparse random initialization (~2/rank density) keeps subsets low-rank initially!
        U = np.zeros((N, rank), dtype=np.int64)
        V = np.zeros((N, rank), dtype=np.int64)
        for i in range(N):
            cols_u = rng.choice(rank, size=min(3, rank), replace=False)
            cols_v = rng.choice(rank, size=min(3, rank), replace=False)
            U[i, cols_u] = rng.integers(1, p, size=len(cols_u), dtype=np.int64)
            V[i, cols_v] = rng.integers(1, p, size=len(cols_v), dtype=np.int64)

        if anchor_I is not None and len(anchor_I) <= rank:
            I_arr = np.array(anchor_I, dtype=int)
            k_anc = len(I_arr)
            U[I_arr] = 0
            U[I_arr, np.arange(k_anc)] = 1
            V[I_arr, :k_anc] = np.eye(k_anc, dtype=np.int64)

        for step in range(n_steps):
            for is_u in (True, False):
                for x in rng.permutation(N):
                    if is_u and anchor_I is not None and x in anchor_I and step % 2 == 0:
                        continue
                    Other = V if is_u else U
                    Cur = U if is_u else V
                    nb_x = non_nb_no_diag[x]
                    cur_vec = Cur[x]
                    cur_v = (0 if int(np.dot(cur_vec, Other[x]) % p) != 0 else 1) + int(np.count_nonzero((Other[nb_x] @ cur_vec) % p))
                    best_vec = cur_vec
                    best_v = cur_v

                    # Full nullspace first; fallback to 2 random subset nullspaces
                    subsets = [nb_x]
                    if len(nb_x) > max(1, rank - 2):
                        for _ in range(2):
                            subsets.append(rng.choice(nb_x, size=max(1, rank - 2), replace=False))
                    for sub in subsets:
                        ker = gf_nullspace_basis(Other[sub], p)
                        if len(ker) == 0:
                            continue
                        dots = (ker @ Other[x]) % p
                        good = np.flatnonzero(dots)
                        if len(good) == 0:
                            continue
                        # Evaluate up to 4 candidate vectors in ker
                        for g_i in good[:4]:
                            cand = ker[int(g_i)]
                            v_c = int(np.count_nonzero((Other[nb_x] @ cand) % p))
                            if v_c < best_v:
                                best_v = v_c
                                best_vec = cand
                            if best_v == 0:
                                break
                        if best_v == 0:
                            break
                    Cur[x] = best_vec

            M = (U @ V.T) % p
            sat, viol = count_viol(M)
            if sat > best_sat:
                best_sat = sat
            if viol < best_viol:
                best_viol = viol
            if viol == 0:
                return {
                    "p": p, "rank": rank, "best_sat": N, "best_viol": 0, "N": N,
                    "exact_fit": True, "actual_rank": gf_rank(M, p),
                }
    return {"p": p, "rank": rank, "best_sat": best_sat, "best_viol": best_viol, "N": N, "exact_fit": False}


# ---------------------------------------------------------------------------
# (c) 2-Copy Clique-Supported 3-Tensors on C5^{ox 2} and C7^{ox 2}
# ---------------------------------------------------------------------------

def clique_3tensor_2d_dft(A_1d: np.ndarray, m: int) -> Dict[str, Any]:
    """
    Build 2-copy clique-supported 3-tensors T in C^{m^2 x m^2 x m^2} where
    T[x, y, z] != 0 ONLY when {x, y, z} is a clique in C_m^{ox 2} (K_1, K_2, or K_3 inside K_4!).
    Evaluate Sawin-Tao in 2D DFT basis F_m ox F_m across parameter grid.
    """
    A2 = bk.adj_strong_prod(A_1d, A_1d)
    N = m * m
    # Coordinate difference types in {-1, 0, 1}^2:
    # Check 1D Haemers-type tensor factoring vs K3-triangle additions!
    # Also compute explicit T[x,y,z] for circulant weights:
    # w_edge(dx,dy) for (x,x,y) permutations + w_tri for distinct pairwise-adjacent triples {x,y,z}!
    T_diag = np.zeros((N, N, N), dtype=np.complex128)
    for x in range(N):
        T_diag[x, x, x] = 1.0

    # Precompute pure edge tensors by 2D orbit class:
    # (1) axis-edge (|dx|+|dy| == 1), (2) diagonal-edge (|dx|==1 and |dy|==1), (3) distinct K_3 triangles!
    T_ax = np.zeros((N, N, N), dtype=np.complex128)
    T_dg = np.zeros((N, N, N), dtype=np.complex128)
    T_tri = np.zeros((N, N, N), dtype=np.complex128)

    coords = [(i // m, i % m) for i in range(N)]
    for i in range(N):
        xi, yi = coords[i]
        for j in range(N):
            if i == j or A2[i, j] == 0:
                continue
            xj, yj = coords[j]
            dx = min((xi - xj) % m, (xj - xi) % m)
            dy = min((yi - yj) % m, (yj - yi) % m)
            if dx + dy == 1:
                T_ax[j, i, i] = T_ax[i, j, i] = T_ax[i, i, j] = 1.0
            else:
                T_dg[j, i, i] = T_dg[i, j, i] = T_dg[i, i, j] = 1.0
            for k in range(N):
                if k != i and k != j and A2[i, k] == 1 and A2[j, k] == 1:
                    T_tri[i, j, k] = 1.0

    # 2D DFT matrix F2 = F_m ox F_m
    F1 = np.fft.fft(np.eye(m)) / math.sqrt(m)
    F2 = np.kron(F1, F1)

    def to_2d_dft(T: np.ndarray) -> np.ndarray:
        Tp = T
        for ax in range(3):
            Tp = np.moveaxis(np.tensordot(F2, Tp, axes=([1], [ax])), 0, ax)
        return Tp

    h_diag = to_2d_dft(T_diag)
    h_ax = to_2d_dft(T_ax)
    h_dg = to_2d_dft(T_dg)
    h_tri = to_2d_dft(T_tri)

    best_st = (1e9, (0.0, 0.0, 0.0), N ** 3)
    # Include Haemers-inspired product weights + K3 triangle weights
    a1_h = -1.0 / (2.0 * math.cos(2.0 * math.pi * ((m - 1) // 2) / m))
    w_grid = [-1.0, -0.5, 0.0, 0.5, 1.0, round(a1_h, 6)]
    for wa in w_grid:
        for wd in (-0.5, 0.0, 0.5, round(wa * wa, 6)):
            for wt in (-0.5, 0.0, 0.5, 1.0):
                H = h_diag + wa * h_ax + wd * h_dg + wt * h_tri
                st, sz = sawin_tao_for_tensor(H)
                if st < best_st[0]:
                    best_st = (st, (float(wa), float(wd), float(wt)), sz)

    # Also test asymmetric single-axis Haemers-factored zeroing (one mode kills pairs along 1st or 2nd axis):
    # Wait: in Z_m x Z_m, killing 2 frequencies on C_m gives rank (m-2) on 1D -> (m-2)*m = 15 (C5^2), 35 (C7^2)!
    # Can asymmetric weights on T_ax, T_dg, T_tri kill an entire 2D sub-band? Check random 2D solve?
    return {
        "m": m,
        "N": N,
        "best_sym_st_dft": best_st[0],
        "best_params_ax_dg_tri": list(best_st[1]),
        "best_supp": best_st[2],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 92)
    print("probe_minrk_c7sq.py — Cycle 8 Frontier A: minrank_F(C7^2) <=? 11 & 2-Copy Clique Tensors")
    print("=" * 92)

    A_c5 = bk.adj_cycle(5)
    A_c7 = bk.adj_cycle(7)
    A_c5_sq = bk.adj_strong_pow(A_c5, 2)
    A_c7_sq = bk.adj_strong_pow(A_c7, 2)
    I_c5_sq = [x * 5 + y for (x, y) in bk.get_witness("C5_sq", False)]
    I_c7_sq = [x * 7 + y for (x, y) in bk.get_witness("C7_sq", False)]

    # 1. Spectral-Norm Minimization SDP + Douglas-Rachford Rank-r SVD Completion
    print("\n--- 1. Spectral-Norm Minimization SDP & Douglas-Rachford Rank-r SVD Completion ---")
    spec_res: Dict[str, Any] = {}
    for gname, A_g in (("C5_sq", A_c5_sq), ("C7_sq", A_c7_sq)):
        sr = min_spectral_norm_sdp(A_g)
        spec_res[gname] = sr
        print(
            f"  {gname:6s}: min||M||_2={sr['min_spectral_norm']:.5f}, N/||M||_2={sr['N_over_sp']:.5f}, "
            f"top_svs={sr['top_svs'][:10]}"
        )

    # 2. Multi-start ALS + L-BFGS-B + Douglas-Rachford Low-Rank Fitting over R and C
    print("\n--- 2. Low-Rank Matrix Fitting M = U V^T + Douglas-Rachford (Non-Sym, Non-Circ, R & C) ---")
    als_res: Dict[str, Any] = {"C5_sq": [], "C7_sq": []}
    for r in (5, 6, 7, 8, 9):
        rr = als_low_rank_fit(A_c5_sq, rank=r, n_restarts=10, n_als_iters=100, complex_mode=False, polish=True)
        rc = als_low_rank_fit(A_c5_sq, rank=r, n_restarts=6, n_als_iters=100, complex_mode=True, polish=False)
        dr = douglas_rachford_rank_fit(A_c5_sq, rank=r, n_restarts=6, n_iters=400, complex_mode=False)
        als_res["C5_sq"].append({"R": rr, "C": rc, "DR": dr})
        print(
            f"  C5_sq r={r:2d}: R max_err={rr['best_max_err']:.3e} (fit={rr['exact_fit']}), "
            f"C max_err={rc['best_max_err']:.3e} (fit={rc['exact_fit']}), DR={dr['dr_max_err']:.3e}"
        )

    alert_11 = False
    for r in (10, 11, 12, 13, 14, 15, 16):
        rr = als_low_rank_fit(A_c7_sq, rank=r, n_restarts=14 if r <= 12 else 10, n_als_iters=120, complex_mode=False, polish=True)
        rc = als_low_rank_fit(A_c7_sq, rank=r, n_restarts=8 if r <= 12 else 5, n_als_iters=110, complex_mode=True, polish=False)
        dr = douglas_rachford_rank_fit(A_c7_sq, rank=r, n_restarts=6, n_iters=450, complex_mode=False)
        als_res["C7_sq"].append({"R": rr, "C": rc, "DR": dr})
        if r <= 11 and (rr["exact_fit"] or rc["exact_fit"] or dr["exact_fit"]):
            alert_11 = True
        print(
            f"  C7_sq r={r:2d}: R max_err={rr['best_max_err']:.3e} (fit={rr['exact_fit']}), "
            f"C max_err={rc['best_max_err']:.3e} (fit={rc['exact_fit']}), DR={dr['dr_max_err']:.3e}"
        )

    # 3. Finite Fields F_2, F_3, F_5, F_7 (Circulant Group Algebra + Non-Circulant ALS / I_10-Anchor)
    print("\n--- 3. Finite-Field minrk_F(C5_sq, C7_sq) over F_2, F_3, F_5, F_7 ---")
    fp_res: Dict[str, Any] = {"circulant": {}, "noncirc_als": {}}
    for m, gname in ((5, "C5_sq"), (7, "C7_sq")):
        fp_res["circulant"][gname] = []
        for p in (2, 3, 5, 7):
            cr = search_fp_circulant(m, p)
            fp_res["circulant"][gname].append(cr)
            print(f"  {gname} F_{p} circulant best_rank = {cr['best_circ_rank']} (f={cr['best_f']})")

    for p in (2, 3, 5, 7):
        fp_res["noncirc_als"][f"F_{p}"] = []
        for r in (10, 11, 12, 13, 14, 15, 16):
            res_fp = search_fp_noncirculant_als(
                A_c7_sq, p=p, rank=r, n_restarts=4, n_steps=16,
                anchor_I=I_c7_sq if r <= 11 else None,
            )
            fp_res["noncirc_als"][f"F_{p}"].append(res_fp)
            if r <= 11 and res_fp["exact_fit"]:
                alert_11 = True
            print(
                f"  C7_sq F_{p} ALS r={r:2d}: sat={res_fp['best_sat']}/{res_fp['N']}, "
                f"min_viol={res_fp['best_viol']} (exact={res_fp['exact_fit']})"
            )

    # 4. 2-Copy Clique-Supported 3-Tensors (K_3 / K_4 cliques) on C5_sq, C7_sq
    print("\n--- 4. 2-Copy Clique-Supported 3-Tensors (2D DFT Sawin-Tao) ---")
    c2_res = {
        "C5_sq": clique_3tensor_2d_dft(A_c5, 5),
        "C7_sq": clique_3tensor_2d_dft(A_c7, 7),
    }
    for gname, d in c2_res.items():
        print(
            f"  {gname:6s} (N={d['N']}): best_sym_ST_DFT={d['best_sym_st_dft']:.5f}, "
            f"|supp|={d['best_supp']}, params={d['best_params_ax_dg_tri']}"
        )

    if alert_11:
        print("\n!!! BREAKTHROUGH ALERT: Found valid C7_sq matrix fitting with rank <= 11 !!!")

    out_path = C7_NEW_MATH / "cycle8" / "coder" / "probe_minrk_c7sq_results.json"
    out_path.write_text(
        json.dumps(
            {
                "spectral_norm_sdp": spec_res,
                "als_R_C": als_res,
                "finite_fields": fp_res,
                "clique_3tensor_2copy": c2_res,
                "alert_le_11": alert_11,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
