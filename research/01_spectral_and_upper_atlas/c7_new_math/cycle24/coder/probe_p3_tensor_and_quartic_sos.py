#!/usr/bin/env python3
"""
probe_p3_tensor_and_quartic_sos.py — Cycle 24 `@lab-coder` Probe 1 (Targets A & B)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Target A (`M24-A1` Fixed Labeled Spanning-Tree P_3 = (1-2-3) Tensor Spectrum):
   - Circulant + Lovasz-nullified + asymmetric/W-degeneration T in T_{P_3}(G) on
     C5, C7, C7_compl, Haemers27.
   - Clipped log-scaling [-8, 8] optimization for lower bound on F_{(1/3,1/3,1/3)}(T),
     plus exact sparse-support upper bound rho_theta(supp(g . T)) in standard & DFT bases.
   - Decisive C_5 Prison-Break Litmus Test (vs 2.5 = H_f^C(C_5)).
2. Target B (`M24-B1` Non-PSD Motzkin-Straus Homotopy & Parrilo K^(1) SOS):
   - Exact gamma_1(B(c))^{-1} across c in [c_lov, 1] on C5, C7, C7_compl (all 2^N supports),
     plus gamma_2(B(c))^{-1} on C5_sq, C7_sq and exact/numerical right-derivatives at c_lov^+.
   - Exact Parrilo K^(1) LMI inner bounds (`Clarabel`) across c in [c_lov, 1] on C5, C7,
     C7_compl, plus Cayley-reduced K^(1) at c=1 and c=0.8 on C5_sq, C7_sq (G3 test).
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
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle24" / "coder" / "probe_p3_tensor_and_quartic_sos_results.json"

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Part A: Fixed Labeled Spanning-Tree T_{P_3} Spectrum (F_theta & rho_theta)
# ---------------------------------------------------------------------------

def p3_support_mask(A: np.ndarray) -> np.ndarray:
    """Exact boolean support of T_{P_3}(G): (i ~_eq j) and (j ~_eq k)."""
    N = len(A)
    A_eq = (A + np.eye(N, dtype=int)) > 0
    return A_eq[:, :, None] & A_eq[None, :, :]


def support_functional_rho_theta(T: np.ndarray, tol: float = 1e-9) -> Tuple[float, int]:
    """
    Compute exact symmetric Strassen support functional rho_{(1/3,1/3,1/3)}(supp(T))
    via pure-NumPy Frank-Wolfe concave maximization over Delta(Phi):
      max_{P in Delta(Phi)} exp( (H(P_1) + H(P_2) + H(P_3)) / 3 ).
    Returns exact concave upper bound (f(p) + duality_gap) -> valid sound upper bound.
    """
    nz = np.argwhere(np.abs(T) > tol)
    m_nnz = len(nz)
    N = T.shape[0]
    if m_nnz == 0:
        return 0.0, 0
    i_idx, j_idx, k_idx = nz[:, 0], nz[:, 1], nz[:, 2]
    p = np.full(m_nnz, 1.0 / float(m_nnz), dtype=float)

    def marginals(pv: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        return (
            np.bincount(i_idx, weights=pv, minlength=N),
            np.bincount(j_idx, weights=pv, minlength=N),
            np.bincount(k_idx, weights=pv, minlength=N),
        )

    def obj_fn(P1: np.ndarray, P2: np.ndarray, P3: np.ndarray) -> float:
        s = 0.0
        for Pr in (P1, P2, P3):
            pos = Pr[Pr > 1e-18]
            s -= float(np.sum(pos * np.log(pos)))
        return s / 3.0

    P1, P2, P3 = marginals(p)
    best_ub = 1e9
    best_lb = obj_fn(P1, P2, P3)
    for it in range(250):
        # Gradient wrt p_e: -(log P1[i] + log P2[j] + log P3[k]) / 3 - 1
        l1 = np.log(np.maximum(P1[i_idx], 1e-18))
        l2 = np.log(np.maximum(P2[j_idx], 1e-18))
        l3 = np.log(np.maximum(P3[k_idx], 1e-18))
        g = -(l1 + l2 + l3) / 3.0
        cur_val = obj_fn(P1, P2, P3)
        best_lb = max(best_lb, cur_val)
        v_star = int(np.argmax(g))
        gap = float(g[v_star] - float(np.dot(p, g)))
        best_ub = min(best_ub, cur_val + max(0.0, gap))
        if gap < 1e-8:
            break
        # Step toward e_{v_star} via exact golden-section / backtracking line search
        Q1 = np.zeros(N, dtype=float)
        Q2 = np.zeros(N, dtype=float)
        Q3 = np.zeros(N, dtype=float)
        Q1[i_idx[v_star]] = 1.0
        Q2[j_idx[v_star]] = 1.0
        Q3[k_idx[v_star]] = 1.0
        # Test small grid of step sizes around 2/(it+2)
        best_a = 0.0
        best_f = cur_val
        cand_a = [2.0 / float(it + 2), 1.0 / float(it + 2), 0.5 / float(it + 2), 0.25, 0.05]
        for a in cand_a:
            if a <= 0.0 or a > 1.0:
                continue
            fv = obj_fn((1.0 - a) * P1 + a * Q1, (1.0 - a) * P2 + a * Q2, (1.0 - a) * P3 + a * Q3)
            if fv > best_f:
                best_f = fv
                best_a = a
        if best_a == 0.0:
            best_a = 1.0 / float(it + 4)
        p = (1.0 - best_a) * p
        p[v_star] += best_a
        P1, P2, P3 = marginals(p)

    return float(np.exp(best_ub)), int(m_nnz)


def _tensor_entropic_mean(Tp: np.ndarray) -> float:
    nrm = float(np.linalg.norm(Tp))
    if nrm < 1e-30:
        return 1.0
    Tp = Tp / nrm
    rho1 = np.einsum("abc,dbc->ad", Tp, np.conj(Tp))
    rho2 = np.einsum("abc,adc->bd", Tp, np.conj(Tp))
    rho3 = np.einsum("abc,abd->cd", Tp, np.conj(Tp))
    ent_sum = 0.0
    for rho in (rho1, rho2, rho3):
        eigs = np.linalg.eigvalsh(0.5 * (rho + np.conj(rho.T)))
        eigs = eigs[eigs > 1e-15]
        ent_sum += float(-np.sum(eigs * np.log(eigs)))
    return float(np.exp(ent_sum / 3.0))


def eval_quantum_entropy_f_theta(T: np.ndarray, params: np.ndarray, n_dim: int) -> float:
    """
    Evaluate exp((S(rho_1) + S(rho_2) + S(rho_3))/3) for normalized (A x B x C) T,
    with log-singular-values clipped to [-8.0, 8.0] for numerical stability.
    """
    sz = n_dim * n_dim
    mats: List[np.ndarray] = []
    for r in range(3):
        X = params[r * sz : (r + 1) * sz].reshape(n_dim, n_dim)
        U, s, Vt = np.linalg.svd(X, full_matrices=False)
        log_s = np.clip(np.log(np.maximum(s, 1e-12)), -8.0, 8.0)
        mats.append((U * np.exp(log_s)[None, :]) @ Vt)
    A_m, B_m, C_m = mats
    Tp = np.einsum("ai,bj,ck,ijk->abc", A_m, B_m, C_m, T, optimize=True)
    return _tensor_entropic_mean(Tp)


def eval_diag_scaling_f_theta(T: np.ndarray, log_d: np.ndarray, n_dim: int) -> float:
    """Fast clipped [-8, 8] diagonal scaling lower bound on F_theta(T)."""
    d_clip = np.clip(log_d, -8.0, 8.0)
    a = np.exp(d_clip[:n_dim])
    b = np.exp(d_clip[n_dim : 2 * n_dim])
    c = np.exp(d_clip[2 * n_dim :])
    Tp = T * a[:, None, None] * b[None, :, None] * c[None, None, :]
    return _tensor_entropic_mean(Tp)


def maximize_f_theta_clipped(T: np.ndarray, n_restarts: int = 2, seed: int = 24) -> float:
    """Lower bound on F_{(1/3,1/3,1/3)}(T) = sup_{(A,B,C) in GL_N^3} via clipped [-8,8] optimization."""
    N = T.shape[0]
    rng = np.random.default_rng(seed)
    best = _tensor_entropic_mean(T)

    # 1. Fast clipped [-8, 8] diagonal scaling search (works cleanly even for N=27)
    for d0 in (np.zeros(3 * N), rng.normal(scale=0.8, size=3 * N)):
        res_d = minimize(
            lambda d: -eval_diag_scaling_f_theta(T, d, N),
            d0,
            method="L-BFGS-B",
            bounds=[(-8.0, 8.0)] * (3 * N),
            options={"maxiter": 40, "maxfun": 800, "ftol": 1e-7},
        )
        best = max(best, float(-res_d.fun))

    # 2. Full GL_N^3 (clipped SVD [-8, 8]) search for N <= 7
    if N <= 7:
        id_vec = np.concatenate([np.eye(N).ravel() for _ in range(3)])
        starts = [id_vec]
        for r_i in range(n_restarts):
            scale = 0.2 if r_i == 0 else 0.5
            starts.append(id_vec + scale * rng.normal(size=3 * N * N))
        for x0 in starts:
            res = minimize(
                lambda x: -eval_quantum_entropy_f_theta(T, x, N),
                x0,
                method="L-BFGS-B",
                options={"maxiter": 25, "maxfun": 1600, "ftol": 1e-6},
            )
            best = max(best, float(-res.fun))
    return best


def build_p3_tensor_family(name: str, A: np.ndarray) -> List[Tuple[str, np.ndarray]]:
    """Construct diverse T in T_{P_3}(G): uniform, Lovasz-nullified circulant, asymmetric W-limit, and low-norm tuned."""
    N = len(A)
    mask = p3_support_mask(A)
    tensors: List[Tuple[str, np.ndarray]] = []

    # 1. Uniform P3 tensor
    T_unif = mask.astype(float)
    tensors.append(("uniform_P3", T_unif))

    # 2. Lovasz-weighted separable P3: T_{ijk} = M_{ij} M_{jk} where M = I + c_lov * A
    eigs = np.linalg.eigvalsh(A.astype(float))
    c_lov = -1.0 / float(np.min(eigs))
    M_lov = np.eye(N) + c_lov * A.astype(float)
    T_lov = np.einsum("ij,jk->ijk", M_lov, M_lov) * mask
    np.fill_diagonal(T_lov[:, 0, :], 0.0) if False else None
    for i in range(N):
        T_lov[i, i, i] = 1.0
    tensors.append(("lovasz_M_ij_M_jk", T_lov))

    # 3. Asymmetric W-degeneration style: break forward/backward edge weights (i->j weight a, j->k weight b, eps=0.05)
    eps = 0.05
    T_asym = np.zeros((N, N, N), dtype=float)
    for i in range(N):
        T_asym[i, i, i] = 1.0
        for j in range(N):
            if i != j and A[i, j] == 1:
                T_asym[i, j, j] = eps
                T_asym[j, j, i] = -eps
                T_asym[j, i, j] = eps
        # Also include pure i<j<k directed 3-paths
        for j in range(N):
            if i != j and A[i, j] == 1:
                for k in range(N):
                    if k != j and k != i and A[j, k] == 1 and i < k:
                        T_asym[i, j, k] = eps * eps
    tensors.append(("asymmetric_W_like", T_asym))

    # 4. Sparse oriented spanning P3 (only forward cyclic edge on i->j and backward/forward on j->k)
    T_dir = np.zeros((N, N, N), dtype=float)
    for j in range(N):
        T_dir[j, j, j] = 1.0
        nbrs = np.flatnonzero(A[j])
        if len(nbrs) >= 1:
            half = nbrs[: max(1, len(nbrs) // 2)]
            for i in half:
                T_dir[i, j, j] = 1.0
                for k in half:
                    T_dir[i, j, k] = 1.0
    tensors.append(("sparse_half_nbr_P3", T_dir))

    return tensors


def run_part_a_p3_tensors() -> Dict[str, Any]:
    G = bk.build_standard_graphs()
    results: Dict[str, Any] = {}
    for name in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G[name]
        N = len(A)
        tlist = build_p3_tensor_family(name, A)
        rows = []
        # Precompute unitary DFT matrix for circulant graphs
        F_dft = np.fft.fft(np.eye(N)) / np.sqrt(float(N))
        for tname, T in tlist:
            t_start = time.perf_counter()
            # Assert valid T_{P_3}(G): diag == 1 and zero outside mask
            assert np.allclose(np.array([T[i, i, i] for i in range(N)]), 1.0)
            assert np.max(np.abs(T[~p3_support_mask(A)])) < 1e-12
            f_lb = maximize_f_theta_clipped(T, n_restarts=(2 if N <= 7 else 0), seed=24)
            rho_std, nnz_std = support_functional_rho_theta(T)
            if name != "Haemers27":
                T_dft = np.einsum("ai,bj,ck,ijk->abc", F_dft, np.conj(F_dft), F_dft, T, optimize=True)
                rho_dft, nnz_dft = support_functional_rho_theta(T_dft)
            else:
                rho_dft, nnz_dft = rho_std, nnz_std
            rows.append({
                "tensor_name": tname,
                "F_theta_lb": round(f_lb, 6),
                "rho_theta_std": round(rho_std, 6),
                "nnz_std": nnz_std,
                "rho_theta_dft": round(rho_dft, 6),
                "nnz_dft": nnz_dft,
                "time_s": round(time.perf_counter() - t_start, 3),
            })

        # Also adversarial search on C5 (trying to push F_theta(T) below 2.5 on T in T_{P_3}(C5))
        adv_min_f = None
        if name == "C5":
            mask = p3_support_mask(A)
            # Free entries: off-diagonal indices in mask
            free_idx = np.argwhere(mask)
            keep = ~((free_idx[:, 0] == free_idx[:, 1]) & (free_idx[:, 1] == free_idx[:, 2]))
            free_idx = free_idx[keep]  # 40 free entries on C5!
            rng = np.random.default_rng(240)
            best_adv = 1e9
            for trial in range(6):
                # Random sparse/low-rank initializations
                w = rng.normal(scale=0.3, size=len(free_idx))
                if trial == 0:
                    w[:] = 0.0
                elif trial == 1:
                    w = rng.uniform(-0.2, 0.2, size=len(free_idx))
                T_cur = np.zeros((N, N, N), dtype=float)
                for i in range(N):
                    T_cur[i, i, i] = 1.0
                T_cur[free_idx[:, 0], free_idx[:, 1], free_idx[:, 2]] = w
                f_val = maximize_f_theta_clipped(T_cur, n_restarts=1, seed=24 + trial)
                if f_val < best_adv:
                    best_adv = f_val
            adv_min_f = round(best_adv, 6)

        results[name] = {
            "N": int(N),
            "rows": rows,
            "adv_min_F_theta_lb": adv_min_f,
        }
    return results


# ---------------------------------------------------------------------------
# Part B: Non-PSD Motzkin-Straus Homotopy & Parrilo K^(1) SOS (`Clarabel`)
# ---------------------------------------------------------------------------

def exact_gamma_small(B: np.ndarray) -> float:
    """Exact global min_{x in Delta_N} x^T B x for N <= 10 by checking all 2^N - 1 support subsets."""
    N = len(B)
    best = float(np.min(np.diag(B)))
    for mask in range(1, 1 << N):
        idx = [i for i in range(N) if (mask >> i) & 1]
        if len(idx) == 1:
            v = float(B[idx[0], idx[0]])
            if v < best:
                best = v
            continue
        Bs = B[np.ix_(idx, idx)]
        # Solve Bs @ y = 1 (check positivity and PSD on tangent subspace sum(y)=0)
        try:
            y = np.linalg.solve(Bs, np.ones(len(idx)))
        except np.linalg.LinAlgError:
            continue
        if np.all(y >= -1e-12):
            s = float(np.sum(y))
            if s > 1e-12:
                val = 1.0 / s
                if val < best:
                    best = val
    return best


def approx_gamma_product(B: np.ndarray, n_starts: int = 35, seed: int = 24) -> float:
    """High-accuracy multi-start + symmetric/MIS seeded min_{x in Delta_N} x^T B x for N=25, 49."""
    N = len(B)
    rng = np.random.default_rng(seed)

    def solve_from_x0(x0: np.ndarray) -> float:
        # Mirror-descent / Frank-Wolfe + SLSQP polish on simplex
        x = x0 / np.sum(x0)
        # Replicator dynamics / multiplicative weights first (monotone when x^T B x is minimized)
        for step in range(80):
            g = B @ x
            lr = 0.4 / (1.0 + 0.05 * step)
            x = x * np.exp(-lr * (g - np.min(g)))
            x = x / np.sum(x)
        res = minimize(
            lambda z: float(z @ (B @ z)),
            x,
            method="SLSQP",
            bounds=[(0.0, 1.0)] * N,
            constraints={"type": "eq", "fun": lambda z: float(np.sum(z) - 1.0)},
            options={"maxiter": 120, "ftol": 1e-11},
        )
        return float(res.fun)

    best = float(np.ones(N) @ (B @ np.ones(N)) / (N * N))
    # Seed 1: uniform + negative eigenvector perturbation
    evals, evecs = np.linalg.eigh(B)
    v_min = evecs[:, 0]
    for sgn in (1.0, -1.0):
        x_pert = np.maximum(1e-6, 1.0 / N + sgn * 0.5 / N * (v_min / np.max(np.abs(v_min))))
        best = min(best, solve_from_x0(x_pert))
    # Seed 2: independent set indicators if known
    for _ in range(n_starts):
        x0 = rng.dirichlet(np.ones(N) * 0.7)
        best = min(best, solve_from_x0(x0))
    return best


def solve_parrilo_k1_cayley(B: np.ndarray) -> float:
    """
    Exact Cayley-symmetrized Parrilo K^(1) SOS bound on min_{x in Delta} x^T B x:
      max t  s.t.  B - t J in K^(1)_N
    Returns reciprocal 1/t (an upper bound on gamma(B)^{-1}, >= alpha(G)).
    Valid for any vertex-transitive symmetric circulant/Cayley matrix B on Z_N or Z_m^2.
    """
    N = len(B)
    # Build group addition/subtraction map: if N in {5, 7}, Z_N; if N in {25, 49}, Z_m^2
    if N in (5, 7):
        sub_fn = lambda a, b: (a - b) % N
    elif N in (25, 49):
        m = 5 if N == 25 else 7
        def sub_fn(a: int, b: int) -> int:
            ax, ay = divmod(a, m)
            bx, by = divmod(b, m)
            return ((ax - bx) % m) * m + ((ay - by) % m)
    else:
        raise ValueError(N)

    t = cp.Variable()
    S = cp.Variable((N, N), symmetric=True)
    M_0 = B[0, :] - t
    cons: List[Any] = [S >> 0, S[0, 0] == B[0, 0] - t]
    for j in range(1, N):
        mj = sub_fn(0, j)  # -j
        cons.append(2.0 * S[0, j] + S[mj, mj] == (B[0, 0] - t) + 2.0 * (B[0, j] - t))

    # Vectorize triple inequality constraints S[j,k] + S[-j, k-j] + S[-k, j-k] <= M[j,k] + M[0,j] + M[0,k]
    # Build sparse selector or index lists for fast canonicalization
    idx_jk = []
    idx_j2 = []
    idx_k2 = []
    rhs_const = []
    for j in range(1, N):
        mj = sub_fn(0, j)
        for k in range(j + 1, N):
            mk = sub_fn(0, k)
            kj = sub_fn(k, j)
            jk_rev = sub_fn(j, k)
            idx_jk.append((j, k))
            idx_j2.append((mj, kj))
            idx_k2.append((mk, jk_rev))
            rhs_const.append(float(B[j, k] + B[0, j] + B[0, k]))

    r1 = np.array([a for a, _ in idx_jk])
    c1 = np.array([b for _, b in idx_jk])
    r2 = np.array([a for a, _ in idx_j2])
    c2 = np.array([b for _, b in idx_j2])
    r3 = np.array([a for a, _ in idx_k2])
    c3 = np.array([b for _, b in idx_k2])
    cons.append(S[r1, c1] + S[r2, c2] + S[r3, c3] <= np.array(rhs_const) - 3.0 * t)

    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"K^(1) Clarabel status: {prob.status}"
    return 1.0 / float(prob.value)


def run_part_b_motzkin_straus_homotopy() -> Dict[str, Any]:
    G = bk.build_standard_graphs()
    out: Dict[str, Any] = {}

    for name, exact_mode in (("C5", True), ("C7", True), ("C7_compl", True), ("C5_sq", False), ("C7_sq", False)):
        A = G[name].astype(float)
        N = len(A)
        evals, evecs = np.linalg.eigh(A)
        lam_min = float(evals[0])
        k_deg = float(np.sum(A[0]))
        c_lov = -1.0 / lam_min
        c_grid = np.linspace(c_lov, 1.0, 9 if exact_mode else 7)
        # Insert c_lov + 1e-4 for numerical right-derivative check
        c_list = [float(c_grid[0]), float(c_lov + 1e-4)] + [float(x) for x in c_grid[1:]]

        # Analytical right derivative of gamma_1(B(c))^{-1} at c_lov^+ along 1/N + delta * v_min:
        # Find best direction in min-eigenspace (for C5, C7 it is 2D cos/sin)
        v0 = evecs[:, 0]
        delta_max = float((1.0 / N) / max(1e-12, -float(np.min(v0))))
        # Check -v0 too (sign flip might allow larger delta_max!)
        delta_max = max(delta_max, float((1.0 / N) / max(1e-12, -float(np.min(-v0)))))
        gamma_c_lov = (1.0 + c_lov * k_deg) / float(N)
        slope_analytic_min_eig = -(gamma_c_lov ** -2) * (k_deg / float(N) - abs(lam_min) * (delta_max ** 2))

        curve = []
        for c_val in c_list:
            B = np.eye(N) + c_val * A
            gam = exact_gamma_small(B) if exact_mode else approx_gamma_product(B)
            gam_inv = 1.0 / gam
            k1_inv = None
            if exact_mode or abs(c_val - c_lov) < 1e-9 or abs(c_val - 1.0) < 1e-9 or abs(c_val - c_grid[len(c_grid) // 2]) < 1e-9:
                k1_inv = solve_parrilo_k1_cayley(B)
            curve.append({
                "c": round(c_val, 6),
                "gamma_inv": round(gam_inv, 6),
                "k1_sos_inv": round(k1_inv, 6) if k1_inv is not None else None,
            })

        num_right_deriv = (curve[1]["gamma_inv"] - curve[0]["gamma_inv"]) / 1e-4
        out[name] = {
            "N": int(N),
            "c_lov": round(c_lov, 6),
            "gamma_inv_at_clov": curve[0]["gamma_inv"],
            "gamma_inv_at_1": curve[-1]["gamma_inv"],
            "k1_at_1": curve[-1]["k1_sos_inv"],
            "num_right_deriv_clov": round(num_right_deriv, 4),
            "analytic_1mode_slope_clov": round(slope_analytic_min_eig, 4),
            "curve": curve,
        }

    # Explicit G3 tensor-stability test of K^(1) at c=1 and c=0.8 (on C5 vs C5_sq, C7 vs C7_sq)
    g3_tests = {}
    for base, sq in (("C5", "C5_sq"), ("C7", "C7_sq")):
        A_b, A_s = G[base].astype(float), G[sq].astype(float)
        lam_b = float(np.min(np.linalg.eigvalsh(A_b)))
        c_lov_b = -1.0 / lam_b
        # Notice B_base(c)^{ox 2} = (I + c A_b)^{ox 2} != I + c A_sq! Compare BOTH B_base(c)^{ox 2} and B_sq(c)!
        for c_test_label, c_val in (("c_0.80", 0.80), ("c_1.00", 1.0)):
            B1 = np.eye(len(A_b)) + c_val * A_b
            B2_kron = np.kron(B1, B1)
            k1_b = solve_parrilo_k1_cayley(B1)
            k1_kron = solve_parrilo_k1_cayley(B2_kron)
            gam2_kron = approx_gamma_product(B2_kron)
            g3_tests[f"{sq}_{c_test_label}_kron"] = {
                "c": c_val,
                "k1_base": round(k1_b, 6),
                "k1_base_sq": round(k1_b ** 2, 6),
                "k1_B_kron_B": round(k1_kron, 6),
                "gamma_inv_B_kron_B": round(1.0 / gam2_kron, 6),
                "k1_exceeds_sq": bool(k1_kron > (k1_b ** 2) + 1e-5),
            }
    out["g3_kron_stability"] = g3_tests
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("probe_p3_tensor_and_quartic_sos.py — Cycle 24 Targets A & B")

    print("\n--- Part A: Fixed Labeled Spanning-Tree T_{P_3}(G) Spectrum (M24-A1) ---")
    part_a = run_part_a_p3_tensors()
    for nm, info in part_a.items():
        print(f"  [{nm}] (N={info['N']}) adv_min_F_theta_lb={info['adv_min_F_theta_lb']}")
        for r in info["rows"]:
            print(
                f"    {r['tensor_name']:18s}: F_theta>={r['F_theta_lb']:.4f}, "
                f"rho_std={r['rho_theta_std']:.4f} (nnz={r['nnz_std']:3d}), "
                f"rho_dft={r['rho_theta_dft']:.4f} (nnz={r['nnz_dft']:3d}) [{r['time_s']}s]"
            )

    print("\n--- Part B: Non-PSD Motzkin-Straus Homotopy & Parrilo K^(1) SOS (M24-B1) ---")
    part_b = run_part_b_motzkin_straus_homotopy()
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        r = part_b[nm]
        print(
            f"  {nm:9s}: c_lov={r['c_lov']:.4f}, g(c_lov)^-1={r['gamma_inv_at_clov']:.6f}, "
            f"g(1)^-1={r['gamma_inv_at_1']:.6f}, K1(1)={r['k1_at_1']:.6f}, "
            f"right_deriv={r['num_right_deriv_clov']:+.4f}"
        )
    print("  [K^(1) Kronecker Tensor Stability B(c)^{ox 2}]:")
    for k, gt in part_b["g3_kron_stability"].items():
        print(
            f"    {k:18s}: K1(base)^2={gt['k1_base_sq']:.6f}, "
            f"K1(B ox B)={gt['k1_B_kron_B']:.6f}, g(B ox B)^-1={gt['gamma_inv_B_kron_B']:.6f}, "
            f"exceeds_sq={gt['k1_exceeds_sq']}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_p3_tensor_and_quartic_sos.py",
        "elapsed_s": round(elapsed, 3),
        "part_a_p3_tensors": part_a,
        "part_b_motzkin_straus": part_b,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
