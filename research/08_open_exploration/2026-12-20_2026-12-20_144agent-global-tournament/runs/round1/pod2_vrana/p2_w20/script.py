#!/usr/bin/env python3
"""
p2_w20 canonical verification script:
Grothendieck / gamma_2 factorization norm and asymmetric (p,q)-gamma_2 variants
on fitting and co-fitting matrices of {K2, Kbar_2, Kbar_3, Kbar_4, P6, C5, C7, Cbar7}
and strong products {C5_sq, C7_sq, C7_x_Cbar7}.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7

HERE = Path(__file__).resolve().parent


def adj_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)


def adj_k(m: int) -> np.ndarray:
    return np.ones((m, m), dtype=int) - np.eye(m, dtype=int)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)


def build_graphs() -> Dict[str, np.ndarray]:
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_complement(C7)
    return {
        "K2": adj_k(2),
        "Kbar_2": adj_kbar(2),
        "Kbar_3": adj_kbar(3),
        "Kbar_4": adj_kbar(4),
        "P6": adj_path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }


def _block_psd(X, M, Y):
    return cp.bmat([[X, M], [M.T, Y]]) >> 0


def _solve(prob: cp.Problem, tol: float = 1e-8) -> float:
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"CLARABEL failed with status={prob.status}")
    return float(prob.value)


# ---------------------------------------------------------------------------
# Basic exact gamma_2, gamma_2*, ||.||_{inf->1}, and Lovasz vartheta
# ---------------------------------------------------------------------------
def gamma2_primal(M: np.ndarray, tol: float = 1e-8) -> float:
    m, n = M.shape
    X = cp.Variable((m, m), symmetric=True)
    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    return _solve(cp.Problem(cp.Minimize(t), [_block_psd(X, M, Y), cp.diag(X) <= t, cp.diag(Y) <= t]), tol=tol)


def gamma2_dual(M: np.ndarray, tol: float = 1e-8) -> float:
    m, n = M.shape
    U = cp.Variable((m, n))
    u = cp.Variable(m, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    cons = [_block_psd(cp.diag(u), -U, cp.diag(v)), cp.sum(u) + cp.sum(v) == 2.0]
    return _solve(cp.Problem(cp.Maximize(cp.sum(cp.multiply(M, U))), cons), tol=tol)


def gamma2_star(M: np.ndarray, tol: float = 1e-8) -> float:
    m, n = M.shape
    u = cp.Variable(m, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    return _solve(cp.Problem(cp.Minimize(0.5 * (cp.sum(u) + cp.sum(v))), [_block_psd(cp.diag(u), M, cp.diag(v))]), tol=tol)


def norm_inf_to_1_exact(M: np.ndarray) -> float:
    m, _ = M.shape
    best = 0.0
    for mask in range(1 << m):
        x = np.array([1.0 if (mask >> i) & 1 else -1.0 for i in range(m)])
        y = np.sign(x @ M)
        y[y == 0.0] = 1.0
        best = max(best, float(x @ M @ y))
    return best


def vartheta_primal(A: np.ndarray, tol: float = 1e-7) -> Tuple[float, np.ndarray]:
    """True Lovasz vartheta(G) = max { 1^T B 1 : B >> 0, Tr(B) = 1, B|_E = 0 }."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1.0]
    edges = np.argwhere(np.triu(A, 1))
    if len(edges) > 0:
        cons.append(B[edges[:, 0], edges[:, 1]] == 0.0)
    val = _solve(cp.Problem(cp.Maximize(cp.sum(B)), cons), tol=tol)
    return val, np.asarray(B.value, dtype=float)


def vartheta_prime(A: np.ndarray, tol: float = 1e-7) -> float:
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, B >= 0, cp.trace(B) == 1.0]
    edges = np.argwhere(np.triu(A, 1))
    if len(edges) > 0:
        cons.append(B[edges[:, 0], edges[:, 1]] == 0.0)
    return _solve(cp.Problem(cp.Maximize(cp.sum(B)), cons), tol=tol)


# ---------------------------------------------------------------------------
# Exact abelian DFT reduction for Cayley graphs
# ---------------------------------------------------------------------------
def _cayley_spec(name: str):
    if name == "Kbar_2":
        return (2,), lambda g: False
    if name == "Kbar_3":
        return (3,), lambda g: False
    if name == "Kbar_4":
        return (4,), lambda g: False
    if name == "K2":
        return (2,), lambda g: g[0] == 1
    if name == "C5":
        return (5,), lambda g: g[0] in (1, 4)
    if name == "C7":
        return (7,), lambda g: g[0] in (1, 6)
    if name == "Cbar7":
        return (7,), lambda g: g[0] in (2, 3, 4, 5)
    if name == "C5_sq":
        return (5, 5), lambda g: (g[0] in (0, 1, 4)) and (g[1] in (0, 1, 4)) and g != (0, 0)
    if name == "C7_sq":
        return (7, 7), lambda g: (g[0] in (0, 1, 6)) and (g[1] in (0, 1, 6)) and g != (0, 0)
    if name == "C7_x_Cbar7":
        return (7, 7), lambda g: (g[0] in (0, 1, 6)) and (g[1] in (0, 2, 3, 4, 5)) and g != (0, 0)
    return None


def _group_elements(shape: Tuple[int, ...]) -> List[Tuple[int, ...]]:
    if len(shape) == 1:
        return [(i,) for i in range(shape[0])]
    return [(i, j) for i in range(shape[0]) for j in range(shape[1])]


def _dft_matrix(shape: Tuple[int, ...]) -> np.ndarray:
    elems = _group_elements(shape)
    n = len(elems)
    F = np.zeros((n, n), dtype=complex)
    for r, k in enumerate(elems):
        for c, g in enumerate(elems):
            phase = sum(2.0 * math.pi * k[d] * g[d] / shape[d] for d in range(len(shape)))
            F[r, c] = complex(math.cos(phase), math.sin(phase))
    return F


def cayley_phi_gamma2_gap(name: str, c: float = 1.0, tol: float = 1e-6) -> float:
    """Exact group-algebra reduction of phi_c(G) for Cayley graph G."""
    spec = _cayley_spec(name)
    assert spec is not None
    shape, is_edge = spec
    elems = _group_elements(shape)
    n = len(elems)
    F = _dft_matrix(shape)
    Fr, Fi = np.real(F), np.imag(F)
    neg_idx = [elems.index(tuple((-g[d]) % shape[d] for d in range(len(shape)))) for g in elems]

    t = cp.Variable()
    s = cp.Variable(n)
    x = cp.Variable(n)
    y = cp.Variable(n)
    cons = [s[0] == t, x[0] <= t - 1.0 + c, y[0] <= t - 1.0 + c]
    for i, g in enumerate(elems):
        if i != 0 and not is_edge(g):
            cons.append(s[i] == 0.0)
        if i < neg_idx[i]:
            cons.append(x[i] == x[neg_idx[i]])
            cons.append(y[i] == y[neg_idx[i]])
    sj = s - np.ones(n)
    Xk, Yk = Fr @ x, Fr @ y
    Sr, Si = Fr @ sj, Fi @ sj
    cons += [Xk >= 0, Yk >= 0]
    for k in range(n):
        cons.append(cp.norm(cp.hstack([2.0 * Sr[k], 2.0 * Si[k], Xk[k] - Yk[k]]), 2) <= Xk[k] + Yk[k])
    val = _solve(cp.Problem(cp.Minimize(t), cons), tol=tol)
    return val / (1.0 - 0.5 * c)


def phi_gamma2_gap_full(A: np.ndarray, c: float = 1.0, symmetric: bool = False, tol: float = 1e-6) -> float:
    """Full SDP: phi_c(G) = (1/(1-c/2)) * min { t : exists M fitting G, gamma_2(tM - J) <= t - 1 + c }."""
    n = A.shape[0]
    J = np.ones((n, n))
    t = cp.Variable()
    if symmetric:
        S = cp.Variable((n, n), symmetric=True)
        cons = [cp.diag(S) == t]
        ne = np.argwhere(np.triu(1 - A - np.eye(n, dtype=int), 1))
        if len(ne) > 0:
            cons.append(S[ne[:, 0], ne[:, 1]] == 0.0)
    else:
        S = cp.Variable((n, n))
        cons = [cp.diag(S) == t]
        ne = np.argwhere((1 - A - np.eye(n, dtype=int)) != 0)
        if len(ne) > 0:
            cons.append(S[ne[:, 0], ne[:, 1]] == 0.0)
    X = cp.Variable((n, n), symmetric=True)
    Y = cp.Variable((n, n), symmetric=True)
    cons += [_block_psd(X, S - J, Y), cp.diag(X) <= t - 1.0 + c, cp.diag(Y) <= t - 1.0 + c]
    val = _solve(cp.Problem(cp.Minimize(t), cons), tol=tol)
    return val / (1.0 - 0.5 * c)


def phi_gamma2_gap_dual(A: np.ndarray, c: float = 1.0, tol: float = 1e-7) -> float:
    n = A.shape[0]
    u = cp.Variable(n, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    U = cp.Variable((n, n))
    cons = [_block_psd(cp.diag(u), U, cp.diag(v)), cp.sum(u) + cp.sum(v) + 2.0 * cp.trace(U) == 1.0]
    edges = np.argwhere(A != 0)
    if len(edges) > 0:
        cons.append(U[edges[:, 0], edges[:, 1]] == 0.0)
    obj = 2.0 * cp.sum(U) + (1.0 - c) * (cp.sum(u) + cp.sum(v))
    val = _solve(cp.Problem(cp.Maximize(obj), cons), tol=tol)
    return val / (1.0 - 0.5 * c)


def _pattern_var(A: np.ndarray, diag_val: float, nonedge_val: float, symmetric: bool = False):
    n = A.shape[0]
    if symmetric:
        M = cp.Variable((n, n), symmetric=True)
        cons = [cp.diag(M) == diag_val]
        ne = np.argwhere(np.triu(1 - A - np.eye(n, dtype=int), 1))
        if len(ne) > 0:
            cons.append(M[ne[:, 0], ne[:, 1]] == nonedge_val)
    else:
        M = cp.Variable((n, n))
        cons = [cp.diag(M) == diag_val]
        ne = np.argwhere((1 - A - np.eye(n, dtype=int)) != 0)
        if len(ne) > 0:
            cons.append(M[ne[:, 0], ne[:, 1]] == nonedge_val)
    return M, cons


def min_gamma2_pattern(A: np.ndarray, diag_val: float, nonedge_val: float, symmetric: bool = False) -> float:
    n = A.shape[0]
    M, cons = _pattern_var(A, diag_val, nonedge_val, symmetric=symmetric)
    X = cp.Variable((n, n), symmetric=True)
    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons += [_block_psd(X, M, Y), cp.diag(X) <= t, cp.diag(Y) <= t]
    return _solve(cp.Problem(cp.Minimize(t), cons))


def min_gamma2_star_pattern(A: np.ndarray, diag_val: float, nonedge_val: float, symmetric: bool = False) -> float:
    n = A.shape[0]
    M, cons = _pattern_var(A, diag_val, nonedge_val, symmetric=symmetric)
    u = cp.Variable(n, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    cons += [_block_psd(cp.diag(u), M, cp.diag(v))]
    return _solve(cp.Problem(cp.Minimize(0.5 * (cp.sum(u) + cp.sum(v))), cons), tol=1e-7)


def primal_gamma2_ball_sqrt(A: np.ndarray, tol: float = 1e-6) -> float:
    """sqrt(max { 1^T B 1 : B|_E = 0, gamma_2(B) <= 1 }) == sqrt(min_{A co-fit} gamma_2*(A))."""
    n = A.shape[0]
    B = cp.Variable((n, n))
    X = cp.Variable((n, n), symmetric=True)
    Y = cp.Variable((n, n), symmetric=True)
    cons = [_block_psd(X, B, Y), cp.diag(X) <= 1.0, cp.diag(Y) <= 1.0]
    edges = np.argwhere(A != 0)
    if len(edges) > 0:
        cons.append(B[edges[:, 0], edges[:, 1]] == 0.0)
    val = _solve(cp.Problem(cp.Maximize(cp.sum(B)), cons), tol=tol)
    return math.sqrt(max(0.0, val))


def phi_diag_pq_convex(A: np.ndarray, p: float, q: float, tol: float = 1e-7) -> float:
    """Diagonal asymmetric (p,q)-gamma_2* co-fitting functional (convex for p,q >= 2)."""
    n = A.shape[0]
    M, cons = _pattern_var(A, 1.0, 1.0, symmetric=False)
    u = cp.Variable(n, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    s = cp.Variable(nonneg=True)
    cons += [_block_psd(cp.diag(u), M, cp.diag(v))]
    if math.isinf(p):
        cons.append(u <= s)
        inv_p = 0.0
    else:
        cons.append(cp.norm(u, p / 2.0) <= s)
        inv_p = 1.0 / p
    if math.isinf(q):
        cons.append(v <= s)
        inv_q = 0.0
    else:
        cons.append(cp.norm(v, q / 2.0) <= s)
        inv_q = 1.0 / q
    s_opt = _solve(cp.Problem(cp.Minimize(s), cons), tol=tol)
    return s_opt ** (1.0 / (1.0 + inv_p + inv_q))


def cayley_cofit_opnorm_2(name: str, tol: float = 1e-7) -> float:
    """Exact group-algebra value of min { ||M||_2 : M_ii=1, M_ij=1 on Ebar }."""
    spec = _cayley_spec(name)
    assert spec is not None
    shape, is_edge = spec
    elems = _group_elements(shape)
    n = len(elems)
    F = _dft_matrix(shape)
    Fr, Fi = np.real(F), np.imag(F)
    m = cp.Variable(n)
    t = cp.Variable(nonneg=True)
    cons = [m[0] == 1.0]
    for i, g in enumerate(elems):
        if i != 0 and not is_edge(g):
            cons.append(m[i] == 1.0)
    Mr, Mi = Fr @ m, Fi @ m
    for k in range(n):
        cons.append(cp.norm(cp.hstack([Mr[k], Mi[k]]), 2) <= t)
    return _solve(cp.Problem(cp.Minimize(t), cons), tol=tol)


def min_cofit_lp_norm(A: np.ndarray, axis: int) -> float:
    n = A.shape[0]
    M, cons = _pattern_var(A, 1.0, 1.0, symmetric=False)
    t = cp.Variable()
    cons += [cp.sum(cp.abs(M), axis=axis) <= t]
    return _solve(cp.Problem(cp.Minimize(t), cons))


def min_cofit_2_inf_sq(A: np.ndarray) -> float:
    n = A.shape[0]
    M, cons = _pattern_var(A, 1.0, 1.0, symmetric=False)
    t = cp.Variable()
    for i in range(n):
        cons.append(cp.norm(M[i, :], 2) <= t)
    return _solve(cp.Problem(cp.Minimize(t), cons)) ** 2


def min_tr_D_geq_B(B: np.ndarray) -> float:
    n = B.shape[0]
    d = cp.Variable(n, nonneg=True)
    return _solve(cp.Problem(cp.Minimize(cp.sum(d)), [cp.diag(d) >> B]))


def main() -> None:
    t0 = time.monotonic()
    graphs = build_graphs()
    base_keys = ["K2", "Kbar_2", "Kbar_3", "Kbar_4", "P6", "C5", "C7", "Cbar7"]
    s2_keys = ["Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"]

    # 1. Exact sanity: gamma_2 primal == dual, exact Kronecker multiplicativity,
    #    Bucket 4 Hadamard ||.||_{inf->1} failure vs gamma_2* exactness.
    M1 = np.array([[1.0, 0.6, -0.4], [-0.2, 1.0, 0.7], [0.5, -0.8, 1.0]])
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    g2_M1, g2d_M1 = gamma2_primal(M1), gamma2_dual(M1)
    g2_H2, g2d_H2 = gamma2_primal(H2), gamma2_dual(H2)
    g2_kron = gamma2_primal(np.kron(M1, H2))
    g2s_M1, g2s_H2 = gamma2_star(M1), gamma2_star(H2)
    g2s_H4 = gamma2_star(H4)

    sanity = {
        "gamma2_primal_dual_diff_M1": abs(g2_M1 - g2d_M1),
        "gamma2_primal_dual_diff_H2": abs(g2_H2 - g2d_H2),
        "gamma2_kron_ratio_M1_x_H2": g2_kron / (g2_M1 * g2_H2),
        "H2_norm_inf_to_1": norm_inf_to_1_exact(H2),
        "H4_norm_inf_to_1": norm_inf_to_1_exact(H4),
        "H2_gamma2_star": g2s_H2,
        "H4_gamma2_star": g2s_H4,
        "H4_gamma2_star_ratio": g2s_H4 / (g2s_H2 ** 2),
        "gamma2_star_kron_ratio_M1_x_H2": gamma2_star(np.kron(M1, H2)) / (g2s_M1 * g2s_H2),
    }

    # 2. True Lovasz vartheta(G) and Schur-product identity gamma_2*(B_lov) == vartheta(G)
    lovasz = {}
    schur_identity = {}
    for k in ["K2", "P6"] + s2_keys:
        v, B = vartheta_primal(graphs[k])
        lovasz[k] = v
        if graphs[k].shape[0] <= 7:
            g2s_B = gamma2_star(B)
            ni1_B = norm_inf_to_1_exact(B)
            trD_B = min_tr_D_geq_B(B)
            schur_identity[k] = {
                "vartheta": v,
                "gamma2_star_B_lov": g2s_B,
                "norm_inf_1_B_lov": ni1_B,
                "min_TrD_geq_B_lov": trD_B,
                "max_abs_diff": max(abs(g2s_B - v), abs(ni1_B - v), abs(trD_B - v)),
            }

    # Verify Schur-product identity also holds when vartheta'(G) < vartheta(G)!
    rng = np.random.default_rng(123)
    vt_strict_checks = []
    for trial in range(400):
        R = (rng.random((10, 10)) < 0.45).astype(int)
        R = np.triu(R, 1)
        R = R + R.T
        vt, B = vartheta_primal(R)
        vp = vartheta_prime(R)
        if vt - vp > 1e-3:
            p1 = phi_gamma2_gap_full(R, c=1.0, symmetric=False, tol=1e-6)
            trD = min_tr_D_geq_B(B)
            vt_strict_checks.append({
                "trial": trial,
                "vartheta_prime": vp,
                "phi_1": p1,
                "vartheta": vt,
                "min_TrD_geq_B_lov": trD,
                "min_entry_B_lov": float(B.min()),
            })
            if len(vt_strict_checks) >= 4:
                break

    # 3. Family 1: min gamma_2(M) on fitting / co-fitting / signed-margin matrices
    fam1 = {}
    for k in base_keys:
        A = graphs[k]
        fam1[k] = {
            "fit_asym": min_gamma2_pattern(A, 1.0, 0.0, symmetric=False),
            "cofit_asym": min_gamma2_pattern(A, 1.0, 1.0, symmetric=False),
            "signed_asym": min_gamma2_pattern(A, 1.0, -1.0, symmetric=False),
            "signed_sym": min_gamma2_pattern(A, 1.0, -1.0, symmetric=True),
        }

    # 4. Family 2: gamma_2* fitting (== n) and co-fitting sqrt(gamma_2*) (all 9 Species 2 keys!)
    fam2_fit = {k: min_gamma2_star_pattern(graphs[k], 1.0, 0.0, symmetric=False) for k in base_keys}
    fam2_cofit_sqrt = {}
    fam2_dual_check = {}
    for k in ["K2", "P6"] + s2_keys:
        if graphs[k].shape[0] >= 25:
            n = graphs[k].shape[0]
            op2 = cayley_cofit_opnorm_2(k)
            val = math.sqrt(n * op2)
            if k == "C5_sq":
                direct = primal_gamma2_ball_sqrt(graphs[k])
                fam2_dual_check["C5_sq_direct_vs_dft"] = abs(direct - val)
        else:
            val = math.sqrt(min_gamma2_star_pattern(graphs[k], 1.0, 1.0, symmetric=False))
            direct = primal_gamma2_ball_sqrt(graphs[k])
            fam2_dual_check[k] = abs(direct - val)
        fam2_cofit_sqrt[k] = val

    # 5. Family 3: phi_c(G) = (1/(1-c/2)) * min { t : exists M fits G, gamma_2(tM - J) <= t - 1 + c }
    #    Proved == vartheta(G) identically for all G and all c in [0, 2)!
    fam3 = {}
    for c in (0.0, 0.5, 1.0, 1.5):
        keys = ["K2", "P6"] + s2_keys
        vals = {}
        for k in keys:
            if graphs[k].shape[0] >= 25:
                vals[k] = cayley_phi_gamma2_gap(k, c=c)
            else:
                vals[k] = phi_gamma2_gap_full(graphs[k], c=c, symmetric=False)
        fam3[f"c={c}"] = vals
    fam3_dual_diff = {
        k: abs(fam3["c=1.0"][k] - phi_gamma2_gap_dual(graphs[k], c=1.0))
        for k in base_keys
    }

    # 6. Family 4: Diagonal asymmetric (p,q)-gamma_2* (convex p,q >= 2)
    fam4 = {}
    for (p, q) in [(math.inf, math.inf), (4.0, 4.0), (2.0, 2.0), (2.0, math.inf), (4.0, math.inf), (2.0, 4.0)]:
        inv_p = 0.0 if math.isinf(p) else 1.0 / p
        inv_q = 0.0 if math.isinf(q) else 1.0 / q
        vals = {}
        for k in ["K2", "P6"] + s2_keys:
            if graphs[k].shape[0] >= 25:
                n = graphs[k].shape[0]
                op2 = cayley_cofit_opnorm_2(k)
                vals[k] = (op2 * (n ** (inv_p + inv_q))) ** (1.0 / (1.0 + inv_p + inv_q))
            else:
                vals[k] = phi_diag_pq_convex(graphs[k], p, q)
        fam4[f"p={p},q={q}"] = vals

    # 7. Family 5: Co-fitting operator norms ||M||_{1->1}, ||M||_{inf->inf}, ||M||_{2->inf}^2
    #    + m-independent upper bounds for asymmetric (r,s)-gamma_2^{rc}(t*I_m - J_m)
    fam5 = {
        "cofit_norm_1_1": {k: min_cofit_lp_norm(graphs[k], axis=0) for k in base_keys},
        "cofit_norm_inf_inf": {k: min_cofit_lp_norm(graphs[k], axis=1) for k in base_keys},
        "cofit_norm_2_inf_sq": {k: min_cofit_2_inf_sq(graphs[k]) for k in base_keys},
        "asym_rc_H2_witness": {
            "gamma2_H2": g2_H2,
            "gamma_1_4_rc_H2_ub": 2.0 ** 0.25,
        },
        "asym_rc_H4_witness": {
            "gamma2_H4": gamma2_primal(H4),
            "gamma_1_4_rc_H4_ub": 4.0 ** 0.25,
        },
        "asym_rc_Kbar_m_gate1_kill_s4_c1": {
            f"m={m}": {
                "t": (m ** (1.0 / 3.0)) + 1.0,
                "ub_norm_1_to_4": (((m ** (1.0 / 3.0)) ** 4) + (m - 1)) ** 0.25,
            }
            for m in (8, 64, 1000, 1000000)
        },
    }

    output = {
        "agent": "p2_w20",
        "pod": "pod2_vrana",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
        },
        "sanity": sanity,
        "lovasz_vartheta": lovasz,
        "schur_product_gamma2_star_identity": schur_identity,
        "vt_prime_strictly_below_vt_checks": vt_strict_checks,
        "family1_min_gamma2": fam1,
        "family2_gamma2_star_fit": fam2_fit,
        "family2_sqrt_gamma2_star_cofit": fam2_cofit_sqrt,
        "family2_duality_diff": fam2_dual_check,
        "family3_phi_c_gamma2_gap": fam3,
        "family3_dual_diff_c1": fam3_dual_diff,
        "family4_diag_pq_convex": fam4,
        "family5_opnorms_and_asym_rc": fam5,
        "runtime_seconds": round(time.monotonic() - t0, 3),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {output['runtime_seconds']}s")
    print("Species 2 values for flagship phi_1 (gamma_2-gap, c=1.0):")
    for k in s2_keys:
        print(f"  {k:12s}: {fam3['c=1.0'][k]:.10f}  (vartheta = {lovasz[k]:.10f})")
    print("Species 2 values for sqrt(gamma_2*) co-fitting (fails Gate 1 submultiplicativity on C5_sq):")
    for k in s2_keys:
        print(f"  {k:12s}: {fam2_cofit_sqrt[k]:.10f}")
    print(f"Max Schur identity diff on base graphs: {max(v['max_abs_diff'] for v in schur_identity.values()):.2e}")
    print(f"Max phi_1 primal-dual diff: {max(fam3_dual_diff.values()):.2e}")
    print(f"vt' < vt checks count: {len(vt_strict_checks)}")
    for row in vt_strict_checks:
        print(f"  trial {row['trial']:3d}: vt'={row['vartheta_prime']:.6f}, phi_1={row['phi_1']:.6f}, vt={row['vartheta']:.6f}, minTrD={row['min_TrD_geq_B_lov']:.6f}")


if __name__ == "__main__":
    main()
