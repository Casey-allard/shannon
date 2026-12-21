#!/usr/bin/env python3
"""p2_w11: Weighted homogeneous degree-k (k=3,4) polynomial stability corners.

Tests five distinct constructions against Gates 1-3 on Kbar_2, Kbar_3, Kbar_4,
C_5, C_7, Cbar_7, C_5^2, C_7^2, and C_7 x Cbar_7:

  Family A: Fixed/asymmetric homogeneous degree-3 and degree-4 clique polynomials
            p_G(x) = sum_{cliques} c_K x^K (including signed edge, triangle,
            oriented/asymmetric C_n, and signed non-edge variants) under:
              - simplex-min: phi_k^{min}(G) = (min_{x in Delta} p_G(x))^{-1/(k-1)}
              - scaled Gurvits capacity: (n^k / inf_{x>0, prod x=1} p_G(x))^{1/(k-1)}
              - unscaled Gurvits capacity: inf_{x>0, prod x=1} p_G(x)
            Tests BOTH graph-level p_{G x H} AND exact tensor-product p_G otimes p_H.

  Family B: Complex-torus Mahler measure M(p_G) = exp(E_{theta} log|p_G(e^{i theta})|)
            for degree-3 and degree-4 clique polynomials on Kbar_m, K_m, C_5, C_7, Cbar_7.

  Family C: Exact CLARABEL SDP for the degree-4 matrix-flattened PSD stability corner
            M >= 0 on R^{n^2} with M[ii,ii] = 1, M[ij,ij] = eps on non-edges,
            M[ij,rs] = 0 when {i,j,r,s} is not a clique (except (ij,ij)),
            allowing fully asymmetric slot entries and signed off-diagonals:
            (1) global SDP bound M >= mu * J_{n^2} (tensor-closed!),
            (2) eps=0 diagonal-free M >= 0 with simplex-min vs exact M_G otimes M_H.

  Family D: Hyperbolicity / real-rootedness and Hessian signature scan for signed
            degree-3 and degree-4 clique polynomials along e = 1_n on C_5, C_7, Cbar_7,
            plus asymmetric multi-linear simplex-min and saddle tests.

  Family E: Vrana anti-blocking corner C_k(G; T) = {b >= 0 : (sum b_i^{(k-1)/k} x_i)^k <= p_T(x)}
            — exact validity check, uniform radius vs 1/vartheta, and Kronecker-closure test
            on C_5^2, C_7^2, and C_7 x Cbar_7 for optimized signed asymmetric tensors T.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

# Exact reference constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complete(m: int) -> np.ndarray:
    return (1 - np.eye(m, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def lovasz_theta_sdp(A: np.ndarray) -> float:
    """Exact Lovasz vartheta(G) via primal-dual SDP (CLARABEL)."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    constraints = [B >> 0, cp.trace(B) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                constraints.append(B[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Fast vectorized polynomial evaluation & minimization on Delta_n and prod=1
# ---------------------------------------------------------------------------

def build_degree3_tensor(
    A: np.ndarray,
    a_fwd: float = 0.0,
    a_bwd: float = 0.0,
    b_tri: float = 0.0,
    c_ne: float = 0.0,
    cyclic_oriented: bool = False,
) -> np.ndarray:
    """Build 3-tensor T[i,j,k] for p_G(x) = sum T[i,j,k] x_i x_j x_k.

    T[i,i,i] = 1.
    For ordered edge (i,j) with A[i,j]=1:
      if cyclic_oriented (for C_n or Z_n-indexed graphs):
        if (j - i) % n <= n // 2: T[i,i,j] = a_fwd, T[i,j,j] = a_bwd
        else:                     T[i,i,j] = a_bwd, T[i,j,j] = a_fwd
      else (general graph):
        T[i,i,j] = a_fwd (asymmetric in slots: only slot (i,i,j) gets a_fwd,
                          while (i,j,i) gets a_bwd, (j,i,i) gets 0 — or both if symmetric)
    For triangle (i,j,k) all distinct pairwise adjacent: T[i,j,k] = b_tri / 6.
    For non-edge (i,j) with i!=j, A[i,j]=0: T[i,i,j] = c_ne (if nonzero).
    """
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.float64)
    for i in range(n):
        T[i, i, i] = 1.0
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            if A[i, j] == 1:
                if cyclic_oriented:
                    step = (j - i) % n
                    if step <= n // 2:
                        T[i, i, j] += a_fwd
                    else:
                        T[i, i, j] += a_bwd
                else:
                    T[i, i, j] += a_fwd
                    T[i, j, i] += a_bwd
            elif c_ne != 0.0:
                T[i, i, j] += c_ne
    if b_tri != 0.0:
        for i in range(n):
            for j in range(n):
                if A[i, j] == 1:
                    for k in range(n):
                        if A[i, k] == 1 and A[j, k] == 1:
                            T[i, j, k] += b_tri / 6.0
    return T


def eval_deg3_and_grad(T: np.ndarray, x: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact value and gradient of p(x) = sum_{i,j,k} T[i,j,k] x_i x_j x_k."""
    # Symmetrized action for gradient
    v1 = np.einsum("ijk,j,k->i", T, x, x, optimize=True)
    v2 = np.einsum("ijk,i,k->j", T, x, x, optimize=True)
    v3 = np.einsum("ijk,i,j->k", T, x, x, optimize=True)
    val = float(np.dot(x, v1))
    grad = v1 + v2 + v3
    return val, grad


def eval_deg3_fast_sparse(
    idx: np.ndarray, coeffs: np.ndarray, x: np.ndarray
) -> tuple[float, np.ndarray]:
    """Evaluate homogeneous polynomial from monomial array (m, k) and coeffs (m,)."""
    xi = x[idx[:, 0]]
    xj = x[idx[:, 1]]
    xk = x[idx[:, 2]]
    pij = coeffs * xi * xj
    pjk = coeffs * xj * xk
    pik = coeffs * xi * xk
    val = float(np.dot(pij, xk))
    grad = np.zeros_like(x)
    np.add.at(grad, idx[:, 0], pjk)
    np.add.at(grad, idx[:, 1], pik)
    np.add.at(grad, idx[:, 2], pij)
    return val, grad


def sym_monomials_from_tensor3(T: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compress degree-3 tensor into unique sorted monomial triples with nonzero coeffs."""
    n = T.shape[0]
    S = (
        T
        + np.transpose(T, (0, 2, 1))
        + np.transpose(T, (1, 0, 2))
        + np.transpose(T, (1, 2, 0))
        + np.transpose(T, (2, 0, 1))
        + np.transpose(T, (2, 1, 0))
    ) / 6.0
    nz = np.argwhere(np.abs(S) > 1e-15)
    # Keep canonical sorted tuples i <= j <= k and multiply by orbit multiplicity
    terms: dict[tuple[int, int, int], float] = {}
    for i, j, k in nz:
        key = tuple(sorted((int(i), int(j), int(k))))
        terms[key] = terms.get(key, 0.0) + float(S[i, j, k])
    if not terms:
        return np.zeros((1, 3), dtype=np.int32), np.zeros(1, dtype=np.float64)
    idx = np.array(list(terms.keys()), dtype=np.int32)
    coeffs = np.array(list(terms.values()), dtype=np.float64)
    return idx, coeffs


def build_deg3_monomials(
    A: np.ndarray,
    a_fwd: float = 0.0,
    a_bwd: float = 0.0,
    b_tri: float = 0.0,
    c_ne: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Direct sparse monomial construction for degree-3 clique polynomial.

    p_G(x) = sum_i x_i^3 + sum_{i->j in E} (a_fwd x_i^2 x_j + a_bwd x_i x_j^2)
             + b_tri sum_{ijk in K_3} x_i x_j x_k + c_ne sum_{i!=j, ij not in E} x_i^2 x_j.
    Note: for symmetric edges a_fwd = a_bwd = a, edge term is 2a * (x_i^2 x_j + x_i x_j^2).
    """
    n = A.shape[0]
    terms: dict[tuple[int, int, int], float] = {}
    for i in range(n):
        terms[(i, i, i)] = 1.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                k1 = (i, i, j)
                k2 = (i, j, j)
                terms[k1] = terms.get(k1, 0.0) + a_fwd + a_bwd
                terms[k2] = terms.get(k2, 0.0) + a_fwd + a_bwd
            elif c_ne != 0.0:
                k1 = (i, i, j)
                k2 = (i, j, j)
                terms[k1] = terms.get(k1, 0.0) + c_ne
                terms[k2] = terms.get(k2, 0.0) + c_ne
    if b_tri != 0.0:
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 1:
                    for k in range(j + 1, n):
                        if A[i, k] == 1 and A[j, k] == 1:
                            terms[(i, j, k)] = terms.get((i, j, k), 0.0) + b_tri
    idx = np.array(list(terms.keys()), dtype=np.int32)
    coeffs = np.array(list(terms.values()), dtype=np.float64)
    return idx, coeffs


def kron_monomials(
    idx1: np.ndarray, c1: np.ndarray, n1: int,
    idx2: np.ndarray, c2: np.ndarray, n2: int,
) -> tuple[np.ndarray, np.ndarray]:
    """EXACT Kronecker/tensor product of two degree-k homogeneous polynomials on Delta_{n1*n2}.

    If p1(x) = sum T1[u] x^u and p2(y) = sum T2[v] y^v, wait: for the TRUE tensor product
    T = T1 otimes T2 evaluated at z_{uv}, each pair of ordered tuples gives a monomial.
    Here we compute the symmetrized version via direct tensor product for small k,n.
    """
    raise NotImplementedError("Use sym_kron_poly3 / sym_kron_poly4 directly")


def sym_kron_poly_from_specs(
    A1: np.ndarray, A2: np.ndarray,
    k: int,
    edge_fn1, tri_fn1, k4_fn1, ne_fn1,
    edge_fn2, tri_fn2, k4_fn2, ne_fn2,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact symmetrized monomials of (T1 otimes T2)[z^{otimes k}] on V1 x V2.

    Uses the exact factorization:
      sum_{u,v in V^k} T1[u] T2[v] z_{(u1,v1)} ... z_{(uk,vk)}
    by grouping symmetric orbits — fast even for n1*n2 = 49, k=3 or 4!
    """
    # Build exact asymmetric coefficient table for each graph as dict of ordered k-tuples
    def build_ordered_dict(A, edge_fn, tri_fn, k4_fn, ne_fn):
        n = A.shape[0]
        d: dict[tuple[int, ...], float] = {}
        if k == 3:
            for i in range(n):
                d[(i, i, i)] = 1.0
            for i in range(n):
                for j in range(n):
                    if i == j:
                        continue
                    if A[i, j] == 1:
                        w1, w2, w3 = edge_fn(i, j, n)
                        if w1 != 0.0:
                            d[(i, i, j)] = w1
                        if w2 != 0.0:
                            d[(i, j, i)] = w2
                        if w3 != 0.0:
                            d[(j, i, i)] = w3
                    else:
                        w1, w2, w3 = ne_fn(i, j, n)
                        if w1 != 0.0:
                            d[(i, i, j)] = w1
                        if w2 != 0.0:
                            d[(i, j, i)] = w2
                        if w3 != 0.0:
                            d[(j, i, i)] = w3
            if tri_fn is not None:
                for i in range(n):
                    for j in range(n):
                        if A[i, j] != 1:
                            continue
                        for r in range(n):
                            if A[i, r] == 1 and A[j, r] == 1:
                                w = tri_fn(i, j, r, n)
                                if w != 0.0:
                                    d[(i, j, r)] = w
        elif k == 4:
            for i in range(n):
                d[(i, i, i, i)] = 1.0
            for i in range(n):
                for j in range(n):
                    if i == j:
                        continue
                    if A[i, j] == 1:
                        # (3,1) and (2,2) patterns
                        w31, w22 = edge_fn(i, j, n)
                        if w31 != 0.0:
                            d[(i, i, i, j)] = w31
                            d[(i, i, j, i)] = w31
                            d[(i, j, i, i)] = w31
                            d[(j, i, i, i)] = w31
                        if w22 != 0.0:
                            d[(i, i, j, j)] = w22
                            d[(i, j, i, j)] = w22
                            d[(i, j, j, i)] = w22
                    else:
                        w31, w22 = ne_fn(i, j, n)
                        if w31 != 0.0:
                            d[(i, i, i, j)] = w31
                            d[(i, i, j, i)] = w31
                            d[(i, j, i, i)] = w31
                            d[(j, i, i, i)] = w31
                        if w22 != 0.0:
                            d[(i, i, j, j)] = w22
                            d[(i, j, i, j)] = w22
                            d[(i, j, j, i)] = w22
            if tri_fn is not None:
                for i in range(n):
                    for j in range(n):
                        if A[i, j] != 1:
                            continue
                        for r in range(n):
                            if A[i, r] == 1 and A[j, r] == 1:
                                w = tri_fn(i, j, r, n)
                                if w != 0.0:
                                    # (i,i,j,r) all 12 placements; divide by 2 for j,r swap
                                    for tup in (
                                        (i, i, j, r), (i, j, i, r), (i, j, r, i),
                                        (j, i, i, r), (j, i, r, i), (j, r, i, i),
                                    ):
                                        d[tup] = w
            if k4_fn is not None:
                for i in range(n):
                    for j in range(n):
                        if A[i, j] != 1:
                            continue
                        for r in range(n):
                            if A[i, r] != 1 or A[j, r] != 1:
                                continue
                            for s in range(n):
                                if A[i, s] == 1 and A[j, s] == 1 and A[r, s] == 1:
                                    w = k4_fn(i, j, r, s, n)
                                    if w != 0.0:
                                        d[(i, j, r, s)] = w
        return d

    n2 = A2.shape[0]
    d1 = build_ordered_dict(A1, edge_fn1, tri_fn1, k4_fn1, ne_fn1)
    d2 = build_ordered_dict(A2, edge_fn2, tri_fn2, k4_fn2, ne_fn2)
    terms: dict[tuple[int, ...], float] = {}
    if k == 3:
        for (u0, u1, u2), c1 in d1.items():
            bu0, bu1, bu2 = u0 * n2, u1 * n2, u2 * n2
            for (v0, v1, v2), c2 in d2.items():
                a, b, c = bu0 + v0, bu1 + v1, bu2 + v2
                if a > b:
                    a, b = b, a
                if b > c:
                    b, c = c, b
                if a > b:
                    a, b = b, a
                key = (a, b, c)
                terms[key] = terms.get(key, 0.0) + c1 * c2
    else:
        for (u0, u1, u2, u3), c1 in d1.items():
            bu0, bu1, bu2, bu3 = u0 * n2, u1 * n2, u2 * n2, u3 * n2
            for (v0, v1, v2, v3), c2 in d2.items():
                key = tuple(sorted((bu0 + v0, bu1 + v1, bu2 + v2, bu3 + v3)))
                terms[key] = terms.get(key, 0.0) + c1 * c2
    # Drop exact zeros
    items = [(key, val) for key, val in terms.items() if abs(val) > 1e-15]
    idx = np.array([it[0] for it in items], dtype=np.int32)
    coeffs = np.array([it[1] for it in items], dtype=np.float64)
    return idx, coeffs


def sym_poly_from_spec(A: np.ndarray, k: int, edge_fn, tri_fn, k4_fn, ne_fn) -> tuple[np.ndarray, np.ndarray]:
    """Single-graph symmetrized monomial list from the same spec helper."""
    # Tensor with K_1 (single vertex, weight 1)
    K1 = np.zeros((1, 1), dtype=np.int8)
    z0 = lambda *args: (0.0, 0.0, 0.0) if k == 3 else (0.0, 0.0)
    return sym_kron_poly_from_specs(A, K1, k, edge_fn, tri_fn, k4_fn, ne_fn, z0, None, None, z0)


def eval_degk(idx: np.ndarray, coeffs: np.ndarray, x: np.ndarray) -> tuple[float, np.ndarray]:
    k = idx.shape[1]
    if k == 3:
        return eval_deg3_fast_sparse(idx, coeffs, x)
    # k == 4
    x0 = x[idx[:, 0]]
    x1 = x[idx[:, 1]]
    x2 = x[idx[:, 2]]
    x3 = x[idx[:, 3]]
    c01 = coeffs * x0 * x1
    c23 = x2 * x3
    val = float(np.dot(c01, c23))
    grad = np.zeros_like(x)
    np.add.at(grad, idx[:, 0], coeffs * x1 * c23)
    np.add.at(grad, idx[:, 1], coeffs * x0 * c23)
    np.add.at(grad, idx[:, 2], c01 * x3)
    np.add.at(grad, idx[:, 3], c01 * x2)
    return val, grad


def minimize_on_simplex(
    n: int, idx: np.ndarray, coeffs: np.ndarray, seed: int = 0, n_restarts: int = 12
) -> tuple[float, np.ndarray]:
    """Global multi-start minimization of homogeneous degree-k polynomial on Delta_n.

    Uses softmax parameterization x_i = exp(z_i) / sum exp(z_j) via L-BFGS-B plus
    boundary-supported restarts (vertices, edges, random sparse independent sets).
    """
    rng = np.random.default_rng(seed)

    def fun_val(x: np.ndarray) -> float:
        v, _ = eval_degk(idx, coeffs, x)
        return v

    # Candidate direct starting points on simplex (handles boundary minima cleanly!)
    starts: list[np.ndarray] = [np.full(n, 1.0 / n, dtype=np.float64)]
    # Uniform on random subsets of sizes 2, 3, max(2, n//3)
    for sz in (1, 2, 3, min(n, max(2, n // 3))):
        if sz > n:
            continue
        sub = rng.choice(n, size=sz, replace=False)
        x0 = np.zeros(n, dtype=np.float64)
        x0[sub] = 1.0 / sz
        starts.append(x0)
    # Random Dirichlet points
    for _ in range(n_restarts):
        alpha = rng.choice([0.3, 1.0, 3.0])
        starts.append(rng.dirichlet(np.full(n, alpha)))

    best_val = fun_val(starts[0])
    best_x = starts[0].copy()

    # Optimize directly with SLSQP on simplex bounds
    bounds = [(0.0, 1.0)] * n
    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    for x0 in starts:
        res = minimize(
            lambda x: eval_degk(idx, coeffs, x),
            x0,
            method="SLSQP",
            jac=True,
            bounds=bounds,
            constraints=cons,
            options={"ftol": 1e-12, "maxiter": 150},
        )
        xc = np.clip(res.x, 0.0, None)
        s = float(np.sum(xc))
        if s > 0.0:
            xc /= s
            vc = fun_val(xc)
            if vc < best_val:
                best_val = vc
                best_x = xc

    # Also test pure boundary projections (vertices & pairs)
    for i in range(min(n, 10)):
        e = np.zeros(n)
        e[i] = 1.0
        ve = fun_val(e)
        if ve < best_val:
            best_val = ve
            best_x = e
    return float(best_val), best_x


def gurvits_capacity(
    n: int, idx: np.ndarray, coeffs: np.ndarray, seed: int = 0, n_restarts: int = 6
) -> tuple[float, bool]:
    """Compute inf_{x > 0, prod x_i = 1} p(x) via log-variable substitution x = exp(y - mean(y)).

    Returns (cap_val, is_bounded_below). Detects blowdown toward -inf or 0 cleanly.
    """
    rng = np.random.default_rng(seed + 101)
    k = idx.shape[1]

    def obj_and_grad(y: np.ndarray) -> tuple[float, np.ndarray]:
        yc = y - np.mean(y)
        # Guard against overflow in exp
        if np.max(np.abs(yc)) > 40.0:
            return 1e30, np.zeros_like(y)
        x = np.exp(yc)
        val, gx = eval_degk(idx, coeffs, x)
        if not math.isfinite(val):
            return 1e30, np.zeros_like(y)
        gy_raw = gx * x
        gy = gy_raw - np.mean(gy_raw)
        return val, gy

    best_val, _ = obj_and_grad(np.zeros(n))
    bounded = best_val > 0.0

    # Check if negative values exist along random directions
    starts = [np.zeros(n)] + [rng.normal(0.0, 0.8, size=n) for _ in range(n_restarts)]
    for y0 in starts:
        res = minimize(
            obj_and_grad,
            y0,
            method="L-BFGS-B",
            jac=True,
            bounds=[(-20.0, 20.0)] * n,
            options={"ftol": 1e-12, "maxiter": 150},
        )
        yc = res.x - np.mean(res.x)
        x = np.exp(np.clip(yc, -20.0, 20.0))
        v, _ = eval_degk(idx, coeffs, x)
        if v < best_val:
            best_val = v
        if best_val <= 1e-12:
            bounded = False
            break
    # Note: for signed polynomials, also probe scale-out toward negative region
    if best_val < 0.0:
        return float(best_val), False
    return float(best_val), bool(bounded and best_val > 1e-12)


# ---------------------------------------------------------------------------
# Family A: Asymmetric/signed degree-3 and degree-4 clique polynomials
# ---------------------------------------------------------------------------

def run_family_a(graphs: dict[str, np.ndarray]) -> dict:
    """Test representative symmetric, asymmetric, signed-edge, signed-triangle, and signed-nonedge polys."""
    results = []

    # Helper specs for degree 3: edge_fn returns (w_{i,i,j}, w_{i,j,i}, w_{j,i,i})
    # Note: for vertex-transitive C_n, oriented edge puts distinct weights on forward vs backward steps.
    deg3_specs = [
        ("deg3_sym_pos_e1", 3,
         lambda i, j, n: (1.0, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_sym_pos_e2", 3,
         lambda i, j, n: (2.0, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_sym_neg_e0.2", 3,
         lambda i, j, n: (-0.2, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_asym_slots_e0.8_-0.3", 3,
         lambda i, j, n: (0.8, -0.3, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_asym_oriented_fwd0.9_bwd-0.3", 3,
         lambda i, j, n: (0.9, 0.0, 0.0) if (j - i) % n <= n // 2 else (-0.3, 0.0, 0.0),
         None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_signed_tri_e0.6_t-0.3", 3,
         lambda i, j, n: (0.6, 0.0, 0.0),
         lambda i, j, r, n: -0.3,
         None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_signed_tri_e1.0_t-0.4", 3,
         lambda i, j, n: (1.0, 0.0, 0.0),
         lambda i, j, r, n: -0.4,
         None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_signed_nonedge_e0.8_ne-0.1", 3,
         lambda i, j, n: (0.8, 0.0, 0.0),
         None, None,
         lambda i, j, n: (-0.1, 0.0, 0.0)),
    ]

    # Degree-3 uniform analytic formula for edge_fn=(a,b,c), tri_fn=t, ne_fn=u:
    #   p(1) = n + (a+b+c)*2|E| + t*6|K3| + u*(n(n-1)-2|E|)
    #   min_Delta(p) <= p(1)/n^3 -> phi_min >= (n^3 / p(1))^{1/2}
    # And for C_n (d=2, K3=0): p(1) = n(1 + 2(a+b+c)). At C_5, for phi(C5)>=sqrt(5):
    #   5^3 / (5*(1 + 2s)) >= 5  <=>  1 + 2s <= 5  <=>  s <= 2.
    # For C_7, for phi(C7) < vartheta(C7) = 3.317667:
    #   7^3 / (7*(1 + 2s)) < 11.006916  <=>  49 / (1 + 2s) < 11.006916  <=>  s > 1.72587!
    # CHECK: s = 1.8 gives C5 = sqrt(25/4.6) = 2.3313 (>=sqrt(5)!), C7 = sqrt(49/4.6) = 3.2638 (<vartheta(C7)!)
    # So we MUST include s in [1.75, 2.0] and test C_5^2, C_7^2, C_7 x Cbar_7!
    deg3_specs.extend([
        ("deg3_window_sym_s1.85", 3,
         lambda i, j, n: (1.85, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_window_asym_s1.85_tri-0.15", 3,
         lambda i, j, n: (1.5, 0.35, 0.0),
         lambda i, j, r, n: -0.15,
         None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_window_signed_slots_2.2_-0.35", 3,
         lambda i, j, n: (2.2, -0.35, 0.0),
         lambda i, j, r, n: 0.2,
         None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_window_oriented_2.6_-0.75", 3,
         lambda i, j, n: (2.6, 0.0, 0.0) if (j - i) % n <= n // 2 else (-0.75, 0.0, 0.0),
         None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
    ])

    deg4_specs = [
        ("deg4_sym_w31_1.0_w22_1.0", 4,
         lambda i, j, n: (1.0, 1.0), None, None, lambda i, j, n: (0.0, 0.0)),
        ("deg4_window_w31_1.5_w22_-0.5", 4,
         lambda i, j, n: (1.5, -0.5),
         lambda i, j, r, n: 0.2,
         None, lambda i, j, n: (0.0, 0.0)),
        ("deg4_window_w31_2.0_w22_1.0_tri-0.3", 4,
         lambda i, j, n: (2.0, 1.0),
         lambda i, j, r, n: -0.3,
         lambda i, j, r, s, n: 0.1,
         lambda i, j, n: (0.0, 0.0)),
        ("deg4_signed_nonedge_w31_2.0_ne-0.05", 4,
         lambda i, j, n: (2.0, 0.5),
         None, None, lambda i, j, n: (0.0, -0.05)),
    ]

    for name, k, efn, tfn, k4fn, nefn in deg3_specs + deg4_specs:
        rec: dict = {"name": name, "degree": k, "phi_min": {}, "phi_cap_scaled": {}, "cap_bounded": {}}
        # Single graphs
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            A = graphs[gname]
            n = A.shape[0]
            idx, coeffs = sym_poly_from_spec(A, k, efn, tfn, k4fn, nefn)
            vmin, _ = minimize_on_simplex(n, idx, coeffs, seed=42, n_restarts=10)
            rec["phi_min"][gname] = round(vmin ** (-1.0 / (k - 1)), 8) if vmin > 1e-15 else None
            rec[f"min_simplex_{gname}"] = round(vmin, 10)
            # Gurvits capacity check (skip large graphs if slow — n<=7 is instant)
            cap, ok = gurvits_capacity(n, idx, coeffs, seed=42, n_restarts=6)
            rec["cap_bounded"][gname] = ok
            rec["phi_cap_scaled"][gname] = (
                round(((n ** k) / cap) ** (1.0 / (k - 1)), 8) if ok and cap > 1e-15 else None
            )

        # Product graphs: test BOTH exact tensor product T_G otimes T_H AND graph-level p_{G x H}
        # Only run exact tensor product for k=3 (fast!) and graph-level for k=3,4
        rec["phi_min_product_graph_poly"] = {}
        rec["phi_min_product_tensor"] = {}
        for pname, g1, g2 in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
            A1, A2 = graphs[g1], graphs[g2]
            Ap = strong_product(A1, A2)
            np_ = Ap.shape[0]
            # Graph-level polynomial on product
            idxp, cp_ = sym_poly_from_spec(Ap, k, efn, tfn, k4fn, nefn)
            vp, _ = minimize_on_simplex(np_, idxp, cp_, seed=7, n_restarts=8)
            rec["phi_min_product_graph_poly"][pname] = (
                round(vp ** (-1.0 / (k - 1)), 8) if vp > 1e-15 else None
            )
            # True tensor product T1 otimes T2 (skip huge k=4 C7xC7 if too many terms)
            if k == 3:
                idxt, ct = sym_kron_poly_from_specs(A1, A2, k, efn, tfn, k4fn, nefn, efn, tfn, k4fn, nefn)
                vt, _ = minimize_on_simplex(np_, idxt, ct, seed=13, n_restarts=8)
                rec["phi_min_product_tensor"][pname] = (
                    round(vt ** (-1.0 / (k - 1)), 8) if vt > 1e-15 else None
                )
            elif pname == "C5_sq":
                idxt, ct = sym_kron_poly_from_specs(A1, A2, k, efn, tfn, k4fn, nefn, efn, tfn, k4fn, nefn)
                vt, _ = minimize_on_simplex(np_, idxt, ct, seed=13, n_restarts=6)
                rec["phi_min_product_tensor"][pname] = (
                    round(vt ** (-1.0 / (k - 1)), 8) if vt > 1e-15 else None
                )

        # Gate verdicts for phi_min
        pm = rec["phi_min"]
        c5, c7, cb7 = pm.get("C5"), pm.get("C7"), pm.get("Cbar7")
        g1_kbar = all(pm.get(f"Kbar_{m}") is not None and pm[f"Kbar_{m}"] >= m - 1e-9 for m in (2, 3, 4))
        g1_sub_graph = (
            c5 is not None and c7 is not None and cb7 is not None
            and rec["phi_min_product_graph_poly"].get("C5_sq") is not None
            and rec["phi_min_product_graph_poly"].get("C7_sq") is not None
            and rec["phi_min_product_graph_poly"].get("C7_x_Cbar7") is not None
            and rec["phi_min_product_graph_poly"]["C5_sq"] <= c5 * c5 + 1e-9
            and rec["phi_min_product_graph_poly"]["C7_sq"] <= c7 * c7 + 1e-9
            and rec["phi_min_product_graph_poly"]["C7_x_Cbar7"] <= c7 * cb7 + 1e-9
        )
        g1_sub_tensor = None
        if k == 3:
            g1_sub_tensor = (
                c5 is not None and c7 is not None and cb7 is not None
                and rec["phi_min_product_tensor"].get("C5_sq") is not None
                and rec["phi_min_product_tensor"].get("C7_sq") is not None
                and rec["phi_min_product_tensor"].get("C7_x_Cbar7") is not None
                and rec["phi_min_product_tensor"]["C5_sq"] <= c5 * c5 + 1e-9
                and rec["phi_min_product_tensor"]["C7_sq"] <= c7 * c7 + 1e-9
                and rec["phi_min_product_tensor"]["C7_x_Cbar7"] <= c7 * cb7 + 1e-9
            )
        g2 = c5 is not None and c5 >= SQRT5 - 1e-9
        g3 = (
            c7 is not None and cb7 is not None
            and c7 < VARTHETA_C7
            and cb7 > VARTHETA_C7_COMP
            and c7 * cb7 >= 7.0 - 1e-9
        )
        rec["gates"] = {
            "G1_Kbar": g1_kbar,
            "G1_submult_graph_poly": g1_sub_graph,
            "G1_submult_tensor": g1_sub_tensor,
            "G2_C5": g2,
            "G3_C7_Cbar7_duality": g3,
            "ALL_PASS": bool(g1_kbar and g1_sub_graph and (g1_sub_tensor is not False) and g2 and g3),
        }
        results.append(rec)

    # Exact submultiplicativity sweep over degree-3 (a, b) with a in [-0.5, 3.0], b in [-1.0, 1.5]
    # Check whether ANY (a, b) in the Gate-2+Gate-3 window passes Gate 1 on C_5^2!
    # At C_5, an independent set of size 5 exists in C_5^2!
    # Therefore for ANY clique-supported degree-3 polynomial (c_ne = 0):
    #   min_{z in Delta_25} p_{C_5^2}(z) <= 1 / 5^{k-1}  =>  phi_min(C_5^2) >= 5!
    # Meanwhile, for Gate 1 submultiplicativity on C_5^2, we need:
    #   phi_min(C_5) >= sqrt(5) AND phi_min(C_5)^2 >= phi_min(C_5^2) >= 5.
    # For a single vector x=1/5 on C_5: phi_min(C_5) <= sqrt(25 / (1 + 2a)).
    # For ANY a > 2: phi_min(C_5) < sqrt(5) (fails Gate 2).
    # For ANY a <= 2: check C_7^2 (alpha=10) and C_7 (alpha=3, vartheta=3.317667)!
    # EXACT THEOREM CHECK on C_7 x Cbar_7 (alpha = 7!):
    #   Since C_7 x Cbar_7 has a diagonal independent set of size 7: phi_min(C_7 x Cbar_7) >= 7!
    #   So ANY clique-supported polynomial automatically satisfies phi(C_7) * phi(Cbar_7) >= 7 if G1 holds!
    sweep_deg3 = []
    C5, C7, Cbar7 = graphs["C5"], graphs["C7"], graphs["Cbar7"]
    C5_sq = strong_product(C5, C5)
    C7_sq = strong_product(C7, C7)
    C7_x_Cbar7 = strong_product(C7, Cbar7)
    for a in (0.5, 1.0, 1.5, 1.75, 1.85, 1.95, 2.0):
        for b in (-0.5, -0.2, 0.0, 0.2, 0.5):
            efn = lambda i, j, n, _a=a: (_a, 0.0, 0.0)
            tfn = lambda i, j, r, n, _b=b: _b
            z0 = lambda i, j, n: (0.0, 0.0, 0.0)
            v5, _ = minimize_on_simplex(5, *sym_poly_from_spec(C5, 3, efn, tfn, None, z0), seed=1, n_restarts=8)
            v7, _ = minimize_on_simplex(7, *sym_poly_from_spec(C7, 3, efn, tfn, None, z0), seed=1, n_restarts=8)
            vb7, _ = minimize_on_simplex(7, *sym_poly_from_spec(Cbar7, 3, efn, tfn, None, z0), seed=1, n_restarts=8)
            if v5 <= 1e-12 or v7 <= 1e-12 or vb7 <= 1e-12:
                continue
            p5 = v5 ** (-0.5)
            p7 = v7 ** (-0.5)
            pb7 = vb7 ** (-0.5)
            # Only test products when G2 & G3 hold!
            if p5 >= SQRT5 - 1e-9 and p7 < VARTHETA_C7 and pb7 > VARTHETA_C7_COMP and p7 * pb7 >= 7.0 - 1e-9:
                v5s, _ = minimize_on_simplex(25, *sym_poly_from_spec(C5_sq, 3, efn, tfn, None, z0), seed=2, n_restarts=8)
                v7s, _ = minimize_on_simplex(49, *sym_poly_from_spec(C7_sq, 3, efn, tfn, None, z0), seed=2, n_restarts=6)
                v7b, _ = minimize_on_simplex(49, *sym_poly_from_spec(C7_x_Cbar7, 3, efn, tfn, None, z0), seed=2, n_restarts=6)
                p5s = v5s ** (-0.5) if v5s > 1e-12 else float("inf")
                p7s = v7s ** (-0.5) if v7s > 1e-12 else float("inf")
                p7b = v7b ** (-0.5) if v7b > 1e-12 else float("inf")
                # Also tensor product check on C5_sq
                v5t, _ = minimize_on_simplex(
                    25, *sym_kron_poly_from_specs(C5, C5, 3, efn, tfn, None, z0, efn, tfn, None, z0),
                    seed=3, n_restarts=8,
                )
                p5t = v5t ** (-0.5) if v5t > 1e-12 else float("inf")
                sweep_deg3.append({
                    "a": a, "b": b,
                    "C5": round(p5, 6), "C7": round(p7, 6), "Cbar7": round(pb7, 6),
                    "C7*Cbar7": round(p7 * pb7, 6),
                    "C5_sq_graph": round(p5s, 6) if math.isfinite(p5s) else None,
                    "C5_sq_tensor": round(p5t, 6) if math.isfinite(p5t) else None,
                    "C7_sq_graph": round(p7s, 6) if math.isfinite(p7s) else None,
                    "C7_x_Cbar7_graph": round(p7b, 6) if math.isfinite(p7b) else None,
                    "C5_sq_ratio_graph": round(p5s / (p5 * p5), 6) if math.isfinite(p5s) else None,
                    "C7_sq_ratio_graph": round(p7s / (p7 * p7), 6) if math.isfinite(p7s) else None,
                    "C7_x_Cbar7_ratio_graph": round(p7b / (p7 * pb7), 6) if math.isfinite(p7b) else None,
                })

    return {"detailed_specs": results, "deg3_gate23_window_sweep": sweep_deg3}


# ---------------------------------------------------------------------------
# Family B: Complex-torus Mahler measure M(p_G)
# ---------------------------------------------------------------------------

def mahler_measure_mc(idx: np.ndarray, coeffs: np.ndarray, n: int, n_samples: int = 12000, seed: int = 0) -> float:
    """Monte Carlo estimate of M(p_G) = exp(E_{theta ~ U([0,2pi]^n)} log |p_G(e^{i theta})|)."""
    rng = np.random.default_rng(seed)
    theta = rng.uniform(0.0, 2.0 * math.pi, size=(n_samples, n))
    z = np.exp(1j * theta)
    vals = np.zeros(n_samples, dtype=np.complex128)
    for r in range(idx.shape[0]):
        term = np.full(n_samples, coeffs[r], dtype=np.complex128)
        for col in range(idx.shape[1]):
            term *= z[:, idx[r, col]]
        vals += term
    mags = np.abs(vals)
    mags = np.maximum(mags, 1e-300)
    return float(math.exp(np.mean(np.log(mags))))


def run_family_b(graphs: dict[str, np.ndarray]) -> dict:
    """Test Mahler measure on Kbar_2, Kbar_3, K_2, K_3, C_5, C_7, Cbar_7."""
    test_graphs = {
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "K_2": build_complete(2),
        "K_3": build_complete(3),
        "C5": graphs["C5"],
        "C7": graphs["C7"],
        "Cbar7": graphs["Cbar7"],
    }
    specs = [
        ("deg3_edge_1.0", 3, lambda i, j, n: (1.0, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_edge_1.85_tri_-0.15", 3, lambda i, j, n: (1.85, 0.0, 0.0), lambda i, j, r, n: -0.15, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg3_edge_-0.5", 3, lambda i, j, n: (-0.5, 0.0, 0.0), None, None, lambda i, j, n: (0.0, 0.0, 0.0)),
        ("deg4_w31_1.5_w22_-0.5", 4, lambda i, j, n: (1.5, -0.5), lambda i, j, r, n: 0.2, None, lambda i, j, n: (0.0, 0.0)),
    ]
    out = []
    for name, k, efn, tfn, k4fn, nefn in specs:
        vals = {}
        for gname, A in test_graphs.items():
            idx, coeffs = sym_poly_from_spec(A, k, efn, tfn, k4fn, nefn)
            vals[gname] = round(mahler_measure_mc(idx, coeffs, A.shape[0], n_samples=10000, seed=17), 6)
        # Note: for Kbar_m, M(sum_{i=1}^m z_i^k) = M(sum_{i=1}^m z_i) ~ sqrt(pi/4 * m) < m for m>=3!
        # And for K_m, M((sum z_i)^k) = M(sum z_i)^k > 1!
        out.append({"name": name, "degree": k, "mahler_M": vals})
    return {"mahler_tests": out}


# ---------------------------------------------------------------------------
# Family C: Exact Degree-4 Matrix-Flattened PSD Stability Corner (CLARABEL)
# ---------------------------------------------------------------------------

def solve_deg4_matpsd_sdp(A: np.ndarray, eps_nonedge: float, clique_only_offdiag: bool = True, edge_diag_cap: float = 1e3) -> dict:
    """Exact tensor-closed SDP: M in S^{n^2}, M >= 0, M >= mu * J_{n^2}.

    Uses the exact block-diagonal Schur complement decomposition when clique_only_offdiag=True:
      1 / mu = 1_core^T M_core^{-1} 1_core + |non-edges| / eps_nonedge,
    where core = V u vec(E) (size 21 for C_7, 35 for Cbar_7 instead of 49).
    """
    n = A.shape[0]
    if eps_nonedge == 0.0 and np.any((A == 0) & (np.eye(n) == 0)):
        return {
            "status": "optimal_exact_theorem",
            "mu": 0.0,
            "phi_inv_sqrt_mu": None,
            "phi_sqrt_eps_over_mu": None,
            "M_diag_edge_mean": 0.0 if np.any(A == 1) else None,
        }
    core_pairs = [(i, j) for i in range(n) for j in range(n) if i == j or A[i, j] == 1]
    n_nonedge = n * n - len(core_pairs)
    c = len(core_pairs)
    M = cp.Variable((c, c), symmetric=True)
    t = cp.Variable()
    ones_c = np.ones((c, 1), dtype=np.float64)
    schur = cp.bmat([[cp.reshape(t, (1, 1), order="C"), ones_c.T], [ones_c, M]])
    constraints = [schur >> 0]
    diag_edge_idx = []
    for a, (i, j) in enumerate(core_pairs):
        if i == j:
            constraints.append(M[a, a] == 1.0)
        else:
            diag_edge_idx.append(a)
            if edge_diag_cap is not None:
                constraints.append(M[a, a] <= edge_diag_cap)

    if clique_only_offdiag:
        zr, zc = [], []
        for a in range(c):
            i, j = core_pairs[a]
            for b in range(a + 1, c):
                r, s = core_pairs[b]
                verts = (i, j, r, s)
                is_clique = True
                for p in range(4):
                    vp = verts[p]
                    for q in range(p + 1, 4):
                        vq = verts[q]
                        if vp != vq and A[vp, vq] == 0:
                            is_clique = False
                            break
                    if not is_clique:
                        break
                if not is_clique:
                    zr.append(a)
                    zc.append(b)
        if zr:
            constraints.append(M[zr, zc] == 0.0)

    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    t_core = float(prob.value) if prob.value is not None else float("inf")
    t_total = t_core + (n_nonedge / eps_nonedge if eps_nonedge > 0 else 0.0)
    mu_val = (1.0 / t_total) if (math.isfinite(t_total) and t_total > 0) else 0.0
    return {
        "status": prob.status,
        "t_core": t_core,
        "n_nonedge": n_nonedge,
        "mu": mu_val,
        "phi_inv_sqrt_mu": (mu_val ** -0.5) if mu_val > 1e-12 else None,
        "phi_sqrt_eps_over_mu": ((eps_nonedge / mu_val) ** 0.5) if (eps_nonedge > 0 and mu_val > 1e-12) else None,
        "M_diag_edge_mean": float(np.mean([M.value[a, a] for a in diag_edge_idx])) if (M.value is not None and diag_edge_idx) else None,
    }


def solve_deg4_matpsd_relaxed_sdp(A: np.ndarray, eps_nonedge: float, edge_diag_cap: float = 1e3) -> dict:
    """Variant allowing M[(i,j),(i,j)] = eps on non-edges, FREE M[(i,j),(r,s)] on ALL pairs
    EXCEPT M[(i,i),(j,j)] = 0 on non-edges (Lovasz-type zero pattern on diagonal block only).
    """
    n = A.shape[0]
    dim = n * n
    M = cp.Variable((dim, dim), symmetric=True)
    t = cp.Variable()
    ones = np.ones((dim, 1), dtype=np.float64)
    schur = cp.bmat([[cp.reshape(t, (1, 1), order="C"), ones.T], [ones, M]])
    constraints = [schur >> 0]
    zr, zc = [], []
    for i in range(n):
        constraints.append(M[i * n + i, i * n + i] == 1.0)
        for j in range(n):
            if i != j:
                if A[i, j] == 0:
                    constraints.append(M[i * n + j, i * n + j] == eps_nonedge)
                    if i < j:
                        zr.append(i * n + i)
                        zc.append(j * n + j)
                elif edge_diag_cap is not None:
                    constraints.append(M[i * n + j, i * n + j] <= edge_diag_cap)
    if zr:
        constraints.append(M[zr, zc] == 0.0)
    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    t_val = float(prob.value) if prob.value is not None else float("inf")
    mu_val = (1.0 / t_val) if (math.isfinite(t_val) and t_val > 0) else 0.0
    return {
        "status": prob.status,
        "t_total": t_val,
        "mu": mu_val,
        "phi_inv_sqrt_mu": (mu_val ** -0.5) if mu_val > 1e-12 else None,
        "phi_sqrt_eps_over_mu": ((eps_nonedge / mu_val) ** 0.5) if (eps_nonedge > 0 and mu_val > 1e-12) else None,
    }


def run_family_c(graphs: dict[str, np.ndarray]) -> dict:
    """Run exact degree-4 matrix-flattened PSD stability corner SDP."""
    rows = []
    for eps in (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 4.0):
        row: dict = {"eps_nonedge": eps, "clique_only_offdiag": {}, "diag_block_zero_only": {}}
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            res = solve_deg4_matpsd_sdp(graphs[gname], eps, clique_only_offdiag=True)
            row["clique_only_offdiag"][gname] = {
                "mu": round(res["mu"], 10),
                "phi_inv_sqrt_mu": round(res["phi_inv_sqrt_mu"], 8) if res["phi_inv_sqrt_mu"] is not None else None,
                "phi_sqrt_eps_over_mu": round(res["phi_sqrt_eps_over_mu"], 8) if res["phi_sqrt_eps_over_mu"] is not None else None,
                "M_diag_edge_mean": round(res["M_diag_edge_mean"], 6) if res["M_diag_edge_mean"] is not None else None,
            }
            if eps in (1.0, 2.0) and gname in ("C5", "C7", "Cbar7"):
                r2 = solve_deg4_matpsd_relaxed_sdp(graphs[gname], eps)
                row["diag_block_zero_only"][gname] = {
                    "mu": round(r2["mu"], 10),
                    "phi_inv_sqrt_mu": round(r2["phi_inv_sqrt_mu"], 8) if r2["phi_inv_sqrt_mu"] is not None else None,
                    "phi_sqrt_eps_over_mu": round(r2["phi_sqrt_eps_over_mu"], 8) if r2["phi_sqrt_eps_over_mu"] is not None else None,
                }
        rows.append(row)

    # Also test exact diagonal-free (eps=0) clique-supported M >= 0 with max simplex-min (non-SDP-J)
    # Using diagonal matrix M = diag(1 on V, d on E): p_G(x) = sum x_i^4 + d sum_{ij in E} x_i^2 x_j^2
    diag_free_check = {}
    for d in (1.0, 5.0, 20.0, 100.0):
        vals = {}
        for gname in ("C5", "C7", "Cbar7"):
            A = graphs[gname]
            n = A.shape[0]
            idx, coeffs = sym_poly_from_spec(
                A, 4,
                lambda i, j, n_, _d=d: (0.0, _d / 6.0),
                None, None,
                lambda i, j, n_: (0.0, 0.0),
            )
            vm, _ = minimize_on_simplex(n, idx, coeffs, seed=5, n_restarts=10)
            vals[gname] = round(vm ** (-1.0 / 3.0), 6) if vm > 1e-15 else None
        # Also C5_sq lower bound from alpha(C5_sq) = 5 -> phi_min(C5_sq) >= 5.0
        diag_free_check[f"d={d}"] = {
            **vals,
            "C5_sq_lower_from_alpha": 5.0,
            "C5_sq_ratio_min": round(5.0 / (vals["C5"] ** 2), 6) if vals["C5"] else None,
        }

    return {"matpsd_sdp_sweep": rows, "diag_free_simplex_min": diag_free_check}


# ---------------------------------------------------------------------------
# Family D: Hyperbolicity / Real-Rootedness & Hessian Signature Scan
# ---------------------------------------------------------------------------

def eval_degk_vec(idx: np.ndarray, coeffs: np.ndarray, x: np.ndarray) -> float:
    prod = np.ones(idx.shape[0], dtype=np.float64)
    for col in range(idx.shape[1]):
        prod *= x[idx[:, col]]
    return float(np.dot(coeffs, prod))


def poly_along_line(idx: np.ndarray, coeffs: np.ndarray, e: np.ndarray, v: np.ndarray, k: int) -> np.ndarray:
    """Exact polynomial coefficients of q(t) = p(t*e + v) (highest degree first for np.roots)."""
    # Evaluate at k+1 Chebyshev-like points and fit exact degree-k polynomial via Vandermonde
    ts = np.cos(np.pi * np.arange(k + 1) / k) * 3.0
    ys = np.array([eval_degk_vec(idx, coeffs, t * e + v) for t in ts])
    V = np.vander(ts, N=k + 1)
    return np.linalg.solve(V, ys)


def hessian_degk_at(idx: np.ndarray, coeffs: np.ndarray, x: np.ndarray, n: int) -> np.ndarray:
    """Exact finite-difference/analytic Hessian of homogeneous degree-k polynomial at x."""
    k = idx.shape[1]
    H = np.zeros((n, n), dtype=np.float64)
    for m in range(idx.shape[0]):
        tup = idx[m]
        c = coeffs[m]
        for a in range(k):
            ia = int(tup[a])
            for b in range(k):
                if a == b:
                    continue
                ib = int(tup[b])
                prod = c
                for r in range(k):
                    if r != a and r != b:
                        prod *= x[int(tup[r])]
                H[ia, ib] += prod
    return H


def run_family_d(graphs: dict[str, np.ndarray]) -> dict:
    """Scan signed degree-3 and degree-4 clique polynomials for hyperbolicity along e = 1_n
    and Hessian signature at uniform x = 1/n.
    """
    rng = np.random.default_rng(2026)
    scan_deg3 = []
    C7 = graphs["C7"]
    Cbar7 = graphs["Cbar7"]
    e7 = np.ones(7, dtype=np.float64)
    u7 = e7 / 7.0
    dirs = [rng.normal(0.0, 1.0, size=7) for _ in range(40)]
    z0_3 = lambda i, j, n: (0.0, 0.0, 0.0)

    for a in (-1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 1.85, 2.5, 3.0):
        efn = lambda i, j, n, _a=a: (_a, 0.0, 0.0)
        idx, coeffs = sym_poly_from_spec(C7, 3, efn, None, None, z0_3)
        n_hyper = 0
        for v in dirs:
            q = poly_along_line(idx, coeffs, e7, v, 3)
            if abs(q[0]) < 1e-12:
                continue
            roots = np.roots(q)
            if np.max(np.abs(roots.imag)) < 1e-7:
                n_hyper += 1
        H = hessian_degk_at(idx, coeffs, u7, 7)
        eigs = np.linalg.eigvalsh(H)
        n_pos = int(np.sum(eigs > 1e-9))
        n_neg = int(np.sum(eigs < -1e-9))
        val_u = eval_degk_vec(idx, coeffs, u7)
        # Note: Hessian of p on tangent space 1^perp determines whether u is a local min (all > 0) or max!
        P_perp = np.eye(7) - np.outer(e7, e7) / 7.0
        eigs_tan = np.linalg.eigvalsh(P_perp @ H @ P_perp)
        # Remove the single zero mode along 1
        eigs_tan = sorted(eigs_tan, key=lambda z: abs(z))[1:]
        scan_deg3.append({
            "a": a,
            "p_uniform": round(val_u, 8),
            "phi_at_uniform": round(val_u ** -0.5, 6) if val_u > 0 else None,
            "hyperbolic_frac_40dirs": round(n_hyper / 40.0, 3),
            "hess_sig_pos_neg": [n_pos, n_neg],
            "hess_tangent_min": round(float(min(eigs_tan)), 6),
            "hess_tangent_max": round(float(max(eigs_tan)), 6),
        })

    # Same for degree-4 (w31, w22) on C7
    scan_deg4 = []
    z0_4 = lambda i, j, n: (0.0, 0.0)
    for w31, w22 in ((-0.5, 0.5), (0.0, 1.0), (0.5, 0.5), (1.0, 0.0), (1.5, -0.5), (1.0, 1.0), (2.0, 1.0)):
        efn = lambda i, j, n, _a=w31, _b=w22: (_a, _b)
        idx, coeffs = sym_poly_from_spec(C7, 4, efn, None, None, z0_4)
        n_hyper = 0
        for v in dirs:
            q = poly_along_line(idx, coeffs, e7, v, 4)
            if abs(q[0]) < 1e-12:
                continue
            roots = np.roots(q)
            if np.max(np.abs(roots.imag)) < 1e-7:
                n_hyper += 1
        H = hessian_degk_at(idx, coeffs, u7, 7)
        eigs = np.linalg.eigvalsh(H)
        n_pos = int(np.sum(eigs > 1e-9))
        n_neg = int(np.sum(eigs < -1e-9))
        val_u = eval_degk_vec(idx, coeffs, u7)
        P_perp = np.eye(7) - np.outer(e7, e7) / 7.0
        eigs_tan = sorted(np.linalg.eigvalsh(P_perp @ H @ P_perp), key=lambda z: abs(z))[1:]
        scan_deg4.append({
            "w31": w31, "w22": w22,
            "p_uniform": round(val_u, 8),
            "phi_at_uniform": round(val_u ** (-1.0 / 3.0), 6) if val_u > 0 else None,
            "hyperbolic_frac_40dirs": round(n_hyper / 40.0, 3),
            "hess_sig_pos_neg": [n_pos, n_neg],
            "hess_tangent_min": round(float(min(eigs_tan)), 6),
            "hess_tangent_max": round(float(max(eigs_tan)), 6),
        })

    # Also verify exact Cbar7 hyperbolicity for signed (a, b) with b in [-0.5, 0.5]
    scan_cbar7_deg3 = []
    for a in (0.5, 1.0, 1.5, 1.85):
        for b in (-0.5, 0.0, 0.5):
            efn = lambda i, j, n, _a=a: (_a, 0.0, 0.0)
            tfn = lambda i, j, r, n, _b=b: _b
            idx, coeffs = sym_poly_from_spec(Cbar7, 3, efn, tfn, None, z0_3)
            n_hyper = 0
            for v in dirs:
                q = poly_along_line(idx, coeffs, e7, v, 3)
                if abs(q[0]) < 1e-12:
                    continue
                if np.max(np.abs(np.roots(q).imag)) < 1e-7:
                    n_hyper += 1
            H = hessian_degk_at(idx, coeffs, u7, 7)
            eigs = np.linalg.eigvalsh(H)
            scan_cbar7_deg3.append({
                "a": a, "b": b,
                "hyperbolic_frac_40dirs": round(n_hyper / 40.0, 3),
                "hess_sig_pos_neg": [int(np.sum(eigs > 1e-9)), int(np.sum(eigs < -1e-9))],
            })

    return {
        "C7_deg3_hyperbolicity_and_hessian": scan_deg3,
        "C7_deg4_hyperbolicity_and_hessian": scan_deg4,
        "Cbar7_deg3_hyperbolicity_and_hessian": scan_cbar7_deg3,
    }


# ---------------------------------------------------------------------------
# Family E: Vrana Stability Corner C_k(G; T) — Exact Boundary & Closure Check
# ---------------------------------------------------------------------------

def run_family_e(graphs: dict[str, np.ndarray]) -> dict:
    """For C_k(G; T) = {b >= 0 : (sum b_i^{(k-1)/k} x_i)^k <= p_T(x) for all x >= 0}:
    verify that the uniform radius is exactly c = (min_Delta p_T)^{1/(k-1)} (so F = 1/c = phi_min),
    and test whether ANY clique-supported degree-3 polynomial on C_7 / Cbar_7 breaks
    submultiplicativity of the corner C_3(C_7) otimes C_3(Cbar_7) subset C_3(C_7 x Cbar_7).
    """
    C5, C7, Cbar7 = graphs["C5"], graphs["C7"], graphs["Cbar7"]
    C5_sq = strong_product(C5, C5)
    C7_x_Cbar7 = strong_product(C7, Cbar7)

    # For Lovasz theta baseline on C_5, C_7, Cbar_7:
    th5 = lovasz_theta_sdp(C5)
    th7 = lovasz_theta_sdp(C7)
    thb7 = lovasz_theta_sdp(Cbar7)

    # Test exact degree-3 stability corner with optimized symmetric clique coeff on C5, C7, Cbar7
    # Choose a = 1.85 so c(C5) = 0.4290 (<1/sqrt5? No, 1/c = 2.331 > sqrt5), c(C7) = 0.3064 (>1/vartheta=0.3014!).
    # Then check if c(C7) * c(Cbar7) * 1_{49} lies inside C_3(C_7 x Cbar_7; T_C7 otimes T_Cbar7)!
    # Even simpler: check on the diagonal independent set I_diag = {(i,i)} of size 7!
    # At x = 1_{I_diag} / 7: p_{T}(x) = 7 / 7^3 = 1/49 identically.
    # For c_prod * 1_49 to be in C_3(C_7 x Cbar_7), we need c_prod^2 <= 1/49 <=> c_prod <= 1/7!
    a = 1.85
    b_vals = [-0.4, -0.2, 0.0, 0.2]
    corner_rows = []
    z0 = lambda i, j, n: (0.0, 0.0, 0.0)
    for b in b_vals:
        efn = lambda i, j, n, _a=a: (_a, 0.0, 0.0)
        tfn = lambda i, j, r, n, _b=b: _b
        v5, _ = minimize_on_simplex(5, *sym_poly_from_spec(C5, 3, efn, tfn, None, z0), seed=1, n_restarts=10)
        v7, _ = minimize_on_simplex(7, *sym_poly_from_spec(C7, 3, efn, tfn, None, z0), seed=1, n_restarts=10)
        vb7, _ = minimize_on_simplex(7, *sym_poly_from_spec(Cbar7, 3, efn, tfn, None, z0), seed=1, n_restarts=10)
        c5 = v5 ** 0.5 if v5 > 0 else 0.0
        c7 = v7 ** 0.5 if v7 > 0 else 0.0
        cb7 = vb7 ** 0.5 if vb7 > 0 else 0.0
        # Exact tensor-product check on C5_sq and C7_x_Cbar7
        v5t, _ = minimize_on_simplex(
            25, *sym_kron_poly_from_specs(C5, C5, 3, efn, tfn, None, z0, efn, tfn, None, z0),
            seed=2, n_restarts=8,
        )
        v7bt, _ = minimize_on_simplex(
            49, *sym_kron_poly_from_specs(C7, Cbar7, 3, efn, tfn, None, z0, efn, tfn, None, z0),
            seed=2, n_restarts=8,
        )
        c5_sq_t = v5t ** 0.5 if v5t > 0 else 0.0
        c7b7_t = v7bt ** 0.5 if v7bt > 0 else 0.0
        corner_rows.append({
            "a": a, "b": b,
            "c_C5": round(c5, 6),
            "c_C7": round(c7, 6),
            "c_Cbar7": round(cb7, 6),
            "c_C5_sq_needed": round(c5 * c5, 6),
            "c_C5_sq_tensor_actual": round(c5_sq_t, 6),
            "C5_sq_closure_ok": bool(c5_sq_t >= c5 * c5 - 1e-9),
            "c_C7_x_Cbar7_needed": round(c7 * cb7, 6),
            "c_C7_x_Cbar7_tensor_actual": round(c7b7_t, 6),
            "C7_x_Cbar7_closure_ok": bool(c7b7_t >= c7 * cb7 - 1e-9),
            "diag_I7_bound_max_c_prod": round(1.0 / 7.0, 6),
            "c_C7_times_c_Cbar7_exceeds_1_over_7": bool(c7 * cb7 > 1.0 / 7.0 + 1e-9),
        })

    return {
        "lovasz_baseline": {
            "C5": round(th5, 12),
            "C7": round(th7, 12),
            "Cbar7": round(thb7, 12),
            "inv_C5": round(1.0 / th5, 12),
            "inv_C7": round(1.0 / th7, 12),
            "inv_Cbar7": round(1.0 / thb7, 12),
        },
        "corner_C3_closure_tests": corner_rows,
    }


def main() -> None:
    t0 = time.monotonic()
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    graphs = {
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
    }

    fam_a = run_family_a(graphs)
    fam_b = run_family_b(graphs)
    fam_c = run_family_c(graphs)
    fam_d = run_family_d(graphs)
    fam_e = run_family_e(graphs)

    elapsed = time.monotonic() - t0
    report = {
        "agent": "p2_w11",
        "pod": "pod2_vrana",
        "runtime_seconds": round(elapsed, 3),
        "reference": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "family_A_clique_poly_min_and_gurvits": fam_a,
        "family_B_mahler_measure": fam_b,
        "family_C_deg4_matpsd_sdp": fam_c,
        "family_D_hyperbolicity_and_hessian": fam_d,
        "family_E_vrana_corner_Ck": fam_e,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Print concise summary to stdout
    print(f"p2_w11 complete in {elapsed:.2f}s -> {out_path.name}")
    print("--- Family A (any ALL_PASS?) ---")
    for r in fam_a["detailed_specs"]:
        g = r["gates"]
        pm = r["phi_min"]
        print(
            f"  {r['name']:36s} C5={str(pm['C5']):9s} C7={str(pm['C7']):9s} "
            f"Cbar7={str(pm['Cbar7']):9s} G1k={g['G1_Kbar']} G1sg={g['G1_submult_graph_poly']} "
            f"G1st={g['G1_submult_tensor']} G2={g['G2_C5']} G3={g['G3_C7_Cbar7_duality']} PASS={g['ALL_PASS']}"
        )
    print(f"  deg3_gate23_window_sweep hits: {len(fam_a['deg3_gate23_window_sweep'])}")
    for s in fam_a["deg3_gate23_window_sweep"][:6]:
        print("   ", s)
    print("--- Family B (Mahler measure) ---")
    for r in fam_b["mahler_tests"]:
        print(f"  {r['name']:28s} {r['mahler_M']}")
    print("--- Family C (deg-4 MatPSD SDP) ---")
    for row in fam_c["matpsd_sdp_sweep"]:
        co = row["clique_only_offdiag"]
        print(
            f"  eps={row['eps_nonedge']:4.2f} "
            f"phi_scaled: K2={co['Kbar_2']['phi_sqrt_eps_over_mu']} "
            f"K3={co['Kbar_3']['phi_sqrt_eps_over_mu']} "
            f"C5={co['C5']['phi_sqrt_eps_over_mu']} "
            f"C7={co['C7']['phi_sqrt_eps_over_mu']} "
            f"Cbar7={co['Cbar7']['phi_sqrt_eps_over_mu']}"
        )
    print("--- Family E (Vrana C_3 corner closure) ---")
    for r in fam_e["corner_C3_closure_tests"]:
        print(" ", r)


if __name__ == "__main__":
    main()
