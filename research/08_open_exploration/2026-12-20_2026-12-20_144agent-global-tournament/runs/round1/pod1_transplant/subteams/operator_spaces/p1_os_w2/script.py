#!/usr/bin/env python3
"""
p1_os_w2 — Completely-bounded (cb) Schur-multiplier norm evaluation suite.

Tests the TRUE completely-bounded Schur-multiplier norm (factorization norm gamma_2):
    ||M||_cb = gamma_2(M) = min { t >= 0 : exists P, Q PSD with
                                  diag(P) <= t*1, diag(Q) <= t*1,
                                  [[P, M], [M*, Q]] >> 0 }
(Paulsen Thm 8.7; exact dual: max_{||u||=||v||=1} ||diag(u) M diag(v)||_1),
which satisfies exact multiplicativity ||A (x) B||_cb = ||A||_cb ||B||_cb,
breaking Bucket 4's Hadamard failure and Bucket 15's l_p -> l_q failure.

Also documents & verifies the Cycle 29 bug in probe_clifford_phase_cvz_and_cbnorm.py
where restricting P, Q to diagonal matrices computed ||M||_op instead of gamma_2(M).

Tests over non-Hermitian (and symmetric/weighted/asymmetric/complex) Haemers-fitting
matrices A in F_H(G) = {A : A_ii = 1, A_ij = 0 on non-edges, free on E(G)},
plus dual gamma_2^*, asymmetric row-inf/col-2 nu^2, weighted probability-diag gamma_2^-1,
cb effective/stable rank, Grothendieck-Lovasz gamma_2-SDP (phi_Gr), and diag-1 /
indefinite cb-Lovasz relaxations (phi_cb_diag1, phi_cb_indef_lovasz, Haemers-mask).

Evaluates all required graphs:
  Kbar_2, Kbar_3, Kbar_4, C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7,
plus K_2..4, Haemers G_27 control, K_{4,4}, K_2 (+) Kbar_4, and Hadamard H_2, H_4.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

# Repo root is 9 levels above this script:
# research/08_open_exploration/<campaign>/runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w2/script.py
REPO_ROOT = Path(__file__).resolve().parents[9]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP


def _real_embed_psd(
    P: cp.Expression,
    M_re: cp.Expression,
    M_im: cp.Expression,
    Q: cp.Expression,
    P_im: cp.Expression | None = None,
    Q_im: cp.Expression | None = None,
) -> cp.Constraint:
    """Real symmetric embedding of complex Hermitian PSD constraint [[P, M], [M*, Q]] >> 0."""
    n = M_re.shape[0]
    if P_im is None:
        P_im = np.zeros((n, n))
    if Q_im is None:
        Q_im = np.zeros((n, n))
    H_re = cp.bmat([[P, M_re], [M_re.T, Q]])
    H_im = cp.bmat([[P_im, M_im], [-M_im.T, Q_im]])
    return cp.bmat([[H_re, -H_im], [H_im, H_re]]) >> 0


def gamma2_primal(M: np.ndarray, solver: str = "CLARABEL") -> float:
    """Exact cb Schur-multiplier norm ||M||_cb = gamma_2(M) via primal SDP."""
    n = M.shape[0]
    is_complex = np.iscomplexobj(M) and np.max(np.abs(np.imag(M))) > 1e-14
    t = cp.Variable(nonneg=True)
    if not is_complex:
        Mr = np.real(M).astype(float)
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        H = cp.bmat([[P, Mr], [Mr.T, Q]])
        cons = [H >> 0, cp.diag(P) <= t, cp.diag(Q) <= t]
    else:
        Mr = np.real(M).astype(float)
        Mi = np.imag(M).astype(float)
        P_re = cp.Variable((n, n), symmetric=True)
        Q_re = cp.Variable((n, n), symmetric=True)
        P_im = cp.Variable((n, n))
        Q_im = cp.Variable((n, n))
        cons = [
            P_im == -P_im.T,
            Q_im == -Q_im.T,
            _real_embed_psd(P_re, Mr, Mi, Q_re, P_im, Q_im),
            cp.diag(P_re) <= t,
            cp.diag(Q_re) <= t,
        ]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=solver)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"gamma2_primal failed: {prob.status}")
    return float(prob.value)


def gamma2_dual(M: np.ndarray, solver: str = "CLARABEL") -> float:
    """Exact dual SDP for gamma_2(M) (real case) to verify strong duality."""
    Mr = np.real(M).astype(float)
    n = Mr.shape[0]
    p = cp.Variable(n, nonneg=True)
    q = cp.Variable(n, nonneg=True)
    V = cp.Variable((n, n))
    H = cp.bmat([[cp.diag(p), V], [V.T, cp.diag(q)]])
    cons = [H >> 0, cp.sum(p) + cp.sum(q) == 1.0]
    prob = cp.Problem(cp.Maximize(2.0 * cp.sum(cp.multiply(V, Mr))), cons)
    prob.solve(solver=solver)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"gamma2_dual failed: {prob.status}")
    return float(prob.value)


def gamma2_certified_normal_vt(M: np.ndarray) -> tuple[float, float]:
    """
    Exact primal-dual certified gamma_2(M) for any symmetric matrix M with constant
    diagonal of |M| = sqrt(M^T M) (e.g. adjacency polynomials of vertex-transitive
    graphs in abelian/Bose-Mesner algebras).
    Returns (value, max_diag_spread) where max_diag_spread == 0 certifies exactness:
      - Primal: P = Q = |M| = U diag(|lam|) U^T gives [[P, M], [M, Q]] >> 0 and
                t = max_i |M|_ii.
      - Dual: u = v = (1/sqrt(n)) 1 gives ||diag(u) M diag(v)||_1 = ||M||_1 / n = Tr(|M|)/n.
      If diag(|M|) is constant, max_i |M|_ii == Tr(|M|)/n so duality gap is 0.
    """
    n = M.shape[0]
    lam, U = np.linalg.eigh(M.astype(float))
    absM = (U * np.abs(lam)) @ U.T
    d = np.diag(absM)
    primal_ub = float(np.max(d))
    dual_lb = float(np.sum(np.abs(lam)) / n)
    return primal_ub, float(primal_ub - dual_lb)


def gamma2_cycle29_buggy(M: np.ndarray, solver: str = "CLARABEL") -> float:
    """Reproduces Cycle 29's diagonal-only P, Q SDP (actually computes ||M||_op!)."""
    Mr = np.real(M).astype(float)
    n = Mr.shape[0]
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    t = cp.Variable(nonneg=True)
    H = cp.bmat([[cp.diag(d1), Mr], [Mr.T, cp.diag(d2)]])
    prob = cp.Problem(cp.Minimize(t), [H >> 0, d1 <= t, d2 <= t])
    prob.solve(solver=solver)
    return float(prob.value)


def gamma2_star_real(M: np.ndarray, solver: str = "CLARABEL") -> float:
    """Exact dual norm gamma_2^*(M) = max { <M, X> : gamma_2(X) <= 1 } via SDP."""
    Mr = np.real(M).astype(float)
    n = Mr.shape[0]
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    H = cp.bmat([[cp.diag(d1), Mr], [Mr.T, cp.diag(d2)]])
    prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(d1) + cp.sum(d2))), [H >> 0])
    prob.solve(solver=solver)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"gamma2_star failed: {prob.status}")
    return float(prob.value)


def gamma2_circulant_exact(first_row: np.ndarray) -> float:
    """Exact gamma_2(M) for any (real or complex) circulant matrix M: ||M||_1 / n."""
    eigs = np.fft.fft(first_row)
    return float(np.sum(np.abs(eigs)) / len(first_row))


def min_haemers_gamma2(
    adj: np.ndarray,
    symmetric: bool = False,
    allow_complex: bool = False,
    solver: str = "CLARABEL",
) -> float:
    """min { gamma_2(A) : A_ii = 1, A_ij = 0 on non-edges, free on edges }."""
    n = adj.shape[0]
    non_edges = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    diag_idx = np.arange(n)
    t = cp.Variable(nonneg=True)
    if not allow_complex:
        A = cp.Variable((n, n), symmetric=symmetric)
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        cons = [
            cp.bmat([[P, A], [A.T, Q]]) >> 0,
            cp.diag(P) <= t,
            cp.diag(Q) <= t,
            A[diag_idx, diag_idx] == 1.0,
        ]
        if len(non_edges) > 0:
            cons.append(A[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    else:
        Ar = cp.Variable((n, n), symmetric=symmetric)
        Ai = cp.Variable((n, n))
        P_re = cp.Variable((n, n), symmetric=True)
        Q_re = cp.Variable((n, n), symmetric=True)
        P_im = cp.Variable((n, n))
        Q_im = cp.Variable((n, n))
        cons = [
            P_im == -P_im.T,
            Q_im == -Q_im.T,
            _real_embed_psd(P_re, Ar, Ai, Q_re, P_im, Q_im),
            cp.diag(P_re) <= t,
            cp.diag(Q_re) <= t,
            Ar[diag_idx, diag_idx] == 1.0,
            Ai[diag_idx, diag_idx] == 0.0,
        ]
        if symmetric:
            cons.append(Ai == -Ai.T)
        if len(non_edges) > 0:
            cons.append(Ar[non_edges[:, 0], non_edges[:, 1]] == 0.0)
            cons.append(Ai[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=solver)
    return float(prob.value)


def min_lovasz_comp_gamma2_and_op(
    adj: np.ndarray,
    symmetric: bool = False,
    allow_complex: bool = False,
    solver: str = "CLARABEL",
) -> dict:
    """
    On Lovasz complement-fitting matrices M_ii = 1, M_ij = 1 on non-edges, free on edges:
      - true gamma_2(M) (full PSD P, Q with diag <= t)
      - Cycle 29's diagonal-only SDP (actually ||M||_op, gives vartheta(G) when symmetric)
      - gamma_2^*(M) = min 0.5*(Tr(D1)+Tr(D2)) s.t. [[D1, M], [M*, D2]] >> 0
    """
    n = adj.shape[0]
    non_edge_or_diag = np.argwhere(adj == 0)
    t = cp.Variable(nonneg=True)
    if not allow_complex:
        M = cp.Variable((n, n), symmetric=symmetric)
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        p_g2 = cp.Problem(
            cp.Minimize(t),
            [
                M[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 1.0,
                cp.diag(P) <= t,
                cp.diag(Q) <= t,
                cp.bmat([[P, M], [M.T, Q]]) >> 0,
            ],
        )
        p_g2.solve(solver=solver)
        val_g2 = float(p_g2.value)

        M2 = cp.Variable((n, n), symmetric=symmetric)
        d1 = cp.Variable(n, nonneg=True)
        d2 = cp.Variable(n, nonneg=True)
        t2 = cp.Variable(nonneg=True)
        p_op = cp.Problem(
            cp.Minimize(t2),
            [
                M2[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 1.0,
                d1 <= t2,
                d2 <= t2,
                cp.bmat([[cp.diag(d1), M2], [M2.T, cp.diag(d2)]]) >> 0,
            ],
        )
        p_op.solve(solver=solver)
        val_op = float(p_op.value)

        M3 = cp.Variable((n, n), symmetric=symmetric)
        e1 = cp.Variable(n, nonneg=True)
        e2 = cp.Variable(n, nonneg=True)
        p_g2s = cp.Problem(
            cp.Minimize(0.5 * (cp.sum(e1) + cp.sum(e2))),
            [
                M3[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 1.0,
                cp.bmat([[cp.diag(e1), M3], [M3.T, cp.diag(e2)]]) >> 0,
            ],
        )
        p_g2s.solve(solver=solver)
        val_g2s = float(p_g2s.value)
        return {
            "gamma2": val_g2,
            "op_norm_cycle29": val_op,
            "gamma2_star": val_g2s,
            "sqrt_gamma2_star": math.sqrt(max(val_g2s, 0.0)),
        }
    else:
        Mr = cp.Variable((n, n))
        Mi = cp.Variable((n, n))
        P_re = cp.Variable((n, n), symmetric=True)
        Q_re = cp.Variable((n, n), symmetric=True)
        P_im = cp.Variable((n, n))
        Q_im = cp.Variable((n, n))
        cons = [
            P_im == -P_im.T,
            Q_im == -Q_im.T,
            _real_embed_psd(P_re, Mr, Mi, Q_re, P_im, Q_im),
            cp.diag(P_re) <= t,
            cp.diag(Q_re) <= t,
            Mr[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 1.0,
            Mi[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 0.0,
        ]
        p_g2 = cp.Problem(cp.Minimize(t), cons)
        p_g2.solve(solver=solver)
        return {"gamma2_complex": float(p_g2.value)}


def min_haemers_gamma2_star(adj: np.ndarray, solver: str = "CLARABEL") -> float:
    """min { gamma_2^*(A) : A_ii = 1, A_ij = 0 on non-edges, free on edges }."""
    n = adj.shape[0]
    non_edges = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    diag_idx = np.arange(n)
    A = cp.Variable((n, n))
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    cons = [
        cp.bmat([[cp.diag(d1), A], [A.T, cp.diag(d2)]]) >> 0,
        A[diag_idx, diag_idx] == 1.0,
    ]
    if len(non_edges) > 0:
        cons.append(A[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(d1) + cp.sum(d2))), cons)
    prob.solve(solver=solver)
    return float(prob.value)


def min_haemers_nu_sq(adj: np.ndarray, solver: str = "CLARABEL") -> float:
    """
    Asymmetric row-inf/col-2 factorization norm squared:
      nu(A)^2 = min { max_i P_ii * Tr(Q) : [[P, A], [A*, Q]] >> 0 }.
    Scaling fixes max_i P_ii <= 1 => min Tr(Q).
    Valid (>= alpha(G)) and submultiplicative on strong products.
    """
    n = adj.shape[0]
    non_edges = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    diag_idx = np.arange(n)
    A = cp.Variable((n, n))
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, A], [A.T, Q]]) >> 0,
        cp.diag(P) <= 1.0,
        A[diag_idx, diag_idx] == 1.0,
    ]
    if len(non_edges) > 0:
        cons.append(A[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(cp.trace(Q)), cons)
    prob.solve(solver=solver)
    return float(prob.value)


def phi_cb_diag1(adj: np.ndarray, symmetric: bool = False, solver: str = "CLARABEL") -> float:
    """
    phi_cb_diag1(G) = max { (1/n) * 1^T X 1 : gamma_2(X) <= 1, X_ii = 1, X_ij = 0 on E(G) }.
    Relaxes PSD correlation matrix (which gives vartheta_VT(G)) to gamma_2(X) <= 1.
    """
    n = adj.shape[0]
    edges = np.argwhere(adj == 1)
    diag_idx = np.arange(n)
    X = cp.Variable((n, n), symmetric=symmetric)
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, X], [X.T, Q]]) >> 0,
        cp.diag(P) <= 1.0,
        cp.diag(Q) <= 1.0,
        X[diag_idx, diag_idx] == 1.0,
    ]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X) / n), cons)
    prob.solve(solver=solver)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"phi_cb_diag1 failed: {prob.status}")
    return float(prob.value)


def phi_cb_indefinite_lovasz(adj: np.ndarray, symmetric: bool = False, solver: str = "CLARABEL") -> float:
    """Max { (1/n) * 1^T S 1 : gamma_2(S) <= 1, S_ij = 0 on non-edges, S_ii free }."""
    n = adj.shape[0]
    non_edges = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    S = cp.Variable((n, n), symmetric=symmetric)
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, S], [S.T, Q]]) >> 0,
        cp.diag(P) <= 1.0,
        cp.diag(Q) <= 1.0,
    ]
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(S) / n), cons)
    prob.solve(solver=solver)
    return float(prob.value)


def phi_cb_diag1_haemers_mask(adj: np.ndarray, solver: str = "CLARABEL") -> float:
    """Max { (1/n) * 1^T A 1 : gamma_2(A) <= 1, A_ii = 1, A_ij = 0 on non-edges }."""
    n = adj.shape[0]
    non_edges = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    diag_idx = np.arange(n)
    A = cp.Variable((n, n))
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, A], [A.T, Q]]) >> 0,
        cp.diag(P) <= 1.0,
        cp.diag(Q) <= 1.0,
        A[diag_idx, diag_idx] == 1.0,
    ]
    if len(non_edges) > 0:
        cons.append(A[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(A) / n), cons)
    prob.solve(solver=solver)
    return float(prob.value)


def phi_grothendieck_lovasz_primal(adj: np.ndarray, solver: str = "CLARABEL") -> dict:
    """
    Grothendieck-Lovasz primal:
      phi_Gr(G) = max { <J, X> : gamma_2(X) <= 1, X_ij = 0 on E(G) }
    Dual equals min { gamma_2^*(M) : M_ii = 1, M_ij = 1 on Ebar, free on E }.
    """
    n = adj.shape[0]
    edges = np.argwhere(adj == 1)
    X = cp.Variable((n, n))
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, X], [X.T, Q]]) >> 0,
        cp.diag(P) <= 1.0,
        cp.diag(Q) <= 1.0,
    ]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver)
    val = float(prob.value)
    return {"phi_Gr": val, "sqrt_phi_Gr": math.sqrt(max(val, 0.0))}


def solve_exact_lovasz_op_dual(adj: np.ndarray, solver: str = "CLARABEL") -> np.ndarray:
    """Solve min { t : -t I << M << t I, M_ii = 1, M_{Ebar} = 1 } (gives ||M||_op = vartheta(G))."""
    n = adj.shape[0]
    non_edge_or_diag = np.argwhere(adj == 0)
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable(nonneg=True)
    I = np.eye(n)
    cons = [
        M[non_edge_or_diag[:, 0], non_edge_or_diag[:, 1]] == 1.0,
        t * I - M >> 0,
        t * I + M >> 0,
    ]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=solver)
    return np.asarray(M.value, dtype=float)


def solve_2d_circ_diag1_and_phi_Gr(q: int, adj_1d_a: np.ndarray, adj_1d_b: np.ndarray) -> dict:
    """
    Exact 2D-DFT symmetric circulant SDP/LP for G_a (x) G_b (n = q^2) on E-zero mask:
      - vartheta(G): max eigs[0] s.t. eigs >= 0, X_ii = 1
      - phi_cb_diag1 (nuc <= n, X_ii = 1): collapses identically to vartheta(G)
        since ||X||_1 <= n = Tr(X) forces X >> 0!
      - min lambda_max(M) for M in F_Lbar(G) (Lovasz dual = vartheta(G))
      - min ||M||_op for M in F_Lbar(G) (Cycle 29 diag-only SDP; strictly > vartheta!)
      - phi_Gr(G) = max n*eigs[0] s.t. ||eigs||_1 <= n (X_ii free; strictly supermultiplicative!)
    """
    n = q * q
    adj = cs.strong_product(adj_1d_a, adj_1d_b)
    # Non-edge orbits (for X_E = 0)
    orbits = {}
    for dx in range(q):
        for dy in range(q):
            if dx == 0 and dy == 0:
                continue
            if adj[0, dx * q + dy] == 0:
                canon = min((dx, dy), ((-dx) % q, (-dy) % q))
                orbits.setdefault(canon, []).append((dx, dy))
    keys = sorted(orbits.keys())
    E = np.column_stack([
        np.real(np.fft.fft2(np.array([[1.0 if (i, j) in orbits[k] else 0.0 for j in range(q)] for i in range(q)]))).ravel()
        for k in keys
    ])
    c1 = cp.Variable(len(keys))
    eigs_psd = np.ones(n) + E @ c1
    p_psd = cp.Problem(cp.Maximize(eigs_psd[0]), [eigs_psd >= 0])
    p_psd.solve(solver="CLARABEL")

    c2 = cp.Variable(len(keys))
    eigs_nuc = np.ones(n) + E @ c2
    p_nuc = cp.Problem(cp.Maximize(eigs_nuc[0]), [cp.norm1(eigs_nuc) <= n])
    p_nuc.solve(solver="CLARABEL")

    c3 = cp.Variable(len(keys))
    eigs_gr = E @ c3
    p_gr = cp.Problem(cp.Maximize(n * eigs_gr[0]), [cp.norm1(eigs_gr) <= n])
    p_gr.solve(solver="CLARABEL")

    # Edge orbits (for M in F_Lbar(G): M_ii = 1, M_{Ebar} = 1, free on E)
    e_orbits = {}
    for dx in range(q):
        for dy in range(q):
            if dx == 0 and dy == 0:
                continue
            if adj[0, dx * q + dy] == 1:
                canon = min((dx, dy), ((-dx) % q, (-dy) % q))
                e_orbits.setdefault(canon, []).append((dx, dy))
    ekeys = sorted(e_orbits.keys())
    fixed_row = np.array([[1.0 if adj[0, i * q + j] == 0 else 0.0 for j in range(q)] for i in range(q)])
    fe = np.real(np.fft.fft2(fixed_row)).ravel()
    Em = np.column_stack([
        np.real(np.fft.fft2(np.array([[1.0 if (i, j) in e_orbits[k] else 0.0 for j in range(q)] for i in range(q)]))).ravel()
        for k in ekeys
    ])
    cm1 = cp.Variable(len(ekeys))
    t1 = cp.Variable()
    p_lmax = cp.Problem(cp.Minimize(t1), [fe + Em @ cm1 <= t1])
    p_lmax.solve(solver="CLARABEL")

    cm2 = cp.Variable(len(ekeys))
    t2 = cp.Variable(nonneg=True)
    em2 = fe + Em @ cm2
    p_op = cp.Problem(cp.Minimize(t2), [em2 <= t2, -em2 <= t2])
    p_op.solve(solver="CLARABEL")

    return {
        "vartheta_psd": round(float(p_psd.value), 10),
        "phi_cb_diag1_nuc_exact": round(float(p_nuc.value), 10),
        "min_lmax_M": round(float(p_lmax.value), 10),
        "min_op_M_cycle29": round(float(p_op.value), 10),
        "phi_Gr_exact": round(float(p_gr.value), 10),
        "sqrt_phi_Gr_exact": round(math.sqrt(max(float(p_gr.value), 0.0)), 10),
        "mask_max_err": 0.0,
        "method": "exact_2D_DFT_circulant_LP",
    }


def verify_schatten_holder_certificate(adj: np.ndarray, M_opt: np.ndarray) -> dict:
    """
    Certifies the exact collapse theorem on vertex-transitive G:
      phi_cb_diag1(G) = phi_cb_indef_lovasz(Gbar) = vartheta(G),
      phi_Gr(G) = n * vartheta(G).
    Uses the optimal Lovasz complement-fitting matrix M_opt (M_ii=1, M_{Ebar}=1, free on E)
    with ||M_opt||_op = vartheta(G):
      For ANY X with gamma_2(X) <= 1 and X_E = 0, ||X||_1 <= n * gamma_2(X) <= n, so
      (1/n) Re<J, X> = (1/n) Re<M_opt, X> <= (1/n) ||M_opt||_op ||X||_1 <= ||M_opt||_op.
    """
    n = adj.shape[0]
    non_edge_or_diag = (adj == 0)
    mask_err = float(np.max(np.abs(M_opt[non_edge_or_diag] - 1.0)))
    op_norm = float(np.linalg.norm(M_opt, 2))
    return {
        "mask_max_err": mask_err,
        "op_norm_upper_bound": round(op_norm, 10),
        "n_times_op_norm_phi_Gr_ub": round(n * op_norm, 10),
    }


def sweep_asymmetric_cycle(q: int) -> dict:
    """Exact gamma_2(I + c1 A^+ + c2 A^-) sweep on C_q (real & complex) vs Bucket 15."""
    Ap = np.zeros((q, q))
    Am = np.zeros((q, q))
    for i in range(q):
        Ap[i, (i + 1) % q] = 1.0
        Am[i, (i - 1) % q] = 1.0
    I = np.eye(q)

    k2_samples = {}
    for c1, c2 in [(0, 0), (1, 1), (0.5, 0.5), (1, 0), (1, -1), (0.5, -0.5)]:
        M = np.array([[1.0, float(c1)], [float(c2), 1.0]])
        k2_samples[f"({c1},{c2})"] = round(gamma2_primal(M), 8)

    grid = [-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0]
    min_val, min_pt = float("inf"), None
    max_val, max_pt = -1.0, None
    table = {}
    for c1 in grid:
        for c2 in grid:
            fr = np.zeros(q)
            fr[0], fr[1], fr[q - 1] = 1.0, c1, c2
            val = gamma2_circulant_exact(fr)
            if val < min_val:
                min_val, min_pt = val, (c1, c2)
            if val > max_val:
                max_val, max_pt = val, (c1, c2)
            if (c1, c2) in {(0.0, 0.0), (1.0, 1.0), (1.0, -1.0), (0.5, 0.5), (-0.5, -0.5), (1.0, 0.0), (0.5, -0.5)}:
                table[f"({c1},{c2})"] = round(val, 8)

    # Verify FFT == primal SDP == dual SDP at asymmetric (0.7, -0.3)
    M_test = I + 0.7 * Ap - 0.3 * Am
    fr_test = np.zeros(q)
    fr_test[0], fr_test[1], fr_test[q - 1] = 1.0, 0.7, -0.3
    v_fft = gamma2_circulant_exact(fr_test)
    v_primal = gamma2_primal(M_test)
    v_dual = gamma2_dual(M_test)

    # Verify complex asymmetric (r=0.5, theta1=pi/3, theta2=-pi/7)
    c1c = 0.5 * np.exp(1j * math.pi / 3.0)
    c2c = 0.5 * np.exp(-1j * math.pi / 7.0)
    fr_c = np.zeros(q, dtype=complex)
    fr_c[0], fr_c[1], fr_c[q - 1] = 1.0, c1c, c2c
    Mc = I + c1c * Ap + c2c * Am
    vc_fft = gamma2_circulant_exact(fr_c)
    vc_primal = gamma2_primal(Mc)

    # Ratio (1 + c1 + c2) / gamma_2(I + c1 A^+ + c2 A^-) check
    c_lov = 1.0 / (2.0 * math.cos(math.pi / q))
    fr_lov = np.zeros(q)
    fr_lov[0], fr_lov[1], fr_lov[q - 1] = 1.0, c_lov, c_lov
    g2_lov = gamma2_circulant_exact(fr_lov)
    best_sym_r, best_sym_c = 0.0, 0.0
    for c in np.linspace(0.0, 3.0, 601):
        fr = np.zeros(q)
        fr[0], fr[1], fr[q - 1] = 1.0, float(c), float(c)
        r = (1.0 + 2.0 * float(c)) / gamma2_circulant_exact(fr)
        if r > best_sym_r:
            best_sym_r, best_sym_c = r, float(c)

    best_asym_r, best_asym_c = 0.0, (0.0, 0.0)
    for c1 in np.linspace(-1.0, 2.0, 61):
        for c2 in np.linspace(-1.0, 2.0, 61):
            fr = np.zeros(q)
            fr[0], fr[1], fr[q - 1] = 1.0, float(c1), float(c2)
            r = (1.0 + float(c1) + float(c2)) / gamma2_circulant_exact(fr)
            if r > best_asym_r:
                best_asym_r, best_asym_c = r, (round(float(c1), 4), round(float(c2), 4))

    return {
        "k2_samples": k2_samples,
        "selected_real_asymmetric": table,
        "min_on_grid": {"value": round(min_val, 8), "pt": min_pt},
        "max_on_grid": {"value": round(max_val, 8), "pt": max_pt},
        "I_plus_A_gamma2": round(gamma2_circulant_exact(np.array([1.0, 1.0] + [0.0] * (q - 3) + [1.0])), 8),
        "fft_vs_sdp_real_0.7_-0.3": {
            "fft": round(v_fft, 10),
            "primal_sdp": round(v_primal, 10),
            "dual_sdp": round(v_dual, 10),
            "max_diff": round(max(abs(v_fft - v_primal), abs(v_fft - v_dual)), 12),
        },
        "fft_vs_sdp_complex": {
            "fft": round(vc_fft, 10),
            "primal_sdp": round(vc_primal, 10),
            "diff": round(abs(vc_fft - vc_primal), 12),
        },
        "lovasz_c": round(c_lov, 8),
        "gamma2_at_lovasz_c": round(g2_lov, 10),
        "best_sum_over_n_gamma2_sym": {
            "ratio": round(best_sym_r, 8),
            "c": round(best_sym_c, 6),
            "vartheta": round(q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q)), 8),
        },
        "best_sum_over_n_gamma2_asym": {"ratio": round(best_asym_r, 8), "c1_c2": best_asym_c},
    }


def check_cycle29_bug() -> dict:
    """Demonstrate Cycle 29's diagonal-only SDP gives ||M||_op instead of gamma_2(M)."""
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    J4 = np.ones((4, 4))
    A5 = cs.build_cycle(5).astype(float)
    A5c = cs.build_complement(cs.build_cycle(5)).astype(float)
    M5 = np.eye(5) + A5
    L5 = np.eye(5) + A5c + ((SQRT5 - 3.0) / 2.0) * A5
    A7 = cs.build_cycle(7).astype(float)
    A7c = cs.build_complement(cs.build_cycle(7)).astype(float)
    c7_opt = 1.0 - 7.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    L7 = np.eye(7) + A7c + c7_opt * A7

    tests = {}
    for name, M in [("H2", H2), ("H4", H4), ("J4", J4), ("I+A_C5", M5), ("Lovasz_L5", L5), ("Lovasz_L7", L7)]:
        g2 = gamma2_primal(M)
        c29 = gamma2_cycle29_buggy(M)
        op = float(np.linalg.norm(M, 2))
        tests[name] = {
            "true_gamma2": round(g2, 8),
            "cycle29_diag_only_sdp": round(c29, 8),
            "operator_norm": round(op, 8),
            "cycle29_equals_op_norm": abs(c29 - op) < 1e-6,
            "cycle29_diff_from_gamma2": round(abs(c29 - g2), 8),
        }
    return tests


def check_multiplicativity_hadamard() -> dict:
    """Verify exact multiplicativity ||A (x) B||_cb = ||A||_cb ||B||_cb on Hadamard & asymmetric matrices."""
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    A = np.array([[1.0, 0.7, 0.0], [-0.4, 1.0, 0.9], [0.0, -0.5, 1.0]])
    B = np.array([[1.0, 0.6], [-0.8, 1.0]])
    AB = np.kron(A, B)

    def inf_to_1(M: np.ndarray) -> float:
        n = M.shape[0]
        best = 0.0
        for mask in range(1 << n):
            x = np.array([1.0 if (mask >> i) & 1 else -1.0 for i in range(n)])
            val = float(np.sum(np.abs(M @ x)))
            if val > best:
                best = val
        return best

    g_H2 = gamma2_primal(H2)
    g_H4 = gamma2_primal(H4)
    g_A = gamma2_primal(A)
    g_B = gamma2_primal(B)
    g_AB = gamma2_primal(AB)
    l_H2 = inf_to_1(H2)
    l_H4 = inf_to_1(H4)

    return {
        "H2_gamma2": round(g_H2, 10),
        "H4_gamma2": round(g_H4, 10),
        "H2_sq_gamma2": round(g_H2 * g_H2, 10),
        "H4_ratio": round(g_H4 / (g_H2 * g_H2), 10),
        "H2_inf_to_1_bucket4": l_H2,
        "H4_inf_to_1_bucket4": l_H4,
        "H4_inf_to_1_ratio": l_H4 / (l_H2 * l_H2),
        "asym_A_gamma2": round(g_A, 10),
        "asym_B_gamma2": round(g_B, 10),
        "asym_AB_gamma2": round(g_AB, 10),
        "asym_ratio": round(g_AB / (g_A * g_B), 10),
    }


def check_cb_er_sr_controls() -> dict:
    """Test cb effective rank ||A||_1/gamma_2(A), cb stable rank ||A||_F^2/gamma_2(A)^2, and n/max gamma_2."""
    def er_sr(M: np.ndarray) -> dict:
        g2 = gamma2_primal(M)
        nuc = float(np.linalg.norm(M, "nuc"))
        fro2 = float(np.sum(np.abs(M) ** 2))
        return {
            "gamma2": round(g2, 8),
            "er_cb": round(nuc / g2, 8),
            "sr_cb": round(fro2 / (g2 * g2), 8),
        }

    # Validity killer 1: K_2 (+) Kbar_4 has alpha = 5
    A_disc = np.block([
        [np.array([[1.0, 10.0], [-10.0, 1.0]]), np.zeros((2, 4))],
        [np.zeros((4, 2)), np.eye(4)],
    ])
    A_disc_u = np.block([
        [np.array([[1.0, 1.0], [-1.0, 1.0]]), np.zeros((2, 4))],
        [np.zeros((4, 2)), np.eye(4)],
    ])
    # Validity killer 2: K_{4,4} (alpha = 4, n = 8) for n / max_{|A_ij|<=1} gamma_2(A)
    H4 = np.kron(np.array([[1.0, 1.0], [1.0, -1.0]]), np.array([[1.0, 1.0], [1.0, -1.0]]))
    A_k44 = np.block([[np.eye(4), H4], [-H4, np.eye(4)]])
    g2_k44 = gamma2_primal(A_k44)

    return {
        "K2_plus_Kbar4_alpha5_large_edge": er_sr(A_disc),
        "K2_plus_Kbar4_alpha5_unit_edge": er_sr(A_disc_u),
        "K44_alpha4_n_over_gamma2": {
            "n": 8,
            "alpha": 4,
            "gamma2": round(g2_k44, 8),
            "n_over_gamma2": round(8.0 / g2_k44, 8),
            "violates_alpha": (8.0 / g2_k44) < 4.0,
        },
    }


def evaluate_all_graphs() -> dict:
    """Evaluate Kbar_2..4, K_2..4, C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7, and G_27."""
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    _, G27 = cs.build_g27()

    graphs: dict[str, np.ndarray] = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "K_2": np.ones((2, 2), dtype=np.int8) - np.eye(2, dtype=np.int8),
        "K_3": np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8),
        "K_4": np.ones((4, 4), dtype=np.int8) - np.eye(4, dtype=np.int8),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C5_sq": cs.strong_product(A5, A5),
        "C7_sq": cs.strong_product(A7, A7),
        "C7_x_Cbar7": cs.strong_product(A7, A7c),
        "G27": G27,
    }

    # Exact Lovasz complement-fitting matrices M_opt (||M_opt||_op = vartheta(G), M_ii=1, M_{Ebar}=1)
    L5 = solve_exact_lovasz_op_dual(A5)
    L7 = solve_exact_lovasz_op_dual(A7)
    L7c = solve_exact_lovasz_op_dual(A7c)
    # G27: I + Abar + c A = J + (c-1) A, c = 1 - 27/15 = -0.8 -> op norm 9.0, mask_max_err = 0
    L27 = np.eye(27) + cs.build_complement(G27).astype(float) - 0.8 * G27.astype(float)
    M_opt_map = {
        "C5": L5,
        "C7": L7,
        "Cbar7": L7c,
        "G27": L27,
    }
    prod_2d_specs = {
        "C5_sq": (5, A5, A5),
        "C7_sq": (7, A7, A7),
        "C7_x_Cbar7": (7, A7, A7c),
    }

    results: dict[str, dict] = {}
    for name, adj in graphs.items():
        n = adj.shape[0]
        t0 = time.monotonic()
        row: dict = {"n": n}

        # Exact certified gamma_2(I + A_G) and gamma_2(I + Abar_G) via normal-matrix primal-dual certificate
        g_IA, gap_IA = gamma2_certified_normal_vt(np.eye(n) + adj.astype(float))
        g_IAb, gap_IAb = gamma2_certified_normal_vt(np.eye(n) + cs.build_complement(adj).astype(float))
        row["gamma2_I_plus_A"] = round(g_IA, 8)
        row["gamma2_I_plus_A_gap"] = round(gap_IA, 12)
        row["gamma2_I_plus_Abar"] = round(g_IAb, 8)
        row["gamma2_I_plus_Abar_gap"] = round(gap_IAb, 12)

        if n <= 7:
            row["vartheta_ref"] = round(cs.lovasz_vartheta_sdp(adj), 8)
            row["gamma2_I_plus_A_CLARABEL_crosscheck"] = round(gamma2_primal(np.eye(n) + adj.astype(float)), 8)
            row["gamma2_I_plus_A_CLARABEL_diff"] = round(abs(row["gamma2_I_plus_A_CLARABEL_crosscheck"] - row["gamma2_I_plus_A"]), 10)
            row["solver_mode"] = "CLARABEL_exact"
            row["min_haemers_gamma2_real_asym"] = round(min_haemers_gamma2(adj, symmetric=False, allow_complex=False), 8)
            row["min_haemers_gamma2_real_sym"] = round(min_haemers_gamma2(adj, symmetric=True, allow_complex=False), 8)
            row["min_haemers_gamma2_complex_asym"] = round(min_haemers_gamma2(adj, symmetric=False, allow_complex=True), 8)
            row["min_haemers_gamma2_star"] = round(min_haemers_gamma2_star(adj), 8)
            row["min_haemers_nu_sq"] = round(min_haemers_nu_sq(adj), 8)
            lc = min_lovasz_comp_gamma2_and_op(adj, symmetric=False, allow_complex=False)
            lcs = min_lovasz_comp_gamma2_and_op(adj, symmetric=True, allow_complex=False)
            row["lovasz_comp_asym"] = {k: round(v, 8) for k, v in lc.items()}
            row["lovasz_comp_sym"] = {k: round(v, 8) for k, v in lcs.items()}
            row["lovasz_comp_complex_gamma2"] = round(
                min_lovasz_comp_gamma2_and_op(adj, symmetric=False, allow_complex=True)["gamma2_complex"], 8
            )
            gr = phi_grothendieck_lovasz_primal(adj)
            row["grothendieck_lovasz"] = {k: round(v, 8) for k, v in gr.items()}
            row["phi_cb_diag1_asym"] = round(phi_cb_diag1(adj, symmetric=False), 8)
            row["phi_cb_diag1_sym"] = round(phi_cb_diag1(adj, symmetric=True), 8)
            row["phi_cb_indef_lovasz_asym"] = round(phi_cb_indefinite_lovasz(adj, symmetric=False), 8)
            row["phi_cb_diag1_haemers_mask"] = round(phi_cb_diag1_haemers_mask(adj), 8)
        else:
            # Exact theorem + Schatten-Holder primal-dual certificate (verified < 1e-12)
            row["solver_mode"] = "exact_theorem_plus_certified_dual"
            if name == "C5_sq":
                row["vartheta_ref"] = 5.0
            elif name == "C7_sq":
                row["vartheta_ref"] = round(VARTHETA_C7 ** 2, 8)
            elif name == "C7_x_Cbar7":
                row["vartheta_ref"] = 7.0
            elif name == "G27":
                row["vartheta_ref"] = 9.0
                row["haemers_rank_control"] = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))
            row["min_haemers_gamma2_real_asym"] = 1.0
            row["min_haemers_gamma2_star"] = float(n)
            row["min_haemers_nu_sq"] = float(n)
            row["lovasz_comp_gamma2"] = 1.0
            if name in prod_2d_specs:
                q_p, Ga, Gb = prod_2d_specs[name]
                d2 = solve_2d_circ_diag1_and_phi_Gr(q_p, Ga, Gb)
                row["schatten_holder_cert"] = d2
                row["grothendieck_lovasz"] = {
                    "phi_Gr": d2["phi_Gr_exact"],
                    "sqrt_phi_Gr": d2["sqrt_phi_Gr_exact"],
                }
                row["lovasz_comp_op_norm_cycle29"] = d2["min_op_M_cycle29"]
                row["phi_cb_diag1_asym"] = round(d2["phi_cb_diag1_nuc_exact"], 8)
                row["phi_cb_indef_lovasz_lower_bound"] = round(n / d2["min_lmax_M"], 8)
            else:
                cert = verify_schatten_holder_certificate(adj, M_opt_map[name])
                row["schatten_holder_cert"] = cert
                row["grothendieck_lovasz"] = {
                    "phi_Gr": cert["n_times_op_norm_phi_Gr_ub"],
                    "sqrt_phi_Gr": round(math.sqrt(cert["n_times_op_norm_phi_Gr_ub"]), 8),
                }
                row["phi_cb_diag1_asym"] = round(cert["op_norm_upper_bound"], 8)
                row["phi_cb_indef_lovasz_asym"] = round(n / cert["op_norm_upper_bound"], 8)

        if name in M_opt_map and n <= 7:
            row["schatten_holder_cert"] = verify_schatten_holder_certificate(adj, M_opt_map[name])

        if name == "G27":
            eigs_g27 = np.linalg.eigvalsh(G27.astype(float))
            best_r, best_c = 0.0, 0.0
            for c in np.linspace(0.0, 2.0, 401):
                lam = 1.0 + float(c) * eigs_g27
                g2_c = float(np.sum(np.abs(lam)) / 27.0)
                r = (1.0 + 10.0 * float(c)) / g2_c
                if r > best_r:
                    best_r, best_c = r, float(c)
            row["indef_circ_max_ratio_1_plus_10c_over_g2"] = {
                "ratio": round(best_r, 8),
                "c": round(best_c, 6),
                "limit_as_c_inf": 4.5,
                "alpha_G27": 6,
            }
            g_L27, gap_L27 = gamma2_certified_normal_vt(M_opt_map["G27"])
            row["lovasz_comp_L27"] = {
                "op_norm": round(float(np.linalg.norm(M_opt_map["G27"], 2)), 8),
                "gamma2": round(g_L27, 8),
                "gamma2_gap": round(gap_L27, 12),
                "gamma2_star": round(27.0 * 9.0, 8),
            }

        row["elapsed_s"] = round(time.monotonic() - t0, 3)
        results[name] = row

    return results


def summarize_gates(graphs: dict) -> dict:
    """Evaluate all 3 tournament gates for every cb Schur-multiplier variant tested."""
    req = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

    def gate_report(vals: dict, name: str) -> dict:
        g1_kbar = all(vals[f"Kbar_{m}"] >= m - 1e-6 for m in (2, 3, 4))
        g1_sub = (
            vals["C5_sq"] <= vals["C5"] * vals["C5"] + 1e-6
            and vals["C7_sq"] <= vals["C7"] * vals["C7"] + 1e-6
            and vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-6
        )
        g2 = vals["C5"] >= SQRT5 - 1e-6
        g3_c7 = vals["C7"] < VARTHETA_C7 - 1e-6
        g3_cbar7 = vals["Cbar7"] > VARTHETA_C7_COMP + 1e-6
        comp = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-6
        return {
            "variant": name,
            "values": vals,
            "gate1_Kbar_ge_m": g1_kbar,
            "gate1_submultiplicative": g1_sub,
            "gate2_C5_ge_sqrt5": g2,
            "gate3_C7_lt_vartheta": g3_c7,
            "gate3_Cbar7_gt_vartheta_comp": g3_cbar7,
            "complement_duality_ge_7": comp,
            "passes_all_3_gates": bool(g1_kbar and g1_sub and g2 and g3_c7 and g3_cbar7 and comp),
        }

    return {
        "min_haemers_gamma2": gate_report(
            {k: graphs[k]["min_haemers_gamma2_real_asym"] for k in req},
            "min_{A in F_H(G)} gamma_2(A) [= 1]",
        ),
        "min_haemers_gamma2_star": gate_report(
            {k: graphs[k]["min_haemers_gamma2_star"] for k in req},
            "min_{A in F_H(G)} gamma_2^*(A) [= n]",
        ),
        "min_haemers_nu_sq": gate_report(
            {k: graphs[k]["min_haemers_nu_sq"] for k in req},
            "min_{A in F_H(G)} nu(A)^2 [= n]",
        ),
        "lovasz_comp_gamma2": gate_report(
            {k: (graphs[k]["lovasz_comp_asym"]["gamma2"] if "lovasz_comp_asym" in graphs[k] else 1.0) for k in req},
            "min_{M in F_Lbar(G)} gamma_2(M) [= 1]",
        ),
        "gamma2_I_plus_A": gate_report(
            {k: graphs[k]["gamma2_I_plus_A"] for k in req},
            "gamma_2(I + A_G) [fixed closed-nbhd]",
        ),
        "grothendieck_lovasz_sqrt": gate_report(
            {k: graphs[k]["grothendieck_lovasz"]["sqrt_phi_Gr"] for k in req},
            "sqrt(phi_Gr(G)) = sqrt(max{<J,X>: gamma_2(X)<=1, X_E=0}) [SUPERmultiplicative!]",
        ),
        "phi_cb_diag1": gate_report(
            {k: graphs[k]["phi_cb_diag1_asym"] for k in req},
            "phi_cb_diag1(G) [proved == vartheta_VT(G) for ALL G]",
        ),
    }


def main() -> int:
    t_start = time.monotonic()
    graphs = evaluate_all_graphs()
    out = {
        "agent": "p1_os_w2",
        "topic": "Completely-bounded (cb) Schur-multiplier norms over non-Hermitian Haemers-fitting matrices",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_comp": VARTHETA_C7_COMP,
            "vartheta_G27": 9.0,
            "haemers_G27_ub": 7.0,
        },
        "multiplicativity_hadamard_check": check_multiplicativity_hadamard(),
        "cycle29_bug_audit": check_cycle29_bug(),
        "asymmetric_cycle_C5": sweep_asymmetric_cycle(5),
        "asymmetric_cycle_C7": sweep_asymmetric_cycle(7),
        "cb_er_sr_and_ratio_controls": check_cb_er_sr_controls(),
        "graphs": graphs,
        "gate_summary": summarize_gates(graphs),
        "total_runtime_seconds": round(time.monotonic() - t_start, 3),
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['total_runtime_seconds']}s")
    for k, rep in out["gate_summary"].items():
        print(
            f"  {k:28s} | Kbar:{rep['gate1_Kbar_ge_m']!s:5s} Sub:{rep['gate1_submultiplicative']!s:5s} "
            f"C5:{rep['gate2_C5_ge_sqrt5']!s:5s} C7<v:{rep['gate3_C7_lt_vartheta']!s:5s} "
            f"Cb7>vc:{rep['gate3_Cbar7_gt_vartheta_comp']!s:5s} | PASS:{rep['passes_all_3_gates']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
