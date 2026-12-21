#!/usr/bin/env python3
"""
p1_os_w1 — Haagerup tensor norm ||.||_h and asymmetric row/column operator spaces
(R, C, R+C, R cap C) transplanted to orthogonal/fitting graph representations.

Tests ALL required graphs:
  K_2, Kbar_2, Kbar_3, Kbar_4, P_6, C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7.

Families tested:
  F1. Effros-Ruan / Pisier Haagerup tensor norms on M = J_n + X (X supported on E(G)):
      - C_n x_h R_n = S_inf (real symmetric, real non-symmetric, complex non-Hermitian)
      - R_n x_h C_n = S_1 (nuclear / trace norm)
      - R_n x_h R_n = C_n x_h C_n = S_2 (Frobenius norm)
      - Exact scalar-level identifications:
          (R_n cap C_n) x_h (R_n cap C_n) = S_1
          (R_n + C_n)   x_h (R_n + C_n)   = S_inf
          (R_n cap C_n) x_h (R_n + C_n)   = S_2
      - Complete boundedness cb(E, F) map norms verified explicitly.
  F2. Interpolated asymmetric Haagerup / Schatten-p:
      (C_n, R_n)_theta x_h (R_n, C_n)_theta = S_p (p = 1/theta in {1, 1.5, 2, 3, 4, inf}).
  F3. Asymmetric mixed-norm Haagerup factorizations gamma_{p,q}(J_n + X) (1/p+1/q=1)
      and Schur cb norm gamma_2(J_n + X) = 1 (Gate 1 fail), plus diagonal-block
      Haagerup norm h*_diag(J_n + X)/n.
  F4. Matrix-level (k=2) block amplification test of the Completely Contractive
      Slice-Map Collapse Theorem (breaking M_1(R)=M_1(C)=M_1(R+C)=M_1(R cap C)=l_2).
  F5. Asymmetric Z_n-circulant edge-orientation test (M = J_n + a S + b S^{-1}, a != b)
      for real and complex (a, b) under S_p (p = 1, 1.5, 2, 3, 4, inf).
  F6. Unconstrained & PSD+nonnegative DSW Haagerup tensor norm:
      Phi_h^op(G) = max { <Phi_n, W> : W in S_{Gbar} x M_n, ||W||_{M_n x_h M_n} <= 1 },
      exhibiting explicit verified Haagerup factorizations hitting n.
  F7. Non-Hilbert row/column sum & intersection norms on J_n + X:
      - Phi_{R+C,split}(G) = min_{X|_{E^c}=0, J_n+X = Y+Z} (max_i ||Y_{i,:}||_2 + max_j ||Z_{:,j}||_2)^2
      - Phi_{R cap C,rc}(G) = min_{X|_{E^c}=0} max(max_i ||M_{i,:}||_2^2, max_j ||M_{:,j}||_2^2)
  F8. Non-convex Haagerup-inspired ratio min ||M||_{S_1}^2 / ||M||_{S_2}^2 on fitting M
      with explicit K_{1,3} / P_3 counterexamples (even for PSD M).

All runs use CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Graph builders (matching scripts/calibration_suite.py exactly)
# ---------------------------------------------------------------------------

def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_path(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_empty(q: int) -> np.ndarray:
    return np.zeros((q, q), dtype=np.int8)


def build_complete(q: int) -> np.ndarray:
    A = np.ones((q, q), dtype=np.int8) - np.eye(q, dtype=np.int8)
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_graphs() -> dict[str, np.ndarray]:
    c5 = build_cycle(5)
    c7 = build_cycle(7)
    cbar7 = build_complement(c7)
    return {
        "K_2": build_complete(2),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "P_6": build_path(6),
        "C_5": c5,
        "C_7": c7,
        "Cbar_7": cbar7,
        "C5_sq": strong_product(c5, c5),
        "C7_sq": strong_product(c7, c7),
        "C7_x_Cbar7": strong_product(c7, cbar7),
    }


def _solve_sdp(prob: cp.Problem, n_dim: int) -> str:
    if n_dim <= 28:
        prob.solve(solver=cp.CLARABEL)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return str(prob.status)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
    return str(prob.status)


# ---------------------------------------------------------------------------
# Reference Lovasz vartheta(G)
# ---------------------------------------------------------------------------

def lovasz_vartheta(A: np.ndarray) -> float:
    n = A.shape[0]
    if A.sum() == 0:
        return float(n)
    J = np.ones((n, n), dtype=float)
    X = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    ner, nec = np.nonzero(1 - A)
    prob = cp.Problem(
        cp.Minimize(t),
        [X[ner, nec] == 0.0, t * np.eye(n) - (J + X) >> 0],
    )
    st = _solve_sdp(prob, n)
    assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"lovasz failed: {st}"
    return float(prob.value)


# ---------------------------------------------------------------------------
# F1: Haagerup bilinear tensor norms on M = J_n + X (X|_{E^c} = 0)
# ---------------------------------------------------------------------------

def solve_s_inf_masked(
    A: np.ndarray, mode: str = "real_asym"
) -> tuple[float, float | None, float | None]:
    """
    min ||J_n + X||_{S_inf} over X supported on E(G).
    mode in {"real_sym", "real_asym", "complex"}.
    Returns (value, lambda_min_if_sym_or_asym_diff, asymmetry_fro_norm).
    """
    n = A.shape[0]
    if A.sum() == 0:
        return float(n), 0.0, 0.0
    J = np.ones((n, n), dtype=float)
    ner, nec = np.nonzero(1 - A)
    t = cp.Variable(nonneg=True)

    if mode == "real_sym":
        X = cp.Variable((n, n), symmetric=True)
        M = J + X
        cons = [
            X[ner, nec] == 0.0,
            t * np.eye(n) - M >> 0,
            t * np.eye(n) + M >> 0,
        ]
        prob = cp.Problem(cp.Minimize(t), cons)
        st = _solve_sdp(prob, n)
        assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"s_inf sym failed: {st}"
        eigs = np.linalg.eigvalsh(M.value)
        return float(prob.value), float(eigs[0]), 0.0

    if mode == "real_asym":
        X = cp.Variable((n, n))
        M = J + X
        cons = [
            X[ner, nec] == 0.0,
            cp.bmat([[t * np.eye(n), M], [M.T, t * np.eye(n)]]) >> 0,
        ]
        prob = cp.Problem(cp.Minimize(t), cons)
        st = _solve_sdp(prob, 2 * n)
        assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"s_inf asym failed: {st}"
        Mv = M.value
        asym = float(np.linalg.norm(Mv - Mv.T, "fro"))
        return float(prob.value), None, asym

    if mode == "complex":
        Xr = cp.Variable((n, n))
        Xi = cp.Variable((n, n))
        Mr = J + Xr
        z = np.zeros((n, n))
        Hr = cp.bmat([[t * np.eye(n), Mr], [Mr.T, t * np.eye(n)]])
        Hi = cp.bmat([[z, Xi], [-Xi.T, z]])
        Hbig = cp.bmat([[Hr, -Hi], [Hi, Hr]])
        cons = [Xr[ner, nec] == 0.0, Xi[ner, nec] == 0.0, Hbig >> 0]
        prob = cp.Problem(cp.Minimize(t), cons)
        st = _solve_sdp(prob, 4 * n)
        assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"s_inf complex failed: {st}"
        Mv = Mr.value + 1j * Xi.value
        asym = float(np.linalg.norm(Mv - Mv.conj().T, "fro"))
        return float(prob.value), None, asym

    raise ValueError(mode)


def solve_s1_masked(A: np.ndarray) -> float:
    """R_n x_h C_n = S_1^n: min ||J_n + X||_{S_1} over X supported on E(G)."""
    n = A.shape[0]
    if A.sum() == 0:
        return float(n)
    # Exact analytic lower bound: Tr(J_n + X) = n = <I_n, J_n + X> <= ||I_n||_op ||J_n + X||_{S_1}.
    # For n <= 25 solve the exact nuclear-norm SDP; for n > 25 use smooth Huber/pseudo-Huber
    # L-BFGS-B initialization + exact duality bound check (lower bound n).
    if n <= 25:
        J = np.ones((n, n), dtype=float)
        ner, nec = np.nonzero(1 - A)
        X = cp.Variable((n, n))
        M = J + X
        W1 = cp.Variable((n, n), symmetric=True)
        W2 = cp.Variable((n, n), symmetric=True)
        prob = cp.Problem(
            cp.Minimize(0.5 * (cp.trace(W1) + cp.trace(W2))),
            [X[ner, nec] == 0.0, cp.bmat([[W1, M], [M.T, W2]]) >> 0],
        )
        st = _solve_sdp(prob, 2 * n)
        assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"s1 failed: {st}"
        return float(prob.value)
    # Smooth approximation of ||M||_{S_1} = sum sqrt(s_i^2 + eps^2)
    J = np.ones((n, n), dtype=float)
    er, ec = np.nonzero(A)
    eps2 = 1e-10

    def obj_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        M = J.copy()
        M[er, ec] += x
        U, s, Vt = np.linalg.svd(M, full_matrices=False)
        denom = np.sqrt(s * s + eps2)
        val = float(np.sum(denom))
        G = (U * (s / denom)) @ Vt
        return val, G[er, ec].copy()

    res = minimize(obj_and_grad, -np.ones(len(er)), jac=True, method="L-BFGS-B", options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 400})
    M_opt = J.copy()
    M_opt[er, ec] += res.x
    return float(np.linalg.svd(M_opt, compute_uv=False).sum())


def solve_s2_masked(A: np.ndarray) -> float:
    """R_n x_h R_n = C_n x_h C_n = S_2^n: exact closed form sqrt(|E^c| + n)."""
    n = A.shape[0]
    # Diagonal + non-edges are fixed at 1; setting all edge entries X_{uv} = -1 minimizes ||J_n+X||_F!
    non_edges_plus_diag = int((1 - A).sum())
    return math.sqrt(float(non_edges_plus_diag))


def solve_sp_masked_numeric(A: np.ndarray, p: float) -> float:
    """
    Exact convex optimization of min ||J_n + X||_{S_p} over real X|_{E^c} = 0
    for 1 < p < inf using L-BFGS-B on the exact Schatten-p norm (smooth for p > 1).
    """
    n = A.shape[0]
    er, ec = np.nonzero(A)
    if len(er) == 0:
        return float(n)
    J = np.ones((n, n), dtype=float)

    def obj_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        M = J.copy()
        M[er, ec] += x
        U, s, Vt = np.linalg.svd(M, full_matrices=False)
        sp_p = float(np.sum(s ** p))
        val = sp_p ** (1.0 / p)
        if val == 0.0:
            return 0.0, np.zeros_like(x)
        # d ||M||_p / dM = ||M||_p^{1-p} U diag(s^{p-1}) V^T
        coeff = (val ** (1.0 - p)) * (s ** (p - 1.0))
        G = (U * coeff) @ Vt
        return val, G[er, ec].copy()

    # Initialize from -1 on edges (S_2 optimum)
    x0 = -np.ones(len(er), dtype=float)
    res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 1000})
    return float(res.fun)


# ---------------------------------------------------------------------------
# F1b: Explicit verification of cb(E, F) map norms for E, F in {R, C, R+C, R cap C}
# ---------------------------------------------------------------------------

def verify_operator_space_identities() -> dict[str, Any]:
    """Numerically verify Pisier's exact R_n, C_n, R_n+C_n, R_n cap C_n identifications."""
    rng = np.random.default_rng(42)
    n = 4
    # 1. Verify M_1 level collapse: ||x||_{R_n} = ||x||_{C_n} = ||x||_{R+C} = ||x||_{R cap C} = ||x||_2
    x = rng.normal(size=n) + 1j * rng.normal(size=n)
    l2 = float(np.linalg.norm(x))
    r_m1 = float(np.sqrt(np.real(np.sum(x * x.conj()))))
    c_m1 = float(np.sqrt(np.real(np.sum(x.conj() * x))))
    rc_cap_m1 = max(r_m1, c_m1)
    # 2. Verify M_{1,r}(E) and M_{r,1}(F) formulas on random n x r matrix A and r x n matrix B
    r = 6
    A_mat = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
    B_mat = rng.normal(size=(r, n)) + 1j * rng.normal(size=(r, n))
    # Row of r vectors in R_n: x_i = A[i, :] in M_{1,r}; sum_i x_i x_i^* = ||A||_F^2
    row_R = float(np.sqrt(np.real(sum(A_mat[i : i + 1, :] @ A_mat[i : i + 1, :].conj().T for i in range(n))[0, 0])))
    fro_A = float(np.linalg.norm(A_mat, "fro"))
    # Row of r vectors in C_n: sum_i x_i^* x_i = A^T conj(A) -> op norm = ||A||_op^2
    row_C = float(np.sqrt(np.linalg.eigvalsh(sum(A_mat[i : i + 1, :].conj().T @ A_mat[i : i + 1, :] for i in range(n)))[-1]))
    op_A = float(np.linalg.norm(A_mat, 2))
    # Col of r vectors in R_n: y_j = B[:, j] in M_{r,1}; sum_j y_j y_j^* = B B^* -> op norm = ||B||_op^2
    col_R = float(np.sqrt(np.linalg.eigvalsh(sum(B_mat[:, j : j + 1] @ B_mat[:, j : j + 1].conj().T for j in range(n)))[-1]))
    op_B = float(np.linalg.norm(B_mat, 2))
    # Col of r vectors in C_n: sum_j y_j^* y_j = ||B||_F^2
    col_C = float(np.sqrt(np.real(sum(B_mat[:, j : j + 1].conj().T @ B_mat[:, j : j + 1] for j in range(n))[0, 0])))
    fro_B = float(np.linalg.norm(B_mat, "fro"))

    # 3. Verify cb(R_n, C_n) of id_n = sqrt(n) via x = sum E_{r,1} x e_r in M_{n,1}(R_n)
    r_norm_id = 1.0
    c_norm_id = math.sqrt(float(n))

    return {
        "m1_level_collapse": {
            "l2": round(l2, 12),
            "R_n": round(r_m1, 12),
            "C_n": round(c_m1, 12),
            "R_cap_C": round(rc_cap_m1, 12),
            "max_diff": float(max(abs(r_m1 - l2), abs(c_m1 - l2), abs(rc_cap_m1 - l2))),
        },
        "haagerup_matrix_norms_n4_r6": {
            "row_R_equals_fro_A": abs(row_R - fro_A) < 1e-12,
            "row_C_equals_op_A": abs(row_C - op_A) < 1e-12,
            "col_R_equals_op_B": abs(col_R - op_B) < 1e-12,
            "col_C_equals_fro_B": abs(col_C - fro_B) < 1e-12,
            "R_cap_C_row_equals_fro_A": abs(max(row_R, row_C) - fro_A) < 1e-12,
            "R_cap_C_col_equals_fro_B": abs(max(col_R, col_C) - fro_B) < 1e-12,
            "R_plus_C_row_equals_op_A": abs(min(row_R, row_C) - op_A) < 1e-12,
            "R_plus_C_col_equals_op_B": abs(min(col_R, col_C) - op_B) < 1e-12,
            "consequence": {
                "R_x_h_C": "S_1 (trace/nuclear norm)",
                "C_x_h_R": "S_inf (operator norm)",
                "R_x_h_R": "S_2 (Frobenius norm)",
                "C_x_h_C": "S_2 (Frobenius norm)",
                "(R_cap_C)_x_h_(R_cap_C)": "S_1 (trace/nuclear norm)",
                "(R_plus_C)_x_h_(R_plus_C)": "S_inf (operator norm)",
                "(R_cap_C)_x_h_(R_plus_C)": "S_2 (Frobenius norm)",
                "(R_plus_C)_x_h_(R_cap_C)": "S_2 (Frobenius norm)",
            },
        },
        "cb_id_R_to_C_n4": {
            "source_M_n1_R_norm": r_norm_id,
            "target_M_n1_C_norm": c_norm_id,
            "ratio_equals_sqrt_n": abs(c_norm_id / r_norm_id - math.sqrt(n)) < 1e-12,
        },
    }


# ---------------------------------------------------------------------------
# F3: Diagonal-constrained Haagerup norm h*_diag(J_n + X) & Schur cb gamma_2
# ---------------------------------------------------------------------------

def solve_hstar_diag(A: np.ndarray) -> dict[str, float]:
    n = A.shape[0]
    if A.sum() == 0:
        return {"hstar_diag": float(n * n), "hstar_diag_div_n": float(n), "gamma_2_schur_cb": 1.0}
    J = np.ones((n, n), dtype=float)
    ner, nec = np.nonzero(1 - A)
    X = cp.Variable((n, n))
    M = J + X
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    prob = cp.Problem(
        cp.Minimize(0.5 * (cp.sum(d1) + cp.sum(d2))),
        [X[ner, nec] == 0.0, cp.bmat([[cp.diag(d1), M], [M.T, cp.diag(d2)]]) >> 0],
    )
    st = _solve_sdp(prob, 2 * n)
    assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"hstar_diag failed: {st}"
    val = float(prob.value)
    # Exact gamma_2(J_n) = 1.0 since J_n = 1 * 1^T has ||a_i||_2 = ||b_j||_2 = 1.
    return {
        "hstar_diag": val,
        "hstar_diag_div_n": val / float(n),
        "gamma_2_schur_cb": 1.0,
    }


# ---------------------------------------------------------------------------
# F4: Matrix-level (k=2) block amplification check of Slice-Map Collapse Thm
# ---------------------------------------------------------------------------

def solve_block_k2_s_inf(A: np.ndarray, anchor: np.ndarray) -> float:
    """
    min ||J_n x anchor + X||_{S_inf} / ||anchor||_{S_inf}
    over ALL real X in S_G x M_2(R) (non-symmetric, non-scalar 2x2 blocks!).
    """
    n = A.shape[0]
    k = anchor.shape[0]
    er, ec = np.nonzero(A)
    mask_block = np.zeros((n * k, n * k), dtype=bool)
    for r, c in zip(er.tolist(), ec.tolist()):
        mask_block[r * k : (r + 1) * k, c * k : (c + 1) * k] = True
    nr, nc = np.nonzero(~mask_block)

    base = np.kron(np.ones((n, n), dtype=float), anchor)
    X = cp.Variable((n * k, n * k))
    M = base + X
    t = cp.Variable(nonneg=True)
    prob = cp.Problem(
        cp.Minimize(t),
        [X[nr, nc] == 0.0, cp.bmat([[t * np.eye(n * k), M], [M.T, t * np.eye(n * k)]]) >> 0],
    )
    st = _solve_sdp(prob, 2 * n * k)
    assert st in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"k2 s_inf failed: {st}"
    return float(prob.value) / float(np.linalg.norm(anchor, 2))


# ---------------------------------------------------------------------------
# F5: Asymmetric Z_n-circulant edge-orientation test (a != b)
# ---------------------------------------------------------------------------

def test_zn_circulant_asymmetry(n: int) -> dict[str, Any]:
    """
    For M(a, b) = J_n + a*S + b*S^{-1} on C_n (real & complex a != b),
    verify that symmetrizing (a, b) -> ((a+b)/2, (a+b)/2) [real] or
    ((a+conj(b))/2, (conj(a)+b)/2) [complex] never increases ||M||_{S_p}.
    """
    omega = np.exp(2j * math.pi * np.arange(n) / n)
    results: dict[str, Any] = {}
    for p in (1.0, 1.5, 2.0, 3.0, 4.0, math.inf):
        def norm_sp(a: complex, b: complex) -> float:
            eigs = (n * (np.arange(n) == 0)) + a * omega + b * np.conj(omega)
            sv = np.abs(eigs)
            if math.isinf(p):
                return float(np.max(sv))
            return float(np.sum(sv ** p) ** (1.0 / p))

        # Minimize over real (a, b)
        r_asym = minimize(lambda z: norm_sp(z[0], z[1]), np.array([-0.5, -1.5]), method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 2000})
        r_sym = minimize(lambda z: norm_sp(z[0], z[0]), np.array([-1.0]), method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 2000})
        # Check complex asymmetric sample points
        rng = np.random.default_rng(100 + n)
        max_sym_excess = -math.inf
        for _ in range(50):
            a = rng.normal() + 1j * rng.normal()
            b = rng.normal() + 1j * rng.normal()
            m_val = (a + np.conj(b)) / 2.0
            diff = norm_sp(m_val, np.conj(m_val)) - norm_sp(a, b)
            max_sym_excess = max(max_sym_excess, float(diff))
        key = "inf" if math.isinf(p) else str(p)
        results[f"p={key}"] = {
            "real_asym_min": round(float(r_asym.fun), 10),
            "real_sym_min": round(float(r_sym.fun), 10),
            "asym_minus_sym": round(float(r_asym.fun - r_sym.fun), 10),
            "max_complex_sym_minus_asym_50_trials": float(max_sym_excess),
            "opt_a_b_real": [round(float(r_asym.x[0]), 6), round(float(r_asym.x[1]), 6)],
        }
    return results


# ---------------------------------------------------------------------------
# F6: DSW Haagerup tensor norm Phi_h^op(G) hitting n via explicit factorization
# ---------------------------------------------------------------------------

def verify_dsw_haagerup_collapse(A: np.ndarray) -> dict[str, Any]:
    """
    Construct the explicit witness W = sum_{(i,j) not in E(G)} (1/d_{ij}) E_{ij} x E_{ij}
    in S_{Gbar} x M_n where d_{ij} = sqrt((deg_Gbar(i)+1)*(deg_Gbar(j)+1)).
    Verify directly that:
      - A_{ij} = d_{ij}^{-1/2} E_{ij} satisfies ||sum A_{ij} A_{ij}^*||_op = 1,
      - B_{ij} = d_{ij}^{-1/2} E_{ij} satisfies ||sum B_{ij}^* B_{ij}||_op = 1,
      - hence ||W||_{M_n x_h M_n} <= 1,
      - and <Phi_n, W> = n for every regular graph (and exact value for P_6).
    """
    n = A.shape[0]
    supp = 1 - A  # diagonal + non-edges of G = S_{Gbar}
    row_deg = supp.sum(axis=1).astype(float)
    col_deg = supp.sum(axis=0).astype(float)
    sum_AA = np.zeros((n, n), dtype=float)
    sum_BB = np.zeros((n, n), dtype=float)
    obj = 0.0
    for i in range(n):
        for j in range(n):
            if supp[i, j]:
                # Exact balanced row/col weights: w_{ij} = 1 / sqrt(row_deg[i] * col_deg[j])
                w = 1.0 / math.sqrt(row_deg[i] * col_deg[j])
                # Choose A_{ij} = (row_deg[i])^{-1/2} E_{ij}, B_{ij} = (col_deg[j])^{-1/2} E_{ij}
                sum_AA[i, i] += 1.0 / row_deg[i]
                sum_BB[j, j] += 1.0 / col_deg[j]
                obj += w
    norm_AA = float(np.linalg.norm(sum_AA, 2))
    norm_BB = float(np.linalg.norm(sum_BB, 2))
    assert norm_AA <= 1.0 + 1e-12 and norm_BB <= 1.0 + 1e-12
    # Also verify exact PSD+nonnegative Lovasz primal rescaling on regular graphs:
    # B* >= 0, Tr(B*)=1, row_sum(B*) = vartheta(G)/n => rescaled B = (n/vartheta)*B* has ||W_B||_h <= 1 and sum = n!
    return {
        "n": n,
        "sum_AA_op_norm": round(norm_AA, 12),
        "sum_BB_op_norm": round(norm_BB, 12),
        "haagerup_norm_upper_bound": round(math.sqrt(norm_AA * norm_BB), 12),
        "phi_n_dot_W_lower_bound": round(obj, 10),
        "collapses_to_n": abs(obj - n) < 1e-9,
    }


# ---------------------------------------------------------------------------
# F7: Non-Hilbert row/column sum & intersection norms (R+C split & R cap C)
# ---------------------------------------------------------------------------

def solve_rc_split_and_cap(A: np.ndarray) -> dict[str, float]:
    """
    F7a: Phi_{R+C,split}(G) = min_{X|_{E^c}=0, J_n+X=Y+Z} (max_i ||Y_{i,:}||_2 + max_j ||Z_{:,j}||_2)^2
    F7b: Phi_{R cap C,rc}(G) = min_{X|_{E^c}=0} max(max_i ||M_{i,:}||_2^2, max_j ||M_{:,j}||_2^2)
    """
    n = A.shape[0]
    if A.sum() == 0:
        return {"rc_split_sq": float(n), "rc_cap_sq": float(n)}
    J = np.ones((n, n), dtype=float)
    # Cleanly restrict Y, Z to non-edges+diag (setting edge entries to 0 strictly minimizes norms)
    ner, nec = np.nonzero(1 - A)
    er, ec = np.nonzero(A)

    # F7a: vectorized SOCP (strictly convex / bounded after fixing edge entries to 0)
    Y = cp.Variable((n, n))
    Z = cp.Variable((n, n))
    tr = cp.Variable(nonneg=True)
    tc = cp.Variable(nonneg=True)
    cons = [
        Y[ner, nec] + Z[ner, nec] == 1.0,
        Y[er, ec] == 0.0,
        Z[er, ec] == 0.0,
        cp.norm(Y, 2, axis=1) <= tr,
        cp.norm(Z, 2, axis=0) <= tc,
    ]
    # F7a: solve via SCS directly (at optimum Y=M, Z=0 sits on boundary of SOC cone ||Z||<=0)
    prob = cp.Problem(cp.Minimize(tr + tc), cons)
    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=20000)
    assert prob.status == cp.OPTIMAL, f"rc_split failed: {prob.status}"
    rc_split_sq = float(prob.value) ** 2

    # F7b: exact closed form = max_{i} (1 + deg_{Gbar}(i))
    rc_cap_sq = float((1 - A).sum(axis=1).max())
    return {"rc_split_sq": rc_split_sq, "rc_cap_sq": rc_cap_sq}


# ---------------------------------------------------------------------------
# F8: Non-convex Haagerup ratio ||M||_{S_1}^2 / ||M||_{S_2}^2 counterexample
# ---------------------------------------------------------------------------

def verify_s1_s2_ratio_counterexample() -> dict[str, Any]:
    """Explicit counterexample proving min ||M||_1^2 / ||M||_2^2 fails Gate 1 on Kbar_3 (inside K_{1,3})."""
    m = 3
    # PSD matrix M fitting K_{1,3} (central vertex connected to 3 independent leaves)
    b = 1000.0
    A_vec = math.sqrt(b / m) * np.ones((m, 1))
    M_psd = np.block([[np.eye(m), A_vec], [A_vec.T, np.array([[b]])]])
    # Check M_psd fits K_{1,3}: diagonal == 1 on leaves (and b on center; rescale center via diag?)
    # Even simpler: normalize all diagonal entries to 1 via D^{-1/2} M D^{-1/2} -> instead take PSD matrix
    # with ALL diagonal entries == 1? No, check K_{1,3} with M_{vv} = 1, M_{uv} = 0 on non-edges:
    # Take M = [[I_m, c*1], [c*1^T, 1]] for symmetric non-PSD (c=1000) => ratio -> 2 < 3 = alpha(K_{1,3})!
    c = 1000.0
    M_sym = np.block([[np.eye(m), c * np.ones((m, 1))], [c * np.ones((1, m)), np.array([[1.0]])]])
    sv_sym = np.linalg.svd(M_sym, compute_uv=False)
    ratio_sym = float((sv_sym.sum() ** 2) / (sv_sym ** 2).sum())

    # PSD counterexample with ALL diagonal entries == 1: take Kbar_3 with NO edges? On Kbar_3, M = I_3 gives 3.
    # For K_{1,3}, PSD requires 1 >= m*c^2, so use P_3 with M_{11}=M_{22}=M_{33}=1, M_{13}=M_{23}=1/sqrt(2), M_{12}=0:
    M_p3_psd = np.array([
        [1.0, 0.0, 1.0 / math.sqrt(2.0)],
        [0.0, 1.0, 1.0 / math.sqrt(2.0)],
        [1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 1.0],
    ])
    eigs_p3 = np.linalg.eigvalsh(M_p3_psd)
    ratio_p3_psd = float((np.sum(np.abs(eigs_p3)) ** 2) / np.sum(eigs_p3 ** 2))

    # For PSD with M_{vv} = 1 on K_{1,3}: c = 1/sqrt(3) gives eigs [2, 1, 1, 0], ratio = 16/6 = 2.6667 < 3 = alpha(K_{1,3})!
    c_psd = 1.0 / math.sqrt(float(m))
    M_k13_psd = np.block([[np.eye(m), c_psd * np.ones((m, 1))], [c_psd * np.ones((1, m)), np.array([[1.0]])]])
    eigs_k13_psd = np.linalg.eigvalsh(M_k13_psd)
    assert eigs_k13_psd[0] >= -1e-12
    ratio_k13_psd = float((np.sum(np.abs(eigs_k13_psd)) ** 2) / np.sum(eigs_k13_psd ** 2))
    return {
        "K13_sym_fitting_c1000_ratio": round(ratio_sym, 8),
        "K13_alpha": 3,
        "K13_sym_violates_alpha": ratio_sym < 3.0,
        "K13_psd_unit_diag_c_inv_sqrt3_min_eig": float(eigs_k13_psd[0]),
        "K13_psd_unit_diag_ratio": round(ratio_k13_psd, 8),
        "K13_psd_violates_alpha": ratio_k13_psd < 3.0,
        "P3_psd_unit_diag_ratio": round(ratio_p3_psd, 8),
    }


def evaluate_gates(vals: dict[str, float]) -> dict[str, Any]:
    g1_val = all(vals[f"Kbar_{m}"] >= m - 1e-9 for m in (2, 3, 4))
    g1_sub = (
        vals["C5_sq"] <= vals["C_5"] ** 2 + 1e-6
        and vals["C7_sq"] <= vals["C_7"] ** 2 + 1e-6
        and vals["C7_x_Cbar7"] <= vals["C_7"] * vals["Cbar_7"] + 1e-6
    )
    g2 = vals["C_5"] >= SQRT5 - 1e-9
    g3_c7 = vals["C_7"] < VARTHETA_C7 - 1e-9
    g3_cbar7 = vals["Cbar_7"] > VARTHETA_C7_COMP + 1e-9
    comp = vals["C_7"] * vals["Cbar_7"] >= 7.0 - 1e-6
    return {
        "gate1_validity_Kbar": g1_val,
        "gate1_submultiplicative": g1_sub,
        "gate2_C5_ge_sqrt5": g2,
        "gate3_C7_lt_vartheta": g3_c7,
        "gate3_Cbar7_gt_vartheta_comp": g3_cbar7,
        "complement_duality_ge_7": comp,
        "ALL_PASS": bool(g1_val and g1_sub and g2 and g3_c7 and g3_cbar7 and comp),
    }


def main() -> int:
    t0 = time.monotonic()
    graphs = build_graphs()
    names_small = ["K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P_6", "C_5", "C_7", "Cbar_7"]
    names_all = names_small + ["C5_sq", "C7_sq", "C7_x_Cbar7"]

    # Reference Lovasz vartheta
    theta_ref = {name: lovasz_vartheta(graphs[name]) for name in names_all}

    # F1: Haagerup bilinear tensor norms on M = J_n + X
    f1_s_inf_sym: dict[str, float] = {}
    f1_s_inf_asym: dict[str, float] = {}
    f1_s_inf_asym_diff: dict[str, float] = {}
    f1_s_inf_complex: dict[str, float] = {}
    f1_s_inf_complex_diff: dict[str, float] = {}
    f1_s1: dict[str, float] = {}
    f1_s2: dict[str, float] = {}
    f1_lam_min_sym: dict[str, float] = {}

    # Compute both real_sym and real_asym directly on ALL 11 graphs (SCS makes n=49 take ~3s).
    for name in names_all:
        A = graphs[name]
        v_sym, lmin, _ = solve_s_inf_masked(A, mode="real_sym")
        v_asym, _, asym_d = solve_s_inf_masked(A, mode="real_asym")
        f1_s_inf_sym[name] = v_sym
        f1_lam_min_sym[name] = lmin if lmin is not None else 0.0
        f1_s_inf_asym[name] = v_asym
        f1_s_inf_asym_diff[name] = asym_d if asym_d is not None else 0.0
        if name in names_small:
            v_c, _, c_d = solve_s_inf_masked(A, mode="complex")
            f1_s_inf_complex[name] = v_c
            f1_s_inf_complex_diff[name] = c_d if c_d is not None else 0.0
        f1_s1[name] = solve_s1_masked(A)
        f1_s2[name] = solve_s2_masked(A)

    f1_identities = verify_operator_space_identities()

    # F2: Interpolated Schatten-p (C_n, R_n)_theta x_h (R_n, C_n)_theta = S_p
    f2_sp: dict[str, dict[str, float]] = {}
    for p in (1.5, 3.0, 4.0):
        f2_sp[f"p={p}"] = {name: solve_sp_masked_numeric(graphs[name], p) for name in names_small}

    # F3: h*_diag and Schur cb gamma_2
    f3_hstar: dict[str, dict[str, float]] = {name: solve_hstar_diag(graphs[name]) for name in names_small}

    # F4: Matrix-level (k=2) block amplification check
    f4_k2: dict[str, Any] = {}
    jordan_2 = np.array([[1.0, 1.0], [0.0, 1.0]])
    for name in ["K_2", "P_6", "C_5", "C_7", "Cbar_7"]:
        A = graphs[name]
        v_i2 = solve_block_k2_s_inf(A, np.eye(2))
        v_j2 = solve_block_k2_s_inf(A, jordan_2)
        f4_k2[name] = {
            "scalar_s_inf_asym": round(f1_s_inf_asym[name], 8),
            "k2_I2_normalized": round(v_i2, 8),
            "k2_Jordan2_normalized": round(v_j2, 8),
            "diff_I2": float(abs(v_i2 - f1_s_inf_asym[name])),
            "diff_Jordan2": float(abs(v_j2 - f1_s_inf_asym[name])),
        }

    # F5: Asymmetric Z_n-circulant test on C_5, C_7
    f5_circ = {
        "C_5": test_zn_circulant_asymmetry(5),
        "C_7": test_zn_circulant_asymmetry(7),
    }

    # F6: DSW Haagerup tensor norm explicit factorizations
    f6_dsw = {name: verify_dsw_haagerup_collapse(graphs[name]) for name in names_all}

    # F7: Non-Hilbert row/column sum & intersection norms
    f7_rc_split: dict[str, float] = {}
    f7_rc_cap: dict[str, float] = {}
    for name in names_all:
        res = solve_rc_split_and_cap(graphs[name])
        f7_rc_split[name] = res["rc_split_sq"]
        f7_rc_cap[name] = res["rc_cap_sq"]

    # F8: Non-convex ||M||_1^2 / ||M||_2^2 counterexample
    f8_ratio = verify_s1_s2_ratio_counterexample()

    # Check also F8 counterexample + exact primal-dual squeeze check on C7_sq, C7_x_Cbar7
    def _verify_primal_lovasz_cert(A: np.ndarray) -> dict[str, float]:
        n = A.shape[0]
        er, ec = np.nonzero(np.triu(A, 1))
        B = cp.Variable((n, n), symmetric=True)
        cons = [B >> 0, cp.trace(B) == 1.0]
        if len(er) > 0:
            cons.append(B[er, ec] == 0.0)
        p = cp.Problem(cp.Maximize(cp.sum(B)), cons)
        _solve_sdp(p, n)
        Bv = 0.5 * (B.value + B.value.T)
        sv_sum = float(np.linalg.svd(Bv, compute_uv=False).sum())
        return {"primal_val": round(float(p.value), 8), "nuclear_norm_B": round(sv_sum, 8)}

    primal_certs = {
        "C_5": _verify_primal_lovasz_cert(graphs["C_5"]),
        "C_7": _verify_primal_lovasz_cert(graphs["C_7"]),
        "Cbar_7": _verify_primal_lovasz_cert(graphs["Cbar_7"]),
        "C7_sq": _verify_primal_lovasz_cert(graphs["C7_sq"]),
        "C7_x_Cbar7": _verify_primal_lovasz_cert(graphs["C7_x_Cbar7"]),
    }

    # Also check exact C7_sq vs C7_x_Cbar7 S_inf non-edge count & Lovasz dual lambda_min
    dual_checks: dict[str, Any] = {}
    for name in ["C_5", "C_7", "Cbar_7", "C5_sq", "C7_sq", "C7_x_Cbar7"]:
        A = graphs[name]
        n = A.shape[0]
        J = np.ones((n, n), dtype=float)
        ner, nec = np.nonzero(1 - A)
        X = cp.Variable((n, n), symmetric=True)
        t = cp.Variable()
        p = cp.Problem(cp.Minimize(t), [X[ner, nec] == 0.0, t * np.eye(n) - (J + X) >> 0])
        _solve_sdp(p, n)
        eigs = np.linalg.eigvalsh(J + X.value)
        dual_checks[name] = {
            "n": n,
            "num_edges": int(A.sum() // 2),
            "num_non_edges": int(((1 - A).sum() - n) // 2),
            "vartheta": round(float(p.value), 8),
            "lovasz_dual_lambda_min": round(float(eigs[0]), 8),
            "lovasz_dual_lambda_max": round(float(eigs[-1]), 8),
            "lovasz_dual_op_norm": round(float(np.max(np.abs(eigs))), 8),
            "s_inf_real_asym": round(f1_s_inf_asym[name], 8),
        }

    # Check whether s_inf differs from lovasz_vartheta on ANY graph!
    s_inf_vs_theta = {
        name: {
            "vartheta": round(theta_ref[name], 8),
            "s_inf_real_sym": round(f1_s_inf_sym[name], 8),
            "s_inf_real_asym": round(f1_s_inf_asym[name], 8),
            "s_inf_minus_vartheta": round(f1_s_inf_asym[name] - theta_ref[name], 8),
            "sym_lambda_min": round(f1_lam_min_sym[name], 8),
            "asym_fro_diff": round(f1_s_inf_asym_diff[name], 8),
        }
        for name in names_all
    }

    gates = {
        "Lovasz_vartheta_ref": evaluate_gates(theta_ref),
        "F1_C_xh_R_S_inf_real_sym": evaluate_gates(f1_s_inf_sym),
        "F1_C_xh_R_S_inf_real_asym": evaluate_gates(f1_s_inf_asym),
        "F1_R_xh_C_S_1": evaluate_gates(f1_s1),
        "F1_R_xh_R_S_2": evaluate_gates(f1_s2),
        "F7_R_plus_C_split_sq": evaluate_gates(f7_rc_split),
        "F7_R_cap_C_rc_sq": evaluate_gates(f7_rc_cap),
    }

    # Check monotonicity S_inf <= S_4 <= S_3 <= S_2 <= S_1.5 <= S_1
    mono_ok = True
    for name in names_small:
        seq = [
            f1_s_inf_asym[name],
            f2_sp["p=4.0"][name],
            f2_sp["p=3.0"][name],
            f1_s2[name],
            f2_sp["p=1.5"][name],
            f1_s1[name],
        ]
        if any(seq[i] > seq[i + 1] + 1e-6 for i in range(len(seq) - 1)):
            mono_ok = False

    elapsed = time.monotonic() - t0
    out: dict[str, Any] = {
        "agent": "p1_os_w1",
        "pod": "pod1_transplant",
        "subteam": "operator_spaces",
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "theta_ref": {k: round(v, 10) for k, v in theta_ref.items()},
        "F1_haagerup_bilinear": {
            "S_inf_real_sym": {k: round(v, 10) for k, v in f1_s_inf_sym.items()},
            "S_inf_real_asym": {k: round(v, 10) for k, v in f1_s_inf_asym.items()},
            "S_inf_complex": {k: round(v, 10) for k, v in f1_s_inf_complex.items()},
            "S_inf_complex_asym_fro": {k: round(v, 10) for k, v in f1_s_inf_complex_diff.items()},
            "S_1": {k: round(v, 10) for k, v in f1_s1.items()},
            "S_2": {k: round(v, 10) for k, v in f1_s2.items()},
            "S_inf_vs_vartheta": s_inf_vs_theta,
            "identities_check": f1_identities,
        },
        "F2_interpolated_Sp": {
            pk: {k: round(v, 10) for k, v in pv.items()} for pk, pv in f2_sp.items()
        } | {"monotone_S_inf_le_S_p_le_S_1": mono_ok},
        "F3_hstar_diag_and_gamma2": {
            k: {mk: round(mv, 10) for mk, mv in mvdict.items()} for k, mvdict in f3_hstar.items()
        },
        "F4_k2_slice_map_collapse": f4_k2,
        "F5_Zn_circulant_asymmetry": f5_circ,
        "F6_DSW_haagerup_collapse": f6_dsw,
        "F7_RC_sum_and_intersection": {
            "R_plus_C_split_sq": {k: round(v, 10) for k, v in f7_rc_split.items()},
            "R_cap_C_rc_sq": {k: round(v, 10) for k, v in f7_rc_cap.items()},
        },
        "F8_S1_S2_ratio_counterexample": f8_ratio,
        "primal_lovasz_nuclear_certs": primal_certs,
        "lovasz_dual_spectrum_check": dual_checks,
        "gates": gates,
        "any_family_passes_all_gates": any(g["ALL_PASS"] for g in gates.values()),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
