#!/usr/bin/env python3
"""p2_w06: Tree-tensor-network (TTN) dual corner with signed real/complex weights.

Investigates breaking Obstruction Map Buckets 14 (Clique 3-tensor functor T_G^(3)(c))
and 24 (Non-self-dual cone-Bessel & scalar strong-product 3-tensor functors) via:
  1. Non-scalar bond-dimension r >= 2 TTN functors on M = {=, ~, /}
  2. Exact reproduction & asymmetric/species-2 evaluation of Clique3 & P3 functors
  3. Signed real & complex Clique3 / P3 3-tensors in the tight Fourier basis
     (zero-pattern search, Strassen support polytope F^theta, Kempf-Ness GL^3 ascent,
      flattening ranks, and exact E-vs-Ebar asymmetry on C5, C7, Cbar7)
  4. Signed TTN dual corners C(G) <= STAB(G)^o:
     (a) Complex Hermitian clique-supported V^2 x V^2 PSD corner (CLARABEL SDP)
     (b) Complex chiral phase H_G = R_G + i J_G & Re(H_G x H_H) cross-term
     (c) Symmetrized degree-4 / Sym^2 signed real & complex TTN corner
     (d) Signed factor-graph independence polynomial Z_G(b; w) dual corner
  5. Signed 4-tensor binary-tree TTN (12|34) bipartition rank floor check

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


# ---------------------------------------------------------------------------
# Graph helpers (self-contained)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n, dtype=np.int8), B + np.eye(m, dtype=np.int8))
    np.fill_diagonal(P, 0)
    return (P > 0).astype(np.int8)


def relation_matrix(A: np.ndarray) -> np.ndarray:
    """0 = equal (=), 1 = adjacent (~), 2 = non-edge (/)."""
    n = A.shape[0]
    R = np.full((n, n), 2, dtype=np.int8)
    R[A == 1] = 1
    np.fill_diagonal(R, 0)
    return R


def is_clique_tuple(A: np.ndarray, tup: tuple[int, ...]) -> bool:
    for a in range(len(tup)):
        for b in range(a + 1, len(tup)):
            u, v = tup[a], tup[b]
            if u != v and A[u, v] == 0:
                return False
    return True


def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    """All non-empty independent sets for small graphs (n <= 10)."""
    n = A.shape[0]
    out: list[tuple[int, ...]] = []
    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(tuple(verts))
    return out


def gate_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


# ---------------------------------------------------------------------------
# Quantum functional / Strassen support functional helpers
# ---------------------------------------------------------------------------
def entropy_e(p: np.ndarray) -> float:
    p = np.asarray(p, dtype=float)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def strassen_support_F(
    support: list[tuple[int, int, int]],
    dims: tuple[int, int, int],
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
) -> tuple[float, dict]:
    """Exact max_{P in Delta(support)} exp(sum_j theta_j H(P_j)) via convex opt.

    Since the objective is concave in P over the simplex, we use projected
    exponentiated-gradient (multiplicative weights) which converges cleanly
    with exact KKT dual gap certification!
    """
    m = len(support)
    if m == 0:
        return 0.0, {"kkt_gap": 0.0, "iters": 0}
    n1, n2, n3 = dims
    idx1 = np.array([t[0] for t in support], dtype=int)
    idx2 = np.array([t[1] for t in support], dtype=int)
    idx3 = np.array([t[2] for t in support], dtype=int)
    th1, th2, th3 = theta

    P = np.full(m, 1.0 / m, dtype=float)
    best_val = -1.0
    best_gap = float("inf")
    iters = 0
    for it in range(1, 4001):
        iters = it
        p1 = np.bincount(idx1, weights=P, minlength=n1)
        p2 = np.bincount(idx2, weights=P, minlength=n2)
        p3 = np.bincount(idx3, weights=P, minlength=n3)
        obj = th1 * entropy_e(p1) + th2 * entropy_e(p2) + th3 * entropy_e(p3)
        # Gradient wrt P_t: -sum_j theta_j (log p_j(t_j) + 1)
        # Max_t grad_t - E_P[grad] is the exact Frank-Wolfe / KKT duality gap!
        g = -(
            th1 * np.log(np.maximum(p1[idx1], 1e-300))
            + th2 * np.log(np.maximum(p2[idx2], 1e-300))
            + th3 * np.log(np.maximum(p3[idx3], 1e-300))
        )
        # Note: E_P[g] = obj exactly!
        gap = float(np.max(g) - obj)
        if obj > best_val:
            best_val = obj
        if gap < best_gap:
            best_gap = gap
        if gap < 1e-10:
            break
        # Exponentiated gradient with adaptive step
        step = 0.5 / (1.0 + 0.002 * it) if it > 50 else 0.5
        logP = np.log(np.maximum(P, 1e-300)) + step * (g - np.max(g))
        logP -= np.max(logP)
        P_new = np.exp(logP)
        P_new /= np.sum(P_new)
        # Backtrack / average if needed for smooth convergence
        p1n = np.bincount(idx1, weights=P_new, minlength=n1)
        p2n = np.bincount(idx2, weights=P_new, minlength=n2)
        p3n = np.bincount(idx3, weights=P_new, minlength=n3)
        obj_n = th1 * entropy_e(p1n) + th2 * entropy_e(p2n) + th3 * entropy_e(p3n)
        if obj_n >= obj - 1e-14:
            P = P_new
        else:
            # Take smaller convex step (Frank-Wolfe-like)
            P = 0.5 * P + 0.5 * P_new

    p1 = np.bincount(idx1, weights=P, minlength=n1)
    p2 = np.bincount(idx2, weights=P, minlength=n2)
    p3 = np.bincount(idx3, weights=P, minlength=n3)
    obj = th1 * entropy_e(p1) + th2 * entropy_e(p2) + th3 * entropy_e(p3)
    # Certified upper bound on log F: obj + gap (by concavity of H!)
    upper = obj + max(0.0, best_gap)
    return float(math.exp(obj)), {
        "upper_bound": float(math.exp(upper)),
        "kkt_gap": float(best_gap),
        "iters": iters,
        "p1_min": float(p1.min()),
        "p1_max": float(p1.max()),
        "p2_min": float(p2.min()),
        "p2_max": float(p2.max()),
        "p3_min": float(p3.min()),
        "p3_max": float(p3.max()),
    }


def tensor_marginals(T: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Normalized reduced density matrices rho_1, rho_2, rho_3 of 3-tensor T."""
    n1, n2, n3 = T.shape
    M1 = T.reshape(n1, n2 * n3)
    M2 = np.transpose(T, (1, 0, 2)).reshape(n2, n1 * n3)
    M3 = np.transpose(T, (2, 0, 1)).reshape(n3, n1 * n2)
    nrm2 = float(np.real(np.vdot(T, T)))
    if nrm2 <= 0:
        raise ValueError("Zero tensor")
    return (M1 @ M1.conj().T) / nrm2, (M2 @ M2.conj().T) / nrm2, (M3 @ M3.conj().T) / nrm2


def flattening_ranks_and_sv(T: np.ndarray, tol: float = 1e-10) -> dict:
    n1, n2, n3 = T.shape
    mats = [
        T.reshape(n1, n2 * n3),
        np.transpose(T, (1, 0, 2)).reshape(n2, n1 * n3),
        np.transpose(T, (2, 0, 1)).reshape(n3, n1 * n2),
    ]
    ranks = []
    ratios = []
    min_svs = []
    for M in mats:
        sv = np.linalg.svd(M, compute_uv=False)
        ranks.append(int(np.sum(sv > tol * max(1.0, sv[0]))))
        ratios.append(float(sv[-1] / sv[0]) if sv[0] > 0 else 0.0)
        min_svs.append(float(sv[-1]))
    return {"ranks": ranks, "min_over_max_sv": ratios, "min_sv": min_svs}


def quantum_functional_ascent(
    T: np.ndarray,
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    n_steps: int = 120,
    seed: int = 0,
    random_init: bool = False,
) -> dict:
    """Compute a rigorous LOWER bound on F^theta(T) = sup_{S in GL.T} exp(sum th_j S(rho_j)).

    Uses Kempf-Ness / quantum-marginal gradient flow on GL(C^n)^3:
    At each step, the Riemannian gradient of sum th_j S(rho_j) corresponds to
    applying exp(-eta * log(rho_j))? Wait: to MAXIMIZE entropy S(rho_j) = -Tr(rho_j log rho_j),
    we want to flatten rho_j toward I/n, so we apply exp(-eta * (rho_j - (Tr rho_j / n) I)),
    or more precisely the exact Kempf-Ness inverse-root step rho_j^{-eta * th_j}!
    (Applying A_j = rho_j^{-alpha} gives exact Sinkhorn/Kempf-Ness ascent!)
    """
    th1, th2, th3 = theta
    rng = np.random.default_rng(seed)
    S = T.astype(np.complex128).copy()
    if random_init:
        for mode in range(3):
            n = S.shape[mode]
            G = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            A = np.eye(n, dtype=np.complex128) + 0.35 * G
            S = np.tensordot(A, S, axes=([1], [mode]))
            S = np.moveaxis(S, 0, mode)
    S /= np.linalg.norm(S)

    def val_of(X: np.ndarray) -> tuple[float, tuple[np.ndarray, np.ndarray, np.ndarray]]:
        r1, r2, r3 = tensor_marginals(X)
        e1 = np.maximum(np.linalg.eigvalsh(r1), 0.0)
        e2 = np.maximum(np.linalg.eigvalsh(r2), 0.0)
        e3 = np.maximum(np.linalg.eigvalsh(r3), 0.0)
        v = th1 * entropy_e(e1) + th2 * entropy_e(e2) + th3 * entropy_e(e3)
        return float(v), (r1, r2, r3)

    best_v, (r1, r2, r3) = val_of(S)
    best_max_dev = max(
        float(np.linalg.norm(r1 - np.eye(S.shape[0]) / S.shape[0])),
        float(np.linalg.norm(r2 - np.eye(S.shape[1]) / S.shape[1])),
        float(np.linalg.norm(r3 - np.eye(S.shape[2]) / S.shape[2])),
    )
    eta = 0.25
    for _ in range(n_steps):
        v_cur, (r1, r2, r3) = val_of(S)
        # Apply Hermitian step A_j = exp(-eta * th_j * (r_j - I/n_j))
        # (Exact steepest ascent direction for log det(rho_j), and globally
        # pushes all eigenvalues toward uniform I/n whenever achievable!)
        mats = []
        for r, th in ((r1, th1), (r2, th2), (r3, th3)):
            evals, evecs = np.linalg.eigh(r)
            n = r.shape[0]
            # Wait: gradient of S(rho) wrt Hermitian X acting on mode is -(log rho) * rho + ...
            # Scaling by rho^{-eta} directly shrinks large eigenvalues!
            step_e = np.exp(-eta * (n * evals - 1.0)) if th > 0 else np.ones_like(evals)
            mats.append((evecs * step_e) @ evecs.conj().T)
        S_try = S
        for mode, A in enumerate(mats):
            S_try = np.tensordot(A, S_try, axes=([1], [mode]))
            S_try = np.moveaxis(S_try, 0, mode)
        nrm = np.linalg.norm(S_try)
        if not math.isfinite(nrm) or nrm < 1e-14:
            eta *= 0.5
            continue
        S_try /= nrm
        v_try, (rt1, rt2, rt3) = val_of(S_try)
        if v_try >= v_cur - 1e-14:
            S = S_try
            if v_try > best_v:
                best_v = v_try
                best_max_dev = max(
                    float(np.linalg.norm(rt1 - np.eye(S.shape[0]) / S.shape[0])),
                    float(np.linalg.norm(rt2 - np.eye(S.shape[1]) / S.shape[1])),
                    float(np.linalg.norm(rt3 - np.eye(S.shape[2]) / S.shape[2])),
                )
            eta = min(eta * 1.1, 2.0)
        else:
            eta *= 0.5
            if eta < 1e-8:
                break
    return {
        "F_lower": float(math.exp(best_v)),
        "log_F_lower": float(best_v),
        "marginal_dev_from_uniform": float(best_max_dev),
        "is_uniform_saturated": bool(math.exp(best_v) >= math.prod(d**t for d, t in zip(T.shape, theta)) - 1e-5),
    }


def strassen_quantum_functional_dual_upper(T: np.ndarray, theta: tuple[float, float, float]) -> float:
    """Flattening-rank weighted product upper bound prod_j rk(T_(j))^{theta_j}."""
    info = flattening_ranks_and_sv(T)
    return float(math.prod(r**t for r, t in zip(info["ranks"], theta)))


# ---------------------------------------------------------------------------
# Experiment 1: Non-scalar bond-dimension r >= 2 TTN functors (Bucket 24)
# ---------------------------------------------------------------------------
def build_trace_ttn_tensor(A: np.ndarray, M_eq: np.ndarray, M_adj: np.ndarray, M_non: np.ndarray) -> np.ndarray:
    R = relation_matrix(A)
    mats = [M_eq, M_adj, M_non]
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            Mij = mats[R[i, j]]
            for k in range(n):
                T[i, j, k] = np.trace(Mij @ mats[R[j, k]] @ mats[R[k, i]])
    return T


def build_path_ttn_tensor(
    A: np.ndarray,
    M_eq: np.ndarray,
    M_adj: np.ndarray,
    M_non: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
) -> np.ndarray:
    R = relation_matrix(A)
    mats = [M_eq, M_adj, M_non]
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            v = left @ mats[R[i, j]]
            for k in range(n):
                T[i, j, k] = (v @ mats[R[j, k]]) @ right
    return T


def experiment_1_bond_dim_functors() -> dict:
    """Test whether non-scalar bond matrices break Bucket 24's {0,1} idempotence theorem."""
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    C5xC5 = strong_product(C5, C5)
    C7xC7b = strong_product(C7, C7b)

    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    rot = np.array([[math.cos(0.7), -math.sin(0.7)], [math.sin(0.7), math.cos(0.7)]], dtype=np.complex128)
    # Oblique (non-Hermitian!) signed idempotent: M^2 = M, M != M^dagger
    oblique_idem = np.array([[1.0, 2.5], [0.0, 0.0]], dtype=np.complex128)
    # Jordan block (non-diagonalizable, non-idempotent)
    jordan = np.array([[1.0, 1.0], [0.0, 1.0]], dtype=np.complex128)
    # Signed complex phase reflection
    phase_ref = np.array([[1.0, 0.0], [0.0, np.exp(2j * math.pi / 3.0)]], dtype=np.complex128)

    candidates = {
        "oblique_idempotent_r2": oblique_idem,
        "pauli_x_reflection": sx,
        "pauli_y_complex": sy,
        "pauli_z_signed": sz,
        "rotation_0.7rad": rot,
        "jordan_block_r2": jordan,
        "z3_phase_diag": phase_ref,
    }

    trace_results = {}
    path_results = {}
    left = np.array([1.0, 1.0], dtype=np.complex128)
    right = np.array([1.0, -0.5], dtype=np.complex128)

    for name, M_adj in candidates.items():
        # Trace TTN
        T5 = build_trace_ttn_tensor(C5, I2, M_adj, Z2)
        T55 = build_trace_ttn_tensor(C5xC5, I2, M_adj, Z2)
        Tkron = np.kron(T5.reshape(-1), T5.reshape(-1))
        # Align tensor Kronecker product properly:
        Tk = np.einsum("ijk,abc->iajbkc", T5, T5).reshape(25, 25, 25)
        err_c5 = float(np.max(np.abs(T55 - Tk)))
        T7 = build_trace_ttn_tensor(C7, I2, M_adj, Z2)
        T7b = build_trace_ttn_tensor(C7b, I2, M_adj, Z2)
        T77b = build_trace_ttn_tensor(C7xC7b, I2, M_adj, Z2)
        Tk7 = np.einsum("ijk,abc->iajbkc", T7, T7b).reshape(49, 49, 49)
        err_77b = float(np.max(np.abs(T77b - Tk7)))
        idem_err = float(np.max(np.abs(M_adj @ M_adj - M_adj)))
        trace_results[name] = {
            "idempotent_error": idem_err,
            "kron_error_C5xC5": err_c5,
            "kron_error_C7xCbar7": err_77b,
            "diag_val_C7": complex(T7[0, 0, 0]).real if abs(T7[0, 0, 0].imag) < 1e-12 else str(complex(T7[0, 0, 0])),
            "edge_triangle_val_Cbar7": str(complex(T7b[0, 2, 4])),
            "is_exact_scalar_mult_functor": bool(err_c5 < 1e-10 and err_77b < 1e-10),
        }

        # Path TTN
        P5 = build_path_ttn_tensor(C5, I2, M_adj, Z2, left, right)
        P55 = build_path_ttn_tensor(C5xC5, I2, M_adj, Z2, left, right)
        Pk = np.einsum("ijk,abc->iajbkc", P5, P5).reshape(25, 25, 25)
        perr_c5 = float(np.max(np.abs(P55 - Pk)))
        P7 = build_path_ttn_tensor(C7, I2, M_adj, Z2, left, right)
        P7b = build_path_ttn_tensor(C7b, I2, M_adj, Z2, left, right)
        P77b = build_path_ttn_tensor(C7xC7b, I2, M_adj, Z2, left, right)
        Pk7 = np.einsum("ijk,abc->iajbkc", P7, P7b).reshape(49, 49, 49)
        perr_77b = float(np.max(np.abs(P77b - Pk7)))
        path_results[name] = {
            "idempotent_error": idem_err,
            "kron_error_C5xC5": perr_c5,
            "kron_error_C7xCbar7": perr_77b,
            "is_exact_scalar_mult_functor": bool(perr_c5 < 1e-10 and perr_77b < 1e-10),
        }

    # Check exact theorem: oblique idempotent M=[[1,2.5],[0,0]] satisfies T_G(i,j,k) = 1^...
    # identically equal to the scalar 0-1 Clique3 functor!
    T7_oblique = build_trace_ttn_tensor(C7, I2, oblique_idem, Z2)
    T7_clique_01 = build_trace_ttn_tensor(C7, np.array([[1.0]]), np.array([[1.0]]), np.array([[0.0]]))
    oblique_equals_scalar_clique = float(np.max(np.abs(T7_oblique - T7_clique_01)))

    # Also test random 3x3 complex matrices for exact Kronecker error (only idempotents hit 0)
    # Wait: could a non-idempotent M satisfy Tr(M^3) = Tr(M^3)^2? Only Tr(M^3) in {0,1} AND
    # Tr(M^2) = Tr(M^2)^2 AND Tr(M) = Tr(M)^2 AND Tr(M^a M^b M^c) matching!
    rng = np.random.default_rng(42)
    min_non_idem_err = float("inf")
    for _ in range(200):
        M = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        if np.max(np.abs(M @ M - M)) < 1e-4:
            continue
        T5 = build_trace_ttn_tensor(C5, np.eye(3, dtype=np.complex128), M, np.zeros((3, 3), dtype=np.complex128))
        # Normalize diagonal to 1 if nonzero
        if abs(T5[0, 0, 0]) < 1e-8:
            continue
        T5n = T5 / T5[0, 0, 0]
        # Check relation-product closure directly on M: in C5xC5, (~,~)x(~,~)=(~,~) so entry
        # f(r1*s1, r2*s2, r3*s3) must equal f(r1,r2,r3)*f(s1,s2,s3)
        f111 = np.trace(M @ M @ M) / 3.0
        f011 = np.trace(M @ M) / 3.0
        f001 = np.trace(M) / 3.0
        # For strong-product functor, f(1,1,1)^2 = f(1,1,1), f(0,1,1)^2 = f(0,1,1), f(0,0,1)^2 = f(0,0,1)
        err = max(abs(f111**2 - f111), abs(f011**2 - f011), abs(f001**2 - f001))
        if err < min_non_idem_err:
            min_non_idem_err = float(err)

    return {
        "theorem": (
            "The strong-product relation monoid M^k = {=, ~, /}^k is commutative and every element is "
            "idempotent (r^2 = r). Any finite-dimensional complex representation rho: M^k -> End(C^r) "
            "consists of commuting idempotent matrices, hence is simultaneously diagonalizable with "
            "eigenvalues in {0, 1}. Thus any exact fixed-bond-dimension trace/path TTN functor collapses "
            "to a direct sum / linear combination of scalar {0, 1} functors, and any scalar value f(r) "
            "satisfying f(r^2) = f(r)^2 is forced into {0, 1} (zero signed cancellation)."
        ),
        "oblique_idempotent_minus_scalar_clique_C7": oblique_equals_scalar_clique,
        "min_random_r3_non_idempotent_closure_error": min_non_idem_err,
        "trace_ttn": trace_results,
        "path_ttn": path_results,
    }


# ---------------------------------------------------------------------------
# Experiment 2: Exact reproduction of Bucket 14 & 24 scalar 3-tensor functors
# ---------------------------------------------------------------------------
def build_scalar_3tensor(A: np.ndarray, mode_preds: tuple[set[int], set[int], set[int]]) -> np.ndarray:
    R = relation_matrix(A)
    n = A.shape[0]
    p12, p23, p13 = mode_preds
    T = np.zeros((n, n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if R[i, j] not in p12:
                continue
            for k in range(n):
                if R[j, k] in p23 and R[i, k] in p13:
                    T[i, j, k] = 1.0
    return T


def experiment_2_scalar_baselines() -> dict:
    """Reproduce Clique3 (h2,h2,h2) and P3 (h2,h2,h1) / induced-P3 across C5, C7, Cbar7."""
    C5, C7, C7b = cycle(5), cycle(7), complement(cycle(7))
    # Monoid homomorphisms: h1={0,1,2} (all), h2={0,1} (closed nbhd), h3={0} (eq)
    # Also test non-homomorphic h_ne={0,2} (= or /) for diagnostic comparison!
    functors = {
        "Clique3_h2_h2_h2": ({0, 1}, {0, 1}, {0, 1}),
        "P3_h2_h2_h1": ({0, 1}, {0, 1}, {0, 1, 2}),
        "InducedP3_h2_h2_h02_nonhom": ({0, 1}, {0, 1}, {0, 2}),
        "PairDiag_h2_h3_h2": ({0, 1}, {0}, {0, 1}),
        "Identity_h3_h3_h3": ({0}, {0}, {0}),
    }
    out = {}
    th_sym = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)
    for fname, preds in functors.items():
        res_g = {}
        for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", C7b)):
            T = build_scalar_3tensor(A, preds)
            supp = [tuple(int(x) for x in idx) for idx in np.argwhere(T != 0)]
            f_supp, supp_meta = strassen_support_F(supp, T.shape, th_sym)
            # Also compute quantum functional F_1/3 via Kempf-Ness ascent
            qf = quantum_functional_ascent(T, th_sym, n_steps=150, seed=1)
            fl = flattening_ranks_and_sv(T)
            # Verify diagonal restriction T|_{I^3} = I_|I|
            diag_ok = bool(np.allclose(np.array([T[i, i, i] for i in range(A.shape[0])]), 1.0))
            res_g[gname] = {
                "nnz": len(supp),
                "diag_all_1": diag_ok,
                "F_supp_1_3": f_supp,
                "F_supp_upper": supp_meta["upper_bound"],
                "F_quantum_lower_1_3": qf["F_lower"],
                "marginal_dev": qf["marginal_dev_from_uniform"],
                "flattening_ranks": fl["ranks"],
                "min_over_max_sv": fl["min_over_max_sv"],
                "raw_uniform_exp_S": float(
                    math.exp(
                        sum(entropy_e(np.linalg.eigvalsh(r)) for r in tensor_marginals(T)) / 3.0
                    )
                ),
            }
        # Check strong-product closure on C7 x Cbar7? Only check C5 x C5 for speed
        C5sq = strong_product(C5, C5)
        T5 = build_scalar_3tensor(C5, preds)
        T55 = build_scalar_3tensor(C5sq, preds)
        Tk = np.einsum("ijk,abc->iajbkc", T5, T5).reshape(25, 25, 25)
        kron_exact = bool(np.array_equal(T55, Tk))
        out[fname] = {"kron_exact_C5xC5": kron_exact, "graphs": res_g}

    # Check exact Species-2 behavior of P3 raw_uniform_exp_S (WAIT: notice in P3, the un-transformed
    # tensor T has strictly non-uniform Fourier marginals! Let's check what 6.349 and 6.366 match!)
    return out


# ---------------------------------------------------------------------------
# Experiment 3: Signed real & complex Clique3 and P3 in the tight Fourier basis
# ---------------------------------------------------------------------------
def build_c7_circulant_clique3(
    a1: complex, b1: complex, a2: complex, b2: complex, a3: complex, b3: complex
) -> np.ndarray:
    """General Z_7-circulant clique-supported 3-tensor on C_7 (omega(C_7) = 2)."""
    n = 7
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        T[i, i, i] = 1.0
        # Non-trivial edge pairs in C_7 cliques have size 2:
        # (i, i, i+1), (i, i, i-1), (i, i+1, i), (i, i-1, i), (i+1, i, i), (i-1, i, i)
        T[i, i, (i + 1) % n] = a1
        T[i, i, (i - 1) % n] = b1
        T[i, (i + 1) % n, i] = a2
        T[i, (i - 1) % n, i] = b2
        T[(i + 1) % n, i, i] = a3
        T[(i - 1) % n, i, i] = b3
    return T


def build_cbar7_circulant_clique3(
    edge_params: dict[tuple[int, int], complex],
    tri_params: dict[tuple[int, int], complex],
) -> np.ndarray:
    """General Z_7-circulant clique-supported 3-tensor on Cbar_7 (omega(Cbar_7) = 3).

    In Cbar_7, edges are differences {2, 3, 4, 5} mod 7.
    Triangles anchored at i are (i, i+d1, i+d2) where d1, d2, d2-d1 in {2, 3, 4, 5}.
    """
    n = 7
    C7b = complement(cycle(n))
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        T[i, i, i] = 1.0
        for d in (2, 3, 4, 5):
            T[i, i, (i + d) % n] = edge_params.get((0, d), 0.0)
            T[i, (i + d) % n, i] = edge_params.get((1, d), 0.0)
            T[(i + d) % n, i, i] = edge_params.get((2, d), 0.0)
        for d1 in (2, 3, 4, 5):
            for d2 in (2, 3, 4, 5):
                if C7b[(i + d1) % n, (i + d2) % n]:
                    T[i, (i + d1) % n, (i + d2) % n] = tri_params.get((d1, d2), 0.0)
    return T


def fourier_3tensor(T: np.ndarray) -> np.ndarray:
    """Apply normalized DFT F^{tensor 3} to 3-tensor T."""
    n = T.shape[0]
    w = np.exp(-2j * math.pi / n)
    F = np.array([[w ** (k * j) for j in range(n)] for k in range(n)], dtype=np.complex128) / math.sqrt(n)
    out = np.tensordot(F, T, axes=([1], [0]))
    out = np.tensordot(F, out, axes=([1], [1]))
    out = np.moveaxis(out, 0, 1)
    out = np.tensordot(F, out, axes=([1], [2]))
    out = np.moveaxis(out, 0, 2)
    return out


def experiment_3_signed_clique3_fourier() -> dict:
    """Search over signed real & complex Clique3 and P3 3-tensors (breaking Bucket 14)."""
    n = 7
    w = np.exp(-2j * math.pi / n)
    # 1. Verify exact analytic Fourier formula on a random complex chiral tensor
    rng = np.random.default_rng(123)
    p_test = rng.normal(size=6) + 1j * rng.normal(size=6)
    T_test = build_c7_circulant_clique3(*p_test)
    That = fourier_3tensor(T_test)
    # Off k1+k2+k3==0 error
    off_err = 0.0
    formula_err = 0.0
    for k1 in range(n):
        for k2 in range(n):
            for k3 in range(n):
                if (k1 + k2 + k3) % n != 0:
                    off_err = max(off_err, abs(That[k1, k2, k3]))
                else:
                    # T_{i,i,i+1} maps to exp(-2pi i k3 / 7) etc.
                    f1 = p_test[4] * (w ** k1) + p_test[5] * (w ** (-k1))
                    f2 = p_test[2] * (w ** k2) + p_test[3] * (w ** (-k2))
                    f3 = p_test[0] * (w ** k3) + p_test[1] * (w ** (-k3))
                    pred = (1.0 + f1 + f2 + f3) / math.sqrt(n)
                    formula_err = max(formula_err, abs(That[k1, k2, k3] - pred))
    assert off_err < 1e-12 and formula_err < 1e-12, f"Fourier mismatch: {off_err}, {formula_err}"

    # 2. Sweep real symmetric c in [-5, 5] (reproducing Bucket 14 + extending to negative & large c)
    sym_sweep = []
    min_sv_ratio_sym = float("inf")
    min_rank_sym = 7
    min_F_q_sym = float("inf")
    for c in (-5.0, -2.0, -1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 2.0, 5.0):
        T = build_c7_circulant_clique3(c, c, c, c, c, c)
        fl = flattening_ranks_and_sv(T)
        qf = quantum_functional_ascent(T, (1 / 3, 1 / 3, 1 / 3), n_steps=120, seed=0)
        Th = fourier_3tensor(T)
        supp_h = [(k1, k2, k3) for k1 in range(n) for k2 in range(n) for k3 in range(n) if abs(Th[k1, k2, k3]) > 1e-9]
        f_supp_h, _ = strassen_support_F(supp_h, (n, n, n))
        min_sv_ratio_sym = min(min_sv_ratio_sym, min(fl["min_over_max_sv"]))
        min_rank_sym = min(min_rank_sym, min(fl["ranks"]))
        min_F_q_sym = min(min_F_q_sym, qf["F_lower"])
        sym_sweep.append(
            {
                "c": c,
                "ranks": fl["ranks"],
                "min_sv_ratio": min(fl["min_over_max_sv"]),
                "fourier_nnz": len(supp_h),
                "F_fourier_supp_1_3": f_supp_h,
                "F_quantum_lower_1_3": qf["F_lower"],
                "raw_uniform_exp_S": float(
                    math.exp(sum(entropy_e(np.linalg.eigvalsh(r)) for r in tensor_marginals(T)) / 3.0)
                ),
            }
        )

    # 3. Analytic/exact algebraic search for MAXIMUM Fourier zeros of
    #    g(k1, k2, k3) = 1 + f1(k1) + f2(k2) + f3(k3) on {k1+k2+k3 == 0 mod 7}
    #    where f_r(k) = a_r w^k + b_r w^{-k} (2 complex params per mode, 6 total).
    #    NOTE: We can solve exact homogeneous zero-sets by sampling subsets of equations
    #    via SVD nullspace, AND specifically check exact real/complex algebraic families!
    triples = [(k1, k2, (n - k1 - k2) % n) for k1 in range(n) for k2 in range(n)]
    assert len(triples) == 49
    # Build design matrix A (49 x 6) for g = 1 + A @ p
    A_des = np.zeros((49, 6), dtype=np.complex128)
    for idx, (k1, k2, k3) in enumerate(triples):
        A_des[idx, 0] = w ** k1
        A_des[idx, 1] = w ** (-k1)
        A_des[idx, 2] = w ** k2
        A_des[idx, 3] = w ** (-k2)
        A_des[idx, 4] = w ** k3
        A_des[idx, 5] = w ** (-k3)

    best_zeros_complex = 0
    best_supp_F_complex = 7.0
    best_complex_info = {}
    best_zeros_real = 0
    best_supp_F_real = 7.0
    best_real_info = {}

    # Exact algebraic check: choose 6 triples, solve A_sub p = -1, count zeros!
    # Also check symmetric real 1-param families analytically: c_k = 2 cos(2pi k/7)
    # takes values {2, c1, c2, c3}. All 3-tuples of values summing to -1/c!
    for idx in range(49):
        pass
    # Real symmetric exact zeros: solve 1 + c*(ck1+ck2+ck3) = 0 for every distinct sum
    ck = [2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    real_sym_sums = sorted(set(round(ck[k1] + ck[k2] + ck[k3], 10) for k1, k2, k3 in triples))
    for s in real_sym_sums:
        if abs(s) < 1e-10:
            continue
        c_val = -1.0 / s
        supp = [(k1, k2, k3) for k1, k2, k3 in triples if abs(1.0 + c_val * (ck[k1] + ck[k2] + ck[k3])) > 1e-8]
        nz = 49 - len(supp)
        f_s, _ = strassen_support_F(supp, (7, 7, 7))
        if nz > best_zeros_real or f_s < best_supp_F_real - 1e-9:
            if nz >= best_zeros_real:
                best_zeros_real = nz
            if f_s < best_supp_F_real:
                best_supp_F_real = f_s
                best_real_info = {"mode": "real_sym", "c": c_val, "zeros": nz, "nnz": len(supp), "F_supp": f_s}

    # Complex 6-param random subset solve (2000 trials — fast, < 0.5s!)
    for trial in range(2000):
        rows = rng.choice(49, size=6, replace=False)
        As = A_des[rows]
        if np.linalg.cond(As) > 1e8:
            continue
        p = np.linalg.solve(As, -np.ones(6, dtype=np.complex128))
        vals = 1.0 + A_des @ p
        zero_mask = np.abs(vals) < 1e-8
        nz = int(np.sum(zero_mask))
        if nz > best_zeros_complex or (nz >= 10 and trial < 500):
            supp = [triples[i] for i in range(49) if not zero_mask[i]]
            if nz > best_zeros_complex:
                f_s, _ = strassen_support_F(supp, (7, 7, 7))
                best_zeros_complex = nz
                best_complex_info = {
                    "zeros": nz,
                    "nnz": len(supp),
                    "F_supp_1_3": f_s,
                    "p_real_imag_norm": float(np.linalg.norm(p)),
                    "p": [[float(x.real), float(x.imag)] for x in p],
                }
                if f_s < best_supp_F_complex:
                    best_supp_F_complex = f_s
            elif nz >= 10:
                f_s, _ = strassen_support_F(supp, (7, 7, 7))
                if f_s < best_supp_F_complex:
                    best_supp_F_complex = f_s
                    best_complex_info = {
                        "zeros": nz,
                        "nnz": len(supp),
                        "F_supp_1_3": f_s,
                        "p_real_imag_norm": float(np.linalg.norm(p)),
                        "p": [[float(x.real), float(x.imag)] for x in p],
                    }

    # Verify the best complex zero-pattern tensor in vertex basis (rank, sv, Kempf-Ness F_1/3)
    if best_complex_info:
        pc = [complex(r, im) for r, im in best_complex_info["p"]]
        T_best = build_c7_circulant_clique3(pc[4], pc[5], pc[2], pc[3], pc[0], pc[1])
        best_complex_info["vertex_flattening"] = flattening_ranks_and_sv(T_best)
        best_complex_info["F_quantum_lower_1_3"] = quantum_functional_ascent(
            T_best, (1 / 3, 1 / 3, 1 / 3), n_steps=150, seed=7
        )["F_lower"]

    # Also optimize directly over (p in C^6) for MIN raw uniform exp(sum S(rho_j)/3) AND check
    # Kempf-Ness F_1/3 on the resulting complex signed tensor!
    def raw_sym_entropy(x: np.ndarray) -> float:
        p = x[:6] + 1j * x[6:]
        T = build_c7_circulant_clique3(*p)
        r1, r2, r3 = tensor_marginals(T)
        return (
            entropy_e(np.linalg.eigvalsh(r1))
            + entropy_e(np.linalg.eigvalsh(r2))
            + entropy_e(np.linalg.eigvalsh(r3))
        ) / 3.0

    min_raw_res = None
    best_raw = float("inf")
    for s_idx in range(6):
        x0 = rng.normal(scale=0.8, size=12)
        res = minimize(raw_sym_entropy, x0, method="BFGS", options={"maxiter": 80})
        if res.fun < best_raw:
            best_raw = float(res.fun)
            min_raw_res = res
    p_minraw = min_raw_res.x[:6] + 1j * min_raw_res.x[6:]
    T_minraw = build_c7_circulant_clique3(*p_minraw)
    qf_minraw = quantum_functional_ascent(T_minraw, (1 / 3, 1 / 3, 1 / 3), n_steps=180, seed=3)
    # Multi-start with random GL init to make sure it isn't trapped
    qf_minraw_rand = quantum_functional_ascent(
        T_minraw, (1 / 3, 1 / 3, 1 / 3), n_steps=180, seed=99, random_init=True
    )
    # Check asymmetric theta = (0.5, 0.25, 0.25) too
    qf_minraw_asym = quantum_functional_ascent(T_minraw, (0.5, 0.25, 0.25), n_steps=180, seed=5)
    Th_minraw = fourier_3tensor(T_minraw)
    supp_mr = [(k1, k2, k3) for k1, k2, k3 in triples if abs(Th_minraw[k1, k2, k3]) > 1e-8]
    f_supp_mr, _ = strassen_support_F(supp_mr, (7, 7, 7))

    # 4. Also check signed real & complex Clique3 on Cbar_7 (WITH triangle weights!)
    def cbar7_raw_entropy(x: np.ndarray) -> float:
        # 2 symmetric real/complex edge weights (d=2,5 and d=3,4) + 2 triangle orbits
        ep = {}
        for m in range(3):
            ep[(m, 2)] = x[0] + 1j * x[4]
            ep[(m, 5)] = x[0] - 1j * x[4]
            ep[(m, 3)] = x[1] + 1j * x[5]
            ep[(m, 4)] = x[1] - 1j * x[5]
        tp = {}
        # Two triangle orbits in Cbar_7: {0,2,4} (step 2,2,3) and {0,2,5} (step 2,3,2) = same!
        # Check all valid (d1,d2) with d1,d2,d2-d1 in {2,3,4,5}
        for d1 in (2, 3, 4, 5):
            for d2 in (2, 3, 4, 5):
                if (d2 - d1) % 7 in (2, 3, 4, 5):
                    tp[(d1, d2)] = x[2] + 1j * x[6]
        T = build_cbar7_circulant_clique3(ep, tp)
        r1, r2, r3 = tensor_marginals(T)
        return (
            entropy_e(np.linalg.eigvalsh(r1))
            + entropy_e(np.linalg.eigvalsh(r2))
            + entropy_e(np.linalg.eigvalsh(r3))
        ) / 3.0

    best_cb = float("inf")
    best_cb_x = None
    for _ in range(5):
        res = minimize(cbar7_raw_entropy, rng.normal(scale=0.6, size=7), method="BFGS", options={"maxiter": 60})
        if res.fun < best_cb:
            best_cb = float(res.fun)
            best_cb_x = res.x
    ep = {(m, d): best_cb_x[0 if d in (2, 5) else 1] + (1j if d in (2, 3) else -1j) * best_cb_x[4 if d in (2, 5) else 5] for m in range(3) for d in (2, 3, 4, 5)}
    tp = {(d1, d2): best_cb_x[2] + 1j * best_cb_x[6] for d1 in (2, 3, 4, 5) for d2 in (2, 3, 4, 5) if (d2 - d1) % 7 in (2, 3, 4, 5)}
    T_cb = build_cbar7_circulant_clique3(ep, tp)
    qf_cb = quantum_functional_ascent(T_cb, (1 / 3, 1 / 3, 1 / 3), n_steps=180, seed=11)
    fl_cb = flattening_ranks_and_sv(T_cb)

    # 5. Signed P3 tensor T_{ijk} = M_{ij} M_{jk} with signed real/complex fitting matrix M on C_7
    #    Check exact Haemers/minrk floor: rk(T_(1)) = rk(M) >= 4!
    #    Build a real rank-4 Haemers-style fitting matrix on C_7? Actually C_7 has minrk_R = 4 (Lovasz/Haemers):
    #    Use SVD of optimal M? Construct circulant M = I + a*A + b*A_chiral and optimize sigma_5..7 -> 0!
    def build_c7_fitting_M(c_plus: complex, c_minus: complex) -> np.ndarray:
        M = np.eye(7, dtype=np.complex128)
        for i in range(7):
            M[i, (i + 1) % 7] = c_plus
            M[i, (i - 1) % 7] = c_minus
        return M

    # Optimal real symmetric circulant fitting matrix minimizing nuclear/rank proxy:
    # eigenvalues are 1 + 2*c*cos(2pi k/7). Setting 1 + 2*c*cos(6pi/7) = 0 kills a multiplicity-2 eig!
    # That gives rank 5 (over R/C) for circulant! (Non-circulant achieves rank 4.)
    c_kill_k3 = -1.0 / (2.0 * math.cos(6.0 * math.pi / 7.0))
    c_kill_k2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
    c_kill_k1 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
    p3_circ_results = []
    for label, cp_v, cm_v in (
        ("kill_k3_rank5", c_kill_k3, c_kill_k3),
        ("kill_k2_rank5", c_kill_k2, c_kill_k2),
        ("kill_k1_rank5", c_kill_k1, c_kill_k1),
        ("complex_chiral_kill_k1", -np.exp(-2j * math.pi / 7.0), 0.0),
        ("zero_I", 0.0, 0.0),
    ):
        M = build_c7_fitting_M(cp_v, cm_v)
        T_p3 = np.einsum("ij,jk->ijk", M, M)
        fl_p3 = flattening_ranks_and_sv(T_p3)
        qf_p3 = quantum_functional_ascent(T_p3, (1 / 3, 1 / 3, 1 / 3), n_steps=150, seed=0)
        p3_circ_results.append(
            {
                "label": label,
                "ranks": fl_p3["ranks"],
                "min_sv_ratio": fl_p3["min_over_max_sv"],
                "F_flattening_bound_1_3": strassen_quantum_functional_dual_upper(T_p3, (1 / 3, 1 / 3, 1 / 3)),
                "F_quantum_lower_1_3": qf_p3["F_lower"],
                "raw_uniform_exp_S": float(
                    math.exp(sum(entropy_e(np.linalg.eigvalsh(r)) for r in tensor_marginals(T_p3)) / 3.0)
                ),
            }
        )

    # Also construct a NON-circulant exact rank-4 real Haemers matrix on C_7 (from 7-gon vectors in R^4)!
    # Check: if M_{ii} = 1, M_{ij} = 0 on non-edges, find rank-4 M via alternating projection or optimization
    def make_rank4_c7_fitting() -> tuple[np.ndarray, float]:
        best_res = None
        best_err = float("inf")
        non_edges = [(i, j) for i in range(7) for j in range(7) if i != j and abs(i - j) not in (1, 6)]
        for s in range(5):
            r = np.random.default_rng(100 + s)
            U0 = r.normal(size=(7, 4))
            V0 = r.normal(size=(7, 4))

            def loss(vec: np.ndarray) -> float:
                U = vec[:28].reshape(7, 4)
                V = vec[28:].reshape(7, 4)
                M = U @ V.T
                d = np.diag(M) - 1.0
                ne = np.array([M[i, j] for i, j in non_edges])
                return float(np.sum(d * d) + np.sum(ne * ne))

            res = minimize(loss, np.concatenate([U0.ravel(), V0.ravel()]), method="L-BFGS-B", options={"maxiter": 600})
            if res.fun < best_err:
                best_err = float(res.fun)
                best_res = res
        U = best_res.x[:28].reshape(7, 4)
        V = best_res.x[28:].reshape(7, 4)
        return U @ V.T, best_err

    M4, m4_err = make_rank4_c7_fitting()
    T_p3_r4 = np.einsum("ij,jk->ijk", M4, M4)
    fl_p3_r4 = flattening_ranks_and_sv(T_p3_r4, tol=1e-6)
    qf_p3_r4 = quantum_functional_ascent(T_p3_r4, (1 / 3, 1 / 3, 1 / 3), n_steps=160, seed=4)

    return {
        "fourier_formula_max_err": float(max(off_err, formula_err)),
        "c7_real_sym_sweep": sym_sweep,
        "c7_real_sym_summary": {
            "min_rank": min_rank_sym,
            "min_sv_ratio": min_sv_ratio_sym,
            "min_F_quantum_lower_1_3": min_F_q_sym,
        },
        "c7_max_fourier_zeros_real_sym": best_real_info,
        "c7_max_fourier_zeros_complex": best_complex_info,
        "c7_min_raw_entropy_complex": {
            "min_raw_exp_S": float(math.exp(best_raw)),
            "F_fourier_supp_1_3": f_supp_mr,
            "F_quantum_lower_1_3": qf_minraw["F_lower"],
            "F_quantum_lower_1_3_rand_init": qf_minraw_rand["F_lower"],
            "F_quantum_lower_asym_50_25_25": qf_minraw_asym["F_lower"],
            "vertex_flattening": flattening_ranks_and_sv(T_minraw),
            "diag_preserved": bool(np.allclose(np.array([T_minraw[i, i, i] for i in range(7)]), 1.0)),
        },
        "cbar7_min_raw_entropy_complex_with_triangles": {
            "min_raw_exp_S": float(math.exp(best_cb)),
            "F_quantum_lower_1_3": qf_cb["F_lower"],
            "vertex_flattening": fl_cb,
        },
        "p3_signed_product_T_ijk_eq_Mij_Mjk": {
            "circulant_cases": p3_circ_results,
            "noncirculant_rank4_fitting": {
                "fit_residual": m4_err,
                "ranks": fl_p3_r4["ranks"],
                "F_flattening_bound_1_3": strassen_quantum_functional_dual_upper(T_p3_r4, (1 / 3, 1 / 3, 1 / 3)),
                "F_quantum_lower_1_3": qf_p3_r4["F_lower"],
                "raw_uniform_exp_S": float(
                    math.exp(sum(entropy_e(np.linalg.eigvalsh(r)) for r in tensor_marginals(T_p3_r4)) / 3.0)
                ),
            },
        },
    }


# ---------------------------------------------------------------------------
# Experiment 4: Signed TTN dual corners C(G) <= STAB(G)^o
# ---------------------------------------------------------------------------
def solve_complex_clique_v2_psd_corner(A: np.ndarray) -> dict:
    """Solve max c s.t. M >= u_c u_c^dagger, M Hermitian PSD, clique-supported on V^2 x V^2.

    M((i,i),(i,i)) = 1; M((i1,i2),(j1,j2)) = 0 unless {i1,i2,j1,j2} is a clique of G.
    u_c((i1,i2)) = sqrt(c) if i1 == i2 else 0.
    Equivalently: max t (=c) s.t. M - t * e_diag e_diag^T >> 0  <=>  [M, e_diag; e_diag^T, 1/t] >> 0,
    or directly: maximize s s.t. [[1, s*e_diag^T], [s*e_diag, M]] >> 0, then c = s^2!
    (Wait: for linear SDP: maximize c with u = ones_diag: M >= c * u u^T? YES, that's exact!)
    """
    n = A.shape[0]
    # Active indices (i, j) where i == j or A[i, j] == 1
    active = [(i, j) for i in range(n) for j in range(n) if i == j or A[i, j] == 1]
    d = len(active)
    u = np.array([1.0 if i == j else 0.0 for (i, j) in active], dtype=float)
    # Build real-embedded Hermitian PSD variable: H = R + i J >= 0 <=> [[R, -J], [J, R]] >> 0
    # Wait: first check exact equivalence for both real and complex Hermitian!
    R = cp.Variable((d, d), symmetric=True)
    J = cp.Variable((d, d))  # skew-symmetric: J == -J.T
    c = cp.Variable(nonneg=True)
    cons = [
        J == -J.T,
        cp.bmat([[R, -J], [J, R]]) >> 0,
        R - c * np.outer(u, u) >> 0,  # wait: proper Hermitian condition is H - c * uu^T >= 0!
    ]
    cons = [
        J == -J.T,
        cp.bmat([[R - c * np.outer(u, u), -J], [J, R - c * np.outer(u, u)]]) >> 0,
    ]
    for a in range(d):
        i1, i2 = active[a]
        if i1 == i2:
            cons.append(R[a, a] == 1.0)
        for b in range(a + 1, d):
            j1, j2 = active[b]
            if not is_clique_tuple(A, (i1, i2, j1, j2)):
                cons.append(R[a, b] == 0.0)
                cons.append(J[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    c_val = float(c.value)
    phi_val = 1.0 / c_val if c_val > 0 else float("inf")
    # Also compute max |J| in solution and verify projection onto diagonal = TH(Gbar)!
    return {
        "status": prob.status,
        "active_dim": d,
        "c_uniform_complex": c_val,
        "phi_eq_1_over_c": phi_val,
        "max_abs_J": float(np.max(np.abs(J.value))),
    }


def solve_chiral_hermitian_theta_check(A: np.ndarray) -> dict:
    """Test whether complex skew-symmetric J_G in H_G = R_G + i J_G changes C(G) or helps C(G) x C(H)."""
    n = A.shape[0]
    # Standard Lovasz theta dual: min t s.t. H >= t*... wait: TH(Gbar) uniform c = 1/vartheta(G):
    # max c s.t. H = R + i J >= c * 1 1^T, R_ii = 1, H_ij = 0 on non-edges.
    R = cp.Variable((n, n), symmetric=True)
    J = cp.Variable((n, n))
    c = cp.Variable(nonneg=True)
    ones = np.ones((n, n))
    cons = [
        J == -J.T,
        cp.diag(R) == 1.0,
        cp.bmat([[R - c * ones, -J], [J, R - c * ones]]) >> 0,
    ]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(R[i, j] == 0.0)
                cons.append(J[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)

    # Also test a fixed chiral Hermitian fitting matrix H = I + a A + i b A_dir (positive semidefinite)
    # on C_n: test whether Re(H x H) = R x R - J x J has ANY tighter uniform c on G x G!
    best_b = 0.0
    best_c_chiral = 0.0
    best_c_real_part = 0.0
    if n in (5, 7) and np.all(A.sum(axis=1) == 2):
        # Circulant oriented cycle A_dir[i, i+1] = +1, A_dir[i, i-1] = -1
        Ad = np.zeros((n, n), dtype=float)
        for i in range(n):
            Ad[i, (i + 1) % n] = 1.0
            Ad[i, (i - 1) % n] = -1.0
        for b in np.linspace(0.0, 1.0, 21):
            # Find max a s.t. I + a A + i b Ad >= 0 (eigenvalues 1 + 2a cos + 2b sin >= 0)
            # Wait: max c = min eigval of (I + a A + i b Ad) / (n * ... )?
            # For fixed (a, b) with H >= 0, max c s.t. H >= c J is 1 / (1^T H^{-1} 1) = (1 + 2a)/n!
            # Check eigenvalue condition 1 + 2a cos(2pi k/n) - 2b sin(2pi k/n) >= 0 for all k=0..n-1
            ks = np.arange(n)
            a_max = min(
                (1.0 - 2.0 * b * math.sin(2.0 * math.pi * k / n)) / (-2.0 * math.cos(2.0 * math.pi * k / n))
                for k in ks
                if math.cos(2.0 * math.pi * k / n) < -1e-12
            )
            eigs_H = 1.0 + 2.0 * a_max * np.cos(2.0 * math.pi * ks / n) - 2.0 * b * np.sin(2.0 * math.pi * ks / n)
            if np.min(eigs_H) < -1e-9:
                continue
            c_h = (1.0 + 2.0 * a_max) / n
            if c_h > best_c_chiral:
                best_c_chiral = float(c_h)
                best_b = float(b)
                best_c_real_part = float((1.0 + 2.0 * a_max) / n)
        # Check Re(H x H) = R x R - J x J min eigenvalue at b = 0.25 vs b = 0
        b_t = 0.25
        ks = np.arange(n)
        a_t = min(
            (1.0 - 2.0 * b_t * math.sin(2.0 * math.pi * k / n)) / (-2.0 * math.cos(2.0 * math.pi * k / n))
            for k in ks
            if math.cos(2.0 * math.pi * k / n) < -1e-12
        )
        R0 = np.eye(n) + a_t * A.astype(float)
        J0 = b_t * Ad
        H_sq_real = np.kron(R0, R0) - np.kron(J0, J0)
        # Notice R0 alone has NEGATIVE eigenvalue!
        min_eig_R0 = float(np.min(np.linalg.eigvalsh(R0)))
        min_eig_Hsq_real = float(np.min(np.linalg.eigvalsh(H_sq_real)))
        chiral_detail = {
            "best_b": best_b,
            "best_c_chiral": best_c_chiral,
            "best_c_real_part_at_best_b": best_c_real_part,
            "b_0.25_a_max": float(a_t),
            "b_0.25_min_eig_R0": min_eig_R0,
            "b_0.25_min_eig_Re_HxH": min_eig_Hsq_real,
        }
    else:
        chiral_detail = {}

    return {
        "status": prob.status,
        "c_hermitian": float(c.value),
        "phi_hermitian": float(1.0 / c.value),
        "max_abs_J": float(np.max(np.abs(J.value))),
        "chiral_circulant_check": chiral_detail,
    }


def check_sym2_degree4_signed_closure() -> dict:
    """Test whether signed real/complex Sym^2 degree-4 clique-supported TTN corner closes on C5 x C5."""
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)

    # On C_5, the optimal Sym^2 (degree-4) homogeneous form P(z) = sum_i z_i^4 + a sum_{i~j} z_i^2 z_j^2
    # + b sum_{i~j} (z_i^3 z_j + z_i z_j^3) - c (sum_i z_i)^4 >= 0 on R^5 (or R_+^5)
    # Wait: test on independent sets z = 1_I -> |I| - c |I|^4 >= 0 => c <= |I|^{-3} => max c = 1/alpha^3!
    # At C_5, alpha = 2 => c_max = 1/8 = 0.125 (giving phi = 2.000, ALREADY below sqrt(5)!!).
    # Now check Kronecker closure of P_G tensor P_H on C_5 x C_5!
    # Specifically, optimize (a, b) on C_5 (real) with c = 1 / (5^(3/2)) (i.e. sqrt(5) threshold!)
    # AND at c = 1/8 (alpha(C_5)=2), and check min value of (T_5 tensor T_5)(Z) - c^2 (sum Z)^4
    # over Z in R_+^25 and Z in R^25!
    # Wait: even simpler, represent T_G directly as a 4-tensor on V^4 with diag=1, zero on non-cliques
    # (for multiset sum, only C_5 cliques exist: {i}, {i, i+1}!).
    # Parameterize the symmetric 4-tensor T_5(a, b) matching:
    #   T_{iiii} = 1, T_{iijj} (+6 perms) = 6*a, T_{iiij} (+4 perms) = 4*b on edges (i,j)!
    # Check both (1) P_5(z) >= c * (sum z)^4 on R^5, (2) (T_5 x T_5)(Z) >= c^2 * (sum Z)^4 on R_+^25 / R^25.
    def make_c5_sym4_params(a: float, b: float) -> np.ndarray:
        """4-tensor T5 on C_5 with T_{iiii}=1, edge 2-2 split=a (6 perms), edge 3-1 split=b (4 perms)."""
        n = 5
        T = np.zeros((n, n, n, n), dtype=float)
        for i in range(n):
            T[i, i, i, i] = 1.0
            for j in ((i + 1) % n, (i - 1) % n):
                if j > i:
                    # 2-2 multiset {i, i, j, j}: 6 placements
                    for p in set(itertools.permutations((i, i, j, j))):
                        T[p] = a
                    # 3-1 multisets {i, i, i, j} and {i, j, j, j}: 4 placements each
                    for p in set(itertools.permutations((i, i, i, j))):
                        T[p] = b
                    for p in set(itertools.permutations((i, j, j, j))):
                        T[p] = b
        return T

    def eval_poly4_vec(T: np.ndarray, z: np.ndarray) -> float:
        return float(np.einsum("ijkl,i,j,k,l->", T, z, z, z, z))

    def eval_kron_poly4(T1: np.ndarray, T2: np.ndarray, Z: np.ndarray) -> float:
        # Z is (n1, n2) matrix; compute sum T1_{i1..} T2_{j1..} Z_{i1,j1}..Z_{i4,j4} efficiently!
        # Factor step-by-step:
        # Step 1: contract i1, j1 -> A(i2,i3,i4, j2,j3,j4)? No, too big (5^6=15625) — fine for 5!
        # Better: contract mode-by-mode with Z(i,j):
        # For T5 (5x5x5x5), flatten 4-tensor as rank-1-sum or just contract on Z:
        # (n1=5, n2=5): 5^8 is big, so contract sequentially!
        # W1[i2,i3,i4, j1] = sum_{i1} T1[i1,i2,i3,i4] Z[i1,j1]  (size 5^4 = 625)
        # Wait: even better, for any specific Z, Z is rank <= 5, so Z = sum_r u_r v_r^T!
        U, s, Vt = np.linalg.svd(Z)
        # Keep only nonzero singular values (typically 1..5)
        nz = np.where(s > 1e-12)[0]
        total = 0.0
        # For 2D Z, sum_{a,b,c,d} s_a s_b s_c s_d * T1(u_a,u_b,u_c,u_d) * T2(v_a,v_b,v_c,v_d)
        # Precompute contractions along rank-r vectors (at most 5^4 = 625 terms!):
        r = len(nz)
        us = [U[:, k] * math.sqrt(s[k]) for k in nz]
        vs = [Vt[k, :] * math.sqrt(s[k]) for k in nz]
        # Build r^4 contracted tensors via tensordot:
        A = T1
        B = T2
        Um = np.stack(us, axis=1)  # (5, r)
        Vm = np.stack(vs, axis=1)  # (5, r)
        for _ in range(4):
            A = np.tensordot(A, Um, axes=([0], [0]))
            B = np.tensordot(B, Vm, axes=([0], [0]))
        return float(np.sum(A * B))

    # Notice: if T5 is a valid Sym^2 SOS with c = 1/5^2 (no! c = 1/5^{3/2} = 0.0894427 for sqrt(5)!),
    # test if the BEST (a, b) with c = 1/8 = 0.125 (alpha(C_5)=2) or c = 1/5^(3/2) survives C_5 x C_5!
    # Check specific adversarial vector Z_adv in C_5 x C_5:
    # Optimal independent 5-set of C_5^2: I = {(0,0),(1,2),(2,4),(3,1),(4,3)} -> sum Z^4 = 5, (sum Z)^4 = 625!
    # On I, T_5 x T_5 evaluates to 5 identically!
    # So c^2 * 625 <= 5  ==>  c^2 <= 1/125  ==>  c <= 1 / (5*sqrt(5)) = 0.0894427!
    # Now test c = 0.0894427 (exact sqrt(5) target!) and c = 0.125 (alpha(C_5)=2, impossible on C_5^2!)
    rng = np.random.default_rng(77)
    # Test the standard Sym^2 PSD (Bucket 6) optimal (a, b) via CLARABEL at C_5 and C_7!
    sym2_results = {}
    for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", C7b)):
        n = A.shape[0]
        # Build Sym^2 basis (upper-triangular pairs i <= j)
        pairs = [(i, j) for i in range(n) for j in range(i, n)]
        m = len(pairs)
        pair_idx = {p: k for k, p in enumerate(pairs)}
        # Group pairs of Sym^2 basis elements by their sorted 4-multiset
        multisets: dict[tuple[int, int, int, int], list[tuple[int, int, float]]] = {}
        for a_idx, (i, j) in enumerate(pairs):
            wi = math.sqrt(2.0) if i < j else 1.0
            for b_idx, (k, l) in enumerate(pairs):
                if b_idx < a_idx:
                    continue
                wk = math.sqrt(2.0) if k < l else 1.0
                ms = tuple(sorted((i, j, k, l)))
                coef = wi * wk * (2.0 if a_idx != b_idx else 1.0)
                multisets.setdefault(ms, []).append((a_idx, b_idx, coef))

        M = cp.Variable((m, m), symmetric=True)
        c = cp.Variable(nonneg=True)
        # Vector representing (sum z)^2 in Sym^2 basis: z_i^2 has coeff 1, z_i z_j (i<j) has coeff 2 -> with sqrt(2) basis: sqrt(2)!
        u = np.array([math.sqrt(2.0) if i < j else 1.0 for (i, j) in pairs], dtype=float)
        # Note: (z^T z_vec)^2 = (sum z_i)^4, and M - c * u u^T >= 0 ensures P(z) >= c*(sum z)^4 for ALL z in R^n!
        cons = [M - c * np.outer(u, u) >> 0]
        for ms, terms in multisets.items():
            expr = sum(coef * M[a_i, b_i] for (a_i, b_i, coef) in terms)
            if len(set(ms)) == 1:
                cons.append(expr == 1.0)
            elif not is_clique_tuple(A, ms):
                cons.append(expr == 0.0)
        prob = cp.Problem(cp.Maximize(c), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        c_val = float(c.value)
        phi_val = (1.0 / c_val) ** (1.0 / 3.0) if c_val > 0 else float("inf")
        entry = {
            "status": prob.status,
            "c_sym2_sos": c_val,
            "phi_eq_c_minus_1_3": phi_val,
        }
        if gname == "C5":
            # Extract signed edge parameters (a, b) of the actual symmetrized 4-tensor!
            Mv = M.value
            # For ms=(0,0,1,1): total coefficient = 6*a; for (0,0,0,1): total = 4*b
            ms_22 = sum(coef * Mv[ai, bi] for (ai, bi, coef) in multisets[(0, 0, 1, 1)])
            ms_31 = sum(coef * Mv[ai, bi] for (ai, bi, coef) in multisets[(0, 0, 0, 1)])
            a_par = float(ms_22 / 6.0)
            b_par = float(ms_31 / 4.0)
            # Check slot-misalignment violation on C_5 x C_5 using a misaligned non-edge pair!
            T5 = make_c5_sym4_params(a_par, b_par)
            # Test Z >= 0 and Z in R^25
            min_pos = float("inf")
            min_real = float("inf")
            # Specific adversarial Z for slot misalignment: pick edge (0,1) in G and non-edge (0,2) in H
            # (0,0),(0,2),(1,0),(1,2) in C5 x C5!
            for _ in range(150):
                Zp = rng.uniform(0, 1, size=(5, 5))
                val = eval_kron_poly4(T5, T5, Zp) - (c_val ** 2) * (float(np.sum(Zp)) ** 4)
                min_pos = min(min_pos, val)
                Zr = rng.normal(size=(5, 5))
                valr = eval_kron_poly4(T5, T5, Zr) - (c_val ** 2) * (float(np.sum(Zr)) ** 4)
                min_real = min(min_real, valr)
            # Also explicit 2x2 misaligned block Z on {(0,0),(1,0),(0,2),(1,2)} (signs +/-)
            Z_mis = np.zeros((5, 5))
            Z_mis[0, 0] = 1.0
            Z_mis[1, 0] = -1.0
            Z_mis[0, 2] = 1.0
            Z_mis[1, 2] = 1.0
            val_mis = eval_kron_poly4(T5, T5, Z_mis) - (c_val ** 2) * (float(np.sum(Z_mis)) ** 4)
            # Check positivity of T5 itself on R^5 (sanity)
            z_eq = np.ones(5)
            p5_unif = eval_poly4_vec(T5, z_eq) - c_val * (5.0 ** 4)
            # Also test SIGNED COMPLEX variant: replace T5 edge (i,i+1) by exp(+i phi), (i,i-1) by exp(-i phi)
            # on real Z: Re(T5 x T5) cancels cross terms only if Im != 0!
            entry.update(
                {
                    "extracted_a_22": a_par,
                    "extracted_b_31": b_par,
                    "sanity_P5_at_ones_margin": p5_unif,
                    "C5xC5_min_random_Z_nonneg": min_pos,
                    "C5xC5_min_random_Z_real": min_real,
                    "C5xC5_misaligned_2x2_block_val": val_mis,
                    "kronecker_closed": bool(min_pos >= -1e-7 and min_real >= -1e-7 and val_mis >= -1e-7),
                }
            )
            # Sweep signed complex phase twist: b -> b * exp(i phi) (chiral) on (T5_c x T5_c)(Z_mis)
            best_mis_complex = val_mis
            best_phi = 0.0
            for phi in np.linspace(0.0, math.pi, 13):
                # Chiral complex: T5(i,i,i,i+1) = b*e^{i phi}, T5(i,i,i,i-1) = b*e^{-i phi}
                # Check C5xC5 misaligned block value (real part on Z >= 0)
                # Note on Z_mis real, Re(T5_c x T5_c) = Re(T5_c)^2 - Im(T5_c)^2
                Tc = np.zeros((5, 5, 5, 5), dtype=np.complex128)
                for i in range(5):
                    Tc[i, i, i, i] = 1.0
                    for j, sg in (((i + 1) % 5, 1.0), ((i - 1) % 5, -1.0)):
                        for p in set(itertools.permutations((i, i, j, j))):
                            Tc[p] = a_par
                        for p in set(itertools.permutations((i, i, i, j))):
                            Tc[p] = b_par * np.exp(1j * sg * phi)
                # Evaluate Re(Tc x Tc)(Z_mis)
                ReT, ImT = Tc.real, Tc.imag
                val_c = (
                    eval_kron_poly4(ReT, ReT, Z_mis)
                    - eval_kron_poly4(ImT, ImT, Z_mis)
                    - (c_val ** 2) * (float(np.sum(Z_mis)) ** 4)
                )
                if val_c > best_mis_complex:
                    best_mis_complex = float(val_c)
                    best_phi = float(phi)
            entry["complex_chiral_best_misaligned_val"] = best_mis_complex
            entry["complex_chiral_best_phi"] = best_phi
        sym2_results[gname] = entry
    return sym2_results


def check_signed_indep_poly_corner() -> dict:
    """Factor-graph signed edge-weight partition function Z_G(b; w) = sum_x b^{|x|} prod_E (1 + w x_u x_v)."""
    C5, C7, C7b = cycle(5), cycle(7), complement(cycle(7))

    def exact_Z(A: np.ndarray, b: float, w: complex) -> complex:
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        tot = 0.0 + 0.0j
        for mask in range(1 << n):
            k = mask.bit_count()
            ecnt = 0
            for i, j in edges:
                if ((mask >> i) & 1) and ((mask >> j) & 1):
                    ecnt += 1
            tot += (b ** k) * ((1.0 + w) ** ecnt)
        return tot

    # Notice: for w = -1, Z_G(b; -1) = I(G; b) (exact independence polynomial!).
    # Check real signed w in {-1.0, -1.5, -2.0, -0.5, 0.5} and complex w = -1 + 0.5j, -1 + 1j
    # Dual corner definition: C_w(G) = {b >= 0 : |Z_G(b; w)| <= 2} (normalized on K_1: 1 + b <= 2 => b <= 1!)
    # Check on Kbar_m: Z_{Kbar_m}(b; w) = (1 + b)^m <= 2 => b <= 2^{1/m} - 1 (fails Kbar_m >= m!)
    # Better log-additive scaling: define phi_w(G) = 1 / b* where Z_G(b*; w) = 2^{...}? No, test max b s.t.
    # sum_{x} b^{|x|} prod (1+w x_u x_v) = (1 + b)^... -> for exact independence polynomial,
    # Shearer's threshold / smallest positive root of I(G; -b) = 0!
    # Check C_5, C_7, Cbar_7 at w = -1, -2, and smallest |root| of Z_G(z; w) = 0!
    results = {}
    for w_label, w in (
        ("w=-1_indep_poly", -1.0 + 0j),
        ("w=-2_ising_af", -2.0 + 0j),
        ("w=-0.5_soft", -0.5 + 0j),
        ("w=-1+0.5j_complex", -1.0 + 0.5j),
        ("w=-1+1j_complex", -1.0 + 1.0j),
    ):
        g_info = {}
        for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", C7b)):
            n = A.shape[0]
            edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
            coeffs = np.zeros(n + 1, dtype=np.complex128)
            for mask in range(1 << n):
                k = mask.bit_count()
                ecnt = sum(1 for i, j in edges if ((mask >> i) & 1) and ((mask >> j) & 1))
                coeffs[k] += (1.0 + w) ** ecnt
            # np.roots expects descending degree
            deg = int(np.max(np.where(np.abs(coeffs) > 1e-14)[0]))
            roots = np.roots(coeffs[deg::-1])
            min_abs_root = float(np.min(np.abs(roots)))
            # Note: on Kbar_m, (1+z)^m has root at z=-1 (min_abs=1), independent of m!
            # And on C_7 vs Cbar_7, check E-vs-Ebar asymmetry of min|root| and degree-1 log-radius!
            g_info[gname] = {
                "degree": deg,
                "min_abs_root": min_abs_root,
                "Z_at_1": [float(exact_Z(A, 1.0, w).real), float(exact_Z(A, 1.0, w).imag)],
                "alpha": alpha_exact(A),
            }
        # Ratio check (note: NOT multiplicative under strong product!)
        results[w_label] = g_info
    return results


# ---------------------------------------------------------------------------
# Experiment 5: Signed 4-tensor binary-tree TTN (12|34) bipartition rank floor
# ---------------------------------------------------------------------------
def experiment_5_signed_4tensor_ttn() -> dict:
    """Verify (12|34) bipartition rank >= minrk_C(G) for signed clique-supported 4-tensors."""
    rng = np.random.default_rng(2026)
    out = {}
    for gname, A in (("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", complement(cycle(7)))):
        n = A.shape[0]
        # Collect all clique 4-tuples
        clq4 = []
        for i1 in range(n):
            for i2 in range(n):
                if i1 != i2 and A[i1, i2] == 0:
                    continue
                for i3 in range(n):
                    if not is_clique_tuple(A, (i1, i2, i3)):
                        continue
                    for i4 in range(n):
                        if is_clique_tuple(A, (i1, i2, i3, i4)):
                            clq4.append((i1, i2, i3, i4))
        # Build random complex signed clique-supported 4-tensor with diag = 1
        T = np.zeros((n, n, n, n), dtype=np.complex128)
        for tup in clq4:
            if len(set(tup)) == 1:
                T[tup] = 1.0
            else:
                T[tup] = rng.normal() + 1j * rng.normal()
        M_12_34 = T.reshape(n * n, n * n)
        # Diagonal slice M_{(i,i),(j,j)} is a Haemers fitting matrix!
        diag_idx = [i * n + i for i in range(n)]
        M_diag = M_12_34[np.ix_(diag_idx, diag_idx)]
        sv_full = np.linalg.svd(M_12_34, compute_uv=False)
        sv_diag = np.linalg.svd(M_diag, compute_uv=False)
        # Also optimize non-diagonal entries to minimize nuclear norm of M_12_34 (fixed diag_slice = best Haemers proxy)
        # Verify numerically: rk(M_12_34) >= rk(M_diag) >= minrk_C(G) (3 for C5, 4 for C7, 3 for Cbar7)!
        out[gname] = {
            "num_clique_4tuples": len(clq4),
            "full_bipartition_dim": n * n,
            "random_complex_rk_12_34": int(np.sum(sv_full > 1e-10 * sv_full[0])),
            "diag_slice_haemers_rk": int(np.sum(sv_diag > 1e-10 * sv_diag[0])),
            "sv_diag_min_over_max": float(sv_diag[-1] / sv_diag[0]),
            "diag_slice_is_fitting": bool(
                np.allclose(np.diag(M_diag), 1.0)
                and all(abs(M_diag[i, j]) < 1e-12 for i in range(n) for j in range(n) if i != j and A[i, j] == 0)
            ),
            "interlacing_check_rk_full_ge_rk_diag": bool(
                np.sum(sv_full > 1e-10 * sv_full[0]) >= np.sum(sv_diag > 1e-10 * sv_diag[0])
            ),
        }
    return out


def main() -> int:
    t0 = time.monotonic()
    exp1 = experiment_1_bond_dim_functors()
    exp2 = experiment_2_scalar_baselines()
    exp3 = experiment_3_signed_clique3_fourier()
    exp4a = {k: solve_complex_clique_v2_psd_corner(v) for k, v in (("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", complement(cycle(7))))}
    exp4b = {k: solve_chiral_hermitian_theta_check(v) for k, v in (("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", complement(cycle(7))))}
    exp4c = check_sym2_degree4_signed_closure()
    exp4d = check_signed_indep_poly_corner()
    exp5 = experiment_5_signed_4tensor_ttn()
    elapsed = time.monotonic() - t0

    summary = {
        "agent": "p2_w06",
        "pod": "pod2_vrana",
        "runtime_seconds": round(elapsed, 4),
        "ground_truth": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "inv_sqrt5": 1.0 / SQRT5,
            "inv_vartheta_C7": 1.0 / VARTHETA_C7,
            "inv_vartheta_Cbar7": 1.0 / VARTHETA_C7_COMP,
        },
        "exp1_bond_dim_functors_bucket24": exp1,
        "exp2_scalar_3tensor_baselines": exp2,
        "exp3_signed_clique3_p3_fourier_bucket14": exp3,
        "exp4_signed_ttn_dual_corners": {
            "4a_complex_hermitian_clique_v2_psd": exp4a,
            "4b_chiral_hermitian_theta_and_cross_term": exp4b,
            "4c_sym2_degree4_signed_closure": exp4c,
            "4d_signed_indep_poly_factor_graph": exp4d,
        },
        "exp5_signed_4tensor_ttn_bipartition_floor": exp5,
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {elapsed:.3f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
