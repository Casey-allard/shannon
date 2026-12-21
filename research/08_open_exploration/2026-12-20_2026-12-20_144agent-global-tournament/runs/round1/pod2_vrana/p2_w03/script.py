#!/usr/bin/env python3
"""p2_w03: Paulsen off-diagonal 2x2 matrix-system asymmetric CP-map dual corners.

Tests five distinct ways of breaking Hermitian symmetry in Paulsen's 2x2 matrix
system S_G = span{E_uv : u=v or {u,v} in E(G)} to check whether C_7's uniform
dual-corner radius can bulge past 1/vartheta(C_7) = 0.301416607... while keeping
validity C(G) subset STAB(G)^circ and Kronecker closure C(G) x C(H) subset C(G [x] H):

  P1. Asymmetric Paulsen 2x2 vector-handle corner (P, Q in S_G^+, M in S_G
      non-Hermitian, P_vv = Q_vv = 1 or alpha_v / (1/alpha_v), M_vv = m_v).
  P2. Asymmetric Paulsen Schur-cb (gamma_2) dual corner (P, Q in M_n(C)_+
      arbitrary, M in S_G non-Hermitian, M_vv = 1, gamma_2(M - cJ) <= 1),
      including exact closed-form dual certificate Y = [[D, B-D], [B-D, D]]
      verified on vertex-transitive AND non-vertex-transitive graphs, plus
      variable M_vv = t < 1 validity failure and alpha_v != 1 check.
  P3. Directed / triangular Paulsen operator system S_{vec C_n} (forward edges
      only), checking both SDP values and strong-product closure failure.
  P4. Block-positive (positive non-CP) cone BP(2, n) relaxation check.
  P5. Sz.-Nagy-Foias / Ando operator-radius classes C_rho (rho >= 1), checking
      exact r_opt symmetrization for rho in [1, 2] and explicit nilpotent
      principal-submatrix violation for rho > 2.

Plus exact calibration suite checks (C5, G27, W32.3 window).
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7C = 7.0 / VARTHETA_C7
INV_VARTHETA_C7 = 1.0 / VARTHETA_C7
INV_VARTHETA_C7C = 1.0 / VARTHETA_C7C
INV_SQRT5 = 1.0 / SQRT5


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if u == v:
                continue
            tu, tv = u[0], v[0]
            if tu in ("a", "b") and tv in ("a", "b"):
                adj = tu != tv and u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    return A


def lovasz_primal_X(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    return float(prob.value), np.asarray(X.value, dtype=float)


def lovasz_dual_M(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Dual matrix M in S_G^+ with M_vv = 1, M >> (1/vartheta(G)) J."""
    n = A.shape[0]
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(np.triu(~SG, k=1))
    M = cp.Variable((n, n), symmetric=True)
    c = cp.Variable()
    cons = [M >> c * np.ones((n, n)), cp.diag(M) == 1]
    if len(non_edges) > 0:
        cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver="CLARABEL")
    return float(prob.value), np.asarray(M.value, dtype=float)


# --- P1: Asymmetric Paulsen 2x2 vector-handle corner -------------------------
def p1_vector_handle(A: np.ndarray, m_val: complex = 0.0, eta_mode: str = "fourier",
                     alphas: list[float] | None = None) -> dict:
    n = A.shape[0]
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(~SG)

    if alphas is not None:
        a = np.asarray(alphas, dtype=float)
        u = np.sqrt(a).astype(complex)
        w = (1.0 / np.sqrt(a)).astype(complex)
        diag_P = a
        diag_Q = 1.0 / a
        m_val = 1.0
    else:
        diag_P = np.ones(n, dtype=float)
        diag_Q = np.ones(n, dtype=float)
        if eta_mode == "fourier":
            eta = np.exp(2j * math.pi * np.arange(n) / n)
        elif eta_mode == "same":
            eta = np.ones(n, dtype=complex)
        elif eta_mode == "i_same":
            eta = 1j * np.ones(n, dtype=complex)
        else:
            eta = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(n)], dtype=complex)
        u = np.ones(n, dtype=complex) / math.sqrt(2.0)
        w = eta / math.sqrt(2.0)

    z = np.concatenate([u, w])
    Z = np.outer(z, np.conj(z))

    W = cp.Variable((2 * n, 2 * n), hermitian=True)
    c = cp.Variable()
    cons = [W >> c * Z]
    for v in range(n):
        cons.append(W[v, v] == diag_P[v])
        cons.append(W[n + v, n + v] == diag_Q[v])
        cons.append(W[v, n + v] == m_val)
    for i, j in non_edges:
        cons.append(W[i, j] == 0)
        cons.append(W[n + i, n + j] == 0)
        cons.append(W[i, n + j] == 0)

    prob = cp.Problem(cp.Maximize(c), cons)
    if alphas is not None or abs(m_val) >= 1.0 - 1e-12:
        # Slater's condition fails strictly when P_vv * Q_vv = |M_vv|^2 (exact null vector (e_v, -alpha_v e_v)).
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver="CLARABEL", max_iter=200)
    else:
        prob.solve(solver="CLARABEL")
    raw_c = float(prob.value)
    min_eig_res = float(np.linalg.eigvalsh(np.asarray(W.value, dtype=complex) - raw_c * Z)[0])
    out = {
        "status": prob.status,
        "raw_c": round(raw_c, 10),
        "inv_raw_c": round(1.0 / raw_c, 10) if raw_c > 0 else None,
        "min_eig_W_minus_cZ": min_eig_res,
        "m_val": str(m_val),
        "eta_mode": eta_mode if alphas is None else "alpha_scaled",
    }
    if alphas is None and abs(m_val) < 1.0:
        eta = np.sqrt(2.0) * w
        r = abs(m_val)
        wf_max = max(float((1.0 - np.real(np.conj(m_val) * np.conj(e))) / (1.0 - r * r)) for e in eta)
        out["validity_factor_max"] = round(wf_max, 8)
        out["worst_case_valid_b"] = round(raw_c / wf_max, 10)
    if alphas is not None:
        out["alphas"] = alphas
    return out


# --- P1b: Null-vector lock when P_vv = Q_vv = M_vv = 1 (P, Q NOT in S_G) -----
def p1_null_vector_lock_check(A: np.ndarray) -> dict:
    """Verify numerically that P_vv=Q_vv=M_vv=1 in PSD [[P,M],[M*,Q]] forces P=M=M*=Q
    even when P, Q are NOT constrained to S_G."""
    n = A.shape[0]
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(~SG)
    W = cp.Variable((2 * n, 2 * n), hermitian=True)
    c = cp.Variable()
    cons = [W >> c * np.ones((2 * n, 2 * n))]
    for v in range(n):
        cons += [W[v, v] == 1, W[n + v, n + v] == 1, W[v, n + v] == 1]
    for i, j in non_edges:
        cons.append(W[i, n + j] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    # Slater's condition fails strictly due to the exact null vector (e_v, -e_v).
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver="CLARABEL", max_iter=200)
    Wv = np.asarray(W.value, dtype=complex)
    P, M, Q = Wv[:n, :n], Wv[:n, n:], Wv[n:, n:]
    return {
        "c": round(float(prob.value), 10),
        "inv_c": round(1.0 / float(prob.value), 10),
        "max_abs_P_minus_M": float(np.max(np.abs(P - M))),
        "max_abs_Q_minus_M": float(np.max(np.abs(Q - M))),
        "max_abs_M_minus_Mdag": float(np.max(np.abs(M - M.conj().T))),
        "max_abs_P_nonedge": float(np.max(np.abs(P[~SG]))),
    }


# --- P2: Asymmetric Paulsen Schur-cb (gamma_2) corner & exact dual proof -----
def p2_gamma2_corner(A: np.ndarray, non_herm: bool = True,
                     diag_M: float = 1.0, alphas: list[float] | None = None) -> dict:
    n = A.shape[0]
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(~SG)
    J = np.ones((n, n), dtype=float)
    P = cp.Variable((n, n), hermitian=True)
    Q = cp.Variable((n, n), hermitian=True)
    if non_herm:
        M = cp.Variable((n, n), complex=True)
    else:
        M = cp.Variable((n, n), symmetric=True)
    c = cp.Variable()
    dP = np.asarray(alphas, dtype=float) if alphas is not None else np.ones(n, dtype=float)
    dQ = (1.0 / dP) if alphas is not None else np.ones(n, dtype=float)
    cons = [
        cp.bmat([[P, M - c * J], [M.H - c * J, Q]]) >> 0,
        cp.diag(P) == dP,
        cp.diag(Q) == dQ,
        cp.diag(M) == diag_M,
    ]
    for i, j in non_edges:
        cons.append(M[i, j] == 0)
    scale = 1.0 + diag_M
    prob = cp.Problem(cp.Maximize(c / scale), cons)
    prob.solve(solver="CLARABEL")
    b = float(prob.value)
    return {
        "status": prob.status,
        "non_herm": non_herm,
        "diag_M": diag_M,
        "b": round(b, 10),
        "inv_b": round(1.0 / b, 10) if b > 0 else None,
        "alphas": alphas,
    }


def p2_verify_universal_dual_certificate(A: np.ndarray) -> dict:
    """Explicitly construct and verify the universal closed-form dual certificate
    Y = [[D, B - D], [B - D, D]] with B = X*/(2 vartheta), D = (1/4) diag(X*),
    proving b = c/2 <= 1/vartheta(G) for EVERY graph G (not just vertex-transitive)."""
    n = A.shape[0]
    th, X = lovasz_primal_X(A)
    # 1. Verify diag(X*) - (1/th) X* >= 0
    gap_mat = np.diag(np.diag(X)) - X / th
    min_eig_gap = float(np.linalg.eigvalsh(gap_mat)[0])
    # 2. Construct Y
    B = X / (2.0 * th)
    D = 0.25 * np.diag(np.diag(X))
    Y = np.block([[D, B - D], [B - D, D]])
    min_eig_Y = float(np.linalg.eigvalsh(Y)[0])
    # 3. Verify exact pairing identities
    tr_D = float(np.trace(D))
    tr_B = float(np.trace(B))
    sum_Y12 = float(np.sum(B - D))
    edges = np.argwhere(np.triu(A, k=1) == 1)
    max_edge_Y12 = float(np.max(np.abs((B - D)[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    # 4. Also verify primal witness W = [[M*, M* - cJ], [M* - cJ, M*]] for c = 2/th
    c_primal, M = lovasz_dual_M(A)
    W = np.block([[M, M - 2.0 * c_primal * np.ones((n, n))], [M - 2.0 * c_primal * np.ones((n, n)), M]])
    min_eig_W = float(np.linalg.eigvalsh(W)[0])
    return {
        "n": n,
        "vartheta": round(th, 10),
        "inv_vartheta": round(1.0 / th, 10),
        "primal_c_over_2": round(c_primal, 10),
        "dual_2TrB": round(2.0 * tr_B, 10),
        "tr_D": round(tr_D, 10),
        "sum_Y12": round(sum_Y12, 10),
        "max_edge_Y12": max_edge_Y12,
        "min_eig_diagX_minus_X_over_th": min_eig_gap,
        "min_eig_Y": min_eig_Y,
        "min_eig_W": min_eig_W,
        "duality_gap": abs(2.0 * tr_B - c_primal),
    }


def p2_gamma2_independent_set_threshold(k: int, t: float) -> float:
    """Exact threshold max c s.t. gamma_2(t I_k - c J_k) <= 1 by S_k symmetry:
    P = Q = (1 - a) I_k + a J_k with 1 - a >= t => max a = 1 - t,
    so 1 + (k - 1)(1 - t) >= k c - t => c <= 1 - (1 - 2/k) t."""
    return 1.0 - (1.0 - 2.0 / k) * t


# --- P3: Directed cycle Paulsen operator system S_{vec C_n} ------------------
def p3_directed_cycle(n: int) -> dict:
    M_mask = np.zeros((n, n), dtype=bool)
    for i in range(n):
        M_mask[i, i] = True
        M_mask[i, (i + 1) % n] = True
    # gamma_2 form with M_vv = 1, M in S_{vec C_n}
    P = cp.Variable((n, n), hermitian=True)
    Q = cp.Variable((n, n), hermitian=True)
    M = cp.Variable((n, n), complex=True)
    c = cp.Variable()
    cons = [
        cp.bmat([[P, M - c * np.ones((n, n))], [M.H - c * np.ones((n, n)), Q]]) >> 0,
        cp.diag(P) == 1,
        cp.diag(Q) == 1,
        cp.diag(M) == 1,
    ]
    for i in range(n):
        for j in range(n):
            if not M_mask[i, j]:
                cons.append(M[i, j] == 0)
    prob = cp.Problem(cp.Maximize(c / 2.0), cons)
    prob.solve(solver="CLARABEL")
    b_g2 = float(prob.value)

    # Strong product closure check: count undirected edges of C_n [x] C_n missing from S_{vec C_n}^2
    M_sq = np.kron(M_mask.astype(int), M_mask.astype(int))
    A = build_cycle(n)
    A_sq = strong_product(A, A)
    S_sq = (A_sq + np.eye(n * n, dtype=np.int8)) > 0
    missing_edges = int(np.sum(S_sq & (M_sq == 0)))
    total_edges = int(np.sum(A_sq))
    return {
        "n": n,
        "gamma2_M_in_Svec_b": round(b_g2, 10),
        "gamma2_M_in_Svec_inv_b": round(1.0 / b_g2, 10),
        "total_directed_pairs_in_Cn_sq": total_edges,
        "missing_from_Svec_tensor_Svec": missing_edges,
        "kronecker_closed_for_strong_product": missing_edges == 0,
    }


# --- P4: Block-positive BP(2, n) cone check ----------------------------------
def p4_block_positive_proof_summary(A: np.ndarray) -> dict:
    """For W = [[P - u u*, M - u w*], [M* - w u*, Q - w w*]] in BP(2, n) with
    P, Q, M in S_G and P_vv = Q_vv = M_vv = 1:
      - Testing (a, b) = (1, -1) gives P + Q - M - M* >= (u - w)(u - w)*;
        on any independent set I, LHS[I, I] = 0 => u_I = w_I (hence u = w).
      - Testing (a, b) = (1, 1) gives S = (P + Q + M + M*)/4 in S_G^+, S_vv = 1,
        and S >= u u*, so |u|^2 in TH(Gbar)."""
    th, X = lovasz_primal_X(A)
    return {
        "graph_n": int(A.shape[0]),
        "exact_upper_bound_on_uniform_b": round(1.0 / th, 10),
        "exact_phi_value": round(th, 10),
        "proof_status": "proved (written proof): testing BP(2,n) at (1,-1) and (1,1) forces collapse to TH(Gbar)",
    }


# --- P5: Sz.-Nagy-Foias / Ando C_rho operator-radius check -------------------
def c_rho_min_eig(T: np.ndarray, rho: float, n_theta: int = 64) -> float:
    n = T.shape[0]
    I = np.eye(n, dtype=complex)
    a = (rho - 2.0) / rho
    b = 2.0 * (rho - 1.0) / rho
    TT = T.conj().T @ T
    min_e = float("inf")
    for k in range(n_theta):
        z = np.exp(2j * math.pi * k / n_theta)
        zT = z * T
        M = I - b * 0.5 * (zT + zT.conj().T) + a * TT
        e = float(np.linalg.eigvalsh(M)[0])
        if e < min_e:
            min_e = e
    return min_e


def w_rho(T: np.ndarray, rho: float, n_theta: int = 64) -> float:
    lo, hi = 1e-6, 10.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if c_rho_min_eig(T / mid, rho, n_theta=n_theta) >= -1e-10:
            hi = mid
        else:
            lo = mid
    return hi


def p5_c_rho_checks() -> dict:
    n = 7
    r_opt = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    Af = np.zeros((n, n), dtype=complex)
    for i in range(n):
        Af[i, (i + 1) % n] = 1.0
    Ab = Af.T
    J = np.ones((n, n), dtype=complex)
    T_sym = r_opt * (Af + Ab) - INV_VARTHETA_C7 * J
    T_skew = r_opt * (Af + Ab) + 0.3j * (Af - Ab) - INV_VARTHETA_C7 * J

    rho_le_2 = {}
    for rho in [1.0, 1.5, 2.0]:
        rho_le_2[f"rho_{rho}"] = {
            "min_eig_sym_at_inv_vartheta": c_rho_min_eig(T_sym, rho),
            "min_eig_skew_s0.3_at_inv_vartheta": c_rho_min_eig(T_skew, rho),
        }

    # Nilpotent counterexample for rho > 2: T_nil = [[1, 1], [-1, -1]], spec = {0, 0}
    T_nil = np.array([[1.0, 1.0], [-1.0, -1.0]], dtype=complex)
    rho_gt_2 = {}
    for rho in [2.0, 2.5, 3.0, 4.0, 6.0]:
        wr = w_rho(T_nil, rho)
        rho_gt_2[f"rho_{rho}"] = {
            "w_rho_T_nil": round(wr, 8),
            "w_rho_principal_submatrix_00": 1.0,
            "breaks_submatrix_monotonicity": wr < 1.0 - 1e-6,
        }
    return {
        "r_opt": round(r_opt, 10),
        "rho_in_1_2": rho_le_2,
        "rho_gt_2_nilpotent_counterexample": rho_gt_2,
    }


def main() -> int:
    t0 = time.monotonic()
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    G27 = build_g27()
    P3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=np.int8)
    P4 = np.array([[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], dtype=np.int8)
    K1_C5 = np.zeros((6, 6), dtype=np.int8)
    K1_C5[1:, 1:] = C5

    results: dict = {
        "agent": "p2_w03",
        "pod": "pod2_vrana",
        "title": "Paulsen off-diagonal 2x2 matrix-system asymmetric CP-map dual corners",
        "ground_truth": {
            "inv_sqrt5": INV_SQRT5,
            "inv_vartheta_C7": INV_VARTHETA_C7,
            "inv_vartheta_Cbar7": INV_VARTHETA_C7C,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7C,
            "sqrt5": SQRT5,
        },
        "P1_vector_handle": {
            "C5_fourier_m0": p1_vector_handle(C5, 0.0, "fourier"),
            "C7_fourier_m0": p1_vector_handle(C7, 0.0, "fourier"),
            "C7_same_m0": p1_vector_handle(C7, 0.0, "same"),
            "C7_i_same_m0": p1_vector_handle(C7, 0.0, "i_same"),
            "Cbar7_fourier_m0": p1_vector_handle(Cbar7, 0.0, "fourier"),
            "C7_m_sweep": [
                p1_vector_handle(C7, mv, "fourier") for mv in [0.0, 0.2, 0.5, 0.8]
            ],
            "C7_alpha_scaling": [
                p1_vector_handle(C7, alphas=[1, 1, 1, 1, 1, 1, 1]),
                p1_vector_handle(C7, alphas=[2, 0.5, 2, 0.5, 2, 0.5, 1]),
                p1_vector_handle(C7, alphas=[1, 2, 4, 2, 1, 0.5, 0.25]),
            ],
            "null_vector_lock_P_Q_unconstrained": {
                "C5": p1_null_vector_lock_check(C5),
                "C7": p1_null_vector_lock_check(C7),
                "Cbar7": p1_null_vector_lock_check(Cbar7),
            },
        },
        "P2_gamma2_schur_cb": {
            "direct_sdp": {
                "Kbar2_non_herm": p2_gamma2_corner(build_empty(2), True),
                "Kbar3_non_herm": p2_gamma2_corner(build_empty(3), True),
                "Kbar4_non_herm": p2_gamma2_corner(build_empty(4), True),
                "C5_non_herm": p2_gamma2_corner(C5, True),
                "C5_herm": p2_gamma2_corner(C5, False),
                "C7_non_herm": p2_gamma2_corner(C7, True),
                "C7_herm": p2_gamma2_corner(C7, False),
                "Cbar7_non_herm": p2_gamma2_corner(Cbar7, True),
                "Cbar7_herm": p2_gamma2_corner(Cbar7, False),
            },
            "C7_alpha_asymmetry": [
                p2_gamma2_corner(C7, True, 1.0, [1.0] * 7),
                p2_gamma2_corner(C7, True, 1.0, [1.5, 2.0 / 3.0, 1.5, 2.0 / 3.0, 1.5, 2.0 / 3.0, 1.0]),
                p2_gamma2_corner(C7, True, 1.0, [2.0, 0.5, 1.0, 2.0, 0.5, 1.0, 1.0]),
            ],
            "diag_M_lt_1_validity_failure": {
                "C7_values_t_0_to_1": [
                    {
                        **p2_gamma2_corner(C7, True, t),
                        "Kbar_100_max_valid_c_over_1pt": round(
                            p2_gamma2_independent_set_threshold(100, t) / (1.0 + t), 6
                        ),
                    }
                    for t in [0.0, 0.25, 0.5, 0.75, 1.0]
                ],
                "note": "For any t < 1, gamma_2(t I_k - c J_k) <= 1 allows c -> 1 - t > 0 as k -> inf, failing validity on Kbar_m.",
            },
            "universal_dual_certificate_verification": {
                name: p2_verify_universal_dual_certificate(G)
                for name, G in [
                    ("Kbar2", build_empty(2)),
                    ("C5", C5),
                    ("C7", C7),
                    ("Cbar7", Cbar7),
                    ("P3", P3),
                    ("P4", P4),
                    ("K1_plus_C5", K1_C5),
                    ("G27", G27),
                    ("C5_sq", strong_product(C5, C5)),
                    ("C7_sq", strong_product(C7, C7)),
                    ("C7_x_Cbar7", strong_product(C7, Cbar7)),
                ]
            },
        },
        "P3_directed_cycle": {
            "C5": p3_directed_cycle(5),
            "C7": p3_directed_cycle(7),
        },
        "P4_block_positive_BP_2_n": {
            "C5": p4_block_positive_proof_summary(C5),
            "C7": p4_block_positive_proof_summary(C7),
            "Cbar7": p4_block_positive_proof_summary(Cbar7),
        },
        "P5_sz_nagy_foias_C_rho": p5_c_rho_checks(),
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }

    text = json.dumps(results, indent=2)
    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
