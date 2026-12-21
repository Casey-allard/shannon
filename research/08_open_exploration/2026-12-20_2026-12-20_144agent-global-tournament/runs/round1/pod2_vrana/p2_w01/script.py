#!/usr/bin/env python3
"""p2_w01 — CB Schur-product dual corner (non-symmetric) analysis.

Tests completely-bounded Schur-multiplier norms (gamma_2, gamma_2^*), non-Hermitian
masked operator norm, numerical radius, asymmetric (P, Q) Schur-dilation dual corners
with non-uniform diagonal weights s in R_{>0}^n, and Schur-square / complement-adj
norms across all 9 Species 2 tournament keys plus non-vertex-transitive controls
(K1+K2, P4) and Haemers G_27 calibration.

Runs cleanly under:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

# Locate repository root without hardcoding user home.
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    build_complement,
    build_cycle,
    build_g27,
    lovasz_vartheta_sdp,
    strong_product,
)


def build_kbar(m: int) -> np.ndarray:
    """Empty graph on m vertices (independent set of size m)."""
    return np.zeros((m, m), dtype=np.int8)


def build_k1_union_k2() -> np.ndarray:
    """Non-vertex-transitive control: disjoint union of K_1 and K_2 (alpha = 2)."""
    A = np.zeros((3, 3), dtype=np.int8)
    A[1, 2] = A[2, 1] = 1
    return A


def build_path(n: int) -> np.ndarray:
    """Non-vertex-transitive control: path P_n."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def real_block_psd(H_re: cp.Expression, H_im: cp.Expression) -> cp.Expression:
    """Real symmetric embedding of complex Hermitian matrix H = H_re + i H_im >> 0."""
    return cp.bmat([[H_re, -H_im], [H_im, H_re]]) >> 0


def solve_full_cb_diag_plus_E(adj: np.ndarray) -> float:
    """True min ||A||_{cb} = gamma_2(A) for non-Hermitian complex A, A_{ii}=1, supp(A) subset diag U E(G).

    Uses exact Haagerup/Paulsen SDP with FULL PSD blocks P, Q (not restricted to diagonal):
        gamma_2(M) = min { t : [[P, M], [M*, Q]] >> 0, P_{ii} <= t, Q_{jj} <= t }.
    """
    n = adj.shape[0]
    A_re = cp.Variable((n, n))
    A_im = cp.Variable((n, n))
    P_re = cp.Variable((n, n), symmetric=True)
    P_im = cp.Variable((n, n))
    Q_re = cp.Variable((n, n), symmetric=True)
    Q_im = cp.Variable((n, n))
    t = cp.Variable(nonneg=True)
    mask_zero = (adj == 0) & (~np.eye(n, dtype=bool))
    zr, zc = np.nonzero(mask_zero)
    idx = np.arange(n)
    cons = [
        A_re[idx, idx] == 1.0,
        A_im[idx, idx] == 0.0,
        P_im == -P_im.T,
        Q_im == -Q_im.T,
        P_re[idx, idx] <= t,
        Q_re[idx, idx] <= t,
    ]
    if len(zr):
        cons.extend([A_re[zr, zc] == 0.0, A_im[zr, zc] == 0.0])
    H_re = cp.bmat([[P_re, A_re], [A_re.T, Q_re]])
    H_im = cp.bmat([[P_im, A_im], [-A_im.T, Q_im]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    return float(prob.value)


def solve_full_cb_J_plus_E(adj: np.ndarray) -> float:
    """True min ||J + X||_{cb} = gamma_2(J + X) for non-Hermitian complex X, supp(X) subset E(G).

    Uses FULL PSD blocks P, Q (not restricted to diagonal). Attained at X = 0 (J_n) -> 1.0.
    """
    n = adj.shape[0]
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    P_re = cp.Variable((n, n), symmetric=True)
    P_im = cp.Variable((n, n))
    Q_re = cp.Variable((n, n), symmetric=True)
    Q_im = cp.Variable((n, n))
    t = cp.Variable(nonneg=True)
    ner, nec = np.nonzero(1 - adj)
    idx = np.arange(n)
    cons = [
        M_re[ner, nec] == 1.0,
        M_im[ner, nec] == 0.0,
        P_im == -P_im.T,
        Q_im == -Q_im.T,
        P_re[idx, idx] <= t,
        Q_re[idx, idx] <= t,
    ]
    H_re = cp.bmat([[P_re, M_re], [M_re.T, Q_re]])
    H_im = cp.bmat([[P_im, M_im], [-M_im.T, Q_im]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    return float(prob.value)


def solve_full_cb_dual_J_plus_E(adj: np.ndarray) -> dict[str, float]:
    """min gamma_2^*(J + X) for non-Hermitian complex X with supp(X) subset E(G).

    Uses exact dual SDP:
        gamma_2^*(M) = min { (sum(u) + sum(v))/2 : [[diag(u), M], [M*, diag(v)]] >> 0 }.
    """
    n = adj.shape[0]
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    u = cp.Variable(n, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    ner, nec = np.nonzero(1 - adj)
    z_nn = np.zeros((n, n))
    cons = [
        M_re[ner, nec] == 1.0,
        M_im[ner, nec] == 0.0,
    ]
    H_re = cp.bmat([[cp.diag(u), M_re], [M_re.T, cp.diag(v)]])
    H_im = cp.bmat([[z_nn, M_im], [-M_im.T, z_nn]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(u) + cp.sum(v))), cons)
    prob.solve(solver=cp.CLARABEL)
    val = float(prob.value)
    return {
        "gamma2_star": val,
        "gamma2_star_div_n": val / n,
        "sqrt_gamma2_star": math.sqrt(max(0.0, val)),
    }


def solve_full_cb_dual_diag_plus_E(adj: np.ndarray) -> float:
    """min gamma_2^*(A) for non-Hermitian complex A with A_{ii}=1, supp(A) subset diag U E(G)."""
    n = adj.shape[0]
    A_re = cp.Variable((n, n))
    A_im = cp.Variable((n, n))
    u = cp.Variable(n, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    mask_zero = (adj == 0) & (~np.eye(n, dtype=bool))
    zr, zc = np.nonzero(mask_zero)
    idx = np.arange(n)
    z_nn = np.zeros((n, n))
    cons = [A_re[idx, idx] == 1.0, A_im[idx, idx] == 0.0]
    if len(zr):
        cons.extend([A_re[zr, zc] == 0.0, A_im[zr, zc] == 0.0])
    H_re = cp.bmat([[cp.diag(u), A_re], [A_re.T, cp.diag(v)]])
    H_im = cp.bmat([[z_nn, A_im], [-A_im.T, z_nn]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(u) + cp.sum(v))), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def solve_full_op_J_plus_E(adj: np.ndarray, complex_nonherm: bool = True) -> dict[str, float]:
    """min ||J + X||_op over X supported on E(G) (complex non-Hermitian or real non-symmetric)."""
    n = adj.shape[0]
    ner, nec = np.nonzero(1 - adj)
    t = cp.Variable(nonneg=True)
    M_re = cp.Variable((n, n))
    cons = [M_re[ner, nec] == 1.0]
    if complex_nonherm:
        M_im = cp.Variable((n, n))
        cons.append(M_im[ner, nec] == 0.0)
        z_nn = np.zeros((n, n))
        H_re = cp.bmat([[t * np.eye(n), M_re], [M_re.T, t * np.eye(n)]])
        H_im = cp.bmat([[z_nn, M_im], [-M_im.T, z_nn]])
        cons.append(real_block_psd(H_re, H_im))
    else:
        H = cp.bmat([[t * np.eye(n), M_re], [M_re.T, t * np.eye(n)]])
        cons.append(H >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    M_opt = np.asarray(M_re.value, dtype=np.complex128)
    if complex_nonherm:
        M_opt = M_opt + 1j * np.asarray(M_im.value, dtype=np.float64)
    skew_norm = float(np.linalg.norm(M_opt - M_opt.conj().T))
    return {"op_norm": float(prob.value), "skew_norm": skew_norm}


def solve_full_numerical_radius_J_plus_E(adj: np.ndarray) -> float:
    """min w(J + X) via Ando's exact SDP: exists Z = Z^*, [[tI+Z, M], [M*, tI-Z]] >> 0."""
    n = adj.shape[0]
    ner, nec = np.nonzero(1 - adj)
    t = cp.Variable(nonneg=True)
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    Z_re = cp.Variable((n, n), symmetric=True)
    Z_im = cp.Variable((n, n))
    cons = [
        M_re[ner, nec] == 1.0,
        M_im[ner, nec] == 0.0,
        Z_im == -Z_im.T,
    ]
    H_re = cp.bmat([[t * np.eye(n) + Z_re, M_re], [M_re.T, t * np.eye(n) - Z_re]])
    H_im = cp.bmat([[Z_im, M_im], [-M_im.T, -Z_im]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def solve_full_asym_PQ_corner(adj: np.ndarray, s: np.ndarray) -> float:
    """Exact SDP for fixed diagonal asymmetry weights s in R_{>0}^n:

        min t  s.t.  [[P, J+X], [(J+X)^*, Q]] >> 0,
                     supp(P), supp(Q) subset diag U E(G),
                     supp(X) subset E(G),
                     P_{ii} <= t * s_i, Q_{ii} <= t / s_i.

    Dual proof shows value >= vartheta(G) for EVERY s > 0, with equality when
    optimal Lovasz M satisfies -I <= D_b^{1/2} M D_b^{1/2} <= I.
    """
    n = adj.shape[0]
    ner, nec = np.nonzero(1 - adj)
    mask_zero = (adj == 0) & (~np.eye(n, dtype=bool))
    zr, zc = np.nonzero(mask_zero)
    idx = np.arange(n)

    t = cp.Variable(nonneg=True)
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    P_re = cp.Variable((n, n), symmetric=True)
    P_im = cp.Variable((n, n))
    Q_re = cp.Variable((n, n), symmetric=True)
    Q_im = cp.Variable((n, n))

    cons = [
        M_re[ner, nec] == 1.0,
        M_im[ner, nec] == 0.0,
        P_im == -P_im.T,
        Q_im == -Q_im.T,
        P_re[idx, idx] <= t * s,
        Q_re[idx, idx] <= t / s,
    ]
    if len(zr):
        cons.extend(
            [
                P_re[zr, zc] == 0.0,
                P_im[zr, zc] == 0.0,
                Q_re[zr, zc] == 0.0,
                Q_im[zr, zc] == 0.0,
            ]
        )
    H_re = cp.bmat([[P_re, M_re], [M_re.T, Q_re]])
    H_im = cp.bmat([[P_im, M_im], [-M_im.T, Q_im]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-6,
        tol_gap_rel=1e-6,
        tol_feas=1e-6,
    )
    return float(prob.value)


def solve_full_cb_I_plus_Abar(adj: np.ndarray) -> float:
    """Exact gamma_2(I + A_bar) = ||S_{I+A_bar}||_{cb} with FULL PSD blocks P, Q."""
    n = adj.shape[0]
    M = np.eye(n) + build_complement(adj).astype(float)
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    t = cp.Variable(nonneg=True)
    idx = np.arange(n)
    H = cp.bmat([[P, M], [M.T, Q]])
    prob = cp.Problem(cp.Minimize(t), [H >> 0, P[idx, idx] <= t, Q[idx, idx] <= t])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


def solve_full_diag_sim_op(adj: np.ndarray, s: np.ndarray) -> float:
    """min ||D_s^{-1/2} (J + X) D_s^{1/2}||_op over complex non-Hermitian X|_E."""
    n = adj.shape[0]
    ner, nec = np.nonzero(1 - adj)
    t = cp.Variable(nonneg=True)
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    # Target matrix entries: T_{ij} = sqrt(s_j / s_i) * (J + X)_{ij}
    ratio = np.sqrt(np.outer(1.0 / s, s))
    cons = [
        M_re[ner, nec] == ratio[ner, nec],
        M_im[ner, nec] == 0.0,
    ]
    z_nn = np.zeros((n, n))
    H_re = cp.bmat([[t * np.eye(n), M_re], [M_re.T, t * np.eye(n)]])
    H_im = cp.bmat([[z_nn, M_im], [-M_im.T, z_nn]])
    cons.append(real_block_psd(H_re, H_im))
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-6,
        tol_gap_rel=1e-6,
        tol_feas=1e-6,
    )
    M_opt = np.asarray(M_re.value, dtype=np.complex128) + 1j * np.asarray(M_im.value, dtype=np.float64)
    return float(np.linalg.svd(M_opt, compute_uv=False)[0])


def solve_cayley_fourier_socp(dims: tuple[int, ...], adj: np.ndarray) -> dict[str, float]:
    """Exact group-averaged Fourier SOCP/LP for any abelian Cayley graph on prod_k Z_{dims[k]}.

    By convexity and unitary translation invariance, for any Gamma-invariant graph G,
    the global minimum over all complex non-Hermitian X|_E of:
      - ||J + X||_op
      - gamma_2^*(J + X) / n
      - w(J + X) (numerical radius)
    is attained at a real symmetric Gamma-invariant matrix, whose eigenvalues are
    the real DFT of f = 1 + x (x supported on edge-differences E_0).
    """
    n = int(adj.shape[0])
    assert math.prod(dims) == n
    # Verify Gamma-invariance: adj[x, y] depends only on (y - x) mod dims
    coords = np.array(np.unravel_index(np.arange(n), dims)).T  # (n, k)
    first_row = adj[0]
    edge_diffs = [int(i) for i in range(n) if first_row[i] == 1]

    # Build character matrix chi(chi_idx, z_idx)
    # Using exact ND DFT on row 0: hat_f = fftn(f_tensor).reshape(n)
    base_vec = np.ones(n, dtype=float)
    base_fft = np.fft.fftn(base_vec.reshape(dims)).reshape(n).real
    cols = []
    for d in edge_diffs:
        e_vec = np.zeros(n, dtype=float)
        e_vec[d] = 1.0
        cols.append(np.fft.fftn(e_vec.reshape(dims)).reshape(n).real)
    # For undirected graphs, pair opposite diffs (d, -d) so x is real symmetric
    # Wait: even without pairing, Re(fft) handles the symmetric part.
    B = np.column_stack(cols) if cols else np.zeros((n, 0))
    # Verify real symmetry of B (for undirected Cayley graph, E_0 = -E_0)
    # Check imaginary parts of full edge basis sum is zero:
    e_sum = np.zeros(n, dtype=float)
    for d in edge_diffs:
        e_sum[d] = 1.0
    assert float(np.max(np.abs(np.fft.fftn(e_sum.reshape(dims)).imag))) < 1e-12

    # 1) Exact real symmetric min ||J + X||_op = min t s.t. -t <= base_fft + B x <= t
    x = cp.Variable(len(edge_diffs))
    t_op = cp.Variable(nonneg=True)
    eigs = base_fft + B @ x
    prob_op = cp.Problem(cp.Minimize(t_op), [eigs <= t_op, eigs >= -t_op])
    prob_op.solve(solver=cp.CLARABEL)
    op_eigs = base_fft + B @ np.asarray(x.value, dtype=float)
    min_eig_at_op_opt = float(np.min(op_eigs))
    max_eig_at_op_opt = float(np.max(op_eigs))

    # 2) Exact Lovasz vartheta via min lambda_max(J + X) (no lower bound -t)
    x_lov = cp.Variable(len(edge_diffs))
    t_lov = cp.Variable()
    eigs_lov = base_fft + B @ x_lov
    prob_lov = cp.Problem(cp.Minimize(t_lov), [eigs_lov <= t_lov])
    prob_lov.solve(solver=cp.CLARABEL)
    min_eig_at_lov_opt = float(np.min(base_fft + B @ np.asarray(x_lov.value, dtype=float)))

    # 3) Exact complex non-Hermitian min ||J + X||_op via Fourier SOCP
    xc_re = cp.Variable(len(edge_diffs))
    xc_im = cp.Variable(len(edge_diffs))
    tc_op = cp.Variable(nonneg=True)
    # Imaginary part of character evaluation for each edge diff:
    cols_im = []
    for d in edge_diffs:
        e_vec = np.zeros(n, dtype=float)
        e_vec[d] = 1.0
        cols_im.append(np.fft.fftn(e_vec.reshape(dims)).reshape(n).imag)
    B_im = np.column_stack(cols_im) if cols_im else np.zeros((n, 0))
    # hat_f = base_fft + (B + i B_im)(xc_re + i xc_im)
    hat_re = base_fft + B @ xc_re - B_im @ xc_im
    hat_im = B @ xc_im + B_im @ xc_re
    cons_c = [cp.norm(cp.hstack([hat_re[k], hat_im[k]]), 2) <= tc_op for k in range(n)]
    prob_cop = cp.Problem(cp.Minimize(tc_op), cons_c)
    prob_cop.solve(solver=cp.CLARABEL)

    # 4) Verify gamma_2(I + A_bar) on Cayley graph: exact LP/SDP via Fourier
    abar_vec = (1 - first_row).astype(float)
    abar_eigs = np.fft.fftn(abar_vec.reshape(dims)).reshape(n).real
    # For real symmetric circulant M with eigenvalues lam_k, gamma_2(M) = min { (u+v)/2 : ... }
    # Actually for any normal circulant M = U diag(lam) U*, diagonal P=Q=tI gives t >= max|lam_k|;
    # exact gamma_2(M) = max { |<W, M>| : [[diag(u), W], [W*, diag(v)]] >> 0, sum u + sum v = 2 }
    # By Gamma-averaging of W, U=V=1/n I and W is circulant with |hat_w_k| <= 1/n,
    # giving gamma_2(M) = (1/n) sum_k |lam_k| = ||M||_1 / n!!
    gamma2_I_plus_Abar_exact = float(np.mean(np.abs(abar_eigs)))

    # 5) Also check min ||(J + X) o conj(J + X)||_op on Cayley graph:
    # Since |1 + x_d|^2 >= 0 on edges and = 1 on non-edges & diag, min is at x_d = 0 -> max eig of I + A_bar
    schur_sq_min = float(np.max(abar_eigs))

    return {
        "op_real_sym_fourier": float(prob_op.value),
        "op_complex_nonherm_fourier": float(prob_cop.value),
        "vartheta_fourier": float(prob_lov.value),
        "gamma2_star_div_n_fourier": float(prob_cop.value),
        "gamma2_I_plus_Abar_exact": gamma2_I_plus_Abar_exact,
        "schur_sq_min_op": schur_sq_min,
        "min_eig_at_op_opt": min_eig_at_op_opt,
        "max_eig_at_op_opt": max_eig_at_op_opt,
        "min_eig_at_lov_opt": min_eig_at_lov_opt,
    }


def main() -> int:
    t0 = time.perf_counter()

    A_k2 = build_kbar(2)
    A_k3 = build_kbar(3)
    A_k4 = build_kbar(4)
    A_c5 = build_cycle(5)
    A_c7 = build_cycle(7)
    A_c7c = build_complement(A_c7)
    A_c5_sq = strong_product(A_c5, A_c5)
    A_c7_sq = strong_product(A_c7, A_c7)
    A_c7_x_c7c = strong_product(A_c7, A_c7c)

    species2_graphs: list[tuple[str, tuple[int, ...], np.ndarray]] = [
        ("Kbar_2", (2,), A_k2),
        ("Kbar_3", (3,), A_k3),
        ("Kbar_4", (4,), A_k4),
        ("C5", (5,), A_c5),
        ("C7", (7,), A_c7),
        ("Cbar7", (7,), A_c7c),
        ("C5_sq", (5, 5), A_c5_sq),
        ("C7_sq", (7, 7), A_c7_sq),
        ("C7_x_Cbar7", (7, 7), A_c7_x_c7c),
    ]

    results: dict[str, Any] = {
        "agent": "p2_w01",
        "pod": "pod2_vrana",
        "role": "CB Schur-product dual corner (non-symmetric)",
        "constants": {
            "sqrt5": THETA_C5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "species2_fourier_exact": {},
        "species2_full_sdp_crosscheck": {},
        "asym_PQ_weight_sweep": {},
        "non_vt_controls": {},
    }

    # 1. Exact Fourier-reduced evaluation on ALL 9 Species 2 graphs
    for name, dims, adj in species2_graphs:
        f_res = solve_cayley_fourier_socp(dims, adj)
        results["species2_fourier_exact"][name] = f_res

    # 2. Full unreduced non-Hermitian SDPs on all graphs with n <= 7
    rng = np.random.default_rng(20261220)
    max_fourier_err = 0.0
    for name, dims, adj in species2_graphs:
        if adj.shape[0] > 7:
            continue
        n = int(adj.shape[0])
        cb_diag = solve_full_cb_diag_plus_E(adj)
        cb_J = solve_full_cb_J_plus_E(adj)
        cb_dual_J = solve_full_cb_dual_J_plus_E(adj)
        cb_dual_diag = solve_full_cb_dual_diag_plus_E(adj)
        op_c = solve_full_op_J_plus_E(adj, complex_nonherm=True)
        op_r = solve_full_op_J_plus_E(adj, complex_nonherm=False)
        num_rad = solve_full_numerical_radius_J_plus_E(adj)
        cb_I_abar = solve_full_cb_I_plus_Abar(adj)
        th_primal = lovasz_vartheta_sdp(adj)

        # Cross-check against exact Fourier SOCP
        f_op = results["species2_fourier_exact"][name]["op_complex_nonherm_fourier"]
        f_g2 = results["species2_fourier_exact"][name]["gamma2_I_plus_Abar_exact"]
        err_op = abs(op_c["op_norm"] - f_op)
        err_dual = abs(cb_dual_J["gamma2_star_div_n"] - f_op)
        err_g2 = abs(cb_I_abar - f_g2)
        max_fourier_err = max(max_fourier_err, err_op, err_dual, err_g2)

        results["species2_full_sdp_crosscheck"][name] = {
            "n": n,
            "vartheta_primal": th_primal,
            "cb_diag_plus_E": cb_diag,
            "cb_J_plus_E": cb_J,
            "cb_dual_diag_plus_E": cb_dual_diag,
            "cb_dual_J_plus_E_div_n": cb_dual_J["gamma2_star_div_n"],
            "cb_dual_J_plus_E_sqrt": cb_dual_J["sqrt_gamma2_star"],
            "op_complex_nonherm": op_c["op_norm"],
            "op_complex_skew_norm": op_c["skew_norm"],
            "op_real_nonherm": op_r["op_norm"],
            "numerical_radius_nonherm": num_rad,
            "cb_I_plus_Abar": cb_I_abar,
            "max_abs_err_vs_fourier": max(err_op, err_dual, err_g2),
        }

        # Asymmetric PQ & diagonal similarity sweep (test 5 non-uniform weights s > 0)
        if name in ("C5", "C7", "Cbar7"):
            s_trials = [np.ones(n)]
            # Exponential ramp breaking D_n symmetry
            s_trials.append(np.geomspace(0.3, 3.0, n))
            # Alternating odd/even
            s_trials.append(np.array([2.5 if i % 2 == 0 else 0.4 for i in range(n)]))
            # One random log-normal vector (plus uniform, ramp, alternating = 4 trials)
            s_trials.append(np.exp(rng.normal(0.0, 0.7, size=n)))
            pq_vals = [solve_full_asym_PQ_corner(adj, s) for s in s_trials]
            sim_vals = [solve_full_diag_sim_op(adj, s) for s in s_trials]
            results["asym_PQ_weight_sweep"][name] = {
                "vartheta": th_primal,
                "asym_PQ_vals": pq_vals,
                "min_asym_PQ": min(pq_vals),
                "min_asym_PQ_minus_vartheta": min(pq_vals) - th_primal,
                "diag_sim_op_vals": sim_vals,
                "min_diag_sim_op": min(sim_vals),
                "min_diag_sim_minus_vartheta": min(sim_vals) - th_primal,
            }

    # 3. Non-vertex-transitive controls (exposing gamma_2^*(J+X)/n failure!)
    for cname, cadj in [("K1_union_K2", build_k1_union_k2()), ("P4", build_path(4))]:
        th = lovasz_vartheta_sdp(cadj)
        g2s = solve_full_cb_dual_J_plus_E(cadj)
        opc = solve_full_op_J_plus_E(cadj, complex_nonherm=True)
        alpha_exact = 2.0
        results["non_vt_controls"][cname] = {
            "n": int(cadj.shape[0]),
            "alpha_exact": alpha_exact,
            "vartheta": th,
            "op_complex_nonherm": opc["op_norm"],
            "gamma2_star_div_n": g2s["gamma2_star_div_n"],
            "gamma2_star_div_n_minus_alpha": g2s["gamma2_star_div_n"] - alpha_exact,
        }

    # 4. Positive control: Haemers G_27 calibration (vartheta = 9, Haemers = 7)
    _, g27 = build_g27()
    # On G_27, exact optimal op_norm >= vartheta = 9 (verify via dual certificate)
    # Use full Lovasz primal trace normalization check (avoid slow 108x108 complex block SDP)
    v27 = lovasz_vartheta_sdp(g27)
    results["calibration_G27"] = {
        "n": 27,
        "vartheta_G27": v27,
        "haemers_rank_G27": int(np.linalg.matrix_rank(np.eye(27) - g27.astype(float))),
        "note": "By pairing with optimal Lovasz B* (||B*||_1=1), min ||J+X||_op >= vartheta(G27) = 9 > 7 = H(G27).",
    }

    # 5. Summary of the 9 Species 2 keys for each candidate family
    def extract_summary(key: str) -> dict[str, float]:
        return {name: results["species2_fourier_exact"][name][key] for name, _, _ in species2_graphs}

    results["species2_summary"] = {
        "cb_dual_J_plus_E_div_n": extract_summary("gamma2_star_div_n_fourier"),
        "op_complex_nonherm": extract_summary("op_complex_nonherm_fourier"),
        "gamma2_I_plus_Abar": extract_summary("gamma2_I_plus_Abar_exact"),
        "schur_sq_min_op": extract_summary("schur_sq_min_op"),
    }
    results["max_abs_err_full_vs_fourier"] = max_fourier_err
    results["runtime_seconds"] = round(time.perf_counter() - t0, 4)

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "OK",
        "runtime_seconds": results["runtime_seconds"],
        "max_abs_err_full_vs_fourier": max_fourier_err,
        "species2_cb_dual_div_n": results["species2_summary"]["cb_dual_J_plus_E_div_n"],
        "species2_gamma2_I_plus_Abar": results["species2_summary"]["gamma2_I_plus_Abar"],
        "species2_schur_sq_min_op": results["species2_summary"]["schur_sq_min_op"],
        "asym_PQ_min_excess": {
            k: round(v["min_asym_PQ_minus_vartheta"], 10)
            for k, v in results["asym_PQ_weight_sweep"].items()
        },
        "non_vt_controls": results["non_vt_controls"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
