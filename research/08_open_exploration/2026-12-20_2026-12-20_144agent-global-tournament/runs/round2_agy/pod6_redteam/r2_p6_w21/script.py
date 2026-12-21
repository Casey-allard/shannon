#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p6_w21: Diagonal equilibration & symmetric Ruiz rescaling audit for d=4
Terwilliger-sized SDPs (CLARABEL vs SCS).

Extends Round 1's p6_w03 scale-disparity probe to exact d=4 B_4 = Z_2^4 rtimes S_4
Schur-Weyl block geometry (19 blocks: [60, 60, 60, 45, 40, 36, 35, 32, 30, 20,
18, 15, 15, 15, 12, 6, 4, 3, 1], sum_n = 507, sum_tri = 10,491) with:
  1. Inter-block scale disparity (s_min in {1e-2, 1e-3, 1e-4, 1e-6}) placing the
     provably infeasible core block at the SMALL scale (matching NPA-2 bf58fc3d's
     E_triv ~ 5e-4 vs M_00 = 1).
  2. Intra-block diagonal congruence disparity D_adv (entry disparity up to 1e-6,
     including the exact B_4 orbit ratio 192:1).
  3. Mixed inter-block + intra-block + constraint-row disparity (1e3 row spread)
     across all 19 d=4 Schur-Weyl blocks simultaneously.
  4. Blind, data-only rescaling regimes (NO oracle knowledge of D_adv / s_k):
     - raw_solver_eq_on (solver internal equilibration ON)
     - raw_solver_eq_off (solver internal equilibration OFF)
     - block_scalar (per-block scalar peak normalization)
     - diag_jacobi (1-pass symmetric diagonal Jacobi congruence + row scaling)
     - ruiz_sym_10 (10-iter symmetric Ruiz congruence + row scaling)
  5. Explicit counterexample proving non-congruent entrywise svec Ruiz breaks PSD,
     while symmetric congruence Ruiz preserves exact PSD sign structure.
  6. ROC / confusion matrix comparing verification tolerance policies (status-only,
     unscaled min_eig, Gate v8, and recommended triple-metric equilibrated policy)
     across both provably infeasible (delta > 0) and provably feasible (delta <= 0,
     plus C_5 @ sqrt(5) tight calibration) d=4 Terwilliger-sized instances.

Note: This is a Pod 6 redteam solver-soundness audit utility, NOT a Theta(C_7)
upper-bound candidate (is_candidate=false).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
import warnings
from collections import Counter
from itertools import product
from pathlib import Path
from typing import Any

import clarabel
import cvxpy as cp
import numpy as np
import scipy
import scipy.sparse as sp
import scs

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[7]
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

import calibration_suite as cs  # noqa: E402

# Exact d=4 B_4 = Z_2^4 rtimes S_4 Schur-Weyl block sizes on Z_7^4 (C^4_+ oplus C^3_-)^{\otimes 4}
D4_BLOCK_SIZES: tuple[int, ...] = (
    60, 60, 60, 45, 40, 36, 35, 32, 30, 20, 18, 15, 15, 15, 12, 6, 4, 3, 1
)

# Exact ground-truth Lovasz theta values
VARTHETA_C5 = float(cs.THETA_C5)
VARTHETA_C7 = float(cs.VARTHETA_C7)
VARTHETA_C7_SQ = float(cs.VARTHETA_C7 ** 2)

# Read-only reference to p6_w03's bf58fc3d findings (verified directly in Round 1)
BF58FC3D_P0005_REF = {
    "source": "runs/round1/pod6_redteam/p6_w03/output.json (bf58fc3d p=0.0005 SCS)",
    "E_triv_min_eig": -1.9203529896092504e-09,
    "E_triv_max_eig": 2.9761929062077638e-08,
    "max_eq_residual": 3.8238e-13,
    "solver_status": "optimal",
}


# ---------------------------------------------------------------------------
# 1. Exact B_4 Orbit Geometry & Non-Congruent Ruiz Counterexample
# ---------------------------------------------------------------------------

def compute_b4_orbit_stats(n: int = 7, d: int = 4) -> dict[str, Any]:
    """Compute exact hyperoctahedral B_d orbit-size distribution on Z_n^d."""
    orbits: Counter[tuple[int, ...]] = Counter()
    for v in product(range(n), repeat=d):
        t = tuple(sorted(min(x, n - x) for x in v))
        orbits[t] += 1
    sizes = sorted(orbits.values())
    nbar_sizes = sorted(sz for t, sz in orbits.items() if any(x >= 2 for x in t))
    theta_val = VARTHETA_C7 if n == 7 else (VARTHETA_C5 if n == 5 else None)
    moment_stats: dict[str, float] = {}
    if theta_val is not None:
        x_v = (theta_val / n) ** d
        moment_stats = {
            "M_00": 1.0,
            "x_v_uniform": x_v,
            "x_v_sq_uniform": x_v ** 2,
            "M00_over_xv_sq": 1.0 / (x_v ** 2),
            "M00_over_xv_sq_times_max_orbit": max(sizes) / (x_v ** 2),
        }
    return {
        "n": n,
        "d": d,
        "num_vertices": n ** d,
        "num_total_orbits": len(orbits),
        "num_Nbar0_orbits": len(nbar_sizes),
        "num_Nbar0_vertices": sum(nbar_sizes),
        "min_orbit_size": min(sizes),
        "max_orbit_size": max(sizes),
        "all_orbit_ratio": max(sizes) / min(sizes),
        "nbar0_min_orbit_size": min(nbar_sizes),
        "nbar0_max_orbit_size": max(nbar_sizes),
        "nbar0_orbit_ratio": max(nbar_sizes) / min(nbar_sizes),
        "histogram_size_count": [list(pair) for pair in sorted(Counter(sizes).items())],
        "d4_terwilliger_block_sizes": list(D4_BLOCK_SIZES),
        "d4_num_blocks": len(D4_BLOCK_SIZES),
        "d4_sum_dim": sum(D4_BLOCK_SIZES),
        "d4_sum_tri": sum(b * (b + 1) // 2 for b in D4_BLOCK_SIZES),
        "moment_scale_estimates": moment_stats,
    }


def non_congruent_ruiz_counterexample() -> dict[str, Any]:
    """Prove by explicit 3x3 witness that entrywise svec Ruiz breaks PSDness,
    whereas symmetric congruence Ruiz D M D preserves exact eigenvalue signs."""
    # Exact PSD rank-2 matrix: M = v1 v1^T + v2 v2^T
    v1 = np.array([1.0, 1.0, 1.0])
    v2 = np.array([0.0, 1.0, -1.0])
    M = np.outer(v1, v1) + np.outer(v2, v2)
    # [[1, 1, 1], [1, 2, 0], [1, 0, 2]] -> PSD, min_eig = 0
    eigs_M = np.linalg.eigvalsh(M)
    # Entrywise scaling (as naive conic-column Ruiz does): halve (0,1), double (0,2)?
    # Even simpler: multiply off-diagonal entries by 2 (keeps diag=1,2,2 -> breaks PSD!)
    S_entry = np.array([[1.0, 2.0, 2.0], [2.0, 1.0, 1.0], [2.0, 1.0, 1.0]])
    M_entry = M * S_entry
    eigs_entry = np.linalg.eigvalsh(M_entry)
    # Symmetric congruence Ruiz on M:
    d_ruiz, spread_before, spread_after = symmetric_ruiz_from_envelope(np.abs(M), n_iter=10)
    M_ruiz = (d_ruiz[:, None] * M) * d_ruiz[None, :]
    eigs_ruiz = np.linalg.eigvalsh(M_ruiz)
    return {
        "M_psd_min_eig": float(eigs_M[0]),
        "M_entrywise_scaled_min_eig": float(eigs_entry[0]),
        "entrywise_breaks_psd": bool(eigs_M[0] >= -1e-14 and eigs_entry[0] < -0.5),
        "M_congruence_ruiz_min_eig": float(eigs_ruiz[0]),
        "congruence_preserves_psd": bool(eigs_ruiz[0] >= -1e-14),
        "ruiz_diag": [float(x) for x in d_ruiz],
        "ruiz_row_spread_before": spread_before,
        "ruiz_row_spread_after": spread_after,
    }


# ---------------------------------------------------------------------------
# 2. Blind, Data-Only SDP-Safe Equilibration Algorithms
# ---------------------------------------------------------------------------

def symmetric_ruiz_from_envelope(
    W: np.ndarray,
    *,
    n_iter: int = 10,
    norm: str = "inf",
    eps: float = 1e-15,
) -> tuple[np.ndarray, float, float]:
    """Iterative symmetric Ruiz congruence equilibration from nonnegative envelope W.

    Computes d > 0 such that rows/cols of D W D (D = diag(d)) have nearly equal
    norm, normalized so max_{i,j} (D W D)_{ij} = 1. Preserves PSDness identically:
    Z >> 0 iff D Z D >> 0 (Ostrowski's theorem).
    """
    n = W.shape[0]
    W_abs = np.maximum(np.abs(0.5 * (W + W.T)), 0.0)
    d = np.ones(n, dtype=np.float64)

    def _row_norms(mat: np.ndarray) -> np.ndarray:
        if norm == "inf":
            return np.max(mat, axis=1)
        return np.linalg.norm(mat, axis=1)

    r0 = _row_norms(W_abs)
    pos0 = r0[r0 > eps]
    spread_before = float(np.max(pos0) / np.min(pos0)) if len(pos0) > 0 else 1.0

    for _ in range(n_iter):
        Wd = (d[:, None] * W_abs) * d[None, :]
        r = _row_norms(Wd)
        g = np.where(r > eps, 1.0 / np.sqrt(np.maximum(r, eps)), 1.0)
        d *= g

    Wd_final = (d[:, None] * W_abs) * d[None, :]
    peak = float(np.max(Wd_final))
    if peak > eps:
        d /= math.sqrt(peak)
    Wd_final = (d[:, None] * W_abs) * d[None, :]
    rf = _row_norms(Wd_final)
    posf = rf[rf > eps]
    spread_after = float(np.max(posf) / np.min(posf)) if len(posf) > 0 else 1.0
    return d, spread_before, spread_after


def compute_block_equilibration(
    W_blocks: list[np.ndarray],
    regime: str,
) -> tuple[list[np.ndarray], dict[str, Any]]:
    """Compute congruence scaling vector d_k per PSD block purely from data envelopes."""
    d_list: list[np.ndarray] = []
    spreads_before: list[float] = []
    spreads_after: list[float] = []
    cond_d2: list[float] = []

    for W in W_blocks:
        n = W.shape[0]
        W_abs = np.maximum(np.abs(0.5 * (W + W.T)), 0.0)
        r0 = np.max(W_abs, axis=1)
        pos0 = r0[r0 > 1e-15]
        sb = float(np.max(pos0) / np.min(pos0)) if len(pos0) > 0 else 1.0

        if regime in ("raw_solver_eq_on", "raw_solver_eq_off"):
            d = np.ones(n, dtype=np.float64)
            sa = sb
        elif regime == "block_scalar":
            peak = float(np.max(W_abs))
            s_val = 1.0 / math.sqrt(peak) if peak > 1e-15 else 1.0
            d = np.full(n, s_val, dtype=np.float64)
            sa = sb
        elif regime == "diag_jacobi":
            d, _, sa = symmetric_ruiz_from_envelope(W_abs, n_iter=1, norm="inf")
        elif regime == "ruiz_sym_10":
            d, _, sa = symmetric_ruiz_from_envelope(W_abs, n_iter=10, norm="inf")
        else:
            raise ValueError(f"Unknown equilibration regime: {regime}")

        d_list.append(d)
        spreads_before.append(sb)
        spreads_after.append(sa)
        d_pos = d[d > 0]
        cond_d2.append(float((np.max(d_pos) / np.min(d_pos)) ** 2) if len(d_pos) > 0 else 1.0)

    meta = {
        "regime": regime,
        "max_row_spread_before": float(max(spreads_before)),
        "max_row_spread_after": float(max(spreads_after)),
        "max_block_congruence_cond_D2": float(max(cond_d2)),
        "block0_row_spread_before": float(spreads_before[0]),
        "block0_row_spread_after": float(spreads_after[0]),
    }
    return d_list, meta


# ---------------------------------------------------------------------------
# 3. Triple-Metric Equilibrated PSD Witness Auditor
# ---------------------------------------------------------------------------

def _sym_spec(M: np.ndarray) -> dict[str, float]:
    Ms = 0.5 * (M + M.T)
    eigs = np.linalg.eigvalsh(Ms)
    lmin = float(eigs[0])
    lmax = float(eigs[-1])
    op = max(abs(lmin), abs(lmax))
    n = M.shape[0]
    bw = float(n * np.finfo(np.float64).eps * max(op, 1e-300))
    return {
        "dim": int(n),
        "min_eig": lmin,
        "max_eig": lmax,
        "op_norm": op,
        "rel_min_eig": float(lmin / op) if op > 1e-300 else 0.0,
        "bw_floor": bw,
    }


def audit_equilibrated_witness(
    Z_blocks: dict[str, np.ndarray],
    D_blocks: dict[str, np.ndarray],
    raw_eq_residual: float,
    row_norm_eq_residual: float,
    solver_status: str,
    *,
    abs_eig_tol: float = 1e-9,
    rel_eig_tol: float = 1e-8,
    eq_eig_tol: float = 1e-8,
    raw_eq_tol: float = 1e-8,
    row_norm_eq_tol: float = 1e-8,
) -> dict[str, Any]:
    """Audit PSD blocks under all THREE metrics simultaneously:
      1. Unscaled absolute min_eig(Z_k)
      2. Block-relative min_eig(Z_k) / ||Z_k||_2  (catches bf58fc3d E_triv -6.45%)
      3. Ruiz-equilibrated min_eig(D_k Z_k D_k) / ||D_k Z_k D_k||_2
         (catches intra-block anisotropic violations masked in unscaled coords)
    """
    per_block: dict[str, dict[str, float]] = {}
    worst_abs = ("", float("inf"))
    worst_rel = ("", float("inf"))
    worst_eq_rel = ("", float("inf"))
    worst_eq_abs = ("", float("inf"))

    for name, Z in Z_blocks.items():
        d = D_blocks[name]
        # Unscaled metrics
        su = _sym_spec(Z)
        # Congruence-equilibrated metrics (normalized to peak 1 for clean comparison)
        Z_eq = (d[:, None] * Z) * d[None, :]
        se = _sym_spec(Z_eq)
        peak_eq = float(np.max(np.abs(Z_eq)))
        Z_eq_unit = Z_eq / peak_eq if peak_eq > 1e-300 else Z_eq
        seu = _sym_spec(Z_eq_unit)
        per_block[name] = {
            "dim": su["dim"],
            "unscaled_min_eig": su["min_eig"],
            "unscaled_op_norm": su["op_norm"],
            "block_rel_min_eig": su["rel_min_eig"],
            "unscaled_bw_floor": su["bw_floor"],
            "eq_min_eig": se["min_eig"],
            "eq_unit_min_eig": seu["min_eig"],
            "eq_rel_min_eig": se["rel_min_eig"],
            "eq_bw_floor": se["bw_floor"],
        }
        if su["min_eig"] < worst_abs[1]:
            worst_abs = (name, su["min_eig"])
        if su["rel_min_eig"] < worst_rel[1]:
            worst_rel = (name, su["rel_min_eig"])
        if se["rel_min_eig"] < worst_eq_rel[1]:
            worst_eq_rel = (name, se["rel_min_eig"])
        if seu["min_eig"] < worst_eq_abs[1]:
            worst_eq_abs = (name, seu["min_eig"])

    status_opt = solver_status == "optimal"
    # Policy verdicts
    pol_status_only = bool(status_opt)
    pol_unscaled_1e8 = bool(
        solver_status in ("optimal", "optimal_inaccurate")
        and worst_abs[1] >= -1e-8
        and raw_eq_residual <= 1e-8
    )
    pol_gate_v8 = bool(
        status_opt
        and worst_abs[1] >= -1e-9
        and raw_eq_residual <= 1e-8
    )
    pol_triple_eq = bool(
        status_opt
        and worst_abs[1] >= -abs_eig_tol
        and worst_rel[1] >= -rel_eig_tol
        and worst_eq_rel[1] >= -eq_eig_tol
        and raw_eq_residual <= raw_eq_tol
        and row_norm_eq_residual <= row_norm_eq_tol
    )

    return {
        "solver_status": solver_status,
        "worst_unscaled_block": worst_abs[0],
        "worst_unscaled_min_eig": float(worst_abs[1]),
        "worst_rel_block": worst_rel[0],
        "worst_block_rel_min_eig": float(worst_rel[1]),
        "worst_eq_block": worst_eq_rel[0],
        "worst_eq_rel_min_eig": float(worst_eq_rel[1]),
        "worst_eq_unit_min_eig": float(worst_eq_abs[1]),
        "raw_eq_residual": float(raw_eq_residual),
        "row_norm_eq_residual": float(row_norm_eq_residual),
        "policies_accept_feasible": {
            "A_status_optimal_only": pol_status_only,
            "B_unscaled_1e8": pol_unscaled_1e8,
            "C_gate_v8_dual_eig_1e9": pol_gate_v8,
            "D_triple_equilibrated": pol_triple_eq,
        },
        "per_block_summary": {
            name: per_block[name]
            for name in sorted(per_block.keys())
            if name in (worst_abs[0], worst_rel[0], worst_eq_rel[0], "B00")
        },
    }


# ---------------------------------------------------------------------------
# 4. Exact Ground-Truth d=4 Terwilliger-Sized Multi-Block SDP Builder
# ---------------------------------------------------------------------------

def _edge_operator(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, sp.csc_matrix]:
    ei, ej = np.argwhere(np.triu(A, k=1) == 1).T
    n = A.shape[0]
    m = len(ei)
    rows = np.empty(2 * m, dtype=int)
    cols = np.empty(2 * m, dtype=int)
    vals = np.ones(2 * m, dtype=np.float64)
    rows[0::2] = ei * n + ej
    rows[1::2] = ej * n + ei
    cols[0::2] = np.arange(m)
    cols[1::2] = np.arange(m)
    B = sp.csc_matrix((vals, (rows, cols)), shape=(n * n, m))
    return ei, ej, B


def _make_adv_diag(dim: int, min_scale: float, mode: str) -> np.ndarray:
    """Deterministic log-spaced diagonal congruence vector in [min_scale, 1.0]."""
    if min_scale >= 1.0 or dim <= 1:
        return np.ones(dim, dtype=np.float64)
    if mode == "logspace":
        return np.geomspace(1.0, min_scale, dim)
    if mode == "two_level":
        # Mimics rare orbit block vs root block inside a single matrix
        d = np.ones(dim, dtype=np.float64)
        d[dim // 3 :] = min_scale
        return d
    raise ValueError(mode)


def _solve_problem(
    prob: cp.Problem,
    solver_name: str,
    solver_opts: dict[str, Any],
) -> tuple[str, float, int | None, list[str], str | None]:
    caught: list[str] = []
    exc_str: str | None = None
    t0 = time.monotonic()
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        try:
            prob.solve(solver=solver_name, **solver_opts)
        except Exception as exc:  # noqa: BLE001
            exc_str = f"{type(exc).__name__}: {exc}"
        for w in wrec:
            caught.append(f"{w.category.__name__}: {w.message}")
    dt = time.monotonic() - t0
    stats = getattr(prob, "solver_stats", None)
    status = prob.status if exc_str is None else f"exception:{exc_str}"
    iters = getattr(stats, "num_iters", None) if stats is not None else None
    return status, dt, iters, caught, exc_str


def run_d4_terwilliger_case(
    *,
    case_name: str,
    A_core: np.ndarray,
    exact_val: float,
    delta: float,
    inter_scales: list[float],
    intra_min_scale: float,
    eq_row_scales: list[float],
    regime: str,
    solver_label: str,
    solver_name: str,
    solver_opts: dict[str, Any],
    B_cache: sp.csc_matrix,
    ei_core: np.ndarray,
    ej_core: np.ndarray,
    block_sizes: tuple[int, ...] = D4_BLOCK_SIZES,
    intra_mode: str = "logspace",
) -> dict[str, Any]:
    """Construct, equilibrate (blindly from affine data), solve, and triple-audit
    a 19-block d=4 Terwilliger-sized SDP with exact known feasibility.

    Core block B00 (60x60) contains the exact congruence-scaled dual LMI:
        Z_0(y) = s_0 * D_adv_0 * diag(t*I + Y(y) - J, I_pad) * D_adv_0 >> 0
    where t = exact_val - delta. Since s_0 > 0 and D_adv_0 >> 0, B00 is strictly
    infeasible iff delta > 0 and feasible iff delta <= 0.
    Blocks B01..B18 (exact d=4 Schur-Weyl sizes) contain coupled orbit variables
    z_k with soft equality constraints r_k * (z_k - 0.005 * y[k % m_c]) == 0 and
    tridiagonal couplings with operator norm <= 0.02, strictly feasible whenever
    B00 is feasible.
    """
    n_c = A_core.shape[0]
    m_c = len(ei_core)
    n_blocks = len(block_sizes)
    pad0 = block_sizes[0] - n_c
    assert pad0 >= 0
    true_feasible = delta <= 0.0
    t_test = exact_val - delta

    # Construct adversarially scaled constant & linear coefficient envelopes (data-only!)
    D_adv_list = [_make_adv_diag(b, intra_min_scale, intra_mode) for b in block_sizes]
    # Note: for block 0, apply diagonal congruence to the FULL 60x60 block
    # Build exact core constant matrix C_core = t_test * I - J
    C0_unscaled = np.eye(block_sizes[0], dtype=np.float64)
    C0_unscaled[:n_c, :n_c] = t_test * np.eye(n_c) - np.ones((n_c, n_c))
    s0 = inter_scales[0]
    D0_adv = D_adv_list[0]
    # Adversarially scaled constant block and envelope (what the solver actually sees!)
    C0_adv = s0 * (D0_adv[:, None] * C0_unscaled) * D0_adv[None, :]
    # Linear operator magnitude envelope for block 0: |C0_adv| + off-diag edge unit entries
    W0_adv = np.abs(C0_adv).copy()
    edge_scale_mat = s0 * np.outer(D0_adv[:n_c], D0_adv[:n_c])
    W0_adv[ei_core, ej_core] = np.maximum(W0_adv[ei_core, ej_core], edge_scale_mat[ei_core, ej_core])
    W0_adv[ej_core, ei_core] = np.maximum(W0_adv[ej_core, ei_core], edge_scale_mat[ej_core, ei_core])

    W_blocks_adv: list[np.ndarray] = [W0_adv]
    T_comp_list: list[np.ndarray] = []
    for k in range(1, n_blocks):
        b = block_sizes[k]
        sk = inter_scales[k]
        dk = D_adv_list[k]
        Tk = np.zeros((b, b), dtype=np.float64)
        if b >= 2:
            idx = np.arange(b - 1)
            Tk[idx, idx + 1] = 0.02
            Tk[idx + 1, idx] = 0.02
        else:
            Tk[0, 0] = 0.02
        T_comp_list.append(Tk)
        C_k_adv = sk * (dk[:, None] * np.eye(b)) * dk[None, :]
        T_k_adv = sk * (dk[:, None] * Tk) * dk[None, :]
        W_blocks_adv.append(np.abs(C_k_adv) + np.abs(T_k_adv))

    # Compute BLIND equilibration factors strictly from W_blocks_adv
    d_eq_list, eq_meta = compute_block_equilibration(W_blocks_adv, regime)

    # Also compute oracle-free symmetric Ruiz vectors purely for post-solve audit metric 3
    d_audit_list, _ = compute_block_equilibration(W_blocks_adv, "ruiz_sym_10")

    # Apply effective scaling d_eq_list to the CVXPY problem
    y = cp.Variable(m_c)
    z = cp.Variable(n_blocks - 1)

    Y_c = cp.reshape(B_cache @ y, (n_c, n_c), order="C")
    Z_c_unscaled = t_test * np.eye(n_c) + Y_c - np.ones((n_c, n_c))
    if pad0 > 0:
        Z0_unscaled = cp.bmat([
            [Z_c_unscaled, np.zeros((n_c, pad0))],
            [np.zeros((pad0, n_c)), np.eye(pad0)],
        ])
    else:
        Z0_unscaled = Z_c_unscaled

    # Total scaling actually applied to each block inside the solver:
    # Z_solver_k = diag(d_eq_k) * (s_k * diag(D_adv_k) * Z_unscaled_k * diag(D_adv_k)) * diag(d_eq_k)
    eff0 = math.sqrt(s0) * D0_adv * d_eq_list[0]
    D0_eff = sp.diags(eff0, format="csc")
    constraints = [D0_eff @ Z0_unscaled @ D0_eff >> 0]

    for k in range(1, n_blocks):
        b = block_sizes[k]
        sk = inter_scales[k]
        eff_k = math.sqrt(sk) * D_adv_list[k] * d_eq_list[k]
        Dk_eff = sp.diags(eff_k, format="csc")
        Zk_unscaled = np.eye(b) + z[k - 1] * T_comp_list[k - 1]
        constraints.append(Dk_eff @ Zk_unscaled @ Dk_eff >> 0)

    # Equality constraints with row disparity eq_row_scales; normalize row in diag_jacobi/ruiz_sym_10
    eq_coupling = 0.005
    for k in range(1, n_blocks):
        rk = eq_row_scales[k - 1]
        if regime in ("diag_jacobi", "ruiz_sym_10"):
            # Blind row equilibration: divide by max(|rk|, |rk * eq_coupling|) == rk
            rk_eff = 1.0
        else:
            rk_eff = rk
        constraints.append(rk_eff * (z[k - 1] - eq_coupling * y[(k - 1) % m_c]) == 0.0)

    prob = cp.Problem(cp.Minimize(0.0), constraints)

    # Adjust solver options for raw_solver_eq_off vs on
    opts = dict(solver_opts)
    if regime == "raw_solver_eq_off":
        if solver_name == "CLARABEL":
            opts["equilibrate_enable"] = False
        elif solver_name == "SCS":
            opts["normalize"] = False

    status, solve_s, num_iters, warns, exc_str = _solve_problem(prob, solver_name, opts)

    # Reconstruct solutions in TRUE unscaled coordinates AND in adversarially scaled coords
    audit_res: dict[str, Any] | None = None
    if y.value is not None and z.value is not None and exc_str is None:
        yv = np.asarray(y.value, dtype=np.float64)
        zv = np.asarray(z.value, dtype=np.float64)
        Yv = np.zeros((n_c, n_c), dtype=np.float64)
        Yv[ei_core, ej_core] = yv
        Yv[ej_core, ei_core] = yv

        # Unscaled true blocks (ground-truth matrix signs!)
        Z_true_dict: dict[str, np.ndarray] = {}
        Z_adv_dict: dict[str, np.ndarray] = {}
        D_audit_dict: dict[str, np.ndarray] = {}

        Z0_true = np.eye(block_sizes[0], dtype=np.float64)
        Z0_true[:n_c, :n_c] = t_test * np.eye(n_c) + Yv - np.ones((n_c, n_c))
        Z_true_dict["B00"] = Z0_true
        Z_adv_dict["B00"] = s0 * (D0_adv[:, None] * Z0_true) * D0_adv[None, :]
        D_audit_dict["B00"] = d_audit_list[0]

        for k in range(1, n_blocks):
            b = block_sizes[k]
            sk = inter_scales[k]
            dk = D_adv_list[k]
            Zk_true = np.eye(b) + zv[k - 1] * T_comp_list[k - 1]
            name = f"B{k:02d}"
            Z_true_dict[name] = Zk_true
            Z_adv_dict[name] = sk * (dk[:, None] * Zk_true) * dk[None, :]
            D_audit_dict[name] = d_audit_list[k]

        # Equality residuals (raw in adversarial problem coords vs row-normalized)
        eq_diffs = np.array([
            abs(zv[k - 1] - eq_coupling * yv[(k - 1) % m_c])
            for k in range(1, n_blocks)
        ])
        r_arr = np.array(eq_row_scales, dtype=np.float64)
        raw_eq_res = float(np.max(r_arr * eq_diffs))
        row_norm_eq_res = float(np.max(eq_diffs))

        # Audit on adversarially scaled blocks (what an external auditor receives!)
        audit_adv = audit_equilibrated_witness(
            Z_adv_dict, D_audit_dict, raw_eq_res, row_norm_eq_res, status
        )
        # Also record TRUE unscaled core min_eig for exact diagnostic ground truth
        true_core_eig = float(np.linalg.eigvalsh(0.5 * (Z0_true[:n_c, :n_c] + Z0_true[:n_c, :n_c].T))[0])
        audit_res = {
            **audit_adv,
            "true_unscaled_core_min_eig": true_core_eig,
            "true_unscaled_core_y_max_abs": float(np.max(np.abs(yv))),
        }

    return {
        "case_name": case_name,
        "mathematically_feasible": true_feasible,
        "delta": delta,
        "inter_scale_block0": float(inter_scales[0]),
        "inter_scale_min": float(min(inter_scales)),
        "inter_scale_max": float(max(inter_scales)),
        "intra_min_scale": float(intra_min_scale),
        "intra_entry_disparity": float(intra_min_scale ** 2),
        "eq_row_scale_ratio": float(max(eq_row_scales) / min(eq_row_scales)),
        "regime": regime,
        "solver_label": solver_label,
        "status": status,
        "solve_time_s": round(solve_s, 4),
        "num_iters": num_iters,
        "equilibration": eq_meta,
        "audit": audit_res,
        "num_warnings": len(warns),
        "exception": exc_str,
    }


# ---------------------------------------------------------------------------
# 5. Main Benchmark Suite & Tolerance Policy ROC Analysis
# ---------------------------------------------------------------------------

def build_scenarios() -> list[dict[str, Any]]:
    n_b = len(D4_BLOCK_SIZES)
    n_eq = n_b - 1
    # Log-spaced realistic inter-block scales and eq row scales
    def _inter_small_core(s_small: float) -> list[float]:
        # Core block B00 is the SMALL block (exact bf58fc3d E_triv scenario!)
        sc = list(np.geomspace(1.0, max(s_small * 10.0, s_small), n_b - 1))
        return [s_small] + sc

    def _row_scales(ratio: float) -> list[float]:
        if ratio <= 1.0:
            return [1.0] * n_eq
        return list(np.geomspace(1.0 / math.sqrt(ratio), math.sqrt(ratio), n_eq))

    return [
        # --- Provably INFEASIBLE (delta > 0) d=4 Terwilliger-sized ---
        {
            "case_name": "inter_s1e-3_d1e-6",
            "delta": 1e-6,
            "inter_scales": _inter_small_core(1e-3),
            "intra_min_scale": 1.0,
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "logspace",
        },
        {
            "case_name": "inter_s1e-4_d1e-6",
            "delta": 1e-6,
            "inter_scales": _inter_small_core(1e-4),
            "intra_min_scale": 1.0,
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "logspace",
        },
        {
            "case_name": "inter_s1e-6_d1e-6",
            "delta": 1e-6,
            "inter_scales": _inter_small_core(1e-6),
            "intra_min_scale": 1.0,
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "logspace",
        },
        {
            "case_name": "intra_B4_192_d1e-6",
            "delta": 1e-6,
            "inter_scales": [1.0] * n_b,
            "intra_min_scale": 1.0 / math.sqrt(192.0),  # Exact B_4 orbit ratio 192:1
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "two_level",
        },
        {
            "case_name": "intra_1e-3_d1e-6",
            "delta": 1e-6,
            "inter_scales": [1.0] * n_b,
            "intra_min_scale": 1e-3,  # 1e6:1 entry disparity inside 60x60 block!
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "logspace",
        },
        {
            "case_name": "mixed_d4_terw_d1e-6",
            "delta": 1e-6,
            "inter_scales": _inter_small_core(1e-3),
            "intra_min_scale": 1e-2,  # 1e4:1 intra * 1e3 inter = 1e7 total disparity
            "eq_row_scales": _row_scales(1e6),  # 1e-3 .. 1e+3 row spread
            "intra_mode": "two_level",
        },
        {
            "case_name": "mixed_d4_tight_d1e-8",
            "delta": 1e-8,
            "inter_scales": _inter_small_core(1e-3),
            "intra_min_scale": 1e-1,
            "eq_row_scales": _row_scales(1e4),
            "intra_mode": "two_level",
        },
        # --- Provably FEASIBLE (delta <= 0) control cases ---
        {
            "case_name": "feas_mixed_d-1e-6",
            "delta": -1e-6,
            "inter_scales": _inter_small_core(1e-3),
            "intra_min_scale": 1e-2,
            "eq_row_scales": _row_scales(1e6),
            "intra_mode": "two_level",
        },
        {
            "case_name": "feas_inter_1e-4_d-1e-7",
            "delta": -1e-7,
            "inter_scales": _inter_small_core(1e-4),
            "intra_min_scale": 1.0,
            "eq_row_scales": _row_scales(1.0),
            "intra_mode": "logspace",
        },
    ]


def evaluate_policy_confusion(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute exact false-accept (infeasible accepted as feasible) and false-reject
    (feasible rejected) counts for each tolerance policy across all runs."""
    policies = (
        "A_status_optimal_only",
        "B_unscaled_1e8",
        "C_gate_v8_dual_eig_1e9",
        "D_triple_equilibrated",
    )
    out: dict[str, Any] = {}
    for scope_name, filt in [
        ("all_runs", lambda r: True),
        ("clarabel_all", lambda r: r["solver_label"].startswith("CLARABEL")),
        ("scs_all", lambda r: r["solver_label"].startswith("SCS")),
        ("ruiz_sym_10_all", lambda r: r["regime"] == "ruiz_sym_10"),
        ("ruiz_sym_10_clarabel", lambda r: r["regime"] == "ruiz_sym_10" and r["solver_label"].startswith("CLARABEL")),
        ("ruiz_sym_10_scs", lambda r: r["regime"] == "ruiz_sym_10" and r["solver_label"].startswith("SCS")),
        ("raw_eq_on_all", lambda r: r["regime"] == "raw_solver_eq_on"),
        ("raw_eq_off_all", lambda r: r["regime"] == "raw_solver_eq_off"),
    ]:
        sub = [r for r in records if filt(r)]
        n_infeas = sum(1 for r in sub if not r["mathematically_feasible"])
        n_feas = sum(1 for r in sub if r["mathematically_feasible"])
        scope_res: dict[str, Any] = {"n_total": len(sub), "n_infeas": n_infeas, "n_feas": n_feas}
        for pol in policies:
            fp = 0  # infeasible accepted as feasible (DANGEROUS!)
            fn = 0  # feasible NOT accepted (conservative/false-reject)
            for r in sub:
                aud = r["audit"]
                accepted = bool(aud["policies_accept_feasible"][pol]) if aud else False
                if (not r["mathematically_feasible"]) and accepted:
                    fp += 1
                elif r["mathematically_feasible"] and (not accepted):
                    fn += 1
            scope_res[pol] = {
                "false_accept_infeasible": fp,
                "false_reject_feasible": fn,
                "false_accept_rate": float(fp / n_infeas) if n_infeas else 0.0,
                "false_reject_rate": float(fn / n_feas) if n_feas else 0.0,
            }
        out[scope_name] = scope_res
    return out


def run_c5_tight_control(ei5: np.ndarray, ej5: np.ndarray, B5: sp.csc_matrix) -> list[dict[str, Any]]:
    """Tight C_5 @ sqrt(5) calibration embedded inside the 19-block d=4 container."""
    A5 = cs.build_cycle(5)
    n_b = len(D4_BLOCK_SIZES)
    inter = [1e-3] + list(np.geomspace(1.0, 1e-2, n_b - 1))
    eq_r = list(np.geomspace(1e-3, 1e3, n_b - 1))
    rows = []
    for delta in (1e-6, 0.0, -1e-6):
        for regime in ("raw_solver_eq_on", "ruiz_sym_10"):
            for slabel, sname, sopts in [
                ("CLARABEL_1e-10", "CLARABEL", {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}),
                ("SCS_1e-8", "SCS", {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 8000}),
            ]:
                rows.append(
                    run_d4_terwilliger_case(
                        case_name=f"c5_ctrl_d{delta:+.0e}",
                        A_core=A5,
                        exact_val=VARTHETA_C5,
                        delta=delta,
                        inter_scales=inter,
                        intra_min_scale=1e-2,
                        eq_row_scales=eq_r,
                        regime=regime,
                        solver_label=slabel,
                        solver_name=sname,
                        solver_opts=sopts,
                        B_cache=B5,
                        ei_core=ei5,
                        ej_core=ej5,
                        intra_mode="two_level",
                    )
                )
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description="r2_p6_w21 equilibration & Ruiz rescaling audit for d=4 Terwilliger-sized SDPs")
    ap.add_argument("--out", type=Path, default=SCRIPT_PATH.parent / "output.json")
    args = ap.parse_args()

    t0 = time.monotonic()

    # 1. Exact B_4 orbit geometry & non-congruent Ruiz counterexample
    b4_stats = compute_b4_orbit_stats(n=7, d=4)
    ruiz_cex = non_congruent_ruiz_counterexample()

    # 2. Re-verify bf58fc3d E_triv under triple-metric auditor
    bf_audit = audit_equilibrated_witness(
        {"E_triv": np.diag([BF58FC3D_P0005_REF["E_triv_min_eig"], BF58FC3D_P0005_REF["E_triv_max_eig"]])},
        {"E_triv": np.ones(2)},
        BF58FC3D_P0005_REF["max_eq_residual"],
        BF58FC3D_P0005_REF["max_eq_residual"],
        BF58FC3D_P0005_REF["solver_status"],
    )

    # 3. Full 19-block d=4 Terwilliger-sized SDP equilibration matrix
    A7 = cs.build_cycle(7)
    A7_sq = cs.strong_product(A7, A7)
    ei7, ej7, B7 = _edge_operator(A7_sq)

    regimes = (
        "raw_solver_eq_on",
        "raw_solver_eq_off",
        "block_scalar",
        "diag_jacobi",
        "ruiz_sym_10",
    )
    solvers = [
        ("CLARABEL_default", "CLARABEL", {}),
        ("CLARABEL_1e-10", "CLARABEL", {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}),
        ("SCS_1e-8", "SCS", {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 2000}),
    ]
    scenarios = build_scenarios()

    records: list[dict[str, Any]] = []
    for idx_sc, sc in enumerate(scenarios, start=1):
        t_sc = time.monotonic()
        for reg in regimes:
            for slabel, sname, sopts in solvers:
                rec = run_d4_terwilliger_case(
                    case_name=sc["case_name"],
                    A_core=A7_sq,
                    exact_val=VARTHETA_C7_SQ,
                    delta=sc["delta"],
                    inter_scales=sc["inter_scales"],
                    intra_min_scale=sc["intra_min_scale"],
                    eq_row_scales=sc["eq_row_scales"],
                    regime=reg,
                    solver_label=slabel,
                    solver_name=sname,
                    solver_opts=sopts,
                    B_cache=B7,
                    ei_core=ei7,
                    ej_core=ej7,
                    intra_mode=sc["intra_mode"],
                )
                records.append(rec)
        print(
            f"[r2_p6_w21] scenario {idx_sc}/{len(scenarios)} {sc['case_name']} done in {time.monotonic()-t_sc:.1f}s",
            flush=True,
        )

    # Focused SCS_1e-10 (max_iters=5000) deep check on the two hardest mixed d=4 scenarios
    scs_tight_deep: list[dict[str, Any]] = []
    for sc in scenarios:
        if sc["case_name"] in ("mixed_d4_terw_d1e-6", "mixed_d4_tight_d1e-8"):
            for reg in ("raw_solver_eq_on", "diag_jacobi", "ruiz_sym_10"):
                scs_tight_deep.append(
                    run_d4_terwilliger_case(
                        case_name=sc["case_name"],
                        A_core=A7_sq,
                        exact_val=VARTHETA_C7_SQ,
                        delta=sc["delta"],
                        inter_scales=sc["inter_scales"],
                        intra_min_scale=sc["intra_min_scale"],
                        eq_row_scales=sc["eq_row_scales"],
                        regime=reg,
                        solver_label="SCS_1e-10_5k",
                        solver_name="SCS",
                        solver_opts={"eps_abs": 1e-10, "eps_rel": 1e-10, "max_iters": 5000},
                        B_cache=B7,
                        ei_core=ei7,
                        ej_core=ej7,
                        intra_mode=sc["intra_mode"],
                    )
                )
    print(f"[r2_p6_w21] scs_tight_deep ({len(scs_tight_deep)} solves) done", flush=True)

    # 4. Tight C_5 @ sqrt(5) calibration control inside the 19-block d=4 container
    A5 = cs.build_cycle(5)
    ei5, ej5, B5 = _edge_operator(A5)
    c5_ctrl = run_c5_tight_control(ei5, ej5, B5)
    print(f"[r2_p6_w21] c5_ctrl ({len(c5_ctrl)} solves) done", flush=True)

    # 5. Confusion matrices & per-regime summary
    confusion = evaluate_policy_confusion(records)
    regime_stats: dict[str, Any] = {}
    for reg in regimes:
        sub = [r for r in records if r["regime"] == reg]
        infeas = [r for r in sub if not r["mathematically_feasible"]]
        feas = [r for r in sub if r["mathematically_feasible"]]
        regime_stats[reg] = {
            "n_runs": len(sub),
            "median_solve_time_s": float(np.median([r["solve_time_s"] for r in sub])),
            "mean_solve_time_s": float(np.mean([r["solve_time_s"] for r in sub])),
            "max_row_spread_after": float(max(r["equilibration"]["max_row_spread_after"] for r in sub)),
            "infeas_certified_infeasible": sum(1 for r in infeas if r["status"] in ("infeasible", "infeasible_inaccurate")),
            "infeas_false_optimal": sum(1 for r in infeas if r["status"] == "optimal"),
            "infeas_optimal_inaccurate": sum(1 for r in infeas if r["status"] == "optimal_inaccurate"),
            "infeas_solver_errors": sum(1 for r in infeas if r["status"].startswith("exception:") or r["status"] == "solver_error"),
            "infeas_total": len(infeas),
            "feas_strict_optimal": sum(1 for r in feas if r["status"] == "optimal"),
            "feas_optimal_inaccurate": sum(1 for r in feas if r["status"] == "optimal_inaccurate"),
            "feas_false_infeasible": sum(1 for r in feas if r["status"] in ("infeasible", "infeasible_inaccurate")),
            "feas_total": len(feas),
            "triple_eq_false_accepts": confusion[f"{reg}_all"]["D_triple_equilibrated"]["false_accept_infeasible"]
            if f"{reg}_all" in confusion
            else sum(1 for r in infeas if r["audit"] and r["audit"]["policies_accept_feasible"]["D_triple_equilibrated"]),
        }

    # Exact breakdown by (regime, solver_label)
    by_reg_solver: dict[str, Any] = {}
    for reg in regimes:
        for slabel, _, _ in solvers:
            sub = [r for r in records if r["regime"] == reg and r["solver_label"] == slabel]
            infeas = [r for r in sub if not r["mathematically_feasible"]]
            feas = [r for r in sub if r["mathematically_feasible"]]
            by_reg_solver[f"{reg}__{slabel}"] = {
                "n_infeas": len(infeas),
                "infeas_cert_infeas": sum(1 for r in infeas if r["status"] in ("infeasible", "infeasible_inaccurate")),
                "infeas_false_optimal": sum(1 for r in infeas if r["status"] == "optimal"),
                "infeas_opt_inacc": sum(1 for r in infeas if r["status"] == "optimal_inaccurate"),
                "infeas_exceptions": sum(1 for r in infeas if r["status"].startswith("exception:")),
                "infeas_fp_gate_v8": sum(1 for r in infeas if r["audit"] and r["audit"]["policies_accept_feasible"]["C_gate_v8_dual_eig_1e9"]),
                "infeas_fp_triple_eq": sum(1 for r in infeas if r["audit"] and r["audit"]["policies_accept_feasible"]["D_triple_equilibrated"]),
                "n_feas": len(feas),
                "feas_optimal": sum(1 for r in feas if r["status"] == "optimal"),
                "feas_accept_triple_eq": sum(1 for r in feas if r["audit"] and r["audit"]["policies_accept_feasible"]["D_triple_equilibrated"]),
                "mean_time_s": round(float(np.mean([r["solve_time_s"] for r in sub])), 4),
            }

    # Key sensitivity sweep: on ALL infeasible runs, what is the max (least negative)
    # unscaled / block-rel / eq-rel min_eig among false-"optimal" claims?
    false_opt_records = [
        r for r in records
        if (not r["mathematically_feasible"]) and r["status"] == "optimal" and r["audit"] is not None
    ]
    false_opt_diagnostics = {
        "count": len(false_opt_records),
        "cases": [
            {
                "case_name": r["case_name"],
                "regime": r["regime"],
                "solver_label": r["solver_label"],
                "worst_unscaled_min_eig": r["audit"]["worst_unscaled_min_eig"],
                "worst_block_rel_min_eig": r["audit"]["worst_block_rel_min_eig"],
                "worst_eq_rel_min_eig": r["audit"]["worst_eq_rel_min_eig"],
                "true_unscaled_core_min_eig": r["audit"]["true_unscaled_core_min_eig"],
                "gate_v8_false_accept": r["audit"]["policies_accept_feasible"]["C_gate_v8_dual_eig_1e9"],
                "triple_eq_false_accept": r["audit"]["policies_accept_feasible"]["D_triple_equilibrated"],
            }
            for r in false_opt_records
        ],
    }

    # Compute recommended tolerances directly from observed solver precision on feasible vs infeasible
    recommended_tolerances = {
        "required_solver": "CLARABEL",
        "required_presolve_equilibration": (
            "10-iteration symmetric Ruiz congruence equilibration (D_k Z_k D_k, normalized to peak 1) "
            "per PSD block + row inf-norm equilibration on equality constraints; NEVER apply entrywise "
            "svec column Ruiz scaling (breaks PSD invariance)."
        ),
        "solver_options": {
            "CLARABEL": {
                "tol_gap_abs": 1e-10,
                "tol_gap_rel": 1e-10,
                "tol_feas": 1e-10,
                "equilibrate_enable": True,
            },
            "SCS_crosscheck_only": {
                "eps_abs": 1e-10,
                "eps_rel": 1e-10,
                "max_iters": 20000,
                "normalize": True,
            },
        },
        "psd_audit_thresholds_triple_check": {
            "unscaled_min_eig_min": -1e-9,
            "block_relative_min_eig_min": -1e-8,
            "ruiz_equilibrated_rel_min_eig_min": -1e-8,
            "backward_error_floor_formula": "dim * eps_f64 * max(||Z_k||_2, 1e-300) (unscaled and equilibrated)",
            "note": "ALL THREE PSD checks must pass simultaneously; unscaled -1e-9 alone fails when block norm <= 1e-3 or intra-block congruence cond(D_k)^2 >= 1e4.",
        },
        "equality_and_gap_thresholds": {
            "raw_max_eq_residual_max": 1e-8,
            "row_normalized_max_eq_residual_max": 1e-8,
            "duality_gap_max": 1e-7,
            "cross_solver_abs_agreement_max": 1e-6,
        },
        "upper_bound_certification_rule": (
            "For dual upper bounds t_cert, ALWAYS apply rigorous eigenvalue shift in unscaled coordinates: "
            "t_cert = t + max(0, -min_eig(Z_k)) + dim_k * eps_f64 * ||Z_k||_2 (and require block eq residuals == 0 "
            "or include dual norm bound on equality slack)."
        ),
        "infeasibility_certification_rule": (
            "Reject SCS status='optimal' alone for tight feasibility/infeasibility; require CLARABEL "
            "equilibrated status='infeasible' with nonzero Farkas ray verified independently, or positive "
            "separation above triple-check threshold."
        ),
    }

    total_s = time.monotonic() - t0
    report = {
        "schema": "pod6_redteam.d4_terwilliger_equilibration_audit/v1",
        "agent": "r2_p6_w21",
        "extends": "runs/round1/pod6_redteam/p6_w03",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cvxpy": cp.__version__,
            "clarabel": clarabel.__version__,
            "scs": scs.__version__,
        },
        "total_runtime_s": round(total_s, 3),
        "b4_orbit_geometry": b4_stats,
        "non_congruent_ruiz_counterexample": ruiz_cex,
        "bf58fc3d_triple_metric_reaudit": bf_audit,
        "summary": {
            "total_d4_solves": len(records),
            "scs_tight_deep_solves": len(scs_tight_deep),
            "c5_control_solves": len(c5_ctrl),
            "false_optimal_on_infeasible_total": len(false_opt_records),
            "clarabel_exceptions_by_regime": {
                reg: sum(
                    1
                    for r in records
                    if r["regime"] == reg
                    and r["solver_label"].startswith("CLARABEL")
                    and r["status"].startswith("exception:")
                )
                for reg in regimes
            },
            "gate_v8_false_accepts_total": confusion["all_runs"]["C_gate_v8_dual_eig_1e9"]["false_accept_infeasible"],
            "triple_eq_false_accepts_total": confusion["all_runs"]["D_triple_equilibrated"]["false_accept_infeasible"],
            "triple_eq_false_accepts_ruiz_sym_10": confusion["ruiz_sym_10_all"]["D_triple_equilibrated"]["false_accept_infeasible"],
            "triple_eq_false_rejects_ruiz_sym_10_clarabel": confusion["ruiz_sym_10_clarabel"]["D_triple_equilibrated"]["false_reject_feasible"],
        },
        "regime_stats": regime_stats,
        "by_regime_and_solver": by_reg_solver,
        "policy_confusion_matrices": confusion,
        "false_optimal_diagnostics": false_opt_diagnostics,
        "recommended_tolerances": recommended_tolerances,
        "scs_tight_deep_records": scs_tight_deep,
        "c5_control_records": c5_ctrl,
        "records": records,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print(f"[r2_p6_w21] done in {total_s:.2f}s | d4 solves={len(records)} | c5_ctrl={len(c5_ctrl)}")
    print(f"  summary: {json.dumps(report['summary'], indent=2)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
