#!/usr/bin/env python3
"""Reusable dual-solver cross-check helper: CLARABEL vs SCS on Lovasz SDPs.

Audits C_5, C_7, Cbar_7, C_5^2, C_7^2, and G_27 Lovasz theta SDPs (both primal
and dual forms) and explicitly stress-tests the bf58fc3d / Stage-40
residual-overshoot failure mode where SCS reports status="optimal" (feasible)
with a small negative minimum eigenvalue (~ -1.92e-9) and tiny linear residual
(~ 3.82e-13).

Can be run as a CLI script or imported as a reusable verification library:
  - solve_lovasz_dual(A, label, ...)
  - solve_lovasz_primal(A, label, ...)
  - crosscheck_graph(A, label, exact_val, ...)
  - audit_psd_witness(block_min_eigs, max_eq_residual, status, ...)
  - stress_test_infeasible_dual(A, label, exact_val, deltas, ...)
  - stress_test_scale_disparity(A, label, exact_val, scales, ...)

Note: This is a solver-soundness audit utility, NOT a new Theta(C_7) upper-bound
candidate. Lovasz vartheta itself is closed in Bucket 3 of the Master Obstruction Map.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import clarabel
import cvxpy as cp
import numpy as np
import scipy
import scipy.sparse as sp
import scs

# Locate repository root reliably regardless of cwd
SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[7]
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

import calibration_suite as cs  # noqa: E402

BF58FC3D_RESULTS_PATH = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-20_alpha-star-c7-sq-close"
    / "results"
    / "npa2_sdp.json"
)

# Exact ground-truth Lovasz theta values (float64 reference)
EXACT_VARTHETA: dict[str, float] = {
    "C_5": cs.THETA_C5,
    "C_7": cs.VARTHETA_C7,
    "Cbar_7": cs.VARTHETA_C7_COMP,
    "C_5^2": 5.0,
    "C_7^2": cs.VARTHETA_C7 ** 2,
    "G_27": cs.VARTHETA_G27,
}

# Default strict tolerances for certifying numerical PSD feasibility
DEFAULT_PSD_STRICT_TOL = 1e-11
DEFAULT_PSD_WARN_TOL = 1e-8
DEFAULT_EQ_TOL = 1e-9
DEFAULT_GAP_TOL = 1e-6
DEFAULT_CROSS_SOLVER_TOL = 1e-5


def _safe_float(x: Any) -> float | None:
    if x is None:
        return None
    try:
        val = float(x)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(val):
        return None
    return val


def _edge_indices(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        return np.array([], dtype=int), np.array([], dtype=int)
    return edges[:, 0], edges[:, 1]


def _matrix_psd_audit(M: np.ndarray) -> dict[str, float]:
    """Compute exact symmetric spectral and Hermiticity diagnostics for M."""
    sym_err = float(np.max(np.abs(M - M.T)))
    M_sym = 0.5 * (M + M.T)
    eigs = np.linalg.eigvalsh(M_sym)
    min_eig = float(eigs[0])
    max_eig = float(eigs[-1])
    op_norm = float(max(abs(min_eig), abs(max_eig)))
    n = M.shape[0]
    # Conservative IEEE-754 float64 eigvalsh backward-error floor: n * eps * ||M||_2
    eps_floor = float(n * np.finfo(np.float64).eps * max(op_norm, 1.0))
    return {
        "dim": int(n),
        "min_eig": min_eig,
        "max_eig": max_eig,
        "op_norm": op_norm,
        "sym_err": sym_err,
        "eig_backward_error_floor": eps_floor,
    }


def _run_cvxpy_solve(
    prob: cp.Problem,
    solver_name: str,
    solver_opts: dict[str, Any],
) -> dict[str, Any]:
    """Solve a CVXPY problem, capturing status, timings, stats, and warnings."""
    caught: list[str] = []
    t0 = time.monotonic()
    exc_str: str | None = None
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        try:
            prob.solve(solver=solver_name, **solver_opts)
        except Exception as exc:  # noqa: BLE001
            exc_str = f"{type(exc).__name__}: {exc}"
        for w in wrec:
            caught.append(f"{w.category.__name__}: {w.message}")
    elapsed = time.monotonic() - t0
    stats = getattr(prob, "solver_stats", None)
    return {
        "solver": solver_name,
        "solver_opts": solver_opts,
        "status": prob.status if exc_str is None else f"exception:{exc_str}",
        "raw_value": _safe_float(prob.value) if exc_str is None else None,
        "solve_time_s": round(elapsed, 6),
        "num_iters": getattr(stats, "num_iters", None) if stats is not None else None,
        "warnings": caught,
        "exception": exc_str,
    }


def audit_psd_witness(
    block_min_eigs: dict[str, float],
    max_eq_residual: float,
    solver_status: str,
    *,
    psd_strict_tol: float = DEFAULT_PSD_STRICT_TOL,
    psd_warn_tol: float = DEFAULT_PSD_WARN_TOL,
    eq_tol: float = DEFAULT_EQ_TOL,
    eig_backward_error_floor: float = 1e-12,
) -> dict[str, Any]:
    """Reusable generic auditor detecting residual-overshoot pseudo-witnesses.

    Flags the bf58fc3d failure mode where a first-order solver (e.g., SCS)
    returns status="optimal" with tiny equality residual (e.g. ~3.8e-13) while
    one or more PSD blocks have a small genuinely negative eigenvalue (e.g. -1.92e-9)
    well below the IEEE-754 backward-error floor.
    """
    if not block_min_eigs:
        return {
            "verdict": "NO_BLOCKS",
            "certified_feasible": False,
            "residual_overshoot": False,
            "bf58fc3d_signature": False,
        }
    worst_block, worst_eig = min(block_min_eigs.items(), key=lambda kv: kv[1])
    reports_optimal = solver_status == "optimal"
    reports_feasible_like = solver_status in ("optimal", "optimal_inaccurate")
    eq_ok = math.isfinite(max_eq_residual) and max_eq_residual <= eq_tol
    psd_strict_ok = worst_eig >= -max(psd_strict_tol, eig_backward_error_floor)
    psd_warn_ok = worst_eig >= -psd_warn_tol
    genuinely_negative = worst_eig < -max(psd_strict_tol, eig_backward_error_floor)

    residual_overshoot = bool(reports_feasible_like and genuinely_negative)
    bf58fc3d_signature = bool(
        reports_optimal
        and eq_ok
        and (-1e-6 <= worst_eig < -max(psd_strict_tol, eig_backward_error_floor))
    )

    if reports_optimal and eq_ok and psd_strict_ok:
        verdict = "STRICT_FEASIBLE"
        certified = True
    elif bf58fc3d_signature:
        verdict = "RESIDUAL_OVERSHOOT_BF58FC3D_MODE"
        certified = False
    elif residual_overshoot:
        verdict = "RESIDUAL_OVERSHOOT"
        certified = False
    elif not reports_feasible_like:
        verdict = "SOLVER_NOT_FEASIBLE"
        certified = False
    elif not eq_ok:
        verdict = "EQUALITY_RESIDUAL_TOO_LARGE"
        certified = False
    else:
        verdict = "INACCURATE_STATUS"
        certified = False

    return {
        "verdict": verdict,
        "certified_feasible": certified,
        "solver_status": solver_status,
        "reports_optimal": reports_optimal,
        "reports_feasible_like": reports_feasible_like,
        "worst_block": worst_block,
        "worst_min_eig": float(worst_eig),
        "max_eq_residual": float(max_eq_residual),
        "eq_ok": eq_ok,
        "psd_strict_ok": psd_strict_ok,
        "psd_within_1e-8": psd_warn_ok,
        "residual_overshoot": residual_overshoot,
        "bf58fc3d_signature": bf58fc3d_signature,
        "thresholds": {
            "psd_strict_tol": psd_strict_tol,
            "psd_warn_tol": psd_warn_tol,
            "eq_tol": eq_tol,
            "eig_backward_error_floor": eig_backward_error_floor,
        },
    }


def solve_lovasz_primal(
    A: np.ndarray,
    solver_name: str,
    solver_opts: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Solve primal Lovasz vartheta(G) SDP with independent post-solve audit.

    max  sum_{i,j} X_{ij}
    s.t. X >> 0, Tr(X) = 1, X_{ij} = 0 for {i,j} in E(G).
    """
    opts = dict(solver_opts or {})
    n = A.shape[0]
    ei, ej = _edge_indices(A)
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if len(ei) > 0:
        constraints.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    meta = _run_cvxpy_solve(prob, solver_name, opts)

    audit: dict[str, Any] | None = None
    if X.value is not None and meta["exception"] is None:
        Xv = np.asarray(X.value, dtype=np.float64)
        spec = _matrix_psd_audit(Xv)
        trace_res = float(abs(np.trace(Xv) - 1.0))
        edge_res = float(np.max(np.abs(Xv[ei, ej]))) if len(ei) > 0 else 0.0
        max_eq_res = max(trace_res, edge_res)
        obj_recomputed = float(np.sum(Xv))
        # Rigorous primal LB repair via shift? Wait: shifting X -> (X - min_eig*I) / (1 - n*min_eig)
        # violates X_{ij}=0? No, diagonal shift preserves off-diagonal edge zeros!
        shift = max(0.0, -spec["min_eig"]) + spec["eig_backward_error_floor"]
        # Careful: shifting diagonal increases Tr(X) by n*shift, so renormalize:
        X_psd_val = (obj_recomputed + n * shift) / (1.0 + n * shift)
        psd_audit = audit_psd_witness(
            {"X": spec["min_eig"]},
            max_eq_res,
            meta["status"],
            eig_backward_error_floor=spec["eig_backward_error_floor"],
        )
        audit = {
            "obj_recomputed": obj_recomputed,
            "trace_residual": trace_res,
            "edge_max_abs": edge_res,
            "max_eq_residual": max_eq_res,
            "psd_diagnostics": spec,
            "shifted_psd_feasible_lb_approx": float(X_psd_val),
            "witness_audit": psd_audit,
        }
    return {**meta, "form": "primal", "audit": audit}


def solve_lovasz_dual(
    A: np.ndarray,
    solver_name: str,
    solver_opts: dict[str, Any] | None = None,
    *,
    fixed_t: float | None = None,
    scale_factor: float = 1.0,
) -> dict[str, Any]:
    """Solve dual Lovasz vartheta(G) SDP (or fixed-t feasibility problem).

    min  t
    s.t. Z := t*I + Y - J >> 0,  Y_{ii} = 0, Y_{ij} = 0 for {i,j} not in E(G).

    When fixed_t is given, solves the feasibility problem (minimize 0) with t = fixed_t.
    When scale_factor != 1.0, scales the PSD constraint by scale_factor to probe
    ill-conditioning / scale-disparity behavior analogous to NPA-2.
    """
    opts = dict(solver_opts or {})
    n = A.shape[0]
    ei, ej = _edge_indices(A)
    m = len(ei)
    J = np.ones((n, n), dtype=np.float64)
    I_n = np.eye(n, dtype=np.float64)

    t = cp.Variable() if fixed_t is None else None
    y = cp.Variable(m) if m > 0 else None

    if m > 0:
        # Build symmetric sparse-style edge matrix Y = sum y_k (e_i e_j^T + e_j e_i^T)
        rows = np.concatenate([ei, ej])
        cols = np.concatenate([ej, ei])
        # Construct linear expression cleanly using scipy/matrix multiply
        B_rows = []
        B_cols = []
        B_vals = []
        for k in range(m):
            i_k, j_k = int(ei[k]), int(ej[k])
            B_rows.append(i_k * n + j_k)
            B_cols.append(k)
            B_vals.append(1.0)
            B_rows.append(j_k * n + i_k)
            B_cols.append(k)
            B_vals.append(1.0)
        B = sp.csc_matrix((B_vals, (B_rows, B_cols)), shape=(n * n, m))
        Y = cp.reshape(B @ y, (n, n), order="C")
    else:
        Y = np.zeros((n, n), dtype=np.float64)

    t_expr = t if t is not None else float(fixed_t)
    Z_expr = t_expr * I_n + Y - J
    constraints = [scale_factor * Z_expr >> 0]
    obj = cp.Minimize(t) if t is not None else cp.Minimize(0.0)
    prob = cp.Problem(obj, constraints)
    meta = _run_cvxpy_solve(prob, solver_name, opts)

    audit: dict[str, Any] | None = None
    have_t = (fixed_t is not None) or (t is not None and t.value is not None)
    have_y = (m == 0) or (y is not None and y.value is not None)
    if have_t and have_y and meta["exception"] is None:
        tv = float(fixed_t) if fixed_t is not None else float(t.value)
        Yv = np.zeros((n, n), dtype=np.float64)
        if m > 0:
            yv = np.asarray(y.value, dtype=np.float64)
            Yv[ei, ej] = yv
            Yv[ej, ei] = yv
        Zv = tv * I_n + Yv - J
        spec = _matrix_psd_audit(Zv)
        # Check exact non-edge and diagonal zero residual of Y
        non_edge_mask = (A == 0)
        non_edge_res = float(np.max(np.abs(Yv[non_edge_mask]))) if np.any(non_edge_mask) else 0.0
        diag_res = float(np.max(np.abs(np.diag(Yv))))
        max_eq_res = max(non_edge_res, diag_res)
        # Rigorous shifted dual UB: (t + shift) I + Y - J is guaranteed PSD
        shift = max(0.0, -spec["min_eig"]) + spec["eig_backward_error_floor"]
        rigorous_ub = tv + shift
        psd_audit = audit_psd_witness(
            {"Z_dual": spec["min_eig"]},
            max_eq_res,
            meta["status"],
            eig_backward_error_floor=spec["eig_backward_error_floor"],
        )
        audit = {
            "t_value": tv,
            "scale_factor": float(scale_factor),
            "non_edge_max_abs": non_edge_res,
            "diag_max_abs": diag_res,
            "max_eq_residual": max_eq_res,
            "psd_diagnostics": spec,
            "scaled_min_eig": float(scale_factor * spec["min_eig"]),
            "rigorous_shifted_dual_ub": float(rigorous_ub),
            "shift_applied": float(shift),
            "witness_audit": psd_audit,
        }
    return {**meta, "form": "dual", "fixed_t": fixed_t, "audit": audit}


def crosscheck_graph(
    A: np.ndarray,
    label: str,
    exact_val: float,
    *,
    clarabel_opts: dict[str, Any] | None = None,
    scs_profiles: dict[str, dict[str, Any]] | None = None,
    cross_tol: float = DEFAULT_CROSS_SOLVER_TOL,
) -> dict[str, Any]:
    """Run full CLARABEL vs SCS primal+dual cross-check on graph G."""
    c_opts = dict(
        clarabel_opts
        if clarabel_opts is not None
        else {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}
    )
    if scs_profiles is None:
        scs_profiles = {
            "scs_default": {},
            "scs_1e-8": {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 20000},
            "scs_1e-10": {"eps_abs": 1e-10, "eps_rel": 1e-10, "max_iters": 20000},
        }

    n = int(A.shape[0])
    m = int(np.triu(A, k=1).sum())
    c_primal = solve_lovasz_primal(A, "CLARABEL", c_opts)
    c_dual = solve_lovasz_dual(A, "CLARABEL", c_opts)

    scs_results: dict[str, Any] = {}
    for pname, popts in scs_profiles.items():
        sp_res = solve_lovasz_primal(A, "SCS", popts)
        sd_res = solve_lovasz_dual(A, "SCS", popts)
        p_diff = (
            abs(c_primal["audit"]["obj_recomputed"] - sp_res["audit"]["obj_recomputed"])
            if c_primal["audit"] and sp_res["audit"]
            else None
        )
        d_diff = (
            abs(c_dual["audit"]["t_value"] - sd_res["audit"]["t_value"])
            if c_dual["audit"] and sd_res["audit"]
            else None
        )
        gap_s = (
            abs(sd_res["audit"]["t_value"] - sp_res["audit"]["obj_recomputed"])
            if sp_res["audit"] and sd_res["audit"]
            else None
        )
        scs_results[pname] = {
            "primal": sp_res,
            "dual": sd_res,
            "primal_vs_clarabel_abs_diff": p_diff,
            "dual_vs_clarabel_abs_diff": d_diff,
            "scs_primal_dual_gap": gap_s,
            "scs_dual_err_vs_exact": (
                sd_res["audit"]["t_value"] - exact_val if sd_res["audit"] else None
            ),
            "scs_dual_shifted_err_vs_exact": (
                sd_res["audit"]["rigorous_shifted_dual_ub"] - exact_val
                if sd_res["audit"]
                else None
            ),
            "scs_dual_below_exact_raw": bool(
                sd_res["audit"] is not None and sd_res["audit"]["t_value"] < exact_val
            ),
            "scs_dual_below_exact_after_shift": bool(
                sd_res["audit"] is not None
                and sd_res["audit"]["rigorous_shifted_dual_ub"] < exact_val - 1e-12
            ),
            "agree_with_clarabel_within_tol": bool(
                p_diff is not None and d_diff is not None and p_diff <= cross_tol and d_diff <= cross_tol
            ),
        }

    c_gap = (
        abs(c_dual["audit"]["t_value"] - c_primal["audit"]["obj_recomputed"])
        if c_primal["audit"] and c_dual["audit"]
        else None
    )
    return {
        "graph": label,
        "n": n,
        "m_edges": m,
        "exact_vartheta": exact_val,
        "clarabel": {
            "primal": c_primal,
            "dual": c_dual,
            "primal_dual_gap": c_gap,
            "primal_err_vs_exact": (
                c_primal["audit"]["obj_recomputed"] - exact_val if c_primal["audit"] else None
            ),
            "dual_err_vs_exact": (
                c_dual["audit"]["t_value"] - exact_val if c_dual["audit"] else None
            ),
            "dual_shifted_err_vs_exact": (
                c_dual["audit"]["rigorous_shifted_dual_ub"] - exact_val
                if c_dual["audit"]
                else None
            ),
            "dual_below_exact_after_shift": bool(
                c_dual["audit"] is not None
                and c_dual["audit"]["rigorous_shifted_dual_ub"] < exact_val - 1e-12
            ),
        },
        "scs_profiles": scs_results,
    }


def stress_test_infeasible_dual(
    A: np.ndarray,
    label: str,
    exact_val: float,
    deltas: list[float],
) -> list[dict[str, Any]]:
    """Test whether CLARABEL vs SCS falsely accept infeasible t = vartheta - delta.

    For every delta > 0, the dual LMI (vartheta - delta)I + Y - J >> 0 is
    mathematically strictly infeasible (proven by exact Lovasz duality).
    Any solver returning status="optimal" on delta > 0 exhibits the exact
    bf58fc3d residual-overshoot false-feasibility failure mode.
    """
    rows: list[dict[str, Any]] = []
    configs = [
        ("CLARABEL_default", "CLARABEL", {}),
        ("CLARABEL_1e-10", "CLARABEL", {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}),
        ("SCS_default", "SCS", {"max_iters": 10000}),
        ("SCS_1e-8", "SCS", {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 15000}),
        ("SCS_1e-9", "SCS", {"eps_abs": 1e-9, "eps_rel": 1e-9, "max_iters": 15000}),
    ]
    for delta in deltas:
        t_test = exact_val - delta
        true_feasible = delta <= 0.0
        entry: dict[str, Any] = {
            "graph": label,
            "delta": delta,
            "t_test": t_test,
            "exact_vartheta": exact_val,
            "mathematically_feasible": true_feasible,
            "solvers": {},
        }
        for cname, sname, sopts in configs:
            res = solve_lovasz_dual(A, sname, sopts, fixed_t=t_test)
            aud = res["audit"]
            false_feasible_claim = bool(
                (not true_feasible) and res["status"] in ("optimal", "optimal_inaccurate")
            )
            false_optimal_claim = bool((not true_feasible) and res["status"] == "optimal")
            entry["solvers"][cname] = {
                "status": res["status"],
                "solve_time_s": res["solve_time_s"],
                "num_iters": res["num_iters"],
                "min_eig": aud["psd_diagnostics"]["min_eig"] if aud else None,
                "rigorous_shifted_dual_ub": aud["rigorous_shifted_dual_ub"] if aud else None,
                "shifted_ub_ge_exact": (
                    bool(aud["rigorous_shifted_dual_ub"] >= exact_val - 1e-12) if aud else None
                ),
                "max_eq_residual": aud["max_eq_residual"] if aud else None,
                "verdict": aud["witness_audit"]["verdict"] if aud else "NO_SOLUTION",
                "false_feasible_claim": false_feasible_claim,
                "false_optimal_claim": false_optimal_claim,
                "warnings": res["warnings"],
            }
        rows.append(entry)
    return rows


def stress_test_scale_disparity(
    A: np.ndarray,
    label: str,
    exact_val: float,
    scales: list[float],
    delta: float = 1e-7,
) -> list[dict[str, Any]]:
    """Probe how constraint scaling hides negative eigenvalues in SCS vs CLARABEL.

    In NPA-2 (bf58fc3d), localizing blocks have norm ~ 5e-4 while M00 = 1.
    Multiplying the infeasible dual LMI (vartheta - delta)I + Y - J >> 0 by a small
    scale_factor s << 1 shrinks the violation -delta to -s*delta, testing whether
    solvers silently declare infeasible problems "optimal" when raw feasibility
    tolerances are not scale-normalized.
    """
    t_test = exact_val - delta
    rows: list[dict[str, Any]] = []
    configs = [
        ("CLARABEL_default", "CLARABEL", {}),
        ("CLARABEL_1e-10", "CLARABEL", {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}),
        ("SCS_1e-8", "SCS", {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 10000}),
    ]
    for s in scales:
        entry: dict[str, Any] = {
            "graph": label,
            "scale_factor": s,
            "delta": delta,
            "t_test": t_test,
            "mathematically_feasible": False,
            "solvers": {},
        }
        for cname, sname, sopts in configs:
            res = solve_lovasz_dual(A, sname, sopts, fixed_t=t_test, scale_factor=s)
            aud = res["audit"]
            entry["solvers"][cname] = {
                "status": res["status"],
                "solve_time_s": res["solve_time_s"],
                "unscaled_min_eig": aud["psd_diagnostics"]["min_eig"] if aud else None,
                "scaled_min_eig": aud["scaled_min_eig"] if aud else None,
                "verdict": aud["witness_audit"]["verdict"] if aud else "NO_SOLUTION",
                "false_optimal_claim": bool(res["status"] == "optimal"),
            }
        rows.append(entry)
    return rows


def reaudit_bf58fc3d_artifact() -> dict[str, Any]:
    """Read-only re-audit of the stored bf58fc3d m=11 SCS pseudo-witness."""
    if not BF58FC3D_RESULTS_PATH.exists():
        return {"status": "MISSING_ARTIFACT", "path": str(BF58FC3D_RESULTS_PATH)}
    with BF58FC3D_RESULTS_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)
    m11 = data["m11"]
    out: dict[str, Any] = {
        "source_path": str(BF58FC3D_RESULTS_PATH.relative_to(REPO_ROOT)),
        "fixed_p_SCS": {},
        "CLARABEL_unscaled_max_p": {
            "status": m11["CLARABEL_unscaled_max_p"]["status"],
            "warnings": m11["CLARABEL_unscaled_max_p"]["warnings"],
        },
        "CLARABEL_scaled_fixed_p_0.001": {},
    }
    for pk in ("0.0005", "0.001"):
        rec = m11["fixed_p_SCS"][pk]
        r = rec["residuals"]
        bme = {k: float(v["min_eig"]) for k, v in r["block_min_eigs"].items()}
        eq_res = max(
            abs(float(r["sum_constraint_max_abs_residual"])),
            abs(float(r["max_abs_b_closed"])),
            abs(float(r["S_a_minus_S_b"])),
        )
        # Scale-aware backward-error floor using largest block max_eig (~1.0005)
        max_op = max(abs(float(v["max_eig"])) for v in r["block_min_eigs"].values())
        max_dim = max(int(v["size"]) for v in r["block_min_eigs"].values())
        bw_floor = float(max_dim * np.finfo(np.float64).eps * max(max_op, 1.0))
        audit = audit_psd_witness(
            bme,
            eq_res,
            str(rec["status"]),
            psd_strict_tol=1e-11,
            psd_warn_tol=1e-8,
            eq_tol=1e-9,
            eig_backward_error_floor=bw_floor,
        )
        # Also verify the reported localizing block scale disparity:
        e_triv = r["block_min_eigs"]["E_triv"]
        out["fixed_p_SCS"][pk] = {
            "eps_abs": rec["eps_abs"],
            "eps_rel": rec["eps_rel"],
            "p": r["p"],
            "S": r["S"],
            "E_triv_min_eig": e_triv["min_eig"],
            "E_triv_max_eig": e_triv["max_eig"],
            "E_triv_relative_neg_violation": (
                abs(e_triv["min_eig"]) / e_triv["max_eig"] if e_triv["max_eig"] > 0 else None
            ),
            "sum_constraint_max_abs_residual": r["sum_constraint_max_abs_residual"],
            "reported_all_blocks_psd_within_1e-8": r["all_blocks_psd_within_1e-8"],
            "helper_audit": audit,
        }
    c_rec = m11["CLARABEL_scaled_fixed_p_0.001"]
    cr = c_rec["residuals"]
    cbme = {k: float(v["min_eig"]) for k, v in cr["block_min_eigs"].items()}
    ceq = max(
        abs(float(cr["sum_constraint_max_abs_residual"])),
        abs(float(cr["max_abs_b_closed"])),
        abs(float(cr["S_a_minus_S_b"])),
    )
    out["CLARABEL_scaled_fixed_p_0.001"] = {
        "status": c_rec["status"],
        "helper_audit": audit_psd_witness(cbme, ceq, str(c_rec["status"])),
    }
    if "witness_full_matrix_checks" in m11:
        wf = m11["witness_full_matrix_checks"]
        out["witness_full_540x540_audit"] = audit_psd_witness(
            {
                "full_M_540": float(wf["full_M_min_eig"]),
                "full_L_540": float(wf["full_L_min_eig"]),
            },
            float(m11["fixed_p_SCS"]["0.0005"]["residuals"]["sum_constraint_max_abs_residual"]),
            str(m11["fixed_p_SCS"]["0.0005"]["status"]),
            eig_backward_error_floor=float(540 * np.finfo(np.float64).eps * wf["full_M_max_eig"]),
        )
    return out


def build_benchmarks() -> list[tuple[str, np.ndarray, float]]:
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    A5_sq = cs.strong_product(A5, A5)
    A7_sq = cs.strong_product(A7, A7)
    _, G27 = cs.build_g27()
    return [
        ("C_5", A5, EXACT_VARTHETA["C_5"]),
        ("C_7", A7, EXACT_VARTHETA["C_7"]),
        ("Cbar_7", A7c, EXACT_VARTHETA["Cbar_7"]),
        ("C_5^2", A5_sq, EXACT_VARTHETA["C_5^2"]),
        ("C_7^2", A7_sq, EXACT_VARTHETA["C_7^2"]),
        ("G_27", G27, EXACT_VARTHETA["G_27"]),
    ]


def check_algebraic_identities(bench_results: list[dict[str, Any]]) -> dict[str, Any]:
    by_name = {r["graph"]: r for r in bench_results}

    def _dual_raw(name: str, solver_key: str) -> float | None:
        r = by_name[name]
        if solver_key == "CLARABEL":
            a = r["clarabel"]["dual"]["audit"]
        else:
            a = r["scs_profiles"][solver_key]["dual"]["audit"]
        return a["t_value"] if a else None

    def _dual_shifted(name: str, solver_key: str) -> float | None:
        r = by_name[name]
        if solver_key == "CLARABEL":
            a = r["clarabel"]["dual"]["audit"]
        else:
            a = r["scs_profiles"][solver_key]["dual"]["audit"]
        return a["rigorous_shifted_dual_ub"] if a else None

    out: dict[str, Any] = {}
    for skey in ("CLARABEL", "scs_default", "scs_1e-8", "scs_1e-10"):
        c5 = _dual_raw("C_5", skey)
        c7 = _dual_raw("C_7", skey)
        cb7 = _dual_raw("Cbar_7", skey)
        c5sq = _dual_raw("C_5^2", skey)
        c7sq = _dual_raw("C_7^2", skey)
        c7_sh = _dual_shifted("C_7", skey)
        cb7_sh = _dual_shifted("Cbar_7", skey)
        c5_sh = _dual_shifted("C_5", skey)
        c5sq_sh = _dual_shifted("C_5^2", skey)
        c7sq_sh = _dual_shifted("C_7^2", skey)
        out[skey] = {
            "raw_C7_x_Cbar7": c7 * cb7 if (c7 and cb7) else None,
            "raw_C7_x_Cbar7_minus_7": c7 * cb7 - 7.0 if (c7 and cb7) else None,
            "shifted_C7_x_Cbar7_minus_7": c7_sh * cb7_sh - 7.0 if (c7_sh and cb7_sh) else None,
            "raw_C5sq_minus_C5_2": c5sq - c5 * c5 if (c5sq and c5) else None,
            "shifted_C5sq_minus_C5_2": c5sq_sh - c5_sh * c5_sh if (c5sq_sh and c5_sh) else None,
            "raw_C7sq_minus_C7_2": c7sq - c7 * c7 if (c7sq and c7) else None,
            "shifted_C7sq_minus_C7_2": c7sq_sh - c7_sh * c7_sh if (c7sq_sh and c7_sh) else None,
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="CLARABEL vs SCS dual-solver cross-check audit")
    ap.add_argument(
        "--out",
        type=Path,
        default=SCRIPT_PATH.parent / "output.json",
        help="Path for JSON report output",
    )
    args = ap.parse_args()

    t_start = time.monotonic()
    benches = build_benchmarks()
    bench_map = {name: (A, val) for name, A, val in benches}

    bench_results = [crosscheck_graph(A, name, val) for name, A, val in benches]
    algebraic = check_algebraic_identities(bench_results)

    # Stress test 1: Exact bf58fc3d m=11 artifact re-audit (read-only)
    bf58_audit = reaudit_bf58fc3d_artifact()

    # Stress test 2: Provably infeasible fixed-t dual SDPs on C_7 and C_7^2
    deltas = [1e-4, 1e-6, 1e-7, 1e-8, 1e-9, 0.0, -1e-8]
    infeas_c7 = stress_test_infeasible_dual(
        bench_map["C_7"][0], "C_7", bench_map["C_7"][1], deltas
    )
    infeas_c7_sq = stress_test_infeasible_dual(
        bench_map["C_7^2"][0], "C_7^2", bench_map["C_7^2"][1], deltas
    )

    # Stress test 3: Scale-disparity masking test (analogous to NPA-2 p=5e-4 vs M00=1)
    scales = [1.0, 1e-2, 1e-3, 1e-4, 1e-6]
    scale_c7_sq = stress_test_scale_disparity(
        bench_map["C_7^2"][0], "C_7^2", bench_map["C_7^2"][1], scales, delta=1e-6
    )

    # Summarize findings
    raw_overshoot_benchmarks = []
    for br in bench_results:
        for form in ("primal", "dual"):
            ca = br["clarabel"][form]["audit"]
            if ca and ca["witness_audit"]["residual_overshoot"]:
                raw_overshoot_benchmarks.append(f"{br['graph']}/CLARABEL/{form}")
        for pname, sp in br["scs_profiles"].items():
            for form in ("primal", "dual"):
                sa = sp[form]["audit"]
                if sa and sa["witness_audit"]["residual_overshoot"]:
                    raw_overshoot_benchmarks.append(
                        f"{br['graph']}/{pname}/{form} (min_eig={sa['psd_diagnostics']['min_eig']:.3e})"
                    )

    false_optimal_infeas = []
    for group in (infeas_c7, infeas_c7_sq):
        for row in group:
            if row["mathematically_feasible"]:
                continue
            for sname, srec in row["solvers"].items():
                if srec["false_optimal_claim"]:
                    false_optimal_infeas.append(
                        f"{row['graph']} delta={row['delta']:.0e} {sname}: "
                        f"min_eig={srec['min_eig']:.3e}, verdict={srec['verdict']}"
                    )

    scale_false_optimal = []
    for row in scale_c7_sq:
        for sname, srec in row["solvers"].items():
            if srec["false_optimal_claim"]:
                scale_false_optimal.append(
                    f"scale={row['scale_factor']:.0e} {sname}: "
                    f"unscaled_min_eig={srec['unscaled_min_eig']:.3e}, "
                    f"scaled_min_eig={srec['scaled_min_eig']:.3e}"
                )

    report = {
        "schema": "pod6_redteam.dual_solver_crosscheck/v1",
        "agent": "p6_w03",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cvxpy": cp.__version__,
            "clarabel": clarabel.__version__,
            "scs": scs.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
        },
        "total_runtime_s": round(time.monotonic() - t_start, 6),
        "benchmarks": bench_results,
        "algebraic_identities": algebraic,
        "bf58fc3d_reaudit": bf58_audit,
        "stress_infeasible_dual_C7": infeas_c7,
        "stress_infeasible_dual_C7_sq": infeas_c7_sq,
        "stress_scale_disparity_C7_sq": scale_c7_sq,
        "summary": {
            "graphs_tested": [name for name, _, _ in benches],
            "raw_residual_overshoot_count": len(raw_overshoot_benchmarks),
            "raw_residual_overshoot_cases": raw_overshoot_benchmarks,
            "false_optimal_on_infeasible_count": len(false_optimal_infeas),
            "false_optimal_on_infeasible_cases": false_optimal_infeas,
            "scale_disparity_false_optimal_count": len(scale_false_optimal),
            "scale_disparity_false_optimal_cases": scale_false_optimal,
            "bf58fc3d_p0005_verdict": bf58_audit.get("fixed_p_SCS", {})
            .get("0.0005", {})
            .get("helper_audit", {})
            .get("verdict"),
            "bf58fc3d_p001_verdict": bf58_audit.get("fixed_p_SCS", {})
            .get("0.001", {})
            .get("helper_audit", {})
            .get("verdict"),
            "bf58fc3d_540x540_verdict": bf58_audit.get("witness_full_540x540_audit", {}).get(
                "verdict"
            ),
            "all_clarabel_shifted_duals_ge_exact": all(
                not br["clarabel"]["dual_below_exact_after_shift"] for br in bench_results
            ),
            "all_scs_shifted_duals_ge_exact": all(
                not sp["scs_dual_below_exact_after_shift"]
                for br in bench_results
                for sp in br["scs_profiles"].values()
            ),
        },
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
