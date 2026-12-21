#!/usr/bin/env python3
"""Independent, zero-shared-solver-code dual certificate verifier for block SDPs.

STRICT ISOLATION:
  - Imports ONLY Python stdlib, numpy, scipy.linalg (LAPACK dsyevr), and scipy.sparse.
  - Imports ZERO optimization solvers (no cvxpy, clarabel, scs, scipy.optimize, pulp, etc.).
  - Imports ZERO Pod 3 builder/solver modules.

Mathematical Convention (unscaled original problem coordinates):
  Primal (sense = "max"):
      maximize    c^T x
      subject to  A_eq x  = b_eq
                  A_ub x <= b_ub
                  C_i + sum_j x_j B_{i,j} >= 0   (PSD)   for i = 0..K-1

  Dual (sense = "max"):
      minimize    b_eq^T y + b_ub^T lam + sum_i <C_i, Z_i>_F
      subject to  lam >= 0
                  Z_i = Z_i^T >= 0                        for i = 0..K-1
                  c - A_eq^T y - A_ub^T lam + sum_i B_i^*(Z_i) = 0
      where (B_i^*(Z_i))_j = <B_{i,j}, Z_i>_F = Tr(B_{i,j} Z_i).

  Weak duality check (sense = "max"):
      c^T x = y^T A_eq x + lam^T A_ub x - sum_i <B_i(x), Z_i>
            <= y^T b_eq + lam^T b_ub + sum_i <C_i, Z_i>   (since B_i(x) + C_i >= 0, Z_i >= 0).

  Primal (sense = "min"):
      minimize    c^T x
      subject to  A_eq x  = b_eq
                  A_ub x <= b_ub
                  C_i + sum_j x_j B_{i,j} >= 0   (PSD)   for i = 0..K-1

  Dual (sense = "min"):
      maximize    b_eq^T y_eff - b_ub^T lam - sum_i <C_i, Z_i>_F
      subject to  lam >= 0, Z_i = Z_i^T >= 0
                  c - A_eq^T y_eff + A_ub^T lam - sum_i B_i^*(Z_i) = 0

  This module uses that exact explicit Lagrangian convention for both senses:
    - sense == "max":
        r_stat = c - A_eq^T y - A_ub^T lam + sum_i B_i^*(Z_i)
        d_obj  = b_eq^T y + b_ub^T lam + sum_i <C_i, Z_i>_F
        weak duality: p_obj <= d_obj
    - sense == "min":
        r_stat = c - A_eq^T y + A_ub^T lam - sum_i B_i^*(Z_i)
        d_obj  = b_eq^T y - b_ub^T lam - sum_i <C_i, Z_i>_F
        weak duality: d_obj <= p_obj
  In BOTH senses, lam >= 0 and Z_i >= 0 are required!
  (Note: if a problem has nonnegative variables x >= 0 encoded explicitly as -I x <= 0 in A_ub,
   they are handled seamlessly by the same convention.)

Usage as CLI:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error dual_verifier.py \
    --cert certificates/c5_d4_vartheta3.npz --json-out /tmp/check.json
"""

from __future__ import annotations

import argparse
import ast
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

FORBIDDEN_IMPORTS = frozenset({
    "cvxpy",
    "clarabel",
    "scs",
    "scipy.optimize",
    "pulp",
    "ortools",
    "mosek",
    "ecos",
    "osqp",
    "highspy",
    "gurobipy",
    "cplex",
})


def audit_source_no_solvers(path: Path) -> dict[str, Any]:
    """AST-verify that a Python file imports zero optimization solvers or sibling scripts."""
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    imports: list[str] = []
    violations: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                name = alias.name
                imports.append(name)
                if name in FORBIDDEN_IMPORTS or any(name.startswith(f + ".") for f in FORBIDDEN_IMPORTS):
                    violations.append(name)
                if "r2_p3_" in name or "pod3_" in name:
                    violations.append(name)
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            imports.append(mod)
            if mod in FORBIDDEN_IMPORTS or any(mod.startswith(f + ".") for f in FORBIDDEN_IMPORTS):
                violations.append(mod)
            if "r2_p3_" in mod or "pod3_" in mod:
                violations.append(mod)
            if mod == "scipy":
                for alias in node.names:
                    if alias.name == "optimize":
                        violations.append("scipy.optimize")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in ("__import__", "eval", "exec"):
                violations.append(f"dynamic:{node.func.id}")
    return {
        "file": str(path),
        "imports": sorted(set(imports)),
        "violations": sorted(set(violations)),
        "passed": len(violations) == 0,
    }


def _decimal_dot(a: np.ndarray, b: np.ndarray) -> float:
    """High-precision dot product cross-check using 50-digit Decimal arithmetic."""
    getcontext().prec = 50
    acc = Decimal(0)
    for av, bv in zip(a.tolist(), b.tolist()):
        if av != 0.0 and bv != 0.0:
            acc += Decimal.from_float(float(av)) * Decimal.from_float(float(bv))
    return float(acc)


def _cholesky_shifted_ok(M: np.ndarray, shift: float) -> bool:
    """Sylvester/Cholesky test that M + shift * I is strictly positive definite."""
    n = M.shape[0]
    Ms = M.copy()
    if shift != 0.0:
        idx = np.arange(n)
        Ms[idx, idx] += shift
    try:
        np.linalg.cholesky(Ms)
        return True
    except np.linalg.LinAlgError:
        return False


def _gershgorin_min_bound(M: np.ndarray) -> float:
    """Conservative Gershgorin lower bound on lambda_min(M)."""
    diag = np.diag(M)
    off = np.sum(np.abs(M), axis=1) - np.abs(diag)
    return float(np.min(diag - off))


def _check_psd_matrix(
    Z: np.ndarray,
    sym_tol: float,
    min_eig_tol: float,
    eig_driver_tol: float,
) -> dict[str, Any]:
    """Independent PSD check via symmetry, LAPACK dsyevd, LAPACK dsyevr, and shifted Cholesky."""
    Z = np.asarray(Z, dtype=np.float64)
    if Z.ndim != 2 or Z.shape[0] != Z.shape[1]:
        raise ValueError(f"Dual block must be square 2D array, got shape {Z.shape}")
    m = Z.shape[0]
    if m == 0:
        return {
            "dim": 0,
            "is_finite": True,
            "sym_err_max": 0.0,
            "min_eig_np_dsyevd": 0.0,
            "min_eig_sp_dsyevr": 0.0,
            "eig_driver_diff": 0.0,
            "min_eig": 0.0,
            "max_eig": 0.0,
            "gershgorin_min": 0.0,
            "cholesky_strict_pd": True,
            "cholesky_shifted_pd": True,
            "passed_finite": True,
            "passed_sym": True,
            "passed_eig": True,
            "passed_driver_agree": True,
            "passed_cholesky": True,
            "passed": True,
        }

    is_finite = bool(np.all(np.isfinite(Z)))
    if not is_finite:
        return {
            "dim": int(m),
            "is_finite": False,
            "passed_finite": False,
            "passed": False,
        }

    sym_err = float(np.max(np.abs(Z - Z.T)))
    Zs = 0.5 * (Z + Z.T)

    # Two independent LAPACK symmetric eigensolvers: dsyevd (numpy) and dsyevr (scipy)
    eigs_np = np.linalg.eigvalsh(Zs)
    eigs_sp = la.eigh(Zs, eigvals_only=True, driver="evr", check_finite=True)

    driver_diff = float(np.max(np.abs(eigs_np - eigs_sp)))
    min_np = float(eigs_np[0])
    min_sp = float(eigs_sp[0])
    min_eig = min(min_np, min_sp)
    max_eig = float(max(eigs_np[-1], eigs_sp[-1]))
    gersh = _gershgorin_min_bound(Zs)

    shift = abs(min_eig_tol)
    chol_strict = _cholesky_shifted_ok(Zs, 0.0)
    chol_shifted = _cholesky_shifted_ok(Zs, shift) if shift > 0.0 else chol_strict

    passed_sym = sym_err <= sym_tol
    passed_eig = min_eig >= min_eig_tol
    scale = max(1.0, abs(max_eig), abs(min_eig))
    passed_driver = driver_diff <= eig_driver_tol * scale
    passed = is_finite and passed_sym and passed_eig and passed_driver and chol_shifted

    return {
        "dim": int(m),
        "is_finite": is_finite,
        "sym_err_max": sym_err,
        "min_eig_np_dsyevd": min_np,
        "min_eig_sp_dsyevr": min_sp,
        "eig_driver_diff": driver_diff,
        "min_eig": min_eig,
        "max_eig": max_eig,
        "trace": float(np.trace(Zs)),
        "gershgorin_min": gersh,
        "cholesky_strict_pd": chol_strict,
        "cholesky_shifted_pd": chol_shifted,
        "passed_finite": is_finite,
        "passed_sym": passed_sym,
        "passed_eig": passed_eig,
        "passed_driver_agree": passed_driver,
        "passed_cholesky": chol_shifted,
        "passed": passed,
    }


def _block_adjoint(F: np.ndarray, Z: np.ndarray, m: int) -> np.ndarray:
    """Compute (B^*(Z))_j = <B_j, Z>_F = Tr(B_j Z) directly without svec conventions.

    F has shape (m*m, n_vars), where column j is B_j.reshape(m*m) in row-major order.
    Symmetrizes B_j implicitly by using 0.5*(Z + Z^T) in the inner product.
    """
    Zs = 0.5 * (Z + Z.T)
    zvec = Zs.reshape(m * m)
    return zvec @ F


def _block_forward(F: np.ndarray, x: np.ndarray, C: np.ndarray | None, m: int) -> np.ndarray:
    """Compute M(x) = C + sum_j x_j B_j directly as an (m, m) matrix."""
    M = (F @ x).reshape(m, m)
    if C is not None:
        M = M + C
    return M


def _row_scale_stats(M: np.ndarray) -> dict[str, Any]:
    """Compute nonzero row-norm statistics to flag ill-conditioned scaling disparities."""
    if M.size == 0 or M.shape[0] == 0:
        return {"n_rows": 0, "min_row_norm": 0.0, "max_row_norm": 0.0, "scale_ratio": 1.0}
    norms = np.linalg.norm(M, axis=1)
    nz = norms[norms > 0.0]
    if nz.size == 0:
        return {"n_rows": int(M.shape[0]), "min_row_norm": 0.0, "max_row_norm": 0.0, "scale_ratio": 1.0}
    rmin = float(np.min(nz))
    rmax = float(np.max(nz))
    return {
        "n_rows": int(M.shape[0]),
        "min_row_norm": rmin,
        "max_row_norm": rmax,
        "scale_ratio": float(rmax / rmin),
    }


def verify_dual_certificate(
    *,
    sense: str,
    c: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    psd_F: list[np.ndarray],
    psd_C: list[np.ndarray | None] | None,
    Z_blocks: list[np.ndarray],
    y_eq: np.ndarray,
    lam_ub: np.ndarray,
    x_primal: np.ndarray | None = None,
    name: str = "unnamed",
    min_dual_eig_tol: float = -1e-10,
    gap_tol: float = 1e-8,
    stat_tol: float = 1e-8,
    eq_tol: float = 1e-8,
    ineq_tol: float = 1e-8,
    lam_tol: float = -1e-10,
    sym_tol: float = 1e-12,
    eig_driver_tol: float = 1e-11,
    min_primal_eig_tol: float = -1e-8,
    check_weak_duality: bool = True,
    use_relative_stat_tol: bool = False,
) -> dict[str, Any]:
    """Independently verify a block-SDP dual certificate (and optional primal witness).

    Parameters mirror the exact unscaled problem coordinates:
      - sense: "max" or "min"
      - c: shape (n_vars,)
      - A_eq: shape (n_eq, n_vars), b_eq: shape (n_eq,)
      - A_ub: shape (n_ub, n_vars), b_ub: shape (n_ub,)   [represents A_ub x <= b_ub]
      - psd_F: list of K arrays, each (m_i*m_i, n_vars)   [B_{i,j} flattened row-major]
      - psd_C: optional list of K arrays (m_i, m_i) or None [affine constants C_i]
      - Z_blocks: list of K symmetric PSD dual matrices (m_i, m_i)
      - y_eq: shape (n_eq,)
      - lam_ub: shape (n_ub,)  [must be >= 0]
      - x_primal: optional shape (n_vars,)
    """
    if sense not in ("max", "min"):
        raise ValueError(f"sense must be 'max' or 'min', got {sense!r}")

    c = np.asarray(c, dtype=np.float64)
    n_vars = c.shape[0]
    A_eq = np.asarray(A_eq, dtype=np.float64).reshape((-1, n_vars))
    b_eq = np.asarray(b_eq, dtype=np.float64).reshape((A_eq.shape[0],))
    A_ub = np.asarray(A_ub, dtype=np.float64).reshape((-1, n_vars))
    b_ub = np.asarray(b_ub, dtype=np.float64).reshape((A_ub.shape[0],))
    y_eq = np.asarray(y_eq, dtype=np.float64).reshape((A_eq.shape[0],))
    lam_ub = np.asarray(lam_ub, dtype=np.float64).reshape((A_ub.shape[0],))

    K = len(psd_F)
    if len(Z_blocks) != K:
        raise ValueError(f"Mismatch: {K} primal PSD maps vs {len(Z_blocks)} dual blocks")
    if psd_C is None:
        psd_C = [None] * K
    elif len(psd_C) != K:
        raise ValueError(f"Mismatch: {K} primal PSD maps vs {len(psd_C)} constant blocks")

    # 1. Finiteness checks
    inputs_finite = bool(
        np.all(np.isfinite(c))
        and np.all(np.isfinite(y_eq))
        and np.all(np.isfinite(lam_ub))
    )

    # 2. Inequality multiplier nonnegativity: lam_ub >= lam_tol
    min_lam = float(np.min(lam_ub)) if lam_ub.size > 0 else 0.0
    passed_lam = min_lam >= lam_tol

    # 3. Verify every dual PSD matrix block Z_i >= 0 independently
    block_reports: list[dict[str, Any]] = []
    all_blocks_pass = True
    worst_dual_eig = float("inf")
    worst_sym_err = 0.0
    worst_driver_diff = 0.0
    any_non_strict_pd = False
    for i in range(K):
        Z = np.asarray(Z_blocks[i], dtype=np.float64)
        F = np.asarray(psd_F[i], dtype=np.float64)
        m = Z.shape[0]
        if F.shape != (m * m, n_vars):
            raise ValueError(f"Block {i}: F shape {F.shape} != ({m*m}, {n_vars})")
        rep = _check_psd_matrix(Z, sym_tol=sym_tol, min_eig_tol=min_dual_eig_tol, eig_driver_tol=eig_driver_tol)
        rep["block_index"] = i
        block_reports.append(rep)
        if not rep["passed"]:
            all_blocks_pass = False
        if rep.get("is_finite", False):
            worst_dual_eig = min(worst_dual_eig, rep["min_eig"])
            worst_sym_err = max(worst_sym_err, rep["sym_err_max"])
            worst_driver_diff = max(worst_driver_diff, rep["eig_driver_diff"])
            if not rep["cholesky_strict_pd"]:
                any_non_strict_pd = True
    if K == 0:
        worst_dual_eig = 0.0

    # 4. Exact unscaled dual stationarity residual (computed directly from raw matrices)
    #    sense == "max": c - A_eq^T y - A_ub^T lam + sum_i B_i^*(Z_i) = 0
    #    sense == "min": c - A_eq^T y + A_ub^T lam - sum_i B_i^*(Z_i) = 0
    adj_sum = np.zeros(n_vars, dtype=np.float64)
    const_term = 0.0
    for i in range(K):
        Z = np.asarray(Z_blocks[i], dtype=np.float64)
        F = np.asarray(psd_F[i], dtype=np.float64)
        m = Z.shape[0]
        adj_sum += _block_adjoint(F, Z, m)
        Ci = psd_C[i]
        if Ci is not None:
            Ci_arr = np.asarray(Ci, dtype=np.float64)
            Zs = 0.5 * (Z + Z.T)
            const_term += float(np.sum(Ci_arr * Zs))

    at_y = A_eq.T @ y_eq if A_eq.shape[0] > 0 else np.zeros(n_vars, dtype=np.float64)
    gt_lam = A_ub.T @ lam_ub if A_ub.shape[0] > 0 else np.zeros(n_vars, dtype=np.float64)

    if sense == "max":
        r_stat = c - at_y - gt_lam + adj_sum
        d_obj_eq = float(np.dot(b_eq, y_eq)) if b_eq.size > 0 else 0.0
        d_obj_ub = float(np.dot(b_ub, lam_ub)) if b_ub.size > 0 else 0.0
        d_obj_const = const_term
        dual_obj = d_obj_eq + d_obj_ub + d_obj_const
        dual_obj_decimal = (
            (_decimal_dot(b_eq, y_eq) if b_eq.size > 0 else 0.0)
            + (_decimal_dot(b_ub, lam_ub) if b_ub.size > 0 else 0.0)
            + d_obj_const
        )
    else:
        r_stat = c - at_y + gt_lam - adj_sum
        d_obj_eq = float(np.dot(b_eq, y_eq)) if b_eq.size > 0 else 0.0
        d_obj_ub = float(np.dot(b_ub, lam_ub)) if b_ub.size > 0 else 0.0
        d_obj_const = -const_term
        dual_obj = d_obj_eq - d_obj_ub + d_obj_const
        dual_obj_decimal = (
            (_decimal_dot(b_eq, y_eq) if b_eq.size > 0 else 0.0)
            - (_decimal_dot(b_ub, lam_ub) if b_ub.size > 0 else 0.0)
            + d_obj_const
        )

    stat_linf = float(np.max(np.abs(r_stat))) if r_stat.size > 0 else 0.0
    stat_l2 = float(np.linalg.norm(r_stat))
    c_scale = max(1.0, float(np.max(np.abs(c)))) if c.size > 0 else 1.0
    stat_rel = stat_linf / c_scale
    stat_eff = stat_rel if use_relative_stat_tol else stat_linf
    passed_stat = bool(np.isfinite(stat_eff)) and stat_eff <= stat_tol

    # 5. Row-scaling / conditioning diagnostics (flags p6_w03-style scaling traps)
    eq_scale = _row_scale_stats(A_eq)
    ub_scale = _row_scale_stats(A_ub)
    max_scale_ratio = max(eq_scale["scale_ratio"], ub_scale["scale_ratio"])
    # Also compute dual-multiplier-weighted cancellation ratio:
    # if |A^T y|_inf is small only because individual rows have huge |y_k| * ||a_k||, flag it!
    dual_obj_l1_terms = (
        (float(np.sum(np.abs(b_eq * y_eq))) if b_eq.size > 0 else 0.0)
        + (float(np.sum(np.abs(b_ub * lam_ub))) if b_ub.size > 0 else 0.0)
    )
    cancellation_ratio = dual_obj_l1_terms / max(1.0, abs(dual_obj))

    # 6. Independent primal feasibility & primal-dual gap (if x_primal provided)
    primal_report: dict[str, Any] | None = None
    passed_primal = True
    passed_gap = True
    passed_weak_duality = True
    primal_obj: float | None = None
    gap: float | None = None

    if x_primal is not None:
        x = np.asarray(x_primal, dtype=np.float64).reshape((n_vars,))
        p_finite = bool(np.all(np.isfinite(x)))
        primal_obj = float(np.dot(c, x))
        p_obj_dec = _decimal_dot(c, x)
        eq_res = float(np.max(np.abs(A_eq @ x - b_eq))) if A_eq.shape[0] > 0 else 0.0
        ineq_res_vec = (A_ub @ x - b_ub) if A_ub.shape[0] > 0 else np.zeros(0, dtype=np.float64)
        ineq_viol = float(max(0.0, float(np.max(ineq_res_vec)))) if ineq_res_vec.size > 0 else 0.0

        min_p_eig = float("inf")
        max_comp_slack_psd = 0.0
        for i in range(K):
            F = np.asarray(psd_F[i], dtype=np.float64)
            Z = np.asarray(Z_blocks[i], dtype=np.float64)
            m = Z.shape[0]
            if m == 0:
                continue
            M = _block_forward(F, x, psd_C[i], m)
            Ms = 0.5 * (M + M.T)
            Zs = 0.5 * (Z + Z.T)
            ep_np = float(np.linalg.eigvalsh(Ms)[0])
            ep_sp = float(la.eigh(Ms, eigvals_only=True, driver="evr", check_finite=True)[0])
            min_p_eig = min(min_p_eig, ep_np, ep_sp)
            max_comp_slack_psd = max(max_comp_slack_psd, abs(float(np.sum(Ms * Zs))))
        if K == 0:
            min_p_eig = 0.0

        max_comp_slack_ub = (
            float(np.max(np.abs(lam_ub * (b_ub - A_ub @ x)))) if A_ub.shape[0] > 0 else 0.0
        )

        gap = abs(primal_obj - dual_obj)
        gap_dec = abs(p_obj_dec - dual_obj_decimal)
        rel_gap = gap / max(1.0, abs(primal_obj), abs(dual_obj))

        # Weak duality sign check: allow tolerance gap_tol for tiny floating-point slack
        if sense == "max":
            weak_dual_slack = dual_obj - primal_obj  # should be >= 0
        else:
            weak_dual_slack = primal_obj - dual_obj  # should be >= 0
        passed_weak_duality = (not check_weak_duality) or (weak_dual_slack >= -gap_tol)

        passed_primal = (
            p_finite
            and eq_res <= eq_tol
            and ineq_viol <= ineq_tol
            and min_p_eig >= min_primal_eig_tol
        )
        passed_gap = bool(np.isfinite(gap)) and gap <= gap_tol

        primal_report = {
            "is_finite": p_finite,
            "primal_obj": primal_obj,
            "primal_obj_decimal_diff": abs(primal_obj - p_obj_dec),
            "max_eq_residual": eq_res,
            "max_ineq_violation": ineq_viol,
            "min_primal_eig": min_p_eig,
            "max_comp_slack_psd": max_comp_slack_psd,
            "max_comp_slack_ub": max_comp_slack_ub,
            "primal_dual_gap": gap,
            "primal_dual_gap_decimal": gap_dec,
            "rel_primal_dual_gap": rel_gap,
            "weak_dual_slack": weak_dual_slack,
            "passed_primal": passed_primal,
            "passed_gap": passed_gap,
            "passed_weak_duality": passed_weak_duality,
        }

    overall_pass = (
        inputs_finite
        and passed_lam
        and all_blocks_pass
        and passed_stat
        and passed_primal
        and passed_gap
        and passed_weak_duality
    )

    # Identify exact failure reasons cleanly
    reasons: list[str] = []
    if not inputs_finite:
        reasons.append("non_finite_dual_inputs")
    if not passed_lam:
        reasons.append(f"lam_negative:{min_lam:.3e}<{lam_tol:.3e}")
    if not all_blocks_pass:
        for rep in block_reports:
            if not rep["passed"]:
                i = rep["block_index"]
                if not rep.get("passed_finite", False):
                    reasons.append(f"Z[{i}]_non_finite")
                elif not rep["passed_sym"]:
                    reasons.append(f"Z[{i}]_asym:{rep['sym_err_max']:.3e}")
                elif not rep["passed_eig"]:
                    reasons.append(f"Z[{i}]_min_eig:{rep['min_eig']:.3e}<{min_dual_eig_tol:.3e}")
                elif not rep["passed_driver_agree"]:
                    reasons.append(f"Z[{i}]_driver_disagree:{rep['eig_driver_diff']:.3e}")
                elif not rep["passed_cholesky"]:
                    reasons.append(f"Z[{i}]_shifted_cholesky_fail")
    if not passed_stat:
        reasons.append(f"dual_stationarity:{stat_eff:.3e}>{stat_tol:.3e}")
    if not passed_primal and primal_report is not None:
        if primal_report["max_eq_residual"] > eq_tol:
            reasons.append(f"primal_eq:{primal_report['max_eq_residual']:.3e}>{eq_tol:.3e}")
        if primal_report["max_ineq_violation"] > ineq_tol:
            reasons.append(f"primal_ineq:{primal_report['max_ineq_violation']:.3e}>{ineq_tol:.3e}")
        if primal_report["min_primal_eig"] < min_primal_eig_tol:
            reasons.append(f"primal_eig:{primal_report['min_primal_eig']:.3e}<{min_primal_eig_tol:.3e}")
    if not passed_gap and gap is not None:
        reasons.append(f"duality_gap:{gap:.3e}>{gap_tol:.3e}")
    if not passed_weak_duality and primal_report is not None:
        reasons.append(f"weak_duality_violated:{primal_report['weak_dual_slack']:.3e}")

    return {
        "name": name,
        "sense": sense,
        "n_vars": int(n_vars),
        "n_eq": int(A_eq.shape[0]),
        "n_ub": int(A_ub.shape[0]),
        "n_psd_blocks": int(K),
        "psd_block_dims": [int(Z.shape[0]) for Z in Z_blocks],
        "dual_obj": dual_obj,
        "dual_obj_decimal_diff": abs(dual_obj - dual_obj_decimal),
        "dual_obj_eq_part": d_obj_eq,
        "dual_obj_ub_part": d_obj_ub,
        "dual_obj_const_part": d_obj_const,
        "min_lam": min_lam,
        "worst_dual_eig": worst_dual_eig,
        "worst_sym_err": worst_sym_err,
        "worst_eig_driver_diff": worst_driver_diff,
        "any_non_strict_pd": any_non_strict_pd,
        "dual_stationarity_linf": stat_linf,
        "dual_stationarity_l2": stat_l2,
        "dual_stationarity_rel": stat_rel,
        "c_scale": c_scale,
        "eq_row_scale": eq_scale,
        "ub_row_scale": ub_scale,
        "max_scale_ratio": max_scale_ratio,
        "dual_cancellation_ratio": cancellation_ratio,
        "passed_lam": passed_lam,
        "passed_all_psd_blocks": all_blocks_pass,
        "passed_stationarity": passed_stat,
        "primal": primal_report,
        "verified": overall_pass,
        "failure_reasons": reasons,
        "tolerances": {
            "min_dual_eig_tol": min_dual_eig_tol,
            "gap_tol": gap_tol,
            "stat_tol": stat_tol,
            "eq_tol": eq_tol,
            "ineq_tol": ineq_tol,
            "lam_tol": lam_tol,
            "sym_tol": sym_tol,
            "eig_driver_tol": eig_driver_tol,
            "min_primal_eig_tol": min_primal_eig_tol,
            "use_relative_stat_tol": use_relative_stat_tol,
        },
        "blocks": block_reports,
    }


def save_certificate_npz(
    path: Path,
    *,
    sense: str,
    name: str,
    c: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    psd_F: list[np.ndarray],
    psd_C: list[np.ndarray | None] | None,
    Z_blocks: list[np.ndarray],
    y_eq: np.ndarray,
    lam_ub: np.ndarray,
    x_primal: np.ndarray | None = None,
    metadata: dict[str, Any] | None = None,
) -> None:
    """Save an explicit unscaled dual certificate bundle to compressed .npz."""
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays: dict[str, np.ndarray] = {
        "sense": np.array([sense]),
        "name": np.array([name]),
        "n_psd_blocks": np.array([len(psd_F)], dtype=np.int64),
        "c": np.asarray(c, dtype=np.float64),
        "A_eq": np.asarray(A_eq, dtype=np.float64),
        "b_eq": np.asarray(b_eq, dtype=np.float64),
        "A_ub": np.asarray(A_ub, dtype=np.float64),
        "b_ub": np.asarray(b_ub, dtype=np.float64),
        "y_eq": np.asarray(y_eq, dtype=np.float64),
        "lam_ub": np.asarray(lam_ub, dtype=np.float64),
        "has_primal": np.array([x_primal is not None], dtype=np.bool_),
        "metadata_json": np.array([json.dumps(metadata or {}, sort_keys=True)]),
    }
    if x_primal is not None:
        arrays["x_primal"] = np.asarray(x_primal, dtype=np.float64)
    for i, (F, Z) in enumerate(zip(psd_F, Z_blocks)):
        arrays[f"F_{i}"] = np.asarray(F, dtype=np.float64)
        arrays[f"Z_{i}"] = np.asarray(Z, dtype=np.float64)
        Ci = psd_C[i] if psd_C is not None else None
        arrays[f"has_C_{i}"] = np.array([Ci is not None], dtype=np.bool_)
        if Ci is not None:
            arrays[f"C_{i}"] = np.asarray(Ci, dtype=np.float64)
    np.savez_compressed(path, **arrays)


def load_certificate_npz(path: Path) -> dict[str, Any]:
    """Load an explicit dual certificate bundle saved by save_certificate_npz."""
    data = np.load(path, allow_pickle=False)
    K = int(data["n_psd_blocks"][0])
    psd_F = [data[f"F_{i}"] for i in range(K)]
    Z_blocks = [data[f"Z_{i}"] for i in range(K)]
    psd_C: list[np.ndarray | None] = []
    for i in range(K):
        if bool(data[f"has_C_{i}"][0]):
            psd_C.append(data[f"C_{i}"])
        else:
            psd_C.append(None)
    x_primal = data["x_primal"] if bool(data["has_primal"][0]) else None
    meta = json.loads(str(data["metadata_json"][0]))
    return {
        "sense": str(data["sense"][0]),
        "name": str(data["name"][0]),
        "c": data["c"],
        "A_eq": data["A_eq"],
        "b_eq": data["b_eq"],
        "A_ub": data["A_ub"],
        "b_ub": data["b_ub"],
        "psd_F": psd_F,
        "psd_C": psd_C,
        "Z_blocks": Z_blocks,
        "y_eq": data["y_eq"],
        "lam_ub": data["lam_ub"],
        "x_primal": x_primal,
        "metadata": meta,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Independent zero-solver block-SDP dual verifier")
    parser.add_argument("--cert", type=Path, required=True, help="Path to .npz certificate bundle")
    parser.add_argument("--json-out", type=Path, default=None, help="Optional JSON report output path")
    parser.add_argument("--min-dual-eig-tol", type=float, default=-1e-10)
    parser.add_argument("--gap-tol", type=float, default=1e-8)
    parser.add_argument("--stat-tol", type=float, default=1e-8)
    parser.add_argument("--relative-stat", action="store_true")
    args = parser.parse_args()

    bundle = load_certificate_npz(args.cert)
    report = verify_dual_certificate(
        sense=bundle["sense"],
        name=bundle["name"],
        c=bundle["c"],
        A_eq=bundle["A_eq"],
        b_eq=bundle["b_eq"],
        A_ub=bundle["A_ub"],
        b_ub=bundle["b_ub"],
        psd_F=bundle["psd_F"],
        psd_C=bundle["psd_C"],
        Z_blocks=bundle["Z_blocks"],
        y_eq=bundle["y_eq"],
        lam_ub=bundle["lam_ub"],
        x_primal=bundle["x_primal"],
        min_dual_eig_tol=args.min_dual_eig_tol,
        gap_tol=args.gap_tol,
        stat_tol=args.stat_tol,
        use_relative_stat_tol=args.relative_stat,
    )
    report["certificate_path"] = str(args.cert)
    report["source_metadata"] = bundle["metadata"]

    summary = {
        "name": report["name"],
        "verified": report["verified"],
        "sense": report["sense"],
        "dual_obj": report["dual_obj"],
        "primal_obj": report["primal"]["primal_obj"] if report["primal"] else None,
        "primal_dual_gap": report["primal"]["primal_dual_gap"] if report["primal"] else None,
        "worst_dual_eig": report["worst_dual_eig"],
        "dual_stationarity_linf": report["dual_stationarity_linf"],
        "failure_reasons": report["failure_reasons"],
    }
    print(json.dumps(summary, indent=2))
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if not report["verified"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
