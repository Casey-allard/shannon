#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone reusable SDP dual-eig, affine-residual, and primal-dual gap verifier.

Role: r2_p6_w06 (pod6_redteam)
Target environment: Python 3.15 + numpy + scipy + cvxpy + clarabel (no GPU).

Core guarantee:
    Zero reliance on any solver status string. Any `solver_status` / `status`
    field supplied in input data is recorded purely as untrusted metadata and
    NEVER consulted in pass/fail decisions.

Supported problem conventions (explicit `sense` field):
    sense="min":
        Primal: min  sum_k <C_k, X_k> + <c_lin, x>
                s.t. sum_k <A_{i,k}, X_k> + (A_lin x)_i = b_i   (i = 1..m)
                     X_k >= 0 (PSD),  x >= 0
        Dual:   max  b^T y
                s.t. S_k(y) := C_k - sum_i y_i A_{i,k} >= 0 (PSD)
                     s_lin(y) := c_lin - A_lin^T y >= 0
        Gap:    primal_obj - dual_obj   (weak duality requires >= 0)

    sense="max":
        Primal: max  sum_k <C_k, X_k> + <c_lin, x>
                s.t. sum_k <A_{i,k}, X_k> + (A_lin x)_i = b_i   (i = 1..m)
                     X_k >= 0 (PSD),  x >= 0
        Dual:   min  b^T y
                s.t. S_k(y) := sum_i y_i A_{i,k} - C_k >= 0 (PSD)
                     s_lin(y) := A_lin^T y - c_lin >= 0
        Gap:    dual_obj - primal_obj   (weak duality requires >= 0)

Also supports:
    - Direct dual-block verification when `dual_blocks`, `y`, `b`, and
      optional `cost_blocks` / `constraint_matrices` are provided.
    - Direct generic affine equality checks via `affine_equalities`:
      list of `{name, lhs, rhs}` or `{name, A, x, b}`.
    - Optional exact `fractions.Fraction` LDL^T PSD verification for small
      rational matrices (`exact_blocks`).
    - CLI modes:
        * Default (no --input): run full adversarial suite & write output.json.
        * --input <path.json|path.npz>: verify an arbitrary SDP certificate
          (exit 0 if verified, exit 2 if rejected, exit 3 on load error).
        * --emit-example <path.json>: write the verified C_7 Lovasz SDP
          certificate JSON for standalone CLI reuse.

Gate v8 tolerances (defaults match checks/verify_candidate.py):
    eig_tol = -1e-9   (min_dual_eig >= -1e-9)
    eq_tol  =  1e-8   (max_eq_residual <= 1e-8)
    gap_tol =  1e-7   (duality_gap <= 1e-7 and weak_duality_violation <= 1e-7)
    sym_tol =  1e-10  (max_block_asymmetry <= 1e-10)
    obj_tol =  1e-7   (claimed vs recomputed objective mismatch <= 1e-7)
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

VERIFIER_VERSION = "r2_p6_w06-v1.0"
DEFAULT_EIG_TOL = -1e-9
DEFAULT_EQ_TOL = 1e-8
DEFAULT_GAP_TOL = 1e-7
DEFAULT_SYM_TOL = 1e-10
DEFAULT_OBJ_TOL = 1e-7
DEFAULT_SCALE_WARN = 1e4

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)


def _to_array(obj: Any, name: str, *, allow_complex: bool = True) -> np.ndarray:
    """Convert JSON nested list or ndarray to float64/complex128 array."""
    if isinstance(obj, np.ndarray):
        arr = obj
    else:
        try:
            arr = np.asarray(obj)
        except Exception as exc:  # noqa: BLE001
            raise ValueError(f"{name}: cannot convert to ndarray: {exc}") from exc
    if arr.dtype == object:
        # Handle JSON-encoded complex pairs {"re": ..., "im": ...} if present.
        raise ValueError(f"{name}: ragged or object-dtype array is not supported")
    if np.iscomplexobj(arr):
        if not allow_complex:
            raise ValueError(f"{name}: expected real array, got complex")
        arr = arr.astype(np.complex128, copy=False)
    else:
        try:
            arr = arr.astype(np.float64, copy=False)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name}: non-numeric dtype {arr.dtype}") from exc
    return arr


def _check_finite(arr: np.ndarray, name: str, errors: list[str]) -> bool:
    if not np.all(np.isfinite(arr)):
        bad = int(np.sum(~np.isfinite(arr)))
        errors.append(f"{name}: contains {bad} non-finite (NaN/Inf) entries")
        return False
    return True


def _frobenius_inner(a: np.ndarray, b: np.ndarray) -> float:
    """Real Frobenius inner product Re(Tr(A^H B))."""
    if np.iscomplexobj(a) or np.iscomplexobj(b):
        return float(np.real(np.vdot(a, b)))
    return float(np.sum(a * b))


def _matrix_stats(
    mat: np.ndarray,
    label: str,
    *,
    sym_tol: float,
    eig_tol: float,
    errors: list[str],
) -> dict[str, Any]:
    """Audit one square matrix block for finiteness, Hermiticity, eigvalsh, Cholesky, conditioning."""
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1] or mat.shape[0] == 0:
        errors.append(f"{label}: expected non-empty square 2D matrix, got shape {mat.shape}")
        return {"label": label, "valid_shape": False}

    n = int(mat.shape[0])
    if not _check_finite(mat, label, errors):
        return {"label": label, "shape": [n, n], "finite": False}

    skew = 0.5 * (mat - mat.conj().T)
    sym = 0.5 * (mat + mat.conj().T)
    asym_max = float(np.max(np.abs(skew))) * 2.0  # max |M - M^H|
    asym_op = float(np.linalg.norm(skew, ord=2))

    # Exact dense Hermitian eigendecomposition (NOT iterative eigsh).
    eigs = np.linalg.eigvalsh(sym)
    min_eig = float(eigs[0])
    max_eig = float(eigs[-1])
    op_norm = float(max(abs(min_eig), abs(max_eig)))
    abs_eigs = np.abs(eigs)
    min_abs_eig = float(np.min(abs_eigs))
    cond = float(op_norm / min_abs_eig) if min_abs_eig > 0.0 else float("inf")
    min_eig_weyl_adj = min_eig - asym_op
    min_eig_rel = min_eig / max(1.0, op_norm)

    # Independent shifted Cholesky check at shift = max(0, -eig_tol).
    shift = max(0.0, -eig_tol)
    chol_shift_ok = False
    try:
        eye = np.eye(n, dtype=sym.dtype)
        # Small extra 1e-15 guard only if shift == 0 and matrix is strictly PSD;
        # here we test the exact Gate shift directly.
        np.linalg.cholesky(sym + shift * eye)
        chol_shift_ok = True
    except np.linalg.LinAlgError:
        chol_shift_ok = False

    nz = np.abs(mat)
    max_abs_entry = float(np.max(nz)) if nz.size > 0 else 0.0
    zero_floor = max(1e-15, 1e-12 * max_abs_entry)
    nz_sig = nz[nz > zero_floor]
    min_nz_entry = float(np.min(nz_sig)) if nz_sig.size > 0 else 0.0
    dyn_range = float(max_abs_entry / min_nz_entry) if min_nz_entry > 0.0 else 0.0

    # For PSD verification, require exact sym_tol and min_eig >= eig_tol.
    # Notice we never rely on UPLO='L' silently discarding asymmetry!
    return {
        "label": label,
        "shape": [n, n],
        "finite": True,
        "asymmetry_max": asym_max,
        "asymmetry_op_norm": asym_op,
        "sym_ok": asym_max <= sym_tol,
        "min_eig": min_eig,
        "max_eig": max_eig,
        "min_eig_weyl_adj": min_eig_weyl_adj,
        "min_eig_rel": min_eig_rel,
        "op_norm": op_norm,
        "cond": cond,
        "cholesky_shifted_ok": chol_shift_ok,
        "cholesky_shift": shift,
        "max_abs_entry": max_abs_entry,
        "min_nonzero_abs_entry": min_nz_entry,
        "entry_dynamic_range": dyn_range,
        "psd_ok": (asym_max <= sym_tol) and (min_eig >= eig_tol) and (min_eig_weyl_adj >= eig_tol),
    }


def _exact_fraction_ldlt_psd(rows: list[list[str | int]]) -> dict[str, Any]:
    """Exact rational LDL^T / Sylvester PSD check using fractions.Fraction.

    Handles positive semidefinite matrices with zero pivots (requires the
    entire corresponding remaining row/column to be identically zero when a
    diagonal pivot hits 0).
    """
    n = len(rows)
    if n == 0 or any(len(r) != n for r in rows):
        return {"ok": False, "error": "expected non-empty square rational matrix"}
    a = [[Fraction(x) for x in r] for r in rows]
    for i in range(n):
        for j in range(i + 1, n):
            if a[i][j] != a[j][i]:
                return {
                    "ok": False,
                    "symmetric": False,
                    "error": f"asymmetry at ({i},{j}): {a[i][j]} != {a[j][i]}",
                }
    pivots: list[str] = []
    min_pivot: Fraction | None = None
    for k in range(n):
        # Find pivot row >= k with nonzero diagonal (symmetric pivoting).
        piv = a[k][k]
        if piv == 0:
            # Find any j > k with a[j][j] > 0; if none, check all off-diagonals are 0.
            swap_j = None
            for j in range(k + 1, n):
                if a[j][j] < 0:
                    return {
                        "ok": False,
                        "symmetric": True,
                        "min_pivot": str(a[j][j]),
                        "pivots": pivots + [str(a[j][j])],
                    }
                if a[j][j] > 0:
                    swap_j = j
                    break
            if swap_j is None:
                for i in range(k, n):
                    for j in range(k, n):
                        if a[i][j] != 0:
                            # Indefinite 2x2 block [[0, c], [c, 0]] with c != 0.
                            return {
                                "ok": False,
                                "symmetric": True,
                                "error": f"nonzero off-diagonal {a[i][j]} with zero remaining diagonal",
                                "pivots": pivots,
                            }
                pivots.extend(["0"] * (n - k))
                if min_pivot is None or Fraction(0) < min_pivot:
                    min_pivot = Fraction(0)
                break
            # Symmetric swap k <-> swap_j
            a[k], a[swap_j] = a[swap_j], a[k]
            for i in range(n):
                a[i][k], a[i][swap_j] = a[i][swap_j], a[i][k]
            piv = a[k][k]

        if piv < 0:
            return {
                "ok": False,
                "symmetric": True,
                "min_pivot": str(piv),
                "pivots": pivots + [str(piv)],
            }
        pivots.append(str(piv))
        if min_pivot is None or piv < min_pivot:
            min_pivot = piv
        for i in range(k + 1, n):
            factor = a[i][k] / piv
            if factor == 0:
                continue
            for j in range(i, n):
                a[i][j] -= factor * a[k][j]
                a[j][i] = a[i][j]
    return {
        "ok": True,
        "symmetric": True,
        "min_pivot": str(min_pivot) if min_pivot is not None else "0",
        "pivots": pivots,
    }


def _reconstruct_dual_slack(
    sense: str,
    y: np.ndarray,
    cost_k: np.ndarray,
    a_k_list: list[np.ndarray],
) -> np.ndarray:
    """Compute exact affine dual slack S_k(y) from multipliers y."""
    lin_comb = np.zeros_like(cost_k, dtype=np.result_type(cost_k, y, *(a_k_list or [0.0])))
    for i, a_ik in enumerate(a_k_list):
        lin_comb = lin_comb + y[i] * a_ik
    if sense == "min":
        return cost_k - lin_comb
    return lin_comb - cost_k


def _normalize_constraints(
    constraint_matrices: Any,
    n_blocks: int,
    m_eq: int,
    errors: list[str],
) -> list[list[np.ndarray]] | None:
    """Normalize constraint_matrices to shape [m_eq][n_blocks] of ndarrays.

    Accepts either:
      - list of length m_eq, each a list of n_blocks matrices: A[i][k]
      - dict with key "by_block": list of n_blocks, each a list of m_eq matrices
    """
    if constraint_matrices is None:
        return None
    if isinstance(constraint_matrices, dict) and "by_block" in constraint_matrices:
        by_block = constraint_matrices["by_block"]
        if len(by_block) != n_blocks:
            errors.append(f"constraint_matrices.by_block: expected {n_blocks} blocks, got {len(by_block)}")
            return None
        out: list[list[np.ndarray]] = [[] for _ in range(m_eq)]
        for k, block_mats in enumerate(by_block):
            if len(block_mats) != m_eq:
                errors.append(f"constraint_matrices.by_block[{k}]: expected {m_eq} matrices, got {len(block_mats)}")
                return None
            for i, mat in enumerate(block_mats):
                arr = _to_array(mat, f"A[{i}][{k}]")
                if not _check_finite(arr, f"A[{i}][{k}]", errors):
                    return None
                out[i].append(arr)
        return out

    if not isinstance(constraint_matrices, list) or len(constraint_matrices) != m_eq:
        got = len(constraint_matrices) if isinstance(constraint_matrices, list) else type(constraint_matrices).__name__
        errors.append(f"constraint_matrices: expected list of length m={m_eq}, got {got}")
        return None
    out = []
    for i, row in enumerate(constraint_matrices):
        if not isinstance(row, list) or len(row) != n_blocks:
            got = len(row) if isinstance(row, list) else type(row).__name__
            errors.append(f"constraint_matrices[{i}]: expected {n_blocks} blocks, got {got}")
            return None
        row_arrs = []
        for k, mat in enumerate(row):
            arr = _to_array(mat, f"A[{i}][{k}]")
            if not _check_finite(arr, f"A[{i}][{k}]", errors):
                return None
            row_arrs.append(arr)
        out.append(row_arrs)
    return out


def verify_sdp_certificate(
    payload: dict[str, Any],
    *,
    eig_tol: float = DEFAULT_EIG_TOL,
    eq_tol: float = DEFAULT_EQ_TOL,
    gap_tol: float = DEFAULT_GAP_TOL,
    sym_tol: float = DEFAULT_SYM_TOL,
    obj_tol: float = DEFAULT_OBJ_TOL,
    require_primal_dual: bool = False,
) -> dict[str, Any]:
    """Verify an SDP dual (and optional primal) certificate without trusting solver status.

    Args:
        payload: Dictionary containing any combination of:
            - sense: "min" or "max" (default "min")
            - dual_blocks: list of square symmetric/Hermitian matrix blocks Z_k
            - y: 1D array of equality multipliers (length m)
            - b: 1D array of affine RHS values (length m)
            - cost_blocks: list of C_k matrices matching dual_blocks
            - constraint_matrices: A[i][k] (length m x n_blocks) or {"by_block": A[k][i]}
            - primal_blocks: optional list of primal PSD blocks X_k
            - primal_obj, dual_obj: optional claimed scalars (cross-checked against recomputed!)
            - linear_cost, linear_A, linear_x, linear_slack: optional nonnegative LP block
            - affine_equalities: optional extra [{name, lhs, rhs} | {name, A, x, b}]
            - exact_blocks: optional rational matrices (list of list of str/int) for Fraction LDL^T
            - solver / solver_status: IGNORED metadata (recorded as untrusted only)
        eig_tol: Minimum acceptable dual (and primal) eigenvalue (default -1e-9).
        eq_tol: Maximum acceptable infinity-norm affine equality / stationarity residual (default 1e-8).
        gap_tol: Maximum acceptable duality gap and weak-duality violation (default 1e-7).
        sym_tol: Maximum acceptable |M - M^H|_max asymmetry (default 1e-10).
        obj_tol: Maximum acceptable discrepancy between claimed and recomputed objectives (default 1e-7).
        require_primal_dual: If True, reject certificates lacking computable primal AND dual objectives.

    Returns:
        Structured report dictionary including Gate v8-compatible `solver_receipt`
        fields (`min_dual_eig`, `max_eq_residual`, `duality_gap`), full per-block
        diagnostics, scale warnings, failure reasons, and `verified: bool`.
    """
    errors: list[str] = []
    warnings: list[str] = []
    untrusted_meta = {
        "claimed_solver": payload.get("solver"),
        "claimed_solver_status": payload.get("solver_status", payload.get("status")),
        "status_string_ignored": True,
    }

    sense = str(payload.get("sense", "min")).strip().lower()
    if sense not in {"min", "max"}:
        errors.append(f"invalid sense={sense!r}; expected 'min' or 'max'")
        sense = "min"

    # Extract multiplier vector y and RHS b if supplied.
    y: np.ndarray | None = None
    b: np.ndarray | None = None
    m_eq: int | None = None
    if payload.get("y") is not None:
        try:
            y = _to_array(payload["y"], "y", allow_complex=False).reshape(-1)
            if _check_finite(y, "y", errors):
                m_eq = int(y.shape[0])
        except ValueError as exc:
            errors.append(str(exc))
    if payload.get("b") is not None:
        try:
            b = _to_array(payload["b"], "b", allow_complex=False).reshape(-1)
            if _check_finite(b, "b", errors):
                if m_eq is None:
                    m_eq = int(b.shape[0])
                elif int(b.shape[0]) != m_eq:
                    errors.append(f"shape mismatch: len(y)={m_eq} != len(b)={b.shape[0]}")
        except ValueError as exc:
            errors.append(str(exc))

    # Extract matrix blocks.
    dual_raw = payload.get("dual_blocks")
    primal_raw = payload.get("primal_blocks")
    cost_raw = payload.get("cost_blocks")

    dual_blocks: list[np.ndarray] | None = None
    primal_blocks: list[np.ndarray] | None = None
    cost_blocks: list[np.ndarray] | None = None

    for key_name, raw, target in (
        ("dual_blocks", dual_raw, "dual"),
        ("primal_blocks", primal_raw, "primal"),
        ("cost_blocks", cost_raw, "cost"),
    ):
        if raw is None:
            continue
        if not isinstance(raw, list):
            errors.append(f"{key_name}: expected list of square matrices")
            continue
        parsed: list[np.ndarray] = []
        for idx, mat in enumerate(raw):
            try:
                parsed.append(_to_array(mat, f"{key_name}[{idx}]"))
            except ValueError as exc:
                errors.append(str(exc))
        if len(parsed) == len(raw):
            if target == "dual":
                dual_blocks = parsed
            elif target == "primal":
                primal_blocks = parsed
            else:
                cost_blocks = parsed

    # Infer number of blocks consistently.
    block_counts = {
        name: len(lst)
        for name, lst in (("dual_blocks", dual_blocks), ("primal_blocks", primal_blocks), ("cost_blocks", cost_blocks))
        if lst is not None
    }
    if len(set(block_counts.values())) > 1:
        errors.append(f"block count mismatch: {block_counts}")
    n_blocks = next(iter(block_counts.values()), 0)

    # Constraint matrices A[i][k].
    constraints: list[list[np.ndarray]] | None = None
    if payload.get("constraint_matrices") is not None:
        if m_eq is None:
            errors.append("constraint_matrices provided without y or b to define m")
        elif n_blocks == 0:
            # Allow linear-only constraint check if linear_A is present.
            if payload.get("linear_A") is None:
                errors.append("constraint_matrices provided with zero matrix blocks")
        else:
            try:
                constraints = _normalize_constraints(payload["constraint_matrices"], n_blocks, m_eq, errors)
            except ValueError as exc:
                errors.append(str(exc))

    # Optional linear (nonnegative) block.
    c_lin: np.ndarray | None = None
    a_lin: np.ndarray | None = None
    x_lin: np.ndarray | None = None
    s_lin: np.ndarray | None = None
    for lkey, setter in (
        ("linear_cost", "c"),
        ("linear_A", "a"),
        ("linear_x", "x"),
        ("linear_slack", "s"),
    ):
        if payload.get(lkey) is None:
            continue
        try:
            arr = _to_array(payload[lkey], lkey, allow_complex=False)
            if lkey != "linear_A":
                arr = arr.reshape(-1)
            if _check_finite(arr, lkey, errors):
                if setter == "c":
                    c_lin = arr
                elif setter == "a":
                    a_lin = arr
                elif setter == "x":
                    x_lin = arr
                else:
                    s_lin = arr
        except ValueError as exc:
            errors.append(str(exc))

    if a_lin is not None and m_eq is not None and (a_lin.ndim != 2 or a_lin.shape[0] != m_eq):
        errors.append(f"linear_A: expected 2D shape ({m_eq}, n_lin), got {a_lin.shape}")
    if a_lin is not None and c_lin is not None and a_lin.ndim == 2 and c_lin.shape[0] != a_lin.shape[1]:
        errors.append(f"linear_cost length {c_lin.shape[0]} != linear_A cols {a_lin.shape[1]}")
    if a_lin is not None and x_lin is not None and a_lin.ndim == 2 and x_lin.shape[0] != a_lin.shape[1]:
        errors.append(f"linear_x length {x_lin.shape[0]} != linear_A cols {a_lin.shape[1]}")
    if a_lin is not None and s_lin is not None and a_lin.ndim == 2 and s_lin.shape[0] != a_lin.shape[1]:
        errors.append(f"linear_slack length {s_lin.shape[0]} != linear_A cols {a_lin.shape[1]}")

    # Validate shape compatibility across cost, dual, primal, constraints.
    if dual_blocks is not None and cost_blocks is not None and len(dual_blocks) == len(cost_blocks):
        for k, (d_k, c_k) in enumerate(zip(dual_blocks, cost_blocks)):
            if d_k.shape != c_k.shape:
                errors.append(f"block {k}: dual shape {d_k.shape} != cost shape {c_k.shape}")
    if primal_blocks is not None and cost_blocks is not None and len(primal_blocks) == len(cost_blocks):
        for k, (x_k, c_k) in enumerate(zip(primal_blocks, cost_blocks)):
            if x_k.shape != c_k.shape:
                errors.append(f"block {k}: primal shape {x_k.shape} != cost shape {c_k.shape}")
    if constraints is not None:
        ref_list = cost_blocks if cost_blocks is not None else (dual_blocks if dual_blocks is not None else primal_blocks)
        if ref_list is not None:
            for i in range(len(constraints)):
                for k, a_ik in enumerate(constraints[i]):
                    if a_ik.shape != ref_list[k].shape:
                        errors.append(f"A[{i}][{k}] shape {a_ik.shape} != block {k} shape {ref_list[k].shape}")

    # 1. Audit supplied dual blocks (and reconstructed S_k(y) if C_k, A, y are given).
    dual_block_reports: list[dict[str, Any]] = []
    recon_block_reports: list[dict[str, Any]] = []
    stationarity_residuals: list[dict[str, Any]] = []

    if dual_blocks is not None:
        for k, z_k in enumerate(dual_blocks):
            dual_block_reports.append(
                _matrix_stats(z_k, f"dual_block_{k}", sym_tol=sym_tol, eig_tol=eig_tol, errors=errors)
            )

    if cost_blocks is not None and constraints is not None and y is not None and len(cost_blocks) == n_blocks:
        for k, c_k in enumerate(cost_blocks):
            a_k_list = [constraints[i][k] for i in range(len(constraints))]
            if any(a_ik.shape != c_k.shape for a_ik in a_k_list):
                continue
            s_k = _reconstruct_dual_slack(sense, y, c_k, a_k_list)
            recon_block_reports.append(
                _matrix_stats(s_k, f"reconstructed_dual_slack_{k}", sym_tol=sym_tol, eig_tol=eig_tol, errors=errors)
            )
            if dual_blocks is not None and k < len(dual_blocks) and dual_blocks[k].shape == s_k.shape:
                diff = dual_blocks[k] - s_k
                if np.all(np.isfinite(diff)):
                    r_max = float(np.max(np.abs(diff)))
                    r_fro = float(np.linalg.norm(diff, ord="fro"))
                    r_op = float(np.linalg.norm(diff, ord=2))
                    scale_k = max(1.0, float(np.max(np.abs(c_k))), float(np.max(np.abs(s_k))))
                    stationarity_residuals.append(
                        {
                            "block": k,
                            "max_abs": r_max,
                            "fro": r_fro,
                            "op_norm": r_op,
                            "rel_max": r_max / scale_k,
                            "ok": r_max <= eq_tol,
                        }
                    )
                else:
                    errors.append(f"stationarity block {k}: non-finite difference")

    # 2. Audit primal blocks (optional).
    primal_block_reports: list[dict[str, Any]] = []
    if primal_blocks is not None:
        for k, x_k in enumerate(primal_blocks):
            primal_block_reports.append(
                _matrix_stats(x_k, f"primal_block_{k}", sym_tol=sym_tol, eig_tol=eig_tol, errors=errors)
            )

    # 3. Audit affine equality residuals: A(X) + A_lin x = b.
    primal_eq_residual: dict[str, Any] | None = None
    if b is not None and (
        (primal_blocks is not None and constraints is not None)
        or (x_lin is not None and a_lin is not None)
    ):
        lhs = np.zeros_like(b, dtype=np.float64)
        can_eval = True
        if primal_blocks is not None and constraints is not None:
            for i in range(len(b)):
                val = 0.0
                for k, x_k in enumerate(primal_blocks):
                    a_ik = constraints[i][k]
                    if x_k.shape != a_ik.shape or not np.all(np.isfinite(x_k)):
                        can_eval = False
                        break
                    val += _frobenius_inner(a_ik, x_k)
                lhs[i] += val
        if x_lin is not None and a_lin is not None and a_lin.shape == (len(b), len(x_lin)):
            lhs += a_lin @ x_lin
        elif x_lin is not None or a_lin is not None:
            can_eval = False
        if can_eval and np.all(np.isfinite(lhs)):
            r = lhs - b
            r_inf = float(np.max(np.abs(r))) if r.size > 0 else 0.0
            r_l2 = float(np.linalg.norm(r)) if r.size > 0 else 0.0
            b_inf = float(np.max(np.abs(b))) if b.size > 0 else 0.0
            primal_eq_residual = {
                "max_abs": r_inf,
                "l2": r_l2,
                "b_inf": b_inf,
                "rel_max": r_inf / max(1.0, b_inf),
                "ok": r_inf <= eq_tol,
            }

    # 4. Audit linear nonnegative block if present.
    linear_report: dict[str, Any] | None = None
    if any(v is not None for v in (c_lin, a_lin, x_lin, s_lin)):
        lrep: dict[str, Any] = {}
        if x_lin is not None:
            lrep["min_primal_x"] = float(np.min(x_lin)) if x_lin.size > 0 else 0.0
            lrep["primal_x_nonneg_ok"] = lrep["min_primal_x"] >= eig_tol
        if c_lin is not None and a_lin is not None and y is not None and a_lin.shape == (len(y), len(c_lin)):
            s_recon = (c_lin - a_lin.T @ y) if sense == "min" else (a_lin.T @ y - c_lin)
            lrep["min_recon_dual_slack"] = float(np.min(s_recon)) if s_recon.size > 0 else 0.0
            lrep["recon_dual_slack_ok"] = lrep["min_recon_dual_slack"] >= eig_tol
            if s_lin is not None and s_lin.shape == s_recon.shape:
                s_diff = float(np.max(np.abs(s_lin - s_recon)))
                lrep["linear_stationarity_max"] = s_diff
                lrep["linear_stationarity_ok"] = s_diff <= eq_tol
        if s_lin is not None:
            lrep["min_dual_slack"] = float(np.min(s_lin)) if s_lin.size > 0 else 0.0
            lrep["dual_slack_ok"] = lrep["min_dual_slack"] >= eig_tol
        linear_report = lrep

    # 5. Audit generic extra affine equalities.
    extra_eq_reports: list[dict[str, Any]] = []
    extra_raw = payload.get("affine_equalities")
    if isinstance(extra_raw, list):
        for idx, item in enumerate(extra_raw):
            name = str(item.get("name", f"affine_eq_{idx}"))
            try:
                if "lhs" in item and "rhs" in item:
                    lhs_arr = _to_array(item["lhs"], f"{name}.lhs")
                    rhs_arr = _to_array(item["rhs"], f"{name}.rhs")
                elif "A" in item and "x" in item and "b" in item:
                    a_e = _to_array(item["A"], f"{name}.A")
                    x_e = _to_array(item["x"], f"{name}.x")
                    rhs_arr = _to_array(item["b"], f"{name}.b")
                    lhs_arr = a_e @ x_e
                else:
                    errors.append(f"{name}: expected (lhs, rhs) or (A, x, b)")
                    continue
                if lhs_arr.shape != rhs_arr.shape:
                    errors.append(f"{name}: shape mismatch {lhs_arr.shape} vs {rhs_arr.shape}")
                    continue
                if not (_check_finite(lhs_arr, f"{name}.lhs", errors) and _check_finite(rhs_arr, f"{name}.rhs", errors)):
                    continue
                diff = lhs_arr - rhs_arr
                r_inf = float(np.max(np.abs(diff))) if diff.size > 0 else 0.0
                r_l2 = float(np.linalg.norm(diff)) if diff.size > 0 else 0.0
                scale = max(1.0, float(np.max(np.abs(rhs_arr))) if rhs_arr.size > 0 else 0.0)
                extra_eq_reports.append(
                    {
                        "name": name,
                        "max_abs": r_inf,
                        "l2": r_l2,
                        "rel_max": r_inf / scale,
                        "ok": r_inf <= eq_tol,
                    }
                )
            except ValueError as exc:
                errors.append(str(exc))

    # 6. Optional exact rational Fraction LDL^T verification.
    exact_reports: list[dict[str, Any]] = []
    if isinstance(payload.get("exact_blocks"), list):
        for idx, mat_rows in enumerate(payload["exact_blocks"]):
            rep = _exact_fraction_ldlt_psd(mat_rows)
            rep["block"] = idx
            exact_reports.append(rep)

    # 7. Recompute objectives independently and check duality gap & mismatches.
    recomputed_primal_obj: float | None = None
    recomputed_dual_obj: float | None = None
    if (primal_blocks is not None and cost_blocks is not None and len(primal_blocks) == len(cost_blocks)) or (
        x_lin is not None and c_lin is not None and x_lin.shape == c_lin.shape
    ):
        p_val = 0.0
        p_ok = True
        if primal_blocks is not None and cost_blocks is not None:
            for x_k, c_k in zip(primal_blocks, cost_blocks):
                if x_k.shape != c_k.shape or not (np.all(np.isfinite(x_k)) and np.all(np.isfinite(c_k))):
                    p_ok = False
                    break
                p_val += _frobenius_inner(c_k, x_k)
        if x_lin is not None and c_lin is not None and x_lin.shape == c_lin.shape:
            p_val += float(np.dot(c_lin, x_lin))
        if p_ok and math.isfinite(p_val):
            recomputed_primal_obj = p_val

    if b is not None and y is not None and b.shape == y.shape and np.all(np.isfinite(b)) and np.all(np.isfinite(y)):
        d_val = float(np.dot(b, y))
        if math.isfinite(d_val):
            recomputed_dual_obj = d_val

    claimed_primal_obj = payload.get("primal_obj")
    claimed_dual_obj = payload.get("dual_obj")
    obj_mismatches: dict[str, float] = {}
    if claimed_primal_obj is not None:
        if not isinstance(claimed_primal_obj, (int, float)) or isinstance(claimed_primal_obj, bool) or not math.isfinite(float(claimed_primal_obj)):
            errors.append(f"claimed primal_obj is non-finite or invalid: {claimed_primal_obj!r}")
        elif recomputed_primal_obj is not None:
            obj_mismatches["primal_obj_mismatch"] = abs(float(claimed_primal_obj) - recomputed_primal_obj)
    if claimed_dual_obj is not None:
        if not isinstance(claimed_dual_obj, (int, float)) or isinstance(claimed_dual_obj, bool) or not math.isfinite(float(claimed_dual_obj)):
            errors.append(f"claimed dual_obj is non-finite or invalid: {claimed_dual_obj!r}")
        elif recomputed_dual_obj is not None:
            obj_mismatches["dual_obj_mismatch"] = abs(float(claimed_dual_obj) - recomputed_dual_obj)

    eff_primal_obj = recomputed_primal_obj if recomputed_primal_obj is not None else (
        float(claimed_primal_obj) if isinstance(claimed_primal_obj, (int, float)) and not isinstance(claimed_primal_obj, bool) and math.isfinite(float(claimed_primal_obj)) else None
    )
    eff_dual_obj = recomputed_dual_obj if recomputed_dual_obj is not None else (
        float(claimed_dual_obj) if isinstance(claimed_dual_obj, (int, float)) and not isinstance(claimed_dual_obj, bool) and math.isfinite(float(claimed_dual_obj)) else None
    )

    duality_gap: float | None = None
    signed_gap: float | None = None
    weak_duality_violation: float | None = None
    rel_gap: float | None = None
    if eff_primal_obj is not None and eff_dual_obj is not None:
        signed_gap = (eff_primal_obj - eff_dual_obj) if sense == "min" else (eff_dual_obj - eff_primal_obj)
        weak_duality_violation = max(0.0, -signed_gap)
        duality_gap = abs(signed_gap)
        rel_gap = duality_gap / max(1.0, abs(eff_primal_obj), abs(eff_dual_obj))

    # 8. Aggregate worst-case metrics across all blocks and constraints.
    all_dual_eigs = [
        r["min_eig"]
        for r in (dual_block_reports + recon_block_reports)
        if r.get("finite") and "min_eig" in r
    ]
    all_dual_eigs_weyl = [
        r["min_eig_weyl_adj"]
        for r in (dual_block_reports + recon_block_reports)
        if r.get("finite") and "min_eig_weyl_adj" in r
    ]
    all_dual_eigs_rel = [
        r["min_eig_rel"]
        for r in (dual_block_reports + recon_block_reports)
        if r.get("finite") and "min_eig_rel" in r
    ]
    if linear_report:
        if "min_dual_slack" in linear_report:
            all_dual_eigs.append(linear_report["min_dual_slack"])
            all_dual_eigs_weyl.append(linear_report["min_dual_slack"])
        if "min_recon_dual_slack" in linear_report:
            all_dual_eigs.append(linear_report["min_recon_dual_slack"])
            all_dual_eigs_weyl.append(linear_report["min_recon_dual_slack"])

    min_dual_eig = min(all_dual_eigs) if all_dual_eigs else None
    min_dual_eig_weyl_adj = min(all_dual_eigs_weyl) if all_dual_eigs_weyl else None
    min_dual_eig_rel = min(all_dual_eigs_rel) if all_dual_eigs_rel else None

    all_primal_eigs = [r["min_eig"] for r in primal_block_reports if r.get("finite") and "min_eig" in r]
    if linear_report and "min_primal_x" in linear_report:
        all_primal_eigs.append(linear_report["min_primal_x"])
    min_primal_eig = min(all_primal_eigs) if all_primal_eigs else None

    eq_candidates: list[float] = []
    if primal_eq_residual is not None:
        eq_candidates.append(primal_eq_residual["max_abs"])
    eq_candidates.extend(r["max_abs"] for r in stationarity_residuals)
    if linear_report and "linear_stationarity_max" in linear_report:
        eq_candidates.append(linear_report["linear_stationarity_max"])
    eq_candidates.extend(r["max_abs"] for r in extra_eq_reports)
    max_eq_residual = max(eq_candidates) if eq_candidates else None

    max_asymmetry = max(
        (r["asymmetry_max"] for r in (dual_block_reports + recon_block_reports + primal_block_reports) if "asymmetry_max" in r),
        default=0.0,
    )
    max_dyn_range = max(
        (r["entry_dynamic_range"] for r in (dual_block_reports + recon_block_reports + primal_block_reports) if "entry_dynamic_range" in r),
        default=0.0,
    )
    max_cond = max(
        (r["cond"] for r in (dual_block_reports + recon_block_reports + primal_block_reports) if "cond" in r and math.isfinite(r["cond"])),
        default=0.0,
    )
    if max_dyn_range >= DEFAULT_SCALE_WARN:
        warnings.append(
            f"high entry dynamic range ({max_dyn_range:.3e} >= {DEFAULT_SCALE_WARN:.0e}); inspect relative eigenvalue/residual metrics (cf. p6_w03 scale-disparity trap)"
        )

    # 9. Evaluate independent pass/fail checks (ZERO reference to solver status string!).
    checks: dict[str, bool] = {}
    checks["no_structural_errors"] = len(errors) == 0
    checks["has_dual_psd_check"] = (min_dual_eig is not None) or len(exact_reports) > 0
    if min_dual_eig is not None:
        checks["dual_eig_ge_tol"] = min_dual_eig >= eig_tol
        checks["dual_eig_weyl_adj_ge_tol"] = (min_dual_eig_weyl_adj is not None) and (min_dual_eig_weyl_adj >= eig_tol)
    if dual_block_reports or recon_block_reports:
        checks["dual_blocks_symmetric"] = all(r.get("sym_ok", False) for r in (dual_block_reports + recon_block_reports))
        checks["dual_blocks_cholesky_shifted"] = all(
            r.get("cholesky_shifted_ok", False) for r in (dual_block_reports + recon_block_reports)
        )
    if primal_block_reports:
        checks["primal_blocks_symmetric"] = all(r.get("sym_ok", False) for r in primal_block_reports)
        checks["primal_eig_ge_tol"] = (min_primal_eig is not None) and (min_primal_eig >= eig_tol)
        checks["primal_blocks_cholesky_shifted"] = all(r.get("cholesky_shifted_ok", False) for r in primal_block_reports)
    if linear_report and "min_primal_x" in linear_report:
        checks["linear_primal_nonneg"] = linear_report["primal_x_nonneg_ok"]
    if max_eq_residual is not None:
        checks["eq_residual_le_tol"] = max_eq_residual <= eq_tol
    if obj_mismatches:
        checks["objective_claims_match_recomputed"] = all(v <= obj_tol for v in obj_mismatches.values())
    if require_primal_dual:
        checks["primal_and_dual_objectives_present"] = (eff_primal_obj is not None) and (eff_dual_obj is not None)
    if duality_gap is not None:
        checks["duality_gap_le_tol"] = duality_gap <= gap_tol
        checks["weak_duality_ok"] = (weak_duality_violation is not None) and (weak_duality_violation <= gap_tol)
    if exact_reports:
        checks["exact_rational_ldlt_psd"] = all(r.get("ok", False) for r in exact_reports)

    # Note: we intentionally DO NOT add untrusted_meta["claimed_solver_status"] to checks!
    verified = len(errors) == 0 and all(checks.values()) and len(checks) > 0

    return {
        "verifier_version": VERIFIER_VERSION,
        "verified": verified,
        "sense": sense,
        "untrusted_metadata": untrusted_meta,
        "tolerances": {
            "eig_tol": eig_tol,
            "eq_tol": eq_tol,
            "gap_tol": gap_tol,
            "sym_tol": sym_tol,
            "obj_tol": obj_tol,
        },
        "checks": checks,
        "failed_checks": [k for k, v in checks.items() if not v],
        "errors": errors,
        "warnings": warnings,
        "summary": {
            "min_dual_eig": min_dual_eig,
            "min_dual_eig_weyl_adj": min_dual_eig_weyl_adj,
            "min_dual_eig_rel": min_dual_eig_rel,
            "min_primal_eig": min_primal_eig,
            "max_eq_residual": max_eq_residual,
            "max_asymmetry": max_asymmetry,
            "max_entry_dynamic_range": max_dyn_range,
            "max_cond": max_cond,
            "recomputed_primal_obj": recomputed_primal_obj,
            "recomputed_dual_obj": recomputed_dual_obj,
            "duality_gap": duality_gap,
            "signed_gap": signed_gap,
            "weak_duality_violation": weak_duality_violation,
            "rel_gap": rel_gap,
            "objective_mismatches": obj_mismatches,
        },
        # Gate v8-compatible receipt summary (status is verifier verdict, NEVER solver string).
        "gate_v8_receipt": {
            "solver": "CLARABEL",
            "status": "optimal" if verified else "rejected",
            "status_string_ignored": True,
            "min_dual_eig": min_dual_eig,
            "max_eq_residual": max_eq_residual,
            "duality_gap": duality_gap,
        },
        "dual_blocks": dual_block_reports,
        "reconstructed_dual_slacks": recon_block_reports,
        "stationarity_residuals": stationarity_residuals,
        "primal_blocks": primal_block_reports,
        "primal_eq_residual": primal_eq_residual,
        "linear_block": linear_report,
        "extra_affine_equalities": extra_eq_reports,
        "exact_rational_blocks": exact_reports,
    }


def _cycle_graph(n: int) -> tuple[int, list[tuple[int, int]]]:
    return n, [(i, (i + 1) % n) for i in range(n)]


def _strong_product(
    n1: int, e1: list[tuple[int, int]], n2: int, e2: list[tuple[int, int]]
) -> tuple[int, list[tuple[int, int]]]:
    adj1 = {frozenset(e) for e in e1}
    adj2 = {frozenset(e) for e in e2}
    edges: list[tuple[int, int]] = []
    for u1 in range(n1):
        for u2 in range(n2):
            u = u1 * n2 + u2
            for v1 in range(n1):
                for v2 in range(n2):
                    v = v1 * n2 + v2
                    if v <= u:
                        continue
                    same_or_adj1 = (u1 == v1) or (frozenset((u1, v1)) in adj1)
                    same_or_adj2 = (u2 == v2) or (frozenset((u2, v2)) in adj2)
                    if same_or_adj1 and same_or_adj2:
                        edges.append((u, v))
    return n1 * n2, edges


def _solve_lovasz_theta_payload(n: int, edges: list[tuple[int, int]], *, sense: str = "max") -> dict[str, Any]:
    """Solve Lovasz theta SDP with CLARABEL and package explicit matrices/multipliers.

    Primal (sense='max'):
        max <J, X>  s.t. Tr(X) = 1,  X_ij + X_ji = 0 for (i,j) in E,  X >= 0.
    Dual:
        min b^T y   s.t. S(y) = sum_i y_i A_i - J >= 0.
    """
    import cvxpy as cp

    m = 1 + len(edges)
    j_mat = np.ones((n, n), dtype=np.float64)
    a_mats: list[np.ndarray] = [np.eye(n, dtype=np.float64)]
    for u, v in edges:
        e_uv = np.zeros((n, n), dtype=np.float64)
        e_uv[u, v] = 1.0
        e_uv[v, u] = 1.0
        a_mats.append(e_uv)
    b = np.zeros(m, dtype=np.float64)
    b[0] = 1.0

    x = cp.Variable((n, n), symmetric=True)
    constraints = [x >> 0, cp.trace(x) == 1.0]
    for u, v in edges:
        constraints.append(x[u, v] + x[v, u] == 0.0)

    if sense == "max":
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(j_mat, x))), constraints)
        c_mat = j_mat
    else:
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(-j_mat, x))), constraints)
        c_mat = -j_mat

    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    x_val = np.asarray(x.value, dtype=np.float64)
    x_val = 0.5 * (x_val + x_val.T)
    y_val = np.array([float(constraints[i + 1].dual_value) for i in range(m)], dtype=np.float64)
    z_val = np.asarray(constraints[0].dual_value, dtype=np.float64)
    z_val = 0.5 * (z_val + z_val.T)

    # Note: verify exact sign of cvxpy equality duals by checking stationarity against S(y).
    # In cvxpy, Maximize(c^T x) s.t. a_i^T x = b_i has Lagrangian c^T x - y^T (Ax - b) + <Z, X>,
    # so dual slack is Z = sum y_i A_i - C (matches sense='max').
    # For Minimize(c^T x) s.t. a_i^T x = b_i, Lagrangian c^T x + y^T (Ax - b) - <Z, X>,
    # so flip y -> -y to match our C - sum y_i A_i convention.
    if sense == "min":
        y_val = -y_val

    return {
        "sense": sense,
        "solver": "CLARABEL",
        "solver_status": str(prob.status),
        "dual_blocks": [z_val.tolist()],
        "primal_blocks": [x_val.tolist()],
        "cost_blocks": [c_mat.tolist()],
        "constraint_matrices": [[a.tolist()] for a in a_mats],
        "y": y_val.tolist(),
        "b": b.tolist(),
        "primal_obj": float(prob.value),
        "dual_obj": float(np.dot(b, y_val)),
    }


def _solve_multiblock_c5_plus_c7() -> dict[str, Any]:
    """Solve simultaneous 2-block Lovasz theta(C5) + theta(C7) SDP with CLARABEL."""
    import cvxpy as cp

    n5, e5 = _cycle_graph(5)
    n7, e7 = _cycle_graph(7)
    x5 = cp.Variable((n5, n5), symmetric=True)
    x7 = cp.Variable((n7, n7), symmetric=True)
    j5 = np.ones((n5, n5), dtype=np.float64)
    j7 = np.ones((n7, n7), dtype=np.float64)
    z5_zero = np.zeros((n5, n5), dtype=np.float64)
    z7_zero = np.zeros((n7, n7), dtype=np.float64)

    cons = [x5 >> 0, x7 >> 0, cp.trace(x5) == 1.0, cp.trace(x7) == 1.0]
    a_rows: list[list[np.ndarray]] = [
        [np.eye(n5), z7_zero],
        [z5_zero, np.eye(n7)],
    ]
    for u, v in e5:
        cons.append(x5[u, v] + x5[v, u] == 0.0)
        e_uv = np.zeros((n5, n5), dtype=np.float64)
        e_uv[u, v] = e_uv[v, u] = 1.0
        a_rows.append([e_uv, z7_zero])
    for u, v in e7:
        cons.append(x7[u, v] + x7[v, u] == 0.0)
        e_uv = np.zeros((n7, n7), dtype=np.float64)
        e_uv[u, v] = e_uv[v, u] = 1.0
        a_rows.append([z5_zero, e_uv])

    b = np.zeros(len(a_rows), dtype=np.float64)
    b[0] = 1.0
    b[1] = 1.0

    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(j5, x5)) + cp.sum(cp.multiply(j7, x7))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)

    y_val = np.array([float(cons[i + 2].dual_value) for i in range(len(a_rows))], dtype=np.float64)
    return {
        "sense": "max",
        "solver": "CLARABEL",
        "solver_status": str(prob.status),
        "dual_blocks": [np.asarray(cons[0].dual_value).tolist(), np.asarray(cons[1].dual_value).tolist()],
        "primal_blocks": [np.asarray(x5.value).tolist(), np.asarray(x7.value).tolist()],
        "cost_blocks": [j5.tolist(), j7.tolist()],
        "constraint_matrices": [[m0.tolist(), m1.tolist()] for m0, m1 in a_rows],
        "y": y_val.tolist(),
        "b": b.tolist(),
        "primal_obj": float(prob.value),
        "dual_obj": float(np.dot(b, y_val)),
    }


def _solve_sdp_with_linear_block() -> dict[str, Any]:
    """Solve a small min-mode SDP + nonnegative linear variable block with CLARABEL.

    min  Tr(C X) + c_lin^T x
    s.t. Tr(X) + x_0 = 2
         X_01 + X_10 + x_1 = 0.5
         X >= 0, x >= 0
    """
    import cvxpy as cp

    c_mat = np.array([[2.0, 0.3], [0.3, 1.0]], dtype=np.float64)
    c_lin = np.array([1.5, 0.4], dtype=np.float64)
    a0 = np.eye(2, dtype=np.float64)
    a1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    a_lin = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    b = np.array([2.0, 0.5], dtype=np.float64)

    x_mat = cp.Variable((2, 2), symmetric=True)
    x_vec = cp.Variable(2)
    cons = [
        x_mat >> 0,
        x_vec >= 0,
        cp.trace(x_mat) + x_vec[0] == b[0],
        cp.sum(cp.multiply(a1, x_mat)) + x_vec[1] == b[1],
    ]
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(c_mat, x_mat)) + c_lin @ x_vec), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)

    # For Minimize, cvxpy dual_value for equality gives -y in our C - sum y_i A_i convention.
    y_val = np.array([-float(cons[2].dual_value), -float(cons[3].dual_value)], dtype=np.float64)
    z_val = np.asarray(cons[0].dual_value, dtype=np.float64)
    s_lin = np.asarray(cons[1].dual_value, dtype=np.float64)

    return {
        "sense": "min",
        "solver": "CLARABEL",
        "solver_status": str(prob.status),
        "dual_blocks": [z_val.tolist()],
        "primal_blocks": [np.asarray(x_mat.value).tolist()],
        "cost_blocks": [c_mat.tolist()],
        "constraint_matrices": [[a0.tolist()], [a1.tolist()]],
        "linear_cost": c_lin.tolist(),
        "linear_A": a_lin.tolist(),
        "linear_x": np.asarray(x_vec.value).tolist(),
        "linear_slack": s_lin.tolist(),
        "y": y_val.tolist(),
        "b": b.tolist(),
        "primal_obj": float(prob.value),
        "dual_obj": float(np.dot(b, y_val)),
    }


def _probe_scaled_infeasible_lmi() -> dict[str, Any]:
    """Probe CLARABEL and SCS on a strictly infeasible scaled LMI (p6_w03 pattern).

    Problem: min t s.t. diag(1.0, t) >= 0 and scale * t == scale * neg_val
    with scale = 1e-6 and neg_val = -2.5e-8 (strictly infeasible!).
    Both the PSD block AND the unscaled affine equality t == neg_val are passed
    to our verifier, ensuring fake 'optimal' statuses cannot slip through.
    """
    import cvxpy as cp

    scale = 1e-6
    neg_val = -2.5e-8
    raw_results: dict[str, Any] = {}
    for sname, sconst in (("CLARABEL", cp.CLARABEL), ("SCS", cp.SCS)):
        t = cp.Variable()
        cons = [cp.diag(cp.hstack([1.0, t])) >> 0, scale * t == scale * neg_val]
        prob = cp.Problem(cp.Minimize(t), cons)
        try:
            prob.solve(solver=sconst)
            status = str(prob.status)
            t_val = None if t.value is None else float(t.value)
        except Exception as exc:  # noqa: BLE001
            status = f"error:{type(exc).__name__}"
            t_val = None
        eval_t = neg_val if t_val is None else t_val
        mat_check = np.diag([1.0, eval_t])
        ver = verify_sdp_certificate(
            {
                "sense": "min",
                "solver": sname,
                "solver_status": status,
                "dual_blocks": [mat_check.tolist()],
                "affine_equalities": [
                    {"name": "unscaled_t_eq_neg_val", "lhs": [eval_t], "rhs": [neg_val]},
                ],
            }
        )
        raw_results[sname] = {
            "solver_reported_status": status,
            "t_value": t_val,
            "verifier_verified": ver["verified"],
            "verifier_min_dual_eig": ver["summary"]["min_dual_eig"],
            "verifier_max_eq_residual": ver["summary"]["max_eq_residual"],
            "verifier_failed_checks": ver["failed_checks"],
        }
    return raw_results


def _run_suite() -> dict[str, Any]:
    """Run all real-SDP and adversarial redteam verification tests."""
    import cvxpy as cp
    import clarabel
    import scipy

    started = time.monotonic()
    cases: list[dict[str, Any]] = []

    def record(name: str, expected_pass: bool, report: dict[str, Any], extra: dict[str, Any] | None = None) -> None:
        ok = (report["verified"] == expected_pass)
        entry: dict[str, Any] = {
            "case": name,
            "expected_verified": expected_pass,
            "actual_verified": report["verified"],
            "test_passed": ok,
            "failed_checks": report["failed_checks"],
            "min_dual_eig": report["summary"]["min_dual_eig"],
            "min_dual_eig_weyl_adj": report["summary"]["min_dual_eig_weyl_adj"],
            "max_eq_residual": report["summary"]["max_eq_residual"],
            "duality_gap": report["summary"]["duality_gap"],
            "max_asymmetry": report["summary"]["max_asymmetry"],
            "recomputed_primal_obj": report["summary"]["recomputed_primal_obj"],
            "recomputed_dual_obj": report["summary"]["recomputed_dual_obj"],
            "claimed_solver_status": report["untrusted_metadata"]["claimed_solver_status"],
            "status_string_ignored": report["untrusted_metadata"]["status_string_ignored"],
            "warnings": report["warnings"],
        }
        if extra:
            entry.update(extra)
        cases.append(entry)

    # Case 1: Real CLARABEL Lovasz theta(C7) SDP (max mode).
    c7_payload = _solve_lovasz_theta_payload(*_cycle_graph(7), sense="max")
    r1 = verify_sdp_certificate(c7_payload, require_primal_dual=True)
    record(
        "c7_lovasz_clarabel_max",
        True,
        r1,
        {
            "exact_vartheta_c7": VARTHETA_C7,
            "obj_abs_err": abs((r1["summary"]["recomputed_dual_obj"] or 0.0) - VARTHETA_C7),
        },
    )

    # Case 2: Real CLARABEL Lovasz theta(C7) SDP (min mode, negated objective).
    c7_min_payload = _solve_lovasz_theta_payload(*_cycle_graph(7), sense="min")
    r2 = verify_sdp_certificate(c7_min_payload, require_primal_dual=True)
    record("c7_lovasz_clarabel_min", True, r2)

    # Case 3: Multi-block C5 + C7 Lovasz SDP (2 PSD blocks simultaneously).
    mb_payload = _solve_multiblock_c5_plus_c7()
    r3 = verify_sdp_certificate(mb_payload, require_primal_dual=True)
    record(
        "multiblock_c5_plus_c7_clarabel",
        True,
        r3,
        {
            "exact_sum": SQRT5 + VARTHETA_C7,
            "obj_abs_err": abs((r3["summary"]["recomputed_dual_obj"] or 0.0) - (SQRT5 + VARTHETA_C7)),
        },
    )

    # Case 4: Real CLARABEL SDP + nonnegative linear variable block (min mode).
    lin_payload = _solve_sdp_with_linear_block()
    r4 = verify_sdp_certificate(lin_payload, require_primal_dual=True)
    record("sdp_plus_linear_block_clarabel", True, r4)

    # Case 5: Real CLARABEL 49x49 C7^2 Lovasz theta SDP (verifying theta(C7^2) = theta(C7)^2).
    c7sq_n, c7sq_e = _strong_product(*_cycle_graph(7), *_cycle_graph(7))
    t_sq = time.monotonic()
    c7sq_payload = _solve_lovasz_theta_payload(c7sq_n, c7sq_e, sense="max")
    r5 = verify_sdp_certificate(c7sq_payload, require_primal_dual=True)
    record(
        "c7_sq_49x49_lovasz_clarabel",
        True,
        r5,
        {
            "n_vertices": c7sq_n,
            "n_edges": len(c7sq_e),
            "solve_and_verify_seconds": round(time.monotonic() - t_sq, 4),
            "exact_vartheta_c7_sq": VARTHETA_C7 ** 2,
            "obj_abs_err": abs((r5["summary"]["recomputed_dual_obj"] or 0.0) - VARTHETA_C7 ** 2),
        },
    )

    # Case 6: Exact rational Fraction LDL^T check on theta(C4) = 2 dual certificate.
    # For C4 (edges 0-1, 1-2, 2-3, 3-0): S = 2 I - E_01 - E_12 - E_23 - E_30 - J
    # = [[1, -2, -1, -2], ...] wait: J has 1 on non-edges (0-2, 1-3) and edges!
    # Choose y_0 = 2, y_edge = 1 => S = 2I + (E_01+E_12+E_23+E_30) - J = [[1,0,-1,0],[0,1,0,-1],[-1,0,1,0],[0,-1,0,1]] >= 0!
    c4_exact_s = [
        ["1", "0", "-1", "0"],
        ["0", "1", "0", "-1"],
        ["-1", "0", "1", "0"],
        ["0", "-1", "0", "1"],
    ]
    c4_exact_x = [
        ["1/2", "0", "1/2", "0"],
        ["0", "0", "0", "0"],
        ["1/2", "0", "1/2", "0"],
        ["0", "0", "0", "0"],
    ]
    r6 = verify_sdp_certificate(
        {
            "sense": "max",
            "solver_status": "unknown_status_ignored",
            "exact_blocks": [c4_exact_s, c4_exact_x],
            "dual_blocks": [[[1.0, 0.0, -1.0, 0.0], [0.0, 1.0, 0.0, -1.0], [-1.0, 0.0, 1.0, 0.0], [0.0, -1.0, 0.0, 1.0]]],
            "primal_blocks": [[[0.5, 0.0, 0.5, 0.0], [0.0, 0.0, 0.0, 0.0], [0.5, 0.0, 0.5, 0.0], [0.0, 0.0, 0.0, 0.0]]],
            "cost_blocks": [np.ones((4, 4)).tolist()],
            "constraint_matrices": [
                [np.eye(4).tolist()],
                [np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], dtype=float).tolist()],
                [np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]], dtype=float).tolist()],
                [np.array([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=float).tolist()],
                [np.array([[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]], dtype=float).tolist()],
            ],
            "y": [2.0, 1.0, 1.0, 1.0, 1.0],
            "b": [1.0, 0.0, 0.0, 0.0, 0.0],
        },
        require_primal_dual=True,
    )
    record("c4_exact_rational_ldlt_pass", True, r6, {"exact_blocks": r6["exact_rational_blocks"]})

    # Case 7: Status-string independence (valid cert with LIED status="infeasible" MUST PASS).
    lied_status = dict(c7_payload)
    lied_status["solver_status"] = "infeasible"
    r7 = verify_sdp_certificate(lied_status, require_primal_dual=True)
    record("status_string_ignored_valid_cert_marked_infeasible", True, r7)

    # Case 8: Adversarial reject — p6_w03 SCS fake-optimal (-1.742e-9).
    fake_neg1 = np.array(c7_payload["dual_blocks"][0], dtype=np.float64) - 2.0e-9 * np.eye(7)
    r8 = verify_sdp_certificate(
        {
            "sense": "max",
            "solver": "SCS",
            "solver_status": "optimal",
            "dual_blocks": [fake_neg1.tolist()],
        }
    )
    record("adversarial_reject_p6_w03_min_eig_minus_2e9", False, r8)

    # Case 9: Adversarial reject — forged dual block disconnected from multipliers y.
    bad_stationarity = dict(c7_payload)
    bad_stationarity["solver_status"] = "optimal"
    bad_stationarity["dual_blocks"] = [np.eye(7).tolist()]
    r9 = verify_sdp_certificate(bad_stationarity, require_primal_dual=True)
    record("adversarial_reject_forged_dual_block_stationarity", False, r9)

    # Case 10: Adversarial reject — primal-dual gap exceeded + spoofed primal_obj.
    bad_gap = dict(c7_payload)
    bad_gap["solver_status"] = "optimal"
    bad_gap["primal_obj"] = float(c7_payload["dual_obj"]) + 1e-4
    r10 = verify_sdp_certificate(bad_gap, require_primal_dual=True)
    record("adversarial_reject_spoofed_primal_obj_and_gap", False, r10)

    # Case 11: Adversarial reject — primal equality residual violation (+5e-8 on Tr(X)).
    bad_eq = dict(c7_payload)
    bad_eq["solver_status"] = "optimal"
    x_pert = np.array(c7_payload["primal_blocks"][0], dtype=np.float64)
    x_pert[0, 0] += 5e-8
    bad_eq["primal_blocks"] = [x_pert.tolist()]
    bad_eq["primal_obj"] = float(np.sum(x_pert))
    r11 = verify_sdp_certificate(bad_eq, require_primal_dual=True)
    record("adversarial_reject_primal_eq_residual_5e8", False, r11)

    # Case 12: Adversarial reject — skew-symmetric corruption invisible to eigvalsh(UPLO='L').
    skew_mat = np.array(c7_payload["dual_blocks"][0], dtype=np.float64)
    skew_mat[0, 1] += 1e-2
    skew_mat[1, 0] -= 1e-2
    r12 = verify_sdp_certificate(
        {
            "sense": "max",
            "solver_status": "optimal",
            "dual_blocks": [skew_mat.tolist()],
        }
    )
    record("adversarial_reject_skew_asymmetry_1e2", False, r12)

    # Case 13: Adversarial reject — wrong sense (weak duality violation).
    wrong_sense = dict(c7_payload)
    wrong_sense["sense"] = "min"
    wrong_sense["solver_status"] = "optimal"
    r13 = verify_sdp_certificate(wrong_sense, require_primal_dual=True)
    record("adversarial_reject_wrong_sense_weak_duality", False, r13)

    # Case 14: Adversarial reject — NaN injection and shape mismatch.
    nan_mat = np.array(c7_payload["dual_blocks"][0], dtype=np.float64)
    nan_mat[2, 2] = float("nan")
    r14 = verify_sdp_certificate(
        {"sense": "max", "solver_status": "optimal", "dual_blocks": [nan_mat.tolist()]}
    )
    record("adversarial_reject_nan_injection", False, r14)

    # Case 15: Adversarial reject — exact rational indefinite 2x2 zero-diagonal [[0, 1], [1, 0]].
    r15 = verify_sdp_certificate(
        {
            "sense": "min",
            "solver_status": "optimal",
            "exact_blocks": [[["0", "1"], ["1", "0"]]],
        }
    )
    record("adversarial_reject_exact_rational_indefinite_zero_diag", False, r15)

    # Case 16: Adversarial reject — generic affine_equalities check failure.
    r16 = verify_sdp_certificate(
        {
            "sense": "max",
            "solver_status": "optimal",
            "dual_blocks": [np.eye(3).tolist()],
            "affine_equalities": [
                {"name": "sum_check", "lhs": [1.0, 2.0], "rhs": [1.0, 2.0 + 1e-6]},
            ],
        }
    )
    record("adversarial_reject_generic_affine_eq_1e6", False, r16)

    # Case 17: Live scaled infeasible LMI probe (CLARABEL & SCS, p6_w03 pattern).
    scale_probe = _probe_scaled_infeasible_lmi()
    scale_probe_all_rejected = all(not v["verifier_verified"] for v in scale_probe.values())

    # Case 18: CLI subprocess roundtrip (valid -> exit 0, invalid -> exit 2).
    cli_ok = False
    cli_details: dict[str, Any] = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        good_file = tmp_path / "good_c7.json"
        bad_file = tmp_path / "bad_c7.json"
        good_file.write_text(json.dumps(c7_payload), encoding="utf-8")
        bad_file.write_text(json.dumps(bad_stationarity), encoding="utf-8")
        p_good = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()), "--input", str(good_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        p_bad = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()), "--input", str(bad_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        good_json = json.loads(p_good.stdout) if p_good.stdout.strip() else {}
        bad_json = json.loads(p_bad.stdout) if p_bad.stdout.strip() else {}
        cli_ok = (
            p_good.returncode == 0
            and good_json.get("verified") is True
            and p_bad.returncode == 2
            and bad_json.get("verified") is False
        )
        cli_details = {
            "good_exit_code": p_good.returncode,
            "good_verified": good_json.get("verified"),
            "bad_exit_code": p_bad.returncode,
            "bad_verified": bad_json.get("verified"),
        }

    all_cases_passed = all(c["test_passed"] for c in cases) and scale_probe_all_rejected and cli_ok

    return {
        "verifier_version": VERIFIER_VERSION,
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cvxpy": cp.__version__,
            "clarabel": clarabel.__version__,
        },
        "defaults": {
            "eig_tol": DEFAULT_EIG_TOL,
            "eq_tol": DEFAULT_EQ_TOL,
            "gap_tol": DEFAULT_GAP_TOL,
            "sym_tol": DEFAULT_SYM_TOL,
            "obj_tol": DEFAULT_OBJ_TOL,
        },
        "status_string_ignored": True,
        "total_cases": len(cases),
        "cases_passed": sum(1 for c in cases if c["test_passed"]),
        "cases_failed": sum(1 for c in cases if not c["test_passed"]),
        "all_cases_passed": all_cases_passed,
        "elapsed_seconds": round(time.monotonic() - started, 4),
        "cases": cases,
        "scaled_infeasible_lmi_probe": {
            "all_rejected_by_verifier": scale_probe_all_rejected,
            "solvers": scale_probe,
        },
        "cli_roundtrip": {"passed": cli_ok, **cli_details},
    }


def _load_input_file(path: Path) -> dict[str, Any]:
    if path.suffix.lower() == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("JSON input top-level value must be an object")
        return data
    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as npz:
            out: dict[str, Any] = {}
            dual_keys = sorted(k for k in npz.files if k.startswith("dual_block_"))
            primal_keys = sorted(k for k in npz.files if k.startswith("primal_block_"))
            cost_keys = sorted(k for k in npz.files if k.startswith("cost_block_"))
            if dual_keys:
                out["dual_blocks"] = [npz[k] for k in dual_keys]
            if primal_keys:
                out["primal_blocks"] = [npz[k] for k in primal_keys]
            if cost_keys:
                out["cost_blocks"] = [npz[k] for k in cost_keys]
            for scalar_key in ("y", "b", "linear_cost", "linear_A", "linear_x", "linear_slack"):
                if scalar_key in npz.files:
                    out[scalar_key] = npz[scalar_key]
            for meta_key in ("sense", "solver", "solver_status"):
                if meta_key in npz.files:
                    out[meta_key] = str(npz[meta_key].item())
            if "primal_obj" in npz.files:
                out["primal_obj"] = float(npz["primal_obj"].item())
            if "dual_obj" in npz.files:
                out["dual_obj"] = float(npz["dual_obj"].item())
            if "constraint_matrices_json" in npz.files:
                out["constraint_matrices"] = json.loads(str(npz["constraint_matrices_json"].item()))
            return out
    raise ValueError(f"Unsupported input format: {path.suffix!r} (expected .json or .npz)")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="verify an arbitrary SDP certificate (.json or .npz)")
    parser.add_argument("--out", type=Path, help="optional path to write JSON report")
    parser.add_argument("--sense", choices=("min", "max"), help="override sense in input payload")
    parser.add_argument("--eig-tol", type=float, default=DEFAULT_EIG_TOL, help="min eigenvalue tolerance (default -1e-9)")
    parser.add_argument("--eq-tol", type=float, default=DEFAULT_EQ_TOL, help="max affine eq residual (default 1e-8)")
    parser.add_argument("--gap-tol", type=float, default=DEFAULT_GAP_TOL, help="max duality gap (default 1e-7)")
    parser.add_argument("--sym-tol", type=float, default=DEFAULT_SYM_TOL, help="max |M - M^H| asymmetry (default 1e-10)")
    parser.add_argument("--obj-tol", type=float, default=DEFAULT_OBJ_TOL, help="max claimed vs recomputed obj mismatch (default 1e-7)")
    parser.add_argument("--require-primal-dual", action="store_true", help="require both primal and dual objectives")
    parser.add_argument("--emit-example", type=Path, help="write verified CLARABEL Lovasz theta(C7) JSON certificate")
    args = parser.parse_args(argv)

    if args.emit_example is not None:
        cert = _solve_lovasz_theta_payload(*_cycle_graph(7), sense="max")
        args.emit_example.parent.mkdir(parents=True, exist_ok=True)
        args.emit_example.write_text(json.dumps(cert, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({"emitted": str(args.emit_example), "sense": cert["sense"], "dual_obj": cert["dual_obj"]}))
        return 0

    if args.input is not None:
        try:
            payload = _load_input_file(args.input)
        except Exception as exc:  # noqa: BLE001
            err = {"verified": False, "error": f"{type(exc).__name__}: {exc}"}
            print(json.dumps(err, indent=2))
            return 3
        if args.sense is not None:
            payload["sense"] = args.sense
        report = verify_sdp_certificate(
            payload,
            eig_tol=args.eig_tol,
            eq_tol=args.eq_tol,
            gap_tol=args.gap_tol,
            sym_tol=args.sym_tol,
            obj_tol=args.obj_tol,
            require_primal_dual=args.require_primal_dual,
        )
        text = json.dumps(report, indent=2, sort_keys=True)
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0 if report["verified"] else 2

    suite = _run_suite()
    text = json.dumps(suite, indent=2, sort_keys=True)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if suite["all_cases_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
