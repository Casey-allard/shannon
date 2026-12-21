#!/usr/bin/env python3
"""Build synthetic CLARABEL degree-4-style SDP receipt fixtures (task w20).

Run from anywhere with the locked environment:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_fixtures.py

What this builds
----------------
* A tiny, explicitly SYNTHETIC three-block correlation SDP:
      maximize   sum_k <C_k, X_k>
      subject to X_k symmetric PSD (k = moment_matrix 4x4,
                 localizing_matrix_0 3x3, localizing_matrix_1 2x2)
                 and diag(X_k) = 1 for every entry.
  The block layout (one moment block + two localizer blocks) is only
  *degree-4-style*: it exercises multi-block moment/localizer receipt acceptance.
  It is NOT an NPA-4 instance and says nothing about alpha*(C7^2) or Theta(C7).

* The exact analytic primal/dual optimum pair has value 18:
      X*_M = blockdiag(J2, J2), X*_L0 = J3, X*_L1 = J2,
      y*   = 2 * ones(9), S*_k = 2 I - C_k  (PSD, Tr(S*_k X*_k) = 0).

* A CLARABEL solve with CVXPY; primal/dual objectives, dual multipliers,
  dual slack matrices, residuals and minimum eigenvalues are extracted,
  independently recomputed, and written to fixtures/good_manifest.json.

* Deliberately bad variants (expected REJECT) differing from the good fixture
  in exactly one intended way:
      bad_scs_only.json             SCS-only solver label
      bad_sign_flipped_dual.json    dual slack matrix sign flipped
      bad_non_psd_certificate.json  consistent dual slack with min eig -1/2
      bad_objective_mismatch.json   reported dual objective off by +0.25
      bad_residual_too_large.json   primal diagonal feasibility off by 1e-3

Writes only under this file's directory (fixtures/, results/).
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import cvxpy as cp
import clarabel

HERE = Path(__file__).resolve().parent
FIXTURES_DIR = HERE / "fixtures"
RESULTS_DIR = HERE / "results"

SCHEMA = "lq-p6-w20/receipt-fixture/v0.1"

# ---------------------------------------------------------------------------
# Toy problem data
# ---------------------------------------------------------------------------
BLOCKS = [
    {"id": "moment_matrix", "role": "moment", "size": 4},
    {"id": "localizing_matrix_0", "role": "localizer", "size": 3},
    {"id": "localizing_matrix_1", "role": "localizer", "size": 2},
]
BLOCK_ORDER = [b["id"] for b in BLOCKS]
BLOCK_INDEX = {b["id"]: i for i, b in enumerate(BLOCKS)}
BLOCK_SIZES = [b["size"] for b in BLOCKS]

C_ARRAYS = {
    "moment_matrix": np.array(
        [
            [1.5, 0.5, 0.0, 0.0],
            [0.5, 1.5, 0.0, 0.0],
            [0.0, 0.0, 1.5, 0.5],
            [0.0, 0.0, 0.5, 1.5],
        ],
        dtype=float,
    ),
    "localizing_matrix_0": np.eye(3, dtype=float) + np.ones((3, 3), dtype=float) / 3.0,
    "localizing_matrix_1": np.array(
        [[1.5, 0.5], [0.5, 1.5]],
        dtype=float,
    ),
}


def make_constraints():
    """One diagonal-entry equality X_k[j,j] = 1 per block entry."""
    constraints = []
    for block in BLOCKS:
        for j in range(block["size"]):
            constraints.append(
                {
                    "id": f"{block['id']}_diag_{j}",
                    "block": block["id"],
                    "kind": "diagonal",
                    "row": j,
                    "col": j,
                    "coefficient": 1.0,
                    "rhs": 1.0,
                }
            )
    return constraints


CONSTRAINTS = make_constraints()


# ---------------------------------------------------------------------------
# Canonical hashing (documented in RECEIPT_REQUIREMENTS.md)
# ---------------------------------------------------------------------------
def canonical_sha256(obj) -> str:
    text = json.dumps(
        obj, sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def compute_hashes(block_order, objective_blocks, constraints, primal_blocks, y, S_blocks):
    def ordered(d):
        return [[name, d[name]] for name in block_order]

    return {
        "canonicalization": (
            "sha256(utf8(json.dumps(obj, sort_keys=True, separators=(',',':'), "
            "allow_nan=False))); matrices are nested lists of IEEE-754 float64 "
            "in problem.block_order order"
        ),
        "block_order_sha256": canonical_sha256(list(block_order)),
        "objective_blocks_sha256": canonical_sha256(ordered(objective_blocks)),
        "constraints_sha256": canonical_sha256(constraints),
        "primal_blocks_sha256": canonical_sha256(ordered(primal_blocks)),
        "dual_y_sha256": canonical_sha256([float(v) for v in y]),
        "dual_S_blocks_sha256": canonical_sha256(ordered(S_blocks)),
    }


def to_list(mat) -> list:
    return [[float(x) for x in row] for row in np.asarray(mat, dtype=float)]


# ---------------------------------------------------------------------------
# Diagnostics / reconstruction (builder side; the independent checker
# reimplements these from the manifest alone)
# ---------------------------------------------------------------------------
def reconstruct_S(order, objective_blocks, constraints, y):
    """S_k = sum_i y_i A_{i,k} - C_k for diagonal-entry constraints."""
    S = {
        name: -np.asarray(objective_blocks[name], dtype=float).copy()
        for name in order
    }
    for spec, yval in zip(constraints, y):
        if spec["kind"] != "diagonal":
            raise ValueError(f"unsupported constraint kind: {spec['kind']}")
        if int(spec["row"]) != int(spec["col"]):
            raise ValueError("diagonal constraint must have row == col")
        r = int(spec["row"])
        S[spec["block"]][r, r] += float(spec["coefficient"]) * float(yval)
    return S


def matrix_min_eig(A) -> float:
    M = np.asarray(A, dtype=float)
    return float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])


def primal_diagnostics(order, objective_blocks, constraints, X_blocks):
    obj = 0.0
    for name in order:
        X = np.asarray(X_blocks[name], dtype=float)
        C = np.asarray(objective_blocks[name], dtype=float)
        obj += float(np.sum(C * X))
    per_constraint = {}
    max_res = 0.0
    for spec in constraints:
        X = np.asarray(X_blocks[spec["block"]], dtype=float)
        r = int(spec["row"])
        val = float(spec["coefficient"]) * float(X[r, r])
        res = abs(val - float(spec["rhs"]))
        per_constraint[spec["id"]] = float(res)
        max_res = max(max_res, res)
    min_eigs = {
        name: matrix_min_eig(X_blocks[name]) for name in order
    }
    sym = 0.0
    for name in order:
        X = np.asarray(X_blocks[name], dtype=float)
        sym = max(sym, float(np.max(np.abs(X - X.T))))
    return {
        "objective": float(obj),
        "min_eigenvalues": min_eigs,
        "min_eigenvalue_all_blocks": float(min(min_eigs.values())),
        "residuals": {
            "affine_max_abs": float(max_res),
            "affine_per_constraint": per_constraint,
            "symmetry_max_abs": float(sym),
        },
    }


def dual_diagnostics(order, objective_blocks, constraints, y, S_blocks):
    y_arr = np.asarray(y, dtype=float)
    rhs = np.array([float(s["rhs"]) for s in constraints], dtype=float)
    d = float(rhs @ y_arr)
    S_rec = reconstruct_S(order, objective_blocks, constraints, y)
    consistency = 0.0
    sym = 0.0
    min_eigs = {}
    for name in order:
        S_stored = np.asarray(S_blocks[name], dtype=float)
        consistency = max(
            consistency,
            float(np.max(np.abs(S_stored - S_rec[name]))),
        )
        sym = max(sym, float(np.max(np.abs(S_stored - S_stored.T))))
        min_eigs[name] = matrix_min_eig(S_stored)
    return {
        "objective": float(d),
        "min_eigenvalues": min_eigs,
        "min_eigenvalue_all_blocks": float(min(min_eigs.values())),
        "residuals": {
            "consistency_max_abs": float(consistency),
            "symmetry_max_abs": float(sym),
        },
    }


def rehash(manifest: dict) -> None:
    problem = manifest["problem"]
    manifest["hashes"] = compute_hashes(
        problem["block_order"],
        problem["objective_blocks"],
        problem["constraints"],
        manifest["primal"]["blocks"],
        manifest["dual"]["y"],
        manifest["dual"]["S_blocks"],
    )


def refresh_reported_diagnostics(manifest: dict) -> None:
    """Recompute every stored diagnostic from the stored arrays, then rehash.

    Used for the good manifest and for bad variants that are meant to be
    internally self-consistent except for the targeted defect.
    """
    problem = manifest["problem"]
    order = problem["block_order"]
    pd = primal_diagnostics(
        order,
        problem["objective_blocks"],
        problem["constraints"],
        manifest["primal"]["blocks"],
    )
    dd = dual_diagnostics(
        order,
        problem["objective_blocks"],
        problem["constraints"],
        manifest["dual"]["y"],
        manifest["dual"]["S_blocks"],
    )
    manifest["primal"]["objective"] = pd["objective"]
    manifest["primal"]["min_eigenvalues"] = pd["min_eigenvalues"]
    manifest["primal"]["min_eigenvalue_all_blocks"] = pd["min_eigenvalue_all_blocks"]
    manifest["primal"]["residuals"] = pd["residuals"]
    manifest["dual"]["objective"] = dd["objective"]
    manifest["dual"]["min_eigenvalues"] = dd["min_eigenvalues"]
    manifest["dual"]["min_eigenvalue_all_blocks"] = dd["min_eigenvalue_all_blocks"]
    manifest["dual"]["residuals"] = dd["residuals"]
    p = pd["objective"]
    d = dd["objective"]
    gap = d - p
    manifest["certificate"] = {
        "claimed_bound": d,
        "primal_objective": p,
        "dual_objective": d,
        "absolute_duality_gap": abs(gap),
        "relative_duality_gap": abs(gap) / max(1.0, abs(p)),
        "primal_min_eigenvalue_all_blocks": pd["min_eigenvalue_all_blocks"],
        "dual_min_eigenvalue_all_blocks": dd["min_eigenvalue_all_blocks"],
        "solver_required": "CLARABEL",
        "notes": (
            "claimed_bound = b^T y is an upper bound on the toy primal optimum "
            "once the dual slack S_k >= 0 holds. This is a synthetic toy; it is "
            "not evidence about alpha*(C7^2) or Theta(C7)."
        ),
    }
    rehash(manifest)


# ---------------------------------------------------------------------------
# CLARABEL solve and extraction
# ---------------------------------------------------------------------------
def solve_toy_sdp():
    X = [cp.Variable((n, n), symmetric=True) for n in BLOCK_SIZES]
    constraints = []
    eq_constraints = []
    for k, n in enumerate(BLOCK_SIZES):
        constraints.append(X[k] >> 0)
        for j in range(n):
            c = X[k][j, j] == 1.0
            constraints.append(c)
            eq_constraints.append(c)
    objective = sum(
        cp.trace(C_ARRAYS[BLOCK_ORDER[k]] @ X[k]) for k in range(len(BLOCK_ORDER))
    )
    prob = cp.Problem(cp.Maximize(objective), constraints)
    options = {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}
    t0 = time.perf_counter()
    prob.solve(solver=cp.CLARABEL, **options)
    solve_time = time.perf_counter() - t0
    if prob.status != "optimal":
        raise RuntimeError(f"CLARABEL did not solve the toy SDP: status={prob.status}")
    if prob.solver_stats is None or str(prob.solver_stats.solver_name).upper() != "CLARABEL":
        raise RuntimeError("solver stats do not identify CLARABEL")
    primal_blocks = {}
    for k, name in enumerate(BLOCK_ORDER):
        value = X[k].value
        if value is None:
            raise RuntimeError(f"missing primal value for block {name}")
        primal_blocks[name] = to_list(value)
    raw_duals = np.array(
        [float(np.asarray(c.dual_value).reshape(-1)[0]) for c in eq_constraints],
        dtype=float,
    )
    # Determine the multiplier sign so that S = sum_i y_i A_i - C is PSD.
    S_try = reconstruct_S(
        BLOCK_ORDER, C_BLOCKS_FOR_JSON(), CONSTRAINTS, raw_duals
    )
    min_try = min(matrix_min_eig(S_try[name]) for name in BLOCK_ORDER)
    if min_try >= -1e-4:
        y = raw_duals
        multiplier = 1.0
    else:
        y = -raw_duals
        multiplier = -1.0
    S_blocks = reconstruct_S(BLOCK_ORDER, C_BLOCKS_FOR_JSON(), CONSTRAINTS, y)
    return {
        "primal_blocks": primal_blocks,
        "raw_duals": raw_duals,
        "y": y,
        "dual_sign_multiplier": multiplier,
        "S_blocks_np": S_blocks,
        "prob": prob,
        "solve_time_s": solve_time,
        "options": options,
    }


def C_BLOCKS_FOR_JSON():
    return {name: C_ARRAYS[name] for name in BLOCK_ORDER}


def build_good_manifest(solved) -> dict:
    primal_blocks = solved["primal_blocks"]
    y = solved["y"]
    S_blocks = {name: to_list(solved["S_blocks_np"][name]) for name in BLOCK_ORDER}
    problem = {
        "sense": "maximize",
        "block_order": list(BLOCK_ORDER),
        "blocks": copy.deepcopy(BLOCKS),
        "objective_blocks": {name: to_list(C_ARRAYS[name]) for name in BLOCK_ORDER},
        "constraints": copy.deepcopy(CONSTRAINTS),
        "constraint_order": [c["id"] for c in CONSTRAINTS],
        "primal_form": (
            "maximize sum_k <C_k, X_k> over symmetric X_k >= 0 (PSD) "
            "subject to <A_i, X> = b_i for i = 1..9, where <A,B> = Tr(A B)."
        ),
        "dual_form": (
            "minimize b^T y over y in R^9 subject to "
            "S_k := sum_i y_i A_{i,k} - C_k symmetric PSD for every block k."
        ),
        "dual_sign_convention": "S_k = sum_i y_i A_{i,k} - C_k (PSD at dual feasibility)",
        "constraint_kind_note": (
            "All A_i are diagonal-entry matrices: the i-th constraint is "
            "coefficient * X_{block}[row,row] = rhs with row == col."
        ),
    }
    manifest = {
        "schema": SCHEMA,
        "kind": "synthetic_sdp_receipt",
        "receipt_id": "lq-p6-w20-good-clarabel-d4style-v1",
        "fixture_role": "positive",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "synthetic": True,
        "claim_scope": (
            "SYNTHETIC verifier self-test fixture only. Tiny 3-block correlation "
            "SDP with known optimum 18. It is NOT a degree-4 NPA computation and "
            "is NOT evidence for alpha*(C7^2) <= 10, alpha*(C7^2) = 11, or any "
            "Theta(C7) bound."
        ),
        "structure": {
            "style": "degree-4-style multi-block PSD receipt (synthetic)",
            "emulated_npa_degree": 4,
            "is_actual_npa": False,
            "blocks": [
                {"id": b["id"], "role": b["role"], "size": b["size"]} for b in BLOCKS
            ],
            "description": (
                "One moment block and two localizer blocks, mirroring the "
                "multi-block PSD layout expected in a degree-4 NPA receipt. "
                "The affine constraints are deliberately simple diagonal-entry "
                "equalities, not NPA moment-consistency relations."
            ),
        },
        "definition": {
            "emulated_level": "degree-4-style (synthetic; not NPA-4)",
            "moment_basis": "not an NPA monomial basis (toy 4x4 matrix only)",
            "localizer_specification": "not NPA localizers (toy 3x3 and 2x2 PSD matrices)",
            "claim": "toy primal optimum equals claimed dual bound within tolerance",
        },
        "solver": {
            "name": "CLARABEL",
            "is_clarabel": True,
            "scs_only": False,
            "version": getattr(clarabel, "__version__", "unknown"),
            "cvxpy_version": cp.__version__,
            "python_version": platform.python_version(),
            "cvxpy_solver_name": str(solved["prob"].solver_stats.solver_name),
            "status": str(solved["prob"].status),
            "status_raw": str(
                getattr(solved["prob"].solver_stats, "status", solved["prob"].status)
            ),
            "solve_time_s": float(solved["solve_time_s"]),
            "iterations": (
                int(solved["prob"].solver_stats.num_iters)
                if solved["prob"].solver_stats.num_iters is not None
                else None
            ),
            "options": dict(solved["options"]),
            "dual_multiplier_sign_applied": float(solved["dual_sign_multiplier"]),
        },
        "problem": problem,
        "primal": {
            "objective": None,
            "blocks": primal_blocks,
            "min_eigenvalues": None,
            "min_eigenvalue_all_blocks": None,
            "residuals": None,
        },
        "dual": {
            "objective": None,
            "y": [float(v) for v in y],
            "y_order": [c["id"] for c in CONSTRAINTS],
            "S_blocks": S_blocks,
            "min_eigenvalues": None,
            "min_eigenvalue_all_blocks": None,
            "residuals": None,
        },
        "acceptance_tolerances_reference": {
            "note": (
                "Informational only. The independent checker hardcodes its own "
                "thresholds and never trusts values from the manifest."
            ),
            "psd_min_eigenvalue": 1e-7,
            "primal_affine_residual_max_abs": 1e-6,
            "dual_consistency_residual_max_abs": 1e-6,
            "duality_gap_abs": 1e-6,
            "symmetry_max_abs": 1e-10,
            "reported_value_match_abs": 1e-8,
            "claimed_bound_match_abs": 1e-6,
        },
        "assumptions": [
            "Real symmetric PSD blocks; trace inner product <A,B> = Tr(A B).",
            "Primal is a maximization in equality form <A_i,X> = b_i, X >= 0.",
            "Dual multipliers satisfy S_k = sum_i y_i A_{i,k} - C_k >= 0 and dual objective = b^T y.",
            "Only diagonal-entry equality constraints are used in this synthetic fixture.",
            "Matrices are stored inline as nested JSON lists of IEEE-754 float64; production receipts with large arrays should use .npy/.npz plus shape/dtype/sha256.",
            "The toy optimum is 18; the fixture is synthetic and must never be cited as quantum/NPA evidence.",
            "Acceptance is algebraic (solver label, PSD min eigenvalues, residuals, duality gap, reported-value consistency, hashes); claim-level provenance is a separate gate.",
        ],
    }
    refresh_reported_diagnostics(manifest)
    return manifest


# ---------------------------------------------------------------------------
# Negative fixtures
# ---------------------------------------------------------------------------
def make_bad_scs_only(good: dict) -> dict:
    m = copy.deepcopy(good)
    m["receipt_id"] = "lq-p6-w20-bad-scs-only-v1"
    m["fixture_role"] = "negative"
    m["fixture_mutation"] = {
        "kind": "scs_only_solver_label",
        "description": (
            "Solver label changed from CLARABEL to SCS; the numeric arrays are "
            "otherwise identical to the good fixture."
        ),
        "expected_reason_codes": ["solver_not_clarabel"],
    }
    m["solver"]["name"] = "SCS"
    m["solver"]["is_clarabel"] = False
    m["solver"]["scs_only"] = True
    m["solver"]["cvxpy_solver_name"] = "SCS"
    m["solver"]["version"] = "n/a (SCS-only relabel)"
    m["solver"]["dual_multiplier_sign_applied"] = 1.0
    rehash(m)
    return m


def make_bad_sign_flipped_dual(good: dict) -> dict:
    m = copy.deepcopy(good)
    m["receipt_id"] = "lq-p6-w20-bad-sign-flipped-dual-v1"
    m["fixture_role"] = "negative"
    order = m["problem"]["block_order"]
    flipped = {}
    for name in order:
        S = np.asarray(m["dual"]["S_blocks"][name], dtype=float)
        flipped[name] = to_list(-S)
    m["dual"]["S_blocks"] = flipped
    m["fixture_mutation"] = {
        "kind": "sign_flipped_dual",
        "description": (
            "Dual slack matrices negated: stored S_k = C_k - sum_i y_i A_{i,k} "
            "instead of sum_i y_i A_{i,k} - C_k. Multipliers y and dual "
            "objective are unchanged, so only PSD and dual consistency detect it."
        ),
        "expected_reason_codes": [
            "dual_not_psd",
            "dual_consistency_residual_too_large",
        ],
    }
    refresh_reported_diagnostics(m)
    return m


def make_bad_non_psd_certificate(good: dict) -> dict:
    m = copy.deepcopy(good)
    m["receipt_id"] = "lq-p6-w20-bad-non-psd-certificate-v1"
    m["fixture_role"] = "negative"
    order = m["problem"]["block_order"]
    y = np.asarray(m["dual"]["y"], dtype=float).copy()
    # Constraints are ordered moment_matrix diag 0..3, localizing_matrix_0
    # diag 0..2, localizing_matrix_1 diag 0..1.
    # y_moment = (1.5, 1.5, 2.5, 2.5) keeps sum(y)=18 but makes the 2x2
    # leading slack block [[0,-1/2],[-1/2,0]] with eigenvalue -1/2.
    y[0] = 1.5
    y[1] = 1.5
    y[2] = 2.5
    y[3] = 2.5
    S_new = reconstruct_S(order, m["problem"]["objective_blocks"], m["problem"]["constraints"], y)
    m["dual"]["y"] = [float(v) for v in y]
    m["dual"]["S_blocks"] = {name: to_list(S_new[name]) for name in order}
    m["fixture_mutation"] = {
        "kind": "non_psd_dual_certificate",
        "description": (
            "Dual multipliers changed to y_moment=(1.5,1.5,2.5,2.5) (same sum, "
            "so dual objective and gap stay 18/0) and S is rebuilt consistently. "
            "The dual slack then has minimum eigenvalue -1/2."
        ),
        "expected_reason_codes": ["dual_not_psd"],
    }
    refresh_reported_diagnostics(m)
    return m


def make_bad_objective_mismatch(good: dict) -> dict:
    m = copy.deepcopy(good)
    m["receipt_id"] = "lq-p6-w20-bad-objective-mismatch-v1"
    m["fixture_role"] = "negative"
    delta = 0.25
    p = float(m["primal"]["objective"])
    d_reported = float(m["dual"]["objective"]) + delta
    m["dual"]["objective"] = d_reported
    m["certificate"]["dual_objective"] = d_reported
    m["certificate"]["claimed_bound"] = d_reported
    m["certificate"]["absolute_duality_gap"] = abs(d_reported - p)
    m["certificate"]["relative_duality_gap"] = abs(d_reported - p) / max(1.0, abs(p))
    m["fixture_mutation"] = {
        "kind": "objective_mismatch",
        "description": (
            "Reported dual objective and claimed_bound increased by +0.25; "
            "all matrices, multipliers and hashes are unchanged."
        ),
        "expected_reason_codes": ["reported_dual_objective_mismatch"],
    }
    return m


def make_bad_residual_too_large(good: dict) -> dict:
    m = copy.deepcopy(good)
    m["receipt_id"] = "lq-p6-w20-bad-residual-too-large-v1"
    m["fixture_role"] = "negative"
    order = m["problem"]["block_order"]
    X = {
        name: np.asarray(m["primal"]["blocks"][name], dtype=float).copy()
        for name in order
    }
    X["moment_matrix"][0, 0] += 1e-3
    m["primal"]["blocks"] = {name: to_list(X[name]) for name in order}
    m["fixture_mutation"] = {
        "kind": "primal_affine_residual_too_large",
        "description": (
            "Primal moment block entry X[0,0] increased by 1e-3, so the "
            "corresponding equality residual is 1e-3 > 1e-6; reported "
            "diagnostics were refreshed to the perturbed truth."
        ),
        "expected_reason_codes": ["primal_affine_residual_too_large"],
    }
    refresh_reported_diagnostics(m)
    return m


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, allow_nan=False)
        fh.write("\n")


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    FIXTURES_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    solved = solve_toy_sdp()
    good = build_good_manifest(solved)
    bad_scs = make_bad_scs_only(good)
    bad_sign = make_bad_sign_flipped_dual(good)
    bad_nonpsd = make_bad_non_psd_certificate(good)
    bad_obj = make_bad_objective_mismatch(good)
    bad_res = make_bad_residual_too_large(good)

    fixtures = {
        "good_manifest.json": good,
        "bad_scs_only.json": bad_scs,
        "bad_sign_flipped_dual.json": bad_sign,
        "bad_non_psd_certificate.json": bad_nonpsd,
        "bad_objective_mismatch.json": bad_obj,
        "bad_residual_too_large.json": bad_res,
    }
    for name, manifest in fixtures.items():
        write_json(FIXTURES_DIR / name, manifest)

    index = {
        "schema": "lq-p6-w20/fixture-index/v0.1",
        "description": (
            "Expected independent-checker outcomes for the synthetic CLARABEL "
            "receipt fixtures. expected_reason_codes must all be present in the "
            "checker's reason_codes; additional secondary codes are allowed."
        ),
        "fixtures": [
            {
                "id": "good_clarabel_d4style",
                "file": "good_manifest.json",
                "expected_accepted": True,
                "expected_reason_codes": [],
                "purpose": "positive control: valid CLARABEL multi-block receipt",
            },
            {
                "id": "bad_scs_only",
                "file": "bad_scs_only.json",
                "expected_accepted": False,
                "expected_reason_codes": ["solver_not_clarabel"],
                "purpose": "SCS-only label must be rejected (CLARABEL required)",
            },
            {
                "id": "bad_sign_flipped_dual",
                "file": "bad_sign_flipped_dual.json",
                "expected_accepted": False,
                "expected_reason_codes": [
                    "dual_not_psd",
                    "dual_consistency_residual_too_large",
                ],
                "purpose": "wrong-sign dual slack must be rejected",
            },
            {
                "id": "bad_non_psd_certificate",
                "file": "bad_non_psd_certificate.json",
                "expected_accepted": False,
                "expected_reason_codes": ["dual_not_psd"],
                "purpose": "internally consistent dual with min eig -1/2 must be rejected",
            },
            {
                "id": "bad_objective_mismatch",
                "file": "bad_objective_mismatch.json",
                "expected_accepted": False,
                "expected_reason_codes": ["reported_dual_objective_mismatch"],
                "purpose": "reported dual objective off by +0.25 must be rejected",
            },
            {
                "id": "bad_residual_too_large",
                "file": "bad_residual_too_large.json",
                "expected_accepted": False,
                "expected_reason_codes": ["primal_affine_residual_too_large"],
                "purpose": "primal equality residual 1e-3 > 1e-6 must be rejected",
            },
        ],
    }
    write_json(FIXTURES_DIR / "index.json", index)

    # Analytic construction pair cross-check (exact rational inputs, float64 evaluation).
    Xstar = {
        "moment_matrix": np.array(
            [[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, 1]], dtype=float
        ),
        "localizing_matrix_0": np.ones((3, 3), dtype=float),
        "localizing_matrix_1": np.ones((2, 2), dtype=float),
    }
    Sstar = {
        "moment_matrix": np.array(
            [
                [0.5, -0.5, 0.0, 0.0],
                [-0.5, 0.5, 0.0, 0.0],
                [0.0, 0.0, 0.5, -0.5],
                [0.0, 0.0, -0.5, 0.5],
            ],
            dtype=float,
        ),
        "localizing_matrix_0": np.eye(3, dtype=float) - np.ones((3, 3), dtype=float) / 3.0,
        "localizing_matrix_1": np.array([[0.5, -0.5], [-0.5, 0.5]], dtype=float),
    }
    ystar = np.full(len(CONSTRAINTS), 2.0)
    S_check = reconstruct_S(BLOCK_ORDER, C_BLOCKS_FOR_JSON(), CONSTRAINTS, ystar)
    analytic = {
        "note": (
            "Hand-constructed exact primal/dual optimal pair for the toy SDP. "
            "All entries are rational; evaluated in float64 for cross-checking."
        ),
        "primal_blocks": {name: to_list(Xstar[name]) for name in BLOCK_ORDER},
        "dual_y": ystar.tolist(),
        "dual_S_blocks": {name: to_list(Sstar[name]) for name in BLOCK_ORDER},
        "analytic_primal_objective": 18.0,
        "analytic_dual_objective": 18.0,
        "crosschecks": {
            "sum_k_tr_C_k_Xstar": float(
                sum(np.sum(C_ARRAYS[n] * Xstar[n]) for n in BLOCK_ORDER)
            ),
            "b_dot_ystar": float(
                np.array([c["rhs"] for c in CONSTRAINTS]) @ ystar
            ),
            "max_abs_Sstar_minus_reconstructed": float(
                max(np.max(np.abs(Sstar[n] - S_check[n])) for n in BLOCK_ORDER)
            ),
            "max_abs_trace_Sstar_Xstar": float(
                max(abs(np.sum(Sstar[n] * Xstar[n])) for n in BLOCK_ORDER)
            ),
            "min_eigenvalue_Sstar": float(
                min(matrix_min_eig(Sstar[n]) for n in BLOCK_ORDER)
            ),
        },
    }

    build_report = {
        "schema": "lq-p6-w20/build-report/v0.1",
        "script": str(Path(__file__).resolve()),
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python": platform.python_version(),
        "packages": {
            "numpy": np.__version__,
            "cvxpy": cp.__version__,
            "clarabel": getattr(clarabel, "__version__", "unknown"),
        },
        "solver_run": {
            "solver": str(solved["prob"].solver_stats.solver_name),
            "status": str(solved["prob"].status),
            "status_raw": str(
                getattr(solved["prob"].solver_stats, "status", solved["prob"].status)
            ),
            "solve_time_s": float(solved["solve_time_s"]),
            "iterations": (
                int(solved["prob"].solver_stats.num_iters)
                if solved["prob"].solver_stats.num_iters is not None
                else None
            ),
            "options": dict(solved["options"]),
            "raw_cvxpy_equality_duals": [float(v) for v in solved["raw_duals"]],
            "dual_multiplier_sign_applied": float(solved["dual_sign_multiplier"]),
        },
        "good_manifest_summary": {
            "receipt_id": good["receipt_id"],
            "primal_objective": good["primal"]["objective"],
            "dual_objective": good["dual"]["objective"],
            "absolute_duality_gap": good["certificate"]["absolute_duality_gap"],
            "primal_affine_residual_max_abs": good["primal"]["residuals"][
                "affine_max_abs"
            ],
            "dual_consistency_residual_max_abs": good["dual"]["residuals"][
                "consistency_max_abs"
            ],
            "primal_min_eigenvalues": good["primal"]["min_eigenvalues"],
            "dual_min_eigenvalues": good["dual"]["min_eigenvalues"],
            "dual_y": good["dual"]["y"],
        },
        "analytic_construction_pair": analytic,
        "fixture_files": {
            name: {
                "path": str((FIXTURES_DIR / name).resolve()),
                "bytes": (FIXTURES_DIR / name).stat().st_size,
                "sha256": file_sha256(FIXTURES_DIR / name),
            }
            for name in list(fixtures.keys()) + ["index.json"]
        },
    }
    write_json(RESULTS_DIR / "build_report.json", build_report)

    print(f"solver            : {solved['prob'].solver_stats.solver_name} / {solved['prob'].status}")
    print(f"primal objective  : {good['primal']['objective']:.15f}")
    print(f"dual objective    : {good['dual']['objective']:.15f}")
    print(f"abs duality gap   : {good['certificate']['absolute_duality_gap']:.3e}")
    print(
        "primal residual   : "
        f"{good['primal']['residuals']['affine_max_abs']:.3e}"
    )
    print(
        "dual residual     : "
        f"{good['dual']['residuals']['consistency_max_abs']:.3e}"
    )
    print(
        "min eig primal    : "
        f"{good['primal']['min_eigenvalue_all_blocks']:.3e}"
    )
    print(
        "min eig dual      : "
        f"{good['dual']['min_eigenvalue_all_blocks']:.3e}"
    )
    print(f"wrote {len(fixtures)} fixtures + index.json under {FIXTURES_DIR}")
    print(f"wrote {RESULTS_DIR / 'build_report.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
