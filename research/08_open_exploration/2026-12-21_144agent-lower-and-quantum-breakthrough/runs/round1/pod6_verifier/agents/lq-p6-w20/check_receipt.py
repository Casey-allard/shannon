#!/usr/bin/env python3
"""Independent checker for synthetic CLARABEL multi-block SDP receipts (task w20).

Shares no code with build_fixtures.py: it reads only the manifest JSON and
recomputes every objective, matrix relation, eigenvalue and residual.

Usage:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      check_receipt.py <manifest.json> [--json] [--output result.json]

Exit code 0 = ACCEPT, 1 = REJECT. With --json the structured result is printed
to stdout. Acceptance is about the algebraic receipt only (see README.md and
RECEIPT_REQUIREMENTS.md); it does not turn a synthetic fixture into quantum or
Theta(C7) evidence.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

SCHEMA_PREFIX = "lq-p6-w20/receipt-fixture/"
EXPECTED_KIND = "synthetic_sdp_receipt"
REQUIRED_SOLVER = "CLARABEL"

# Fixed acceptance thresholds. Never read from the manifest.
PSD_TOL = 1e-7
PRIMAL_AFFINE_TOL = 1e-6
DUAL_CONSISTENCY_TOL = 1e-6
DUALITY_GAP_TOL = 1e-6
SYMMETRY_TOL = 1e-10
REPORT_TOL = 1e-8
CLAIMED_BOUND_TOL = 1e-6


def _finite_number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _as_matrix(value, n: int):
    try:
        A = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return None
    if A.shape != (n, n):
        return None
    if not np.all(np.isfinite(A)):
        return None
    return A


def _canonical_sha256(obj) -> str:
    text = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _canonical_hashes(problem, primal_blocks, y, S_blocks):
    order = problem["block_order"]
    constraints = problem["constraints"]
    objective_blocks = problem["objective_blocks"]

    def ordered(d):
        return [[name, d[name]] for name in order]

    return {
        "block_order_sha256": _canonical_sha256(list(order)),
        "objective_blocks_sha256": _canonical_sha256(ordered(objective_blocks)),
        "constraints_sha256": _canonical_sha256(constraints),
        "primal_blocks_sha256": _canonical_sha256(ordered(primal_blocks)),
        "dual_y_sha256": _canonical_sha256([float(v) for v in y]),
        "dual_S_blocks_sha256": _canonical_sha256(ordered(S_blocks)),
    }


def check_manifest(manifest, source: str = "<memory>") -> dict:
    failures: list[dict] = []
    checks: dict[str, bool] = {}
    metrics: dict = {}

    def fail(code: str, detail=None) -> None:
        entry = {"code": code}
        if detail is not None:
            entry["detail"] = detail
        failures.append(entry)

    thresholds = {
        "psd_min_eigenvalue": PSD_TOL,
        "primal_affine_residual_max_abs": PRIMAL_AFFINE_TOL,
        "dual_consistency_residual_max_abs": DUAL_CONSISTENCY_TOL,
        "duality_gap_abs": DUALITY_GAP_TOL,
        "symmetry_max_abs": SYMMETRY_TOL,
        "reported_value_match_abs": REPORT_TOL,
        "claimed_bound_match_abs": CLAIMED_BOUND_TOL,
    }

    def result(accepted: bool) -> dict:
        return {
            "manifest": source,
            "accepted": bool(accepted),
            "reason_codes": sorted({f["code"] for f in failures}),
            "failures": failures,
            "checks": checks,
            "metrics": metrics,
            "thresholds": thresholds,
            "checker": "lq-p6-w20/check_receipt.py v0.1 (independent)",
            "scope_note": (
                "Acceptance verifies the algebraic solver receipt with fixed "
                "floating-point tolerances. A synthetic fixture is never "
                "quantum/NPA evidence for alpha*(C7^2) or Theta(C7)."
            ),
        }

    # ------------------------------------------------------------------
    # 0. Schema / scope
    # ------------------------------------------------------------------
    schema_ok = (
        isinstance(manifest, dict)
        and isinstance(manifest.get("schema"), str)
        and manifest["schema"].startswith(SCHEMA_PREFIX)
        and manifest.get("kind") == EXPECTED_KIND
        and isinstance(manifest.get("receipt_id"), str)
    )
    checks["schema"] = bool(schema_ok)
    if not schema_ok:
        fail(
            "schema_invalid",
            {
                "required_schema_prefix": SCHEMA_PREFIX,
                "required_kind": EXPECTED_KIND,
            },
        )
        return result(False)
    if manifest.get("synthetic") is not True:
        fail("scope_not_marked_synthetic", {"synthetic": manifest.get("synthetic")})
    if not isinstance(manifest.get("claim_scope"), str) or not manifest["claim_scope"].strip():
        fail("scope_missing_claim_scope")
    checks["scope_disclaimers"] = not any(
        f["code"].startswith("scope_") for f in failures
    )

    # ------------------------------------------------------------------
    # 1. Solver provenance: CLARABEL required
    # ------------------------------------------------------------------
    solver = manifest.get("solver")
    if not isinstance(solver, dict):
        fail("solver_not_clarabel", {"detail": "missing solver block"})
        solver = {}
    solver_name = str(solver.get("name", "")).strip().upper()
    clarabel_ok = solver_name == REQUIRED_SOLVER
    if not clarabel_ok:
        fail(
            "solver_not_clarabel",
            {"solver.name": solver.get("name"), "required": REQUIRED_SOLVER},
        )
    if solver.get("is_clarabel") is False and clarabel_ok:
        fail("solver_not_clarabel", {"is_clarabel": False})
        clarabel_ok = False
    if solver.get("scs_only") is True and clarabel_ok:
        fail("solver_not_clarabel", {"scs_only": True})
        clarabel_ok = False
    cvxpy_solver_name = str(solver.get("cvxpy_solver_name", "")).strip().upper()
    if cvxpy_solver_name and cvxpy_solver_name != REQUIRED_SOLVER and clarabel_ok:
        fail(
            "solver_not_clarabel",
            {"cvxpy_solver_name": solver.get("cvxpy_solver_name")},
        )
        clarabel_ok = False
    checks["solver_clarabel"] = bool(clarabel_ok)

    status_ok = str(solver.get("status", "")).strip().lower() == "optimal"
    if not status_ok:
        fail("solver_status_not_optimal", {"status": solver.get("status")})
    checks["solver_status_optimal"] = bool(status_ok)

    version_ok = isinstance(solver.get("version"), str) and bool(solver["version"].strip())
    if not version_ok:
        fail("solver_version_missing", {"version": solver.get("version")})
    checks["solver_version_present"] = bool(version_ok)

    # ------------------------------------------------------------------
    # 2. Problem data
    # ------------------------------------------------------------------
    problem = manifest.get("problem")
    if not isinstance(problem, dict):
        fail("problem_data_invalid", {"detail": "missing problem block"})
        checks["problem_valid"] = False
        return result(False)

    order = problem.get("block_order")
    blocks = problem.get("blocks")
    objective_blocks = problem.get("objective_blocks")
    constraints = problem.get("constraints")
    problem_ok = True
    detail = {}
    if not isinstance(order, list) or not order or not all(isinstance(x, str) for x in order):
        problem_ok = False
        detail["block_order"] = "must be a non-empty list of block ids"
    elif len(set(order)) != len(order):
        problem_ok = False
        detail["block_order"] = "duplicate block ids"
    if not isinstance(blocks, list) or not isinstance(objective_blocks, dict):
        problem_ok = False
        detail["blocks_or_objective_blocks"] = "missing/incorrect type"
    if not isinstance(constraints, list) or not constraints:
        problem_ok = False
        detail["constraints"] = "must be a non-empty list"

    sizes: dict[str, int] = {}
    if problem_ok:
        block_ids = []
        for b in blocks:
            if not isinstance(b, dict):
                problem_ok = False
                detail["blocks"] = "block entry is not an object"
                break
            bid = b.get("id")
            size = b.get("size")
            if not isinstance(bid, str) or bid not in order:
                problem_ok = False
                detail["blocks"] = f"unknown block id {bid!r}"
                break
            if not isinstance(size, int) or isinstance(size, bool) or size <= 0:
                problem_ok = False
                detail["blocks"] = f"invalid block size for {bid!r}"
                break
            block_ids.append(bid)
            sizes[bid] = size
        if problem_ok and block_ids != list(order):
            problem_ok = False
            detail["blocks"] = "block ids/order do not match block_order"
        if problem_ok and set(objective_blocks.keys()) != set(order):
            problem_ok = False
            detail["objective_blocks"] = "keys do not match block_order"
        if problem_ok:
            for name in order:
                C = _as_matrix(objective_blocks.get(name), sizes[name])
                if C is None:
                    problem_ok = False
                    detail["objective_blocks"] = f"block {name!r} missing, wrong shape, or non-finite"
                    break
                if np.max(np.abs(C - C.T)) > SYMMETRY_TOL:
                    problem_ok = False
                    detail["objective_blocks"] = f"block {name!r} is not symmetric"
                    break
        if problem_ok:
            seen_ids = set()
            parsed_constraints = []
            for spec in constraints:
                if not isinstance(spec, dict):
                    problem_ok = False
                    detail["constraints"] = "constraint entry is not an object"
                    break
                cid = spec.get("id")
                bid = spec.get("block")
                kind = spec.get("kind")
                row = spec.get("row")
                col = spec.get("col")
                coeff = spec.get("coefficient")
                rhs = spec.get("rhs")
                if not isinstance(cid, str) or cid in seen_ids:
                    problem_ok = False
                    detail["constraints"] = f"missing/duplicate constraint id {cid!r}"
                    break
                seen_ids.add(cid)
                if bid not in sizes:
                    problem_ok = False
                    detail["constraints"] = f"constraint {cid!r} references unknown block {bid!r}"
                    break
                if kind != "diagonal":
                    problem_ok = False
                    detail["constraints"] = (
                        f"constraint {cid!r} kind {kind!r} unsupported "
                        "(this fixture checker supports diagonal-entry equalities only)"
                    )
                    break
                if not isinstance(row, int) or isinstance(row, bool) or not (0 <= row < sizes[bid]):
                    problem_ok = False
                    detail["constraints"] = f"constraint {cid!r} has invalid row"
                    break
                if not isinstance(col, int) or isinstance(col, bool) or col != row:
                    problem_ok = False
                    detail["constraints"] = f"constraint {cid!r} must have col == row"
                    break
                if not _finite_number(coeff) or not _finite_number(rhs):
                    problem_ok = False
                    detail["constraints"] = f"constraint {cid!r} has non-finite coefficient/rhs"
                    break
                parsed_constraints.append(spec)
    checks["problem_valid"] = bool(problem_ok)
    if not problem_ok:
        fail("problem_data_invalid", detail)
        return result(False)
    n_constraints = len(constraints)

    # ------------------------------------------------------------------
    # 3. Primal certificate
    # ------------------------------------------------------------------
    primal = manifest.get("primal")
    if not isinstance(primal, dict) or not isinstance(primal.get("blocks"), dict):
        fail("primal_shape_mismatch", {"detail": "missing primal blocks"})
        return result(False)
    primal_blocks = primal["blocks"]
    X: dict[str, np.ndarray] = {}
    primal_ready = True
    if set(primal_blocks.keys()) != set(order):
        fail("primal_shape_mismatch", {"detail": "primal block keys mismatch"})
        primal_ready = False
    if primal_ready:
        for name in order:
            A = _as_matrix(primal_blocks.get(name), sizes[name])
            if A is None:
                fail(
                    "primal_shape_mismatch",
                    {"block": name, "expected_size": sizes[name]},
                )
                primal_ready = False
            else:
                X[name] = A
    if not primal_ready:
        return result(False)

    primal_min_eigs = {}
    primal_sym_ok = True
    primal_psd_ok = True
    primal_sym_max = 0.0
    for name in order:
        A = X[name]
        asym = float(np.max(np.abs(A - A.T)))
        primal_sym_max = max(primal_sym_max, asym)
        if asym > SYMMETRY_TOL:
            primal_sym_ok = False
            fail("primal_not_symmetric", {"block": name, "symmetry_max_abs": asym})
        eig = float(np.linalg.eigvalsh(0.5 * (A + A.T))[0])
        primal_min_eigs[name] = eig
        if not (eig >= -PSD_TOL):
            primal_psd_ok = False
            fail(
                "primal_not_psd",
                {"block": name, "min_eigenvalue": eig, "tolerance": -PSD_TOL},
            )
    checks["primal_symmetric"] = bool(primal_sym_ok)
    checks["primal_psd"] = bool(primal_psd_ok)

    affine_per_constraint = {}
    primal_affine_max = 0.0
    for spec in constraints:
        Xb = X[spec["block"]]
        r = int(spec["row"])
        value = float(spec["coefficient"]) * float(Xb[r, r])
        residual = abs(value - float(spec["rhs"]))
        affine_per_constraint[spec["id"]] = float(residual)
        primal_affine_max = max(primal_affine_max, residual)
    primal_affine_ok = primal_affine_max <= PRIMAL_AFFINE_TOL
    if not primal_affine_ok:
        fail(
            "primal_affine_residual_too_large",
            {
                "max_abs": primal_affine_max,
                "tolerance": PRIMAL_AFFINE_TOL,
                "worst_constraint": max(
                    affine_per_constraint, key=affine_per_constraint.get
                ),
            },
        )
    checks["primal_affine_residual_ok"] = bool(primal_affine_ok)

    primal_obj = 0.0
    for name in order:
        C = np.asarray(objective_blocks[name], dtype=float)
        primal_obj += float(np.sum(C * X[name]))

    # ------------------------------------------------------------------
    # 4. Dual certificate: multipliers y and dual slack matrices S
    # ------------------------------------------------------------------
    dual = manifest.get("dual")
    if not isinstance(dual, dict):
        fail("dual_shape_mismatch", {"detail": "missing dual block"})
        return result(False)
    primal_obj_raw = primal.get("objective")
    dual_obj_reported = dual.get("objective")

    try:
        y = np.asarray(dual.get("y"), dtype=float).reshape(-1)
    except (TypeError, ValueError):
        fail("dual_shape_mismatch", {"detail": "dual.y is not a float vector"})
        return result(False)
    if y.shape[0] != n_constraints or not np.all(np.isfinite(y)):
        fail(
            "dual_shape_mismatch",
            {
                "y_length": int(y.shape[0]),
                "expected": n_constraints,
                "all_finite": bool(np.all(np.isfinite(y))),
            },
        )
        return result(False)
    y_order = dual.get("y_order")
    if y_order is not None and list(y_order) != [c["id"] for c in constraints]:
        fail("problem_data_invalid", {"detail": "dual.y_order does not match constraint ids"})

    # Rebuild A_{i,k} from the constraint spec and reconstruct S.
    S_rec = {
        name: -np.asarray(objective_blocks[name], dtype=float).copy()
        for name in order
    }
    for spec, yval in zip(constraints, y):
        r = int(spec["row"])
        S_rec[spec["block"]][r, r] += float(spec["coefficient"]) * float(yval)

    S_blocks = dual.get("S_blocks")
    if not isinstance(S_blocks, dict) or set(S_blocks.keys()) != set(order):
        fail("dual_shape_mismatch", {"detail": "dual.S_blocks keys mismatch"})
        return result(False)
    S: dict[str, np.ndarray] = {}
    for name in order:
        A = _as_matrix(S_blocks.get(name), sizes[name])
        if A is None:
            fail(
                "dual_shape_mismatch",
                {"block": name, "expected_size": sizes[name]},
            )
            return result(False)
        S[name] = A

    dual_min_eigs = {}
    dual_sym_ok = True
    dual_sym_max = 0.0
    for name in order:
        A = S[name]
        asym = float(np.max(np.abs(A - A.T)))
        dual_sym_max = max(dual_sym_max, asym)
        if asym > SYMMETRY_TOL:
            dual_sym_ok = False
            fail("dual_not_symmetric", {"block": name, "symmetry_max_abs": asym})
        eig = float(np.linalg.eigvalsh(0.5 * (A + A.T))[0])
        dual_min_eigs[name] = eig
    checks["dual_symmetric"] = bool(dual_sym_ok)

    dual_psd_ok = True
    for name in order:
        eig = dual_min_eigs[name]
        if not (eig >= -PSD_TOL):
            dual_psd_ok = False
            fail(
                "dual_not_psd",
                {"block": name, "min_eigenvalue": eig, "tolerance": -PSD_TOL},
            )
    checks["dual_psd"] = bool(dual_psd_ok)

    dual_consistency = 0.0
    for name in order:
        dual_consistency = max(
            dual_consistency,
            float(np.max(np.abs(S[name] - S_rec[name]))),
        )
    dual_consistency_ok = dual_consistency <= DUAL_CONSISTENCY_TOL
    if not dual_consistency_ok:
        fail(
            "dual_consistency_residual_too_large",
            {"max_abs": dual_consistency, "tolerance": DUAL_CONSISTENCY_TOL},
        )
    checks["dual_consistency_ok"] = bool(dual_consistency_ok)

    rhs = np.array([float(c["rhs"]) for c in constraints], dtype=float)
    dual_obj = float(rhs @ y)
    gap = float(dual_obj - primal_obj)  # weak duality: gap >= 0
    abs_gap = abs(gap)
    gap_ok = abs_gap <= DUALITY_GAP_TOL
    if not gap_ok:
        fail(
            "duality_gap_too_large",
            {
                "primal_objective": primal_obj,
                "dual_objective": dual_obj,
                "dual_minus_primal": gap,
                "abs_gap": abs_gap,
                "tolerance": DUALITY_GAP_TOL,
            },
        )
    checks["duality_gap_ok"] = bool(gap_ok)

    # ------------------------------------------------------------------
    # 5. Reported values must agree with independent recomputation
    # ------------------------------------------------------------------
    report_ok = True
    if not _finite_number(primal_obj_raw) or abs(float(primal_obj_raw) - primal_obj) > REPORT_TOL:
        report_ok = False
        fail(
            "reported_primal_objective_mismatch",
            {
                "reported": primal_obj_raw,
                "recomputed": primal_obj,
                "tolerance": REPORT_TOL,
            },
        )
    if not _finite_number(dual_obj_reported) or abs(float(dual_obj_reported) - dual_obj) > REPORT_TOL:
        report_ok = False
        fail(
            "reported_dual_objective_mismatch",
            {
                "reported": dual_obj_reported,
                "recomputed": dual_obj,
                "tolerance": REPORT_TOL,
            },
        )

    for label, recomputed, stored_container in (
        ("primal", primal_min_eigs, primal),
        ("dual", dual_min_eigs, dual),
    ):
        stored = stored_container.get("min_eigenvalues")
        if not isinstance(stored, dict) or set(stored.keys()) != set(order):
            report_ok = False
            fail(
                "reported_min_eigenvalue_mismatch",
                {"which": label, "detail": "missing or malformed min_eigenvalues"},
            )
        else:
            for name in order:
                sv = stored.get(name)
                if not _finite_number(sv) or abs(float(sv) - recomputed[name]) > REPORT_TOL:
                    report_ok = False
                    fail(
                        "reported_min_eigenvalue_mismatch",
                        {
                            "which": label,
                            "block": name,
                            "reported": sv,
                            "recomputed": recomputed[name],
                        },
                    )
        stored_all = stored_container.get("min_eigenvalue_all_blocks")
        computed_all = float(min(recomputed.values()))
        if not _finite_number(stored_all) or abs(float(stored_all) - computed_all) > REPORT_TOL:
            report_ok = False
            fail(
                "reported_min_eigenvalue_mismatch",
                {
                    "which": label,
                    "field": "min_eigenvalue_all_blocks",
                    "reported": stored_all,
                    "recomputed": computed_all,
                },
            )

    pr_res = primal.get("residuals")
    if not isinstance(pr_res, dict):
        report_ok = False
        fail("reported_residual_mismatch", {"which": "primal", "detail": "missing"})
    else:
        checks_primal_res = [
            ("affine_max_abs", primal_affine_max),
            ("symmetry_max_abs", primal_sym_max),
        ]
        for field, value in checks_primal_res:
            sv = pr_res.get(field)
            if not _finite_number(sv) or abs(float(sv) - value) > REPORT_TOL:
                report_ok = False
                fail(
                    "reported_residual_mismatch",
                    {
                        "which": "primal",
                        "field": field,
                        "reported": sv,
                        "recomputed": value,
                    },
                )
    dr_res = dual.get("residuals")
    if not isinstance(dr_res, dict):
        report_ok = False
        fail("reported_residual_mismatch", {"which": "dual", "detail": "missing"})
    else:
        for field, value in (
            ("consistency_max_abs", dual_consistency),
            ("symmetry_max_abs", dual_sym_max),
        ):
            sv = dr_res.get(field)
            if not _finite_number(sv) or abs(float(sv) - value) > REPORT_TOL:
                report_ok = False
                fail(
                    "reported_residual_mismatch",
                    {
                        "which": "dual",
                        "field": field,
                        "reported": sv,
                        "recomputed": value,
                    },
                )
    checks["reported_values_consistent"] = bool(report_ok)

    certificate = manifest.get("certificate")
    claimed_bound = certificate.get("claimed_bound") if isinstance(certificate, dict) else None
    claimed_ok = (
        _finite_number(claimed_bound)
        and abs(float(claimed_bound) - dual_obj) <= CLAIMED_BOUND_TOL
    )
    if not claimed_ok:
        fail(
            "claimed_bound_mismatch",
            {
                "claimed_bound": claimed_bound,
                "recomputed_dual_bound": dual_obj,
                "tolerance": CLAIMED_BOUND_TOL,
            },
        )
    checks["claimed_bound_matches_dual"] = bool(claimed_ok)

    # ------------------------------------------------------------------
    # 6. Canonical array hashes (data integrity)
    # ------------------------------------------------------------------
    hashes = manifest.get("hashes")
    hashes_ok = False
    if not isinstance(hashes, dict):
        fail("hash_missing", {"detail": "missing hashes block"})
    else:
        expected_hashes = _canonical_hashes(problem, primal_blocks, y.tolist(), S_blocks)
        mismatched = []
        for key, expected in expected_hashes.items():
            if hashes.get(key) != expected:
                mismatched.append(key)
        if mismatched:
            fail("hash_mismatch", {"keys": mismatched})
        else:
            hashes_ok = True
    checks["hashes_ok"] = bool(hashes_ok)

    # ------------------------------------------------------------------
    # Metrics / verdict
    # ------------------------------------------------------------------
    metrics = {
        "primal_objective": float(primal_obj),
        "dual_objective": float(dual_obj),
        "duality_gap_dual_minus_primal": float(gap),
        "absolute_duality_gap": float(abs_gap),
        "primal_affine_residual_max_abs": float(primal_affine_max),
        "primal_residual_worst_constraint": max(
            affine_per_constraint, key=affine_per_constraint.get
        ),
        "primal_symmetry_max_abs": float(primal_sym_max),
        "dual_consistency_residual_max_abs": float(dual_consistency),
        "dual_symmetry_max_abs": float(dual_sym_max),
        "primal_min_eigenvalues": primal_min_eigs,
        "primal_min_eigenvalue_all_blocks": float(min(primal_min_eigs.values())),
        "dual_min_eigenvalues": dual_min_eigs,
        "dual_min_eigenvalue_all_blocks": float(min(dual_min_eigs.values())),
        "reported_primal_objective": primal_obj_raw,
        "reported_dual_objective": dual_obj_reported,
        "claimed_bound": claimed_bound,
        "solver_name": solver.get("name"),
        "solver_status": solver.get("status"),
        "constraint_count": n_constraints,
        "y": [float(v) for v in y],
    }
    accepted = len(failures) == 0
    return result(accepted)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Independent checker for synthetic CLARABEL SDP receipts"
    )
    parser.add_argument("manifest", help="path to receipt manifest JSON")
    parser.add_argument(
        "--json", action="store_true", help="print the structured result as JSON"
    )
    parser.add_argument("--output", default=None, help="optional JSON result path")
    args = parser.parse_args(argv)
    path = Path(args.manifest)
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # malformed file -> reject
        result = {
            "manifest": str(path),
            "accepted": False,
            "reason_codes": ["manifest_unreadable"],
            "failures": [
                {"code": "manifest_unreadable", "detail": f"{type(exc).__name__}: {exc}"}
            ],
            "checks": {},
            "metrics": {},
            "thresholds": {},
        }
    else:
        result = check_manifest(manifest, str(path))
    if args.output:
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(("ACCEPT" if result["accepted"] else "REJECT"), path.name)
        for f in result["failures"]:
            print("  -", f["code"], json.dumps(f.get("detail", {}), sort_keys=True))
        if not result["accepted"]:
            print("reason_codes:", ",".join(result["reason_codes"]))
    return 0 if result["accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
