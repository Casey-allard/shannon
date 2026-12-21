#!/usr/bin/env python3
"""Deterministic adversarial fixtures for the pinned npa_degree4 verifier path.

Every fixture is a JSON manifest (plus small binary matrix files) stored under
../fixtures/.  The expected outcome of each fixture is hard-coded in CASES
below from the documented verifier semantics; run_suite.py executes the pinned
verifier on every fixture and asserts those expectations.

No timestamps, random numbers, or environment-dependent data are embedded.
Re-running this script rewrites byte-identical files.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "fixtures"
MANIFEST_DIR = FIXTURES / "manifests"
MATRIX_DIR = MANIFEST_DIR / "_matrices"

_SAME = object()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_matrix_files() -> dict[str, str]:
    """Write deterministic matrix fixtures and return rel-path -> sha256."""
    MATRIX_DIR.mkdir(parents=True, exist_ok=True)
    psd = np.array([[2.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    np.save(MATRIX_DIR / "dual_psd.npy", psd)
    np.save(MATRIX_DIR / "dual_nonpsd.npy",
            np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64))
    np.save(MATRIX_DIR / "dual_nonhermitian.npy",
            np.array([[1.0, 2.0], [0.0, 1.0]], dtype=np.float64))
    np.save(MATRIX_DIR / "dual_nan.npy",
            np.array([[1.0, 0.0], [0.0, np.nan]], dtype=np.float64))
    np.save(MATRIX_DIR / "dual_strings.npy",
            np.array([["a", "b"], ["c", "d"]], dtype="<U1"))
    np.save(MATRIX_DIR / "dual_1d.npy", np.array([1.0, 2.0], dtype=np.float64))
    np.save(MATRIX_DIR / "dual_empty_0x2.npy",
            np.empty((0, 2), dtype=np.float64))
    np.savez(MATRIX_DIR / "dual_3d.npz",
             arr_0=np.zeros((2, 2, 2), dtype=np.float64))
    # The key "Y" holds diag(3, 2), min eigenvalue 2.0.  "A" is a decoy.
    np.savez(
        MATRIX_DIR / "dual_multi.npz",
        A=np.array([[5.0, 0.0], [0.0, 4.0]], dtype=np.float64),
        Y=np.array([[3.0, 0.0], [0.0, 2.0]], dtype=np.float64),
    )
    # Same bytes as the valid PSD .npy but under an unsupported suffix.
    (MATRIX_DIR / "dual_psd_as.txt").write_bytes(
        (MATRIX_DIR / "dual_psd.npy").read_bytes())
    # Truncated/corrupt .npy header.
    (MATRIX_DIR / "dual_corrupt.npy").write_bytes(
        b"\x93NUMPY\x01\x00garbage-not-a-valid-header")
    # Object array requiring allow_pickle=True; verifier must refuse to load it.
    np.save(MATRIX_DIR / "dual_object.npy",
            np.array([{"probe": 1}, {"probe": 2}], dtype=object),
            allow_pickle=True)
    return {
        p.relative_to(MANIFEST_DIR).as_posix(): sha256_file(p)
        for p in sorted(MATRIX_DIR.iterdir())
    }


SHA: dict[str, str] = {}
# Bootstrap so base_obj() can hash the matrix files while CASES are built.
# write_fixtures() later regenerates the matrix directory from scratch.
SHA.update(_write_matrix_files())


def mat_entry(rel: str, shape, dtype, min_eig=_SAME, *, name="dual_block_0",
              key=_SAME, sha=None):
    entry = {
        "name": name,
        "path": rel,
        "sha256": SHA[rel] if sha is None else sha,
        "shape": list(shape),
        "dtype": dtype,
    }
    if key is not _SAME:
        entry["key"] = key
    if min_eig is not _SAME:
        entry["min_eigenvalue"] = min_eig
    return entry


def base_obj(cid: str) -> dict:
    return {
        "manifest_kind": "npa_degree4",
        "claim_id": cid,
        "claim": "alpha*(C7\u229e\u00b2) <= 10",
        "claim_type": "upper",
        "graph": "C7\u229e\u00b2",
        "level": 4,
        "definition": {
            "moment_basis": "degree-4 NPA",
            "localizers": ["clique 2x2"],
        },
        "solver": {"name": "CLARABEL", "version": "0.11.1", "status": "optimal"},
        "objectives": {"primal": 10.0, "dual": 10.0},
        "residuals": {"primal": 1e-9, "dual": 1e-9},
        "psd_min_eigenvalues": {"moment": -1e-9, "localizer": -1e-9},
        "dual_receipt": {
            "threshold": 11.0,
            "margin": 1.0,
            "claimed_dual_objective": 10.0,
            "claimed_min_eigenvalue": 1.0,
            "matrices": [
                mat_entry("_matrices/dual_psd.npy", [2, 2], "float64", 1.0)
            ],
        },
    }


def drop(d: dict, *keys) -> None:
    for k in keys:
        d.pop(k, None)


def rec_update(o: dict, **kw) -> None:
    o["dual_receipt"].update(kw)


def rec_drop(o: dict, *keys) -> None:
    for k in keys:
        o["dual_receipt"].pop(k, None)


def rec_matrix(o: dict) -> dict:
    return o["dual_receipt"]["matrices"][0]


def no_matrix_receipt(**kw) -> dict:
    out = {
        "threshold": 11.0,
        "margin": 1.0,
        "claimed_dual_objective": 10.0,
        "claimed_min_eigenvalue": 1.0,
        "eigenvalues": [2.0, 1.0],
    }
    out.update(kw)
    return out


CASES: list[dict] = []


def add(cid, category, description, mutate=None, *, raw=None, ok=False,
        accepted=False, failed=(), kind="npa_degree4", expected_id=_SAME):
    """Register one fixture and its exact expected verifier outcome."""
    if raw is not None:
        data = raw()
        if isinstance(data, str):
            data = data.encode("utf-8")
    else:
        obj = base_obj(cid)
        if mutate is not None:
            mutate(obj)
        data = (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False)
                + "\n").encode("utf-8")
    status = ("verified_upper_exclusion" if accepted
              else ("checks_passed_non_certificate" if ok else "rejected"))
    if expected_id is _SAME:
        expected_id = cid
    CASES.append({
        "id": cid,
        "category": category,
        "description": description,
        "bytes": data,
        "expect": {
            "ok": bool(ok),
            "accepted": bool(accepted),
            "status": status,
            "failed_checks": list(failed),
            "kind": kind,
            "id": expected_id,
            "exit_code": 0 if ok else 1,
        },
    })


def pos(cid, category, description, mutate=None):
    add(cid, category, description, mutate, ok=True, accepted=True)


# ===========================================================================
# A. Positive controls: synthetic manifests that the pinned schema accepts.
# ===========================================================================
pos("pos_001_baseline_upper", "positive_control",
    "Baseline synthetic degree-4 CLARABEL upper manifest with verified PSD receipt.")
pos("pos_002_receipt_eigenvalues_only", "positive_control",
    "Receipt supplies only a non-empty eigenvalues list instead of matrix files.",
    lambda o: o.update(dual_receipt=no_matrix_receipt()))
pos("pos_003_npz_keyed_matrix", "positive_control",
    "Receipt matrix is a .npz with an explicit key; min eigenvalue 2.0 matches.",
    lambda o: rec_update(
        o,
        claimed_min_eigenvalue=2.0,
        matrices=[mat_entry("_matrices/dual_multi.npz", [2, 2], "float64",
                            2.0, key="Y")],
    ))
pos("pos_004_solver_lowercase_clarabel", "positive_control",
    "Solver name is case-insensitive: 'clarabel' normalizes to CLARABEL.",
    lambda o: o["solver"].update(name="clarabel"))
pos("pos_005_alt_level_key_npa_level", "positive_control",
    "npa_level=4 alias alone satisfies the level-4 checks.",
    lambda o: (drop(o, "level"), o.update(npa_level=4)))
pos("pos_006_alt_top_level_objectives_solver", "positive_control",
    "Top-level primal_objective/dual_objective/solver_name/solver_status accepted.",
    lambda o: (drop(o, "objectives", "solver"),
               o.update(primal_objective=10.0, dual_objective=10.0,
                        solver_name="CLARABEL", solver_status="solved")))
pos("pos_007_boundary_tolerances", "positive_control",
    "Boundary values at tolerance pass: gap 9e-6, residuals 1e-6, psd -1e-7.",
    lambda o: (
        o.update(objectives={"primal": 10.0, "dual": 10.000009},
                 residuals={"primal": 1e-6, "dual": 1e-6},
                 psd_min_eigenvalues={"moment": -1e-7, "localizer": -1e-7}),
        rec_update(o, claimed_dual_objective=10.000009,
                   margin=0.999991),
    ))
pos("pos_008_claimed_bound_consistent", "positive_control",
    "claimed_bound >= dual is consistent and accepted.",
    lambda o: o.update(claimed_bound=10.5))
pos("pos_009_alternative_definition_keys", "positive_control",
    "Verifier's alternate definition form: top-level moment_basis+localizers.",
    lambda o: (drop(o, "definition"),
               o.update(moment_basis="degree-4 NPA",
                        localizers=["clique 2x2"])))
pos("pos_010_claim_type_case_whitespace", "positive_control",
    "claim_type is stripped/lowercased, so '  UpPeR  ' counts as upper.",
    lambda o: o.update(claim_type="  UpPeR  "))
pos("pos_011_psd_nested_lists", "positive_control",
    "psd_min_eigenvalues recursively collects nested numeric lists.",
    lambda o: o.update(psd_min_eigenvalues={
        "moment": -1e-9,
        "blocks": [[-1e-9, 0.0], [2e-7]],
    }))
pos("pos_012_receipt_eigenvalues_boundary", "positive_control",
    "Eigenvalue receipt at the PSD tolerance boundary -1e-7 is accepted.",
    lambda o: o.update(dual_receipt={
        "threshold": 11.0,
        "margin": 1.0,
        "claimed_dual_objective": 10.0,
        "claimed_min_eigenvalue": -1e-7,
        "eigenvalues": [-1e-7, 1.0],
    }))
pos("pos_013_solver_optimal_inaccurate", "positive_control",
    "Pinned verifier treats solver status 'optimal_inaccurate' as decisive.",
    lambda o: o["solver"].update(status="optimal_inaccurate"))
pos("pos_014_receipt_mixed_consistent", "positive_control",
    "Receipt with both a PSD matrix and eigenvalues uses the global minimum 0.5.",
    lambda o: rec_update(o, claimed_min_eigenvalue=0.5,
                         eigenvalues=[0.5, 2.0]))
pos("pos_015_nonzero_tiny_gap_consistent", "positive_control",
    "Nonzero gap 4e-6 with a consistent claimed gap is accepted.",
    lambda o: (
        o.update(objectives={"primal": 10.0, "dual": 10.000004,
                             "primal_dual_gap": 4e-6}),
        rec_update(o, claimed_dual_objective=10.000004,
                   margin=0.999996),
    ))


# ===========================================================================
# B. claim_type gates (lower/diagnostic are not certificates; invalid rejected)
# ===========================================================================
add("neg_claim_001_lower", "claim_type",
    "claim_type lower passes structural checks but is not accepted (exit 0).",
    lambda o: o.update(claim_type="lower"), ok=True, accepted=False)
add("neg_claim_002_diagnostic", "claim_type",
    "claim_type diagnostic passes structural checks but is not accepted (exit 0).",
    lambda o: o.update(claim_type="diagnostic"), ok=True, accepted=False)
add("neg_claim_003_invalid_string", "claim_type",
    "Unknown claim_type 'certified' fails schema.claim_type.",
    lambda o: o.update(claim_type="certified"),
    failed=["schema.claim_type"])
add("neg_claim_004_missing_type_and_claim", "claim_type",
    "Missing claim_type and claim defaults to diagnostic, not accepted.",
    lambda o: drop(o, "claim_type", "claim"), ok=True, accepted=False)
add("neg_claim_005_empty_string", "claim_type",
    "Empty-string claim_type is not a valid claim type.",
    lambda o: o.update(claim_type=""),
    failed=["schema.claim_type"])
add("len_claim_006_nonstring_type_upper_prose", "leniency_probe",
    "LENIENCY: numeric claim_type=7 is accepted via the '<=' prose fallback.",
    lambda o: o.update(claim_type=7), ok=True, accepted=True)
add("len_claim_007_missing_type_upper_prose", "leniency_probe",
    "LENIENCY: missing claim_type is accepted via the '<=' prose fallback.",
    lambda o: drop(o, "claim_type"), ok=True, accepted=True)


# ===========================================================================
# C. Degree/level must be exactly integer 4 in every declared level field.
# ===========================================================================
_LEVEL_FAILS = ["degree.level_4", "degree.all_level_fields_consistent_4"]
add("neg_level_001_value3", "level",
    "level=3 fails both level checks.", lambda o: o.update(level=3),
    failed=_LEVEL_FAILS)
add("neg_level_002_npa_level5_only", "level",
    "npa_level=5 alias alone fails both level checks.",
    lambda o: (drop(o, "level"), o.update(npa_level=5)),
    failed=_LEVEL_FAILS)
add("neg_level_003_bool_true", "level",
    "JSON true is a bool, not an int, so level=true fails.",
    lambda o: o.update(level=True), failed=_LEVEL_FAILS)
add("neg_level_004_float_4_0", "level",
    "Float 4.0 is not a JSON integer, so it fails.",
    lambda o: o.update(level=4.0), failed=_LEVEL_FAILS)
add("neg_level_005_string_4", "level",
    "String '4' is not an integer level.",
    lambda o: o.update(level="4"), failed=_LEVEL_FAILS)
add("neg_level_006_missing", "level",
    "Missing level (and no alias) fails both level checks.",
    lambda o: drop(o, "level"), failed=_LEVEL_FAILS)
add("neg_level_007_definition_moment_degree3", "level",
    "definition.moment_degree=3 conflicts with level=4.",
    lambda o: o["definition"].update(moment_degree=3), failed=_LEVEL_FAILS)
add("neg_level_008_mixed_degree2", "level",
    "degree=2 alias conflicts with level=4.",
    lambda o: o.update(degree=2), failed=_LEVEL_FAILS)
add("neg_level_009_definition_npa_degree5", "level",
    "definition.npa_degree=5 conflicts with level=4.",
    lambda o: o["definition"].update(npa_degree=5), failed=_LEVEL_FAILS)
add("neg_level_010_definition_level3", "level",
    "definition.level=3 conflicts with top-level level=4.",
    lambda o: o["definition"].update(level=3), failed=_LEVEL_FAILS)


# ===========================================================================
# D. Solver must be CLARABEL-only, decisive, and not SCS-only.
# ===========================================================================
_SOLVER_ONLY_FAIL = ["solver.clarabel_only"]
add("neg_solver_001_scs_primary", "solver",
    "solver.name=SCS is rejected as non-CLARABEL.",
    lambda o: o["solver"].update(name="SCS"), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_002_unknown_mosek", "solver",
    "solver.name=MOSEK is unknown and rejected.",
    lambda o: o["solver"].update(name="MOSEK"), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_003_missing_solver", "solver",
    "Missing solver object (with decisive top-level status) is rejected.",
    lambda o: (drop(o, "solver"), o.update(solver_status="optimal")),
    failed=_SOLVER_ONLY_FAIL)
add("neg_solver_004_top_scs_only_flag", "solver",
    "Top-level scs_only=true is rejected even with CLARABEL name.",
    lambda o: o.update(scs_only=True), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_005_top_only_scs_flag", "solver",
    "Top-level only_scs=true is rejected.",
    lambda o: o.update(only_scs=True), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_006_top_scs_only_claim_flag", "solver",
    "Top-level scs_only_claim=true is rejected.",
    lambda o: o.update(scs_only_claim=True), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_007_nested_scs_only_flag", "solver",
    "solver.scs_only=true is rejected.",
    lambda o: o["solver"].update(scs_only=True), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_008_nested_only_scs_flag", "solver",
    "solver.only_scs=true is rejected.",
    lambda o: o["solver"].update(only_scs=True), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_009_hidden_backend_scs", "solver",
    "Hidden solver.backend=SCS alongside CLARABEL name is rejected.",
    lambda o: o["solver"].update(backend="SCS"), failed=_SOLVER_ONLY_FAIL)
add("neg_solver_010_solvers_used_list", "solver",
    "Top-level solvers_used ['CLARABEL','SCS'] exposes a second solver.",
    lambda o: o.update(solvers_used=["CLARABEL", "SCS"]),
    failed=_SOLVER_ONLY_FAIL)
add("neg_solver_011_solver_list_with_scs", "solver",
    "solver as a list ['CLARABEL','SCS'] is not CLARABEL-only.",
    lambda o: (o.update(solver=["CLARABEL", "SCS"], solver_status="optimal")),
    failed=_SOLVER_ONLY_FAIL)
add("neg_solver_012_status_missing", "solver",
    "Solver status missing entirely -> non-decisive.",
    lambda o: drop(o["solver"], "status"), failed=["solver.status_decisive"])
add("neg_solver_013_status_max_iter", "solver",
    "Solver status max_iter is non-decisive.",
    lambda o: o["solver"].update(status="max_iter"),
    failed=["solver.status_decisive"])
add("neg_solver_014_status_feasible", "solver",
    "Solver status feasible is not in the decisive status set.",
    lambda o: o["solver"].update(status="feasible"),
    failed=["solver.status_decisive"])
add("neg_solver_015_nested_bad_overrides_top_good", "solver",
    "Nested solver.status=infeasible overrides top-level solver_status=optimal.",
    lambda o: (o["solver"].update(status="infeasible"),
               o.update(solver_status="optimal")),
    failed=["solver.status_decisive"])
add("neg_solver_016_top_status_bad", "solver",
    "Top-level solver_status=infeasible is non-decisive when nested status absent.",
    lambda o: (drop(o["solver"], "status"), o.update(solver_status="infeasible")),
    failed=["solver.status_decisive"])
add("neg_solver_017_second_solver_name_scs", "solver",
    "solver_name=SCS alongside solver.name=CLARABEL is not CLARABEL-only.",
    lambda o: o.update(solver_name="SCS"), failed=_SOLVER_ONLY_FAIL)
add("len_solver_018_prose_scs_only_ignored", "leniency_probe",
    "LENIENCY: prose claim 'SCS-only ...' is ignored when structured solver is CLARABEL.",
    lambda o: o.update(claim="SCS-only certificate: alpha*(C7\u229e\u00b2) <= 10"),
    ok=True, accepted=True)


# ===========================================================================
# E. Dual receipt presence, eigenvalue data, claims, threshold and margin.
# ===========================================================================
add("neg_receipt_001_null", "dual_receipt",
    "dual_receipt=null is rejected for an upper claim.",
    lambda o: o.update(dual_receipt=None), failed=["dual_receipt.present"])
add("neg_receipt_002_absent_key", "dual_receipt",
    "Missing dual_receipt key is rejected for an upper claim.",
    lambda o: drop(o, "dual_receipt"), failed=["dual_receipt.present"])
add("neg_receipt_003_wrong_type_list", "dual_receipt",
    "dual_receipt as a list is not an object and is rejected.",
    lambda o: o.update(dual_receipt=["not-an-object"]),
    failed=["dual_receipt.present"])
add("neg_receipt_004_empty_object", "dual_receipt",
    "Empty dual_receipt lacks eigenvalue data.",
    lambda o: o.update(dual_receipt={}),
    failed=["dual_receipt.eigenvalue_data_present"])
add("neg_receipt_005_claims_without_eig_data", "dual_receipt",
    "Receipt with threshold/margin/dual claim but no matrices/eigenvalues.",
    lambda o: o.update(dual_receipt={
        "threshold": 11.0, "margin": 1.0, "claimed_dual_objective": 10.0,
    }),
    failed=["dual_receipt.eigenvalue_data_present"])
add("neg_receipt_006_matrices_not_list", "dual_receipt",
    "Receipt.matrices as an object fails list check and yields no eigenvalue data.",
    lambda o: rec_update(o, matrices={"path": "_matrices/dual_psd.npy"}),
    failed=["dual_receipt.matrices_list",
            "dual_receipt.eigenvalue_data_present",
            "dual_receipt.claimed_min_eigenvalue_matches"])
add("neg_receipt_007_eigenvalues_empty", "dual_receipt",
    "Empty eigenvalues list is invalid and provides no data.",
    lambda o: o.update(dual_receipt={
        "threshold": 11.0, "margin": 1.0, "claimed_dual_objective": 10.0,
        "eigenvalues": [],
    }),
    failed=["dual_receipt.eigenvalues_numeric",
            "dual_receipt.eigenvalue_data_present"])
add("neg_receipt_008_eigenvalues_scalar", "dual_receipt",
    "Scalar eigenvalues value is not a non-empty list.",
    lambda o: o.update(dual_receipt={
        "threshold": 11.0, "margin": 1.0, "claimed_dual_objective": 10.0,
        "eigenvalues": 1.0,
    }),
    failed=["dual_receipt.eigenvalues_numeric",
            "dual_receipt.eigenvalue_data_present"])
add("neg_receipt_009_eigenvalues_with_nonnumeric", "dual_receipt",
    "Eigenvalues list containing a non-numeric entry fails numeric check.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        eigenvalues=[2.0, "bad", 1.0])),
    failed=["dual_receipt.eigenvalues_numeric"])
add("neg_receipt_010_eigenvalues_negative", "dual_receipt",
    "Eigenvalues list with -0.5 is not PSD even if claimed min matches.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        eigenvalues=[1.0, -0.5], claimed_min_eigenvalue=-0.5)),
    failed=["dual_receipt.eigenvalues_psd"])
add("neg_receipt_011_eigenvalues_just_below_tol", "dual_receipt",
    "Eigenvalue -1.1e-7 is below -1e-7 tolerance.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        eigenvalues=[1.0, -1.1e-7], claimed_min_eigenvalue=-1.1e-7)),
    failed=["dual_receipt.eigenvalues_psd"])
add("neg_receipt_012_claimed_min_mismatch", "dual_receipt",
    "claimed_min_eigenvalue 0.5 does not match computed min 1.0.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        eigenvalues=[2.0, 1.0], claimed_min_eigenvalue=0.5)),
    failed=["dual_receipt.claimed_min_eigenvalue_matches"])
add("neg_receipt_013_claimed_min_non_numeric", "dual_receipt",
    "Non-numeric claimed_min_eigenvalue fails the match check.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        eigenvalues=[2.0, 1.0], claimed_min_eigenvalue="1.0")),
    failed=["dual_receipt.claimed_min_eigenvalue_matches"])
add("neg_receipt_014_claimed_dual_mismatch", "dual_receipt",
    "claimed_dual_objective 9.5 disagrees with objectives.dual 10.0.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        claimed_dual_objective=9.5)),
    failed=["dual_receipt.claimed_dual_objective_matches"])
add("neg_receipt_015_claimed_dual_non_numeric", "dual_receipt",
    "Non-numeric claimed_dual_objective fails the match check.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        claimed_dual_objective="ten")),
    failed=["dual_receipt.claimed_dual_objective_matches"])
add("neg_receipt_016_threshold_below_dual", "dual_receipt",
    "Threshold 10.0 equals the dual objective -> zero margin fails.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        threshold=10.0, margin=0.0)),
    failed=["dual_receipt.positive_margin_to_threshold"])
add("neg_receipt_017_margin_below_1e-6", "dual_receipt",
    "Threshold 10.0000005 yields margin 5e-7 < 1e-6.",
    lambda o: o.update(dual_receipt=no_matrix_receipt(
        threshold=10.0000005, margin=5e-7)),
    failed=["dual_receipt.positive_margin_to_threshold"])
add("neg_receipt_018_threshold_non_numeric", "dual_receipt",
    "String threshold '11.0' is not numeric; threshold checks fail.",
    lambda o: rec_update(o, threshold="11.0"),
    failed=["dual_receipt.threshold_numeric"])
add("neg_receipt_019_threshold_bool", "dual_receipt",
    "Boolean threshold true is not a finite number.",
    lambda o: rec_update(o, threshold=True),
    failed=["dual_receipt.threshold_numeric"])
add("neg_receipt_020_margin_claim_mismatch", "dual_receipt",
    "claimed margin 0.999 disagrees with computed margin 1.0.",
    lambda o: rec_update(o, margin=0.999),
    failed=["dual_receipt.claimed_margin_matches"])
add("neg_receipt_021_margin_claim_non_numeric", "dual_receipt",
    "Non-numeric margin claim fails the match check.",
    lambda o: rec_update(o, margin="1.0"),
    failed=["dual_receipt.claimed_margin_matches"])
add("neg_receipt_022_claimed_bound_inconsistent", "dual_receipt",
    "claimed_bound 9.5 is below the verified dual objective 10.0.",
    lambda o: o.update(claimed_bound=9.5),
    failed=["claim.claimed_bound_consistent"])
add("neg_receipt_023_claimed_bound_non_numeric", "dual_receipt",
    "Non-numeric claimed_bound fails consistency check.",
    lambda o: o.update(claimed_bound="ten"),
    failed=["claim.claimed_bound_consistent"])
add("neg_receipt_024_mixed_min_mismatch", "dual_receipt",
    "Matrix min 1.0 plus eigenvalues min 0.5 -> computed 0.5; claim 1.0 fails.",
    lambda o: rec_update(o, eigenvalues=[0.5, 2.0],
                         claimed_min_eigenvalue=1.0),
    failed=["dual_receipt.claimed_min_eigenvalue_matches"])
add("len_receipt_025_threshold_omitted_defaults_11", "leniency_probe",
    "LENIENCY: omitted receipt threshold and obj threshold defaults to 11.0 -> accepted.",
    lambda o: rec_drop(o, "threshold"), ok=True, accepted=True)


# ===========================================================================
# F. Objectives agreement and primal/dual gap fields.
# ===========================================================================
add("neg_obj_001_primal_missing", "objectives",
    "objectives.primal missing fails objectives.primal.",
    lambda o: o["objectives"].pop("primal"), failed=["objectives.primal"])
add("neg_obj_002_dual_missing", "objectives",
    "objectives.dual missing also breaks the receipt dual-objective comparison.",
    lambda o: o["objectives"].pop("dual"),
    failed=["objectives.dual",
            "dual_receipt.claimed_dual_objective_matches"])
add("neg_obj_003_primal_string", "objectives",
    "String primal '10.0' is not a finite number.",
    lambda o: o["objectives"].update(primal="10.0"),
    failed=["objectives.primal"])
add("neg_obj_004_dual_bool", "objectives",
    "Boolean dual true is not a finite number.",
    lambda o: o["objectives"].update(dual=True),
    failed=["objectives.dual",
            "dual_receipt.claimed_dual_objective_matches"])
add("neg_obj_005_both_non_numeric", "objectives",
    "Both objectives as strings fail primal, dual and receipt comparison.",
    lambda o: o.update(objectives={"primal": "ten", "dual": "ten"}),
    failed=["objectives.primal", "objectives.dual",
            "dual_receipt.claimed_dual_objective_matches"])
add("neg_obj_006_actual_gap_too_large", "objectives",
    "primal 10.0 vs dual 10.01 has abs gap 0.01 > tolerance.",
    lambda o: (o.update(objectives={"primal": 10.0, "dual": 10.01}),
               rec_update(o, claimed_dual_objective=10.01, margin=0.99)),
    failed=["objectives.primal_dual_agreement"])
add("neg_obj_007_claimed_gap_too_small", "objectives",
    "Actual gap 4e-6 but claimed primal_dual_gap 1e-6 is too small/inconsistent.",
    lambda o: (
        o.update(objectives={"primal": 10.0, "dual": 10.000004,
                             "primal_dual_gap": 1e-6}),
        rec_update(o, claimed_dual_objective=10.000004, margin=0.999996),
    ),
    failed=["objectives.primal_dual_gap_consistent"])
add("neg_obj_008_claimed_gap_mismatch_zero_actual", "objectives",
    "Actual gap 0 but claimed primal_dual_gap 0.01 is inconsistent.",
    lambda o: o["objectives"].update(primal_dual_gap=0.01),
    failed=["objectives.primal_dual_gap_consistent"])
add("neg_obj_009_gap_alias_mismatch", "objectives",
    "Alternative objectives.gap field 0.25 disagrees with actual gap 0.",
    lambda o: o["objectives"].update(gap=0.25),
    failed=["objectives.gap_consistent"])
add("len_obj_010_claimed_gap_non_numeric_ignored", "leniency_probe",
    "LENIENCY: non-numeric objectives.primal_dual_gap='tiny' is silently ignored.",
    lambda o: o["objectives"].update(primal_dual_gap="tiny"),
    ok=True, accepted=True)


# ===========================================================================
# G. Residuals: both primal and dual present, numeric, non-negative, <= 1e-6.
# ===========================================================================
add("neg_res_001_primal_gt_tol", "residuals",
    "primal residual 1.1e-6 exceeds 1e-6.",
    lambda o: o.update(residuals={"primal": 1.1e-6, "dual": 1e-9}),
    failed=["residuals.bounded"])
add("neg_res_002_dual_gt_tol", "residuals",
    "dual residual 2e-6 exceeds 1e-6.",
    lambda o: o.update(residuals={"primal": 1e-9, "dual": 2e-6}),
    failed=["residuals.bounded"])
add("neg_res_003_negative_primal", "residuals",
    "Negative primal residual -1e-12 is not allowed.",
    lambda o: o.update(residuals={"primal": -1e-12, "dual": 1e-9}),
    failed=["residuals.bounded"])
add("neg_res_004_negative_dual", "residuals",
    "Negative dual residual -1e-9 is not allowed.",
    lambda o: o.update(residuals={"primal": 1e-9, "dual": -1e-9}),
    failed=["residuals.bounded"])
add("neg_res_005_nonnumeric_string", "residuals",
    "String primal residual fails numeric, presence and bounded checks.",
    lambda o: o.update(residuals={"primal": "1e-9", "dual": 1e-9}),
    failed=["residuals.entries_numeric",
            "residuals.primal_and_dual_present",
            "residuals.bounded"])
add("neg_res_006_missing_dual", "residuals",
    "Only a primal residual is provided; both sides are required.",
    lambda o: o.update(residuals={"primal": 1e-9}),
    failed=["residuals.primal_and_dual_present",
            "residuals.bounded"])
add("neg_res_007_empty_object", "residuals",
    "Empty residuals object has no primal/dual entries.",
    lambda o: o.update(residuals={}),
    failed=["residuals.primal_and_dual_present",
            "residuals.bounded"])
add("neg_res_008_key_missing", "residuals",
    "Missing residuals key and no top-level residual aliases.",
    lambda o: drop(o, "residuals"),
    failed=["residuals.primal_and_dual_present",
            "residuals.bounded"])
add("neg_res_009_bool_primal", "residuals",
    "Boolean primal residual is non-numeric.",
    lambda o: o.update(residuals={"primal": True, "dual": 1e-9}),
    failed=["residuals.entries_numeric",
            "residuals.primal_and_dual_present",
            "residuals.bounded"])
add("neg_res_010_nested_nonnumeric", "residuals",
    "Nested string leaf residuals.dual.extra is non-numeric.",
    lambda o: o.update(residuals={
        "primal": 1e-9, "dual": {"max": 1e-9, "extra": "bad"}}),
    failed=["residuals.entries_numeric", "residuals.bounded"])
add("neg_res_011_top_max_gt_tol", "residuals",
    "Top-level max_residual 2e-6 is collected and exceeds tolerance.",
    lambda o: o.update(max_residual=2e-6),
    failed=["residuals.bounded"])
add("neg_res_012_top_primal_only", "residuals",
    "Only top-level primal_residual alias (no dual alias) fails presence.",
    lambda o: (drop(o, "residuals"), o.update(primal_residual=1e-9)),
    failed=["residuals.primal_and_dual_present",
            "residuals.bounded"])
add("len_res_013_top_level_aliases_only", "leniency_probe",
    "LENIENCY: missing residuals object accepted via top-level primal/dual_residual aliases.",
    lambda o: (drop(o, "residuals"),
               o.update(primal_residual=1e-9, dual_residual=1e-9)),
    ok=True, accepted=True)


def _raw_nan_residual():
    o = base_obj("neg_res_014_nan_raw_json")
    o["residuals"] = {"primal": float("nan"), "dual": 1e-9}
    return json.dumps(o, sort_keys=True, indent=2, allow_nan=True) + "\n"


def _raw_inf_residual():
    o = base_obj("neg_res_015_infinity_raw_json")
    o["residuals"] = {"primal": float("inf"), "dual": 1e-9}
    return json.dumps(o, sort_keys=True, indent=2, allow_nan=True) + "\n"


def _raw_overflow_residual():
    o = base_obj("neg_res_016_overflow_1e999_raw")
    text = json.dumps(o, sort_keys=True, indent=2, allow_nan=False)
    return text.replace('"primal": 1e-09', '"primal": 1e999')


add("neg_res_014_nan_raw_json", "residuals",
    "JSON NaN in residuals is rejected by the strict parser.",
    raw=_raw_nan_residual, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_res_015_infinity_raw_json", "residuals",
    "JSON Infinity in residuals is rejected by the strict parser.",
    raw=_raw_inf_residual, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_res_016_overflow_1e999_raw", "residuals",
    "JSON float overflow 1e999 is rejected as non-finite during parsing.",
    raw=_raw_overflow_residual, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])


# ===========================================================================
# H. psd_min_eigenvalues: non-empty numeric object, all entries >= -1e-7.
# ===========================================================================
add("neg_psd_001_below_tol", "psd_min_eigenvalues",
    "moment minimum -2e-7 is below -1e-7.",
    lambda o: o.update(psd_min_eigenvalues={
        "moment": -2e-7, "localizer": -1e-9}),
    failed=["psd.min_eigenvalues_bounded"])
add("neg_psd_002_just_below_tol", "psd_min_eigenvalues",
    "moment minimum -1.1e-7 is just below tolerance.",
    lambda o: o.update(psd_min_eigenvalues={"moment": -1.1e-7}),
    failed=["psd.min_eigenvalues_bounded"])
add("neg_psd_003_empty_object", "psd_min_eigenvalues",
    "Empty psd_min_eigenvalues object is rejected.",
    lambda o: o.update(psd_min_eigenvalues={}),
    failed=["psd.min_eigenvalues_bounded"])
add("neg_psd_004_missing_key", "psd_min_eigenvalues",
    "Missing psd_min_eigenvalues key is rejected.",
    lambda o: drop(o, "psd_min_eigenvalues"),
    failed=["psd.min_eigenvalues_bounded"])
add("neg_psd_005_string_with_valid_other", "psd_min_eigenvalues",
    "String value in psd object fails entries_numeric (other entry bounds pass).",
    lambda o: o.update(psd_min_eigenvalues={
        "moment": "small", "localizer": -1e-9}),
    failed=["psd.entries_numeric"])
add("neg_psd_006_all_non_numeric", "psd_min_eigenvalues",
    "All psd values non-numeric fails entries_numeric and bounded.",
    lambda o: o.update(psd_min_eigenvalues={"moment": "small"}),
    failed=["psd.entries_numeric", "psd.min_eigenvalues_bounded"])
add("neg_psd_007_bool", "psd_min_eigenvalues",
    "Boolean psd minimum is non-numeric and leaves no valid entries.",
    lambda o: o.update(psd_min_eigenvalues={"moment": True}),
    failed=["psd.entries_numeric", "psd.min_eigenvalues_bounded"])
add("neg_psd_008_list_only", "psd_min_eigenvalues",
    "A bare numeric list is not the required name->eigenvalue object.",
    lambda o: o.update(psd_min_eigenvalues=[-1e-9]),
    failed=["psd.min_eigenvalues_bounded"])
add("neg_psd_009_nested_list_below_tol", "psd_min_eigenvalues",
    "Nested list value -2e-7 is found by recursive collection and fails.",
    lambda o: o.update(psd_min_eigenvalues={
        "blocks": [[-1e-9, -2e-7]]}),
    failed=["psd.min_eigenvalues_bounded"])


def _raw_nan_psd():
    o = base_obj("neg_psd_010_nan_raw_json")
    o["psd_min_eigenvalues"] = {"moment": float("nan")}
    return json.dumps(o, sort_keys=True, indent=2, allow_nan=True) + "\n"


add("neg_psd_010_nan_raw_json", "psd_min_eigenvalues",
    "JSON NaN in psd_min_eigenvalues is rejected by strict parser.",
    raw=_raw_nan_psd, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])


# ===========================================================================
# I. Receipt matrix provenance, shape, dtype, Hermiticity, finiteness, PSD.
# ===========================================================================
_MISSING_MATRIX_DOWNSTREAM = [
    "dual_receipt.eigenvalue_data_present",
    "dual_receipt.claimed_min_eigenvalue_matches",
]
add("neg_mat_001_missing_path", "matrix",
    "Receipt matrix entry without path leaves no verified eigenvalue data.",
    lambda o: rec_matrix(o).pop("path"),
    failed=["dual_receipt.matrix[0].path"] + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_002_nonexistent_file", "matrix",
    "Receipt matrix path does not exist.",
    lambda o: rec_matrix(o).update(path="_matrices/does_not_exist_xyz.npy"),
    failed=["dual_receipt.matrix[0].exists"] + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_003_hash_mismatch", "matrix",
    "Receipt matrix sha256 zeros mismatch.",
    lambda o: rec_matrix(o).update(sha256="0" * 64),
    failed=["dual_receipt.matrix[0].sha256"])
add("neg_mat_004_hash_uppercase", "matrix",
    "Uppercase sha256 hex is not equal to the lowercase actual digest.",
    lambda o: rec_matrix(o).update(sha256=SHA["_matrices/dual_psd.npy"].upper()),
    failed=["dual_receipt.matrix[0].sha256"])
add("neg_mat_005_wrong_shape_declared", "matrix",
    "Declared shape [3,3] disagrees with actual [2,2].",
    lambda o: rec_matrix(o).update(shape=[3, 3]),
    failed=["dual_receipt.matrix[0].shape"])
add("neg_mat_006_malformed_shape", "matrix",
    "Declared shape [2] is not a length-2 pair.",
    lambda o: rec_matrix(o).update(shape=[2]),
    failed=["dual_receipt.matrix[0].shape"])
add("neg_mat_007_wrong_dtype_declared", "matrix",
    "Declared dtype float32 disagrees with actual float64.",
    lambda o: rec_matrix(o).update(dtype="float32"),
    failed=["dual_receipt.matrix[0].dtype"])
add("len_mat_008_dtype_omitted", "leniency_probe",
    "LENIENCY: receipt matrix dtype field omitted is accepted (only checked if present).",
    lambda o: rec_matrix(o).pop("dtype"), ok=True, accepted=True)
add("neg_mat_009_string_array_dtype", "matrix",
    "Unicode string .npy array fails numeric_dtype and yields no data.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_strings.npy", [2, 2], "<U1")]),
    failed=["dual_receipt.matrix[0].numeric_dtype",
            "dual_receipt.eigenvalue_data_present",
            "dual_receipt.claimed_min_eigenvalue_matches"])
add("neg_mat_010_ndim_1d", "matrix",
    "1-D array fails ndim check before any further matrix checks.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_1d.npy", [2], "float64")]),
    failed=["dual_receipt.matrix[0].ndim"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_011_empty_0x2", "matrix",
    "0x2 empty array passes shape/dtype then silently returns no matrix data.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_empty_0x2.npy", [0, 2], "float64")]),
    failed=_MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_012_nonhermitian", "matrix",
    "Non-Hermitian array fails hermitian and yields no data.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_nonhermitian.npy", [2, 2], "float64")]),
    failed=["dual_receipt.matrix[0].hermitian"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_013_nan_entries", "matrix",
    "Matrix .npy containing NaN fails finite and yields no data.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_nan.npy", [2, 2], "float64")]),
    failed=["dual_receipt.matrix[0].finite"] + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_014_nonpsd", "matrix",
    "diag(1,-1) matrix fails PSD; claimed min -1.0 matches computed -1.0.",
    lambda o: rec_update(
        o, claimed_min_eigenvalue=-1.0,
        matrices=[mat_entry("_matrices/dual_nonpsd.npy", [2, 2], "float64",
                            -1.0)]),
    failed=["dual_receipt.matrix[0].psd"])
add("neg_mat_015_min_eig_claim_mismatch", "matrix",
    "Entry claims min_eigenvalue 0.5 but computed value is 1.0.",
    lambda o: rec_matrix(o).update(min_eigenvalue=0.5),
    failed=["dual_receipt.matrix[0].min_eigenvalue_match"])
add("neg_mat_016_min_eig_claim_non_numeric", "matrix",
    "Entry min_eigenvalue string is non-numeric.",
    lambda o: rec_matrix(o).update(min_eigenvalue="1.0"),
    failed=["dual_receipt.matrix[0].min_eigenvalue_match"])
add("neg_mat_017_unsupported_suffix", "matrix",
    "Valid .npy bytes under .txt suffix fail format check.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_psd_as.txt", [2, 2], "float64")]),
    failed=["dual_receipt.matrix[0].format"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_018_npz_wrong_key", "matrix",
    "Requested .npz key Y_WRONG is absent.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_multi.npz", [2, 2], "float64", key="Y_WRONG")]),
    failed=["dual_receipt.matrix[0].npz_key"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_019_npz_ambiguous_no_key", "matrix",
    "Multi-array .npz without key is ambiguous.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_multi.npz", [2, 2], "float64")]),
    failed=["dual_receipt.matrix[0].npz_key"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_020_npz_dataset_3d", "matrix",
    ".npz selected dataset is 3-D, failing ndim.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_3d.npz", [2, 2, 2], "float64", key="arr_0")]),
    failed=["dual_receipt.matrix[0].ndim"]
    + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_021_corrupt_npy_load", "matrix",
    "Corrupt .npy header fails load.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_corrupt.npy", [2, 2], "float64")]),
    failed=["dual_receipt.matrix[0].load"] + _MISSING_MATRIX_DOWNSTREAM)
add("neg_mat_022_object_array_pickle", "matrix",
    "Object-dtype .npy requires pickle and is refused by allow_pickle=False.",
    lambda o: rec_update(o, matrices=[mat_entry(
        "_matrices/dual_object.npy", [2], "object")]),
    failed=["dual_receipt.matrix[0].load"] + _MISSING_MATRIX_DOWNSTREAM)

# Top-level "matrices" are also treated as PSD blocks by the verifier.
add("neg_tmat_001_nonpsd", "matrix",
    "Extra top-level matrices entry that is non-PSD fails matrix[0].psd.",
    lambda o: o.update(matrices=[mat_entry(
        "_matrices/dual_nonpsd.npy", [2, 2], "float64")]),
    failed=["matrix[0].psd"])
add("neg_tmat_002_bad_hash", "matrix",
    "Extra top-level matrices entry with bad sha256 fails matrix[0].sha256.",
    lambda o: o.update(matrices=[mat_entry(
        "_matrices/dual_psd.npy", [2, 2], "float64", 1.0, sha="0" * 64)]),
    failed=["matrix[0].sha256"])
add("neg_tmat_003_matrices_not_list", "matrix",
    "Top-level matrices object instead of list fails matrices.list.",
    lambda o: o.update(matrices={"not": "a list"}),
    failed=["matrices.list"])
add("len_tmat_004_valid_extra_matrix", "leniency_probe",
    "Extra valid top-level PSD matrix block is accepted alongside receipt.",
    lambda o: o.update(matrices=[mat_entry(
        "_matrices/dual_psd.npy", [2, 2], "float64", 1.0)]),
    ok=True, accepted=True)


# ===========================================================================
# J. Schema/tamper/JSON strictness at the npa_degree4 dispatch boundary.
# ===========================================================================
add("neg_schema_001_manifest_kind_unknown", "schema_tamper",
    "Unknown manifest_kind is rejected by dispatch with schema.kind.",
    lambda o: o.update(manifest_kind="npa_degree5"),
    kind="npa_degree5", failed=["schema.kind"])
add("neg_schema_002_manifest_kind_missing", "schema_tamper",
    "Missing manifest_kind is rejected by dispatch as unknown kind.",
    lambda o: drop(o, "manifest_kind"),
    kind="unknown", failed=["schema.kind"])
add("neg_schema_003_claim_id_missing", "schema_tamper",
    "Missing claim_id fails schema.claim_id.",
    lambda o: drop(o, "claim_id"), expected_id=None,
    failed=["schema.claim_id"])
add("neg_schema_004_claim_id_whitespace", "schema_tamper",
    "Whitespace-only claim_id is not a non-empty string.",
    lambda o: o.update(claim_id="   "), expected_id="   ",
    failed=["schema.claim_id"])
add("neg_schema_005_definition_empty_object", "schema_tamper",
    "Empty definition object fails schema.definition.",
    lambda o: o.update(definition={}), failed=["schema.definition"])
add("neg_schema_006_definition_empty_string", "schema_tamper",
    "Whitespace definition string fails schema.definition.",
    lambda o: o.update(definition="   "), failed=["schema.definition"])
add("neg_schema_007_definition_empty_list", "schema_tamper",
    "Empty definition list fails schema.definition.",
    lambda o: o.update(definition=[]), failed=["schema.definition"])
add("neg_schema_008_definition_missing", "schema_tamper",
    "Missing definition without moment_basis+localizers fails.",
    lambda o: drop(o, "definition"), failed=["schema.definition"])


def _raw_duplicate_level():
    obj = base_obj("neg_json_001_duplicate_key")
    text = json.dumps(obj, sort_keys=True, indent=2, allow_nan=False)
    return text.replace('"level": 4,', '"level": 4,\n  "level": 4,', 1) + "\n"


def _raw_trailing_garbage():
    obj = base_obj("neg_json_002_trailing_garbage")
    return json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\ngarbage\n"


def _raw_invalid_utf8():
    obj = base_obj("neg_json_003_invalid_utf8")
    data = (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
    return data.replace(b'"claim_id": "neg_json_003_invalid_utf8"',
                        b'"claim_id": "neg_json_003_invalid_utf8\xff"', 1)


add("neg_json_001_duplicate_key", "schema_tamper",
    "Duplicate JSON object key is rejected by strict parser.",
    raw=_raw_duplicate_level, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_json_002_trailing_garbage", "schema_tamper",
    "Trailing non-JSON garbage makes file invalid JSON.",
    raw=_raw_trailing_garbage, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_json_003_invalid_utf8", "schema_tamper",
    "Invalid UTF-8 byte is rejected by strict parser.",
    raw=_raw_invalid_utf8, kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_json_004_empty_file", "schema_tamper",
    "Empty file is not valid JSON.",
    raw=lambda: b"", kind="parse_error", expected_id=None,
    failed=["json.strict_parse"])
add("neg_json_005_non_object_list", "schema_tamper",
    "Top-level JSON array is not a manifest object.",
    raw=lambda: b"[1, 2, 3]\n", kind="unknown", expected_id=None,
    failed=["schema.kind"])


def write_fixtures() -> dict:
    """Regenerate all fixture files deterministically; return metadata."""
    global SHA
    MATRIX_DIR_SAFE = MATRIX_DIR.resolve()
    if not str(MATRIX_DIR_SAFE).startswith(str(ROOT.resolve()) + "/"):
        raise RuntimeError(f"refusing to clean outside worker dir: {MATRIX_DIR_SAFE}")
    if MANIFEST_DIR.exists():
        shutil.rmtree(MANIFEST_DIR)
    MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
    SHA = _write_matrix_files()

    manifest_hashes = {}
    for case in CASES:
        p = MANIFEST_DIR / (case["id"] + ".json")
        p.write_bytes(case["bytes"])
        manifest_hashes[case["id"]] = sha256_file(p)

    expected = {
        c["id"]: c["expect"] for c in CASES
    }
    meta = {
        "schema": "qd-p6-w04-npa04-fixture-metadata/1",
        "fixture_count": len(CASES),
        "manifest_dir": "fixtures/manifests",
        "matrix_dir": "fixtures/manifests/_matrices",
        "cases": [
            {"id": c["id"], "category": c["category"],
             "description": c["description"]}
            for c in CASES
        ],
        "manifest_sha256": manifest_hashes,
        "matrix_sha256": SHA,
        "expected": expected,
        "categories": sorted({c["category"] for c in CASES}),
    }
    (FIXTURES / "metadata.json").write_text(
        json.dumps(meta, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return meta


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    meta = write_fixtures()
    if not args.quiet:
        cats = {}
        for c in CASES:
            cats[c["category"]] = cats.get(c["category"], 0) + 1
        print(f"wrote {meta['fixture_count']} manifests under {MANIFEST_DIR}")
        print(f"wrote {len(meta['matrix_sha256'])} matrix fixtures under {MATRIX_DIR}")
        print("categories: " + ", ".join(f"{k}={v}" for k, v in sorted(cats.items())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
