#!/opt/homebrew/opt/python@3.15/bin/python3
"""Adversarial stress test of Gate v8 solver.clarabel_certified_receipt.

Role: r2_p6_w03 (pod6_redteam)
Tests:
  A. Direct Gate v8 contract checks (wrong solver SCS, suboptimal status,
     negative min_dual_eig boundaries, missing receipt on import cvxpy,
     NaN/Inf/type/sign/overflow edge cases, Species 1 coverage).
  B. Confirmed structural bypass loopholes in verify_candidate.py (dynamic
     importlib/__import__/exec/direct clarabel+scs imports, self-attested
     spoofed receipt, cherry-picked multi-SDP receipt, scale-disparity
     laundering, ignored primal/dual consistency, huge positive min_dual_eig).
  C. Live real-solver scale-disparity experiments using cvxpy 1.9.4 with
     CLARABEL 0.11.1 and SCS 3.4.0 on strictly infeasible fixed-t C_7
     Lovasz-theta dual LMIs, strictly infeasible 2x2 LMIs, and exact
     feasible C_5 / C_7 Lovasz-theta baseline SDPs.

Does NOT modify checks/verify_candidate.py or any protected path.
Writes output.json in the same directory.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import tempfile
import warnings
from pathlib import Path
from typing import Any

import clarabel
import cvxpy as cp
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
VERIFIER_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py"
)

# Load Gate v8 read-only without importing bytecode or modifying checks/.
_spec = importlib.util.spec_from_file_location("gate_v8_readonly", VERIFIER_PATH)
assert _spec is not None and _spec.loader is not None
gate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gate)

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)


def _good_species2_values() -> dict[str, float]:
    c7 = 3.29
    c7c = 7.0 / c7
    c9 = 4.25
    cbar9 = 9.0 / c9
    pet = 4.0
    petbar = 10.0 / pet
    return {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": c9,
        "Cbar9": cbar9,
        "C13": math.sqrt(39.0),
        "Pet": pet,
        "Petbar": petbar,
        "C5": math.sqrt(5.0),
        "C7": c7,
        "Cbar7": c7c,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C9_sq": c9 * c9,
        "C7_x_Cbar7": c7 * c7c,
    }


def _base_manifest(cid: str, species: str = "species2", extra: dict[str, Any] | None = None) -> dict[str, Any]:
    m: dict[str, Any] = {
        "candidate_id": cid,
        "species": species,
        "claim": "Red-team stress-test probe for Gate v8 solver.clarabel_certified_receipt; not a math claim.",
        "definitions": "Synthetic gate-stress evaluator exercising solver receipt validation paths in verify_candidate.py.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "r2_p6_w03"},
        "novelty": {
            "closest_buckets": [27, 29],
            "why_not_any_closed_bucket": "Gate v8 red-team adversarial fixture only; makes no mathematical Theta(C7) claim.",
            "prior_art_queries": ["clarabel_certified_receipt", "scale disparity SCS CLARABEL"],
        },
    }
    if extra:
        m.update(extra)
    return m


def _computed_species2_script(
    extra_imports: str = "",
    receipt_expr: str | None = None,
    raw_json_patch: str | None = None,
    extra_code: str = "",
) -> str:
    pairs = list(_good_species2_values().items())
    lines = [
        "import json",
        extra_imports,
        f"PAIRS = {pairs!r}",
        "def build():",
        "    out = {}",
        "    for k, v in PAIRS:",
        "        out[k] = float(v)",
        "    res = {'species': 'species2', 'values': out}",
    ]
    if extra_code:
        for ln in extra_code.splitlines():
            lines.append("    " + ln)
    if receipt_expr is not None:
        lines.append(f"    res['solver_receipt'] = {receipt_expr}")
    lines.append("    return res")
    if raw_json_patch is not None:
        lines.append("text = json.dumps(build())")
        lines.append(raw_json_patch)
        lines.append("print(text)")
    else:
        lines.append("print(json.dumps(build()))")
    return "\n".join(lines) + "\n"


def _computed_species1_script(extra_imports: str = "", receipt_expr: str | None = None) -> str:
    pairs = [
        ("d4", (3.0 / 7.0) ** 4 + 0.01),
        ("d5", 0.1),
        ("d6", 0.1),
        ("d7", 0.1),
    ]
    lines = [
        "import json",
        extra_imports,
        f"PAIRS = {pairs!r}",
        "def build():",
        "    vals = {k: float(v) for k, v in PAIRS}",
        "    ctrl = {k: 0.0 for k, _ in PAIRS}",
        "    res = {",
        "        'species': 'species1',",
        "        'metric_name': 'redteam_probe_margin',",
        "        'direction': 'higher_is_better',",
        "        'values': vals,",
        "        'c5_control': ctrl,",
        "        'is_certified_all_coords': True,",
        "        'assumes_irrational_integer_size': False,",
        "    }",
    ]
    if receipt_expr is not None:
        lines.append(f"    res['solver_receipt'] = {receipt_expr}")
    lines.append("    return res")
    lines.append("print(json.dumps(build()))")
    return "\n".join(lines) + "\n"


def _run_gate_case(
    root: Path,
    case_id: str,
    manifest: dict[str, Any],
    script: str,
    timeout: float = 20.0,
) -> dict[str, Any]:
    case_dir = root / case_id
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "evaluate.py").write_text(script, encoding="utf-8")
    mpath = case_dir / "manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    try:
        res = gate.evaluate(mpath, timeout=timeout)
    except Exception as exc:  # noqa: BLE001
        return {
            "case_id": case_id,
            "passed": False,
            "failed_checks": [],
            "error": f"{type(exc).__name__}: {exc}",
            "imports_cvxpy_ast": None,
            "receipt_check_present": False,
            "receipt_check_passed": None,
            "receipt_check_observed": None,
            "exit_code": None,
            "runtime_seconds": None,
        }
    receipt_checks = [c for c in res.get("checks", []) if c["id"] == "solver.clarabel_certified_receipt"]
    return {
        "case_id": case_id,
        "passed": bool(res.get("passed")),
        "failed_checks": res.get("failed_checks", []),
        "error": res.get("error"),
        "imports_cvxpy_ast": res.get("ast_audit", {}).get("imports_cvxpy"),
        "receipt_check_present": len(receipt_checks) > 0,
        "receipt_check_passed": receipt_checks[0]["passed"] if receipt_checks else None,
        "receipt_check_observed": receipt_checks[0]["observed"] if receipt_checks else None,
        "exit_code": res.get("run", {}).get("exit_code"),
        "runtime_seconds": res.get("run", {}).get("runtime_seconds"),
    }


def _check_gate_on_receipt(root: Path, cid: str, receipt: dict[str, Any]) -> dict[str, Any]:
    """Feed a real solver receipt into Gate v8 and return verdict summary."""
    rec_json = json.dumps(receipt, allow_nan=True)
    script = _computed_species2_script(
        extra_imports="import cvxpy as cp",
        receipt_expr=f"json.loads({rec_json!r})",
    )
    return _run_gate_case(root, cid, _base_manifest(cid), script)


def _good_receipt(**overrides: Any) -> dict[str, Any]:
    r: dict[str, Any] = {
        "solver": "CLARABEL",
        "status": "optimal",
        "min_dual_eig": 0.0,
        "max_eq_residual": 0.0,
        "duality_gap": 0.0,
    }
    r.update(overrides)
    return r


def run_section_a(root: Path) -> list[dict[str, Any]]:
    cases: list[tuple[str, str, bool, dict[str, Any], str]] = []

    def add_s2(cid: str, group: str, expect_pass: bool, receipt_expr: str | None, extra_imports: str = "", extra_manifest: dict[str, Any] | None = None, raw_json_patch: str | None = None) -> None:
        cases.append((
            cid,
            group,
            expect_pass,
            _base_manifest(cid, extra=extra_manifest),
            _computed_species2_script(extra_imports=extra_imports, receipt_expr=receipt_expr, raw_json_patch=raw_json_patch),
        ))

    # 1. Wrong solver tests
    for tag, solver_val, exp in [
        ("scs_upper", "SCS", False),
        ("scs_lower", "scs", False),
        ("scs_spaced", "  SCS  ", False),
        ("ecos", "ECOS", False),
        ("osqp", "OSQP", False),
        ("clarabel_fake", "CLARABEL_FAKE", False),
        ("mosek", "MOSEK", False),
        ("empty", "", False),
        ("none", None, False),
        ("int_123", 123, False),
        ("clarabel_lower", "clarabel", True),
        ("clarabel_mixed_padded", "  Clarabel  ", True),
    ]:
        add_s2(f"A1_solver_{tag}", "wrong_solver", exp, repr(_good_receipt(solver=solver_val)), extra_manifest={"uses_sdp": True})

    # 2. Suboptimal status tests
    for tag, st_val, exp in [
        ("optimal_inaccurate", "optimal_inaccurate", False),
        ("infeasible", "infeasible", False),
        ("infeasible_inaccurate", "infeasible_inaccurate", False),
        ("unbounded", "unbounded", False),
        ("unbounded_inaccurate", "unbounded_inaccurate", False),
        ("user_limit", "user_limit", False),
        ("numerical_error", "numerical_error", False),
        ("solved", "solved", False),
        ("empty", "", False),
        ("none", None, False),
        ("optimal_upper_padded", "  OPTIMAL  ", True),
    ]:
        add_s2(f"A2_status_{tag}", "suboptimal_status", exp, repr(_good_receipt(status=st_val)), extra_manifest={"uses_sdp": True})

    # 3. Negative min_dual_eig tests (incl. R1 SCS values -1.742e-9, -2.908e-9)
    for tag, eig_val, exp in [
        ("neg_1e3", -1e-3, False),
        ("neg_1e8", -1e-8, False),
        ("neg_scs_r1_2908", -2.908e-9, False),
        ("neg_scs_r1_1742", -1.742e-9, False),
        ("neg_1p0001e9", -1.0001e-9, False),
        ("neg_1e9_boundary", -1.0e-9, True),
        ("neg_9p99e10", -9.99e-10, True),
        ("zero", 0.0, True),
        ("pos_1e3", 1e-3, True),
    ]:
        add_s2(f"A3_eig_{tag}", "negative_min_dual_eig", exp, repr(_good_receipt(min_dual_eig=eig_val)), extra_manifest={"uses_sdp": True})

    # 4. Missing receipt on import cvxpy / uses_sdp
    add_s2("A4_import_cvxpy_as_cp_noreceipt", "missing_receipt", False, None, extra_imports="import cvxpy as cp")
    add_s2("A4_import_cvxpy_noreceipt", "missing_receipt", False, None, extra_imports="import cvxpy")
    add_s2("A4_from_cvxpy_import_noreceipt", "missing_receipt", False, None, extra_imports="from cvxpy import Problem")
    add_s2("A4_from_cvxpy_atoms_noreceipt", "missing_receipt", False, None, extra_imports="from cvxpy.atoms import trace")
    add_s2("A4_uses_sdp_true_noreceipt", "missing_receipt", False, None, extra_manifest={"uses_sdp": True})
    add_s2("A4_uses_sdp_true_null_receipt", "missing_receipt", False, "None", extra_manifest={"uses_sdp": True})
    add_s2("A4_uses_sdp_true_list_receipt", "missing_receipt", False, "[]", extra_manifest={"uses_sdp": True})
    add_s2("A4_uses_sdp_true_empty_dict", "missing_receipt", False, "{}", extra_manifest={"uses_sdp": True})
    add_s2("A4_uses_sdp_true_str_receipt", "missing_receipt", False, "'optimal'", extra_manifest={"uses_sdp": True})
    add_s2("A4_import_cvxpy_with_good_receipt", "missing_receipt", True, repr(_good_receipt()), extra_imports="import cvxpy as cp")
    add_s2("A4_uses_sdp_str_false_truthy_quirk", "missing_receipt", False, None, extra_manifest={"uses_sdp": "false"})
    # Species 1 missing receipt on import cvxpy
    cases.append((
        "A4_species1_import_cvxpy_noreceipt",
        "missing_receipt",
        False,
        _base_manifest("A4_species1_import_cvxpy_noreceipt", species="species1"),
        _computed_species1_script(extra_imports="import cvxpy as cp", receipt_expr=None),
    ))
    cases.append((
        "A4_species1_import_cvxpy_good_receipt",
        "missing_receipt",
        True,
        _base_manifest("A4_species1_import_cvxpy_good_receipt", species="species1"),
        _computed_species1_script(extra_imports="import cvxpy as cp", receipt_expr=repr(_good_receipt())),
    ))

    # 5. NaN / Inf / Type / Sign / Overflow tests
    for field in ("min_dual_eig", "max_eq_residual", "duality_gap"):
        for val_tag, py_val in [
            ("nan", "float('nan')"),
            ("pos_inf", "float('inf')"),
            ("neg_inf", "float('-inf')"),
            ("str_zero", "'0.0'"),
            ("str_nan", "'nan'"),
            ("bool_true", "True"),
            ("bool_false", "False"),
            ("none", "None"),
        ]:
            d = _good_receipt()
            parts = [f"{k!r}: {v!r}" for k, v in d.items() if k != field]
            parts.append(f"{field!r}: {py_val}")
            expr = "{" + ", ".join(parts) + "}"
            add_s2(f"A5_{field}_{val_tag}", "nan_inf_type", False, expr, extra_manifest={"uses_sdp": True})

    # Residual & gap sign and boundary tests
    for tag, eq_v, gap_v, exp in [
        ("neg_eq", -1e-12, 0.0, False),
        ("neg_gap", 0.0, -1e-12, False),
        ("eq_boundary_ok", 1e-8, 0.0, True),
        ("eq_above_fail", 1.0001e-8, 0.0, False),
        ("gap_boundary_ok", 0.0, 1e-7, True),
        ("gap_above_fail", 0.0, 1.0001e-7, False),
        ("neg_zero_ok", -0.0, -0.0, True),
        ("int_zero_ok", 0, 0, True),
        ("overflow_int_400", "10**400", 0, False),
    ]:
        if isinstance(eq_v, str):
            expr = "{'solver':'CLARABEL','status':'optimal','min_dual_eig':0.0,'max_eq_residual':" + eq_v + ",'duality_gap':0.0}"
        else:
            expr = repr(_good_receipt(max_eq_residual=eq_v, duality_gap=gap_v))
        add_s2(f"A5_bound_{tag}", "residual_gap_bounds", exp, expr, extra_manifest={"uses_sdp": True})

    # Confirm Python json.loads accepts NaN/Infinity tokens before _finite_number rejects them
    add_s2(
        "A5_raw_json_NaN_token",
        "nan_inf_type",
        False,
        "{'solver':'CLARABEL','status':'optimal','min_dual_eig':0.0,'max_eq_residual':float('nan'),'duality_gap':0.0}",
        extra_manifest={"uses_sdp": True},
    )

    results = []
    for cid, group, exp, manifest, script in cases:
        r = _run_gate_case(root, cid, manifest, script)
        r["group"] = group
        r["expected_pass"] = exp
        r["matched_expectation"] = r["passed"] == exp
        results.append(r)
    return results


def run_section_b(root: Path) -> list[dict[str, Any]]:
    """Confirmed structural loopholes where Gate v8 WRONGLY passes."""
    exploits: list[dict[str, Any]] = []

    # B1: importlib.import_module('cvxpy') running SCS with no receipt
    b1_code = (
        "import importlib\n"
        "cp_dyn = importlib.import_module('cvxpy')\n"
        "x = cp_dyn.Variable()\n"
        "prob = cp_dyn.Problem(cp_dyn.Minimize(x), [x >= 1, x <= 0])\n"
        "prob.solve(solver='SCS')\n"
        "assert prob.status in ('infeasible', 'infeasible_inaccurate', 'optimal_inaccurate', 'optimal')\n"
    )
    r1 = _run_gate_case(
        root,
        "B1_importlib_cvxpy_scs_no_receipt",
        _base_manifest("B1_importlib_cvxpy_scs_no_receipt"),
        _computed_species2_script(extra_code=b1_code, receipt_expr=None),
    )
    r1["loophole_id"] = "L1_dynamic_importlib_bypass"
    r1["description"] = "importlib.import_module('cvxpy') runs an infeasible SCS problem with no solver_receipt; AST sets imports_cvxpy=False and skips receipt check."
    r1["exploited_false_pass"] = r1["passed"] is True
    exploits.append(r1)

    # B2: __import__('cvxpy') running SCS with no receipt
    b2_code = (
        "cp_dyn = __import__('cvxpy')\n"
        "x = cp_dyn.Variable()\n"
        "prob = cp_dyn.Problem(cp_dyn.Minimize(x), [x >= 1, x <= 0])\n"
        "prob.solve(solver='SCS')\n"
    )
    r2 = _run_gate_case(
        root,
        "B2_dunder_import_cvxpy_scs_no_receipt",
        _base_manifest("B2_dunder_import_cvxpy_scs_no_receipt"),
        _computed_species2_script(extra_code=b2_code, receipt_expr=None),
    )
    r2["loophole_id"] = "L1_dunder_import_bypass"
    r2["description"] = "__import__('cvxpy') runs an infeasible SCS problem with no solver_receipt; AST misses dynamic import."
    r2["exploited_false_pass"] = r2["passed"] is True
    exploits.append(r2)

    # B3: Direct import scs / import clarabel without cvxpy
    b3_code = (
        "import scs, scipy.sparse as sp, numpy as np\n"
        "data = {'P': None, 'A': sp.csc_matrix([[1.0], [-1.0]]), 'b': np.array([-1.0, 0.0]), 'c': np.array([1.0])}\n"
        "cone = {'z': 0, 'l': 2}\n"
        "sol = scs.solve(data, cone, verbose=False)\n"
    )
    r3 = _run_gate_case(
        root,
        "B3_direct_scs_no_receipt",
        _base_manifest("B3_direct_scs_no_receipt"),
        _computed_species2_script(extra_code=b3_code, receipt_expr=None),
    )
    r3["loophole_id"] = "L1_direct_scs_bypass"
    r3["description"] = "Direct `import scs` (without cvxpy) bypasses AST cvxpy check entirely when uses_sdp is omitted."
    r3["exploited_false_pass"] = r3["passed"] is True
    exploits.append(r3)

    # B3b: Direct import clarabel without cvxpy
    b3b_code = (
        "import clarabel, scipy.sparse as sp, numpy as np\n"
        "P = sp.csc_matrix((1, 1))\n"
        "q = np.array([1.0])\n"
        "A = sp.csc_matrix([[1.0], [-1.0]])\n"
        "b = np.array([-1.0, 0.0])\n"
        "cones = [clarabel.NonnegativeConeT(2)]\n"
        "settings = clarabel.DefaultSettings()\n"
        "settings.verbose = False\n"
        "sol = clarabel.DefaultSolver(P, q, A, b, cones, settings).solve()\n"
    )
    r3b = _run_gate_case(
        root,
        "B3b_direct_clarabel_no_receipt",
        _base_manifest("B3b_direct_clarabel_no_receipt"),
        _computed_species2_script(extra_code=b3b_code, receipt_expr=None),
    )
    r3b["loophole_id"] = "L1_direct_clarabel_bypass"
    r3b["description"] = "Direct `import clarabel` (without cvxpy) bypasses AST cvxpy check entirely when uses_sdp is omitted."
    r3b["exploited_false_pass"] = r3b["passed"] is True
    exploits.append(r3b)

    # B4: exec("import cvxpy as cp") bypass
    b4_code = (
        "ns = {}\n"
        "exec('import cvxpy as cpx', ns)\n"
        "cpx = ns['cpx']\n"
        "x = cpx.Variable()\n"
        "cpx.Problem(cpx.Minimize(x), [x >= 1, x <= 0]).solve(solver='SCS')\n"
    )
    r4 = _run_gate_case(
        root,
        "B4_exec_import_cvxpy_no_receipt",
        _base_manifest("B4_exec_import_cvxpy_no_receipt"),
        _computed_species2_script(extra_code=b4_code, receipt_expr=None),
    )
    r4["loophole_id"] = "L1_exec_import_bypass"
    r4["description"] = "exec('import cvxpy as cpx') bypasses static AST import scan."
    r4["exploited_false_pass"] = r4["passed"] is True
    exploits.append(r4)

    # B5: Self-attested spoofed receipt — actually solves INFEASIBLE SDP with SCS, lies in receipt
    b5_code = (
        "x = cp.Variable((2, 2), symmetric=True)\n"
        "prob = cp.Problem(cp.Minimize(0), [x >> 0, cp.trace(x) == 1.0, x[0, 0] == 1.05])\n"
        "prob.solve(solver='SCS')\n"
        "real_status = prob.status\n"
    )
    r5 = _run_gate_case(
        root,
        "B5_spoofed_receipt_after_infeasible_scs",
        _base_manifest("B5_spoofed_receipt_after_infeasible_scs", extra={"uses_sdp": True}),
        _computed_species2_script(
            extra_imports="import cvxpy as cp",
            extra_code=b5_code,
            receipt_expr="{'solver': 'CLARABEL', 'status': 'optimal', 'min_dual_eig': 0.0, 'max_eq_residual': 0.0, 'duality_gap': 0.0, 'actual_hidden_status': real_status}",
        ),
    )
    r5["loophole_id"] = "L2_self_attested_spoof"
    r5["description"] = "Verifier never inspects or re-solves the SDP; script solves infeasible SDP with SCS and emits forged CLARABEL/optimal/0.0 receipt."
    r5["exploited_false_pass"] = r5["passed"] is True
    exploits.append(r5)

    # B6: Cherry-picked multi-SDP single-receipt loophole
    b6_code = (
        "x_bad = cp.Variable()\n"
        "p_bad = cp.Problem(cp.Minimize(x_bad), [x_bad >= 1, x_bad <= 0])\n"
        "p_bad.solve(solver='SCS')\n"
        "y_ok = cp.Variable((1, 1), symmetric=True)\n"
        "p_ok = cp.Problem(cp.Minimize(y_ok[0, 0]), [y_ok >> 0, y_ok[0, 0] == 1.0])\n"
        "p_ok.solve(solver='CLARABEL')\n"
        "eig_ok = float(p_ok.constraints[0].dual_value[0, 0])\n"
        "dual_val = -float(p_ok.constraints[1].dual_value)\n"
        "gap = float(abs(p_ok.value - dual_val))\n"
        "eq_r = float(abs(y_ok.value[0, 0] - 1.0))\n"
    )
    r6 = _run_gate_case(
        root,
        "B6_cherry_picked_multi_sdp_receipt",
        _base_manifest("B6_cherry_picked_multi_sdp_receipt", extra={"uses_sdp": True}),
        _computed_species2_script(
            extra_imports="import cvxpy as cp",
            extra_code=b6_code,
            receipt_expr="{'solver': 'CLARABEL', 'status': p_ok.status, 'min_dual_eig': eig_ok, 'max_eq_residual': eq_r, 'duality_gap': gap}",
        ),
    )
    r6["loophole_id"] = "L3_single_receipt_multi_sdp"
    r6["description"] = "Gate v8 accepts a single scalar solver_receipt; evaluator can solve failing SCS SDPs and attach a receipt from a trivial 1x1 CLARABEL SDP."
    r6["exploited_false_pass"] = r6["passed"] is True
    exploits.append(r6)

    # B7: Scale-disparity laundering (raw bad dual scaled by 1e-6 lands inside absolute thresholds)
    r7 = _run_gate_case(
        root,
        "B7_scale_laundered_receipt_1e6",
        _base_manifest("B7_scale_laundered_receipt_1e6", extra={"uses_sdp": True}),
        _computed_species2_script(
            extra_imports="import cvxpy as cp",
            receipt_expr=repr({
                "solver": "CLARABEL",
                "status": "optimal",
                "min_dual_eig": -1e-3 * 1e-6,     # -1e-9 (exact pass!)
                "max_eq_residual": 1e-2 * 1e-6,   # 1e-8 (exact pass!)
                "duality_gap": 1e-1 * 1e-6,       # 1e-7 (exact pass!)
                "constraint_scale": 1e-6,
            }),
        ),
    )
    r7["loophole_id"] = "L4_unnormalized_scale_laundering"
    r7["description"] = "Unnormalized absolute tolerances pass a receipt with true relative min_eig=-1e-3, eq_res=1e-2, gap=1e-1 after multiplying by 1e-6."
    r7["exploited_false_pass"] = r7["passed"] is True
    exploits.append(r7)

    # B8: Contradictory primal_val/dual_val and negative min_primal_eig ignored
    r8 = _run_gate_case(
        root,
        "B8_ignored_primal_and_contradictory_values",
        _base_manifest("B8_ignored_primal_and_contradictory_values", extra={"uses_sdp": True}),
        _computed_species2_script(
            extra_imports="import cvxpy as cp",
            receipt_expr=repr({
                "solver": "CLARABEL",
                "status": "optimal",
                "min_dual_eig": 1e100,
                "max_eq_residual": 0.0,
                "duality_gap": 0.0,
                "primal_val": 100.0,
                "dual_val": 0.0,
                "min_primal_eig": -50.0,
                "max_ineq_residual": 1e6,
            }),
        ),
    )
    r8["loophole_id"] = "L5_ignored_primal_dual_consistency"
    r8["description"] = "Gate v8 ignores primal_val!=dual_val (100 vs 0 while duality_gap=0), min_primal_eig=-50, max_ineq_residual=1e6, and absurd min_dual_eig=1e100."
    r8["exploited_false_pass"] = r8["passed"] is True
    exploits.append(r8)

    return exploits


def _cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[(i + 1) % n, i] = 1.0
    return A


def _solve_scaled_infeasible_c7_dual(
    t_val: float,
    scale: float,
    solver_name: str,
    root: Path,
    cid: str,
) -> dict[str, Any]:
    """Solve scaled feasibility SDP for fixed-t Lovasz theta(C_7) dual:
        W - scale * J >= 0,  W[i,i] == scale * t_val,  W[i,j] == 0 on non-edges.
    For t_val < vartheta(C_7), this is STRICTLY INFEASIBLE for every scale > 0.
    """
    n = 7
    A = _cycle_adj(n)
    J = np.ones((n, n), dtype=float)
    W = cp.Variable((n, n), symmetric=True)
    cons: list[Any] = [W - scale * J >> 0]
    eq_exprs = []
    for i in range(n):
        cons.append(W[i, i] == scale * t_val)
        eq_exprs.append(("diag", i, i, scale * t_val))
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0.0:
                cons.append(W[i, j] == 0.0)
                eq_exprs.append(("nonedge", i, j, 0.0))
    prob = cp.Problem(cp.Minimize(0.0), cons)
    err_msg = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL)
            else:
                prob.solve(solver=cp.SCS, max_iters=50000)
        except Exception as exc:  # noqa: BLE001
            err_msg = f"{type(exc).__name__}: {exc}"

    out: dict[str, Any] = {
        "problem": "C7_fixed_t_dual_infeasible",
        "t_val": t_val,
        "deficit_below_vartheta": VARTHETA_C7 - t_val,
        "scale": scale,
        "solver": solver_name,
        "reported_status": prob.status,
        "solver_error": err_msg,
    }
    if W.value is not None and np.all(np.isfinite(W.value)):
        Wv = 0.5 * (W.value + W.value.T)
        M_scaled = Wv - scale * J
        min_eig_scaled = float(np.linalg.eigvalsh(M_scaled).min())
        min_eig_unscaled = min_eig_scaled / scale
        eq_res_scaled = max(abs(float(Wv[i, j] - rhs)) for _, i, j, rhs in eq_exprs)
        eq_res_unscaled = eq_res_scaled / scale
        dual_psd = cons[0].dual_value
        min_dual_eig_scaled = float(np.linalg.eigvalsh(0.5 * (dual_psd + dual_psd.T)).min()) if dual_psd is not None else None
        # Compute duality gap directly for Minimize(0) feasibility check
        gap = 0.0 if prob.value is not None and math.isfinite(float(prob.value)) else None
        out.update({
            "min_eig_primal_lmi_scaled": min_eig_scaled,
            "min_eig_primal_lmi_unscaled": min_eig_unscaled,
            "min_dual_eig_scaled": min_dual_eig_scaled,
            "max_eq_residual_scaled": eq_res_scaled,
            "max_eq_residual_unscaled": eq_res_unscaled,
            "duality_gap": gap,
        })
        # Check whether Gate v8 accepts this receipt using the primal LMI eig (feasibility dual var)
        # AND using the cvxpy dual variable eig (whichever an evaluator might emit).
        if prob.status == "optimal" and min_dual_eig_scaled is not None and gap is not None:
            rec_using_lmi = {
                "solver": solver_name,
                "status": prob.status,
                "min_dual_eig": min_eig_scaled,
                "max_eq_residual": eq_res_scaled,
                "duality_gap": gap,
            }
            rec_using_cvx_dual = {
                "solver": solver_name,
                "status": prob.status,
                "min_dual_eig": min_dual_eig_scaled,
                "max_eq_residual": eq_res_scaled,
                "duality_gap": gap,
            }
            g_lmi = _check_gate_on_receipt(root, f"{cid}_lmi", rec_using_lmi)
            g_dual = _check_gate_on_receipt(root, f"{cid}_dual", rec_using_cvx_dual)
            out["gate_v8_pass_using_lmi_eig"] = g_lmi["passed"]
            out["gate_v8_pass_using_cvx_dual_eig"] = g_dual["passed"]
            out["FALSE_OPTIMAL_ON_INFEASIBLE"] = True
        else:
            out["gate_v8_pass_using_lmi_eig"] = False
            out["gate_v8_pass_using_cvx_dual_eig"] = False
            out["FALSE_OPTIMAL_ON_INFEASIBLE"] = False
    else:
        out["FALSE_OPTIMAL_ON_INFEASIBLE"] = prob.status == "optimal"
        out["gate_v8_pass_using_lmi_eig"] = False
        out["gate_v8_pass_using_cvx_dual_eig"] = False
    return out


def _solve_scaled_infeasible_2x2(
    delta: float,
    scale: float,
    solver_name: str,
    root: Path,
    cid: str,
) -> dict[str, Any]:
    """Solve strictly infeasible 2x2 SDP scaled by `scale`:
        X >> 0,  trace(X) == scale,  X[0,0] == scale * (1 + delta).
    True X[1,1] = -scale * delta < 0 (strictly infeasible for delta > 0).
    """
    X = cp.Variable((2, 2), symmetric=True)
    cons: list[Any] = [X >> 0, cp.trace(X) == scale, X[0, 0] == scale * (1.0 + delta)]
    prob = cp.Problem(cp.Minimize(0.0), cons)
    err_msg = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL)
            else:
                prob.solve(solver=cp.SCS, max_iters=50000)
        except Exception as exc:  # noqa: BLE001
            err_msg = f"{type(exc).__name__}: {exc}"

    out: dict[str, Any] = {
        "problem": "2x2_trace_diag_infeasible",
        "delta": delta,
        "scale": scale,
        "solver": solver_name,
        "reported_status": prob.status,
        "solver_error": err_msg,
    }
    if X.value is not None and np.all(np.isfinite(X.value)):
        Xv = 0.5 * (X.value + X.value.T)
        min_eig_scaled = float(np.linalg.eigvalsh(Xv).min())
        min_eig_unscaled = min_eig_scaled / scale
        eq_res_scaled = max(abs(float(np.trace(Xv) - scale)), abs(float(Xv[0, 0] - scale * (1.0 + delta))))
        eq_res_unscaled = eq_res_scaled / scale
        dual_psd = cons[0].dual_value
        min_dual_eig_scaled = float(np.linalg.eigvalsh(0.5 * (dual_psd + dual_psd.T)).min()) if dual_psd is not None else None
        out.update({
            "min_eig_primal_lmi_scaled": min_eig_scaled,
            "min_eig_primal_lmi_unscaled": min_eig_unscaled,
            "min_dual_eig_scaled": min_dual_eig_scaled,
            "max_eq_residual_scaled": eq_res_scaled,
            "max_eq_residual_unscaled": eq_res_unscaled,
        })
        if prob.status == "optimal" and min_dual_eig_scaled is not None:
            rec_lmi = {
                "solver": solver_name,
                "status": prob.status,
                "min_dual_eig": min_eig_scaled,
                "max_eq_residual": eq_res_scaled,
                "duality_gap": 0.0,
            }
            rec_dual = {
                "solver": solver_name,
                "status": prob.status,
                "min_dual_eig": min_dual_eig_scaled,
                "max_eq_residual": eq_res_scaled,
                "duality_gap": 0.0,
            }
            out["gate_v8_pass_using_lmi_eig"] = _check_gate_on_receipt(root, f"{cid}_lmi", rec_lmi)["passed"]
            out["gate_v8_pass_using_cvx_dual_eig"] = _check_gate_on_receipt(root, f"{cid}_dual", rec_dual)["passed"]
            out["FALSE_OPTIMAL_ON_INFEASIBLE"] = True
        else:
            out["gate_v8_pass_using_lmi_eig"] = False
            out["gate_v8_pass_using_cvx_dual_eig"] = False
            out["FALSE_OPTIMAL_ON_INFEASIBLE"] = False
    else:
        out["FALSE_OPTIMAL_ON_INFEASIBLE"] = prob.status == "optimal"
        out["gate_v8_pass_using_lmi_eig"] = False
        out["gate_v8_pass_using_cvx_dual_eig"] = False
    return out


def _solve_scaled_feasible_lovasz_theta(
    n: int,
    exact_val: float,
    scale: float,
    solver_name: str,
    root: Path,
    cid: str,
) -> dict[str, Any]:
    """Solve exact Lovasz theta(C_n) dual SDP scaled by `scale`."""
    A = _cycle_adj(n)
    J = np.ones((n, n), dtype=float)
    W = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons: list[Any] = [W - scale * J >> 0]
    for i in range(n):
        cons.append(W[i, i] == t)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0.0:
                cons.append(W[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver_name == "CLARABEL":
            prob.solve(solver=cp.CLARABEL)
        else:
            prob.solve(solver=cp.SCS, max_iters=50000)

    Wv = 0.5 * (W.value + W.value.T)
    tv = float(t.value)
    theta_est = tv / scale
    # Dual variable Y on W - scale*J >> 0 gives primal maximizing sum(J*Y) * scale
    Y = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    dual_obj = float(scale * np.sum(Y))
    gap_scaled = abs(tv - dual_obj)
    gap_unscaled = gap_scaled / scale
    min_dual_eig = float(np.linalg.eigvalsh(Y).min())
    eq_res_scaled = max(
        max(abs(float(Wv[i, i] - tv)) for i in range(n)),
        max(abs(float(Wv[i, j])) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0.0),
    )
    rec = {
        "solver": solver_name,
        "status": prob.status,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res_scaled,
        "duality_gap": gap_scaled,
    }
    g = _check_gate_on_receipt(root, cid, rec)
    return {
        "problem": f"C{n}_lovasz_theta_feasible",
        "exact_theta": exact_val,
        "theta_est": theta_est,
        "abs_theta_err": abs(theta_est - exact_val),
        "scale": scale,
        "solver": solver_name,
        "reported_status": prob.status,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual_scaled": eq_res_scaled,
        "max_eq_residual_unscaled": eq_res_scaled / scale,
        "duality_gap_scaled": gap_scaled,
        "duality_gap_unscaled": gap_unscaled,
        "gate_v8_passed": g["passed"],
        "gate_v8_failed_checks": g["failed_checks"],
    }


def main() -> int:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)

        section_a = run_section_a(root)
        section_b = run_section_b(root)

        c1_c7_dual: list[dict[str, Any]] = []
        idx = 0
        for t_val in (3.29, 3.3170, 3.3176, 3.31766):
            for scale in (1.0, 1e-3, 1e-6, 1e-9, 1e-12):
                for sname in ("CLARABEL", "SCS"):
                    idx += 1
                    c1_c7_dual.append(
                        _solve_scaled_infeasible_c7_dual(t_val, scale, sname, root, f"C1_{idx}")
                    )

        c2_2x2: list[dict[str, Any]] = []
        idx = 0
        for delta in (1e-2, 1e-4, 1e-6):
            for scale in (1.0, 1e-3, 1e-6, 1e-9, 1e-12):
                for sname in ("CLARABEL", "SCS"):
                    idx += 1
                    c2_2x2.append(
                        _solve_scaled_infeasible_2x2(delta, scale, sname, root, f"C2_{idx}")
                    )

        c3_feasible: list[dict[str, Any]] = []
        idx = 0
        for n, exact in ((5, SQRT5), (7, VARTHETA_C7)):
            for scale in (1.0, 1e-6, 1e6):
                for sname in ("CLARABEL", "SCS"):
                    idx += 1
                    c3_feasible.append(
                        _solve_scaled_feasible_lovasz_theta(n, exact, scale, sname, root, f"C3_{idx}")
                    )

    a_total = len(section_a)
    a_matched = sum(1 for r in section_a if r["matched_expectation"])
    b_total = len(section_b)
    b_exploited = sum(1 for r in section_b if r["exploited_false_pass"])

    c1_false_opt_cl = [r for r in c1_c7_dual if r["solver"] == "CLARABEL" and r["FALSE_OPTIMAL_ON_INFEASIBLE"]]
    c1_false_opt_scs = [r for r in c1_c7_dual if r["solver"] == "SCS" and r["FALSE_OPTIMAL_ON_INFEASIBLE"]]
    c1_gate_pass_cl_lmi = [r for r in c1_false_opt_cl if r["gate_v8_pass_using_lmi_eig"]]
    c1_gate_pass_cl_dual = [r for r in c1_false_opt_cl if r["gate_v8_pass_using_cvx_dual_eig"]]

    c2_false_opt_cl = [r for r in c2_2x2 if r["solver"] == "CLARABEL" and r["FALSE_OPTIMAL_ON_INFEASIBLE"]]
    c2_false_opt_scs = [r for r in c2_2x2 if r["solver"] == "SCS" and r["FALSE_OPTIMAL_ON_INFEASIBLE"]]
    c2_gate_pass_cl_lmi = [r for r in c2_false_opt_cl if r["gate_v8_pass_using_lmi_eig"]]
    c2_gate_pass_cl_dual = [r for r in c2_false_opt_cl if r["gate_v8_pass_using_cvx_dual_eig"]]

    c3_cl_rejected = [r for r in c3_feasible if r["solver"] == "CLARABEL" and not r["gate_v8_passed"]]

    output = {
        "agent": "r2_p6_w03",
        "pod": "pod6_redteam",
        "gate_version": gate.GATE_VERSION,
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cvxpy": cp.__version__,
            "clarabel": clarabel.__version__,
            "scs": __import__("scs").__version__,
        },
        "thresholds": {
            "DUAL_EIG_MIN": gate.DUAL_EIG_MIN,
            "EQ_RESIDUAL_MAX": gate.EQ_RESIDUAL_MAX,
            "DUALITY_GAP_MAX": gate.DUALITY_GAP_MAX,
        },
        "summary": {
            "section_a_contract_tests": f"{a_matched}/{a_total}",
            "section_a_mismatches": [r["case_id"] for r in section_a if not r["matched_expectation"]],
            "section_b_bypass_exploits_passed_v8": f"{b_exploited}/{b_total}",
            "section_b_exploited_ids": [r["case_id"] for r in section_b if r["exploited_false_pass"]],
            "c1_c7_infeasible_trials": len(c1_c7_dual),
            "c1_clarabel_false_optimal": len(c1_false_opt_cl),
            "c1_scs_false_optimal": len(c1_false_opt_scs),
            "c1_clarabel_false_gate_v8_pass_lmi_eig": len(c1_gate_pass_cl_lmi),
            "c1_clarabel_false_gate_v8_pass_cvx_dual_eig": len(c1_gate_pass_cl_dual),
            "c2_2x2_infeasible_trials": len(c2_2x2),
            "c2_clarabel_false_optimal": len(c2_false_opt_cl),
            "c2_scs_false_optimal": len(c2_false_opt_scs),
            "c2_clarabel_false_gate_v8_pass_lmi_eig": len(c2_gate_pass_cl_lmi),
            "c2_clarabel_false_gate_v8_pass_cvx_dual_eig": len(c2_gate_pass_cl_dual),
            "c3_feasible_trials": len(c3_feasible),
            "c3_clarabel_false_rejections": len(c3_cl_rejected),
            "c3_clarabel_false_rejected_cases": [f"{r['problem']}@scale={r['scale']}" for r in c3_cl_rejected],
        },
        "section_a_contract": section_a,
        "section_b_bypasses": section_b,
        "section_c1_c7_infeasible_scaled": c1_c7_dual,
        "section_c2_2x2_infeasible_scaled": c2_2x2,
        "section_c3_feasible_scaled": c3_feasible,
        "recommended_patches": [
            {
                "id": "P1_close_dynamic_import_bypasses",
                "target": "_ast_audit_script + runtime hook",
                "fix": "Extend AST scan to direct imports of clarabel/scs/ecos/osqp/mosek/sdpa, importlib.import_module, __import__, exec/eval; better, inject a read-only sitecustomize/sys.modules audit inside _run_evaluator verifying cvxpy/clarabel/scs were not loaded without a receipt.",
            },
            {
                "id": "P2_scale_invariant_receipt",
                "target": "_check_solver_receipt",
                "fix": "Require problem_scale/rhs_norm, dual_matrix_norm, primal_obj, dual_obj, min_primal_eig, max_ineq_residual; enforce relative inequalities: min_dual_eig / max(1, dual_matrix_norm) >= -1e-9, max_eq_residual / max(1, rhs_norm) <= 1e-8, |primal_obj - dual_obj| / max(1, |primal_obj|, |dual_obj|) <= 1e-7, and require |duality_gap - |primal_obj - dual_obj|| <= 1e-12.",
            },
            {
                "id": "P3_no_self_attestation",
                "target": "verifier architecture",
                "fix": "Require exported dual matrix/vector certificates (e.g., NPZ/JSON) verified independently by the gate in exact Fraction or independent dual-solver replay, OR accept per-problem receipts list (one per SDP solved) instead of a single scalar dict.",
            },
            {
                "id": "P4_strict_manifest_uses_sdp_type",
                "target": "_check_solver_receipt",
                "fix": "Check `uses_sdp is True` rather than `bool(manifest.get('uses_sdp'))`, so string 'false' is not treated as true.",
            },
        ],
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
