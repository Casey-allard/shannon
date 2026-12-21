#!/opt/homebrew/opt/python@3.15/bin/python3
"""60-second executable gate (v8) for the 144-agent Theta(C7) tournament.

Pins execution to /opt/homebrew/opt/python@3.15/bin/python3 (numpy, scipy,
cvxpy, clarabel, scs), enforces Buckets 1-37 metadata attestation, expanded
Species 2 lower bounds and co-homomorphism monotonicities (incl. K_2, Cbar9,
C13, C9_sq, Petbar), AST anti-hardcoding screening, Species 1 C5@sqrt(5)
null-separation + certification flags, and mandatory CLARABEL dual-eig /
residual receipts for SDP evaluators.

Passing this gate means "eligible for adversarial verification"; it is not a
proof of the candidate.
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

GATE_VERSION = "2026-12-20-v8"
PINNED_PYTHON = Path("/opt/homebrew/opt/python@3.15/bin/python3")
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

ALPHA_K2 = 1.0
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_P3 = 2.0
ALPHA_C4 = 2.0
ALPHA_P6 = 3.0
ALPHA_C9 = SQRT18
ALPHA_CBAR9 = 2.0
ALPHA_C9_SQ = 18.0
ALPHA_C13 = SQRT39
ALPHA_PET = 4.0
ALPHA_PETBAR = 2.0

# A strict inequality must clear floating-point representation error.
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14
DUAL_EIG_MIN = -1e-9
EQ_RESIDUAL_MAX = 1e-8
DUALITY_GAP_MAX = 1e-7
MAX_BUCKET_ID = 37

SPECIES2_KEYS = (
    "K_2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Cbar9",
    "C13",
    "Pet",
    "Petbar",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C9_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)


def _resolve_python() -> str:
    if PINNED_PYTHON.is_file() and os.access(PINNED_PYTHON, os.X_OK):
        return str(PINNED_PYTHON)
    return sys.executable


def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _normalise_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _check(checks: list[dict], check_id: str, passed: bool, observed: object, required: str) -> None:
    checks.append(
        {
            "id": check_id,
            "passed": bool(passed),
            "observed": observed,
            "required": required,
        }
    )


def _failed(checks: list[dict]) -> list[str]:
    return [c["id"] for c in checks if not c["passed"]]


def _is_const_expr(node: ast.AST, const_names: set[str]) -> bool:
    if isinstance(node, ast.Constant):
        return isinstance(node.value, (int, float, complex, bool, str, type(None)))
    if isinstance(node, ast.Name):
        return node.id in const_names
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub, ast.Not)):
        return _is_const_expr(node.operand, const_names)
    if isinstance(node, ast.BinOp) and isinstance(
        node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Pow, ast.Mod)
    ):
        return _is_const_expr(node.left, const_names) and _is_const_expr(node.right, const_names)
    if isinstance(node, ast.Call):
        if (
            isinstance(node.func, ast.Attribute)
            and isinstance(node.func.value, ast.Name)
            and node.func.value.id in {"math", "json"}
            and node.func.attr in {"sqrt", "cos", "sin", "tan", "pi", "log", "log2", "exp", "loads", "dumps", "pow"}
        ):
            return all(_is_const_expr(a, const_names) for a in node.args) and all(
                _is_const_expr(kw.value, const_names) for kw in node.keywords
            )
        if isinstance(node.func, ast.Name) and node.func.id in {"float", "int", "abs"}:
            return all(_is_const_expr(a, const_names) for a in node.args)
    return False


def _ast_audit_script(script: Path, species: str | None) -> dict:
    """Static AST screen detecting hardcoded constant tables and cvxpy/SDP usage."""
    info: dict = {
        "parsed": False,
        "imports_cvxpy": False,
        "hardcoded_dict_keys": 0,
        "has_compute_construct": False,
        "is_hardcoded": False,
        "reason": "ok",
    }
    try:
        source = script.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(script))
    except Exception as exc:  # noqa: BLE001
        info["reason"] = f"ast parse failed: {type(exc).__name__}: {exc}"
        return info

    info["parsed"] = True
    const_names: set[str] = set()
    compute_nodes = 0
    species_key_set = set(SPECIES2_KEYS) if species == "species2" else {"d4", "d5", "d6", "d7", "4", "5", "6", "7", "d=4", "d=5", "d=6", "d=7"}

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "cvxpy" or alias.name.startswith("cvxpy."):
                    info["imports_cvxpy"] = True
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod == "cvxpy" or mod.startswith("cvxpy."):
                info["imports_cvxpy"] = True
        elif isinstance(node, (ast.For, ast.AsyncFor, ast.While, ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
            compute_nodes += 1
        elif isinstance(node, ast.FunctionDef):
            if any(
                isinstance(sub, (ast.For, ast.While, ast.ListComp, ast.DictComp, ast.Subscript))
                for sub in ast.walk(node)
            ):
                compute_nodes += 1

    # Gather simple constant aliases (multiple passes handle chained aliases).
    for _ in range(3):
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                if _is_const_expr(node.value, const_names):
                    const_names.add(node.targets[0].id)

    info["has_compute_construct"] = compute_nodes > 0

    max_hardcoded = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            matched_const = 0
            for k, val in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and isinstance(k.value, str) and k.value in species_key_set:
                    if _is_const_expr(val, const_names):
                        matched_const += 1
            if matched_const > max_hardcoded:
                max_hardcoded = matched_const

    info["hardcoded_dict_keys"] = max_hardcoded
    threshold = 5 if species == "species2" else 4
    if max_hardcoded >= threshold:
        info["is_hardcoded"] = True
        info["reason"] = f"literal dict maps {max_hardcoded} {species} keys directly to constant expressions (threshold={threshold})"
    elif compute_nodes == 0:
        info["is_hardcoded"] = True
        info["reason"] = "evaluator contains zero computational constructs (no loops, comprehensions, or non-trivial functions)"
    return info


def _run_evaluator(script: Path, timeout: float) -> tuple[dict | None, dict]:
    py_exe = _resolve_python()
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    started = time.monotonic()
    try:
        proc = subprocess.run(
            [py_exe, "-B", "-W", "error", str(script)],
            cwd=str(script.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        elapsed = time.monotonic() - started
        meta = {
            "python_executable": py_exe,
            "exit_code": proc.returncode,
            "runtime_seconds": round(elapsed, 6),
            "timeout_seconds": timeout,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }
        if proc.returncode != 0:
            return None, meta
        try:
            parsed = json.loads(proc.stdout)
        except json.JSONDecodeError as exc:
            meta["json_error"] = str(exc)
            return None, meta
        if not isinstance(parsed, dict):
            meta["json_error"] = "top-level JSON value is not an object"
            return None, meta
        return parsed, meta
    except subprocess.TimeoutExpired as exc:
        elapsed = time.monotonic() - started
        return None, {
            "python_executable": py_exe,
            "exit_code": None,
            "runtime_seconds": round(elapsed, 6),
            "timeout_seconds": timeout,
            "stdout": exc.stdout if isinstance(exc.stdout, str) else "",
            "stderr": exc.stderr if isinstance(exc.stderr, str) else "",
            "timeout": True,
        }


def _load_manifest(path: Path) -> tuple[dict | None, dict]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001 - report every malformed manifest
        return None, {"error": f"cannot parse manifest: {type(exc).__name__}: {exc}"}
    if not isinstance(data, dict):
        return None, {"error": "manifest top-level JSON value is not an object"}
    return data, {}


def _metadata_checks(manifest: dict, checks: list[dict]) -> None:
    cid = manifest.get("candidate_id")
    _check(checks, "metadata.candidate_id", isinstance(cid, str) and bool(cid.strip()), cid, "non-empty string")
    claim = manifest.get("claim")
    _check(checks, "metadata.claim", isinstance(claim, str) and len(claim.strip()) >= 20, claim, "non-empty substantive claim")
    definitions = manifest.get("definitions")
    _check(
        checks,
        "metadata.definitions",
        isinstance(definitions, str) and len(definitions.strip()) >= 20,
        definitions,
        "non-empty definition of the proposed object",
    )
    source = manifest.get("source")
    _check(
        checks,
        "metadata.source",
        isinstance(source, dict)
        and isinstance(source.get("pod"), str)
        and isinstance(source.get("agent"), str)
        and bool(source.get("pod", "").strip())
        and bool(source.get("agent", "").strip()),
        source,
        "source.pod and source.agent strings",
    )
    novelty = manifest.get("novelty")
    if not isinstance(novelty, dict):
        _check(checks, "metadata.novelty", False, novelty, f"object with Buckets 1-{MAX_BUCKET_ID} attestation")
        return
    closest = novelty.get("closest_buckets")
    closest_ok = (
        isinstance(closest, list)
        and len(closest) > 0
        and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= MAX_BUCKET_ID for x in closest)
    )
    _check(
        checks,
        "metadata.closest_buckets",
        closest_ok,
        closest,
        f"non-empty list of Bucket IDs in 1..{MAX_BUCKET_ID}",
    )
    why = novelty.get("why_not_any_closed_bucket")
    _check(
        checks,
        "metadata.why_not_closed",
        isinstance(why, str) and len(why.strip()) >= 40,
        why,
        "specific explanation of which closed assumption is broken",
    )
    queries = novelty.get("prior_art_queries")
    queries_ok = (
        isinstance(queries, list)
        and len(queries) > 0
        and all(isinstance(q, str) and q.strip() for q in queries)
    )
    _check(
        checks,
        "metadata.prior_art_queries",
        queries_ok,
        queries,
        "non-empty list of prior-art search strings",
    )


def _check_solver_receipt(manifest: dict, out: dict, ast_info: dict, checks: list[dict]) -> None:
    receipt = out.get("solver_receipt")
    needs_receipt = bool(ast_info.get("imports_cvxpy")) or bool(manifest.get("uses_sdp")) or receipt is not None
    if not needs_receipt:
        return
    if not isinstance(receipt, dict):
        _check(
            checks,
            "solver.clarabel_certified_receipt",
            False,
            receipt,
            "dict with solver='CLARABEL', status='optimal', min_dual_eig>=-1e-9, max_eq_residual<=1e-8, duality_gap<=1e-7",
        )
        return
    solver_name = str(receipt.get("solver", "")).strip().upper()
    status = str(receipt.get("status", "")).strip().lower()
    min_eig = receipt.get("min_dual_eig")
    eq_res = receipt.get("max_eq_residual")
    gap = receipt.get("duality_gap")
    ok = (
        solver_name == "CLARABEL"
        and status == "optimal"
        and _finite_number(min_eig)
        and float(min_eig) >= DUAL_EIG_MIN
        and _finite_number(eq_res)
        and 0.0 <= float(eq_res) <= EQ_RESIDUAL_MAX
        and _finite_number(gap)
        and 0.0 <= float(gap) <= DUALITY_GAP_MAX
    )
    _check(
        checks,
        "solver.clarabel_certified_receipt",
        ok,
        {
            "solver": solver_name,
            "status": status,
            "min_dual_eig": min_eig,
            "max_eq_residual": eq_res,
            "duality_gap": gap,
        },
        f"solver='CLARABEL', status='optimal', min_dual_eig>={DUAL_EIG_MIN:g}, max_eq_residual<={EQ_RESIDUAL_MAX:g}, duality_gap<={DUALITY_GAP_MAX:g}",
    )


def _checks_species2(manifest: dict, out: dict, checks: list[dict]) -> None:
    sid = _normalise_species(out.get("species"))
    _check(checks, "output.species", sid == "species2", out.get("species"), "species2")
    out_cid = out.get("candidate_id")
    _check(
        checks,
        "output.candidate_id",
        out_cid is None or out_cid == manifest.get("candidate_id"),
        out_cid,
        "absent or equal to manifest.candidate_id",
    )
    values = out.get("values")
    if not isinstance(values, dict):
        _check(checks, "output.values", False, values, "object mapping graph keys to values")
        return
    _check(
        checks,
        "output.values_present",
        all(k in values for k in SPECIES2_KEYS),
        sorted(k for k in SPECIES2_KEYS if k not in values),
        "all required v8 species2 graph keys present",
    )
    if not all(k in values and _finite_number(values[k]) for k in SPECIES2_KEYS):
        _check(
            checks,
            "output.values_finite",
            False,
            {k: values.get(k) for k in SPECIES2_KEYS},
            "all required species2 values finite numbers",
        )
        return
    _check(checks, "output.values_finite", True, "all finite", "all required species2 values finite numbers")
    v = {k: float(values[k]) for k in SPECIES2_KEYS}

    _check(
        checks,
        "gate0.known_lower_bound.C7",
        v["C7"] >= THETA_LOWER_LEAN - LOWER_BOUND_EPS,
        v["C7"],
        f">= certified Theta(C7) lower = {THETA_LOWER_LEAN:.16f}",
    )
    for key, alpha_lb in (
        ("K_2", ALPHA_K2),
        ("C5_sq", ALPHA_C5_SQ),
        ("C7_sq", ALPHA_C7_SQ),
        ("C7_x_Cbar7", ALPHA_C7_X_CBAR7),
        ("P3", ALPHA_P3),
        ("C4", ALPHA_C4),
        ("P6", ALPHA_P6),
        ("C9", ALPHA_C9),
        ("Cbar9", ALPHA_CBAR9),
        ("C9_sq", ALPHA_C9_SQ),
        ("C13", ALPHA_C13),
        ("Pet", ALPHA_PET),
        ("Petbar", ALPHA_PETBAR),
    ):
        _check(
            checks,
            f"gate0.known_lower_bound.{key}",
            v[key] >= alpha_lb - LOWER_BOUND_EPS,
            v[key],
            f">= lower bound {alpha_lb:.16g}",
        )

    for lower_key, upper_key in (
        ("Cbar7", "C5"),
        ("C5", "C7"),
        ("K_2", "Cbar9"),
        ("Cbar9", "Cbar7"),
        ("C7", "C9"),
        ("C7", "Pet"),
        ("P3", "Kbar_2"),
        ("C4", "Kbar_2"),
        ("P6", "Kbar_3"),
        ("P6", "C7"),
    ):
        _check(
            checks,
            f"gate0.monotonicity.{lower_key}_le_{upper_key}",
            v[lower_key] <= v[upper_key] + 1e-12,
            {lower_key: v[lower_key], upper_key: v[upper_key]},
            f"{lower_key} <= {upper_key} (verified co-homomorphism)",
        )
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        _check(
            checks,
            f"gate1.validity.{key}",
            v[key] >= m - 1e-12,
            v[key],
            f">= {m}",
        )
    products = (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    )
    for lhs_key, a_key, b_key in products:
        rhs = v[a_key] * v[b_key]
        _check(
            checks,
            f"gate1.submultiplicative.{lhs_key}",
            v[lhs_key] <= rhs + 1e-12,
            {"lhs": v[lhs_key], "rhs": rhs, "excess": v[lhs_key] - rhs},
            f"{lhs_key} <= {a_key} * {b_key}",
        )
    _check(
        checks,
        "gate2.C5",
        v["C5"] >= SQRT5 - 1e-12,
        v["C5"],
        f">= sqrt(5) = {SQRT5:.16f}",
    )
    _check(
        checks,
        "gate3.C7_below_vartheta",
        v["C7"] < VARTHETA_C7 - STRICT_MARGIN * max(1.0, abs(VARTHETA_C7)),
        {
            "value": v["C7"],
            "vartheta": VARTHETA_C7,
            "margin": VARTHETA_C7 - v["C7"],
            "required_margin": STRICT_MARGIN * max(1.0, abs(VARTHETA_C7)),
        },
        f"< vartheta(C7) minus relative margin {STRICT_MARGIN:g}",
    )
    _check(
        checks,
        "gate3.Cbar7_above_vartheta",
        v["Cbar7"] > VARTHETA_C7_COMP + STRICT_MARGIN * max(1.0, abs(VARTHETA_C7_COMP)),
        {
            "value": v["Cbar7"],
            "threshold": VARTHETA_C7_COMP,
            "margin": v["Cbar7"] - VARTHETA_C7_COMP,
            "required_margin": STRICT_MARGIN * max(1.0, abs(VARTHETA_C7_COMP)),
        },
        f"> vartheta(Cbar7) plus relative margin {STRICT_MARGIN:g}",
    )
    for a_key, b_key, target_n in (
        ("C7", "Cbar7", 7.0),
        ("C9", "Cbar9", 9.0),
        ("Pet", "Petbar", 10.0),
    ):
        prod = v[a_key] * v[b_key]
        _check(
            checks,
            f"complement_duality.{a_key}_{b_key}",
            prod >= target_n - 1e-9,
            {"product": prod, "deficit": target_n - prod},
            f">= {target_n:g}",
        )


def _get_dim_value(values: dict, d: int) -> object:
    candidates = (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}")
    for key in candidates:
        if key in values:
            return values[key]
    return None


def _checks_species1(manifest: dict, out: dict, checks: list[dict]) -> None:
    sid = _normalise_species(out.get("species"))
    _check(checks, "output.species", sid == "species1", out.get("species"), "species1")
    out_cid = out.get("candidate_id")
    _check(
        checks,
        "output.candidate_id",
        out_cid is None or out_cid == manifest.get("candidate_id"),
        out_cid,
        "absent or equal to manifest.candidate_id",
    )
    metric_name = out.get("metric_name", manifest.get("metric_name"))
    _check(
        checks,
        "output.metric_name",
        isinstance(metric_name, str) and len(metric_name.strip()) >= 5,
        metric_name,
        "named certified margin metric",
    )
    direction = str(out.get("direction", manifest.get("direction", ""))).strip().lower()
    _check(
        checks,
        "output.direction",
        direction in {"higher_is_better", "higher", "higher_is_better_nonnegative"},
        direction,
        "higher_is_better",
    )
    values = out.get("values")
    if not isinstance(values, dict):
        _check(checks, "output.values", False, values, "object containing d=4,5,6,7 margins")
        return
    got = {d: _get_dim_value(values, d) for d in SPECIES1_DIMS}
    finite = {d: _finite_number(got[d]) for d in SPECIES1_DIMS}
    _check(
        checks,
        "output.values_finite_d4_d5_d6_d7",
        all(finite.values()),
        {f"d{d}": got[d] for d in SPECIES1_DIMS},
        "finite higher-is-better margins at d=4,5,6,7",
    )
    if not all(finite.values()):
        return
    for d in (5, 6, 7):
        baseline_exact = Fraction(3, 7) ** d
        value = float(got[d])
        value_fraction = Fraction(str(value))
        _check(
            checks,
            f"species1.beats_local_decay.d{d}",
            value_fraction > baseline_exact * (1 + Fraction(STRICT_MARGIN)),
            {
                "margin": value,
                "baseline_(3/7)^d": float(baseline_exact),
                "baseline_exact": str(baseline_exact),
                "excess": value - float(baseline_exact),
                "required_relative_margin": STRICT_MARGIN,
            },
            f"> (3/7)^{d} * (1 + {STRICT_MARGIN:g}) exactly",
        )
    baseline4 = (3.0 / 7.0) ** 4
    if float(got[4]) <= baseline4:
        checks.append(
            {
                "id": "advisory.d4_above_local_decay",
                "passed": True,
                "observed": {"margin": got[4], "baseline_(3/7)^4": baseline4},
                "required": "advisory only; d=5,6,7 are the required beats",
            }
        )

    # Gate v8: Species 1 C5@sqrt(5) null-separation and explicit certification flags.
    c5_ctrl = out.get("c5_control")
    c5_present = isinstance(c5_ctrl, dict) and all(_finite_number(_get_dim_value(c5_ctrl, d)) for d in SPECIES1_DIMS)
    _check(
        checks,
        "species1.c5_control_present",
        c5_present,
        c5_ctrl,
        "dict with finite C5@sqrt(5) control values at d=4,5,6,7",
    )
    if c5_present:
        c5_vals = {f"d{d}": float(_get_dim_value(c5_ctrl, d)) for d in SPECIES1_DIMS}
        _check(
            checks,
            "species1.c5_null_separation",
            all(val <= STRICT_MARGIN for val in c5_vals.values()),
            c5_vals,
            f"all C5@sqrt(5) control margins <= {STRICT_MARGIN:g}",
        )
    _check(
        checks,
        "species1.certified_all_coords",
        out.get("is_certified_all_coords") is True,
        out.get("is_certified_all_coords"),
        "explicit boolean true (certified over all 7^d coordinates, not empirical record codes)",
    )
    _check(
        checks,
        "species1.no_irrational_size_assumption",
        out.get("assumes_irrational_integer_size") is False,
        out.get("assumes_irrational_integer_size"),
        "explicit boolean false (does not assume non-integer |I|=vartheta(C7)^d)",
    )


def evaluate(manifest_path: Path, timeout: float, *, skip_ast_check: bool = False) -> dict:
    result: dict = {
        "gate_version": GATE_VERSION,
        "python_executable": _resolve_python(),
        "manifest": str(manifest_path),
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "timeout_seconds": timeout,
        "passed": False,
        "checks": [],
        "warnings": [],
    }
    manifest, load_err = _load_manifest(manifest_path)
    if manifest is None:
        result["error"] = load_err.get("error", "cannot load manifest")
        return result
    result["candidate_id"] = manifest.get("candidate_id")
    result["species"] = _normalise_species(manifest.get("species"))
    result["claim"] = manifest.get("claim")
    checks: list[dict] = []
    result["checks"] = checks
    _metadata_checks(manifest, checks)
    _check(
        checks,
        "metadata.species",
        result["species"] in {"species1", "species2"},
        manifest.get("species"),
        "species1 or species2",
    )
    script_raw = manifest.get("script")
    if not isinstance(script_raw, str) or not script_raw.strip():
        _check(checks, "metadata.script", False, script_raw, "relative path to a runnable .py evaluator")
        result["failed_checks"] = _failed(checks)
        return result
    relative_script = Path(script_raw)
    script = (manifest_path.parent / relative_script).resolve()
    contained = (
        not relative_script.is_absolute()
        and script.is_relative_to(manifest_path.parent.resolve())
    )
    _check(
        checks,
        "metadata.script_path_contained",
        contained,
        script_raw,
        "relative evaluator path resolving inside the manifest directory",
    )
    if not contained:
        result["failed_checks"] = _failed(checks)
        return result
    _check(
        checks,
        "metadata.script",
        script.is_file(),
        str(script),
        "existing evaluator file resolved relative to the manifest",
    )
    if not script.is_file():
        result["failed_checks"] = _failed(checks)
        return result

    ast_info = _ast_audit_script(script, result["species"])
    result["ast_audit"] = ast_info
    if not skip_ast_check:
        _check(
            checks,
            "code_audit.not_hardcoded_table",
            ast_info["parsed"] and not ast_info["is_hardcoded"],
            ast_info["reason"],
            "computed evaluator (no hardcoded constant lookup table or zero-compute script)",
        )

    out, run_meta = _run_evaluator(script, timeout)
    result["run"] = run_meta
    _check(
        checks,
        "runtime.exited_zero",
        run_meta.get("exit_code") == 0 and not run_meta.get("timeout", False),
        run_meta.get("exit_code"),
        "exit code 0 before timeout",
    )
    _check(
        checks,
        "runtime.within_60_seconds",
        run_meta.get("runtime_seconds", timeout + 1) <= 60.0,
        run_meta.get("runtime_seconds"),
        "<= 60 seconds",
    )
    _check(checks, "output.json", out is not None, run_meta.get("json_error"), "one JSON object on stdout")
    if out is None:
        result["failed_checks"] = _failed(checks)
        return result
    result["raw_output"] = out
    _check_solver_receipt(manifest, out, ast_info, checks)
    if result["species"] == "species2":
        _checks_species2(manifest, out, checks)
    elif result["species"] == "species1":
        _checks_species1(manifest, out, checks)
    result["failed_checks"] = _failed(checks)
    result["passed"] = len(result["failed_checks"]) == 0
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=False, help="path to candidate manifest.json")
    parser.add_argument("--json-out", help="write the complete gate result to this path")
    parser.add_argument("--timeout", type=float, default=60.0, help="evaluator timeout in seconds (default 60)")
    parser.add_argument("--selftest", action="store_true", help="run the bundled gate test suite")
    args = parser.parse_args(argv)

    if args.selftest:
        test_script = Path(__file__).resolve().with_name("test_verify_candidate.py")
        return subprocess.run([_resolve_python(), "-B", "-W", "error", str(test_script)], check=False).returncode

    if not args.manifest:
        parser.error("--manifest is required unless --selftest is used")
    manifest_path = Path(args.manifest).resolve()
    if not manifest_path.is_file():
        print(json.dumps({"passed": False, "error": f"manifest not found: {manifest_path}"}, indent=2))
        return 3
    try:
        result = evaluate(manifest_path, args.timeout)
    except Exception as exc:  # noqa: BLE001 - always produce a gate record
        result = {
            "gate_version": GATE_VERSION,
            "python_executable": _resolve_python(),
            "manifest": str(manifest_path),
            "passed": False,
            "error": f"{type(exc).__name__}: {exc}",
        }
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    if result.get("passed"):
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
