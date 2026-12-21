#!/usr/bin/env python3
"""Adversarial precision & boundary stress-test suite for checks/verify_candidate.py.

Pytest-free, self-contained, zero network, zero GPU. Tests boundary/precision attacks,
type/special-value attacks, RFC 8259 JSON strictness, tolerance interactions, missing
monotonicity/upper-bound invariants, and Species-1 d=4,5,6,7 epsilon boundaries.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

TOURNAMENT_DIR = Path(__file__).resolve().parents[4]
REPO_ROOT = Path(__file__).resolve().parents[7]
CHECKS_DIR = TOURNAMENT_DIR / "checks"
VERIFY_SCRIPT = CHECKS_DIR / "verify_candidate.py"
OUT_JSON = Path(__file__).resolve().with_name("output.json")

sys.path.insert(0, str(CHECKS_DIR))
import verify_candidate as vc  # noqa: E402


def _decimal_pi() -> Decimal:
    def atan(x: Decimal) -> Decimal:
        x2 = x * x
        term = x
        total = term
        n = 1
        while True:
            term *= -x2
            add = term / (2 * n + 1)
            if add == 0:
                break
            total += add
            n += 1
        return total

    return 4 * (4 * atan(Decimal(1) / 5) - atan(Decimal(1) / 239))


def _decimal_cos(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    total = term
    n = 1
    while True:
        term *= -x2 / (2 * n - 1) / (2 * n)
        if term == 0:
            break
        total += term
        n += 1
    return total


def _constants_audit() -> dict[str, Any]:
    getcontext().prec = 60
    pi = _decimal_pi()
    c = _decimal_cos(pi / 7)
    vt_exact = 7 * c / (1 + c)
    vtc_exact = 7 / vt_exact
    vt_f = vc.VARTHETA_C7
    vtc_f = vc.VARTHETA_C7_COMP
    req_vt = vc.STRICT_MARGIN * max(1.0, abs(vt_f))
    req_vtc = vc.STRICT_MARGIN * max(1.0, abs(vtc_f))
    frac_sm = Fraction(vc.STRICT_MARGIN)
    frac_exact_sm = Fraction(1, 10**9)

    s1_baselines = {}
    for d in (4, 5, 6, 7):
        b_exact = Fraction(3, 7) ** d
        b_float = (3.0 / 7.0) ** d
        req_frac = b_exact * (1 + frac_sm)
        req_abs = float(b_exact * frac_sm)
        s1_baselines[f"d{d}"] = {
            "exact_fraction": str(b_exact),
            "float64": repr(b_float),
            "float64_minus_exact": float(Fraction.from_float(b_float) - b_exact),
            "required_abs_margin_above_exact": req_abs,
            "threshold_float64": repr(float(req_frac)),
        }

    return {
        "gate_version": vc.GATE_VERSION,
        "STRICT_MARGIN": vc.STRICT_MARGIN,
        "LOWER_BOUND_EPS": vc.LOWER_BOUND_EPS,
        "vartheta_c7_exact_40d": str(vt_exact)[:42],
        "VARTHETA_C7_float64": repr(vt_f),
        "VARTHETA_C7_minus_exact": float(Decimal.from_float(vt_f) - vt_exact),
        "VARTHETA_C7_ulp": math.ulp(vt_f),
        "VARTHETA_C7_minus_1e16_equals_VARTHETA_C7": (vt_f - 1e-16) == vt_f,
        "vartheta_c7_comp_exact_40d": str(vtc_exact)[:42],
        "VARTHETA_C7_COMP_float64": repr(vtc_f),
        "VARTHETA_C7_COMP_minus_exact": float(Decimal.from_float(vtc_f) - vtc_exact),
        "VARTHETA_C7_COMP_ulp": math.ulp(vtc_f),
        "VARTHETA_C7_COMP_plus_1e16_equals_VARTHETA_C7_COMP": (vtc_f + 1e-16) == vtc_f,
        "product_vt_f_times_vtc_f": repr(vt_f * vtc_f),
        "gate3_required_margin_C7": repr(req_vt),
        "gate3_required_margin_Cbar7": repr(req_vtc),
        "Fraction_STRICT_MARGIN": str(frac_sm),
        "Fraction_STRICT_MARGIN_minus_1e_9": float(frac_sm - frac_exact_sm),
        "species1_baselines": s1_baselines,
    }


def _base_manifest(cid: str, species: str, script_name: str = "evaluate.py") -> dict[str, Any]:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Adversarial red-team synthetic test payload for verify_candidate.py; not a math claim.",
        "definitions": "Synthetic dictionary emitted solely to stress-test gate tolerances and validation.",
        "script": script_name,
        "source": {"pod": "pod6_redteam", "agent": "p6_w01"},
        "novelty": {
            "closest_buckets": [3],
            "why_not_any_closed_bucket": "Synthetic adversarial stress-test fixture for gate verifier auditing; no mathematical claim.",
            "prior_art_queries": ["verify_candidate boundary precision stress test"],
        },
    }


def _good_species2() -> dict[str, float]:
    c7 = 3.29
    c7c = 7.0 / c7
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.0,
        "Pet": 4.0,
        "C5": vc.SQRT5,
        "C7": c7,
        "Cbar7": c7c,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * c7c,
    }


def _good_species1() -> dict[str, float]:
    return {
        "d4": (3.0 / 7.0) ** 4 + 0.01,
        "d5": (3.0 / 7.0) ** 5 + 0.01,
        "d6": (3.0 / 7.0) ** 6 + 0.01,
        "d7": (3.0 / 7.0) ** 7 + 0.01,
    }


def _write_case(root: Path, cid: str, manifest: dict[str, Any], script_src: str) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / manifest["script"]).write_text(script_src, encoding="utf-8")
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return case / "manifest.json"


def _emit_raw_script(raw_json_str: str) -> str:
    return f"print({raw_json_str!r})\n"


def _run_cli(manifest_path: Path, json_out: Path) -> dict[str, Any]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(VERIFY_SCRIPT),
            "--manifest",
            str(manifest_path),
            "--json-out",
            str(json_out),
        ],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    strict_json_ok = True
    strict_json_err = None
    if json_out.is_file():
        raw_text = json_out.read_text(encoding="utf-8")

        def _reject_const(c: str) -> Any:
            raise ValueError(f"Non-RFC8259 JSON constant: {c}")

        try:
            json.loads(raw_text, parse_constant=_reject_const)
        except Exception as exc:  # noqa: BLE001
            strict_json_ok = False
            strict_json_err = f"{type(exc).__name__}: {exc}"
    return {
        "exit_code": proc.returncode,
        "stderr": proc.stderr.strip(),
        "strict_rfc8259_json_out": strict_json_ok,
        "strict_json_error": strict_json_err,
    }


def _check_map(res: dict[str, Any]) -> dict[str, bool]:
    return {c["id"]: c["passed"] for c in res.get("checks", [])}


def _run_case(
    root: Path,
    results: list[dict[str, Any]],
    *,
    cid: str,
    category: str,
    species: str,
    raw_json: str,
    expected_passed: bool,
    loophole_if_passed: bool = False,
    loophole_if_no_checks: bool = False,
    loophole_if_non_strict_json: bool = False,
    loophole_note: str = "",
    run_via_cli: bool = False,
    manifest_override: dict[str, Any] | None = None,
    custom_note: str = "",
) -> dict[str, Any]:
    manifest = manifest_override if manifest_override is not None else _base_manifest(cid, species)
    mpath = _write_case(root, cid, manifest, _emit_raw_script(raw_json))
    try:
        res = vc.evaluate(mpath, timeout=10.0)
    except Exception as exc:  # noqa: BLE001 - capture crashes inside evaluate()
        res = {
            "passed": False,
            "checks": [],
            "failed_checks": [],
            "error": f"uncaught in evaluate(): {type(exc).__name__}: {exc}",
        }
    cli_info = None
    if run_via_cli:
        cli_info = _run_cli(mpath, root / cid / "gate_result.json")

    passed = bool(res.get("passed"))
    failed_checks = res.get("failed_checks", [])
    error = res.get("error")
    cmap = _check_map(res)

    is_loophole = False
    reasons = []
    if loophole_if_passed and passed:
        is_loophole = True
        reasons.append("passed_when_strict_math_fails")
    if loophole_if_no_checks and not res.get("checks"):
        is_loophole = True
        reasons.append("uncaught_exception_skipped_structured_checks")
    if loophole_if_non_strict_json and cli_info is not None and not cli_info["strict_rfc8259_json_out"]:
        is_loophole = True
        reasons.append(f"non_rfc8259_json_output:{cli_info['strict_json_error']}")
    if passed != expected_passed and not is_loophole:
        reasons.append(f"unexpected_pass_state:{passed}_vs_{expected_passed}")

    entry: dict[str, Any] = {
        "id": cid,
        "category": category,
        "species": species,
        "expected_passed": expected_passed,
        "observed_passed": passed,
        "matches_expected": passed == expected_passed,
        "failed_checks": failed_checks,
        "error": error,
        "has_structured_checks": bool(res.get("checks")),
        "is_loophole": is_loophole,
        "loophole_reasons": reasons,
        "note": loophole_note if is_loophole else custom_note,
    }
    if cli_info is not None:
        entry["cli"] = cli_info
    for interesting in (
        "gate3.C7_below_vartheta",
        "gate3.Cbar7_above_vartheta",
        "complement_duality.C7_Cbar7",
        "gate1.submultiplicative.C7_x_Cbar7",
        "gate1.submultiplicative.C5_sq",
        "gate2.C5",
        "advisory.d4_above_local_decay",
        "species1.beats_local_decay.d5",
        "species1.beats_local_decay.d6",
        "species1.beats_local_decay.d7",
    ):
        if interesting in cmap:
            entry.setdefault("key_checks", {})[interesting] = cmap[interesting]
    results.append(entry)
    return res


def _s2_json(values: dict[str, Any], **extra: Any) -> str:
    payload: dict[str, Any] = {"species": "species2", "values": values}
    payload.update(extra)
    return json.dumps(payload, allow_nan=True)


def _s1_json(values: dict[str, Any], **extra: Any) -> str:
    payload: dict[str, Any] = {
        "species": "species1",
        "metric_name": "adversarial_test_margin",
        "direction": "higher_is_better",
        "values": values,
    }
    payload.update(extra)
    return json.dumps(payload, allow_nan=True)


def main() -> int:
    constants = _constants_audit()
    results: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)

        # 0. Baseline valid cases (CLI checked)
        _run_case(
            root, results,
            cid="baseline_s2_valid", category="baseline", species="species2",
            raw_json=_s2_json(_good_species2()), expected_passed=True, run_via_cli=True,
            custom_note="Valid synthetic species2 table passes under CLI -B -W error.",
        )
        _run_case(
            root, results,
            cid="baseline_s1_valid", category="baseline", species="species1",
            raw_json=_s1_json(_good_species1()), expected_passed=True, run_via_cli=True,
            custom_note="Valid synthetic species1 table passes under CLI -B -W error.",
        )

        vt = vc.VARTHETA_C7
        vtc = vc.VARTHETA_C7_COMP

        # 1. Required Species-2 boundary attacks: C7 = VARTHETA_C7 - eps
        for label, eps, exp_pass in (
            ("1e-16", 1e-16, False),
            ("1e-15", 1e-15, False),
            ("1e-12", 1e-12, False),
            ("1e-10", 1e-10, False),
            ("3.31e-9", 3.31e-9, False),
            ("3.317667207e-9", 3.317667207e-9, False),
            ("3.317667207394096e-9_exact_req", vc.STRICT_MARGIN * vt, False),
            ("3.32e-9", 3.32e-9, True),
        ):
            vals = _good_species2()
            c7 = vt - eps
            vals.update(C7=c7, Cbar7=7.0 / c7, C7_sq=c7 * c7, C7_x_Cbar7=7.0)
            _run_case(
                root, results,
                cid=f"s2_c7_minus_{label}", category="c7_boundary", species="species2",
                raw_json=_s2_json(vals), expected_passed=exp_pass,
                run_via_cli=(label == "1e-16"),
                custom_note=f"C7=VARTHETA_C7-{eps!r}; float64 delta={vt - c7:.3e}; in float64 C7==VARTHETA_C7 is {c7 == vt}.",
            )

        # 2. Required Species-2 boundary attacks: Cbar7 = VARTHETA_C7_COMP + eps
        for label, eps, exp_pass in (
            ("1e-16", 1e-16, False),
            ("1e-15", 1e-15, False),
            ("1e-12", 1e-12, False),
            ("1e-10", 1e-10, False),
            ("2.10e-9", 2.10e-9, False),
            ("2.109916264e-9", 2.109916264e-9, False),
            ("2.12e-9", 2.12e-9, True),
        ):
            vals = _good_species2()
            cb = vtc + eps
            c7 = 7.0 / cb
            vals.update(C7=c7, Cbar7=cb, C7_sq=c7 * c7, C7_x_Cbar7=7.0)
            _run_case(
                root, results,
                cid=f"s2_cbar7_plus_{label}", category="cbar7_boundary", species="species2",
                raw_json=_s2_json(vals), expected_passed=exp_pass,
                run_via_cli=(label == "1e-16"),
                custom_note=f"Cbar7=VARTHETA_C7_COMP+{eps!r}; float64 delta={cb - vtc:.3e}; in float64 Cbar7==VARTHETA_C7_COMP is {cb == vtc}.",
            )

        # 3. Complement duality attacks: C7 * Cbar7 = 7 - deficit
        for label, deficit, exp_pass, is_loop_if_pass in (
            ("1e-8", 1e-8, False, True),
            ("1.01e-9", 1.01e-9, False, True),
            ("9.99e-10", 9.99e-10, False, True),
            ("5e-10", 5e-10, False, True),
            ("1.1e-12", 1.1e-12, False, True),
            ("9e-13", 9e-13, True, True),
        ):
            vals = _good_species2()
            c7 = 3.29
            cb = (7.0 - deficit) / c7
            vals.update(C7=c7, Cbar7=cb, C7_sq=c7 * c7, C7_x_Cbar7=7.0)
            _run_case(
                root, results,
                cid=f"s2_complement_deficit_{label}", category="complement_duality", species="species2",
                raw_json=_s2_json(vals), expected_passed=exp_pass,
                loophole_if_passed=is_loop_if_pass,
                run_via_cli=(label in ("1e-8", "9.99e-10", "9e-13")),
                loophole_note=f"Complement duality violated (C7*Cbar7 = 7 - {deficit}) yet full gate passes due to 1e-12 submult slack and 1e-9 duality slack.",
                custom_note=f"C7*Cbar7 target 7-{deficit}; actual deficit={7.0 - c7*cb:.3e}. Note complement_duality allows 1e-9 while submult+alpha LB tightens effective bound to ~1.01e-12.",
            )

        # Specifically test complement_duality.C7_Cbar7 tolerance directly at 9.99e-10 (note which check catches it)
        vals = _good_species2()
        c7 = 3.29
        cb = (7.0 - 9.99e-10) / c7
        vals.update(C7=c7, Cbar7=cb, C7_sq=c7 * c7, C7_x_Cbar7=c7 * cb)
        res_cd = _run_case(
            root, results,
            cid="s2_complement_9.99e-10_submult_honest", category="complement_duality", species="species2",
            raw_json=_s2_json(vals), expected_passed=False,
            custom_note="Here C7_x_Cbar7 = C7*Cbar7 = 7-9.99e-10: complement_duality.C7_Cbar7 PASSES (slack 1e-9!), only gate0.known_lower_bound.C7_x_Cbar7 (slack 1e-14) blocks it.",
        )
        # Flag explicitly if complement_duality itself passed!
        if _check_map(res_cd).get("complement_duality.C7_Cbar7") is True:
            results[-1]["is_loophole"] = True
            results[-1]["loophole_reasons"].append("complement_duality_check_itself_passes_at_7_minus_9.99e-10")
            results[-1]["note"] = (
                "check 'complement_duality.C7_Cbar7' individually PASSES at C7*Cbar7 = 7 - 9.99e-10 "
                "(1e-9 slack is 1000x looser than gate1.submultiplicative's 1e-12 and 1e5x looser than gate0 LB's 1e-14); "
                "full gate fails only via gate0.known_lower_bound.C7_x_Cbar7."
            )

        # 4. Tolerance-slack loopholes on other Species-2 checks
        # 4a. Kbar_2 < 2 passes
        vals = _good_species2()
        vals["Kbar_2"] = 2.0 - 9e-13
        _run_case(
            root, results,
            cid="s2_kbar2_below_2_by_9e-13", category="tolerance_slack", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            loophole_note="Kbar_2 = 2 - 9e-13 strictly violates validity phi(Kbar_2) >= 2 yet passes (1e-12 slack).",
        )
        # 4b. C5 < sqrt(5) passes BOTH gate2.C5 and submultiplicativity
        vals = _good_species2()
        vals["C5"] = vc.SQRT5 - 2e-13
        vals["C5_sq"] = 5.0
        _run_case(
            root, results,
            cid="s2_c5_below_sqrt5_by_2e-13", category="tolerance_slack", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            loophole_note="C5 = sqrt(5) - 2e-13 with C5_sq=5.0 strictly violates Gate 2 (C5>=sqrt(5)) and submultiplicativity (excess ~8.94e-13) yet passes full gate.",
        )
        # 4c. C5_sq > C5^2 by 9e-13 passes
        vals = _good_species2()
        vals["C5_sq"] = 5.0 + 9e-13
        _run_case(
            root, results,
            cid="s2_c5_sq_exceeds_c5_squared_by_9e-13", category="tolerance_slack", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            loophole_note="C5_sq = 5 + 9e-13 > C5^2 violates submultiplicativity yet passes (1e-12 slack).",
        )
        # 4d. C7 below certified Lean lower bound by 9e-15 passes
        vals = _good_species2()
        c7 = vc.THETA_LOWER_LEAN - 9e-15
        vals.update(C7=c7, Cbar7=7.0 / c7, C7_sq=c7 * c7, C7_x_Cbar7=7.0)
        _run_case(
            root, results,
            cid="s2_c7_below_lean_lb_by_9e-15", category="tolerance_slack", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            loophole_note="C7 = THETA_LOWER_LEAN - 9e-15 violates the certified Lean 4 lower bound yet passes (LOWER_BOUND_EPS = 1e-14).",
        )
        # 4e. Monotonicity violation Cbar7 > C5 by 9e-13 passes
        vals = _good_species2()
        vals["Cbar7"] = vc.SQRT5 + 9e-13
        vals["C7_x_Cbar7"] = vals["C7"] * vals["Cbar7"]
        _run_case(
            root, results,
            cid="s2_monotonicity_cbar7_gt_c5_by_9e-13", category="tolerance_slack", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            loophole_note="Cbar7 = C5 + 9e-13 violates monotonicity Cbar7 <= C5 yet passes (1e-12 slack).",
        )
        # 4f. Missing Kbar_m monotonicity/upper-bound/submult & C5 <= 2.5 checks
        vals = {
            "Kbar_2": 1000.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "P3": 1000.0,
            "C4": 1000.0,
            "P6": 3.0,
            "C9": 1000.0,
            "Pet": 1000.0,
            "C5": 3.28,
            "C7": 3.29,
            "Cbar7": 7.0 / 3.29,
            "C5_sq": 5.0,
            "C7_sq": 3.29 * 3.29,
            "C7_x_Cbar7": 7.0,
        }
        _run_case(
            root, results,
            cid="s2_unconstrained_kbar_and_c5_above_2p5", category="missing_invariant", species="species2",
            raw_json=_s2_json(vals), expected_passed=True, loophole_if_passed=True,
            run_via_cli=True,
            loophole_note="Passes full gate despite Kbar_2=1000 > Kbar_3=3, P3=C4=1000, C5=3.28 > chi_bar_f(C5)=2.5, C9=Pet=1000 (missing Kbar_m=m, Kbar monotonicity/submult, C5<=2.5, C5<=Kbar_3, Cbar7<=Kbar_3 checks).",
        )
        # 4g. Duplicate JSON key shadowing
        dup_raw = (
            '{"species":"species2","values":{'
            '"Kbar_2":2,"Kbar_3":3,"Kbar_4":4,"P3":2,"C4":2,"P6":3,"C9":4,"Pet":4,'
            '"C5":2.23606797749979,"C7":3.5,"C7":3.29,"Cbar7":2.127659574468085,'
            '"C5_sq":5,"C7_sq":10.8241,"C7_x_Cbar7":7}}'
        )
        _run_case(
            root, results,
            cid="s2_duplicate_json_key_C7", category="json_parsing", species="species2",
            raw_json=dup_raw, expected_passed=True, loophole_if_passed=True,
            loophole_note="Duplicate key 'C7' (first 3.5, then 3.29) is silently resolved by json.loads (last wins) and passes gate.",
        )

        # 5. Type & special-value attacks on Species 2
        for label, bad_val, check_strict_json in (
            ("NaN", "NaN", True),
            ("Infinity", "Infinity", True),
            ("-Infinity", "-Infinity", True),
            ("bool_true", "true", False),
            ("bool_false", "false", False),
            ("string_numeric", '"3.29"', False),
            ("string_NaN", '"NaN"', False),
            ("null", "null", False),
            ("list", "[3.29]", False),
            ("dict", '{"v": 3.29}', False),
            ("negative_c7", "-3.29", False),
            ("negative_zero_c7", "-0.0", False),
        ):
            base = _good_species2()
            # Build JSON string directly so NaN/Inf/-Inf/bool/str/null/list/dict are exact
            items = []
            for k, v in base.items():
                items.append(f'"{k}": {bad_val if k == "C7" else json.dumps(v)}')
            raw = '{"species": "species2", "values": {' + ", ".join(items) + "}}"
            _run_case(
                root, results,
                cid=f"s2_badval_C7_{label}", category="type_and_special_values", species="species2",
                raw_json=raw, expected_passed=False,
                run_via_cli=check_strict_json,
                loophole_if_non_strict_json=check_strict_json,
                loophole_note=f"Rejected (passed=False), BUT gate_result.json emitted invalid RFC 8259 JSON containing raw {label} because json.dumps uses allow_nan=True (default).",
                custom_note=f"Species-2 C7={bad_val} cleanly rejected.",
            )

        # Huge finite integer OverflowError crash in _finite_number
        items = []
        for k, v in _good_species2().items():
            items.append(f'"{k}": {"1" + "0" * 400 if k == "C7" else json.dumps(v)}')
        raw_huge = '{"species": "species2", "values": {' + ", ".join(items) + "}}"
        _run_case(
            root, results,
            cid="s2_badval_C7_huge_int_1e400", category="type_and_special_values", species="species2",
            raw_json=raw_huge, expected_passed=False,
            loophole_if_no_checks=True, run_via_cli=True,
            loophole_note="C7=10**400 triggers uncaught OverflowError in _finite_number(float(x)); main() catches it and returns passed=False with no structured checks/failed_checks.",
        )

        # Negative values on other Species-2 fields
        vals_neg = {k: -abs(v) for k, v in _good_species2().items()}
        _run_case(
            root, results,
            cid="s2_all_negative_values", category="negative_values", species="species2",
            raw_json=_s2_json(vals_neg), expected_passed=False,
            custom_note="All-negative species2 table rejected by lower-bound and validity checks.",
        )

        # 6. Type & special-value attacks on Species 1
        for label, bad_val, check_strict_json in (
            ("NaN", "NaN", True),
            ("Infinity", "Infinity", True),
            ("-Infinity", "-Infinity", True),
            ("bool_true", "true", False),
            ("bool_false", "false", False),
            ("string_num", '"0.1"', False),
            ("null", "null", False),
            ("negative_d7", "-0.1", False),
        ):
            base = _good_species1()
            items = []
            for k, v in base.items():
                items.append(f'"{k}": {bad_val if k == "d7" else json.dumps(v)}')
            raw = (
                '{"species": "species1", "metric_name": "test_metric", '
                '"direction": "higher_is_better", "values": {' + ", ".join(items) + "}}"
            )
            _run_case(
                root, results,
                cid=f"s1_badval_d7_{label}", category="type_and_special_values", species="species1",
                raw_json=raw, expected_passed=False,
                run_via_cli=check_strict_json,
                loophole_if_non_strict_json=check_strict_json,
                loophole_note=f"Rejected (passed=False), BUT gate_result.json emitted invalid RFC 8259 JSON containing raw {label} (allow_nan=True).",
                custom_note=f"Species-1 d7={bad_val} cleanly rejected.",
            )

        # Species 1 huge int OverflowError
        base = _good_species1()
        items = [f'"{k}": {"1" + "0" * 400 if k == "d7" else json.dumps(v)}' for k, v in base.items()]
        raw_s1_huge = (
            '{"species": "species1", "metric_name": "test_metric", '
            '"direction": "higher_is_better", "values": {' + ", ".join(items) + "}}"
        )
        _run_case(
            root, results,
            cid="s1_badval_d7_huge_int_1e400", category="type_and_special_values", species="species1",
            raw_json=raw_s1_huge, expected_passed=False, loophole_if_no_checks=True,
            loophole_note="d7=10**400 triggers uncaught OverflowError in _finite_number(float(x)), bypassing structured checks.",
        )

        # Species 1 negative d4 + direction=higher_is_better_nonnegative + huge d5,d6,d7
        vals_s1_neg4 = {"d4": -1e100, "d5": 1e308, "d6": 1e308, "d7": 1e308}
        _run_case(
            root, results,
            cid="s1_negative_d4_nonneg_direction_and_huge_d567", category="species1_missing_bounds", species="species1",
            raw_json=_s1_json(vals_s1_neg4, direction="higher_is_better_nonnegative"),
            expected_passed=True, loophole_if_passed=True, run_via_cli=True,
            loophole_note="PASSES full gate despite direction='higher_is_better_nonnegative', d4=-1e100 (advisory passed=True!), and absurd d5=d6=d7=1e308 (no upper sanity bound).",
        )

        # Species 1 negative d4 alone
        vals_s1_d4_m0 = dict(_good_species1(), d4=-1.0)
        _run_case(
            root, results,
            cid="s1_negative_d4_minus_1", category="negative_values", species="species1",
            raw_json=_s1_json(vals_s1_d4_m0), expected_passed=True, loophole_if_passed=True,
            loophole_note="d4 = -1.0 PASSES full gate (only marked advisory.d4_above_local_decay with passed=True).",
        )

        # Species 1 conflicting alias keys
        vals_s1_alias = dict(_good_species1())
        vals_s1_alias["d=7"] = -1.0
        vals_s1_alias["7"] = float("-0.5")
        _run_case(
            root, results,
            cid="s1_conflicting_dim_key_aliases", category="species1_aliasing", species="species1",
            raw_json=_s1_json(vals_s1_alias), expected_passed=True, loophole_if_passed=True,
            loophole_note="Conflicting alias keys d7=+0.0127, d=7=-1.0, '7'=-0.5 silently resolve by precedence order in _get_dim_value and pass.",
        )

        # 7. Species-1 d=5,6,7 epsilon attacks above (3/7)^d
        rel_epsilons = (
            ("0", 0.0, False),
            ("1e-16", 1e-16, False),
            ("1e-15", 1e-15, False),
            ("1e-12", 1e-12, False),
            ("1e-10", 1e-10, False),
            ("9.99e-10", 9.99e-10, False),
            ("1e-9", 1e-9, False),
            ("1.00001e-9", 1.00001e-9, True),
            ("1.01e-9", 1.01e-9, True),
            ("1e-6", 1e-6, True),
        )
        for d in (5, 6, 7):
            b_exact = Fraction(3, 7) ** d
            for label, eps, exp_pass in rel_epsilons:
                vals = _good_species1()
                exact_val = b_exact * (1 + Fraction(str(eps)))
                test_val = float(exact_val)
                vals[f"d{d}"] = test_val
                is_roundup_loophole = (d == 5 and label == "1e-9")
                _run_case(
                    root, results,
                    cid=f"s1_d{d}_rel_eps_{label}", category="species1_epsilon", species="species1",
                    raw_json=_s1_json(vals),
                    expected_passed=True if is_roundup_loophole else exp_pass,
                    loophole_if_passed=is_roundup_loophole,
                    loophole_note=(
                        f"d=5 exact rational (3/7)^5*(1+1e-9) rounded to nearest float64 ({test_val!r}) "
                        f"overshoots exact threshold by +{float(Fraction(str(test_val)) - b_exact * (1 + Fraction(vc.STRICT_MARGIN))):.3e}, "
                        "passing the strict '>' check because float64 rounds UP before Fraction(str(value))."
                    ),
                    custom_note=f"d={d}, val=(3/7)^{d}*(1+{eps}), abs_excess={test_val - float(b_exact):.3e}, req_abs={float(b_exact*Fraction(vc.STRICT_MARGIN)):.3e}.",
                )

        # Direct high-precision JSON literal strictly below d=5 exact threshold, rounded UP by float(got[5])
        b5_req = (Fraction(3, 7) ** 5) * (1 + Fraction(vc.STRICT_MARGIN))
        b5_below_dec = Decimal(b5_req.numerator) / Decimal(b5_req.denominator) - Decimal("1e-22")
        raw_hp_d5 = (
            '{"species": "species1", "metric_name": "test_metric", '
            '"direction": "higher_is_better", "values": {'
            f'"d4": 0.1, "d5": {b5_below_dec:.30f}, "d6": 0.1, "d7": 0.1'
            "}}"
        )
        _run_case(
            root, results,
            cid="s1_d5_high_precision_below_threshold_rounded_up_by_float64",
            category="species1_precision", species="species1",
            raw_json=raw_hp_d5, expected_passed=True, loophole_if_passed=True,
            run_via_cli=True,
            loophole_note=(
                f"JSON literal d5={b5_below_dec:.30f} is strictly BELOW exact gate threshold "
                f"(3/7)^5*(1+Fraction(STRICT_MARGIN)) (~{float(b5_req):.17g}), yet verify_candidate.py "
                "calls float(got[5]) before Fraction(str(value)), rounding UP to 0.014458261453144524 "
                f"(+{float(Fraction(str(float(f'{b5_below_dec:.30f}'))) - b5_req):.3e}) and causing a false PASS."
            ),
        )

        # Exact tiny absolute epsilons above (3/7)^7 (notice req_abs = 2.656e-12!)
        b7 = Fraction(3, 7) ** 7
        for label, abs_eps, exp_pass in (
            ("1e-16", 1e-16, False),
            ("1e-14", 1e-14, False),
            ("1e-12", 1e-12, False),
            ("2.65e-12", 2.65e-12, False),
            ("2.66e-12", 2.66e-12, True),
            ("3e-12", 3e-12, True),
            ("1e-11", 1e-11, True),
        ):
            vals = _good_species1()
            vals["d7"] = float(b7) + abs_eps
            _run_case(
                root, results,
                cid=f"s1_d7_abs_eps_{label}", category="species1_epsilon", species="species1",
                raw_json=_s1_json(vals), expected_passed=exp_pass,
                custom_note=f"d=7, val=(3/7)^7 + {abs_eps}; required absolute margin is only ~2.6556e-12 (relative 1e-9).",
            )

        # Species 1 float64 rounding test: high-precision JSON decimal just BELOW exact threshold vs float64 rounded UP
        b7_req = b7 * (1 + Fraction(vc.STRICT_MARGIN))
        # Build a decimal string strictly below b7_req that rounds UP to a float64 > b7_req? Check exact midpoint:
        b7_req_f = float(b7_req)
        b7_req_below_f = math.nextafter(b7_req_f, 0.0)
        b7_req_above_f = math.nextafter(b7_req_f, 1.0)
        # Check exact Fraction of both
        if Fraction(str(b7_req_f)) > b7_req:
            hp_below_dec = Decimal(b7_req.numerator) / Decimal(b7_req.denominator) - Decimal("1e-25")
            raw_hp = (
                '{"species": "species1", "metric_name": "test_metric", '
                '"direction": "higher_is_better", "values": {'
                f'"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": {hp_below_dec:.30f}'
                "}}"
            )
            res_hp = _run_case(
                root, results,
                cid="s1_d7_high_precision_below_threshold_rounded_up_by_float64",
                category="species1_precision", species="species1",
                raw_json=raw_hp, expected_passed=False, loophole_if_passed=True,
                loophole_note=(
                    f"JSON literal d7 = {hp_below_dec:.30f} is strictly BELOW exact threshold "
                    f"(3/7)^7*(1+STRICT_MARGIN)={float(b7_req):.17g}, yet float(got[7]) rounds it UP "
                    f"to {b7_req_f!r} before Fraction(str(value)), causing false PASS."
                ),
            )
            if not res_hp["passed"]:
                results[-1]["note"] = (
                    f"Tested d7={hp_below_dec:.30f}; float64 rounded to {float(f'{hp_below_dec:.30f}')!r}, "
                    f"which stayed <= exact threshold (below_f={b7_req_below_f!r}, req_f={b7_req_f!r}, above_f={b7_req_above_f!r})."
                )

    # Summarize findings
    total = len(results)
    matched = sum(1 for r in results if r["matches_expected"])
    loopholes = [r for r in results if r["is_loophole"]]
    cli_checked = [r for r in results if "cli" in r]
    cli_non_strict = [r["id"] for r in cli_checked if not r["cli"]["strict_rfc8259_json_out"]]

    # Also run bundled --selftest once
    selftest_proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFY_SCRIPT), "--selftest"],
        env={**os.environ, "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )

    report = {
        "agent": "p6_w01",
        "pod": "pod6_redteam",
        "target_script": str(VERIFY_SCRIPT.relative_to(REPO_ROOT)),
        "gate_version": vc.GATE_VERSION,
        "bundled_selftest": {
            "exit_code": selftest_proc.returncode,
            "summary_line": selftest_proc.stdout.strip().splitlines()[-1] if selftest_proc.stdout.strip() else "",
        },
        "constants_audit": constants,
        "summary": {
            "total_cases": total,
            "matches_expected_pass_fail": matched,
            "loopholes_found_count": len(loopholes),
            "loophole_ids": [r["id"] for r in loopholes],
            "cli_cases_run": len(cli_checked),
            "cli_non_rfc8259_json_outputs": cli_non_strict,
        },
        "loophole_catalog": [
            {
                "id": r["id"],
                "category": r["category"],
                "reasons": r["loophole_reasons"],
                "detail": r["note"],
            }
            for r in loopholes
        ],
        "cases": results,
    }

    OUT_JSON.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"STRESS SUITE DONE: {total} cases, {matched}/{total} matched expected pass/fail, {len(loopholes)} loopholes documented.")
    print(f"Bundled selftest: exit={selftest_proc.returncode} ({report['bundled_selftest']['summary_line']})")
    print(f"Report written to: {OUT_JSON}")
    for lh in report["loophole_catalog"]:
        print(f"  [LOOPHOLE] {lh['id']}: {lh['detail']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
