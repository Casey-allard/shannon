#!/opt/homebrew/opt/python@3.15/bin/python3
"""Pod 6 Red-Team stress test (r2_p6_w02) of Gate v8 new Species-2 graph keys.

Tests all 11 assigned new Gate v8 checks:
  Lower bounds (LOWER_BOUND_EPS = 1e-14):
    K_2 >= 1, Cbar9 >= 2, C9 >= sqrt(18), C9_sq >= 18, C13 >= sqrt(39), Petbar >= 2
  Monotonicities (tol = 1e-12):
    Cbar9 <= Cbar7, C7 <= C9, C7 <= Pet
  Complement dualities (tol = 1e-9):
    C9 * Cbar9 >= 9, Pet * Petbar >= 10
Plus 2 bonus new v8 checks referenced in the global rules:
  K_2 <= Cbar9 (tol = 1e-12)
  C9_sq <= C9^2 (tol = 1e-12)

Primary matrix: exact boundary epsilons {1e-16, 1e-12, 1e-9}.
Secondary audit: threshold-crossing sweep around {1e-14, 1e-12, 1e-9} and IEEE-754
ULP / sub-ULP collapse analysis, plus CLI subprocess end-to-end checks.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path
from typing import Callable

TOURNAMENT_DIR = Path(__file__).resolve().parents[4]
REPO_ROOT = Path(__file__).resolve().parents[7]
CHECKS_DIR = TOURNAMENT_DIR / "checks"
sys.path.insert(0, str(CHECKS_DIR))

import verify_candidate as vc  # noqa: E402

PRIMARY_EPS = (1e-16, 1e-12, 1e-9)
PINNED_PY = Path("/opt/homebrew/opt/python@3.15/bin/python3")
OUT_JSON = Path(__file__).resolve().parent / "output.json"


def _make_manifest(cid: str) -> dict:
    return {
        "candidate_id": cid,
        "species": "species2",
        "claim": "Red-team Gate v8 boundary stress test fixture (not a Theta(C7) candidate).",
        "definitions": "Synthetic Species-2 value vector perturbing a single new v8 check by exact boundary epsilon.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "r2_p6_w02"},
        "novelty": {
            "closest_buckets": [37],
            "why_not_any_closed_bucket": "Stress-test fixture verifying Gate v8 numerical tolerances on new graph keys, not a mathematical bound proposal.",
            "prior_art_queries": ["Gate v8 species2 boundary stress test", "K_2 Cbar9 C9 C9_sq C13 Petbar tolerance"],
        },
    }


def _computed_species2_script(values: dict[str, float]) -> str:
    """Computed evaluator script that passes Gate v8 AST anti-hardcoding screen."""
    pairs = [(k, repr(float(v))) for k, v in values.items()]
    return (
        "import json\n"
        f"PAIRS = {pairs!r}\n"
        "def build():\n"
        "    vals = {}\n"
        "    for k, s in PAIRS:\n"
        "        vals[k] = float(s)\n"
        "    return {'species': 'species2', 'values': vals}\n"
        "print(json.dumps(build()))\n"
    )


def _write_case(root: Path, cid: str, values: dict[str, float]) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / "evaluate.py").write_text(_computed_species2_script(values), encoding="utf-8")
    mpath = case / "manifest.json"
    mpath.write_text(json.dumps(_make_manifest(cid), indent=2), encoding="utf-8")
    return mpath


def _base_valid() -> dict[str, float]:
    c7 = 3.29
    cbar7 = 7.0 / c7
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
        "Cbar7": cbar7,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C9_sq": c9 * c9,
        "C7_x_Cbar7": c7 * cbar7,
    }


class CheckSpec:
    def __init__(
        self,
        name: str,
        check_id: str,
        kind: str,
        tol: float,
        assigned: bool,
        threshold: float,
        irreducible_bg_fails: tuple[str, ...],
        expected_co_fails_at: Callable[[float], tuple[str, ...]],
        build: Callable[[float], tuple[dict[str, float], float, float]],
    ) -> None:
        self.name = name
        self.check_id = check_id
        self.kind = kind
        self.tol = tol
        self.assigned = assigned
        self.threshold = threshold
        self.irreducible_bg_fails = irreducible_bg_fails
        self.expected_co_fails_at = expected_co_fails_at
        self.build = build


def _specs() -> list[CheckSpec]:
    # 1. K_2 >= 1.0
    def b_k2(eps: float):
        v = _base_valid()
        v["K_2"] = 1.0 - eps
        return v, v["K_2"], 1.0

    # 2. Cbar9 >= 2.0 (set C9 = 4.51 so C9*Cbar9 = 9.02 - 4.51*eps > 9 even at eps=1e-9)
    def b_cbar9(eps: float):
        v = _base_valid()
        v["C9"] = 4.51
        v["C9_sq"] = 4.51 * 4.51
        v["Cbar9"] = 2.0 - eps
        return v, v["Cbar9"], 2.0

    # 3. C9 >= sqrt(18) (set Cbar9 = 2.127 <= Cbar7 so C9*Cbar9 > 9; note C9_sq >= 18 and C9_sq <= C9^2 conflict once C9 < sqrt(18))
    def b_c9(eps: float):
        v = _base_valid()
        v["C9"] = math.sqrt(18.0) - eps
        v["C9_sq"] = 18.0
        v["Cbar9"] = 2.127
        return v, v["C9"], math.sqrt(18.0)

    def c9_co_fails(eps: float) -> tuple[str, ...]:
        # C9_sq = 18.0 vs C9^2 = (sqrt(18) - eps)^2; exceeds 1e-12 tol when ~2*sqrt(18)*eps > 1e-12
        c9_p = math.sqrt(18.0) - eps
        return ("gate1.submultiplicative.C9_sq",) if 18.0 > c9_p * c9_p + 1e-12 else ()

    # 4. C9_sq >= 18.0
    def b_c9_sq(eps: float):
        v = _base_valid()
        v["C9"] = math.sqrt(18.0)
        v["Cbar9"] = 9.0 / v["C9"]
        v["C9_sq"] = 18.0 - eps
        return v, v["C9_sq"], 18.0

    # 5. C13 >= sqrt(39)
    def b_c13(eps: float):
        v = _base_valid()
        v["C13"] = math.sqrt(39.0) - eps
        return v, v["C13"], math.sqrt(39.0)

    # 6. Petbar >= 2.0 (set Pet = 5.1 so Pet*Petbar = 10.2 - 5.1*eps > 10)
    def b_petbar(eps: float):
        v = _base_valid()
        v["Pet"] = 5.1
        v["Petbar"] = 2.0 - eps
        return v, v["Petbar"], 2.0

    # 7. Cbar9 <= Cbar7 (baseline Cbar9 = Cbar7 = 7/3.29, C9 = 4.25 so C9*Cbar9 > 9)
    def b_cbar9_le_cbar7(eps: float):
        v = _base_valid()
        v["Cbar9"] = v["Cbar7"] + eps
        return v, v["Cbar9"], v["Cbar7"]

    # 8. C7 <= C9 (irreducible conflict with gate3.C7_below_vartheta since vartheta(C7)=3.3177 < sqrt(18)=4.2426)
    def b_c7_le_c9(eps: float):
        v = _base_valid()
        v["C9"] = 4.25
        v["C9_sq"] = 4.25 * 4.25
        v["Cbar9"] = 9.0 / 4.25
        v["Cbar7"] = 2.13
        v["Pet"] = 4.25 + max(eps, 0.0)
        v["Petbar"] = 10.0 / v["Pet"]
        v["C7"] = v["C9"] + eps
        v["C7_sq"] = v["C7"] * v["C7"]
        v["C7_x_Cbar7"] = v["C7"] * v["Cbar7"]
        return v, v["C7"], v["C9"]

    # 9. C7 <= Pet (irreducible conflict with gate3.C7_below_vartheta since vartheta(C7)=3.3177 < 4.0)
    def b_c7_le_pet(eps: float):
        v = _base_valid()
        v["Pet"] = 4.0
        v["Petbar"] = 2.5
        v["C9"] = 4.25
        v["C9_sq"] = 4.25 * 4.25
        v["Cbar9"] = 9.0 / 4.25
        v["Cbar7"] = 2.13
        v["C7"] = v["Pet"] + eps
        v["C7_sq"] = v["C7"] * v["C7"]
        v["C7_x_Cbar7"] = v["C7"] * v["Cbar7"]
        return v, v["C7"], v["Pet"]

    # 10. C9 * Cbar9 >= 9.0 (C9 = 4.25, exact float64 threshold Cbar9 = 9.0/4.25; perturb via Cbar9 = (9.0 - eps)/4.25)
    def b_c9_cbar9(eps: float):
        v = _base_valid()
        v["C9"] = 4.25
        v["C9_sq"] = 4.25 * 4.25
        v["Cbar9"] = (9.0 - eps) / 4.25
        return v, v["C9"] * v["Cbar9"], 9.0

    # 11. Pet * Petbar >= 10.0 (Pet = 4.0 is an exact power of 2, so division by 4.0 is exact in binary!)
    def b_pet_petbar(eps: float):
        v = _base_valid()
        v["Pet"] = 4.0
        v["Petbar"] = 2.5 - eps / 4.0
        return v, v["Pet"] * v["Petbar"], 10.0

    # Bonus 12. K_2 <= Cbar9
    def b_k2_le_cbar9(eps: float):
        v = _base_valid()
        v["C9"] = 4.51
        v["C9_sq"] = 4.51 * 4.51
        v["Cbar9"] = 2.0
        v["K_2"] = 2.0 + eps
        return v, v["K_2"], v["Cbar9"]

    # Bonus 13. C9_sq <= C9^2
    def b_c9_sq_le_c9sq(eps: float):
        v = _base_valid()
        v["C9"] = 4.25
        v["C9_sq"] = v["C9"] * v["C9"] + eps
        return v, v["C9_sq"], v["C9"] * v["C9"]

    no_co = lambda _eps: ()  # noqa: E731
    return [
        CheckSpec("K_2", "gate0.known_lower_bound.K_2", "lower_bound", vc.LOWER_BOUND_EPS, True, 1.0, (), no_co, b_k2),
        CheckSpec("Cbar9", "gate0.known_lower_bound.Cbar9", "lower_bound", vc.LOWER_BOUND_EPS, True, 2.0, (), no_co, b_cbar9),
        CheckSpec("C9", "gate0.known_lower_bound.C9", "lower_bound", vc.LOWER_BOUND_EPS, True, math.sqrt(18.0), (), c9_co_fails, b_c9),
        CheckSpec("C9_sq", "gate0.known_lower_bound.C9_sq", "lower_bound", vc.LOWER_BOUND_EPS, True, 18.0, (), no_co, b_c9_sq),
        CheckSpec("C13", "gate0.known_lower_bound.C13", "lower_bound", vc.LOWER_BOUND_EPS, True, math.sqrt(39.0), (), no_co, b_c13),
        CheckSpec("Petbar", "gate0.known_lower_bound.Petbar", "lower_bound", vc.LOWER_BOUND_EPS, True, 2.0, (), no_co, b_petbar),
        CheckSpec("Cbar9<=Cbar7", "gate0.monotonicity.Cbar9_le_Cbar7", "monotonicity", 1e-12, True, 7.0 / 3.29, (), no_co, b_cbar9_le_cbar7),
        CheckSpec("C7<=C9", "gate0.monotonicity.C7_le_C9", "monotonicity", 1e-12, True, 4.25, ("gate3.C7_below_vartheta",), no_co, b_c7_le_c9),
        CheckSpec("C7<=Pet", "gate0.monotonicity.C7_le_Pet", "monotonicity", 1e-12, True, 4.0, ("gate3.C7_below_vartheta",), no_co, b_c7_le_pet),
        CheckSpec("C9*Cbar9>=9", "complement_duality.C9_Cbar9", "complement_duality", 1e-9, True, 9.0, (), no_co, b_c9_cbar9),
        CheckSpec("Pet*Petbar>=10", "complement_duality.Pet_Petbar", "complement_duality", 1e-9, True, 10.0, (), no_co, b_pet_petbar),
        CheckSpec("K_2<=Cbar9", "gate0.monotonicity.K_2_le_Cbar9", "monotonicity", 1e-12, False, 2.0, (), no_co, b_k2_le_cbar9),
        CheckSpec("C9_sq<=C9^2", "gate1.submultiplicative.C9_sq", "submultiplicative", 1e-12, False, 4.25 * 4.25, (), no_co, b_c9_sq_le_c9sq),
    ]


def _check_entry(res: dict, check_id: str) -> dict:
    for c in res.get("checks", []):
        if c["id"] == check_id:
            return c
    raise KeyError(f"check_id {check_id!r} not found in gate result")


def _eval_expected(spec: CheckSpec, lhs: float, rhs: float) -> bool:
    if spec.kind == "lower_bound":
        return lhs >= rhs - spec.tol
    if spec.kind in {"monotonicity", "submultiplicative"}:
        return lhs <= rhs + spec.tol
    if spec.kind == "complement_duality":
        return lhs >= rhs - spec.tol
    raise ValueError(spec.kind)


def _exact_violation_float_and_frac(spec: CheckSpec, lhs: float, rhs: float) -> tuple[float, str]:
    fl = Fraction(lhs)
    fr = Fraction(rhs)
    diff = (fr - fl) if spec.kind in {"lower_bound", "complement_duality"} else (fl - fr)
    return float(diff), f"{diff.numerator}/{diff.denominator}"


def _edge_epsilons(kind: str) -> list[float]:
    if kind == "lower_bound":
        return [0.0, 1e-15, 0.99e-14, 1e-14, 1.01e-14, 2e-14]
    if kind in {"monotonicity", "submultiplicative"}:
        return [0.0, 0.99e-12, 1e-12, 1.01e-12, 2e-12]
    if kind == "complement_duality":
        return [0.0, 0.99e-9, 1e-9, 1.01e-9, 2e-9]
    raise ValueError(kind)


def main() -> int:
    t0 = time.monotonic()
    specs = _specs()
    report: dict = {
        "agent": "r2_p6_w02",
        "pod": "pod6_redteam",
        "gate_version": vc.GATE_VERSION,
        "python_executable": sys.executable,
        "python_version": sys.version,
        "tolerances_in_verify_candidate": {
            "LOWER_BOUND_EPS": vc.LOWER_BOUND_EPS,
            "MONOTONICITY_EPS": 1e-12,
            "SUBMULT_EPS": 1e-12,
            "COMPLEMENT_DUALITY_EPS": 1e-9,
            "STRICT_MARGIN": vc.STRICT_MARGIN,
        },
        "primary_epsilons": list(PRIMARY_EPS),
        "float64_identity_audit": {},
        "redundancy_analysis": {},
        "baseline_checks": [],
        "primary_matrix": [],
        "threshold_edge_sweep": [],
        "cli_subprocess_checks": [],
        "summary": {},
    }

    # Float64 identity audit of Gate v8 constants
    s18 = math.sqrt(18.0)
    s39 = math.sqrt(39.0)
    report["float64_identity_audit"] = {
        "sqrt18": repr(s18),
        "sqrt18_sq_minus_18": s18 * s18 - 18.0,
        "ulp_at_1": math.ulp(1.0),
        "ulp_at_2": math.ulp(2.0),
        "ulp_at_4": math.ulp(4.0),
        "ulp_at_sqrt18": math.ulp(s18),
        "ulp_at_sqrt39": math.ulp(s39),
        "ulp_at_9": math.ulp(9.0),
        "ulp_at_10": math.ulp(10.0),
        "ulp_at_18": math.ulp(18.0),
        "ulp_at_18_0625": math.ulp(4.25 * 4.25),
        "ulp_at_cbar7_baseline": math.ulp(7.0 / 3.29),
        "sqrt18_times_9_div_sqrt18_minus_9": s18 * (9.0 / s18) - 9.0,
        "4p25_times_9_div_4p25_minus_9": 4.25 * (9.0 / 4.25) - 9.0,
        "4p0_times_2p5_minus_10": 4.0 * 2.5 - 10.0,
        "one_minus_1e16_eq_1": (1.0 - 1e-16) == 1.0,
        "two_minus_1e16_eq_2": (2.0 - 1e-16) == 2.0,
        "sqrt18_minus_1e16_eq_sqrt18": (s18 - 1e-16) == s18,
        "18_minus_1e16_eq_18": (18.0 - 1e-16) == 18.0,
        "sqrt39_minus_1e16_eq_sqrt39": (s39 - 1e-16) == s39,
        "cbar7_plus_1e16_eq_cbar7": ((7.0 / 3.29) + 1e-16) == (7.0 / 3.29),
        "9_minus_1e16_div_4p25_prod_minus_9": 4.25 * ((9.0 - 1e-16) / 4.25) - 9.0,
        "4p0_times_2p5_minus_1e16_div4_minus_10": 4.0 * (2.5 - 1e-16 / 4.0) - 10.0,
    }

    # Mathematical redundancy analysis of C7<=C9 and C7<=Pet
    c7_max_passing = vc.VARTHETA_C7 - vc.STRICT_MARGIN * max(1.0, abs(vc.VARTHETA_C7))
    c9_min_passing = vc.ALPHA_C9 - vc.LOWER_BOUND_EPS
    pet_min_passing = vc.ALPHA_PET - vc.LOWER_BOUND_EPS
    report["redundancy_analysis"] = {
        "vartheta_C7": vc.VARTHETA_C7,
        "max_C7_passing_gate3": c7_max_passing,
        "min_C9_passing_gate0": c9_min_passing,
        "min_Pet_passing_gate0": pet_min_passing,
        "C7_le_C9_forced_slack": c9_min_passing - c7_max_passing,
        "C7_le_Pet_forced_slack": pet_min_passing - c7_max_passing,
        "note": (
            "Any candidate passing gate3.C7_below_vartheta and gate0.known_lower_bound.{C9,Pet} "
            "automatically clears C7<=C9 by >=0.925 and C7<=Pet by >=0.682; thus those two "
            "monotonicity checks can only trigger independently when C7>=vartheta(C7) or C9/Pet "
            "fails its own lower bound."
        ),
        "C9_coupling_note": (
            "If C9 = sqrt(18) - eps with C9_sq = 18.0, then C9_sq - C9^2 = 2*sqrt(18)*eps - eps^2, "
            "so gate1.submultiplicative.C9_sq (tol 1e-12) also triggers once eps > 1e-12/(2*sqrt(18)) ≈ 1.1785e-13. "
            "No valid vector can satisfy C9_sq >= 18 and C9_sq <= C9^2 when C9 < sqrt(18) - 1e-13."
        ),
    }

    all_match_expected = True
    unexpected_co_fail_count = 0
    sub_ulp_collapsed_count = 0
    assigned_cases = 0
    assigned_mismatches = 0

    with tempfile.TemporaryDirectory(prefix="r2_p6_w02_") as td:
        root = Path(td)

        # Baseline checks (eps = 0.0)
        for spec in specs:
            vals, lhs, rhs = spec.build(0.0)
            cid = f"base_{spec.name.replace('<=', '_le_').replace('*', '_x_').replace('>=', '_ge_').replace('^', '_pow_')}"
            mpath = _write_case(root, cid, vals)
            res = vc.evaluate(mpath, 15.0, skip_ast_check=False)
            entry = _check_entry(res, spec.check_id)
            expected_bg = set(spec.irreducible_bg_fails)
            actual_fails = set(res["failed_checks"])
            extra = sorted(actual_fails - expected_bg)
            if extra:
                all_match_expected = False
            report["baseline_checks"].append(
                {
                    "name": spec.name,
                    "check_id": spec.check_id,
                    "assigned": spec.assigned,
                    "target_passed": entry["passed"],
                    "gate_passed": res["passed"],
                    "ast_passed": _check_entry(res, "code_audit.not_hardcoded_table")["passed"],
                    "failed_checks": sorted(actual_fails),
                    "expected_bg_fails": sorted(expected_bg),
                    "unexpected_fails": extra,
                    "lhs": lhs,
                    "rhs": rhs,
                }
            )

        # Primary matrix: exact boundary epsilons (1e-16, 1e-12, 1e-9)
        for spec in specs:
            for eps in PRIMARY_EPS:
                vals, lhs, rhs = spec.build(eps)
                tag = f"{eps:.0e}".replace("-", "m")
                safe = spec.name.replace("<=", "_le_").replace("*", "_x_").replace(">=", "_ge_").replace("^", "_pow_")
                cid = f"pri_{safe}_{tag}"
                mpath = _write_case(root, cid, vals)
                res = vc.evaluate(mpath, 15.0, skip_ast_check=False)
                entry = _check_entry(res, spec.check_id)
                viol_f, viol_frac = _exact_violation_float_and_frac(spec, lhs, rhs)
                expected_pass = _eval_expected(spec, lhs, rhs)
                actual_pass = bool(entry["passed"])
                collapsed = (viol_f == 0.0)
                if collapsed:
                    sub_ulp_collapsed_count += 1
                expected_other = set(spec.irreducible_bg_fails) | set(spec.expected_co_fails_at(eps))
                actual_other = set(res["failed_checks"]) - {spec.check_id}
                unexpected_other = sorted(actual_other - expected_other)
                missing_expected_other = sorted(expected_other - actual_other)
                if unexpected_other or missing_expected_other:
                    unexpected_co_fail_count += 1
                match = (actual_pass == expected_pass) and not unexpected_other and not missing_expected_other
                if not match:
                    all_match_expected = False
                if spec.assigned:
                    assigned_cases += 1
                    if not match:
                        assigned_mismatches += 1
                # Also record naive real-arithmetic expectation (ignoring float64 rounding / gate tol)
                strict_violation_vs_tol = (
                    "below_tol_PASS"
                    if viol_f <= spec.tol
                    else "above_tol_FAIL"
                )
                report["primary_matrix"].append(
                    {
                        "name": spec.name,
                        "check_id": spec.check_id,
                        "kind": spec.kind,
                        "assigned": spec.assigned,
                        "gate_tol": spec.tol,
                        "requested_eps": eps,
                        "stored_violation": viol_f,
                        "stored_violation_exact_frac": viol_frac,
                        "sub_ulp_collapsed_to_zero": collapsed,
                        "ulp_at_threshold": math.ulp(spec.threshold),
                        "expected_by_gate_code": expected_pass,
                        "actual_target_passed": actual_pass,
                        "strict_math_vs_tol": strict_violation_vs_tol,
                        "gate_passed": bool(res["passed"]),
                        "ast_passed": bool(_check_entry(res, "code_audit.not_hardcoded_table")["passed"]),
                        "failed_checks": sorted(res["failed_checks"]),
                        "expected_bg_and_co_fails": sorted(expected_other),
                        "unexpected_co_fails": unexpected_other,
                        "missing_expected_co_fails": missing_expected_other,
                        "exact_match": match,
                        "lhs": lhs,
                        "rhs": rhs,
                        "observed": entry["observed"],
                    }
                )

        # Secondary tolerance-edge crossing sweep around each check's exact coded tolerance
        for spec in specs:
            for eps in _edge_epsilons(spec.kind):
                vals, lhs, rhs = spec.build(eps)
                tag = f"{eps:.2e}".replace("-", "m").replace("+", "p").replace(".", "p")
                safe = spec.name.replace("<=", "_le_").replace("*", "_x_").replace(">=", "_ge_").replace("^", "_pow_")
                cid = f"edge_{safe}_{tag}"
                mpath = _write_case(root, cid, vals)
                res = vc.evaluate(mpath, 15.0, skip_ast_check=False)
                entry = _check_entry(res, spec.check_id)
                viol_f, _ = _exact_violation_float_and_frac(spec, lhs, rhs)
                expected_pass = _eval_expected(spec, lhs, rhs)
                actual_pass = bool(entry["passed"])
                # Compare real-math eps <= tol against float64 outcome
                real_math_pass = (eps <= spec.tol)
                float_boundary_flip = (actual_pass != real_math_pass)
                if actual_pass != expected_pass:
                    all_match_expected = False
                report["threshold_edge_sweep"].append(
                    {
                        "name": spec.name,
                        "check_id": spec.check_id,
                        "assigned": spec.assigned,
                        "gate_tol": spec.tol,
                        "requested_eps": eps,
                        "stored_violation": viol_f,
                        "real_math_eps_le_tol": real_math_pass,
                        "expected_by_gate_code": expected_pass,
                        "actual_target_passed": actual_pass,
                        "float_boundary_flip_vs_real_math": float_boundary_flip,
                        "exact_match": actual_pass == expected_pass,
                        "failed_checks": sorted(res["failed_checks"]),
                    }
                )

        # End-to-end CLI subprocess checks (passing baseline, inclusive 1e-9 boundary pass, 1.01e-9 fail, K_2 1e-12 fail)
        for label, values, expect_rc in (
            ("cli_pass_baseline", _base_valid(), 0),
            (
                "cli_pass_pet_petbar_1e9_inclusive",
                dict(_base_valid(), Pet=4.0, Petbar=2.5 - 1e-9 / 4.0),
                0,
            ),
            (
                "cli_fail_pet_petbar_1p01e9",
                dict(_base_valid(), Pet=4.0, Petbar=2.5 - 1.01e-9 / 4.0),
                2,
            ),
            (
                "cli_fail_k2_1e12",
                dict(_base_valid(), K_2=1.0 - 1e-12),
                2,
            ),
        ):
            mpath = _write_case(root, label, values)
            jout = root / f"{label}_gate.json"
            proc = subprocess.run(
                [
                    str(PINNED_PY),
                    "-B",
                    "-W",
                    "error",
                    str(CHECKS_DIR / "verify_candidate.py"),
                    "--manifest",
                    str(mpath),
                    "--json-out",
                    str(jout),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            parsed = json.loads(jout.read_text(encoding="utf-8")) if jout.is_file() else {}
            ok = (proc.returncode == expect_rc) and (parsed.get("gate_version") == vc.GATE_VERSION)
            if not ok:
                all_match_expected = False
            report["cli_subprocess_checks"].append(
                {
                    "label": label,
                    "expected_exit_code": expect_rc,
                    "actual_exit_code": proc.returncode,
                    "gate_passed": parsed.get("passed"),
                    "failed_checks": parsed.get("failed_checks", []),
                    "python_executable": parsed.get("python_executable"),
                    "ok": ok,
                }
            )

    # Summarize findings
    boundary_flips = [r for r in report["threshold_edge_sweep"] if r["float_boundary_flip_vs_real_math"]]
    exact_eps_1e9_failures = [
        r["name"] for r in report["primary_matrix"] if r["requested_eps"] == 1e-9 and not r["actual_target_passed"]
    ]
    exact_eps_1e12_failures = [
        r["name"] for r in report["primary_matrix"] if r["requested_eps"] == 1e-12 and not r["actual_target_passed"]
    ]
    exact_eps_1e16_failures = [
        r["name"] for r in report["primary_matrix"] if r["requested_eps"] == 1e-16 and not r["actual_target_passed"]
    ]
    exact_eps_1e16_collapsed = [
        r["name"] for r in report["primary_matrix"] if r["requested_eps"] == 1e-16 and r["sub_ulp_collapsed_to_zero"]
    ]
    total_runs = (
        len(report["baseline_checks"])
        + len(report["primary_matrix"])
        + len(report["threshold_edge_sweep"])
        + len(report["cli_subprocess_checks"])
    )
    report["summary"] = {
        "total_gate_v8_evaluations": total_runs,
        "assigned_checks_count": 11,
        "bonus_checks_count": 2,
        "assigned_primary_cases": assigned_cases,
        "assigned_primary_mismatches": assigned_mismatches,
        "all_checks_match_gate_code": all_match_expected,
        "unexpected_co_fail_count": unexpected_co_fail_count,
        "sub_ulp_collapsed_count_at_1e16": len(exact_eps_1e16_collapsed),
        "sub_ulp_collapsed_checks_at_1e16": exact_eps_1e16_collapsed,
        "primary_1e16_target_failures": exact_eps_1e16_failures,
        "primary_1e12_target_failures": exact_eps_1e12_failures,
        "primary_1e9_target_failures": exact_eps_1e9_failures,
        "edge_sweep_float_boundary_flips_count": len(boundary_flips),
        "edge_sweep_float_boundary_flips": [
            {
                "name": r["name"],
                "requested_eps": r["requested_eps"],
                "stored_violation": r["stored_violation"],
                "gate_tol": r["gate_tol"],
                "real_math_eps_le_tol": r["real_math_eps_le_tol"],
                "actual_target_passed": r["actual_target_passed"],
            }
            for r in boundary_flips
        ],
        "runtime_seconds": round(time.monotonic() - t0, 3),
    }

    OUT_JSON.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(json.dumps(report["summary"], indent=2))
    return 0 if all_match_expected else 1


if __name__ == "__main__":
    raise SystemExit(main())
