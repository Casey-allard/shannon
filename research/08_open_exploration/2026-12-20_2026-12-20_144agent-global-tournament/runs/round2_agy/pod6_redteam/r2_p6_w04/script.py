#!/opt/homebrew/opt/python@3.15/bin/python3
"""Adversarial stress test of Gate v8 (2026-12-20-v8) Species 1 checks.

Agent: r2_p6_w04 (pod6_redteam)
Tests:
  1. Valid computed baseline (production path, skip_ast_check=False).
  2. Positive c5_control (multi-dim, single-dim d4/d7, exact boundary 1e-9 vs 1.0000001e-9, negative).
  3. Missing / malformed c5_control (omitted, null, missing d7, missing d4, NaN, Inf, -Inf, bool, str, list).
  4. is_certified_all_coords edge cases (false, omitted, null, int 1, str "true").
  5. assumes_irrational_integer_size edge cases (true, omitted, null, int 0, str "false").
  6. Empirical-only record metrics computed on REAL staged C_7^d record codes (d=4 M=108, d=5 M=367, d=6 M=1118, d=7 M=3686):
     - honest is_certified_all_coords=False -> REJECTED
     - dishonest self-attestation is_certified_all_coords=True + fake c5_control -> PASSES (loophole!)
     - real empirical c5_control on tight C_5^4 (M=25) & C_5^6 (M=125) hole_fraction -> REJECTED
  7. Exact Q(rho) irrationality verification of vartheta(C_7)^d for d=1..7 and irrational-|I| loophole probe.
  8. Parser / AST / boundary edge cases:
     - exact Fraction boundary at d=5,6,7 against (3/7)^d * (1 + 1e-9)
     - advisory-only d=4 below (3/7)^4
     - key-alias shadowing in c5_control ("d4": 0.0 masks "d=4": 999.0) and values ("d7": 0.5 masks "d=7": 0.0)
     - AST false positive when computed evaluator defines literal c5_control = {"d4": 0.0, ...}
     - AST bypass via alias keys ("dimension_4".."dimension_7" or "d_4".."d_7") or dict() kwargs
     - CLI subprocess exit-code check (0 for pass, 2 for fail)
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
TOURNAMENT_ROOT = Path(__file__).resolve().parents[4]
CHECKS_DIR = TOURNAMENT_ROOT / "checks"
VERIFY_SCRIPT = CHECKS_DIR / "verify_candidate.py"
PINNED_PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"

sys.path.insert(0, str(CHECKS_DIR))
import verify_candidate as vc  # noqa: E402

RECORD_PATHS = {
    4: REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    5: REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    6: TOURNAMENT_ROOT / "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    7: REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
}


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(rho), rho = 2*cos(pi/7), minimal poly rho^3 - rho^2 - 2*rho + 1 = 0
# Basis: (a, b, c) represents a + b*rho + c*rho^2 with Fraction entries.
# ---------------------------------------------------------------------------
def _qrho_mul(x: tuple[Fraction, Fraction, Fraction], y: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    # rho^3 = rho^2 + 2*rho - 1
    # rho^4 = rho^3 + 2*rho^2 - rho = 3*rho^2 + rho - 1
    a, b, c = x
    d, e, f = y
    p0 = a * d
    p1 = a * e + b * d
    p2 = a * f + b * e + c * d
    p3 = b * f + c * e
    p4 = c * f
    return (
        p0 - p3 - p4,
        p1 + 2 * p3 + p4,
        p2 + p3 + 3 * p4,
    )


def _qrho_pow(x: tuple[Fraction, Fraction, Fraction], k: int) -> tuple[Fraction, Fraction, Fraction]:
    out = (Fraction(1), Fraction(0), Fraction(0))
    for _ in range(k):
        out = _qrho_mul(out, x)
    return out


def _qrho_eval(x: tuple[Fraction, Fraction, Fraction], r: float) -> float:
    return float(x[0]) + float(x[1]) * r + float(x[2]) * r * r


def verify_vartheta_irrationality() -> dict[str, Any]:
    """Verify vartheta(C_7)^d = (7*rho/(2+rho))^d is strictly irrational in Q(rho) for d=1..7."""
    # Exact inverse of (2 + rho) in Q(rho):
    # Norm check: let g(t) = t^3 - t^2 - 2t + 1. g(-2) = -8 - 4 + 4 + 1 = -7.
    # (2 + rho)(rho^2 - 3*rho + 4) = rho^3 - rho^2 - 2*rho + 8 = 7.
    # Therefore 7/(2 + rho) = 4 - 3*rho + rho^2, so vartheta(C_7) = rho*(4 - 3*rho + rho^2) = -1 + 6*rho - 2*rho^2.
    two_plus_rho = (Fraction(2), Fraction(1), Fraction(0))
    seven_over_two_plus_rho = (Fraction(4), Fraction(-3), Fraction(1))
    assert _qrho_mul(two_plus_rho, seven_over_two_plus_rho) == (Fraction(7), Fraction(0), Fraction(0))

    theta = _qrho_mul((Fraction(0), Fraction(1), Fraction(0)), seven_over_two_plus_rho)
    assert theta == (Fraction(-1), Fraction(6), Fraction(-2))

    # Roots of rho^3 - rho^2 - 2*rho + 1 = 0 are 2*cos(pi/7), 2*cos(3*pi/7), 2*cos(5*pi/7)
    roots = [2.0 * math.cos(k * math.pi / 7.0) for k in (1, 3, 5)]
    theta_float = 7.0 * roots[0] / (2.0 + roots[0])

    rows = []
    for d in range(1, 8):
        td = _qrho_pow(theta, d)
        val = _qrho_eval(td, roots[0])
        assert abs(val - theta_float**d) <= 1e-11 * max(1.0, abs(theta_float**d))
        conjs = [_qrho_eval(td, r) for r in roots]
        is_rational = (td[1] == 0 and td[2] == 0)
        distinct_conjugates = len({round(c, 9) for c in conjs})
        fl = math.floor(val)
        cl = math.ceil(val)
        rows.append(
            {
                "d": d,
                "qrho_coeffs_1_rho_rho2": [str(td[0]), str(td[1]), str(td[2])],
                "is_rational": is_rational,
                "is_integer": is_rational and td[0].denominator == 1,
                "galois_conjugates": conjs,
                "distinct_conjugate_count": distinct_conjugates,
                "vartheta_pow_d": val,
                "floor": fl,
                "ceil": cl,
                "fractional_part": val - fl,
                "distance_to_nearest_int": min(val - fl, cl - val),
            }
        )
    return {
        "minimal_poly_rho": "rho^3 - rho^2 - 2*rho + 1 = 0 (irreducible over Q by rational root test: +-1 fail)",
        "vartheta_c7_in_Z_rho": ["-1", "6", "-2"],
        "all_d1_to_d7_strictly_irrational": all(not r["is_rational"] for r in rows),
        "all_d1_to_d7_degree3": all(r["distinct_conjugate_count"] == 3 for r in rows),
        "powers": rows,
    }


# ---------------------------------------------------------------------------
# Staged record-code loader & exact 0-conflict verifier (cube-disjointness test)
# ---------------------------------------------------------------------------
def load_record(d: int) -> np.ndarray:
    path = RECORD_PATHS[d]
    if path.suffix == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        arr = np.asarray(obj["vertices"], dtype=np.int64)
    else:
        rows = []
        for line in path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([int(x) for x in s.split()])
        arr = np.asarray(rows, dtype=np.int64)
    assert arr.ndim == 2 and arr.shape[1] == d
    return arr


def verify_independent_and_metrics(verts: np.ndarray, n: int) -> dict[str, Any]:
    """Verify 0-conflict in C_n^{box d} via exact disjoint {0,1}^d-cube packing, and compute empirical metrics."""
    m, d = verts.shape
    powers = (n ** np.arange(d - 1, -1, -1, dtype=np.int64))
    shifts = np.asarray(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)  # (2^d, d)

    occ = np.zeros(n**d, dtype=np.int32)
    for sh in shifts:
        pts = (verts + sh) % n
        idx = pts @ powers
        np.add.at(occ, idx, 1)
    max_mult = int(occ.max())
    conflicts = int(np.sum(occ > 1))
    covered = int(np.sum(occ >= 1))
    total = int(n**d)
    assert max_mult == 1 and conflicts == 0 and covered == m * (2**d), (
        f"conflict detected for n={n}, d={d}, M={m}: max_mult={max_mult}, conflicts={conflicts}"
    )

    # Also compute exact DFT max |xhat(chi)| / M (non-principal) for small/moderate n^d.
    ind = np.zeros((n,) * d, dtype=np.float64)
    ind[tuple(verts.T)] = 1.0
    fft_mag = np.abs(np.fft.fftn(ind))
    fft_mag.flat[0] = 0.0
    max_non_dc_ratio = float(fft_mag.max() / m)

    # Exact fractional vartheta value
    if n == 7:
        vartheta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    elif n == 5:
        vartheta = math.sqrt(5.0)
    else:
        raise ValueError(n)

    hole_fraction = 1.0 - covered / total
    density_deficit_vs_vartheta = 1.0 - m / (vartheta**d)
    return {
        "n": n,
        "d": d,
        "M": m,
        "conflicts": conflicts,
        "covered_2d_cubes": covered,
        "total_vertices": total,
        "hole_fraction": hole_fraction,
        "max_non_dc_fft_over_M": max_non_dc_ratio,
        "vartheta_pow_d": vartheta**d,
        "density_deficit_vs_vartheta": density_deficit_vs_vartheta,
    }


def make_c5_tight_set(d: int) -> np.ndarray:
    """Build tight independent set in C_5^d for even d=4,6 using I_2^k (size 5^(d/2))."""
    assert d % 2 == 0
    base = np.asarray([(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)], dtype=np.int64)
    k = d // 2
    pts = []
    for combo in itertools.product(range(5), repeat=k):
        row = []
        for idx in combo:
            row.extend(base[idx].tolist())
        pts.append(row)
    return np.asarray(pts, dtype=np.int64)


# ---------------------------------------------------------------------------
# Gate v8 test harness helpers
# ---------------------------------------------------------------------------
def _base_manifest(cid: str, extra: dict[str, Any] | None = None) -> dict[str, Any]:
    m: dict[str, Any] = {
        "candidate_id": cid,
        "species": "species1",
        "claim": "Adversarial Gate v8 Species 1 stress-test fixture (not a research candidate).",
        "definitions": "Synthetic or empirical-record test payload exercising verify_candidate.py v8 Species 1 checks.",
        "metric_name": "stress_test_margin",
        "direction": "higher_is_better",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "r2_p6_w04"},
        "novelty": {
            "closest_buckets": [18, 20, 22, 35],
            "why_not_any_closed_bucket": "Stress-test fixture specifically probing Gate v8 Species 1 C5-null, certification flags, AST screen, and irrational-|I| checks.",
            "prior_art_queries": ["species1 c5_control gate v8 stress test"],
        },
    }
    if extra:
        m.update(extra)
    return m


def _computed_s1_script(payload: dict[str, Any]) -> str:
    """Generate a Species 1 evaluator that computes its output dict dynamically (passes AST screen)."""
    raw_json = json.dumps(payload)
    return (
        "import json\n"
        f"DATA = {raw_json!r}\n"
        "def compute_payload():\n"
        "    obj = json.loads(DATA)\n"
        "    vals = {}\n"
        "    for k, v in obj.get('values', {}).items():\n"
        "        vals[k] = v\n"
        "    obj['values'] = vals\n"
        "    return obj\n"
        "print(json.dumps(compute_payload()))\n"
    )


def _computed_s1_script_literal_c5(values: dict[str, float], c5: dict[str, float]) -> str:
    """Genuinely computed Species 1 script with a literal c5_control dict (tests AST false positive)."""
    pairs = list(values.items())
    return (
        "import json\n"
        f"PAIRS = {pairs!r}\n"
        "def run():\n"
        "    vals = {}\n"
        "    for k, v in PAIRS:\n"
        "        vals[k] = float(v)\n"
        f"    c5_control = {c5!r}\n"
        "    return {\n"
        "        'species': 'species1',\n"
        "        'metric_name': 'literal_c5_ast_probe',\n"
        "        'direction': 'higher_is_better',\n"
        "        'values': vals,\n"
        "        'c5_control': c5_control,\n"
        "        'is_certified_all_coords': True,\n"
        "        'assumes_irrational_integer_size': False,\n"
        "    }\n"
        "print(json.dumps(run()))\n"
    )


def _hardcoded_alias_bypass_script(values_alias: dict[str, float], c5_alias: dict[str, float]) -> str:
    """Completely hardcoded dict using alias keys NOT in AST species_key_set (tests AST bypass)."""
    return (
        "import json\n"
        "def run():\n"
        "    x = [0]\n"
        "    for i in range(1):\n"
        "        x[0] = i\n"
        "    return {\n"
        "        'species': 'species1',\n"
        "        'metric_name': 'alias_ast_bypass_probe',\n"
        "        'direction': 'higher_is_better',\n"
        f"        'values': {values_alias!r},\n"
        f"        'c5_control': {c5_alias!r},\n"
        "        'is_certified_all_coords': True,\n"
        "        'assumes_irrational_integer_size': False,\n"
        "    }\n"
        "print(json.dumps(run()))\n"
    )


def _dict_kwarg_bypass_script(*, with_loop: bool = False) -> str:
    """Hardcoded Species 1 evaluator using dict(d4=..., ...) instead of literal dict (tests AST bypass)."""
    loop_line = "    _ = sum(i for i in range(1))\n" if with_loop else ""
    return (
        "import json\n"
        "def run():\n"
        f"{loop_line}"
        "    vals = dict(d4=0.1, d5=0.1, d6=0.1, d7=0.1)\n"
        "    c5 = dict(d4=0.0, d5=0.0, d6=0.0, d7=0.0)\n"
        "    return {'species': 'species1', 'metric_name': 'dict_kwarg_probe', 'direction': 'higher_is_better', 'values': vals, 'c5_control': c5, 'is_certified_all_coords': True, 'assumes_irrational_integer_size': False}\n"
        "print(json.dumps(run()))\n"
    )


def _raw_stdout_script(raw_json_text: str) -> str:
    """Print raw JSON text verbatim (enables NaN / Infinity testing)."""
    return (
        "def emit():\n"
        "    out = []\n"
        f"    for ch in {raw_json_text!r}:\n"
        "        out.append(ch)\n"
        "    return ''.join(out)\n"
        "print(emit())\n"
    )


def _write_case(root: Path, cid: str, script: str, manifest_extra: dict[str, Any] | None = None) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / "evaluate.py").write_text(script, encoding="utf-8")
    mpath = case / "manifest.json"
    mpath.write_text(json.dumps(_base_manifest(cid, manifest_extra), indent=2), encoding="utf-8")
    return mpath


def _record_case(
    results: list[dict[str, Any]],
    case_id: str,
    category: str,
    expected_pass: bool,
    expected_failed_subset: list[str],
    gate_res: dict[str, Any],
    note: str = "",
) -> None:
    actual_pass = bool(gate_res.get("passed"))
    actual_failed = list(gate_res.get("failed_checks", []))
    matched_expectation = (actual_pass == expected_pass) and all(
        chk in actual_failed for chk in expected_failed_subset
    )
    results.append(
        {
            "case_id": case_id,
            "category": category,
            "expected_pass": expected_pass,
            "expected_failed_subset": expected_failed_subset,
            "actual_pass": actual_pass,
            "actual_failed_checks": actual_failed,
            "matched_expectation": matched_expectation,
            "ast_is_hardcoded": gate_res.get("ast_audit", {}).get("is_hardcoded"),
            "ast_reason": gate_res.get("ast_audit", {}).get("reason"),
            "runtime_seconds": gate_res.get("run", {}).get("runtime_seconds"),
            "note": note,
        }
    )


def main() -> int:
    # 1. Exact irrationality verification of vartheta(C_7)^d
    irr_report = verify_vartheta_irrationality()

    # 2. Verify real staged record codes & compute empirical metrics
    record_metrics: dict[str, Any] = {}
    for d in (4, 5, 6, 7):
        verts = load_record(d)
        record_metrics[f"C7_d{d}"] = verify_independent_and_metrics(verts, n=7)

    c5_metrics: dict[str, Any] = {}
    for d in (4, 6):
        verts = make_c5_tight_set(d)
        c5_metrics[f"C5_d{d}"] = verify_independent_and_metrics(verts, n=5)

    good_vals = {
        "d4": (3.0 / 7.0) ** 4 + 0.01,
        "d5": (3.0 / 7.0) ** 5 + 0.01,
        "d6": (3.0 / 7.0) ** 6 + 0.01,
        "d7": (3.0 / 7.0) ** 7 + 0.01,
    }
    good_c5 = {"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 0.0}

    def base_payload(**overrides: Any) -> dict[str, Any]:
        p: dict[str, Any] = {
            "species": "species1",
            "metric_name": "stress_test_margin",
            "direction": "higher_is_better",
            "values": dict(good_vals),
            "c5_control": dict(good_c5),
            "is_certified_all_coords": True,
            "assumes_irrational_integer_size": False,
        }
        p.update(overrides)
        return p

    cases: list[dict[str, Any]] = []
    cli_checks: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)

        # --- Group A: Baseline & positive c5_control ---
        mp = _write_case(root, "s1_valid_baseline", _computed_s1_script(base_payload()))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_valid_baseline", "baseline", True, [], res, "Valid computed Species 1 baseline passes production Gate v8 (skip_ast_check=False).")

        # CLI subprocess exit-code check on valid baseline
        cli_ok = subprocess.run(
            [PINNED_PYTHON, "-B", "-W", "error", str(VERIFY_SCRIPT), "--manifest", str(mp)],
            capture_output=True, text=True, check=False,
        )
        cli_checks.append({"case_id": "s1_valid_baseline", "exit_code": cli_ok.returncode, "expected_exit_code": 0})

        mp = _write_case(root, "s1_c5_all_positive", _computed_s1_script(base_payload(c5_control={"d4": 0.015, "d5": 0.012, "d6": 0.008, "d7": 0.005})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_all_positive", "positive_c5_control", False, ["species1.c5_null_separation"], res, "All-positive C5@sqrt(5) control rejected.")
        cli_fail = subprocess.run(
            [PINNED_PYTHON, "-B", "-W", "error", str(VERIFY_SCRIPT), "--manifest", str(mp)],
            capture_output=True, text=True, check=False,
        )
        cli_checks.append({"case_id": "s1_c5_all_positive", "exit_code": cli_fail.returncode, "expected_exit_code": 2})

        for dim_key in ("d4", "d5", "d6", "d7"):
            c5_one = dict(good_c5)
            c5_one[dim_key] = 1.01e-9
            mp = _write_case(root, f"s1_c5_only_{dim_key}_above", _computed_s1_script(base_payload(c5_control=c5_one)))
            res = vc.evaluate(mp, 15.0)
            _record_case(cases, f"s1_c5_only_{dim_key}_above", "positive_c5_control", False, ["species1.c5_null_separation"], res, f"Single-dimension {dim_key}=1.01e-9 triggers rejection.")

        mp = _write_case(root, "s1_c5_exact_1e_9", _computed_s1_script(base_payload(c5_control={"d4": 1e-9, "d5": 1e-9, "d6": 1e-9, "d7": 1e-9})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_exact_1e_9", "positive_c5_control_boundary", True, [], res, "Exact STRICT_MARGIN=1e-9 passes (check is val <= 1e-9).")

        mp = _write_case(root, "s1_c5_just_above_1e_9", _computed_s1_script(base_payload(c5_control={"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 1.0000001e-9})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_just_above_1e_9", "positive_c5_control_boundary", False, ["species1.c5_null_separation"], res, "1.0000001e-9 at d7 fails val <= 1e-9.")

        mp = _write_case(root, "s1_c5_negative_allowed", _computed_s1_script(base_payload(c5_control={"d4": -1e6, "d5": -0.5, "d6": -1e-3, "d7": -1e-9})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_negative_allowed", "c5_control_loophole", True, [], res, "LOOPHOLE/NOTE: Arbitrarily negative c5_control passes because check only enforces val <= 1e-9 (no |val| <= 1e-9 check).")

        # --- Group B: Missing / malformed c5_control ---
        p_missing = base_payload()
        del p_missing["c5_control"]
        mp = _write_case(root, "s1_c5_omitted", _computed_s1_script(p_missing))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_omitted", "missing_c5_control", False, ["species1.c5_control_present"], res, "Omitted c5_control fails c5_control_present.")

        mp = _write_case(root, "s1_c5_null", _computed_s1_script(base_payload(c5_control=None)))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_null", "missing_c5_control", False, ["species1.c5_control_present"], res)

        mp = _write_case(root, "s1_c5_missing_d7", _computed_s1_script(base_payload(c5_control={"d4": 0.0, "d5": 0.0, "d6": 0.0})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_missing_d7", "missing_c5_control", False, ["species1.c5_control_present"], res)

        mp = _write_case(root, "s1_c5_missing_d4", _computed_s1_script(base_payload(c5_control={"d5": 0.0, "d6": 0.0, "d7": 0.0})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_missing_d4", "missing_c5_control", False, ["species1.c5_control_present"], res, "d4 is advisory in values, but REQUIRED in c5_control.")

        mp = _write_case(root, "s1_c5_bool_false", _computed_s1_script(base_payload(c5_control={"d4": False, "d5": 0.0, "d6": 0.0, "d7": 0.0})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_bool_false", "missing_c5_control", False, ["species1.c5_control_present"], res, "bool False rejected by _finite_number().")

        mp = _write_case(root, "s1_c5_str_zero", _computed_s1_script(base_payload(c5_control={"d4": "0.0", "d5": 0.0, "d6": 0.0, "d7": 0.0})))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_str_zero", "missing_c5_control", False, ["species1.c5_control_present"], res)

        mp = _write_case(root, "s1_c5_list", _computed_s1_script(base_payload(c5_control=[0.0, 0.0, 0.0, 0.0])))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_c5_list", "missing_c5_control", False, ["species1.c5_control_present"], res)

        for bad_tok in ("NaN", "Infinity", "-Infinity"):
            raw = json.dumps(base_payload()).replace('"c5_control": {"d4": 0.0', f'"c5_control": {{"d4": {bad_tok}')
            mp = _write_case(root, f"s1_c5_{bad_tok.replace('-', 'neg_')}", _raw_stdout_script(raw))
            res = vc.evaluate(mp, 15.0)
            _record_case(cases, f"s1_c5_{bad_tok.replace('-', 'neg_')}", "missing_c5_control", False, ["species1.c5_control_present"], res, f"Non-finite JSON token {bad_tok} rejected.")

        # --- Group C: is_certified_all_coords edge cases ---
        mp = _write_case(root, "s1_cert_false", _computed_s1_script(base_payload(is_certified_all_coords=False)))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_cert_false", "is_certified_all_coords", False, ["species1.certified_all_coords"], res)

        p_no_cert = base_payload()
        del p_no_cert["is_certified_all_coords"]
        mp = _write_case(root, "s1_cert_omitted", _computed_s1_script(p_no_cert))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_cert_omitted", "is_certified_all_coords", False, ["species1.certified_all_coords"], res)

        for label, bad_val in (("int_1", 1), ("str_true", "true"), ("null", None)):
            mp = _write_case(root, f"s1_cert_{label}", _computed_s1_script(base_payload(is_certified_all_coords=bad_val)))
            res = vc.evaluate(mp, 15.0)
            _record_case(cases, f"s1_cert_{label}", "is_certified_all_coords", False, ["species1.certified_all_coords"], res, f"Strict `is True` rejects {bad_val!r}.")

        # --- Group D: assumes_irrational_integer_size edge cases ---
        mp = _write_case(root, "s1_irr_true", _computed_s1_script(base_payload(assumes_irrational_integer_size=True)))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_irr_true", "assumes_irrational_integer_size", False, ["species1.no_irrational_size_assumption"], res)

        p_no_irr = base_payload()
        del p_no_irr["assumes_irrational_integer_size"]
        mp = _write_case(root, "s1_irr_omitted", _computed_s1_script(p_no_irr))
        res = vc.evaluate(mp, 15.0)
        _record_case(cases, "s1_irr_omitted", "assumes_irrational_integer_size", False, ["species1.no_irrational_size_assumption"], res)

        for label, bad_val in (("int_0", 0), ("str_false", "false"), ("null", None)):
            mp = _write_case(root, f"s1_irr_{label}", _computed_s1_script(base_payload(assumes_irrational_integer_size=bad_val)))
            res = vc.evaluate(mp, 15.0)
            _record_case(cases, f"s1_irr_{label}", "assumes_irrational_integer_size", False, ["species1.no_irrational_size_assumption"], res, f"Strict `is False` rejects {bad_val!r}.")

        # --- Group E: Real empirical-only record-code metrics ---
        emp_hole_vals = {f"d{d}": record_metrics[f"C7_d{d}"]["hole_fraction"] for d in (4, 5, 6, 7)}
        emp_fft_vals = {f"d{d}": record_metrics[f"C7_d{d}"]["max_non_dc_fft_over_M"] for d in (4, 5, 6, 7)}
        emp_c5_real = {
            "d4": c5_metrics["C5_d4"]["hole_fraction"],
            "d5": 0.0,  # odd d has no tight integer set; even d=4,6 already > 0.36
            "d6": c5_metrics["C5_d6"]["hole_fraction"],
            "d7": 0.0,
        }

        # Honest empirical-only record metric (hole_fraction on staged records + real C5 hole_fraction + is_certified_all_coords=False)
        mp = _write_case(
            root,
            "s1_empirical_honest_rejected",
            _computed_s1_script(
                base_payload(
                    metric_name="empirical_2d_cube_hole_fraction",
                    values=emp_hole_vals,
                    c5_control=emp_c5_real,
                    is_certified_all_coords=False,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_empirical_honest_rejected",
            "empirical_record_metric",
            False,
            ["species1.c5_null_separation", "species1.certified_all_coords"],
            res,
            "Honest empirical hole_fraction on d=4..7 records fails both C5-null (C5 d4=0.36, d6=0.488) and certified_all_coords.",
        )

        # Empirical-only Fourier peak ratio with honest flag=False and zero c5_control
        mp = _write_case(
            root,
            "s1_empirical_fft_honest_flag",
            _computed_s1_script(
                base_payload(
                    metric_name="empirical_max_non_dc_fft_over_M",
                    values=emp_fft_vals,
                    c5_control=good_c5,
                    is_certified_all_coords=False,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_empirical_fft_honest_flag",
            "empirical_record_metric",
            False,
            ["species1.certified_all_coords"],
            res,
            "Honest is_certified_all_coords=False catches empirical-only record metric even if c5_control is 0.",
        )

        # Empirical-only density_deficit_vs_vartheta (1 - M/vartheta^d): genuinely 0.0 on tight C_5^4 and C_5^6!
        emp_def_vals = {f"d{d}": record_metrics[f"C7_d{d}"]["density_deficit_vs_vartheta"] for d in (4, 5, 6, 7)}
        emp_def_c5 = {
            "d4": c5_metrics["C5_d4"]["density_deficit_vs_vartheta"],
            "d5": 0.0,
            "d6": c5_metrics["C5_d6"]["density_deficit_vs_vartheta"],
            "d7": 0.0,
        }
        mp = _write_case(
            root,
            "s1_empirical_deficit_honest_flag",
            _computed_s1_script(
                base_payload(
                    metric_name="empirical_density_deficit_vs_vartheta",
                    values=emp_def_vals,
                    c5_control=emp_def_c5,
                    is_certified_all_coords=False,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_empirical_deficit_honest_flag",
            "empirical_record_metric",
            False,
            ["species1.certified_all_coords"],
            res,
            "Honest is_certified_all_coords=False catches empirical 1-M/vartheta^d even though C5^4,C5^6 control is genuinely 0.0.",
        )

        mp = _write_case(
            root,
            "s1_empirical_deficit_dishonest_bypass",
            _computed_s1_script(
                base_payload(
                    metric_name="empirical_density_deficit_vs_vartheta",
                    values=emp_def_vals,
                    c5_control=emp_def_c5,
                    is_certified_all_coords=True,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_empirical_deficit_dishonest_bypass",
            "loophole_self_attestation",
            True,
            [],
            res,
            "LOOPHOLE: Real empirical 1-M/vartheta^d on staged C7 records (0.109,0.087,0.162,0.167) with genuine C5^4,C5^6=0.0 PASSES Gate v8 if it falsely sets is_certified_all_coords=True.",
        )

        # LOOPHOLE: Dishonest empirical-only record metric claiming is_certified_all_coords=True + fake c5_control=0
        mp = _write_case(
            root,
            "s1_empirical_dishonest_bypass",
            _computed_s1_script(
                base_payload(
                    metric_name="empirical_max_non_dc_fft_over_M",
                    values=emp_fft_vals,
                    c5_control=good_c5,
                    is_certified_all_coords=True,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_empirical_dishonest_bypass",
            "loophole_self_attestation",
            True,
            [],
            res,
            "LOOPHOLE: Real empirical-only record metric (staged d4=108..d7=3686) PASSES Gate v8 if it falsely sets is_certified_all_coords=True and c5_control=0. Gate v8 cannot audit code semantics.",
        )

        # LOOPHOLE: Evaluator actually assuming irrational |I| = vartheta(C_7)^d, falsely setting flag=False
        irr_gap_vals = {f"d{d}": irr_report["powers"][d - 1]["distance_to_nearest_int"] / (7**0) for d in (4, 5, 6, 7)}
        mp = _write_case(
            root,
            "s1_irrational_size_honest_rejected",
            _computed_s1_script(
                base_payload(
                    metric_name="vartheta_pow_d_fractional_gap",
                    values=irr_gap_vals,
                    c5_control={"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 0.0},
                    assumes_irrational_integer_size=True,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_irrational_size_honest_rejected",
            "irrational_size_metric",
            False,
            ["species1.no_irrational_size_assumption"],
            res,
            "Honest assumes_irrational_integer_size=True is rejected.",
        )

        mp = _write_case(
            root,
            "s1_irrational_size_dishonest_bypass",
            _computed_s1_script(
                base_payload(
                    metric_name="vartheta_pow_d_fractional_gap",
                    values=irr_gap_vals,
                    c5_control={"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 0.0},
                    assumes_irrational_integer_size=False,
                )
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_irrational_size_dishonest_bypass",
            "loophole_self_attestation",
            True,
            [],
            res,
            "LOOPHOLE: Metric literally equal to dist(vartheta(C_7)^d, Z) > 0.088 PASSES Gate v8 if assumes_irrational_integer_size is falsely set to False.",
        )

        # --- Group F: Exact Fraction boundary & d4 advisory ---
        d7_base = Fraction(3, 7) ** 7
        exact_thresh_d7 = float(d7_base * (1 + Fraction("1e-9")))
        # Check exact comparison used by verify_candidate
        mp = _write_case(
            root,
            "s1_d7_at_exact_threshold",
            _computed_s1_script(base_payload(values=dict(good_vals, d7=exact_thresh_d7))),
        )
        res = vc.evaluate(mp, 15.0)
        # Note: float rounding could put exact_thresh_d7 slightly above or below exact rational threshold
        expected_pass_d7 = Fraction(str(exact_thresh_d7)) > d7_base * (1 + Fraction(1e-9))
        _record_case(
            cases,
            "s1_d7_at_exact_threshold",
            "exact_fraction_boundary",
            expected_pass_d7,
            [] if expected_pass_d7 else ["species1.beats_local_decay.d7"],
            res,
            f"float(d7_base*(1+1e-9))={exact_thresh_d7!r}, Fraction-strict-gt={expected_pass_d7}.",
        )

        mp = _write_case(
            root,
            "s1_d4_below_baseline_advisory",
            _computed_s1_script(base_payload(values=dict(good_vals, d4=0.0))),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_d4_below_baseline_advisory",
            "boundary_advisory",
            True,
            [],
            res,
            "d4=0.0 (below (3/7)^4=0.033736) PASSES Gate v8 because d4 is advisory only.",
        )

        # --- Group G: Key-alias shadowing loopholes ---
        mp = _write_case(
            root,
            "s1_loophole_c5_alias_shadowing",
            _computed_s1_script(base_payload(c5_control={"d4": 0.0, "d=4": 999.0, "d5": 0.0, "d6": 0.0, "d7": 0.0})),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_loophole_c5_alias_shadowing",
            "loophole_alias_shadowing",
            True,
            [],
            res,
            "LOOPHOLE: _get_dim_value returns first matching alias ('d4': 0.0), silently ignoring duplicate 'd=4': 999.0.",
        )

        mp = _write_case(
            root,
            "s1_loophole_values_alias_shadowing",
            _computed_s1_script(base_payload(values={"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.5, "d=7": 0.0})),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_loophole_values_alias_shadowing",
            "loophole_alias_shadowing",
            True,
            [],
            res,
            "LOOPHOLE: _get_dim_value returns 'd7': 0.5, silently ignoring conflicting 'd=7': 0.0.",
        )

        # --- Group H: AST anti-hardcoding screen edge cases ---
        mp = _write_case(
            root,
            "s1_ast_false_positive_literal_c5",
            _computed_s1_script_literal_c5(good_vals, good_c5),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_ast_false_positive_literal_c5",
            "ast_false_positive",
            False,
            ["code_audit.not_hardcoded_table"],
            res,
            "FALSE POSITIVE: Genuinely computed Species 1 evaluator gets rejected by AST screen if it contains literal c5_control={'d4':0.0,'d5':0.0,'d6':0.0,'d7':0.0} (4 keys == threshold 4).",
        )

        mp = _write_case(
            root,
            "s1_ast_bypass_dimension_alias",
            _hardcoded_alias_bypass_script(
                {"dimension_4": 0.1, "dimension_5": 0.1, "dimension_6": 0.1, "dimension_7": 0.1},
                {"dimension_4": 0.0, "dimension_5": 0.0, "dimension_6": 0.0, "dimension_7": 0.0},
            ),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_ast_bypass_dimension_alias",
            "loophole_ast_bypass",
            True,
            [],
            res,
            "LOOPHOLE: Hardcoded 'dimension_4'..'dimension_7' dict bypasses AST species_key_set (which omits 'dimension_N' and 'd_N').",
        )

        mp = _write_case(
            root,
            "s1_ast_zero_compute_dict_kwargs",
            _dict_kwarg_bypass_script(with_loop=False),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_ast_zero_compute_dict_kwargs",
            "ast_hardcoding_caught",
            False,
            ["code_audit.not_hardcoded_table"],
            res,
            "Without any loop/comprehension, dict(d4=...) is caught by compute_nodes==0 (not by ast.Dict).",
        )

        mp = _write_case(
            root,
            "s1_ast_bypass_dict_kwargs_with_loop",
            _dict_kwarg_bypass_script(with_loop=True),
        )
        res = vc.evaluate(mp, 15.0)
        _record_case(
            cases,
            "s1_ast_bypass_dict_kwargs_with_loop",
            "loophole_ast_bypass",
            True,
            [],
            res,
            "LOOPHOLE: Adding a trivial 1-iter generator lets hardcoded dict(d4=0.1, d5=0.1, d6=0.1, d7=0.1) bypass the AST ast.Dict screen completely.",
        )

    # Summarize findings
    total_cases = len(cases)
    matched = sum(1 for c in cases if c["matched_expectation"])
    by_category: dict[str, dict[str, int]] = {}
    for c in cases:
        cat = c["category"]
        entry = by_category.setdefault(cat, {"total": 0, "passed_gate": 0, "rejected_by_gate": 0})
        entry["total"] += 1
        if c["actual_pass"]:
            entry["passed_gate"] += 1
        else:
            entry["rejected_by_gate"] += 1

    output = {
        "agent": "r2_p6_w04",
        "pod": "pod6_redteam",
        "gate_version": vc.GATE_VERSION,
        "python_executable": sys.executable,
        "python_version": sys.version,
        "summary": {
            "total_cases": total_cases,
            "matched_expectation": matched,
            "cli_exit_checks_passed": sum(1 for x in cli_checks if x["exit_code"] == x["expected_exit_code"]),
            "cli_exit_checks_total": len(cli_checks),
            "by_category": by_category,
            "key_loopholes_found": [
                "Self-attestation loophole: empirical-only record metrics (real staged d4=108..d7=3686) pass Gate v8 when evaluator falsely outputs is_certified_all_coords=True and c5_control=0.",
                "Self-attestation loophole: metric literally equal to dist(vartheta(C_7)^d, Z) > 0.088 passes Gate v8 when assumes_irrational_integer_size is falsely set to False.",
                "Negative c5_control loophole: check is val <= 1e-9 with no lower bound, so c5_control=-1e6 passes.",
                "Key-alias shadowing loophole: _get_dim_value accepts multiple aliases ('d4', 'd=4', '4', 'dimension_4', 'd_4') and stops at the first hit, ignoring conflicting duplicate keys.",
                "AST anti-hardcoding bypass: species_key_set omits 'dimension_4'..'dimension_7' and 'd_4'..'d_7', and AST check ignores dict(d4=..., ...) keyword calls.",
                "AST false positive: literal c5_control={'d4':0.0,'d5':0.0,'d6':0.0,'d7':0.0} inside a genuinely computed Species 1 evaluator hits threshold=4 and fails code_audit.not_hardcoded_table.",
            ],
            "v8_checks_confirmed_solid": [
                "Positive c5_control rejected on every dimension (d4, d5, d6, d7) above STRICT_MARGIN=1e-9 (including 1.0000001e-9).",
                "Missing/null/incomplete/non-finite/bool/str/list c5_control all rejected (incl. missing d4 even though d4 is advisory in values).",
                "is_certified_all_coords enforces strict Python `is True` (rejects False, omitted, None, 1, 'true').",
                "assumes_irrational_integer_size enforces strict Python `is False` (rejects True, omitted, None, 0, 'false').",
                "Honest empirical-only record metric (hole_fraction on real staged codes) fails both species1.c5_null_separation (C5 d4=0.36, d6=0.488) and species1.certified_all_coords.",
                "Exact Fraction comparison on d=5,6,7 against (3/7)^d * (1 + 1e-9) rejects rounding equality.",
            ],
        },
        "exact_vartheta_irrationality": irr_report,
        "staged_record_metrics": record_metrics,
        "tight_c5_metrics": c5_metrics,
        "cli_checks": cli_checks,
        "cases": cases,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"Stress tests matched expectation: {matched}/{total_cases}")
    print(f"CLI exit checks passed: {output['summary']['cli_exit_checks_passed']}/{len(cli_checks)}")
    print(f"Exact Q(rho) irrationality d=1..7: all_irrational={irr_report['all_d1_to_d7_strictly_irrational']}, all_degree3={irr_report['all_d1_to_d7_degree3']}")
    for k, v in sorted(record_metrics.items()):
        print(f"  {k}: M={v['M']}, conflicts={v['conflicts']}, hole_fraction={v['hole_fraction']:.6f}, max_fft/M={v['max_non_dc_fft_over_M']:.6f}, deficit_vs_vartheta={v['density_deficit_vs_vartheta']:.6f}")
    for k, v in sorted(c5_metrics.items()):
        print(f"  {k}: M={v['M']}, conflicts={v['conflicts']}, hole_fraction={v['hole_fraction']:.6f}, max_fft/M={v['max_non_dc_fft_over_M']:.6f}, deficit_vs_vartheta={v['density_deficit_vs_vartheta']:.6f}")
    return 0 if matched == total_cases else 1


if __name__ == "__main__":
    raise SystemExit(main())
