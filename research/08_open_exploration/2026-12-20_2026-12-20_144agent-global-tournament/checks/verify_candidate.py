#!/usr/bin/env python3
"""60-second executable gate for the 144-agent Theta(C7) tournament.

This script runs a candidate evaluator, checks the formal Species 1 or Species 2
gate inequalities, and writes a machine-readable result. Passing this gate means
"eligible for adversarial verification"; it is not a proof of the candidate.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

GATE_VERSION = "2026-12-20-v7"
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_P3 = 2.0
ALPHA_C4 = 2.0
ALPHA_P6 = 3.0
ALPHA_C9 = 4.0
ALPHA_PET = 4.0
# A strict inequality must clear floating-point representation error. A rounded
# value equal to vartheta to machine precision is not a separation.
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)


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


def _run_evaluator(script: Path, timeout: float) -> tuple[dict | None, dict]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    started = time.monotonic()
    try:
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(script)],
            cwd=str(script.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        elapsed = time.monotonic() - started
        meta = {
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
        _check(checks, "metadata.novelty", False, novelty, "object with Buckets 1-28 attestation")
        return
    closest = novelty.get("closest_buckets")
    closest_ok = (
        isinstance(closest, list)
        and len(closest) > 0
        and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in closest)
    )
    _check(
        checks,
        "metadata.closest_buckets",
        closest_ok,
        closest,
        "non-empty list of Bucket IDs in 1..28",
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
        "all required species2 graph keys present",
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
        "gate0.known_lower_bound.C5_sq",
        v["C5_sq"] >= ALPHA_C5_SQ - LOWER_BOUND_EPS,
        v["C5_sq"],
        f">= alpha(C5^2) = {ALPHA_C5_SQ:g}",
    )
    _check(
        checks,
        "gate0.known_lower_bound.C7",
        v["C7"] >= THETA_LOWER_LEAN - LOWER_BOUND_EPS,
        v["C7"],
        f">= certified Theta(C7) lower = {THETA_LOWER_LEAN:.16f}",
    )
    _check(
        checks,
        "gate0.known_lower_bound.C7_sq",
        v["C7_sq"] >= ALPHA_C7_SQ - LOWER_BOUND_EPS,
        v["C7_sq"],
        f">= alpha(C7^2) = {ALPHA_C7_SQ:g}",
    )
    _check(
        checks,
        "gate0.known_lower_bound.C7_x_Cbar7",
        v["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - LOWER_BOUND_EPS,
        v["C7_x_Cbar7"],
        f">= alpha(C7 x Cbar7) lower = {ALPHA_C7_X_CBAR7:g}",
    )
    for key, alpha_lb in (
        ("P3", ALPHA_P3),
        ("C4", ALPHA_C4),
        ("P6", ALPHA_P6),
        ("C9", ALPHA_C9),
        ("Pet", ALPHA_PET),
    ):
        _check(
            checks,
            f"gate0.known_lower_bound.{key}",
            v[key] >= alpha_lb - LOWER_BOUND_EPS,
            v[key],
            f">= alpha({key}) = {alpha_lb:g}",
        )
    _check(
        checks,
        "gate0.monotonicity.Cbar7_le_C5",
        v["Cbar7"] <= v["C5"] + 1e-12,
        {"Cbar7": v["Cbar7"], "C5": v["C5"]},
        "Cbar7 <= C5 for a co-homomorphism-monotone spectral point",
    )
    _check(
        checks,
        "gate0.monotonicity.C5_le_C7",
        v["C5"] <= v["C7"] + 1e-12,
        {"C5": v["C5"], "C7": v["C7"]},
        "C5 <= C7 for a co-homomorphism-monotone spectral point",
    )
    for lower_key, upper_key in (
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
    prod = v["C7"] * v["Cbar7"]
    _check(
        checks,
        "complement_duality.C7_Cbar7",
        prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod},
        ">= 7",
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


def evaluate(manifest_path: Path, timeout: float) -> dict:
    result: dict = {
        "gate_version": GATE_VERSION,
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
        return subprocess.run([sys.executable, "-B", "-W", "error", str(test_script)], check=False).returncode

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
