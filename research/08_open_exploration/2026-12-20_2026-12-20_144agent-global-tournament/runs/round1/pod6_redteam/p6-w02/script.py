#!/usr/bin/env python3
"""Independent Species-1 gate checker + black-box differential boundary tests (p6-w02).

This script intentionally does NOT import checks/verify_candidate.py or any
candidate evaluator.  It implements the Species-1 gate from COMMON_BRIEF.md A.2
with exact-rational threshold comparisons, then runs the shared verifier as a
black-box subprocess on each synthetic candidate directory and reports every
pass/fail disagreement and every boundary/robustness observation.

Run from the repository root:
    python3 -B -W error <this-dir>/script.py
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

AGENT = "p6-w02"
DIMS = (4, 5, 6, 7)
BEAT_DIMS = (5, 6, 7)
SPECIES1_ALIASES = frozenset(
    {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}
)
SPECIES2_ALIASES = frozenset(
    {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}
)
ALIASES = {
    d: (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}") for d in DIMS
}
DIRECTION_CANONICAL = "higher_is_better"


# ---------------------------------------------------------------------------
# Independent checker implementation (from the A.2 specification)
# ---------------------------------------------------------------------------
def normalise_species(raw: object) -> str | None:
    """Strict species-name normalisation: the JSON value must itself be a string."""
    if not isinstance(raw, str):
        return None
    text = raw.strip().lower().replace("-", "_").replace(" ", "_")
    if text in SPECIES1_ALIASES:
        return "species1"
    if text in SPECIES2_ALIASES:
        return "species2"
    return None


def is_finite_number(x: object) -> bool:
    """Finite real number: bool excluded; Python ints are exact and always finite."""
    if isinstance(x, bool):
        return False
    if isinstance(x, int):
        return True
    if isinstance(x, float):
        return math.isfinite(x)
    return False


def exact_value(x: int | float) -> Fraction:
    """Exact rational value of the number carried by the JSON token."""
    if isinstance(x, int):
        return Fraction(x)
    return Fraction.from_float(x)


def threshold_exact(d: int) -> Fraction:
    return Fraction(3, 7) ** d


def run_candidate(manifest_path: Path, timeout: float) -> tuple[dict | None, dict]:
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return None, {"error": f"manifest parse failed: {type(exc).__name__}: {exc}"}
    if not isinstance(manifest, dict):
        return None, {"error": "manifest is not a JSON object"}
    script_raw = manifest.get("script")
    if not isinstance(script_raw, str) or not script_raw.strip():
        return None, {"error": "manifest.script missing or non-string"}
    script = (manifest_path.parent / script_raw).resolve()
    if not script.is_file():
        return None, {"error": f"evaluator not found: {script}"}
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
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
    except subprocess.TimeoutExpired:
        return None, {"error": "evaluator timeout"}
    meta: dict = {"exit_code": proc.returncode}
    if proc.returncode != 0:
        meta["stderr_tail"] = proc.stderr[-300:]
        return None, meta
    try:
        out = json.loads(proc.stdout)
    except Exception as exc:  # noqa: BLE001
        meta["json_error"] = str(exc)
        return None, meta
    if not isinstance(out, dict):
        meta["json_error"] = "top-level output is not an object"
        return None, meta
    return out, meta


def independent_species1_gate(manifest_path: Path, timeout: float = 60.0) -> dict:
    """Independent Species-1 gate check of one candidate directory."""
    checks: list[dict] = []

    def add(cid: str, passed: bool, observed: object, required: str) -> None:
        checks.append(
            {
                "id": cid,
                "passed": bool(passed),
                "observed": observed,
                "required": required,
            }
        )

    def finish(extra: dict | None = None) -> dict:
        result = {
            "passed": all(c["passed"] for c in checks),
            "checks": checks,
            "failed_checks": [c["id"] for c in checks if not c["passed"]],
        }
        if extra:
            result.update(extra)
        return result

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        add("manifest.json", False, f"{type(exc).__name__}: {exc}", "parseable JSON object")
        return finish()
    if not isinstance(manifest, dict):
        add("manifest.json", False, "not an object", "JSON object")
        return finish()

    manifest_species = normalise_species(manifest.get("species"))
    add(
        "manifest.species",
        manifest_species == "species1",
        manifest.get("species"),
        "species1 (string species name)",
    )

    out, meta = run_candidate(manifest_path, timeout)
    if out is None:
        add("runtime.evaluator", False, meta, "exit 0 with one JSON object on stdout")
        return finish({"run": meta})
    add("runtime.evaluator", True, {"exit_code": meta.get("exit_code", 0)}, "exit 0 with one JSON object on stdout")

    output_species = normalise_species(out.get("species"))
    add(
        "output.species",
        output_species == "species1",
        out.get("species"),
        "species1 (string species name)",
    )

    if "candidate_id" in out:
        candidate_ok = out["candidate_id"] == manifest.get("candidate_id")
        candidate_observed = out["candidate_id"]
    else:
        candidate_ok = True
        candidate_observed = "<absent>"
    add(
        "output.candidate_id",
        candidate_ok,
        candidate_observed,
        "absent or equal to manifest.candidate_id",
    )

    missing = object()
    metric = out.get("metric_name", missing)
    add(
        "output.metric_name",
        isinstance(metric, str) and len(metric.strip()) >= 5,
        "<absent>" if metric is missing else (metric if isinstance(metric, str) else type(metric).__name__),
        "evaluator output metric_name string with len(strip) >= 5",
    )

    raw_direction = out.get("direction", missing)
    direction_norm = raw_direction.strip().lower() if isinstance(raw_direction, str) else None
    add(
        "output.direction",
        direction_norm == DIRECTION_CANONICAL,
        "<absent>" if raw_direction is missing else raw_direction,
        "higher_is_better",
    )

    if "values" not in out:
        add("output.values", False, "<absent>", "object containing d=4,5,6,7 margins")
        return finish({"run": meta})
    values = out["values"]
    if not isinstance(values, dict):
        add("output.values", False, type(values).__name__, "object containing d=4,5,6,7 margins")
        return finish({"run": meta})
    add("output.values", True, "object", "object containing d=4,5,6,7 margins")

    got: dict[int, object] = {}
    resolved_alias: dict[int, str | None] = {}
    for d in DIMS:
        value = None
        found = None
        for alias in ALIASES[d]:
            if alias in values:
                found = alias
                value = values[alias]
                break
        got[d] = value
        resolved_alias[d] = found
    finite = {d: is_finite_number(got[d]) for d in DIMS}
    add(
        "output.values_finite_d4_d5_d6_d7",
        all(finite.values()),
        {f"d{d}": {"alias": resolved_alias[d], "finite": finite[d]} for d in DIMS},
        "finite numbers at d=4,5,6,7",
    )
    if not all(finite.values()):
        return finish(
            {
                "run": meta,
                "resolved_aliases": {str(d): resolved_alias[d] for d in DIMS},
            }
        )

    for d in BEAT_DIMS:
        value = got[d]
        passed = exact_value(value) > threshold_exact(d)  # type: ignore[arg-type]
        add(
            f"species1.beats_local_decay.d{d}",
            passed,
            {"value": str(value), "strictly_above_exact_(3/7)^d": passed},
            f"strictly > (3/7)^{d} in exact arithmetic",
        )

    d4_advisory = exact_value(got[4]) <= threshold_exact(4)  # type: ignore[arg-type]
    return finish(
        {
            "run": meta,
            "resolved_aliases": {str(d): resolved_alias[d] for d in DIMS},
            "d4_advisory": {
                "at_or_below_exact_local_decay": d4_advisory,
                "advisory_only": True,
            },
        }
    )


# ---------------------------------------------------------------------------
# Shared verifier black-box invocation
# ---------------------------------------------------------------------------
def run_shared(verifier: Path, manifest_path: Path, timeout: float = 60.0) -> dict:
    gate_path = manifest_path.parent / "gate_result.json"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(verifier),
                "--manifest",
                str(manifest_path),
                "--json-out",
                str(gate_path),
            ],
            cwd=str(manifest_path.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout + 15.0,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return {
            "exit_code": None,
            "passed": False,
            "failed_checks": [],
            "error": "shared verifier subprocess timeout",
            "advisory_ids": [],
            "gate_version": None,
            "stderr_tail": "",
        }

    data = None
    parse_error = None
    if gate_path.is_file():
        try:
            data = json.loads(gate_path.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            parse_error = f"gate_result.json parse failed: {type(exc).__name__}: {exc}"
    if data is None:
        try:
            data = json.loads(proc.stdout)
        except Exception as exc:  # noqa: BLE001
            parse_error = parse_error or f"stdout parse failed: {type(exc).__name__}: {exc}"
    if not isinstance(data, dict):
        return {
            "exit_code": proc.returncode,
            "passed": False,
            "failed_checks": [],
            "error": parse_error or "shared verifier produced no JSON object",
            "advisory_ids": [],
            "gate_version": None,
            "stderr_tail": proc.stderr[-300:],
        }
    checks = data.get("checks", [])
    advisory_ids = [
        c.get("id")
        for c in checks
        if isinstance(c, dict) and str(c.get("id", "")).startswith("advisory.")
    ]
    return {
        "exit_code": proc.returncode,
        "passed": bool(data.get("passed", False)),
        "failed_checks": list(data.get("failed_checks", [])),
        "error": data.get("error"),
        "advisory_ids": advisory_ids,
        "gate_version": data.get("gate_version"),
        "stderr_tail": proc.stderr[-300:] if proc.stderr else "",
    }


# ---------------------------------------------------------------------------
# Synthetic candidate fixtures and test matrix
# ---------------------------------------------------------------------------
def base_manifest(cid: str) -> dict:
    return {
        "candidate_id": cid,
        "species": "species1",
        "claim": "Synthetic Species-1 gate differential-test claim; this is not a mathematical result.",
        "definitions": "Synthetic numerical margins used only to exercise the Species-1 gate; no research claim is made.",
        "metric_name": "manifest_synthetic_margin",
        "direction": "higher_is_better",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": AGENT},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic gate test object; this sentence exists only to satisfy metadata validation in the shared verifier.",
            "prior_art_queries": ["synthetic species-1 gate differential probe"],
        },
    }


def base_output(cid: str) -> dict:
    return {
        "species": "species1",
        "candidate_id": cid,
        "metric_name": "synthetic_margin",
        "direction": "higher_is_better",
        "values": {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1},
    }


def good_values() -> dict:
    return {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}


def evaluator_source(output: dict) -> str:
    # json.dumps is used only to produce a self-contained literal evaluator.
    payload = json.dumps(output, allow_nan=True)
    return "import json\nprint(" + repr(payload) + ")\n"


CASES: list[dict] = []


def add_case(
    name: str,
    description: str,
    expect: bool,
    tags: tuple[str, ...],
    mutate_out=None,
    mutate_manifest=None,
) -> None:
    assert all(c["name"] != name for c in CASES), f"duplicate case name: {name}"
    CASES.append(
        {
            "name": name,
            "description": description,
            "expect": expect,
            "tags": tags,
            "mutate_out": mutate_out,
            "mutate_manifest": mutate_manifest,
        }
    )


# ---- exact pass and junk tolerance -----------------------------------------
add_case("exact_pass", "All fields canonical; d4..d7 = 0.1.", True, ("positive",))
add_case(
    "pass_extra_top_level_junk",
    "Valid output plus ignored non-contract top-level keys.",
    True,
    ("positive", "junk"),
    mutate_out=lambda o: o.update({"notes": "ignored", "extra": {"nested": [1, 2, None]}}),
)
add_case(
    "pass_extra_values_junk",
    "Values dict plus ignored junk keys such as d8 and a nested object.",
    True,
    ("positive", "junk"),
    mutate_out=lambda o: o["values"].update({"d8": 999.0, "junk": {"a": 1}}),
)
add_case(
    "pass_large_finite_1e300",
    "All margins 1e300: finite and strictly above threshold.",
    True,
    ("positive", "large"),
    mutate_out=lambda o: o["values"].update({"d4": 1e300, "d5": 1e300, "d6": 1e300, "d7": 1e300}),
)
add_case(
    "pass_max_float",
    "d5..d7 = sys.float_info.max: finite and strictly above threshold.",
    True,
    ("positive", "large"),
    mutate_out=lambda o: o["values"].update(
        {"d4": sys.float_info.max, "d5": sys.float_info.max, "d6": sys.float_info.max, "d7": sys.float_info.max}
    ),
)

# ---- candidate_id ----------------------------------------------------------
add_case(
    "candidate_id_absent",
    "Output candidate_id key absent.",
    True,
    ("candidate_id", "positive"),
    mutate_out=lambda o: o.pop("candidate_id"),
)
add_case(
    "candidate_id_null",
    "Output candidate_id explicitly JSON null (strict: present and unequal).",
    False,
    ("candidate_id", "strict_vs_shared"),
    mutate_out=lambda o: o.update({"candidate_id": None}),
)
add_case(
    "candidate_id_mismatch",
    "Output candidate_id differs from manifest.",
    False,
    ("candidate_id",),
    mutate_out=lambda o: o.update({"candidate_id": "different-id"}),
)
add_case(
    "candidate_id_empty_string",
    "Output candidate_id is the empty string.",
    False,
    ("candidate_id",),
    mutate_out=lambda o: o.update({"candidate_id": ""}),
)
add_case(
    "candidate_id_padded",
    "Output candidate_id has surrounding whitespace.",
    False,
    ("candidate_id",),
    mutate_out=lambda o: o.update({"candidate_id": " " + o["candidate_id"] + " "}),
)
add_case(
    "candidate_id_integer",
    "Output candidate_id is JSON integer 123.",
    False,
    ("candidate_id",),
    mutate_out=lambda o: o.update({"candidate_id": 123}),
)
add_case(
    "candidate_id_bool",
    "Output candidate_id is JSON true.",
    False,
    ("candidate_id",),
    mutate_out=lambda o: o.update({"candidate_id": True}),
)

# ---- output species normalisation ------------------------------------------
add_case(
    "output_species_uppercase",
    "Output species 'SPECIES1'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "SPECIES1"}),
)
add_case(
    "output_species_alias_species_1",
    "Output species 'species_1'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "species_1"}),
)
add_case(
    "output_species_mixed_spaces",
    "Output species ' Species 1 ' (case, hyphen/space alias normalisation).",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": " Species 1 "}),
)
add_case(
    "output_species_hyphen",
    "Output species 'species-1'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "species-1"}),
)
add_case(
    "output_species_d_asymptotic",
    "Output species 'd_asymptotic'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "d_asymptotic"}),
)
add_case(
    "output_species_d_hyphen_obstruction",
    "Output species 'd-asymptotic-obstruction'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "d-asymptotic-obstruction"}),
)
add_case(
    "output_species_spaced_words",
    "Output species 'D ASYMPTOTIC OBSTRUCTION'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "D ASYMPTOTIC OBSTRUCTION"}),
)
add_case(
    "output_species_string_one",
    "Output species string '1'.",
    True,
    ("species", "positive"),
    mutate_out=lambda o: o.update({"species": "1"}),
)
add_case(
    "output_species_integer_one",
    "Output species JSON integer 1 (strict: must be a string).",
    False,
    ("species", "coercion", "strict_vs_shared"),
    mutate_out=lambda o: o.update({"species": 1}),
)
add_case(
    "output_species_float_one",
    "Output species JSON float 1.0.",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": 1.0}),
)
add_case(
    "output_species_bool_true",
    "Output species JSON true.",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": True}),
)
add_case(
    "output_species_wrong_species2",
    "Output species 'species2'.",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": "species2"}),
)
add_case(
    "output_species_typo",
    "Output species 'd_asymptotics' (typo).",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": "d_asymptotics"}),
)
add_case(
    "output_species_missing",
    "Output species key absent.",
    False,
    ("species",),
    mutate_out=lambda o: o.pop("species"),
)
add_case(
    "output_species_null",
    "Output species explicitly null.",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": None}),
)
add_case(
    "output_species_empty",
    "Output species empty string.",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": ""}),
)
add_case(
    "output_species_list",
    "Output species JSON array ['species1'].",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": ["species1"]}),
)
add_case(
    "output_species_double_underscore",
    "Output species 'species__1' (double separator is not an accepted alias).",
    False,
    ("species",),
    mutate_out=lambda o: o.update({"species": "species__1"}),
)

# ---- manifest species normalisation ----------------------------------------
add_case(
    "manifest_species_alias_spaced",
    "Manifest species 'Species 1', output canonical.",
    True,
    ("species", "positive"),
    mutate_manifest=lambda m: m.update({"species": "Species 1"}),
)
add_case(
    "manifest_species_hyphen",
    "Manifest species 'species-1', output canonical.",
    True,
    ("species", "positive"),
    mutate_manifest=lambda m: m.update({"species": "species-1"}),
)
add_case(
    "manifest_species_d_asymptotic",
    "Manifest species 'd-asymptotic', output canonical.",
    True,
    ("species", "positive"),
    mutate_manifest=lambda m: m.update({"species": "d-asymptotic"}),
)
add_case(
    "manifest_species_integer_one",
    "Manifest species JSON integer 1 (strict: must be a string).",
    False,
    ("species", "coercion", "strict_vs_shared"),
    mutate_manifest=lambda m: m.update({"species": 1}),
)
add_case(
    "manifest_species_wrong_species2",
    "Manifest species 'species2' with Species-1 output.",
    False,
    ("species",),
    mutate_manifest=lambda m: m.update({"species": "species2"}),
)
add_case(
    "manifest_species_missing",
    "Manifest species key absent.",
    False,
    ("species",),
    mutate_manifest=lambda m: m.pop("species"),
)
add_case(
    "manifest_species_null",
    "Manifest species explicitly null.",
    False,
    ("species",),
    mutate_manifest=lambda m: m.update({"species": None}),
)
add_case(
    "manifest_species_bool_true",
    "Manifest species JSON true.",
    False,
    ("species",),
    mutate_manifest=lambda m: m.update({"species": True}),
)

# ---- metric_name -----------------------------------------------------------
add_case(
    "metric_name_len4",
    "metric_name 'abcd' has strip length 4.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": "abcd"}),
)
add_case(
    "metric_name_len5",
    "metric_name 'abcde' has strip length 5.",
    True,
    ("metric_name", "positive"),
    mutate_out=lambda o: o.update({"metric_name": "abcde"}),
)
add_case(
    "metric_name_padded_len4",
    "metric_name ' abcd ' has strip length 4.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": " abcd "}),
)
add_case(
    "metric_name_padded_len5",
    "metric_name ' abcde ' has strip length 5.",
    True,
    ("metric_name", "positive"),
    mutate_out=lambda o: o.update({"metric_name": " abcde "}),
)
add_case(
    "metric_name_whitespace_only",
    "metric_name is five spaces (strip length 0).",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": "     "}),
)
add_case(
    "metric_name_nonstring_int",
    "metric_name is JSON integer 12345.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": 12345}),
)
add_case(
    "metric_name_null",
    "metric_name is null although manifest has a valid fallback.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": None}),
)
add_case(
    "metric_name_missing_output_manifest_valid",
    "Output omits metric_name; manifest metric_name is valid.",
    False,
    ("metric_name", "manifest_fallback", "strict_vs_shared"),
    mutate_out=lambda o: o.pop("metric_name"),
)
add_case(
    "metric_name_missing_both",
    "Output omits metric_name and manifest has none.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.pop("metric_name"),
    mutate_manifest=lambda m: m.pop("metric_name"),
)
add_case(
    "metric_name_explicit_empty_shadows_manifest",
    "Output metric_name '' shadows a valid manifest metric_name.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": ""}),
)
add_case(
    "metric_name_output_short_shadows_manifest",
    "Output metric_name 'abcd' shadows a valid manifest metric_name.",
    False,
    ("metric_name",),
    mutate_out=lambda o: o.update({"metric_name": "abcd"}),
)
add_case(
    "metric_name_output_valid_manifest_short",
    "Output metric_name 'valid_metric' while manifest metric_name is short.",
    True,
    ("metric_name", "positive"),
    mutate_out=lambda o: o.update({"metric_name": "valid_metric"}),
    mutate_manifest=lambda m: m.update({"metric_name": "abcd"}),
)
add_case(
    "metric_name_output_valid_manifest_missing",
    "Output metric_name valid while manifest has no metric_name.",
    True,
    ("metric_name", "positive"),
    mutate_out=lambda o: o.update({"metric_name": "valid_metric"}),
    mutate_manifest=lambda m: m.pop("metric_name"),
)

# ---- direction -------------------------------------------------------------
add_case(
    "direction_uppercase",
    "direction 'HIGHER_IS_BETTER' (case-insensitive canonical form).",
    True,
    ("direction", "positive"),
    mutate_out=lambda o: o.update({"direction": "HIGHER_IS_BETTER"}),
)
add_case(
    "direction_padded",
    "direction ' higher_is_better ' (whitespace-trimmed canonical form).",
    True,
    ("direction", "positive"),
    mutate_out=lambda o: o.update({"direction": " higher_is_better "}),
)
add_case(
    "direction_alias_higher",
    "direction 'higher' is accepted by the shared verifier but is not the stated value higher_is_better.",
    False,
    ("direction", "lax_alias", "strict_vs_shared"),
    mutate_out=lambda o: o.update({"direction": "higher"}),
)
add_case(
    "direction_alias_higher_is_better_nonnegative",
    "direction 'higher_is_better_nonnegative' is accepted by shared but is not the stated value.",
    False,
    ("direction", "lax_alias", "strict_vs_shared"),
    mutate_out=lambda o: o.update({"direction": "higher_is_better_nonnegative"}),
)
add_case(
    "direction_lower_is_better",
    "direction 'lower_is_better'.",
    False,
    ("direction",),
    mutate_out=lambda o: o.update({"direction": "lower_is_better"}),
)
add_case(
    "direction_missing_output_manifest_valid",
    "Output omits direction; manifest direction is canonical.",
    False,
    ("direction", "manifest_fallback", "strict_vs_shared"),
    mutate_out=lambda o: o.pop("direction"),
)
add_case(
    "direction_missing_both",
    "Output omits direction and manifest has none.",
    False,
    ("direction",),
    mutate_out=lambda o: o.pop("direction"),
    mutate_manifest=lambda m: m.pop("direction"),
)
add_case(
    "direction_null_shadows_manifest",
    "Output direction explicitly null although manifest has canonical fallback.",
    False,
    ("direction",),
    mutate_out=lambda o: o.update({"direction": None}),
)
add_case(
    "direction_empty",
    "Output direction empty string.",
    False,
    ("direction",),
    mutate_out=lambda o: o.update({"direction": ""}),
)
add_case(
    "direction_nonstring_int",
    "Output direction JSON integer 1.",
    False,
    ("direction",),
    mutate_out=lambda o: o.update({"direction": 1}),
)
add_case(
    "direction_manifest_alias_higher_output_missing",
    "Output omits direction; manifest direction 'higher' (shared fallback + lax alias).",
    False,
    ("direction", "manifest_fallback", "lax_alias", "strict_vs_shared"),
    mutate_out=lambda o: o.pop("direction"),
    mutate_manifest=lambda m: m.update({"direction": "higher"}),
)
add_case(
    "direction_output_valid_manifest_missing",
    "Output direction canonical while manifest has none.",
    True,
    ("direction", "positive"),
    mutate_manifest=lambda m: m.pop("direction"),
)

# ---- values container ------------------------------------------------------
add_case(
    "values_missing",
    "Output values key absent.",
    False,
    ("values",),
    mutate_out=lambda o: o.pop("values"),
)
add_case(
    "values_null",
    "Output values explicitly null.",
    False,
    ("values",),
    mutate_out=lambda o: o.update({"values": None}),
)
add_case(
    "values_list",
    "Output values is a JSON list.",
    False,
    ("values",),
    mutate_out=lambda o: o.update({"values": []}),
)
add_case(
    "values_string",
    "Output values is a string.",
    False,
    ("values",),
    mutate_out=lambda o: o.update({"values": "d4=0.1"}),
)
add_case(
    "values_empty_object",
    "Output values is an empty object.",
    False,
    ("values",),
    mutate_out=lambda o: o.update({"values": {}}),
)

# ---- missing dimension -----------------------------------------------------
for _d in DIMS:
    def _mut_missing(o, d=_d):
        o["values"].pop(f"d{d}")

    add_case(
        f"missing_d{_d}",
        f"Required dimension d={_d} key absent.",
        False,
        ("missing",),
        mutate_out=_mut_missing,
    )

# ---- non-finite, bool, string, null at each dimension ----------------------
for _d in DIMS:
    _variants = (
        ("nan", float("nan")),
        ("inf", float("inf")),
        ("neg_inf", float("-inf")),
        ("bool_true", True),
        ("bool_false", False),
        ("string", "0.1"),
        ("null", None),
        ("list", [0.1]),
    )
    for _vname, _val in _variants:
        def _mut_nonfinite(o, d=_d, val=_val):
            o["values"][f"d{d}"] = val

        add_case(
            f"d{_d}_{_vname}",
            f"d={_d} value is {_vname}.",
            False,
            ("nonfinite",),
            mutate_out=_mut_nonfinite,
        )

# ---- threshold arithmetic: equality and floating boundary ------------------
_THRESHOLD_INFO: dict[str, dict] = {}
for _d in DIMS:
    _b = (3.0 / 7.0) ** _d
    _exact = threshold_exact(_d)
    _nearest = float(_exact)
    _next_pow = math.nextafter(_b, math.inf)
    _smallest_above = _nearest
    while exact_value(_smallest_above) <= _exact:
        _smallest_above = math.nextafter(_smallest_above, math.inf)
    _THRESHOLD_INFO[str(_d)] = {
        "shared_baseline_float_repr": repr(_b),
        "correctly_rounded_exact_rational_repr": repr(_nearest),
        "shared_baseline_is_below_exact": exact_value(_b) < _exact,
        "correctly_rounded_is_below_exact": exact_value(_nearest) < _exact,
        "correctly_rounded_minus_shared_baseline_in_ulps": int(round((_nearest - _b) / math.ulp(_b))),
        "nextafter_shared_baseline_up_repr": repr(_next_pow),
        "nextafter_shared_baseline_up_is_above_exact": exact_value(_next_pow) > _exact,
        "smallest_float_strictly_above_exact_repr": repr(_smallest_above),
        "smallest_float_strictly_above_exact_minus_shared_baseline_in_ulps": int(
            round((_smallest_above - _b) / math.ulp(_b))
        ),
    }

for _d in BEAT_DIMS:
    _b = (3.0 / 7.0) ** _d
    _exact = threshold_exact(_d)
    _nearest = float(_exact)
    _next_pow = math.nextafter(_b, math.inf)
    _smallest_above = _nearest
    while exact_value(_smallest_above) <= _exact:
        _smallest_above = math.nextafter(_smallest_above, math.inf)

    def _mk_update(d, val):
        def _mut(o):
            o["values"][f"d{d}"] = val
        return _mut

    add_case(
        f"d{_d}_equal_python_pow_float",
        f"d={_d} equals float baseline (3.0/7.0)**d exactly; strict beat must fail.",
        False,
        ("threshold", "equality"),
        mutate_out=_mk_update(_d, _b),
    )
    add_case(
        f"d{_d}_equal_correctly_rounded_rational",
        f"d={_d} is the correctly rounded float nearest to exact (3/7)^{_d}; must still fail a strict > exact test.",
        False,
        ("threshold", "equality", "floating_boundary", "strict_vs_shared"),
        mutate_out=_mk_update(_d, _nearest),
    )
    add_case(
        f"d{_d}_nextafter_above_shared_baseline",
        f"d={_d} is nextafter((3.0/7.0)**d, +inf); still below exact (3/7)^{_d}.",
        False,
        ("threshold", "floating_boundary", "strict_vs_shared"),
        mutate_out=_mk_update(_d, _next_pow),
    )
    add_case(
        f"d{_d}_below_shared_baseline",
        f"d={_d} is nextafter((3.0/7.0)**d, -inf).",
        False,
        ("threshold",),
        mutate_out=_mk_update(_d, math.nextafter(_b, -math.inf)),
    )
    add_case(
        f"d{_d}_smallest_double_strictly_above_exact",
        f"d={_d} is the smallest IEEE double strictly greater than exact (3/7)^{_d}.",
        True,
        ("threshold", "floating_boundary", "positive"),
        mutate_out=_mk_update(_d, _smallest_above),
    )

# d=4 is only required finite (advisory above local decay is not a gate).
_b4 = (3.0 / 7.0) ** 4
_nearest4 = float(threshold_exact(4))
add_case(
    "d4_equal_shared_baseline",
    "d=4 equals (3.0/7.0)**4; must pass because d=4 has no beat requirement.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": _b4}),
)
add_case(
    "d4_equal_correctly_rounded_rational",
    "d=4 is the correctly rounded float nearest exact (3/7)^4; must pass.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": _nearest4}),
)
add_case(
    "d4_zero",
    "d=4 margin is zero; must pass.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": 0.0}),
)
add_case(
    "d4_negative",
    "d=4 margin is -1.0; must pass.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": -1.0}),
)
add_case(
    "d4_very_negative",
    "d=4 margin is -1e300; must pass.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": -1e300}),
)
add_case(
    "d4_above_local_decay",
    "d=4 margin is 1.0 (above local decay); must pass.",
    True,
    ("d4", "positive"),
    mutate_out=lambda o: o["values"].update({"d4": 1.0}),
)

# ---- huge finite integers and huge negative values -------------------------
add_case(
    "d5_huge_integer_10pow400",
    "d=5 is the finite JSON integer 10**400 (above float range); independent exact gate passes.",
    True,
    ("large", "robustness", "strict_vs_shared"),
    mutate_out=lambda o: o["values"].update({"d5": 10**400}),
)
add_case(
    "d5_huge_negative_integer",
    "d=5 is the finite JSON integer -(10**400); finite but below threshold.",
    False,
    ("negative", "robustness"),
    mutate_out=lambda o: o["values"].update({"d5": -(10**400)}),
)
add_case(
    "d5_negative_1e300",
    "d=5 is -1e300: finite but below threshold.",
    False,
    ("negative", "large"),
    mutate_out=lambda o: o["values"].update({"d5": -1e300}),
)
add_case(
    "d4_huge_integer_10pow400",
    "d=4 is finite JSON integer 10**400; independent gate passes (d=4 only required finite).",
    True,
    ("d4", "large", "robustness", "strict_vs_shared"),
    mutate_out=lambda o: o["values"].update({"d4": 10**400}),
)

# ---- negative and zero margins for required dims ---------------------------
for _d in BEAT_DIMS:
    for _vname, _val in (("zero", 0.0), ("negative", -0.1)):
        def _mut_margin(o, d=_d, val=_val):
            o["values"][f"d{d}"] = val

        add_case(
            f"d{_d}_{_vname}_margin",
            f"d={_d} margin is {_vname}.",
            False,
            ("negative",),
            mutate_out=_mut_margin,
        )

# ---- every accepted alias individually, plus non-accepted keys -------------
for _d in DIMS:
    for _alias in ALIASES[_d]:
        def _mut_alias(o, d=_d, alias=_alias):
            vals = good_values()
            vals.pop(f"d{d}")
            vals[alias] = 0.1
            o["values"] = vals

        _safe = _alias.replace("=", "eq")
        add_case(
            f"alias_d{_d}_{_safe}",
            f"d={_d} supplied only under accepted alias '{_alias}'.",
            True,
            ("alias", "positive"),
            mutate_out=_mut_alias,
        )

add_case(
    "alias_d4_low_negative_only",
    "d=4 supplied under alias 'd_4' with value -5.0; still passes.",
    True,
    ("alias", "d4", "positive"),
    mutate_out=lambda o: o.update(
        {"values": {"d_4": -5.0, "d5": 0.1, "d6": 0.1, "d7": 0.1}}
    ),
)
for _tag, _badkey in (
    ("leading_space", " d5"),
    ("uppercase", "D5"),
    ("hyphen_dimension", "dimension-5"),
    ("abbreviated_dim", "dim_5"),
    ("zero_padded", "d_05"),
):
    def _mut_badkey(o, badkey=_badkey):
        vals = good_values()
        vals.pop("d5")
        vals[badkey] = 0.1
        o["values"] = vals

    add_case(
        f"bad_alias_key_{_tag}",
        f"d=5 supplied only under non-accepted key {_badkey!r}.",
        False,
        ("alias",),
        mutate_out=_mut_badkey,
    )

# ---- alias collisions: first-present precedence ----------------------------
def add_collision(
    name: str,
    description: str,
    target_d: int,
    overrides: dict,
    expect: bool,
) -> None:
    def _mut(o, d=target_d, ov=overrides):
        vals = good_values()
        vals.pop(f"d{d}")
        vals.update(ov)
        o["values"] = vals

    add_case(
        name,
        description,
        expect,
        ("alias_collision", "precedence"),
        mutate_out=_mut,
    )


add_collision(
    "coll_d5_d5_bad_d_eq_5_good",
    "d5=0.0 (bad) and d=5=0.1 (good): first alias d5 must win -> fail.",
    5,
    {"d5": 0.0, "d=5": 0.1},
    False,
)
add_collision(
    "coll_d5_d5_good_d_eq_5_bad",
    "d5=0.1 (good) and d=5=0.0 (bad): first alias d5 must win -> pass.",
    5,
    {"d5": 0.1, "d=5": 0.0},
    True,
)
add_collision(
    "coll_d5_d_eq_5_bad_5_good",
    "d=5=0.0 (bad) and '5'=0.1 (good): d=5 precedes '5' -> fail.",
    5,
    {"d=5": 0.0, "5": 0.1},
    False,
)
add_collision(
    "coll_d5_d_eq_5_good_5_bad",
    "d=5=0.1 (good) and '5'=0.0 (bad): d=5 precedes '5' -> pass.",
    5,
    {"d=5": 0.1, "5": 0.0},
    True,
)
add_collision(
    "coll_d5_5_bad_dimension_5_good",
    "'5'=0.0 (bad) and dimension_5=0.1 (good): '5' precedes dimension_5 -> fail.",
    5,
    {"5": 0.0, "dimension_5": 0.1},
    False,
)
add_collision(
    "coll_d5_5_good_dimension_5_bad",
    "'5'=0.1 (good) and dimension_5=0.0 (bad): '5' precedes dimension_5 -> pass.",
    5,
    {"5": 0.1, "dimension_5": 0.0},
    True,
)
add_collision(
    "coll_d5_dimension_5_bad_d_5_good",
    "dimension_5=0.0 (bad) and d_5=0.1 (good): dimension_5 precedes d_5 -> fail.",
    5,
    {"dimension_5": 0.0, "d_5": 0.1},
    False,
)
add_collision(
    "coll_d5_dimension_5_good_d_5_bad",
    "dimension_5=0.1 (good) and d_5=0.0 (bad): dimension_5 precedes d_5 -> pass.",
    5,
    {"dimension_5": 0.1, "d_5": 0.0},
    True,
)
add_collision(
    "coll_d5_first_nonfinite_second_good",
    "d5='0.1' (string, non-finite) and d=5=0.1 (good): first key wins, no fallback -> fail.",
    5,
    {"d5": "0.1", "d=5": 0.1},
    False,
)
add_collision(
    "coll_d5_first_bool_second_good",
    "d5=true (bool) and d=5=0.1 (good): bool not finite, no fallback -> fail.",
    5,
    {"d5": True, "d=5": 0.1},
    False,
)
add_collision(
    "coll_d5_first_null_others_good",
    "d5=null and d=5='5'=dimension_5=d_5=0.1: null shadows all later aliases -> fail.",
    5,
    {"d5": None, "d=5": 0.1, "5": 0.1, "dimension_5": 0.1, "d_5": 0.1},
    False,
)
add_collision(
    "coll_d5_first_above_others_below",
    "d5=0.1 (good) and all later aliases bad: first wins -> pass.",
    5,
    {"d5": 0.1, "d=5": 0.0, "5": 0.0, "dimension_5": 0.0, "d_5": 0.0},
    True,
)
add_collision(
    "coll_d4_first_nonfinite_second_good",
    "d4='bad' (non-finite string) and d=4=0.1 (good): first key wins -> fail.",
    4,
    {"d4": "bad", "d=4": 0.1},
    False,
)
add_collision(
    "coll_d4_first_zero_second_junk",
    "d4=0.0 (finite) and d=4='bad': d4 precedes d=4 and is finite -> pass.",
    4,
    {"d4": 0.0, "d=4": "bad"},
    True,
)
add_collision(
    "coll_d7_d7_bad_d_eq_7_good",
    "d7=0.0 (bad) and d=7=0.1 (good): d7 wins -> fail.",
    7,
    {"d7": 0.0, "d=7": 0.1},
    False,
)
add_collision(
    "coll_d7_d7_good_d_eq_7_bad",
    "d7=0.1 (good) and d=7=0.0 (bad): d7 wins -> pass.",
    7,
    {"d7": 0.1, "d=7": 0.0},
    True,
)


# ---------------------------------------------------------------------------
# Execution and report
# ---------------------------------------------------------------------------
def main() -> int:
    repo_root = Path(__file__).resolve()
    while not (repo_root / "lakefile.toml").is_file():
        if repo_root.parent == repo_root:
            raise RuntimeError("could not locate repository root containing lakefile.toml")
        repo_root = repo_root.parent
    script_path = Path(__file__).resolve()
    campaign_root = script_path.parents[4]
    verifier = campaign_root / "checks" / "verify_candidate.py"
    if not verifier.is_file():
        raise RuntimeError(f"shared verifier not found: {verifier}")

    case_reports: list[dict] = []
    divergences: list[dict] = []
    expected_mismatches: list[dict] = []
    by_name: dict[str, dict] = {}
    gate_versions: set[str] = set()
    exit_code_consistent = True

    def execute_case(case: dict) -> tuple[dict, "object", dict]:
        case_dir = root / case["name"]
        case_dir.mkdir(parents=True, exist_ok=False)
        manifest = base_manifest(case["name"])
        output = base_output(case["name"])
        if case["mutate_manifest"] is not None:
            case["mutate_manifest"](manifest)
        if case["mutate_out"] is not None:
            case["mutate_out"](output)
        manifest_path = case_dir / "manifest.json"
        manifest_path.write_text(
            json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
        )
        (case_dir / "evaluate.py").write_text(
            evaluator_source(output), encoding="utf-8"
        )
        independent = independent_species1_gate(manifest_path, timeout=60.0)
        shared = run_shared(verifier, manifest_path, timeout=60.0)
        return case, independent, shared

    with tempfile.TemporaryDirectory(prefix="p6w02_species1_") as td:
        root = Path(td)
        with ThreadPoolExecutor(max_workers=8) as pool:
            executed = list(pool.map(execute_case, CASES))
        for case, independent, shared in executed:
            if shared["gate_version"]:
                gate_versions.add(str(shared["gate_version"]))
            if shared["passed"]:
                exit_code_consistent = exit_code_consistent and shared["exit_code"] == 0
            else:
                exit_code_consistent = exit_code_consistent and shared["exit_code"] in (2, 3)

            agrees = independent["passed"] == shared["passed"]
            if independent["passed"] != case["expect"]:
                expected_mismatches.append(
                    {
                        "case": case["name"],
                        "expected": case["expect"],
                        "observed": independent["passed"],
                        "failed_checks": independent["failed_checks"],
                    }
                )

            report = {
                "name": case["name"],
                "tags": list(case["tags"]),
                "description": case["description"],
                "expected_independent_passed": case["expect"],
                "independent_passed": independent["passed"],
                "independent_failed_checks": independent["failed_checks"],
                "shared_passed": shared["passed"],
                "shared_exit_code": shared["exit_code"],
                "shared_failed_checks": shared["failed_checks"],
                "shared_error": shared["error"],
                "agrees": agrees,
            }
            if shared["advisory_ids"]:
                report["shared_advisory_ids"] = shared["advisory_ids"]
            if shared["stderr_tail"]:
                report["shared_stderr_tail"] = shared["stderr_tail"]
            if not agrees:
                divergences.append(
                    {
                        "case": case["name"],
                        "tags": list(case["tags"]),
                        "description": case["description"],
                        "independent_passed": independent["passed"],
                        "independent_failed_checks": independent["failed_checks"],
                        "shared_passed": shared["passed"],
                        "shared_failed_checks": shared["failed_checks"],
                        "shared_error": shared["error"],
                    }
                )
            case_reports.append(report)
            by_name[case["name"]] = report

    divergence_names = {d["case"] for d in divergences}
    expected_divergence_names = {
        "candidate_id_null",
        "output_species_integer_one",
        "manifest_species_integer_one",
        "metric_name_missing_output_manifest_valid",
        "direction_alias_higher",
        "direction_alias_higher_is_better_nonnegative",
        "direction_missing_output_manifest_valid",
        "direction_manifest_alias_higher_output_missing",
        "d5_equal_correctly_rounded_rational",
        "d6_equal_correctly_rounded_rational",
        "d7_equal_correctly_rounded_rational",
        "d5_nextafter_above_shared_baseline",
        "d6_nextafter_above_shared_baseline",
        "d7_nextafter_above_shared_baseline",
        "d5_huge_integer_10pow400",
        "d4_huge_integer_10pow400",
    }
    unexpected_divergences = sorted(divergence_names - expected_divergence_names)
    missing_divergences = sorted(expected_divergence_names - divergence_names)

    if expected_mismatches:
        raise AssertionError(f"independent checker did not match its expectations: {expected_mismatches}")
    if unexpected_divergences or missing_divergences:
        raise AssertionError(
            "shared-verifier divergence set changed: "
            f"unexpected={unexpected_divergences} missing={missing_divergences}"
        )

    def case_evidence(names: list[str]) -> list[dict]:
        return [
            {
                "case": name,
                "expected_independent_passed": by_name[name]["expected_independent_passed"],
                "independent_passed": by_name[name]["independent_passed"],
                "shared_passed": by_name[name]["shared_passed"],
                "shared_error": by_name[name]["shared_error"],
            }
            for name in names
        ]

    observations = {
        "alias_precedence": {
            "order": ["d{d}", "d={d}", "{d}", "dimension_{d}", "d_{d}"],
            "rule": (
                "For each d, the shared verifier resolves the first present alias in the "
                "order above and returns its value without checking that it is finite or "
                "well-typed; it never falls back to a later alias. The independent checker "
                "uses the same alias set and first-present rule, with exact threshold comparison."
            ),
            "evidence": case_evidence(
                [
                    "coll_d5_d5_bad_d_eq_5_good",
                    "coll_d5_d5_good_d_eq_5_bad",
                    "coll_d5_d_eq_5_bad_5_good",
                    "coll_d5_d_eq_5_good_5_bad",
                    "coll_d5_5_bad_dimension_5_good",
                    "coll_d5_5_good_dimension_5_bad",
                    "coll_d5_dimension_5_bad_d_5_good",
                    "coll_d5_dimension_5_good_d_5_bad",
                    "coll_d5_first_nonfinite_second_good",
                    "coll_d5_first_bool_second_good",
                    "coll_d5_first_null_others_good",
                    "coll_d4_first_nonfinite_second_good",
                ]
            ),
        },
        "shared_laxness_vs_literal_A2": [
            {
                "id": "metric_name_manifest_fallback",
                "finding": (
                    "If the evaluator output omits metric_name, the shared verifier falls back "
                    "to manifest.metric_name and can pass; the strict independent checker requires "
                    "the evaluator output itself to carry a valid metric_name."
                ),
                "evidence": case_evidence(
                    ["metric_name_missing_output_manifest_valid", "metric_name_missing_both"]
                ),
            },
            {
                "id": "direction_manifest_fallback",
                "finding": (
                    "If the evaluator output omits direction, the shared verifier falls back to "
                    "manifest.direction and can pass; the strict independent checker requires the "
                    "evaluator output itself to carry direction='higher_is_better'."
                ),
                "evidence": case_evidence(
                    [
                        "direction_missing_output_manifest_valid",
                        "direction_manifest_alias_higher_output_missing",
                        "direction_missing_both",
                    ]
                ),
            },
            {
                "id": "direction_alias_acceptance",
                "finding": (
                    "The shared verifier accepts 'higher' and 'higher_is_better_nonnegative' in "
                    "addition to 'higher_is_better'; the independent checker accepts only the "
                    "stated canonical value (after strip/lower)."
                ),
                "evidence": case_evidence(
                    [
                        "direction_alias_higher",
                        "direction_alias_higher_is_better_nonnegative",
                        "direction_uppercase",
                        "direction_padded",
                    ]
                ),
            },
            {
                "id": "species_string_coercion",
                "finding": (
                    "The shared verifier applies str() before species normalisation, so JSON "
                    "integer 1 becomes '1' and is accepted as species1 (in manifest and output); "
                    "the independent checker requires a JSON string species name."
                ),
                "evidence": case_evidence(
                    ["output_species_integer_one", "manifest_species_integer_one", "output_species_string_one"]
                ),
            },
            {
                "id": "candidate_id_null_as_absent",
                "finding": (
                    "The shared verifier checks out.get('candidate_id') is None or equal, so an "
                    "explicit JSON null passes as if the key were absent; the strict independent "
                    "checker treats only a missing key as absent and rejects explicit null."
                ),
                "evidence": case_evidence(["candidate_id_absent", "candidate_id_null"]),
            },
            {
                "id": "float_threshold_uses_rounded_pow",
                "finding": (
                    "The shared verifier compares against the rounded expression (3.0/7.0)**d, "
                    "which is 1-2 ULPs below the correctly rounded exact rational (3/7)^d for "
                    "d=5,6,7. It therefore accepts a margin at the correctly rounded equality "
                    "value or even nextafter above its baseline, although neither is strictly "
                    "greater than exact (3/7)^d. The independent checker compares exact "
                    "rational values (Fraction) and rejects these boundary cases."
                ),
                "evidence": case_evidence(
                    [
                        "d5_equal_python_pow_float",
                        "d6_equal_python_pow_float",
                        "d7_equal_python_pow_float",
                        "d5_equal_correctly_rounded_rational",
                        "d6_equal_correctly_rounded_rational",
                        "d7_equal_correctly_rounded_rational",
                        "d5_nextafter_above_shared_baseline",
                        "d6_nextafter_above_shared_baseline",
                        "d7_nextafter_above_shared_baseline",
                        "d5_smallest_double_strictly_above_exact",
                        "d6_smallest_double_strictly_above_exact",
                        "d7_smallest_double_strictly_above_exact",
                    ]
                ),
            },
        ],
        "shared_robustness": [
            {
                "id": "huge_finite_integer_overflow",
                "finding": (
                    "A finite JSON integer outside IEEE-754 double range (10**400) makes the "
                    "shared verifier's float(x) conversion raise OverflowError. The CLI catches "
                    "it at top level and writes passed=false with an error and no per-check "
                    "diagnostics, so a valid finite huge d=5 margin is rejected as an internal "
                    "error rather than failing/passing a Species-1 check cleanly. The independent "
                    "checker treats Python ints as exact finite numbers and passes it at d=5 and d=4."
                ),
                "evidence": case_evidence(
                    ["d5_huge_integer_10pow400", "d4_huge_integer_10pow400", "d5_huge_negative_integer"]
                ),
            }
        ],
        "d4_advisory_quirk": {
            "finding": (
                "The shared verifier's advisory check is named 'advisory.d4_above_local_decay' "
                "but is emitted (with passed=true) only when d4 <= (3/7)^4; when d4 > (3/7)^4 "
                "no advisory check is emitted. It never affects passed, and d4 finite at/below "
                "local decay passes as required."
            ),
            "evidence": {
                "d4_equal_shared_baseline": by_name["d4_equal_shared_baseline"].get("shared_advisory_ids", []),
                "d4_equal_correctly_rounded_rational": by_name["d4_equal_correctly_rounded_rational"].get("shared_advisory_ids", []),
                "d4_negative": by_name["d4_negative"].get("shared_advisory_ids", []),
                "d4_above_local_decay": by_name["d4_above_local_decay"].get("shared_advisory_ids", []),
            },
        },
        "independent_checker_scope": (
            "The independent checker validates manifest.species and all Species-1 output fields "
            "listed in the assignment, and enforces evaluator runtime exit 0 + one JSON object. "
            "It deliberately does not duplicate the shared verifier's unrelated manifest metadata "
            "checks (claim/definitions/novelty/source); all synthetic manifests satisfy those "
            "unless a case explicitly mutates manifest species."
        ),
    }

    threshold_audit = {
        "note": (
            "(3/7)^d is a rational number; float((3/7)^d) is the correctly rounded IEEE double "
            "and (3.0/7.0)**d is the verifier's repeated-division baseline. For d=5,6,7 the "
            "latter is strictly below the former, which is itself below the exact rational. "
            "The independent gate compares exact rationals."
        ),
        "thresholds": _THRESHOLD_INFO,
    }

    summary = {
        "total_cases": len(case_reports),
        "independent_passed_cases": sum(1 for c in case_reports if c["independent_passed"]),
        "shared_passed_cases": sum(1 for c in case_reports if c["shared_passed"]),
        "agreements": sum(1 for c in case_reports if c["agrees"]),
        "disagreements": len(divergences),
        "independent_expected_mismatches": len(expected_mismatches),
        "shared_exit_code_consistent_with_passed": exit_code_consistent,
        "shared_gate_versions_observed": sorted(gate_versions),
        "disagreement_cases": sorted(divergence_names),
    }

    report = {
        "agent": AGENT,
        "pod": "pod6_redteam",
        "assignment": "Independent Species-1 gate reimplementation and boundary/edge-case tests",
        "spec": "COMMON_BRIEF.md A.2 Species 1 + assignment alias/field semantics",
        "method": (
            "Write synthetic candidate directories (manifest.json + evaluate.py) in a "
            "tempfile; run the independent checker and checks/verify_candidate.py as a "
            "black-box subprocess on each; compare passed booleans and inspect shared failed checks."
        ),
        "independent_gate": {
            "checks": [
                "manifest.species normalises to species1 (string only)",
                "runtime evaluator exits 0 and prints one JSON object",
                "output.species normalises to species1 (string only)",
                "output.candidate_id absent or exactly equal to manifest.candidate_id (null is present)",
                "output.metric_name is a string with len(strip) >= 5 (output-only, no manifest fallback)",
                "output.direction strip/lower equals higher_is_better (output-only)",
                "output.values is an object with finite numbers at d=4,5,6,7 via first-present alias order",
                "d=5,6,7 strictly > exact rational (3/7)^d using Fraction",
                "d=4 finite only; at/below exact local decay is advisory and non-failing",
            ],
            "alias_order": {str(d): list(ALIASES[d]) for d in DIMS},
        },
        "threshold_audit": threshold_audit,
        "summary": summary,
        "disagreements": divergences,
        "observations": observations,
        "cases": case_reports,
    }
    print(json.dumps(report, indent=2, sort_keys=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
