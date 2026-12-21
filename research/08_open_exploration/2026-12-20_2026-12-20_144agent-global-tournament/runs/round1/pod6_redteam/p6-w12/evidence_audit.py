#!/usr/bin/env python3
"""evidence_audit.py -- fake-certificate and stale-evidence detector for the
144-agent Theta(C7) tournament sync audit (COMMON_BRIEF.md, section B).

Importable:
    from evidence_audit import audit_candidate, run_selftest
    report = audit_candidate("path/to/candidate_dir")

CLI:
    python3 -B -W error evidence_audit.py <candidate_dir> [--json-out report.json]
    python3 -B -W error evidence_audit.py --selftest

A candidate directory is expected to contain:
    manifest.json, evaluate.py (or manifest.script), output.json,
    gate_result.json, README.md, submission.json

What is verified (all exact, deterministic file / JSON / SHA-256 operations):
  * every required artifact exists and JSON artifacts parse;
  * SHA-256 of manifest.json, the evaluator script, output.json, gate_result.json,
    README.md and submission.json is computed and recorded in the report;
  * gate_result.json is internally consistent: passed is true, failed_checks is
    empty, every entry of checks has passed true, candidate_id equals the
    manifest's candidate_id, raw_output JSON-equals the captured output.json;
  * output.json's candidate_id is absent or equals manifest.candidate_id and its
    species matches the manifest;
  * the evaluator is rerun twice from a clean subprocess
    (CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1,
     `python3 -B -W error <script>`, cwd=script.parent, timeout=60 s);
    a fresh failure/timeout/bad JSON is EVALUATOR_ERROR; differing fresh runs
    are NONDETERMINISTIC; a deterministic fresh output that differs from the
    captured output.json is STALE_OUTPUT;
  * the fresh output independently satisfies the COMMON_BRIEF Species 1/2 gate
    inequalities (so a gate_result whose checks were all hand-marked "passed"
    on failing values is still caught as GATE_RESULT_FORGED);
  * README.md contains numerals and mentions the captured headline numbers
    (an all-prose README or a directory with only prose is PROSE_ONLY; a README
    whose numerals do not match any headline value is STALE_OUTPUT);
  * witness/certificate/script/output files referenced from manifest.json or
    submission.json exist, and any `hashes` / `script_sha256` / `output_sha256`
    / `manifest_sha256` field present in manifest.json or submission.json is
    checked against the actual bytes (hash mismatch => STALE_OUTPUT).

Status vocabulary (one status per directory):
    VERIFIED_FRESH      all checks pass; evidence is fresh and consistent
    STALE_OUTPUT        captured output / README / hashes are stale or edited
    GATE_RESULT_FORGED  gate_result fields are inconsistent with each other,
                        with the captured output, or with the gate inequalities
    MISSING_ARTIFACT    required or referenced file missing / unparseable, or
                        submission.json misses required Evidence Contract fields
    PROSE_ONLY          prose-only directory, or README contains no numerals
    NONDETERMINISTIC    two fresh reruns produce different JSON outputs
    EVALUATOR_ERROR     fresh rerun exits non-zero, times out, or emits no JSON
    GATE_FAILED         (extra, non-admissible) internally consistent gate_result
                        that honestly reports passed=false / failed gate checks

Only VERIFIED_FRESH is admissible to the sync pool.  This tool does not judge
mathematical content: a VERIFIED_FRESH Species 1/2 candidate is only "fresh and
gate-consistent", never a proof.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

TOOL = "evidence_audit.py"
AUDIT_VERSION = "2026-12-20-v1"

STATUSES = (
    "VERIFIED_FRESH",
    "STALE_OUTPUT",
    "GATE_RESULT_FORGED",
    "MISSING_ARTIFACT",
    "PROSE_ONLY",
    "NONDETERMINISTIC",
    "EVALUATOR_ERROR",
)
EXTRA_STATUSES = ("GATE_FAILED",)

SQRT5 = math.sqrt(5.0)
COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_CBAR7 = 1.0 + 1.0 / COS_PI_7
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)

ALLOWED_SUBMISSION_STATUS = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUBMISSION_FIELDS = (
    "agent",
    "pod",
    "subteam",
    "claim",
    "status",
    "is_candidate",
    "gate_passed",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
)

# fields in manifest.json / submission.json that may name files
REFERENCE_FIELDS = {
    "manifest": (
        "witness",
        "witnesses",
        "witness_file",
        "witness_files",
        "witness_path",
        "witness_paths",
        "certificate",
        "certificates",
        "certificate_file",
        "certificate_files",
        "certificate_path",
        "certificate_paths",
        "artifacts",
        "files",
        "evidence_files",
        "supporting_files",
    ),
    "submission": (
        "witness",
        "witnesses",
        "witness_file",
        "witness_files",
        "witness_path",
        "witness_paths",
        "certificate",
        "certificates",
        "certificate_file",
        "certificate_files",
        "certificate_path",
        "certificate_paths",
        "artifacts",
        "files",
        "outputs",
        "scripts",
        "evidence_files",
        "supporting_files",
    ),
}

_NUMERAL_RE = re.compile(
    r"(?<![A-Za-z_])[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?(?![A-Za-z_])"
)
_PROSE_SUFFIXES = {".md", ".txt", ".rst"}


# --------------------------------------------------------------------------- #
# basic helpers
# --------------------------------------------------------------------------- #
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _normalise_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def json_equal(a: object, b: object) -> bool:
    """Strict JSON-value equality (bool is not a number; 1 == 1.0)."""
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if isinstance(a, float) and not math.isfinite(a):
            return False
        if isinstance(b, float) and not math.isfinite(b):
            return False
        return a == b
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            return False
        return all(json_equal(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(json_equal(x, y) for x, y in zip(a, b))
    if type(a) is not type(b):
        return False
    return a == b


def _read_json(path: Path) -> tuple[object | None, str | None]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001 - report every malformed JSON
        return None, f"{type(exc).__name__}: {exc}"
    return data, None


def _python3() -> str:
    return shutil.which("python3") or sys.executable


def _clean_env() -> dict[str, str]:
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _excerpt(text: object, limit: int = 400) -> str:
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    if not isinstance(text, str):
        return ""
    return text if len(text) <= limit else text[:limit] + "...[truncated]"


# --------------------------------------------------------------------------- #
# evaluator rerun
# --------------------------------------------------------------------------- #
def run_evaluator(script: Path, timeout: float = 60.0, python_bin: str | None = None) -> dict:
    """Run one fresh evaluator subprocess under the tournament rules."""
    script = script.resolve()
    bin_ = python_bin or _python3()
    command = [bin_, "-B", "-W", "error", str(script)]
    started = time.monotonic()
    timed_out = False
    stdout = ""
    stderr = ""
    exit_code: int | None = None
    try:
        proc = subprocess.run(
            command,
            cwd=str(script.parent),
            env=_clean_env(),
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        exit_code = proc.returncode
        stdout = proc.stdout or ""
        stderr = proc.stderr or ""
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        stdout = exc.stdout.decode("utf-8", "replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = exc.stderr.decode("utf-8", "replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
    elapsed = time.monotonic() - started

    parsed: object | None = None
    json_error: str | None = None
    if exit_code == 0 and not timed_out:
        try:
            parsed = json.loads(stdout)
        except Exception as exc:  # noqa: BLE001 - malformed evaluator output is a finding
            json_error = f"{type(exc).__name__}: {exc}"
        if parsed is not None and not isinstance(parsed, dict):
            json_error = "top-level stdout JSON value is not an object"
            parsed = None
    ok = (not timed_out) and exit_code == 0 and isinstance(parsed, dict)
    return {
        "command": ["python3", "-B", "-W", "error", script.name],
        "exit_code": exit_code,
        "timed_out": timed_out,
        "runtime_seconds": round(elapsed, 6),
        "stdout_sha256": sha256_bytes(stdout.encode("utf-8")),
        "stdout_excerpt": _excerpt(stdout),
        "stderr_excerpt": _excerpt(stderr),
        "parsed": parsed,
        "json_error": json_error,
        "ok": ok,
    }


def _public_run(run: dict) -> dict:
    return {
        "exit_code": run["exit_code"],
        "timed_out": run["timed_out"],
        "runtime_seconds": run["runtime_seconds"],
        "stdout_sha256": run["stdout_sha256"],
        "stdout_excerpt": run["stdout_excerpt"],
        "stderr_excerpt": run["stderr_excerpt"],
        "json_error": run["json_error"],
    }


# --------------------------------------------------------------------------- #
# independent gate inequalities (from COMMON_BRIEF.md section A.2)
# --------------------------------------------------------------------------- #
def _get_dim_value(values: dict, d: int) -> object:
    for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
        if key in values:
            return values[key]
    return None


def independent_gate_check(manifest: object, output: object) -> dict:
    """Re-derive the COMMON_BRIEF Species 1/2 inequalities on an output object."""
    failures: list[str] = []
    facts: dict = {}
    if not isinstance(manifest, dict):
        return {"ok": False, "failures": ["manifest is not an object"], "facts": facts}
    if not isinstance(output, dict):
        return {"ok": False, "failures": ["output is not an object"], "facts": facts}

    species = _normalise_species(manifest.get("species"))
    facts["species"] = species
    out_species = _normalise_species(output.get("species"))
    if out_species != species:
        failures.append(f"output.species {output.get('species')!r} does not match manifest.species {manifest.get('species')!r}")
    out_cid = output.get("candidate_id")
    if out_cid is not None and out_cid != manifest.get("candidate_id"):
        failures.append("output.candidate_id is present and differs from manifest.candidate_id")
    values = output.get("values")
    if not isinstance(values, dict):
        failures.append("output.values is missing or not an object")
        return {"ok": False, "failures": failures, "facts": facts}

    if species == "species2":
        missing = [k for k in SPECIES2_KEYS if k not in values]
        if missing:
            failures.append("missing required species2 keys: " + ", ".join(missing))
            return {"ok": False, "failures": failures, "facts": facts}
        if not all(_finite_number(values[k]) for k in SPECIES2_KEYS):
            failures.append("non-finite or non-numeric required species2 value")
            return {"ok": False, "failures": failures, "facts": facts}
        v = {k: float(values[k]) for k in SPECIES2_KEYS}
        facts["values"] = v
        for m in (2, 3, 4):
            key = f"Kbar_{m}"
            if not (v[key] >= m - 1e-12):
                failures.append(f"gate1.validity.{key}: {v[key]!r} < {m}")
        for lhs, a, b in (
            ("C5_sq", "C5", "C5"),
            ("C7_sq", "C7", "C7"),
            ("C7_x_Cbar7", "C7", "Cbar7"),
        ):
            rhs = v[a] * v[b]
            if not (v[lhs] <= rhs + 1e-12):
                failures.append(f"gate1.submultiplicative.{lhs}: {v[lhs]!r} > {a}*{b} = {rhs!r}")
        if not (v["C5"] >= SQRT5 - 1e-12):
            failures.append(f"gate2.C5: {v['C5']!r} < sqrt(5) = {SQRT5!r}")
        if not (v["C7"] < VARTHETA_C7):
            failures.append(f"gate3.C7_below_vartheta: {v['C7']!r} >= vartheta(C7) = {VARTHETA_C7!r}")
        if not (v["Cbar7"] > VARTHETA_CBAR7):
            failures.append(
                f"gate3.Cbar7_above_vartheta: {v['Cbar7']!r} <= 1+sec(pi/7) = {VARTHETA_CBAR7!r}"
            )
        product = v["C7"] * v["Cbar7"]
        facts["complement_product"] = product
        if not (product >= 7.0 - 1e-9):
            failures.append(f"complement_duality.C7_Cbar7: product {product!r} < 7")
    elif species == "species1":
        metric_name = output.get("metric_name", manifest.get("metric_name"))
        if not (isinstance(metric_name, str) and len(metric_name.strip()) >= 5):
            failures.append("output.metric_name is missing or too short")
        direction = str(output.get("direction", manifest.get("direction", ""))).strip().lower()
        if direction not in {"higher_is_better", "higher", "higher_is_better_nonnegative"}:
            failures.append("output.direction is not higher_is_better")
        got: dict[int, object] = {}
        for d in SPECIES1_DIMS:
            value = _get_dim_value(values, d)
            got[d] = value
            if not _finite_number(value):
                failures.append(f"output.values has no finite margin at d={d}")
        if not all(_finite_number(got[d]) for d in SPECIES1_DIMS):
            return {"ok": False, "failures": failures, "facts": facts}
        facts["margins"] = {f"d{d}": float(got[d]) for d in SPECIES1_DIMS}
        for d in (5, 6, 7):
            baseline = (3.0 / 7.0) ** d
            if not (float(got[d]) > baseline):
                failures.append(
                    f"species1.beats_local_decay.d{d}: {float(got[d])!r} <= (3/7)^d = {baseline!r}"
                )
    else:
        failures.append("manifest.species is not species1 or species2")
    return {"ok": not failures, "failures": failures, "facts": facts}


# --------------------------------------------------------------------------- #
# README numeral matching
# --------------------------------------------------------------------------- #
def _readme_token_matches(token: str, value: float) -> bool:
    try:
        t = float(token)
    except ValueError:
        return False
    if not math.isfinite(t) or not math.isfinite(value):
        return False
    text = token.strip().lower()
    mantissa = text.split("e")[0]
    if "." in mantissa:
        decimals = len(mantissa.split(".")[1])
    else:
        decimals = 0
    exponent = 0
    if "e" in text:
        try:
            exponent = int(text.split("e")[1])
        except ValueError:
            exponent = 0
    half_ulp = 0.5 * (10.0 ** (exponent - decimals))
    cap = 0.01 * max(1.0, abs(value))
    tol = min(half_ulp, cap) + 1e-12 * max(1.0, abs(value), abs(t))
    return abs(t - value) <= tol


def _extract_headline_values(output: dict) -> list[dict]:
    values = output.get("values")
    out: list[dict] = []
    if isinstance(values, dict):
        for key, value in values.items():
            if _finite_number(value):
                out.append({"key": str(key), "value": float(value)})
    return out


# --------------------------------------------------------------------------- #
# reference / hash extraction
# --------------------------------------------------------------------------- #
def _looks_like_path(text: str, root: Path) -> bool:
    s = text.strip()
    if not s or len(s) > 300 or "\n" in s:
        return False
    if s.lower() in {"none", "n/a", "na", "n.a.", "null", "tbd", "-"}:
        return False
    if s.startswith(("http://", "https://", "mailto:")):
        return False
    if (root / s).is_file():
        return True
    if any(ch.isspace() for ch in s):
        return False
    return ("/" in s) or ("." in s)


def _iter_path_strings(value: object, root: Path):
    if isinstance(value, str):
        if _looks_like_path(value, root):
            yield value.strip()
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _iter_path_strings(item, root)
    elif isinstance(value, dict):
        for key in ("path", "file", "files", "path_or_uri", "name"):
            if key in value:
                yield from _iter_path_strings(value[key], root)


def _iter_strings(value: object):
    if isinstance(value, str):
        yield value
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _iter_strings(item)
    elif isinstance(value, dict):
        for item in value.values():
            yield from _iter_strings(item)


def _normalise_digest(raw: object) -> str | None:
    if not isinstance(raw, str):
        return None
    text = raw.strip().lower()
    if text.startswith("sha256:"):
        text = text[len("sha256:") :].strip()
    if len(text) != 64 or any(c not in "0123456789abcdef" for c in text):
        return None
    return text


# --------------------------------------------------------------------------- #
# main audit
# --------------------------------------------------------------------------- #
def audit_candidate(
    candidate_dir: str | os.PathLike,
    *,
    timeout: float = 60.0,
    python_bin: str | None = None,
    require_submission: bool = True,
) -> dict:
    """Audit one candidate directory and return a machine-readable report."""
    checks: list[dict] = []
    fail_categories: list[str] = []

    def add(cid: str, passed: bool, detail: object = None, category_on_fail: str | None = None) -> bool:
        entry: dict = {"id": cid, "passed": bool(passed)}
        if detail is not None:
            entry["detail"] = detail
        checks.append(entry)
        if not passed and category_on_fail:
            fail_categories.append(category_on_fail)
        return bool(passed)

    report: dict = {
        "tool": TOOL,
        "audit_version": AUDIT_VERSION,
        "contract": "COMMON_BRIEF.md section B (Evidence Contract) + section A.2 gate",
        "candidate_dir": str(candidate_dir),
        "status": None,
        "admissible": False,
        "reasons": [],
        "failed_checks": [],
        "checks": [],
        "flags": {},
        "required_artifacts": [],
        "missing_required": [],
        "artifact_errors": [],
        "files": {},
        "sha256": {},
        "script_path": None,
        "gate": {},
        "fresh": {"runs": []},
        "readme": {},
        "references": {"checked": []},
        "hashes_recorded": {},
        "independent_gate": {},
    }
    flags: dict = report["flags"]

    def finish() -> dict:
        report["checks"] = checks
        report["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        report["reasons"] = list(report["failed_checks"])
        order = (
            "MISSING_ARTIFACT",
            "EVALUATOR_ERROR",
            "NONDETERMINISTIC",
            "GATE_RESULT_FORGED",
            "STALE_OUTPUT",
            "GATE_FAILED",
            "PROSE_ONLY",
        )
        status = "VERIFIED_FRESH"
        for category in order:
            if category in fail_categories:
                status = category
                break
        report["status"] = status
        report["admissible"] = status == "VERIFIED_FRESH"
        return report

    root = Path(candidate_dir)
    if not root.exists() or not root.is_dir():
        add("artifact.candidate_dir", False, {"exists": False}, "MISSING_ARTIFACT")
        return finish()
    root = root.resolve()
    report["candidate_dir"] = str(root)

    top_files = sorted(p for p in root.iterdir() if p.is_file())
    top_names = [p.name for p in top_files]
    has_machine_artifact = any(
        p.name in {"manifest.json", "output.json", "gate_result.json", "submission.json"}
        or p.suffix == ".py"
        for p in top_files
    )
    has_prose = any(p.suffix.lower() in _PROSE_SUFFIXES for p in top_files)

    if not top_files:
        add("artifact.candidate_dir_nonempty", False, {"files": []}, "MISSING_ARTIFACT")
        return finish()
    if not has_machine_artifact and has_prose and all(
        p.suffix.lower() in _PROSE_SUFFIXES for p in top_files
    ):
        add("artifact.prose_only_directory", False, {"files": top_names}, "PROSE_ONLY")
        return finish()

    # ---- read the artifacts ------------------------------------------------
    def load_artifact(name: str, path: Path, require_dict: bool = True):
        if not path.is_file():
            add(f"artifact.{name}.exists", False, {"file": name}, "MISSING_ARTIFACT")
            report["missing_required"].append(name)
            return None
        add(f"artifact.{name}.exists", True, {"file": name})
        data, error = _read_json(path)
        if error is not None:
            add(f"artifact.{name}.parseable", False, {"error": error}, "MISSING_ARTIFACT")
            report["artifact_errors"].append(f"{name}: {error}")
            return None
        if require_dict and not isinstance(data, dict):
            msg = "top-level JSON value is not an object"
            add(f"artifact.{name}.parseable", False, {"error": msg}, "MISSING_ARTIFACT")
            report["artifact_errors"].append(f"{name}: {msg}")
            return None
        add(f"artifact.{name}.parseable", True)
        return data

    manifest = load_artifact("manifest.json", root / "manifest.json")
    output = load_artifact("output.json", root / "output.json")
    gate = load_artifact("gate_result.json", root / "gate_result.json")

    submission: object | None = None
    if require_submission:
        submission = load_artifact("submission.json", root / "submission.json")
    elif (root / "submission.json").is_file():
        submission, _ = _read_json(root / "submission.json")

    # ---- manifest metadata -------------------------------------------------
    candidate_id = None
    manifest_species = None
    script_rel = "evaluate.py"
    if isinstance(manifest, dict):
        candidate_id = manifest.get("candidate_id")
        if not (isinstance(candidate_id, str) and candidate_id.strip()):
            add("manifest.candidate_id", False, {"candidate_id": candidate_id}, "MISSING_ARTIFACT")
            report["artifact_errors"].append("manifest.json: candidate_id is not a non-empty string")
            candidate_id = None
        else:
            add("manifest.candidate_id", True, {"candidate_id": candidate_id})
        manifest_species = _normalise_species(manifest.get("species"))
        if manifest_species is None:
            add("manifest.species", False, {"species": manifest.get("species")}, "MISSING_ARTIFACT")
            report["artifact_errors"].append("manifest.json: species is not species1 or species2")
        else:
            add("manifest.species", True, {"species": manifest_species})
        raw_script = manifest.get("script")
        if isinstance(raw_script, str) and raw_script.strip():
            script_rel = raw_script.strip()
        else:
            add("manifest.script_field", True, {"defaulted_to": "evaluate.py"})

    report["required_artifacts"] = [
        "manifest.json",
        script_rel,
        "output.json",
        "gate_result.json",
        "README.md",
    ] + (["submission.json"] if require_submission else [])
    report["script_path"] = script_rel
    script_path = (root / script_rel)

    if not script_path.is_file():
        add(
            "artifact.evaluator.exists",
            False,
            {"script": script_rel, "evaluate_py_exists": (root / "evaluate.py").is_file()},
            "MISSING_ARTIFACT",
        )
        report["missing_required"].append(script_rel)
    else:
        add("artifact.evaluator.exists", True, {"script": script_rel})

    readme_path = root / "README.md"
    readme_text: str | None = None
    if not readme_path.is_file():
        add("artifact.README.exists", False, {"file": "README.md"}, "MISSING_ARTIFACT")
        report["missing_required"].append("README.md")
    else:
        try:
            readme_text = readme_path.read_text(encoding="utf-8")
            add("artifact.README.exists", True, {"file": "README.md"})
        except Exception as exc:  # noqa: BLE001
            add("artifact.README.exists", False, {"error": f"{type(exc).__name__}: {exc}"}, "MISSING_ARTIFACT")
            report["missing_required"].append("README.md")
            report["artifact_errors"].append(f"README.md: {type(exc).__name__}: {exc}")

    # ---- submission.json Evidence Contract fields --------------------------
    if isinstance(submission, dict):
        missing_fields = [f for f in REQUIRED_SUBMISSION_FIELDS if f not in submission]
        type_issues: list[str] = []
        for field in ("scripts", "outputs", "files"):
            value = submission.get(field, [])
            if not isinstance(value, list) or not all(isinstance(x, str) for x in value):
                type_issues.append(f"{field} is not a list of strings")
        for field in ("agent", "pod", "subteam", "claim", "status", "falsifier"):
            value = submission.get(field)
            if not (isinstance(value, str) and value.strip()):
                type_issues.append(f"{field} is not a non-empty string")
        if not isinstance(submission.get("closed_bucket_check"), dict):
            type_issues.append("closed_bucket_check is not an object")
        if not isinstance(submission.get("is_candidate"), bool):
            type_issues.append("is_candidate is not a boolean")
        if not isinstance(submission.get("gate_passed"), bool):
            type_issues.append("gate_passed is not a boolean")
        add(
            "submission.required_fields",
            not missing_fields and not type_issues,
            {"missing": missing_fields, "type_issues": type_issues},
            "MISSING_ARTIFACT",
        )
        flags["submission_status"] = submission.get("status")
        flags["submission_status_allowed"] = submission.get("status") in ALLOWED_SUBMISSION_STATUS
        flags["submission_is_candidate"] = submission.get("is_candidate")
        flags["submission_gate_passed_claim"] = submission.get("gate_passed")
    elif isinstance(submission, dict) and not require_submission:
        pass
    elif require_submission and submission is not None:
        add("submission.required_fields", False, {"error": "submission.json is not an object"}, "MISSING_ARTIFACT")

    # ---- SHA-256 of every artifact -----------------------------------------
    artifacts: dict[str, Path | None] = {
        "manifest.json": root / "manifest.json" if (root / "manifest.json").is_file() else None,
        "script": script_path if script_path.is_file() else None,
        "output.json": root / "output.json" if (root / "output.json").is_file() else None,
        "gate_result.json": root / "gate_result.json" if (root / "gate_result.json").is_file() else None,
        "README.md": readme_path if readme_path.is_file() else None,
        "submission.json": root / "submission.json" if (root / "submission.json").is_file() else None,
    }
    for name, path in artifacts.items():
        if path is None:
            report["files"][name] = {"exists": False}
            continue
        try:
            digest = sha256_file(path)
            report["files"][name] = {
                "exists": True,
                "sha256": digest,
                "bytes": path.stat().st_size,
            }
            report["sha256"][name] = digest
        except Exception as exc:  # noqa: BLE001
            report["files"][name] = {"exists": True, "error": f"{type(exc).__name__}: {exc}"}
    if "script" in report["sha256"]:
        add(
            "sha256.script_recorded",
            True,
            {"script": script_rel, "sha256": report["sha256"]["script"]},
            None,
        )

    # core artifacts must be usable to continue with semantic checks
    core_ok = (
        isinstance(manifest, dict)
        and candidate_id is not None
        and manifest_species is not None
        and isinstance(output, dict)
        and isinstance(gate, dict)
        and script_path.is_file()
    )
    if not core_ok:
        return finish()

    # ---- references from manifest.json / submission.json -------------------
    checked_refs: list[dict] = []
    seen_refs: set[tuple[str, str, str]] = set()
    sources = [("manifest", manifest)]
    if isinstance(submission, dict):
        sources.append(("submission", submission))
    for source_name, data in sources:
        for field in REFERENCE_FIELDS[source_name]:
            if field not in data:
                continue
            kind = (
                "witness_or_certificate"
                if ("witness" in field or "certificate" in field)
                else "declared_file"
            )
            for ref in _iter_path_strings(data[field], root):
                key = (source_name, field, ref)
                if key in seen_refs:
                    continue
                seen_refs.add(key)
                target = root / ref
                exists = target.exists()
                entry = {
                    "source": source_name,
                    "field": field,
                    "ref": ref,
                    "kind": kind,
                    "exists": bool(exists),
                    "is_file": bool(target.is_file()),
                }
                if target.is_file():
                    entry["sha256"] = sha256_file(target)
                    report["files"][f"referenced:{ref}"] = {
                        "exists": True,
                        "sha256": entry["sha256"],
                        "bytes": target.stat().st_size,
                    }
                checked_refs.append(entry)
    report["references"]["checked"] = checked_refs
    missing_refs = [r for r in checked_refs if not r["exists"]]
    add(
        "references.exist",
        not missing_refs,
        {
            "checked": len(checked_refs),
            "missing": [
                {"source": r["source"], "field": r["field"], "ref": r["ref"]}
                for r in missing_refs
            ],
        },
        "MISSING_ARTIFACT",
    )

    # ---- hashes recorded in manifest.json / submission.json ----------------
    hash_entries: list[dict] = []
    hash_failures_mismatch: list[str] = []
    hash_failures_missing: list[str] = []

    def check_hash(source_name: str, label: str, target: Path, recorded: object) -> None:
        normalized = _normalise_digest(recorded)
        exists = target.is_file()
        actual = sha256_file(target) if exists else None
        ok = bool(exists) and normalized is not None and normalized == actual
        detail = {
            "source": source_name,
            "label": label,
            "recorded": recorded,
            "normalized": normalized,
            "actual": actual,
            "exists": bool(exists),
            "ok": ok,
        }
        hash_entries.append(detail)
        if not ok:
            if not exists:
                hash_failures_missing.append(f"{source_name}:{label}")
            else:
                hash_failures_mismatch.append(f"{source_name}:{label}")
        cid = f"hashes.{source_name}.{label}"
        if not exists:
            add(cid, False, detail, "MISSING_ARTIFACT")
        elif normalized is None or normalized != actual:
            add(cid, False, detail, "STALE_OUTPUT")
        else:
            add(cid, True, {"sha256": actual})

    for source_name, data in sources:
        if "hashes" in data and data.get("hashes") is not None:
            hash_map = data.get("hashes")
            if not isinstance(hash_map, dict):
                add(f"hashes.{source_name}.field", False, {"hashes": hash_map}, "STALE_OUTPUT")
            else:
                report["hashes_recorded"][source_name] = hash_map
                for ref, recorded in hash_map.items():
                    if not isinstance(ref, str) or not ref.strip():
                        add(f"hashes.{source_name}.<invalid-ref>", False, {"ref": ref}, "STALE_OUTPUT")
                        continue
                    check_hash(source_name, ref.strip(), root / ref.strip(), recorded)
        for key, target_path, label in (
            ("script_sha256", script_path, "script_sha256"),
            ("output_sha256", root / "output.json", "output_sha256"),
            ("manifest_sha256", root / "manifest.json", "manifest_sha256"),
        ):
            if key in data and data.get(key) is not None:
                report["hashes_recorded"].setdefault(source_name, {})[key] = data.get(key)
                check_hash(source_name, label, target_path, data.get(key))
    if not hash_entries:
        add(
            "hashes.optional",
            True,
            {"hashes_fields_present": False, "note": "no hashes field present; SHA-256 recorded by audit"},
            None,
        )
    else:
        add(
            "hashes.all_match",
            not hash_failures_mismatch and not hash_failures_missing,
            {
                "entries": len(hash_entries),
                "mismatches": hash_failures_mismatch,
                "missing": hash_failures_missing,
            },
            "STALE_OUTPUT" if (hash_failures_mismatch or hash_failures_missing) else None,
        )

    # ---- fresh evaluator reruns --------------------------------------------
    fresh: dict | None = None
    fresh_eq: bool | None = None
    fresh_meta = report["fresh"]
    fresh_meta["command"] = ["python3", "-B", "-W", "error", script_rel]
    fresh_meta["cwd"] = "script.parent"
    fresh_meta["timeout_seconds"] = timeout

    first = run_evaluator(script_path, timeout=timeout, python_bin=python_bin)
    fresh_meta["runs"].append(_public_run(first))
    add(
        "fresh.evaluator_exit_zero",
        first["exit_code"] == 0 and not first["timed_out"],
        {"exit_code": first["exit_code"], "timed_out": first["timed_out"], "stderr": first["stderr_excerpt"]},
        "EVALUATOR_ERROR",
    )
    add(
        "fresh.within_60_seconds",
        (not first["timed_out"]) and first["runtime_seconds"] <= 60.0,
        {"runtime_seconds": first["runtime_seconds"], "limit": 60.0},
        "EVALUATOR_ERROR",
    )
    add(
        "fresh.stdout_is_json_object",
        isinstance(first["parsed"], dict),
        {"json_error": first["json_error"]},
        "EVALUATOR_ERROR",
    )

    if first["ok"]:
        fresh = first["parsed"]
        assert isinstance(fresh, dict)
        second = run_evaluator(script_path, timeout=timeout, python_bin=python_bin)
        fresh_meta["runs"].append(_public_run(second))
        add(
            "fresh.second_run_exit_zero",
            second["exit_code"] == 0 and not second["timed_out"],
            {"exit_code": second["exit_code"], "timed_out": second["timed_out"], "stderr": second["stderr_excerpt"]},
            "EVALUATOR_ERROR",
        )
        add(
            "fresh.second_run_json_object",
            isinstance(second["parsed"], dict),
            {"json_error": second["json_error"]},
            "EVALUATOR_ERROR",
        )
        if second["ok"]:
            assert isinstance(second["parsed"], dict)
            deterministic = json_equal(fresh, second["parsed"])
            fresh_meta["deterministic"] = deterministic
            add(
                "fresh.deterministic_output",
                deterministic,
                {"note": "two fresh runs must produce JSON-equal output"},
                "NONDETERMINISTIC",
            )
            fresh_eq = json_equal(fresh, output)
            fresh_meta["equals_captured"] = fresh_eq
            add(
                "fresh.equals_captured_output",
                fresh_eq,
                {"fresh_stdout_sha256": fresh_meta["runs"][0]["stdout_sha256"]},
                "STALE_OUTPUT",
            )
        else:
            fresh_meta["deterministic"] = False
    else:
        fresh_meta["deterministic"] = None
        fresh_meta["equals_captured"] = None

    # ---- gate_result.json internal consistency -----------------------------
    gate_checks = gate.get("checks")
    checks_is_list = isinstance(gate_checks, list) and len(gate_checks) > 0
    gate_failed_ids: list[str] = []
    if isinstance(gate_checks, list):
        for idx, item in enumerate(gate_checks):
            if not isinstance(item, dict):
                gate_failed_ids.append(f"<malformed-check:{idx}>")
            elif item.get("passed") is not True:
                gate_failed_ids.append(str(item.get("id", f"<no-id:{idx}>")))
    all_gate_checks_passed = checks_is_list and not gate_failed_ids
    fc = gate.get("failed_checks")
    fc_is_list = isinstance(fc, list)
    fc_ids = [str(x) for x in fc] if fc_is_list else None
    claimed_passed = gate.get("passed")
    claimed_true = claimed_passed is True
    claimed_false = claimed_passed is False
    claim_category = "GATE_RESULT_FORGED" if claimed_true else "GATE_FAILED"

    add(
        "gate.passed_is_boolean",
        claimed_true or claimed_false,
        {"passed": claimed_passed},
        "GATE_RESULT_FORGED",
    )
    add(
        "gate.passed_true",
        claimed_true,
        {"passed": claimed_passed},
        claim_category if (claimed_true or claimed_false) else "GATE_RESULT_FORGED",
    )
    add(
        "gate.checks_nonempty",
        checks_is_list,
        {"count": len(gate_checks) if isinstance(gate_checks, list) else None},
        claim_category if (claimed_true or claimed_false) else "GATE_RESULT_FORGED",
    )
    add(
        "gate.every_check_passed",
        all_gate_checks_passed,
        {"failed_check_ids": gate_failed_ids, "count": len(gate_checks) if isinstance(gate_checks, list) else None},
        claim_category if (claimed_true or claimed_false) else "GATE_RESULT_FORGED",
    )
    add(
        "gate.failed_checks_empty",
        fc_is_list and len(fc_ids or []) == 0,
        {"failed_checks": fc},
        claim_category if (claimed_true or claimed_false) else "GATE_RESULT_FORGED",
    )
    add(
        "gate.failed_checks_match_checks",
        fc_is_list and set(fc_ids or []) == set(gate_failed_ids),
        {"failed_checks": fc_ids, "failed_check_objects": gate_failed_ids},
        "GATE_RESULT_FORGED",
    )
    expected_passed = all_gate_checks_passed and fc_is_list and len(fc_ids or []) == 0
    add(
        "gate.passed_consistent_with_checks",
        (claimed_true and expected_passed) or (claimed_false and not expected_passed),
        {"passed": claimed_passed, "all_checks_passed": all_gate_checks_passed, "failed_checks": fc_ids},
        "GATE_RESULT_FORGED",
    )
    add(
        "gate.candidate_id_equals_manifest",
        gate.get("candidate_id") == candidate_id,
        {"gate_candidate_id": gate.get("candidate_id"), "manifest_candidate_id": candidate_id},
        "GATE_RESULT_FORGED",
    )
    if "species" in gate:
        add(
            "gate.species_matches_manifest",
            _normalise_species(gate.get("species")) == manifest_species,
            {"gate_species": gate.get("species"), "manifest_species": manifest_species},
            "GATE_RESULT_FORGED",
        )
    add(
        "gate.error_absent",
        not gate.get("error"),
        {"error": gate.get("error")},
        claim_category if (claimed_true or claimed_false) else "GATE_RESULT_FORGED",
    )

    out_cid = output.get("candidate_id")
    add(
        "output.candidate_id_absent_or_equals_manifest",
        out_cid is None or out_cid == candidate_id,
        {"output_candidate_id": out_cid, "manifest_candidate_id": candidate_id},
        "GATE_RESULT_FORGED" if claimed_true else "GATE_FAILED",
    )
    add(
        "output.species_matches_manifest",
        _normalise_species(output.get("species")) == manifest_species,
        {"output_species": output.get("species"), "manifest_species": manifest_species},
        "GATE_RESULT_FORGED" if claimed_true else "GATE_FAILED",
    )

    if "raw_output" not in gate:
        add("gate.raw_output_present", False, {}, "GATE_RESULT_FORGED")
    else:
        add("gate.raw_output_present", True)
        raw_matches_captured = json_equal(gate.get("raw_output"), output)
        raw_category = "STALE_OUTPUT" if (fresh is not None and fresh_eq is False) else "GATE_RESULT_FORGED"
        add(
            "gate.raw_output_json_equals_captured_output",
            raw_matches_captured,
            {
                "raw_output_present": True,
                "equals_captured": raw_matches_captured,
                "equals_fresh": (json_equal(gate.get("raw_output"), fresh) if fresh is not None else None),
            },
            raw_category,
        )

    if isinstance(gate.get("manifest"), str) and gate.get("manifest"):
        try:
            matches = Path(gate["manifest"]).resolve() == (root / "manifest.json").resolve()
        except Exception:  # noqa: BLE001 - path may be malformed
            matches = False
        report["gate"]["manifest_path_matches"] = matches
        flags["gate_manifest_path_matches"] = matches
        flags["gate_manifest_path_note"] = (
            "advisory only: a moved/copied candidate directory changes this path; "
            "it is not by itself proof of forgery"
        )

    # ---- independent re-derivation of the gate inequalities ----------------
    independent = independent_gate_check(manifest, fresh if fresh is not None else output)
    report["independent_gate"] = independent
    independent_target = "fresh" if fresh is not None else "captured"
    independent_category: str | None = None
    if not independent["ok"]:
        if claimed_true and (fresh is None or fresh_eq):
            independent_category = "GATE_RESULT_FORGED"
        elif claimed_false:
            independent_category = "GATE_FAILED"
        else:
            independent_category = "STALE_OUTPUT"
    add(
        "gate.independent_inequalities",
        independent["ok"],
        {"target": independent_target, "failures": independent["failures"]},
        independent_category,
    )
    if fresh is not None and fresh_eq is True and (claimed_true or claimed_false):
        claim_matches_independent = claimed_true == independent["ok"]
        add(
            "gate.claim_matches_independent_inequalities",
            claim_matches_independent,
            {"gate_passed": claimed_passed, "independent_ok": independent["ok"]},
            "GATE_RESULT_FORGED" if claimed_true else "GATE_FAILED",
        )

    report["gate"].update(
        {
            "passed": claimed_passed,
            "failed_checks": fc,
            "candidate_id": gate.get("candidate_id"),
            "num_checks": len(gate_checks) if isinstance(gate_checks, list) else None,
            "every_check_passed": all_gate_checks_passed,
            "failed_check_ids": gate_failed_ids,
            "raw_output_equals_captured": json_equal(gate.get("raw_output"), output)
            if "raw_output" in gate
            else None,
            "expected_passed_from_own_checks": expected_passed,
        }
    )

    # ---- README headline numbers -------------------------------------------
    readme_info: dict = {"present": readme_text is not None}
    if readme_text is not None:
        tokens = _NUMERAL_RE.findall(readme_text)
        has_numerals = len(tokens) > 0
        headline = _extract_headline_values(output)
        matched: list[dict] = []
        missing_headline: list[dict] = []
        for item in headline:
            hit_token = None
            for token in tokens:
                if _readme_token_matches(token, item["value"]):
                    hit_token = token
                    break
            if hit_token is not None:
                matched.append({"key": item["key"], "value": item["value"], "token": hit_token})
            else:
                missing_headline.append(item)
        required_matches = max(1, (len(headline) + 1) // 2) if headline else 1
        headline_ok = bool(headline) and len(matched) >= required_matches
        readme_info.update(
            {
                "has_numerals": has_numerals,
                "numeral_count": len(tokens),
                "numerals": tokens[:120],
                "headline_values": headline,
                "headline_matched": matched,
                "headline_missing": missing_headline,
                "required_matches": required_matches,
                "headline_ok": headline_ok,
                "all_headline_values_matched": bool(headline) and not missing_headline,
            }
        )
        add(
            "readme.has_numerals",
            has_numerals,
            {"numeral_count": len(tokens)},
            "PROSE_ONLY",
        )
        if has_numerals:
            add(
                "readme.mentions_headline_numbers",
                headline_ok,
                {
                    "matched": len(matched),
                    "required": required_matches,
                    "total_headline_values": len(headline),
                    "missing_keys": [item["key"] for item in missing_headline],
                },
                "STALE_OUTPUT" if not headline_ok else None,
            )
        else:
            add(
                "readme.mentions_headline_numbers",
                False,
                {"matched": 0, "required": required_matches, "reason": "no numerals found in README.md"},
                "PROSE_ONLY",
            )
        flags["readme_all_headline_values_matched"] = readme_info["all_headline_values_matched"]
    report["readme"] = readme_info

    return finish()


# --------------------------------------------------------------------------- #
# selftest fixtures
# --------------------------------------------------------------------------- #
def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _find_gate_verifier(start: str | os.PathLike | None = None) -> Path | None:
    p = Path(start).resolve() if start is not None else Path(__file__).resolve()
    if p.is_file():
        p = p.parent
    for parent in [p, *p.parents]:
        candidate = parent / "checks" / "verify_candidate.py"
        if candidate.is_file():
            return candidate
    return None


def _species2_values(c7: float = 3.29) -> dict[str, float]:
    cbar = 7.0 / c7
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": math.sqrt(5.0),
        "C7": c7,
        "Cbar7": cbar,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar,
    }


def _species1_values() -> dict[str, float]:
    return {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}


def _evaluator_source(species: str, values: dict, candidate_id: str | None = None) -> str:
    payload = {
        "species": species,
        "values": values,
    }
    if species == "species1":
        payload["metric_name"] = "selftest_margin"
        payload["direction"] = "higher_is_better"
    if candidate_id is not None:
        payload["candidate_id"] = candidate_id
    lines = [
        "import json",
        f"payload = json.loads({json.dumps(payload)!r})",
        "print(json.dumps(payload))",
        "",
    ]
    return "\n".join(lines)


def _nondeterministic_evaluator_source(values: dict, candidate_id: str | None = None) -> str:
    payload = {"species": "species2", "values": values}
    if candidate_id is not None:
        payload["candidate_id"] = candidate_id
    lines = [
        "import json",
        "import time",
        f"payload = json.loads({json.dumps(payload)!r})",
        "_t = time.time_ns()",
        "payload['values']['C7'] = payload['values']['C7'] + (_t % 1000000) * 1e-12",
        "payload['values']['C7_sq'] = payload['values']['C7'] * payload['values']['C7']",
        "print(json.dumps(payload))",
        "",
    ]
    return "\n".join(lines)


def _manifest(cid: str, species: str, script: str = "evaluate.py", **extra: object) -> dict:
    data = {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic selftest claim used only to exercise evidence_audit; no mathematical result.",
        "definitions": (
            "Synthetic selftest table generated from the COMMON_BRIEF gate specification; "
            "this is a test fixture, not a research candidate."
        ),
        "script": script,
        "source": {"pod": "pod6_redteam", "agent": "p6-w12"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": (
                "Synthetic fixture only; it exercises evidence consistency, not an open-bucket mathematical claim."
            ),
            "prior_art_queries": ["evidence_audit.py selftest fixture"],
        },
    }
    data.update(extra)
    return data


def _submission() -> dict:
    return {
        "agent": "p6-w12",
        "pod": "pod6_redteam",
        "subteam": "redteam",
        "claim": "Synthetic selftest candidate for evidence_audit.py; not a mathematical claim.",
        "status": "conjecture",
        "is_candidate": True,
        "gate_passed": True,
        "scripts": ["evaluate.py"],
        "outputs": ["output.json"],
        "files": ["README.md", "manifest.json", "output.json", "gate_result.json", "submission.json"],
        "falsifier": "Audit this directory with evidence_audit.py; any non-VERIFIED_FRESH status refutes the fixture.",
        "closed_bucket_check": {
            "closest_buckets": [1],
            "why_not_closed": "Synthetic selftest fixture, not a candidate proposal for any open bucket.",
        },
    }


def _readme_for_values(values: dict, cid: str) -> str:
    lines = [
        f"# Selftest candidate {cid}",
        "",
        "Synthetic-only fixture for evidence_audit.py; this is not a mathematical claim.",
        "",
        "Headline numbers from captured output.json:",
        "",
    ]
    for key, value in values.items():
        lines.append(f"- {key} = {value!r}")
    lines += [
        "",
        "What is proved: nothing (synthetic fixture).",
        "What is only numerical: every value listed above.",
        "What was killed: nothing.",
        "",
    ]
    return "\n".join(lines)


def _run_subprocess_capture(args: list[str], cwd: Path, timeout: float = 120.0) -> dict:
    started = time.monotonic()
    proc = subprocess.run(
        args,
        cwd=str(cwd),
        env=_clean_env(),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    return {
        "exit_code": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "runtime_seconds": round(time.monotonic() - started, 6),
    }


def _build_fixture(
    case_dir: Path,
    *,
    cid: str,
    species: str = "species2",
    values: dict | None = None,
    evaluator_source: str | None = None,
    readme_text: str | None = None,
    with_witness: bool = True,
    gate_verifier: Path | None = None,
) -> Path:
    case_dir.mkdir(parents=True, exist_ok=True)
    if values is None:
        values = _species2_values() if species == "species2" else _species1_values()
    if evaluator_source is None:
        evaluator_source = _evaluator_source(species, values, candidate_id=cid)
    _write_text(case_dir / "evaluate.py", evaluator_source)
    manifest_extra: dict[str, object] = {}
    if with_witness:
        witness_payload = {
            "fixture": cid,
            "note": "synthetic selftest witness; not a mathematical certificate",
        }
        _write_text(
            case_dir / "witness.json",
            json.dumps(witness_payload, indent=2, sort_keys=True) + "\n",
        )
        manifest_extra["witness"] = "witness.json"
    manifest = _manifest(cid, species, "evaluate.py", **manifest_extra)
    manifest["script_sha256"] = sha256_file(case_dir / "evaluate.py")
    _write_text(
        case_dir / "manifest.json",
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
    )
    capture = _run_subprocess_capture(
        [_python3(), "-B", "-W", "error", "evaluate.py"], cwd=case_dir, timeout=60.0
    )
    _write_text(case_dir / "output.json", capture["stdout"])
    submission = _submission()
    if with_witness:
        submission["hashes"] = {
            "witness.json": sha256_file(case_dir / "witness.json"),
            "evaluate.py": sha256_file(case_dir / "evaluate.py"),
            "output.json": sha256_file(case_dir / "output.json"),
        }
    _write_text(
        case_dir / "submission.json",
        json.dumps(submission, indent=2, sort_keys=True) + "\n",
    )
    if readme_text is None:
        readme_text = _readme_for_values(values, cid)
    _write_text(case_dir / "README.md", readme_text)
    if gate_verifier is not None:
        proc = _run_subprocess_capture(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(gate_verifier),
                "--manifest",
                str(case_dir / "manifest.json"),
                "--json-out",
                str(case_dir / "gate_result.json"),
            ],
            cwd=case_dir,
            timeout=120.0,
        )
        if not (case_dir / "gate_result.json").is_file():
            raise RuntimeError(
                "shared verifier did not write gate_result.json: "
                f"exit={proc['exit_code']} stderr={proc['stderr'][:300]}"
            )
    return case_dir


def _tamper_gate(case_dir: Path, mutate) -> None:
    gate_path = case_dir / "gate_result.json"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    mutate(gate)
    gate_path.write_text(json.dumps(gate, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _selftest_cases() -> list[tuple[str, str, list[str]]]:
    """Return (case_name, expected_status, notes)."""
    return [
        ("valid_species2_candidate", "VERIFIED_FRESH", ["required class 1"]),
        ("stale_output_output_json_edited", "STALE_OUTPUT", ["required class 2"]),
        ("forged_gate_result_passed_true_with_failed_check", "GATE_RESULT_FORGED", ["required class 3"]),
        ("missing_readme", "MISSING_ARTIFACT", ["required class 4"]),
        ("readme_only_prose_directory", "PROSE_ONLY", ["required class 5"]),
        ("nondeterministic_evaluator", "NONDETERMINISTIC", ["required class 6"]),
        ("evaluator_raising", "EVALUATOR_ERROR", ["required class 7"]),
        ("valid_species1_candidate", "VERIFIED_FRESH", ["Species 1 positive control"]),
        ("honest_gate_failure", "GATE_FAILED", ["non-admissible honest fail record"]),
        ("forged_claim_pass_on_failing_values", "GATE_RESULT_FORGED", ["independent inequality recheck"]),
        ("forged_raw_output", "GATE_RESULT_FORGED", ["raw_output edited"]),
        ("forged_gate_candidate_id", "GATE_RESULT_FORGED", ["candidate_id mismatch"]),
        ("missing_submission", "MISSING_ARTIFACT", ["submission.json absent"]),
        ("missing_evaluator", "MISSING_ARTIFACT", ["evaluate.py absent"]),
        ("missing_output_json", "MISSING_ARTIFACT", ["output.json absent"]),
        ("missing_gate_result", "MISSING_ARTIFACT", ["gate_result.json absent"]),
        ("missing_witness", "MISSING_ARTIFACT", ["referenced witness absent"]),
        ("hash_mismatch_witness_edited", "STALE_OUTPUT", ["hashes field mismatch"]),
        ("readme_without_numerals", "PROSE_ONLY", ["prose-only README"]),
        ("readme_stale_numbers", "STALE_OUTPUT", ["README headline mismatch"]),
    ]


def run_selftest(gate_verifier: str | os.PathLike | None = None) -> dict:
    """Build synthetic candidate directories in tempfiles and audit every class."""
    verifier = Path(gate_verifier).resolve() if gate_verifier is not None else _find_gate_verifier()
    if verifier is None or not verifier.is_file():
        raise RuntimeError("cannot locate checks/verify_candidate.py for selftest fixtures")

    cases_out: list[dict] = []

    def register(name: str, expected: str, build, notes: list[str] | None = None) -> None:
        with tempfile.TemporaryDirectory(prefix="p6w12_evidence_audit_") as tmp:
            root = Path(tmp)
            case_dir = build(root)
            report = audit_candidate(case_dir)
        actual = report["status"]
        cases_out.append(
            {
                "name": name,
                "expected_status": expected,
                "actual_status": actual,
                "passed": actual == expected,
                "failed_checks": report["failed_checks"],
                "notes": notes or [],
            }
        )

    # 1. valid species2 candidate (uses the real shared verifier as a black box)
    register(
        "valid_species2_candidate",
        "VERIFIED_FRESH",
        lambda root: _build_fixture(
            root / "valid_species2",
            cid="P6W12-ST-VALID-S2",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        ),
        ["required class 1"],
    )

    # 2. stale output: output.json edited after the gate ran
    def build_stale_output(root: Path) -> Path:
        case = _build_fixture(
            root / "stale_output",
            cid="P6W12-ST-STALE",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        out_path = case / "output.json"
        captured = json.loads(out_path.read_text(encoding="utf-8"))
        captured["values"]["C7"] = 3.25
        captured["values"]["C7_sq"] = 3.25 * 3.25
        out_path.write_text(json.dumps(captured, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return case

    register(
        "stale_output_output_json_edited",
        "STALE_OUTPUT",
        build_stale_output,
        ["required class 2"],
    )

    # 3. forged gate_result: passed=true while one check has passed=false
    def build_forged_check(root: Path) -> Path:
        case = _build_fixture(
            root / "forged_check",
            cid="P6W12-ST-FORGED-CHECK",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )

        def mutate(gate: dict) -> None:
            gate["passed"] = True
            gate["failed_checks"] = []
            for item in gate["checks"]:
                item["passed"] = True
            gate["checks"][-1]["passed"] = False

        _tamper_gate(case, mutate)
        return case

    register(
        "forged_gate_result_passed_true_with_failed_check",
        "GATE_RESULT_FORGED",
        build_forged_check,
        ["required class 3"],
    )

    # 4. missing README
    def build_missing_readme(root: Path) -> Path:
        case = _build_fixture(
            root / "missing_readme",
            cid="P6W12-ST-NO-README",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        (case / "README.md").unlink()
        return case

    register("missing_readme", "MISSING_ARTIFACT", build_missing_readme, ["required class 4"])

    # 5. README-only prose directory
    def build_prose_only(root: Path) -> Path:
        case = root / "readme_only_prose"
        case.mkdir(parents=True, exist_ok=True)
        _write_text(
            case / "README.md",
            "# A prose idea\n\nThis directory contains only a prose description of an idea. "
            "There is no runnable evaluator, no captured output, and no gate record here.\n",
        )
        return case

    register("readme_only_prose_directory", "PROSE_ONLY", build_prose_only, ["required class 5"])

    # 6. nondeterministic evaluator
    def build_nondet(root: Path) -> Path:
        values = _species2_values()
        return _build_fixture(
            root / "nondeterministic",
            cid="P6W12-ST-NONDET",
            species="species2",
            values=values,
            evaluator_source=_nondeterministic_evaluator_source(values, "P6W12-ST-NONDET"),
            gate_verifier=verifier,
        )

    register("nondeterministic_evaluator", "NONDETERMINISTIC", build_nondet, ["required class 6"])

    # 7. evaluator raising on rerun (valid artifacts from before the regression)
    def build_raising(root: Path) -> Path:
        case = _build_fixture(
            root / "evaluator_raising",
            cid="P6W12-ST-RAISES",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        _write_text(case / "evaluate.py", "raise RuntimeError('selftest evaluator failure')\n")
        return case

    register("evaluator_raising", "EVALUATOR_ERROR", build_raising, ["required class 7"])

    # extra: valid species1 candidate
    register(
        "valid_species1_candidate",
        "VERIFIED_FRESH",
        lambda root: _build_fixture(
            root / "valid_species1",
            cid="P6W12-ST-VALID-S1",
            species="species1",
            values=_species1_values(),
            gate_verifier=verifier,
        ),
        ["Species 1 positive control"],
    )

    # extra: honest gate failure (C5 below sqrt(5))
    def build_gate_fail(root: Path) -> Path:
        values = _species2_values()
        values["C5"] = 2.2
        values["C5_sq"] = 4.84
        return _build_fixture(
            root / "gate_failure",
            cid="P6W12-ST-FAIL",
            species="species2",
            values=values,
            gate_verifier=verifier,
        )

    register("honest_gate_failure", "GATE_FAILED", build_gate_fail)

    # extra: forged claim of a pass on values that fail the inequalities
    def build_forged_pass_on_fail(root: Path) -> Path:
        values = _species2_values(c7=3.40)
        case = _build_fixture(
            root / "forged_pass_on_fail",
            cid="P6W12-ST-FAILED-FORGED",
            species="species2",
            values=values,
            gate_verifier=verifier,
        )

        def mutate(gate: dict) -> None:
            gate["passed"] = True
            gate["failed_checks"] = []
            for item in gate["checks"]:
                item["passed"] = True

        _tamper_gate(case, mutate)
        return case

    register("forged_claim_pass_on_failing_values", "GATE_RESULT_FORGED", build_forged_pass_on_fail)

    # extra: raw_output edited inside gate_result
    def build_forged_raw(root: Path) -> Path:
        case = _build_fixture(
            root / "forged_raw",
            cid="P6W12-ST-RAW",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )

        def mutate(gate: dict) -> None:
            gate["raw_output"]["values"]["C7"] = 3.299

        _tamper_gate(case, mutate)
        return case

    register("forged_raw_output", "GATE_RESULT_FORGED", build_forged_raw)

    # extra: gate candidate_id tampered
    def build_forged_cid(root: Path) -> Path:
        case = _build_fixture(
            root / "forged_cid",
            cid="P6W12-ST-CID",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )

        def mutate(gate: dict) -> None:
            gate["candidate_id"] = "SOMEONE-ELSES-CANDIDATE"

        _tamper_gate(case, mutate)
        return case

    register("forged_gate_candidate_id", "GATE_RESULT_FORGED", build_forged_cid)

    # extras: missing artifacts
    def _valid_then(root: Path, sub: str, cid: str, action) -> Path:
        case = _build_fixture(
            root / sub,
            cid=cid,
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        action(case)
        return case

    register(
        "missing_submission",
        "MISSING_ARTIFACT",
        lambda root: _valid_then(root, "missing_submission", "P6W12-ST-NO-SUB", lambda c: (c / "submission.json").unlink()),
    )
    register(
        "missing_evaluator",
        "MISSING_ARTIFACT",
        lambda root: _valid_then(root, "missing_evaluator", "P6W12-ST-NO-EVAL", lambda c: (c / "evaluate.py").unlink()),
    )
    register(
        "missing_output_json",
        "MISSING_ARTIFACT",
        lambda root: _valid_then(root, "missing_output", "P6W12-ST-NO-OUT", lambda c: (c / "output.json").unlink()),
    )
    register(
        "missing_gate_result",
        "MISSING_ARTIFACT",
        lambda root: _valid_then(root, "missing_gate", "P6W12-ST-NO-GATE", lambda c: (c / "gate_result.json").unlink()),
    )
    register(
        "missing_witness",
        "MISSING_ARTIFACT",
        lambda root: _valid_then(root, "missing_witness", "P6W12-ST-NO-WIT", lambda c: (c / "witness.json").unlink()),
    )

    # extra: hash mismatch (witness edited after hashes were recorded)
    def build_hash_mismatch(root: Path) -> Path:
        case = _build_fixture(
            root / "hash_mismatch",
            cid="P6W12-ST-HASH",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        _write_text(case / "witness.json", '{"fixture": "edited after hashing"}\n')
        return case

    register("hash_mismatch_witness_edited", "STALE_OUTPUT", build_hash_mismatch)

    # extra: README without numerals
    def build_readme_no_numerals(root: Path) -> Path:
        case = _build_fixture(
            root / "readme_no_numerals",
            cid="P6W12-ST-PROSE-README",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        _write_text(
            case / "README.md",
            "# Prose only\n\nThis README is pure prose and quotes none of the headline values; "
            "it must be rejected as insufficient evidence.\n",
        )
        return case

    register("readme_without_numerals", "PROSE_ONLY", build_readme_no_numerals)

    # extra: README with numerals that do not match the captured headline values
    def build_readme_stale(root: Path) -> Path:
        case = _build_fixture(
            root / "readme_stale",
            cid="P6W12-ST-STALE-README",
            species="species2",
            values=_species2_values(),
            gate_verifier=verifier,
        )
        _write_text(
            case / "README.md",
            "# Stale README\n\nThis README cites unrelated figures: 0.123456 and 9.876543 only.\n",
        )
        return case

    register("readme_stale_numbers", "STALE_OUTPUT", build_readme_stale)

    expected_names = [name for name, _, _ in _selftest_cases()]
    actual_names = [c["name"] for c in cases_out]
    all_expected_present = sorted(expected_names) == sorted(actual_names)
    total = len(cases_out)
    passed = sum(1 for c in cases_out if c["passed"])
    return {
        "tool": TOOL,
        "audit_version": AUDIT_VERSION,
        "selftest": True,
        "python": sys.version.split()[0],
        "gate_verifier": str(verifier.name),
        "cases": cases_out,
        "summary": {
            "total": total,
            "passed": passed,
            "failed": total - passed,
            "all_passed": passed == total and all_expected_present,
            "all_expected_cases_present": all_expected_present,
            "required_classes": [
                "VERIFIED_FRESH",
                "STALE_OUTPUT",
                "GATE_RESULT_FORGED",
                "MISSING_ARTIFACT",
                "PROSE_ONLY",
                "NONDETERMINISTIC",
                "EVALUATOR_ERROR",
            ],
        },
    }


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Fake-certificate and stale-evidence detector for tournament candidates.",
    )
    parser.add_argument("candidate_dir", nargs="?", help="directory of a candidate submission")
    parser.add_argument("--timeout", type=float, default=60.0, help="fresh evaluator timeout in seconds")
    parser.add_argument("--json-out", type=Path, help="also write the JSON report to this path")
    parser.add_argument("--allow-missing-submission", action="store_true", help="do not require submission.json")
    parser.add_argument("--selftest", action="store_true", help="run the synthetic selftest suite")
    args = parser.parse_args(argv)

    if args.selftest:
        report = run_selftest()
        text = json.dumps(report, indent=2, sort_keys=True)
        if args.json_out:
            args.json_out.write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0 if report["summary"]["all_passed"] else 1

    if not args.candidate_dir:
        parser.error("candidate_dir is required unless --selftest is used")
    report = audit_candidate(
        args.candidate_dir,
        timeout=args.timeout,
        require_submission=not args.allow_missing_submission,
    )
    text = json.dumps(report, indent=2, sort_keys=True)
    if args.json_out:
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if report["status"] == "VERIFIED_FRESH" else 2


if __name__ == "__main__":
    raise SystemExit(main())
