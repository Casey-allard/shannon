#!/usr/bin/env python3
"""p6_w04 adversarial stress test of checks/verify_candidate.py and protected-path HEAD audit.

No candidate evaluators are imported; every check invokes verify_candidate.py
or protected_path_audit.py as a fresh CLI subprocess (or unit-tests pure-Python
comparison logic on synthetic temp files without running git commit).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

from protected_path_audit import audit_protected_paths, compare_tree_entries

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
VERIFY_SCRIPT = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py"
CHECKS_DIR = VERIFY_SCRIPT.parent
PROTECTED_AUDIT_SCRIPT = HERE / "protected_path_audit.py"


def _base_manifest(cid: str, species: str = "species2", script_name: str = "evaluate.py") -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic p6_w04 gate stress-test fixture; not a mathematical claim.",
        "definitions": "Synthetic table used exclusively to stress-test verify_candidate.py.",
        "script": script_name,
        "source": {"pod": "pod6_redteam", "agent": "p6_w04"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic stress-test fixture exercising verifier env, timeout, and exit codes.",
            "prior_art_queries": ["p6_w04 stress test fixture"],
        },
    }


def _good_species2_values(c7: float = 3.29) -> dict[str, float]:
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
        "C5": math.sqrt(5.0),
        "C7": c7,
        "Cbar7": c7c,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * c7c,
    }


def _write_case(root: Path, cid: str, manifest: dict, script_body: str, *, write_script: bool = True) -> tuple[Path, Path]:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    manifest_path = case / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    if write_script:
        (case / manifest["script"]).write_text(script_body, encoding="utf-8")
    return manifest_path, case / "gate_result.json"


def _run_verify_cli(
    args: list[str],
    *,
    env_override: dict[str, str] | None = None,
    wall_timeout: float = 90.0,
) -> tuple[subprocess.CompletedProcess[str], float]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_override:
        env.update(env_override)
    t0 = time.monotonic()
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFY_SCRIPT), *args],
        env=env,
        capture_output=True,
        text=True,
        timeout=wall_timeout,
        check=False,
    )
    elapsed = time.monotonic() - t0
    return proc, round(elapsed, 6)


def _load_json_safe(path: Path) -> dict | None:
    if not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except json.JSONDecodeError:
        return None


def _static_source_audit() -> dict:
    text = VERIFY_SCRIPT.read_text(encoding="utf-8")
    lines = text.splitlines()
    sha256 = hashlib.sha256(VERIFY_SCRIPT.read_bytes()).hexdigest()

    def find_lines(pattern: str) -> list[dict[str, object]]:
        rx = re.compile(pattern)
        return [{"line": i + 1, "text": ln.strip()} for i, ln in enumerate(lines) if rx.search(ln)]

    return {
        "path": str(VERIFY_SCRIPT.relative_to(REPO_ROOT)),
        "sha256": sha256,
        "line_count": len(lines),
        "gate_version_lines": find_lines(r"^GATE_VERSION\s*="),
        "cuda_env_lines": find_lines(r"CUDA_VISIBLE_DEVICES"),
        "bytecode_env_lines": find_lines(r"PYTHONDONTWRITEBYTECODE"),
        "subprocess_flags_lines": find_lines(r'"-B"|"-W"|"error"'),
        "timeout_lines": find_lines(r"timeout|60\.0"),
        "exit_code_lines": find_lines(r"\breturn\s+[0-9]+"),
        "selftest_env_override_present": bool(re.search(r"if args\.selftest:[\s\S]{0,300}env=", text)),
        "timeout_upper_clamp_present": bool(re.search(r"min\s*\([^)]*timeout[^)]*60", text)),
        "process_group_kill_present": bool(re.search(r"start_new_session|os\.killpg|preexec_fn", text)),
        "missing_manifest_writes_json_out": bool(re.search(r"not manifest_path\.is_file\(\):[\s\S]{0,200}json_out", text)),
    }


def _test_protected_audit_catches_tampering() -> dict:
    """Test compare_tree_entries on synthetic temp files without running git commit."""
    results: dict[str, bool] = {}
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        f_ok = root / "ok.txt"
        f_ok.write_bytes(b"clean\n")
        f_exec = root / "run.sh"
        f_exec.write_bytes(b"#!/bin/sh\necho hi\n")
        os.chmod(f_exec, 0o755)
        f_miss = root / "gone.txt"
        f_miss.write_bytes(b"temp\n")

        def blob_sha(data: bytes) -> str:
            return hashlib.sha1(f"blob {len(data)}\0".encode("ascii") + data).hexdigest()

        base_entries = [
            ("100644", blob_sha(b"clean\n"), "ok.txt"),
            ("100755", blob_sha(b"#!/bin/sh\necho hi\n"), "run.sh"),
            ("100644", blob_sha(b"temp\n"), "gone.txt"),
        ]
        # 1. Clean match
        r_clean = compare_tree_entries(root, base_entries, untracked=[])
        results["clean_passes"] = r_clean["passed"] is True and r_clean["matched_blob_count"] == 3

        # 2. Content modification (1 byte)
        f_ok.write_bytes(b"Clean\n")
        r_mod = compare_tree_entries(root, base_entries, untracked=[])
        results["byte_modification_caught"] = (
            r_mod["passed"] is False and len(r_mod["hash_mismatches"]) == 1 and r_mod["hash_mismatches"][0]["path"] == "ok.txt"
        )
        f_ok.write_bytes(b"clean\n")

        # 3. Missing file
        f_miss.unlink()
        r_miss = compare_tree_entries(root, base_entries, untracked=[])
        results["missing_file_caught"] = r_miss["passed"] is False and r_miss["missing"] == ["gone.txt"]
        f_miss.write_bytes(b"temp\n")

        # 4. Mode flip (100755 -> 100644)
        os.chmod(f_exec, 0o644)
        r_mode = compare_tree_entries(root, base_entries, untracked=[])
        results["mode_flip_caught"] = (
            r_mode["passed"] is False and len(r_mode["mode_mismatches"]) == 1 and r_mode["mode_mismatches"][0]["path"] == "run.sh"
        )
        os.chmod(f_exec, 0o755)

        # 5. Untracked file
        r_untracked = compare_tree_entries(root, base_entries, untracked=["extra.txt"])
        results["untracked_file_caught"] = r_untracked["passed"] is False and r_untracked["untracked"] == ["extra.txt"]

    return {
        "all_passed": all(results.values()),
        "checks": results,
    }


def _kill_pid_if_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    try:
        os.kill(pid, signal.SIGTERM)
        time.sleep(0.1)
        os.kill(pid, signal.SIGKILL)
    except OSError:
        pass
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-live-60s", action="store_true", help="skip the real 60-second default timeout test")
    parser.add_argument("--json-out", help="write full audit report JSON to this path")
    args = parser.parse_args(argv)

    checks: list[dict] = []
    findings: list[dict] = []

    def record(test_id: str, passed: bool, details: dict) -> None:
        checks.append({**details, "id": test_id, "passed": bool(passed)})

    static_audit = _static_source_audit()
    checks_pycache_before = (CHECKS_DIR / "__pycache__").exists()

    with tempfile.TemporaryDirectory(prefix="p6_w04_") as td:
        root = Path(td)

        # 1. Poisoned parent env overridden to CUDA="" and PYTHONDONTWRITEBYTECODE="1" + -B + -W error
        helper_dir = root / "env_override_test"
        helper_dir.mkdir(parents=True, exist_ok=True)
        (helper_dir / "helper_mod.py").write_text("VALUE = 42\n", encoding="utf-8")
        env_probe_script = f"""
import json, os, sys
from pathlib import Path
import helper_mod
pycache_exists = (Path(__file__).resolve().parent / "__pycache__").exists()
pyc_files = [str(p.name) for p in Path(__file__).resolve().parent.rglob("*.pyc")]
payload = {{
    "species": "species2",
    "values": {json.dumps(_good_species2_values())},
    "env_probe": {{
        "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES"),
        "PYTHONDONTWRITEBYTECODE": os.environ.get("PYTHONDONTWRITEBYTECODE"),
        "dont_write_bytecode_flag": sys.flags.dont_write_bytecode,
        "warnoptions": list(sys.warnoptions),
        "pycache_exists": pycache_exists,
        "pyc_files": pyc_files,
        "helper_value": helper_mod.VALUE,
    }},
}}
print(json.dumps(payload))
"""
        mp, jp = _write_case(root, "env_override_test", _base_manifest("env_override_test"), env_probe_script)
        proc, elapsed = _run_verify_cli(
            ["--manifest", str(mp), "--json-out", str(jp)],
            env_override={"CUDA_VISIBLE_DEVICES": "0,1", "PYTHONDONTWRITEBYTECODE": "0"},
        )
        res = _load_json_safe(jp) or {}
        probe = res.get("raw_output", {}).get("env_probe", {})
        ok = (
            proc.returncode == 0
            and res.get("passed") is True
            and probe.get("CUDA_VISIBLE_DEVICES") == ""
            and probe.get("PYTHONDONTWRITEBYTECODE") == "1"
            and probe.get("dont_write_bytecode_flag") == 1
            and "error" in (probe.get("warnoptions") or [])
            and probe.get("pycache_exists") is False
            and probe.get("pyc_files") == []
            and res.get("timeout_seconds") == 60.0
        )
        record(
            "cli_env_override_and_default_60s",
            ok,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "timeout_seconds_field": res.get("timeout_seconds"),
                "parent_env_poisoned": {"CUDA_VISIBLE_DEVICES": "0,1", "PYTHONDONTWRITEBYTECODE": "0"},
                "evaluator_observed": probe,
            },
        )

        # 2. Warnings treated as errors (-W error)
        warn_script = "import warnings\nwarnings.warn('p6_w04_warning_probe')\nprint('{}')\n"
        mp, jp = _write_case(root, "warn_error_test", _base_manifest("warn_error_test"), warn_script)
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_warning_as_error",
            proc.returncode == 2
            and res.get("passed") is False
            and "runtime.exited_zero" in (res.get("failed_checks") or []),
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "evaluator_exit_code": res.get("run", {}).get("exit_code"),
                "failed_checks": res.get("failed_checks"),
            },
        )

        # 3. Short timeout (--timeout 0.5) kills sleeping evaluator and exits 2
        mp, jp = _write_case(root, "timeout_short_test", _base_manifest("timeout_short_test"), "import time\ntime.sleep(10)\nprint('{}')\n")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp), "--timeout", "0.5"])
        res = _load_json_safe(jp) or {}
        record(
            "cli_timeout_enforced_short",
            proc.returncode == 2
            and res.get("passed") is False
            and res.get("run", {}).get("timeout") is True
            and "runtime.exited_zero" in (res.get("failed_checks") or [])
            and elapsed < 5.0,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "run_timeout": res.get("run", {}).get("timeout"),
                "run_runtime_seconds": res.get("run", {}).get("runtime_seconds"),
                "failed_checks": res.get("failed_checks"),
            },
        )

        # 4. Live default 60-second timeout (no --timeout flag)
        if not args.skip_live_60s:
            mp, jp = _write_case(root, "timeout_default_60s_test", _base_manifest("timeout_default_60s_test"), "import time\ntime.sleep(75)\nprint('{}')\n")
            proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)], wall_timeout=80.0)
            res = _load_json_safe(jp) or {}
            record(
                "cli_default_60s_timeout_live",
                proc.returncode == 2
                and res.get("passed") is False
                and res.get("timeout_seconds") == 60.0
                and res.get("run", {}).get("timeout") is True
                and "runtime.exited_zero" in (res.get("failed_checks") or [])
                and "runtime.within_60_seconds" in (res.get("failed_checks") or [])
                and 59.5 <= elapsed <= 65.0,
                {
                    "exit_code": proc.returncode,
                    "elapsed_seconds": elapsed,
                    "timeout_seconds_field": res.get("timeout_seconds"),
                    "run_timeout": res.get("run", {}).get("timeout"),
                    "run_runtime_seconds": res.get("run", {}).get("runtime_seconds"),
                    "failed_checks": res.get("failed_checks"),
                },
            )

        # 5. Unclamped --timeout flag probe (behavioral confirmation of Red-Team Finding #1)
        mp, jp = _write_case(
            root,
            "timeout_unclamped_probe",
            _base_manifest("timeout_unclamped_probe"),
            f"import json\nprint(json.dumps({{'species': 'species2', 'values': {json.dumps(_good_species2_values())}}}))\n",
        )
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp), "--timeout", "120"])
        res = _load_json_safe(jp) or {}
        unclamped = res.get("timeout_seconds") == 120.0
        record(
            "probe_timeout_flag_unclamped",
            proc.returncode == 0 and unclamped,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "observed_timeout_seconds": res.get("timeout_seconds"),
                "note": "verify_candidate.py does not clamp --timeout to <= 60.0; runtime.within_60_seconds still rejects finished runs > 60.0s.",
            },
        )
        if unclamped:
            findings.append(
                {
                    "id": "RT-01",
                    "severity": "medium",
                    "title": "--timeout CLI flag is not clamped to 60 seconds",
                    "evidence": "Passing --timeout 120 recorded timeout_seconds=120.0 and exited 0 on a fast evaluator.",
                    "impact": "A caller passing --timeout > 60 allows an evaluator to hang past 60s before TimeoutExpired fires, though runtime.within_60_seconds still rejects completed runs > 60.0s.",
                }
            )

        # 6. Grandchild process-group survival probe on timeout (cleaned up immediately after)
        gc_dir = root / "grandchild_probe"
        gc_dir.mkdir(parents=True, exist_ok=True)
        pid_file = gc_dir / "gc.pid"
        marker_file = gc_dir / "gc_survived.txt"
        gc_script = f"""
import subprocess, sys, time
child = subprocess.Popen(
    [sys.executable, "-c", "import time; from pathlib import Path; time.sleep(1.5); Path({str(marker_file)!r}).write_text('alive')"],
    start_new_session=True,
    stdout=subprocess.DEVNULL,
    stderr=subprocess.DEVNULL,
)
with open({str(pid_file)!r}, "w") as f:
    f.write(str(child.pid))
time.sleep(10)
"""
        mp, jp = _write_case(root, "grandchild_probe", _base_manifest("grandchild_probe"), gc_script)
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp), "--timeout", "0.5"])
        res = _load_json_safe(jp) or {}
        gc_pid = int(pid_file.read_text().strip()) if pid_file.is_file() else None
        gc_was_alive_right_after = False
        if gc_pid is not None:
            try:
                os.kill(gc_pid, 0)
                gc_was_alive_right_after = True
            except OSError:
                gc_was_alive_right_after = False
            time.sleep(1.8)
            _kill_pid_if_alive(gc_pid)
        gc_survived = marker_file.is_file()
        record(
            "probe_timeout_grandchild_survival",
            proc.returncode == 2 and res.get("run", {}).get("timeout") is True,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "grandchild_spawned": gc_pid is not None,
                "grandchild_alive_after_parent_timeout": gc_was_alive_right_after,
                "grandchild_completed_after_parent_timeout": gc_survived,
            },
        )
        if gc_was_alive_right_after or gc_survived:
            findings.append(
                {
                    "id": "RT-02",
                    "severity": "medium",
                    "title": "Timeout kills only direct evaluator PID, not detached grandchildren",
                    "evidence": f"With --timeout 0.5, direct child timed out and gate exited 2, but start_new_session grandchild remained alive={gc_was_alive_right_after} and wrote marker={gc_survived}.",
                    "impact": "Backgrounded grandchildren can leak CPU/RAM after a gate timeout (if they inherit stdout/stderr pipes they may also delay subprocess termination).",
                }
            )

        # 7. Negative and NaN --timeout probes
        mp, jp = _write_case(
            root,
            "timeout_bad_value_probe",
            _base_manifest("timeout_bad_value_probe"),
            f"import json\nprint(json.dumps({{'species': 'species2', 'values': {json.dumps(_good_species2_values())}}}))\n",
        )
        proc_neg, elapsed_neg = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp), "--timeout", "-1"])
        res_neg = _load_json_safe(jp) or {}
        record(
            "probe_timeout_negative",
            proc_neg.returncode != 0,
            {
                "exit_code": proc_neg.returncode,
                "elapsed_seconds": elapsed_neg,
                "run_timeout": res_neg.get("run", {}).get("timeout"),
                "gate_passed": res_neg.get("passed"),
            },
        )
        proc_nan, elapsed_nan = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp), "--timeout", "nan"])
        res_nan = _load_json_safe(jp) or {}
        nan_exited_nonzero = proc_nan.returncode != 0
        record(
            "probe_timeout_nan",
            nan_exited_nonzero,
            {
                "exit_code": proc_nan.returncode,
                "elapsed_seconds": elapsed_nan,
                "gate_passed": res_nan.get("passed"),
                "error": res_nan.get("error"),
                "run_timeout": res_nan.get("run", {}).get("timeout"),
            },
        )
        if not nan_exited_nonzero:
            findings.append(
                {
                    "id": "RT-05",
                    "severity": "low",
                    "title": "--timeout nan is not rejected",
                    "evidence": f"Passing --timeout nan returned exit_code={proc_nan.returncode}, passed={res_nan.get('passed')}.",
                    "impact": "Malformed float timeout is accepted without explicit validation.",
                }
            )

        # 8. Non-zero exit code matrix
        # 8a. Missing manifest file
        missing_json_out = root / "missing_manifest_out.json"
        proc, elapsed = _run_verify_cli(["--manifest", str(root / "does_not_exist.json"), "--json-out", str(missing_json_out)])
        missing_wrote_out = missing_json_out.is_file()
        record(
            "cli_missing_manifest_exit",
            proc.returncode == 3,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "wrote_json_out": missing_wrote_out,
            },
        )
        if not missing_wrote_out:
            findings.append(
                {
                    "id": "RT-03",
                    "severity": "low",
                    "title": "Missing manifest exits 3 without writing --json-out",
                    "evidence": "verify_candidate.py returns exit code 3 at line 557 before the args.json_out writer at line 568.",
                    "impact": "Batch runners expecting --json-out to always exist must also check exit code 3 / stdout.",
                }
            )

        # 8b. Missing --manifest flag
        proc, elapsed = _run_verify_cli([])
        record("cli_missing_manifest_arg_exit", proc.returncode == 2, {"exit_code": proc.returncode, "elapsed_seconds": elapsed})

        # 8c. Malformed JSON manifest
        bad_json_dir = root / "bad_json_manifest"
        bad_json_dir.mkdir(parents=True, exist_ok=True)
        mp = bad_json_dir / "manifest.json"
        jp = bad_json_dir / "gate_result.json"
        mp.write_text("{not valid json", encoding="utf-8")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_malformed_json_manifest",
            proc.returncode == 2 and res.get("passed") is False and "error" in res,
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "error": res.get("error")},
        )

        # 8d. Non-object JSON manifest
        arr_dir = root / "array_manifest"
        arr_dir.mkdir(parents=True, exist_ok=True)
        mp = arr_dir / "manifest.json"
        jp = arr_dir / "gate_result.json"
        mp.write_text("[]", encoding="utf-8")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_non_object_manifest",
            proc.returncode == 2 and res.get("passed") is False and "error" in res,
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "error": res.get("error")},
        )

        # 8e. Evaluator exits non-zero (7)
        mp, jp = _write_case(root, "eval_nonzero", _base_manifest("eval_nonzero"), "import sys\nsys.exit(7)\n")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_evaluator_nonzero_exit",
            proc.returncode == 2 and res.get("passed") is False and res.get("run", {}).get("exit_code") == 7,
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "evaluator_exit_code": res.get("run", {}).get("exit_code"), "failed_checks": res.get("failed_checks")},
        )

        # 8f. Evaluator outputs invalid JSON
        mp, jp = _write_case(root, "eval_bad_json", _base_manifest("eval_bad_json"), "print('not json')\n")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_evaluator_invalid_json",
            proc.returncode == 2 and res.get("passed") is False and "output.json" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8g. Evaluator outputs non-object JSON
        mp, jp = _write_case(root, "eval_array_json", _base_manifest("eval_array_json"), "print('[1, 2, 3]')\n")
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_evaluator_non_object_json",
            proc.returncode == 2 and res.get("passed") is False and "output.json" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8h. Relative path traversal
        escape_file = root / "escape.py"
        escape_file.write_text("raise RuntimeError('should never execute')\n", encoding="utf-8")
        mp, jp = _write_case(root, "path_traversal_rel", _base_manifest("path_traversal_rel", script_name="../escape.py"), "", write_script=False)
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_path_traversal_relative",
            proc.returncode == 2 and res.get("passed") is False and "metadata.script_path_contained" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8i. Absolute script path
        mp, jp = _write_case(root, "path_traversal_abs", _base_manifest("path_traversal_abs", script_name=str(escape_file)), "", write_script=False)
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_path_traversal_absolute",
            proc.returncode == 2 and res.get("passed") is False and "metadata.script_path_contained" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8j. Symlink escape
        sym_dir = root / "symlink_escape"
        sym_dir.mkdir(parents=True, exist_ok=True)
        (sym_dir / "evaluate.py").symlink_to(escape_file)
        mp, jp = _write_case(root, "symlink_escape", _base_manifest("symlink_escape"), "", write_script=False)
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_symlink_escape",
            proc.returncode == 2 and res.get("passed") is False and "metadata.script_path_contained" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8k. Mathematical gate failure returns exit 2
        bad_vals = _good_species2_values(c7=3.32)
        mp, jp = _write_case(
            root,
            "math_gate_fail",
            _base_manifest("math_gate_fail"),
            f"import json\nprint(json.dumps({{'species': 'species2', 'values': {json.dumps(bad_vals)}}}))\n",
        )
        proc, elapsed = _run_verify_cli(["--manifest", str(mp), "--json-out", str(jp)])
        res = _load_json_safe(jp) or {}
        record(
            "cli_species2_gate_failure_exit",
            proc.returncode == 2 and res.get("passed") is False and "gate3.C7_below_vartheta" in (res.get("failed_checks") or []),
            {"exit_code": proc.returncode, "elapsed_seconds": elapsed, "failed_checks": res.get("failed_checks")},
        )

        # 8l. Built-in --selftest (with poisoned env to inspect selftest env handling)
        proc, elapsed = _run_verify_cli(
            ["--selftest"],
            env_override={"CUDA_VISIBLE_DEVICES": "0", "PYTHONDONTWRITEBYTECODE": "0"},
        )
        last_line = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
        checks_pycache_after = (CHECKS_DIR / "__pycache__").exists()
        record(
            "cli_selftest_with_poisoned_env",
            proc.returncode == 0 and last_line == "GATE SELFTEST: 17/17 PASS" and not checks_pycache_after,
            {
                "exit_code": proc.returncode,
                "elapsed_seconds": elapsed,
                "summary_line": last_line,
                "checks_pycache_before": checks_pycache_before,
                "checks_pycache_after": checks_pycache_after,
                "selftest_overrides_env_in_source": static_audit["selftest_env_override_present"],
            },
        )
        if not static_audit["selftest_env_override_present"]:
            findings.append(
                {
                    "id": "RT-04",
                    "severity": "info",
                    "title": "--selftest branch does not explicitly set CUDA_VISIBLE_DEVICES/PYTHONDONTWRITEBYTECODE",
                    "evidence": "verify_candidate.py line 550 calls subprocess.run([sys.executable, '-B', '-W', 'error', str(test_script)], check=False) without env override.",
                    "impact": "No bytecode is written thanks to -B, and individual evaluated test scripts still receive overridden env inside _run_evaluator().",
                }
            )

    # Part B: Read-only protected path HEAD hash audit (via subprocess CLI AND tamper self-test)
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.monotonic()
    pp_proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(PROTECTED_AUDIT_SCRIPT)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    pp_elapsed = round(time.monotonic() - t0, 6)
    pp_result = json.loads(pp_proc.stdout) if pp_proc.stdout.strip().startswith("{") else {"passed": False, "stderr": pp_proc.stderr}
    record(
        "protected_paths_head_hash_audit",
        pp_proc.returncode == 0 and pp_result.get("passed") is True,
        {
            "exit_code": pp_proc.returncode,
            "elapsed_seconds": pp_elapsed,
            "head_commit": pp_result.get("head_commit"),
            "tracked_file_count": pp_result.get("tracked_file_count"),
            "matched_blob_count": pp_result.get("matched_blob_count"),
            "missing_count": len(pp_result.get("missing", [])),
            "hash_mismatch_count": len(pp_result.get("hash_mismatches", [])),
            "mode_mismatch_count": len(pp_result.get("mode_mismatches", [])),
            "untracked_count": len(pp_result.get("untracked", [])),
            "ignored_count": len(pp_result.get("ignored", [])),
            "manifest_sha256": pp_result.get("manifest_sha256"),
        },
    )

    tamper_selftest = _test_protected_audit_catches_tampering()
    record("protected_paths_tamper_detection_selftest", tamper_selftest["all_passed"], tamper_selftest)

    all_passed = all(c["passed"] for c in checks)
    report = {
        "agent": "p6_w04",
        "pod": "pod6_redteam",
        "role": "Gate stress test: timeout, env & protected-path audit",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "passed": all_passed,
        "tests_passed": sum(1 for c in checks if c["passed"]),
        "tests_total": len(checks),
        "static_source_audit": static_audit,
        "checks": checks,
        "protected_paths_full": pp_result,
        "red_team_findings": findings,
    }
    text = json.dumps(report, indent=2, sort_keys=True)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
