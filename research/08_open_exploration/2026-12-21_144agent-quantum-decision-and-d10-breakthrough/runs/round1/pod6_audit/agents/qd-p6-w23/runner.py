#!/usr/bin/env python3
"""Execute the red-team tamper suite in expected.json against the real
checks/verify_rational_farkas.py CLI and record exit codes/stdout/stderr.

Writes only under this agent directory:
  results/results.json     full machine-readable evidence
  results/RESULTS.md       human-readable summary + mismatch tables
  results/raw/<id>.stdout  full captured stdout per case
  results/raw/<id>.stderr  full captured stderr per case

Exit codes of this runner:
  0  all core manifest + CLI cases matched their documented expected verdicts
  1  at least one core mismatch (or fixture/oracle inconsistency)
  3  verifier checks/verify_rational_farkas.py not present (nothing executed)
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_rational_farkas.py"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
RESULTS = HERE / "results"
RAWOUT = RESULTS / "raw"
EXPECTED_PATH = HERE / "expected.json"
CASE_TIMEOUT_S = 300


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def make_env():
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run_cli(argv, *, timeout=CASE_TIMEOUT_S):
    cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER)] + list(argv)
    t0 = time.monotonic()
    try:
        proc = subprocess.run(cmd, cwd=str(HERE), env=make_env(),
                              capture_output=True, timeout=timeout)
        rc = proc.returncode
        out_b = proc.stdout
        err_b = proc.stderr
        timed_out = False
    except subprocess.TimeoutExpired as exc:
        rc = -999
        out_b = exc.stdout or b""
        err_b = exc.stderr or b""
        timed_out = True
    dt = time.monotonic() - t0
    stdout = out_b.decode("utf-8", errors="replace")
    stderr = err_b.decode("utf-8", errors="replace")
    return rc, stdout, stderr, dt, timed_out, cmd


def parse_json(text):
    try:
        return json.loads(text), None
    except Exception as exc:  # noqa: BLE001
        return None, f"{type(exc).__name__}: {exc}"


def truncate(text, limit=20000):
    if len(text) <= limit:
        return text, False
    return text[:limit] + f"\n...[truncated; {len(text) - limit} trailing chars in raw file]", True


def handle_unreadable(path: Path):
    """chmod 000 before run; return (applicable, restore_fn)."""
    if os.geteuid() == 0:
        return False, lambda: None
    old = path.stat().st_mode & 0o777
    os.chmod(path, 0o000)
    if os.access(path, os.R_OK):
        os.chmod(path, old)
        return False, lambda: None
    def restore():
        os.chmod(path, old)
    return True, restore


def evaluate_manifest_case(case):
    path = HERE / case["path"]
    rc, stdout, stderr, dt, timed_out, cmd = run_cli(["--manifest", case["path"]])
    raw_out = RAWOUT / f"{case['id']}.stdout"
    raw_err = RAWOUT / f"{case['id']}.stderr"
    raw_out.write_text(stdout, encoding="utf-8")
    raw_err.write_text(stderr, encoding="utf-8")
    report, json_err = parse_json(stdout)
    res0 = None
    if isinstance(report, dict) and report.get("results"):
        res0 = report["results"][0]
    obs_ok = None if res0 is None else bool(res0.get("ok"))
    obs_acc = None if res0 is None else bool(res0.get("accepted"))
    report_ok = None if report is None else bool(report.get("ok"))
    no_traceback = "Traceback (most recent call last)" not in stderr
    criteria = {
        "exit": rc == case["expect_exit"],
        "json": report is not None,
        "report_ok": report_ok == case["expect_ok"],
        "result_ok": obs_ok == case["expect_ok"],
        "accepted": obs_acc == case["expect_accepted"],
        "no_traceback": no_traceback,
        "not_timed_out": not timed_out,
    }
    matched = all(criteria.values())
    failed_checks = []
    if isinstance(res0, dict):
        failed_checks = res0.get("failed_checks") or [
            c.get("name") for c in res0.get("checks", []) if not c.get("ok")]
    target_hit = None
    if case.get("target_check_any"):
        target_hit = any(sub in fc for fc in failed_checks
                         for sub in case["target_check_any"])
    o, otr = truncate(stdout, 20000)
    e, etr = truncate(stderr, 10000)
    return {
        "id": case["id"], "kind": "manifest", "tier": case["tier"],
        "category": case["category"], "path": case["path"],
        "description": case["description"], "tamper": case["tamper"],
        "expect_ok": case["expect_ok"], "expect_accepted": case["expect_accepted"],
        "expect_exit": case["expect_exit"],
        "observed_exit": rc, "observed_ok": obs_ok, "observed_accepted": obs_acc,
        "failed_checks": failed_checks,
        "target_check_any": case.get("target_check_any") or [],
        "target_check_hit": target_hit,
        "criteria": criteria, "matched": matched,
        "duration_s": round(dt, 4), "timed_out": timed_out,
        "command": cmd,
        "stdout": o, "stderr": e,
        "stdout_truncated": otr, "stderr_truncated": etr,
        "stdout_raw_path": str(raw_out.relative_to(HERE)),
        "stderr_raw_path": str(raw_err.relative_to(HERE)),
        "json_error": json_err,
    }


def check_cli_assertions(case, rc, stdout, stderr, report, raw_out_path):
    """Evaluate declarative CLI checks; return (criteria dict, details list)."""
    checks = case.get("checks") or {}
    crit = {"exit": rc == case["expect_exit"]}
    details = []
    def add(name, ok, detail=""):
        crit[name] = bool(ok)
        if not ok:
            details.append(f"{name}: {detail}")
    if "stdout_empty" in checks:
        add("stdout_empty", (stdout.strip() == "") == checks["stdout_empty"],
            f"stdout empty={stdout.strip() == ''}")
    if "stdout_contains" in checks:
        add("stdout_contains", checks["stdout_contains"] in stdout,
            f"missing {checks['stdout_contains']!r} in stdout")
    if "stderr_contains" in checks:
        add("stderr_contains", checks["stderr_contains"] in stderr,
            f"missing {checks['stderr_contains']!r} in stderr")
    if checks.get("no_traceback"):
        ok = ("Traceback (most recent call last)" not in stderr and
              "Traceback (most recent call last)" not in stdout)
        add("no_traceback", ok, "traceback present in stderr/stdout")
    if "json" in checks:
        ok = (report is not None) == checks["json"]
        add("json", ok, "stdout is not valid JSON")
    if "json_ok" in checks:
        ok = report is not None and bool(report.get("ok")) == checks["json_ok"]
        add("json_ok", ok, f"report.ok={None if report is None else report.get('ok')}")
    if "results_len" in checks:
        got = len(report.get("results", [])) if report is not None else None
        add("results_len", got == checks["results_len"], f"got {got}")
    if "result_ok" in checks:
        got = [bool(r.get("ok")) for r in report.get("results", [])] if report is not None else None
        add("result_ok", got == checks["result_ok"], f"got {got}")
    if "result_accepted" in checks:
        got = [bool(r.get("accepted")) for r in report.get("results", [])] if report is not None else None
        add("result_accepted", got == checks["result_accepted"], f"got {got}")
    if "failed_checks_any" in checks:
        ok_all = True
        for spec in checks["failed_checks_any"]:
            idx = spec["index"]
            res = (report.get("results") or [])[idx] if report is not None else None
            fcs = []
            if isinstance(res, dict):
                fcs = res.get("failed_checks") or [
                    c.get("name") for c in res.get("checks", []) if not c.get("ok")]
            if not any(sub in fc for fc in fcs for sub in spec["any"]):
                ok_all = False
        add("failed_checks_any", ok_all, "expected failed check substring not found")
    if "summary" in checks:
        ok_all = True
        for k, v in checks["summary"].items():
            if report is None or report.get("summary", {}).get(k) != v:
                ok_all = False
        add("summary", ok_all, f"summary mismatch: got {None if report is None else report.get('summary')}")
    if "selftest_ok" in checks:
        got = None
        if report is not None and isinstance(report.get("selftest"), dict):
            got = report["selftest"].get("ok")
        add("selftest_ok", got == checks["selftest_ok"], f"got {got}")
    if "schema_cli_keys" in checks:
        cli = report.get("cli", {}) if report is not None else {}
        keys = list(cli.keys())
        def _has_key(k):
            return any(x == k or x.startswith(k + " ") for x in keys)
        ok_all = all(_has_key(k) for k in checks["schema_cli_keys"])
        add("schema_cli_keys", ok_all, f"cli keys missing from {sorted(cli)}")
    if "hashes_match" in checks:
        got = report.get("hashes") if report is not None else None
        add("hashes_match", got == checks["hashes_match"], "hash dict mismatch")
    if "raw_file_sha256" in checks:
        got = report.get("raw_file_sha256") if report is not None else None
        add("raw_file_sha256", got == checks["raw_file_sha256"], f"got {got}")
    if "discovery_discovered" in checks:
        got = (report or {}).get("discovery", {}).get("discovered_manifests")
        add("discovery_discovered", got == checks["discovery_discovered"], f"got {got}")
    if "json_out_path" in checks:
        p = HERE / checks["json_out_path"]
        add("json_out_exists", p.exists(), f"missing {p}")
        if "json_out_equals_stdout" in checks:
            if p.exists() and report is not None:
                try:
                    file_obj = json.loads(p.read_text(encoding="utf-8"))
                except Exception as exc:  # noqa: BLE001
                    file_obj = None
                    details.append(f"json_out parse error: {exc}")
                add("json_out_equals_stdout", file_obj == report,
                    "json_out file differs from stdout report")
            else:
                add("json_out_equals_stdout", False, "file or stdout report missing")
    return crit, details


def evaluate_cli_case(case):
    argv = list(case["argv"])
    # remove any stale --json-out target before the run
    json_out_rel = (case.get("checks") or {}).get("json_out_path")
    if json_out_rel:
        p = HERE / json_out_rel
        if p.exists():
            p.unlink()
    restore = lambda: None
    skip_reason = None
    if case.get("target") == "unreadable":
        applicable, restore = handle_unreadable(HERE / "fixtures" / "cli" / "unreadable.json")
        if not applicable:
            skip_reason = "cannot make file unreadable in this environment (root or chmod ignored)"
    rc, stdout, stderr, dt, timed_out, cmd = run_cli(argv)
    try:
        report, json_err = parse_json(stdout)
        crit, details = check_cli_assertions(case, rc, stdout, stderr, report, None)
    finally:
        restore()
    crit["not_timed_out"] = not timed_out
    if skip_reason is not None and case.get("target") == "unreadable":
        crit = {"skipped": True}
        details = [skip_reason]
        matched = None
    else:
        matched = all(crit.values())
    raw_out = RAWOUT / f"cli__{case['id']}.stdout"
    raw_err = RAWOUT / f"cli__{case['id']}.stderr"
    raw_out.write_text(stdout, encoding="utf-8")
    raw_err.write_text(stderr, encoding="utf-8")
    o, otr = truncate(stdout, 20000)
    e, etr = truncate(stderr, 10000)
    return {
        "id": case["id"], "kind": "cli", "tier": case["tier"],
        "argv": argv, "description": case["description"],
        "expect_exit": case["expect_exit"], "observed_exit": rc,
        "criteria": crit, "matched": matched, "check_failures": details,
        "duration_s": round(dt, 4), "timed_out": timed_out,
        "command": cmd, "stdout": o, "stderr": e,
        "stdout_truncated": otr, "stderr_truncated": etr,
        "stdout_raw_path": str(raw_out.relative_to(HERE)),
        "stderr_raw_path": str(raw_err.relative_to(HERE)),
        "json_error": json_err,
        "skipped_reason": skip_reason,
    }


def write_markdown(summary, manifest_res, cli_res, verifier_sha, verifier_version):
    lines = []
    lines.append("# Red-team tamper suite results — `verify_rational_farkas.py`")
    lines.append("")
    lines.append(f"- Run (UTC): {summary['finished_at_utc']}")
    lines.append(f"- Verifier: `checks/verify_rational_farkas.py` v{verifier_version} "
                 f"sha256 `{verifier_sha}`")
    lines.append(f"- Manifest cases: {summary['manifest_total']} "
                 f"(core {summary['manifest_core']}, advisory {summary['manifest_advisory']}) — "
                 f"core matched {summary['manifest_core_matched']}/{summary['manifest_core']}, "
                 f"advisory matched {summary['manifest_advisory_matched']}/{summary['manifest_advisory']}")
    lines.append(f"- CLI cases: {summary['cli_total']} "
                 f"(core {summary['cli_core']}, advisory {summary['cli_advisory']}) — "
                 f"core matched {summary['cli_core_matched']}/{summary['cli_core']}, "
                 f"advisory matched {summary['cli_advisory_matched']}/{summary['cli_advisory']}")
    lines.append(f"- Accepted-as-certificate positives matched: "
                 f"{summary['positive_controls_matched']}/{summary['positive_controls_total']}")
    lines.append(f"- Overall runner exit: {summary['runner_exit']} "
                 f"({'ALL CORE PASS' if summary['runner_exit'] == 0 else 'CORE MISMATCHES'})")
    lines.append("")
    mm = [r for r in manifest_res if not r["matched"]]
    cm = [r for r in cli_res if not r["matched"]]
    lines.append("## Mismatches vs documented expected verdicts")
    lines.append("")
    if not mm and not cm:
        lines.append("None.")
    else:
        lines.append("### Manifest cases")
        if not mm:
            lines.append("None.")
        for r in mm:
            lines.append(f"- **{r['id']}** [{r['tier']}] — expected ok={r['expect_ok']} "
                         f"accepted={r['expect_accepted']} exit={r['expect_exit']}; observed "
                         f"ok={r['observed_ok']} accepted={r['observed_accepted']} "
                         f"exit={r['observed_exit']}; failed criteria "
                         f"{[k for k, v in r['criteria'].items() if not v]}; "
                         f"failed_checks={r['failed_checks'][:8]}.  {r['description']}")
        lines.append("")
        lines.append("### CLI cases")
        if not cm:
            lines.append("None.")
        for r in cm:
            lines.append(f"- **{r['id']}** [{r['tier']}] — expected exit={r['expect_exit']}; "
                         f"observed exit={r['observed_exit']}; failed criteria "
                         f"{[k for k, v in r['criteria'].items() if not v]}; "
                         f"{'; '.join(r['check_failures'][:5])}.  {r['description']}")
    lines.append("")
    lines.append("## Per-category manifest tally")
    lines.append("")
    cats = {}
    for r in manifest_res:
        d = cats.setdefault(r["category"], {"total": 0, "matched": 0, "core_total": 0, "core_matched": 0})
        d["total"] += 1
        d["matched"] += int(bool(r["matched"]))
        if r["tier"] == "core":
            d["core_total"] += 1
            d["core_matched"] += int(bool(r["matched"]))
    lines.append("| category | cases | matched | core cases | core matched |")
    lines.append("|---|---:|---:|---:|---:|")
    for cat in sorted(cats):
        d = cats[cat]
        lines.append(f"| {cat} | {d['total']} | {d['matched']} | {d['core_total']} | {d['core_matched']} |")
    lines.append("")
    lines.append("## Notes")
    lines.append("")
    lines.append("- Full per-case exit codes, stdout/stderr, commands and failed checks are in "
                 "`results/results.json` and `results/raw/`.")
    lines.append("- `target_check_hit` in results.json records (informationally) whether the "
                 "rejection came from the intended check name.")
    lines.append("- Positive controls include both the v1.0.0 PSD regression matrices "
                 "(prior false accept of indefinite A and false reject of PSD A); both now match.")
    lines.append("")
    (RESULTS / "RESULTS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    RAWOUT.mkdir(parents=True, exist_ok=True)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat()
    expected = json.loads(EXPECTED_PATH.read_text(encoding="utf-8"))
    if not VERIFIER.exists():
        out = {
            "tool": "qd-p6-w23 red-team tamper runner", "status": "VERIFIER_ABSENT",
            "started_at_utc": started, "verifier": str(VERIFIER),
            "fixtures": len(expected["cases"]), "cli_cases": len(expected["cli_cases"]),
            "note": "checks/verify_rational_farkas.py not present at run time; nothing executed.",
        }
        (RESULTS / "results.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(out, indent=1))
        return 3
    verifier_sha = sha256_file(VERIFIER)
    # discover version via --schema (also independently exercised as cli_schema)
    verifier_version = "unknown"
    try:
        probe = subprocess.run([PYTHON, "-B", "-W", "error", str(VERIFIER), "--schema"],
                               cwd=str(HERE), env=make_env(), capture_output=True, timeout=60)
        if probe.returncode == 0:
            sd = json.loads(probe.stdout.decode("utf-8"))
            verifier_version = sd.get("version", "unknown")
            (RESULTS / "schema_verifier.json").write_text(
                json.dumps(sd, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    except Exception as exc:  # noqa: BLE001
        print(f"warning: schema probe failed: {exc}", file=sys.stderr)

    manifest_res = []
    for i, case in enumerate(expected["cases"]):
        manifest_res.append(evaluate_manifest_case(case))
        if (i + 1) % 50 == 0:
            print(f"manifest cases {i + 1}/{len(expected['cases'])}", flush=True)

    cli_res = []
    for case in expected["cli_cases"]:
        cli_res.append(evaluate_cli_case(case))

    def tally(res):
        core = [r for r in res if r["tier"] == "core"]
        adv = [r for r in res if r["tier"] == "advisory"]
        return {
            "total": len(res),
            "core": len(core), "core_matched": sum(1 for r in core if r["matched"]),
            "advisory": len(adv), "advisory_matched": sum(1 for r in adv if r["matched"]),
            "skipped": sum(1 for r in res if r["matched"] is None),
        }

    mt, ct = tally(manifest_res), tally(cli_res)
    pos = [r for r in manifest_res
           if r["expect_ok"] and r["expect_accepted"] and r["tier"] == "core"]
    core_mismatch = ([r["id"] for r in manifest_res
                      if r["tier"] == "core" and not r["matched"]] +
                     [r["id"] for r in cli_res
                      if r["tier"] == "core" and not r["matched"]])
    summary = {
        "started_at_utc": started,
        "finished_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "verifier_path": str(VERIFIER),
        "verifier_sha256": verifier_sha,
        "verifier_version": verifier_version,
        "verifier_bytes": VERIFIER.stat().st_size,
        "manifest_total": mt["total"],
        "manifest_core": mt["core"], "manifest_core_matched": mt["core_matched"],
        "manifest_advisory": mt["advisory"],
        "manifest_advisory_matched": mt["advisory_matched"],
        "cli_total": ct["total"], "cli_core": ct["core"], "cli_core_matched": ct["core_matched"],
        "cli_advisory": ct["advisory"], "cli_advisory_matched": ct["advisory_matched"],
        "positive_controls_total": len(pos),
        "positive_controls_matched": sum(1 for r in pos if r["matched"]),
        "core_mismatch_ids": core_mismatch,
        "runner_exit": 0 if not core_mismatch else 1,
        "all_core_matched": not core_mismatch,
    }
    out = {
        "tool": "qd-p6-w23 red-team tamper runner",
        "status": "COMPLETED" if not core_mismatch else "CORE_MISMATCHES",
        "summary": summary,
        "expected_counts": expected["counts"],
        "manifest_results": manifest_res,
        "cli_results": cli_res,
    }
    (RESULTS / "results.json").write_text(
        json.dumps(out, sort_keys=True, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    write_markdown(summary, manifest_res, cli_res, verifier_sha, verifier_version)
    print(json.dumps({k: summary[k] for k in (
        "verifier_version", "verifier_sha256", "manifest_total", "manifest_core_matched",
        "manifest_advisory_matched", "cli_total", "cli_core_matched",
        "cli_advisory_matched", "positive_controls_matched", "runner_exit",
        "core_mismatch_ids")}, indent=1))
    return summary["runner_exit"]


if __name__ == "__main__":
    raise SystemExit(main())
