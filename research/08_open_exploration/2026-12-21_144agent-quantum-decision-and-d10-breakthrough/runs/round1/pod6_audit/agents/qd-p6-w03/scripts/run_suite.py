#!/usr/bin/env python3
"""Run the pinned verifier on every torus fixture and assert exact expectations.

Usage (from the agent workspace or anywhere):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_suite.py
  ... scripts/run_suite.py --determinism

Main mode captures, for every fixture:
  * verifier stdout -> captured/reports/<id>.json (also via --json-out; asserted equal)
  * stderr         -> captured/stderr/<id>.txt only if non-empty (hash always recorded)
  * exit code      -> captured/exit_codes.json and captured/run_log.json
and asserts exit code, accepted/ok/status/result_kind, exact ordered failed_checks,
optional detail assertions (conflict pair/method, duplicates detail, parse messages).

--determinism re-runs every fixture verification in memory and compares stdout
bytes, stderr bytes, exit code and the saved report file, writing
captured/determinism.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAMPAIGN = HERE.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
VERIFIER_REL = "checks/verify_lower_and_quantum.py"
VERIFIER_SHA256_PINNED = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
VERIFIER_VERSION_PINNED = "1.1.0"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
FIX = HERE / "fixtures"
CAP = HERE / "captured"
REPORTS = CAP / "reports"
STDERR = CAP / "stderr"
TMP = HERE / "scratch" / "tmp"
EXPECTED_PATH = HERE / "EXPECTED.json"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def base_env():
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    env["TMPDIR"] = str(TMP)
    return env


def run_verifier(args, json_out_rel=None):
    cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER)] + list(args)
    if json_out_rel is not None:
        cmd += ["--json-out", json_out_rel]
    proc = subprocess.run(cmd, cwd=str(HERE), env=base_env(),
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    return proc.returncode, proc.stdout, proc.stderr


def rel_verifier_cmd():
    # path of verifier relative to HERE for display only
    return os.path.relpath(str(VERIFIER), str(HERE))


def check_single(fixture, expected, raw, exit_code, stdout, stderr, report_bytes):
    failures = []
    fid = fixture["id"]
    exp = fixture["expected"]
    asserts = fixture.get("assertions", {})

    def want(cond, message):
        if not cond:
            failures.append(message)

    want(exit_code == exp["exit_code"],
         f"exit_code={exit_code} expected={exp['exit_code']}")
    want(stderr == b"", f"non-empty stderr ({len(stderr)} bytes): {stderr[:200]!r}")
    want(report_bytes == stdout, "--json-out bytes differ from stdout bytes")
    try:
        report = json.loads(stdout.decode("utf-8"))
    except Exception as exc:
        return failures + [f"stdout is not valid JSON: {exc}"], None
    want(report.get("tool") == "verify_lower_and_quantum.py", "tool name")
    want(report.get("version") == VERIFIER_VERSION_PINNED, "verifier version")
    want(report.get("mode") == ["verify"], f"mode={report.get('mode')}")
    want(report.get("ok") == exp["ok"], f"report.ok={report.get('ok')} expected={exp['ok']}")
    want(isinstance(report.get("results"), list) and len(report["results"]) == 1,
         "expected exactly one result")
    summary_expected = {
        "checked": 1,
        "passed": 1 if exp["accepted"] else 0,
        "failed": 0 if exp["accepted"] else 1,
        "accepted_as_certificate": 1 if exp["accepted"] else 0,
    }
    want(report.get("summary") == summary_expected,
         f"summary={report.get('summary')} expected={summary_expected}")
    if not report.get("results"):
        return failures, None
    res = report["results"][0]
    want(res.get("path") == f"fixtures/{fixture['file']}",
         f"result.path={res.get('path')}")
    want(res.get("kind") == exp["result_kind"],
         f"result.kind={res.get('kind')} expected={exp['result_kind']}")
    want(res.get("status") == exp["status"],
         f"status={res.get('status')} expected={exp['status']}")
    want(res.get("accepted") == exp["accepted"],
         f"accepted={res.get('accepted')} expected={exp['accepted']}")
    want(res.get("ok") == exp["ok"], f"result.ok={res.get('ok')} expected={exp['ok']}")
    details = res.get("details") or {}
    want(details.get("sha256") == sha256_bytes(raw),
         "result.details.sha256 differs from fixture file sha256")
    checks = res.get("checks") or []
    by_name = {c.get("name"): c for c in checks}
    failed = [c["name"] for c in checks if not c.get("ok")]
    want(failed == exp["failed_checks"],
         f"failed_checks={failed} expected={exp['failed_checks']}")
    for name in asserts.get("required_checks_ok", []):
        want(name in by_name and by_name[name].get("ok") is True,
             f"required passing check missing or failed: {name}")
    if "method" in asserts:
        want(details.get("method") == asserts["method"],
             f"details.method={details.get('method')} expected={asserts['method']}")
    if "conflict_pair" in asserts:
        cc = by_name.get("conflict_certificate")
        want(cc is not None and cc.get("ok") is False,
             "conflict_certificate check missing or unexpectedly ok")
        if cc is not None:
            det = cc.get("detail")
            want(isinstance(det, dict) and det.get("pair") == asserts["conflict_pair"],
                 f"conflict pair detail={det!r} expected pair={asserts['conflict_pair']}")
            if "method" in asserts:
                want(isinstance(det, dict) and det.get("method") == asserts["method"],
                     f"conflict detail method={det!r} expected={asserts['method']}")
    if "duplicates_detail" in asserts:
        dd = by_name.get("duplicates_unique")
        want(dd is not None and dd.get("ok") is False,
             "duplicates_unique check missing or unexpectedly ok")
        if dd is not None:
            want(dd.get("detail") == asserts["duplicates_detail"],
                 f"duplicates detail={dd.get('detail')!r} expected={asserts['duplicates_detail']!r}")
    if "parse_errors_contains" in asserts:
        errs = details.get("rational_parse_errors") or []
        joined = " | ".join(str(x) for x in errs)
        for needle in asserts["parse_errors_contains"]:
            want(needle in joined,
                 f"parse error details missing {needle!r}: {joined!r}")
    if "parse_detail_contains" in asserts:
        detail0 = checks[0].get("detail") if checks else None
        s = str(detail0)
        for needle in asserts["parse_detail_contains"]:
            want(needle in s, f"parse detail missing {needle!r}: {s!r}")
    # compact actual summary for run_log
    cc_detail = None
    cc = by_name.get("conflict_certificate")
    if cc is not None:
        cc_detail = cc.get("detail")
    dd = by_name.get("duplicates_unique")
    actual = {
        "exit_code": exit_code,
        "ok": res.get("ok"),
        "accepted": res.get("accepted"),
        "status": res.get("status"),
        "result_kind": res.get("kind"),
        "failed_checks": failed,
        "details_method": details.get("method"),
        "conflict_detail": cc_detail,
        "duplicates_detail": dd.get("detail") if dd is not None else None,
        "stderr_sha256": sha256_bytes(stderr),
        "stdout_sha256": sha256_bytes(stdout),
    }
    return failures, actual


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--determinism", action="store_true",
                        help="re-run every verification and compare with captured outputs")
    args = parser.parse_args()

    expected_doc = json.loads(EXPECTED_PATH.read_text(encoding="utf-8"))
    fixtures = expected_doc["fixtures"]
    actual_verifier_sha = sha256_file(VERIFIER)
    if actual_verifier_sha != VERIFIER_SHA256_PINNED:
        print(f"ERROR: pinned verifier sha256 mismatch: {actual_verifier_sha}", file=sys.stderr)
        return 2

    if args.determinism:
        return run_determinism(fixtures)

    # fresh capture directories (all under this agent workspace)
    for d in (REPORTS, STDERR, CAP):
        d.mkdir(parents=True, exist_ok=True)
    for d in (REPORTS, STDERR):
        for p in sorted(d.iterdir()):
            if p.is_file():
                p.unlink()
    TMP.mkdir(parents=True, exist_ok=True)

    run_log = {
        "schema": "pod6-torus-run-log/1",
        "agent": "qd-p6-w03",
        "pod": "pod6_audit",
        "verifier": {
            "path": VERIFIER_REL,
            "version": VERIFIER_VERSION_PINNED,
            "sha256": actual_verifier_sha,
            "sha256_after_runs": None,
        },
        "python": PYTHON,
        "environment": {
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONHASHSEED": "0",
        },
        "expected_sha256": sha256_file(EXPECTED_PATH),
        "fixtures": [],
        "batch_controls": {},
        "all_assertions_passed": False,
    }
    exit_codes = {}
    failures_total = 0
    passed_assertions = 0
    accept_ids = []
    reject_ids = []

    for fixture in fixtures:
        fid = fixture["id"]
        fpath = FIX / fixture["file"]
        raw = fpath.read_bytes()
        rel_witness = f"fixtures/{fixture['file']}"
        rel_out = f"captured/reports/{fid}.json"
        exit_code, stdout, stderr = run_verifier(["--witness", rel_witness], json_out_rel=rel_out)
        report_bytes = (HERE / rel_out).read_bytes()
        failures, actual = check_single(fixture, fixture["expected"], raw,
                                       exit_code, stdout, stderr, report_bytes)
        if stderr:
            (STDERR / f"{fid}.txt").write_bytes(stderr)
        exit_codes[fid] = exit_code
        if fixture["expected"]["accepted"]:
            accept_ids.append(fid)
        else:
            reject_ids.append(fid)
        passed = not failures
        if passed:
            passed_assertions += 1
        else:
            failures_total += 1
        run_log["fixtures"].append({
            "id": fid,
            "file": fixture["file"],
            "file_sha256": sha256_bytes(raw),
            "category": fixture["category"],
            "description": fixture["description"],
            "expected": fixture["expected"],
            "assertions_spec": fixture.get("assertions", {}),
            "actual": actual,
            "report_sha256": sha256_bytes(stdout),
            "assertions_passed": passed,
            "assertion_failures": failures,
        })

    (CAP / "exit_codes.json").write_text(
        json.dumps(exit_codes, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # ---- batch controls -------------------------------------------------
    accept_paths = []
    all_paths = []
    for fixture in fixtures:
        p = f"fixtures/{fixture['file']}"
        all_paths.append(p)
        if fixture["expected"]["accepted"]:
            accept_paths.append(p)

    def batch_control(name, paths, rel_out, expect_exit, expect_ok,
                      expect_summary):
        cmd_args = []
        for p in paths:
            cmd_args += ["--witness", p]
        ec, out, err = run_verifier(cmd_args, json_out_rel=rel_out)
        rb = (HERE / rel_out).read_bytes()
        ok_all = True
        problems = []
        if ec != expect_exit:
            ok_all = False
            problems.append(f"exit_code={ec} expected={expect_exit}")
        if out != rb:
            ok_all = False
            problems.append("json-out bytes differ from stdout")
        if err != b"":
            ok_all = False
            problems.append(f"stderr non-empty: {err[:200]!r}")
        rep = json.loads(out.decode("utf-8"))
        if rep.get("ok") != expect_ok:
            ok_all = False
            problems.append(f"report.ok={rep.get('ok')} expected={expect_ok}")
        if rep.get("summary") != expect_summary:
            ok_all = False
            problems.append(f"summary={rep.get('summary')} expected={expect_summary}")
        if not ok_all:
            run_log["batch_controls"][name] = {
                "ok": False, "exit_code": ec, "problems": problems,
                "report": f"captured/{rel_out.split('/')[-1]}",
                "report_sha256": sha256_bytes(out),
            }
        else:
            run_log["batch_controls"][name] = {
                "ok": True, "exit_code": ec,
                "summary": rep.get("summary"),
                "checked": len(paths),
                "report": f"captured/{rel_out.split('/')[-1]}",
                "report_sha256": sha256_bytes(out),
            }
        return ok_all

    n_acc = len(accept_paths)
    n_all = len(all_paths)
    ok_b1 = batch_control(
        "accept_batch", accept_paths, "captured/batch_accept.json",
        0, True, {"checked": n_acc, "passed": n_acc, "failed": 0,
                  "accepted_as_certificate": n_acc})
    ok_b2 = batch_control(
        "all_batch", all_paths, "captured/batch_all.json",
        1, False, {"checked": n_all, "passed": n_acc, "failed": n_all - n_acc,
                   "accepted_as_certificate": n_acc})

    # selftest capture
    selftest_out = "captured/verifier_selftest.json"
    ec, out, err = run_verifier(["--selftest"], json_out_rel=selftest_out)
    rb = (HERE / selftest_out).read_bytes()
    st_problems = []
    if ec != 0:
        st_problems.append(f"exit_code={ec}")
    if out != rb:
        st_problems.append("json-out bytes differ from stdout")
    if err != b"":
        st_problems.append(f"stderr non-empty: {err[:200]!r}")
    try:
        st_rep = json.loads(out.decode("utf-8"))
        st = st_rep.get("selftest", {})
        if st_rep.get("ok") is not True or st.get("ok") is not True:
            st_problems.append("selftest ok flag not true")
        if st.get("failed") != 0 or st.get("total") != st.get("passed"):
            st_problems.append(f"selftest counts total={st.get('total')} passed={st.get('passed')} failed={st.get('failed')}")
        if st.get("total") != 64:
            st_problems.append(f"selftest total={st.get('total')} expected 64")
    except Exception as exc:
        st_problems.append(f"selftest parse failure: {exc}")
        st = {}
    ok_selftest = not st_problems
    run_log["batch_controls"]["selftest"] = {
        "ok": ok_selftest, "exit_code": ec,
        "total": st.get("total"), "passed": st.get("passed"), "failed": st.get("failed"),
        "problems": st_problems,
        "report": f"captured/{selftest_out.split('/')[-1]}",
        "report_sha256": sha256_bytes(out),
    }

    # schema capture (--schema returns before --json-out is honoured, so save stdout here)
    schema_out = "captured/verifier_schema.json"
    ec, out, err = run_verifier(["--schema"])
    (HERE / schema_out).write_bytes(out)
    sc_problems = []
    if ec != 0:
        sc_problems.append(f"exit_code={ec}")
    if err != b"":
        sc_problems.append(f"stderr non-empty: {err[:200]!r}")
    try:
        sc = json.loads(out.decode("utf-8"))
        if sc.get("version") != VERIFIER_VERSION_PINNED:
            sc_problems.append(f"schema version={sc.get('version')}")
        if sc.get("tool") != "verify_lower_and_quantum.py":
            sc_problems.append(f"schema tool={sc.get('tool')}")
    except Exception as exc:
        sc_problems.append(f"schema parse failure: {exc}")
    ok_schema = not sc_problems
    run_log["batch_controls"]["schema"] = {
        "ok": ok_schema, "exit_code": ec, "problems": sc_problems,
        "report": f"captured/{schema_out.split('/')[-1]}",
        "report_sha256": sha256_bytes(out),
    }

    sha_after = sha256_file(VERIFIER)
    run_log["verifier"]["sha256_after_runs"] = sha_after
    all_ok = (failures_total == 0 and ok_b1 and ok_b2 and ok_selftest and ok_schema
              and sha_after == VERIFIER_SHA256_PINNED)
    run_log["all_assertions_passed"] = all_ok
    run_log["counts"] = {
        "fixtures": len(fixtures),
        "assertions_passed": passed_assertions,
        "assertions_failed": failures_total,
        "expected_accept": len(accept_ids),
        "expected_reject": len(reject_ids),
        "categories": {},
    }
    for fixture in fixtures:
        cat = fixture["category"]
        run_log["counts"]["categories"][cat] = run_log["counts"]["categories"].get(cat, 0) + 1

    (CAP / "run_log.json").write_text(
        json.dumps(run_log, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8")

    (CAP / "verifier_identity.json").write_text(json.dumps({
        "schema": "pod6-verifier-identity/1",
        "path": VERIFIER_REL,
        "sha256_pinned": VERIFIER_SHA256_PINNED,
        "sha256_before": actual_verifier_sha,
        "sha256_after": sha_after,
        "size_bytes": VERIFIER.stat().st_size,
        "version_pinned": VERIFIER_VERSION_PINNED,
        "python": PYTHON,
        "python_version": sys.version.split()[0],
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # markdown summary table
    lines = [
        "# Captured pinned-verifier results (qd-p6-w03 continuous_torus adversarial suite)",
        "",
        f"Pinned verifier: `{VERIFIER_REL}` v{VERIFIER_VERSION_PINNED}, sha256 `{VERIFIER_SHA256_PINNED}`.",
        f"Fixtures: {n_all} (expected accept {n_acc}, expected reject {n_all - n_acc}).",
        f"All per-fixture assertions passed: **{all_ok}**.",
        "",
        "| fixture | category | expected | exit | accepted | failed_checks (actual = expected) | result |",
        "|---|---|---|---:|---|---|---|",
    ]
    for row in run_log["fixtures"]:
        a = row["actual"]
        exp_str = "ACCEPT" if row["expected"]["accepted"] else "REJECT"
        failed_str = ", ".join(a["failed_checks"]) if a["failed_checks"] else "—"
        lines.append(
            f"| `{row['id']}` | {row['category']} | {exp_str} | {a['exit_code']} | "
            f"{a['accepted']} | {failed_str} | {'PASS' if row['assertions_passed'] else 'FAIL'} |")
    (CAP / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # empty TMPDIR contents (keep directory itself out of the deliverable)
    shutil.rmtree(HERE / "scratch", ignore_errors=True)

    print(json.dumps({
        "fixtures": len(fixtures),
        "expected_accept": len(accept_ids),
        "expected_reject": len(reject_ids),
        "assertions_passed": passed_assertions,
        "assertions_failed": failures_total,
        "batch_accept_ok": ok_b1,
        "batch_all_ok": ok_b2,
        "selftest_ok": ok_selftest,
        "schema_ok": ok_schema,
        "verifier_sha256_unchanged": sha_after == VERIFIER_SHA256_PINNED,
        "all_ok": all_ok,
    }, sort_keys=True))
    if not all_ok:
        for row in run_log["fixtures"]:
            if row["assertion_failures"]:
                print(f"FAIL {row['id']}: {row['assertion_failures']}", file=sys.stderr)
    return 0 if all_ok else 1


def run_determinism(fixtures):
    mismatches = []
    identical_stdout = 0
    identical_exit = 0
    identical_stderr = 0
    report_file_matches = 0
    TMP.mkdir(parents=True, exist_ok=True)
    for fixture in fixtures:
        fid = fixture["id"]
        rel_witness = f"fixtures/{fixture['file']}"
        report_path = REPORTS / f"{fid}.json"
        saved = report_path.read_bytes()
        ec, out, err = run_verifier(["--witness", rel_witness])
        exp = fixture["expected"]
        if ec == exp["exit_code"]:
            identical_exit += 1
        else:
            mismatches.append({"id": fid, "field": "exit_code", "saved": exp["exit_code"], "rerun": ec})
        if out == saved:
            identical_stdout += 1
            report_file_matches += 1
        else:
            mismatches.append({"id": fid, "field": "stdout_vs_saved_report",
                               "saved_sha256": sha256_bytes(saved),
                               "rerun_sha256": sha256_bytes(out)})
        # stored stderr baseline is empty in main run
        if err == b"":
            identical_stderr += 1
        else:
            mismatches.append({"id": fid, "field": "stderr", "rerun_sha256": sha256_bytes(err)})
    # also re-run selftest and schema, compare to captured
    for name, args, cap_name in (
        ("selftest", ["--selftest"], "verifier_selftest.json"),
        ("schema", ["--schema"], "verifier_schema.json"),
    ):
        saved = (CAP / cap_name).read_bytes()
        ec, out, err = run_verifier(args)
        if out != saved or err != b"" or ec != 0:
            mismatches.append({"id": name, "field": "rerun_vs_captured",
                               "exit_code": ec, "stderr_len": len(err),
                               "saved_sha256": sha256_bytes(saved),
                               "rerun_sha256": sha256_bytes(out)})
    all_ok = not mismatches
    doc = {
        "schema": "pod6-torus-determinism/1",
        "fixtures_checked": len(fixtures),
        "fixtures_with_identical_exit_code": identical_exit,
        "fixtures_with_identical_stdout": identical_stdout,
        "fixtures_with_identical_empty_stderr": identical_stderr,
        "report_files_equal_to_stdout": report_file_matches,
        "mismatches": mismatches,
        "all_identical": all_ok,
    }
    (CAP / "determinism.json").write_text(
        json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    shutil.rmtree(HERE / "scratch", ignore_errors=True)
    print(json.dumps({k: v for k, v in doc.items() if k != "mismatches"}, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
