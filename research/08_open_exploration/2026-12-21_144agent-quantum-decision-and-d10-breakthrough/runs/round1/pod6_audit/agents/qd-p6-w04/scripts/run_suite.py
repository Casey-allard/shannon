#!/usr/bin/env python3
"""Run the pinned verifier on every qd-p6-w04 npa_degree4 adversarial fixture.

Deterministic:
  * regenerates fixtures (byte-identical check after the run),
  * runs the pinned verifier once per fixture and captures stdout/exit code,
  * asserts expected ok/accepted/status/kind/id/failed_checks/exit_code,
  * also captures verifier --schema, --selftest, and one batch invocation,
  * asserts the pinned verifier sha256,
  * writes only under this agent's directory (TMPDIR is local and removed).

Exit code 0 iff every assertion and hygiene/determinism check passes.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "fixtures"
MANIFEST_DIR = FIXTURES / "manifests"
CAPTURED = ROOT / "captured"
REPORTS = CAPTURED / "reports"
SCRIPTS = ROOT / "scripts"
GEN = SCRIPTS / "generate_fixtures.py"
PYTHONDONTWRITEBYTECODE = "1"
PINNED_SHA256 = (
    "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
)


def find_campaign_root() -> Path:
    for parent in ROOT.parents:
        cand = parent / "checks" / "verify_lower_and_quantum.py"
        if cand.is_file():
            return parent
    raise RuntimeError("could not locate campaign checks/verify_lower_and_quantum.py")


CAMPAIGN_ROOT = find_campaign_root()
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_lower_and_quantum.py"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_fixtures() -> dict[str, str]:
    return {
        p.relative_to(ROOT).as_posix(): sha256_file(p)
        for p in sorted(FIXTURES.rglob("*")) if p.is_file()
    }


def make_env(tmpdir: Path) -> dict[str, str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = PYTHONDONTWRITEBYTECODE
    env["TMPDIR"] = str(tmpdir)
    return env


def run_cmd(args: list[str], env: dict[str, str], cwd: Path):
    proc = subprocess.run(
        args, cwd=str(cwd), env=env, capture_output=True, text=True
    )
    return proc.returncode, proc.stdout, proc.stderr


def verify_one(manifest_rel: str, env: dict[str, str]):
    """Invoke the pinned verifier exactly as a CLI caller would."""
    cmd = [
        sys.executable, "-B", "-W", "error", str(VERIFIER),
        "--manifest", manifest_rel,
    ]
    return subprocess.run(cmd, cwd=str(ROOT), env=env, capture_output=True)


def main() -> int:
    # --- hygiene: everything we write stays under ROOT ---------------------
    tmpdir = ROOT / ".tmp"
    if tmpdir.exists():
        shutil.rmtree(tmpdir)
    tmpdir.mkdir()
    CAPTURED.mkdir(parents=True, exist_ok=True)
    if REPORTS.exists():
        shutil.rmtree(REPORTS)
    REPORTS.mkdir(parents=True)
    env = make_env(tmpdir)

    # --- pinned verifier integrity -----------------------------------------
    verifier_sha_before = sha256_file(VERIFIER)
    pinned_ok = (verifier_sha_before == PINNED_SHA256)

    # --- regenerate fixtures deterministically -----------------------------
    gcode, gout, gerr = run_cmd(
        [sys.executable, "-B", "-W", "error", str(GEN), "--quiet"], env, ROOT)
    if gcode != 0:
        sys.stderr.write("fixture generator failed:\n" + gout + gerr)
        return 2
    snap_before = snapshot_fixtures()
    meta = json.loads((FIXTURES / "metadata.json").read_text(encoding="utf-8"))
    expected_cases = meta["expected"]
    case_meta = {c["id"]: c for c in meta["cases"]}
    case_ids = list(expected_cases.keys())
    assert len(case_ids) == len(set(case_ids))
    assert len(case_ids) == meta["fixture_count"]

    # --- capture --schema ---------------------------------------------------
    scmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--schema"]
    scode, sout, serr = run_cmd(scmd, env, ROOT)
    (CAPTURED / "schema.json").write_text(sout, encoding="utf-8")
    schema = json.loads(sout) if scode == 0 else {}
    schema_smoke = {
        "exit_code": scode,
        "stderr": serr,
        "version": schema.get("version"),
        "tool": schema.get("tool"),
        "has_npa_degree4": "npa_degree4" in schema.get("manifest_formats", {}),
        "manifest_kinds": sorted(schema.get("manifest_formats", {}).keys()),
    }

    # --- capture --selftest (TMPDIR is local to ROOT) ----------------------
    stcmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--selftest"]
    stcode, stout, sterr = run_cmd(stcmd, env, ROOT)
    (CAPTURED / "selftest.json").write_text(stout, encoding="utf-8")
    if sterr:
        (CAPTURED / "selftest.stderr.txt").write_text(sterr, encoding="utf-8")
    st_report = json.loads(stout) if stcode == 0 else {}
    st_inner = st_report.get("selftest", {})
    selftest_summary = {
        "exit_code": stcode,
        "ok": bool(st_report.get("ok") and st_inner.get("ok")),
        "total": st_inner.get("total", 0),
        "passed": st_inner.get("passed", 0),
        "failed": st_inner.get("failed", -1),
        "all_matched": bool(st_inner.get("tests"))
        and all(t.get("matched") for t in st_inner.get("tests", [])),
    }

    # --- per-fixture runs + assertions -------------------------------------
    cases_out = []
    exit_codes = {}
    failed_checks_map = {}
    mismatched_ids = []
    stderr_files = []
    categories = {}
    for cid in case_ids:
        exp = expected_cases[cid]
        manifest_rel = f"fixtures/manifests/{cid}.json"
        proc = verify_one(manifest_rel, env)
        (REPORTS / f"{cid}.json").write_bytes(proc.stdout)
        if proc.stderr:
            stderr_files.append(cid)
            (REPORTS / f"{cid}.stderr.txt").write_bytes(proc.stderr)
        exit_codes[cid] = proc.returncode
        mismatches = []
        observed = {
            "exit_code": proc.returncode,
            "ok": None,
            "accepted": None,
            "status": None,
            "kind": None,
            "id": None,
            "failed_checks": [],
        }
        try:
            report = json.loads(proc.stdout.decode("utf-8"))
        except Exception as exc:  # noqa: BLE001
            report = None
            mismatches.append(f"stdout_not_json:{type(exc).__name__}")
        if isinstance(report, dict):
            results = report.get("results", [])
            if report.get("tool") != "verify_lower_and_quantum.py":
                mismatches.append("report.tool")
            if report.get("version") != "1.1.0":
                mismatches.append("report.version")
            if len(results) != 1:
                mismatches.append(f"result_count:{len(results)}")
            if results:
                res = results[0]
                failed = [c["name"] for c in res.get("checks", [])
                          if not c.get("ok")]
                observed.update({
                    "ok": bool(res.get("ok")),
                    "accepted": bool(res.get("accepted")),
                    "status": res.get("status"),
                    "kind": res.get("kind"),
                    "id": res.get("id"),
                    "failed_checks": failed,
                })
                for field in ("ok", "accepted", "status", "kind", "id"):
                    if observed[field] != exp[field]:
                        mismatches.append(
                            f"{field}:expected={exp[field]!r},actual={observed[field]!r}"
                        )
                if sorted(failed) != sorted(exp["failed_checks"]):
                    mismatches.append(
                        "failed_checks:expected="
                        + repr(sorted(exp["failed_checks"]))
                        + ",actual=" + repr(sorted(failed))
                    )
                summary_block = report.get("summary", {})
                if summary_block.get("checked") != 1:
                    mismatches.append("summary.checked!=1")
        if proc.returncode != exp["exit_code"]:
            mismatches.append(
                f"exit_code:expected={exp['exit_code']},actual={proc.returncode}"
            )
        matched = not mismatches
        if not matched:
            mismatched_ids.append(cid)
        failed_checks_map[cid] = observed["failed_checks"]
        cm = case_meta[cid]
        cases_out.append({
            "id": cid,
            "category": cm["category"],
            "description": cm["description"],
            "expect": exp,
            "observed": observed,
            "matched": matched,
            "mismatches": mismatches,
        })

    for entry in cases_out:
        cat = entry["category"]
        b = categories.setdefault(cat, {"total": 0, "matched": 0})
        b["total"] += 1
        b["matched"] += 1 if entry["matched"] else 0

    # Write compact per-fixture maps (sorted keys for determinism).
    (CAPTURED / "exit_codes.json").write_text(
        json.dumps(exit_codes, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    (CAPTURED / "failed_checks.json").write_text(
        json.dumps(failed_checks_map, sort_keys=True, indent=2) + "\n",
        encoding="utf-8")

    # --- one batch invocation over all manifests ---------------------------
    bcmd = [sys.executable, "-B", "-W", "error", str(VERIFIER)]
    for cid in case_ids:
        bcmd.extend(["--manifest", f"fixtures/manifests/{cid}.json"])
    bproc = subprocess.run(bcmd, cwd=str(ROOT), env=env, capture_output=True)
    (CAPTURED / "batch_verify.json").write_bytes(bproc.stdout)
    batch_ok = True
    batch_detail = {
        "exit_code": bproc.returncode,
        "checked": None,
        "passed": None,
        "failed": None,
        "accepted_as_certificate": None,
        "results_match_per_fixture": False,
    }
    try:
        brep = json.loads(bproc.stdout.decode("utf-8"))
        brs = brep.get("results", [])
        bsum = brep.get("summary", {})
        batch_detail.update({
            "checked": bsum.get("checked"),
            "passed": bsum.get("passed"),
            "failed": bsum.get("failed"),
            "accepted_as_certificate": bsum.get("accepted_as_certificate"),
        })
        exp_ok = sum(1 for cid in case_ids if expected_cases[cid]["ok"])
        exp_acc = sum(1 for cid in case_ids if expected_cases[cid]["accepted"])
        exp_exit = 0 if exp_ok == len(case_ids) else 1
        by_id = {e["id"]: e for e in cases_out}
        match_all = (
            len(brs) == len(case_ids)
            and bsum.get("checked") == len(case_ids)
            and bsum.get("passed") == exp_ok
            and bsum.get("accepted_as_certificate") == exp_acc
            and bproc.returncode == exp_exit
        )
        for br in brs:
            # Batch results are keyed by manifest path (some rejected
            # fixtures have id=None or a whitespace id, so path stem is the
            # only stable correlation key).
            cid = Path(str(br.get("path", ""))).stem
            per = by_id.get(cid)
            if per is None:
                match_all = False
                continue
            failed = [c["name"] for c in br.get("checks", []) if not c.get("ok")]
            obs = per["observed"]
            if (
                bool(br.get("ok")) != obs["ok"]
                or bool(br.get("accepted")) != obs["accepted"]
                or br.get("status") != obs["status"]
                or br.get("kind") != obs["kind"]
                or br.get("id") != obs["id"]
                or sorted(failed) != sorted(obs["failed_checks"])
            ):
                match_all = False
        batch_detail["results_match_per_fixture"] = match_all
        batch_ok = match_all
    except Exception as exc:  # noqa: BLE001
        batch_detail["parse_error"] = f"{type(exc).__name__}: {exc}"
        batch_ok = False

    # --- determinism: regenerate and compare bytes -------------------------
    gcode2, gout2, gerr2 = run_cmd(
        [sys.executable, "-B", "-W", "error", str(GEN), "--quiet"], env, ROOT)
    snap_after = snapshot_fixtures()
    det_mismatches = []
    if gcode2 != 0:
        det_mismatches.append("regeneration_failed")
    for rel in sorted(set(snap_before) | set(snap_after)):
        if snap_before.get(rel) != snap_after.get(rel):
            det_mismatches.append(rel)
    determinism = {
        "files_checked": len(snap_before),
        "regeneration_exit_code": gcode2,
        "byte_identical_after_regen": (not det_mismatches),
        "mismatched_files": det_mismatches,
    }

    # --- also assert captured reports match a second run -------------------
    # (byte-for-byte deterministic stdout on a sample of complex fixtures)
    repeat_ids = [
        "pos_001_baseline_upper",
        "pos_003_npz_keyed_matrix",
        "neg_receipt_010_eigenvalues_negative",
        "neg_mat_014_nonpsd",
        "neg_json_001_duplicate_key",
    ]
    repeat_ok = True
    repeat_detail = {}
    for cid in repeat_ids:
        proc = verify_one(f"fixtures/manifests/{cid}.json", env)
        same = proc.stdout == (REPORTS / f"{cid}.json").read_bytes()
        repeat_detail[cid] = same
        repeat_ok = repeat_ok and same

    # --- final hygiene ------------------------------------------------------
    verifier_sha_after = sha256_file(VERIFIER)
    if tmpdir.exists():
        shutil.rmtree(tmpdir)
    pycache = sorted(p.relative_to(ROOT).as_posix()
                     for p in ROOT.rglob("__pycache__"))
    pyc = sorted(p.relative_to(ROOT).as_posix()
                 for p in ROOT.rglob("*.pyc"))
    tmp_left = tmpdir.exists()
    hygiene = {
        "verifier_sha256_before": verifier_sha_before,
        "verifier_sha256_after": verifier_sha_after,
        "verifier_unchanged": verifier_sha_before == verifier_sha_after,
        "verifier_matches_pinned_sha256": pinned_ok,
        "pycache_paths": pycache,
        "pyc_paths": pyc,
        "tmpdir_removed": not tmp_left,
        "stderr_files": stderr_files,
    }
    hygiene_ok = (
        pinned_ok
        and verifier_sha_before == verifier_sha_after
        and not pycache and not pyc and not tmp_left
        and not stderr_files
    )

    schema_ok = (
        schema_smoke["exit_code"] == 0
        and schema_smoke["version"] == "1.1.0"
        and schema_smoke["has_npa_degree4"]
    )
    selftest_ok = (
        selftest_summary["exit_code"] == 0
        and selftest_summary["ok"]
        and selftest_summary["failed"] == 0
        and selftest_summary["total"] >= 60
        and selftest_summary["passed"] == selftest_summary["total"]
        and selftest_summary["all_matched"]
    )
    assertions_passed = sum(1 for e in cases_out if e["matched"])
    assertions_failed = len(cases_out) - assertions_passed
    all_ok = (
        assertions_failed == 0
        and batch_ok
        and determinism["byte_identical_after_regen"]
        and repeat_ok
        and hygiene_ok
        and schema_ok
        and selftest_ok
    )

    exp_acc_n = sum(1 for cid in case_ids if expected_cases[cid]["accepted"])
    obs_acc_n = sum(1 for e in cases_out if e["observed"]["accepted"])
    exp_ok_n = sum(1 for cid in case_ids if expected_cases[cid]["ok"])
    obs_ok_n = sum(1 for e in cases_out if e["observed"]["ok"])
    summary = {
        "schema": "qd-p6-w04-npa04-suite-summary/1",
        "tool": "verify_lower_and_quantum.py",
        "verifier_version": schema_smoke["version"],
        "verifier_sha256": verifier_sha_before,
        "verifier_pinned_sha256": PINNED_SHA256,
        "verifier_pinned_sha256_ok": pinned_ok,
        "all_ok": bool(all_ok),
        "fixture_count": len(case_ids),
        "matrix_fixture_count": len(meta["matrix_sha256"]),
        "expected_ok_true": exp_ok_n,
        "observed_ok_true": obs_ok_n,
        "expected_accepted_certificates": exp_acc_n,
        "observed_accepted_certificates": obs_acc_n,
        "assertions_passed": assertions_passed,
        "assertions_failed": assertions_failed,
        "mismatched_ids": mismatched_ids,
        "categories": {k: categories[k] for k in sorted(categories)},
        "schema_smoke": schema_smoke,
        "selftest": selftest_summary,
        "batch": batch_detail,
        "batch_ok": batch_ok,
        "repeat_run_byte_identical": repeat_detail,
        "repeat_run_all_identical": repeat_ok,
        "determinism": determinism,
        "hygiene": hygiene,
        "hygiene_ok": hygiene_ok,
        "cases": cases_out,
    }
    (CAPTURED / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + "\n",
        encoding="utf-8")
    # Convenience table (also deterministic).
    lines = [
        "# qd-p6-w04 npa_degree4 adversarial fixture results",
        "",
        f"verifier sha256: `{verifier_sha_before}` (pinned ok: {pinned_ok})",
        f"fixtures: {len(case_ids)}; matched expectations: "
        f"{assertions_passed}/{len(case_ids)}",
        f"expected accepted certificates: {exp_acc_n}; observed: {obs_acc_n}",
        f"expected ok=true: {exp_ok_n}; observed: {obs_ok_n}",
        f"batch ok: {batch_ok}; determinism: "
        f"{determinism['byte_identical_after_regen']}; hygiene ok: {hygiene_ok}",
        f"selftest: {selftest_summary['passed']}/{selftest_summary['total']} "
        f"(exit {selftest_summary['exit_code']})",
        "",
        "| fixture | category | exit | ok | accepted | status | failed_checks | matched |",
        "| :--- | :--- | ---: | :--- | :--- | :--- | :--- | :--- |",
    ]
    for e in cases_out:
        obs = e["observed"]
        fc = ", ".join(obs["failed_checks"]) if obs["failed_checks"] else "(none)"
        lines.append(
            f"| `{e['id']}` | {e['category']} | {obs['exit_code']} | "
            f"{obs['ok']} | {obs['accepted']} | {obs['status']} | {fc} | "
            f"{'YES' if e['matched'] else 'NO'} |"
        )
    (CAPTURED / "RESULTS_TABLE.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    tsv = ["fixture\tfixture_exit\tok\taccepted\tstatus\tfailed_checks"]
    for e in cases_out:
        obs = e["observed"]
        fc = ",".join(obs["failed_checks"]) if obs["failed_checks"] else "-"
        tsv.append(
            f"{e['id']}\t{obs['exit_code']}\tok={obs['ok']}\t"
            f"acc={obs['accepted']}\t{obs['status']}\t{fc}"
        )
    (CAPTURED / "OUTCOMES.tsv").write_text(
        "\n".join(tsv) + "\n", encoding="utf-8")

    # --- console summary ----------------------------------------------------
    print(f"campaign root: {CAMPAIGN_ROOT}")
    print(f"worker root:   {ROOT}")
    print(f"verifier:      {VERIFIER}")
    print(f"verifier sha256 pinned ok: {pinned_ok}")
    print(f"fixtures: {len(case_ids)} (matrix files: {len(meta['matrix_sha256'])})")
    print(f"assertions matched: {assertions_passed}/{len(case_ids)}")
    print(f"expected accepted certificates: {exp_acc_n}; observed: {obs_acc_n}")
    print(f"expected ok=true: {exp_ok_n}; observed: {obs_ok_n}")
    print(f"batch_ok={batch_ok} determinism_ok="
          f"{determinism['byte_identical_after_regen']} "
          f"repeat_ok={repeat_ok} hygiene_ok={hygiene_ok} "
          f"schema_ok={schema_ok} selftest_ok={selftest_ok}")
    if mismatched_ids:
        print("MISMATCHES:")
        for e in cases_out:
            if not e["matched"]:
                print(f"  {e['id']}: {e['mismatches']}")
    if all_ok:
        print("PASS: every fixture matched its expected outcome; "
              "all infrastructure assertions passed.")
        return 0
    print("FAIL: at least one assertion failed; see captured/summary.json")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
