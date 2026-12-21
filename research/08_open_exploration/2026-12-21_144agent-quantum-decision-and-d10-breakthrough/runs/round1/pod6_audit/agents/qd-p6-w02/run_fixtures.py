#!/usr/bin/env python3
"""Deterministic adversarial fixture runner for checks/verify_lower_and_quantum.py (discrete_z7).

For every fixture in fixtures_manifest.json:
  * executes the pinned verifier as a fresh subprocess from the campaign root with
      CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
      --witness <fixture>
  * saves the exact stdout JSON under outputs/<name>.stdout.json and exact stderr
    under outputs/<name>.stderr.txt;
  * runs the same invocation a second time and requires byte-identical exit code,
    stdout, and stderr (determinism);
  * asserts expected accept/reject, exit code, result kind, witness id, the exact
    ordered list of checks executed, exact failed_checks and failed detail values,
    sha256 echo, and double-method agreement details;
  * always records what actually happened in outputs/results.json.

Two multi-witness invocation tests (duplicate witness_id; mixed positive+negative)
are run the same way and saved as outputs/invocation_<name>.stdout.json.

No writes occur outside this agent directory.  Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_fixtures.py
Exit code 0 iff every assertion in the whole suite holds.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
REL_PREFIX = "runs/round1/pod6_audit/agents/qd-p6-w02"
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
PINNED_VERIFIER_SHA256 = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
MANIFEST_PATH = HERE / "fixtures_manifest.json"
FIXTURES_DIR = HERE / "fixtures"
BATCH_DIR = HERE / "fixtures_batch"
OUTPUTS_DIR = HERE / "outputs"
TMP_DIR = OUTPUTS_DIR / "tmp"
GENERATOR = HERE / "generate_fixtures.py"

BASE_ENV = dict(os.environ)
BASE_ENV["CUDA_VISIBLE_DEVICES"] = ""
BASE_ENV["PYTHONDONTWRITEBYTECODE"] = "1"
BASE_ENV["PYTHONHASHSEED"] = "0"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def run_verifier(args):
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    env = dict(BASE_ENV)
    env["TMPDIR"] = str(TMP_DIR)
    cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER)] + list(args)
    proc = subprocess.run(cmd, cwd=str(CAMPAIGN), env=env, capture_output=True)
    return proc.returncode, proc.stdout, proc.stderr, cmd


def compact_detail(detail, limit=180):
    text = json.dumps(detail, ensure_ascii=True) if not isinstance(detail, str) else detail
    text = text.replace("\n", " ").replace("|", "\\|")
    if len(text) > limit:
        text = text[: limit - 1] + "…"
    return text


def main() -> int:
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)
    failures = []

    def global_fail(msg):
        failures.append(msg)

    # ---- pinned verifier provenance ----------------------------------------
    if not VERIFIER.is_file():
        global_fail(f"missing pinned verifier {VERIFIER}")
        print("FAIL:", failures[-1], file=sys.stderr)
        return 1
    verifier_sha = sha256_bytes(VERIFIER.read_bytes())
    if verifier_sha != PINNED_VERIFIER_SHA256:
        global_fail(f"verifier sha256 mismatch: {verifier_sha} != {PINNED_VERIFIER_SHA256}")

    # ---- fixture generator byte-identity check -----------------------------
    gen = subprocess.run(
        [PYTHON, "-B", "-W", "error", str(GENERATOR), "--check"],
        cwd=str(HERE), env=dict(BASE_ENV), capture_output=True,
    )
    if gen.returncode != 0:
        global_fail("generate_fixtures.py --check failed: "
                    + gen.stderr.decode("utf-8", "replace").strip())

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    fixtures = manifest["fixtures"]
    expected_fixture_files = {f["file"] for f in fixtures}
    actual_fixture_files = {p.name for p in FIXTURES_DIR.iterdir()
                            if p.is_file() and p.suffix == ".json"}
    if actual_fixture_files != expected_fixture_files:
        global_fail("fixtures directory does not match manifest: "
                    f"extra={sorted(actual_fixture_files - expected_fixture_files)} "
                    f"missing={sorted(expected_fixture_files - actual_fixture_files)}")
    for f in fixtures:
        data = (FIXTURES_DIR / f["file"]).read_bytes()
        if sha256_bytes(data) != f["sha256"] or len(data) != f["bytes"]:
            global_fail(f"fixture bytes/hash mismatch for {f['file']}")
    batch_meta = {b["file"]: b for b in manifest.get("batch_fixtures", [])}
    for fname, meta in batch_meta.items():
        data = (BATCH_DIR / fname).read_bytes()
        if sha256_bytes(data) != meta["sha256"] or len(data) != meta["bytes"]:
            global_fail(f"batch fixture bytes/hash mismatch for {fname}")

    # ---- schema capture -----------------------------------------------------
    schema_rc, schema_out, schema_err, _ = run_verifier(["--schema"])
    (OUTPUTS_DIR / "schema.json").write_bytes(schema_out)
    (OUTPUTS_DIR / "schema.stderr.txt").write_bytes(schema_err)
    schema = json.loads(schema_out.decode("utf-8")) if schema_out else {}
    if schema_rc != 0 or schema_err != b"":
        global_fail(f"--schema rc={schema_rc} stderr={schema_err!r}")
    if schema.get("tool") != "verify_lower_and_quantum.py" or schema.get("version") != "1.1.0":
        global_fail(f"unexpected verifier identity: {schema.get('tool')!r} {schema.get('version')!r}")
    if "discrete_z7" not in schema.get("witness_format", {}):
        global_fail("schema missing witness_format.discrete_z7")

    # ---- verifier self-test capture (writes only to TMPDIR under our dir) --
    selftest_rc, selftest_out, selftest_err, _ = run_verifier(["--selftest"])
    (OUTPUTS_DIR / "verifier_selftest.json").write_bytes(selftest_out)
    (OUTPUTS_DIR / "verifier_selftest.stderr.txt").write_bytes(selftest_err)
    st_report = json.loads(selftest_out.decode("utf-8")) if selftest_out else {}
    st = st_report.get("selftest", {})
    selftest_ok = bool(
        selftest_rc == 0 and selftest_err == b"" and st_report.get("ok") is True
        and st.get("ok") is True and st.get("failed") == 0
        and st.get("passed") == st.get("total") and st.get("total", 0) >= 60
        and all(t.get("matched") for t in st.get("tests", []))
    )
    if not selftest_ok:
        global_fail(f"--selftest failed: rc={selftest_rc} stderr={selftest_err[:500]!r} "
                    f"summary={ {k: st.get(k) for k in ('ok', 'total', 'passed', 'failed')} }")

    # ---- remove stale per-fixture captures from earlier runs --------------
    expected_output_names = set()
    for f in fixtures:
        expected_output_names.add(f["name"] + ".stdout.json")
        expected_output_names.add(f["name"] + ".stderr.txt")
    for p in sorted(OUTPUTS_DIR.iterdir()):
        if p.is_file() and (p.name.endswith(".stdout.json") or p.name.endswith(".stderr.txt")):
            if p.name.startswith("schema.") or p.name.startswith("verifier_selftest."):
                continue
            if p.name.startswith("invocation_"):
                continue
            if p.name not in expected_output_names:
                p.unlink()

    fixture_records = []
    n_matched = 0

    for idx, f in enumerate(fixtures, start=1):
        name = f["name"]
        expect = f["expect"]
        rel = REL_PREFIX + "/fixtures/" + f["file"]
        raw = (FIXTURES_DIR / f["file"]).read_bytes()

        rc1, out1, err1, cmd = run_verifier(["--witness", rel])
        rc2, out2, err2, _ = run_verifier(["--witness", rel])
        deterministic = (rc1 == rc2 and out1 == out2 and err1 == err2)

        (OUTPUTS_DIR / (name + ".stdout.json")).write_bytes(out1)
        (OUTPUTS_DIR / (name + ".stderr.txt")).write_bytes(err1)

        asserts = []

        def check(cond, msg):
            if not cond:
                asserts.append(msg)

        check(deterministic, "second run not byte-identical")
        check(rc1 == expect["exit_code"], f"exit code {rc1} != expected {expect['exit_code']}")
        check(err1 == b"", f"stderr not empty: {err1[:300]!r}")

        try:
            report = json.loads(out1.decode("utf-8"))
        except Exception as exc:  # pragma: no cover
            report = None
            check(False, f"stdout is not valid JSON: {exc}")
        if report is None:
            report = {}

        accepted = bool(expect["accepted"])
        check(report.get("tool") == schema.get("tool"), "report tool mismatch")
        check(report.get("version") == schema.get("version"), "report version mismatch")
        check(report.get("mode") == ["verify"], f"report mode {report.get('mode')!r}")
        check(report.get("ok") is expect["ok"], f"report ok {report.get('ok')!r}")
        expected_summary = {
            "checked": 1,
            "passed": 1 if accepted else 0,
            "failed": 0 if accepted else 1,
            "accepted_as_certificate": 1 if accepted else 0,
        }
        check(report.get("summary") == expected_summary,
              f"summary {report.get('summary')!r} != {expected_summary!r}")
        results = report.get("results", [])
        check(len(results) == 1, f"results length {len(results)} != 1")
        result = results[0] if results else {}
        checks = result.get("checks", [])
        actual_check_names = [c.get("name") for c in checks]
        actual_failed = [c.get("name") for c in checks if not c.get("ok")]
        actual_failed_details = {c.get("name"): c.get("detail")
                                 for c in checks if not c.get("ok")}
        actual_details = result.get("details", {})

        check(result.get("kind") == expect["result_kind"],
              f"result kind {result.get('kind')!r} != {expect['result_kind']!r}")
        check(result.get("id") == expect["id"],
              f"result id {result.get('id')!r} != {expect['id']!r}")
        check(result.get("path") == rel, f"result path {result.get('path')!r} != {rel!r}")
        check(result.get("ok") is expect["ok"], f"result ok {result.get('ok')!r}")
        check(result.get("accepted") is expect["accepted"], f"result accepted {result.get('accepted')!r}")
        check(result.get("status") == expect["status"],
              f"result status {result.get('status')!r} != {expect['status']!r}")
        check(actual_check_names == expect["check_names"],
              f"check names {actual_check_names!r} != expected {expect['check_names']!r}")
        check(actual_failed == expect["failed_checks"],
              f"failed_checks {actual_failed!r} != expected {expect['failed_checks']!r}")
        for cname, expected_detail in expect["failed_details"].items():
            check(cname in actual_failed_details,
                  f"expected failed check {cname} absent from actual failures")
            if cname in actual_failed_details:
                check(actual_failed_details[cname] == expected_detail,
                      f"failed detail[{cname}] = {actual_failed_details[cname]!r} "
                      f"!= expected {expected_detail!r}")
        # every failed check must be covered by either exact detail or a substring rule
        covered = set(expect["failed_details"]) | set(expect["detail_substrings"])
        check(set(actual_failed) == covered,
              f"failed checks {actual_failed} not fully covered by expectations {sorted(covered)}")
        for cname, subs in expect["detail_substrings"].items():
            detail_text = actual_failed_details.get(cname)
            if not isinstance(detail_text, str):
                check(False, f"failed detail[{cname}] is not a string: {detail_text!r}")
            else:
                for sub in subs:
                    check(sub in detail_text,
                          f"detail[{cname}] {detail_text!r} lacks expected substring {sub!r}")
        check(actual_details.get("sha256") == f["sha256"],
              f"details.sha256 {actual_details.get('sha256')!r} != fixture sha {f['sha256']!r}")

        method_a = expect.get("method_a")
        if method_a is not None:
            methods = actual_details.get("methods", {})
            check(methods.get("bigint") == method_a,
                  f"bigint method {methods.get('bigint')!r} != {method_a!r}")
            check(methods.get("direct") == "direct_bucketed_cyclic_chebyshev",
                  f"direct method {methods.get('direct')!r}")
            fixture_obj = json.loads(raw.decode("utf-8"))
            check(actual_details.get("bigint_point_count") == len(fixture_obj["points"]),
                  f"bigint_point_count {actual_details.get('bigint_point_count')!r} "
                  f"!= {len(fixture_obj['points'])}")
        else:
            check("methods" not in actual_details, "methods present although conflict stage should be skipped")

        if "methods_agree" in expect["check_names"]:
            big_fail = "conflict_bigint_bitmask" in actual_failed
            dir_fail = "conflict_direct_cyclic" in actual_failed
            ma = next((c for c in checks if c.get("name") == "methods_agree"), None)
            if ma is None:
                check(False, "methods_agree check missing")
            else:
                check(ma.get("ok") is (big_fail == dir_fail),
                      f"methods_agree.ok {ma.get('ok')!r} inconsistent with conflict flags")
                check(ma.get("detail") == {"bigint_conflict": big_fail, "direct_conflict": dir_fail},
                      f"methods_agree.detail {ma.get('detail')!r} inconsistent")
        if accepted:
            bc = actual_details.get("bound_certificate", {})
            fixture_obj = json.loads(raw.decode("utf-8"))
            check(bc.get("valid_input") is True, "bound_certificate.valid_input not true for positive")
            check(bc.get("M") == len(fixture_obj["points"]), "bound_certificate.M mismatch")
            check(bc.get("d") == fixture_obj["d"], "bound_certificate.d mismatch")

        matched = len(asserts) == 0
        if matched:
            n_matched += 1
        else:
            for a in asserts:
                global_fail(f"fixture {name}: {a}")

        fixture_records.append({
            "index": idx,
            "name": name,
            "category": f["category"],
            "description": f["description"],
            "fixture_file": rel,
            "fixture_sha256": f["sha256"],
            "expect": expect,
            "actual": {
                "exit_code": rc1,
                "stderr_empty": err1 == b"",
                "report_sha256": sha256_bytes(out1),
                "report_bytes": len(out1),
                "tool": report.get("tool"),
                "version": report.get("version"),
                "report_ok": report.get("ok"),
                "summary": report.get("summary"),
                "result_kind": result.get("kind"),
                "id": result.get("id"),
                "path": result.get("path"),
                "ok": result.get("ok"),
                "accepted": result.get("accepted"),
                "status": result.get("status"),
                "check_names": actual_check_names,
                "failed_checks": actual_failed,
                "failed_details": actual_failed_details,
                "result_details": actual_details,
            },
            "deterministic_exact_across_two_runs": deterministic,
            "assertions_failed": asserts,
            "matched": matched,
        })

    # ---- multi-witness invocation tests ------------------------------------
    base_valid_checks = [
        "schema.kind", "schema.witness_id", "schema.source", "schema.d",
        "schema.claimed_M", "schema.claimed_M_matches", "schema.points_integer_range",
        "duplicates_unique", "conflict_bigint_bitmask", "conflict_direct_cyclic",
        "methods_agree",
    ]
    invocation_records = []

    def run_invocation(name, witness_rels, check_fn):
        args = []
        for rel in witness_rels:
            args += ["--witness", rel]
        rc1, out1, err1, _ = run_verifier(args)
        rc2, out2, err2, _ = run_verifier(args)
        deterministic = (rc1 == rc2 and out1 == out2 and err1 == err2)
        (OUTPUTS_DIR / f"invocation_{name}.stdout.json").write_bytes(out1)
        (OUTPUTS_DIR / f"invocation_{name}.stderr.txt").write_bytes(err1)
        asserts = []
        try:
            report = json.loads(out1.decode("utf-8"))
        except Exception as exc:
            report = {}
            asserts.append(f"stdout invalid JSON: {exc}")

        def check(cond, msg):
            if not cond:
                asserts.append(msg)

        check(deterministic, "second run not byte-identical")
        check(err1 == b"", f"stderr not empty: {err1[:300]!r}")
        if report:
            check_fn(report, check)
        for a in asserts:
            global_fail(f"invocation {name}: {a}")
        invocation_records.append({
            "name": name,
            "witnesses": witness_rels,
            "actual_exit_code": rc1,
            "stderr_empty": err1 == b"",
            "report_sha256": sha256_bytes(out1),
            "report": report,
            "deterministic_exact_across_two_runs": deterministic,
            "assertions_failed": asserts,
            "matched": len(asserts) == 0,
        })

    def check_duplicate_id(report, check):
        check(report.get("ok") is False, "report.ok should be false")
        check(report.get("summary") == {"checked": 2, "passed": 0, "failed": 2,
                                        "accepted_as_certificate": 0},
              f"summary {report.get('summary')!r}")
        results = report.get("results", [])
        check(len(results) == 2, f"results length {len(results)}")
        for res in results:
            checks = res.get("checks", [])
            failed = [c["name"] for c in checks if not c.get("ok")]
            check(res.get("kind") == "discrete_z7", f"kind {res.get('kind')!r}")
            check(res.get("id") == "p6w02-batch_dup_id_shared", f"id {res.get('id')!r}")
            check(res.get("ok") is False and res.get("accepted") is False
                  and res.get("status") == "rejected", "duplicate-id result not fully rejected")
            check([c["name"] for c in checks] == base_valid_checks + ["global.unique_id"],
                  f"check names {[c['name'] for c in checks]!r}")
            check(failed == ["global.unique_id"], f"failed checks {failed!r}")
            gu = next((c for c in checks if c.get("name") == "global.unique_id"), {})
            check(gu.get("detail") == "id 'p6w02-batch_dup_id_shared' appears in 2 objects",
                  f"global.unique_id detail {gu.get('detail')!r}")

    def check_mixed(report, check):
        check(report.get("ok") is False, "report.ok should be false for mixed batch")
        check(report.get("summary") == {"checked": 2, "passed": 1, "failed": 1,
                                        "accepted_as_certificate": 1},
              f"summary {report.get('summary')!r}")
        results = report.get("results", [])
        check(len(results) == 2, f"results length {len(results)}")
        if len(results) != 2:
            return
        a, b = results
        check(a.get("accepted") is True and a.get("ok") is True and a.get("status") == "verified",
              "positive member not accepted")
        check(a.get("id") == "p6w02-batch_mixed_positive_unique", f"positive id {a.get('id')!r}")
        check([c["name"] for c in a.get("checks", [])] == base_valid_checks,
              "positive member check names changed")
        check(all(c.get("ok") for c in a.get("checks", [])), "positive member has a failed check")
        check(b.get("accepted") is False and b.get("ok") is False and b.get("status") == "rejected",
              "negative member not rejected")
        check(b.get("id") == "p6w02-batch_mixed_negative_unique", f"negative id {b.get('id')!r}")
        check([c["name"] for c in b.get("checks", []) if not c.get("ok")]
              == ["schema.claimed_M_matches"], "negative member failed checks changed")
        bmatch = next((c for c in b.get("checks", [])
                       if c.get("name") == "schema.claimed_M_matches"), None)
        check(bmatch is not None
              and bmatch.get("detail") == "claimed_M=9 len(points)=3",
              "negative member claimed_M_matches detail mismatch")

    run_invocation(
        "duplicate_witness_id_pair",
        [REL_PREFIX + "/fixtures_batch/dup_id_a.json",
         REL_PREFIX + "/fixtures_batch/dup_id_b.json"],
        check_duplicate_id,
    )
    run_invocation(
        "mixed_positive_negative_pair",
        [REL_PREFIX + "/fixtures_batch/mixed_positive.json",
         REL_PREFIX + "/fixtures_batch/mixed_negative.json"],
        check_mixed,
    )

    # ---- hygiene: no bytecode / binaries in our directory ------------------
    pycache = sorted(str(p.relative_to(HERE)) for p in HERE.rglob("__pycache__"))
    pyc = sorted(str(p.relative_to(HERE)) for p in HERE.rglob("*.py[co]"))
    so = sorted(str(p.relative_to(HERE)) for p in HERE.rglob("*.so"))
    if pycache or pyc or so:
        global_fail(f"bytecode/binary artifacts present: pycache={pycache} pyc={pyc} so={so}")
    # TMPDIR should be empty after TemporaryDirectory cleanup; remove if empty.
    if TMP_DIR.is_dir():
        leftovers = list(TMP_DIR.iterdir())
        if leftovers:
            global_fail(f"TMPDIR not empty: {[p.name for p in leftovers]}")
        else:
            TMP_DIR.rmdir()

    # ---- summary -----------------------------------------------------------
    n_total = len(fixture_records)
    n_pos = sum(1 for r in fixture_records if r["expect"]["accepted"])
    n_neg = n_total - n_pos
    n_det = sum(1 for r in fixture_records if r["deterministic_exact_across_two_runs"])
    n_inv = len(invocation_records)
    n_inv_det = sum(1 for r in invocation_records if r["deterministic_exact_across_two_runs"])
    overall_ok = (not failures and n_matched == n_total
                  and all(r["matched"] for r in invocation_records)
                  and selftest_ok and verifier_sha == PINNED_VERIFIER_SHA256)

    results = {
        "suite": manifest["suite"],
        "runner": "run_fixtures.py",
        "runner_sha256": sha256_bytes(Path(__file__).resolve().read_bytes()),
        "generator_sha256": sha256_bytes(GENERATOR.read_bytes()),
        "fixture_manifest_sha256": sha256_bytes(MANIFEST_PATH.read_bytes()),
        "campaign_root_note": "verifier invoked with cwd=campaign root; witness paths are relative to it",
        "pinned_verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "sha256": verifier_sha,
            "sha256_matches_pinned": verifier_sha == PINNED_VERIFIER_SHA256,
            "tool": schema.get("tool"),
            "version": schema.get("version"),
            "schema_sha256": sha256_bytes(schema_out),
        },
        "interpreter": PYTHON,
        "invocation": {
            "argv": [PYTHON, "-B", "-W", "error", "checks/verify_lower_and_quantum.py",
                     "--witness", "<relative fixture path>"],
            "env": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
                    "PYTHONHASHSEED": "0"},
            "cwd": "campaign_root",
        },
        "verifier_selftest": {
            "ok": selftest_ok,
            "exit_code": selftest_rc,
            "stderr_empty": selftest_err == b"",
            "total": st.get("total"),
            "passed": st.get("passed"),
            "failed": st.get("failed"),
            "capture": "outputs/verifier_selftest.json",
        },
        "summary": {
            "fixtures_total": n_total,
            "positives_expected_accepted": n_pos,
            "negatives_expected_rejected": n_neg,
            "fixtures_matched": n_matched,
            "fixtures_mismatched": n_total - n_matched,
            "fixtures_deterministic_two_runs": n_det,
            "invocation_tests": n_inv,
            "invocation_tests_matched": sum(1 for r in invocation_records if r["matched"]),
            "invocation_tests_deterministic": n_inv_det,
            "assertions_failed_total": len(failures),
            "overall_ok": overall_ok,
        },
        "failures": failures,
        "fixtures": fixture_records,
        "invocation_tests": invocation_records,
    }
    results_bytes = (json.dumps(results, indent=2, ensure_ascii=True) + "\n").encode("utf-8")
    (OUTPUTS_DIR / "results.json").write_bytes(results_bytes)

    # ---- human-readable summary -------------------------------------------
    lines = []
    lines.append("# qd-p6-w02 discrete_z7 adversarial fixture results")
    lines.append("")
    lines.append(f"- Suite: `{manifest['suite']}`")
    lines.append(f"- Pinned verifier: `checks/verify_lower_and_quantum.py` "
                 f"sha256 `{verifier_sha}`")
    lines.append(f"- Verifier `--selftest`: ok={selftest_ok} "
                 f"{st.get('passed')}/{st.get('total')} matched")
    lines.append(f"- Fixtures: {n_pos} positive (accept) + {n_neg} negative (reject) = {n_total}; "
                 f"matched {n_matched}/{n_total}")
    lines.append(f"- Multi-witness invocation tests: "
                 f"{sum(1 for r in invocation_records if r['matched'])}/{n_inv} matched")
    lines.append(f"- Every fixture executed twice; byte-identical runs: {n_det}/{n_total} "
                 f"(invocation tests {n_inv_det}/{n_inv})")
    lines.append(f"- Overall: {'PASS' if overall_ok else 'FAIL'} "
                 f"(assertions failed: {len(failures)})")
    lines.append("")
    lines.append("| # | fixture | category | expected | exit | failed_checks | failed detail (exact; parse-error detail truncated) |")
    lines.append("|---:|---|---|---|---:|---|---|")
    for r in fixture_records:
        exp = r["expect"]
        act = r["actual"]
        if exp["accepted"]:
            lines.append(f"| {r['index']} | `{r['name']}` | {r['category']} | accept | "
                         f"{act['exit_code']} | — | — |")
        else:
            failed = "<br>".join(f"`{n}`" for n in act["failed_checks"])
            detail_parts = []
            for n in act["failed_checks"]:
                d = act["failed_details"].get(n)
                detail_parts.append(f"`{n}`: `{compact_detail(d)}`")
            lines.append(f"| {r['index']} | `{r['name']}` | {r['category']} | reject | "
                         f"{act['exit_code']} | {failed} | {'<br>'.join(detail_parts)} |")
    lines.append("")
    lines.append("## Multi-witness invocation tests")
    lines.append("")
    for inv in invocation_records:
        lines.append(f"- `{inv['name']}`: exit {inv['actual_exit_code']}, matched={inv['matched']}, "
                     f"deterministic={inv['deterministic_exact_across_two_runs']}, "
                     f"report `outputs/invocation_{inv['name']}.stdout.json`")
    lines.append("")
    lines.append("Full exact per-fixture outputs are in `outputs/<fixture>.stdout.json` "
                 "(byte-exact stdout of the pinned verifier) and `outputs/<fixture>.stderr.txt` "
                 "(empty for all fixtures). `outputs/results.json` holds every expectation, "
                 "actual failed check/detail, sha256, and assertion outcome.")
    lines.append("")
    (OUTPUTS_DIR / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")

    if failures:
        for msg in failures:
            print("FAIL:", msg, file=sys.stderr)
    print(f"{'PASS' if overall_ok else 'FAIL'}: {n_matched}/{n_total} fixtures matched "
          f"({n_pos} expected accept, {n_neg} expected reject); "
          f"{sum(1 for r in invocation_records if r['matched'])}/{n_inv} invocation tests; "
          f"double-run identical {n_det}/{n_total}; verifier sha256 {verifier_sha[:16]}…; "
          f"selftest {st.get('passed')}/{st.get('total')}")
    return 0 if overall_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
