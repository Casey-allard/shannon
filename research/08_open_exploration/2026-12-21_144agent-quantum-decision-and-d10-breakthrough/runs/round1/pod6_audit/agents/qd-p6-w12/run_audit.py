#!/usr/bin/env python3
"""qd-p6-w12 audit driver.

Runs:
  * the independent exact Fraction torus checker (independent_torus_checker.py)
    on 42 generated fixtures;
  * the half-grid / integer-LCM equivalence tests;
  * the pinned checks/verify_lower_and_quantum.py v1.1.0 as a fresh subprocess
    (--schema, --selftest, all fixtures, positive-only, negative-only);
  * a structured cross-check of verdicts, failed checks, conflict pairs,
    methods, pair counts and exact bound certificates.

All outputs are written under outputs/ in this agent directory.  No verifier
code is imported; only its CLI is invoked as a subprocess.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import independent_torus_checker as itc

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
VERIFIER = CAMP / "checks" / "verify_lower_and_quantum.py"
VERIFIER_SHA256_EXPECTED = (
    "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
)
VERIFIER_VERSION_EXPECTED = "1.1.0"
OUT = HERE / "outputs"
FIX = HERE / "fixtures"
TMP = HERE / "tmp_work"
PYTHON = sys.executable
SCHEMA_CLAIM_LIMIT = 2_000_000
ACTUAL_CODE_LIMIT = 120_000

EXPECTED_CONFLICT_PAIRS = {
    "neg_d1_near_below1.json": [0, 1],
    "neg_d1_wrap_conflict.json": [0, 1],
    "neg_d1_duplicate_equal_fraction.json": [0, 1],
    "neg_d2_all_coords_close.json": [0, 1],
    "neg_d2_wrap_plus_close.json": [0, 1],
    "neg_d5_M221_conflict_lcm_branch.json": [0, 220],
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_bytes(path: Path, data: bytes) -> None:
    path.write_bytes(data)


def write_json(path: Path, obj) -> None:
    path.write_text(
        json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


class Audit:
    def __init__(self):
        self.total = 0
        self.passed = 0
        self.failures = []

    def check(self, cond, label, detail=None) -> bool:
        self.total += 1
        if cond:
            self.passed += 1
            return True
        self.failures.append({"label": label, "detail": detail})
        return False


def run_python(script, args, cwd=HERE):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["TMPDIR"] = str(TMP)
    proc = subprocess.run(
        [PYTHON, "-B", "-W", "error", str(script), *args],
        cwd=str(cwd),
        env=env,
        capture_output=True,
    )
    return proc.returncode, proc.stdout, proc.stderr


def run_verifier(args, cwd=HERE):
    return run_python(VERIFIER, args, cwd=cwd)


def failed_check_names(result):
    return [c["name"] for c in result.get("checks", []) if not c.get("ok")]


def failed_check_detail(result, name):
    for c in result.get("checks", []):
        if c.get("name") == name and not c.get("ok"):
            return c.get("detail")
    return None


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    audit = Audit()

    expected_manifest = json.loads((FIX / "expected.json").read_text(encoding="utf-8"))
    entries = expected_manifest["fixtures"]
    by_file = {e["file"]: e for e in entries}

    # ------------------------------------------------------------------
    # Verifier provenance and interface
    # ------------------------------------------------------------------
    verifier_bytes = VERIFIER.read_bytes()
    verifier_sha = sha256_bytes(verifier_bytes)
    audit.check(verifier_sha == VERIFIER_SHA256_EXPECTED,
                "verifier.sha256_matches_pinned_v110",
                {"actual": verifier_sha, "expected": VERIFIER_SHA256_EXPECTED})

    rc, out, err = run_verifier(["--schema"])
    write_bytes(OUT / "verifier_schema.json", out)
    write_bytes(OUT / "verifier_schema.stderr", err)
    schema = json.loads(out.decode("utf-8"))
    audit.check(rc == 0, "verifier.schema_exit_zero", {"rc": rc})
    audit.check(err == b"", "verifier.schema_stderr_empty", {"stderr_bytes": len(err)})
    audit.check(schema.get("version") == VERIFIER_VERSION_EXPECTED,
                "verifier.schema_version", schema.get("version"))
    schema_limit_text = (
        schema.get("limits_and_conventions", {}).get("torus_large_M_method")
    )
    audit.check(isinstance(schema_limit_text, str) and "2e6" in schema_limit_text,
                "schema.declares_2e6_fraction_limit", schema_limit_text)

    rc, out, err = run_verifier(["--selftest"])
    write_bytes(OUT / "verifier_selftest.json", out)
    write_bytes(OUT / "verifier_selftest.stderr", err)
    selftest = json.loads(out.decode("utf-8"))
    st = selftest.get("selftest", {})
    audit.check(rc == 0, "verifier.selftest_exit_zero", {"rc": rc})
    audit.check(err == b"", "verifier.selftest_stderr_empty",
                {"stderr_bytes": len(err)})
    audit.check(selftest.get("ok") is True and st.get("ok") is True,
                "verifier.selftest_ok", {"ok": selftest.get("ok"),
                                         "selftest_ok": st.get("ok")})
    audit.check(st.get("passed") == st.get("total") == 64,
                "verifier.selftest_64_of_64",
                {"passed": st.get("passed"), "total": st.get("total"),
                 "failed": st.get("failed")})
    audit.check(all(t.get("matched") for t in st.get("tests", [])),
                "verifier.selftest_all_cases_matched", len(st.get("tests", [])))

    # ------------------------------------------------------------------
    # Fixture-only verifier runs (all / positive / negative)
    # ------------------------------------------------------------------
    all_files = [e["file"] for e in entries]
    pos_files = [e["file"] for e in entries if e["expected_ok"]]
    neg_files = [e["file"] for e in entries if not e["expected_ok"]]
    audit.check(len(all_files) == 42, "fixtures.count_42", len(all_files))
    audit.check(len(pos_files) == 16, "fixtures.valid_count_16", len(pos_files))
    audit.check(len(neg_files) == 26, "fixtures.reject_count_26", len(neg_files))

    def verifier_args(files, json_out_rel):
        args = []
        for name in files:
            args.extend(["--witness", f"fixtures/{name}"])
        args.extend(["--json-out", json_out_rel])
        return args

    runs = {}

    def run_bundle(tag, files, expected_rc, expected_ok, expected_passed,
                   expected_accepted):
        rel = f"outputs/{tag}.json"
        rc, out, err = run_verifier(verifier_args(files, rel))
        write_bytes(OUT / f"{tag}.stdout.json", out)
        write_bytes(OUT / f"{tag}.stderr", err)
        report_path = OUT / f"{tag}.json"
        file_bytes = report_path.read_bytes()
        report = json.loads(file_bytes.decode("utf-8"))
        audit.check(rc == expected_rc, f"verifier.{tag}.exit_code",
                    {"rc": rc, "expected": expected_rc})
        audit.check(err == b"", f"verifier.{tag}.stderr_empty",
                    {"stderr_bytes": len(err)})
        audit.check(out == file_bytes, f"verifier.{tag}.stdout_equals_json_out",
                    {"stdout_bytes": len(out), "file_bytes": len(file_bytes)})
        summary = report.get("summary", {})
        audit.check(summary.get("checked") == len(files),
                    f"verifier.{tag}.checked", summary)
        audit.check(summary.get("passed") == expected_passed,
                    f"verifier.{tag}.passed", summary)
        audit.check(summary.get("accepted_as_certificate") == expected_accepted,
                    f"verifier.{tag}.accepted", summary)
        audit.check(report.get("ok") is expected_ok,
                    f"verifier.{tag}.top_level_ok", report.get("ok"))
        runs[tag] = report
        return report

    ver_all = run_bundle("verifier_report", all_files, 1, False, 16, 16)
    ver_pos = run_bundle("verifier_positive_report", pos_files, 0, True, 16, 16)
    ver_neg = run_bundle("verifier_negative_report", neg_files, 1, False, 0, 0)
    audit.check(ver_pos["summary"]["failed"] == 0,
                "verifier.positive.failed_zero", ver_pos["summary"])
    audit.check(ver_neg["summary"]["failed"] == len(neg_files),
                "verifier.negative.failed_all", ver_neg["summary"])

    # ------------------------------------------------------------------
    # Independent checker on all fixtures
    # ------------------------------------------------------------------
    ind_results = [itc.check_path(FIX / name, f"fixtures/{name}")
                   for name in all_files]
    itc.apply_global_id_uniqueness(ind_results)
    ind_report = itc.build_report(ind_results)
    write_json(OUT / "independent_report.json", ind_report)
    audit.check(ind_report["summary"]["checked"] == len(all_files),
                "independent.checked", ind_report["summary"])
    audit.check(ind_report["summary"]["passed"] == 16,
                "independent.passed_16", ind_report["summary"])
    audit.check(ind_report["summary"]["accepted_as_certificate"] == 16,
                "independent.accepted_16", ind_report["summary"])
    audit.check(ind_report["ok"] is False,
                "independent.top_level_ok_false_for_mixed_suite",
                ind_report["ok"])

    # Standalone CLI runs of the independent checker (subprocess captures).
    ind_script = HERE / "independent_torus_checker.py"
    ind_cli_args = []
    for name in all_files:
        ind_cli_args.extend(["--witness", f"fixtures/{name}"])
    rc, out, err = run_python(ind_script, ind_cli_args)
    write_bytes(OUT / "independent_stdout.json", out)
    write_bytes(OUT / "independent_stdout.stderr", err)
    audit.check(rc == 1, "independent_cli.all.exit_code", rc)
    audit.check(err == b"", "independent_cli.all.stderr_empty",
                {"stderr_bytes": len(err)})
    audit.check(out == (OUT / "independent_report.json").read_bytes(),
                "independent_cli.all.stdout_equals_report",
                {"stdout_bytes": len(out)})

    pos_cli_args = []
    for name in pos_files:
        pos_cli_args.extend(["--witness", f"fixtures/{name}"])
    rc, out, err = run_python(ind_script, pos_cli_args)
    write_bytes(OUT / "independent_positive_stdout.json", out)
    write_bytes(OUT / "independent_positive_stdout.stderr", err)
    ind_pos_report = json.loads(out.decode("utf-8"))
    audit.check(rc == 0, "independent_cli.positive.exit_code", rc)
    audit.check(err == b"", "independent_cli.positive.stderr_empty",
                {"stderr_bytes": len(err)})
    audit.check(
        ind_pos_report.get("ok") is True
        and ind_pos_report.get("summary", {}).get("checked") == len(pos_files)
        and ind_pos_report.get("summary", {}).get("passed") == len(pos_files)
        and ind_pos_report.get("summary", {}).get("accepted_as_certificate")
        == len(pos_files),
        "independent_cli.positive.summary",
        ind_pos_report.get("summary"),
    )

    # ------------------------------------------------------------------
    # Equivalence tests (half-grid rounding + integer LCM scaling)
    # ------------------------------------------------------------------
    equiv = itc.run_equivalence_tests()
    write_json(OUT / "equivalence_report.json", equiv)
    audit.check(equiv["ok"] is True and equiv["failed"] == 0,
                "equivalence.all_tests_pass",
                {"passed": equiv["passed"], "total": equiv["total"]})
    rc, out, err = run_python(ind_script, ["--equiv-tests"])
    write_bytes(OUT / "equivalence_cli_report.json", out)
    write_bytes(OUT / "equivalence_cli_report.stderr", err)
    audit.check(rc == 0, "independent_cli.equiv.exit_code", rc)
    audit.check(err == b"", "independent_cli.equiv.stderr_empty",
                {"stderr_bytes": len(err)})
    audit.check(out == (OUT / "equivalence_report.json").read_bytes(),
                "independent_cli.equiv.stdout_equals_report",
                {"stdout_bytes": len(out)})

    # ------------------------------------------------------------------
    # Per-fixture cross-check
    # ------------------------------------------------------------------
    ver_by_path = {r["path"]: r for r in ver_all["results"]}
    ind_by_path = {r["path"]: r for r in ind_results}
    audit.check(len(ver_by_path) == len(all_files),
                "verifier.result_paths_unique", len(ver_by_path))
    audit.check(len(ind_by_path) == len(all_files),
                "independent.result_paths_unique", len(ind_by_path))
    # Verifier results must be identical when run in the mixed suite and in
    # the positive-only / negative-only focused runs.
    cross_run_ok = True
    for r in ver_pos["results"]:
        same = (r == ver_by_path.get(r["path"]))
        cross_run_ok = cross_run_ok and same
        audit.check(same, f"cross_run_consistency_positive:{r['path']}", None)
    for r in ver_neg["results"]:
        same = (r == ver_by_path.get(r["path"]))
        cross_run_ok = cross_run_ok and same
        audit.check(same, f"cross_run_consistency_negative:{r['path']}", None)

    per_fixture = []
    conflict_pair_checks = 0
    conflict_pair_matches = 0
    bound_cert_checks = 0
    bound_cert_matches = 0
    sha_checks = 0
    sha_matches = 0
    method_checks = 0
    method_matches = 0
    verdict_agreements = 0
    ind_expected_verdict = 0
    ver_expected_verdict = 0
    lcm_agreements = 0
    lcm_checks = 0
    rounding_valid_checks = 0
    rounding_valid_passes = 0
    method_evidence = []

    for e in entries:
        name = e["file"]
        path = f"fixtures/{name}"
        ind = ind_by_path.get(path)
        ver = ver_by_path.get(path)
        if ind is None or ver is None:
            audit.check(False, f"fixture_present:{name}", None)
            continue
        ind_failed = failed_check_names(ind)
        ver_failed = failed_check_names(ver)
        ver_core_failed = [n for n in ver_failed
                           if n != "fraction_crosscheck_sample"]

        audit.check(ind["ok"] == e["expected_ok"],
                    f"independent.verdict:{name}",
                    {"ok": ind["ok"], "expected": e["expected_ok"]})
        audit.check(ind["accepted"] == e["expected_accepted"],
                    f"independent.accepted:{name}",
                    {"accepted": ind["accepted"],
                     "expected": e["expected_accepted"]})
        audit.check(ind["status"] == e["expected_status"],
                    f"independent.status:{name}",
                    {"status": ind["status"], "expected": e["expected_status"]})
        audit.check(ind_failed == e["expected_failed_checks"],
                    f"independent.failed_checks:{name}",
                    {"actual": ind_failed,
                     "expected": e["expected_failed_checks"]})

        audit.check(ver["ok"] == e["expected_ok"],
                    f"verifier.verdict:{name}",
                    {"ok": ver["ok"], "expected": e["expected_ok"]})
        audit.check(ver["accepted"] == e["expected_accepted"],
                    f"verifier.accepted:{name}",
                    {"accepted": ver["accepted"],
                     "expected": e["expected_accepted"]})
        audit.check(ver["status"] == e["expected_status"],
                    f"verifier.status:{name}",
                    {"status": ver["status"], "expected": e["expected_status"]})
        audit.check(ver_failed == e["expected_failed_checks"],
                    f"verifier.failed_checks:{name}",
                    {"actual": ver_failed,
                     "expected": e["expected_failed_checks"]})

        same_verdict = (
            ind["ok"] == ver["ok"]
            and ind["accepted"] == ver["accepted"]
            and ind["status"] == ver["status"]
        )
        if same_verdict:
            verdict_agreements += 1
        if ind["ok"] == e["expected_ok"]:
            ind_expected_verdict += 1
        if ver["ok"] == e["expected_ok"]:
            ver_expected_verdict += 1
        audit.check(same_verdict, f"cross.verdict_agreement:{name}",
                    {"independent": {"ok": ind["ok"],
                                     "accepted": ind["accepted"],
                                     "status": ind["status"]},
                     "verifier": {"ok": ver["ok"],
                                  "accepted": ver["accepted"],
                                  "status": ver["status"]}})
        audit.check(ind_failed == ver_core_failed,
                    f"cross.failed_checks_agreement:{name}",
                    {"independent": ind_failed, "verifier": ver_failed})

        # Conflict pair agreement and explicit expected pairs.
        ind_pair = failed_check_detail(ind, "conflict_certificate")
        ver_pair = failed_check_detail(ver, "conflict_certificate")
        ind_pair_val = (ind_pair.get("pair")
                        if isinstance(ind_pair, dict) else None)
        ver_pair_val = (ver_pair.get("pair")
                        if isinstance(ver_pair, dict) else None)
        expected_pair = EXPECTED_CONFLICT_PAIRS.get(name)
        if expected_pair is not None:
            conflict_pair_checks += 1
            ok_pair = (ind_pair_val == ver_pair_val == expected_pair)
            if ok_pair:
                conflict_pair_matches += 1
            audit.check(ok_pair, f"conflict_pair:{name}",
                        {"independent": ind_pair_val,
                         "verifier": ver_pair_val,
                         "expected": expected_pair})
            audit.check(ind.get("details", {}).get("conflict_pair") == expected_pair,
                        f"independent.details_conflict_pair:{name}",
                        ind.get("details", {}).get("conflict_pair"))
        else:
            audit.check(ind_pair_val is None and ver_pair_val is None,
                        f"conflict_pair_absent:{name}",
                        {"independent": ind_pair_val,
                         "verifier": ver_pair_val})

        # SHA-256 agreement with the file bytes.
        raw_sha = sha256_bytes((FIX / name).read_bytes())
        ind_sha = ind.get("details", {}).get("sha256")
        ver_sha = ver.get("details", {}).get("sha256")
        if ind_sha is not None or ver_sha is not None:
            sha_checks += 1
            ok_sha = (ind_sha == ver_sha == raw_sha)
            if ok_sha:
                sha_matches += 1
            audit.check(ok_sha, f"sha256:{name}",
                        {"independent": ind_sha, "verifier": ver_sha,
                         "file": raw_sha})

        # Method selection and pair counts.
        ind_method = ind.get("details", {}).get("method")
        ver_method = ver.get("details", {}).get("method")
        if e["expected_verifier_method"] is None:
            audit.check(ver_method is None, f"verifier.method_absent:{name}",
                        ver_method)
            audit.check(ind_method is None, f"independent.method_absent:{name}",
                        ind_method)
        else:
            method_checks += 1
            m_len = e.get("len_points")
            d = e.get("d")
            coord_ops = (m_len * (m_len - 1) // 2 * d
                         if isinstance(m_len, int) and isinstance(d, int)
                         else None)
            predicted_method = (
                "exact_fraction_pairwise"
                if coord_ops is not None and coord_ops <= ACTUAL_CODE_LIMIT
                else "exact_integer_lcm_pairwise"
            )
            ok_method = (
                ind_method == "exact_fraction_pairwise"
                and ver_method == e["expected_verifier_method"]
                and ver_method == predicted_method
            )
            if ok_method:
                method_matches += 1
            audit.check(ok_method, f"method:{name}",
                        {"independent": ind_method, "verifier": ver_method,
                         "expected_verifier": e["expected_verifier_method"],
                         "predicted_by_120000_rule": predicted_method,
                         "coord_pair_ops": coord_ops})
            expected_pairs = m_len * (m_len - 1) // 2
            audit.check(ind.get("details", {}).get("pairs_checked") == expected_pairs,
                        f"independent.pairs_checked:{name}",
                        ind.get("details", {}).get("pairs_checked"))
            audit.check(ver.get("details", {}).get("pairs_checked") == expected_pairs,
                        f"verifier.pairs_checked:{name}",
                        ver.get("details", {}).get("pairs_checked"))
            method_evidence.append({
                "file": name,
                "M_actual": m_len,
                "d": d,
                "pair_count": expected_pairs,
                "coord_pair_ops": coord_ops,
                "ops_le_120000": bool(coord_ops is not None
                                      and coord_ops <= ACTUAL_CODE_LIMIT),
                "ops_le_2e6_schema_claim": bool(
                    coord_ops is not None and coord_ops <= SCHEMA_CLAIM_LIMIT),
                "independent_method": ind_method,
                "verifier_method": ver_method,
            })

        # Exact bound certificate agreement.
        ind_bc = ind.get("details", {}).get("exact_bound_certificate")
        ver_bc = ver.get("details", {}).get("exact_bound_certificate")
        if ind_bc is not None or ver_bc is not None:
            bound_cert_checks += 1
            ok_bc = (ind_bc == ver_bc)
            if ok_bc:
                bound_cert_matches += 1
            audit.check(ok_bc, f"bound_certificate:{name}",
                        {"independent": ind_bc, "verifier": ver_bc})

        # Fixture-level mathematical and rounding checks on parsed points.
        if e["category"] in ("valid", "conflict"):
            obj = itc.loads_strict((FIX / name).read_bytes())
            d_parsed, parsed, errs = itc.parse_points_for_tests(obj)
            audit.check(
                not errs and parsed is not None
                and len(parsed) == e["len_points"],
                f"parse_for_equiv:{name}",
                {"errors": errs, "parsed": None if parsed is None else len(parsed)},
            )
            frac_pair = itc.find_conflict(parsed)
            lcm_pair = itc.lcm_scaled_find_conflict(parsed)
            lcm_checks += 1
            if lcm_pair == frac_pair:
                lcm_agreements += 1
            audit.check(lcm_pair == frac_pair,
                        f"fixture_lcm_equals_fraction:{name}",
                        {"fraction": frac_pair, "lcm": lcm_pair})
            md = itc.min_cyclic_linf(parsed)
            if e["category"] == "valid":
                if len(parsed) >= 2:
                    audit.check(md is not None and md >= 1,
                                f"fixture_min_distance_ge_1:{name}",
                                None if md is None else itc.frac_to_str(md))
                else:
                    audit.check(md is None,
                                f"fixture_single_point_no_pairs:{name}", md)
                audit.check(frac_pair is None,
                            f"fixture_no_conflict:{name}", frac_pair)
                rc = [itc.round_torus_to_z7(p) for p in parsed]
                back = [itc.embed_z7_to_torus(z) for z in rc]
                ok_round = (
                    len(set(rc)) == len(rc) == len(parsed)
                    and itc.z7_find_conflict(rc) is None
                    and len(back) == len(parsed)
                    and itc.find_conflict(back) is None
                    and [itc.round_torus_to_z7(p) for p in back] == rc
                )
                rounding_valid_checks += 1
                if ok_round:
                    rounding_valid_passes += 1
                audit.check(ok_round, f"fixture_rounding_equivalence:{name}",
                            {"M": len(parsed), "rounded_M": len(set(rc)),
                             "rounded_z7_zero_conflict":
                                 itc.z7_find_conflict(rc) is None,
                             "reembedded_valid":
                                 itc.find_conflict(back) is None})
            else:
                audit.check(md is not None and md < 1,
                            f"fixture_min_distance_lt_1:{name}",
                            None if md is None else itc.frac_to_str(md))
                audit.check(frac_pair is not None,
                            f"fixture_conflict_found:{name}", frac_pair)

        per_fixture.append({
            "file": name,
            "category": e["category"],
            "independent_ok": ind["ok"],
            "independent_accepted": ind["accepted"],
            "independent_status": ind["status"],
            "independent_failed_checks": ind_failed,
            "verifier_ok": ver["ok"],
            "verifier_accepted": ver["accepted"],
            "verifier_status": ver["status"],
            "verifier_failed_checks": ver_failed,
            "verdict_agreement": same_verdict,
            "independent_method": ind.get("details", {}).get("method"),
            "verifier_method": ver.get("details", {}).get("method"),
            "conflict_pair": ind_pair_val,
            "min_cyclic_linf": ind.get("details", {}).get("min_cyclic_linf"),
        })

    audit.check(ind_expected_verdict == len(entries),
                "summary.independent_matches_expected_all",
                {"matched": ind_expected_verdict, "total": len(entries)})
    audit.check(ver_expected_verdict == len(entries),
                "summary.verifier_matches_expected_all",
                {"matched": ver_expected_verdict, "total": len(entries)})
    audit.check(verdict_agreements == len(entries),
                "summary.verdict_agreement_all",
                {"matched": verdict_agreements, "total": len(entries)})
    audit.check(conflict_pair_matches == conflict_pair_checks,
                "summary.conflict_pairs_all_match",
                {"matched": conflict_pair_matches, "total": conflict_pair_checks})
    audit.check(bound_cert_matches == bound_cert_checks,
                "summary.bound_certificates_all_match",
                {"matched": bound_cert_matches, "total": bound_cert_checks})
    audit.check(sha_matches == sha_checks,
                "summary.sha256_all_match",
                {"matched": sha_matches, "total": sha_checks})
    audit.check(method_matches == method_checks,
                "summary.methods_all_as_predicted",
                {"matched": method_matches, "total": method_checks})
    audit.check(lcm_agreements == lcm_checks,
                "summary.lcm_equals_fraction_all",
                {"matched": lcm_agreements, "total": lcm_checks})
    audit.check(rounding_valid_passes == rounding_valid_checks
                and rounding_valid_checks == 16,
                "summary.rounding_equivalence_all_valid",
                {"matched": rounding_valid_passes, "total": rounding_valid_checks})

    # Transition fixtures for the actual 120000 branch threshold.
    trans_219 = next(x for x in method_evidence
                     if x["file"] == "pos_d5_M219_fraction_branch.json")
    trans_220 = next(x for x in method_evidence
                     if x["file"] == "pos_d5_M220_lcm_branch.json")
    audit.check(
        trans_219["verifier_method"] == "exact_fraction_pairwise"
        and trans_219["coord_pair_ops"] == 119355
        and trans_220["verifier_method"] == "exact_integer_lcm_pairwise"
        and trans_220["coord_pair_ops"] == 120450,
        "threshold_transition_d5_M219_M220",
        {"M219": trans_219, "M220": trans_220},
    )
    gap_fixtures = [
        x for x in method_evidence
        if x["ops_le_2e6_schema_claim"] and not x["ops_le_120000"]
    ]
    audit.check(len(gap_fixtures) == 2,
                "schema_2e6_vs_code_120000_gap_witnessed_by_two_fixtures",
                [x["file"] for x in gap_fixtures])
    audit.check(all(x["verifier_method"] == "exact_integer_lcm_pairwise"
                    for x in gap_fixtures),
                "gap_fixtures_used_integer_lcm",
                [x["verifier_method"] for x in gap_fixtures])

    # Combine the two required conflict fixtures on the integer branch.
    neg_lcm = next(x for x in method_evidence
                   if x["file"] == "neg_d5_M221_conflict_lcm_branch.json")
    audit.check(neg_lcm["verifier_method"] == "exact_integer_lcm_pairwise"
                and neg_lcm["coord_pair_ops"] == 121550,
                "negative_lcm_branch_fixture", neg_lcm)

    # ------------------------------------------------------------------
    # Findings / documented ambiguities
    # ------------------------------------------------------------------
    findings = [
        {
            "id": "D1",
            "kind": "schema_vs_code_threshold_mismatch",
            "severity": "documentation only; no verdict error found",
            "schema_text": schema_limit_text,
            "actual_code": (
                "checks/verify_lower_and_quantum.py::verify_torus computes "
                "pairs = M*(M-1)//2*d and uses exact_fraction_pairwise iff "
                "pairs <= 120_000; otherwise exact_integer_lcm_pairwise, "
                "plus a sampled Fraction cross-check named "
                "fraction_crosscheck_sample."
            ),
            "evidence": {
                "pos_d5_M219_fraction_branch": {
                    "M": 219, "d": 5, "coord_pair_ops": 119355,
                    "verifier_method": trans_219["verifier_method"],
                },
                "pos_d5_M220_lcm_branch": {
                    "M": 220, "d": 5, "coord_pair_ops": 120450,
                    "verifier_method": trans_220["verifier_method"],
                },
                "neg_d5_M221_conflict_lcm_branch": {
                    "M": 221, "d": 5, "coord_pair_ops": 121550,
                    "verifier_method": neg_lcm["verifier_method"],
                },
                "gap_fixtures_count": len(gap_fixtures),
                "gap_fixtures": [x["file"] for x in gap_fixtures],
            },
            "impact": (
                "The schema's 'Fraction direct for pairs*d <= 2e6' is not "
                "what the code does: for values in (120000, 2000000] the "
                "verifier already uses exact integer-LCM scaling and only "
                "samples fractions.Fraction pairs. The fallback is exact and "
                "all 42 fixture verdicts, conflict pairs and bound "
                "certificates agree with the independent all-Fraction "
                "checker; so this is a documentation/precision-of-claim "
                "issue, not a soundness bug. Also 'pairs' in the code is "
                "already the coordinate-pair count M(M-1)/2*d, while "
                "details['pairs_checked'] is the point-pair count M(M-1)/2."
            ),
        },
        {
            "id": "A1",
            "kind": "domain_convention",
            "text": (
                "Coordinates are strictly half-open [0, 7/2). The verifier "
                "rejects coordinate 7/2 (which equals 0 mod 7/2) and negative "
                "representatives such as -1/7, and rejects coordinates >=7/2 "
                "rather than reducing them. Witness producers must normalize "
                "mod 7/2 into [0, 7/2) before submission. JSON floats "
                "(including exact dyadic 0.5) are rejected; use rational "
                "strings or JSON ints."
            ),
            "evidence_fixtures": [
                "schema_endpoint_7over2.json",
                "schema_negative_coord.json",
                "schema_float_coord.json",
                "schema_coord_4_out_of_range.json",
            ],
        },
        {
            "id": "A2",
            "kind": "rational_string_grammar",
            "text": (
                "Rational strings must fullmatch [+-]?[0-9]+(?:/[0-9]+)?: "
                "leading '+' and leading zeros are accepted ('+0', '01/1', "
                "'2/1'), and '-0' normalizes to 0; whitespace, trailing "
                "newlines, expressions and negative denominators ('1/-2') "
                "are rejected. '1/0' passes the regex and is rejected by "
                "Fraction with a parse error. Duplicate detection is after "
                "Fraction canonicalization ('1/2' and '2/4' are duplicates)."
            ),
            "evidence_fixtures": [
                "pos_d1_M3_noncanonical_strings.json",
                "neg_d1_duplicate_equal_fraction.json",
                "schema_whitespace_string.json",
                "schema_trailing_newline.json",
                "schema_negative_denominator.json",
                "schema_zero_denominator.json",
            ],
        },
        {
            "id": "A3",
            "kind": "strict_boundary_and_Linf_semantics",
            "text": (
                "Conflict is STRICT: a pair conflicts iff EVERY coordinate "
                "has cyclic distance < 1. One coordinate at cyclic distance "
                "exactly 1 makes the pair acceptable, and cyclic L_infinity "
                "is max_i cyc_i (so 'cyclic L_inf >= 1' means exists a far "
                "coordinate, not all coordinates >= 1). Distance is "
                "min(|dx|, 7/2 - |dx|) with wrap-around. Verified by exact-"
                "boundary and single-far-coordinate fixtures."
            ),
            "evidence_fixtures": [
                "pos_d2_exact_boundary_1.json",
                "pos_d2_boundary_one_coord.json",
                "pos_d1_wrap_exact_boundary.json",
                "pos_d1_M3_mixed_boundary.json",
                "pos_d3_one_far_coord.json",
                "neg_d1_wrap_conflict.json",
            ],
        },
        {
            "id": "A4",
            "kind": "duplicates_and_schema_rejection_interaction",
            "text": (
                "Equal-fraction duplicates fail both duplicates_unique and "
                "conflict_certificate (distance 0). A claimed_M mismatch "
                "rejects the witness even when the packing itself is valid. "
                "In general status='verified'/accepted requires every schema "
                "and mathematical check to pass."
            ),
            "evidence_fixtures": [
                "neg_d1_duplicate_equal_fraction.json",
                "schema_claimed_mismatch.json",
            ],
        },
        {
            "id": "E1",
            "kind": "equivalence_verified",
            "text": (
                "M_torus(d) = alpha(C7^strong d) for all d via e(z)=z/2 and "
                "R(2x)=floor(2x+1/2) mod 7. R(2x) is a size-preserving map "
                "from every valid torus packing to a zero-conflict Z7 code "
                "(for a far coordinate orient scaled cyclic distance "
                "delta' in [2, 7/2]; the rounded difference is in "
                "{floor(delta'), floor(delta')+1} subset {2,3,4}, all of "
                "cyclic Z7 distance >= 2), and e maps every Z7 zero-conflict "
                "code to a valid torus packing with R(e(z))=z. Exact "
                "Fraction arithmetic was used throughout the independent "
                "checker; integer-LCM scaling was independently re-derived "
                "and agrees on every fixture and 5000 random rational pairs."
            ),
            "computer_checks": {t["name"]: t["ok"] for t in equiv["tests"]},
        },
    ]

    summary = {
        "tool": "run_audit.py",
        "agent": "qd-p6-w12",
        "python": sys.version.split()[0],
        "verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "version": schema.get("version"),
            "sha256": verifier_sha,
            "sha256_matches_pinned_v110": verifier_sha == VERIFIER_SHA256_EXPECTED,
            "selftest_passed": st.get("passed"),
            "selftest_total": st.get("total"),
            "selftest_ok": selftest.get("ok"),
        },
        "fixture_counts": {
            "total": len(entries),
            "valid": len(pos_files),
            "rejected": len(neg_files),
            "conflict": sum(1 for e in entries if e["category"] == "conflict"),
            "schema": sum(1 for e in entries if e["category"] == "schema"),
        },
        "verdicts": {
            "independent_matching_expected": ind_expected_verdict,
            "verifier_matching_expected": ver_expected_verdict,
            "independent_vs_verifier_agreement": verdict_agreements,
            "conflict_pairs_matching": conflict_pair_matches,
            "conflict_pairs_checked": conflict_pair_checks,
            "bound_certificates_matching": bound_cert_matches,
            "bound_certificates_checked": bound_cert_checks,
            "sha256_matching": sha_matches,
            "sha256_checked": sha_checks,
            "methods_matching": method_matches,
            "methods_checked": method_checks,
            "lcm_vs_fraction_matching": lcm_agreements,
            "lcm_vs_fraction_checked": lcm_checks,
            "rounding_equivalence_valid_matching": rounding_valid_passes,
            "rounding_equivalence_valid_checked": rounding_valid_checks,
        },
        "equivalence_tests": {
            "total": equiv["total"],
            "passed": equiv["passed"],
            "failed": equiv["failed"],
            "ok": equiv["ok"],
        },
        "method_evidence": method_evidence,
        "findings": findings,
        "per_fixture": per_fixture,
        "assertions": {
            "total": audit.total,
            "passed": audit.passed,
            "failed": audit.total - audit.passed,
            "failures": audit.failures,
        },
        "ok": audit.passed == audit.total,
    }
    write_json(OUT / "audit_summary.json", summary)

    # Deterministic console summary.
    print("qd-p6-w12 independent exact rational torus audit")
    print(f"verifier: {VERIFIER.name} version {schema.get('version')} "
          f"sha256 {verifier_sha}")
    print(f"verifier sha256 matches pinned v1.1.0: "
          f"{verifier_sha == VERIFIER_SHA256_EXPECTED}")
    print(f"verifier selftest: {st.get('passed')}/{st.get('total')} passed, "
          f"ok={selftest.get('ok')}")
    print(f"fixtures: {len(entries)} total, {len(pos_files)} valid, "
          f"{len(neg_files)} rejected "
          f"(conflict={summary['fixture_counts']['conflict']}, "
          f"schema={summary['fixture_counts']['schema']})")
    print(f"independent matches expected: {ind_expected_verdict}/{len(entries)}")
    print(f"verifier matches expected: {ver_expected_verdict}/{len(entries)}")
    print(f"independent vs verifier verdict agreement: "
          f"{verdict_agreements}/{len(entries)}")
    print(f"conflict pair agreement: {conflict_pair_matches}/"
          f"{conflict_pair_checks}")
    print(f"bound certificate agreement: {bound_cert_matches}/"
          f"{bound_cert_checks}")
    print(f"method agreement: {method_matches}/{method_checks}")
    print(f"integer-LCM vs Fraction agreement: {lcm_agreements}/{lcm_checks}")
    print(f"rounding equivalence on valid fixtures: "
          f"{rounding_valid_passes}/{rounding_valid_checks}")
    print(f"equivalence self-tests: {equiv['passed']}/{equiv['total']}")
    print(f"schema declaration: {schema_limit_text}")
    print("actual branch: exact_fraction_pairwise iff M*(M-1)//2*d <= 120000 "
          "(else exact_integer_lcm_pairwise)")
    print("threshold transition evidence: d5 M=219 ops=119355 -> "
          f"{trans_219['verifier_method']}; d5 M=220 ops=120450 -> "
          f"{trans_220['verifier_method']}")
    print(f"findings: D1 schema/code threshold mismatch; "
          f"A1 domain [0,7/2); A2 rational-string grammar; "
          f"A3 strict boundary/max semantics; A4 duplicate/schema interaction")
    print(f"assertions passed: {audit.passed}/{audit.total}")
    if audit.failures:
        print(f"FAILURES: {len(audit.failures)}")
        for f in audit.failures:
            print(f"  - {f['label']}: {f['detail']}")
    print(f"exit: {'0 (PASS)' if audit.passed == audit.total else '1 (FAIL)'}")
    return 0 if audit.passed == audit.total else 1


if __name__ == "__main__":
    raise SystemExit(main())
