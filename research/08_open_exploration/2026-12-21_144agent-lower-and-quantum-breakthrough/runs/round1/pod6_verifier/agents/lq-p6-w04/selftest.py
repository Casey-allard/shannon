#!/usr/bin/env python3
"""selftest.py -- deterministic self-test for the w04 POVM/Gram verifier.

Checks:
  * all fixtures in fixtures/index.json give the expected verdict and the
    expected failed check name(s);
  * graph invariants and pinned mask hashes for C7 and C7^strong2;
  * unit tests of the exact PSD/rank helpers and the tolerance hard cap;
  * exact-rational bad fixtures report exact nonzero Gram residuals
    (1/4 for the frame overlap fixture, 1/16 for the POVM overlap fixture);
  * CLI exit codes (0 = PASS, 1 = FAIL) in fresh -B -W error subprocesses for
    a representative subset of fixtures.

Writes results/selftest_report.json (only inside this agent directory).
Exit code 0 iff every expectation is met.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error selftest.py
"""

from __future__ import annotations

import copy
import json
import os
import platform
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verify_povm_code as V  # noqa: E402

FIX = HERE / "fixtures"
RESULTS = HERE / "results"
VERIFIER = HERE / "verify_povm_code.py"

CLI_SUBSET = [
    "pass_toy_c7_m2_r2_exact_frame",
    "pass_c7sq_m10_r4_exact_frame",
    "pass_c7sq_m10_r4_complex128_povm",
    "bad_nonpsd_effect",
    "bad_confusable_overlap_frame",
    "bad_wrong_shape",
    "bad_hash_mismatch",
    "bad_near_conflict_1e-9_frame",
]


def _unit_tests():
    out = []

    def rec(name, cond, detail=""):
        out.append({"name": name, "pass": bool(cond), "detail": detail})

    # graph invariants
    g7 = V.graph_summary("C7")
    g49 = V.graph_summary("C7_box_C7")
    rec("graph.C7.invariants",
        g7["num_vertices"] == 7 and g7["ordered_confusable_pairs"] == 21
        and g7["undirected_edges"] == 7 and g7["closed_neighborhood_size"] == 3,
        json.dumps(g7, sort_keys=True))
    rec("graph.C7_box_C7.invariants",
        g49["num_vertices"] == 49 and g49["ordered_confusable_pairs"] == 441
        and g49["undirected_edges"] == 196 and g49["closed_neighborhood_size"] == 9,
        json.dumps(g49, sort_keys=True))
    rec("graph.C7.mask_sha256_pinned",
        g7["confusable_mask_sha256"] ==
        "eb8b46370425bac884a9502ba7e566fcd9114b9ccafd0de1fc79b53c107a8e29",
        g7["confusable_mask_sha256"])
    rec("graph.C7_box_C7.mask_sha256_pinned",
        g49["confusable_mask_sha256"] ==
        "72bdd7208210ff7132bd4b98ebfa19e5c9790257712d4365710b3814bf58d56b",
        g49["confusable_mask_sha256"])
    for name in V.GRAPHS:
        _verts, mask = V.build_graph(name)
        rec("graph.%s.mask_symmetric_diagonal" % name,
            bool(np.array_equal(mask, mask.T)) and bool(np.all(np.diag(mask))),
            "symmetric and reflexive")
        rec("graph.%s.mask_row_degree" % name,
            len(set(int(x) for x in mask.sum(axis=1))) == 1,
            "regular closed neighbourhood")

    # exact PSD/rank helper
    def M(rows):
        return [[Fraction(int(x)) for x in row] for row in rows]

    cases = [
        ("diag(1,0)", M([[1, 0], [0, 0]]), True, 1),
        ("[[1,1],[1,1]]", M([[1, 1], [1, 1]]), True, 1),
        ("[[1,2],[2,4]]", M([[1, 2], [2, 4]]), True, 1),
        ("diag(-1,1)", M([[-1, 0], [0, 1]]), False, None),
        ("[[1,2],[2,1]]", M([[1, 2], [2, 1]]), False, None),
        ("[[0,1],[1,0]]", M([[0, 1], [1, 0]]), False, None),
        ("[[2,1],[1,2]]", M([[2, 1], [1, 2]]), True, 2),
        ("zero 2x2", M([[0, 0], [0, 0]]), True, 0),
    ]
    for label, mat, want_psd, want_rank in cases:
        ok, rk = V._epsd_rank(mat)
        rec("exact_psd.%s" % label, ok == want_psd and (want_rank is None or rk == want_rank),
            "psd=%s rank=%s" % (ok, rk))
    rec("exact_rank.R3", V._erank(M([[1, 2, 3], [2, 4, 6], [0, 1, 1]])) == 2, "rank 2")
    rec("exact_rank.zero", V._erank(M([[0, 0], [0, 0]])) == 0, "rank 0")

    # tolerance hard cap: a manifest declaring looser tolerances is capped at 1e-12
    with open(FIX / "pass_toy_c7_m2_r2_exact_frame" / "manifest.json", "r", encoding="utf-8") as fh:
        man = json.load(fh)
    man_loose = copy.deepcopy(man)
    man_loose["tolerances"] = {k: 1e-3 for k in V.TOL_KEYS}
    col = V.CheckCollector()
    ok_header = V._validate_header(man_loose, col)
    rec("tolerance.hard_cap_ignores_loose_declared",
        ok_header and all(v == 1e-12 for v in col.tol.values()),
        "effective=%s" % col.tol)
    man_tight = copy.deepcopy(man)
    man_tight["tolerances"] = {k: 1e-15 for k in V.TOL_KEYS}
    col2 = V.CheckCollector()
    ok_header2 = V._validate_header(man_tight, col2)
    rec("tolerance.stricter_declared_is_kept",
        ok_header2 and all(v == 1e-15 for v in col2.tol.values()),
        "effective=%s" % col2.tol)
    return out


def _cli_check(fixture, expected_verdict):
    manifest_path = FIX / fixture / "manifest.json"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER),
           "--manifest", str(manifest_path), "--quiet"]
    proc = subprocess.run(cmd, cwd=str(HERE), env=env, capture_output=True, text=True)
    want_rc = 0 if expected_verdict == "PASS" else 1
    return {
        "fixture": fixture,
        "expected_verdict": expected_verdict,
        "returncode": int(proc.returncode),
        "expected_returncode": want_rc,
        "pass": bool(proc.returncode == want_rc),
        "stdout_len": len(proc.stdout),
        "stderr_tail": proc.stderr[-400:],
    }


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    with open(FIX / "index.json", "r", encoding="utf-8") as fh:
        idx = json.load(fh)
    fixtures = idx["fixtures"]

    results = []
    matched = 0
    for f in fixtures:
        r = V.verify_manifest(str(HERE / f["manifest"]))
        exp = f["expected_verdict"]
        exp_fail = list(f.get("expected_failed_checks", []))
        actual_fail = list(r["checks_failed"])
        ok = (r["verdict"] == exp) and set(exp_fail).issubset(set(actual_fail))
        if exp == "PASS":
            ok = ok and (actual_fail == [])
        matched += 1 if ok else 0
        m = r["metrics"]
        selected = {k: m.get(k) for k in (
            "m", "declared_rank", "computed_rank", "effect_rank_max",
            "psd_min_eig", "hermitian_max_residual", "completeness_residual_max_abs",
            "trace_error", "gram_max_abs", "gram_frobenius", "gram_squared_sum",
            "gram_Fo_prior_definition", "gram_exact_zero", "gram_nonzero_entries",
            "tolerances_effective")}
        results.append({
            "name": f["name"],
            "expected_verdict": exp,
            "actual_verdict": r["verdict"],
            "expected_failed_checks": exp_fail,
            "actual_failed_checks": actual_fail,
            "ok": bool(ok),
            "aborted": bool(r["aborted"]),
            "selected_metrics": V._jsonable(selected),
        })

    # targeted assertions on exact bad-fixture residuals and m=11 non-claims
    by_name = {x["name"]: x for x in results}
    unit = _unit_tests()

    def expect_unit(name, cond, detail):
        unit.append({"name": name, "pass": bool(cond), "detail": detail})

    ov_f = V.verify_manifest(str(FIX / "bad_confusable_overlap_frame" / "manifest.json"))
    ov_p = V.verify_manifest(str(FIX / "bad_confusable_overlap_povm" / "manifest.json"))
    expect_unit("exact_bad.overlap_frame_residual_1_over_4",
                ov_f["metrics"].get("gram_max_abs") == 0.25
                and ov_f["metrics"].get("gram_exact_zero") is False,
                "gram_max_abs=%r" % ov_f["metrics"].get("gram_max_abs"))
    expect_unit("exact_bad.overlap_povm_residual_1_over_16",
                ov_p["metrics"].get("gram_max_abs") == 0.0625
                and ov_p["metrics"].get("gram_exact_zero") is False,
                "gram_max_abs=%r" % ov_p["metrics"].get("gram_max_abs"))
    near = V.verify_manifest(str(FIX / "bad_near_conflict_1e-9_frame" / "manifest.json"))
    gm = near["metrics"].get("gram_max_abs")
    expect_unit("float_bad.near_conflict_residual_between_1e-12_and_1e-8",
                isinstance(gm, (int, float)) and 1e-12 < gm < 1e-8,
                "gram_max_abs=%r" % gm)
    any_m11 = any(x.get("selected_metrics", {}).get("m") == 11 for x in results) or any(
        f["name"].find("m11") >= 0 for f in fixtures)
    expect_unit("suite.has_no_m11_passing_claim",
                not any(f["name"].startswith("pass") and "m11" in f["name"] for f in fixtures),
                "passing fixtures are m<=10 baselines only")

    cli = [_cli_check(fixture, next(f["expected_verdict"] for f in fixtures if f["name"] == fixture))
           for fixture in CLI_SUBSET]
    if len(cli) != len(CLI_SUBSET):
        cli = [c for c in cli if c["fixture"] in CLI_SUBSET]

    all_fixt_ok = matched == len(fixtures)
    all_unit_ok = all(u["pass"] for u in unit)
    all_cli_ok = all(c["pass"] for c in cli)
    overall = bool(all_fixt_ok and all_unit_ok and all_cli_ok)

    report = {
        "tool": "w04-selftest",
        "verifier": {"name": V.VERIFIER_NAME, "version": V.VERIFIER_VERSION},
        "python": platform.python_version(),
        "numpy": np.__version__,
        "command": ('CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 '
                    '-B -W error selftest.py'),
        "fixtures_total": len(fixtures),
        "fixtures_expected_pass": sum(1 for f in fixtures if f["expected_verdict"] == "PASS"),
        "fixtures_expected_fail": sum(1 for f in fixtures if f["expected_verdict"] == "FAIL"),
        "fixtures_matched": matched,
        "all_fixture_expectations_met": bool(all_fixt_ok),
        "unit_tests_total": len(unit),
        "unit_tests_passed": sum(1 for u in unit if u["pass"]),
        "all_unit_tests_passed": bool(all_unit_ok),
        "unit_tests": unit,
        "cli_exit_code_checks": cli,
        "all_cli_exit_code_checks_passed": bool(all_cli_ok),
        "fixtures": results,
        "overall_pass": overall,
        "summary": {
            "fixtures_matched": "%d/%d" % (matched, len(fixtures)),
            "unit_tests_passed": "%d/%d" % (sum(1 for u in unit if u["pass"]), len(unit)),
            "cli_exit_codes": "%d/%d" % (sum(1 for c in cli if c["pass"]), len(cli)),
            "overall": "PASS" if overall else "FAIL",
        },
    }
    out_path = RESULTS / "selftest_report.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print("w04 selftest: fixtures %d/%d, unit %d/%d, cli %d/%d -> %s"
          % (matched, len(fixtures), report["unit_tests_passed"], len(unit),
             sum(1 for c in cli if c["pass"]), len(cli), "PASS" if overall else "FAIL"))
    if not overall:
        for x in results:
            if not x["ok"]:
                print("  fixture mismatch:", x)
        for u in unit:
            if not u["pass"]:
                print("  unit test failed:", u)
        for c in cli:
            if not c["pass"]:
                print("  cli check failed:", c)
    print("report:", out_path)
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
