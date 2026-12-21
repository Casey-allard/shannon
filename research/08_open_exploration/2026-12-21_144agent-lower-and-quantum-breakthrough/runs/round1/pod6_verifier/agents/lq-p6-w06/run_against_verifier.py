#!/usr/bin/env python3
"""Run the lq-p6-w06 fixture suite against the published shared verifier.

Invokes checks/verify_lower_and_quantum.py (read-only) through its documented
CLI, compares each fixture's verdict with index.json, and checks that the
expected failure category is evidenced by the failed check names.  Writes:
  reports/verifier_report.json    raw shared-verifier report (all fixtures)
  reports/verifier_selftest.json  raw shared-verifier --selftest report
  reports/runner_report.json      comparison + gaps + unexpected rejections

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    run_against_verifier.py [--verifier PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPORTS = HERE / "reports"
DEFAULT_VERIFIER = HERE.parents[4] / "checks" / "verify_lower_and_quantum.py"
WITNESS_KINDS = {"discrete_z7", "continuous_torus"}
MANIFEST_KINDS = {"povm_code", "npa_degree4", "lean_module"}

CATEGORY_CHECK_PATTERNS = {
    "discrete_duplicate_point": r"^duplicates_unique$",
    "discrete_conflict": r"^conflict_(bigint_bitmask|direct_cyclic)$",
    "discrete_coord_out_of_range": r"^schema\.points_integer_range$",
    "discrete_bad_type": r"^schema\.(d|claimed_M|points_integer_range)$",
    "discrete_wrong_d": r"^schema\.(d|points_integer_range)$",
    "discrete_claimed_M_mismatch": r"^schema\.claimed_M(_matches)?$",
    "torus_duplicate_point": r"^duplicates_unique$",
    "torus_pair_distance_below_1": r"^conflict_certificate$",
    "torus_coord_out_of_range": r"^schema\.coords_exact_rational_in_range$",
    "torus_float_coordinate": r"^schema\.coords_exact_rational_in_range$",
    "torus_bad_fraction": r"^schema\.coords_exact_rational_in_range$",
    "torus_noncanonical_fraction_string": r"^schema\.coords_exact_rational_in_range$",
    "torus_bad_type": r"^schema\.(d|claimed_M|points_list|coords_exact_rational_in_range)$",
    "torus_wrong_d": r"^schema\.(d|coords_exact_rational_in_range)$",
    "torus_claimed_M_mismatch": r"^schema\.claimed_M(_matches)?$",
    "quantum_non_psd_effect": r"^effects\.psd$",
    "quantum_gram_mismatch": r"^gram\.effects_equal_vectors_outer$",
    "quantum_inconsistent_completeness": r"^completeness\.equal_sum_to_rho$",
    "quantum_orthogonality_residual": r"^orthogonality\.confusable_pairs_zero$",
    "quantum_solver_not_clarabel": r"^solver\.clarabel_only$",
    "quantum_missing_residual": r"^residuals\.bounded$",
    "quantum_wrong_degree": r"^degree\.level_4$",
    "quantum_wrong_level": r"^degree\.level_4$",
    "quantum_non_psd_receipt": r"^(dual_receipt\.eigenvalues_psd|psd\.min_eigenvalues_bounded)$",
    "quantum_non_psd_matrix": r"^matrix\[0\]\.psd$",
    "quantum_duality_gap_mismatch": r"^objectives\.primal_dual_agreement$",
    "quantum_missing_dual_receipt": r"^dual_receipt\.present$",
    "lean_forbidden_sorry": r"^file\[0\]\.static_no_forbidden_tokens$",
    "lean_forbidden_admit": r"^file\[0\]\.static_no_forbidden_tokens$",
    "lean_forbidden_axiom": r"^file\[0\]\.static_no_forbidden_tokens$",
    "lean_forbidden_native_decide": r"^file\[0\]\.static_no_forbidden_tokens$",
    "lean_disallowed_axiom": r"^axioms\.allowed\.",
}


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run_verifier(verifier: Path, args, out_path: Path, env):
    cmd = [sys.executable, "-B", "-W", "error", str(verifier)] + list(args) + [
        "--json-out", str(out_path)]
    proc = subprocess.run(cmd, cwd=str(HERE), env=env, capture_output=True, text=True)
    if proc.stderr:
        print("verifier stderr:", proc.stderr[:2000], file=sys.stderr)
    return proc, cmd


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verifier", default=str(DEFAULT_VERIFIER))
    args = ap.parse_args()
    verifier = Path(args.verifier).resolve()
    REPORTS.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"

    index = json.loads((HERE / "index.json").read_text(encoding="utf-8"))
    fixtures = index["fixtures"]

    witness_paths = [e["file"] for e in fixtures if e["kind"] in WITNESS_KINDS]
    manifest_paths = [e["file"] for e in fixtures if e["kind"] in MANIFEST_KINDS]
    verify_args = []
    for p in witness_paths:
        verify_args += ["--witness", p]
    for p in manifest_paths:
        verify_args += ["--manifest", p]

    selftest_report_path = REPORTS / "verifier_selftest.json"
    st_proc, st_cmd = run_verifier(verifier, ["--selftest"], selftest_report_path, env)
    try:
        st_report = json.loads(selftest_report_path.read_text(encoding="utf-8"))
    except Exception as exc:
        st_report = {"error": str(exc)}

    report_path = REPORTS / "verifier_report.json"
    v_proc, v_cmd = run_verifier(verifier, verify_args, report_path, env)
    raw = json.loads(report_path.read_text(encoding="utf-8"))

    results_by_path = {}
    for r in raw.get("results", []):
        key = str(r.get("path", "")).replace("\\", "/")
        results_by_path[key] = r
        results_by_path.setdefault(Path(key).name, r)

    rows = []
    gaps = []
    unexpected_rejections = []
    for e in fixtures:
        res = results_by_path.get(e["file"]) or results_by_path.get(Path(e["file"]).name)
        if res is None:
            row = {
                "id": e["id"], "file": e["file"], "kind": e["kind"],
                "expect": e["expect"], "expected_category": e["error_category"],
                "verifier_found": False, "agreement": False,
            }
            rows.append(row)
            gaps.append({**row, "reason": "no verifier result for fixture"})
            continue
        ok = bool(res.get("ok"))
        verdict = "pass" if ok else "fail"
        failed = [c["name"] for c in res.get("checks", []) if not c.get("ok")]
        verdict_match = (verdict == e["expect"])
        if e["expect"] == "fail":
            pat = CATEGORY_CHECK_PATTERNS.get(e["error_category"])
            evidence_ok = bool(pat and any(re.search(pat, fname) for fname in failed))
        else:
            evidence_ok = bool(ok and not failed)
        agreement = bool(verdict_match and evidence_ok)
        row = {
            "id": e["id"],
            "file": e["file"],
            "kind": e["kind"],
            "expect": e["expect"],
            "expected_category": e["error_category"],
            "verifier_ok": ok,
            "verifier_status": res.get("status"),
            "verifier_accepted": bool(res.get("accepted")),
            "failed_checks": failed,
            "verdict_match": verdict_match,
            "category_evidence_match": evidence_ok,
            "agreement": agreement,
            "details": res.get("details"),
        }
        rows.append(row)
        if not agreement:
            entry = {
                "id": e["id"], "file": e["file"], "kind": e["kind"],
                "expect": e["expect"], "expected_category": e["error_category"],
                "verifier_verdict": verdict, "verifier_status": res.get("status"),
                "failed_checks": failed,
                "verdict_match": verdict_match,
                "category_evidence_match": evidence_ok,
            }
            if not verdict_match and e["expect"] == "pass":
                unexpected_rejections.append(entry)
            else:
                gaps.append(entry)

    runner_report = {
        "suite": index["suite"],
        "verifier": str(verifier),
        "verifier_sha256": sha256_file(verifier),
        "selftest": {
            "exit_code": st_proc.returncode,
            "ok": bool(st_report.get("ok")),
            "summary": {k: v for k, v in st_report.get("selftest", {}).items() if k != "tests"},
        },
        "batch": {
            "exit_code": v_proc.returncode,
            "summary": raw.get("summary"),
            "discovery": raw.get("discovery"),
        },
        "checked": len(rows),
        "verdict_matches": sum(1 for r in rows if r.get("verdict_match")),
        "category_evidence_matches": sum(1 for r in rows if r.get("category_evidence_match")),
        "agreements": sum(1 for r in rows if r.get("agreement")),
        "unexpected_rejections": unexpected_rejections,
        "gaps": gaps,
        "results": rows,
    }
    (REPORTS / "runner_report.json").write_text(
        json.dumps(runner_report, indent=2) + "\n", encoding="utf-8")
    print("selftest: ok=%s summary=%s" % (runner_report["selftest"]["ok"],
                                          runner_report["selftest"]["summary"]))
    print("batch verifier exit=%d summary=%s" % (v_proc.returncode, raw.get("summary")))
    for r in rows:
        if not r.get("agreement"):
            print("DISAGREEMENT %-10s %-70s expect=%s/%s verifier=%s failed=%s" %
                  (r.get("id"), r.get("file"), r.get("expect"), r.get("expected_category"),
                   r.get("verifier_verdict", r.get("verifier_ok")), r.get("failed_checks")))
    print("RUNNER SUMMARY: %d/%d verdict-match, %d/%d category-evidence, %d/%d agreement, "
          "%d gaps, %d unexpected rejections" %
          (runner_report["verdict_matches"], len(rows),
           runner_report["category_evidence_matches"], len(rows),
           runner_report["agreements"], len(rows),
           len(gaps), len(unexpected_rejections)))
    return 0 if not gaps and not unexpected_rejections else 1


if __name__ == "__main__":
    sys.exit(main())
