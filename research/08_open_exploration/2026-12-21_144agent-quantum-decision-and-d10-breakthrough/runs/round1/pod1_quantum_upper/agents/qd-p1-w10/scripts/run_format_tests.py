#!/usr/bin/env python3
"""run_format_tests.py -- deterministic format-level tests for the Pod-1
packaging pipeline (builder + verify_self + both shared verifiers).

All fixtures are created in an ephemeral tempfile.TemporaryDirectory (outside
the repo).  The only persisted artifact is outputs/format_test_report.json plus
a copy of the toy bundle in outputs/selftest_toy_bundle/ (clearly synthetic;
NOT a certificate about C7).  No synthetic npa_degree4 manifest is left in the
repository, to avoid any confusion for --scan-dir audits.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent


def find_campaign_root(p: Path):
    for q in [p] + list(p.parents):
        if (q / "checks" / "verify_lower_and_quantum.py").is_file():
            return q
    return None


def run(cmd, cwd=None):
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    p = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, env=env)
    try:
        out = json.loads(p.stdout)
    except Exception:
        out = None
    return {"returncode": p.returncode, "json": out, "stderr_tail": p.stderr[-800:],
            "stdout_head": p.stdout[:300] if out is None else None}


def main():
    root = find_campaign_root(HERE)
    bundle = AGENT / "outputs" / "selftest_toy_bundle" / "bundle.json"
    shared = root / "checks" / "verify_lower_and_quantum.py"
    pod6 = root / "checks" / "verify_rational_farkas.py"
    tests = []
    with tempfile.TemporaryDirectory(prefix="qd_p1_w10_format_") as td:
        td = Path(td)
        # ---- positive: auto (primal infeasibility, exclusion_certificate) ----
        out1 = td / "pkg_auto"
        r = run([sys.executable, "-B", "-W", "error", str(HERE / "build_pod1_manifest.py"),
                 "--bundle", str(bundle), "--out", str(out1), "--mode", "require-upper",
                 "--encoding", "auto"])
        tests.append({"name": "builder.toy.auto.require_upper", "ok": r["returncode"] == 0,
                      "rc": r["returncode"], "summary": r["json"], "stderr": r["stderr_tail"]})
        vr = run([sys.executable, "-B", "-W", "error", str(HERE / "verify_self.py"),
                  "--package", str(out1)])
        tests.append({"name": "verify_self.toy.auto", "ok": vr["returncode"] == 0 and bool(vr["json"]["ok"]),
                      "rc": vr["returncode"], "failed": vr["json"].get("failed_checks") if vr["json"] else None})
        sr = run([sys.executable, "-B", "-W", "error", str(shared), "--manifest", str(out1 / "submission.json")])
        sres = (sr["json"] or {}).get("results", [{}])[0]
        tests.append({"name": "shared_verifier.toy.npa_upper", "ok": bool(sres.get("accepted")),
                      "ok_field": sres.get("ok"), "accepted": sres.get("accepted"),
                      "status": sres.get("status"),
                      "failed": [c["name"] for c in sres.get("checks", []) if not c["ok"]]})
        p6 = run([sys.executable, "-B", "-W", "error", str(pod6),
                  "--manifest", str(out1 / "rational_farkas_manifest.json")])
        p6res = (p6["json"] or {}).get("results", [{}])[0]
        tests.append({"name": "pod6_verifier.toy.primal_infeasibility", "ok": bool(p6res.get("accepted")),
                      "claim_type": p6res.get("claim_type"),
                      "certificate_kind": p6res.get("certificate_kind"),
                      "accepted": p6res.get("accepted"),
                      "failed": [c["name"] for c in p6res.get("checks", []) if not c["ok"]]})

        # ---- positive: dual-feasibility encoding (feasibility_certificate) ----
        out2 = td / "pkg_dual"
        r2 = run([sys.executable, "-B", "-W", "error", str(HERE / "build_pod1_manifest.py"),
                  "--bundle", str(bundle), "--out", str(out2), "--mode", "require-upper",
                  "--encoding", "dual-feasibility"])
        tests.append({"name": "builder.toy.dual_feasibility.require_upper", "ok": r2["returncode"] == 0,
                      "rc": r2["returncode"], "summary": r2["json"], "stderr": r2["stderr_tail"]})
        vr2 = run([sys.executable, "-B", "-W", "error", str(HERE / "verify_self.py"),
                   "--package", str(out2)])
        tests.append({"name": "verify_self.toy.dual_feasibility",
                      "ok": vr2["returncode"] == 0 and bool(vr2["json"]["ok"]),
                      "failed": vr2["json"].get("failed_checks") if vr2["json"] else None})
        sr2 = run([sys.executable, "-B", "-W", "error", str(shared), "--manifest", str(out2 / "submission.json")])
        sres2 = (sr2["json"] or {}).get("results", [{}])[0]
        tests.append({"name": "shared_verifier.toy.dual_feasibility_npa_upper",
                      "ok": bool(sres2.get("accepted")), "status": sres2.get("status")})
        p62 = run([sys.executable, "-B", "-W", "error", str(pod6),
                   "--manifest", str(out2 / "rational_farkas_manifest.json")])
        p6res2 = (p62["json"] or {}).get("results", [{}])[0]
        tests.append({"name": "pod6_verifier.toy.dual_feasibility",
                      "ok": bool(p6res2.get("accepted")),
                      "claim_type": p6res2.get("claim_type"),
                      "certificate_kind": p6res2.get("certificate_kind"),
                      "failed": [c["name"] for c in p6res2.get("checks", []) if not c["ok"]]})

        # ---- negative: corrupted certificate must NOT be packaged as upper ----
        bad = json.loads(bundle.read_text())
        bad["claim"]["claim_id"] = "SYNTHETIC-toy-BAD-certificate-negative-test"
        bad["certificate"]["y"] = ["2"]  # breaks stationarity
        bad_path = td / "bad_bundle.json"
        bad_path.write_text(json.dumps(bad, indent=1, sort_keys=True) + "\n")
        out3 = td / "pkg_bad"
        r3 = run([sys.executable, "-B", "-W", "error", str(HERE / "build_pod1_manifest.py"),
                  "--bundle", str(bad_path), "--out", str(out3), "--mode", "require-upper"])
        tests.append({"name": "builder.bad_certificate.refuses_upper",
                      "ok": r3["returncode"] == 2,
                      "rc": r3["returncode"], "summary": r3["json"]})
        if (out3 / "submission.json").is_file():
            man = json.loads((out3 / "submission.json").read_text())
            tests.append({"name": "builder.bad_certificate.emitted_diagnostic_only",
                          "ok": man.get("claim_type") == "diagnostic",
                          "claim_type": man.get("claim_type")})
            sr3 = run([sys.executable, "-B", "-W", "error", str(shared),
                       "--manifest", str(out3 / "submission.json")])
            sres3 = (sr3["json"] or {}).get("results", [{}])[0]
            tests.append({"name": "shared_verifier.bad_certificate.not_accepted",
                          "ok": not bool(sres3.get("accepted")),
                          "accepted": sres3.get("accepted"), "status": sres3.get("status")})

        # ---- verify_self selftest (tamper detection) ----
        vs = run([sys.executable, "-B", "-W", "error", str(HERE / "verify_self.py"), "--selftest"])
        tests.append({"name": "verify_self.selftest", "ok": vs["returncode"] == 0 and
                      bool((vs["json"] or {}).get("selftest_ok")),
                      "passed": (vs["json"] or {}).get("passed"), "total": (vs["json"] or {}).get("total")})

    report = {
        "schema": "pod1-format-test-report/1",
        "disclaimer": ("Format-level tests on a SYNTHETIC toy infeasible SDP only. "
                       "Nothing here is a certificate or claim about C7 or alpha*(C7^2). "
                       "No exclusion certificate exists for the C7 K-lift."),
        "all_ok": all(t["ok"] for t in tests),
        "passed": sum(1 for t in tests if t["ok"]),
        "total": len(tests),
        "tests": tests,
    }
    outp = AGENT / "outputs" / "format_test_report.json"
    outp.write_text(json.dumps(report, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"all_ok": report["all_ok"], "passed": report["passed"], "total": report["total"],
                      "failed": [t["name"] for t in tests if not t["ok"]],
                      "report": str(outp)}, indent=1))
    return 0 if report["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
