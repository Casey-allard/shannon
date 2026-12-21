#!/usr/bin/env python3
"""w5 Phase-4 verification helper around Q=Q_H.

Wraps copied Phase-0 verify_candidate.check_candidate (C5, G27, W32.3, monotonicity,
submultiplicativity) and adds Q checks:
  * validity: f(Q) >= alpha(Q)=4;
  * for a multiplicative/spectral-point candidate: f(Q) >= sqrt(21), because
    alpha(Q^2)>=21 (Phase-3 verified 21-set) and f(Q)^2 >= alpha(Q^2);
  * a finite-level value in [4, theta(Q)=5.21675475...] is NOT automatically a
    Theta bound: verify submultiplicativity/multiplicativity across powers.
Usage: --selftest or --candidate file.json [--claim spectral_point] [--tol 1e-9]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_candidate as vc  # noqa: E402

SQRT21 = math.sqrt(21.0)
THETA_Q = 5.216754752740532


def check_phase4_candidate(values, claim="spectral_point", tol=1e-9, name="candidate",
                           monotonicity_pairs=None):
    rep = vc.check_candidate(values, claim=claim, tol=tol,
                             monotonicity_pairs=monotonicity_pairs, name=name)
    extra = []
    qval = values.get("Q")
    if qval is not None:
        extra.append({"id": "Q_VALIDITY_ALPHA4", "status": "pass" if qval >= 4 - tol else "fail",
                      "detail": f"f(Q)={qval} must be >= alpha(Q)=4"})
        if claim in ("spectral_point", "multiplicative", "all_n", "general"):
            extra.append({"id": "Q_SQRT21_LOWER", "status": "pass" if qval >= SQRT21 - tol else "fail",
                          "detail": f"f(Q)={qval} must be >= sqrt(alpha(Q^2))=sqrt21={SQRT21:.12f} for multiplicative bounds"})
        if qval < THETA_Q - 1e-7:
            extra.append({"id": "Q_BELOW_THETA_INFO", "status": "info",
                          "detail": f"f(Q)={qval} < theta(Q)={THETA_Q}; a finite/pre-asymptotic value is not a Theta bound; "
                                    "check multiplicativity/validity on all graphs and powers."})
        elif abs(qval - THETA_Q) < 1e-5:
            extra.append({"id": "Q_THETA_SHAPED", "status": "info",
                          "detail": f"f(Q)~theta(Q)={THETA_Q} (theta-shaped, not a strict improvement)"})
    rep["checks"].extend(extra)
    rep["summary"] = {"checks_total": len(rep["checks"]),
                      "n_pass": sum(c["status"] == "pass" for c in rep["checks"]),
                      "n_fail": sum(c["status"] == "fail" for c in rep["checks"]),
                      "n_info": sum(c["status"] == "info" for c in rep["checks"]),
                      "all_checks_pass": all(c["status"] != "fail" for c in rep["checks"]),
                      "n_checks": len(rep["checks"])}
    rep["phase4_note"] = ("Q anchors: alpha=4, omega=8, theta(Q)=theta(C7)^3/7=5.216754752740532..., "
                          "alpha(Q^2)>=21 => multiplicative f(Q)>=sqrt21; exact 21-set lower not proved here.")
    return rep


def selftest():
    out = {}
    # valid theta-like candidate on basic anchors; verify_candidate keys expected: C5,G27,etc
    base = {"C5": math.sqrt(5.0), "G27": 7.0, "C7": 3.30, "C7bar": 2.13,
            "C5^2": 5.0, "C7^2": 10.89, "C5xC7": math.sqrt(5.0) * 3.30,
            "C7xC7bar": 7.029, "C5xC7bar": math.sqrt(5.0) * 2.13,
            "g7_3": 2.13, "g5_2": math.sqrt(5.0), "g3": 3.0, "g7_2": 3.30}
    good = dict(base); good["Q"] = THETA_Q
    r = check_phase4_candidate(good, claim="general", name="selftest_good")
    assert r["summary"]["all_checks_pass"], r["checks"]
    out["good_candidate"] = r["summary"]
    badq = dict(base); badq["Q"] = 4.5
    r2 = check_phase4_candidate(badq, claim="spectral_point", name="selftest_badQ")
    assert any(c["id"] == "Q_SQRT21_LOWER" and c["status"] == "fail" for c in r2["checks"])
    out["bad_Q_sqrt21"] = r2["summary"]
    infoq = dict(base); infoq["Q"] = 5.078635
    r3 = check_phase4_candidate(infoq, claim="general", name="selftest_info")
    assert any(c["id"] == "Q_BELOW_THETA_INFO" for c in r3["checks"])
    out["finite_info_Q"] = r3["summary"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--claim", default=None)
    ap.add_argument("--tol", type=float, default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    if args.selftest:
        out = selftest()
        print("verify_phase4 selftest PASS")
    elif args.candidate:
        with open(args.candidate) as fh:
            raw = json.load(fh)
        if isinstance(raw, dict) and "values" in raw:
            values = raw["values"]; claim = args.claim or raw.get("claim", "spectral_point")
            name = raw.get("name", os.path.basename(args.candidate)); mono = raw.get("monotonicity_pairs")
        else:
            values = raw; claim = args.claim or "spectral_point"; name = os.path.basename(args.candidate); mono = None
        out = check_phase4_candidate(values, claim=claim,
                                     tol=args.tol if args.tol is not None else 1e-9,
                                     name=name, monotonicity_pairs=mono)
        print(json.dumps(out["summary"], indent=2))
        for c in out["checks"]:
            print(f"[{c['status']:4s}] {c['id']}: {c['detail']}")
    else:
        ap.error("use --selftest or --candidate")
    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump(out, fh, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
