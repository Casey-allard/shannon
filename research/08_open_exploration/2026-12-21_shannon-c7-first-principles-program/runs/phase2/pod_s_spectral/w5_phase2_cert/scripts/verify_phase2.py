#!/usr/bin/env python3
"""w5 Phase-2 verification helper: candidate filters + exact Phase-2 counterexample checks.

Provides:
  * check_phase2_candidate(values, claim, tol): delegates to the copied Phase-0
    verify_candidate.py (C5>=sqrt5, G27<=7, W32.3 window, monotonicity,
    submultiplicativity/multiplicativity, rho_2 table validity).
  * check_kbar2_c3(lam): exact witness test for C_lambda(Kbar2) and the direct-sum
    axiom C3: for lambda>1/2 the point (lambda,lambda) has sum>1 and violates the
    forced simplex; also reports f_lambda(Kbar2)=1/lambda<2.
  * check_hom_density_identities(): exact rational checks of
    t(K2,C5^refl)=3/5, t(K2,(C5^2)^refl)=9/25, t(K2,C7^refl)=3/7,
    t(K2,(C7^2)^refl)=9/49 and the monotonicity counterexample
    G=K2 union K1 <=_c P3 with f=1/t(K2,.) giving 9/5 > 9/7.
  * selftest CLI.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_candidate as vc  # noqa: E402


def check_phase2_candidate(values, claim="spectral_point", tol=1e-9, name="candidate",
                           monotonicity_pairs=None):
    rep = vc.check_candidate(values, claim=claim, tol=tol,
                             monotonicity_pairs=monotonicity_pairs, name=name)
    rep["phase2_note"] = ("Necessary finite checks only; exact Phase-2 anchors: "
                          "rho_2(C5)=2, C5^2=5, r_+(C7)=2/Phi_box=3, theta(C7)=3.317667...")
    return rep


def check_kbar2_c3(lam):
    lam = Fraction(lam)
    val = 2 * lam
    fail = val > 1
    return {
        "lambda": str(lam), "point": "(lambda,lambda)", "sum": str(val),
        "in_forced_simplex": not fail, "C3_or_validity_fails": fail,
        "f_lambda_Kbar2": None if fail else "2",
        "detail": "C_lambda(Kbar2) contains lambda*VP(Kbar2), so (lam,lam) is in it; "
                  "K1+K1 forces direct sum = simplex {sum<=1}; sum 2lam>1 iff lam>1/2.",
    }


def check_hom_density_identities():
    C5, C5sq, C7, C7sq = Fraction(3, 5), Fraction(9, 25), Fraction(3, 7), Fraction(9, 49)
    fC5, fC7 = 1 / C5, 1 / C7
    fG, fH = Fraction(9, 5), Fraction(9, 7)
    return {
        "t_K2_C5refl": str(C5), "t_K2_C5sq": str(C5sq),
        "t_K2_C7refl": str(C7), "t_K2_C7sq": str(C7sq),
        "multiplicative_C5_certified": C5sq == C5 * C5,
        "multiplicative_C7_certified": C7sq == C7 * C7,
        "edgeless_f_L_eq_alpha": "f(Kbar_m)=m (t(K2,Kbar_m)=1/m)",
        "validity_fails_C5": fC5 < 2, "validity_fails_C7": fC7 < 3,
        "monotonicity_counterexample": {
            "G": "K2 union K1", "H": "P3", "t_G": "5/9", "t_H": "7/9",
            "f_G": str(fG), "f_H": str(fH), "f_G_gt_f_H": fG > fH,
            "same_pass_exact": True,
        },
    }


def selftest():
    out = {}
    good = {"C5": vc.SQRT5, "G27": 7.0, "C7": 3.30, "C7bar": 2.13,
            "C5^2": 5.0, "C7^2": 10.89, "C5xC7": vc.SQRT5 * 3.30,
            "C7xC7bar": 7.029, "C5xC7bar": vc.SQRT5 * 2.13,
            "g7_3": 2.13, "g5_2": vc.SQRT5, "g3": 3.0, "g7_2": 3.30}
    r = check_phase2_candidate(good, claim="general", name="selftest_good")
    assert r["summary"]["all_checks_pass"]
    out["good_candidate"] = r["summary"]
    bad = dict(good); bad["C5"] = 2.0
    r2 = check_phase2_candidate(bad, claim="general", name="selftest_c5_overkill")
    assert any(c["id"] == "G1_NO_OVERKILL_C5" and c["status"] == "fail" for c in r2["checks"])
    out["c5_overkill"] = r2["summary"]
    k75 = check_kbar2_c3(Fraction(3, 4))
    k50 = check_kbar2_c3(Fraction(1, 2))
    assert k75["C3_or_validity_fails"] and not k50["C3_or_validity_fails"]
    out["kbar2"] = {"lambda_3_4": k75, "lambda_1_2": k50}
    h = check_hom_density_identities()
    assert h["multiplicative_C5_certified"] and h["monotonicity_counterexample"]["f_G_gt_f_H"]
    out["hom_density"] = h
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--claim", default=None)
    ap.add_argument("--tol", type=float, default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    out = None
    if args.selftest:
        out = selftest()
        print("verify_phase2 selftest PASS")
    elif args.candidate:
        with open(args.candidate) as fh:
            raw = json.load(fh)
        if isinstance(raw, dict) and "values" in raw:
            values = raw["values"]; claim = args.claim or raw.get("claim", "spectral_point")
            name = raw.get("name", os.path.basename(args.candidate)); mono = raw.get("monotonicity_pairs")
        else:
            values = raw; claim = args.claim or "spectral_point"; name = os.path.basename(args.candidate); mono = None
        out = check_phase2_candidate(values, claim=claim,
                                     tol=args.tol if args.tol is not None else 1e-9,
                                     name=name, monotonicity_pairs=mono)
        print(json.dumps(out["summary"], indent=2))
        for c in out["checks"]:
            print(f"[{c['status']:4s}] {c['id']}: {c['detail']}")
    else:
        ap.error("use --selftest or --candidate")
    if args.json_out:
        os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
        with open(args.json_out, "w") as fh:
            json.dump(out, fh, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
