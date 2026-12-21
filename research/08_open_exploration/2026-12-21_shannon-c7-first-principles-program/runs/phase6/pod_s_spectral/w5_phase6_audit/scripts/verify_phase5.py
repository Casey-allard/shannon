#!/usr/bin/env python3
"""w5 Phase-5 verification helper.

Wraps check_phase4_candidate (C5,G27,Q validity/submultiplicativity) and adds
Phase-5 H3 arithmetic certificate checks:
  * C_lower from rho2(Q)<=4.006566105809835: C>=21/r^2=1.3082015799...;
  * C_at_rho2_4=21/16=1.3125;
  * any theta-separating H3 constant at rho2=4 requires C<theta(Q)/4=1.3041886882.
Selftest checks the incompatibility C_lower > theta/4 and candidate filters.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_phase4 as v4  # noqa: E402

SQRT21 = math.sqrt(21.0)
R_UPPER = Fraction("4.006566105809835")
C_LOWER = Fraction(21, 1) / (R_UPPER * R_UPPER)
C_RHO4 = Fraction(21, 16)
THETA_Q_UPPER = Fraction("5.216754752740533")  # upper rational bracket / rounded
C_UPPER = THETA_Q_UPPER / 4


def h3_arithmetic():
    return {
        "rho2_upper": str(R_UPPER), "C_lower_exact": str(C_LOWER),
        "C_lower_decimal": float(C_LOWER), "C_exact_if_rho2_4": str(C_RHO4),
        "theta_over_4_upper": str(C_UPPER), "theta_over_4_decimal": float(C_UPPER),
        "incompatibility_exact": C_LOWER > C_UPPER,
        "gap_decimal": float(C_LOWER - C_UPPER),
        "C_ge_1_30819": C_LOWER >= Fraction(130819, 100000),
        "C_ge_1_3125_if_rho2_4": C_RHO4 >= Fraction(13125, 10000),
        "C_eq_5_over_4_dead": Fraction(5, 4) < C_LOWER,
    }


def selftest():
    out = {"h3_arithmetic": h3_arithmetic()}
    assert out["h3_arithmetic"]["incompatibility_exact"]
    assert out["h3_arithmetic"]["C_ge_1_30819"]
    # Phase-4 candidate filter sanity (delegated)
    base = {"C5": math.sqrt(5.0), "G27": 7.0, "C7": 3.30, "C7bar": 2.13,
            "C5^2": 5.0, "C7^2": 10.89, "C5xC7": math.sqrt(5.0) * 3.30,
            "C7xC7bar": 7.029, "C5xC7bar": math.sqrt(5.0) * 2.13,
            "g7_3": 2.13, "g5_2": math.sqrt(5.0), "g3": 3.0, "g7_2": 3.30, "Q": 5.21675}
    r = v4.check_phase4_candidate(base, claim="general", name="phase5_selftest_good")
    assert r["summary"]["all_checks_pass"]
    out["candidate_filter_pass"] = r["summary"]
    bad = dict(base); bad["Q"] = 4.5
    r2 = v4.check_phase4_candidate(bad, claim="spectral_point", name="phase5_selftest_badQ")
    assert not r2["summary"]["all_checks_pass"]
    out["bad_Q_filter_fail"] = r2["summary"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    if args.selftest:
        out = selftest()
        print("verify_phase5 selftest PASS")
        print(json.dumps(out["h3_arithmetic"], indent=2))
    else:
        ap.error("use --selftest")
    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump(out, fh, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
