#!/usr/bin/env python3
"""Independent exact-arithmetic + high-precision check for GateThresholdArithmetic.

Part A mirrors every rational inequality proved in GateThresholdArithmetic.lean
using Python's exact `fractions.Fraction` (no floating point).
Part B computes cos(pi/7) with a 110-digit `decimal.Decimal` series to record
which side of the true transcendental values the gate's decimal rationals lie
on and the size of the complement-squeeze margin.  Part B is numerical
evidence only, not a proof and not part of the Lean module.
"""
from __future__ import annotations

import decimal
from decimal import Decimal, getcontext
from fractions import Fraction as F

getcontext().prec = 110

V = F(33176672073940954, 10**16)
S = F(2109916264174742, 10**15)


def exact_checks() -> list[tuple[str, bool]]:
    sq = lambda r: r * r
    cube = lambda r: r * r * r
    checks: list[tuple[str, bool]] = [
        # sqrt5 brackets
        ("sqrt5 15dp lower: lo^2 < 5", sq(F(2236067977499789, 10**15)) < 5),
        ("sqrt5 15dp upper: 5 < hi^2", 5 < sq(F(2236067977499790, 10**15))),
        ("sqrt5 18dp lower: lo^2 < 5", sq(F(2236067977499789696, 10**18)) < 5),
        ("sqrt5 18dp upper: 5 < hi^2", 5 < sq(F(2236067977499789697, 10**18))),
        ("sqrt5 12dp lower: lo^2 < 5", sq(F(2236067977499, 10**12)) < 5),
        ("sqrt5 12dp upper: 5 < hi^2", 5 < sq(F(2236067977500, 10**12))),
        ("sqrt5 nesting 12dp < 15dp", F(2236067977499, 10**12) < F(2236067977499789, 10**15)),
        ("sqrt5 15dp lo < hi", F(2236067977499789, 10**15) < F(2236067977499790, 10**15)),
        ("sqrt5 nesting 15dp < 18dp", F(2236067977499789, 10**15) < F(2236067977499789696, 10**18)),
        ("sqrt5 nesting 18dp < 15dp hi", F(2236067977499789697, 10**18) < F(2236067977499790, 10**15)),
        ("sqrt5 nesting 15dp hi < 12dp hi", F(2236067977499790, 10**15) < F(2236067977500, 10**12)),
        # vartheta decimal rational
        ("varthetaDec > 0", V > 0),
        ("varthetaDec > 3.3176672073940", F(33176672073940, 10**13) < V),
        ("varthetaDec < 3.3176672073941", V < F(33176672073941, 10**13)),
        ("varthetaDec > 3.317667207394095", F(3317667207394095, 10**15) < V),
        ("varthetaDec < 3.317667207394096", V < F(3317667207394096, 10**15)),
        ("varthetaDec^2 exact identity",
         V**2 == F(275172892475453390479360169607529,
                   25000000000000000000000000000000)),
        ("varthetaDec^3 exact identity",
         V**3 == F(4564660408647965685898050195755883306935249921333,
                   125000000000000000000000000000000000000000000000)),
        ("11 < varthetaDec^2", 11 < V**2),
        ("varthetaDec^2 < 11.01", V**2 < F(1101, 100)),
        ("11.006915 < varthetaDec^2", F(11006915, 10**6) < V**2),
        ("varthetaDec^2 < 11.006916", V**2 < F(11006916, 10**6)),
        ("36 < varthetaDec^3", 36 < V**3),
        ("varthetaDec^3 < 37", V**3 < 37),
        ("36.517 < varthetaDec^3", F(36517, 1000) < V**3),
        ("varthetaDec^3 < 36.518", V**3 < F(36518, 1000)),
        # sec decimal rational
        ("secDec > 0", S > 0),
        ("secDec > 2109916264174741/10^15", F(2109916264174741, 10**15) < S),
        ("secDec < 2109916264174743/10^15", S < F(2109916264174743, 10**15)),
        ("secDec > 2.1099", F(21099, 10**4) < S),
        ("secDec < 2.11", S < F(211, 100)),
        # complement squeeze arithmetic
        ("7 / varthetaDec exact identity",
         F(7, 1) / V == F(35000000000000000, 16588336036970477)),
        ("secDec < 7 / varthetaDec", S < F(7, 1) / V),
        ("7 / varthetaDec < 2109916264174743/10^15",
         F(7, 1) / V < F(2109916264174743, 10**15)),
        ("secDec * varthetaDec < 7", S * V < 7),
        # Species 1 local-conditioning baselines
        ("(3/7)^4 == 81/2401", F(3, 7) ** 4 == F(81, 2401)),
        ("(3/7)^5 == 243/16807", F(3, 7) ** 5 == F(243, 16807)),
        ("(3/7)^6 == 729/117649", F(3, 7) ** 6 == F(729, 117649)),
        ("(3/7)^7 == 2187/823543", F(3, 7) ** 7 == F(2187, 823543)),
        ("(3/7)^d > 0 for d=4,5,6,7",
         all(F(3, 7) ** d > 0 for d in (4, 5, 6, 7))),
    ]
    return checks


def atan_inv(n: int) -> Decimal:
    """atan(1/n) by its alternating Taylor series at the current precision."""
    x = Decimal(1) / Decimal(n)
    x2 = x * x
    term = x
    total = term
    k = 1
    while True:
        term = -term * x2
        add = term / Decimal(2 * k + 1)
        if add == 0:
            break
        total += add
        k += 1
    return total


def cos_dec(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    total = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        if term == 0:
            break
        total += term
        k += 1
    return total


def high_precision_report() -> None:
    pi = Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)
    c = cos_dec(pi / Decimal(7))
    vartheta = Decimal(7) * c / (Decimal(1) + c)
    one_plus_sec = Decimal(1) + Decimal(1) / c
    v_dec = Decimal(V.numerator) / Decimal(V.denominator)
    s_dec = Decimal(S.numerator) / Decimal(S.denominator)
    seven_over_vdec = Decimal(7) / v_dec
    print("\n[Part B] independent 110-digit Decimal series (numerical evidence only)")
    print("  pi                 =", str(pi)[:55])
    print("  cos(pi/7)          =", str(c)[:55])
    print("  vartheta(C7)       =", str(vartheta)[:55])
    print("  1 + sec(pi/7)      =", str(one_plus_sec)[:55])
    print("  vartheta_dec (V)   =", str(v_dec))
    print("  sec_dec (S)        =", str(s_dec))
    print("  V - vartheta(C7)   =", (v_dec - vartheta))
    print("  1+sec - S          =", (one_plus_sec - s_dec))
    print("  7/V - 1+sec        =", (seven_over_vdec - one_plus_sec))
    print("  7/V - S            =", (seven_over_vdec - s_dec))
    # Claims are stated only where the high-precision series confirms them.
    assert vartheta < v_dec, "expected the 16-digit decimal V to round up"
    assert s_dec < one_plus_sec, "expected the 15-digit decimal S to round down"
    assert s_dec < seven_over_vdec
    print("  side check: vartheta(C7) < V ; S < 1+sec(pi/7) ; S < 7/V  [all true]")


def main() -> int:
    checks = exact_checks()
    failed = [label for label, ok in checks if not ok]
    print("[Part A] exact Fraction checks mirroring GateThresholdArithmetic.lean")
    for i, (label, ok) in enumerate(checks, 1):
        print(f"  {i:2d}. {'PASS' if ok else 'FAIL'}  {label}")
    print(f"[Part A] {len(checks) - len(failed)}/{len(checks)} PASS")
    high_precision_report()
    if failed:
        print("[FAILED]", failed)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
