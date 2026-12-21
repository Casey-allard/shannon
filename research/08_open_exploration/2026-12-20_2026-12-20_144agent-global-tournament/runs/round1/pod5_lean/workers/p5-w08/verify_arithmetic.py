#!/usr/bin/env python3
"""Exact rational pre-verification for SandwichArithmetic.lean (p5-w08).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error verify_arithmetic.py
"""
from fractions import Fraction as F
from decimal import Decimal

L = F(3258840066218353, 10**15)
U = F(3317667207395, 10**12)
DEC = F(325884, 10**5)
SQRT5_LOWER = F(2236067977499790, 10**15)
SQRT5_UPPER = F(2236067977499789, 10**15)
COMP_BASE = F(2036699207167477, 10**15)
COMP_S20 = F(2056599295491104, 10**15)

checks = [
    ("canonical_lower_gt_decimal_325884", DEC < L),
    ("canonical_lower_gt_325884", F(325884, 100000) < L),
    ("canonical_lower_lt_upper_rational", L < U),
    ("canonical_sandwich_thresholds", DEC < L < U),
    ("sqrt5_lower_sq_gt_five", SQRT5_LOWER * SQRT5_LOWER > 5),
    ("sqrt5_upper_sq_lt_five", 5 > SQRT5_UPPER * SQRT5_UPPER),
    ("sqrt5_rational_bracket", SQRT5_UPPER * SQRT5_UPPER < 5 < SQRT5_LOWER * SQRT5_LOWER),
    ("complement_lower_strict_improvement", COMP_BASE < COMP_S20),
    ("canonical_lower_gt_sqrt5_upper_bracket", L > SQRT5_LOWER),
    ("canonical_lower_gt_three", L > 3),
    ("upper_rational_gt_three", U > 3),
    ("complement_baseline_gt_two", COMP_BASE > 2),
    ("complement_s20_gt_two", COMP_S20 > 2),
    ("ten_pow_twelve_rat", F(10, 1) ** 12 == F(1000000000000, 1)),
    ("ten_pow_fifteen_rat", F(10, 1) ** 15 == F(1000000000000000, 1)),
]

print(f"L = {L} = {Decimal(L.numerator) / Decimal(L.denominator)}")
print(f"U = {U} = {Decimal(U.numerator) / Decimal(U.denominator)}")
print(f"sqrt5 lower bracket squared = {SQRT5_LOWER * SQRT5_LOWER} (>{5})")
print(f"sqrt5 upper bracket squared = {SQRT5_UPPER * SQRT5_UPPER} (<{5})")
print(f"complement base = {COMP_BASE} = {Decimal(COMP_BASE.numerator) / Decimal(COMP_BASE.denominator)}")
print(f"complement s20  = {COMP_S20} = {Decimal(COMP_S20.numerator) / Decimal(COMP_S20.denominator)}")
print(f"complement gap  = {COMP_S20 - COMP_BASE}")

failed = []
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'} {name}")
    if not ok:
        failed.append(name)

if failed:
    raise SystemExit("FAILED: " + ", ".join(failed))
print(f"ALL {len(checks)} EXACT RATIONAL CHECKS PASSED")
