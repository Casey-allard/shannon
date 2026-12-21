#!/usr/bin/env python3
"""Exact-arithmetic pre-check for FinitePowerArithmetic.lean (p5-w04).

Every assertion below is an exact integer/rational fact about the named
finite-power values in ShannonC7/Main.lean.  Nothing here is numerical or
floating point.  Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error check_arithmetic.py
"""
from fractions import Fraction as F

checks = []


def chk(name, cond, detail=""):
    checks.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + (("  " + detail) if detail else ""))


# --- 1. Finite-power lower/upper boundaries named in Main.lean ---------------
chk("pow4_lower_le_upper", 108 <= 114, "alpha_c7_pow4_ge / alpha_c7_pow4_le_114")
chk("pow5_lower_le_upper", 367 <= 399, "alpha_c7_pow5_ge_367 / alpha_c7_pow5_le_399")
chk("pow4_upper_lt_baseline", 114 < 115, "alpha_c7_pow4_le_114 < alpha_c7_pow4_le_115")
chk("pow5_upper_lt_baseline", 399 < 401, "alpha_c7_pow5_le_399 < alpha_c7_pow5_le_401")

# --- 2. Strict chain of named lower bounds --------------------------------
chain = [3, 10, 33, 108, 367, 1109, 12119, 39652, 134753, 49496279,
         150928469, 499837158, 1638223423, 5352795852, 18184254657]
for a, b in zip(chain, chain[1:]):
    chk("lower_chain_%d_lt_%d" % (a, b), a < b)
chk("pow20_w26_strict_improvement", 18184254657 < 18184849857)
chk("pow8_s21_improves", 12119 < 12143)
chk("pow9_s21_improves", 39652 < 39676)
chk("pow9_s21c2_improves", 39676 < 39684)
chk("pow18_s21c2_improves", 1638223423 < 1643048719)
chk("pow19_s21c2_improves", 5352795852 < 5359696580)

# --- 3. Exact small-power / supermultiplicativity relations ---------------
chk("pow1_sq_lt_pow2", 3 ** 2 < 10, "alpha(C7^2)=10 > alpha(C7)^2=9")
chk("pow2_mul_pow1_lt_pow3", 10 * 3 < 33)
chk("pow3_mul_pow1_lt_pow4", 33 * 3 < 108)
chk("pow4_mul_pow1_lt_pow5", 108 * 3 < 367)
chk("pow5_mul_pow1_lt_pow6", 367 * 3 < 1109, "3*367=1101 < 1109")
chk("pow2_mul_pow3_lt_pow5", 10 * 33 < 367)
chk("pow3_sq_lt_pow6", 33 ** 2 < 1109)
chk("pow4_sq_lt_pow8", 108 ** 2 < 12119)
chk("pow5_sq_lt_pow10", 367 ** 2 < 134753)
chk("pow10_sq_lt_pow20", 134753 ** 2 < 18184254657)
chk("pow15_beats_pow5_cube", 367 ** 3 < 49496279)
chk("pow16_beats_pow8_sq", 12119 ** 2 < 150928469)
chk("pow18_beats_pow6_cube", 1109 ** 3 < 1638223423)
chk("pow20_beats_pow4_fifth", 108 ** 5 < 18184254657)
chk("pow20_w26_beats_pow10_sq", 134753 ** 2 < 18184849857)
chk("trivial_pow6_lt_record", 3 ** 6 < 1109)
chk("trivial_pow8_lt_record", 3 ** 8 < 12119)
chk("trivial_pow20_lt_record", 3 ** 20 < 18184254657)

# --- 4. Exact rational root certificates -----------------------------------
chk("rat_316over100_sq_lt_10", F(316, 100) ** 2 < 10)
chk("rat_318over100_cube_lt_33", F(318, 100) ** 3 < 33)
chk("rat_16over5_pow4_lt_108", F(16, 5) ** 4 < 108)
chk("rat_pow5_polak_schrijver_cert",
    F(325786596, 100000000) ** 5 < 367,
    "c7_lower_polak_schrijver rational root certificate")
chk("cross_pow5_polak_schrijver_cert",
    325786596 ** 5 < 367 * 100000000 ** 5)

print("ALL_PASS=" + str(all(ok for _, ok in checks)))
print("NUM_CHECKS=%d" % len(checks))
raise SystemExit(0 if all(ok for _, ok in checks) else 1)
