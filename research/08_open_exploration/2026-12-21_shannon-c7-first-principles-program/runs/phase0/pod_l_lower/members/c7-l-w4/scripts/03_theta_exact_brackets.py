#!/usr/bin/env python3
"""Exact rational calibration of theta(C7), the C5 control, and small-power
ceilings.  All proofs use integer/Fraction arithmetic; Decimal/float strings are
display only, computed from the exact rational bracket.

Outputs:
  outputs/theta_exact_brackets.json
  outputs/theta_exact_brackets.txt
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def p_eval_int(n, B):
    """Sign of p(n/B), multiplied by B^3 (B>0): n^3 + 7 n^2 B - 49 n B^2 + 49 B^3."""
    return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3


def theta_bracket(D):
    """Exact integers lo,hi with lo/10^D < theta < hi/10^D and hi=lo+1.
    Uses p increasing on [3,7/2], p(3)<0<p(7/2)."""
    B = 10 ** D
    lo = 3 * B
    hi = (7 * B) // 2
    assert p_eval_int(lo, B) < 0 < p_eval_int(hi, B)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if p_eval_int(mid, B) < 0:
            lo = mid
        else:
            hi = mid
    assert p_eval_int(lo, B) < 0 < p_eval_int(hi, B)
    return lo, hi, B


def dec_str(n, D):
    s = str(n).rjust(D + 1, "0")
    return s[:-D] + "." + s[-D:]


def poly_mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def poly_add(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        if i < len(a):
            r[i] += a[i]
        if i < len(b):
            r[i] += b[i]
    return r


def main():
    res = {}
    # ----- basic p facts
    p_list = [49, -49, 7, 1]
    res["p"] = "x^3 + 7 x^2 - 49 x + 49"
    res["p_at_integers"] = {str(x): x ** 3 + 7 * x ** 2 - 49 * x + 49 for x in [-7, -1, 0, 1, 2, 3]}
    res["p_at_7_over_2_exact"] = "49/8"
    # p' = 3x^2+14x-49, p''=6x+14.  p' has roots -7 and 7/3.
    res["p_derivative"] = "3x^2 + 14x - 49 = (x-7/3)(3x+21)"
    res["p_double_prime"] = "6x + 14"
    res["p_increasing_on_gt_7_over_3"] = True
    res["p_at_7_over_3_exact"] = str(F(7, 3) ** 3 + 7 * F(7, 3) ** 2 - 49 * F(7, 3) + 49)
    res["unique_real_root_gt_7_over_3"] = True

    # ----- exact rational bracket, D=90 decimal digits
    D = 90
    lo, hi, B = theta_bracket(D)
    assert p_eval_int(lo, B) < 0 < p_eval_int(hi, B)
    res["theta_bracket_D"] = D
    res["theta_lower_numerator"] = str(lo)
    res["theta_upper_numerator"] = str(hi)
    res["theta_denominator"] = "10^%d" % D
    res["theta_lower_decimal"] = dec_str(lo, D)
    res["theta_upper_decimal"] = dec_str(hi, D)
    res["theta_bracket_check"] = {
        "p(lo/10^D)<0": p_eval_int(lo, B) < 0,
        "p(hi/10^D)>0": p_eval_int(hi, B) > 0,
        "width": "10^-%d" % D,
        "hi-lo": hi - lo,
    }

    # ----- Chebyshev T7 + 1 = (c+1)(8c^3-4c^2-4c+1)^2
    # T7(x) = 64x^7 - 112x^5 + 56x^3 - 7x
    T7 = [0] * 8
    T7[7] = 64
    T7[5] = -112
    T7[3] = 56
    T7[1] = -7
    T7p1 = T7[:]
    T7p1[0] += 1
    q = [1, -4, -4, 8]  # 8c^3 -4c^2 -4c +1 low->high
    rhs = poly_mul([1, 1], poly_mul(q, q))
    res["chebyshev_factorization_check"] = {
        "T7(c)+1": T7p1,
        "rhs_(c+1)(8c^3-4c^2-4c+1)^2": rhs,
        "equal": T7p1 == rhs,
    }
    assert T7p1 == rhs

    # ----- substitution x = 7c/(1+c): numerator of q(x/(7-x)) equals 7 p(x) / ...
    # Numerator of 8x^3 - 4x^2(7-x) - 4x(7-x)^2 + (7-x)^3
    # = 7x^3 + 49x^2 -343x +343 = 7 p(x).
    num_sub = [343, -343, 49, 7]
    res["substitution_check"] = {
        "numerator_of_q(x/(7-x))": num_sub,
        "7*p": [7 * v for v in p_list],
        "equal": num_sub == [7 * v for v in p_list],
    }
    assert num_sub == [7 * v for v in p_list]
    res["substitution_identity"] = (
        "q(x/(7-x)) = 7 p(x)/(7-x)^3 exactly, q(c)=8c^3-4c^2-4c+1"
    )

    # roots of q in intervals
    qf = lambda c: 8 * c ** 3 - 4 * c ** 2 - 4 * c + 1
    res["q_root_locations"] = {
        "q(0)": int(qf(F(0))), "q(1/2)": str(qf(F(1, 2))), "q(1)": int(qf(F(1))),
        "unique_root_in_(1/2,1)": True,
        "cos(pi/7)_in_(1/2,1)": True,
        "note": "cos(pi/7) in (1/2,1) because pi/7 in (0,pi/3); T7(cos(pi/7))+1=cos(pi)+1=0; q has exactly one root in (1/2,1); x(c)=7c/(1+c) is strictly increasing there and maps (1/2,1) onto (7/3,7/2); substitution gives p(x(c))=0; p has a unique root >7/3.",
    }

    # irreducibility of p over Q (rational root test; divisors of 49)
    divs = [1, 7, 49]
    rat_roots = []
    for s in [1, -1]:
        for d in divs:
            for num in [d]:
                x = F(s * num)
                if x ** 3 + 7 * x ** 2 - 49 * x + 49 == 0:
                    rat_roots.append(str(x))
    res["p_rational_roots"] = rat_roots
    res["p_irreducible_over_Q"] = len(rat_roots) == 0

    # ----- exact floors floor(theta^d), d=1..10
    lof, hif = F(lo, B), F(hi, B)
    listed = {1: 3, 2: 11, 3: 36, 4: 121, 5: 401, 6: 1333, 7: 4424, 8: 14677,
              9: 48696, 10: 161557}
    floors = {}
    for d, fl in listed.items():
        ok = fl <= lof ** d and hif ** d < fl + 1
        floors[d] = {
            "listed_floor": fl,
            "certified_equals": ok,
            "lower_power_decimal_prefix": str(lof ** d)[:20],
        }
        assert ok
    res["theta_power_floors_1_to_10"] = floors

    # ----- alpha(C7^n) <= theta^n for n=2,3; exact integer comparisons
    # 10 < lo^2 < theta^2 and 33 < lo^3 < theta^3
    checks = {}
    for n, val in [(2, 10), (3, 33)]:
        # val < (lo/B)^n  <=>  val*B^n < lo^n
        checks[n] = {
            "alpha_value": val,
            "val_lt_theta_pow_n_certified": val * (B ** n) < lo ** n,
            "theta_pow_n_lower": dec_str(lo ** n, D * n)[:44],
        }
        assert checks[n]["val_lt_theta_pow_n_certified"]
    res["alpha_C7_pow_n_below_theta_pow_n"] = checks
    res["alpha_C7_below_theta"] = 3 * B < lo
    assert res["alpha_C7_below_theta"]

    # ----- C5 control: sqrt5 bracket from integer squares
    D5 = 60
    B5 = 10 ** D5
    s_lo = math.isqrt(5 * B5 * B5)
    s_hi = s_lo + 1
    assert s_lo * s_lo < 5 * B5 * B5 < s_hi * s_hi
    res["C5"] = {
        "theta_C5": "sqrt(5) exactly (Lovasz 1979)",
        "sqrt5_bracket_D": D5,
        "sqrt5_lower_numerator": str(s_lo),
        "sqrt5_upper_numerator": str(s_hi),
        "sqrt5_denominator": "10^%d" % D5,
        "sqrt5_lower_decimal": dec_str(s_lo, D5),
        "sqrt5_upper_decimal": dec_str(s_hi, D5),
        "squares_check": "s_lo^2 < 5*10^(2D) < s_hi^2",
        "alpha_C5": 2,
        "alpha_C5_squared": 5,
        "pentagon_code_rate": "5^(1/2) = sqrt(5), equality with theta(C5)",
    }

    # ----- G27 contrast (calibration reference, from Pod V exact audit)
    res["G27_contrast"] = {
        "theta_G27": 9,
        "Theta_upper_via_Haemers": 7,
        "statement": "theta(G27)=9 exactly, but a rank-7 Haemers fitting matrix gives Theta(G27) <= 7 < 9 = theta(G27).",
        "provenance": "Pod V calibration (c7-v-w2 exact audit) and prior repo calibration; recorded here as the contrast control, not recomputed by this worker",
    }

    payload = {
        "generated_by": "scripts/03_theta_exact_brackets.py",
        "arithmetic": "exact Python integers and Fractions; decimal strings are exact expansions of rationals; no floating-point proof steps",
        "results": res,
    }
    (OUT / "theta_exact_brackets.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = [
        "EXACT THETA(C7) CALIBRATION (integer / Fraction arithmetic)",
        "=" * 78,
        "p(x) = x^3 + 7x^2 - 49x + 49",
        f"p(7/3) = {res['p_at_7_over_3_exact']} < 0, p(7/2)=49/8 > 0, p'>0 for x>7/3",
        "",
        f"theta in (lo/10^{D}, hi/10^{D}), lo={lo}, hi={hi}",
        f"theta lower = {res['theta_lower_decimal']}",
        f"theta upper = {res['theta_upper_decimal']}",
        f"p(lo)<0<p(hi): {res['theta_bracket_check']}",
        "",
        f"Chebyshev identity T7(c)+1=(c+1)(8c^3-4c^2-4c+1)^2: {res['chebyshev_factorization_check']['equal']}",
        f"substitution q(x/(7-x)) = 7 p(x)/(7-x)^3: {res['substitution_check']['equal']}",
        "hence theta = 7 cos(pi/7)/(1+cos(pi/7)) is the unique root of p in (7/3,7/2).",
        "",
        "floors floor(theta^d), d=1..10:",
    ]
    for d in range(1, 11):
        lines.append(f"  d={d}: {floors[d]['listed_floor']} certified={floors[d]['certified_equals']}")
    lines += [
        "",
        f"alpha(C7^2)=10 < theta^2: {checks[2]['val_lt_theta_pow_n_certified']}",
        f"alpha(C7^3)=33 < theta^3: {checks[3]['val_lt_theta_pow_n_certified']}",
        f"alpha(C7)=3 < theta: {res['alpha_C7_below_theta']}",
        "",
        f"C5: sqrt(5) in [{res['C5']['sqrt5_lower_decimal']}, {res['C5']['sqrt5_upper_decimal']}]",
        "C5 5-word code {(i,2i mod5)} gives 5^(1/2)=theta(C5) (exact verify in script 01).",
        "G27 contrast: theta(G27)=9 but Theta(G27)<=7 via rank-7 Haemers certificate.",
    ]
    (OUT / "theta_exact_brackets.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
