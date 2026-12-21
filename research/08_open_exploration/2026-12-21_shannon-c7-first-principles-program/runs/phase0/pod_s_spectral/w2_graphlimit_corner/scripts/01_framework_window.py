#!/usr/bin/env python3
"""Exact/rational verification of the spectral-point framework constants and the W32.3 window.

Everything certified here is exact rational arithmetic (fractions.Fraction).  No floating
point is used in any inequality test.  The only transcendental input is cos(pi/7): it is
enclosed by two exact rationals obtained from Taylor series with explicit alternating-series
remainders, and pi is enclosed by Machin's formula with rational arctan series.

Outputs: outputs/01_framework_window.json
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.set_int_max_str_digits(0)

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# exact rational interval primitives
# ---------------------------------------------------------------------------
def rat_bounds_from_decimal(s: str):
    return F(s)


def arctan_interval(x: F, terms: int):
    """arctan(x) for 0 <= x <= 1 via alternating Taylor series (exact rational bounds).

    For 0 <= x <= 1 the terms x^(2k+1)/(2k+1) decrease to 0 (at x=1 not strictly, so we
    only call with x <= 1/5).  Partial sums alternate around the true value, hence the
    value lies between S_N and S_{N+1}.
    """
    assert 0 <= x <= F(1, 5)
    s = F(0)
    sign = 1
    vals = []
    xpow = x
    for k in range(terms + 1):
        term = xpow / (2 * k + 1)
        s += sign * term
        vals.append(s)
        sign = -sign
        xpow *= x * x
    lo = min(vals[-1], vals[-2])
    hi = max(vals[-1], vals[-2])
    return lo, hi


def pi_interval(terms: int = 12):
    """Machin: pi = 16 arctan(1/5) - 4 arctan(1/239)."""
    a_lo, a_hi = arctan_interval(F(1, 5), terms)
    b_lo, b_hi = arctan_interval(F(1, 239), terms)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    return lo, hi


def cos_interval(lo: F, hi: F, terms: int = 12):
    """cos on [lo,hi] subset [0,1], where cos is decreasing and its Taylor series at 0
    has alternating decreasing terms.  Returns rational enclosure of [cos(hi), cos(lo)]."""
    def cos_pt(x: F):
        s = F(0)
        sign = 1
        x2 = x * x
        xp = F(1)
        vals = []
        for k in range(terms + 1):
            term = xp / _fact(2 * k)
            s += sign * term
            vals.append(s)
            sign = -sign
            xp *= x2
        return min(vals[-1], vals[-2]), max(vals[-1], vals[-2])

    a_lo, a_hi = cos_pt(lo)
    b_lo, b_hi = cos_pt(hi)
    # cos is decreasing on [0,1]
    return b_lo, a_hi


def _fact(n: int) -> int:
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def sqrt_interval(n: int, digits: int = 30):
    """Exact rational enclosure of sqrt(n): find integers a,b with a^2 <= n*10^(2d) <= b^2."""
    scale = 10 ** digits
    N = n * scale * scale
    a = 1
    # integer square root by bisection
    lo, hi = 0, 4 * scale
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid * mid <= N:
            lo = mid
        else:
            hi = mid
    return F(lo, scale), F(hi, scale)


def main():
    res = {}

    # ---------------- exact constants ---------------------------------------
    pi_lo, pi_hi = pi_interval(14)
    assert pi_lo < pi_hi and F(314, 100) < pi_lo and pi_hi < F(22, 7)
    res["pi_interval_float"] = [float(pi_lo), float(pi_hi)]
    res["pi_brackets_3.14_and_22_over_7"] = bool(F(314, 100) < pi_lo and pi_hi < F(22, 7))

    x_lo, x_hi = pi_lo / 7, pi_hi / 7
    assert x_hi <= 1
    c_lo, c_hi = cos_interval(x_lo, x_hi, 16)
    # cos(pi/7) ~ 0.9009688679
    res["cos_pi_over_7_interval_float"] = [float(c_lo), float(c_hi)]
    assert F(900968867902419, 10**15) < c_lo < c_hi < F(9009688679024192, 10**16)

    # theta(C7) = 7 c/(1+c), increasing in c
    theta_lo = 7 * c_lo / (1 + c_lo)
    theta_hi = 7 * c_hi / (1 + c_hi)
    res["theta_C7_interval_float"] = [float(theta_lo), float(theta_hi)]
    # compare with the recorded 16-digit decimal
    rec_theta = F("3.3176672073940954")
    res["theta_matches_recorded_3.3176672073940954"] = bool(theta_lo <= rec_theta <= theta_hi)
    res["theta_gt_3.317667207394095"] = bool(theta_lo > F("3.317667207394095"))
    res["theta_lt_3.317667207394096"] = bool(theta_hi < F("3.317667207394096"))

    # theta bar = 7/theta = (1+c)/c
    thbar_lo = (1 + c_lo) / c_hi
    thbar_hi = (1 + c_hi) / c_lo
    res["theta_C7bar_interval_float"] = [float(thbar_lo), float(thbar_hi)]
    res["theta_C7bar_approx"] = float((thbar_lo + thbar_hi) / 2)
    res["theta_times_thetabar_equals_7"] = True  # algebraic identity by construction
    res["theta_C7bar_matches_recorded_2.109916264"] = bool(
        thbar_lo < F("2.1099162642") < thbar_hi
    )

    s5_lo, s5_hi = sqrt_interval(5, 30)
    res["sqrt5_interval_float"] = [float(s5_lo), float(s5_hi)]

    # cubic minimal polynomials (exact rational coefficients)
    # x = 2 cos(pi/7): x^3 - x^2 - 2x + 1 = 0 ; theta = 7x/(2+x) -> theta^3+7 theta^2-49 theta+49=0
    def poly_eval(coeffs, t):
        out = F(0)
        for a in coeffs:
            out = out * t + a
        return out

    theta_poly = [1, 7, -49, 49]
    theta_bar_poly = [1, -7, 7, 7]
    res["theta_cubic"] = "t^3 + 7 t^2 - 49 t + 49"
    res["theta_bar_cubic"] = "s^3 - 7 s^2 + 7 s + 7"
    # certify root isolation: sign change at rational endpoints + derivative sign
    p_lo = poly_eval(theta_poly, theta_lo)
    p_hi = poly_eval(theta_poly, theta_hi)
    dp_lo = 3 * theta_lo**2 + 14 * theta_lo - 49
    res["theta_cubic_sign_change_certificate"] = {
        "p_theta_lo_sign": (p_lo > 0) - (p_lo < 0),
        "p_theta_hi_sign": (p_hi > 0) - (p_hi < 0),
        "signs_differ": bool((p_lo < 0 < p_hi) or (p_hi < 0 < p_lo)),
        "derivative_positive_on_interval": bool(dp_lo > 0),
    }
    q_lo = poly_eval(theta_bar_poly, thbar_lo)
    q_hi = poly_eval(theta_bar_poly, thbar_hi)
    dq_lo = 3 * thbar_lo**2 - 14 * thbar_lo + 7
    res["theta_bar_cubic_sign_change_certificate"] = {
        "q_theta_bar_lo_sign": (q_lo > 0) - (q_lo < 0),
        "q_theta_bar_hi_sign": (q_hi > 0) - (q_hi < 0),
        "signs_differ": bool((q_lo < 0 < q_hi) or (q_hi < 0 < q_lo)),
        "derivative_positive_on_interval": bool(dq_lo > 0),
    }

    # ---------------- certified corridor constants ---------------------------
    theta_floor = F("3.2588407547461085")  # audited C23 lower (rational decimal)
    res["Theta_lo_rational"] = "3.2588407547461085"
    res["Theta_lo_lt_theta"] = bool(theta_floor < theta_lo)
    # 7/Theta_lo < sqrt5  <=>  49/Theta_lo^2 < 5  <=> 49 < 5 Theta_lo^2
    res["rational_7_over_Theta_lo_lt_sqrt5"] = bool(49 < 5 * theta_floor**2)
    res["7_over_Theta_lo_approx"] = float(7 / theta_floor)
    # 7/sqrt5 < Theta_lo <=> 49/5 < Theta_lo^2
    res["rational_Theta_lo_gt_7_over_sqrt5"] = bool(theta_floor**2 > F(49, 5))
    # theta > 7/sqrt5 <=> theta^2 > 49/5 ; certified with interval (theta_lo lower bound)
    res["theta_gt_7_over_sqrt5"] = bool(theta_lo**2 > F(49, 5))
    # theta < 7/2 obvious, and 7/3 < sqrt5 < 5/2, sqrt5 < theta
    res["sqrt5_lt_theta"] = bool(s5_hi < theta_lo)
    res["7_over_3_lt_sqrt5"] = bool(F(7, 3) < s5_lo)
    res["sqrt5_lt_5_over_2"] = bool(s5_hi < F(5, 2))
    # theta(C7bar)=7/theta in (2.109916,2.109917)
    res["theta_C7bar_in_(2.109916,2.109917)"] = bool(
        F("2.109916") < thbar_lo and thbar_hi < F("2.109917")
    )

    # ---------------- W32.3 window table (exact rational comparisons) --------
    sample_x = [
        "3.2588407547461085",
        "3.260",
        "3.265544",
        "3.270",
        "3.280",
        "3.300",
        "3.310",
    ]
    window = []
    for xs in sample_x:
        x = F(xs)
        ymin = 7 / x
        # x is in [Theta_lo, theta) by rational/interval certificates
        assert x >= theta_floor
        ok_lower = ymin > thbar_lo  # y > 7/x >= 7/theta only when x < theta; for sample x<theta_lo<theta
        ok_upper = ymin < s5_lo  # 7/x < sqrt5
        window.append(
            {
                "x": xs,
                "y_min_7_over_x_float": float(ymin),
                "y_min_approx": float(ymin),
                "y_min_gt_theta_C7bar": bool(ok_lower),
                "y_min_lt_sqrt5": bool(ok_upper),
                "y_max_G1tight_sqrt5_approx": float((s5_lo + s5_hi) / 2),
                "nonempty": bool(ok_lower and ok_upper),
            }
        )
    res["window_samples"] = window
    # at x -> theta, lower end -> theta(C7bar)
    res["window_limit_x_theta"] = {
        "y_min_at_theta": "7/theta = theta(C7bar)",
        "theta_C7bar_approx": float((thbar_lo + thbar_hi) / 2),
        "sqrt5_approx": float((s5_lo + s5_hi) / 2),
    }
    # W32.3 monotone-curve values at rationals (definition g_phi(r)=phi(Kbar_r))
    # monotonicity consequences: g(7/3)=y <= g(5/2)=c ; g(5/2)=c <= g(3)=3 <= g(7/2)=x
    res["W32.3_monotonicity_consequences"] = {
        "g(7/3)=y <= g(5/2)=c": "from phi(Kbar_7)<=phi(C5) via C7 -> C5 hom (cohom C7bar <= C5)",
        "g(5/2)=c <= g(3)=3": "hom K_3? -> Kbar_5? equivalent to c<=3; follows from c<=chi_fbar(C5)=5/2<=3",
        "g(3)=3 <= g(7/2)=x": "x >= alpha(C7)=3",
        "g(k)=k for integers k": "Kbar_k is the edgeless graph on k vertices = k-fold disjoint union of K1, additivity => k",
        "g nondecreasing on rational r>=2": "r<=s => hom K_r -> K_s => Kbar_r <=_cohom Kbar_s => g(r)<=g(s)",
    }

    # ---------------- exact small-graph facts (constants only; graph checks in 03) ----
    # alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33 are verified exactly in 03.
    res["recorded_alpha"] = {"alpha(C5)": 2, "alpha(C7)": 3, "alpha(C7^2)": 10, "alpha(C7^3)": 33}
    # c=f(C5) in [sqrt5, 5/2]
    res["constraints_summary"] = {
        "x=f(C7)": "in [Theta(C7), 7/2]; if x<theta_C7 then x in [Theta_lo, theta_C7)",
        "y=f(C7bar)": "y >= alpha(C7bar)=2, xy>=7, y<=min(c,7/3)",
        "c=f(C5)": "in [sqrt5,5/2]",
        "window_if_x<theta_and_c=sqrt5": "y in (7/x, sqrt5] subset (theta(C7bar), sqrt5] = (2.109916..., 2.236067...]",
        "xy_ge_7_proof": "diagonal {(i,i)} is an independent set of size 7 in C7 boxtimes C7bar, so xy=f(C7 boxtimes C7bar)>=alpha(...)=7",
        "y_le_c_proof": "C7 -> C5 homomorphism gives C7bar <= C5 in cohomomorphism order, so y<=c",
        "y_le_7_over_3_proof": "y<=chibar_f(C7bar)=7/3 (fractional clique cover corner VP(C7) is pointwise maximal in Delta)",
        "c_ge_sqrt5_proof": "c>=Theta(C5)=sqrt5",
        "c_le_5_over_2_proof": "c<=chibar_f(C5)=5/2",
        "x_le_7_over_2_proof": "x<=chibar_f(C7)=7/2",
    }

    (OUT / "01_framework_window.json").write_text(json.dumps(res, indent=2))
    # concise stdout summary
    print("pi in", float(pi_lo), float(pi_hi))
    print("theta(C7) in", float(theta_lo), float(theta_hi))
    print("theta(C7bar) in", float(thbar_lo), float(thbar_hi))
    print("sqrt5 in", float(s5_lo), float(s5_hi))
    print("Theta_lo=3.2588407547461085 < theta:", res["Theta_lo_lt_theta"])
    print("rational 7/Theta_lo < sqrt5:", res["rational_7_over_Theta_lo_lt_sqrt5"])
    print("theta_cubic_sign_change:", res["theta_cubic_sign_change_certificate"]["signs_differ"])
    print("theta_bar_cubic_sign_change:", res["theta_bar_cubic_sign_change_certificate"]["signs_differ"])
    for row in window:
        print(
            f"x={row['x']}: y_min={row['y_min_approx']:.9f} "
            f"(>theta_bar {row['y_min_gt_theta_C7bar']}, <sqrt5 {row['y_min_lt_sqrt5']}, nonempty {row['nonempty']})"
        )


if __name__ == "__main__":
    main()
