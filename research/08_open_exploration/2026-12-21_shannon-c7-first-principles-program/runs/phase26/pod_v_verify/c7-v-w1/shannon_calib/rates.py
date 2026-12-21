"""Exact arithmetic for asymptotic-rate / floor / block-system bookkeeping.

Covers:
  * exact floor(theta^d) from rational brackets of theta = vartheta(C7),
  * rational m-th roots (block-system rate R_m(A) = W^(1/m)),
  * row-budget ceiling rho * N^(1/L) and required row count ceil((theta/rho)^L),
  * cubic conjugate isolation / non-Perron certificate.
"""
from __future__ import annotations

from fractions import Fraction
from math import ceil

from .interval import Interval, nth_root_fraction, as_interval, as_interval as _ai
from .polynomial import (bisect_isolated_root, poly_high, root_count,
                         theta_c7_bracket, theta_c7_derivation)

F = Fraction


def theta_power_floors(dmax: int = 20, bits: int = 320) -> dict:
    """Certified floor(theta^d) for d=1..dmax using one rational bracket."""
    lo, hi, info = theta_c7_bracket(bits)
    rows = {}
    all_ok = True
    for d in range(1, dmax + 1):
        plo, phi = lo ** d, hi ** d
        flo = plo.numerator // plo.denominator
        fhi = phi.numerator // phi.denominator
        same = flo == fhi
        all_ok = all_ok and same
        rows[str(d)] = {
            "floor": flo if same else None,
            "same_floor": same,
            "lo_decimal": float(plo),
            "hi_decimal": float(phi),
        }
    expected_first10 = [3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557]
    first10_ok = all(rows[str(d)]["floor"] == expected_first10[d - 1] for d in range(1, 11))
    return {
        "dmax": dmax,
        "bits": bits,
        "theta_bracket_lo": str(lo),
        "theta_bracket_hi": str(hi),
        "theta_bracket_width_float": float(hi - lo),
        "floors": rows,
        "all_floors_certified": all_ok,
        "matches_lead_phase0_first10": first10_ok,
    }


def cubic_conjugate_facts(bits: int = 220) -> dict:
    """Exact root isolation of t^3+7t^2-49t+49 and non-Perron certificate."""
    p = poly_high([1, 7, -49, 49])
    roots = {}
    for name, (a, b) in {"conjugate_neg": (-12, -11), "conjugate_mid": (1, 2),
                         "theta": (3, 4)}.items():
        lo, hi, _ = bisect_isolated_root(p, a, b, bits)
        roots[name] = {"bracket_lo": str(lo), "bracket_hi": str(hi),
                       "approx": float((lo + hi) / 2),
                       "root_count": root_count(p, F(a), F(b))}
    # Non-Perron: |negative conjugate| > 11 > 4 > theta
    neg_mag_lo = -F(roots["conjugate_neg"]["bracket_hi"])
    theta_hi = F(roots["theta"]["bracket_hi"])
    not_perron = (neg_mag_lo > 11 and theta_hi < 4 and neg_mag_lo > theta_hi)
    # theta^d irrational proof by conjugate-modulus argument
    return {
        "polynomial": "t^3 + 7 t^2 - 49 t + 49",
        "rational_roots_checked": [str(r) for r in (1, -1, 7, -7, 49, -49)
                                   if sum(c * r ** (3 - i) for i, c in enumerate([1, 7, -49, 49])) == 0],
        "roots": roots,
        "theta_not_perron": not_perron,
        "not_perron_argument": "If theta were a Perron number it would be the spectral radius of a nonnegative matrix; the Galois conjugate in (-12,-11) has modulus >11>theta and every conjugate of a Perron number has modulus <lambda.  Hence theta is not Perron.",
        "theta_d_irrational_for_all_d": not_perron,
        "irrational_argument": "If theta^d were rational then every Galois conjugate sigma(theta)^d would equal it, hence |sigma(theta)|=theta; but the negative conjugate has modulus >11>theta.  Therefore theta^d is irrational for every d>=1, so alpha(C7^d) <= floor(theta^d) < theta^d.",
    }


def rate_interval(total_weight, m: int, bits: int = 80) -> Interval:
    """Rigorous bracket of W^(1/m) for rational/integer positive weight W."""
    return nth_root_fraction(F(total_weight), m, bits)


def row_budget_ceiling(rho, N: int, L: int, bits: int = 80) -> Interval:
    """Bracket of rho * N^(1/L) (rho: Fraction/int/Interval/float)."""
    r = as_interval(rho)
    if r.lo < 0:
        raise ValueError("rho must be nonnegative")
    return r * nth_root_fraction(F(N), L, bits)


def required_rows(theta, rho, L: int, bits: int = 120):
    """Certified ceil((theta/rho)^L) if the bracket does not straddle an integer.

    theta may be an Interval rational bracket.  Returns dict with lo/hi brackets
    and the unique integer count if certified, else None.
    """
    ti = as_interval(theta)
    ri = as_interval(rho)
    ratio = ti / ri
    if ratio.lo <= 0:
        raise ValueError("theta/rho must be positive")
    p = ratio.pow_rational(F(L), bits)
    lo_int = ceil(p.lo) if p.lo == int(p.lo) else int(p.lo) + 1
    hi_int = ceil(p.hi) if p.hi == int(p.hi) else int(p.hi) + 1
    # ceil is monotone; if p.lo <= true <= p.hi then ceil(p.lo) <= true ceil <= ceil(p.hi)
    lo_c = ceil(p.lo)
    hi_c = ceil(p.hi)
    unique = lo_c == hi_c
    return {
        "L": L, "bracket_lo": str(p.lo), "bracket_hi": str(p.hi),
        "approx": float(p.midpoint),
        "ceil_lo": lo_c, "ceil_hi": hi_c,
        "required_rows_certified": lo_c if unique else None,
        "unique": unique,
    }


def check_block_system_example() -> dict:
    """Small exact illustration of block-system rate arithmetic (not a new claim).

    * A single code of size |A| in C7^m has rate |A|^(1/m).
    * A row budget of N rows at base rate rho over width L has rate <= rho*N^(1/L).
    Uses only rational/integer inputs; no Theta claim is made.
    """
    # Example exact lower-rate brackets from known exact code sizes
    examples = {
        "C7^2_alpha10": rate_interval(10, 2),
        "C7^3_size33": rate_interval(33, 3),
        "C5^2_size5": rate_interval(5, 2),
        "C7_linear_7^3_in_5": rate_interval(343, 5),
    }
    theta_lo, theta_hi, _ = theta_c7_bracket(200)
    rows = {}
    for name, iv in examples.items():
        rows[name] = {"rate_lo": str(iv.lo), "rate_hi": str(iv.hi),
                      "approx": float(iv.midpoint),
                      "below_theta": iv.hi < theta_lo}
    # paper-layout illustration with an explicit rational base rate rho=7/2=3.5
    rho = F(7, 2)
    ceil_row = row_budget_ceiling(rho, 22001, 700, 80)
    return {
        "rate_examples": rows,
        "row_budget_example": {
            "rho": str(rho), "N": 22001, "L": 700,
            "ceiling_lo": str(ceil_row.lo), "ceiling_hi": str(ceil_row.hi),
            "approx": float(ceil_row.midpoint),
        },
        "note": "illustrative exact rate arithmetic only; not a claim about Theta(C7)",
    }
