#!/usr/bin/env python3
"""Exact/rigorous cheap upper bounds for alpha(C7^5) and window analysis.

No floating point is used for any certified inequality.  The Lovasz theta value
theta(C7) is the largest real root of p(x)=x^3+7x^2-49x+49; we isolate it with
exact rational bisection and bound theta(C7)^k (and theta(C7^5)) by rational
interval arithmetic.

Known facts used (standard, exact):
  * theta(G boxtimes H) = theta(G) theta(H); theta(C7)=7cos(pi/7)/(1+cos(pi/7)).
  * clique number omega(C7^5)=2^5=32 (translates of {0,1}^5 are cliques).
  * alpha(C7^2)=10, alpha(C7^3)=33 (explicit witnesses exist; these are the
    proven values in the repo/Round-1; used only for slice bounds).
  * Vertex-transitive fractional clique cover number chi_f(G)=|V|/omega(G).
"""
from __future__ import annotations
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def p(x):
    return x * x * x + 7 * x * x - 49 * x + 49


def bisect_root(lo, hi, iters=120):
    # p(lo)<0<p(hi), strictly increasing on [3,4]
    assert p(lo) < 0 < p(hi)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if p(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def main():
    OUT.mkdir(exist_ok=True)
    lo, hi = bisect_root(Fraction(3), Fraction(4), 140)
    # interval powers
    powers = {}
    for k in range(1, 6):
        pl, ph = lo ** k, hi ** k
        floor = pl.numerator // pl.denominator  # since pl <= theta^k < ph and interval narrow
        assert ph - pl < Fraction(1, 10**6)
        assert floor <= pl < ph < floor + 1, (k, floor, float(pl), float(ph))
        powers[str(k)] = {
            "lower": str(pl), "upper": str(ph),
            "float_lower": float(pl), "float_upper": float(ph),
            "floor": floor,
            "certified_floor_bound": f"theta(C7)^{k} in ({floor}, {floor+1})",
        }
    theta5 = powers["5"]
    assert theta5["floor"] == 401
    # coefficient check of minimal polynomial (sanity)
    assert p(Fraction(3)) == -8 and p(Fraction(4)) == 29

    volume = Fraction(7 ** 5, 2 ** 5)
    n = 7 ** 5
    omega = 2 ** 5
    chi_f = Fraction(n, omega)
    # Hoffman ratio bound: adjacency eigenvalues of C7: 2, 2cos(2pi j/7);
    # most negative eigenvalue of C7 is -2cos(pi/7) -> lambda_min(C7^5)=(-2c)^5=-32c^5
    # Use rational upper bound on c from theta: c=theta/(7-theta).
    c_lo = lo / (7 - lo)
    c_hi = hi / (7 - hi)
    lam_min_abs_lo = 32 * c_lo ** 5
    lam_min_abs_hi = 32 * c_hi ** 5
    deg = 3 ** 5 - 1
    hoff_lo = n * lam_min_abs_lo / (deg + lam_min_abs_lo)
    hoff_hi = n * lam_min_abs_hi / (deg + lam_min_abs_hi)
    # both round to same integer floor 1224?
    hoff_floor = hoff_lo.numerator // hoff_lo.denominator if hoff_hi < hoff_lo + 1 else None
    # Actually ensure interval <1
    assert hoff_hi - hoff_lo < 1
    hoff_floor = int(hoff_lo)  # floor of lower bound <= true
    slice_bounds = {
        "k1_coordinate_slices": {"fiber": "C7^1", "alpha_fiber": 3,
                                  "bound": 3 * 7 ** 4},
        "k2_coordinate_slices": {"fiber": "C7^2", "alpha_fiber": 10,
                                  "bound": 10 * 7 ** 3},
        "k3_coordinate_slices": {"fiber": "C7^3", "alpha_fiber": 33,
                                  "bound": 33 * 7 ** 2},
        "k4_coordinate_slices": {"fiber": "C7^4", "theta_floor_fiber": powers["4"]["floor"],
                                 "bound": powers["4"]["floor"] * 7},
        "theta_only_k1": 7 ** 4 * 3,
        "theta_only_k2": 7 ** 3 * powers["2"]["floor"],
        "theta_only_k3": 7 ** 2 * powers["3"]["floor"],
        "theta_only_k4": 7 * powers["4"]["floor"],
        "adjacent_pair_slice_bound": {
            "graph": "C7^4 boxtimes K2", "theta": "2*theta(C7)^4",
            "theta_float": float(2 * (lo ** 4)),
            "bound_from_7_pairs": "7*floor(2*theta^4)/2 -> 847 (same as k4 theta slice)"},
    }
    result = {
        "theta_C7_algebraic": {
            "minimal_polynomial": "x^3 + 7x^2 - 49x + 49",
            "root_interval_lower": str(lo), "root_interval_upper": str(hi),
            "derivative_positive_on_3_4": True},
        "theta_powers": powers,
        "upper_bounds": {
            "lovasz_theta_C7_pow5": {"value_lower": theta5["float_lower"],
                                     "value_upper": theta5["float_upper"],
                                     "integer_bound": theta5["floor"]},
            "volume_cube_packing_bound": {"exact": str(volume),
                                          "integer_bound": int(volume)},
            "clique_coclique_bound": {"omega": omega, "exact": str(chi_f),
                                      "integer_bound": int(chi_f)},
            "hoffman_ratio_bound": {"degree": deg,
                                    "lambda_min_C7": "-2*cos(pi/7)",
                                    "lambda_min_C7_pow5": "(-2*cos(pi/7))^5",
                                    "value_float_interval": [float(hoff_lo), float(hoff_hi)],
                                    "integer_bound": hoff_floor},
            "slice_bounds": slice_bounds,
        },
        "window": {
            "current_explicit_record": 367,
            "target_threshold": 368,
            "rigorous_ceiling_floor_theta5": 401,
            "integer_window": [368, 401],
            "window_size_integers": 401 - 368 + 1,
            "theta5_minus_368": float(Fraction(theta5["floor"]) - 368),
            "367_below_ceiling_by": 401 - 367,
            "fraction_of_volume": {"367": float(Fraction(367) / volume),
                                   "368": float(Fraction(368) / volume),
                                   "401": float(Fraction(401) / volume)},
            "fraction_of_theta": {"367": float(Fraction(367) / (lo ** 5)),
                                  "368": float(Fraction(368) / (lo ** 5)),
                                  "401": float(Fraction(401) / (lo ** 5))},
        },
        "notes": [
            "theta(C7^5)=theta(C7)^5 (multiplicativity under strong product); value in (401.9.., 402) so alpha(C7^5)<=401 exactly.",
            "alpha(C7^5) is an integer, so the theta bound is floor(401.94...)=401.",
            "All other cheap bounds (volume/clique-coclique 525, Hoffman ~1224, slice bounds 847..7203) are weaker than theta.",
            "No cheap bound closes the 368..401 window; deciding existence of M>=368 requires explicit search.",
        ],
    }
    path = OUT / "upper_bounds_d5.json"
    path.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({
        "theta_C7_interval": [float(lo), float(hi)],
        "theta_powers_floor": {k: v["floor"] for k, v in powers.items()},
        "theta5_float_interval": [theta5["float_lower"], theta5["float_upper"]],
        "upper_bounds_integer": {
            "theta": theta5["floor"], "volume": int(volume),
            "clique_coclique": int(chi_f), "hoffman": hoff_floor,
            "slice_k4_theta": slice_bounds["k4_coordinate_slices"]["bound"]},
        "window": result["window"]["integer_window"],
    }, indent=1))


if __name__ == "__main__":
    main()
