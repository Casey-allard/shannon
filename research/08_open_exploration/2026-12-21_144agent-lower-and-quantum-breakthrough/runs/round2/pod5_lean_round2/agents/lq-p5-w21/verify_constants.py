#!/usr/bin/env python3
"""Exact-integer verification of the decimal constants in lq-p5-w21.lean.

Run from this directory with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_constants.py

For each seed record (d, M) the script computes by exact integer binary search
the largest A_d with A_d^d <= M * 1000^d, i.e. A_d = floor(1000 * M^(1/d)),
and verifies both the accepted inequality and strict maximality.
"""

import json


def floor_scaled_root(M: int, d: int, scale: int = 1000) -> int:
    """Largest A (exact integer binary search) with A**d <= M * scale**d."""
    lo, hi = 0, scale * (M + 1)
    rhs = M * scale**d
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid**d <= rhs:
            lo = mid
        else:
            hi = mid - 1
    return lo


def main() -> None:
    out = {}
    seeds = [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]
    for d, M in seeds:
        A = floor_scaled_root(M, d)
        lhs, rhs = A**d, M * 1000**d
        nxt = (A + 1) ** d
        assert lhs <= rhs, (d, M, A)
        assert rhs < nxt, (d, M, A)
        out[f"d{d}_M{M}"] = {
            "d": d, "M": M, "A": A,
            "A_pow_d": str(lhs), "M_times_1000_pow_d": str(rhs),
            "A_plus_1_pow_d": str(nxt),
            "accepted": True, "maximal": True,
        }
        print(f"d={d} M={M}: A={A}  A^d={lhs} <= M*1000^d={rhs} < (A+1)^d={nxt}")

    # d=5, M=368 improvement
    d, M = 5, 368
    A = floor_scaled_root(M, d)
    lhs, rhs, nxt = A**d, M * 1000**d, (A + 1) ** d
    assert A == 3259 and lhs <= rhs < nxt
    out["d5_M368"] = {
        "d": 5, "M": 368, "A": A,
        "A_pow_5": str(lhs), "M_times_1000_pow_5": str(rhs),
        "A_plus_1_pow_5": str(nxt), "accepted": True, "maximal": True,
    }
    print(f"d=5 M=368: A={A}  A^5={lhs} <= 368*1000^5={rhs} < (A+1)^5={nxt}")

    # 16-digit baseline for d=5, M=368: 32588407547461085 / 10^16
    num, den = 32588407547461085, 10**16
    lhs, rhs = num**5, M * den**5
    assert lhs <= rhs
    diff = rhs - lhs
    out["d5_M368_baseline"] = {
        "num": num, "den": str(den), "num_pow_5": str(lhs),
        "M_times_den_pow_5": str(rhs), "difference": str(diff),
        "accepted": True,
    }
    print(f"baseline d=5 M=368: num^5={lhs} <= 368*10^80={rhs} diff={diff}")

    # Baseline is strictly weaker than 3259/1000:
    # baseline_num/10^16 < 3259/1000  <=>  baseline_num*1000 < 3259*10^16
    cross_lhs, cross_rhs = num * 1000, 3259 * den
    assert cross_lhs < cross_rhs
    out["d5_improvement_beats_baseline"] = {
        "cross_lhs": str(cross_lhs), "cross_rhs": str(cross_rhs),
        "strict": True,
    }
    print(f"comparison: {num}*1000={cross_lhs} < 3259*10^16={cross_rhs}")

    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
