#!/usr/bin/env python3
"""Exact Hoffman-ratio and clique-coclique bounds for C7^boxtimes d.

Strong product adjacency A(C7^boxtimes d) = tensor_i (A(C7)+I) - I.
Eigenvalues: prod_i (1 + 2 cos(2 pi k_i/7)) - 1.

Single-coordinate values of 1+2cos(2 pi k/7) in Q(s), s=2cos(2pi/7):
  k=0 -> 3
  k=+-1 -> 1+s          (~2.2469796)
  k=+-2 -> s^2-1        (~0.5549581)
  k=+-3 -> 2-s-s^2      (~-0.8019377)   [TRAP: this is NOT 2cos(6pi/7)]
The maximum eigenvalue is 3^d - 1 (all k=0).  For d>=1 the minimum is
  lambda_min = (2-s-s^2) * 3^(d-1) - 1
(one coordinate k=+-3 giving the negative factor of largest magnitude times
all other coordinates k=0 giving factor 3).  Hence

  alpha(C7^boxtimes d) <= 7^d * (-lambda_min) / (lambda_max - lambda_min)
       = 7^d * (1 - c 3^(d-1)) / (3^d - c 3^(d-1)),   c = 2 - s - s^2.

Reported bounds are floors of the upper endpoint of a rigorous rational
interval enclosure (c lies in an exact Fraction bracket).

Also the clique-coclique bound alpha <= 7^d / 2^d (omega = 2^d, since
{a,a+1}^d is a clique).
"""
from __future__ import annotations
import json
from fractions import Fraction as Fr
from pathlib import Path
import z7exact as Z

OUT = Path(__file__).resolve().parent / "outputs"


def interval_rat(num_lo, num_hi, den_lo, den_hi):
    """placeholder"""
    pass


def hoffman_bound(d):
    # exact interval for c = 2 - s - s^2 with s in [S_LO, S_HI]
    slo, shi = Z.S_LO, Z.S_HI
    # s^2 increasing for s>0: [slo^2, shi^2]; c = 2 - s - s^2 decreasing
    c_lo = 2 - shi - shi * shi
    c_hi = 2 - slo - slo * slo
    assert c_lo < c_hi < 0
    # lambda_min = c*3^(d-1) - 1 ;  -lambda_min = 1 - c*3^(d-1) > 0
    p = 3 ** (d - 1)
    # numerator factor 2 - c*p (since 1 - lambda_min = 2 - c p)
    num_lo = 1 - c_hi * p
    num_hi = 1 - c_lo * p
    # denominator 3^d - c*p
    den_lo = 3 ** d - c_hi * p
    den_hi = 3 ** d - c_lo * p
    assert num_lo > 0 and den_lo > 0
    R_lo = Fr(7 ** d) * num_lo / den_hi
    R_hi = Fr(7 ** d) * num_hi / den_lo
    fl = R_lo.numerator // R_lo.denominator
    assert R_hi < fl + 1, (d, float(R_lo), float(R_hi), fl)
    return {"d": d, "lambda_max": 3 ** d - 1,
            "lambda_min_interval": [float(c_lo * p - 1), float(c_hi * p - 1)],
            "hoffman_interval": [float(R_lo), float(R_hi)],
            "hoffman_floor_bound": int(fl),
            "hoffman_exact_interval_lower": str(R_lo),
            "hoffman_exact_interval_upper": str(R_hi)}


def main():
    OUT.mkdir(exist_ok=True)
    res = {}
    for d in range(1, 13):
        h = hoffman_bound(d)
        # clique cover bound floor(7^d/2^d)
        cl = (7 ** d) // (2 ** d)
        h["clique_coclique_bound"] = int(cl)
        h["theta_floor_bound"] = Z.theta_power_bound(d)["floor"]
        res[str(d)] = h
        print(d, "hoffman<=", h["hoffman_floor_bound"], "clique<=", cl,
              "theta<=", h["theta_floor_bound"])
    (OUT / "hoffman_and_cheap_bounds.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
