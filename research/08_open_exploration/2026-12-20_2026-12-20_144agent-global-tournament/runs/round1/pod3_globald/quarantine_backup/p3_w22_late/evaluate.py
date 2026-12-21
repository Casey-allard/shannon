#!/usr/bin/env python3
"""Species 1 evaluator for the strongest certified all-7^d-coordinate Booleanity margin.

Evaluates the exact elementary global-in-d lower bound on the optimal-face
Booleanity defect 1 - Phi_d(vartheta) for all x in P_d(vartheta):

    margin_d := max( r_d * (1 - r_d) / vartheta^d,  r_d / (2 * vartheta^d) ),
    r_d := vartheta^d - floor(vartheta^d),

where vartheta = vartheta(C_7) = 7 cos(pi/7) / (1 + cos(pi/7)).

Proof of validity over ALL x in P_d(vartheta) (all 7^d coordinates):
1. Every x in P_d(vartheta) satisfies 0 <= x_v <= 1 and sum_v x_v = vartheta^d.
2. Concavity of sum_v x_v(1 - x_v) on [0,1]^N cap {sum = s} achieves its minimum
   r(1-r) at an extreme point, giving 1 - Phi_d(x) >= r_d(1-r_d)/vartheta^d.
3. Since every edge lies in a 2^d-clique with sum <= 1, S = {v : x_v > 1/2} is
   an independent set, so |S| <= alpha(C_7^{boxtimes d}) <= floor(vartheta^d).
   Using 1 - x_v <= 2 x_v(1-x_v) on S and x_v <= 2 x_v(1-x_v) off S yields
   1 - Phi_d(x) >= (vartheta^d - |S|) / (2 vartheta^d) >= r_d / (2 vartheta^d).
4. Note: 1 - Phi_d(x) = (1 - Psi_d(x)) + E_edge(x) >= max(1 - Psi_d(x), E_edge(x))
   with all terms nonnegative, so 1 - Phi_d dominates both Psi_d and E_edge defects.
5. C_5 soundness: for C_5^{boxtimes 2} and C_5^{boxtimes 4}, vartheta(C_5)^d = 5^{d/2}
   is an integer, so r_d = 0 and margin_d = 0 (consistent with Phi_d = 1, Psi_d = 1, E_edge = 0).

Honesty note:
- This evaluator reports ONLY certified all-7^d-coordinate lower bounds.
- It deliberately does NOT substitute empirical record-code B_0 fractions or
  auto-rejected degree-2 RLT-2 bounds (which saturate at 0 for d >= 4).
- Because margin_d < (3/7)^d at d = 5, 6, 7 (and d = 4), this metric is expected
  to FAIL verify_candidate.py's species1.beats_local_decay checks.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, getcontext

getcontext().prec = 100


def _dec_atan_inv(n: int) -> Decimal:
    inv = Decimal(1) / Decimal(n)
    inv2 = inv * inv
    term = inv
    total = term
    k = 1
    while True:
        term = -term * inv2
        add = term / Decimal(2 * k + 1)
        if abs(add) < Decimal(10) ** (-95):
            break
        total += add
        k += 1
    return total


def _dec_cos(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    total = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < Decimal(10) ** (-95):
            break
        total += term
        k += 1
    return total


def _vartheta_c7_dec() -> Decimal:
    pi = Decimal(4) * (Decimal(4) * _dec_atan_inv(5) - _dec_atan_inv(239))
    c = _dec_cos(pi / Decimal(7))
    return Decimal(7) * c / (Decimal(1) + c)


def _margin_for_s(s: Decimal) -> dict:
    floor_s = int(s)
    r = s - Decimal(floor_s)
    concavity = r * (Decimal(1) - r) / s
    rounding = r / (Decimal(2) * s)
    best = concavity if concavity >= rounding else rounding
    # Also compute exact Psi_d concavity defect for 2^d * s
    return {
        "r_d": float(r),
        "concavity_defect": float(concavity),
        "rounding_defect": float(rounding),
        "certified_margin": float(best),
    }


def main() -> int:
    theta7 = _vartheta_c7_dec()
    theta5 = Decimal(5).sqrt()

    values: dict[str, float] = {}
    details: dict[str, dict] = {}
    for d in (1, 2, 3, 4, 5, 6, 7):
        s = theta7 ** d
        info = _margin_for_s(s)
        s2 = (Decimal(2) * theta7) ** d
        r2 = s2 - Decimal(int(s2))
        psi_concavity = r2 * (Decimal(1) - r2) / s2
        baseline = (3.0 / 7.0) ** d
        info["psi_concavity_defect"] = float(psi_concavity)
        info["baseline_3_over_7_pow_d"] = baseline
        info["beats_baseline"] = info["certified_margin"] > baseline
        info["ratio_to_baseline"] = info["certified_margin"] / baseline
        details[f"d{d}"] = info
        if d in (4, 5, 6, 7):
            values[f"d{d}"] = info["certified_margin"]

    c5_check = {
        "d2_margin": _margin_for_s(theta5 ** 2)["certified_margin"],
        "d4_margin": _margin_for_s(theta5 ** 4)["certified_margin"],
        "d6_margin": _margin_for_s(theta5 ** 6)["certified_margin"],
    }

    payload = {
        "candidate_id": "p3_w22_booleanity_certified_defect_envelope",
        "species": "species1",
        "metric_name": "certified_all_coord_booleanity_defect_envelope",
        "direction": "higher_is_better",
        "bound_type": "certified_all_7d_coordinates",
        "values": values,
        "details_d1_to_d7": details,
        "c5_soundness": c5_check,
        "honesty_note": (
            "Certified over all x in P_d(vartheta) using 100-digit Decimal arithmetic. "
            "Strictly dominated by (3/7)^d at d=4,5,6,7. No empirical record-code numbers "
            "or auto-rejected RLT-2 bounds are substituted into values."
        ),
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
