#!/usr/bin/env python3
"""Phase 5 / w4: independent verification of the 21-set in Q^2 and H3 constant bounds.

Reads the read-only Phase-3 witness q2_21set.json, reconstructs Q independently,
verifies all 210 pairs are non-adjacent in Q^2, and derives exact rational/interval
lower bounds on the H3 constant C using rho_2(Q) upper bounds from Phase 4 w1
(recorded numeric dual rounding bound 4.006566105809835; and 4.00657).
"""
from __future__ import annotations

import json
import math
import pathlib
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parent.parent
# find campaign root: parents: w4_h3_cert -> pod_s_spectral -> phase5 -> runs -> campaign
CAMPAIGN = ROOT.parents[3]
Q2SET = (CAMPAIGN / "runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json")
OUT = ROOT / "outputs" / "01_q21_and_C_bounds.json"


def build_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    S = sorted(S)
    A = [[0] * 49 for _ in range(49)]
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    A[u][v] = 1
    return A, S


def main():
    A, S = build_Q()
    with open(Q2SET, "r", encoding="utf-8") as fh:
        wd = json.load(fh)
    pts = wd["points"]
    assert wd["size"] == len(pts) == 21
    # encode each point (pair of Q vertices) as u*49+v in Q^2
    enc = []
    for p in pts:
        u = p[0][0] * 7 + p[0][1]
        v = p[1][0] * 7 + p[1][1]
        enc.append(u * 49 + v)
    rec_ok = sorted(enc) == sorted(wd["indices_Q2"])

    def adjQ2(x, y):
        u, v = divmod(x, 49)
        u2, v2 = divmod(y, 49)
        if x == y:
            return False
        first = (u == u2) or (A[u][u2] == 1)
        second = (v == v2) or (A[v][v2] == 1)
        return first and second

    conflicts = []
    for i in range(len(enc)):
        for j in range(i + 1, len(enc)):
            if adjQ2(enc[i], enc[j]):
                conflicts.append((i, j))
    # verify self-loops / duplicate
    unique = len(set(enc)) == len(enc)
    out = {
        "source": str(Q2SET),
        "size": len(enc),
        "encoding_matches_indices_Q2": rec_ok,
        "unique": unique,
        "pairs_checked": len(enc) * (len(enc) - 1) // 2,
        "conflicts": conflicts,
        "independent": len(conflicts) == 0,
        "alpha_Q2_lower": 21,
    }
    # C lower bounds from rho2(Q) upper bounds
    rhoQ_ub_strict = 4.006566105809835   # phase4 w1 dual rounding D=1e6 bound_using_x_abs_le_1
    rhoQ_ub_round = 4.00657
    bounds = {}
    for label, ub in (("w1_dual_round_1e6", rhoQ_ub_strict), ("w1_dual_round_4.00657", rhoQ_ub_round)):
        if ub is None:
            continue
        val = Fraction(21) / (Fraction(str(ub)) ** 2)
        bounds[label] = {
            "rho2_Q_upper": ub,
            "C_lower_rational": str(val),
            "C_lower_decimal": float(val),
        }
    # if rho2(Q)=4 (numeric equality lower bound alpha=4 gives only C>=21/16? Wait alpha lower is lower bound on rho2;
    # for C lower bound need rho2(Q)<=4, which is NOT proved by alpha=4.  Only conditional on rho2(Q)<=4.)
    conditional_exact4 = {"conditional_if_rho2_Q_le_4": {"C_lower": "21/16", "decimal": 21 / 16.0}}
    # Q^3 >=84 bound: C^2 >= 84 / rho2(Q)^3, so C >= sqrt(84 / rho2(Q)^3)
    q3 = {}
    for label, ub in (("w1_dual_round_1e6", rhoQ_ub_strict), ("w1_dual_round_1e6_exact_if4", 4.0)):
        c2 = 84.0 / (ub ** 3)
        q3[label] = {"rho2_Q_upper": ub, "C_squared_lower": c2, "C_lower_sqrt": math.sqrt(c2)}
    # Q^2 lower bound itself is 21; recorded Q^3 >=84
    out["C_bounds"] = bounds
    out["conditional_exact4"] = conditional_exact4
    out["Q3_bound"] = q3
    out["comparison_to_thresholds"] = {
        "thetaQ_over_4": 5.216754752740535 / 4.0,
        "sqrt_21_over_16_only_for_q3_analogy": math.sqrt(21 / 16.0),
        "lead_C_lower_1.308199": 21 / (4.00657 ** 2),
        "note": "H3 constant C must be >= alpha(Q^2)/rho2(Q)^2=21/rho2(Q)^2. With recorded rho2(Q)<=4.0065661058 this gives >=1.308181...; if rho2(Q)=4 exactly it would be 21/16=1.3125.",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
