#!/usr/bin/env python3
"""Phase 4 / w4: asymmetric/weighted-type corner operations on Q and Qbar.

Evaluates C_lambda(G)=conv(TH(Gbar) union lambda VP(G)) and wrong-side operations
on Q (49 vertices, alpha=4, theta=5.21675...) and Qbar (alpha=8, theta=9.39281...).
Uses exact vertex-transitive formulas:
  C_theta(G) max geo = 1/theta(G)
  VP(G) max geo = alpha(G)/n
  C_lambda max geo = max(1/theta(G), lambda*alpha(G)/n).
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "02_q_corners.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THQ = TH7 ** 3 / 7.0
THQB = 49.0 / THQ


def build_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    S = sorted(S)
    A = np.zeros((49, 49), dtype=int)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    A[u, v] = 1
    return A, S


def main():
    Q, S = build_Q()
    n = 49
    alphaQ, alphaQb = 4, 8
    out = {"constants": {"n": n, "alpha_Q": alphaQ, "alpha_Qbar": alphaQb,
                         "theta_Q": THQ, "theta_Qbar": THQB,
                         "fractional_clique_cover_Q": 49 / 8,
                         "alpha_Q2_recorded_interval": [21, 23],
                         "theta_Q2": THQ ** 2}}
    # C_lambda on Q and Qbar
    a1Q = 1.0 / THQ
    a2Q = alphaQ / n
    a1Qb = 1.0 / THQB
    a2Qb = alphaQb / n
    lam0_Qb = a1Qb / a2Qb
    out["C_lambda"] = {
        "formula": "f_lambda(G)=1/max(1/theta(G), lambda*alpha(G)/n)",
        "Q": {
            "one_over_theta": a1Q,
            "alpha_over_n": a2Q,
            "lambda_threshold_to_lower_value": a1Q / a2Q,
            "threshold_gt_1": bool(a1Q / a2Q > 1),
            "value_for_all_lambda_le_1": THQ,
            "note": "for lambda<=1 the VP term never affects max geo; f_lambda(Q)=theta(Q) exactly (set may still enlarge)"
        },
        "Qbar": {
            "one_over_theta": a1Qb,
            "alpha_over_n": a2Qb,
            "lambda_threshold_to_lower_value": lam0_Qb,
            "threshold_identity": "lambda0=theta(Q)/8=49/(8*theta(Qbar))",
            "value_lambda_le_lambda0": THQB,
            "value_lambda_gt_lambda0": "49/(8 lambda)",
            "validity_alphaQbar_requires_lambda_le": 49.0 / 64.0,
            "Kbar2_C3_requires_lambda_le": 0.5,
            "product_threshold": lam0_Qb,
            "product_check": "f_lambda(Q)*f_lambda(Qbar)>=49 iff lambda<=theta(Q)/8=lambda0",
        },
        "exact_conflict": {
            "lambda0_Qbar": lam0_Qb,
            "Kbar2_max_lambda": 0.5,
            "lambda0_gt_Kbar2_max": bool(lam0_Qb > 0.5),
            "conclusion": "For every Kbar2-admissible lambda<=1/2, C_lambda does not change the value on Q or Qbar. Every lambda>lambda0 lowers Qbar value and violates the product constraint f(Q)f(Qbar)>=49 (alpha(Q boxtimes Qbar)>=49 via diagonal)."
        }
    }
    # wrong-side corners table on Q / Qbar
    out["wrong_side_ops"] = {
        "TH(G) wrong side": {
            "Q_value": THQB, "Q_alpha": alphaQ, "Q_valid_at_Q": bool(THQB >= alphaQ),
            "Qbar_value": THQ, "Qbar_alpha": alphaQb, "valid_at_Qbar": bool(THQ >= alphaQb),
            "reason": "f(G)=theta(Gbar); at Qbar gives theta(Q)=5.2168<8=alpha(Qbar)"},
        "VP(G) wrong side": {
            "Q_value": n / alphaQ, "Q_valid": bool(n / alphaQ >= alphaQ),
            "Qbar_value": n / alphaQb, "Qbar_valid": bool(n / alphaQb >= alphaQb),
            "reason": "vertex-transitive max geo VP(G)=alpha/n; Qbar value 49/8=6.125<8"},
        "C_theta(G)* antiblocker": {
            "Q_value": THQB, "Q_valid": bool(THQB >= alphaQ),
            "Qbar_value": THQ, "Qbar_valid": bool(THQ >= alphaQb),
            "reason": "vertex-transitive max geo of A* gives n/theta(G); Qbar value 5.2168<8"},
        "complement functor C_theta(Gbar)=TH(G)": {
            "Q_value": THQB, "Qbar_value": THQ,
            "same_as": "TH(G) wrong side"},
    }
    out["Kbar2_check"] = {
        "forcing": "C(Kbar2)=simplex from C1+C3; any corner functor must obey it.",
        "effect_on_Q_ops": "all wrong-side/antiblocker/VP ops already fail at Kbar2; Qbar gives additional exact alpha witnesses.",
    }
    # tensor-root sets value on Q/Qbar (vertex-transitive formula from Phase 2)
    out["tensor_roots"] = {
        "D_k_A_or_B_sup_geo_Q": 1.0 / THQ, "value_if_convex_Q": THQ,
        "D_k_A_or_B_sup_geo_Qbar": 1.0 / THQB, "value_if_convex_Qbar": THQB,
        "C7_ladder": "theta(C7)^n", "C7_over_7_note": "theta(Q)=theta(C7)^3/7",
    }
    # diagonal independent set in Q x Qbar
    diag = [(i, i) for i in range(49)]
    Qbar = (np.ones((49, 49), dtype=int) - np.eye(49, dtype=int) - Q).astype(int)
    def strong(A, B):
        nA, nB = A.shape
        return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
                - np.eye(nA * nB, dtype=int)).astype(int)
    QQb = strong(Q, Qbar)
    indep = all(QQb[diag[a][0] * 49 + diag[a][1], diag[b][0] * 49 + diag[b][1]] == 0
                for a in range(len(diag)) for b in range(a + 1, len(diag)))
    out["Q_x_Qbar"] = {"diagonal_size": 49, "diagonal_independent": bool(indep),
                        "hence_alpha_QxQbar_ge": 49,
                        "theta_product": THQ * THQB}
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:5000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
