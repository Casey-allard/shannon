#!/usr/bin/env python3
"""Exact rational/integer verification of T=3 strip-local witnesses d=4..8
and of the rational w20 cyclic-projection operator-sum eigen-identity."""
import json
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "outputs"


def exact_T3(d, m=11):
    # integer 0/1 matrices: X_0^0 = X_1^2 = X_2^4 = I_d, rest zero
    active = {(0, 0), (1, 2), (2, 4)}
    X = [[None] * 7 for _ in range(m)]
    for i in range(m):
        for b in range(7):
            X[i][b] = [[1 if (i, b) in active and a == c else 0 for c in range(d)]
                       for a in range(d)]
    ok_sum = True
    for i in range(m):
        for a in range(d):
            for c in range(d):
                S = sum(X[i][b][a][c] for b in range(7))
                if a != c and S != 0:
                    ok_sum = False
                if a == c and not (0 <= S <= 1):
                    ok_sum = False
    ok_orth = True
    checked = 0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for b in range(7):
                A = X[i][b]
                if not any(any(row) for row in A):
                    continue
                for bp in range(7):
                    if min((b - bp) % 7, (bp - b) % 7) > 1:
                        continue
                    B = X[j][bp]
                    if not any(any(row) for row in B):
                        continue
                    checked += 1
                    for a in range(d):
                        for c in range(d):
                            val = sum(A[a][t] * B[t][c] for t in range(d))
                            if val != 0:
                                ok_orth = False
    tr = sum(X[i][b][a][a] for i in range(m) for b in range(7) for a in range(d))
    return {"d": d, "m": m, "trace_total": tr, "T": tr // d if tr % d == 0 else str(Fraction(tr, d)),
            "sum_le_I_exact": ok_sum, "orthogonality_exact": ok_orth,
            "nonzero_confusable_matrix_pairs_checked": checked,
            "PSD": "0 and I_d are exactly PSD", "feasible_exact": bool(ok_sum and ok_orth)}


def w20_exact():
    w = [Fraction(v) for v in (4, 15, -5, 15, 0, 5, 10)]
    wb = [[w[(k - b) % 7] for k in range(7)] for b in range(7)]
    adjacent = [str(sum(wb[b][k] * wb[(b + 1) % 7][k] for k in range(7))) for b in range(7)]
    norm2 = sum(v * v for v in w)
    s = sum(w)
    lam = s * s / norm2
    one = [Fraction(1)] * 7
    act = [Fraction(0)] * 7
    for b in range(7):
        ip = sum(wb[b][k] * one[k] for k in range(7))
        for k in range(7):
            act[k] += wb[b][k] * ip / norm2
    eigen_ok = all(act[k] == lam * one[k] for k in range(7))
    return {"w": [int(v) for v in w], "norm2": str(norm2), "sum_w": str(s),
            "adjacent_inner_products": adjacent,
            "all_adjacent_zero": all(a == "0" for a in adjacent),
            "rayleigh_eigenvalue_on_ones": str(lam),
            "eigen_equation_exact": eigen_ok, "lambda_gt_3": bool(lam > 3)}


if __name__ == "__main__":
    res = {"exact_T3": [exact_T3(d) for d in (4, 5, 6, 7, 8)],
           "w20_operator_sum_exact": w20_exact()}
    with open(OUT / "exact_T3_witnesses.json", "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))
