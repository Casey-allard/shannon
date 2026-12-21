#!/usr/bin/env python3
"""Exact-rational checks of the evidence used in this seat.

1. Exact rational construction of a feasible T = 3 strip-local configuration
   (m = 11, d = 4; integer 0/I matrices), checked in Fraction arithmetic.
2. For the numerically constructed d=4..8 equality projection points
   (outputs/equality_projections.npz), compute the constraint residuals in
   EXACT rational arithmetic on the stored binary floats (Fraction.from_float)
   and report exact rational Frobenius-norm bounds.  These points are NOT
   claimed as exact feasible matrices: the exact residuals are tiny but nonzero.
"""
import json, math
from fractions import Fraction
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"


def frac_matrix(A):
    return [[Fraction(float(A[i, j])) for j in range(A.shape[1])] for i in range(A.shape[0])]


def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def matadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def frob2(A):
    return sum(A[i][j] * A[i][j] for i in range(len(A)) for j in range(len(A[0])))


def is_zero(A):
    return all(A[i][j] == 0 for i in range(len(A)) for j in range(len(A[0])))


def exact_classical_check(d=4, m=11):
    """X_i^b = I_d for (i,b) in {(0,0),(1,2),(2,4)}, else 0."""
    I = [[Fraction(1) if i == j else Fraction(0) for j in range(d)] for i in range(d)]
    Z = [[Fraction(0)] * d for _ in range(d)]
    X = [[[Z for b in range(7)] for i in range(m)] for _ in range(1)]  # placeholder
    # build explicitly
    X = [[[I if (i, b) in ((0, 0), (1, 2), (2, 4)) else Z for b in range(7)] for i in range(m)]]
    X = X[0]
    ok_sum = True
    for i in range(m):
        S = Z
        for b in range(7):
            S = matadd(S, X[i][b])
        # S <= I  <=>  I - S PSD; here I-S is 0 or I, PSD trivially
        D = [[(Fraction(1) if a == c else Fraction(0)) - S[a][c] for c in range(d)] for a in range(d)]
        # exact eigenvalues of D (only 0/I here): check D is 0 or identity projection
        for a in range(d):
            for c in range(d):
                if D[a][c] != 0 and a != c:
                    ok_sum = False
        if any(D[a][a] < 0 for a in range(d)):
            ok_sum = False
    ok_orth = True
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for b in range(7):
                for bp in range(7):
                    if min((b - bp) % 7, (bp - b) % 7) <= 1:
                        if not is_zero(matmul(X[i][b], X[j][bp])):
                            ok_orth = False
    tr = sum(X[i][b][a][a] for i in range(m) for b in range(7) for a in range(d))
    return {"exact_rational": True, "d": d, "m": m,
            "trace_total": str(tr), "T": str(tr / d),
            "sum_le_I_exact": ok_sum, "orthogonality_exact": ok_orth,
            "PSD": "0 and I are exactly PSD", "feasible": bool(ok_sum and ok_orth)}


def exact_residuals_npz():
    z = np.load(OUT / "equality_projections.npz")
    out = []
    for key in z.files:
        P = z[key]
        d = P.shape[1]
        F = [frac_matrix(P[b]) for b in range(7)]
        # exact symmetry defect / projectivity / adjacent orthogonality / trace
        max_sym = Fraction(0)
        max_proj_frob2 = Fraction(0)
        max_adj_frob2 = Fraction(0)
        tr = Fraction(0)
        for b in range(7):
            A = F[b]
            for i in range(d):
                tr += A[i][i]
                for j in range(d):
                    max_sym = max(max_sym, abs(A[i][j] - A[j][i]))
            A2 = matmul(A, A)
            D = [[A2[i][j] - A[i][j] for j in range(d)] for i in range(d)]
            max_proj_frob2 = max(max_proj_frob2, frob2(D))
            B = F[(b + 1) % 7]
            AB = matmul(A, B)
            max_adj_frob2 = max(max_adj_frob2, frob2(AB))
        out.append({
            "key": key, "d": int(d),
            "exact_symmetry_max_abs": float(max_sym),
            "exact_projective_frob2_max": float(max_proj_frob2),
            "exact_projective_frob_max": math.sqrt(float(max_proj_frob2)),
            "exact_adjacent_frob2_max": float(max_adj_frob2),
            "exact_adjacent_frob_max": math.sqrt(float(max_adj_frob2)),
            "exact_trace_total": float(tr),
            "exact_T": float(tr / d),
        })
    return out


if __name__ == "__main__":
    res = {"classical_exact_T3": exact_classical_check(4),
           "equality_projection_exact_residuals": exact_residuals_npz()}
    with open(OUT / "exact_evidence.json", "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))
