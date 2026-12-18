#!/usr/bin/env python3
"""Exact certificate that n_{>=0}(C7 x C7) <= 12.

Builds the 49-vertex C7 strong square, the translation-invariant fitting matrix
    W[(i,j),(i+a,j+b)] = coefficient for (a,b) in {(+-(1,0), +(0,1), +(1,1), +(1,-1))}
with (a,b,c,d) = (-3,5,-4,-4); M = I + W is a fitting matrix of C7^2.
Then the number of eigenvalues of M at least 1 equals the number of nonnegative
eigenvalues of W.  The count is made exactly by factoring the integer characteristic
polynomial of W and applying Sturm root counts for the interval (0, infinity).

Requires sympy.  Run on wick:
    /home/callard/shannon/.venv/bin/python -B inertia_witness_exact.py
Output: results/inertia_witness_exact.json
"""
import itertools
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def build_W():
    N = 49
    verts = [(i, j) for i in range(7) for j in range(7)]
    index = {v: k for k, v in enumerate(verts)}
    W = [[0] * N for _ in range(N)]
    a, b, c, d = -3, 5, -4, -4
    shifts = [((1, 0), a), ((-1, 0), a), ((0, 1), b), ((0, -1), b),
              ((1, 1), c), ((-1, -1), c), ((1, -1), d), ((-1, 1), d)]
    for i in range(7):
        for j in range(7):
            u = index[(i, j)]
            for (di, dj), w in shifts:
                W[u][index[((i + di) % 7, (j + dj) % 7)]] = w
    return W, verts


def main():
    W, verts = build_W()
    M = sp.Matrix(W)
    x = sp.symbols("x")
    cp = sp.Poly(M.charpoly(x), x)
    # factor_list gives (const, [(factor, multiplicity), ...]); count real roots > 0
    # with multiplicity and similarly >= 1 for M = I + W.
    fac = sp.factor_list(cp.as_expr())
    distinct_pos = 0
    mult_pos = 0
    distinct_ge1 = 0
    mult_ge1 = 0
    for f, exp in fac[1]:
        q = sp.Poly(f, x)
        c0 = int(q.count_roots(0, sp.oo))
        c1 = int(q.count_roots(1, sp.oo))
        distinct_pos += c0
        mult_pos += c0 * exp
        distinct_ge1 += c1
        mult_ge1 += c1 * exp
    # endpoint checks: eigenvalues exactly 0 or 1 would make the count ambiguous
    at0 = int(cp.eval(0))
    at1 = int(cp.eval(1))
    out = {
        "matrix": "W = M-I from translation-invariant fitting M of C7^2",
        "params": {"a": -3, "b": 5, "c": -4, "d": -4},
        "charpoly_degree": int(cp.degree()),
        "charpoly_at_0": at0,
        "charpoly_at_1": at1,
        "num_factors": len(fac[1]),
        "distinct_positive_roots_W": distinct_pos,
        "multiplicity_positive_roots_W": mult_pos,
        "distinct_roots_M_ge_1": distinct_ge1,
        "multiplicity_roots_M_ge_1": mult_ge1,
        "exact_certificate_ok": (at0 != 0 and at1 != 0 and mult_ge1 == 12 and mult_pos == 12),
    }
    with open(OUT / "inertia_witness_exact.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    print("wrote", OUT / "inertia_witness_exact.json")


if __name__ == "__main__":
    main()
