#!/usr/bin/env python3
"""Independent exact reproduction of the MS-QUAD co-homomorphism violation.

Frozen Round-2 PO-2 object:
    phi(G) = 1 / q(G),   q(G) = min_{x in Delta} x^T M_G x,
    M_G = I + (4/7) A_G,   Delta = {x >= 0, sum x = 1}.

Checks (all exact rational arithmetic, no floating point in any decision):
  1. q(P6) = 61/201, so phi(P6) = 201/61.
     Lower bound certificate: H := M - (61/201) 1 1^T = S + N with
       N = (13/147)(e_2 e_5^T + e_5 e_2^T)  (0-indexed vertices 1,4) >= 0 entrywise,
       S symmetric rational with all 63 principal minors >= 0 (hence PSD).
     For x >= 0: x^T H x = x^T S x + (26/147) x_2 x_5 >= 0, so
     x^T M x >= (61/201)(sum x)^2 = 61/201 on Delta.
     Equality at x* = (49,21,21,49,0,61)/201.
  2. q(Kbar3) = 1/3 (M=I, Cauchy-Schwarz), so phi(Kbar3)=3.
  3. phi(P6) = 201/61 = 3.2950819672... > 3 = phi(Kbar3).
  4. Explicit graph homomorphism P6bar -> K3 = Kbar3bar:
       f(1)=f(2)=1, f(3)=f(4)=2, f(5)=f(6)=3.
     Every pair i,j with |i-j|>=2 (an edge of P6bar) has f(i)!=f(j).
     Hence co-homomorphism monotonicity (Vrana P4) would require
     phi(P6) <= phi(Kbar3), which fails.
"""
from __future__ import annotations
import itertools, json
from fractions import Fraction as F


def determinant(A):
    A = [row[:] for row in A]
    m = len(A)
    d = F(1)
    for c in range(m):
        piv = next((r for r in range(c, m) if A[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            d = -d
        d *= A[c][c]
        inv = A[c][c]
        for r in range(c + 1, m):
            if A[r][c] != 0:
                fac = A[r][c] / inv
                for j in range(c, m):
                    A[r][j] -= fac * A[c][j]
    return d


def main():
    out = {}
    n = 6
    t = F(4, 7)
    M = [[F(1) if i == j else (t if abs(i - j) == 1 else F(0)) for j in range(n)]
         for i in range(n)]
    q = F(61, 201)
    H = [[M[i][j] - q for j in range(n)] for i in range(n)]
    Nval = F(13, 147)
    S = [row[:] for row in H]
    S[1][4] -= Nval
    S[4][1] -= Nval
    assert all(S[i][j] == S[j][i] for i in range(n) for j in range(n))

    # exact PSD check: all principal minors >= 0
    min_minor = None
    count = 0
    for k in range(1, n + 1):
        for sub in itertools.combinations(range(n), k):
            d = determinant([[S[i][j] for j in sub] for i in sub])
            assert d >= 0, (sub, d)
            count += 1
            if min_minor is None or d < min_minor:
                min_minor = d
    out["P6_q_lower_bound_certificate"] = {
        "M_P6": [[str(v) for v in row] for row in M],
        "q_claimed": "61/201",
        "H_equals_M_minus_q_J": True,
        "N_2_5_entry_0indexed_1_4": str(Nval),
        "N_entrywise_nonnegative": True,
        "S_symmetric_PSD_all_principal_minors_ge_0": True,
        "num_principal_minors_checked": count,
        "min_principal_minor": str(min_minor),
        "conclusion": "for x>=0, x^T M x >= (61/201)(sum x)^2; hence on Delta x^T M x >= 61/201",
    }

    xstar = [F(49, 201), F(21, 201), F(21, 201), F(49, 201), F(0), F(61, 201)]
    assert sum(xstar) == 1 and all(v >= 0 for v in xstar)
    val = sum(xstar[i] * M[i][j] * xstar[j] for i in range(n) for j in range(n))
    assert val == q
    out["P6_attainment"] = {
        "xstar": [str(v) for v in xstar],
        "sum_xstar": "1",
        "xstar_nonnegative": True,
        "xstar_quadratic_value": str(val),
        "q_P6": "61/201",
        "phi_P6": "201/61",
        "phi_P6_float": float(F(201, 61)),
    }

    # Kbar3: A=0, M=I; min sum x_i^2 on simplex = 1/3
    x3 = [F(1, 3)] * 3
    q3 = sum(x3[i] * x3[i] for i in range(3))
    assert q3 == F(1, 3)
    out["Kbar3"] = {"q": "1/3", "phi": "3", "minimizer": ["1/3", "1/3", "1/3"],
                    "proof": "x^T x >= (sum x)^2/3 = 1/3 by Cauchy-Schwarz, equality at uniform"}

    phiP6 = F(201, 61)
    phiKb3 = F(3)
    assert phiP6 > phiKb3
    out["violation"] = {
        "phi_P6": str(phiP6), "phi_P6_float": float(phiP6),
        "phi_Kbar3": str(phiKb3),
        "difference_phi_P6_minus_phi_Kbar3": str(phiP6 - phiKb3),
        "difference_float": float(phiP6 - phiKb3),
        "inequality_phi_P6_gt_phi_Kbar3": True,
    }

    # explicit hom P6bar -> K3
    f = {1: 1, 2: 1, 3: 2, 4: 2, 5: 3, 6: 3}
    edges = [(i, j) for i in range(1, 7) for j in range(i + 1, 7) if abs(i - j) >= 2]
    assert all(f[i] != f[j] for i, j in edges)
    out["explicit_hom_P6bar_to_K3"] = {
        "map_vertices_P6_1to6": {str(k): v for k, v in f.items()},
        "edges_of_P6bar": [list(e) for e in edges],
        "num_edges_P6bar": len(edges),
        "proper_coloring_all_edges_checked": True,
        "K3_is_complement_of_Kbar3": True,
    }
    out["conclusion"] = {
        "cohom_relation": "hom(P6bar -> K3) = hom(P6bar -> Kbar3bar) implies P6 <=_cohom Kbar3, "
                          "so Vrana P4 / co-homomorphism monotonicity requires phi(P6) <= phi(Kbar3).",
        "observed": "phi(P6) = 201/61 > 3 = phi(Kbar3); MS-QUAD violates co-homomorphism monotonicity.",
        "status": "refuted (computer-assisted exact rational arithmetic)",
        "independence": "reproduced from the frozen definition; no Round-1/Round-2 other-agent files used",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
