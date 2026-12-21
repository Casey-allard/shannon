#!/usr/bin/env python3
"""p2-w15 Round-2 refutation-audit certificate for P2-W04-CLOSEDWALK-FCC.

Independently reproduces the exact W04 closed-walk fractional-clique-cover
values on P6 and C7 and certifies the gate-v7 co-homomorphism failures:

    phi(P6) = 3.373720863910995...  >  phi(C7) = 3.278602262107158...  (diff 0.0951186...)
    phi(P6) = 3.373720863910995...  >  phi(Kbar_3) = 3                 (diff 0.3737209...)

No other agent's evaluator is imported.  The exact certificate uses integer
closed-walk counts c4(v), c5(v), rational interval bounds for the algebraic
weights w_v = c4(v)^3 * c5(v)^(-223/100), and explicit primal/dual LP
certificates.  Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction as F


# ---------------------------------------------------------------------------
# Exact graph/closed-walk data
# ---------------------------------------------------------------------------
def path_adj(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def cycle_adj(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[i][(i - 1) % n] = 1
    return A


def matmul(X: list[list[int]], Y: list[list[int]]) -> list[list[int]]:
    n = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def matpow(X: list[list[int]], e: int) -> list[list[int]]:
    n = len(X)
    R = [[int(i == j) for j in range(n)] for i in range(n)]
    B = [row[:] for row in X]
    while e:
        if e & 1:
            R = matmul(R, B)
        B = matmul(B, B)
        e >>= 1
    return R


def closed_walks(A: list[list[int]], j: int) -> list[int]:
    n = len(A)
    N = [[A[i][k] + (1 if i == k else 0) for k in range(n)] for i in range(n)]
    P = matpow(N, j)
    return [P[i][i] for i in range(n)]


def max_independent_size(A: list[list[int]]) -> int:
    n = len(A)
    best = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if all(not A[i][j] for i in S for j in S if i < j):
                best = max(best, r)
    return best


def maximal_independent_sets(A: list[list[int]]) -> list[tuple[int, ...]]:
    n = len(A)
    out = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if any(A[i][j] for i in S for j in S if i < j):
                continue
            if all(any(A[v][u] for u in S) for v in range(n) if v not in S):
                out.append(S)
    return out


# ---------------------------------------------------------------------------
# Exact rational intervals for q^(223/100)
# ---------------------------------------------------------------------------
def iroot_floor(X: int, k: int) -> int:
    """floor(X^(1/k)) for nonnegative integers by binary search."""
    if X < 2:
        return X
    lo = 0
    hi = 1 << ((X.bit_length() + k - 1) // k)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= X:
            lo = mid
        else:
            hi = mid
    return lo


def root_interval(q: int, p: int = 223, r: int = 100, decimals: int = 45) -> tuple[F, F]:
    """Return rationals L<=U with L <= q^(p/r) <= U and U-L<=10^-decimals."""
    S = 10 ** decimals
    X = pow(q, p) * pow(S, r)
    N = iroot_floor(X, r)
    assert N ** r <= X < (N + 1) ** r
    return F(N, S), F(N + 1, S)


def dec(x: F, digits: int = 35) -> str:
    """Decimal string for a Fraction (rounded), for human readability."""
    sign = "-" if x < 0 else ""
    x = abs(x)
    scaled = (x.numerator * 10 ** digits) // x.denominator
    whole, frac = divmod(scaled, 10 ** digits)
    s = str(frac).rjust(digits, "0")
    return f"{sign}{whole}.{s}"


def interval_dict(lo: F, hi: F, digits: int = 35) -> dict:
    return {
        "lower": dec(lo, digits),
        "upper": dec(hi, digits),
        "lower_fraction": f"{lo.numerator}/{lo.denominator}",
        "upper_fraction": f"{hi.numerator}/{hi.denominator}",
    }


# ---------------------------------------------------------------------------
# Independent LP cross-check with HiGHS (using the exact closed-walk weights)
# ---------------------------------------------------------------------------
def corner_lp_value(A: list[list[int]], w: list[float]) -> dict:
    """Independent implementation of W04's corner LP:
         max r  s.t. sum_C lambda_C <= 1,
                     b_v <= sum_{C ni v} lambda_C,
                     r <= w_v b_v,
                     sum_{v in I} w_v b_v <= 1 for all independent I,
                     lambda,b>=0.
    """
    import numpy as np
    from scipy.optimize import linprog

    n = len(A)
    # maximal cliques of P6/C7 are edges; enumerate them generally.
    cliques = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                # maximal in P6 and C7: both graphs are triangle-free
                if not any(A[k][i] and A[k][j] for k in range(n) if k not in (i, j)):
                    cliques.append((i, j))
    mis = maximal_independent_sets(A)
    m = len(cliques)
    Nvar = m + n + 1
    c = np.zeros(Nvar)
    c[-1] = -1.0
    Aub = []
    bub = []
    row = np.zeros(Nvar)
    row[:m] = 1.0
    Aub.append(row)
    bub.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        Aub.append(row)
        bub.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = -w[v]
        row[-1] = 1.0
        Aub.append(row)
        bub.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = w[v]
        Aub.append(row)
        bub.append(1.0)
    res = linprog(
        c,
        A_ub=np.asarray(Aub),
        b_ub=np.asarray(bub),
        bounds=[(0, None)] * (m + n) + [(None, None)],
        method="highs",
    )
    if not res.success:
        raise RuntimeError(res.message)
    return {
        "lp_phi": float(1.0 / res.x[-1]),
        "r": float(res.x[-1]),
        "lambda": [float(x) for x in res.x[:m]],
        "b_unscaled": [float(x) for x in res.x[m : m + n]],
        "cliques": [list(c) for c in cliques],
        "maximal_independent_sets": [list(I) for I in mis],
        "max_independent_size": max(len(I) for I in mis),
    }


def main() -> int:
    # --- exact closed-walk counts ---
    P6 = path_adj(6)
    C7 = cycle_adj(7)
    c4_P6 = closed_walks(P6, 4)
    c5_P6 = closed_walks(P6, 5)
    c4_C7 = closed_walks(C7, 4)
    c5_C7 = closed_walks(C7, 5)
    assert c4_P6 == [9, 18, 19, 19, 18, 9]
    assert c5_P6 == [21, 46, 51, 51, 46, 21]
    assert c4_C7 == [19] * 7
    assert c5_C7 == [51] * 7
    assert max_independent_size(P6) == 3
    assert max_independent_size(C7) == 3

    # --- exact interval bounds for the algebraic weights ---
    A_L, A_U = root_interval(21)  # 21^(223/100)
    B_L, B_U = root_interval(51)  # 51^(223/100)
    D_L, D_U = root_interval(46)  # 46^(223/100)

    # invw_v := 1/w_v = c5(v)^(223/100) / c4(v)^3
    invw0_L, invw0_U = A_L / 729, A_U / 729       # P6 endpoints: c4=9,c5=21
    invw1_L, invw1_U = D_L / 5832, D_U / 5832     # P6 vertices 1,4: c4=18,c5=46
    invw2_L, invw2_U = B_L / 6859, B_U / 6859     # P6 vertices 2,3 & all C7: c4=19,c5=51

    # Exact feasibility/premise inequalities verified by interval arithmetic.
    assert invw1_U <= invw0_L     # w1 >= w0  (needed for P6 primal slack at v=1,4)
    assert invw2_L >= F(6, 7)     # 3 * (2*w2/7) <= 1  (C7 STAB constraints)

    # C7: phi = (7/2) * invw2 = 7 * 51^(223/100) / 13718
    phiC7_L, phiC7_U = F(7, 2) * invw2_L, F(7, 2) * invw2_U
    phiC7_float = float(F(7, 2) * invw2_L)

    # P6: phi = 2/w0 + 1/w2 = 2*21^(223/100)/729 + 51^(223/100)/6859
    phiP6_L, phiP6_U = 2 * invw0_L + invw2_L, 2 * invw0_U + invw2_U
    phiP6_float = float(2 * invw0_L + invw2_L)

    # P6 LP optimum r = 1/(2/w0 + 1/w2) = 1/phi(P6)
    rP6_L = F(1) / (2 * invw0_U + invw2_U)
    rP6_U = F(1) / (2 * invw0_L + invw2_L)
    assert 3 * rP6_U <= 1  # so P6 STAB constraints hold for all I with |I|<=3

    diff_P6_C7_L = phiP6_L - phiC7_U
    diff_P6_C7_U = phiP6_U - phiC7_L
    diff_P6_Kbar3_L = phiP6_L - 3
    diff_P6_Kbar3_U = phiP6_U - 3
    assert diff_P6_C7_L > F(95, 1000)       # 0.0951186... > 0.095
    assert diff_P6_C7_U < F(96, 1000)
    assert diff_P6_Kbar3_L > F(373, 1000)
    assert diff_P6_Kbar3_U < F(374, 1000)

    # --- independent LP cross-check (floating HiGHS) ---
    wP6 = [1.0 / float(invw0_L), 1.0 / float(invw1_L), 1.0 / float(invw2_L),
           1.0 / float(invw2_L), 1.0 / float(invw1_L), 1.0 / float(invw0_L)]
    wC7 = [1.0 / float(invw2_L)] * 7
    lp_P6 = corner_lp_value(P6, wP6)
    lp_C7 = corner_lp_value(C7, wC7)
    assert abs(lp_P6["lp_phi"] - phiP6_float) < 1e-11
    assert abs(lp_C7["lp_phi"] - phiC7_float) < 1e-11

    out = {
        "agent": "p2-w15",
        "pod": "pod2_vrana",
        "assignment": "Round-2 refutation audit: exact/LP certificate for W04 P6 and C7 co-homomorphism failure",
        "status": "computer-assisted (exact arithmetic)",
        "definition": {
            "N_G": "I + A_G",
            "c_j(v,G)": "((I+A_G)^j)_{vv} (closed walks of length j at v)",
            "w_v(G)": "c4(v,G)^3 * c5(v,G)^(-223/100)  [decimal exponent -2.23]",
            "C(G)": "D_{w(G)} QSTAB(G)^circ intersect STAB(G)^circ",
            "phi(G)": "1 / max_{b in C(G)} min_v b_v",
            "corner_LP": "max r s.t. sum_C lambda_C <= 1, b_v <= sum_{C ni v} lambda_C, r <= w_v b_v, sum_{v in I} w_v b_v <= 1 for all independent I, lambda,b>=0; phi=1/r",
        },
        "closed_walk_integers": {
            "P6": {"c4": c4_P6, "c5": c5_P6},
            "C7": {"c4": c4_C7, "c5": c5_C7},
        },
        "algebraic_bounds_10^-45": {
            "21^(223/100)": interval_dict(A_L, A_U),
            "46^(223/100)": interval_dict(D_L, D_U),
            "51^(223/100)": interval_dict(B_L, B_U),
        },
        "reciprocal_weight_intervals": {
            "invw0_P6_endpoints": interval_dict(invw0_L, invw0_U),
            "invw1_P6_inner": interval_dict(invw1_L, invw1_U),
            "invw2_P6_inner_and_C7": interval_dict(invw2_L, invw2_U),
        },
        "exact_closed_forms": {
            "phi(C7)": "7 * 51^(223/100) / 13718",
            "phi(P6)": "2 * 21^(223/100) / 729 + 51^(223/100) / 6859",
            "phi(Kbar_3)": "3",
            "phi(P6)-phi(C7)": "2 * 21^(223/100) / 729 - 5 * 51^(223/100) / 13718",
            "phi(P6)-phi(Kbar_3)": "2 * 21^(223/100) / 729 + 51^(223/100) / 6859 - 3",
        },
        "values": {
            "phi_P6": {"interval": interval_dict(phiP6_L, phiP6_U), "float": phiP6_float},
            "phi_C7": {"interval": interval_dict(phiC7_L, phiC7_U), "float": phiC7_float},
            "phi_Kbar3": 3.0,
            "phi_P6_minus_phi_C7": {
                "interval": interval_dict(diff_P6_C7_L, diff_P6_C7_U),
                "float": phiP6_float - phiC7_float,
            },
            "phi_P6_minus_phi_Kbar3": {
                "interval": interval_dict(diff_P6_Kbar3_L, diff_P6_Kbar3_U),
                "float": phiP6_float - 3.0,
            },
        },
        "certificates": {
            "C7": {
                "weights": "all seven vertices have c4=19,c5=51, hence w=19^3/51^(223/100)=1/invw2",
                "primal": {
                    "lambda_edges": "lambda_e = 1/7 for each of the 7 cycle edges (sum=1)",
                    "b_unscaled": "b_v = 2/7 for every vertex",
                    "r": "r = 2*w/7 = 2/(7*invw2)",
                },
                "feasibility": "Each vertex is covered by its two incident edges: sum_e lambda_e = 2/7 = b_v; r = w b_v; every independent set has size <=3, so sum_{v in I} w b_v <= 3*2w/7 = 6/(7*invw2) <=1 because invw2 >= 6/7 (verified exactly by interval: invw2 >= 0.93674 > 6/7).",
                "optimality": "For any feasible b in QSTAB(G)^circ, b <= sum_C lambda_C 1_C with sum lambda_C <=1. Every clique of C7 has size <=2, so sum_v b_v <= 2 sum lambda_C <=2. Hence min_v b_v <= (1/7) sum_v b_v <=2/7, and r <= w min_v b_v <= 2w/7. Equality at the primal point.",
                "LP_crosscheck": lp_C7,
            },
            "P6": {
                "weights": {
                    "w0=w5": "9^3/21^(223/100)=1/invw0",
                    "w1=w4": "18^3/46^(223/100)=1/invw1",
                    "w2=w3": "19^3/51^(223/100)=1/invw2",
                },
                "primal": {
                    "r": "r* = 1/(2*invw0 + invw2) = 1/phi(P6)",
                    "lambda": "lambda_(0,1)=lambda_(4,5)=r*/w0 = r*/invw0; lambda_(2,3)=r*/w2 = r*/invw2; all other edge lambdas 0",
                    "b_unscaled": "b_v = r*/w_v = r* * invw_v for every vertex v",
                },
                "feasibility": "Sum lambda = 2r*/w0 + r*/w2 =1. Coverage equals b_v at v=0,2,3,5; at v=1,4, coverage=r*/w0 >= r*/w1=b_v because invw1<invw0 (verified by exact intervals: invw1<=0.875251 < 1.218488<=invw0). Constraint r<=w_v b_v is equality for all v. Every independent set of P6 has size <=3, so sum_{v in I} w_v b_v = |I| r* <= 3r* <=1 (verified by interval r*<=0.296409<1/3).",
                "optimality": "From r<=w_v b_v: b_0+b_5 >= 2r/w0 and b_2+b_3 >= 2r/w2. Coverage gives lambda_(0,1)>=b_0 and lambda_(4,5)>=b_5, hence lambda_(0,1)+lambda_(4,5)>=2r/w0; similarly lambda_(1,2)+lambda_(2,3)>=b_2 and lambda_(2,3)+lambda_(3,4)>=b_3, hence lambda_(1,2)+lambda_(3,4)+2lambda_(2,3)>=2r/w2. Set M=lambda_(1,2)+lambda_(3,4), N=lambda_(2,3). Then M+2N>=2r/w2 implies N>=r/w2-M/2, so M+N>=M/2+r/w2>=r/w2. Therefore 1>=sum_e lambda_e >= 2r/w0 + r/w2, i.e. r <= 1/(2/w0+1/w2)=r*. Equality at the primal point.",
                "LP_crosscheck": lp_P6,
            },
        },
        "gate_v7_consequences": {
            "P6_le_C7": {
                "required": "phi(P6) <= phi(C7) (co-homomorphism P6 <= C7)",
                "violation": "phi(P6)-phi(C7) = 0.0951186018... > 0",
                "fails": True,
                "interval": interval_dict(diff_P6_C7_L, diff_P6_C7_U),
            },
            "P6_le_Kbar3": {
                "required": "phi(P6) <= phi(Kbar_3)=3 (co-homomorphism P6 <= Kbar_3)",
                "violation": "phi(P6)-3 = 0.3737208639... > 0",
                "fails": True,
                "interval": interval_dict(diff_P6_Kbar3_L, diff_P6_Kbar3_U),
            },
        },
        "reported_vs_reproduced": {
            "reported_P6": 3.3737208639,
            "reproduced_P6_float": phiP6_float,
            "abs_P6_diff": abs(phiP6_float - 3.3737208639),
            "reported_C7": 3.2786022621,
            "reproduced_C7_float": phiC7_float,
            "abs_C7_diff": abs(phiC7_float - 3.2786022621),
            "reported_P6_minus_C7": 0.0951186,
            "abs_diff_P6_C7": abs((phiP6_float - phiC7_float) - 0.0951186),
            "reported_P6_minus_Kbar3": 0.3737209,
            "abs_diff_P6_Kbar3": abs((phiP6_float - 3.0) - 0.3737209),
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
