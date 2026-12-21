#!/usr/bin/env python3
"""Exact (rational/interval) verification of the C7 x C7 tensor-closure counterexample
for the Round-1 PO-1 object C(G)=D_w QSTAB(G)^o cap STAB(G)^o.

All arithmetic in this file is exact (Python integers / fractions.Fraction).
The only irrational quantity is w(C7)=19^3 * 51^(-223/100); an exact rational
lower bound w_lo <= w(C7) is certified by integer 100th-root arithmetic.
"""
from __future__ import annotations
import json
from fractions import Fraction

N7 = 7
EDGES = {(i, (i + 1) % 7) for i in range(7)} | {((i + 1) % 7, i) for i in range(7)}

def frac_str(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"

def iroot_floor(N: int, k: int) -> int:
    """floor(N^(1/k)) by exact integer binary search."""
    lo, hi = 0, 1
    while hi ** k <= N:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= N:
            lo = mid
        else:
            hi = mid
    return lo

def matmul(X, Y):
    n = len(X)
    Z = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if X[i][k]:
                for j in range(n):
                    Z[i][j] += X[i][k] * Y[k][j]
    return Z

def matpow(X, p):
    n = len(X)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    B = [row[:] for row in X]
    while p:
        if p & 1:
            R = matmul(R, B)
        B = matmul(B, B)
        p >>= 1
    return R

def adj(u, v):
    return (u, v) in EDGES

def main():
    # 1. exact closed-walk counts c4, c5 on C7: N=I+A
    N = [[1 if (i == j or adj(i, j)) else 0 for j in range(7)] for i in range(7)]
    N4 = matpow(N, 4)
    N5 = matpow(N, 5)
    c4 = [N4[i][i] for i in range(7)]
    c5 = [N5[i][i] for i in range(7)]
    assert len(set(c4)) == 1 and len(set(c5)) == 1
    c4v, c5v = c4[0], c5[0]

    # 2. exact rational lower bound w_lo <= w(C7) = c4^3 / c5^(223/100)
    K = 12
    scale = 10 ** K
    # x = c5^(223/100);  x^100 = c5^223.  floor(x*scale) = iroot_floor(c5^223 * scale^100, 100)
    Lroot = iroot_floor((c5v ** 223) * (scale ** 100), 100)
    # (Lroot+1)^100 > c5^223 * scale^100  =>  c5^(223/100) < (Lroot+1)/scale
    assert (Lroot ** 100) <= (c5v ** 223) * (scale ** 100) < ((Lroot + 1) ** 100)
    w_lo = Fraction((c4v ** 3) * scale, Lroot + 1)         # w_lo <= w(C7)
    # floor to 12 decimal places, still rational and <= w_lo
    wL = Fraction((w_lo.numerator * scale) // w_lo.denominator, scale)
    assert 1 < wL < w_lo

    # 3. rational C(C7) vector: high H on adjacent pair {1,2}, low L elsewhere
    H = Fraction(5) - 4 * wL
    L = 2 * (wL - 1)
    b = [L, H, H, L, L, L, L]
    c = list(b)
    assert all(x > 0 for x in b)
    assert H + 2 * L == 1

    # 4. STAB(C7)^o membership: all maximal independent sets (7 triples) have sum <= 1
    max_is = [(0, 2, 4), (0, 2, 5), (1, 3, 5), (1, 3, 6), (1, 4, 6), (2, 4, 6), (0, 3, 5)]
    # generate all independent sets and check them all (stronger)
    indep_sets = []
    for mask in range(1 << 7):
        vs = [i for i in range(7) if (mask >> i) & 1]
        if all(not adj(vs[i], vs[j]) for i in range(len(vs)) for j in range(i + 1, len(vs))):
            indep_sets.append(vs)
    stab_max = max(sum(b[v] for v in I) for I in indep_sets)
    assert stab_max <= 1, stab_max

    # 5. QSTAB(C7)^o certificate for b/w: rational edge weights y_e
    # symmetric ansatz: y_{12}=a, y_{01}=y_{23}=bb, y_{34}=y_{60}=cc, y_{45}=y_{56}=dd
    qH = H / w_lo
    qL = L / w_lo
    a = qH - qL / 2
    bb = qL / 2
    cc = qL / 2
    dd = qL / 2
    y = {(1, 2): a, (0, 1): bb, (2, 3): bb, (3, 4): cc, (6, 0): cc, (4, 5): dd, (5, 6): dd}
    assert all(val >= 0 for val in y.values())
    total_y = sum(y.values())
    assert total_y <= 1, float(total_y)
    # coverage >= b_v / w_lo  <=>  w_lo * coverage >= b_v
    cov = [Fraction(0)] * 7
    for (u, v), val in y.items():
        cov[u] += val
        cov[v] += val
    cover_slacks = [w_lo * cov[v] - b[v] for v in range(7)]
    assert all(s >= 0 for s in cover_slacks), cover_slacks

    # QSTAB(C7)^o is convex/downward closed; hence b/w(C7) <= b/w_lo is in it.
    # Consequently b in D_w QSTAB(C7)^o; together with STAB membership b in C(C7).

    # 6. independent set S in C7 boxtimes C7 with product weight > 1
    S = [(0, 6), (1, 4), (2, 1), (2, 6), (3, 4), (4, 0), (4, 2), (5, 5), (6, 1), (6, 3)]
    assert len(S) == len(set(S)) == 10
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            (u, v), (u2, v2) = S[i], S[j]
            # strong-product adjacency
            adj_prod = ((u == u2 or adj(u, u2)) and (v == v2 or adj(v, v2)))
            assert not adj_prod, (S[i], S[j])
    weight = sum(b[u] * c[v] for (u, v) in S)
    assert weight > 1, weight
    # support pattern: 1 HH, 4 HL/LH, 5 LL
    hh = sum(1 for (u, v) in S if u in (1, 2) and v in (1, 2))
    hl = sum(1 for (u, v) in S if (u in (1, 2)) != (v in (1, 2)))
    ll = sum(1 for (u, v) in S if u not in (1, 2) and v not in (1, 2))
    assert (hh, hl, ll) == (1, 4, 5)

    out = {
        "graph_pair": ["C7", "C7"],
        "closed_walk_counts": {"c4": c4v, "c5": c5v},
        "w_interval": {
            "w_lo_rational": frac_str(w_lo), "w_lo_decimal": float(w_lo),
            "w_hi_decimal": float(Fraction((c4v ** 3) * scale, Lroot)),
            "wL_floor12": frac_str(wL), "wL_decimal": float(wL),
        },
        "b_vector": [frac_str(x) for x in b],
        "b_decimal": [float(x) for x in b],
        "H": frac_str(H), "H_decimal": float(H),
        "L": frac_str(L), "L_decimal": float(L),
        "stab_max": frac_str(stab_max), "stab_max_decimal": float(stab_max),
        "qstab_cover_weights": {f"{u}-{v}": frac_str(val) for (u, v), val in y.items()},
        "qstab_total_weight": frac_str(total_y), "qstab_total_decimal": float(total_y),
        "qstab_cover_slacks": [frac_str(s) for s in cover_slacks],
        "product_independent_set": S,
        "product_weight_exact": frac_str(weight),
        "product_weight_decimal": float(weight),
        "product_weight_formula": "H^2 + 4*H*L + 5*L^2 = 1 + 4*(w-1)^2 at the exact vertex",
        "support_pattern_hh_hl_ll": [hh, hl, ll],
        "verdict": "b in C(C7), c in C(C7), but b tensor c violates STAB(C7 x C7)^o on S (weight > 1), hence b tensor c not in C(C7 x C7): tensor closure FAILS",
    }
    print(json.dumps(out, indent=2))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
