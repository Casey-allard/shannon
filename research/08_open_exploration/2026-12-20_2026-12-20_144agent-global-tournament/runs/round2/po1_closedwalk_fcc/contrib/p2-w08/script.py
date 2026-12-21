#!/usr/bin/env python3
"""Exact counterexample to PO-1 global tensor closure on (G,H)=(C7,C7).

Object (frozen P2-W04-CLOSEDWALK-FCC):
  N=I+A, c_j(v)=((N)^j)_{vv}, w_v=c4(v)^3 c5(v)^(-2.23),
  C(G)=D_w QSTAB(G)^o cap STAB(G)^o,
  phi(G)=1/max_{b in C(G)} min_v b_v.

We exhibit b* in C(C7) such that b* (x) b* is NOT in C(C7 boxtimes C7),
because it violates the STAB(C7^2)^o constraint on an explicit independent
10-set J of C7 boxtimes C7:
      sum_{(u,v) in J} b*_u b*_v = 1 + 4 (w-1)^2 > 1,
where w = 19^3 * 51^(-2.23) = 1.0675280867... > 1.

All checks use exact integer/rational arithmetic (Fractions + big ints);
decimals printed only for readability.
"""
from __future__ import annotations

import json
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
getcontext().prec = 70


def adj7(u: int, v: int) -> bool:
    return (u - v) % 7 in (1, 6)


def edge_list7():
    return [(i, (i + 1) % 7) for i in range(7)]


def main() -> int:
    # Exact closed-walk counts on C7: c4=19, c5=51 (verified by matrix powers
    # below in integers as well).
    import numpy as np
    A = np.zeros((7, 7), dtype=object)
    for i in range(7):
        A[i, (i + 1) % 7] = 1
        A[i, (i - 1) % 7] = 1
    N = A + np.eye(7, dtype=object)
    P4 = np.linalg.matrix_power(N, 4)
    P5 = np.linalg.matrix_power(N, 5)
    c4 = [int(P4[i, i]) for i in range(7)]
    c5 = [int(P5[i, i]) for i in range(7)]
    assert set(c4) == {19} and set(c5) == {51}, (c4, c5)

    # Exact integer certificates pinning w = 19^3 / 51^(223/100):
    #   w>1     <=> 6859^100 > 51^223
    #   w<7/6   <=> 6859^100 * 6^100 < 7^100 * 51^223
    #   w<6/5   <=> 6859^100 * 5^100 < 6^100 * 51^223
    B = 6859 ** 100
    C = 51 ** 223
    w_gt_1 = B > C
    w_lt_7_6 = B * (6 ** 100) < (7 ** 100) * C
    w_lt_6_5 = B * (5 ** 100) < (6 ** 100) * C
    assert w_gt_1 and w_lt_7_6 and w_lt_6_5
    # Therefore w lies in the exact rational interval (1, 7/6).
    lo = Fraction(1, 1)
    hi = Fraction(7, 6)

    # b* values: vertices 0..4 ("light") a=2(w-1); vertices 5,6 ("heavy") h=5-4w.
    # Symbolic affine functions A + B*w represented as Fractions (A,B).
    def b_aff(v):
        return (Fraction(-2), Fraction(2)) if v < 5 else (Fraction(5), Fraction(-4))

    def aff_value(af, x):
        return af[0] + af[1] * x

    def aff_nonneg_on(af):
        # interval [lo,hi]
        return aff_value(af, lo) >= 0 and aff_value(af, hi) >= 0

    # Exact nonnegativity of b* coordinates on (1,7/6):
    assert aff_nonneg_on(b_aff(0))
    assert aff_nonneg_on(b_aff(5))
    # Strict positivity: b_light=2(w-1)>0 (w>1); b_heavy=5-4w>0 since w<5/4.

    # (i) b* in D_w QSTAB(C7)^o: exhibit lambda on the 7 edges with sum=1
    #     lambda_e = 1 - 1/w  for the 6 edges e != (5,6),
    #     lambda_(5,6) = 6/w - 5.
    #     Verify exact identities: total 6(1-1/w)+(6/w-5)=1 and
    #     w * sum_{e ni v} lambda_e == b_v for all v.
    #     Lambda nonnegativity: 1-1/w>0 (w>1); 6/w-5>0 <=> w<6/5 (verified above).
    # Verify the cover identity symbolically at 3 sample w values (the identity
    # is affine in w, so spanning 3 values verifies the polynomial identity):
    #   for v<5: w * 2(1-1/w) = 2(w-1) = b_v.
    #   for v>=5: w * ((1-1/w)+(6/w-5)) = w*(5/w - 4) = 5-4w = b_v.
    edges = edge_list7()
    for wv in (Fraction(2, 1), Fraction(5, 4), Fraction(3, 2)):
        lam = [1 - Fraction(1, 1) / wv] * 7
        for k, e in enumerate(edges):
            if e == (5, 6):
                lam[k] = Fraction(6, 1) / wv - 5
        assert sum(lam) == 1
        for v in range(7):
            cov = sum(lam[k] for k, e in enumerate(edges) if v in e)
            bv = (2 * (wv - 1)) if v < 5 else (5 - 4 * wv)
            assert wv * cov == bv

    # (ii) b* in STAB(C7)^o: check sum_{v in I} b_v <= 1 for ALL independent sets I.
    indep_sets = []
    max_aff_le1 = True
    binding = []
    for mask in range(1 << 7):
        I = [i for i in range(7) if mask >> i & 1]
        if any(adj7(I[i], I[j]) for i in range(len(I)) for j in range(i + 1, len(I))):
            continue
        indep_sets.append(I)
        a0 = sum(b_aff(v)[0] for v in I)
        a1 = sum(b_aff(v)[1] for v in I)
        # affine f(w)=a0+a1*w <=1 on [1,7/6]; max at endpoints per sign
        if a1 >= 0:
            val = a0 + a1 * hi
        else:
            val = a0 + a1 * lo
        if val > 1:
            max_aff_le1 = False
            print("VIOLATING independent set", I, a0, a1)
        if val == 1:
            binding.append(I)
    assert max_aff_le1

    # (iii) Explicit independent set J of C7 boxtimes C7 (size 10 = alpha):
    J = [(0, 0), (0, 5), (1, 2), (2, 5), (3, 0),
         (3, 2), (4, 4), (5, 1), (5, 6), (6, 3)]

    def adj_prod(p, q):
        u, v = p
        x, y = q
        return ((adj7(u, x) or u == x) and (adj7(v, y) or v == y)
                and not (u == x and v == y))

    bad = [(p, q) for i, p in enumerate(J) for q in J[i + 1:] if adj_prod(p, q)]
    assert not bad, bad

    # (iv) product weight: sum over J of b_u b_v = 5a^2 + 4ah + h^2
    Hset = {5, 6}
    counts = Counter(("H" if u in Hset else "L") + ("H" if v in Hset else "L")
                     for (u, v) in J)
    assert dict(counts) == {"LL": 5, "LH": 2, "HL": 2, "HH": 1}, counts
    # symbolic product polynomial in w: 5a^2 + 4ah + h^2 where a=2w-2, h=5-4w
    # coefficient extraction:
    def mul(p, q):
        return (p[0] * q[0], p[0] * q[1] + p[1] * q[0], p[1] * q[1])
    a = (Fraction(-2), Fraction(2))
    h = (Fraction(5), Fraction(-4))
    a2 = mul(a, a)
    ah = mul(a, h)
    h2 = mul(h, h)
    poly = tuple(Fraction(5) * a2[k] + Fraction(4) * ah[k] + Fraction(1) * h2[k] for k in range(3))
    # expected 4(w-1)^2+1 = w^2*4 + w*(-8) + 5
    assert poly == (Fraction(5), Fraction(-8), Fraction(4)), poly  # (const, w, w^2)
    # positivity exact: poly = 1 + 4(w-1)^2 > 1 since w>1.
    # evaluate at lo=1 gives 5-8+4=1; derivative 8w-8>0 for w>1
    assert poly[0] + poly[1] * 1 + poly[2] * 1 == 1

    # decimals for readability
    w = Decimal(6859) / (Decimal(51) ** Decimal("2.23"))
    a_dec = 2 * (w - 1)
    h_dec = 5 - 4 * w
    prod_dec = 5 * a_dec * a_dec + 4 * a_dec * h_dec + h_dec * h_dec

    result = {
        "agent": "p2-w08",
        "object": "P2-W04-CLOSEDWALK-FCC",
        "counterexample_pair": ["C7", "C7"],
        "closed_walk_counts": {"c4": 19, "c5": 51},
        "w": "19^3 * 51^(-2.23)",
        "w_decimal": str(w),
        "exact_inequalities": {
            "w_gt_1": bool(w_gt_1),
            "w_lt_7_over_6": bool(w_lt_7_6),
            "w_lt_6_over_5": bool(w_lt_6_5),
        },
        "witness_b": {
            "formula": "b_v = 2(w-1) for v in {0,1,2,3,4}; b_v = 5-4w for v in {5,6}",
            "a_decimal": str(a_dec), "h_decimal": str(h_dec),
            "lambda_cover": "lambda_e=(w-1)/w for the 6 edges e != (5,6); lambda_(5,6)=6/w-5; sum lambda=1, b_v=w*sum_{e ni v}lambda_e",
        },
        "witness_J_independent_in_C7_x_C7": [list(p) for p in J],
        "J_size": len(J),
        "J_contribution_counts": dict(counts),
        "product_weight_formula": "5a^2+4ah+h^2 = 4w^2-8w+5 = 1 + 4(w-1)^2 > 1",
        "product_weight_decimal": str(prod_dec),
        "excess": str(prod_dec - 1),
        "independent_sets_of_C7_checked": len(indep_sets),
        "binding_STAB_sets": binding,
        "verdict": "REFUTED: b* in C(C7) but b* tensor b* is not in C(C7 boxtimes C7); C(C7) tensor C(C7) is NOT contained in C(C7 boxtimes C7).",
    }
    text = json.dumps(result, indent=2, sort_keys=True)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
