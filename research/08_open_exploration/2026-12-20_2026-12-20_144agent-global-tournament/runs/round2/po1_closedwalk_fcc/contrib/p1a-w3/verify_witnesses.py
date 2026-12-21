#!/usr/bin/env python3
"""Independent exact rational verifier for the two PO-1 witnesses (p1a-w3).
Reads witness_C7xC7.json and witness_cohom_Cbar7_C5.json; uses only Fraction
and integer exponent comparisons; no imports from script.py.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error verify_witnesses.py
"""
from __future__ import annotations
import itertools
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def F(x):
    return Fraction(str(x))


def w_gt(c4: int, c5: int, r: Fraction) -> bool:
    # c4^3 / c5^(223/100) > r  <=>  c4^300 * den^100 > num^100 * c5^223
    return c4 ** 300 * r.denominator ** 100 > r.numerator ** 100 * c5 ** 223


def is_indep_set(S, edges):
    return all(not (u in S and v in S) for u, v in edges)


def main():
    # ---------------- C7 x C7 tensor-closure witness ----------------
    w1 = json.loads((HERE / "witness_C7xC7.json").read_text(encoding="utf-8"))
    c4, c5 = 19, 51
    w0 = F(w1["w0_lower_bound"])
    assert w_gt(c4, c5, w0), "w(C7) > w0 failed"
    b = [F(x) for x in w1["b_fractions"]]
    c = [F(x) for x in w1["c_fractions"]]
    assert len(b) == len(c) == 7
    edges7 = [tuple(sorted((i, (i + 1) % 7))) for i in range(7)]
    all_ind_sets7 = []
    for mask in range(1 << 7):
        S = [i for i in range(7) if mask >> i & 1]
        if is_indep_set(S, edges7):
            all_ind_sets7.append(S)
    for vec, tag in ((b, "b"), (c, "c")):
        assert all(x >= 0 for x in vec)
        # STAB^o over all independent sets
        maxsum = max(sum(vec[v] for v in S) for S in all_ind_sets7)
        assert maxsum <= 1, (tag, maxsum)
        # D_w QSTAB^o certificate: clique weights lambda >=0, sum<=1, b_v <= w*coverage_v
        lam_str = w1[f"membership_{tag}_in_C_C7"]["clique_weights"]
        lam = {}
        for key, val in lam_str.items():
            i, j = map(int, key.split(","))
            lam[tuple(sorted((i, j)))] = F(val)
        assert all(v >= 0 for v in lam.values())
        assert sum(lam.values()) <= 1
        for v in range(7):
            cov = sum(val for e, val in lam.items() if v in e)
            # cov equals reported coverage
            assert cov == F(w1[f"membership_{tag}_in_C_C7"]["coverage"][v])
            # exact b_v <= w0*cov and w0<w(C7)
            assert vec[v] == w0 * cov
            assert vec[v] <= w0 * cov
        assert vec[v] >= 0
    J = [tuple(p) for p in w1["J_vertices_uv"]]
    assert len(set(J)) == len(J)
    # strong product adjacency: (u,v) ~ (u',v') iff (u==u' or u~u') and (v==v' or v~v') and not same
    def adj7(i, j):
        return (i - j) % 7 in (1, 6)
    for i, j in itertools.combinations(J, 2):
        same_u = i[0] == j[0]
        same_v = i[1] == j[1]
        adj = (same_u or adj7(i[0], j[0])) and (same_v or adj7(i[1], j[1]))
        assert not adj, ("J edge", i, j)
    total = sum(b[u] * c[v] for u, v in J)
    assert total == Fraction(40729, 40000) and total > 1

    # ---------------- Cbar7 <= C5 co-hom contravariance witness ----------------
    w2 = json.loads((HERE / "witness_cohom_Cbar7_C5.json").read_text(encoding="utf-8"))
    r = F(w2["w_C5_lower_bound"])
    assert w_gt(19, 53, r), "w(C5) > r failed"
    assert 19 ** 300 < 53 ** 223, "w(C5) < 1 failed"
    bc = [F(x) for x in w2["b_C5_fractions"]]
    assert len(bc) == 5 and all(x >= 0 for x in bc)
    edges5 = [tuple(sorted((i, (i + 1) % 5))) for i in range(5)]
    for mask in range(1 << 5):
        S = [i for i in range(5) if mask >> i & 1]
        if is_indep_set(S, edges5):
            assert sum(bc[v] for v in S) <= 1
    # D_w QSTAB^o: lambda on edge {0,1}=1 covers vertices0,1; b=r*coverage <= w*coverage since r<w
    assert bc[0] == r and bc[1] == r and all(bc[i] == 0 for i in (2, 3, 4))
    f = w2["f_C7_to_C5"]
    assert len(f) == 7
    C5_adj = lambda i, j: (i - j) % 5 in (1, 4)
    for i in range(7):
        u, v = i, (i + 1) % 7
        assert C5_adj(f[u], f[v]), ("f not hom", u, v)
    pull = [bc[f[v]] for v in range(7)]
    assert pull == [F(x) for x in w2["pullback_on_Cbar7"]]
    # {5,6} independent in Cbar7 (adjacent in C7 -> nonedge in complement)
    assert (5 - 6) % 7 in (1, 6)
    assert pull[5] + pull[6] == Fraction(979, 500) and pull[5] + pull[6] > 1
    print(json.dumps({
        "tensor_closure_witness_verified": True,
        "cohomomorphism_witness_verified": True,
        "C7xC7_exact_sum": str(total),
        "C7xC7_excess": str(total - 1),
        "Cbar7_le_C5_pullback_pair_sum": str(pull[5] + pull[6]),
        "details": "All Fraction and integer-power checks passed. For C7 bodies: lambda sums=1, b_v=w0*coverage_v with w(C7)>w0; all independent-set sums<=1. For cohom: b in C(C5) with r<w(C5)<1; f is a homomorphism C7->C5; pullback violates STAB(Cbar7)^o on {5,6}.",
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
