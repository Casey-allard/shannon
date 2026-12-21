#!/usr/bin/env python3
"""Cutting-plane kill search for looped-hom monomials.

Generates all unlabeled graphs on 6 vertices (plus all <=5), computes q_T exactly,
then repeatedly solves integer monomial feasibility with gate + validity
constraints and looks for a violating graph on larger n to add.
"""
from __future__ import annotations
import math, pickle, random, itertools
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import search_monomials as sm

HERE = Path(__file__).resolve().parent

def unlabeled_n6():
    """All 156 unlabeled graphs on 6 vertices, via numpy over all 32768 labeled."""
    n = 6
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    idx = {p: k for k, p in enumerate(pairs)}
    perms = list(itertools.permutations(range(n)))
    codes = np.arange(1 << 15, dtype=np.uint32)
    best = np.full(1 << 15, np.iinfo(np.uint32).max, dtype=np.uint32)
    for perm in perms:
        # old vertex i -> new vertex perm[i]; edge (i,j) -> sorted(perm[i],perm[j])
        bit_from = np.zeros(15, dtype=np.uint32)
        for k, (i, j) in enumerate(pairs):
            a, b = perm[i], perm[j]
            if a > b:
                a, b = b, a
            bit_from[k] = 1 << idx[(a, b)]
        out = np.zeros_like(codes)
        for k in range(15):
            out |= ((codes >> k) & 1) * bit_from[k]
        np.minimum(best, out, out=best)
    uniq = np.unique(best)
    assert len(uniq) == 156, len(uniq)
    reps = {}
    for code in range(1 << 15):
        c = int(best[code])
        if c not in reps:
            reps[c] = code
    graphs = []
    for c in uniq:
        code = reps[int(c)]
        masks = [0] * n
        for k, (i, j) in enumerate(pairs):
            if (code >> k) & 1:
                masks[i] |= 1 << j
                masks[j] |= 1 << i
        graphs.append(tuple(masks))
    # canonical key for convenience
    return graphs

def main():
    G = sm.all_unlabeled_up_to(5)
    g6 = unlabeled_n6()
    conn = {c: m for c, m in G.items() if sm.is_connected(m) and c[0] >= 2}
    Ts = sorted(conn.keys(), key=lambda c: (c[0], c[1]))
    Tm = [conn[c] for c in Ts]
    nT = len(Ts)
    with open(HERE / "q_cache.pkl", "rb") as f:
        data = pickle.load(f)
    qgate = data["qgate"]
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

    # collect test set: all <=5 + all n=6
    tests = {}
    for c, m in G.items():
        tests[("u5", c)] = m
    for i, m in enumerate(g6):
        tests[("u6", i)] = m
    print("test graphs:", len(tests))

    cache = HERE / "q_tests.pkl"
    if cache.exists():
        with open(cache, "rb") as f:
            qtest = pickle.load(f)
    else:
        qtest = {}
        for key, m in tests.items():
            n = len(m)
            qtest[key] = (n, sm.alpha_exact(m), [Fraction(sm.hom_count(Tm[t], m, loops=True), n) for t in range(nT)])
        with open(cache, "wb") as f:
            pickle.dump(qtest, f)
        print("computed qtest", len(qtest))

    # build base gate rows
    def logs(qs):
        return np.array([math.log(float(x)) for x in qs])
    r5 = logs(qgate["C5"])
    r7 = logs(qgate["C7"])
    rb = logs(qgate["Cbar7"])
    base = [
        (r5, math.log(math.sqrt(5) / 5), np.inf),
        (r7, math.log(math.sqrt(10) / 7), math.log(theta / 7) - 1e-10),
        (rb, math.log(1 / theta) + 1e-10, np.inf),
        (r7 + rb, -math.log(7), np.inf),
    ]
    # all validity rows from test set
    for key, (n, a, qs) in qtest.items():
        base.append((logs(qs), math.log(a / n), np.inf))
    A = np.array([r for r, _, _ in base])
    lo = np.array([l for _, l, _ in base])
    hi = np.array([u for _, _, u in base])
    print("constraint shape", A.shape)
    for B in (1, 2, 3, 4, 6):
        res = milp(c=np.zeros(nT), integrality=np.ones(nT), bounds=Bounds(-B, B),
                   constraints=LinearConstraint(A, lo, hi), options={"time_limit": 60})
        print("B", B, "status", res.status, res.message)
        if res.x is not None:
            b = np.round(res.x).astype(int)
            nz = [(Ts[t], int(b[t])) for t in range(nT) if b[t]]
            print("FEASIBLE nz:", nz)
            # verify exact margins on tests
            worst = []
            for key, (n, a, qs) in qtest.items():
                val = Fraction(n)
                for t in range(nT):
                    if b[t]:
                        val *= qs[t] ** int(b[t])
                worst.append((float(val) - a, key, a, float(val)))
            worst.sort()
            print("worst:", worst[:8])
            break

if __name__ == "__main__":
    main()
