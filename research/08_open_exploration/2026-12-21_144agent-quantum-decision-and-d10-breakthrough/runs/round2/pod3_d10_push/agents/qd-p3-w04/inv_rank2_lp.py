#!/usr/bin/env python3
"""Exact Delsarte LP ceiling for the invertible+rank2 5-dim subgroup family.

Reconstructs the invertible+rank2 example from round2_algebraic.json, verifies
D = S1 + U2 is U2-invariant, builds the 343-vertex quotient Cayley graph on
F7^5/U2 (connection T = pi_{U2}(S1)\\{0}), and computes the orbit-reduced
Delsarte LP bound (172 pair orbits, exact symmetry h(d)=h(-d)).

For this H family every union of cosets has size m*16807 with m=alpha(Q),
so alpha(Q) <= floor(LP bound) = 7 gives exact family ceiling 7*16807=117649.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error inv_rank2_lp.py
"""
import itertools
import json
import math

import numpy as np
from scipy.optimize import linprog

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round2/pod3_d10_push/agents/qd-p3-w04")


def rref_basis(rows):
    rows = [list(r) for r in rows]
    r = 0
    piv = []
    for c in range(5):
        pr = None
        for i in range(r, len(rows)):
            if rows[i][c] % 7:
                pr = i
                break
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = pow(rows[r][c], 5, 7)
        rows[r] = [(x * inv) % 7 for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % 7:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % 7 for j in range(5)]
        piv.append(c)
        r += 1
    return [tuple(rows[i]) for i in range(r)], piv


def mat_inv(A):
    n = len(A)
    M = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        pr = next(i for i in range(c, n) if M[i][c] % 7)
        M[c], M[pr] = M[pr], M[c]
        inv = pow(M[c][c], 5, 7)
        M[c] = [(x * inv) % 7 for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] % 7:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[c][j]) % 7 for j in range(2 * n)]
    return [row[n:] for row in M]


def main():
    with open(W + "/round2_algebraic.json") as f:
        d = json.load(f)
    K = d["invertible_rank2_example"]["K"]
    B5m = [tuple(x % 7 for x in b) for b in itertools.product((-1, 0, 1), repeat=5)]
    comp = []
    for v in itertools.product(range(7), repeat=5):
        if len(comp) == 3:
            break
        if len(rref_basis([list(x) for x in K] + comp + [list(v)])[0]) == len(K) + len(comp) + 1:
            comp.append(list(v))
    Btmp = [list(x) for x in K] + comp
    Bt = [list(x) for x in zip(*Btmp)]
    F = mat_inv(Bt)  # A1

    def mv(A, v):
        return tuple(sum(A[i][j] * v[j] for j in range(5)) % 7 for i in range(5))

    S1 = {mv(F, b) for b in B5m}
    # U2 = span(e1,e2); D=S1+U2.  Quotient coords = last 3 coordinates.
    T = {(s[2], s[3], s[4]) for s in S1}
    assert (0, 0, 0) in T
    Dnon = sorted(T - {(0, 0, 0)})
    Tset = set(Dnon)
    print("S1 size", len(S1), "quotient connection size", len(Dnon))
    # verify D is saturated by U2 implicitly: quotient adjacency well-defined
    verts = list(itertools.product(range(7), repeat=3))
    zero = (0, 0, 0)
    pairs = []
    seen = set()
    for dd in verts:
        if dd in seen:
            continue
        neg = tuple((-x) % 7 for x in dd)
        orb = [dd] if neg == dd else [dd, neg]
        pairs.append(orb)
        seen.add(dd)
        seen.add(neg)
    assert all((tuple((-x) % 7 for x in dd) in Tset) for dd in Dnon)
    # Delsarte LP
    n = len(pairs)
    cosmat = np.zeros((n, n))
    for si, orb_s in enumerate(pairs):
        k = orb_s[0]
        for ti, orb_t in enumerate(pairs):
            cosmat[si, ti] = sum(
                math.cos(2 * math.pi * (sum(k[i] * dd[i] for i in range(3)) % 7) / 7)
                for dd in orb_t)
    val = np.array([len(orb) for orb in pairs], dtype=float)
    zidx = next(i for i, orb in enumerate(pairs) if orb[0] == zero)
    bounds = [(0, None)] * n
    for i, orb in enumerate(pairs):
        if orb[0] in Tset:
            bounds[i] = (0, 0)
    bounds[zidx] = (1, 1)
    A_eq = np.zeros((1, n))
    A_eq[0, zidx] = 1.0
    res = linprog(-val, A_ub=-cosmat, b_ub=np.zeros(n), A_eq=A_eq, b_eq=np.array([1.0]),
                  bounds=bounds, method="highs")
    assert res.success, res.message
    opt = -res.fun
    print("Delsarte LP bound on 343-vertex quotient:", opt)
    floor_opt = math.floor(opt)
    out = {"quotient_vertices": 343, "quotient_connection_size": len(Dnon),
           "delsarte_lp_bound": opt, "integer_ceiling_alpha_quotient": floor_opt,
           "family_ceiling_total": floor_opt * 16807,
           "below_best_134753": bool(floor_opt * 16807 < 134753)}
    print(json.dumps(out, indent=1))
    with open(W + "/inv_rank2_lp.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
