#!/usr/bin/env python3
"""Exact alpha(C_5 ⊠ (C_7^c)^3) in {19, 20} via the half-graph odd-cycle criterion.

alpha((C_7^c)^3) = 8 (CP-SAT OPTIMAL).  An independent set of size 20 in C_5 ⊠ H (H=(C_7^c)^3) has
C_5-slices A_0..A_4 ⊂ H with |A_i| + |A_{i+1}| <= 8 and sum 20, hence |A_i| = 4 for all i and every
A_i ∪ A_{i+1} is a maximum (8-)independent set of H (disjoint union).  Slices at C_5-distance 2 are
unconstrained.  So alpha = 20 iff the half-graph (nodes: 4-subsets of 8-ISs; edges: A–B iff A ⊔ B is an
8-IS) contains a closed walk of length 5, i.e. (no triangles: A∪B∪C would be a 12-IS) a 5-cycle.
"""
import sys, json, time
from itertools import product, combinations

N = 343
coords = list(product(range(7), repeat=3))
idx = {p: i for i, p in enumerate(coords)}
CONF = {0, 2, 3, 4, 5}  # equal or adjacent in C_7^c: diff mod 7
NB = [0] * N
for p in coords:
    m = 0
    for q in coords:
        if all((a - b) % 7 in CONF for a, b in zip(p, q)):
            m |= 1 << idx[q]
    NB[idx[p]] = m


def enum_IS_containing0(k):
    out = []
    def rec(cur, cand, last):
        if len(cur) == k:
            out.append(tuple(cur)); return
        need = k - len(cur)
        c = cand >> (last + 1) << (last + 1)
        if bin(c).count('1') < need:
            return
        while c:
            v = (c & -c).bit_length() - 1
            c &= c - 1
            if bin(c).count('1') + 1 < need:
                return
            rec(cur + [v], cand & ~NB[v], v)
    rec([0], ((1 << N) - 1) & ~NB[0], 0)
    return out


def translate(S, t):
    return tuple(sorted(idx[tuple((coords[v][i] + t[i]) % 7 for i in range(3))] for v in S))


def is_indep(S):
    for i, a in enumerate(S):
        for b in S[i + 1:]:
            if NB[a] >> b & 1:
                return False
    return True


def main():
    t0 = time.time()
    base = enum_IS_containing0(8)
    allIS = set()
    for S in base:
        for t in product(range(7), repeat=3):
            allIS.add(translate(S, t))
    allIS = sorted(allIS)
    assert all(is_indep(S) for S in allIS[:2000])
    # sanity: no 9-IS containing 0
    nine = enum_IS_containing0(9)
    # half-graph
    adj = {}
    for S in allIS:
        Sset = S
        for A in combinations(Sset, 4):
            B = tuple(x for x in Sset if x not in A)
            adj.setdefault(A, set()).add(B)
    nodes = len(adj); edges = sum(len(v) for v in adj.values()) // 2
    # triangles impossible; search 5-cycles: A - B - C - D - E - A
    found = None
    for A, NA in adj.items():
        NA = list(NA)
        for i in range(len(NA)):
            B = NA[i]
            NB_ = adj[B]
            for j in range(i + 1, len(NA)):
                E = NA[j]
                NE = adj[E]
                for C in NB_:
                    if C == A:
                        continue
                    inter = adj[C] & NE
                    inter.discard(A)
                    if inter:
                        found = (A, B, C, next(iter(inter)), E); break
                if found: break
            if found: break
        if found: break
    res = {"alpha_H3": 8, "n_8IS_containing_0": len(base), "n_8IS_total": len(allIS), "n_9IS_containing_0": len(nine),
           "half_nodes": nodes, "half_edges": edges, "five_cycle": [list(x) for x in found] if found else None,
           "alpha_C5_x_H3": 20 if found else "<= 19 (hence = 19 with Wedge C witness)", "secs": round(time.time() - t0, 1)}
    print(json.dumps(res), flush=True)


if __name__ == '__main__':
    main()
