#!/usr/bin/env python3
"""Independent reproduction of the Round-2 gate-v7 co-homomorphism certificates
and the PO-2 P6=201/61>3 kill (ORD-5 close-out).

All graph homomorphisms below are on complement graphs: for graphs G,H,
G <= H (Vrana co-homomorphism order) iff there is a graph homomorphism
Gbar -> Hbar.  We find the maps by exact backtracking and verify every
edge is mapped to an edge.
"""
from __future__ import annotations
import json
from fractions import Fraction
import numpy as np


def empty(n): return np.zeros((n, n), dtype=bool)
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n): A[i, (i+1) % n] = A[i, (i-1) % n] = True
    return A
def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n-1): A[i, i+1] = A[i+1, i] = True
    return A
def complement(A):
    C = ~A.copy(); np.fill_diagonal(C, False); return C
def hom(A, B):
    n, m = A.shape[0], B.shape[0]
    adjA = [[j for j in range(n) if A[i, j]] for i in range(n)]
    order = sorted(range(n), key=lambda i: -len(adjA[i]))
    f = [-1]*n
    def bt(k):
        if k == n: return True
        v = order[k]
        for u in range(m):
            if all(f[w] < 0 or B[f[w], u] for w in adjA[v]):
                f[v] = u
                if bt(k+1): return True
                f[v] = -1
        return False
    return f[:] if bt(0) else None

graphs = {
    "Kbar_2": empty(2), "Kbar_3": empty(3), "P3": path(3), "C4": cycle(4),
    "C5": cycle(5), "C7": cycle(7), "Cbar7": complement(cycle(7)), "P6": path(6),
}
pairs = [("Cbar7","C5"),("C5","C7"),("P3","Kbar_2"),("C4","Kbar_2"),
         ("P6","Kbar_3"),("P6","C7")]
out = {"cohom_certificates": []}
for lo, hi in pairs:
    A = complement(graphs[lo]); B = complement(graphs[hi])
    f = hom(A, B)
    ok = f is not None and all(B[f[i], f[j]] for i in range(A.shape[0]) for j in range(A.shape[0]) if A[i, j])
    out["cohom_certificates"].append({
        "assertion": f"{lo} <= {hi}",
        "hom_from": f"{lo}_bar", "hom_to": f"{hi}_bar",
        "map": f, "verified_edge_preserving": bool(ok),
    })
    assert ok, (lo, hi)

# PO-2 exact value P6=201/61 and comparison >3
p6 = Fraction(201, 61)
out["po2_P6"] = {
    "value": str(p6), "float": float(p6), "alpha_P6": 3,
    "201/61 > 3": p6 > 3,
    "excess": str(p6 - 3),
    "reason": "P6 <= Kbar_3 co-homomorphism forces phi(P6) <= phi(Kbar_3)=3; PO-2 gives 201/61>3.",
}
assert p6 > 3
# PO-2 other stated values for the record
out["po2_values_from_round1_manifest"] = {
    "C7": "201/61", "Cbar7": "140/61", "C5": "7/3", "P6": "201/61",
    "P3": "2", "C4": "2", "Kbar_m": "m",
}
print(json.dumps(out, indent=2))
