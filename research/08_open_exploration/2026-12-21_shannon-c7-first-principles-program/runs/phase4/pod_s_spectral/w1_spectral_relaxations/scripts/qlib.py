"""qlib.py -- Q_H = Q_{<(1,2,3)>} construction and translation-scheme helpers.

Q_H: vertices Z7^2 (49), connection set S_H = pi({-1,0,1}^3 minus {0}),
pi(x1,x2,x3)=(x2-2x1, x3-3x1) mod 7.  This is the normal Cayley graph used in
Phase 2/3 (49 vertices, 637 edges, 26-regular).  We reconstruct it independently
with the same quotient formula as qh_common.py (B=(1,2,3)).
"""
from __future__ import annotations

import itertools

import numpy as np

P = 7
B = (1, 2, 3)  # <(1,2,3)>


def reduce_line(x, B=B):
    c = x[0] % P
    return ((x[1] - c * B[1]) % P, (x[2] - c * B[2]) % P)


def connection_set(B=B):
    D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]
    s = {reduce_line(x, B) for x in D3}
    return s


def build_Q():
    verts = list(itertools.product(range(P), repeat=2))
    idx = {v: i for i, v in enumerate(verts)}
    S = connection_set()
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i, u in enumerate(verts):
        for d in S:
            v = ((u[0] + d[0]) % P, (u[1] + d[1]) % P)
            j = idx[v]
            A[i, j] = 1
    return verts, A, S


def translate_coords(U, t):
    return tuple(sorted(((x + t[0]) % P, (y + t[1]) % P) for (x, y) in U))


def canon_translate_coords(U):
    return min(translate_coords(U, t) for t in itertools.product(range(P), repeat=2))


def independent_sets_by_k(A, maxk=4, verts=None):
    """Enumerate independent subsets of vertex indices (k<=maxk) with translation orbits."""
    n = A.shape[0]
    if verts is None:
        verts = list(itertools.product(range(P), repeat=2))
    orbit_id = {}
    reps = {}
    by_k = {}
    for k in range(1, maxk + 1):
        ids = []
        for U in itertools.combinations(range(n), k):
            ok = True
            for a in range(k):
                for b in range(a + 1, k):
                    if A[U[a], U[b]]:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            Uc = tuple(verts[i] for i in U)
            canon = canon_translate_coords(Uc)
            if canon not in orbit_id:
                orbit_id[canon] = len(orbit_id)
                reps[canon] = tuple(verts.index(c) for c in canon)
            ids.append(orbit_id[canon])
        by_k[k] = ids
    return orbit_id, reps, by_k


def translate_indices(U, t, verts, idx):
    return tuple(sorted(idx[((verts[u][0] + t[0]) % P, (verts[u][1] + t[1]) % P)] for u in U))
