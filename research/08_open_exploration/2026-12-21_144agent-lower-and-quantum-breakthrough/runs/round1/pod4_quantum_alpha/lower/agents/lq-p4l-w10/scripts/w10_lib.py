#!/usr/bin/env python3
"""W10 shared library: C7 (strong) C7 graph, Aut(G)/D4 orbit data, Fourier/orbital
algebra, and small deterministic helpers.

All conventions match lower/common/c7sq.py:
  V = Z_7^2, u ~ v (confusable, closed neighbourhood) iff both cyclic coordinate
  differences are in {-1,0,1}.  M is the 0/1 confusability mask, 49*9=441 ones.
  G = C7 (strong) C7 has 49 vertices, 196 edges, degree 8, max clique 4.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

N = 7
NV = N * N
VERT = [(i, j) for i in range(N) for j in range(N)]
VIDX = {v: k for k, v in enumerate(VERT)}


def cyc(a):
    """Signed representative in {-3,...,3}."""
    a %= 7
    return a if a <= 3 else a - 7


def orbit_class(d):
    """D4 orbit label of a difference vector d=(a,b): sorted (|a|,|b|) with
    absolute cyclic values 0..3."""
    return tuple(sorted((abs(cyc(d[0])), abs(cyc(d[1])))))


ORBIT_LABELS = sorted({orbit_class((a, b)) for a in range(7) for b in range(7)})
# ordered list; the 10 classes
ORBIT_LABELS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
OIDX = {lab: i for i, lab in enumerate(ORBIT_LABELS)}
assert len(ORBIT_LABELS) == 10

ORBIT_VECS = [[(a, b) for a in range(7) for b in range(7) if orbit_class((a, b)) == lab]
              for lab in ORBIT_LABELS]
ORBIT_SIZES = [len(x) for x in ORBIT_VECS]
assert sum(ORBIT_SIZES) == 49
CONF_CLASSES = [(0, 0), (0, 1), (1, 1)]  # differences with both |coords| <= 1


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


def diff_class(u, v):
    return orbit_class((VERT[u][0] - VERT[v][0], VERT[u][1] - VERT[v][1]))


def build_mask():
    M = np.zeros((NV, NV), dtype=float)
    for u in range(NV):
        for v in range(NV):
            if confusable(VERT[u], VERT[v]):
                M[u, v] = 1.0
    return M


M = build_mask()
assert (M == M.T).all() and int(M.sum()) == NV * 9
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196
# sorted edge starting at vertex 0, useful as a canonical 4-clique
CLIQUE0 = [VIDX[(a, b)] for a in (0, 1) for b in (0, 1)]  # 2x2 block at origin


def orbital_matrices():
    """A_r[u,v] = 1 iff u-v in orbit r.  A_r is a real symmetric circulant."""
    A = []
    for vecs in ORBIT_VECS:
        mat = np.zeros((NV, NV), dtype=float)
        for u in range(NV):
            x, y = VERT[u]
            for dx, dy in vecs:
                mat[u, VIDX[((x + dx) % 7, (y + dy) % 7)]] = 1.0
        A.append(mat)
    return A


# characters of Z_7^2 and the 10x10 Fourier eigenvalue table S[r, k_orbit] with
# A_r eigenvalue on character k equal to sum_{d in O_r} omega^{k.d}.
def character_table():
    omega = np.exp(2j * math.pi / 7.0)
    # representatives of D4-orbits of characters (k1,k2) in Z7^2
    reps = []
    for lab in ORBIT_LABELS:
        a, b = lab
        reps.append((a % 7, b % 7))
    S = np.zeros((10, 10))
    for r, vecs in enumerate(ORBIT_VECS):
        for ki, (p, q) in enumerate(reps):
            val = sum(omega ** ((p * dx + q * dy) % 7) for dx, dy in vecs)
            S[r, ki] = float(np.real(val))
            assert abs(np.imag(val)) < 1e-10
    return S  # S[r,k]; eigenvalue of A_r on character orbit k


S_TABLE = character_table()
# The mask M = sum of orbitals with confusable difference classes.
_MASK_ORBITS = [OIDX[c] for c in CONF_CLASSES]
assert np.allclose(sum(orbital_matrices()[r] for r in _MASK_ORBITS), M)

# Sanity: eigenvalue of M on character orbit k = sum_r S[r,k]
M_EIG_BY_ORBIT = np.array([sum(S_TABLE[r, k] for r in _MASK_ORBITS) for k in range(10)])


def d4_permutations():
    """The stabilizer of (0,0) in Aut(G): signed coordinate swaps (order 8)."""
    perms = []
    for swap in (False, True):
        for s1 in (1, -1):
            for s2 in (1, -1):
                p = []
                for (x, y) in VERT:
                    if swap:
                        x, y = y, x
                    p.append(VIDX[((s1 * x) % 7, (s2 * y) % 7)])
                perms.append(tuple(p))
    # deduplicate
    out = []
    for p in perms:
        if p not in out:
            out.append(p)
    assert len(out) == 8
    return out


D4_PERMS = d4_permutations()


def permute_matrix(A, p):
    """(P A P^T)[u,v] = A[p(u), p(v)] with p a permutation list."""
    p = np.asarray(p)
    return A[np.ix_(p, p)]


def dump_json(path, obj):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=False, default=_json_default)
        fh.write("\n")


def _json_default(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.complexfloating, complex)):
        return [float(o.real), float(o.imag)]
    raise TypeError("not JSON serialisable: %r" % type(o))


def relpath(*parts):
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), *parts)


def outputs_dir():
    d = relpath("outputs")
    os.makedirs(d, exist_ok=True)
    return d


def scripts_dir():
    return os.path.dirname(os.path.abspath(__file__))
