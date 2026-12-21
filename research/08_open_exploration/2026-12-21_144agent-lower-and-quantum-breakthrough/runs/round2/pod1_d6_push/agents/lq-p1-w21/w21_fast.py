"""Fast adjacency-free greedy independent set in quotient Cayley graphs.

Candidates live in F7^r (encoded base-7 as 0..7^r-1).  D is a numpy array of
nonzero connection vectors (shape |D| x r, int16).  Greedy: scan a random
permutation, when an unblocked vertex is found, select it and block all its
neighbours v + d (d in D) plus itself.
"""
from __future__ import annotations

import numpy as np

_VERTS = {}
_POW = {}


def get_verts(r):
    if r not in _VERTS:
        n = 7 ** r
        arr = np.zeros((n, r), dtype=np.int16)
        for v in range(n):
            x = v
            for i in range(r - 1, -1, -1):
                arr[v, i] = x % 7
                x //= 7
        _VERTS[r] = arr
        _POW[r] = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    return _VERTS[r], _POW[r]


def darr_of(D, r):
    if len(D) == 0:
        return np.zeros((0, r), dtype=np.int16)
    return np.array(sorted(D), dtype=np.int16)


def fast_greedy(Darr, r, rng):
    verts, pow7 = get_verts(r)
    n = len(verts)
    blocked = np.zeros(n, dtype=bool)
    order = rng.permutation(n)
    sel = []
    for vi in order:
        v = int(vi)
        if blocked[v]:
            continue
        sel.append(v)
        blocked[v] = True
        if len(Darr):
            nb = (verts[v] + Darr) % 7
            codes = nb.astype(np.int64) @ pow7
            blocked[codes] = True
    return sel


def fast_greedy_restarts(Darr, r, rng, restarts=5):
    best = []
    for _ in range(restarts):
        s = fast_greedy(Darr, r, rng)
        if len(s) > len(best):
            best = s
    return best
