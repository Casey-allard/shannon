#!/usr/bin/env python3
"""Q_H graph and basic utilities (own reconstruction from the definition)."""
import itertools
import numpy as np

P = 7


def S_H():
    S = set()
    for x1, x2, x3 in itertools.product((-1, 0, 1), repeat=3):
        if (x1, x2, x3) == (0, 0, 0):
            continue
        S.add(((x2 - 2 * x1) % P, (x3 - 3 * x1) % P))
    return S


def vertices():
    return [(a, b) for a in range(P) for b in range(P)]


def adj_Q():
    V = vertices()
    idx = {v: i for i, v in enumerate(V)}
    S = S_H()
    A = np.zeros((49, 49), dtype=int)
    for i, u in enumerate(V):
        for d in S:
            v = ((u[0] + d[0]) % P, (u[1] + d[1]) % P)
            j = idx[v]
            A[i, j] = 1
    return V, A


def gl2_group():
    S = S_H()
    mats = []
    for a, b, c, d in itertools.product(range(P), repeat=4):
        if (a * d - b * c) % P == 0:
            continue
        img = {((a * x + b * y) % P, (c * x + d * y) % P) for x, y in S}
        if img == S:
            mats.append((a, b, c, d))
    return mats


def apply_mat(M, v):
    a, b, c, d = M
    return ((a * v[0] + b * v[1]) % P, (c * v[0] + d * v[1]) % P)


def character_spectrum(A=None):
    """Eigenvalues of Q as character sums; grouped with multiplicity."""
    if A is None:
        _, A = adj_Q()
    S = S_H()
    vals = []
    for k in vertices():
        lam = sum(np.cos(2 * np.pi * ((k[0] * d[0] + k[1] * d[1]) % P) / P) for d in S)
        vals.append(round(lam, 10))
    # group values by tolerance
    grouped = []
    for lam in vals:
        found = False
        for g in grouped:
            if abs(g[0] - lam) < 1e-7:
                g[1] += 1
                found = True
                break
        if not found:
            grouped.append([lam, 1])
    grouped.sort(key=lambda g: -g[0])
    return grouped
