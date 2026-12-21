#!/usr/bin/env python3
"""Q = Q_H, normal Cayley graph on Z7^2 from the quotient H=<(1,2,3)> of C7^3.

S_H = pi({-1,0,1}^3 \\ {0}),  pi(x1,x2,x3) = (x2-2*x1 mod 7, x3-3*x1 mod 7).
49 vertices, 637 edges, 26-regular.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix


def build_Q():
    pts = []
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                a = (x2 - 2 * x1) % 7
                b = (x3 - 3 * x1) % 7
                S.add((a, b))
                pts.append(((x1, x2, x3), (a, b)))
    S = sorted(S)
    n = 49
    A = np.zeros((n, n), dtype=int)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    A[u, v] = 1
    return A, S, pts


def verify_Q(A, S):
    n = A.shape[0]
    assert n == 49
    assert len(S) == 26
    assert (0, 0) not in S
    assert np.all(A.sum(axis=1) == 26)
    assert int(A.sum() // 2) == 637
    # symmetry of S
    for a, b in S:
        assert ((-a) % 7, (-b) % 7) in S
    # connected: BFS
    seen = {0}
    st = [0]
    while st:
        u = st.pop()
        for v in np.flatnonzero(A[u]):
            if int(v) not in seen:
                seen.add(int(v))
                st.append(int(v))
    assert len(seen) == 49
    # multipliers a in Z7* preserving S (diagonal scalings)
    mults = []
    for a in range(1, 7):
        if all(((a * da) % 7, (a * db) % 7) in S for da, db in S):
            mults.append(a)
    return {"edges": int(A.sum() // 2), "degree": 26, "connected": True, "S": S, "S_size": len(S), "multipliers": mults}


def alpha_milp(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    M = lil_matrix((m, n), dtype=float)
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix(M), -np.inf, np.ones(m)),
    )
    return {
        "value": None if res.fun is None else int(round(-res.fun)),
        "status": int(res.status),
        "witness_size": None if res.x is None else int(np.sum(res.x > 0.5)),
    }


def alpha_bruteforce(A):
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    best = [0]

    def rec(P, cur):
        if P == 0:
            best[0] = max(best[0], cur)
            return
        if cur + P.bit_count() <= best[0]:
            return
        q = P
        v = -1
        bestd = -1
        while q:
            lsb = q & -q
            i = lsb.bit_length() - 1
            q ^= lsb
            d = (adj[i] & P).bit_count()
            if d > bestd:
                bestd = d
                v = i
        rec(P & ~(1 << v) & ~adj[v], cur + 1)
        rec(P & ~(1 << v), cur)

    rec((1 << n) - 1, 0)
    return best[0]
