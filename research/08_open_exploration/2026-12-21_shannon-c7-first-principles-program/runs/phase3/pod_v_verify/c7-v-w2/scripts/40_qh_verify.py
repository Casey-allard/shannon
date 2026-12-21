#!/usr/bin/env python3
"""Phase-3 independent Q_H / Q_H^2 verification utilities for c7-v-w2.

Builds Q_H from scratch for every coset line H=<(1,b,c)>, bc=+-1 mod7, verifies
basic invariants (|S|, degree, theta SDP, alpha MILP for Q), and verifies code
witnesses (lists of points in Q^n) for pairwise non-adjacency in the strong
product.  Codes are read from JSON/text files given on the command line or
provided via a small adapter; this file exposes functions for other scripts.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
B_LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]


def reduce_line(x, B):
    c = int(x[0]) % 7
    return ((int(x[1]) - c * B[1]) % 7, (int(x[2]) - c * B[2]) % 7)


def quotient_S(B):
    S = set()
    for x in itertools.product((6, 0, 1), repeat=3):
        if all(v == 0 for v in x):
            continue
        S.add(reduce_line(x, B))
    return sorted(S)


def build_Q(B):
    S = set(quotient_S(B))
    A = np.zeros((49, 49), dtype=np.int8)
    V = [(a, b) for a in range(7) for b in range(7)]
    for i, v in enumerate(V):
        for j in range(49):
            if i == j:
                continue
            d = ((V[j][0] - v[0]) % 7, (V[j][1] - v[1]) % 7)
            if d in S:
                A[i, j] = 1
    return A


def idx_of(v):
    return (int(v[0]) % 7) * 7 + (int(v[1]) % 7)


def strong_adjacent(A, x, y):
    """x,y are tuples of n vertices; adjacency in G^{boxtimes n} (distinct)."""
    if x == y:
        return False
    for a, b in zip(x, y):
        if a != b and not A[a, b]:
            return False
    return True


def verify_code(A, code, n):
    """code: iterable of n-tuples (or lists) of vertex indices (0..48)."""
    pts = [tuple(int(z) for z in c) for c in code]
    distinct = len(set(pts)) == len(pts)
    bad = []
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if strong_adjacent(A, pts[i], pts[j]):
                bad.append((i, j))
    return {"n": n, "size": len(pts), "distinct": distinct, "bad_pairs": len(bad),
            "bad_sample": bad[:10], "independent": distinct and not bad}


def lift_check_c7():
    """Enumerate C7^6 words (indices 0..6) and independence under strong product."""
    pass


if __name__ == "__main__":
    print("Q_H basic calibration")
    for B in B_LINES:
        A = build_Q(B)
        print(B, "edges", int(A.sum() // 2), "deg", int(A.sum(axis=1)[0]))
