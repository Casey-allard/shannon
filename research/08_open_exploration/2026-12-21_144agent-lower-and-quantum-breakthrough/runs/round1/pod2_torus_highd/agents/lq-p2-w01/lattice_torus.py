#!/usr/bin/env python3
"""Exact integer utilities for lattice packings on the continuous torus
(R/(7/2)Z)^d.

Formulation (see campaign TARGETS.md / assignment):
  B : d x d integer matrix, M = |det B|.
  C = det(B) * B^{-1} (integer, adjugate with sign so that B C = det(B) I).
  R = { C z mod M : z in Z^d } = ker(B mod M) is a subgroup of (Z/MZ)^d of
  order M.  The lattice packing is
        x(r) = (7/2) * r / M,   r in R
  (equivalently y = r/M in (R/Z)^d).  It is conflict-free iff for every
  nonzero r in R:
        7 * max_i min(r_i, M - r_i) >= 2 M.
  Equivalently the lattice L = B^{-1} Z^d contains Z^d and every
  v in L minus Z^d has max_i dist(v_i, Z) >= 2/7.

All functions here use exact Python integers / Fractions only.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import permutations
import sys
from pathlib import Path

import numpy as np

CAMP = Path(__file__).resolve().parents[4]  # campaign root
TOOLS = CAMP / "runs/round1/pod2_torus_highd/tools"


# ---------------------------------------------------------------- determinants
def det_int(B):
    """Exact integer determinant by fraction-free Bareiss elimination."""
    n = len(B)
    A = [list(map(int, row)) for row in B]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


_PERMS = {n: list(permutations(range(n))) for n in range(1, 7)}


def det_small(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    if n == 3:
        a, b, c = M[0]
        d, e, f = M[1]
        g, h, i = M[2]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    s = 0
    perms = _PERMS[n]
    for p in perms:
        # sign of permutation
        inv = 0
        for a in range(n):
            pa = p[a]
            for b in range(a + 1, n):
                if p[b] < pa:
                    inv += 1
        term = 1
        for r in range(n):
            term *= M[r][p[r]]
        s += -term if inv & 1 else term
    return s


def adjugate(B):
    """Return C with B C = det(B) I (so C = det(B) B^{-1}); exact ints."""
    n = len(B)
    d = det_int(B)
    if d == 0:
        raise ValueError("singular matrix")
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            # cofactor (j,i): remove row j, col i
            minor = [[B[r][c] for c in range(n) if c != i] for r in range(n) if r != j]
            cof = det_small(minor)
            if (i + j) & 1:
                cof = -cof
            C[i][j] = cof
    return C


# ------------------------------------------------------- exact packing check
def subgroup_R(B):
    """R = ker(B mod M) = im(C mod M), returned as list of d-tuples.  |R| = M."""
    n = len(B)
    d = det_int(B)
    M = abs(d)
    C = adjugate(B)
    if d < 0:
        C = [[-x for x in row] for row in C]
    gens = [tuple(C[i][j] % M for i in range(n)) for j in range(n)]
    gens = [g for g in gens if any(g)]
    zero = (0,) * n
    seen = {zero: 0}
    q = [zero]
    h = 0
    while h < len(q):
        cur = q[h]
        h += 1
        for g in gens:
            nxt = tuple((cur[i] + g[i]) % M for i in range(n))
            if nxt not in seen:
                seen[nxt] = len(q)
                q.append(nxt)
    assert len(q) == M, f"image size {len(q)} != M {M}"
    return q, M


def score_from_R(R, M, n):
    """Return (t, arg) where t = min_{0 != r in R} max_i cyc_M(r_i).
    Exact condition for a valid packing: 7*t >= 2*M."""
    t = None
    arg = None
    half = M // 2
    for r in R:
        if not any(r):
            continue
        best = 0
        for x in r:
            y = x if x <= M - x else M - x
            if y > best:
                best = y
        if t is None or best < t:
            t = best
            arg = r
    return t, arg


def eval_B(B):
    """Exact evaluation. Returns dict or None if singular."""
    d = det_int(B)
    if d == 0:
        return None
    M = abs(d)
    R, M2 = subgroup_R(B)
    assert M2 == M
    t, arg = score_from_R(R, M, len(B))
    ok = (M == 1) or (7 * t >= 2 * M)
    return {"M": M, "det": d, "t": t, "ok": ok,
            "rmin_x_units": Fraction(7 * t, M) if t is not None else None,  # period-7 coords
            "short_r": arg,
            "B": [list(map(int, row)) for row in B]}


def torus_points_from_B(B):
    """Exact witness points x(r) = 7*r/(2M) as Fraction strings in [0,7/2)."""
    R, M = subgroup_R(B)
    pts = []
    for r in R:
        pts.append([str(Fraction(7 * x, 2 * M)) for x in r])
    return pts, M


def lattice_rmin_fast(B, M=None):
    """Float score 7*t/M for quick screening; exact t computed by integer ops.
    Returns rmin (float) or None."""
    if M is None:
        d = det_int(B)
        if d == 0:
            return None
        M = abs(d)
    R, _ = subgroup_R(B)
    t, _ = score_from_R(R, M, len(B))
    return 7.0 * t / M if t is not None else 0.0


if __name__ == "__main__":
    # tiny self-test: B = 7 I_2 gives M=49? use simple d=2 examples
    import json
    tests = [
        [[2, 0], [0, 2]],           # M=4: squares of side 1/2 in y; sep 1/2 <2/7? no 0.5>=0.2857 ok
        [[4, 0], [0, 3]],           # M=12 product: y grid 1/4,1/3 sep 1/4<2/7 -> fails
        [[4, 2], [1, 3]],           # det 10
        [[7, 0], [0, 7]],           # M=49: sep 1/7 <2/7 fails
        [[3, 0], [0, 3]],           # M=9: sep 1/3>=2/7 ok
        [[2, 0], [0, 2]],
    ]
    for B in tests:
        print(B, eval_B(B))
