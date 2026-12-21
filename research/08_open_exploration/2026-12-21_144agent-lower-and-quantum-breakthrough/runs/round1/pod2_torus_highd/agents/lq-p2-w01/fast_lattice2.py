#!/usr/bin/env python3
"""Faster exact evaluator for d=5 integer lattice bases (unrolled 4x4 dets +
numpy subgroup closure).  Integer arithmetic only; M <= 525 fits int64."""
from __future__ import annotations
from math import gcd
import numpy as np


def det4(m):
    a, b, c, d = m[0]
    e, f, g, h = m[1]
    i, j, k, l = m[2]
    n, o, p, q = m[3]
    m0 = f * (k * q - l * p) - g * (j * q - l * o) + h * (j * p - k * o)
    m1 = e * (k * q - l * p) - g * (i * q - l * n) + h * (i * p - k * n)
    m2 = e * (j * q - l * o) - f * (i * q - l * n) + h * (i * o - j * n)
    m3 = e * (j * p - k * o) - f * (i * p - k * n) + g * (i * o - j * n)
    return a * m0 - b * m1 + c * m2 - d * m3


def adj_det5(B):
    """Return (C, det) with B C = det I for 5x5 integer B.  No division."""
    det = 0
    for j in range(5):
        minor = [[B[r][c] for c in range(5) if c != j] for r in range(1, 5)]
        v = det4(minor)
        if j & 1:
            det -= B[0][j] * v
        else:
            det += B[0][j] * v
    if det == 0:
        return None, 0
    C = [[0] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            minor = [[B[r][c] for c in range(5) if c != i] for r in range(5) if r != j]
            cof = det4(minor)
            if (i + j) & 1:
                cof = -cof
            C[i][j] = cof
    return C, det


def eval5(B):
    """Exact score for a 5x5 integer matrix.  Returns dict or None (singular)."""
    C, det = adj_det5(B)
    if C is None:
        return None
    if det < 0:
        C = [[-x for x in row] for row in C]
    M = abs(det)
    if M == 1:
        return {"M": 1, "det": det, "t": 0, "ok": True, "rmin7": 0.0}
    gens = [np.array([C[i][j] % M for i in range(5)], dtype=np.int64) for j in range(5)]
    R = np.zeros((1, 5), dtype=np.int64)
    pw = np.array([1, M, M * M, M * M * M, M ** 4], dtype=np.int64)
    for g in gens:
        if not g.any():
            continue
        if int(g @ pw) in set((R @ pw).tolist()):
            continue
        gg = M
        for x in g:
            gg = gcd(gg, int(x))
        L = M // gg
        if L == 1:
            continue
        ks = (np.arange(L, dtype=np.int64)[:, None] * g[None, :]) % M
        comb = ((R[:, None, :] + ks[None, :, :]) % M).reshape(-1, 5)
        codes = comb @ pw
        _, idx = np.unique(codes, return_index=True)
        R = comb[idx]
    if len(R) != M:
        return {"M": M, "det": det, "t": None, "ok": False, "rmin7": 0.0,
                "error": f"|R|={len(R)}"}
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    nz = R.any(axis=1)
    t = int(mx[nz].min())
    return {"M": M, "det": det, "t": t, "ok": 7 * t >= 2 * M,
            "rmin7": 7.0 * t / M}


def f_from_R(B):
    """Exact t only (fast path)."""
    r = eval5(B)
    return None if r is None else r["t"]


if __name__ == "__main__":
    import time, random, sys
    sys.path.insert(0, ".")
    from lattice_torus import eval_B
    rng = random.Random(7)
    for it in range(150):
        B = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
        a = eval_B(B)
        b = eval5(B)
        if a is None:
            assert b is None
            continue
        assert a["M"] == b["M"] and (a["t"] or 0) == b["t"], (a, b)
    B = [[3, 1, 0, -1, 0], [1, 3, 1, 0, -1], [0, 1, 3, 1, 0], [-1, 0, 1, 3, 1], [0, -1, 0, 1, 3]]
    t = time.time()
    for _ in range(1000):
        eval5(B)
    print("per eval ms", (time.time() - t), "score", eval5(B))
    print("cross-check ok")
