#!/usr/bin/env python3
"""Fast exact integer evaluator for lattice packings on the 5-torus.

Same exact semantics as lattice_torus.eval_B but R = ker(B mod M) is built as
a numpy subgroup closure.  All arithmetic is integer (int64; M <= 525, so
M^5 < 2^63).
"""
from __future__ import annotations
from math import gcd
from fractions import Fraction
import numpy as np

from lattice_torus import det_int, adjugate


def subgroup_R_np(B, M=None, d=None):
    """R = ker(B mod M) as int64 array of shape (M, d); row 0 is zero."""
    if d is None:
        d = len(B)
    if M is None:
        det = det_int(B)
        M = abs(det)
    C = adjugate(B)
    det = det_int(B)
    if det < 0:
        C = [[-x for x in row] for row in C]
    gens = [np.array([C[i][j] % M for i in range(d)], dtype=np.int64) for j in range(d)]
    R = np.zeros((1, d), dtype=np.int64)
    for g in gens:
        if not g.any():
            continue
        # membership: encode R rows in base M
        pw = (M ** np.arange(d, dtype=np.int64))
        codes = R @ pw
        gcode = int(g @ pw)
        if gcode in set(int(x) for x in codes):
            continue
        gg = M
        for x in g:
            gg = gcd(gg, int(x))
        L = M // gg
        ks = (np.arange(L, dtype=np.int64)[:, None] * g[None, :]) % M
        comb = (R[:, None, :] + ks[None, :, :]) % M
        comb = comb.reshape(-1, d)
        codes = comb @ pw
        _, idx = np.unique(codes, return_index=True)
        R = comb[idx]
    assert len(R) == M, (len(R), M)
    return R, M


def tscore_np(B):
    det = det_int(B)
    if det == 0:
        return None
    M = abs(det)
    R, M = subgroup_R_np(B, M, len(B))
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    # row 0 is zero vector (unique sorted by code: 0 first)
    t = int(mx[R.any(axis=1)].min()) if M > 1 else 0
    return {"M": M, "det": det, "t": t, "ok": (M == 1) or (7 * t >= 2 * M),
            "rmin7": 7.0 * t / M if M > 1 else 0.0}


def eval_fast(B):
    return tscore_np(B)


if __name__ == "__main__":
    import time, random
    from lattice_torus import eval_B
    rng = random.Random(1)
    # cross-check against reference eval_B on random matrices
    for it in range(200):
        B = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
        a = eval_B(B)
        b = tscore_np(B)
        if a is None:
            assert b is None
            continue
        assert a["M"] == b["M"] and (a["t"] or 0) == b["t"] and a["ok"] == b["ok"], (a, b)
    B = [[3, 1, 0, -1, 0], [1, 3, 1, 0, -1], [0, 1, 3, 1, 0], [-1, 0, 1, 3, 1], [0, -1, 0, 1, 3]]
    t = time.time()
    for _ in range(1000):
        tscore_np(B)
    print("per eval ms", (time.time() - t), "M", tscore_np(B)["M"])
    print("cross-check ok")
