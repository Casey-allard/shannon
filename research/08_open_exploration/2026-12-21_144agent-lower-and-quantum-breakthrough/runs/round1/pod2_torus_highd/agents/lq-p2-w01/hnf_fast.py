#!/usr/bin/env python3
"""Very fast exact evaluator for upper-triangular HNF bases B (any d <= 6).

For row-HNF B (upper triangular, diag d_i > 0, prod d_i = M, 0<=B_ij<d_j), the
column lattice B Z^d has a complete set of coset representatives
z in prod_i [0, d_i), and R = { C z mod M } with C = M B^{-1} = adj(B)+
(integer, upper triangular).  This avoids any group-closure BFS.
"""
from __future__ import annotations
from math import gcd
import numpy as np


def adj_upper(B, M):
    """C = M * B^{-1} for upper triangular integer B with det = +-M.
    Uses exact integer back-substitution on B C = M I.  Returns integer C
    with B C = M I (so det B must equal M > 0; if det = -M flip sign not done
    here -- callers use M = det(B))."""
    n = len(B)
    # solve B X = M I column by column from bottom
    C = [[0] * n for _ in range(n)]
    for j in range(n):
        x = [0] * n
        for i in range(n - 1, -1, -1):
            s = M if i == j else 0
            for k in range(i + 1, n):
                s -= B[i][k] * x[k]
            q, r = divmod(s, B[i][i])
            assert r == 0, (B, M, i, j, s)
            x[i] = q
        for i in range(n):
            C[i][j] = x[i]
    return C


def diag_upper_from_H(H):
    n = len(H)
    d = [H[i][i] for i in range(n)]
    M = 1
    for x in d:
        M *= x
    return d, M


def eval_hnf(H):
    """Exact score of HNF matrix H (upper triangular, det M>0).  Returns dict."""
    n = len(H)
    d, M = diag_upper_from_H(H)
    det = M
    C = adj_upper(H, M)
    Ct = np.array(C, dtype=np.int64).T
    # z grid over prod [0, d_i)
    grids = np.meshgrid(*[np.arange(x, dtype=np.int64) for x in d], indexing="ij")
    Z = np.stack([g.reshape(-1) for g in grids], axis=1)  # (M, n)
    R = (Z @ Ct) % M
    pw = (M ** np.arange(n, dtype=np.int64))
    codes = R @ pw
    assert len(np.unique(codes)) == M, ("R not injective", H, len(np.unique(codes)), M)
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    nz = (codes != 0)
    t = int(mx[nz].min()) if M > 1 else 0
    return {"M": M, "det": det, "t": t, "ok": (M == 1) or (7 * t >= 2 * M),
            "rmin7": 7.0 * t / M if M > 1 else 0.0}


_Z_CACHE = {}


def _zgrid(d):
    key = tuple(d)
    Z = _Z_CACHE.get(key)
    if Z is None:
        grids = np.meshgrid(*[np.arange(x, dtype=np.int64) for x in d], indexing="ij")
        Z = np.stack([g.reshape(-1) for g in grids], axis=1)
        _Z_CACHE[key] = Z
    return Z


def eval_hnf_fast(H):
    """Same as eval_hnf returning (M, t) only, with minimal overhead."""
    n = len(H)
    d = [H[i][i] for i in range(n)]
    M = 1
    for x in d:
        M *= x
    C = adj_upper(H, M)
    Ct = np.array(C, dtype=np.int64).T
    Z = _zgrid(d)
    R = (Z @ Ct) % M
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    t = int(mx[1:].min()) if M > 1 else 0
    return M, t


if __name__ == "__main__":
    import time, sys
    sys.path.insert(0, ".")
    from hnf_search import iter_hnf
    from lattice_torus import eval_B
    # cross-check on all d=3 HNFs of index 26..31
    for M0 in [26, 27, 28, 30, 31]:
        for k, H in enumerate(iter_hnf(M0, 3)):
            a = eval_B(H)
            b = eval_hnf(H)
            assert (a["t"] or 0) == b["t"] and a["M"] == b["M"], (H, a, b)
            if k > 200:
                break
    # d=5 HNF cross-check against eval_B
    import random
    rng = random.Random(3)
    for _ in range(30):
        H = [[0] * 5 for _ in range(5)]
        for j in range(5):
            H[j][j] = rng.choice([1, 1, 2, 3, 4])
        M0 = 1
        for j in range(5):
            M0 *= H[j][j]
        for j in range(5):
            for i in range(j):
                H[i][j] = rng.randrange(H[j][j])
        a = eval_B(H)
        b = eval_hnf(H)
        if a is None:
            continue
        assert (a["t"] or 0) == b["t"] and a["M"] == b["M"], (H, a, b)
    H = [[1, 0, 0, 0, 381], [0, 1, 0, 0, 375], [0, 0, 1, 0, 333], [0, 0, 0, 1, 39], [0, 0, 0, 0, 382]]
    print("geo HNF", eval_hnf(H))
    t = time.time()
    for _ in range(1000):
        eval_hnf(H)
    print("per eval ms", (time.time() - t))
    print("cross-check ok")
