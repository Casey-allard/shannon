#!/usr/bin/env python3
"""Fast exact lattice evaluator (column-HNF mixed-radix enumeration).

Given integer B (dxd) with M=|det B|, C=adj(B); R = C Z^d mod M.
Column-HNF H of C is lower triangular with column lattice C Z^d.
Then R = { H k mod M : 0 <= k_j < M/H[j][j] }, a complete set of reps.
Product of orders M/H[j][j] equals M.

All evaluations here are exact integer arithmetic; float only for fast adjugate guess
which is then checked exactly (B C = M I) and falls back to exact Bareiss cofactors.
"""
from __future__ import annotations

import math

import numpy as np

from lattice_lib import det_bareiss, adjugate_exact, adjugate_fast


def col_hnf(C):
    """Column HNF: lower triangular H (integers) with same column lattice as C."""
    n = len(C)
    H = [[int(x) for x in row] for row in C]
    for i in range(n):
        while True:
            p = -1
            best = None
            for j in range(i, n):
                v = H[i][j]
                if v != 0 and (best is None or abs(v) < best):
                    best = abs(v)
                    p = j
            if p < 0:
                raise ValueError("singular matrix")
            if p != i:
                for r in range(n):
                    H[r][i], H[r][p] = H[r][p], H[r][i]
            changed = False
            for j in range(i + 1, n):
                if H[i][j] != 0:
                    q = H[i][j] // H[i][i]
                    if q != 0:
                        for r in range(n):
                            H[r][j] -= q * H[r][i]
                    if H[i][j] != 0:
                        changed = True
            if not changed:
                break
        if H[i][i] < 0:
            for r in range(n):
                H[r][i] = -H[r][i]
    # canonical reduction: below-diagonal entry H[i][j] (i>j) mod H[i][i]
    for i in range(n):
        for j in range(i):
            q = H[i][j] // H[i][i]
            if q != 0:
                for r in range(n):
                    H[r][j] -= q * H[r][i]
    return H


def exact_adjugate_or_none(B):
    """Return (M, C) with M>0, C integer, B C = M I exactly; or None if singular."""
    r = adjugate_fast(B)
    if r is not None:
        M, C = r
        return int(M), [[int(x) for x in row] for row in C.tolist()]
    det = det_bareiss(B)
    if det == 0:
        return None
    C = adjugate_exact(B)
    if det < 0:
        C = [[-x for x in row] for row in C]
    return abs(det), C


def score_from_H(H, M):
    """Exact score from column-HNF H of C=adj(B). Returns dict."""
    d = len(H)
    orders = [M // H[j][j] for j in range(d)]
    prod = 1
    for o in orders:
        prod *= o
    if prod != M:
        return {"ok": False, "reason": f"orders product {prod} != M {M}"}
    R = np.zeros((1, d), dtype=np.int64)
    for j in range(d):
        o = orders[j]
        if o == 1:
            continue
        col = np.array([H[r][j] for r in range(d)], dtype=np.int64) % M
        ks = (np.arange(o, dtype=np.int64)[:, None] * col[None, :]) % M
        R = (R[:, None, :] + ks[None, :, :]) % M
        R = R.reshape(-1, d)
    nz = np.any(R != 0, axis=1)
    A = R[nz]
    if A.shape[0] == 0:
        return {"ok": True, "M": int(M), "d": d, "min_cyc": 0, "ratio": 0.0,
                "lhs": 0, "rhs": 2 * M, "orders": orders, "vacuous": True}
    cyc = np.minimum(A, M - A)
    mx = cyc.max(axis=1)
    mn = int(mx.min())
    return {"ok": bool(7 * mn >= 2 * M), "M": int(M), "d": d, "min_cyc": mn,
            "ratio": 7.0 * mn / M, "lhs": 7 * mn, "rhs": 2 * M,
            "orders": orders}


def evaluate_B(B):
    """Exact evaluate integer matrix B -> dict."""
    B = [[int(x) for x in row] for row in B]
    r = exact_adjugate_or_none(B)
    if r is None:
        return None
    M, C = r
    H = col_hnf(C)
    out = score_from_H(H, M)
    out["root_float"] = float(M) ** (1.0 / len(B))
    return out


def evaluate_B_quick_objective(B):
    """Return (M, min_cyc, ratio) or None; same exactness, lighter dict."""
    B = [[int(x) for x in row] for row in B]
    r = exact_adjugate_or_none(B)
    if r is None:
        return None
    M, C = r
    H = col_hnf(C)
    out = score_from_H(H, M)
    if "min_cyc" not in out:
        return None
    return M, out["min_cyc"], out["ratio"]


if __name__ == "__main__":
    import random
    from lattice_lib import evaluate_B as slow_eval
    rng = random.Random(0)
    for trial in range(3):
        d = 6
        B = [[0] * d for _ in range(d)]
        for i in range(d):
            B[i][i] = rng.choice([2, 3, 3, 3])
            for j in range(i):
                B[i][j] = rng.randrange(0, 5)
        fast = evaluate_B(B)
        slow = slow_eval(B)
        print("M", fast["M"], "fast", (fast["min_cyc"], fast["ratio"]),
              "slow", (slow["min_cyc"], slow["ratio"]), "match",
              fast["min_cyc"] == slow["min_cyc"])
