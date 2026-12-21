#!/usr/bin/env python3
"""Explicit integer fitting-matrix witnesses: minrank C5=3, C7=4, G27<=7; rank checks."""
from __future__ import annotations
import json, pathlib
from fractions import Fraction
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "exact_witnesses.json"


def cycle(n):
    A = np.zeros((n, n), dtype=int); idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1; A[idx, (idx - 1) % n] = 1
    return A


def haemers_srg27():
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    A = np.zeros((27, 27), dtype=int)
    for x, (t1, v1) in enumerate(verts):
        for y in range(x + 1, 27):
            t2, v2 = verts[y]
            adj = False
            if t1 == "a" and t2 == "b": adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c": adj = (v1 in v2)
            elif t1 == "c" and t2 == "c": adj = len(set(v1).intersection(v2)) == 0
            if adj: A[x, y] = A[y, x] = 1
    return A


def rank_q(M):
    A = [[Fraction(int(x)) for x in row] for row in np.asarray(M)]
    m, n = len(A), len(A[0]); r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]; A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]; A[i] = [x - fac * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


def rank_mod(M, p):
    A = (np.asarray(M, dtype=np.int64) % p).copy()
    m, n = A.shape; r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] % p), None)
        if piv is None: continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p); A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] % p:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def check_fitting(M, A):
    n = A.shape[0]
    assert all(M[i, i] != 0 for i in range(n))
    assert all(M[i, j] == 0 for i in range(n) for j in range(n) if i != j and A[i, j] == 0)


out = {}
for name, n in (("C5", 5), ("C7", 7)):
    A = cycle(n)
    M = np.eye(n, dtype=int)
    for i in range(0, n - 1, 2):
        M[i, i + 1] = M[i + 1, i] = 1
    check_fitting(M, A)
    out[name] = {"matching_fitting_matrix": M.tolist(), "rank_Q": rank_q(M),
                 "rank_F2": rank_mod(M, 2), "rank_F3": rank_mod(M, 3),
                 "rank_F7": rank_mod(M, 7), "rank_F101": rank_mod(M, 101)}
A = haemers_srg27()
M = np.eye(27, dtype=int) - A
check_fitting(M, A)
out["G27"] = {"I_minus_A": M.tolist(), "rank_Q": rank_q(M),
              "rank_F2": rank_mod(M, 2), "rank_F7": rank_mod(M, 7),
              "rank_F101": rank_mod(M, 101), "theta": 9}
# confirm proper rank pattern of G27 (srg)
out["G27_srg_check"] = {"degree": int(A.sum(axis=1)[0]),
                        "edges": int(A.sum() // 2),
                        "common_neighbors_edges": int(np.sum((A @ A)[0, 1])),
                        "lambda": int(np.sum((A @ A)[0, 1]))}
# find a lambda, mu pair check
A2 = A @ A
lam = set(int(A2[i, j]) for i in range(27) for j in range(i + 1, 27) if A[i, j])
mu = set(int(A2[i, j]) for i in range(27) for j in range(i + 1, 27) if not A[i, j])
out["G27_srg_check"]["lambda_set"] = sorted(lam)
out["G27_srg_check"]["mu_set"] = sorted(mu)

OUT.write_text(json.dumps(out, indent=2) + "\n")
print({k: {kk: vv for kk, vv in v.items() if kk.startswith("rank")} if isinstance(v, dict) else v for k, v in out.items() if k != "G27_srg_check"})
print("G27 srg", out["G27_srg_check"])
