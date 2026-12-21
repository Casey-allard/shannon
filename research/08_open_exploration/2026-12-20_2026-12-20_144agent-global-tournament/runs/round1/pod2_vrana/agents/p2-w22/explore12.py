#!/usr/bin/env python3
"""Pair non-convex-QP graphs to find submultiplicativity failure of q_t at t=4/7."""
from __future__ import annotations
import sys, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl
import explore4 as e4


def alpha_ilp(A):
    n = A.shape[0]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n); r[i] = r[j] = 1.0; rows.append(r)
    if not rows:
        return n
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))),
               options={"time_limit": 15.0})
    return int(round(-res.fun)) if res.success else None


def ups(A, t=4.0/7.0, starts=36, iters=3000, seed=11):
    n = A.shape[0]
    M = np.eye(n) + t * A.astype(float)
    q, _ = e4.q_min(M, n_starts=starts, iters=iters, seed=seed)
    return 1.0 / q


def main():
    rng = np.random.default_rng(999)
    graphs = []
    for trial in range(200):
        n = int(rng.integers(5, 9))
        p = float(rng.choice([0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7]))
        A = np.triu(rng.random((n, n)) < p, 1)
        A = A | A.T
        graphs.append(A)
    recs = []
    print("computing", flush=True)
    for i, A in enumerate(graphs):
        if A.shape[0] > 7:
            continue  # keep products <= 49 for most pairs
        up = ups(A)
        al = alpha_ilp(A)
        if al is None:
            continue
        recs.append((up / al, i, A.shape[0], int(A.sum() // 2), al, up, A))
    recs.sort(key=lambda r: -r[0])
    print("nonconvex counts", sum(1 for r in recs if r[0] > 1 + 1e-6), "of", len(recs), flush=True)
    top = recs[:30]
    print("top ratios", [round(r[0], 4) for r in top[:10]], flush=True)
    t0 = time.time()
    fails = 0
    tested = 0
    for ii in range(len(top)):
        for jj in range(ii, len(top)):
            ri, rj = top[ii], top[jj]
            if ri[2] * rj[2] > 49:
                continue
            P = gl.strong_product(ri[6], rj[6])
            qp = 1.0 / ups(P, starts=32, iters=3000)
            prod = (1.0 / ri[5]) * (1.0 / rj[5])
            tested += 1
            if qp < prod - 1e-8:
                fails += 1
                print("FAIL pair", ri[1], rj[1], "n", ri[2], rj[2],
                      "qprod", qp, "qGqH", prod, "ratio", prod / qp, flush=True)
            if time.time() - t0 > 350:
                print("time cap", flush=True)
                break
        if time.time() - t0 > 350:
            break
    print("tested", tested, "fails", fails, "elapsed", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
