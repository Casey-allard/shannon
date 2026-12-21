#!/usr/bin/env python3
"""Random-graph search for submultiplicativity failure of q_t at t=4/7."""
from __future__ import annotations
import sys, os, time
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl
import explore4 as e4


def rand_graph(n, p, rng):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                A[i, j] = A[j, i] = True
    return A


def qv(A, t, starts=28, iters=2500, seed=3):
    n = A.shape[0]
    M = np.eye(n) + t * A.astype(float)
    q, _ = e4.q_min(M, n_starts=starts, iters=iters, seed=seed)
    return q


def main():
    t = 4.0 / 7.0
    rng = np.random.default_rng(12345)
    graphs = []
    for n in (4, 5, 6, 7, 8):
        for p in (0.25, 0.4, 0.55, 0.7, 0.85):
            for rep in range(2):
                graphs.append(rand_graph(n, p, rng))
    base = [qv(A, t) for A in graphs]
    # index sets: pair all up to product 56; sample up to 180 pairs
    pairs = []
    for i in range(len(graphs)):
        for j in range(i, len(graphs)):
            if graphs[i].shape[0] * graphs[j].shape[0] <= 56:
                pairs.append((i, j))
    rng.shuffle(pairs)
    pairs = pairs[:160]
    print("graphs", len(graphs), "pairs", len(pairs), flush=True)
    nfail = 0
    t0 = time.time()
    for i, j in pairs:
        P = gl.strong_product(graphs[i], graphs[j])
        q = qv(P, t, starts=28, iters=2500, seed=7)
        prod = base[i] * base[j]
        if q < prod - 1e-8:
            print("FAIL", i, j, "n", graphs[i].shape[0], graphs[j].shape[0],
                  "q", q, "prod", prod, "ratio", prod / q, flush=True)
            nfail += 1
        if time.time() - t0 > 400:
            break
    print("done fails", nfail, "elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
