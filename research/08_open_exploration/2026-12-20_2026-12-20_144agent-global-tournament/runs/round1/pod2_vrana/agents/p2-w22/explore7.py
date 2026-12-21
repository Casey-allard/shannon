#!/usr/bin/env python3
"""Search for submultiplicativity violations of q_t at t=4/7."""
from __future__ import annotations
import sys, os, math, time, itertools
import numpy as np
from fractions import Fraction

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl
import explore4 as e4


def qval(A, t, starts=32, iters=3000, seed=5):
    n = A.shape[0]
    M = np.eye(n) + t * A.astype(float)
    q, _ = e4.q_min(M, n_starts=starts, iters=iters, seed=seed)
    return q


def main():
    t = 4.0 / 7.0
    graphs = {
        "C5": gl.cycle(5), "C7": gl.cycle(7), "Cbar7": gl.complement(gl.cycle(7)),
        "P3": gl.path(3), "C4": gl.cycle(4), "P6": gl.path(6), "C9": gl.cycle(9),
        "Pet": gl.petersen(),
        "K2": gl.clique_graph(2), "K3": gl.clique_graph(3), "K4": gl.clique_graph(4),
        "K5": gl.clique_graph(5),
        "Kbar2": gl.empty_graph(2), "Kbar3": gl.empty_graph(3),
        "C6": gl.cycle(6), "C8": gl.cycle(8),
    }
    base = {}
    for k, A in graphs.items():
        base[k] = qval(A, t)
    print("base q:", {k: round(v, 10) for k, v in base.items()})
    pairs = []
    names = list(graphs)
    for i, a in enumerate(names):
        for b in names[i:]:
            if graphs[a].shape[0] * graphs[b].shape[0] <= 64:
                pairs.append((a, b))
    print("num pairs", len(pairs))
    fails = []
    t0 = time.time()
    for a, b in pairs:
        P = gl.strong_product(graphs[a], graphs[b])
        q = qval(P, t, starts=32, iters=3000, seed=9)
        prod = base[a] * base[b]
        # phi fails iff 1/q > 1/(prod) iff q < prod
        if q < prod - 1e-9:
            ratio = prod / q
            fails.append((a, b, q, prod, ratio))
            print(f"FAIL {a} x {b}: q={q:.12f} prodq={prod:.12f} phi_ratio={ratio:.8f} (time {time.time()-t0:.1f})", flush=True)
    print("done, fails:", len(fails), "time", time.time() - t0)


if __name__ == "__main__":
    main()
