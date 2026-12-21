#!/usr/bin/env python3
"""Probe 3: test tensor closure C(G) (x) C(H) subset C(G boxtimes H) on extreme points.

For every pair of extreme points b in ext(C(G)), b' in ext(C(H)), compute
  m(b,b') = max { sum_{(u,v) in S} b_u b'_v : S independent in G boxtimes H }
by MILP.  Closure of the STAB^o part holds iff m(b,b') <= 1 for all pairs
(bilinearity -> extreme points suffice).  QSTAB^o part is automatic (proof).
"""
from __future__ import annotations

import itertools
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

import probe1 as p1
import probe2 as p2


def product_edges(A, B):
    P = p1.strong_product(A, B)
    n = P.shape[0]
    rows, cols = np.where(np.triu(P, 1))
    M = lil_matrix((len(rows), n))
    for k, (i, j) in enumerate(zip(rows, cols)):
        M[k, i] = 1
        M[k, j] = 1
    return P, M.tocsr(), len(rows)


def max_weight_independent(P, M, nedge, wts):
    n = len(wts)
    # drop zero-weight vertices? keep simple
    res = milp(c=-np.asarray(wts, dtype=float), integrality=np.ones(n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(M, -np.inf, np.ones(nedge)))
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun), res.x


def main():
    C5, C7 = p1.cycle(5), p1.cycle(7)
    graphs = {
        "K2": p1.complete_graph(2), "K3": p1.complete_graph(3),
        "P4": p1.path(4), "P6": p1.path(6),
        "C5": C5, "C7": C7, "Cbar7": p1.complement(C7),
    }
    exts = {}
    for name, A in graphs.items():
        w, c4, c5 = p1.weights(A)
        verts, data = p2.enumerate_y_vertices(A, w)
        # remove zero vector for efficiency but keep track
        exts[name] = [b for b, y in verts]
    names = list(graphs)
    t0 = time.time()
    for i, gn in enumerate(names):
        for j in range(i, len(names)):
            hn = names[j]
            A, B = graphs[gn], graphs[hn]
            P, M, nedge = product_edges(A, B)
            n = P.shape[0]
            best = -1.0
            best_info = None
            for bi, b in enumerate(exts[gn]):
                for bj, bp in enumerate(exts[hn]):
                    wts = np.outer(b, bp).ravel()
                    if wts.sum() <= 1.0 + 1e-12:
                        val = wts.sum()
                        x = None
                    else:
                        val, x = max_weight_independent(P, M, nedge, wts)
                    if val > best:
                        best = val
                        best_info = (bi, bj, b, bp, x)
            flag = "VIOLATION" if best > 1.0 + 1e-8 else "ok"
            print(f"{gn:6s} x {hn:6s} n_prod={n:2d} max_S_weight={best:.12f} {flag}  ({time.time()-t0:.1f}s)", flush=True)
            if flag == "VIOLATION":
                bi, bj, b, bp, x = best_info
                print("  witness indices", bi, bj)
                print("  b=", b.tolist())
                print("  b'=", bp.tolist())
                if x is not None:
                    S = [(k // P.shape[0] if False else None) for k in []]
                    nB = B.shape[0]
                    pts = [(k // nB, k % nB) for k in range(P.shape[0]) if x[k] > 0.5]
                    print("  S=", pts)


if __name__ == "__main__":
    main()
