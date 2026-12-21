#!/usr/bin/env python3
"""Inspect C(G) vertices and scan tensor-closure violations."""
from __future__ import annotations
import itertools, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from explore1 import (cycle, path, complete, complement, strong_product, weights, c_vertices)

def mwis_milp(adj, wt, time_limit=10.0):
    n = len(wt)
    edges = [(i, j) for i in range(n) for j in range(i+1, n) if adj[i, j]]
    if not edges:
        return float(np.sum(np.maximum(wt, 0))), list(range(n))
    rows = []; lb = []; ub = []
    A = np.zeros((len(edges), n))
    for k, (i, j) in enumerate(edges):
        A[k, i] = 1; A[k, j] = 1
    cons = LinearConstraint(A, -np.inf, 1.0)
    res = milp(c=-wt, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=[cons],
               options={'time_limit': time_limit, 'mip_rel_gap': 0.0})
    if res.x is None:
        return None, None
    return float(-res.fun), [i for i in range(n) if res.x[i] > 0.5]

if __name__ == '__main__':
    graphs = {
        'K2': complete(2), 'K3': complete(3),
        'P4': path(4), 'P5': path(5), 'P6': path(6),
        'C5': cycle(5), 'C7': cycle(7), 'Cbar7': complement(cycle(7)),
    }
    data = {}
    for name, A in graphs.items():
        hs, Vc, VQ, MIS, c4, c5, w = c_vertices(A)
        data[name] = (A, Vc, w)
        print(f'=== {name}: n={A.shape[0]} w_const={w} #V(C)={len(Vc)} ===')
        for k, v in enumerate(Vc):
            print(f'  v{k:02d}: ' + ' '.join(f'{x:.6f}' for x in v) + f'  | sum={v.sum():.4f}')
    # closure scan: for pairs, compute max over vertex pairs of heuristic MWIS
    def greedy_mwis(adj, wt):
        n = len(wt)
        order = np.argsort(-wt)
        chosen = []
        blocked = np.zeros(n, dtype=bool)
        for i in order:
            if not blocked[i] and wt[i] > 0:
                chosen.append(int(i))
                blocked |= adj[i]
                blocked[i] = True
        # local 1-swap improve
        return sum(wt[i] for i in chosen), chosen
    print('\n=== heuristic scan over vertex pairs (greedy MWIS) ===')
    for g1, g2 in itertools.combinations_with_replacement(list(graphs), 2):
        A1, V1, w1 = data[g1]; A2, V2, w2 = data[g2]
        K = strong_product(A1, A2)
        n1, n2 = A1.shape[0], A2.shape[0]
        best = (-1, None)
        for i, a in enumerate(V1):
            for j, b in enumerate(V2):
                c = np.outer(a, b).ravel()
                val, _ = greedy_mwis(K, c)
                if val > best[0]:
                    best = (val, (i, j))
        print(f'{g1:5s} x {g2:5s}: target {g1}x{g2} n={K.shape[0]:2d} heuristic max over vertex pairs = {best[0]:.8f} at {best[1]}')
