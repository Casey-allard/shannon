#!/usr/bin/env python3
from __future__ import annotations
import numpy as np
from explore1 import cycle, complement, strong_product, c_vertices, qstab_vertices, maximal_cliques, weights
from explore2 import mwis_milp

def greedy_mwis(adj, wt):
    n = len(wt)
    order = np.argsort(-wt)
    chosen = []
    blocked = np.zeros(n, dtype=bool)
    for i in order:
        if not blocked[i] and wt[i] > 0:
            chosen.append(int(i)); blocked |= adj[i]; blocked[i] = True
    return sum(wt[i] for i in chosen), chosen

A = cycle(7)
hs, Vc, VQ, MIS, c4, c5, w = c_vertices(A)
print('VQ rows (QSTAB(C7) vertices):')
for k, x in enumerate(VQ): print(k, np.round(x, 8))
print('w=', w, 'c4', c4, 'c5', c5)
print('v13:', np.round(Vc[13], 10))
print('v16:', np.round(Vc[16], 10))
K = strong_product(A, A)
a, b = Vc[13], Vc[16]
c = np.outer(a, b).ravel()
val, chosen = greedy_mwis(K, c)
print('greedy val', val, 'chosen', chosen)
val2, ch2 = mwis_milp(K, c, time_limit=30.0)
print('MILP exact MWIS value', val2, 'set', ch2)
print('pairs:')
for idx in (ch2 if ch2 is not None else chosen):
    u, v = divmod(idx, 7)
    print(f'  ({u},{v}) weight {a[u]*b[v]:.12f}')
