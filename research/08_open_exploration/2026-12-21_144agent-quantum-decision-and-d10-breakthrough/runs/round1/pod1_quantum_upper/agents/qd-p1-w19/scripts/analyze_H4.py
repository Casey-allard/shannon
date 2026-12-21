#!/usr/bin/env python3
"""Analyze the d=4, sum=13 counterexample graph H (14 line slots)."""
import json, sys
import numpy as np
sys.path.insert(0, 'scripts')
from vecopt import Pattern, _retract

active = [(0,3,1),(0,4,1),(1,0,1),(1,4,1),(2,6,1),(2,2,1),(3,1,1),
          (3,4,1),(4,5,1),(4,6,1),(5,0,1),(5,1,1),(6,3,1),(6,2,1)]
n = len(active)
# adjacency of H: forbidden orthogonality pairs (between different messages
# at cyclic column distance <=1); rank-1 blocks are single vertices.
adj = [set() for _ in range(n)]
for a in range(n):
    i, b, _ = active[a]
    for c in range(a + 1, n):
        j, bp, _ = active[c]
        if i == j:
            continue
        if min((b - bp) % 7, (bp - b) % 7) <= 1:
            adj[a].add(c); adj[c].add(a)

# exact chromatic number by DSATUR backtracking
best_col = [None]
chrom = [n + 1]

def colorable(k):
    colors = [-1] * n
    # order by degree
    order = sorted(range(n), key=lambda v: -len(adj[v]))
    def rec(idx, used):
        if used > k:
            return False
        if idx == n:
            return True
        v = order[idx]
        forbidden = {colors[u] for u in adj[v] if colors[u] >= 0}
        for c in range(min(used + 1, k)):
            if c not in forbidden:
                colors[v] = c
                if rec(idx + 1, max(used, c + 1)):
                    return True
                colors[v] = -1
        return False
    ok = rec(0, 0)
    if ok:
        best_col[0] = colors[:]
    return ok

for k in range(1, n + 1):
    if colorable(k):
        chrom[0] = k
        break

print(json.dumps({
    "n_vertices": n,
    "n_edges": sum(len(s) for s in adj) // 2,
    "degrees": sorted(len(s) for s in adj),
    "chromatic_number": chrom[0],
    "clique_number_bound": None,
    "coloring": best_col[0],
}, indent=1))

# clique number brute force
cliques = 0
bestclique = []
def expand(cur, cand):
    global bestclique
    if len(cur) > len(bestclique):
        bestclique = cur[:]
    for idx, v in enumerate(cand):
        newcand = [u for u in cand[idx+1:] if u in adj[v]]
        expand(cur + [v], newcand)
expand([], list(range(n)))
print("clique_number", len(bestclique), bestclique)

# real-only optimization: same loss, real frames
from vecopt import optimize_rank1
pat = Pattern(4, active)
rng = np.random.default_rng(123)
best = (1e9, None)
for seed in range(20):
    rng = np.random.default_rng(seed)
    F = rng.standard_normal((4, n))
    F = F / np.linalg.norm(F, axis=0, keepdims=True)
    lr = 0.25
    for it in range(4000):
        G = F.T @ F
        val = float(np.sum(pat.W * (G ** 2)))
        if val < best[0]:
            best = (val, F.copy())
        if val < 1e-26:
            break
        grad = 2.0 * (F @ (pat.W * G))
        c = np.sum(F * grad, axis=0)
        F = F - lr * (grad - F * c)
        F = F / np.linalg.norm(F, axis=0, keepdims=True)
        if it % 500 == 499:
            lr *= 0.6
    if best[0] < 1e-24:
        break
print("real_best_loss", best[0])
if best[1] is not None:
    F = best[1]
    G = F.T @ F
    print("real_max_forbidden", max(abs(G[a, c]) for a in range(n) for c in adj[a]))
