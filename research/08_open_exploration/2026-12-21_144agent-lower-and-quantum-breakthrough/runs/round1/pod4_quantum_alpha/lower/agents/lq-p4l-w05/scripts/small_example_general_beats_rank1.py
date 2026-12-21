#!/usr/bin/env python3
"""Explicit small-dimensional separation:

General PSD beta_i^u (rank > 1 allowed at a site) is NOT reducible to the
rank-one-per-site frame ansatz at the same rank r, although arbitrary general
beta is a sum of rank-one summands indexed by (site, summand).

Graph: G = P3 with vertices a,b,c; confusability = equality or adjacency.
Edges: a-c and b-c (c is universal); a-b non-confusable. alpha(G)=2.
Rank r=3, m=2 messages, rho = I_3 (trace 1 after dividing by 3).

GENERAL ensemble (exact, rational/integer entries):
  message 1: beta_1^a = diag(1,0,0), beta_1^b = diag(0,1,1), beta_1^c = 0
  message 2: beta_2^a = diag(0,1,1), beta_2^b = diag(1,0,0), beta_2^c = 0
  sums over sites = I_3 for both messages; all cross products at confusable
  pairs (a,a),(b,b),(c,c),(a,c),(c,a),(b,c),(c,b) vanish.  Each nonzero
  beta has rank 2 at its site.

RANK-ONE-PER-SITE impossible at r=3 (proof, not just numerics):
  Each message must use >= 3 nonzero rank-one vectors because sum_u beta_i^u
  = I_3 has rank 3, while each site contributes rank <=1.  There are only 3
  sites, so every message has exactly one nonzero rank-one vector at each of
  a,b,c.  Let w_2^c be message 2's vector at c.  Since c is confusable with
  a,b,c, it must be orthogonal to w_1^a, w_1^b, w_1^c.  But message 1's frame
  sum = I_3 has rank 3, so {w_1^a,w_1^b,w_1^c} spans C^3.  Hence w_2^c=0,
  contradiction.
  (r=2 rank-one-per-site *is* feasible on P3: message 1 uses e1,e2 at (a,b),
   message 2 uses e2,e1 at (a,b), c empty, rho=I_2/2.  So the separation is
   specifically at r=3, showing rank-one-per-site loses feasible points at
   fixed rank.)

The script checks the general ensemble with exact integer arithmetic and
writes outputs/small_example.json.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

# 2 messages x 3 sites x 3 x 3 integer matrices
beta = np.zeros((2, 3, 3, 3), dtype=np.int64)
# message 1
beta[0, 0] = np.diag([1, 0, 0])
beta[0, 1] = np.diag([0, 1, 1])
# message 2
beta[1, 0] = np.diag([0, 1, 1])
beta[1, 1] = np.diag([1, 0, 0])
# beta[*,2] = 0
rho = np.eye(3, dtype=np.int64)

conf = {(0, 0), (1, 1), (2, 2), (0, 2), (2, 0), (1, 2), (2, 1)}
sums = [beta[i].sum(axis=0) for i in range(2)]
sum_ok = all(np.array_equal(s, rho) for s in sums)
cross_ok = True
checked = 0
for i in range(2):
    for j in range(2):
        if i == j:
            continue
        for (u, v) in conf:
            checked += 1
            if not np.array_equal(beta[i, u] @ beta[j, v], np.zeros((3, 3), dtype=np.int64)):
                cross_ok = False
            # also symmetric product
            if not np.array_equal(beta[i, v] @ beta[j, u], np.zeros((3, 3), dtype=np.int64)):
                cross_ok = False
ranks = [[int(np.linalg.matrix_rank(beta[i, u])) for u in range(3)] for i in range(2)]
psd_ok = all(np.min(np.linalg.eigvalsh(beta[i, u].astype(float))) >= 0
             for i in range(2) for u in range(3))
out = {
    "graph": "P3: vertices a,b,c; edges a-c,b-c (c universal), a-b nonedge",
    "m": 2, "r": 3, "rho": "I_3 (normalise by 1/3 for trace 1)",
    "beta_integer": beta.tolist(),
    "ranks": ranks,
    "exact_sum_ok": bool(sum_ok),
    "exact_cross_products_zero": bool(cross_ok),
    "cross_checks": checked,
    "psd_ok_float_eigenvalues": bool(psd_ok),
    "rank_one_per_site_feasible_at_r3": False,
    "rank_one_per_site_obstruction_proof": [
        "sum_u beta_i^u = I_3 has rank 3; each rank-one site contributes rank<=1.",
        "Hence each message needs >=3 nonzero sites; with 3 sites, exactly one at each of a,b,c.",
        "w_2^c must be orthogonal to w_1^a,w_1^b,w_1^c because c is confusable with a,b,c.",
        "The three w_1 vectors form a rank-3 frame (sum w w* = I_3), so they span C^3; thus w_2^c=0.",
        "Contradiction with message 2 needing a nonzero vector at c.",
        "At r=2 rank-one-per-site is feasible (messages use (a,b) with swapped e1,e2), so loss is at fixed rank r=3.",
    ],
    "conclusion": "General PSD beta per site is a genuine larger ansatz than rank-one-per-site at fixed r. The correct reduction is to K=r row-vectors per site (block-frame), not K=1.",
}
with open(os.path.join(OUT, "small_example.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: out[k] for k in ("m", "r", "ranks", "exact_sum_ok",
                                      "exact_cross_products_zero", "cross_checks",
                                      "rank_one_per_site_feasible_at_r3")}, indent=2))
assert sum_ok and cross_ok and psd_ok
