#!/usr/bin/env python3
"""Wedge C C1: independent re-verification of the translation-invariant strict vector colourings
of C_7^{boxtimes d} in dimension 2^d (d=1,2,3) found by wc_box_index_ub_milp.py.
For each support S: LP  c >= 0, f(z) <= -1 on every edge z (ALL 3^d-1, both signs),
then explicit Gram construction v_x = (sqrt(c_s) cos(2pi s.x/7), sqrt(c_s) sin(2pi s.x/7))_s in R^{2|S|},
and a direct check of <v_x,v_y> < 0 on every edge of C_7^{boxtimes d} (all 7^d * (3^d-1) ordered pairs)
plus the clique bound (2^d pairwise-obtuse vectors need dim >= 2^d - 1).
"""
import itertools
import numpy as np
from scipy.optimize import linprog

SUPPORTS = {1: [(3,)], 2: [(1, 3), (3, 1)], 3: [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)]}
n = 7
for d, S in SUPPORTS.items():
    E = [z for z in itertools.product((-1, 0, 1), repeat=d) if any(z)]
    A = np.array([[np.cos(2*np.pi*np.dot(s, z)/n) for s in S] for z in E])
    r = linprog(np.ones(len(S)), A_ub=A, b_ub=-np.ones(len(E)), bounds=[(0, None)]*len(S), method="highs")
    c = r.x
    V = list(itertools.product(range(n), repeat=d))
    vec = np.array([[f(2*np.pi*np.dot(s, x)/n)*np.sqrt(cs) for s, cs in zip(S, c) for f in (np.cos, np.sin)] for x in V])
    idx = {x: i for i, x in enumerate(V)}
    worst = -np.inf
    for x in V:
        for z in E:
            y = tuple((a+b) % n for a, b in zip(x, z))
            worst = max(worst, vec[idx[x]] @ vec[idx[y]])
    print(f"d={d}: dim={vec.shape[1]} c={np.round(c,4).tolist()} max edge inner product={worst:.6f} "
          f"min norm^2={min((v@v) for v in vec):.4f}  clique LB={2**d-1}  PASS={worst < -0.5}")
