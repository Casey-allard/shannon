#!/usr/bin/env python3
"""Compact exact calibration: C5, K2, edgeless-2, G27 positive control (c7-t-w5)."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools, math
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
import numpy as np
from lib_exact import *

R = {}
# C5: alpha=2, theta=sqrt5; K3-clique-supported 3-tensor (C5 has triangles)
A5 = cycle_adj(5)
inds5 = independent_sets_cycle(5)
R["C5"] = {"alpha": max(len(S) for S in inds5),
           "theta_sqrt5": math.sqrt(5), "ceil_theta": math.ceil(math.sqrt(5)),
           "num_independent_sets_by_size": {str(k): sum(1 for S in inds5 if len(S) == k) for k in range(0, 3)}}
# full clique tensor on C5 (all cliques, including the 5 triangles)
def clique_tensor_full(A, d):
    n = A.shape[0]
    T = np.zeros((n,) * d, dtype=np.int64)
    for t in itertools.product(range(n), repeat=d):
        if is_clique(t, A):
            T[t] = 1
    return T
T5 = clique_tensor_full(A5, 3)
rk5 = {}
for m in range(3):
    M = np.moveaxis(T5, m, 0).reshape(5, -1)
    rk5[str(m)] = {"Q": rank_Q(M), "mod": {str(p): rank_mod_p(M, p) for p in (2, 3, 5, 7, 11, 13, 1000003)}}
R["C5"]["T_clique_d3_flattening_ranks"] = rk5
R["C5"]["support_size"] = int(np.count_nonzero(T5))
# random C5-fitting tensors: flattening ranks min
rng = np.random.default_rng(1)
mins = []
for _ in range(10):
    T = np.zeros((5, 5, 5), dtype=np.int64)
    for t in itertools.product(range(5), repeat=3):
        if is_clique(t, A5):
            T[t] = int(rng.integers(0, 5))
    for x in range(5):
        if T[(x, x, x)] == 0:
            T[(x, x, x)] = 1
    rs = [rank_mod_p(np.moveaxis(T, m, 0).reshape(5, -1), 1000003) for m in range(3)]
    mins.append(min(rs))
R["C5"]["random_fitting_min_flattening_ranks"] = mins
# K2: alpha=1, theta=1; all-ones 2x2 is fitting of rank 1
A2 = cycle_adj(2)
R["K2"] = {"alpha": 1, "theta": 1.0,
           "all_ones_2x2_fitting": bool(np.array_equal(np.ones((2, 2), dtype=np.int64), clique_tensor(A2, 2))),
           "all_ones_rank_Q": rank_Q(np.ones((2, 2), dtype=np.int64))}
# edgeless-2: alpha=2, theta=2; fitting = diagonal matrices
R["edgeless2"] = {"alpha": 2, "theta": 2.0,
                  "diag_fitting_rank_Q": rank_Q(np.eye(2, dtype=np.int64)),
                  "note": "only diagonal supported tensors fit; unit tensor <2> has rank 2 = Theta"}
# G27 positive control
sys.path.insert(0, HERE)
def g27_adj():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    def intersect(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a": return False
        if tu == "b" and tv == "b": return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"): return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    Ag = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]): Ag[i, j] = 1
    return Ag
Ag = g27_adj()
ok_srg = all(int(Ag[i].sum()) == 10 for i in range(27)) and all(
    int((Ag[i] * Ag[j]).sum()) == (1 if Ag[i, j] else 5) for i in range(27) for j in range(27) if i != j)
Mg = np.eye(27, dtype=np.int64) - Ag
R["G27_positive_control"] = {
    "srg_27_10_1_5": bool(ok_srg),
    "fitting_matrix": "M = I - A (M_ii=1, M_ij nonzero only on edges)",
    "rank_Q": rank_Q(Mg),
    "rank_mod_1000003": rank_mod_p(Mg, 1000003),
    "theta_G27_quoted_9": 9.0,
    "haemers_rank_7_below_theta_9": bool(rank_Q(Mg) == 7),
}
with open(os.path.join(OUT, "calibration.json"), "w") as f:
    json.dump(R, f, indent=1)
print(json.dumps(R, indent=1))
