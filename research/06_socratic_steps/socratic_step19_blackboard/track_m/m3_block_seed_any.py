#!/usr/bin/env python3
"""Track M3 — block ('letter') seeds for G_710^m: blocks = the 7 baseR5 letter sets (tB5,tS5,tPH5,tPV5,tX05,tXH5,
tXV5) as vertex lists of g710_verts.txt; exact MWIS over block m-tuples (CP-SAT) with conflict iff every coordinate
block pair conflicts (some vertex pair adjacent-or-equal).  Writes graph + seed files for m3_pow_ils."""
import itertools, json, os, sys
import numpy as np
from ortools.sat.python import cp_model
HERE = os.path.dirname(os.path.abspath(__file__))
T1 = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
    b5 = json.load(f)
P = np.loadtxt(sys.argv[1], dtype=np.int64)
TAG = sys.argv[2]
code = {int(v): i for i, v in enumerate((P @ (7 ** np.arange(5))).tolist())}
keys = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
blocks = [sorted(code[int(w)] for w in b5[k]) for k in keys]
D = np.abs(P[:, None, :] - P[None, :, :]); D = np.minimum(D, 7 - D)
A = np.all(D <= 1, axis=2)  # adjacent-or-equal
E = np.argwhere(np.triu(A & ~np.eye(len(P), dtype=bool), 1))
os.makedirs(os.path.join(HERE, "m3"), exist_ok=True)
with open(os.path.join(HERE, f"m3/{TAG}_graph.txt"), "w") as f:
    f.write(f"{len(P)}\n")
    for u, v in E.tolist():
        f.write(f"{u} {v}\n")
B = len(blocks)
badj = np.array([[bool(A[np.ix_(blocks[i], blocks[j])].any()) for j in range(B)] for i in range(B)])
w = [len(b) for b in blocks]
print("block sizes", dict(zip(keys, w)))
print("block conflict matrix\n", badj.astype(int))
res = {}
for m in [int(a) for a in sys.argv[3:]] or [2, 3]:
    tup = list(itertools.product(range(B), repeat=m))
    mdl = cp_model.CpModel()
    x = {t: mdl.NewBoolVar(str(t)) for t in tup}
    for s, t in itertools.combinations(tup, 2):
        if all(badj[s[k], t[k]] for k in range(m)):
            mdl.Add(x[s] + x[t] <= 1)
    mdl.Maximize(sum(int(np.prod([w[k] for k in t])) * x[t] for t in tup))
    sol = cp_model.CpSolver(); sol.parameters.num_search_workers = 4; sol.parameters.max_time_in_seconds = 3600
    st = sol.Solve(mdl)
    chosen = [t for t in tup if sol.Value(x[t])]
    val = int(round(sol.ObjectiveValue()))
    res[m] = {"status": sol.StatusName(st), "value": val, "bound": sol.BestObjectiveBound(), "tuples": chosen}
    print(m, res[m]["status"], val, sol.BestObjectiveBound(), "gain vs 367^m:", val - 367 ** m)
    with open(os.path.join(HERE, f"m3/seed_{TAG}_m{m}.txt"), "w") as f:
        f.write(f"{B}\n")
        for b in blocks:
            f.write(f"{len(b)} " + " ".join(map(str, b)) + "\n")
        f.write(f"{len(chosen)}\n")
        for t in chosen:
            f.write(" ".join(map(str, t)) + "\n")
with open(os.path.join(HERE, f"m3/block_seeds_{TAG}.json"), "w") as f:
    json.dump({str(k): {kk: (vv if kk != "tuples" else [list(map(int, t)) for t in vv]) for kk, vv in v.items()} for k, v in res.items()}, f, indent=1)
