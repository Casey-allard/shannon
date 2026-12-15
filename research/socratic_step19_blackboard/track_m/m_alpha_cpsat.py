#!/usr/bin/env python3
"""Track M — alpha of an induced subgraph of C_7^5 via CP-SAT (with clique cuts from 2x2x... cells and a hint).

CLI: python m_alpha_cpsat.py <verts.txt> <out.json> [time_limit_s] [workers] [hint_verts.txt ...]
Clique constraints: for every vertex v of Z_7^5 and every 'unit cube' {v + e : e in {0,1}^5}, the vertices of the
graph inside that cube form a clique in C_7^5 (all pairwise coordinate distances <= 1).  These are valid cuts.
"""
import itertools
import json
import sys
import time

import numpy as np
from ortools.sat.python import cp_model


def main():
    path, out = sys.argv[1], sys.argv[2]
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 600.0
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    hints = sys.argv[5:]
    P = np.loadtxt(path, dtype=np.int64)
    n = len(P)
    code = {tuple(r): i for i, r in enumerate(P.tolist())}
    D = np.abs(P[:, None, :] - P[None, :, :])
    D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2)
    np.fill_diagonal(A, False)
    E = np.argwhere(np.triu(A, 1))
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(n)]
    # maximal unit-cube cliques
    cubes = set()
    offs = list(itertools.product([0, 1], repeat=5))
    for base in itertools.product(range(7), repeat=5):
        mem = []
        for o in offs:
            q = tuple((base[j] + o[j]) % 7 for j in range(5))
            if q in code:
                mem.append(code[q])
        if len(mem) >= 2:
            cubes.add(tuple(sorted(mem)))
    # (subsumed cubes are kept too: redundant but valid)
    cubes = sorted(cubes, key=len, reverse=True)
    covered = set()
    ncl = 0
    for c in cubes:
        model.Add(sum(x[i] for i in c) <= 1)
        ncl += 1
        for a, b in itertools.combinations(c, 2):
            covered.add((a, b))
    nedge_extra = 0
    for a, b in E.tolist():
        if (a, b) not in covered:
            model.Add(x[a] + x[b] <= 1)
            nedge_extra += 1
    model.Maximize(sum(x))
    best_hint = None
    for h in hints:
        H = np.loadtxt(h, dtype=np.int64)
        idx = [code[tuple(r)] for r in H.tolist() if tuple(r) in code]
        if best_hint is None or len(idx) > len(best_hint):
            best_hint = idx
    if best_hint is not None:
        hs = set(best_hint)
        for i in range(n):
            model.AddHint(x[i], 1 if i in hs else 0)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tl
    solver.parameters.num_search_workers = workers
    t0 = time.time()
    st = solver.Solve(model)
    sol = [i for i in range(n) if solver.Value(x[i])]
    res = {"file": path, "n": n, "m": int(len(E)), "cube_cliques": ncl, "extra_edge_cons": nedge_extra,
           "status": solver.StatusName(st), "alpha_lb": int(round(solver.ObjectiveValue())),
           "alpha_ub": int(np.floor(solver.BestObjectiveBound() + 1e-6)), "secs": time.time() - t0,
           "hint_size": None if best_hint is None else len(best_hint)}
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    np.savetxt(out.replace(".json", "_mis.txt"), P[sol], fmt="%d")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
