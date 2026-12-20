#!/usr/bin/env python3
"""Exact MWIS solver on A2GR conflict graphs using OR-Tools CP-SAT + clique cover."""
import os
import struct
import sys
import time
import random
from ortools.sat.python import cp_model


def load_a2gr(path):
    with open(path, "rb") as f:
        magic = f.read(4)
        assert magic == b"A2GR", f"Bad magic: {magic}"
        d, H_order, pure_trans, is_abelian, total_orbits, M = struct.unpack("<6i", f.read(24))
        edge_cnt, total_surv_wt = struct.unpack("<2Q", f.read(16))
        weights = list(struct.unpack(f"<{M}i", f.read(4 * M)))
        reps = list(struct.unpack(f"<{M}I", f.read(4 * M)))
        adj = [set() for _ in range(M)]
        for a in range(M):
            (deg,) = struct.unpack("<i", f.read(4))
            if deg > 0:
                nbrs = struct.unpack(f"<{deg}i", f.read(4 * deg))
                for b in nbrs:
                    adj[a].add(b)
                    adj[b].add(a)
    return {
        "d": d,
        "H_order": H_order,
        "pure_trans": pure_trans,
        "is_abelian": is_abelian,
        "total_orbits": total_orbits,
        "M": M,
        "edge_cnt": edge_cnt,
        "total_surv_wt": total_surv_wt,
        "weights": weights,
        "reps": reps,
        "adj": adj,
    }


def edge_clique_cover(M, adj, weights, max_cliques=60000):
    """Fast greedy maximal-clique cover of edges to strengthen CP-SAT LP/SAT."""
    uncovered = [set(b for b in adj[a] if b > a) for a in range(M)]
    cliques = []
    order = sorted(range(M), key=lambda u: (len(adj[u]), weights[u]), reverse=True)
    deg = [len(adj[u]) for u in range(M)]
    for u in order:
        while uncovered[u]:
            if len(cliques) >= max_cliques:
                for b in uncovered[u]:
                    cliques.append([u, b])
                uncovered[u].clear()
                break
            v = next(iter(uncovered[u]))
            clique = [u, v]
            common = (adj[u] & adj[v]) - {u, v}
            if common:
                # Sort common by degree descending, limit inner set intersections
                cand = sorted(common, key=lambda x: deg[x], reverse=True)
                for w in cand:
                    if all(w in adj[c] for c in clique[2:]):
                        clique.append(w)
            for i in range(len(clique)):
                a = clique[i]
                for j in range(i + 1, len(clique)):
                    b = clique[j]
                    if a < b:
                        uncovered[a].discard(b)
                    else:
                        uncovered[b].discard(a)
            cliques.append(clique)
    return cliques


def greedy_warm_start(M, adj, weights, restarts=20, seed=42):
    rng = random.Random(seed)
    best_wt = 0
    best_set = []
    for r in range(restarts):
        if r == 0:
            order = sorted(range(M), key=lambda u: (weights[u] / (len(adj[u]) + 1.0), weights[u]), reverse=True)
        elif r == 1:
            order = sorted(range(M), key=lambda u: (weights[u], -len(adj[u])), reverse=True)
        else:
            order = sorted(range(M), key=lambda u: (weights[u] / (len(adj[u]) + 1.0)) * (0.5 + rng.random()), reverse=True)
        blocked = [False] * M
        sol = []
        tot = 0
        for u in order:
            if not blocked[u]:
                sol.append(u)
                tot += weights[u]
                blocked[u] = True
                for v in adj[u]:
                    blocked[v] = True
        if tot > best_wt:
            best_wt = tot
            best_set = sol
    return best_wt, best_set


def solve_graph(path, time_limit=30.0, workers=10, min_target=0, verbose=True, warm_file=None):
    import subprocess
    t0 = time.time()
    g = load_a2gr(path)
    M = g["M"]
    weights = g["weights"]
    adj = g["adj"]
    if M == 0:
        return {"status": "EMPTY", "obj": 0, "bound": 0, "selected_reps": [], "meta": g}

    coset_fast_bin = os.path.join(os.path.dirname(os.path.abspath(__file__)), "coset_fast")
    if os.path.exists(coset_fast_bin) and M > 0:
        prep_file = path + ".prep"
        subprocess.run(
            [coset_fast_bin, "prep_cpsat", path, "500", prep_file, str(min(10, workers))],
            check=True,
        )
        lines = open(prep_file).read().splitlines()
        warm_parts = lines[0].split()
        warm_wt = int(warm_parts[1])
        warm_sol = [int(x) for x in warm_parts[2:]]
        cliques = [[int(x) for x in ln.split()] for ln in lines[1:] if ln.strip()]
        try:
            os.remove(prep_file)
        except OSError:
            pass
    else:
        warm_wt, warm_sol = greedy_warm_start(M, adj, weights, restarts=30)
        cliques = edge_clique_cover(M, adj, weights)
    if warm_file:
        warm_sol=[]
        for ln in open(warm_file):
            ln=ln.strip()
            if ln: warm_sol.append(int(ln))
        warm_wt=sum(weights[i] for i in warm_sol)
    t_prep = time.time() - t0

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(M)]
    for c in cliques:
        if len(c) == 2:
            model.AddBoolOr([x[c[0]].Not(), x[c[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in c])

    model.Maximize(sum(weights[i] * x[i] for i in range(M)))

    warm_set = set(warm_sol)
    for i in range(M):
        model.AddHint(x[i], 1 if i in warm_set else 0)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = min(10, workers)
    solver.parameters.max_time_in_seconds = time_limit
    # If min_target > 0, no cutoffs needed unless user wants lower bound constraint

    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    obj = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else warm_wt
    bnd = int(round(solver.BestObjectiveBound())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else g["total_surv_wt"]
    sel_idx = [i for i in range(M) if solver.Value(x[i]) == 1] if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else warm_sol
    sel_reps = [g["reps"][i] for i in sel_idx]

    if verbose:
        print(
            f"[CP-SAT] M={M} edges={g['edge_cnt']} cliques={len(cliques)} "
            f"warm={warm_wt} status={st_name} obj={obj} ub={bnd} "
            f"time={time.time()-t0:.2f}s (prep={t_prep:.2f}s)"
        )
    return {
        "status": st_name,
        "obj": obj,
        "bound": bnd,
        "warm_wt": warm_wt,
        "selected_idx": sel_idx,
        "selected_reps": sel_reps,
        "cliques": len(cliques),
        "meta": {k: v for k, v in g.items() if k not in ("adj", "weights", "reps")},
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: solve_mwis.py <graph.a2gr> [time_limit=30] [out_reps.txt]")
        sys.exit(1)
    gpath = sys.argv[1]
    tlim = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
    out_reps = sys.argv[3] if len(sys.argv) > 3 else None
    warm_file = sys.argv[4] if len(sys.argv) > 4 else None
    res = solve_graph(gpath, time_limit=tlim, workers=10, verbose=True, warm_file=warm_file)
    if out_reps:
        with open(out_reps, "w") as f:
            for r in res["selected_reps"]:
                f.write(f"{r}\n")
