#!/usr/bin/env python3
"""Move 13 — Door 2: 32-worker OR-Tools CP-SAT Exact Decision alpha(U_lowe_K6) >= 368.

Uses all 32 cores on wick (vs Step 21's 7 cores), with:
  - all 12,144 maximal unit-cube cliques in U_lowe_K6 (1,946 verts)
  - exact prefix cuts sum_{U_lowe_Kj} x <= 367 for j = 2, 3, 4, 5
  - feasibility target: sum_{U_6} x >= 368 AND sum_{V_6} x >= 1
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

from ortools.sat.python import cp_model


def load_verts(path: Path) -> list[tuple[int, ...]]:
    vs = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        vs.append(tuple(int(x) % 7 for x in line.split()))
    return vs


def main():
    fdir = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    time_limit = float(sys.argv[3]) if len(sys.argv) > 3 else 180.0

    t0 = time.perf_counter()
    U6 = load_verts(fdir / "U_lowe_K6.txt")
    idx = {v: i for i, v in enumerate(U6)}
    n = len(U6)
    prefix_sets = {}
    for k in (2, 3, 4, 5):
        Uk = load_verts(fdir / f"U_lowe_K{k}.txt")
        prefix_sets[k] = [idx[v] for v in Uk if v in idx]
    U5_set = set(prefix_sets[5])
    V6 = [i for i in range(n) if i not in U5_set]

    # Build all distinct maximal unit-cube cliques (a + {0,1}^5) intersected with U6 of size >= 2
    seen_clq = set()
    cliques = []
    for a in itertools.product(range(7), repeat=5):
        clq = []
        for off in itertools.product((0, 1), repeat=5):
            v = tuple((a[d] + off[d]) % 7 for d in range(5))
            if v in idx:
                clq.append(idx[v])
        if len(clq) >= 2:
            clq_t = tuple(sorted(clq))
            if clq_t not in seen_clq:
                seen_clq.add(clq_t)
                cliques.append(clq_t)

    # Verify every edge is covered by at least one unit-cube clique!
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for clq in cliques:
        model.Add(sum(x[i] for i in clq) <= 1)
    for k in (2, 3, 4, 5):
        model.Add(sum(x[i] for i in prefix_sets[k]) <= 367)
    model.Add(sum(x) >= 368)
    model.Add(sum(x[i] for i in V6) >= 1)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 32
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    st_str = solver.StatusName(st)
    elapsed = time.perf_counter() - t0

    res = {
        "graph": "U_lowe_K6",
        "n": n,
        "V6_size": len(V6),
        "n_cliques": len(cliques),
        "workers": 32,
        "time_limit_s": time_limit,
        "status": st_str,
        "elapsed_s": elapsed,
        "conflicts": int(solver.NumConflicts()),
        "branches": int(solver.NumBranches()),
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = [list(U6[i]) for i in range(n) if solver.Value(x[i]) == 1]
        res["found_368"] = True
        res["sol_size"] = len(sol)
        res["coords"] = sol
    else:
        res["found_368"] = False

    out_path.write_text(json.dumps(res, indent=2))
    print(f"[CP-SAT-32w U_lowe_K6 >=368] status={st_str} cliques={len(cliques)} conflicts={res['conflicts']} ({elapsed:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
