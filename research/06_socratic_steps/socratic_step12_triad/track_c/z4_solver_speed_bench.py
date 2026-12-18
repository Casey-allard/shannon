#!/usr/bin/env python3
"""Quick 20s benchmark of HiGHS MILP vs CP-SAT(+tube1) vs CP-SAT(linearization/branching) on k11_u67 (rem=344)."""
from __future__ import annotations
import json, math, os, time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import sys
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c")
from z4_exact_decider import build_z4_exact, solve_lp_sub


def main():
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts

    # Reconstruct k11_u67 from greedy_LP_kill order!
    rem_orbs = list(spec["N_orbits"])
    ord_B = []
    forb_B = set()
    while rem_orbs:
        avail = [v for v in range(n) if v not in forb_B]
        lp_cur, x_cur = solve_lp_sub(avail, [], all_lp)
        if lp_cur < 27.0 - 1e-6:
            ord_B.extend(sorted(rem_orbs, key=lambda o: (-len(o), -len(adj[o[0]]))))
            break
        amap = {u: i for i, u in enumerate(avail)}
        best_idx = max(range(len(rem_orbs)), key=lambda i: (sum(float(x_cur[amap[u]]) for u in rem_orbs[i] if u in amap), len(rem_orbs[i]), len(adj[rem_orbs[i][0]])))
        chosen = rem_orbs.pop(best_idx)
        ord_B.append(chosen)
        forb_B |= set(chosen)

    forb = set()
    for k in range(11):
        forb |= set(ord_B[k])
    u0 = ord_B[11][0]
    rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
    print(f"Testing k=11 u0={u0} rem={len(rem)}", flush=True)
    rmap = {u: i for i, u in enumerate(rem)}

    # Test 1: HiGHS MILP (2 threads, 15s) with cliques + slab3 + slab2 + tube1!
    t1 = time.time()
    r_i, c_i, v_i, rhs_i = [], [], [], []
    ci = 0
    for ents, b in clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts:
        c0 = sum(c for u, c in ents if u == u0)
        b_eff = b - c0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub or sum(c for _, c in sub) <= b_eff:
            continue
        for idx, c in sub:
            r_i.append(ci); c_i.append(idx); v_i.append(float(c))
        rhs_i.append(float(b_eff))
        ci += 1
    A = coo_matrix((v_i, (r_i, c_i)), shape=(ci, len(rem))).tocsc()
    res = milp(
        c=-np.ones(len(rem)),
        integrality=np.ones(len(rem)),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, -np.inf, np.array(rhs_i)),
        options={"time_limit": 15.0, "mip_rel_gap": 0.0, "mip_abs_gap": 0.99},
    )
    print(f"  [HiGHS MILP all_cuts 15s] status={res.status} ({res.message}) fun={res.fun} ({time.time()-t1:.2f}s)", flush=True)

    # Test 2: CP-SAT with clq + slab3 + slab2 + tube1 (4 workers, 15s)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(rem))]
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)
    for ents, b in slab3_cuts + slab2_cuts + tube1_cuts:
        c0 = sum(c for u, c in ents if u == u0)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > b - c0:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b - c0))
    m.Add(sum(x) >= 26)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 15.0
    st = s.Solve(m)
    print(f"  [CP-SAT +tube1 (4w, 15s)] status={s.StatusName(st)} branches={s.NumBranches():,} ({s.WallTime():.2f}s)", flush=True)

    # Test 3: CP-SAT MAXIMIZE (no sum>=26 constraint, using LP dual bound!) with slab3 + slab2 + tube1!
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"x{i}") for i in range(len(rem))]
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m2.AddAtMostOne(x2[i] for i in sub)
    for ents, b in slab3_cuts + slab2_cuts + tube1_cuts:
        c0 = sum(c for u, c in ents if u == u0)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > b - c0:
            m2.Add(sum(c * x2[idx] for idx, c in sub) <= int(b - c0))
    m2.Maximize(sum(x2))
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 4
    s2.parameters.max_time_in_seconds = 15.0
    s2.parameters.linearization_level = 2
    st2 = s2.Solve(m2)
    print(f"  [CP-SAT MAX+lin2+tube1 (4w, 15s)] status={s2.StatusName(st2)} obj={s2.ObjectiveValue() if st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None} ub={s2.BestObjectiveBound():.4f} branches={s2.NumBranches():,} ({s2.WallTime():.2f}s)", flush=True)


if __name__ == "__main__":
    main()
