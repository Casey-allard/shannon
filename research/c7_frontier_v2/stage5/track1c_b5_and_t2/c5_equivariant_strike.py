#!/usr/bin/env python3
"""
EXACT G-EQUIVARIANT FULL-C_7^5 CP-SAT STRIKE (ZERO B_5 RESTRICTION!!):
Quotients ALL 16,807 vertices of C_7^5 by pure coordinate-permutation/sign subgroups G <= D_7 wr S_5
(NO translation quotients -> outside Wall 5! Note X_tandon itself is C_5-invariant: 367 = 73*5 + 2!):
  1. G = C_5 cyclic rotation (order 5): 3,367 orbits -> hunts BOTH alpha=368 (73*5+3) AND new C_5-sym 367-crystals with |S1|>=15!
  2. G = C_6 (3-cycle + 2-cycle in S_5, order 6): ~2,800 orbits -> hunts 368 (61*6+2) & high-S1 367 (61*6+1)!
  3. G = D_5 (order 10): ~1,700 orbits -> fast exact check for 368/367!
  4. G = C_4 (4-cycle in S_5, order 4): ~4,200 orbits -> hunts 368 (92*4) & high-S1 367!
  5. G = C_5_signed_flip (order 5 with non-trivial shift or sign): extra distinct orbits!
"""
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    BASE_DIR, build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, log
)
from b5_phase_torus_strike import profile_crystal


def build_group_elements(gens):
    """Generate subgroup of D_7 wr S_5 from list of functions v_tuple -> v_tuple."""
    # Represent group elements by their action on 5 basis points + origin? Easier: apply to 6 test points!
    test_pts = [(0,0,0,0,0), (1,0,0,0,0), (0,1,0,0,0), (0,0,1,0,0), (0,0,0,1,0), (0,0,0,0,1)]
    def sig(f): return tuple(f(p) for p in test_pts)
    id_fn = lambda v: v
    elems = {sig(id_fn): id_fn}
    queue = [id_fn]
    while queue:
        cur = queue.pop(0)
        for g in gens:
            nxt = (lambda f1, f2: lambda v: f1(f2(v)))(g, cur)
            s = sig(nxt)
            if s not in elems:
                elems[s] = nxt
                queue.append(nxt)
    return list(elems.values())


def solve_equivariant(name, gens, adj, max_time=35.0, target_367_s1=False):
    elems = build_group_elements(gens)
    order = len(elems)
    # Build orbits over all 16,807 vertices
    visited = np.zeros(16807, dtype=bool)
    orbits = []
    for u in range(16807):
        if visited[u]: continue
        cu = decode5(u)
        orb = sorted(set(encode5(f(cu)) for f in elems))
        for x in orb: visited[x] = True
        # Check internal independence of orbit!
        if verify_indep5_ids(orb, adj):
            orbits.append(orb)

    M = len(orbits)
    # Build vertex -> orbit map
    v2o = np.full(16807, -1, dtype=np.int32)
    for oi, orb in enumerate(orbits):
        for x in orb: v2o[x] = oi

    # Build orbit conflict edges (only need to check neighbors of first vertex of each orbit!)
    edge_set = set()
    for oi, orb in enumerate(orbits):
        u0 = orb[0]
        for nb in adj[u0]:
            oj = int(v2o[nb])
            if oj > oi:
                edge_set.add((oi, oj))
            elif 0 <= oj < oi:
                edge_set.add((oj, oi))
    edges = sorted(edge_set)
    weights = [len(orb) for orb in orbits]

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"o_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)
    model.Maximize(sum(weights[i] * z[i] for i in range(M)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    t0 = time.time()
    st = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(st)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        log(f"  [Equiv {name:14s} |G|={order:2d} M={M:4d} E={len(edges):6d}] {sname} ({el:.1f}s)")
        return None
    sol = []
    for i in range(M):
        if solver.Value(z[i]) == 1:
            sol.extend(orbits[i])
    sol.sort()
    assert verify_indep5_ids(sol, adj)
    c1, c2, H, _, _ = profile_crystal(sol, adj)
    mark = " *** JACKPOT 368!! ***" if len(sol) >= 368 else (" *** 367 HIT! ***" if len(sol) == 367 else "")
    log(f"  [Equiv {name:14s} |G|={order:2d} M={M:4d} E={len(edges):6d}] {sname} ({el:.1f}s) -> "
        f"alpha={len(sol):3d} cov1={c1:2d} cov2={c2:3d} H={H}{mark}")
    if len(sol) >= 367:
        outp = os.path.join(BASE_DIR, f"crystals_367/equiv_{name}_n{len(sol)}_c1_{c1:02d}.txt")
        with open(outp, "w") as fp:
            fp.write(f"# equiv {name} |G|={order} n={len(sol)} cov1={c1} cov2={c2} H={H}\n{len(sol)}\n")
            for u in sol: fp.write("%d %d %d %d %d\n" % decode5(u))
    return sol


def main():
    log("=== EXACT G-EQUIVARIANT FULL-C_7^5 CP-SAT STRIKE (ZERO B_5 RESTRICTION!) ===")
    coords, adj = build_c7_5_adj_table()

    # Subgroups of D_7 wr S_5:
    g_c5 = lambda v: (v[1], v[2], v[3], v[4], v[0])
    g_rev = lambda v: (v[4], v[3], v[2], v[1], v[0])
    g_neg = lambda v: tuple((-x) % 7 for x in v)
    g_rev_neg = lambda v: tuple((-x) % 7 for x in (v[4], v[3], v[2], v[1], v[0]))
    g_c6 = lambda v: (v[1], v[2], v[0], v[4], v[3])
    g_c6_neg = lambda v: (v[1], v[2], v[0], (-v[4]) % 7, (-v[3]) % 7)
    g_c4 = lambda v: (v[1], v[2], v[3], v[0], v[4])
    g_c4_s = lambda v: (v[1], v[2], v[3], (-v[0]) % 7, v[4])  # order 8!
    g_c5_neg = lambda v: (v[1], v[2], v[3], v[4], (-v[0]) % 7) # order 10!
    g_c5_sh = lambda v: ((v[1]+1)%7, (v[2]+1)%7, (v[3]+1)%7, (v[4]+1)%7, (v[0]+1)%7) # wait: 5-shift has order 35!
    g_c5_zsum = lambda v: ((v[1]+1)%7, (v[2]+6)%7, v[3], v[4], v[0]) # sum=0 mod 7 -> order 5!

    groups = [
        ("D5_pos",     [g_c5, g_rev],        20.0),
        ("D5_neg",     [g_c5, g_rev_neg],    20.0),
        ("C5_x_neg",   [g_c5, g_neg],        20.0),
        ("C10_signed", [g_c5_neg],           20.0),
        ("C8_signed",  [g_c4_s],             20.0),
        ("C6_perm",    [g_c6],               30.0),
        ("C6_signed",  [g_c6_neg],           30.0),
        ("C5_pure",    [g_c5],               45.0),
        ("C5_zsum",    [g_c5_zsum],          35.0),
        ("C4_pure",    [g_c4],               40.0),
    ]
    for name, gens, tmax in groups:
        solve_equivariant(name, gens, adj, max_time=tmax)


if __name__ == "__main__":
    main()
