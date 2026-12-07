#!/usr/bin/env python3
"""
Wedge C Probe 13:
1. Universal ALL-FIELD support-SAT check (rules 1+2, valid over EVERY field F!) for:
   - minrk_F(C_5^2) <= 6  (is minrk_F(C_5^2) >= 7 provable by pure support-SAT over ALL fields?)
   - minrk_F(C_7^2 \ N[0]) <= 10 (if INFEASIBLE => PERMANENTLY KILLS (10, 1, 0) on C_7^2 over EVERY field F!!)
   - minrk_F(C_7^2) <= 12 (does pure support-SAT already give minrk_F(C_7^2) >= 13?)
2. Check (C_7^c)^2 swap graph + Theorem B-Iter for (2,2,1), (3,2,0), (4,1,0), plus L-BFGS SR_R((C_7^c)^2) <= 5!
3. Check available PySAT solvers & test PySAT exact SR_{F_2}(C_5^2) <= 6 (2-type & 3-type)!
"""
import itertools
import time
from collections import deque
import numpy as np
from ortools.sat.python import cp_model
import pysat.solvers as ps

from wc_probe5_theorem_b_residual import (
    make_cycle_pow, induced_subgraph, exact_alpha_and_witness, check_minrk_eq_alpha_all_fields
)
from wc_probe12_grand_tests import make_c7c_sq


def all_field_support_sat(name, adj, I_base, target_r, time_limit=15.0):
    """
    100% FIELD-INDEPENDENT necessary condition for minrk_F(G) <= target_r!
    Normalizes A[I_base] = [I_alpha | 0], B[I_base] = [I_alpha | 0] (valid over EVERY field F!).
    Rules:
      - Diagonal: for every v not in I_base, sum_c (nzA[v,c] & nzB[v,c]) >= 1
      - Non-edge (u, v): sum_c (nzA[u,c] & nzB[v,c]) != 1
    Wait: ALSO add the 2x2 non-edge cancellation rule? First test rules 1+2 alone!
    """
    n = len(adj)
    alpha = len(I_base)
    i_set = set(I_base)
    outside = [v for v in range(n) if v not in i_set]
    extra = list(range(alpha, target_r))

    m = cp_model.CpModel()
    nzA, nzB = {}, {}
    cols = {}
    for v in outside:
        cols[v] = [k for k, u in enumerate(I_base) if adj[v][u]] + extra
        for c in cols[v]:
            nzA[(v, c)] = m.NewBoolVar(f"a_{v}_{c}")
            nzB[(v, c)] = m.NewBoolVar(f"b_{v}_{c}")
    for v in outside:
        ds = []
        for c in cols[v]:
            p = m.NewBoolVar(f"d_{v}_{c}")
            m.AddBoolAnd([nzA[(v, c)], nzB[(v, c)]]).OnlyEnforceIf(p)
            m.AddBoolOr([nzA[(v, c)].Not(), nzB[(v, c)].Not()]).OnlyEnforceIf(p.Not())
            ds.append(p)
        m.Add(sum(ds) >= 1)
    for u in outside:
        for v in outside:
            if u == v or adj[u][v]:
                continue
            common = [c for c in cols[u] if c in cols[v]]
            if not common:
                continue
            ps_list = []
            for c in common:
                p = m.NewBoolVar(f"e_{u}_{v}_{c}")
                m.AddBoolAnd([nzA[(u, c)], nzB[(v, c)]]).OnlyEnforceIf(p)
                m.AddBoolOr([nzA[(u, c)].Not(), nzB[(v, c)].Not()]).OnlyEnforceIf(p.Not())
                ps_list.append(p)
            sv = sum(ps_list)
            iz = m.NewBoolVar(f"z_{u}_{v}")
            m.Add(sv == 0).OnlyEnforceIf(iz)
            m.Add(sv >= 2).OnlyEnforceIf(iz.Not())
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    print(f"  ALL-FIELD Support-SAT {name:20s} r={target_r:2d} (alpha={alpha}): {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    return st


def test_c7c_sq_full():
    print("\n=== 2. Full Delta=1 Anatomy of (C_7^c)^2 (49v, alpha=4, minrk>=6) ===", flush=True)
    pts, adj, mask = make_c7c_sq()
    N = 49
    non_adj = [((1 << N) - 1) ^ (mask[i] | (1 << i)) for i in range(N)]
    # Enumerate ALL 4-ISs of (C_7^c)^2!
    is4 = []
    def dfs(chosen, cand, need):
        if need == 0:
            is4.append(tuple(chosen)); return
        if cand.bit_count() < need: return
        c = cand
        while c:
            lsb = c & -c; v = lsb.bit_length() - 1; c ^= lsb
            rem = c & non_adj[v]
            if rem.bit_count() >= need - 1:
                chosen.append(v); dfs(chosen, rem, need - 1); chosen.pop()
    dfs([], (1 << N) - 1, 4)
    print(f"  Total 4-ISs in (C_7^c)^2: {len(is4)}", flush=True)
    # Swap graph & non-edge coverage!
    swap_adj = [set() for _ in range(N)]
    ne_cov = set()
    for I in is4:
        sI = set(I)
        for a, b in itertools.combinations(I, 2):
            ne_cov.add((min(a, b), max(a, b)))
        for v in range(N):
            if v in sI: continue
            nb = [u for u in I if adj[v][u]]
            if len(nb) == 1:
                swap_adj[nb[0]].add(v); swap_adj[v].add(nb[0])
    tot_ne = sum(1 for i in range(N) for j in range(i + 1, N) if not adj[i][j])
    vis = [False] * N
    comps = []
    for i in range(N):
        if not vis[i]:
            q = deque([i]); vis[i] = True; c = []
            while q:
                x = q.popleft(); c.append(x)
                for y in swap_adj[x]:
                    if not vis[y]: vis[y] = True; q.append(y)
            comps.append(c)
    print(f"  Non-edges in 4-IS: {len(ne_cov)}/{tot_ne}, Swap degs={sorted({len(s) for s in swap_adj})}, comps={[len(c) for c in comps]}", flush=True)
    # Check |K|=2 for (2,2,1) on (C_7^c)^2!
    is4_0 = [I for I in is4 if 0 in I]
    orb2 = {}
    for y in range(1, N):
        if not adj[0][y]:
            a, b = pts[y]
            key = tuple(sorted([min(a, 7 - a), min(b, 7 - b)]))
            if key not in orb2:
                orb2[key] = y
    print("  |K|=2 ((2,2,1) test on (C_7^c)^2, alpha_res=2):", flush=True)
    for key, y in sorted(orb2.items()):
        K = (0, y)
        rv = [v for v in range(N) if v not in K and not adj[v][0] and not adj[v][y]]
        sub = induced_subgraph(adj, rv)
        ar, wr = exact_alpha_and_witness(sub)
        st_all = check_minrk_eq_alpha_all_fields(sub, wr)
        print(f"    K={{(0,0), {pts[y]}}} (orb {key}): |V_res|={len(rv):2d}, alpha={ar}, ALL-FIELD(rk=={ar})={st_all}", flush=True)


def check_pysat_solvers():
    print("\n=== 3. Available PySAT Solvers ===", flush=True)
    for name in ['cadical195', 'cadical153', 'glucose4', 'glucose42', 'minisat22', 'maplechrono', 'lingeling', 'mergesat3']:
        try:
            with ps.Solver(name=name) as s:
                s.add_clause([1, 2])
                if s.solve():
                    print(f"  HAS PySAT solver: {name}", flush=True)
        except Exception:
            pass


if __name__ == "__main__":
    print("=== 1. ALL-FIELD Support-SAT Checks ===", flush=True)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    all_field_support_sat("C_5^2", adj5, I5, 6, time_limit=15.0)

    pts7, adj7, _ = make_cycle_pow(7, 2)
    rv7 = [v for v in range(1, 49) if not adj7[0][v]]
    sub7 = induced_subgraph(adj7, rv7)
    _, w7 = exact_alpha_and_witness(sub7)
    all_field_support_sat("C_7^2 \\ N[0] (40v)", sub7, w7, 10, time_limit=15.0)

    # Also C_7^2 at r=11 (reproducing MinrankLower.lean!) and r=12!
    _, w7_full = exact_alpha_and_witness(adj7)
    all_field_support_sat("C_7^2 (49v)", adj7, w7_full, 11, time_limit=15.0)
    all_field_support_sat("C_7^2 (49v)", adj7, w7_full, 12, time_limit=15.0)

    test_c7c_sq_full()
    check_pysat_solvers()
