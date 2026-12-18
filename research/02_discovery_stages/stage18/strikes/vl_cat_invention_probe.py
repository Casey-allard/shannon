#!/usr/bin/env python3
"""
Round 1 Invention Prototype: VL-CAT (Variable-Length Catalytic Automaton / Matrix-Kraft Fusion)
Tests TWO concrete VL-CAT mechanisms against pure LB-1 (K_1 root) and pure LB-2 (k=1):
  1. Multi-Length Catalytic Hole-Punching on H_0 = C_5 (d1=1, d2=2):
     Compare pure LB-1 (d1=1, d2=2 -> rho=3.000) and pure LB-2 (H_0=C_5, k=1 -> rho=3.000)
     against VL-CAT on H_0=C_5 (1-step catalytic core E_1 + 2-step residual E_2 in R(C_5, E_1) x C_7 x C_5)!
  2. Partial-Moat Catalytic Bridge on Q_tot = Q_0 U Q_mid (e.g. C_5 + partial bipartite B + C_7^c,
     allowing BOTH length-1 loops on C_5 AND length-2 loops C_5 <-> C_7^c simultaneously!).
     Every witness is verified 100% sound via exact Confusion-DAG BFS (Stage17LB criterion)!
"""
import itertools
import json
import math
import time
from collections import deque
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C

def graph_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    return A

def graph_c7c():
    A = np.ones((7, 7), dtype=np.int8)
    np.fill_diagonal(A, 0)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 0
    return A

def verify_root_pinned_bfs(nQ, edges, q0=0):
    adj = [[] for _ in range(nQ)]
    for u, a, v in edges: adj[u].append((v, a))
    n2 = nQ * nQ
    vis = bytearray(2 * n2)
    start = 2 * (q0 * nQ + q0); target = start + 1
    vis[start] = 1; dq = deque([start])
    while dq:
        st = dq.popleft(); sp = st & 1; u, v = divmod(st >> 1, nQ)
        for u2, s1 in adj[u]:
            for v2, s2 in adj[v]:
                df = (s1 - s2) % 7
                if df == 0 or df == 1 or df == 6:
                    esp = 1 if (sp or u != v or u2 != v2 or s1 != s2) else 0
                    nxt = 2 * (u2 * nQ + v2) + esp
                    if nxt == target: return False
                    if not vis[nxt]: vis[nxt] = 1; dq.append(nxt)
    return True

def matrix_kraft_root(A1, d1, A2, d2):
    """Find unique lambda > 1 solving rho(A1 / lam^d1 + A2 / lam^d2) = 1 via bisection."""
    lo, hi = 1.0001, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        M = A1 / (mid ** d1) + A2 / (mid ** d2)
        r = float(np.max(np.abs(np.linalg.eigvals(M))))
        if r >= 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def test_vlcat_c5_d1_d2():
    """
    VL-CAT Test 1: H_0 = C_5, lengths (d1=1, d2=2).
    Pick a sparse core E_1 in I(C_5^c x C_7 x C_5), punch N_{C_5^c x C_7}[pi_{1,2}(E_1)],
    and solve EXACT CP-SAT for E_2 in I(R(C_5, E_1) x C_7 x C_5)!
    """
    print("=== VL-CAT TEST 1: H_0 = C_5, MULTI-LENGTH (d1=1, d2=2) CATALYTIC HOLE-PUNCH ===", flush=True)
    H = graph_c5()
    Hc = complement(H)
    # Build C_5^c x C_7 (35 vertices)
    # Pick a symmetric core E_1 of size 5 (one short 1-letter transition per state of C_5!):
    # Wait: {(i, a_i, v_i)} must be independent in C_5^c x C_7 x C_5!
    # E.g. E_1 = {(i, 0, i) for i in range(5)} -> check: i != j in C_5^c means (i-j)%5 in {2,3},
    # so in C_5 (i,j) is NON-adjacent! Thus {(i, 0, i)} is 100% independent in C_5^c x C_7 x C_5!!
    # WAIT: its pi_{1,2} shadow is {(i, 0) : i=0..4}, which blocks ALL of C_5 x {6,0,1} (leaving C_5 x {2,3,4,5} = 20 verts -> trivial!).
    # INSTEAD, punch ONLY 1 or 2 states of C_5!!
    # E.g., E_1 = {(0, 0, 0)} (1 short edge on state 0!) -> pi_{1,2}(E_1) = {(0, 0)}.
    # What is N_{C_5^c x C_7}[(0, 0)]? In C_5^c, N[0] = {0, 2, 3} (3 states, NOT all 5!! States 1 and 4 are UNTOUCHED!!).
    # So ONLY 3 * 3 = 9 of 35 vertices are punched, leaving |R| = 26 vertices!!
    # Even better: test ALL small cores E_1 of sizes 1, 2, 3, 5 (including diagonal & non-diagonal)!
    best = (0.0, None)
    cores = [
        ("1-edge (0,0,0)", [(0, 0, 0)]),
        ("2-edge (0,0,0),(1,0,1)", [(0, 0, 0), (1, 0, 1)]),
        ("2-edge (0,0,0),(0,3,0)", [(0, 0, 0), (0, 3, 0)]),
        ("3-edge (0,0,0),(0,2,0),(0,4,0)", [(0, 0, 0), (0, 2, 0), (0, 4, 0)]),
        ("5-edge diag (i,0,i)", [(i, 0, i) for i in range(5)]),
        ("2-edge shift (0,0,1),(1,3,2)", [(0, 0, 1), (1, 3, 2)]),
    ]
    for cname, E1 in cores:
        # Check E1 independent in Hc x C_7 x H
        ok = True
        for i1 in range(len(E1)):
            for i2 in range(i1 + 1, len(E1)):
                u1, a1, v1 = E1[i1]; u2, a2, v2 = E1[i2]
                if (u1 == u2 or Hc[u1, u2]) and (min((a1-a2)%7, (a2-a1)%7) <= 1) and (v1 == v2 or H[v1, v2]):
                    ok = False
        if not ok:
            continue
        # Residual R = (Hc x C_7) \ N[pi_{1,2}(E1)]
        R_verts = []
        for u in range(5):
            for a in range(7):
                blocked = False
                for u1, a1, _ in E1:
                    if (u == u1 or Hc[u, u1]) and min((a - a1) % 7, (a1 - a) % 7) <= 1:
                        blocked = True; break
                if not blocked:
                    R_verts.append((u, a))
        # Solve exact CP-SAT on R x C_7 x C_5 (|R| * 35 vars <= 910 vars -> <1s!)
        nR = len(R_verts)
        m = cp_model.CpModel()
        x = [[[m.NewBoolVar(f"x_{i}_{b}_{v}") for v in range(5)] for b in range(7)] for i in range(nR)]
        # Pairwise/clique constraints on R x C_7 x C_5
        # Use cliques of C_5^c x C_7 x C_7 x C_5 restricted to R!
        clq_Hc = [(i, (i+2)%5) for i in range(5)]
        clq_H = [(i, (i+1)%5) for i in range(5)]
        clq_7 = [(a, (a+1)%7) for a in range(7)]
        posR = {ua: i for i, ua in enumerate(R_verts)}
        for cU in clq_Hc:
            for cA in clq_7:
                r_in = [posR[(u, a)] for u in cU for a in cA if (u, a) in posR]
                if not r_in: continue
                for cB in clq_7:
                    for cV in clq_H:
                        lits = [x[ri][b][v] for ri in r_in for b in cB for v in cV]
                        if len(lits) >= 2:
                            m.Add(sum(lits) <= 1)
        m.Maximize(sum(x[i][b][v] for i in range(nR) for b in range(7) for v in range(5)))
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 6.0; s.parameters.num_search_workers = 4
        st = s.Solve(m)
        A1 = np.zeros((5, 5), dtype=np.float64)
        for u, a, v in E1: A1[u, v] += 1.0
        A2 = np.zeros((5, 5), dtype=np.float64)
        E2 = []
        for i in range(nR):
            u, a = R_verts[i]
            for b in range(7):
                for v in range(5):
                    if s.Value(x[i][b][v]):
                        A2[u, v] += 1.0
                        E2.append((u, a, b, v))
        lam = matrix_kraft_root(A1, 1, A2, 2)
        # Verify by compiling to explicit 1-step automaton and running exact BFS soundness!
        # States: 0..4 = Q_0; plus intermediate states for distinct (u, a) in E2 (Wait: to compile cleanly,
        # each (u, a) in R_verts gets its own intermediate state! Let's check soundness on root=0..4!)
        mid_map = {}
        exp_edges = [(u, a, v) for (u, a, v) in E1]
        for (u, a, b, v) in E2:
            if (u, a) not in mid_map:
                mid_map[(u, a)] = 5 + len(mid_map)
                exp_edges.append((u, a, mid_map[(u, a)]))
            exp_edges.append((mid_map[(u, a)], b, v))
        n_tot = 5 + len(mid_map)
        # Check spectral radius of expanded 1-step matrix matches matrix_kraft_root!
        M_exp = np.zeros((n_tot, n_tot), dtype=np.float64)
        for u, _, v in exp_edges: M_exp[u, v] += 1.0
        rho_exp = float(np.max(np.abs(np.linalg.eigvals(M_exp))))
        ok_bfs = all(verify_root_pinned_bfs(n_tot, exp_edges, q0) for q0 in range(5))
        print(f"  {cname:30s} | |R|={nR:2d} | |E2|={len(E2):3d} ({s.StatusName(st):8s}) | lam_MK={lam:.6f} | rho_exp={rho_exp:.6f} | BFS_all5={ok_bfs}", flush=True)
        if rho_exp > best[0]:
            best = (rho_exp, (cname, nR, len(E1), len(E2), rho_exp, ok_bfs))
    return best

def test_vlcat_partial_moat_12state():
    """
    VL-CAT Test 2: Partial-Moat Catalytic Bridge on 12 states Q = C_5 U C_7^c!
    Instead of full join C_5 v C_7^c (Stage 17: purely 2-step bipartite, rho = 3.162278),
    delete a subset of cross-edges between C_5 and C_7^c in H_tot (creating a partial soft moat!),
    allowing BOTH length-1 self-loops AND length-2/3 catalytic bridges in H_tot^c x C_7 x H_tot!
    """
    print("\n=== VL-CAT TEST 2: PARTIAL-MOAT SOFT-BRIDGE AUTOMATON ON 12 STATES (C_5 + B + C_7^c) ===", flush=True)
    A5 = graph_c5()
    A7c = graph_c7c()
    results = []
    # Test interpolation densities p_bridge of edges between C_5 and C_7^c in H_tot:
    # p=1.0 is full join C_5 v C_7^c; p=0.0 is disjoint union C_5 U C_7^c; intermediate B are Partial Soft Moats!
    configs = [
        ("full_join (Stage17 baseline)", np.ones((5, 7), dtype=np.int8)),
        ("soft_moat_circ_band4", np.array([[1 if (i - j) % 7 in (0, 1, 2, 3) else 0 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("soft_moat_circ_band5", np.array([[1 if (i - j) % 7 in (0, 1, 2, 3, 4) else 0 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("soft_moat_1hole (drop 1 row)", np.vstack([np.zeros((1, 7), dtype=np.int8), np.ones((4, 7), dtype=np.int8)])),
        ("soft_moat_2x3_window", np.array([[0 if (i < 2 and j < 3) else 1 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("disjoint_union (reverse moat)", np.zeros((5, 7), dtype=np.int8)),
    ]
    for name, B in configs:
        H = np.zeros((12, 12), dtype=np.int8)
        H[:5, :5] = A5
        H[5:, 5:] = A7c
        H[:5, 5:] = B
        H[5:, :5] = B.T
        Hc = complement(H)
        # Exact CP-SAT on Hc x C_7 x H (12*7*12 = 1008 vars!) with 2 Perron iterations!
        # Find maximal cliques via Bron-Kerbosch
        def bk_clq(adj):
            n = adj.shape[0]; nb = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]; out = []
            def rec(R, P, X):
                if not P and not X: out.append(tuple(sorted(R))); return
                u = max(P | X, key=lambda v: len(P & nb[v]))
                for v in list(P - nb[u]):
                    rec(R | {v}, P & nb[v], X & nb[v]); P.remove(v); X.add(v)
            rec(set(), set(range(n)), set()); return out
        cL = bk_clq(Hc); cR = bk_clq(H); c7 = [(a, (a+1)%7) for a in range(7)]

        def solve_w(W_uv, tlim=8.0):
            m = cp_model.CpModel()
            x = [[[m.NewBoolVar(f"x_{u}_{a}_{v}") for v in range(12)] for a in range(7)] for u in range(12)]
            for cl in cL:
                for ca in c7:
                    for cr in cR:
                        m.Add(sum(x[u][a][v] for u in cl for a in ca for v in cr) <= 1)
            if W_uv is None:
                m.Maximize(sum(x[u][a][v] for u in range(12) for a in range(7) for v in range(12)))
            else:
                m.Maximize(sum(int(W_uv[u, v]) * x[u][a][v] for u in range(12) for a in range(7) for v in range(12)))
            s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tlim; s.parameters.num_search_workers = 4
            st = s.Solve(m)
            edges = [(u, a, v) for u in range(12) for a in range(7) for v in range(12) if s.Value(x[u][a][v])]
            M = np.zeros((12, 12), dtype=np.float64)
            for u, a, v in edges: M[u, v] += 1.0
            rho = float(np.max(np.abs(np.linalg.eigvals(M))))
            return s.StatusName(st), len(edges), rho, M, edges

        st, nE, rho, M, ed = solve_w(None, tlim=8.0)
        # 2 Perron iterations
        best_rho, best_ed, best_M = rho, ed, M
        for it in range(2):
            r = np.ones(12)/12; l = np.ones(12)/12; Mp = best_M + 1e-4*np.eye(12)
            for _ in range(150): r = Mp@r; r/=np.linalg.norm(r); l = Mp.T@l; l/=np.linalg.norm(l)
            W = np.maximum(1, np.round(500.0 * np.outer(np.abs(l), np.abs(r)) / (np.max(np.outer(np.abs(l), np.abs(r))) + 1e-12))).astype(np.int32)
            _, nE2, rho2, M2, ed2 = solve_w(W, tlim=6.0)
            if rho2 > best_rho + 1e-9:
                best_rho, best_ed, best_M = rho2, ed2, M2
        n_diag = int(best_M[:5, :5].sum() + best_M[5:, 5:].sum())
        n_cross = int(best_M[:5, 5:].sum() + best_M[5:, :5].sum())
        ok_bfs = all(verify_root_pinned_bfs(12, best_ed, q0) for q0 in range(12))
        per = int(np.sum(np.abs(np.abs(np.linalg.eigvals(best_M)) - best_rho) < 1e-5))
        print(f"  {name:30s} | |E|={len(best_ed):2d} (diag={n_diag:2d}, cross={n_cross:2d}) | rho={best_rho:.6f} | per={per} | BFS_all12={ok_bfs}", flush=True)
        results.append({"name": name, "E": len(best_ed), "diag": n_diag, "cross": n_cross, "rho": best_rho, "per": per, "bfs": ok_bfs})
    return results

if __name__ == "__main__":
    t0 = time.time()
    b1 = test_vlcat_c5_d1_d2()
    r2 = test_vlcat_partial_moat_12state()
    (OUT / "vl_cat_invention_results.json").write_text(json.dumps({"test1_best": b1[1], "test2_partial_moat": r2}, indent=2))
    print(f"\nVL-CAT probe done in {time.time()-t0:.2f}s", flush=True)
