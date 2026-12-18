import os
import sys
import json
import time
import itertools
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

# Exact H_6 separation and Lovasz theta_w(H_6)
LETTERS = ["B", "N", "A", "D", "H", "V"]
SEP_PAIRS = {
    (0, 4), (0, 5),
    (1, 2), (1, 3), (1, 4), (1, 5),
    (2, 3), (2, 4),
    (3, 5),
}
SEP = [[False] * 6 for _ in range(6)]
for u, v in SEP_PAIRS:
    SEP[u][v] = True
    SEP[v][u] = True
H6_EDGES = [(u, v) for u in range(6) for v in range(u + 1, 6) if not SEP[u][v]]

def solve_vartheta_h6(weights):
    w = np.array(weights, dtype=float)
    M = cp.Variable((7, 7), symmetric=True)
    x = M[0, 1:]
    Y = M[1:, 1:]
    constraints = [M >> 0, M[0, 0] == 1, cp.diag(Y) == x]
    for u, v in H6_EDGES:
        constraints.append(Y[u, v] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), np.array(x.value, dtype=float)

def build_c7_pow(d):
    verts = list(itertools.product(range(7), repeat=d))
    v2i = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    nbrs = []
    for i, v in enumerate(verts):
        nb = []
        for delta in itertools.product((-1, 0, 1), repeat=d):
            u = tuple((v[j] + delta[j]) % 7 for j in range(d))
            nb.append(v2i[u])
        nbrs.append(nb)
    return verts, v2i, nbrs

def check_chiral_c7_3():
    print("=== 1. EXACT CHIRAL CHECK ON C_7^3 (343v, alpha=33) ===", flush=True)
    verts, v2i, nbrs = build_c7_pow(3)
    N = len(verts)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    # Independence constraints
    for i in range(N):
        for j in nbrs[i]:
            if j > i:
                model.Add(x[i] + x[j] <= 1)
    # Strict chirality: x[0] = 0 and x[i] + x[-i] <= 1
    model.Add(x[0] == 0)
    for i in range(1, N):
        v = verts[i]
        nv = tuple((7 - c) % 7 for c in v)
        ni = v2i[nv]
        if ni > i:
            model.Add(x[i] + x[ni] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = 10.0
    status = solver.Solve(model)
    best_ch3 = int(round(solver.ObjectiveValue()))
    sol = [verts[i] for i in range(N) if solver.Value(x[i]) == 1]
    print(f"  Max STRICTLY CHIRAL alpha(C_7^3) = {best_ch3} (status={solver.StatusName(status)})", flush=True)
    return best_ch3, sol

def search_h6_on_c7_3():
    print("\n=== 2. EXACT PORT-RICH H_6 SEARCH ON C_7^3 (343v, target h=|H|=|V| >= 5 -> 33^2 + h^2 > 1109!) ===", flush=True)
    verts, v2i, nbrs = build_c7_pow(3)
    N = len(verts)

    # First check: fix M_min = 32 or 33, sweep h_min = 3, 5, 7, 10!
    # Also test a balanced C_5 realization (P_0..P_4 in C_5 \boxtimes C_7^3 -> alpha(C_5 \boxtimes C_7^3) = 74 known!)
    # Wait: let's optimize H_6 with non-degenerate port constraint H >= h_min, V >= h_min,
    # maximizing linear TH(H_6) proxy with large H, V!
    results = []
    for (g_name, w_int, h_min) in [
        ("bal_C5_H6_h1",  [4472, 5528, 4472, 4472, 4472, 4472], 1),
        ("mid_H6_h3",     [5500, 4500, 3800, 3800, 4400, 4400], 3),
        ("mid_H6_h5",     [6000, 4000, 3500, 3500, 4350, 4350], 5),
        ("base_grad_h3",  [6695, 3305, 3089, 3205, 4149, 4406], 3),
        ("base_grad_h6",  [6695, 3305, 3089, 3205, 4149, 4406], 6),
    ]:
        model = cp_model.CpModel()
        # x[L][i] = 1 iff vertex i is in port L
        x = [[model.NewBoolVar(f"x_{L}_{i}") for i in range(N)] for L in range(6)]
        # Constraints:
        # 1. Each port is an independent set in C_7^3
        #    Even tighter: use maximal 2^3=8-cliques (2x2x2 boxes!) in C_7^3!
        #    Wait: EVERY edge of C_7^3 is covered by the 343 2x2x2 cubes {v + {0,1}^3}!
        #    Let's check! If dist(u, w) <= 1 in every coord, they BOTH lie in a common 2x2x2 cube!
        #    That cuts 343*26/2 = 4,459 pairwise edges down to JUST 343 clique constraints!
        cubes = []
        for i, v in enumerate(verts):
            cube = [v2i[tuple((v[j] + d[j]) % 7 for j in range(3))] for d in itertools.product((0, 1), repeat=3)]
            cubes.append(cube)
        # For each cube C (an 8-clique in C_7^3!):
        # - For each letter L: sum_{u in C} x[L][u] <= 1
        # - Wait: even stronger! For every maximal clique K of complement(H_6):
        #   What are the maximal cliques of complement(H_6) (i.e. maximal independent sets of H_6!!)?
        #   They are: {B, H}, {B, V}, {N, A, D}, {N, A, H}, {N, D, V}!
        #   EVERY separation edge of H_6 is covered by these 5 cliques!
        #   AND for ANY clique K of complement(H_6) and ANY 2x2x2 cube C of C_7^3,
        #   K x C is a CLIQUE in complement(H_6) \boxtimes C_7^3!!
        #   So sum_{L in K} sum_{u in C} x[L][u] <= 1 ENFORCES 100% OF ALL INDEPENDENCE AND SEPARATION CONSTRAINTS!!
        #   HOLD ON! CHECK THAT!!
        #   Suppose (L1, u) and (L2, w) conflict: either L1 == L2 (covered by any K containing L1) or SEP[L1][L2]=True
        #   (every SEP pair lies in one of the 5 maximal independent sets of H_6:
        #    B-H in {B,H}; B-V in {B,V}; N-A, N-D, A-D in {N,A,D}; N-H, A-H in {N,A,H}; N-V, D-V in {N,D,V}!)
        #   AND u == w or u ~ w in C_7^3 iff u, w lie in a common 2x2x2 cube C!!
        #   OH!! ONLY 5 * 343 = 1,715 LINEAR CLIQUE CONSTRAINTS FOR THE ENTIRE EXACT MODEL!!
        h6_mis = [
            [0, 4],       # B, H
            [0, 5],       # B, V
            [1, 2, 3],    # N, A, D
            [1, 2, 4],    # N, A, H
            [1, 3, 5],    # N, D, V
        ]
        for C in cubes:
            for K in h6_mis:
                model.Add(sum(x[L][u] for L in K for u in C) <= 1)

        # Force non-degenerate ports H >= h_min, V >= h_min
        model.Add(sum(x[4]) >= h_min)
        model.Add(sum(x[5]) >= h_min)
        # Also break symmetry: fix one vertex of B? No, let CP-SAT optimize freely
        model.Maximize(sum(w_int[L] * sum(x[L]) for L in range(6)))

        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 8
        solver.parameters.max_time_in_seconds = 12.0
        status = solver.Solve(model)
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            cnt = [sum(solver.Value(x[L][u]) for u in range(N)) for L in range(6)]
            th, gr = solve_vartheta_h6(cnt)
            # Check exact H_6^2 alpha:
            b, n, a, d_cnt, h, v = cnt
            # Quick check of the 3 main independent sets and the H_6^2 formula B^2 + (H+V)(N+A+D)
            m1, m2, m3 = b + h, b + v, n + a + d_cnt
            a2_lb = b * b + (h + v) * (n + a + d_cnt) # Wait: check valid in H_6^2!
            # Recall H_6^2 support: (B,B), (N,V), (D,V), (A,H), (H,N), (H,D), (V,A)
            # Weight = B^2 + V*(N+D) + H*A + H*(N+D) + V*A = B^2 + (H+V)*(N+D+A)! Exact!
            print(f"  [{g_name:14s}] status={solver.StatusName(status):8s} cnt={cnt} "
                  f"(B+H={m1}, B+V={m2}, NAD={m3}) -> th={th:.5f} (r={th**(1/3):.6f}) "
                  f"H6^2_lb={a2_lb} (d6_r={a2_lb**(1/6):.6f})", flush=True)
            results.append((th, cnt, g_name, [[verts[u] for u in range(N) if solver.Value(x[L][u]) == 1] for L in range(6)]))
        else:
            print(f"  [{g_name:14s}] status={solver.StatusName(status)}", flush=True)

    # Save best d=3 H_6 witness if it beats 33.5 or a2_lb > 1109!
    if results:
        results.sort(key=lambda r: -r[0])
        best_th, best_cnt, best_nm, best_ports = results[0]
        print(f">>> BEST C_7^3 H_6: {best_nm} cnt={best_cnt} th={best_th:.6f} (rate={best_th**(1/3):.6f})", flush=True)
        with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d3_cpsat_best.json", "w") as f:
            json.dump({
                "d": 3, "name": best_nm, "counts": best_cnt,
                "vartheta_h6": best_th, "rate": best_th ** (1.0 / 3.0),
                "ports": {LETTERS[L]: [list(p) for p in best_ports[L]] for L in range(6)}
            }, f, indent=2)

if __name__ == "__main__":
    ch3, sol3 = check_chiral_c7_3()
    if ch3 >= 32:
        with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json", "w") as f:
            json.dump({"d": 3, "size": ch3, "chiral_overlap": 0, "vertices": [list(p) for p in sol3]}, f)
    search_h6_on_c7_3()
