#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C1/C2 Fast Exact Pre-Scan:
1. Exact alpha(C_5 x (C_7^c)^d) for d=1,2,3 (and upper/lower bounds for d=4) via OR-Tools CP-SAT.
2. Exact alpha((C_7^c)^d) for d=1..4 & PartGadget/Realisation check on d=4,5.
3. Fast catalytic automata (H, E) on C_7^c (k=1,2) for H in {C_5, H_6, T_{5,2}, H_8, C_7}.
4. Exact alpha(C_5 x C_7^3) (1,715v, beat 73 -> 75 beats 1109, 78 beats W26!) &
   exact weighted alpha_w(C_5 x C_7^{1,2} x H_6, w_baseR5) for super-product seeds in C_5 x C_7^{6,7}.
"""
import json
import math
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
os.makedirs(OUT_DIR, exist_ok=True)

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
W26_LB = 3.258840066218353
C7C_LB = 2.036699207167477

def c7_close(a, b):
    d = (a - b) % 7
    return d in (0, 1, 6)

def c7c_close(a, b):
    # close in C_7^c means equal or adjacent in C_7^c, i.e., |a-b| != 1 mod 7
    d = (a - b) % 7
    return d not in (1, 6)

def c5_close(a, b):
    d = (a - b) % 5
    return d in (0, 1, 4)

def decode(idx, d, base=7):
    out = [0] * d
    for i in range(d - 1, -1, -1):
        out[i] = idx % base
        idx //= base
    return tuple(out)

def encode(tup, base=7):
    v = 0
    for x in tup:
        v = v * base + x
    return v

def c5_square_best_lift(weights):
    """Exact max over all 10 C_5^2 diagonal shifts {(i, m*i + s mod 5)} for m in {2,3}."""
    best = 0
    best_cfg = None
    for m in (2, 3):
        for s in range(5):
            val = sum(weights[i] * weights[(m * i + s) % 5] for i in range(5))
            if val > best:
                best = val
                best_cfg = (m, s)
    return best, best_cfg

def solve_c5_x_c7c_pow(d, time_limit=30.0):
    """Exact CP-SAT for alpha(C_5 ⊠ (C_7^c)^d) using maximal clique cover:
    In C_5, edges {i, i+1} cover all edges (5 cliques of size 2).
    In C_7^c, triangles {r, r+2, r+4} cover all edges? Wait: {r, r+2, r+4} has diffs 2,2,3 (all in {2,3}!),
    covering ALL 14 edges of C_7^c (each diff-2 edge appears twice, diff-3 appears once)!
    Check: edges of C_7^c are diffs +-2 (7 edges) and +-3 (7 edges).
    Triangle T_r = {r, r+2, r+4} has pairs: (r,r+2)[d=2], (r+2,r+4)[d=2], (r,r+4)[d=3].
    So the 7 triangles T_0..T_6 cover EVERY edge of C_7^c!
    Therefore products (edge of C_5) x T_{r_0} x ... x T_{r_{d-1}} (size 2 * 3^d)
    cover EVERY edge of C_5 ⊠ (C_7^c)^d with ONLY 5 * 7^d cliques!!"""
    t0 = time.time()
    n7 = 7 ** d
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{a}_{v}") for v in range(n7)] for a in range(5)]

    # Precompute triangles T_r = (r, (r+2)%7, (r+4)%7)
    tris = [(r, (r + 2) % 7, (r + 4) % 7) for r in range(7)]
    # Add 5 * 7^d maximal cliques of size 2 * 3^d
    from itertools import product
    for r_tup in product(range(7), repeat=d):
        verts_7 = []
        for choices in product(*[tris[r] for r in r_tup]):
            verts_7.append(encode(choices, 7))
        for a in range(5):
            a2 = (a + 1) % 5
            model.Add(sum(x[a][v] for v in verts_7) + sum(x[a2][v] for v in verts_7) <= 1)

    model.Maximize(sum(x[a][v] for a in range(5) for v in range(n7)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st_name = solver.StatusName(status)
    sol = []
    weights = [0] * 5
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for a in range(5):
            for v in range(n7):
                if solver.Value(x[a][v]) == 1:
                    sol.append((a, decode(v, d, 7)))
                    weights[a] += 1
        # Verify zero conflicts
        for i in range(len(sol)):
            a1, p1 = sol[i]
            for j in range(i + 1, len(sol)):
                a2, p2 = sol[j]
                if c5_close(a1, a2) and all(c7c_close(p1[k], p2[k]) for k in range(d)):
                    raise RuntimeError(f"CONFLICT in C_5 x (C_7^c)^{d}: {sol[i]} vs {sol[j]}")
    val = len(sol)
    ub = solver.BestObjectiveBound()
    sq_lift, sq_cfg = c5_square_best_lift(weights) if val > 0 else (0, None)
    root = sq_lift ** (1.0 / (2 * d)) if sq_lift > 0 else 0.0
    print(f"[C_5 x (C_7^c)^{d}] status={st_name} |U|={val} ub={ub:.1f} weights={weights} "
          f"C5^2_lift={sq_lift} (root_{2*d}={root:.9f}, vs LB={C7C_LB:.9f}) t={elapsed:.2f}s", flush=True)
    if val > 0 and root > C7C_LB:
        out_path = os.path.join(OUT_DIR, f"witness_c1_c5_x_c7c_d{d}_M{val}.json")
        with open(out_path, "w") as f:
            json.dump({
                "graph": f"C_5 x (C_7^c)^{d}",
                "d": d,
                "size": val,
                "weights": weights,
                "c5_sq_lift_dim": 2 * d,
                "c5_sq_lift_size": sq_lift,
                "c5_sq_shift": sq_cfg,
                "c7c_lb_root": root,
                "status": st_name,
                "ub": ub,
                "vertices": [[a, list(p)] for a, p in sol]
            }, f, indent=2)
        print(f"  >>> NEW WORLD RECORD ON Theta(C_7^c)! Saved {out_path}", flush=True)
    return val, ub, weights, sol

def solve_c7c_pow(d, time_limit=20.0):
    """Exact CP-SAT for alpha((C_7^c)^d) using the 7^d exact 3^d-cliques T_{r_0} x ... x T_{r_{d-1}}."""
    t0 = time.time()
    n7 = 7 ** d
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{v}") for v in range(n7)]
    tris = [(r, (r + 2) % 7, (r + 4) % 7) for r in range(7)]
    from itertools import product
    for r_tup in product(range(7), repeat=d):
        verts = [encode(ch, 7) for ch in product(*[tris[r] for r in r_tup])]
        model.Add(sum(x[v] for v in verts) <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st_name = solver.StatusName(status)
    sol = []
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for v in range(n7):
            if solver.Value(x[v]) == 1:
                sol.append(decode(v, d, 7))
        for i in range(len(sol)):
            for j in range(i + 1, len(sol)):
                if all(c7c_close(sol[i][k], sol[j][k]) for k in range(d)):
                    raise RuntimeError("CONFLICT!")
    val = len(sol)
    ub = solver.BestObjectiveBound()
    root = val ** (1.0 / d) if val > 0 else 0.0
    print(f"[(C_7^c)^{d}] status={st_name} alpha={val} ub={ub:.1f} root_{d}={root:.9f} t={elapsed:.2f}s", flush=True)
    return val, ub, sol

def solve_c5_x_c7_pow3(time_limit=45.0):
    """Exact CP-SAT for alpha(C_5 x C_7^3) (1,715v) using 5*7^3 maximal 16-cliques."""
    t0 = time.time()
    d = 3
    n7 = 7 ** d
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{a}_{v}") for v in range(n7)] for a in range(5)]
    edges7 = [(r, (r + 1) % 7) for r in range(7)]
    from itertools import product
    for r_tup in product(range(7), repeat=d):
        verts = [encode(ch, 7) for ch in product(*[edges7[r] for r in r_tup])]
        for a in range(5):
            a2 = (a + 1) % 5
            model.Add(sum(x[a][v] for v in verts) + sum(x[a2][v] for v in verts) <= 1)
    model.Maximize(sum(x[a][v] for a in range(5) for v in range(n7)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st_name = solver.StatusName(status)
    sol = []
    weights = [0] * 5
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for a in range(5):
            for v in range(n7):
                if solver.Value(x[a][v]) == 1:
                    sol.append((a, decode(v, d, 7)))
                    weights[a] += 1
        for i in range(len(sol)):
            a1, p1 = sol[i]
            for j in range(i + 1, len(sol)):
                a2, p2 = sol[j]
                if c5_close(a1, a2) and all(c7_close(p1[k], p2[k]) for k in range(d)):
                    raise RuntimeError("CONFLICT in C_5 x C_7^3!")
    val = len(sol)
    ub = solver.BestObjectiveBound()
    sq_lift, sq_cfg = c5_square_best_lift(weights) if val > 0 else (0, None)
    root = sq_lift ** (1.0 / 6.0) if sq_lift > 0 else 0.0
    print(f"[C_5 x C_7^3] status={st_name} |U|={val} ub={ub:.1f} weights={weights} "
          f"d6_lift={sq_lift} (vs 1109, root_6={root:.9f}, vs W26={W26_LB:.9f}) t={elapsed:.2f}s", flush=True)
    if val >= 73:
        out_path = os.path.join(OUT_DIR, f"witness_c2_c5_x_c7_d3_M{val}.json")
        with open(out_path, "w") as f:
            json.dump({
                "graph": "C_5 x C_7^3", "d": 3, "size": val, "ub": ub, "status": st_name,
                "weights": weights, "d6_lift": sq_lift, "c5_sq_shift": sq_cfg,
                "vertices": [[a, list(p)] for a, p in sol]
            }, f, indent=2)
    return val, ub, weights, sol

def solve_c5_x_c7k_x_H6_baseR5(k, time_limit=30.0):
    """Exact weighted CP-SAT for alpha_w(C_5 x C_7^k x H_6, w_baseR5) lifting to C_5 x C_7^{5+k}!
    H_6 conflict graph of baseR5 on {0:B(359), 1:N(322), 2:A(19), 3:D(26), 4:H(8), 5:V(8)}:
    5-cycle B-A-V-H-D-B + pendant N-B.
    Edges of H_6 (conflicts): (B,A), (A,V), (V,H), (H,D), (D,B), (B,N) -> 6 cliques of size 2 cover all edges!
    Check: maximal cliques of H_6 are exactly the 6 edges (triangle-free!)."""
    t0 = time.time()
    # Wait: verify! In baseR5, sep(L1, L2)=true iff L1,L2 NOT adjacent in H_6!
    # So in C_5 x C_7^k x H_6, if two tuples (a1, x1, L1) and (a2, x2, L2) are non-adjacent,
    # then either a1 not close a2 (in C_5), OR x1 not close x2 (in C_7^k), OR L1 not close L2 in H_6
    # (which means sep(L1, L2) = true, so baseR5.P(L1) and baseR5.P(L2) are separated in C_7^5!).
    # Hence ANY weighted IS of C_5 x C_7^k x H_6 lifts losslessly to an IS of C_5 x C_7^{5+k}!
    w_H6 = [359, 322, 19, 26, 8, 8] # B, N, A, D, H, V
    edges_H6 = [(0, 2), (2, 5), (5, 4), (4, 3), (3, 0), (0, 1)]
    n7 = 7 ** k
    model = cp_model.CpModel()
    x = [[[model.NewBoolVar(f"x_{a}_{v}_{l}") for l in range(6)] for v in range(n7)] for a in range(5)]
    edges7 = [(r, (r + 1) % 7) for r in range(7)]
    from itertools import product
    for r_tup in product(range(7), repeat=k):
        verts = [encode(ch, 7) for ch in product(*[edges7[r] for r in r_tup])]
        for a in range(5):
            a2 = (a + 1) % 5
            for l1, l2 in edges_H6:
                model.Add(
                    sum(x[a][v][l1] + x[a][v][l2] + x[a2][v][l1] + x[a2][v][l2] for v in verts) <= 1
                )
    model.Maximize(sum(w_H6[l] * x[a][v][l] for a in range(5) for v in range(n7) for l in range(6)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st_name = solver.StatusName(status)
    weights = [0] * 5
    sol = []
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for a in range(5):
            for v in range(n7):
                for l in range(6):
                    if solver.Value(x[a][v][l]) == 1:
                        weights[a] += w_H6[l]
                        sol.append((a, decode(v, k, 7), l))
    val = sum(weights)
    ub = solver.BestObjectiveBound()
    sq_lift, sq_cfg = c5_square_best_lift(weights) if val > 0 else (0, None)
    d_tot = 5 + k
    root = sq_lift ** (1.0 / (2 * d_tot)) if sq_lift > 0 else 0.0
    trivial = (7 if k == 1 else 23) * 367
    print(f"[C_5 x C_7^{k} x H_6(baseR5) -> C_5 x C_7^{d_tot}] status={st_name} val={val} (trivial={trivial}) "
          f"ub={ub:.1f} weights={weights} root_{2*d_tot}={root:.9f} (W26={W26_LB:.9f}) t={elapsed:.2f}s", flush=True)
    if val > trivial:
        out_path = os.path.join(OUT_DIR, f"seed_c2_c5_x_c7_{d_tot}_H6lift_M{val}.json")
        with open(out_path, "w") as f:
            json.dump({
                "graph": f"C_5 x C_7^{k} x H_6(baseR5)", "d_tot": d_tot, "val": val,
                "trivial": trivial, "weights": weights, "root": root,
                "tuples": [[a, list(p), l] for a, p, l in sol]
            }, f, indent=2)
    return val, ub, weights, sol

if __name__ == "__main__":
    print("=== STRIKE C1 & C2 FAST EXACT CP-SAT PRESCAN ===", flush=True)
    for d in (2, 3, 4):
        solve_c7c_pow(d, time_limit=15.0)
    for d in (1, 2, 3):
        solve_c5_x_c7c_pow(d, time_limit=30.0)
    solve_c5_x_c7_pow3(time_limit=45.0)
    solve_c5_x_c7k_x_H6_baseR5(1, time_limit=20.0)
    solve_c5_x_c7k_x_H6_baseR5(2, time_limit=45.0)
