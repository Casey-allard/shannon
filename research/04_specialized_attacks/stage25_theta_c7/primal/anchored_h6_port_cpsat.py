import os
import sys
import json
import time
import itertools
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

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

def build_c7_cubes(d):
    verts = list(itertools.product(range(7), repeat=d))
    v2i = {v: i for i, v in enumerate(verts)}
    cubes = []
    for v in verts:
        cubes.append([v2i[tuple((v[j] + dd[j]) % 7 for j in range(d))] for dd in itertools.product((0, 1), repeat=d)])
    return verts, v2i, cubes

def verify_h6_ports(d, ports_idx, verts):
    """Zero-trust exact verifier of H_6 port realization in C_7^d."""
    def conf(a, b):
        for j in range(d):
            dd = abs(a[j] - b[j])
            if dd > 3: dd = 7 - dd
            if dd >= 2: return False
        return True
    for L in range(6):
        P = [verts[i] for i in ports_idx[L]]
        if len(P) != len(set(P)): return False
        for i in range(len(P)):
            for k in range(i + 1, len(P)):
                if conf(P[i], P[k]): return False
    for L1, L2 in SEP_PAIRS:
        P1 = [verts[i] for i in ports_idx[L1]]
        P2 = [verts[i] for i in ports_idx[L2]]
        for x in P1:
            for y in P2:
                if conf(x, y): return False
    return True

def anchored_h6_solve(d, verts, v2i, cubes, I1_verts, name, time_limit=15.0, nad_min=None, h_min=1, g_weights=None):
    """
    Fix I1 = B U H (so every u in I1 is either in B or in H!).
    Solve jointly for:
      - H subset I1 (B = I1 \ H),
      - V subset V(G) \ N[B],
      - I3 = N U A U D (N sep H,V; A sep H; D sep V)!
    Because I1 is anchored, EVERY constraint involving B is linear in H_u (1 - H_u = B_u)!
    """
    N = len(verts)
    I1_idx = [v2i[tuple(v)] for v in I1_verts]
    I1_set = set(I1_idx)
    M1 = len(I1_idx)
    if g_weights is None:
        g_weights = [6500, 3500, 3200, 3200, 4400, 4400]

    model = cp_model.CpModel()
    # Variables:
    # For u in I1: h_var[u] = 1 iff u in H (else u in B)
    h_var = {u: model.NewBoolVar(f"h_{u}") for u in I1_idx}
    # For u in V(G): v_var[u] = 1 iff u in V
    v_var = [model.NewBoolVar(f"v_{u}") for u in range(N)]
    # For u in V(G): n_var, a_var, d_var
    n_var = [model.NewBoolVar(f"n_{u}") for u in range(N)]
    a_var = [model.NewBoolVar(f"a_{u}") for u in range(N)]
    d_var = [model.NewBoolVar(f"d_{u}") for u in range(N)]

    # 2^d-cube clique constraints covering ALL 5 maximal indep sets of H_6:
    # {B, H} -> already automatic since B U H = I1 is an indep set!
    # {B, V}: sum_{u in C cap I1} (1 - h_var[u]) + sum_{u in C} v_var[u] <= 1
    #   Wait: since I1 is an indep set, |C cap I1| <= 1 for EVERY cube C!!
    #   So if C cap I1 = {u0}: (1 - h_var[u0]) + sum_{u in C} v_var[u] <= 1  <==>  sum_{u in C} v_var[u] <= h_var[u0]!!
    #   And if C cap I1 = empty: sum_{u in C} v_var[u] <= 1!
    # {N, A, D}: sum_{u in C} (n_var[u] + a_var[u] + d_var[u]) <= 1
    # {N, A, H}: sum_{u in C} (n_var[u] + a_var[u]) + sum_{u in C cap I1} h_var[u] <= 1
    # {N, D, V}: sum_{u in C} (n_var[u] + d_var[u] + v_var[u]) <= 1
    for C in cubes:
        c_i1 = [u for u in C if u in I1_set]
        assert len(c_i1) <= 1
        sum_v = sum(v_var[u] for u in C)
        sum_na = sum(n_var[u] + a_var[u] for u in C)
        sum_nd = sum(n_var[u] + d_var[u] for u in C)
        sum_nad = sum(n_var[u] + a_var[u] + d_var[u] for u in C)

        model.Add(sum_nad <= 1)
        model.Add(sum_nd + sum_v <= 1)
        if c_i1:
            u0 = c_i1[0]
            model.Add(sum_v <= h_var[u0])
            model.Add(sum_na + h_var[u0] <= 1)
        else:
            model.Add(sum_v <= 1)
            model.Add(sum_na <= 1)

    H_sum = sum(h_var.values())
    B_sum = M1 - H_sum
    V_sum = sum(v_var)
    N_sum = sum(n_var)
    A_sum = sum(a_var)
    D_sum = sum(d_var)

    model.Add(H_sum >= h_min)
    model.Add(V_sum >= h_min)
    if nad_min is not None:
        model.Add(N_sum + A_sum + D_sum >= nad_min)

    obj = (
        g_weights[0] * B_sum + g_weights[1] * N_sum +
        g_weights[2] * A_sum + g_weights[3] * D_sum +
        g_weights[4] * H_sum + g_weights[5] * V_sum
    )
    model.Maximize(obj)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        print(f"  [{name:18s}] status={solver.StatusName(status)}", flush=True)
        return None

    ports_idx = [
        [u for u in I1_idx if solver.Value(h_var[u]) == 0], # B
        [u for u in range(N) if solver.Value(n_var[u]) == 1], # N
        [u for u in range(N) if solver.Value(a_var[u]) == 1], # A
        [u for u in range(N) if solver.Value(d_var[u]) == 1], # D
        [u for u in I1_idx if solver.Value(h_var[u]) == 1], # H
        [u for u in range(N) if solver.Value(v_var[u]) == 1], # V
    ]
    cnt = [len(p) for p in ports_idx]
    ok = verify_h6_ports(d, ports_idx, verts)
    th, gr = solve_vartheta_h6(cnt)
    b, n, a, d_c, h, v = cnt
    # Exact H_6^2 weight for the 7-term support: B^2 + V*(N+D) + H*A + H*(N+D) + V*A
    a2_lb = b * b + (h + v) * (n + a + d_c)
    # Also check trivial max indep set squared
    m_max = max(b + h, b + v, n + a + d_c)
    a2_lb = max(a2_lb, m_max * m_max)
    print(
        f"  [{name:18s}] {solver.StatusName(status):8s} ok={int(ok)} cnt={cnt} "
        f"(B+H={b+h}, B+V={b+v}, NAD={n+a+d_c}) -> th={th:.5f} (r={th**(1/d):.6f}) "
        f"H6^2={a2_lb} (r2={a2_lb**(1/(2*d)):.6f})",
        flush=True
    )
    return {"name": name, "ok": ok, "cnt": cnt, "th": th, "rate": th ** (1.0 / d),
            "a2": a2_lb, "ports_idx": ports_idx}

def main():
    primal_dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/"

    # === 1. Anchored H_6 on C_7^3 (anchored on our strictly chiral 33!) ===
    print("=== 1. ANCHORED H_6 PORT SEARCH ON C_7^3 (anchored on chiral 33!) ===", flush=True)
    with open(primal_dir + "c7_d3_chiral_best.json") as f:
        d3_data = json.load(f)
    I1_d3 = d3_data["vertices"]
    verts3, v2i3, cubes3 = build_c7_cubes(3)

    best_d3 = None
    for nm, hmin, nadmin, gw in [
        ("d3_h4_nad32",  4, 32, [6000, 4000, 3500, 3500, 4400, 4400]),
        ("d3_h6_nad32",  6, 32, [5500, 4500, 3800, 3800, 4450, 4450]),
        ("d3_h8_nad31",  8, 31, [4800, 5200, 4200, 4200, 4470, 4470]),
        ("d3_h10_bal",  10, 30, [4472, 5528, 4472, 4472, 4472, 4472]),
        ("d3_free_bal",  3, 33, [4472, 5528, 4472, 4472, 4472, 4472]),
        ("d3_free_grad", 3, 33, [6695, 3305, 3089, 3205, 4149, 4406]),
    ]:
        res = anchored_h6_solve(3, verts3, v2i3, cubes3, I1_d3, nm, time_limit=10.0, nad_min=nadmin, h_min=hmin, g_weights=gw)
        if res and res["ok"] and (best_d3 is None or res["th"] > best_d3["th"]):
            best_d3 = res

    if best_d3:
        print(f">>> BEST ANCHORED d=3 H_6: {best_d3['name']} cnt={best_d3['cnt']} th={best_d3['th']:.6f} (r={best_d3['rate']:.6f}), H6^2={best_d3['a2']}", flush=True)
        with open(primal_dir + "h6_d3_anchored_best.json", "w") as f:
            json.dump({
                "d": 3, "name": best_d3["name"], "counts": best_d3["cnt"],
                "vartheta_h6": best_d3["th"], "rate": best_d3["rate"], "h6_pow2_lb": best_d3["a2"],
                "ports": {LETTERS[L]: [list(verts3[u]) for u in best_d3["ports_idx"][L]] for L in range(6)}
            }, f, indent=2)

    # === 2. Exact C_7^4 108 (general & chiral check!) via CP-SAT ===
    print("\n=== 2. FINDING NON-baseR5 C_7^4 108 (AND CHIRAL CHECK!) ===", flush=True)
    verts4, v2i4, cubes4 = build_c7_cubes(4)
    # Build fresh 108 (general first with 12s limit, using 2^4-cube cliques!)
    def find_d4(chiral=False, tlim=12.0):
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(len(verts4))]
        for C in cubes4:
            m.Add(sum(x[u] for u in C) <= 1)
        if chiral:
            m.Add(x[0] == 0)
            for i in range(1, len(verts4)):
                v = verts4[i]
                ni = v2i4[tuple((7 - c) % 7 for c in v)]
                if ni > i:
                    m.Add(x[i] + x[ni] <= 1)
        else:
            m.Add(x[0] == 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 8
        s.parameters.max_time_in_seconds = tlim
        st = s.Solve(m)
        pts = [verts4[i] for i in range(len(verts4)) if s.Value(x[i]) == 1]
        print(f"  C_7^4 (chiral={int(chiral)}): size={len(pts)} ({s.StatusName(st)})", flush=True)
        return pts

    pts4_gen = find_d4(chiral=False, tlim=12.0)
    pts4_ch = find_d4(chiral=True, tlim=12.0)
    if len(pts4_ch) >= 104:
        with open(primal_dir + "c7_d4_chiral_cpsat.json", "w") as f:
            json.dump({"d": 4, "size": len(pts4_ch), "chiral_overlap": 0, "vertices": [list(p) for p in pts4_ch]}, f)
    if len(pts4_gen) >= 105:
        with open(primal_dir + "c7_d4_gen_cpsat.json", "w") as f:
            json.dump({"d": 4, "size": len(pts4_gen), "vertices": [list(p) for p in pts4_gen]}, f)

    # Also test anchored H_6 on C_7^4!
    I1_d4 = pts4_gen if len(pts4_gen) >= len(pts4_ch) else pts4_ch
    if len(I1_d4) >= 104:
        print(f"\n=== 3. ANCHORED H_6 PORT SEARCH ON C_7^4 (anchored on size {len(I1_d4)}!) ===", flush=True)
        best_d4 = None
        for nm, hmin, nadmin, gw in [
            ("d4_h10_grad", 10, len(I1_d4) - 2, [6000, 4000, 3500, 3500, 4400, 4400]),
            ("d4_h18_bal",  18, len(I1_d4) - 4, [4800, 5200, 4200, 4200, 4470, 4470]),
        ]:
            res = anchored_h6_solve(4, verts4, v2i4, cubes4, I1_d4, nm, time_limit=15.0, nad_min=nadmin, h_min=hmin, g_weights=gw)
            if res and res["ok"] and (best_d4 is None or res["th"] > best_d4["th"]):
                best_d4 = res
        if best_d4:
            with open(primal_dir + "h6_d4_anchored_best.json", "w") as f:
                json.dump({
                    "d": 4, "name": best_d4["name"], "counts": best_d4["cnt"],
                    "vartheta_h6": best_d4["th"], "rate": best_d4["rate"], "h6_pow2_lb": best_d4["a2"],
                    "ports": {LETTERS[L]: [list(verts4[u]) for u in best_d4["ports_idx"][L]] for L in range(6)}
                }, f, indent=2)

if __name__ == "__main__":
    main()
