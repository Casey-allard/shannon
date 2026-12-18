#!/usr/bin/env python3
"""Probe 3: Conflict-Shattering Chain & 7-Port Ring-Switch Bottlenecks.

On exact records d=2 (10), d=3 (33), d=4 (108), d=5 (367):
1. Computes the Conflict-Shattering Chain K_M = G_0 ⊇ G_1 ⊇ ... ⊇ G_{d-1} ⊇ G_d = empty.
2. Reports edge survival ratio per hop, max degree, connected components, and exact χ(G_{d-1})
   via OR-Tools CP-SAT (verifying χ = 4 > 3 when true) + odd-girth where small.
3. Computes exact 7-port ring-switch profiles (|A_0|,...,|A_6|) and adjacent-port slack along
   each coordinate axis relative to α(C_7^{d-1}) (or best known at d=5: 108/112).
"""
import json
import os
import time
from collections import deque
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/probes"
SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
W8_JSON = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"


def check_indep(arr):
    n = len(arr)
    for i in range(0, n, 256):
        D = (arr[i : i + 256, None, :] - arr[None, :, :]) % 7
        close = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
        for a in range(close.shape[0]):
            close[a, i + a] = False
        if close.any():
            return False
    return True


def make_d2_10():
    return np.array([(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)], dtype=int)


def load_d3_33():
    w = json.load(open(W8_JSON))
    return np.array([coord for h, coord in w["vertices"] if h in (0, 1)], dtype=int) % 7


def connected_components_and_odd_girth(adj):
    n = len(adj)
    vis = [False] * n
    comp_sizes = []
    for s in range(n):
        if not vis[s]:
            q = deque([s])
            vis[s] = True
            cnt = 0
            while q:
                u = q.popleft()
                cnt += 1
                for v in adj[u]:
                    if not vis[v]:
                        vis[v] = True
                        q.append(v)
            comp_sizes.append(cnt)
    comp_sizes.sort(reverse=True)

    # Shortest odd cycle via BFS from every vertex (instant for n <= 400)
    best_odd = 999
    for root in range(n):
        dist = [-1] * n
        dist[root] = 0
        q = deque([root])
        while q:
            u = q.popleft()
            if 2 * dist[u] + 1 >= best_odd:
                continue
            for v in adj[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    q.append(v)
                elif (dist[u] + dist[v] + 1) % 2 == 1:
                    best_odd = min(best_odd, dist[u] + dist[v] + 1)
    return len(comp_sizes), comp_sizes[:8], (best_odd if best_odd < 999 else None)


def check_k_colorable(adj, k, time_limit=3.0):
    n = len(adj)
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    if not edges:
        return True, "EMPTY"
    model = cp_model.CpModel()
    c = [model.NewIntVar(0, k - 1, f"c_{i}") for i in range(n)]
    # Fix first edge endpoints to colors 0, 1 to break symmetry
    u0, v0 = edges[0]
    model.Add(c[u0] == 0)
    model.Add(c[v0] == 1)
    for u, v in edges:
        model.Add(c[u] != c[v])
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    sname = solver.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return True, sname
    elif st == cp_model.INFEASIBLE:
        return False, sname
    return None, sname


def exact_chi(adj, time_limit=3.0):
    for k in range(1, 8):
        ok, st = check_k_colorable(adj, k, time_limit=time_limit)
        if ok is True:
            return k, "EXACT"
        if ok is None:
            return f">={k} (unknown at {k}: {st})", st
    return ">=8", "UNKNOWN"


def analyze_record(name, S, alpha_prev):
    S = np.asarray(S, dtype=np.int32) % 7
    assert check_indep(S)
    M, d = S.shape

    # Conflict-shattering chain along coordinates 0..d-1
    chain = []
    # Start with all pairs close (G_0 = K_M)
    surv = np.ones((M, M), dtype=bool)
    np.fill_diagonal(surv, False)
    prev_edges = M * (M - 1) // 2
    chain.append({"hop_t": 0, "edges": prev_edges, "survival_ratio": 1.0, "max_deg": M - 1, "n_comps": 1, "chi": M})

    for t in range(1, d + 1):
        diff = (S[:, None, t - 1] - S[None, :, t - 1]) % 7
        close_t = (diff == 0) | (diff == 1) | (diff == 6)
        surv = surv & close_t
        degs = np.sum(surv, axis=1)
        edges = int(np.sum(surv) // 2)
        adj = [np.where(surv[i])[0].tolist() for i in range(M)]
        n_comps, top_comps, odd_girth = connected_components_and_odd_girth(adj)
        entry = {
            "hop_t": t,
            "edges": edges,
            "survival_ratio": round(edges / prev_edges, 4) if prev_edges else 0.0,
            "max_deg": int(np.max(degs)),
            "mean_deg": round(float(np.mean(degs)), 3),
            "n_comps": n_comps,
            "top_comp_sizes": top_comps,
            "min_odd_cycle": odd_girth,
        }
        if t == d - 1:
            chi_val, chi_st = exact_chi(adj, time_limit=3.0)
            entry["chi_final_residual"] = chi_val
            entry["chi_status"] = chi_st
        chain.append(entry)
        prev_edges = edges

    # 7-port ring switch profiles along EVERY coordinate axis
    ring_axes = []
    for ax in range(d):
        counts = [int(np.sum(S[:, ax] == r)) for r in range(7)]
        pair_sums = [counts[r] + counts[(r + 1) % 7] for r in range(7)]
        slacks = [alpha_prev - ps for ps in pair_sums]
        ring_axes.append({
            "axis": ax,
            "port_counts": counts,
            "adjacent_pair_sums": pair_sums,
            "max_pair_sum": max(pair_sums),
            "min_pair_sum": min(pair_sums),
            "slack_vs_alpha_prev": slacks,
            "total_slack": sum(slacks),
            "zero_slack_edges": sum(1 for x in slacks if x == 0),
        })

    return {"name": name, "M": M, "d": d, "alpha_prev_used": alpha_prev, "shattering_chain": chain, "ring_axes": ring_axes}


def main():
    t0 = time.time()
    records = [
        ("d2_10", make_d2_10(), 3),
        ("d3_33", load_d3_33(), 10),
        ("d4_108", np.loadtxt(os.path.join(SEEDS, "seed_d4_108.txt"), dtype=int), 33),
        ("d5_367", np.loadtxt(os.path.join(SEEDS, "seed_d5_367.txt"), dtype=int), 108),
    ]
    res = {name: analyze_record(name, S, ap) for name, S, ap in records}
    out = {"records": res, "elapsed_sec": round(time.time() - t0, 2)}
    out_path = os.path.join(OUT_DIR, "probe3_shattering_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
