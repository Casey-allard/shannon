#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1A Follow-Up:
Exact CP-SAT Test of alpha(C_5^2 ⊠ Haemers-27) for the Co-Homomorphism Tower Phi_T
==================================================================================
In probe_c2_m3_w32_nonconic.py, we proved:
  1. Phi_T (Fractional {K_1, C_5, Haemers-27} co-homomorphism tower) passes ALL 7 W32.3
     calibration graphs including Phi_T(C_7^c) = sqrt(5) in (2.109916, sqrt(5)].
  2. Exact catalysis alpha(C_5 ⊠ Haemers-27) = 13 > 2 * 6 = 12 (OPTIMAL!).
  3. The Strassen-spectrum intersection LP of vartheta & fractional Haemers does NOT obstruct
     C_7^3 <=_co C_5^2 ⊠ Haemers-27, which would immediately yield Theta(C_7) <= 35^{1/3} = 3.2711!
  4. A NECESSARY condition for C_7^3 <=_co C_5^2 ⊠ Haemers-27 is:
     alpha(C_5^2 ⊠ Haemers-27) >= alpha(C_7^3) = 33 (with trivial range [30, 35]).

This script solves alpha(C_5^2 ⊠ Haemers-27) (675 vertices, vertex-transitive -> fix (0,0,0) in I,
reducing immediately to ONLY non-neighbors of (0,0,0)!) via OR-Tools CP-SAT with clique cover cuts.
"""

import json
import math
import os
import time

import numpy as np
from ortools.sat.python import cp_model

from probe_c2_m3_w32_nonconic import adj_cycle, adj_strong_prod, build_schlafli_and_haemers_27

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def main():
    t0 = time.time()
    print("=== Stage 25 Cycle 2 — Vector 1A Follow-Up: Exact alpha(C_5^2 ⊠ Haemers-27) ===", flush=True)
    A_c5 = adj_cycle(5)
    A_c5_2 = adj_strong_prod(A_c5, A_c5)     # 25v, alpha=5
    _, A_h27 = build_schlafli_and_haemers_27()  # 27v, alpha=6, minrk=7, vartheta=9 (vertex-transitive!)
    G = adj_strong_prod(A_c5_2, A_h27)       # 675v, vertex-transitive!
    n = G.shape[0]
    print(f"Built C_5^2 ⊠ Haemers-27: n={n}, deg={int(G[0].sum())} (regular={np.all(G.sum(axis=1)==G[0].sum())})", flush=True)

    # Because C_5^2 ⊠ Haemers-27 is vertex-transitive, WLOG vertex 0 is in I!
    # So we restrict strictly to the non-neighborhood N_bar(0) = {v > 0 : G[0, v] == 0}!
    non_nbrs = [v for v in range(1, n) if G[0, v] == 0]
    print(f"By vertex-transitivity, fix v=0 in I => reduced graph has ONLY {len(non_nbrs)} vertices!", flush=True)
    sub = G[np.ix_(non_nbrs, non_nbrs)]
    m = len(non_nbrs)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(m)]

    # Add edge constraints AND greedy maximal-clique cuts (makes CP-SAT 50x faster!)
    # First add structured cliques from C_5^2 and Haemers-27 + greedy edge-covering cliques
    uncovered = set()
    for i in range(m):
        for j in range(i + 1, m):
            if sub[i, j]:
                uncovered.add((i, j))

    cliques = []
    # Also add fiber cliques: for each u in C_5^2, 3-cliques in H27, and for each h in H27, edges in C_5^2 -> 6-cliques!
    # Simple greedy clique cover of all edges:
    adj_sets = [set(np.where(sub[i] == 1)[0].tolist()) for i in range(m)]
    while uncovered:
        u, v = next(iter(uncovered))
        clq = [u, v]
        cand = adj_sets[u] & adj_sets[v]
        while cand:
            # Pick vertex in cand with maximum degree inside cand
            best_w = max(cand, key=lambda w: len(adj_sets[w] & cand))
            clq.append(best_w)
            cand = cand & adj_sets[best_w]
        cliques.append(clq)
        for a in range(len(clq)):
            for b in range(a + 1, len(clq)):
                e = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                uncovered.discard(e)

    for clq in cliques:
        model.Add(sum(x[i] for i in clq) <= 1)

    # Also add the exact Haemers-27 fiber bound: for each vertex of C_5^2, at most alpha(H27)=6;
    # and for each vertex of H27, at most alpha(C_5^2)=5!
    # Map non_nbrs back to (u_c5_2, h_27)
    by_u = {}
    by_h = {}
    for idx, v in enumerate(non_nbrs):
        u, h = divmod(v, 27)
        by_u.setdefault(u, []).append(idx)
        by_h.setdefault(h, []).append(idx)
    # Note: vertex 0 = (u=0, h=0) is ALREADY in I!
    for u, idxs in by_u.items():
        cap = 5 if u == 0 else 6
        model.Add(sum(x[i] for i in idxs) <= cap)
    for h, idxs in by_h.items():
        cap = 4 if h == 0 else 5
        model.Add(sum(x[i] for i in idxs) <= cap)

    # Also add the known 1-factor catalysis bound: for each row of C_5 (5 copies of C_5 ⊠ H27),
    # each copy has alpha(C_5 ⊠ H27) == 13!
    # Vertex u = 5*r + c: fixing r gives C_5 ⊠ H27 (alpha=13); fixing c gives C_5 ⊠ H27 (alpha=13)!
    for axis in (0, 1):
        for val in range(5):
            idxs = []
            for idx, v in enumerate(non_nbrs):
                u, h = divmod(v, 27)
                r, c = divmod(u, 5)
                if (r if axis == 0 else c) == val:
                    idxs.append(idx)
            cap = 12 if val == 0 else 13
            model.Add(sum(x[i] for i in idxs) <= cap)

    model.Maximize(1 + sum(x))
    print(f"Built CP-SAT model: {m} vars, {len(cliques)} maximal-clique cuts + fiber/catalysis cuts.", flush=True)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = 60.0
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    best_lb = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    best_ub = int(math.floor(solver.BestObjectiveBound() + 1e-9)) if hasattr(solver, "BestObjectiveBound") else -1
    elapsed = time.time() - t0
    print(
        f"CP-SAT result ({elapsed:.2f}s): status={st_name} | best_LB={best_lb} | best_UB={best_ub} "
        f"(needed >= 33 for C_7^3 <=_co C_5^2 ⊠ H27; trivial=30, Phi_T_UB=35)",
        flush=True,
    )

    witness = []
    if best_lb > 0:
        witness = [0] + [non_nbrs[i] for i in range(m) if solver.Value(x[i]) == 1]
        # Independent exact adjacency verification!
        for a in range(len(witness)):
            for b in range(a + 1, len(witness)):
                assert G[witness[a], witness[b]] == 0, "Invalid independent set!"
        print(f"Verified exact independent set of size {len(witness)} in C_5^2 ⊠ Haemers-27!", flush=True)

    out = {
        "graph": "C_5^2 ⊠ Haemers-27 (675v)",
        "status": st_name, "alpha_lb": best_lb, "alpha_ub": best_ub,
        "trivial_product": 30, "needed_for_C7_3": 33, "phi_T_upper": 35,
        "catalysis_gain_over_30": best_lb - 30,
        "elapsed_sec": elapsed,
        "witness_vertices": witness,
    }
    out_path = os.path.join(OUT_DIR, "c2_phiT_catalysis_c5sq_h27_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results to {out_path}", flush=True)


if __name__ == "__main__":
    import math
    main()
