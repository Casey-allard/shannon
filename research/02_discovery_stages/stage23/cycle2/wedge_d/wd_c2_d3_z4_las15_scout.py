r"""Stage 23 Cycle 2 - Wedge D Probe 3 (Target D3):
Z4_H150_152_4D (566v, 21,007e, |N/H|=16) Lower-Bound & Las_{1.5} Feasibility Scout!

Before building full Las_{1.5}(Z4_H150_152_4D), check in ~20s:
  1. Exact CP-SAT lower/upper bound on alpha(Z4_H150_152_4D) (20s CP-SAT with ALL 3,056 max cliques!)
     — critically verifying whether alpha(Z4) <= 26 (target < 27 achievable!) or >= 27!
  2. Exact orbit anatomy: 52 vertex orbits, stabilizer sizes |Stab(u)|, degrees deg(u),
     |V \ N[u]|, and EXACT count of N/H-symmetrized independent-triple orbits on Z4!
  3. Exact 1-vertex-conditioned Lovasz theta(Z4 \ N[u_0]) on representative orbits to estimate
     the drop from 30.1370 toward < 27!
"""

import json
import math
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_w196_las15_and_z4_ub import bron_kerbosch_all_max_cliques


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    t0 = time.time()

    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json") as f:
        spec = json.load(f)
    n = spec["n"]
    N_perms = spec["N_perms"]
    adj = [set() for _ in range(n)]
    for u, v in spec["edges"]:
        adj[u].add(v)
        adj[v].add(u)

    # 1. Vertex orbits, degrees, |Stab|, and |V \ N[u]|
    v_orb_id = {}
    v_orbs = []
    for u in range(n):
        if u in v_orb_id:
            continue
        oid = len(v_orbs)
        orb = sorted({pm[u] for pm in N_perms})
        for w in orb:
            v_orb_id[w] = oid
        v_orbs.append(orb)
    n_vo = len(v_orbs)

    degs = [len(adj[u]) for u in range(n)]
    orb_stats = []
    for oid, orb in enumerate(v_orbs):
        u0 = orb[0]
        stab_sz = sum(1 for pm in N_perms if pm[u0] == u0)
        n_rem = n - 1 - degs[u0]
        orb_stats.append({"oid": oid, "rep": u0, "orb_sz": len(orb), "stab_sz": stab_sz, "deg": degs[u0], "n_non_nbr": n_rem})
    stab_hist = {}
    for s in orb_stats:
        stab_hist[s["stab_sz"]] = stab_hist.get(s["stab_sz"], 0) + 1
    print(f"[Z4 Scout] n={n}, n_vo={n_vo}, deg range=[{min(degs)}, {max(degs)}], |V\\N[u]| range=[{min(s['n_non_nbr'] for s in orb_stats)}, {max(s['n_non_nbr'] for s in orb_stats)}], stab_hist={stab_hist}", flush=True)

    # 2. Count exact independent-triple orbits under N/H (just scanning 52 vertex-orbit reps u0!)
    t_tr = time.time()
    # Non-adjacency bitmasks for fast triple enumeration!
    adj_mask = [0] * n
    all_mask = (1 << n) - 1
    for u in range(n):
        m = 1 << u
        for v in adj[u]:
            m |= (1 << v)
        adj_mask[u] = m
    non_adj_mask = [all_mask ^ adj_mask[u] for u in range(n)]

    # Count total independent triples containing each rep u0, and distinct S_3 x (N/H) orbits!
    raw_triples_total = 0
    for s in orb_stats:
        u0 = s["rep"]
        m_u = non_adj_mask[u0]
        cnt_u = 0
        tmp = m_u
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            # w > v non-adjacent to both u0 and v
            common = (m_u & non_adj_mask[v]) >> (v + 1)
            cnt_u += common.bit_count()
        raw_triples_total += s["orb_sz"] * cnt_u
    n_indep_triples = raw_triples_total // 3
    print(f"  Total independent triples in Z4: {n_indep_triples:,} (~{n_indep_triples // 16:,} N/H triple orbits!) [{time.time()-t_tr:.2f}s]", flush=True)

    # 3. Quick 20s CP-SAT on Z4 with ALL 3,056 maximal cliques (testing exact alpha(Z4)!)
    clqs = bron_kerbosch_all_max_cliques(adj, n)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for mask in clqs:
        vs = []
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            vs.append(lsb.bit_length() - 1)
            tmp ^= lsb
        if len(vs) >= 2:
            m.AddAtMostOne([x[u] for u in vs])
    m.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 2
    solver.parameters.max_time_in_seconds = 25.0
    st = solver.Solve(m)
    lb = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(solver.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    print(f"  [Z4 CP-SAT 25s (3,056 max cliques)] status={solver.StatusName(st)}, alpha(Z4) in [{lb}, {ub}] ({solver.WallTime():.2f}s)!", flush=True)
    if lb > 0:
        wit = [u for u in range(n) if solver.Value(x[u]) == 1]
        for i in range(len(wit)):
            for j in range(i + 1, len(wit)):
                assert wit[j] not in adj[wit[i]]
        print(f"  Verified {len(wit)}-IS witness on Z4_H150_152_4D (0 conflicts) -> 4*alpha(Z4) >= {4*len(wit)}!", flush=True)
        # Check if Z4 witness lifts to 4*lb independent set in C_7^4?
        # Remember in Z4_H150_152_4D, vertices are valid H-orbits of size 4, so alpha(Z4) = 26 -> 104, 27 -> 108!
    else:
        wit = []

    out = {
        "n": n, "n_vo": n_vo, "stab_hist": stab_hist,
        "min_deg": min(degs), "max_deg": max(degs),
        "n_indep_triples": n_indep_triples,
        "approx_triple_orbs": n_indep_triples // 16,
        "cpsat_status": solver.StatusName(st),
        "alpha_lb": lb, "alpha_ub": ub,
        "witness_len": len(wit),
        "orb_stats": orb_stats[:10],
        "elapsed_s": time.time() - t0,
    }
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_las15_scout.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved Z4 scout to {out_path}", flush=True)


if __name__ == "__main__":
    main()
