#!/usr/bin/env python3
"""Step 14 Track 2 — Export exact Z4_H150_152_4D graph, cliques, 8 3D-slabs, 76 2D-slabs,
344 1D-tubes, and greedy_LP_kill 52-orbit order for our C++ bit-parallel exact solver,
AND run quick PySAT CaDiCaL195 + CP-SAT baseline on open leaf k9_u220.v3 (rem=319)!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c")
from z4_exact_decider import build_z4_exact, solve_lp_sub

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
DATA_TXT = f"{OUT_DIR}/z4_instance_data.txt"


def main():
    t0 = time.time()
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts

    # Reconstruct exact greedy_LP_kill 52-orbit order (identical to Step 12!)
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
        best_idx = max(
            range(len(rem_orbs)),
            key=lambda i: (sum(float(x_cur[amap[u]]) for u in rem_orbs[i] if u in amap), len(rem_orbs[i]), len(adj[rem_orbs[i][0]])),
        )
        chosen = rem_orbs.pop(best_idx)
        ord_B.append(chosen)
        forb_B |= set(chosen)

    # Also compute RAW (un-GCD-rounded) 8 3D-slab weights w_0..w_7 so exact identities hold:
    #   2*w0 + 2*w1 + 2*w2 + w3 == 8  (axis 0/2, rhs = [33, 33, 33, 32])
    #   2*w4 + 2*w5 + 2*w6 + w7 == 8  (axis 1/3, rhs = [33, 33, 33, 32])
    raw_slab3_w = np.zeros((8, n), dtype=int)
    raw_slab3_rhs = [33, 33, 33, 32, 33, 33, 33, 32]
    for blk, ax in enumerate([0, 1]):
        for t in range(4):
            t1 = (t + 1) % 7
            for u in range(n):
                raw_slab3_w[blk * 4 + t, u] = sum(1 for p in orb_pts[u] if p[ax] in (t, t1))
    # Verify exact identities for ALL 566 vertices!
    for u in range(n):
        assert 2 * raw_slab3_w[0, u] + 2 * raw_slab3_w[1, u] + 2 * raw_slab3_w[2, u] + raw_slab3_w[3, u] == 8
        assert 2 * raw_slab3_w[4, u] + 2 * raw_slab3_w[5, u] + 2 * raw_slab3_w[6, u] + raw_slab3_w[7, u] == 8

    # Also build raw 2D-slab weights on ALL 49 slabs of axis-pair (0, 1) (each orbit sums to 16!)
    # and axis-pair (0, 2) (each orbit sums to 16!) and (1, 3) (sums to 16!) — note (0,1), (0,3), (2,1), (2,3) are all isomorphic!
    # We export ALL 76 unique GCD-rounded 2D-slabs + ALL 344 unique 1D-tubes + exact 8 raw 3D-slabs!
    with open(DATA_TXT, "w") as f:
        # Edges
        edges = sorted({(min(u, v), max(u, v)) for u, v in spec["edges"]})
        f.write(f"{n} {len(edges)} {len(cliques)} {len(ord_B)} {len(slab2_cuts)} {len(tube1_cuts)}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
        for clq in cliques:
            f.write(f"{len(clq)} " + " ".join(map(str, clq)) + "\n")
        for orb in ord_B:
            f.write(f"{len(orb)} " + " ".join(map(str, orb)) + "\n")
        # 8 raw 3D-slabs (rhs then n coeffs)
        for s in range(8):
            f.write(f"{raw_slab3_rhs[s]} " + " ".join(map(str, raw_slab3_w[s].tolist())) + "\n")
        # 76 GCD-rounded 2D-slabs
        for ents, rhs in slab2_cuts:
            f.write(f"{rhs} {len(ents)} " + " ".join(f"{u} {c}" for u, c in ents) + "\n")
        # 344 GCD-rounded 1D-tubes
        for ents, rhs in tube1_cuts:
            f.write(f"{rhs} {len(ents)} " + " ".join(f"{u} {c}" for u, c in ents) + "\n")
        # Also write the 16 N_perms for symmetry checks!
        f.write(f"{len(spec['N_perms'])}\n")
        for pm in spec["N_perms"]:
            f.write(" ".join(map(str, pm)) + "\n")

    print(f"Exported exact Z4 instance -> {DATA_TXT} ({os.path.getsize(DATA_TXT):,} bytes, {time.time()-t0:.2f}s)", flush=True)

    # Identify exact vertex lists for k9_u220 (rem=371) and open leaf k9_u220.v3 (rem=319)
    forb = set()
    for k in range(9):
        forb |= set(ord_B[k])
    u0 = ord_B[9][0]
    assert u0 == 220
    rem9 = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
    assert len(rem9) == 371

    # Reconstruct the exact split clique of k9_u220 from z4_parallel_decision_cert.json!
    pcert = json.load(open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_parallel_decision_cert.json"))
    k9_leaves = pcert["active_27_results"]["k9_u220"]["leaves"]
    c1_verts = [int(l["id"].split(".v")[1]) for l in k9_leaves if ".none" not in l["id"] and ".v" in l["id"]]
    c1_set = set(c1_verts)
    assert len(c1_set) == 14 and 3 in c1_set
    rem_k9_v3 = [v for v in rem9 if v != 3 and v not in adj[3] and v not in c1_set]
    assert len(rem_k9_v3) == 319
    print(f"Verified open leaf k9_u220.v3: forced=[220, 3], |rem|={len(rem_k9_v3)}, target_rem=25", flush=True)

    # Quick baseline: 6-worker CP-SAT on k9_u220.v3 (with slab3 + slab2) to know exact reference time!
    rmap = {u: i for i, u in enumerate(rem_k9_v3)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(rem_k9_v3))]
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)
    forced_set = {220, 3}
    for ents, b in slab3_cuts + slab2_cuts:
        c_f = sum(c for u, c in ents if u in forced_set)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > b - c_f:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b - c_f))
    m.Add(sum(x) >= 25)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 6
    s.parameters.max_time_in_seconds = 30.0
    st = s.Solve(m)
    print(f"  [CP-SAT 6w baseline on k9_u220.v3 (rem=319)] status={s.StatusName(st)} branches={s.NumBranches():,} ({s.WallTime():.2f}s)", flush=True)

    # Also test CP-SAT 6w WITH tube1 cuts on k9_u220.v3!
    for ents, b in tube1_cuts:
        c_f = sum(c for u, c in ents if u in forced_set)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > b - c_f:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b - c_f))
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 6
    s2.parameters.max_time_in_seconds = 30.0
    st2 = s2.Solve(m)
    print(f"  [CP-SAT 6w +tube1 on k9_u220.v3 (rem=319)] status={s2.StatusName(st2)} branches={s2.NumBranches():,} ({s2.WallTime():.2f}s)", flush=True)

    # Save exact k9_u220.v3 test spec for our C++ benchmark!
    json.dump({"forced": [220, 3], "rem": rem_k9_v3, "target_rem": 25, "c1_k9": sorted(c1_verts)},
              open(f"{OUT_DIR}/k9_v3_bench.json", "w"))


if __name__ == "__main__":
    main()
