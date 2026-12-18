#!/usr/bin/env python3
"""Step 16 Track 2 — Fast Structural, Symmetry, and Residual Anatomy Diagnostic for Z4_H150_152_4D (k4..k0)."""
from __future__ import annotations

import json
import os
import sys
import time
from collections import Counter

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)

    print(f"Loaded Z4_H150_152_4D: n={n}, |E|={sum(len(a) for a in adj)//2}, cliques={len(cliques)}, orbits={len(orbits)}, |N/H|={len(perms)}")
    deg_dist = Counter(len(adj[u]) for u in range(n))
    print(f"Degree distribution across 566v: min={min(deg_dist)}, max={max(deg_dist)}, distinct={len(deg_dist)}")

    # Check orbit sizes and degrees for k=0..14
    print("\n--- Orbits k=0..14 anatomy ---")
    for k in range(15):
        o = orbits[k]
        u0 = o[0]
        forb = set()
        for j in range(k):
            forb |= set(orbits[j])
        rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        lp_v, _ = solve_lp_sub(rem, [u0], all_lp)
        in_wit = sum(1 for v in o if v in wset)
        # Stabilizer size of u0 in N/H
        stab = [p for p in perms if p[u0] == u0]
        # Non-neighbors of u0 in O_k
        nn_ok = [v for v in o if v != u0 and v not in adj[u0]]
        print(f"  k={k:2d} u0={u0:3d} |O_k|={len(o):2d} |stab|={len(stab)} deg={len(adj[u0]):3d} rem={len(rem):3d} 1+LP={1+lp_v:7.4f} nn_in_Ok={len(nn_ok):2d} wit26={in_wit}")

    # Inspect U5 = O_0 U ... U O_4
    U5 = sorted(u for k in range(5) for u in orbits[k])
    V_minus_U5 = [u for u in range(n) if u not in set(U5)]
    lp_no_U5, _ = solve_lp_sub(V_minus_U5, [], all_lp)
    print(f"\n--- U5 = O_0..O_4 (|U5|={len(U5)}, |V\\U5|={len(V_minus_U5)}) ---")
    print(f"  LP(G[V \\ U5]) = {lp_no_U5:.5f}")
    print(f"  |wit26 cap U5| = {sum(1 for u in U5 if u in wset)}, |wit26 cap V\\U5| = {sum(1 for u in V_minus_U5 if u in wset)}")

    # Check graph structure inside U5!
    U5_set = set(U5)
    e_U5 = sum(sum(1 for w in adj[u] if w in U5_set) for u in U5) // 2
    print(f"  |E(G[U5])| = {e_U5}, avg_deg_in_U5 = {2*e_U5/len(U5):.2f}")
    lp_U5, _ = solve_lp_sub(U5, [], all_lp)
    print(f"  LP(G[U5]) = {lp_U5:.5f}")

    # For each k in 0..4, check |rem \ U5| and LP when forbidding rest of U5!
    print("\n--- For each k in 0..4: effect of splitting S cap U5 == {u_k} vs >= 2 ---")
    for k in range(5):
        u0 = orbits[k][0]
        forb = set()
        for j in range(k):
            forb |= set(orbits[j])
        rem_full = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        rem_out_U5 = [v for v in rem_full if v not in U5_set]
        rem_in_U5 = [v for v in rem_full if v in U5_set]
        lp_out, _ = solve_lp_sub(rem_out_U5, [u0], all_lp)
        # Count distinct orbits of (u0, v) for v in rem_in_U5 under N/H when v in O_k!
        nn_ok = [v for v in orbits[k] if v != u0 and v not in adj[u0]]
        pair_orbs = set()
        for v in nn_ok:
            canon = min(tuple(sorted((p[u0], p[v]))) for p in perms)
            pair_orbs.add(canon)
        print(f"  k={k} u0={u0:3d}: rem_full={len(rem_full):3d} | rem_out_U5={len(rem_out_U5):3d} (1+LP={1+lp_out:.4f}) | rem_in_U5={len(rem_in_U5):2d} | nn_Ok={len(nn_ok):2d} ({len(pair_orbs)} sym pair-orbs)")

    # Check if there are EXTRA graph automorphisms beyond N/H!
    # Look at degree + common-neighbor degree signature of vertices in O_0..O_4!
    print("\n--- Checking if O_0..O_4 are locally isomorphic (extra Aut(G) check) ---")
    for k in range(5):
        u0 = orbits[k][0]
        nbr_degs = tuple(sorted(len(adj[w]) for w in adj[u0]))
        tri_cnt = sum(1 for w in adj[u0] for z in adj[u0] if w < z and z in adj[w])
        c_sz = Counter(len(c) for c in cliques if u0 in c)
        print(f"  k={k} u0={u0:3d}: deg={len(adj[u0])}, tris={tri_cnt}, clq_inc={dict(sorted(c_sz.items()))}, nbr_deg_min/max=({nbr_degs[0]},{nbr_degs[-1]})")

    # Also check ALL 52 orbits' local invariants to see if ANY two orbits could be equivalent!
    sigs = {}
    for k in range(len(orbits)):
        u0 = orbits[k][0]
        nbr_degs = tuple(sorted(len(adj[w]) for w in adj[u0]))
        tri_cnt = sum(1 for w in adj[u0] for z in adj[u0] if w < z and z in adj[w])
        sig = (len(orbits[k]), len(adj[u0]), tri_cnt, nbr_degs)
        sigs.setdefault(sig, []).append(k)
    dups = {k: v for k, v in sigs.items() if len(v) > 1}
    print(f"Orbits sharing (size, deg, tris, nbr_degs) across all 52 orbits: {list(dups.values())}")
    print(f"Done in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
