#!/usr/bin/env python3
"""Quick 5s check of:
1. Exact LP reduced costs and tail LP alpha(V \ A_k) on Z4_H150_152_4D (to design optimal C++ exact B&B).
2. Check how fast CP-SAT solves k=10 with 2 workers vs 6 workers, and check max-clique / high-deg branching!
"""
from __future__ import annotations
import json, os, sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "2"

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c")
from z4_exact_decider import build_z4_exact, solve_lp_sub


def main():
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts

    # Reconstruct greedy_LP_kill order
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
        best_idx = max(range(len(rem_orbs)), key=lambda i: (sum(float(x_cur[amap[u]]) for u in rem_orbs[i] if u in amap), len(rem_orbs[i]), len(adj[rem_orbs[i][0]])))
        chosen = rem_orbs.pop(best_idx)
        ord_B.append(chosen)
        forb_B |= set(chosen)

    # Check LP of tail V \ (O_0 U ... U O_k) for k = 0..14!
    forb = set()
    print("Tail LP values V \\ (O_0 U ... U O_k):")
    for k in range(16):
        forb |= set(ord_B[k])
        avail = [v for v in range(n) if v not in forb]
        lp_t, _ = solve_lp_sub(avail, [], all_lp)
        print(f"  after deleting O_0..O_{k:2d}: |avail|={len(avail):3d}, LP={lp_t:.5f}")

    # Check LP reduced costs at root (global 566v)!
    r_i, c_i, v_i, rhs_i = [], [], [], []
    for ci, (ents, b) in enumerate(all_lp):
        for u, c in ents:
            r_i.append(ci); c_i.append(u); v_i.append(float(c))
        rhs_i.append(float(b))
    A = coo_matrix((v_i, (r_i, c_i)), shape=(len(all_lp), n)).tocsc()
    res = linprog(-np.ones(n), A_ub=A, b_ub=np.array(rhs_i), bounds=(0, 1), method="highs")
    # Reduced costs for min -sum x: res.lower.marginals (rc >= 0 for x_u = 0; forcing x_u = 1 increases obj by rc, so decreases max sum x by rc!)
    rc = res.lower.marginals
    print(f"\nGlobal LP = {-res.fun:.6f}, gap to 27 = {-res.fun - 27.0:.4f}")
    print(f"Reduced cost distribution: max={np.max(rc):.4f}, >0.5: {np.sum(rc>0.5)}, >1.0: {np.sum(rc>1.0)}, >1.75: {np.sum(rc>1.75)}, ==0: {np.sum(rc<1e-6)}")

    # Check greedy clique-partition coloring number of Z4_H150_152_4D (566v) and k=10 (353v)!
    def greedy_clq_cover(verts):
        rem = set(verts)
        cnt = 0
        while rem:
            # Pick max-size clique intersecting rem
            best = max(cliques, key=lambda c: sum(1 for u in c if u in rem))
            hit = [u for u in best if u in rem]
            if not hit:
                cnt += len(rem)
                break
            for u in hit:
                rem.remove(u)
            cnt += 1
        return cnt
    print(f"Greedy clique-cover bound: full(566v)={greedy_clq_cover(range(n))}, k10(353v)={greedy_clq_cover([v for v in range(n) if v != ord_B[10][0] and v not in adj[ord_B[10][0]] and v not in set().union(*ord_B[:10])])}")

    # Check how many non-adjacent pairs exist inside O_0 (16v) and how many vertices of Z4 can be fixed by a 2nd-level orbit!
    # Wait: at k=0, O_0 has size 16, u0 = O_0[0], |Stab(u0)| = 1. What if we reorder orbits so SMALL orbits
    # (|O| = 2, 4, 8) with LARGE stabilizers are checked? No, deleting small orbits doesn't shrink V.
    # Check: what is the MAXIMUM stabilizer size among ALL 52 orbits?
    stabs = []
    for k, orb in enumerate(ord_B):
        u0 = orb[0]
        st = sum(1 for pm in spec["N_perms"] if pm[u0] == u0)
        stabs.append((k, len(orb), st))
    print(f"Stabilizers of ord_B[0..14]: {stabs[:15]}")


if __name__ == "__main__":
    main()
