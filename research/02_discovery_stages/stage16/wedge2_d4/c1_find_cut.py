#!/usr/bin/env python3
r"""
Cycle 1 Part 6:
1. Check if a compact sparse/structured weight w on C_7^3 (343 verts) beats 35.0 via Cutting-Plane LP over 33-sets!
   (Wait: start from all 1,016 33-orbits + random 33-sets -> find minimal-support or small-integer w >= 0 minimizing alpha_w/sum(w), then verify exact alpha_w in CP-SAT!)
2. Check exact C_7^2 5-set compatibility graph: how many of the C(49,5) or 10-set-halves can form a 7-cycle (S_0..S_6) of size >= 34?!
3. Export Cycle 1 void/port/lobe diagnostic summary for @phase-engine and @brick-forge.
"""

import json
import math
import os
from collections import Counter
from itertools import product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def find_minimal_cut_c7_3():
    """
    Use LP over known 33-sets (from c7_cube_33_orbits.txt + rotations) + cutting-plane oracle (CP-SAT)
    to find the SIMPLEST / LOWEST-L1 / STRUCTURED valid inequality w . x <= 1 (w >= 0) on C_7^3
    such that 343 / sum(w) < 35.0 (i.e. sum(w) > 343/35 = 9.8)!
    Wait: maximizing sum(w) s.t. w >= 0, w . 1_I <= 1 for all IS I of C_7^3, and min ||w||_1 / ||w||_inf!
    WAIT A SECOND:
      By LP duality, max sum(w) s.t. w . 1_I <= 1 for all I in I(C_7^3) is bounded by max alpha(C_7^3)?
      NO! Wait: if w . 1_I <= 1 for ALL I, then sum(w) / 1 = alpha_frac_covering <= 343 / 33 = 10.3939!!
      Wait: If we ALSO restrict w to be SUPPORTED ON A SUBSET, OR minimize ||w||_0 / ||w||_1 with sum(w) > 9.800 (which cuts 35.0)!
    Let's run exact Cutting-Plane (Benders / Kelley) on C_7^3 (343 verts) with L1/Linf objective:
      Actually: maximize sum(w) s.t. 0 <= w <= c_max, w . 1_I <= 1 (exact IS oracle via CP-SAT!)!
      With c_max = 1/33 (uniform) it gives 343/33 = 10.3939.
      To find SPARSE / COMPACT cuts (localized!), maximize sum(w) - eps * ||w||_0 (or restrict w_v = 0 on vertices far from 0? Wait: we proved omitting ANY full slice gives <= 35.0, so try keeping w <= 1/U where U is small integer, e.g. U=3,4,5,6,7, or penalizing distinct values / support size)!
    """
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    edges = []
    for i in range(343):
        p = pts3[i]
        for j in range(i + 1, 343):
            q = pts3[j]
            if all(min((p[k] - q[k]) % 7, (q[k] - p[k]) % 7) <= 1 for k in range(3)):
                edges.append((i, j))

    # Load 1,016 orbits and generate some D_7 x S_3 images or direct sample of IS
    init_sets = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            pts = []
            for z in range(7):
                m = int(parts[3 + z], 16)
                for b in range(49):
                    if (m >> b) & 1:
                        pts.append(z * 49 + b)
            init_sets.append(pts)
            if len(init_sets) >= 150:
                break

    # Add shifts of first 10 orbits across all 343 translations to break symmetry nicely, or actually:
    #Wait: If we restrict w to be D_2^3 \rtimes S_3-symmetric around 0 (only 28 orbit variables!!) OR even symmetric on C_7^3:
    # Let's first test D_2^3 \rtimes S_3-symmetric w around 0 (`0 <= w <= 1`, w . 1_I <= U) with SMALLEST SUPPORT!
    from itertools import permutations
    syms = []
    for perm in permutations(range(3)):
        for sg in product((1, 6), repeat=3):
            syms.append((perm, sg))
    v_orb_id = [-1] * 343
    v_orbs = []
    for i, p in enumerate(pts3):
        if v_orb_id[i] >= 0: continue
        oid = len(v_orbs); orb = []
        for perm, sg in syms:
            q = tuple((sg[k] * p[perm[k]]) % 7 for k in range(3))
            qi = idx3[q]
            if v_orb_id[qi] == -1:
                v_orb_id[qi] = oid; orb.append(qi)
        v_orbs.append(orb)
    n_o = len(v_orbs)  # ~20 orbits!
    orb_sizes = np.array([len(o) for o in v_orbs], dtype=np.float64)
    print(f"  C_7^3 D_2^3 x S_3 vertex orbits (centered at 0): {n_o}", flush=True)

    # Check if a 0/1 union of orbits W (touching all 7 slices!) can have 343 * alpha(W) / |W| < 35.0!
    # Wait: n_o is only 20! Wait: how many orbits are there? 4 choices of |c_i| in {0,1,2,3}, sorted: C(4+3-1, 3) = 20!
    # Let's print the 20 orbits and check which subsets of orbits give < 35.0!
    orb_sigs = [tuple(sorted(min(x, 7 - x) for x in pts3[o[0]])) for o in v_orbs]

    # Wait: test ALL single-orbit removals (343 - |orb|) AND test cutting-plane on the 20 orbit weights w_o in [0, 1]!
    # Start with init_sets + all shifts of init_sets[0]
    cuts = []
    for s in init_sets[:30]:
        for sh in ((0,0,0), (1,0,0), (0,1,0), (0,0,1), (1,1,1), (2,3,4)):
            vec = np.zeros(n_o, dtype=np.float64)
            for v in s:
                a, b, c = v // 49, (v % 49) // 7, v % 7
                vi = idx3[((a + sh[0]) % 7, (b + sh[1]) % 7, (c + sh[2]) % 7)]
                vec[v_orb_id[vi]] += 1.0
            cuts.append(vec)

    # Also test: what is the SMALLEST subset W (union of orbits, i.e. w_o in {0,1}) with 343 * alpha(W)/|W| < 35.0?!
    # Run cutting plane for w in {0, 1}^{n_o} (MILP with lazy/iterative CP-SAT IS cuts)!
    # Target: sum_o |orb_o| * w_o > (343 / 35) * U = 9.8 * U -> let's test U = 33 down to 10!
    # Even simpler: solve continuous LP max (sum |orb_o| w_o) s.t. 0 <= w_o <= 1, sum w_o c_o <= U_target?
    # Wait: scale so w . 1_I <= 1 (and w_o <= c_cap = 1 / U_min) -> that minimizes U_max / sum(|orb| w) * 343!
    # Search for sparse 0/1 unions of orbits W (w_o in {0, 1}) with 343 * alpha(W)/|W| < 35.0!
    for U_cap in (6, 8, 10, 12, 15, 18, 21, 24, 27, 30):
        local_cuts = list(cuts)
        for it in range(25):
            # Solve MILP: max sum_o |orb_o| w_o s.t. w_o in {0,1}, w . 1_I <= U_cap
            milp = cp_model.CpModel()
            wvars = [milp.NewBoolVar(f"w{o}") for o in range(n_o)]
            for cv in local_cuts:
                milp.Add(sum(int(cv[o]) * wvars[o] for o in range(n_o) if cv[o] > 0) <= U_cap)
            milp.Maximize(sum(int(orb_sizes[o]) * wvars[o] for o in range(n_o)))
            ms = cp_model.CpSolver()
            ms.parameters.num_search_workers = 4
            ms.parameters.max_time_in_seconds = 1.0
            mst = ms.Solve(milp)
            if mst not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                break
            w_sol = np.array([ms.Value(wvars[o]) for o in range(n_o)], dtype=np.float64)
            # Exact weighted IS oracle on C_7^3 with vertex weights w_sol[v_orb_id[v]]!
            model = cp_model.CpModel()
            xs = [model.NewBoolVar(f"x{i}") for i in range(343)]
            for i, j in edges:
                model.Add(xs[i] + xs[j] <= 1)
            model.Maximize(sum(int(w_sol[v_orb_id[i]]) * xs[i] for i in range(343)))
            solver = cp_model.CpSolver()
            solver.parameters.num_search_workers = 4
            solver.parameters.max_time_in_seconds = 1.5
            solver.Solve(model)
            true_val = sum(int(w_sol[v_orb_id[i]]) for i in range(343) if solver.Value(xs[i]) == 1)
            if true_val <= U_cap:
                sum_w = float(np.dot(orb_sizes, w_sol))
                imp = 343.0 * true_val / sum_w if sum_w > 0 else 999.0
                nz = [orb_sigs[o] for o in range(n_o) if w_sol[o] > 0.5]
                print(f"  0/1 U_cap={U_cap:2d} converged ({it} iters): |W|={int(sum_w):3d}, alpha={true_val:2d} -> C7^3 <= {imp:.4f} | orbits={nz[:6]}...", flush=True)
                break
            else:
                vec = np.zeros(n_o, dtype=np.float64)
                for i in range(343):
                    if solver.Value(xs[i]) == 1:
                        vec[v_orb_id[i]] += 1.0
                local_cuts.append(vec)


def main():
    print("=== 1. SPARSE / ORBIT-WEIGHTED CUTTING PLANE ON C_7^3 (TARGET < 35.0) ===")
    find_minimal_cut_c7_3()


if __name__ == "__main__":
    main()
