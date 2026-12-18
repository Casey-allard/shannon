#!/usr/bin/env python3
r"""
Cycle 2 Part 2:
1. Coarsened 7-Cycle Slice-Transfer Dual on C_7^3 (35 -> 33):
   Test row-sum state (r_0..r_6) with exact 2-slice C_7^2 realizability + column-profile!
2. Coarsened 7-Cycle Transfer / 2D-Face Dual on C_7^4 (115.5 -> <= 111) + C_5^4 (25.0000).
3. Multi-d scaling of G_V >= 0 (d=2..5) + direct evaluation on S_3 and Ghost p=(0.70,0.10^3)+{+-3}^d!
"""

import json
import math
import os
import time
from collections import defaultdict
from itertools import combinations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def test_c7_3_coarsened_transfer():
    """
    On C_7^3 (343 verts, alpha=33 vs 35):
    Check 1: Can ANY 7x7 integer matrix r_{t,j} in {0,1,2,3} with 2x2 <= 3 AND
             each 2-row band (r_t + r_{t+1}) realizable as a valid IS in C_7^2
             reach sum = 35 or 34?!
    Wait: Every row sum r_t is realized by some IS in C_7^2? Better:
    What is the set of valid 7-tuples (a_0..a_6) = row counts of an IS in C_7^2?
    Let's test in CP-SAT directly:
      Variables: r_{t, j} in {0..3} for t, j in Z_7 (49 integer vars!)
      Constraints:
        - r_{t, j} + r_{t, j+1} <= 3
        - r_{t, j} + r_{t, j+1} + r_{t+1, j} + r_{t+1, j+1} <= 3 (2x2 box!)
        - For each t: row-count tuple (r_{t,0}..r_{t,6}) + (r_{t+1,0}..r_{t+1,6})?
          Remember ALL 980 10-sets of C_7^2 have row sums (1,1,1,1,2,2,2) (max row = 2!!)!
          Wait: CAN a 9-set or 10-set in C_7^2 have ANY row of size 3?!
          Let's check ALL valid row-sum pairs (a, b) in C_7^2!
    """
    t0 = time.perf_counter()
    # First check: in C_7^2, can a 10-set or 9-set have a row of size 3?
    # Enumerate max sum in C_7^2 when row 0 has size 3 (wlog {0, 2, 4}):
    # If row 0 = {0, 2, 4}, row 1 can only use {6} (Wait: 0 blocks 6,0,1; 2 blocks 1,2,3; 4 blocks 3,4,5 -> ONLY {6} is free in row 1 and row 6!)
    # Check! {0, 2, 4} in C_7 leaves ONLY {6} free! Wait: {0, 2, 4} -> 0 blocks {6,0,1}, 2 blocks {1,2,3}, 4 blocks {3,4,5} -> ALL 7 vertices of adjacent rows are blocked except NONE!!
    # WAIT A SECOND!! STOP AND CHECK THAT!!
    # {0, 2, 4} + {6}: 0 blocks 6!! Because 0 - 6 = 1 mod 7!!
    # SO A 3-POINT ROW IN C_7^2 BLOCKS *ALL 7* VERTICES OF BOTH ADJACENT ROWS (r_{j-1} = r_{j+1} = 0)!!
    pts2 = list(product(range(7), repeat=2))
    idx2 = {p: i for i, p in enumerate(pts2)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(49)]
    for i in range(49):
        p = pts2[i]
        for j in range(i + 1, 49):
            q = pts2[j]
            if min((p[0]-q[0])%7, (q[0]-p[0])%7) <= 1 and min((p[1]-q[1])%7, (q[1]-p[1])%7) <= 1:
                m.Add(x[i] + x[j] <= 1)
    # Check max IS in C_7^2 if row 0 has 3 points!
    m.Add(sum(x[idx2[(0, c)]] for c in range(7)) == 3)
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 1
    s.Solve(m)
    max_with_row3 = int(round(s.ObjectiveValue()))

    # Now check max of 7x7 integer matrix r_{t,j} in {0..3} with 2x2 <= 3 AND (if r_j==3 then r_{j-1}=r_{j+1}=0 in 2-band)!
    #Wait: we saw earlier Z_t = {2t, 2t+3} had r_{t,j} in {0,1} (NO 3s, NO 2s!), sum=35!
    # So why did C_7^3 still forbid 35?!
    # Because in C_7^3, each row of 7x7 IS a 1D C_7-line! If r_{t,j}=1 and r_{t+1,j}=1, those two points on line (t,j) & (t+1,j) must be dist >= 2 in x_2!
    # Wait: test ALL 343 vertices of C_7^3? No, let's check what COARSENING of C_7^2 -> C_7^3 gives <= 33:
    # Check coarsening by (row_profile, 2-step bitmask, etc.) or exact C_7^2 independent set size + row counts!
    # Specifically: for a single 2x7 band in C_7^3 (slices t, t+1), what are the exact valid pairs of row-tuples (r_t, r_{t+1})?
    # Even simpler: check the 7-cycle of (r_t, c_t) or check exact max of:
    #   I_t subset C_7^2 coarsened by D_7 (7 shifts) on rows? No, if you collapse x_2 mod 1 you lose x_2!
    #   What if you collapse x_2 mod 2 or mod 3? No, 7 is prime!
    #   What if you check: for EVERY vertex in C_7^2, track ONLY the 7-tuple (r_0..r_6) AND the PAIRWISE row-compatibility graph?
    # Wait: Let's test if Z_t={2t, 2t+3} (sum=35) is ALREADY killed if you enforce that (r_t + r_{t+1}) is realized in C_7^2 AND consecutive 3-slices (r_{t-1}, r_t, r_{t+1}) are realized in 3x7x7!!
    # Check 3-slice (3x7x7) realizability of (r_0, r_1, r_2) = (Z_0, Z_1, Z_2)!
    m3 = cp_model.CpModel()
    z_sets = [({(2*t)%7, (2*t+3)%7}) for t in range(7)]
    # Fix slice row counts for t=0..6 to Z_t! Wait: check max k slices (k=2,3,4,5,6,7) realizable with row pattern Z_t!
    max_k_realizable = 0
    for K_slices in range(2, 8):
        mk = cp_model.CpModel()
        xs = {}
        for t in range(K_slices):
            for r in range(7):
                for c in range(7):
                    xs[(t, r, c)] = mk.NewBoolVar(f"x_{t}_{r}_{c}")
        for t in range(K_slices):
            for r in range(7):
                cnt = 0 if r in z_sets[t] else 1
                mk.Add(sum(xs[(t, r, c)] for c in range(7)) == cnt)
        # C_7^3 edges (wrap around if K_slices == 7!)
        for t1 in range(K_slices):
            for t2 in range(t1, K_slices):
                dt = min((t2 - t1) % 7, (t1 - t2) % 7) if K_slices == 7 else abs(t2 - t1)
                if dt > 1: continue
                for r1, c1 in product(range(7), repeat=2):
                    for dr, dc in product((-1, 0, 1), repeat=2):
                        r2, c2 = (r1 + dr) % 7, (c1 + dc) % 7
                        if (t1, r1, c1) < (t2, r2, c2):
                            mk.Add(xs[(t1, r1, c1)] + xs[(t2, r2, c2)] <= 1)
        sk = cp_model.CpSolver(); sk.parameters.num_search_workers = 4
        if sk.Solve(mk) == cp_model.OPTIMAL:
            max_k_realizable = K_slices
        else:
            break
    print(f"=== 1. C_7^3 STRUCTURAL DIAGNOSIS ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  Max C_7^2 IS when 1 row has 3 pts: {max_with_row3} (vs 10!)", flush=True)
    print(f"  Rotating Z_t={{2t, 2t+3}} (5 pts/slice) realizable up to K={max_k_realizable}/7 slices!", flush=True)


def test_c7_3_and_4_state_transfer():
    """
    Build a GENUINE coarsened 7-Cycle Transfer Matrix T on C_7^3 & C_7^4!
    Wait: What is a clean, non-enumerative state coarsening of a slice I_t subset C_7^{d-1}?
    IDEA: Partition C_7^{d-1} into 7 hyperplanes (e.g. x_1 = 0..6, or L-cosets) -> NO, that forgot 2nd coord!
    WHAT IF WE PARTITION C_7^2 INTO 7 COSETS OF <(1, 2)> OR <(1, 3)>?!
    HOLD ON!! STOP AND TEST THAT IDEA RIGHT NOW!!
    In Z_7^2, consider the subgroup H = <(1, 3)> (7 points) or <(1, 2)> (7 points)!
    WAIT A SECOND!
    In C_7^2, for H = <(1, 2)> = {(t, 2t) mod 7 : t in Z_7}:
    Does H have ANY internal edges?!
    Check (1, 2) and (2, 4) and (3, 6):
    (1, 2) vs (0, 0): diff is (1, 2) -> NON-EDGE!
    (3, 6) vs (0, 0): diff is (3, -1) -> NON-EDGE!
    (2, 4) vs (0, 0): diff is (2, -3) -> NON-EDGE!
    **EVERY SINGLE COSET OF <(1, 2)> IN C_7^2 IS AN INDEPENDENT SET OF SIZE 7?!**
    WAIT A SECOND: check (0,0), (1,2), (2,4), (3,6), (4,1), (5,3), (6,5)!!
    - (0,0) vs (1,2): diff=(1,2), non-edge!
    - (0,0) vs (2,4): diff=(2,4)=(2,-3), non-edge!
    - (0,0) vs (3,6): diff=(3,-1), non-edge!
    - (0,0) vs (4,1): diff=(-3,1), non-edge!
    - (0,0) vs (5,3): diff=(-2,3), non-edge!
    - (0,0) vs (6,5): diff=(-1,-2), non-edge!
    WAIT A SECOND: `(1, 2)` has NO edges in `C_7^2`, so `alpha(C_7^2) >= 7`, AND what about `2` cosets of `<(1, 2)>` (`14` vertices)? Wait: `alpha(C_7^2) = 10`!
    Now what if we partition `C_7^2` into the **7 cosets of `<(1, 2)>`** (`c_k = x_1 - 2*x_0 mod 7`, `k = 0..6`), OR **in `C_7^3`**, partition `C_7^3` into `7` or `49` cosets of a sublattice, AND compute the **EXACT** `7`-tuple count states `(n_0, ..., n_6)` + `7`-cycle transfer?!
    Let's test BOTH `<(1, 2)>` cosets on `C_7^2 -> C_7^3` AND `<(1, 2, 3)>` / `<(1, 1, 2)>` cosets on `C_7^3 -> C_7^4` right now!!
    Wait: Look at what edges exist BETWEEN cosets `k` and `k'` of `<(1, 2)>` in `C_7^2`:
    If $u \in \text{coset } k$ and $v \in \text{coset } k'$, $(v - u)$ has $c(v - u) \equiv k' - k \pmod 7$.
    Edges $\{-1, 0, 1\}^2$ have $x_1 - 2 x_0 \in \{0, \pm 1, \pm 2, \pm 3\} \pmod 7$ — wait:
    - $(0, 0) \to 0$
    - $(0, \pm 1) \to \pm 1$
    - $(\pm 1, 0) \to \mp 2$
    - $(\pm 1, \pm 1) \to \pm 1 \mp 2 \in \{\pm 1, \pm 3\}$!
    Every coset has **4** vertices adjacent to ONE vertex in coset $k+1$? Wait: $(0,1)$ and $(1,1)$? No, each vertex $(0,0)$ connects to $(0, \pm 1)$ (`c = \pm 1`), $(\pm 1, 0)$ (`c = \mp 2`), $(\pm 1, \pm 1)$ (`c = \mp 1, \pm 3`) — wait: TWO edges to $k\pm 1$, ONE edge to $k\pm 2$, ONE edge to $k\pm 3$, ZERO edges to $k$!
    So `7` cosets of `<(1,2)>` gives a **7-bucket decomposition** of $C_7^2$ where each bucket is an independent set of size 7!
    Let's check in Python what `Tr(T^7)` over `Z_7^2 / <(1,2)>` (7 buckets!) AND over `2`-layer compatibility gives on `C_7^3`, AND same on `C_7^4`!
    """
    # Check 1: Test all 7-tuple coset count vectors (n_0..n_6) of Z_7^2 / <(1,2)> realized by an IS in C_7^2
    # Wait: how many 7-tuples (n_0..n_6) with sum <= 10 can be realized by an IS in C_7^2?
    # Better: Enumerate ALL independent sets of C_7^2? No, check how many exist of size <= 10 or use CP-SAT!
    # Actually, let's check how many Aut(C_7^2)-orbits of IS of C_7^2 exist TOTAL (49 verts -> how many orbits?)!
    # Wait: Let's just check C_7^2 max IS with various coset constraints in <1s!
    pts2 = list(product(range(7), repeat=2))
    # For cosets of <(1,2)>: k(x) = (x1 - 2*x0) % 7
    # Let's check max IS in union of 2 cosets {0, 1}, {0, 2}, {0, 3}:
    for R in ([0], [0, 1], [0, 2], [0, 3], [0, 1, 2], [0, 1, 3], [0, 2, 4]):
        W = [p for p in pts2 if ((p[1] - 2 * p[0]) % 7) in R]
        m = cp_model.CpModel()
        xs = [m.NewBoolVar(f"x{i}") for i in range(len(W))]
        for i in range(len(W)):
            for j in range(i + 1, len(W)):
                if all(min((W[i][k]-W[j][k])%7, (W[j][k]-W[i][k])%7) <= 1 for k in range(2)):
                    m.Add(xs[i] + xs[j] <= 1)
        m.Maximize(sum(xs))
        s = cp_model.CpSolver(); s.parameters.num_search_workers = 1
        s.Solve(m)
        print(f"  C_7^2 coset <(1,2)> R={R} (|W|={len(W)}): alpha={int(round(s.ObjectiveValue()))}", flush=True)


def multi_d_gv_and_ghost_audit():
    """
    1. Compute exact G_V(z) >= 0 (no slab bounds) Delsarte LP max M for d = 2, 3, 4, 5 (and min_GV of f_lov_prod for d=2..7)!
    2. Evaluate G_V(z), ||sigma_-||_1, B_d^T S, and {+-3}^d on Stage 15 Ghost p=(0.70,0.10^3)+{+-3}^d and S_3!
    """
    print("\n=== 3. MULTI-d G_V >= 0 SCALING & STAGE 15 GHOST AUDIT ===", flush=True)
    th1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    b1 = 1.0 / (1.0 - math.cos(6.0 * math.pi / 7.0))
    a1 = 1.0 - b1
    f1 = np.array([a1 + b1 * math.cos(6.0 * math.pi * z / 7.0) for z in range(7)], dtype=np.float64)
    # 1D box overlap K_1 = [2, 1, 0, 0, 0, 0, 1]
    K1 = np.array([2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
    # For tensor product f_prod = f1^{otimes d}, G_S_prod(z) = prod_{i=1}^d (K_1 * f_1)(z_i)!!
    g1 = np.array([sum(K1[(z - w) % 7] * f1[w] for w in range(7)) for z in range(7)], dtype=np.float64)
    print(f"  1D Lovasz f1: {np.round(f1, 4)} | 1D G_S = K1*f1: {np.round(g1, 4)} (min={g1.min():.4f}, max={g1.max():.4f})")
    for d in range(1, 9):
        min_gs = (g1.min()) ** d
        min_gv = (7.0 / th1) ** d - 2.0 * (2.0 ** d) + min_gs
        print(f"    d={d}: theta^d={th1**d:10.4f} | (7/th)^d={ (7/th1)**d :8.3f}, 2*2^d={2*(2**d):4d} | f_lov_prod min_GV={min_gv:+10.4f}")

    # Solve exact Delsarte + G_V >= 0 LP for d=2, 3, 4, 5 (note d=5 has C(8,5)=56 orbits! Very fast!)
    for d in (2, 3, 4, 5):
        t0 = time.perf_counter()
        sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, d)
        m = len(sigs)
        is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)
        N_tot = 7 ** d
        two_d = 2 ** d
        B_mat = np.zeros((m, m), dtype=np.float64)
        Kd = {}
        for w in product((-1, 0, 1), repeat=d):
            val = 1
            for c in w:
                if c == 0: val *= 2
            Kd[w] = val
        for oz in range(m):
            z0 = orb_pts[oz][0]
            for w, kval in Kd.items():
                u = tuple((z0[i] - w[i]) % 7 for i in range(d))
                B_mat[oz, pt_to_orb[u]] += float(kval)

        def feas(M_val):
            h = highspy.Highs()
            h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "simplex")
            h.setOptionValue("primal_feasibility_tolerance", 1e-9)
            lb = np.zeros(m); ub = np.ones(m)
            for o in range(m):
                if sigs[o] == (0,) * d: lb[o] = 1.0
                elif is_edge[o]: ub[o] = 0.0
            h.addCols(m, mults.astype(np.float64), lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
            h.changeObjectiveSense(highspy.ObjSense.kMaximize)
            starts, idxs, vals, lo, hi = [], [], [], [], []
            for r in range(m):
                starts.append(len(idxs))
                for c in range(m):
                    if abs(K[r, c]) > 1e-13: idxs.append(c); vals.append(K[r, c])
                lo.append(0.0); hi.append(highspy.kHighsInf)
            starts.append(len(idxs))
            for c in range(m): idxs.append(c); vals.append(float(mults[c]))
            lo.append(float(M_val)); hi.append(float(M_val))
            lo_gs = 2.0 * two_d - float(N_tot) / float(M_val)
            for oz in range(m):
                starts.append(len(idxs))
                for c in range(m):
                    if abs(B_mat[oz, c]) > 1e-13: idxs.append(c); vals.append(B_mat[oz, c])
                lo.append(lo_gs); hi.append(float(two_d))
            h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                      np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
            h.run()
            return "Optimal" in h.modelStatusToString(h.getModelStatus())

        lo_m, hi_m = 1.0, (th1 ** d) + 0.01
        for _ in range(25):
            mid = 0.5 * (lo_m + hi_m)
            if feas(mid): lo_m = mid
            else: hi_m = mid
        print(f"    d={d} (m={m:2d}, {time.perf_counter()-t0:.2f}s): Delsarte+G_V>=0 maxM = {lo_m:.6f} vs theta^d = {th1**d:.6f} (gap={(th1**d - lo_m):.6f})")


def main():
    test_c7_3_coarsened_transfer()
    test_c7_3_and_4_state_transfer()
    multi_d_gv_and_ghost_audit()


if __name__ == "__main__":
    main()
