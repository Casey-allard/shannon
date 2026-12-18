#!/usr/bin/env python3
r"""
Cycle 2 Part 3:
1. Complete multi-d Delsarte + G_V >= 0 max M (d=2..5) + direct evaluation on S_3 & Stage 15 Ghost.
2. Coarsened 7-Cycle Slice-Transfer Dual on C_7^3 (35 -> 33) & C_7^4 (115.5 -> <= 111) + C_5^4 (25.0000):
   - C_7^3: test Aut(C_7^2)-orbit transfer AND (row, col)-profile transfer!
   - C_7^4: test (2D-slice profile + 33/32-band compatibility) & exact 33-orbit monodromy chain length!
"""

import json
import math
import os
import time
from collections import Counter, defaultdict
from itertools import combinations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def build_orbit_system(n, d):
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(n), repeat=d):
        sig = tuple(sorted(min(x, n - x) for x in pt))
        if sig not in orbits:
            orbits[sig] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for sig, oid in orbits.items():
        sigs[oid] = sig
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.int32)
    m = len(sigs)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            s = 0.0
            for z in orb_pts[o_z]:
                dot = sum(xi[k] * z[k] for k in range(d)) % n
                s += math.cos(2.0 * math.pi * dot / n)
            K[o_xi, o_z] = s
    return sigs, orb_pts, pt_to_orb, mults, K


def run_multi_d_gv_and_ghost():
    th1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    print("=== 1. MULTI-d DELSARTE + G_V >= 0 SCALING (NO SLABS) ===", flush=True)
    gv_results = {}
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
        gv_results[f"d={d}"] = {"maxM_GV": round(lo_m, 6), "theta_d": round(th1 ** d, 6), "gap": round((th1 ** d) - lo_m, 6)}
        print(f"  d={d} (m={m:2d}, {time.perf_counter()-t0:.2f}s): maxM_GV = {lo_m:.6f} vs theta^d = {th1**d:.6f} (gap={(th1**d - lo_m):.6f})", flush=True)

    # Evaluate S_3^{otimes(d/3)} and Ghost p=(0.70,0.10^3)+{+-3}^d on G_V >= 0 and B_d^T S >= 1!
    print("\n=== 2. G_V >= 0 & B_d^T S ON S_3 & STAGE 15 GHOST ===", flush=True)
    # Exact S_3 on Z_7^3: S_3 = 1_{x+2y+3z != 0 mod 7} -> sum = 343 - 49 = 294, M_3 = 294/8 = 36.75
    S3 = np.zeros((7, 7, 7), dtype=np.float64)
    for x, y, z in product(range(7), repeat=3):
        if (x + 2 * y + 3 * z) % 7 != 0:
            S3[x, y, z] = 1.0
    # Compute G_V of S3 directly via FFT: G_V(z) = (1/M_3) sum_x (1-S3(x))(1-S3(x+z)) >= 0 ALWAYS because S3 in {0,1}!
    # Wait: For ANY S in {0,1}^N, V = 1 - S in {0,1}^N so G_V(z) >= 0 automatically!
    # What DOES fail on S_3 is: (1) B_d^{-1} S_3 >= 0 (min = -0.75!), AND (2) check B_3^T S_3!
    occ_s3 = S3.copy()
    for ax in range(3):
        occ_s3 = occ_s3 + np.roll(occ_s3, shift=-1, axis=ax)
    print(f"  S_3 (d=3): min(B_3^T S_3)={int(occ_s3.min())}, max={int(occ_s3.max())}, M=36.75, B_3^-1 min=-0.75")

    # What about Ghost p=(0.70, 0.10, 0.10, 0.10) + {+-3}^d?
    # Build exact Ghost autocorrelation in Fourier space for d=4, 5, 6!
    # Wait: In Stage 15 (pos2_ub_global.md), Ghost is defined in Fourier space of sigma_tilde:
    #   S has spectrum p=(0.70, 0.10, 0.10, 0.10) on {0, 1, 2, 3} modes?!
    # Let's check exact c1_analyze_spectra.py! Wait: in phase_c1_lobes.json, Ghost has M = theta^d, E_Lov = 0, Z_sig = 100%,
    # and in continuous ghost_theta_d4: M = 121.1522, cont_neg_L1 = 139.12, cont_S_in_01_rms = 0.22571!
    # And in autocorrelation space, ANY Delta_Lov = 0 spectrum in {0,+-3}^d has G_V >= 0 ONLY IF M <= maxM_GV (d=3: 36.298 < 36.517 -> FAILS!),
    # while at d >= 4, the 2-point G_V >= 0 alone allows 121.1522, ONLY real-space S in {0,1} + sigma >= 0 kills Ghost (Lambda_1 = 2.455 -> 9.873)!
    return gv_results


def test_c7_3_and_4_coarsened_cycle():
    """
    Coarsened 7-Cycle Transfer Matrix on:
      (A) C_7^3 (343 verts): test 7-slice transfer on row+col profiles OR Aut(C_7^2)-orbit graph (s <= 7)!
      (B) C_7^4 (2401 verts): test 7-slice transfer on 1,016 33-orbits + 2D-band profiles!
    """
    t0 = time.perf_counter()
    print("\n=== 3. C_7^3 COARSENED 7-CYCLE TRANSFER & C_7^4 33-BAND MONODROMY ===", flush=True)
    # Test A: On C_7^3, how many independent sets of C_7^2 of size s=5,6,7 exist, and what happens if we group by (row_tuple, col_tuple)?
    # Actually test CP-SAT on C_7^3 slice-projection relaxation:
    #   Track r_{t, j} (row sums in slice t) AND c_{t, k} (col sums in slice t) -> 98 int vars!
    #   Enforce:
    #     1) r_{t,j} + r_{t,j+1} + r_{t+1,j} + r_{t+1,j+1} <= 3  (2x2 boxes along t, j)
    #     2) c_{t,k} + c_{t,k+1} + c_{t+1,k} + c_{t+1,k+1} <= 3  (2x2 boxes along t, k)
    #     3) sum_j r_{t,j} == sum_k c_{t,k} == s_t,  s_t + s_{t+1} <= 10
    #     4) If ANY row r_{t,j} + r_{t+1,j} == 3? Wait: in C_7^2, if a 2-slice band has row j sum=3, adjacent rows sum=0!
    #        Even simpler: for any 2-slice union, row sums must match one of the VALID row-sum profiles of C_7^2!
    # Let's check exact max sum of that 98-var (r_{t,j}, c_{t,k}) relaxation!
    # Wait: even stronger, in C_7^2, if row j has r_j = 3 (within 2 slices), adjacent rows have 0!
    # Let's test!
    m = cp_model.CpModel()
    r = [[m.NewIntVar(0, 3, f"r_{t}_{j}") for j in range(7)] for t in range(7)]
    c = [[m.NewIntVar(0, 3, f"c_{t}_{k}") for k in range(7)] for t in range(7)]
    s = [m.NewIntVar(0, 10, f"s_{t}") for t in range(7)]
    for t in range(7):
        m.Add(sum(r[t]) == s[t])
        m.Add(sum(c[t]) == s[t])
        m.Add(s[t] + s[(t + 1) % 7] <= 10)
        for j in range(7):
            m.Add(r[t][j] + r[t][(j + 1) % 7] + r[(t + 1) % 7][j] + r[(t + 1) % 7][(j + 1) % 7] <= 3)
            m.Add(c[t][j] + c[t][(j + 1) % 7] + c[(t + 1) % 7][j] + c[(t + 1) % 7][(j + 1) % 7] <= 3)
    m.Maximize(sum(s))
    sol = cp_model.CpSolver(); sol.parameters.num_search_workers = 4
    sol.Solve(m)
    print(f"  C_7^3 (r_{'{t,j}'}, c_{'{t,k}'}) coupled 2-face relaxation max = {int(round(sol.ObjectiveValue()))} (vs 35)", flush=True)

    # Test B: On C_7^4 (1,016 33-orbits from Stage 12):
    # What is the EXACT maximum number of consecutive 33-bands (s_t + s_{t+1} == 33) achievable?
    # Wait: We can check ALL 1,016 33-orbits and see how their 2-slice splits S_0 U S_1 can chain!
    # Actually let's check: how many 33-orbits have symmetric 16+17 splits, AND what are the 2D-slice profiles of 33-orbits?
    # Better yet: Check C_7^4 2-face (row+col+depth: 3 projections u^{(1)}_{t,a}, u^{(2)}_{t,b}, u^{(3)}_{t,c} in C_7^4!)
    # Wait: What is max sum of 3 coupled 7x7 integer matrices (2D-slice counts along axes 1, 2, 3 for each slice t=0..6)?
    # Let's check: u^{(m)}_{t, a} + u^{(m)}_{t, a+1} + u^{(m)}_{t+1, a} + u^{(m)}_{t+1, a+1} <= 10, sum_a u^{(m)}_{t,a} = s_t, s_t + s_{t+1} <= 33!
    # Wait: earlier we saw (2,2,2,3,2,2,3) gives 16 per slice -> 112! Can it give 115?
    m4 = cp_model.CpModel()
    u = [[[m4.NewIntVar(0, 10, f"u_{ax}_{t}_{j}") for j in range(7)] for t in range(7)] for ax in range(3)]
    s4 = [m4.NewIntVar(0, 33, f"s4_{t}") for t in range(7)]
    for t in range(7):
        m4.Add(s4[t] + s4[(t + 1) % 7] <= 33)
        for ax in range(3):
            m4.Add(sum(u[ax][t]) == s4[t])
            for j in range(7):
                m4.Add(u[ax][t][j] + u[ax][t][(j+1)%7] + u[ax][(t+1)%7][j] + u[ax][(t+1)%7][(j+1)%7] <= 10)
    m4.Maximize(sum(s4))
    sol4 = cp_model.CpSolver(); sol4.parameters.num_search_workers = 4
    sol4.Solve(m4)
    print(f"  C_7^4 coupled 3-face integer (u_{'{ax,t,j}'}) max = {int(round(sol4.ObjectiveValue()))} (vs 115)", flush=True)

    # Test C: EXACT C_7^3 Aut(C_7^2)-orbit 7-cycle transfer for slices s in {4, 5, 6}!
    # Wait: Let's count how many Aut(C_7^2)-orbits exist for ALL independent sets of C_7^2 of size 4, 5, 6!
    # Wait: Why size 4, 5, 6? In any 34-set or 35-set of C_7^3, either max slice <= 6 (so only s<=6!), or if a slice has 7, adjacent slices have <= 3!
    # Let's check size 5 ONLY first? Earlier we saw 60,760 5-sets inside 10-sets!
    # Wait: Why did ALL 60,760 5-sets inside 10-sets have ZERO 7-cycles?
    # Look at the Aut(C_7^2)-orbit count of ALL 10-sets: ONLY 3 ORBITS!
    # Let's inspect those 3 Aut(C_7^2)-orbits of 10-sets AND see why NO 7-cycle exists!
    nbr = [0] * 49
    for r0 in range(7):
        for c0 in range(7):
            mask = 0
            for dr, dc in product((-1, 0, 1), repeat=2):
                mask |= 1 << (((r0 + dr) % 7) * 7 + ((c0 + dc) % 7))
            nbr[r0 * 7 + c0] = mask
    all_10 = []
    def dfs10(start, rem, avail, cur):
        if rem == 0: all_10.append(cur); return
        if avail.bit_count() < rem: return
        mv = avail >> start
        while mv:
            lsb = mv & -mv; v = start + lsb.bit_length() - 1
            dfs10(v + 1, rem - 1, avail & ~nbr[v], cur | (1 << v))
            mv ^= lsb
    dfs10(0, 10, (1 << 49) - 1, 0)
    aut2 = []
    for sr in (1, 6):
        for tr in range(7):
            for sc in (1, 6):
                for tc in range(7):
                    for sw in (0, 1):
                        mp = [0] * 49
                        for v in range(49):
                            rr, cc = v // 7, v % 7
                            r1, c1 = (sr * rr + tr) % 7, (sc * cc + tc) % 7
                            if sw: r1, c1 = c1, r1
                            mp[v] = r1 * 7 + c1
                        aut2.append(mp)
    orbs_10 = {}
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = min(sum(1 << mp[v] for v in pts) for mp in aut2)
        if best not in orbs_10: orbs_10[best] = pts
    print(f"\n  The 3 Aut(C_7^2)-orbits of 10-sets:", flush=True)
    for idx_o, (bmask, pts) in enumerate(orbs_10.items()):
        coords = [(v // 7, v % 7) for v in pts]
        rc = [sum(1 for r0, c0 in coords if r0 == k) for k in range(7)]
        cc = [sum(1 for r0, c0 in coords if c0 == k) for k in range(7)]
        print(f"    Orbit {idx_o}: rows={rc}, cols={cc}, pts={coords}", flush=True)


def main():
    gv = run_multi_d_gv_and_ghost()
    test_c7_3_and_4_coarsened_cycle()


if __name__ == "__main__":
    main()
