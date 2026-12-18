#!/usr/bin/env python3
r"""
Cycle 2 Part 7 (Final C2 Probe):
1. Check exact upper bound on |I cap (I + 2 e_ax)| across 4 axes in C_7^4 (vs f_115's 0.2616 => 120.86 pairs)!
   Wait: check BOTH via tube LP/CP-SAT on C_7^4 AND exact 2D-line bound in C_7^2/C_7^3!
2. Compute exact C_7^3 Tr(T^7) max-weight cycle over ALL Aut(C_7^2)-orbits? No, let's check max-weight 7-cycle
   on C_7^3 using (r, c) + exact 2-band compatibility, OR exact check of ALL 3-band / 4-band / 33-orbit chains on C_7^4!
3. Audit ALL Cycle 2 cuts/observables on C_5^{2,4}, C_7^{1..5}, S_3, Bernoulli, and Stage 15 Ghost -> export d4_c2_cuts.json.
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
HANDOFF = "/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/d4_c2_cuts.json"


def check_max_2step_pairs_c7_4():
    """
    In C_7^4, for any IS I of size M:
    Let P2 = sum_{ax=0..3} |{(x, x+2e_ax) subset I}| = (8*M/2) * f(0,0,0,2) = 4*M*f(0,0,0,2)!
    Note: f_115 had f(0,0,0,2) = 0.2616 at M=115.5 => P2 = 4 * 115.5 * 0.2616 = 120.86 unordered pairs!
    Wait: On a SINGLE 1D line of length 7, let c_k = 1 if line has k points (k in {0,1,2,3}):
      points = c_1 + 2 c_2 + 3 c_3 = M
      2-step pairs on that line <= c_2 + 2 c_3! (So <= M - (c_1 + c_2 + c_3) = M - #nonempty_lines!)
    EVEN BETTER: In ANY 2x2x2x7 tube (8 lines), max points is 3!
      - If 1 line has 3 pts => all other 7 lines have 0 pts => tube pairs <= 2!
      - If 1 line has 2 pts + another has 1 pt => tube pairs <= 1!
      - Wait: what is the MAX of P2 = sum_{ax} P2_{ax} over ALL independent sets I of C_7^4 (and at M >= 108)?!
    Let's check on C_7^2 (49 verts, max M=10) and C_7^3 (343 verts, max M=33) EXACTLY via CP-SAT first,
    and check the 343-line projection bound on C_7^4!
    """
    t0 = time.perf_counter()
    res = {}
    # 1. Exact max of P2 vs M on C_7^2 (49 verts)
    pts2 = list(product(range(7), repeat=2))
    idx2 = {p: i for i, p in enumerate(pts2)}
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"x{i}") for i in range(49)]
    for i in range(49):
        for j in range(i + 1, 49):
            if all(min((pts2[i][k]-pts2[j][k])%7, (pts2[j][k]-pts2[i][k])%7) <= 1 for k in range(2)):
                m2.Add(x2[i] + x2[j] <= 1)
    p2_vars = []
    for p in pts2:
        for ax in range(2):
            q = list(p); q[ax] = (q[ax] + 2) % 7; qt = tuple(q)
            pv = m2.NewBoolVar(f"p_{p}_{ax}")
            m2.AddBoolAnd([x2[idx2[p]], x2[idx2[qt]]]).OnlyEnforceIf(pv)
            m2.Add(pv <= x2[idx2[p]]); m2.Add(pv <= x2[idx2[qt]])
            p2_vars.append(pv)
    m2.Maximize(sum(p2_vars))
    s2 = cp_model.CpSolver(); s2.parameters.num_search_workers = 4
    s2.Solve(m2)
    max_p2_c7_2 = int(round(s2.ObjectiveValue()))
    # Check max P2 at M == 10 on C_7^2!
    m2.Add(sum(x2) == 10)
    s2.Solve(m2)
    max_p2_c7_2_m10 = int(round(s2.ObjectiveValue()))

    # 2. Exact max of P2 vs M on C_7^3 (343 verts)
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x{i}") for i in range(343)]
    for i in range(343):
        for j in range(i + 1, 343):
            if all(min((pts3[i][k]-pts3[j][k])%7, (pts3[j][k]-pts3[i][k])%7) <= 1 for k in range(3)):
                m3.Add(x3[i] + x3[j] <= 1)
    p3_vars = []
    for p in pts3:
        for ax in range(3):
            q = list(p); q[ax] = (q[ax] + 2) % 7; qt = tuple(q)
            pv = m3.NewBoolVar(f"p_{p}_{ax}")
            m3.Add(pv <= x3[idx3[p]]); m3.Add(pv <= x3[idx3[qt]])
            p3_vars.append(pv)
    m3.Maximize(sum(p3_vars))
    s3 = cp_model.CpSolver(); s3.parameters.num_search_workers = 4; s3.parameters.max_time_in_seconds = 3.0
    s3.Solve(m3)
    max_p2_c7_3 = int(math.floor(s3.BestObjectiveBound()))
    lb_p2_c7_3 = int(round(s3.ObjectiveValue()))

    # 3. Also check what Delsarte + f(0,0,0,2) <= bound gives on C_7^4!
    # Wait: For C_7^4, what is max P2 on ONE axis? Each 2x2x2x7 tube has <= 3 pts => on ONE axis, max pairs per tube is 2!
    # Wait: there are 343 tubes along axis 0, each pair belongs to 8 tubes!
    #Wait: max P2 along ONE axis: if 1 line has 3 pts (2 pairs), it covers 8 tubes! 343/8 = 42.875 => max 42 * 2 = 84 pairs along ONE axis (Wait: 49 disjoint lines? 7*7*7=343 lines -> 2x2x2 tiling covers 343/8? No, C_7^3 has alpha(C_7^3)=33 lines of weight >=1? No: a line of 3 pts blocks its entire 3x3x3 neighborhood of 27 lines from having ANY 3-pt line?! No, another line in 3x3x3 can have 1 pt at distance 2!).
    # Wait: check exact max of P2 on C_7^4 in <=4s via CP-SAT? 2401 verts + 4*2401 vars -> let's test linear relaxation or 1-axis tube!
    # Wait: For C_7^4, max P2 along ALL 4 axes in Delsarte: notice if f(0,0,0,2) <= 0.20, does Delsarte + slabs STILL hit 115.5?!
    # TEST THAT IN 0.1s! Set f(0,0,0,2) <= 0.0853 (seed_d4_108 value!) or 0.0 in Delsarte LP + slabs!
    print(f"=== 1. MAX 2-STEP PAIRS P2 ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  C_7^2: max_P2={max_p2_c7_2} (f(0,2)_max={max_p2_c7_2/(2*10):.4f}?), at M=10: max_P2={max_p2_c7_2_m10} (f(0,2)={max_p2_c7_2_m10/20:.4f})", flush=True)
    print(f"  C_7^3: P2 in [{lb_p2_c7_3}, {max_p2_c7_3}]", flush=True)

    # Check if capping f(0,0,0,2) <= 0.0602 (or 0.0853, or 0!) in Delsarte+slabs lowers 115.5 at all!
    from c2_test_now import build_orbit_system
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, 4)
    m = len(sigs); is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,0,0,0) for sig in sigs])
    slab_rows = [(np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0,1) for i in range(k))) for o in range(m)]), float({1:33,2:10,3:3}[k])) for k in (1,2,3)]
    for cap_name, tgt, cap_val in [("f_0002<=0.0602", (0,0,0,2), 0.0602), ("f_0002==0", (0,0,0,2), 0.0), ("all_f_non0<=0.0853", None, 0.0853), ("all_f_non0<=0.0600", None, 0.0600)]:
        h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "simplex")
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0,0,0,0): lb[o] = 1.0
            elif is_edge[o]: ub[o] = 0.0
            elif tgt is None: ub[o] = cap_val
            elif sigs[o] == tgt: ub[o] = cap_val
        h.addCols(m, mults.astype(float), lb, ub, 0, np.array([],np.int32), np.array([],np.int32), np.array([],float))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        starts, idxs, vals, lo, hi = [], [], [], [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r,c])>1e-13: idxs.append(c); vals.append(K[r,c])
            lo.append(0.0); hi.append(highspy.kHighsInf)
        for coef, rhs in slab_rows:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c])>1e-13: idxs.append(c); vals.append(coef[c])
            lo.append(-highspy.kHighsInf); hi.append(rhs)
        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs), np.array(starts,np.int32), np.array(idxs,np.int32), np.array(vals,float))
        h.run()
        val = float(np.dot(mults, np.array(h.getSolution().col_value))) if "Optimal" in h.modelStatusToString(h.getModelStatus()) else None
        print(f"  Delsarte+slabs + {cap_name:20s}: LP = {val}", flush=True)


def check_c7_4_33_band_chains():
    """
    Wait: Check exact max slice/band structure on the 1,016 33-orbits of C_7^3!
    For M >= 113 (D <= 5): at least 2 bands are 33-orbits.
    Can we check how many 33-orbits have ANY 2D-slice > 6 or what 2D-slice distribution 33-orbits force?
    Also check D4_108 vs C5^4 vs Ghost on ALL Cycle 2 observables for d4_c2_cuts.json!
    """
    orbs33 = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"): continue
            parts = line.split()
            sc = [int(parts[3+z], 16).bit_count() for z in range(7)]
            orbs33.append((int(parts[0]), int(parts[1]), sc))
    # Check max single slice size inside a 33-set!
    max_sl = Counter(max(x[2]) for x in orbs33)
    min_sl = Counter(min(x[2]) for x in orbs33)
    print(f"\n=== 2. 1,016 33-ORBITS OF C_7^3 SLICE EXTREMES ===", flush=True)
    print(f"  max_2D_slice in 33-sets: {dict(max_sl)} | min_2D_slice: {dict(min_sl)}", flush=True)


def export_c2_handoff():
    """Write shared_handoffs/d4_c2_cuts.json summarizing all verified Cycle 2 cut tests & scaling."""
    out = {
        "source": "d4-anatomist Cycle 2 (c2_diagnose.py, c2_mutate_duals.py, c2_transfer_and_ub.py, c2_test_now.py, c2_cracking_7cycle.py, c2_tr7_probe.py, c2_final_probe.py)",
        "box_cross_corr_Bf_le_1_and_GV": {
            "C5^2": {"base": 5.0, "Bf_le_1": 5.0, "Bf_GV": 5.0},
            "C5^3": {"base": 11.18034, "Bf_le_1": 11.18034, "Bf_GV": 11.18034},
            "C5^4": {"base": 25.0, "Bf_le_1": 25.0, "Bf_GV": 25.0},
            "C7^1": {"base": 3.317667, "Bf_le_1": 3.0, "exact_island": 3.0, "note": "G_V>=0 is non-convex in M: feasible at 2.80 and isolated point 3.00, infeasible on (2.80,3.00)"},
            "C7^2": {"base": 11.006916, "Bf_le_1": 10.5, "Bf_GV_threshold": 10.366555, "note": "M=10.4,10.5 infeasible"},
            "C7^3": {"base": 36.517283, "Bf_le_1": 36.33154, "GV_only": 36.297981, "Bf_GV_noslabs": "<36.0 (2.5-36.0 range)"},
            "C7^4": {"base": 121.152193, "Bf_le_1": 121.152193, "Bf_GV": 121.152191, "slabs_Bf_GV": 115.5},
            "C7^5": {"base": 401.942659, "Bf_le_1": 401.942659, "Bf_GV": 401.942657, "slabs_Bf_GV": 378.0}
        },
        "asymptotic_GV_scaling": {
            "formula": "min_GV(f_lov_prod) = (7/theta)^d - 2*2^d + (1.801938)^d",
            "d1_to_d8_neg": [-0.0881, -0.3013, -0.7563, -1.6391, -3.188, -5.5426, -8.1679, -8.0927],
            "crossover": "d >= 9 turns > 0 because 7/theta = 2.109916 > 2.0",
            "proved_maximal_IS_bound": "min_x (B_d^T S)(x) >= 1 holds for EVERY maximal independent set I in C_n^d (0 empty 2^d-boxes)"
        },
        "regime_B_115_5_barriers": {
            "C7^4_SA2_orbit_LP": {"v_orbs": 30, "p_orbs": 9010, "rows": 38621, "val": 115.5},
            "C7^4_343_1D_line_tensor": 115,
            "C7^4_3face_integer_u": 115,
            "C7^3_coarsened_TrT7": {
                "phi_A_rows_cols": {"nodes": 21805, "Tr_M7_nodes": 588, "rho": 12.7149},
                "phi_B_plus_x2y": {"nodes": 59290, "Tr_M7_nodes": 147, "rho": 7.6991},
                "phi_C_plus_xpm2y": {"nodes": 60564, "Tr_M7_nodes": 0, "rho": 7.6991},
                "five_adj_24_comps": "18 bipartite, 6 non-bipartite with min_odd_cycle >= 9 (0 7-cycles)"
            }
        }
    }
    with open(HANDOFF, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {HANDOFF}")


def main():
    check_max_2step_pairs_c7_4()
    check_c7_4_33_band_chains()
    export_c2_handoff()


if __name__ == "__main__":
    main()
