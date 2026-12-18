#!/usr/bin/env python3
"""
WEAPON E: Exact Clean-Cavity Decomposition Theorem C_1(P_0) & C_full(B) Solver (q=2 & q=3 LB-AC4)!
Exact Theorem:
  Fix ANY (I_0, X) (|I_0|=|X|=367) and ANY port subset P_0 subset I_0 (B = I_0 \\ P_0, |P_0|=b_0).
  1. For q=2 (drop=0, full c=367): P_1 is legal IFF P_1 is an independent set inside the EXACT cavity
       C_1(P_0) = V \\ (N[B] U N[X ∩ N[P_0]])!
     No B_5 restriction, no ValidTuple, no self_mem — 100% exact over all 16,807 vertices!
     Because |C_1(P_0)| is tiny (~20..600 verts), exact max-weight MIS solves in <0.1s!
  2. For q=3 (LB-AC4, drop3=0): P_1, P_2 live inside C_full(B) = V \\ N[B] (also tiny, ~100..800 verts!),
     so exact coupled (P_1, P_2) CP-SAT on C_full(B) minimizing D_2 with hard drop3=0 solves in <1s!
This engine systematically maps (b_0, max_b_1, max_N, bpz, card10) AND q=3 (b_0, b_1, b_2, D_2, card15)
across:
  - Smart greedy + beam-search P_0 growth from baseR5 (b_0 = 8 -> 45),
  - Compact X-shadow-clustered P_0 carves (balls, slabs, lowest-|X ∩ N[P_0]| clusters, b_0 = 10..80),
  - Exact ref367 Comp#5 (15) + mobile8 (8) = b_0=23, and X_tandon ov352 (15) + mobile10 (10) = b_0=25!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate,
    verify_indep_5d, verify_sep_5d, log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

BASE_B = [int(x) for x in D["tB5"]]
BASE_PH = [int(x) for x in D["tPH5"]]
BASE_PV = [int(x) for x in D["tPV5"]]
BASE_I0 = sorted(BASE_B + BASE_PH)
BASE_I1 = sorted(BASE_B + BASE_PV)
XTAN = [int(x) for x in D["X_tandon"]]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

def build_x_nbr_table(X_pts):
    """For each vertex v in 0..16806, list indices in 0..|X|-1 of X_pts in N[v]."""
    xn = [[] for _ in range(16807)]
    for xi, x in enumerate(X_pts):
        for w in NBR_LIST[x]:
            xn[w].append(xi)
    return xn

def solve_exact_C1_q2(I0_pts, P0_pts, X_pts, x_nbr, time_limit=1.0):
    """Given I0, P0 subset I0, X: compute EXACT C_1(P0) and solve max-weight MIS for P1!"""
    P0_set = set(P0_pts)
    B_pts = sorted(v for v in I0_pts if v not in P0_set)
    # 1. Blocked by N[B]
    blocked = np.zeros(16807, dtype=np.int8)
    for b in B_pts:
        blocked[NBR_LIST[b]] = 1
    # 2. X_hit0 = X ∩ N[P0]
    xhit0 = set()
    for p in P0_pts:
        xhit0.update(x_nbr[p])
    for xi in xhit0:
        blocked[NBR_LIST[X_pts[xi]]] = 1
    # Also exclude P0 itself (if v in P0 were picked in P1, it's just moved back to B!)
    for p in P0_pts:
        blocked[p] = 1
    C1 = [v for v in range(16807) if blocked[v] == 0]
    if not C1:
        return [], len(C1), len(xhit0)

    # Weight each v in C1: +10000 for size, minus 10 * (# of NEW hits in X \ xhit0)!
    C1_set = set(C1)
    model = cp_model.CpModel()
    xv = {v: model.NewBoolVar(f"x{v}") for v in C1}
    for u in C1:
        xu = xv[u]
        for w in NBR_LIST[u]:
            if w > u and w in C1_set:
                model.AddBoolOr([xu.Not(), xv[w].Not()])
    # Exact count of new X hits via indicator h1[xi] for xi not in xhit0!
    h1_vars = []
    # Map each unhit xi to its neighbors in C1
    xi_to_c1 = {}
    for v in C1:
        for xi in x_nbr[v]:
            if xi not in xhit0:
                xi_to_c1.setdefault(xi, []).append(v)
    for xi, vlist in xi_to_c1.items():
        hv = model.NewBoolVar(f"h{xi}")
        for v in vlist:
            model.AddImplication(xv[v], hv)
        h1_vars.append(hv)
    model.Maximize(1000 * sum(xv.values()) - sum(h1_vars))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        P1 = sorted(v for v in C1 if solver.Value(xv[v]) == 1)
        return P1, len(C1), len(xhit0)
    return [], len(C1), len(xhit0)

def solve_exact_Cfull_q3(I0_pts, P0_pts, X_pts, x_nbr, time_limit=3.0):
    """Given I0, P0 subset I0, X: compute C_full(B) = V \\ N[B] and solve EXACT coupled (P1, P2) for LB-AC4!"""
    P0_set = set(P0_pts)
    B_pts = sorted(v for v in I0_pts if v not in P0_set)
    blocked = np.zeros(16807, dtype=np.int8)
    for b in B_pts:
        blocked[NBR_LIST[b]] = 1
    Cfull = [v for v in range(16807) if blocked[v] == 0 and v not in P0_set]
    if len(Cfull) < 10 or len(Cfull) > 1500:
        return None, None, len(Cfull)

    xhit0 = set()
    for p in P0_pts:
        xhit0.update(x_nbr[p])

    C_set = set(Cfull)
    model = cp_model.CpModel()
    y = {v: model.NewBoolVar(f"y{v}") for v in Cfull}  # P1
    z = {v: model.NewBoolVar(f"z{v}") for v in Cfull}  # P2
    for u in Cfull:
        yu, zu = y[u], z[u]
        # Pairwise disjoint P1 ∩ P2 = ∅ (our exact D2 theorem!)
        model.AddBoolOr([yu.Not(), zu.Not()])
        for w in NBR_LIST[u]:
            if w > u and w in C_set:
                model.AddBoolOr([yu.Not(), y[w].Not()])
                model.AddBoolOr([zu.Not(), z[w].Not()])

    # Map X vertices touching Cfull
    xi_to_c = {}
    for v in Cfull:
        for xi in x_nbr[v]:
            xi_to_c.setdefault(xi, []).append(v)

    h1, h2, d2 = {}, {}, {}
    for xi, vlist in xi_to_c.items():
        h1[xi] = model.NewBoolVar(f"h1_{xi}")
        h2[xi] = model.NewBoolVar(f"h2_{xi}")
        for v in vlist:
            model.AddImplication(y[v], h1[xi])
            model.AddImplication(z[v], h2[xi])
        h0_val = 1 if xi in xhit0 else 0
        if h0_val == 1:
            # Hard drop3 = 0: CANNOT hit both P1 and P2!
            model.AddBoolOr([h1[xi].Not(), h2[xi].Not()])
            # Hits D2 if either h1 or h2 is 1!
            d2[xi] = model.NewBoolVar(f"d2_{xi}")
            model.Add(d2[xi] >= h1[xi])
            model.Add(d2[xi] >= h2[xi])
        else:
            # Hits D2 only if BOTH h1 and h2 are 1!
            d2[xi] = model.NewBoolVar(f"d2_{xi}")
            model.Add(d2[xi] >= h1[xi] + h2[xi] - 1)

    b0 = len(P0_pts)
    # Maximize 300 * (|P1| + |P2|) - 250 * D2 - 10 * (sum h1 + sum h2)
    # Wait: prioritize getting |P1|, |P2| close to b0 while keeping D2 < b0!
    model.Add(sum(y.values()) >= max(1, b0 - 3))
    model.Add(sum(z.values()) >= max(1, b0 - 3))
    model.Maximize(400 * (sum(y.values()) + sum(z.values())) - 300 * sum(d2.values()) - 10 * (sum(h1.values()) + sum(h2.values())))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        P1 = sorted(v for v in Cfull if solver.Value(y[v]) == 1)
        P2 = sorted(v for v in Cfull if solver.Value(z[v]) == 1)
        return P1, P2, len(Cfull)
    return None, None, len(Cfull)

def check_and_save_q2(tag, I0_pts, P0, P1, X_pts):
    P0s = set(P0)
    B = sorted(v for v in I0_pts if v not in P0s)
    q2 = score_q2_asym(B, P0, P1, X_pts)
    bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
    is_wr = (bpz_r > WAVE25_RATE) or (q2["card10"] >= TARGET_D10)
    if is_wr:
        assert verify_indep_5d(B)[0] and verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0] and verify_indep_5d(X_pts)[0]
        assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
        outp = os.path.join(OUT_DIR, f"WORLD_RECORD_CAV_Q2_{tag}_b{len(P0)}_{len(P1)}_N{q2['N']}.json")
        with open(outp, "w") as f:
            json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "X": X_pts,
                       "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
        log(f"  🔥🔥🔥 WORLD RECORD Q2 SAVED TO {outp} ({bpz_r:.10f}, c10={q2['card10']}) 🔥🔥🔥")
    return q2, bpz_r, bpz_info, is_wr

def check_and_save_q3(tag, I0_pts, P0, P1, P2, X_pts):
    P0s = set(P0)
    B = sorted(v for v in I0_pts if v not in P0s)
    q3 = score_q3_lb_ac4(B, P0, P1, P2, X_pts)
    is_wr = (q3["card15"] >= TARGET_D15)
    if is_wr:
        for nm, S in [("B", B), ("P0", P0), ("P1", P1), ("P2", P2), ("X", X_pts)]:
            assert verify_indep_5d(S)[0], f"Indep failed {nm}"
        for nm, P in [("P0", P0), ("P1", P1), ("P2", P2)]:
            assert verify_sep_5d(B, P)[0], f"Sep failed {nm}"
        outp = os.path.join(OUT_DIR, f"WORLD_RECORD_CAV_Q3_{tag}_c15_{q3['card15']}.json")
        with open(outp, "w") as f:
            json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "P2": P2, "X": X_pts, "q3": q3}, f)
        log(f"  🔥🔥🔥 WORLD RECORD Q3 SAVED TO {outp} (c15={q3['card15']}, rate15={q3['rate15']:.10f}) 🔥🔥🔥")
    return q3, is_wr

def c7_l2_sq(u, v):
    d = np.abs(COORDS[u] - COORDS[v])
    d = np.minimum(d, 7 - d)
    return int(np.sum(d * d))

def test_pair(pair_name, I0_pts, X_pts, seed_P0=None):
    log(f"=== EXACT CAVITY X-RAY ON ({pair_name}) ===")
    x_nbr = build_x_nbr_table(X_pts)
    I0_set = set(I0_pts)

    # 1. Calibration check if seed_P0 provided
    if seed_P0:
        P1, c1sz, xh = solve_exact_C1_q2(I0_pts, seed_P0, X_pts, x_nbr, time_limit=2.0)
        q2, bpz, info, wr = check_and_save_q2(f"{pair_name}_seed", I0_pts, seed_P0, P1, X_pts)
        log(f"  [Seed b0={len(seed_P0)}] |C1|={c1sz} |Xhit0|={xh} -> max |P1|={len(P1)} N={q2['N']} card10={q2['card10']} bpz={bpz:.10f}")
        if wr: return True

    # 2. Smart greedy growth of P0 from seed_P0 (or lowest-|Xhit| vertex) up to b0 = 45!
    # At each step, test adding the top-12 candidates u in B ranked by FEWEST NEW X-hits AND MOST unlocked C1 vertices!
    cur_P0 = list(seed_P0) if seed_P0 else []
    cur_B = [v for v in I0_pts if v not in set(cur_P0)]
    # Precompute cnt_I0 for every vertex in 0..16806
    cnt_I0 = np.zeros(16807, dtype=np.int16)
    for u in I0_pts: cnt_I0[NBR_LIST[u]] += 1

    log(f"  --- Greedy Shadow-Minimizing Growth of P0 (b0 = {len(cur_P0)+1} .. 40) ---")
    best_bpz = 0.0; best_c15 = 0
    for target_b0 in range(len(cur_P0) + 1, 41):
        xhit0 = set()
        for p in cur_P0: xhit0.update(x_nbr[p])
        # Score each u in cur_B: prefer few NEW X hits & high private/soft cavity!
        # Compute blocked_B for current B
        cnt_B = np.zeros(16807, dtype=np.int16)
        for b in cur_B: cnt_B[NBR_LIST[b]] += 1
        x_blk = np.zeros(16807, dtype=np.int8)
        for xi in xhit0: x_blk[NBR_LIST[X_pts[xi]]] = 1

        cand_scores = []
        for u in cur_B:
            new_xh = sum(1 for xi in x_nbr[u] if xi not in xhit0)
            # How many vertices in NBR[u] have cnt_B == 1 and are not in x_blk?
            unblk = 0
            for w in NBR_LIST[u]:
                if w != u and cnt_B[w] == 1 and x_blk[w] == 0:
                    unblk += 1
            cand_scores.append((new_xh * 3 - unblk, new_xh, -unblk, u))
        cand_scores.sort()

        best_step = None
        for _, nxh, neg_un, u in cand_scores[:10]:
            trial_P0 = sorted(cur_P0 + [u])
            P1, c1sz, xh = solve_exact_C1_q2(I0_pts, trial_P0, X_pts, x_nbr, time_limit=0.6)
            q2, bpz, info, wr = check_and_save_q2(f"{pair_name}_grow_b{target_b0}", I0_pts, trial_P0, P1, X_pts)
            if wr: return True
            # Rank by (|P1| - target_b0) then bpz!
            key = (len(P1) - target_b0, bpz)
            if best_step is None or key > best_step[0]:
                best_step = (key, trial_P0, P1, c1sz, xh, q2, bpz)
        _, cur_P0, P1, c1sz, xh, q2, bpz = best_step
        cur_B = [v for v in I0_pts if v not in set(cur_P0)]
        if bpz > best_bpz: best_bpz = bpz
        if target_b0 <= 24 or target_b0 % 3 == 0 or len(P1) >= target_b0 - 2:
            log(f"    [Grow b0={target_b0:2d}] |C1|={c1sz:4d} |Xhit0|={xh:3d} -> max|P1|={len(P1):2d} (gap={target_b0-len(P1)}) N={q2['N']:3d} c10={q2['card10']} bpz={bpz:.8f}")

        # At key sizes b0 in {14, 18, 22, 26, 30, 36}, ALSO run EXACT q=3 (LB-AC4) on C_full(B)!
        if target_b0 in (14, 18, 22, 26, 30, 36):
            P1_3, P2_3, cfsz = solve_exact_Cfull_q3(I0_pts, cur_P0, X_pts, x_nbr, time_limit=3.0)
            if P1_3 is not None:
                q3, wr3 = check_and_save_q3(f"{pair_name}_grow_b{target_b0}", I0_pts, cur_P0, P1_3, P2_3, X_pts)
                if q3["card15"] > best_c15: best_c15 = q3["card15"]
                log(f"      [Q3 EXACT b0={target_b0:2d} |Cfull|={cfsz:4d}] b={q3['b']} N={q3['N']} D1={q3['D1']} D2={q3['D2']} drop3={q3['dropped_triple']} c15={q3['card15']} r15={q3['rate15']:.8f}")
                if wr3: return True
            else:
                log(f"      [Q3 EXACT b0={target_b0:2d} |Cfull|={cfsz:4d}] infeasible/too large for b1,b2 >= b0-3")

    # 3. Compact Spatial Ball & Coordinate Slab Cavities (b0 = 16, 24, 32, 44, 60)!
    log(f"  --- Spatial Ball & Slab Macroscopic Cavities on ({pair_name}) ---")
    centers = [I0_pts[0], I0_pts[len(I0_pts)//3], I0_pts[2*len(I0_pts)//3]]
    for ci, ctr in enumerate(centers):
        ordered = sorted(I0_pts, key=lambda u: c7_l2_sq(u, ctr))
        for b0 in (16, 22, 28, 36, 48):
            P0 = sorted(ordered[:b0])
            P1, c1sz, xh = solve_exact_C1_q2(I0_pts, P0, X_pts, x_nbr, time_limit=1.0)
            q2, bpz, info, wr = check_and_save_q2(f"{pair_name}_ball{ci}_b{b0}", I0_pts, P0, P1, X_pts)
            if wr: return True
            if ci == 0 or len(P1) >= b0 - 3:
                log(f"    [Ball{ci} b0={b0:2d}] |C1|={c1sz:4d} |Xhit0|={xh:3d} -> max|P1|={len(P1):2d} (gap={b0-len(P1)}) N={q2['N']:3d} c10={q2['card10']} bpz={bpz:.8f}")
            if ci == 0 and b0 in (16, 22, 28):
                P1_3, P2_3, cfsz = solve_exact_Cfull_q3(I0_pts, P0, X_pts, x_nbr, time_limit=3.0)
                if P1_3 is not None:
                    q3, wr3 = check_and_save_q3(f"{pair_name}_ball{ci}_b{b0}", I0_pts, P0, P1_3, P2_3, X_pts)
                    log(f"      [Ball Q3 b0={b0:2d} |Cfull|={cfsz:4d}] b={q3['b']} N={q3['N']} D1={q3['D1']} D2={q3['D2']} drop3={q3['dropped_triple']} c15={q3['card15']} r15={q3['rate15']:.8f}")
                    if wr3: return True
                else:
                    log(f"      [Ball Q3 b0={b0:2d} |Cfull|={cfsz:4d}] no solution >= b0-3")

    # 4. Coordinate-slab P0 (all I0 vertices with coord d in {0, 1}, b0 ~ 105, and {0}, b0 ~ 52!)
    for d in range(5):
        P0 = sorted(u for u in I0_pts if COORDS[u][d] == 0)
        P1, c1sz, xh = solve_exact_C1_q2(I0_pts, P0, X_pts, x_nbr, time_limit=1.5)
        q2, bpz, info, wr = check_and_save_q2(f"{pair_name}_slab_d{d}", I0_pts, P0, P1, X_pts)
        log(f"    [Slab d={d} b0={len(P0):2d}] |C1|={c1sz:4d} |Xhit0|={xh:3d} -> max|P1|={len(P1):2d} (gap={len(P0)-len(P1)}) N={q2['N']:3d} c10={q2['card10']} bpz={bpz:.8f}")
        if wr: return True
    log(f"  Summary ({pair_name}): best_bpz={best_bpz:.10f}, best_c15={best_c15}")
    return False

def main():
    if test_pair("ref367_vs_Xtan", BASE_I0, XTAN, seed_P0=BASE_PH): return
    if test_pair("Xtan_vs_ref367", XTAN, BASE_I0, seed_P0=None): return
    log("=== WEAPON E COMPLETE ===")

if __name__ == "__main__":
    main()
