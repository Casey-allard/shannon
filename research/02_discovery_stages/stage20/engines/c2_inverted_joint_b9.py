#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2A BREAKTHROUGH ARCHITECTURE:
INVERTED JOINT (I_0, X) ZERO-DOUBLE-HIT COLLECTIVE PORT SOLVER!
Instead of picking a port (S, Q) blindly and praying a rigid 367-set X avoids hS cap hQ,
we FIX (I_0, X) FIRST and solve an EXACT CP-SAT for the MAXIMUM b = |H| = |V| collective
(1-tight + 2-tight) port around I_0 with:
  (1) B = I_0 \ S, H union V = S union Q (allowing arbitrary basePorts-style H/V orientation splits!),
  (2) H independent, V independent, Sep(B, H), Sep(B, V),
  (3) EXACT ZERO DOUBLE-HITS ON X: forall x in X, NOT(close(x, H) AND close(x, V))!
Tests:
  - Calibration: baseR5 (I_0, X) -> MUST recover b >= 8 (and checks if baseR5 has b >= 9!!),
  - Dual: baseR5 (X, I_0) (which has 10 1-tight mates!),
  - Multi-orbit sweep: top high-port orbits from c2_highport_367_pool.json paired with
    phase-locked translates (minimum |I_0 cap X| or shifted translates of same/cross orbits)!
"""
import json, math, os, re, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import dec5, enc5, is_indep_c7, close_c7

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

from c2_build_seeds import load_baseR5

def main_load_base():
    b5 = load_baseR5() # [B, N, A, D, H, V]
    I0_base = [tuple(p) for p in b5[0] + b5[4]]
    I1_base = [tuple(p) for p in b5[0] + b5[5]]
    X_b = [tuple(p) for p in b5[1] + b5[2] + b5[3]]
    return I0_base, I1_base, X_b

def solve_inverted_joint_port(I0_pts, X_pts, offs5, p7, nv5, allow_split=True, timeout=3.0):
    """Given FIXED I0 (367) and FIXED X (367), find MAX b = |H| = |V| collective (1t+2t) port
    with ZERO double-hits on X!
    Variables:
      For each s in active_S (subset of I0): sH[s], sV[s] in {0,1}, sH[s]+sV[s] <= 1 (inS = sH+sV).
      For each q in cand_Q (1t+2t external): qH[q], qV[q] in {0,1}, qH[q]+qV[q] <= 1 (inQ = qH+qV).
    Constraints:
      1. Every q in Q_chosen has all its I0-blockers in S: inQ[q] <= inS[b] for all b in blockers(q).
      2. H is independent (no close pair in H among S union Q), V is independent!
         Note: S is already indep (subset of I0), and every q in Q_chosen only conflicts in I0 with its blockers(q) subset S!
         Wait: if q is in H, can a blocker b of q ALSO be in H? NO! Because close(q, b) => H wouldn't be indep!
         SO: qH[q] + sH[b] <= 1 AND qV[q] + sV[b] <= 1!
         And for q1, q2 close in C_7^5: qH[q1] + qH[q2] <= 1 AND qV[q1] + qV[q2] <= 1!
      3. Balance: |H| == |V| == |S| == |Q_chosen| = b (Wait: |S| = sum(sH+sV), |Q| = sum(qH+qV),
         |H| = sum(sH)+sum(qH), |V| = sum(sV)+sum(qV). Actually if |H|=|V|=b and |S|=b, |Q|=b, then B+H=367, B+V=367!).
         If not allow_split: sV=0, qH=0 (pure H=S, V=Q).
      4. ZERO DOUBLE-HITS ON X: for EVERY x in X:
         Let hitH(x) = indicator that some u in N[x] is in H; hitV(x) = indicator that some w in N[x] is in V.
         Then hitH(x) + hitV(x) <= 1!!
         Even cleaner: auxiliary bools aH[x], aV[x] with aH[x] + aV[x] <= 1,
         and for every u in (S union Q) close to x: uH <= aH[x], uV <= aV[x]!!
         Wait: ONLY 2*367 = 734 auxiliary bools -> LINEAR NUMBER OF CONSTRAINTS (NO quadratic blowup)!!
    """
    cnt = np.zeros(nv5, dtype=np.int16)
    for p in I0_pts:
        nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
        cnt[(nb * p7[None, :]).sum(axis=1)] += 1
    in_I0 = set(enc5(p) for p in I0_pts)
    cand_vs = [int(v) for v in np.where((cnt >= 1) & (cnt <= 2))[0] if int(v) not in in_I0]
    P_I0 = np.asarray(I0_pts, dtype=np.int8)
    blockers = {}
    for v in cand_vs:
        q = np.asarray(dec5(v), dtype=np.int8)
        diff = (P_I0 - q[None, :]) % 7
        blockers[v] = np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0].tolist()

    # Keep all active_s (vertices of I0 that block at least one cand_v)
    active_s = sorted(set(b for blks in blockers.values() for b in blks))
    s_map = {s: i for i, s in enumerate(active_s)}
    ns = len(active_s); nq = len(cand_vs)

    model = cp_model.CpModel()
    sH = [model.NewBoolVar(f"sH{i}") for i in range(ns)]
    sV = [model.NewBoolVar(f"sV{i}") for i in range(ns)] if allow_split else [None] * ns
    qH = [model.NewBoolVar(f"qH{j}") for j in range(nq)] if allow_split else [None] * nq
    qV = [model.NewBoolVar(f"qV{j}") for j in range(nq)]

    for i in range(ns):
        if allow_split:
            model.Add(sH[i] + sV[i] <= 1)
    for j in range(nq):
        if allow_split:
            model.Add(qH[j] + qV[j] <= 1)

    # 1. Blocker coverage & S-Q independence within H and within V
    for j, v in enumerate(cand_vs):
        inQ_j = (qH[j] + qV[j]) if allow_split else qV[j]
        for b in blockers[v]:
            bi = s_map[b]
            inS_b = (sH[bi] + sV[bi]) if allow_split else sH[bi]
            model.Add(inQ_j <= inS_b)
            # q cannot be in same side (H or V) as its blocker b!
            if allow_split:
                model.Add(qH[j] + sH[bi] <= 1)
                model.Add(qV[j] + sV[bi] <= 1)

    # 2. Q-Q independence within H and within V
    Q_arr = np.asarray([dec5(v) for v in cand_vs], dtype=np.int8)
    for i in range(nq):
        diff = (Q_arr[i + 1:] - Q_arr[i]) % 7
        for off in np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]:
            j = i + 1 + int(off)
            model.Add(qV[i] + qV[j] <= 1)
            if allow_split:
                model.Add(qH[i] + qH[j] <= 1)

    # 3. Cardinalities: |S| = |Q| = |H| = |V| = b!
    sum_sH = sum(sH)
    sum_qV = sum(qV)
    if allow_split:
        sum_sV = sum(sV); sum_qH = sum(qH)
        model.Add(sum_sH + sum_sV == sum_qH + sum_qV) # |S| == |Q|
        model.Add(sum_sH + sum_qH == sum_sV + sum_qV) # |H| == |V|
        b_expr = sum_sH + sum_qH
    else:
        model.Add(sum_sH == sum_qV)
        b_expr = sum_sH

    # 4. ZERO DOUBLE-HITS ON X (linear auxiliary bools aH[x], aV[x])!
    X_arr = np.asarray(X_pts, dtype=np.int8)
    nx = len(X_pts)
    aH = [model.NewBoolVar(f"aH{k}") for k in range(nx)]
    aV = [model.NewBoolVar(f"aV{k}") for k in range(nx)]
    for k in range(nx):
        model.Add(aH[k] + aV[k] <= 1)

    # Map S -> X closeness
    S_arr = np.asarray([I0_pts[s] for s in active_s], dtype=np.int8)
    for i in range(ns):
        diff = (X_arr - S_arr[i][None, :]) % 7
        for k in np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]:
            k = int(k)
            model.Add(sH[i] <= aH[k])
            if allow_split:
                model.Add(sV[i] <= aV[k])
    # Map Q -> X closeness
    for j in range(nq):
        diff = (X_arr - Q_arr[j][None, :]) % 7
        for k in np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]:
            k = int(k)
            model.Add(qV[j] <= aV[k])
            if allow_split:
                model.Add(qH[j] <= aH[k])

    # Maximize b (tie-break by maximizing N = nx - sum(aH) - sum(aV)!)
    model.Maximize(10000 * b_expr - sum(aH) - sum(aV))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = timeout
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return 0, None, solver.StatusName(st)

    S_chosen = [active_s[i] for i in range(ns) if solver.Value(sH[i]) or (allow_split and solver.Value(sV[i]))]
    H_pts = [I0_pts[active_s[i]] for i in range(ns) if solver.Value(sH[i])]
    if allow_split:
        H_pts += [dec5(cand_vs[j]) for j in range(nq) if solver.Value(qH[j])]
    V_pts = [dec5(cand_vs[j]) for j in range(nq) if solver.Value(qV[j])]
    if allow_split:
        V_pts += [I0_pts[active_s[i]] for i in range(ns) if solver.Value(sV[i])]
    S_set = set(S_chosen)
    B_pts = [I0_pts[i] for i in range(len(I0_pts)) if i not in S_set]
    N_pts, A_pts, D_pts = [], [], []
    for x in X_pts:
        hh = any(close_c7(x, p) for p in H_pts)
        hv = any(close_c7(x, p) for p in V_pts)
        assert not (hh and hv), "DOUBLE HIT BUG!"
        if not hh and not hv: N_pts.append(x)
        elif (not hh) and hv: A_pts.append(x)
        elif hh and (not hv): D_pts.append(x)
    return len(H_pts), {"B": B_pts, "N": N_pts, "A": A_pts, "D": D_pts, "H": H_pts, "V": V_pts}, solver.StatusName(st)

def main():
    t0 = time.time()
    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    H6 = build_graph_adj("H6")

    # 1. Load exact baseR5 from TandonDataLower.lean!
    I0_base, I1_base, X_b = main_load_base()
    print(f"Loaded baseR5_I0={len(I0_base)} (indep={is_indep_c7(I0_base,5)}), baseR5_I1={len(I1_base)}, baseR5_X={len(X_b)} (indep={is_indep_c7(X_b,5)})", flush=True)

    # Test calibration on baseR5 (I0, X) and DUAL (X, I0), PLUS shifts of X!
    def eval_pair(label, I0, X, allow_split=True, timeout=4.0):
        b, sets, st = solve_inverted_joint_port(I0, X, offs5, p7, nv5, allow_split=allow_split, timeout=timeout)
        if b == 0 or sets is None:
            print(f"  [{label}] b=0 [{st}]", flush=True)
            return 0, 0.0, None
        w = [len(sets[k]) for k in ("B","N","A","D","H","V")]
        r1, d1 = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
        r2, d2 = eval_bpz_tower(w[0], w[1], w[3], w[2], 0, w[5], w[4], d0=5)
        r, dsc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
        tag = " !!! BEATS WAVE 26 !!!" if r > W26_LB else ""
        if b >= 9: tag += " *** b >= 9 ZERO-DOUBLE-HIT!! ***"
        print(f"  [{label}] b={b:2d} w={w} BPZ={r:.9f} ({dsc}) [{st}]{tag}", flush=True)
        if r > W26_LB or b >= 9:
            for k, sp in sets.items(): assert is_indep_c7(sp, 5)
            for k1, k2 in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
                for p1 in sets[k1]:
                    for p2 in sets[k2]:
                        assert not close_c7(p1, p2)
            out_p = f"{ENG}/witness_c2_INVERTED_b{b}_{label.replace(' ','_').replace('/','_')}.json"
            json.dump({"label": label, "b": b, "weights_B_N_A_D_H_V": w, "bpz_lb": r, "bpz_recipe": dsc,
                       **{k: [list(p) for p in v] for k, v in sets.items()}}, open(out_p, "w"), indent=2)
            print(f"      [VERIFIED 0 CONFLICTS & SAVED] {out_p}", flush=True)
        return b, r, sets

    print("\n=== 1. CALIBRATION & UPGRADE TEST ON baseR5 ===", flush=True)
    eval_pair("baseR5_I0_vs_X_split", I0_base, X_b, allow_split=True, timeout=8.0)
    eval_pair("baseR5_I1_vs_X_split", I1_base, X_b, allow_split=True, timeout=8.0)
    eval_pair("baseR5_X_vs_I0_DUAL", X_b, I0_base, allow_split=True, timeout=8.0)

    # Also test 20 diverse shifts of X_b against I0_base and X_b against X_b!
    print("\n=== 2. SELF-SHIFT & CROSS-ORBIT INVERTED JOINT SWEEP ===", flush=True)
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))
    crystals = pool["crystals"]
    rng = np.random.default_rng(20260810)

    # Test top 10 highest-port orbits paired with random shifts of themselves AND baseR5_X!
    best_b = 0; best_r = 0.0
    for oi in [0, 1, 7, 16, 40, 56, 65, 110]:
        I0 = [dec5(v) for v in crystals[oi]["verts"]]
        # Test 3 shifts of I0 itself (disjoint from I0!) + 3 shifts of X_b
        for src_nm, X_raw in [("self", I0), ("baseX", X_b)]:
            # Pick shift maximizing |X cap I0| == 0 (or min overlap)
            sh = tuple(int(x) for x in rng.integers(1, 7, size=5))
            Xs = [tuple((p[k] + sh[k]) % 7 for k in range(5)) for p in X_raw]
            b, r, _ = eval_pair(f"orb{oi}_{src_nm}", I0, Xs, allow_split=True, timeout=2.5)
            if b > best_b: best_b = b
            if r > best_r: best_r = r

    # Test 20 random shifts of baseR5_X against baseR5_I0 (and 20 random shifts of baseR5_I0 against baseR5_X!)
    print("\n=== 3. SHIFT SWEEP ON baseR5_I0 & baseR5_X (20 shifts each) ===", flush=True)
    for trial in range(15):
        sh = tuple(int(x) for x in rng.integers(0, 7, size=5))
        if all(x == 0 for x in sh): continue
        Xs = [tuple((p[k] + sh[k]) % 7 for k in range(5)) for p in X_b]
        b, r, _ = eval_pair(f"baseI0_Xsh{trial}", I0_base, Xs, allow_split=True, timeout=2.0)
        if b > best_b: best_b = b
        if r > best_r: best_r = r
        Is = [tuple((p[k] + sh[k]) % 7 for k in range(5)) for p in I0_base]
        b, r, _ = eval_pair(f"baseX_Ish{trial}", X_b, Is, allow_split=True, timeout=2.0)
        if b > best_b: best_b = b
        if r > best_r: best_r = r

    print(f"\n[DONE in {time.time()-t0:.1f}s] best_b={best_b}, best_BPZ={best_r:.9f}", flush=True)

if __name__ == "__main__":
    main()
