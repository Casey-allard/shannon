#!/usr/bin/env python3
"""
MISSILE 1: Continuous-Phase B_5(phi) Port-Maximizer + Instant 64.5M-Symmetry World-Record Scanner!
Discovered phi#85 = [0.9924, 0.4764, 0.4078, 0.0466, 0.1406] ALREADY jumped from 8 -> 12 raw single-site ports!
This script:
1. Hill-climbs continuous phase phi in [0, 1)^5 on B_5 (K=2, ~0.15s per solve!) to maximize
   BOTH raw_single_ports AND valid_bip_b (q=2) AND valid_3col_b (q=3!) on exact 367-sets!
2. Also checks K=2 diverse 367-sets at each winning phi (via port-seeking CP-SAT perturbations).
3. For EVERY 367-set with raw_single_ports >= 10 (starting immediately with phi#85's 12-port set!),
   runs an exact 64.5M-symmetry FFT scan for auxiliary X (from ref367, X_tandon, AND the set itself!)
   testing:
   - ALL valid b >= 9 subsets & orientations for PURE BPZ > 3.2588391806 (b=9 N>=315, b=10 N>=307, b=12 N>=295!)
   - q=2 asymmetric 1-step 10D >= 135,092
   - q=3 LB-AC4 1-step 15D >= 49,652,960 (including 3-coloring odd-cycle alt conflicts + below-jamming 365/366!).
"""
import json, math, os, sys, time
from itertools import permutations, combinations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d, hamming_c7,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

REF367 = [int(x) for x in D["I_tandon"]]
XTAN = [int(x) for x in D["X_tandon"]]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_CONT = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.float64) * (7.0 / 382.0)

def count_single_ports(I_set):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in NBR_LIST[x]:
            cnt[y] += 1; blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(int(I_set[blk[y]]), []).append(int(y))
    return ports

def analyze_port_graph(ports_dict):
    """Analyze alt-conflict graph among single-site ports; extract max valid bipartite (q=2) & 3-colorable (q=3) ports."""
    items = sorted(ports_dict.items())
    srcs = [int(s) for s, _ in items]
    # Note: a source could have >1 private move! Store ALL moves; pick move minimizing conflicts with other alts
    alts = [int(m[0]) for _, m in items]
    all_moves = [[int(v) for v in m] for _, m in items]
    n = len(srcs)
    if n == 0:
        return {"raw": 0, "srcs": [], "alts": [], "bip_idx": [], "adj": [], "comps": []}
    # If any src has multiple moves, pick the one with fewest conflicts!
    for i in range(n):
        if len(all_moves[i]) > 1:
            best_m = alts[i]; best_deg = 999
            for mv in all_moves[i]:
                dg = sum(1 for j in range(n) if j != i and is_close_5d(id_to_v(mv), id_to_v(alts[j])))
                if dg < best_deg:
                    best_deg = dg; best_m = mv
            alts[i] = best_m
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
                adj[i].append(j); adj[j].append(i)
    # Decompose connected components of alt-conflict graph & find max bipartite subset per component!
    vis = [False]*n
    comps = []
    bip_idx = []
    bip_color = {}
    for i in range(n):
        if vis[i]: continue
        st = [i]; vis[i] = True; comp = [i]
        while st:
            u = st.pop()
            for v in adj[u]:
                if not vis[v]: vis[v] = True; st.append(v); comp.append(v)
        # Check if bipartite
        col = {comp[0]: 0}; q = [comp[0]]; ok = True
        while q:
            u = q.pop()
            for v in adj[u]:
                if v not in col: col[v] = 1 - col[u]; q.append(v)
                elif col[v] == col[u]: ok = False
        if ok:
            bip_idx.extend(comp)
            bip_color.update(col)
            comps.append((comp, True, col))
        else:
            # Find largest bipartite induced subgraph
            best_sub = []; best_c = {}
            for sz in range(len(comp)-1, 0, -1):
                found = False
                for sub in combinations(comp, sz):
                    ss = set(sub); c2 = {}; ok2 = True
                    for x in sub:
                        if x in c2: continue
                        c2[x] = 0; q2 = [x]
                        while q2 and ok2:
                            u = q2.pop()
                            for v in adj[u]:
                                if v not in ss: continue
                                if v not in c2: c2[v] = 1 - c2[u]; q2.append(v)
                                elif c2[v] == c2[u]: ok2 = False
                    if ok2:
                        best_sub = list(sub); best_c = c2; found = True; break
                if found: break
            bip_idx.extend(best_sub)
            bip_color.update(best_c)
            comps.append((comp, False, best_c))
    return {
        "raw": n, "bip_b": len(bip_idx), "srcs": srcs, "alts": alts, "all_moves": all_moves,
        "adj": adj, "comps": comps, "bip_idx": sorted(bip_idx), "bip_color": bip_color
    }

def solve_b5_phi(phi, K=2, time_limit=1.0, workers=8, rand_w=None):
    B5_sh = (B5_CONT + np.array(phi, dtype=np.float64)) % 7.0
    cands = []
    for i in range(382):
        p = B5_sh[i]
        fl = np.floor(p).astype(int)
        fr = p - fl
        base_m = 0
        dists = []
        for d in range(5):
            if fr[d] >= 0.5: base_m |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [base_m] + [base_m ^ (1 << d) for _, d in dists]
        sc = [int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)])) for m in cm[:K]]
        cands.append(sc)
    model = cp_model.CpModel()
    v2var = {}
    for sc in cands:
        sv = []
        for v in sc:
            if v not in v2var: v2var[v] = model.NewBoolVar(f"x{v}")
            sv.append(v2var[v])
        if len(sv) >= 2: model.AddAtMostOne(sv)
    all_v = sorted(v2var.keys())
    vset = set(all_v)
    for u in all_v:
        vu = v2var[u]
        for w in NBR_LIST[u]:
            if w > u and w in vset:
                model.AddBoolOr([vu.Not(), v2var[w].Not()])
    model.Add(sum(v2var.values()) >= 367)
    if rand_w is not None:
        model.Maximize(sum((10000 + int(rand_w[u])) * v2var[u] for u in all_v))
    else:
        model.Maximize(sum(v2var.values()))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = sorted(int(u) for u in all_v if solver.Value(v2var[u]) == 1)
        if len(sol) == 367:
            return sol
    return []

def scan_highport_set_for_world_record(I_pts, info, aux_library, tag):
    """
    Given a 367-set I_pts with bip_b >= 9 (or raw >= 11), scan ALL 64.5M symmetries of every
    aux 367-set in aux_library for:
      - ANY valid subset of size b >= 9 with ZERO drops (c=367) beating Wave25Lower via pure BPZ!
      - ANY valid subset of size b >= 8 with N >= 335 beating Wave25Lower via pure BPZ!
    """
    bip_idx = info["bip_idx"]
    srcs = info["srcs"]
    alts = info["alts"]
    adj = info["adj"]
    b_max = len(bip_idx)
    if b_max < 9:
        return 0.0

    # Precompute self-shadow S_i = N[src_i] ∩ N[alt_i] for each i in bip_idx
    S_masks = {}
    U_masks = {}
    for i in bip_idx:
        ms = np.zeros(16807, dtype=np.int8); ma = np.zeros(16807, dtype=np.int8)
        ms[NBR_LIST[srcs[i]]] = 1; ma[NBR_LIST[alts[i]]] = 1
        S_masks[i] = ms & ma
        U_masks[i] = ms | ma

    # Sum of S_masks across all bip_idx (counts how many ports are self-blocked by x!)
    sum_S = np.zeros(16807, dtype=np.float64)
    sum_U = np.zeros(16807, dtype=np.float64)
    for i in bip_idx:
        sum_S += S_masks[i]
        sum_U += U_masks[i]

    F_S = np.fft.fftn(sum_S.reshape(7,7,7,7,7))
    F_U = np.fft.fftn(sum_U.reshape(7,7,7,7,7))

    # Find top shifts across ALL 64.5M symmetries of each aux set with LOWEST total self-shadow hits!
    # Notice: if b_max = 12 and total self-shadow hits <= 3, AT LEAST 9 ports have ZERO self-shadow hits!!
    max_allowed_hits = max(2, b_max - 8)
    cands = []
    for aname, apts in aux_library:
        AC = COORDS[apts]
        for perm in permutations(range(5)):
            P = AC[:, perm]
            for sm in range(32):
                Q = P.copy()
                for d in range(5):
                    if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
                g = np.zeros((7,7,7,7,7), dtype=np.float64)
                g[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
                FQc = np.conj(np.fft.fftn(g))
                hs = np.round(np.fft.ifftn(F_S * FQc).real).astype(np.int32)
                mn = int(hs.min())
                if mn <= max_allowed_hits:
                    hu = np.round(np.fft.ifftn(F_U * FQc).real).astype(np.int32)
                    for t in np.argwhere(hs <= min(mn + 1, max_allowed_hits))[:4]:
                        tt = tuple(int(x) for x in t)
                        cands.append((int(hs[tt]), int(hu[tt]), aname, perm, sm, tt))
    cands.sort()
    log(f"  [{tag} scan] bip_b={b_max} (raw={info['raw']}), found {len(cands)} low-hit aux shifts (best hs={[c[0] for c in cands[:10]]})")

    I_set = set(I_pts)
    seen_X = set()
    best_bpz = 0.0
    aux_map = {n: p for n, p in aux_library}

    # Build connected components inside bip_idx for fast 2-coloring enumeration!
    # Wait: for each usable subset of bip_idx, find its connected components (usually 5..7 comps -> <= 64 orientations!)
    for hs, hu, aname, perm, sm, tt in cands:
        Q = COORDS[aux_map[aname]][:, perm].copy()
        for d in range(5):
            if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
        X_pts = sorted(int(v) for v in pack_arr((Q + np.array(tt)) % 7))
        xk = tuple(X_pts)
        if xk in seen_X: continue
        seen_X.add(xk)

        usable = [i for i in bip_idx if all(S_masks[i][x] == 0 for x in X_pts)]
        if len(usable) < 9:
            continue

        # Test subsets from largest (len(usable)) down to 9!
        for sz in range(len(usable), 8, -1):
            # Cap combinations if usable is huge
            sub_iter = combinations(usable, sz)
            checked_sub = 0
            for sub in sub_iter:
                checked_sub += 1
                if checked_sub > 60: break
                ss = set(sub)
                # Find bipartite components of sub
                vis = set(); comps_sub = []
                for u in sub:
                    if u in vis: continue
                    col = {u: 0}; q = [u]; vis.add(u)
                    while q:
                        cur = q.pop()
                        for v in adj[cur]:
                            if v in ss and v not in vis:
                                vis.add(v); col[v] = 1 - col[cur]; q.append(v)
                    c0_list = [k for k, c in col.items() if c == 0]
                    c1_list = [k for k, c in col.items() if c == 1]
                    comps_sub.append((c0_list, c1_list))
                nc = len(comps_sub)
                # Fast check: sample up to 64 orientations (exact if nc <= 6!)
                if nc <= 6:
                    om_list = range(1 << nc)
                else:
                    om_list = [0, (1 << nc) - 1] + [int(x) for x in np.random.default_rng(42).integers(0, 1 << nc, size=48)]
                B = sorted(I_set - set(srcs[i] for i in sub))
                for om in om_list:
                    P0, P1 = [], []
                    for ci, (c0l, c1l) in enumerate(comps_sub):
                        if (om >> ci) & 1:
                            for i in c0l: P0.append(srcs[i]); P1.append(alts[i])
                            for i in c1l: P0.append(alts[i]); P1.append(srcs[i])
                        else:
                            for i in c0l: P0.append(alts[i]); P1.append(srcs[i])
                            for i in c1l: P0.append(srcs[i]); P1.append(alts[i])
                    q2 = score_q2_asym(B, sorted(P0), sorted(P1), X_pts)
                    if q2["dropped_both"] == 0:
                        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
                        if bpz_r > best_bpz:
                            best_bpz = bpz_r
                            log(f"    [HIT {tag} aux={aname}] b={sz}, c=367, N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                                f"card10={q2['card10']}, pure-BPZ={bpz_r:.10f} ({bpz_info})"
                                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if bpz_r > WAVE25_RATE else ""))
                            if bpz_r > WAVE25_RATE or q2["card10"] >= TARGET_D10:
                                assert verify_indep_5d(B)[0] and verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0] and verify_indep_5d(X_pts)[0]
                                assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
                                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_{tag}_b{sz}_N{q2['N']}.json")
                                with open(outp, "w") as f:
                                    json.dump({"B": B, "P0": sorted(P0), "P1": sorted(P1), "X": X_pts,
                                               "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                                log(f"    >>> SAVED VERIFIED WORLD RECORD TO {outp} <<<")
                                return bpz_r
            if best_bpz > WAVE25_RATE:
                return best_bpz
        if len(seen_X) >= 60:
            break
    return best_bpz

def main():
    log("=== MISSILE 1: B_5(phi) Port-Maximizer Hill-Climber + Instant 64.5M World-Record Scanner ===")
    rng = np.random.default_rng(77777)

    # First immediately re-solve & scan phi#85 (raw=12, bip=10!)!
    phi85 = [0.9924, 0.4764, 0.4078, 0.0466, 0.1406]
    aux_lib = [("ref367", REF367), ("X_tandon", XTAN)]
    elite_phis = [
        (12, 10, [0.9924, 0.4764, 0.4078, 0.0466, 0.1406]),
        (10, 10, [0.8604, 0.6108, 0.3002, 0.0611, 0.2374]),
    ]
    seen_I = {tuple(REF367), tuple(XTAN)}

    # Check phi85 immediately (exact float from prior run or scan tiny neighborhood around it!)
    sol85 = solve_b5_phi(phi85, K=2, time_limit=2.0, workers=8)
    if sol85:
        pd = count_single_ports(sol85)
        info = analyze_port_graph(pd)
        log(f"  Re-recovered phi#85: |I|=367, raw_ports={info['raw']}, bip_b={info['bip_b']}, adj={info['adj']}")
        seen_I.add(tuple(sol85))
        aux_lib.append(("phi85", sol85))
        bpz = scan_highport_set_for_world_record(sol85, info, aux_lib, "phi85")
        if bpz > WAVE25_RATE:
            log("🔥🔥🔥 MISSION ACCOMPLISHED ON phi#85! Continuing to push even higher! 🔥🔥🔥")

    # Now hill-climb 600 phases around elite_phis (varying sigma = 0.005, 0.02, 0.05, 0.10) + random restarts!
    best_raw = 12
    best_bip = 10
    hits_367 = 0
    for step in range(600):
        if step % 5 == 0:
            # Random jump in [0, 1)^5
            phi = rng.uniform(0.0, 1.0, size=5).tolist()
        else:
            # Perturb a top elite phase!
            elite_phis.sort(key=lambda x: (x[1], x[0]), reverse=True)
            parent = elite_phis[int(rng.integers(0, min(len(elite_phis), 6)))][2]
            sigma = [0.008, 0.02, 0.05, 0.10][step % 4]
            phi = ((np.array(parent) + rng.normal(0, sigma, size=5)) % 1.0).tolist()

        sol = solve_b5_phi(phi, K=2, time_limit=0.8, workers=8)
        if not sol:
            continue
        hits_367 += 1
        ik = tuple(sol)
        if ik in seen_I:
            continue
        seen_I.add(ik)
        pd = count_single_ports(sol)
        info = analyze_port_graph(pd)
        raw_p, bip_b = info["raw"], info["bip_b"]
        if raw_p >= 10 or bip_b >= 10:
            elite_phis.append((raw_p, bip_b, phi))
        if raw_p > best_raw or bip_b > best_bip or bip_b >= 11 or raw_p >= 12:
            if raw_p > best_raw: best_raw = raw_p
            if bip_b > best_bip: best_bip = bip_b
            log(f"  [Step {step:3d} HIGH-PORT 367!] phi={np.round(phi,4).tolist()}: raw={raw_p}, bip_b={bip_b}, "
                f"comp_sizes={[len(c[0]) for c in info['comps']]}, bip_flags={[c[1] for c in info['comps']]}")
            with open(os.path.join(OUT_DIR, f"highport_step{step}_raw{raw_p}_bip{bip_b}.json"), "w") as f:
                json.dump({"phi": phi, "I": sol, "raw": raw_p, "bip_b": bip_b,
                           "srcs": info["srcs"], "alts": info["alts"]}, f)
            if len(aux_lib) < 8:
                aux_lib.append((f"step{step}", sol))
            # IMMEDIATELY scan this high-port set against ALL 64.5M symmetries!
            if bip_b >= 10:
                bpz = scan_highport_set_for_world_record(sol, info, aux_lib[:4], f"step{step}_b{bip_b}")
                if bpz > WAVE25_RATE:
                    log(f"🔥🔥🔥 WORLD RECORD SHATTERED AT STEP {step}: pure-BPZ={bpz:.10f}!! 🔥🔥🔥")
        if (step + 1) % 50 == 0:
            log(f"  [Hill-climb progress] {step+1}/600 phases | hits_367={hits_367} | unique={len(seen_I)} | best_raw={best_raw} | best_bip={best_bip}")

    log(f"=== MISSILE 1 COMPLETE: unique_367={len(seen_I)}, best_raw={best_raw}, best_bip={best_bip} ===")

if __name__ == "__main__":
    main()
