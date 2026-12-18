#!/usr/bin/env python3
"""
WEAPON C: Two-Pronged Precision Strike!
Prong C1: Exact Free-Space LNS Cavity Repair + Micro-Phase B_5 Repair on X_tandon (b=9 & b=10)!
  - X_tandon b=10 (om=3) has 40 symmetries with ZERO self-shadow hits and ONLY drop=2 (|X \\ S2| = 365, N=312)!
  - Dropping 1 colliding port gives b=9 with ONLY drop=1 (|X \\ S2| = 366, N~320)!
  - Repairing JUST 1 vertex (366 -> 367) on b=9 (N>=315) or 2 vertices (365 -> 367) on b=10 (N>=307)
    IMMEDIATELY BEATS Wave25Lower (3.258839180620259) via pure BPZ!
  - Uses (a) micro-phase B_5(phi_sym + delta) K=4 CP-SAT AND (b) UNCONSTRAINED FREE-SPACE LNS
    (unfreezing k=15..55 vertices around x_bad on ALL 15,709 vertices of V \\ S2!).
Prong C2: 3-Phase Phason Star + Kempe Collective Cavity (b=14..35) q=3 (LB-AC4) X-Ray & 384-Orient B_5 X-Solver!
  - Exploits BOTH ref367+Comp#5+mobile8 (b=23!), X_tandon+ov352+mobile10 (b=25!), AND continuous
    5D phason-star perturbations (phi_0, phi_1, phi_2) + below-jamming (367, 366, 366) / (367, 365, 365)!
  - Directly tests our exact LB-AC4 law: card15 = 367^3 + 1101*b*(b - D2) - b^3 >= 49,652,960!
"""
import json, math, os, sys, time
from itertools import permutations, combinations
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

REF367 = [int(x) for x in D["I_tandon"]]
XTAN = [int(x) for x in D["X_tandon"]]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_INT382 = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.int64)

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

def c7_l1_dist(u_id, v_id):
    u, v = COORDS[u_id], COORDS[v_id]
    d = np.abs(u - v)
    return int(np.sum(np.minimum(d, 7 - d)))

def c7_l2_sq(u_id, v_id):
    u, v = COORDS[u_id], COORDS[v_id]
    d = np.abs(u - v)
    d = np.minimum(d, 7 - d)
    return int(np.sum(d * d))

def get_unique_b5_orientations():
    seen = set(); orients = []
    for perm in permutations(range(5)):
        P = B5_INT382[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (382 - Q[:, d]) % 382
            key = tuple(sorted(tuple(row) for row in Q.tolist()))
            if key not in seen:
                seen.add(key)
                orients.append((perm, sm, Q.astype(np.float64) * (7.0 / 382.0)))
    return orients

def fit_b5_exact(pts, orients):
    C = COORDS[pts].astype(np.float64)
    best_sc = 1e9; best = None
    for oi, (perm, sm, Q_cont) in enumerate(orients):
        Z = C.copy()
        for d in range(5):
            if (sm >> d) & 1: Z[:, d] = (7.0 - Z[:, d]) % 7.0
        Z_orig = np.zeros_like(Z)
        for j, pj in enumerate(perm): Z_orig[:, pj] = Z[:, j]
        proj = (Z_orig @ B5_mat.T) % 7.0
        ang = proj * (2.0 * np.pi / 7.0)
        R = np.abs(np.mean(np.exp(1j * ang), axis=0))
        sc = float(5.0 - np.sum(R))
        if sc < best_sc:
            best_sc = sc
            mean_ang = np.angle(np.mean(np.exp(1j * ang), axis=0)) % (2.0 * np.pi)
            phi_orig = (np.linalg.inv(B5_mat) @ (mean_ang * (7.0 / (2.0 * np.pi)))) % 7.0
            phi_q = phi_orig[list(perm)].copy()
            for d in range(5):
                if (sm >> d) & 1: phi_q[d] = (-phi_q[d]) % 7.0
            best = (oi, perm, sm, Q_cont, phi_q)
    return best

def lns_free_space_repair(X_good, bad_verts, S2_mask, U_mask, target_sz=367, k_list=(15, 25, 35, 48, 65), time_limit=4.0):
    """
    UNCONSTRAINED FREE-SPACE LNS REPAIR on ALL 16,807 vertices of V \\ S2!
    Unfreezes k vertices of X_good closest to bad_verts (under L2, L1, and soft-graph BFS),
    computes the EXACT free cavity F = (V \\ S2) \\ N[X_fix], and solves exact CP-SAT on F!
    """
    n_good = len(X_good)
    need_gain = target_sz - n_good
    if need_gain <= 0:
        return sorted(X_good)

    # Multiple distance rankings to avoid local ball symmetry traps!
    rankings = []
    # 1) Min L2 distance to any bad vertex
    rankings.append(("L2", sorted(X_good, key=lambda u: min(c7_l2_sq(u, b) for b in bad_verts))))
    # 2) Min L1 distance to any bad vertex
    rankings.append(("L1", sorted(X_good, key=lambda u: min(c7_l1_dist(u, b) for b in bad_verts))))
    # 3) Anisotropic 1D-slab / ribbon along each coordinate d=0..4 containing bad_verts[0]!
    b0c = COORDS[bad_verts[0]]
    for d in range(5):
        rankings.append((f"slab_d{d}", sorted(X_good, key=lambda u: (
            min(abs(int(COORDS[u][d]) - int(b0c[d])), 7 - abs(int(COORDS[u][d]) - int(b0c[d]))),
            c7_l2_sq(u, bad_verts[0])
        ))))

    best_sol = list(X_good)
    for rname, ordered in rankings:
        for k in k_list:
            unfrozen = set(ordered[:k])
            X_fix = [u for u in X_good if u not in unfrozen]
            blocked = S2_mask.copy()
            for u in X_fix:
                blocked[NBR_LIST[u]] = 1
            F = [v for v in range(16807) if blocked[v] == 0]
            if len(F) < k + need_gain:
                continue
            if len(F) > 2600:
                continue  # keep CP-SAT crisp
            F_set = set(F)
            model = cp_model.CpModel()
            xv = {v: model.NewBoolVar(f"x{v}") for v in F}
            for u in F:
                xu = xv[u]
                for w in NBR_LIST[u]:
                    if w > u and w in F_set:
                        model.AddBoolOr([xu.Not(), xv[w].Not()])
            model.Add(sum(xv.values()) >= k + need_gain)
            # Maximize |X_new| then |X_new \ U|
            model.Maximize(sum((10000 + (10 if U_mask[u] == 0 else 0)) * xv[u] for u in F))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = time_limit
            solver.parameters.num_search_workers = 8
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                picked = [u for u in F if solver.Value(xv[u]) == 1]
                sol = sorted(X_fix + picked)
                log(f"    [LNS {rname} k={k} |F|={len(F)}] REPAIRED {n_good} -> {len(sol)}!! status={solver.StatusName(st)}")
                if len(sol) >= target_sz:
                    return sol
                if len(sol) > len(best_sol):
                    best_sol = sol
    return best_sol

def micro_phase_repair(Q_cont, phi_center, S2_mask, U_mask, target_sz=367, n_trials=60):
    """Jitter continuous B_5 phase around phi_center with K=4 CP-SAT on V \\ S2!"""
    rng = np.random.default_rng(12345)
    best_sol = []
    for t in range(n_trials):
        if t == 0:
            phi = phi_center.copy()
        else:
            sigma = [0.03, 0.08, 0.16, 0.30][t % 4]
            phi = (phi_center + rng.normal(0, sigma, size=5)) % 7.0
        pts = (Q_cont + phi) % 7.0
        cands = []
        for i in range(382):
            p = pts[i]
            fl = np.floor(p).astype(int)
            fr = p - fl
            base_m = 0; dists = []
            for d in range(5):
                if fr[d] >= 0.5: base_m |= (1 << d)
                dists.append((abs(fr[d] - 0.5), d))
            dists.sort()
            cm = [base_m] + [base_m ^ (1 << d) for _, d in dists[:3]]
            sc = []
            for m in cm:
                vid = int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
                if S2_mask[vid] == 0: sc.append(vid)
            if sc: cands.append(sc)
        if len(cands) < target_sz:
            continue
        model = cp_model.CpModel()
        v2var = {}
        for sc in cands:
            sv = []
            for v in sc:
                if v not in v2var: v2var[v] = model.NewBoolVar(f"x{v}")
                sv.append(v2var[v])
            if len(sv) >= 2: model.AddAtMostOne(sv)
        all_v = sorted(v2var.keys()); vset = set(all_v)
        for u in all_v:
            vu = v2var[u]
            for w in NBR_LIST[u]:
                if w > u and w in vset:
                    model.AddBoolOr([vu.Not(), v2var[w].Not()])
        model.Add(sum(v2var.values()) >= target_sz)
        model.Maximize(sum((10000 + (10 if U_mask[u] == 0 else 0)) * v2var[u] for u in all_v))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.0
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sol = sorted(int(u) for u in all_v if solver.Value(v2var[u]) == 1)
            if len(sol) >= target_sz:
                log(f"    [Micro-Phase t={t}] REPAIRED TO |X|={len(sol)}!! N={sum(1 for u in sol if U_mask[u]==0)}")
                return sol
            if len(sol) > len(best_sol):
                best_sol = sol
    return best_sol

def run_prong_c1(orients):
    log("=== PRONG C1: Free-Space LNS + Micro-Phase Repair on X_tandon (b=9 & b=10) ===")
    # Extract X_tandon's 10 single-site ports
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(XTAN):
        for y in NBR_LIST[x]: cnt[y] += 1; blk[y] = idx
    xt_set = set(XTAN)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in xt_set:
            ports.setdefault(XTAN[blk[y]], []).append(y)
    items = sorted(ports.items())
    srcs = [s for s, _ in items]; alts = [m[0] for _, m in items]
    # 5 disjoint conflict edges on X_tandon: build bipartite components
    adj = [[] for _ in range(10)]
    for i in range(10):
        for j in range(i+1, 10):
            if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
                adj[i].append(j); adj[j].append(i)
    vis = [False]*10; comps = []
    for i in range(10):
        if vis[i]: continue
        col = {i: 0}; q = [i]; vis[i] = True
        while q:
            u = q.pop()
            for v in adj[u]:
                if not vis[v]: vis[v] = True; col[v] = 1 - col[u]; q.append(v)
        comps.append(([k for k, c in col.items() if c == 0], [k for k, c in col.items() if c == 1]))

    # Find ALL symmetries of X_tandon with hs == 0 on all 10 ports!
    sum_S = np.zeros(16807, dtype=np.float64)
    for i in range(10):
        ms = np.zeros(16807, dtype=np.int8); ma = np.zeros(16807, dtype=np.int8)
        ms[NBR_LIST[srcs[i]]] = 1; ma[NBR_LIST[alts[i]]] = 1
        sum_S += (ms & ma)
    F_S = np.fft.fftn(sum_S.reshape(7,7,7,7,7))

    AC = COORDS[XTAN]
    zero_syms = []
    for perm in permutations(range(5)):
        P = AC[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
            g = np.zeros((7,7,7,7,7), dtype=np.float64)
            g[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
            hs = np.round(np.fft.ifftn(F_S * np.conj(np.fft.fftn(g))).real).astype(np.int32)
            for t in np.argwhere(hs == 0):
                tt = tuple(int(x) for x in t)
                X_pts = sorted(int(v) for v in pack_arr((Q + np.array(tt)) % 7))
                zero_syms.append(X_pts)
    # Deduplicate
    zero_syms = [list(x) for x in sorted(set(tuple(s) for s in zero_syms))]
    log(f"  Found {len(zero_syms)} distinct X_tandon symmetries with ZERO self-shadow hits across ALL 10 ports!")

    # For each zero_sym, check best orientation om for b=10 AND all 10 b=9 subsets!
    best_cases = []
    for si, X_pts in enumerate(zero_syms):
        for om in range(32):
            pairs = []
            for ci, (c0l, c1l) in enumerate(comps):
                if (om >> ci) & 1:
                    for i in c0l: pairs.append((srcs[i], alts[i]))
                    for i in c1l: pairs.append((alts[i], srcs[i]))
                else:
                    for i in c0l: pairs.append((alts[i], srcs[i]))
                    for i in c1l: pairs.append((srcs[i], alts[i]))
            P0 = sorted(p[0] for p in pairs); P1 = sorted(p[1] for p in pairs)
            B10 = sorted(xt_set - set(srcs))
            q2 = score_q2_asym(B10, P0, P1, X_pts)
            if q2["dropped_both"] <= 2:
                best_cases.append((q2["dropped_both"], -q2["N"], 10, si, om, -1, B10, P0, P1, X_pts))
            # Check b=9 subsets!
            for dk in range(10):
                P0_9 = sorted(pairs[j][0] for j in range(10) if j != dk)
                P1_9 = sorted(pairs[j][1] for j in range(10) if j != dk)
                dropped_src = pairs[dk][0] if pairs[dk][0] in xt_set else pairs[dk][1]
                B9 = sorted(set(B10) | {dropped_src})
                q2_9 = score_q2_asym(B9, P0_9, P1_9, X_pts)
                if q2_9["dropped_both"] <= 1:
                    best_cases.append((q2_9["dropped_both"], -q2_9["N"], 9, si, om, dk, B9, P0_9, P1_9, X_pts))
    best_cases.sort()
    log(f"  Found {len(best_cases)} near-miss cases! Top-10 (drop, -N, b, si, om, dk)={[(c[0],c[1],c[2],c[3],c[4],c[5]) for c in best_cases[:10]]}")

    # Check immediately if ANY case ALREADY has drop == 0!
    for drop, negN, b, si, om, dk, B, P0, P1, X_pts in best_cases:
        if drop == 0:
            q2 = score_q2_asym(B, P0, P1, X_pts)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            log(f"  🔥 ZERO-DROP DIRECT HIT! b={b} si={si} om={om} dk={dk}: N={q2['N']} card10={q2['card10']} pure-BPZ={bpz_r:.10f} ({bpz_info})")
            if bpz_r > WAVE25_RATE or q2["card10"] >= TARGET_D10:
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_C1_DIRECT_b{b}_N{q2['N']}.json")
                with open(outp, "w") as f:
                    json.dump({"B": B, "P0": P0, "P1": P1, "X": X_pts, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                log(f"  >>> SAVED DIRECT WORLD RECORD TO {outp} <<<")
                return True

    # Now attempt LNS + Micro-Phase repair on top unique b=9 (drop=1 -> +1!) and b=10 (drop=2 -> +2!) cases!
    tried_keys = set()
    for b_target in (9, 10):
        sub = [c for c in best_cases if c[2] == b_target]
        cnt_t = 0
        for drop, negN, b, si, om, dk, B, P0, P1, X_pts in sub:
            if cnt_t >= 6: break
            key = (b, tuple(P0), tuple(P1), si)
            if key in tried_keys: continue
            tried_keys.add(key); cnt_t += 1
            m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
            for v in P0: m0[NBR_LIST[v]] = 1
            for v in P1: m1[NBR_LIST[v]] = 1
            S2 = m0 & m1; U = m0 | m1
            X_good = [x for x in X_pts if S2[x] == 0]
            bad = [x for x in X_pts if S2[x] == 1]
            log(f"  [Repair #{cnt_t} b={b} drop={drop} N_init={-negN}] |X_good|={len(X_good)} bad={bad}")
            # (a) Micro-Phase B_5 repair around X_pts's EXACT orientation & phase!
            oi, perm, sm, Q_cont, phi_c = fit_b5_exact(X_pts, orients)
            sol = micro_phase_repair(Q_cont, phi_c, S2, U, target_sz=367, n_trials=40)
            if len(sol) < 367:
                # (b) UNCONSTRAINED FREE-SPACE LNS REPAIR!
                sol = lns_free_space_repair(X_good, bad, S2, U, target_sz=367, k_list=(15, 25, 38, 52), time_limit=3.0)
            if len(sol) >= 367:
                q2 = score_q2_asym(B, P0, P1, sol)
                bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
                log(f"  🔥 REPAIRED b={b} TO c={len(sol)} drop={q2['dropped_both']}! N={q2['N']} card10={q2['card10']} pure-BPZ={bpz_r:.10f} ({bpz_info})")
                if bpz_r > WAVE25_RATE or q2["card10"] >= TARGET_D10:
                    assert verify_indep_5d(B)[0] and verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0] and verify_indep_5d(sol)[0]
                    assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
                    outp = os.path.join(OUT_DIR, f"WORLD_RECORD_C1_LNS_b{b}_N{q2['N']}.json")
                    with open(outp, "w") as f:
                        json.dump({"B": B, "P0": P0, "P1": P1, "X": sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                    log(f"  >>> SAVED 100% VERIFIED WORLD RECORD TO {outp} <<<")
                    return True
    return False

def solve_b5_set_at_phi(Q_cont, phi, K=2, min_sz=365, time_limit=0.8):
    pts = (Q_cont + phi) % 7.0
    cands = []
    for i in range(382):
        p = pts[i]; fl = np.floor(p).astype(int); fr = p - fl
        bm = 0; dists = []
        for d in range(5):
            if fr[d] >= 0.5: bm |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [bm] + [bm ^ (1 << d) for _, d in dists[:K-1]]
        cands.append([int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)])) for m in cm])
    model = cp_model.CpModel()
    v2v = {}
    for sc in cands:
        sv = []
        for v in sc:
            if v not in v2v: v2v[v] = model.NewBoolVar(f"x{v}")
            sv.append(v2v[v])
        if len(sv) >= 2: model.AddAtMostOne(sv)
    all_v = sorted(v2v.keys()); vs = set(all_v)
    for u in all_v:
        vu = v2v[u]
        for w in NBR_LIST[u]:
            if w > u and w in vs: model.AddBoolOr([vu.Not(), v2v[w].Not()])
    model.Add(sum(v2v.values()) >= min_sz)
    model.Maximize(sum(v2v.values()))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return sorted(int(u) for u in all_v if solver.Value(v2v[u]) == 1)
    return []

def run_prong_c2_q3_phason_star(orients):
    log("=== PRONG C2: 3-Phase Phason Star Collective Cavity (b=15..40) q=3 LB-AC4 X-Ray & B5 X-Solver ===")
    # Generate a dense cluster of 367/366 sets around X_tandon's B5 phase (oi=220) and ref367's B5 phase (oi=369)!
    _, _, _, Q_xt, phi_xt = fit_b5_exact(XTAN, orients)
    rng = np.random.default_rng(2026)
    cluster = [("XTAN", XTAN)]
    seen = {tuple(XTAN)}
    for k in range(60):
        sigma = 0.015 if k < 30 else 0.04
        phi = (phi_xt + rng.normal(0, sigma, size=5)) % 7.0
        sol = solve_b5_set_at_phi(Q_xt, phi, K=2, min_sz=366, time_limit=0.6)
        if len(sol) >= 366 and tuple(sol) not in seen:
            seen.add(tuple(sol))
            cluster.append((f"ph{k}_s{len(sol)}", sol))
    log(f"  Generated {len(cluster)} nearby 366/367 sets in B_5(oi=220) phason neighborhood!")

    # Find best triples (I0, I1, I2) minimizing shared port vertices (P_r ∩ P_s) with b in [15, 38]!
    sets = [set(s) for _, s in cluster]
    best_triples = []
    n = len(cluster)
    for i in range(n):
        for j in range(i+1, n):
            ov_ij = len(sets[i] & sets[j])
            if ov_ij < 325 or ov_ij > 356: continue
            for k in range(j+1, n):
                B = sets[i] & sets[j] & sets[k]
                a = len(B)
                if a < 325 or a > 353: continue
                P0, P1, P2 = sets[i] - B, sets[j] - B, sets[k] - B
                # Count pairwise shared port vertices (these bloat D2!)
                sh = len(P0 & P1) + len(P0 & P2) + len(P1 & P2)
                b_avg = (len(P0) + len(P1) + len(P2)) / 3.0
                if sh <= b_avg * 0.4:
                    best_triples.append((sh / b_avg, -len(P0) - len(P1) - len(P2), i, j, k, a, len(P0), len(P1), len(P2), sh))
    best_triples.sort()
    log(f"  Found {len(best_triples)} clean 3-phase phason triples (sh <= 0.4*b)! Top-8:")
    for item in best_triples[:8]:
        log(f"    sh_ratio={item[0]:.3f} a={item[5]} b=({item[6]},{item[7]},{item[8]}) shared={item[9]} idx=({item[2]},{item[3]},{item[4]})")

    # For top 5 triples, compute exact |S3| (triple shadow) and |S2_3| (pairwise shadow), and run 384-orient B_5 FFT X-solver!
    for rank, item in enumerate(best_triples[:5]):
        _, _, i, j, k, a, b0, b1, b2, sh = item
        B = sorted(sets[i] & sets[j] & sets[k])
        Bs = set(B)
        P0 = sorted(sets[i] - Bs); P1 = sorted(sets[j] - Bs); P2 = sorted(sets[k] - Bs)
        m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8); m2 = np.zeros(16807, dtype=np.int8)
        for v in P0: m0[NBR_LIST[v]] = 1
        for v in P1: m1[NBR_LIST[v]] = 1
        for v in P2: m2[NBR_LIST[v]] = 1
        tot = m0 + m1 + m2
        S3 = (tot == 3).astype(np.int8)
        S2_only = (tot == 2).astype(np.int8)
        S1_only = (tot == 1).astype(np.int8)
        log(f"  [Triple #{rank+1} b=({b0},{b1},{b2}) sh={sh}] |S3|={int(S3.sum())} |S2_only|={int(S2_only.sum())} |S1_only|={int(S1_only.sum())} |Free|={int((tot==0).sum())}")

        # 384-orientation B_5 FFT minimizing 100*hit(S3) + 15*hit(S2_only) + 1*hit(S1_only)!
        W_cost = (100.0 * S3 + 15.0 * S2_only + 1.0 * S1_only).reshape(7,7,7,7,7)
        F_W = np.fft.fftn(W_cost)
        F_S3 = np.fft.fftn(S3.astype(np.float64).reshape(7,7,7,7,7))
        F_S2 = np.fft.fftn(S2_only.astype(np.float64).reshape(7,7,7,7,7))
        cands = []
        phi_f = np.array([0.86, 0.61, 0.30, 0.06, 0.24])
        for oi, (perm, sm, Q_cont) in enumerate(orients):
            pts = (Q_cont + phi_f) % 7.0
            n1 = (np.floor(pts).astype(np.int64) + ((pts - np.floor(pts)) >= 0.5).astype(np.int64)) % 7
            g1 = np.zeros((7,7,7,7,7), dtype=np.float64)
            np.add.at(g1, (n1[:,0], n1[:,1], n1[:,2], n1[:,3], n1[:,4]), 1.0)
            F1c = np.conj(np.fft.fftn(g1))
            sc = np.round(np.fft.ifftn(F_W * F1c).real).astype(np.int32)
            bf = int(np.argmin(sc))
            bt = np.unravel_index(bf, (7,7,7,7,7))
            h3 = int(np.round(np.fft.ifftn(F_S3 * F1c).real)[bt])
            h2 = int(np.round(np.fft.ifftn(F_S2 * F1c).real)[bt])
            cands.append((int(sc[bt]), h3, h2, oi, tuple(int(x) for x in bt)))
        cands.sort()
        log(f"    Top-5 B5-FFT for Triple #{rank+1} (cost, h3, h2): {[(c[0],c[1],c[2]) for c in cands[:5]]}")

        # Solve top 6 placements with K=3 CP-SAT on V \ S3 minimizing D2!
        for ci, (cost, h3, h2, oi, bt) in enumerate(cands[:6]):
            Q_cont = orients[oi][2]
            pts = (Q_cont + np.array(bt, dtype=np.float64) + phi_f) % 7.0
            sc_list = []
            for s_i in range(382):
                p = pts[s_i]; fl = np.floor(p).astype(int); fr = p - fl
                bm = 0; dists = []
                for d in range(5):
                    if fr[d] >= 0.5: bm |= (1 << d)
                    dists.append((abs(fr[d] - 0.5), d))
                dists.sort()
                cm = [bm] + [bm ^ (1 << d) for _, d in dists[:2]]
                sv = []
                for m in cm:
                    vid = int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
                    if S3[vid] == 0: sv.append(vid)
                if sv: sc_list.append(sv)
            if len(sc_list) < 365: continue
            model = cp_model.CpModel()
            v2v = {}
            for sv in sc_list:
                bv = []
                for v in sv:
                    if v not in v2v: v2v[v] = model.NewBoolVar(f"x{v}")
                    bv.append(v2v[v])
                if len(bv) >= 2: model.AddAtMostOne(bv)
            all_v = sorted(v2v.keys()); vs = set(all_v)
            for u in all_v:
                vu = v2v[u]
                for w in NBR_LIST[u]:
                    if w > u and w in vs: model.AddBoolOr([vu.Not(), v2v[w].Not()])
            model.Add(sum(v2v.values()) >= 365)
            # Objective: |X| first, then MINIMIZE D2 (weight -150), then MINIMIZE D1 (-10)
            model.Maximize(sum((10000 - 150*int(S2_only[u]) - 10*int(S1_only[u])) * v2v[u] for u in all_v))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 1.5
            solver.parameters.num_search_workers = 8
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                sol = sorted(int(u) for u in all_v if solver.Value(v2v[u]) == 1)
                q3 = score_q3_lb_ac4(B, P0, P1, P2, sol)
                log(f"    [cand#{ci+1} oi={oi}] |X|={len(sol)} drop3={q3['dropped_triple']} N={q3['N']} D1={q3['D1']} D2={q3['D2']} "
                    f"card15={q3['card15']} rate15={q3['rate15']:.10f}"
                    + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if q3['card15'] >= TARGET_D15 else ""))
                if q3["card15"] >= TARGET_D15:
                    outp = os.path.join(OUT_DIR, f"WORLD_RECORD_C2_Q3_c15_{q3['card15']}.json")
                    with open(outp, "w") as f:
                        json.dump({"B": B, "P0": P0, "P1": P1, "P2": P2, "X": sol, "q3": q3}, f)
                    log(f"    >>> SAVED Q3 WORLD RECORD TO {outp} <<<")
                    return True
    return False

def main():
    orients = get_unique_b5_orientations()
    if run_prong_c1(orients):
        return
    run_prong_c2_q3_phason_star(orients)
    log("=== WEAPON C COMPLETE ===")

if __name__ == "__main__":
    main()
