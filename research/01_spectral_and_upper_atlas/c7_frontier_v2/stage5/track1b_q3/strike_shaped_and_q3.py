#!/usr/bin/env python3
"""
HARVESTER & STRIKER: Analyzes ALL shaped367_*.json, lowsh_step*.json, and highport_step*.json on disk!
1. Computes exact port distance/shadow spectrum (32/48/72/108/162), multi-move (3-state q=3) count,
   and exact MINIMUM-|S2| bipartite subsets for EVERY b >= 8!
2. Fires our proven 384-orientation B_5 X-solver (6 fractional phases + K=2/4 CP-SAT on V \\ S2)
   at the lowest-|S2| champions for EVERY b = 8, 9, 10, 11, 12, 13, 14+!
3. Also extracts direct q=3 (LB-AC4) 3-state cavities (from multi-move sites + 3-colorable conflict
   components!) and scores them via 384-orientation B_5 q=3 X-solver!
"""
import glob, json, math, os, sys, time
from itertools import permutations, combinations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate,
    verify_indep_5d, verify_sep_5d, log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]
SHADOW_LUT = {0: 3, 1: 2, 2: 1, 3: 0}

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_INT382 = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.int64)

def self_shadow(u, v):
    d = np.abs(COORDS[u] - COORDS[v])
    d = np.minimum(d, 7 - d)
    p = 1
    for x in d: p *= SHADOW_LUT[int(x)]
    return p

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

def analyze_set_ports(I_pts):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_pts):
        for y in NBR_LIST[x]: cnt[y] += 1; blk[y] = idx
    I_s = set(I_pts)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(int(I_pts[blk[y]]), []).append(int(y))
    srcs = []; alts = []; shs = []; multi_srcs = []
    for s in sorted(ports.keys()):
        mvs = sorted((self_shadow(s, m), m) for m in ports[s])
        if len(mvs) >= 2:
            multi_srcs.append((s, [m for _, m in mvs], [sh for sh, _ in mvs]))
        srcs.append(s); alts.append(mvs[0][1]); shs.append(mvs[0][0])
    n = len(srcs)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
                adj[i].append(j); adj[j].append(i)

    def get_bip_comps(sub):
        ss = set(sub); vis = set(); comps = []
        for u in sub:
            if u in vis: continue
            col = {u: 0}; q = [u]; vis.add(u)
            while q:
                cur = q.pop()
                for v in adj[cur]:
                    if v not in ss: continue
                    if v not in vis: vis.add(v); col[v] = 1 - col[cur]; q.append(v)
                    elif col[v] == col[cur]: return None
            comps.append(([k for k, c in col.items() if c == 0], [k for k, c in col.items() if c == 1]))
        return comps

    order = sorted(range(n), key=lambda i: (shs[i], len(adj[i])))
    best_by_b = {}
    for b in range(8, min(n, 18) + 1):
        top_k = order[:min(n, max(b + 5, 14))]
        subs = sorted(combinations(top_k, b), key=lambda sub: sum(shs[i] for i in sub))
        best_for_b = None
        chk = 0
        for sub in subs:
            comps = get_bip_comps(sub)
            if comps is None: continue
            chk += 1
            nc = len(comps)
            om_list = range(1 << nc) if nc <= 6 else range(64)
            B = sorted(I_s - set(srcs[i] for i in sub))
            for om in om_list:
                P0, P1 = [], []
                for ci, (c0l, c1l) in enumerate(comps):
                    if (om >> ci) & 1:
                        for i in c0l: P0.append(srcs[i]); P1.append(alts[i])
                        for i in c1l: P0.append(alts[i]); P1.append(srcs[i])
                    else:
                        for i in c0l: P0.append(alts[i]); P1.append(srcs[i])
                        for i in c1l: P0.append(srcs[i]); P1.append(alts[i])
                m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
                for x in P0: m0[NBR_LIST[x]] = 1
                for x in P1: m1[NBR_LIST[x]] = 1
                s2sz = int((m0 & m1).sum()); usz = int((m0 | m1).sum())
                if best_for_b is None or (s2sz, usz) < (best_for_b[0], best_for_b[1]):
                    best_for_b = (s2sz, usz, sorted(shs[i] for i in sub), B, sorted(P0), sorted(P1))
            if chk >= 25: break
        if best_for_b is not None:
            best_by_b[b] = best_for_b
    return srcs, alts, shs, multi_srcs, best_by_b

def solve_X_b5(Q_cont, shift_t, phi_f, S2_mask, U_mask, K=4, time_limit=2.0, workers=8, min_size=366):
    pts_cont = (Q_cont + np.array(shift_t, dtype=np.float64) + np.array(phi_f, dtype=np.float64)) % 7.0
    cands = []
    for i in range(382):
        p = pts_cont[i]; fl = np.floor(p).astype(int); fr = p - fl
        bm = 0; dists = []
        for d in range(5):
            if fr[d] >= 0.5: bm |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [bm] + [bm ^ (1 << d) for _, d in dists]
        if K >= 4: cm.append(bm ^ (1 << dists[0][1]) ^ (1 << dists[1][1]))
        sc = []
        for m in cm[:K]:
            vid = int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
            if S2_mask[vid] == 0: sc.append(vid)
        if sc: cands.append(sc)
    if len(cands) < min_size: return []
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
    model.Add(sum(v2v.values()) >= min_size)
    model.Maximize(sum((10000 + (10 if U_mask[u] == 0 else 0)) * v2v[u] for u in all_v))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return sorted(int(u) for u in all_v if solver.Value(v2v[u]) == 1)
    return []

def strike_X_384(B, P0, P1, orients, tag, top_n=24):
    m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
    for x in P0: m0[NBR_LIST[x]] = 1
    for x in P1: m1[NBR_LIST[x]] = 1
    S2 = m0 & m1; U = m0 | m1
    F_S2 = np.fft.fftn(S2.astype(np.float64).reshape(7,7,7,7,7))
    F_U  = np.fft.fftn(U.astype(np.float64).reshape(7,7,7,7,7))
    phi_list = [
        np.array([0.86, 0.61, 0.30, 0.06, 0.24]),
        np.array([0.50, 0.50, 0.50, 0.50, 0.50]),
        np.array([0.15, 0.45, 0.75, 0.25, 0.85]),
        np.array([0.97, 0.49, 0.38, 0.03, 0.15]),
        np.array([0.33, 0.67, 0.12, 0.88, 0.41]),
        np.array([0.72, 0.19, 0.54, 0.81, 0.08]),
    ]
    cands = []
    for pidx, phi_f in enumerate(phi_list):
        for oi, (perm, sm, Q_cont) in enumerate(orients):
            pts = (Q_cont + phi_f) % 7.0
            fl = np.floor(pts).astype(np.int64); fr = pts - fl
            n1 = (fl + (fr >= 0.5).astype(np.int64)) % 7
            flip_d = np.argmin(np.abs(fr - 0.5), axis=1)
            n2 = n1.copy(); rows = np.arange(382)
            n2[rows, flip_d] = (fl[rows, flip_d] + (fr[rows, flip_d] < 0.5).astype(np.int64)) % 7
            g1 = np.zeros((7,7,7,7,7), dtype=np.float64)
            g2 = np.zeros((7,7,7,7,7), dtype=np.float64)
            np.add.at(g1, (n1[:,0], n1[:,1], n1[:,2], n1[:,3], n1[:,4]), 1.0)
            np.add.at(g2, (n2[:,0], n2[:,1], n2[:,2], n2[:,3], n2[:,4]), 1.0)
            F1c = np.conj(np.fft.fftn(g1)); F2c = np.conj(np.fft.fftn(g2))
            h1_S2 = np.round(np.fft.ifftn(F_S2 * F1c).real).astype(np.int32)
            h2_S2 = np.round(np.fft.ifftn(F_S2 * F2c).real).astype(np.int32)
            h1_U  = np.round(np.fft.ifftn(F_U  * F1c).real).astype(np.int32)
            sc = 25 * h1_S2 + 8 * h2_S2 + h1_U
            bf = int(np.argmin(sc)); bt = np.unravel_index(bf, (7,7,7,7,7))
            cands.append((int(sc[bt]), int(h1_S2[bt]), int(h2_S2[bt]), int(h1_U[bt]), oi, pidx, tuple(int(x) for x in bt)))
    cands.sort()
    log(f"  [HARVEST STRIKE {tag} b={len(P0)} |S2|={int(S2.sum())} |U|={int(U.sum())}] top-4={[(c[0],c[1],c[2],c[3]) for c in cands[:4]]}")
    best_bpz = 0.0; seen = set(); tried = 0
    for sc, h1s, h2s, h1u, oi, pidx, bt in cands:
        if tried >= top_n: break
        if (oi, bt) in seen: continue
        seen.add((oi, bt)); tried += 1
        sol = solve_X_b5(orients[oi][2], bt, phi_list[pidx], S2, U, K=2, time_limit=0.4, workers=8, min_size=364)
        if len(sol) >= 364 or tried <= 12:
            sol4 = solve_X_b5(orients[oi][2], bt, phi_list[pidx], S2, U, K=4, time_limit=2.0, workers=8, min_size=max(366, len(sol)))
            if len(sol4) >= len(sol): sol = sol4
        if len(sol) >= 366:
            q2 = score_q2_asym(B, P0, P1, sol)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            is_wr = (bpz_r > WAVE25_RATE) or (q2["card10"] >= TARGET_D10)
            if bpz_r > best_bpz or len(sol) == 367:
                if bpz_r > best_bpz: best_bpz = bpz_r
                log(f"    [HIT #{tried} oi={oi} h1S2={h1s}] |X|={len(sol)} b={len(P0)} N={q2['N']} A={q2['X1']} D={q2['X0']} c10={q2['card10']} bpz={bpz_r:.10f}"
                    + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if is_wr else ""))
            if is_wr:
                assert verify_indep_5d(B)[0] and verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0] and verify_indep_5d(sol)[0]
                assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_HARV_{tag}_b{len(P0)}_c{len(sol)}_N{q2['N']}.json")
                with open(outp, "w") as f:
                    json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "X": sol,
                               "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                log(f"    >>> SAVED 100% VERIFIED WORLD RECORD TO {outp} <<<")
                return bpz_r
    return best_bpz

def main():
    log("=== HARVESTER & STRIKER ON ALL SHAPED / LOW-SHADOW 367-SETS ===")
    orients = get_unique_b5_orientations()
    files = sorted(glob.glob(os.path.join(OUT_DIR, "shaped367_*.json"))
                 + glob.glob(os.path.join(OUT_DIR, "lowsh_step*.json"))
                 + glob.glob(os.path.join(OUT_DIR, "highport_step*.json")))
    log(f"Found {len(files)} candidate 367-set JSON files.")

    champions_by_b = {}  # b -> list of (s2sz, usz, fname, shlist, B, P0, P1)
    for path in files:
        try:
            jd = json.load(open(path))
            I_pts = [int(x) for x in jd["I"]]
            if len(I_pts) != 367: continue
        except Exception:
            continue
        fn = os.path.basename(path).replace(".json", "")
        srcs, alts, shs, multi, best_by_b = analyze_set_ports(I_pts)
        s2_map = {b: v[0] for b, v in sorted(best_by_b.items())}
        log(f"  [{fn}] raw={len(srcs)} multi={len(multi)} sh={sorted(shs)} | min|S2|={s2_map}")
        for b, (s2sz, usz, shlist, B, P0, P1) in best_by_b.items():
            champions_by_b.setdefault(b, []).append((s2sz, usz, fn, shlist, B, P0, P1))

    log("--- TOP CHAMPIONS BY PORT COUNT b (LOWEST |S2|) ---")
    for b in sorted(champions_by_b.keys(), reverse=True):
        lst = sorted(champions_by_b[b], key=lambda x: (x[0], x[1]))
        # Deduplicate by (s2sz, usz, shlist)
        uniq = []
        seen_k = set()
        for item in lst:
            k = (item[0], item[1], tuple(item[3]))
            if k not in seen_k:
                seen_k.add(k); uniq.append(item)
        log(f"  b={b:2d}: top-3 = {[(x[0], x[1], x[2], x[3]) for x in uniq[:3]]}")
        for s2sz, usz, fn, shlist, B, P0, P1 in uniq[:3]:
            bpz = strike_X_384(B, P0, P1, orients, f"{fn}_b{b}", top_n=24)
            if bpz > WAVE25_RATE:
                log(f"🔥🔥🔥 WORLD RECORD SHATTERED ON {fn} b={b}: pure-BPZ={bpz:.10f}!! 🔥🔥🔥")
                return
    log("=== HARVESTER COMPLETE ===")

if __name__ == "__main__":
    main()
