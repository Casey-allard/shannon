#!/usr/bin/env python3
"""
MISSILE 2: Low-Shadow Hamming-3/4/5 (72 / 48 / 32-shadow!) Port Hunter + Instant 384-Orient B_5 X-Solver!
Breakthrough Discovery:
  - baseR5 (b=8) uses 8 Hamming-2 ports (108 shadow each -> |S2| = 956).
  - X_tandon (b=9,10) uses Hamming-2 ports (|S2| = 1098, 1240 -> barely missed at 366/367 and 365/367).
  - highport_step193 JUST PROVED 367-sets CAN possess Hamming-3 (72 shadow!) and Hamming-4 (48 shadow!) ports!
  - Even better: Hamming-5 (1,1,1,1,1) has ONLY 32 shadow (3.4x smaller than baseR5's 108!)!
This engine:
1. Immediately tests minimum-shadow b=8,9,10 subsets of step193, step272, step441 with our proven 384-orient B_5 X-solver!
2. Hill-climbs 2,000 continuous phases phi in [0,1)^5 (including body-centered ~0.5 regions, K=2 & K=3, and
   multi-solution restarts per winning phi!) explicitly maximizing LOW-SHADOW bipartite ports (32/48/72/108)
   AND tracking multi-move (3-state q=3!) sites!
3. The INSTANT ANY 367-set achieves record-low |S2| at b=8 (<=880), b=9 (<=1020), b=10 (<=1120), or b>=11 (<=1220),
   immediately fires the 384-orient B_5 X-solver (6 fractional phases + K=4 CP-SAT on V \\ S2) to shatter 3.2588391806!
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

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_INT382 = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.int64)
B5_CONT = B5_INT382.astype(np.float64) * (7.0 / 382.0)

SHADOW_LUT = {0: 3, 1: 2, 2: 1, 3: 0}

def self_shadow_size(u, v):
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

def extract_all_ports(I_pts):
    """Extract all single-site moves (s -> m) and their exact self-shadow sizes."""
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_pts):
        for y in NBR_LIST[x]: cnt[y] += 1; blk[y] = idx
    I_s = set(I_pts)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(int(I_pts[blk[y]]), []).append(int(y))
    # For each src, pick move with SMALLEST self_shadow_size!
    srcs = []; alts = []; shs = []; multi = 0
    for s in sorted(ports.keys()):
        mvs = ports[s]
        if len(mvs) >= 2: multi += 1
        mvs_ranked = sorted((self_shadow_size(s, m), m) for m in mvs)
        shs.append(mvs_ranked[0][0])
        srcs.append(s)
        alts.append(mvs_ranked[0][1])
    return srcs, alts, shs, multi, ports

def best_lowshadow_bipartite_subsets(I_pts, srcs, alts, shs):
    """
    For each size b in {8, 9, 10, 11, 12, ...}, find the bipartite subset of ports with
    MINIMUM total self-shadow (and minimum actual |S2| = |N[P0] ∩ N[P1]|)!
    """
    n = len(srcs)
    if n < 8:
        return {}
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
                adj[i].append(j); adj[j].append(i)

    # Check bipartiteness of any subset & return components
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

    # Sort indices by smallest self-shadow first!
    order = sorted(range(n), key=lambda i: (shs[i], len(adj[i])))
    results = {}
    I_set = set(I_pts)
    for b in range(8, min(n, 16) + 1):
        # Search subsets sorted by sum(shs[i]); check up to 80 lowest-shadow subsets of size b!
        if math.comb(n, b) <= 300:
            subs = sorted(combinations(order, b), key=lambda sub: sum(shs[i] for i in sub))
        else:
            # Take top 16 lowest-shadow ports for exact comb search
            top_k = order[:min(n, max(b + 4, 14))]
            subs = sorted(combinations(top_k, b), key=lambda sub: sum(shs[i] for i in sub))
        best_for_b = None
        checked_bip = 0
        for sub in subs:
            comps = get_bip_comps(sub)
            if comps is None:
                continue
            checked_bip += 1
            # Test orientations (up to 64) to minimize actual |S2|!
            nc = len(comps)
            om_list = range(1 << nc) if nc <= 6 else range(64)
            B = sorted(I_set - set(srcs[i] for i in sub))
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
                    best_for_b = (s2sz, usz, sum(shs[i] for i in sub), sorted(shs[i] for i in sub), B, sorted(P0), sorted(P1))
            if checked_bip >= 20:
                break
        if best_for_b is not None:
            results[b] = best_for_b
    return results

def solve_X_b5_avoiding_S2(Q_cont, shift_t, phi_f, S2_mask, U_mask, K=4, time_limit=1.8, workers=8, min_size=366):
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
        if K >= 4:
            cm.append(bm ^ (1 << dists[0][1]) ^ (1 << dists[1][1]))
        sc = []
        for m in cm[:K]:
            vid = int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
            if S2_mask[vid] == 0: sc.append(vid)
        if sc: cands.append(sc)
    if len(cands) < min_size:
        return []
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

def strike_X_384(B, P0, P1, orients, tag, top_n=18):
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
    log(f"  [X-STRIKE {tag} b={len(P0)} |S2|={int(S2.sum())} |U|={int(U.sum())}] top-4 (sc,h1S2,h2S2,h1U)={[(c[0],c[1],c[2],c[3]) for c in cands[:4]]}")

    best_bpz = 0.0
    seen_pos = set(); tried = 0
    for sc, h1s, h2s, h1u, oi, pidx, bt in cands:
        if tried >= top_n: break
        if (oi, bt) in seen_pos: continue
        seen_pos.add((oi, bt)); tried += 1
        sol = solve_X_b5_avoiding_S2(orients[oi][2], bt, phi_list[pidx], S2, U, K=2, time_limit=0.4, workers=8, min_size=364)
        if len(sol) >= 364 or tried <= 10:
            sol4 = solve_X_b5_avoiding_S2(orients[oi][2], bt, phi_list[pidx], S2, U, K=4, time_limit=2.0, workers=8, min_size=max(366, len(sol)))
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
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_LOWSH_{tag}_b{len(P0)}_c{len(sol)}_N{q2['N']}.json")
                with open(outp, "w") as f:
                    json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "X": sol,
                               "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                log(f"    >>> SAVED 100% VERIFIED WORLD RECORD TO {outp} <<<")
                return bpz_r
    return best_bpz

def solve_b5_phi(phi, K=2, time_limit=0.7, workers=8, rand_w=None):
    B5_sh = (B5_CONT + np.array(phi, dtype=np.float64)) % 7.0
    cands = []
    for i in range(382):
        p = B5_sh[i]; fl = np.floor(p).astype(int); fr = p - fl
        bm = 0; dists = []
        for d in range(5):
            if fr[d] >= 0.5: bm |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [bm] + [bm ^ (1 << d) for _, d in dists]
        if K >= 3:
            # ALSO include Hamming-2/3/4/5 body-center antipodal corners for sites near 0.5!
            cm.append(bm ^ (1 << dists[0][1]) ^ (1 << dists[1][1]))
        cands.append([int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)])) for m in cm[:K]])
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
    model.Add(sum(v2v.values()) >= 367)
    if rand_w is not None:
        model.Maximize(sum((10000 + int(rand_w[u])) * v2v[u] for u in all_v))
    else:
        model.Maximize(sum(v2v.values()))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = sorted(int(u) for u in all_v if solver.Value(v2v[u]) == 1)
        if len(sol) == 367: return sol
    return []

def main():
    log("=== MISSILE 2: LOW-SHADOW HAMMING-3/4/5 PORT HUNTER + 384-ORIENT B_5 X-SOLVER ===")
    orients = get_unique_b5_orientations()

    # Step 1: IMMEDIATELY check minimum-shadow b=8,9,10 subsets of step193, step272, step441!
    log("--- Step 1: Immediate Minimum-Shadow Strike on Existing High-Port Sets ---")
    best_s2_by_b = {8: 956, 9: 1098, 10: 1240, 11: 9999, 12: 9999}
    for path in sorted(glob.glob(os.path.join(OUT_DIR, "highport_step*.json"))):
        jd = json.load(open(path))
        nm = os.path.basename(path).replace(".json", "")
        I_pts = [int(x) for x in jd["I"]]
        srcs, alts, shs, multi, _ = extract_all_ports(I_pts)
        res = best_lowshadow_bipartite_subsets(I_pts, srcs, alts, shs)
        for b, (s2sz, usz, sumsh, shlist, B, P0, P1) in sorted(res.items()):
            log(f"  [{nm} b={b}] |S2|={s2sz} (sum_sh={sumsh}, sh={shlist}) |U|={usz}")
            if (b == 8 and s2sz < 940) or (b == 9 and s2sz < 1090) or (b == 10 and s2sz < 1230):
                bpz = strike_X_384(B, P0, P1, orients, f"{nm}_minsh_b{b}", top_n=18)
                if bpz > WAVE25_RATE: return

    # Step 2: Hill-climb 1,200 continuous phases phi in [0,1)^5 maximizing LOW-SHADOW port score!
    log("--- Step 2: 1,200-Phase Low-Shadow Hamming-3/4/5 B_5(phi) Evolutionary Hunter ---")
    rng = np.random.default_rng(20261205)
    # Seed elites with step193, step441, step272, body-centered ~0.5, and X_tandon!
    elites = [
        (15.0, [0.9708, 0.4874, 0.3809, 0.0263, 0.1495]),
        (14.5, [0.9767, 0.4771, 0.4121, 0.0802, 0.1547]),
        (13.5, [0.9773, 0.4897, 0.3712, 0.0238, 0.1458]),
        (10.0, [0.8604, 0.6108, 0.3002, 0.0611, 0.2374]),
        (10.0, [0.5000, 0.5000, 0.5000, 0.5000, 0.5000]),
    ]
    seen_I = set()
    hits_367 = 0
    best_ls_score = 0.0
    max_low72_cnt = 3

    for step in range(1200):
        if step % 6 == 0:
            phi = rng.uniform(0.0, 1.0, size=5).tolist()
        elif step % 6 == 1:
            # Perturb around body-center [0.5]^5 (maximizes Hamming-3/4/5 ambiguities!)
            phi = ((np.array([0.5]*5) + rng.normal(0, 0.12, size=5)) % 1.0).tolist()
        else:
            elites.sort(key=lambda x: x[0], reverse=True)
            parent = elites[int(rng.integers(0, min(len(elites), 8)))][1]
            sigma = [0.006, 0.015, 0.035, 0.08][step % 4]
            phi = ((np.array(parent) + rng.normal(0, sigma, size=5)) % 1.0).tolist()

        K_use = 3 if (step % 4 == 0) else 2
        sol = solve_b5_phi(phi, K=K_use, time_limit=0.6 if K_use == 2 else 1.2, workers=8)
        if not sol:
            continue
        hits_367 += 1

        # Also harvest 2 randomized 367-sets at the SAME winning phi if step hits 367!
        sols_at_phi = [sol]
        for rr in range(2):
            rw = rng.integers(-50, 51, size=16807)
            s2 = solve_b5_phi(phi, K=2, time_limit=0.45, workers=8, rand_w=rw)
            if s2: sols_at_phi.append(s2)

        for si, I_pts in enumerate(sols_at_phi):
            ik = tuple(I_pts)
            if ik in seen_I: continue
            seen_I.add(ik)
            srcs, alts, shs, multi, _ = extract_all_ports(I_pts)
            if len(srcs) < 8: continue
            # Low-shadow score: reward 32/48/72-shadow ports massively!
            ls_score = sum(108.0 / sh for sh in shs) + 2.0 * multi
            n_le72 = sum(1 for sh in shs if sh <= 72)
            n_le108 = sum(1 for sh in shs if sh <= 108)
            if ls_score >= 10.5 or n_le72 >= 4 or multi >= 1:
                elites.append((ls_score, phi))

            improved = (ls_score > best_ls_score) or (n_le72 > max_low72_cnt) or (n_le108 >= 10) or (multi >= 1)
            if improved:
                if ls_score > best_ls_score: best_ls_score = ls_score
                if n_le72 > max_low72_cnt: max_low72_cnt = n_le72
                res = best_lowshadow_bipartite_subsets(I_pts, srcs, alts, shs)
                s2_summary = {b: v[0] for b, v in sorted(res.items())}
                log(f"  [Step {step:4d}.{si} K={K_use}] raw={len(srcs)} le108={n_le108} le72={n_le72} multi={multi} "
                    f"ls_sc={ls_score:.2f} sh={sorted(shs)} | min|S2|={s2_summary}")
                # Check if ANY b hits a new record-low |S2| or clears our instant-strike threshold!
                strike_targets = []
                for b, (s2sz, usz, sumsh, shlist, B, P0, P1) in sorted(res.items()):
                    if s2sz < best_s2_by_b.get(b, 9999):
                        best_s2_by_b[b] = s2sz
                        if (b == 8 and s2sz <= 910) or (b == 9 and s2sz <= 1050) or (b == 10 and s2sz <= 1160) or (b >= 11 and s2sz <= 1280):
                            strike_targets.append((b, s2sz, B, P0, P1, shlist))
                if strike_targets:
                    with open(os.path.join(OUT_DIR, f"lowsh_step{step}_{si}_raw{len(srcs)}_le72_{n_le72}.json"), "w") as f:
                        json.dump({"phi": phi, "I": I_pts, "shs": shs, "s2_summary": s2_summary}, f)
                    for b, s2sz, B, P0, P1, shlist in strike_targets:
                        log(f"  >>> RECORD-LOW |S2|={s2sz} AT b={b} (sh={shlist})! LAUNCHING 384-ORIENT B5 X-STRIKE! <<<")
                        bpz = strike_X_384(B, P0, P1, orients, f"lowsh_s{step}_b{b}", top_n=20)
                        if bpz > WAVE25_RATE:
                            log(f"🔥🔥🔥 WORLD RECORD SHATTERED AT STEP {step}: pure-BPZ={bpz:.10f}!! 🔥🔥🔥")
                            return

        if (step + 1) % 100 == 0:
            log(f"  [Missile 2 Progress] {step+1}/1200 | hits_367={hits_367} | unique={len(seen_I)} | best_ls={best_ls_score:.2f} | best_|S2|={best_s2_by_b}")

    log(f"=== MISSILE 2 COMPLETE: unique={len(seen_I)}, best_ls={best_ls_score:.2f}, best_|S2|={best_s2_by_b} ===")

if __name__ == "__main__":
    main()
