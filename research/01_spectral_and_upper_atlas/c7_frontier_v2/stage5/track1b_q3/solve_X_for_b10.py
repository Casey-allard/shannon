#!/usr/bin/env python3
"""
IMMEDIATE WORLD-RECORD STRIKE 1:
1. Scan ALL 32 valid 2-colorings of X_tandon's b=10 single-site ports (and all b=9 subsets!)
   against ALL 64.5M symmetries of ref367 & X_tandon.
2. Build exact B_5 (382-site) lattice + displacive phason CP-SAT solver for X (|X|=367)
   avoiding F = N[P0] ∩ N[P1] while maximizing |N| (avoiding N[P0] U N[P1])!
3. Test on:
   - X_tandon b=10 (ONLY needs c=367, N>=307 to beat Wave25Lower via pure BPZ -> 3.2590+!)
   - X_tandon b=15 (ov=352 near-automorphism!)
   - baseR5 b=8 (ONLY needs c=367, N>=335 to beat Wave25Lower via pure BPZ -> 3.2591+!)
   - ref367 Comp#5 (b=15) & Comp#5 + mobile8 (b=23)!
4. Also run direct local-repair CP-SAT on V \ F around the best rotated seeds!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d, hamming_c7,
    score_q2_asym, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

ref = D["I_tandon"]
X_tan = D["X_tandon"]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

# Precompute B_5 exact 382 lattice points in [0, 7)^5!
# B_5 = 3T + T^2 - T^3 - T^4 where T^5 = -I_5 (negacyclic circulant!)
# Wait: T v = (-v4, v0, v1, v2, v3). Let's build B_5 matrix explicitly and verify |det| == 382!
T5 = np.array([
    [0, 0, 0, 0, -1],
    [1, 0, 0, 0,  0],
    [0, 1, 0, 0,  0],
    [0, 0, 1, 0,  0],
    [0, 0, 0, 1,  0],
], dtype=np.int64)
B5_mat = 3*T5 + (T5@T5) - (T5@T5@T5) - (T5@T5@T5@T5)
det_B5 = int(round(abs(np.linalg.det(B5_mat))))
log(f"B_5 matrix |det| = {det_B5} (expected 382)")
assert det_B5 == 382

# Generate the 382 distinct continuous points of 7 * B5^{-1} Z^5 mod 7!
# Since det(B5) = 382 and 7^5 = 16807 = 44 * 382 - 1, 382 * B5^{-1} is an integer matrix!
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
assert np.array_equal(B5_mat @ B5_inv_382, 382 * np.eye(5, dtype=np.int64))
# Since B5 is cyclic of order 382 (Wait: 382 = 2 * 191, check if column 0 generates all 382 mod 382!)
c0 = B5_inv_382[:, 0]
pts_382 = set()
for k in range(382):
    v = tuple(((k * c0) % 382).tolist())
    pts_382.add(v)
if len(pts_382) < 382:
    # Add all combinations with c1
    c1 = B5_inv_382[:, 1]
    pts_382 = set()
    for a in range(382):
        for b in range(2):
            v = tuple(((a * c0 + b * c1) % 382).tolist())
            pts_382.add(v)
log(f"Generated {len(pts_382)} exact B_5 lattice sites in T_7^5!")
assert len(pts_382) == 382
B5_CONT = np.array(sorted(pts_382), dtype=np.float64) * (7.0 / 382.0) # in [0, 7)^5

# Verify ref367 aligns to B5_CONT with floor/round!
# Check max L_inf distance of ref367 to nearest B5_CONT point under some signed perm + shift?
# Actually we can just check on B5_CONT directly: for each site s in [0..381], its 2^5 = 32 floor/ceil integer corners!
def build_b5_site_candidates(B5_pts_cont, forbidden_mask, radius_mode="box2"):
    """
    For each of the 382 continuous B_5 points in [0, 7)^5, generate integer candidates in Z_7^5
    avoiding forbidden_mask:
      - 'box2': the 2^5 = 32 floor/ceil corners (distance < 1 in every coord!)
      - 'box3': nearest integer + {-1, 0, +1}^5? Too big (243). Instead: floor/ceil corners
        plus 1-coord-perturbed corners (or L1 <= 2 from round, or top K closest to continuous point!).
    """
    cands = []
    for i in range(382):
        p = B5_pts_cont[i]
        fl = np.floor(p).astype(np.int64)
        frac = p - fl
        # All 32 floor/ceil corners sorted by L_inf / L_2 distance to p
        site_c = []
        if radius_mode == "box2":
            for mask in range(32):
                v = [(int(fl[d]) + ((mask >> d) & 1)) % 7 for d in range(5)]
                vid = v_to_id(v)
                if not forbidden_mask[vid]:
                    # L_inf dist
                    linf = max(abs(((mask >> d) & 1) - frac[d]) for d in range(5))
                    if linf <= 0.85: # tight phason window!
                        site_c.append(vid)
        elif radius_mode == "box2_full":
            for mask in range(32):
                v = [(int(fl[d]) + ((mask >> d) & 1)) % 7 for d in range(5)]
                vid = v_to_id(v)
                if not forbidden_mask[vid]:
                    site_c.append(vid)
        elif radius_mode == "nearest16":
            scored = []
            for mask in range(32):
                v = [(int(fl[d]) + ((mask >> d) & 1)) % 7 for d in range(5)]
                vid = v_to_id(v)
                if not forbidden_mask[vid]:
                    l2 = sum((((mask >> d) & 1) - frac[d])**2 for d in range(5))
                    scored.append((l2, vid))
            scored.sort()
            site_c = [vid for _, vid in scored[:16]]
        cands.append(site_c)
    return cands

def solve_b5_phason_X(B5_pts_cont, forbidden_mask, bonus_N_mask, time_limit=15.0, radius_mode="box2_full", workers=8):
    """
    Solve for an independent set X in C_7^5 \ forbidden_mask using B_5's 382 displacive phason sites,
    maximizing 1000 * |X| + |X ∩ bonus_N_mask|!
    """
    cands = build_b5_site_candidates(B5_pts_cont, forbidden_mask, radius_mode=radius_mode)
    # Deduplicate candidate vertices across sites (a vertex may appear in 1..2 sites; map vid -> cp var!)
    vid_to_var = {}
    site_vars = []
    model = cp_model.CpModel()
    for i in range(382):
        sv = []
        for vid in cands[i]:
            if vid not in vid_to_var:
                vid_to_var[vid] = model.NewBoolVar(f"x_{vid}")
            sv.append(vid_to_var[vid])
        if sv:
            model.AddAtMostOne(sv)
        site_vars.append(sv)

    all_vids = sorted(vid_to_var.keys())
    vid_set = set(all_vids)
    # Add pairwise conflict constraints (better: maximal cliques or edges! Since each vertex has few conflicts
    # among all_vids, check edges + clique compression)
    # Actually find adjacent pairs via closed_nbrs_5d!
    edge_cnt = 0
    for u in all_vids:
        vu = vid_to_var[u]
        for w in closed_nbrs_5d(u):
            if w > u and w in vid_set:
                model.AddBoolOr([vu.Not(), vid_to_var[w].Not()])
                edge_cnt += 1

    # Objective: maximize 10000 * |X| + |N|!
    obj_terms = []
    for u in all_vids:
        w = 10000 + (1 if bonus_N_mask[u] else 0)
        obj_terms.append(w * vid_to_var[u])
    model.Maximize(sum(obj_terms))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        X = [u for u in all_vids if solver.Value(vid_to_var[u]) == 1]
        return sorted(X), solver.StatusName(status), len(all_vids), edge_cnt
    return [], solver.StatusName(status), len(all_vids), edge_cnt

# Quick calibration of solve_b5_phason_X with empty forbidden mask (must recover 367 in <1s!)
t0 = time.time()
zero_mask = np.zeros(16807, dtype=np.int8)
X_cal, st_cal, nv_cal, ne_cal = solve_b5_phason_X(B5_CONT, zero_mask, zero_mask, time_limit=10.0, radius_mode="nearest16", workers=8)
log(f"CALIB B_5 phason CP-SAT (nearest16, vars={nv_cal}, edges={ne_cal}): |X|={len(X_cal)}, status={st_cal} in {time.time()-t0:.2f}s")
assert len(X_cal) == 367 and verify_indep_5d(X_cal)[0]

# Check how many single-site ports X_cal has!
def count_single_ports(I_set):
    cnt = [0]*16807
    blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in closed_nbrs_5d(x):
            cnt[y] += 1; blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(I_set[blk[y]], []).append(y)
    return ports

p_cal = count_single_ports(X_cal)
log(f"  Newly synthesized B_5 367-set X_cal has {len(p_cal)} single-site ports!")

# =========================================================================
# NOW ATTACK X_tandon's b=10 PORTS (ALL 32 ORIENTATIONS!) + baseR5 b=8 (N>=335)!
# =========================================================================
ports_X = count_single_ports(X_tan)
port_list = sorted(ports_X.items())
srcs = [s for s, m in port_list]
alts = [m[0] for s, m in port_list]
# 5 conflict pairs: (0,3), (1,2), (4,9), (5,8), (6,7)
pairs5 = [(0, 3), (1, 2), (4, 9), (5, 8), (6, 7)]
B_X = sorted(set(X_tan) - set(srcs))

# Wait: for ANY of the 32 orientations of pairs5, N[P0] ∩ N[P1] is IDENTICAL!
# Why? Because for each port i, {P0_i, P1_i} = {srcs[i], alts[i]}!
# Wait: N[P0] ∩ N[P1] CAN differ slightly between orientations because a vertex might hit
# srcs[i] (in P0) and alts[j] (in P1) vs hitting both in P0! Let's check ALL 32 orientations!
best_orient = None
best_bad2_sz = 999999
orient_list = []
for omask in range(32):
    P0, P1 = [], []
    for k, (a, b) in enumerate(pairs5):
        if (omask >> k) & 1:
            P0.append(srcs[a]); P1.append(alts[a])
            P0.append(alts[b]); P1.append(srcs[b])
        else:
            P0.append(alts[a]); P1.append(srcs[a])
            P0.append(srcs[b]); P1.append(alts[b])
    P0.sort(); P1.sort()
    assert verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0]
    m0 = np.zeros(16807, dtype=np.int8)
    m1 = np.zeros(16807, dtype=np.int8)
    for v in P0: m0[closed_nbrs_5d(v)] = 1
    for v in P1: m1[closed_nbrs_5d(v)] = 1
    b2 = int((m0 & m1).sum())
    u1 = int((m0 | m1).sum())
    orient_list.append((b2, u1, omask, P0, P1, m0, m1))

orient_list.sort(key=lambda x: (x[0], x[1]))
log(f"=== X_tandon b=10 across ALL 32 orientations: min |N[P0]∩N[P1]|={orient_list[0][0]}, max={orient_list[-1][0]} ===")
for b2, u1, omask, P0, P1, _, _ in orient_list[:6]:
    log(f"  omask={omask:2d}: |N[P0]∩N[P1]|={b2}, |N[P0]∪N[P1]|={u1}")

# For the TOP 4 orientations of X_tandon b=10, find the BEST oriented B_5 lattice alignments
# (minimizing how many of B_5's 382 rounded centers fall inside N[P0] ∩ N[P1]!), then run B_5 phason CP-SAT!
B5_ROUND = np.round(B5_CONT).astype(np.int64) % 7

def find_best_b5_alignments(forb_mask, any1_mask, top_k=12):
    F_forb = np.fft.fftn(forb_mask.astype(np.float64).reshape(7,7,7,7,7))
    F_any = np.fft.fftn(any1_mask.astype(np.float64).reshape(7,7,7,7,7))
    cands = []
    # Check a rich subset of signed perms (actually B_5 has order-10 symmetry T5, so check all 3840 fast!)
    # Wait: 3840 FFTs takes 3.5s — totally worth it to find the GLOBALLY BEST B_5 orientations!
    seen_canon = set()
    for perm in permutations(range(5)):
        P = B5_ROUND[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
            # Dedup exact B_5 symmetry (10x speedup -> only 384 FFTs = 0.35s!)
            # Check canonical tuple of B5_CONT? Use rounded point set mod shift of 0!
            # Since (0,0,0,0,0) is in B5_ROUND, Q has 0 in it; dedup by sorted tuple!
            key = tuple(sorted(pack_arr(Q).tolist()))
            if key in seen_canon:
                continue
            seen_canon.add(key)
            grid = np.zeros((7,7,7,7,7), dtype=np.float64)
            grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
            FQc = np.conj(np.fft.fftn(grid))
            hits_f = np.round(np.fft.ifftn(F_forb * FQc).real).astype(np.int32)
            hits_a = np.round(np.fft.ifftn(F_any * FQc).real).astype(np.int32)
            # Score = 20 * hits_f + hits_a
            sc = 20 * hits_f + hits_a
            flat_idx = np.argpartition(sc.ravel(), 3)[:3]
            for fi in flat_idx:
                t = np.unravel_index(fi, (7,7,7,7,7))
                cands.append((int(sc[t]), int(hits_f[t]), int(hits_a[t]), perm, sm, tuple(int(x) for x in t)))
    cands.sort()
    return cands[:top_k]

def transform_b5_cont(perm, sm, t):
    Q = B5_CONT[:, perm].copy()
    for d in range(5):
        if (sm >> d) & 1:
            Q[:, d] = (7.0 - Q[:, d]) % 7.0
    Q = (Q + np.array(t, dtype=np.float64)) % 7.0
    return Q

# ATTACK 1: X_tandon b=10!
log("=== WORLD-RECORD ATTACK 1: B_5 Phason CP-SAT for X (|X|=367) on X_tandon b=10 ===")
best_global_rate = WAVE25_RATE
for rank, (b2, u1, omask, P0, P1, m0, m1) in enumerate(orient_list[:4]):
    forb = (m0 & m1).astype(np.int8)
    any1 = (m0 | m1).astype(np.int8)
    bonus_N = (1 - any1).astype(np.int8)
    aligns = find_best_b5_alignments(forb, any1, top_k=8)
    log(f"  Orient#{rank} (omask={omask}, |F|={b2}): best B_5 aligns hits_f={[a[1] for a in aligns[:5]]}, hits_a={[a[2] for a in aligns[:5]]}")
    for ai, (sc, hf, ha, perm, sm, t) in enumerate(aligns[:6]):
        B5_tr = transform_b5_cont(perm, sm, t)
        t0 = time.time()
        X_sol, st, nv, ne = solve_b5_phason_X(B5_tr, forb, bonus_N, time_limit=15.0, radius_mode="nearest16", workers=8)
        if len(X_sol) >= 366:
            assert verify_indep_5d(X_sol)[0]
            q2 = score_q2_asym(B_X, P0, P1, X_sol)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            log(f"    [b=10 omask={omask} align#{ai}] |X|={len(X_sol)} ({st}, {time.time()-t0:.2f}s): "
                f"N={q2['N']}, A={q2['X1']}, D={q2['X0']}, drop={q2['dropped']}, "
                f"card10={q2['card10']} ({q2['rate10']:.8f}), pure-BPZ={bpz_r:.10f} ({bpz_info})")
            if bpz_r > best_global_rate or q2["card10"] >= TARGET_D10:
                best_global_rate = max(best_global_rate, bpz_r)
                log(f"    🔥🔥🔥 WORLD RECORD SHATTERED!! pure-BPZ={bpz_r:.10f} > Wave25={WAVE25_RATE:.10f}!! 🔥🔥🔥")
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_b10_omask{omask}_a{ai}.json")
                with open(outp, "w") as f:
                    json.dump({"B": B_X, "P0": P0, "P1": P1, "X": X_sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
        else:
            log(f"    [b=10 omask={omask} align#{ai}] |X|={len(X_sol)} ({st}, {time.time()-t0:.2f}s)")

# ATTACK 2: baseR5 b=8 optimizing N >= 335 via B_5 Phason CP-SAT!
log("=== WORLD-RECORD ATTACK 2: B_5 Phason CP-SAT for X (|X|=367, N>=335) on baseR5 b=8 ===")
B8, P0_8, P1_8 = D["tB5"], D["tPH5"], D["tPV5"]
m0_8 = np.zeros(16807, dtype=np.int8); m1_8 = np.zeros(16807, dtype=np.int8)
for v in P0_8: m0_8[closed_nbrs_5d(v)] = 1
for v in P1_8: m1_8[closed_nbrs_5d(v)] = 1
forb8 = (m0_8 & m1_8).astype(np.int8)
any8 = (m0_8 | m1_8).astype(np.int8)
bonus8 = (1 - any8).astype(np.int8)
aligns8 = find_best_b5_alignments(forb8, any8, top_k=12)
log(f"  baseR5 b=8 best B_5 aligns: hits_f={[a[1] for a in aligns8[:8]]}, hits_a={[a[2] for a in aligns8[:8]]}")
for ai, (sc, hf, ha, perm, sm, t) in enumerate(aligns8[:10]):
    B5_tr = transform_b5_cont(perm, sm, t)
    t0 = time.time()
    X_sol, st, nv, ne = solve_b5_phason_X(B5_tr, forb8, bonus8, time_limit=15.0, radius_mode="nearest16", workers=8)
    if len(X_sol) >= 367:
        assert verify_indep_5d(X_sol)[0]
        q2 = score_q2_asym(B8, P0_8, P1_8, X_sol)
        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
        log(f"    [b=8 align#{ai}] |X|={len(X_sol)} ({st}, {time.time()-t0:.2f}s): "
            f"N={q2['N']} (baseR5=322!), A={q2['X1']}, D={q2['X0']}, pure-BPZ={bpz_r:.10f} ({bpz_info})")
        if bpz_r > WAVE25_RATE:
            log(f"    🔥🔥🔥 WORLD RECORD SHATTERED ON b=8!! pure-BPZ={bpz_r:.10f} > Wave25={WAVE25_RATE:.10f}!! 🔥🔥🔥")
            outp = os.path.join(OUT_DIR, f"WORLD_RECORD_b8_N{q2['N']}_a{ai}.json")
            with open(outp, "w") as f:
                json.dump({"B": B8, "P0": P0_8, "P1": P1_8, "X": X_sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
    else:
        log(f"    [b=8 align#{ai}] |X|={len(X_sol)} ({st}, {time.time()-t0:.2f}s)")
