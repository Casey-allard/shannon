#!/usr/bin/env python3
"""
4-SECOND WORLD-RECORD STRIKE:
Scan ALL 32 orientations of X_tandon's b=10 ports, AND for EVERY low-drop seed (drop <= 5),
check:
  1. Does ANY of the 32 orientations of b=10 ALREADY have drop == 0 (c=367, b=10 => INSTANT WORLD RECORD!)?
  2. Does dropping 1 port (b=9!) eliminate ALL drops => INSTANT (b=9, c=367, N>=320 => WORLD RECORD!)?
  3. Does swapping 1-2 port orientations eliminate ALL drops => INSTANT (b=10, c=367 => WORLD RECORD!)?
  4. Also check ALL b=8 subsets of X_tandon's 10 ports (45 subsets!) for N >= 335!
"""
import json, math, os, sys, time
from itertools import permutations, combinations
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

REF367 = D["I_tandon"]
XTAN = D["X_tandon"]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

# Extract X_tandon's 10 single-site ports
cnt = [0]*16807; blk = [-1]*16807
for idx, x in enumerate(XTAN):
    for y in NBR_LIST[x]:
        cnt[y] += 1; blk[y] = idx
xt_set = set(XTAN)
ports_map = {}
for y in range(16807):
    if cnt[y] == 1 and y not in xt_set:
        ports_map.setdefault(XTAN[blk[y]], []).append(y)
port_list = sorted(ports_map.items())
srcs = [s for s, m in port_list]
alts = [m[0] for s, m in port_list]
pairs5 = [(0, 3), (1, 2), (4, 9), (5, 8), (6, 7)]

# Notice: for EACH individual port i in 0..9, its own self-shadow is S_i = N[srcs[i]] ∩ N[alts[i]] (size 108!).
# If we take ANY subset K of the 10 ports (with valid 2-coloring of conflict pairs inside K),
# an auxiliary X avoiding U_{i in K} S_i (plus cross-port overlaps!) gives c=367!
# Let's compute the per-port shadow masks S_i AND union masks U_i = N[srcs[i]] U N[alts[i]]!
S_masks = []
U_masks = []
for i in range(10):
    ms = np.zeros(16807, dtype=np.int8); ma = np.zeros(16807, dtype=np.int8)
    ms[NBR_LIST[srcs[i]]] = 1; ma[NBR_LIST[alts[i]]] = 1
    S_masks.append(ms & ma)
    U_masks.append(ms | ma)

# Sum of S_masks over all 10 ports: for ANY rotated X, quickly find EVERY (perm, sm, t) where
# sum_{x in X} sum_{i=0..9} S_i[x] <= 6 (so AT MOST 6 port-hits across ALL 10 ports!!)!
# Even better: check sum_{i=0..9} S_i[x] > 0!
any_S10 = np.zeros(16807, dtype=np.float64)
for i in range(10):
    any_S10 = np.maximum(any_S10, S_masks[i].astype(np.float64))
any_U10 = np.zeros(16807, dtype=np.float64)
for i in range(10):
    any_U10 = np.maximum(any_U10, U_masks[i].astype(np.float64))

log(f"=== Scanning ALL 64.5M symmetries of XTAN & REF367 against X_tandon's 10 ports (|U S_i|={int(any_S10.sum())}) ===")
F_S10 = np.fft.fftn(any_S10.reshape(7,7,7,7,7))
F_U10 = np.fft.fftn(any_U10.reshape(7,7,7,7,7))

# Precompute all 32 valid (P0, P1) masks for b=10 AND check subsets!
def eval_X_against_xtan_subsets(X_pts, tag):
    """Given X_pts (367 verts), find the BEST valid subset K of the 10 ports (and orientation!) with ZERO drops!"""
    # For each port i in 0..9, check if X_pts hits S_i (self-shadow = ALWAYS forbidden if port i is active!)
    self_hits = [sum(1 for x in X_pts if S_masks[i][x]) for i in range(10)]
    usable = [i for i in range(10) if self_hits[i] == 0]
    if len(usable) < 8:
        return None
    # Now check ALL orientations of the 5 conflict pairs restricted to usable ports!
    # Also allow dropping 1 usable port if a cross-port overlap hits X_pts!
    best_bpz = 0.0
    best_res = None
    # Enumerate subsets of size >= 8 of usable (at most 1 + 10 + 45 = 56 subsets)
    for sz in range(len(usable), 7, -1):
        for sub in combinations(usable, sz):
            sub_set = set(sub)
            # Active conflict pairs inside sub
            act_pairs = [(a, b) for a, b in pairs5 if a in sub_set and b in sub_set]
            singles = [i for i in sub if not any(i in p for p in act_pairs)]
            # For each pair, 2 choices (a->0,b->1 or a->1,b->0); for each single, 2 choices (src->0 or alt->0)!
            # Actually only need to check orientations where cross-port N[P0]∩N[P1] misses X_pts!
            n_bits = len(act_pairs) + len(singles)
            if n_bits > 8:
                # Smart: fix singles to src->0 first, test all 2^len(act_pairs) <= 32!
                omasks = range(1 << len(act_pairs))
                for om in omasks:
                    P0, P1 = [], []
                    for k, (a, b) in enumerate(act_pairs):
                        if (om >> k) & 1:
                            P0.append(srcs[a]); P1.append(alts[a]); P0.append(alts[b]); P1.append(srcs[b])
                        else:
                            P0.append(alts[a]); P1.append(srcs[a]); P0.append(srcs[b]); P1.append(alts[b])
                    for i in singles:
                        P0.append(srcs[i]); P1.append(alts[i])
                    B = sorted(xt_set - set(srcs[i] for i in sub))
                    q2 = score_q2_asym(B, sorted(P0), sorted(P1), X_pts)
                    if q2["dropped_both"] == 0:
                        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
                        if bpz_r > best_bpz:
                            best_bpz = bpz_r
                            best_res = (sz, q2, bpz_r, bpz_info, B, sorted(P0), sorted(P1))
            else:
                for om in range(1 << n_bits):
                    P0, P1 = [], []
                    for k, (a, b) in enumerate(act_pairs):
                        if (om >> k) & 1:
                            P0.append(srcs[a]); P1.append(alts[a]); P0.append(alts[b]); P1.append(srcs[b])
                        else:
                            P0.append(alts[a]); P1.append(srcs[a]); P0.append(srcs[b]); P1.append(alts[b])
                    for k, i in enumerate(singles):
                        if (om >> (len(act_pairs) + k)) & 1:
                            P0.append(srcs[i]); P1.append(alts[i])
                        else:
                            P0.append(alts[i]); P1.append(srcs[i])
                    B = sorted(xt_set - set(srcs[i] for i in sub))
                    q2 = score_q2_asym(B, sorted(P0), sorted(P1), X_pts)
                    if q2["dropped_both"] == 0:
                        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
                        if bpz_r > best_bpz:
                            best_bpz = bpz_r
                            best_res = (sz, q2, bpz_r, bpz_info, B, sorted(P0), sorted(P1))
        if best_res is not None and best_bpz > WAVE25_RATE:
            return best_res
    return best_res

top_cands = []
for sname, spts in [("XTAN", XTAN), ("REF367", REF367)]:
    SC = COORDS[spts]
    for perm in permutations(range(5)):
        P = SC[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
            grid = np.zeros((7,7,7,7,7), dtype=np.float64)
            grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
            FQc = np.conj(np.fft.fftn(grid))
            dr = np.round(np.fft.ifftn(F_S10 * FQc).real).astype(np.int32)
            mn = int(dr.min())
            if mn <= 2:
                ha = np.round(np.fft.ifftn(F_U10 * FQc).real).astype(np.int32)
                for t in np.argwhere(dr <= 2):
                    tt = tuple(int(x) for x in t)
                    top_cands.append((int(dr[tt]), int(ha[tt]), sname, perm, sm, tt))

top_cands.sort()
log(f"Found {len(top_cands)} (perm, sm, t) candidates with <=2 self-shadow hits across ALL 10 ports! Best dr={[c[0] for c in top_cands[:15]]}")

seen_X = set()
best_overall_bpz = 0.0
for dr, ha, sname, perm, sm, tt in top_cands:
    Q = COORDS[XTAN if sname == "XTAN" else REF367][:, perm].copy()
    for d in range(5):
        if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
    X_pts = sorted(pack_arr((Q + np.array(tt)) % 7).tolist())
    k = tuple(X_pts)
    if k in seen_X: continue
    seen_X.add(k)
    res = eval_X_against_xtan_subsets(X_pts, f"{sname}_dr{dr}")
    if res is not None:
        sz, q2, bpz_r, bpz_info, B, P0, P1 = res
        if bpz_r > best_overall_bpz:
            best_overall_bpz = bpz_r
            log(f"  [NEW BEST XTAN-SUBSET! {sname} dr={dr}] b={sz}, c=367, N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                f"card10={q2['card10']}, pure-BPZ={bpz_r:.10f} ({bpz_info})"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if bpz_r > WAVE25_RATE else ""))
            if bpz_r > WAVE25_RATE:
                assert verify_indep_5d(B)[0] and verify_indep_5d(P0)[0] and verify_indep_5d(P1)[0] and verify_indep_5d(X_pts)[0]
                assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_XTAN_b{sz}_N{q2['N']}.json")
                with open(outp, "w") as f:
                    json.dump({"B": B, "P0": P0, "P1": P1, "X": X_pts, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                log(f"  >>> SAVED VERIFIED WORLD RECORD TO {outp} <<<")
    if len(seen_X) >= 80:
        break
log(f"=== X_tandon 10-port subset scan DONE ({len(seen_X)} unique X tested, best_bpz={best_overall_bpz:.10f}) ===")
