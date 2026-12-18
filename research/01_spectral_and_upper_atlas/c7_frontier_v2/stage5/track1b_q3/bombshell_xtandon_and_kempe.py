#!/usr/bin/env python3
"""
IMMEDIATE BOMBSHELL TEST:
1. Inspect X_tandon's 10 single-site private ports! Test ALL 2^10 orientations (self_mem choices)
   and check exact BPZ rate against ALL shifts/rotations of ref367 AND X_tandon!
2. Check if X_tandon itself has >=12 ports (single-site + collective Kempe components)
   and check ref367's Comp#5 (15,15) + 8 mobile ports (total b=23 at 367!)!
3. Also test a fast CP-SAT / local-search X-repair on V \ (N[P0] ∩ N[P1])!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d, hamming_c7,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

ref = D["I_tandon"]
X_tan = D["X_tandon"]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

def get_single_ports(I_set):
    """Return list of (s, [private moves p != s]) for all vertices s in I_set."""
    cnt = [0]*16807
    blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in closed_nbrs_5d(x):
            cnt[y] += 1
            blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            s = I_set[blk[y]]
            ports.setdefault(s, []).append(y)
    return ports

ports_X = get_single_ports(X_tan)
log(f"=== X_tandon SINGLE-SITE PORTS: {len(ports_X)} vertices ===")
port_list = sorted(ports_X.items())
for s, moves in port_list:
    hs = [hamming_c7(id_to_v(s), id_to_v(p)) for p in moves]
    log(f"  s={id_to_v(s)} -> moves={[id_to_v(p) for p in moves]} (Hamming={hs})")

# Check pairwise adjacency among the 10 alternative moves!
alts = [moves[0] for s, moves in port_list]
srcs = [s for s, moves in port_list]
ok_alts, bad_alt = verify_indep_5d(alts)
log(f"  Are all 10 alt moves mutually independent? {ok_alts} (bad={bad_alt})")
# Check if any choice of orientation (picking P0_i in {s_i, p_i}, P1_i = the other) makes BOTH P0 and P1 independent!
# Note: srcs is a subset of X_tan (ALWAYS independent!). If alts is ALSO independent, then setting P0=srcs, P1=alts works trivially!
# Even better: check adjacency graph between srcs and alts (it's a matching since each alt has closedNbrCount == 1 in X_tan, so alt_i ONLY touches src_i!).
# Wait: check if two alts are adjacent to each other!
adj_alts = []
for i in range(len(alts)):
    for j in range(i+1, len(alts)):
        if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
            adj_alts.append((i, j))
log(f"  Adjacencies among the 10 alt moves: {adj_alts}")

# Find ALL valid independent pairs (P0, P1) from the 10 ports (2-coloring adj_alts if bipartite, or max indep subset)!
# If adj_alts is empty, EVERY subset of orientations is valid!
if not adj_alts:
    P0_X = sorted(srcs)
    P1_X = sorted(alts)
else:
    # 2-color adj_alts (putting i in P0_is_alt vs P1_is_alt!)
    color = {}
    for i in range(len(alts)):
        if i in color: continue
        color[i] = 0
        st = [i]
        while st:
            u = st.pop()
            for a, b in adj_alts:
                v = b if a == u else (a if b == u else -1)
                if v >= 0:
                    if v not in color:
                        color[v] = 1 - color[u]; st.append(v)
                    else:
                        assert color[v] != color[u], "Non-bipartite alt conflicts!"
    P0_X = sorted([srcs[i] if color[i] == 0 else alts[i] for i in range(len(alts))])
    P1_X = sorted([alts[i] if color[i] == 0 else srcs[i] for i in range(len(alts))])
    assert verify_indep_5d(P0_X)[0] and verify_indep_5d(P1_X)[0]
    log(f"  2-colored alt conflicts cleanly! |P0_X|={len(P0_X)}, |P1_X|={len(P1_X)}, BOTH independent!")

B_X = sorted(set(X_tan) - set(srcs))
assert len(B_X) == 357 and verify_sep_5d(B_X, P0_X)[0] and verify_sep_5d(B_X, P1_X)[0]

# Compute exact shadow N[P0_X] ∩ N[P1_X] AND scan ALL 64.5M symmetries of BOTH ref367 AND X_tandon via FFT!
def scan_all_64M_aux(B, P0, P1, aux_pool_named, tag):
    m0 = np.zeros(16807, dtype=np.int8)
    m1 = np.zeros(16807, dtype=np.int8)
    for v in P0: m0[closed_nbrs_5d(v)] = 1
    for v in P1: m1[closed_nbrs_5d(v)] = 1
    bad2 = (m0 & m1).astype(np.float64)
    any1 = (m0 | m1).astype(np.float64)
    log(f"  [{tag}] |B|={len(B)}, b=({len(P0)},{len(P1)}), |N[P0]∩N[P1]|={int(bad2.sum())}, |N[P0]∪N[P1]|={int(any1.sum())}")

    F_bad2 = np.fft.fftn(bad2.reshape(7,7,7,7,7))
    F_any1 = np.fft.fftn(any1.reshape(7,7,7,7,7))

    best_bpz = 0.0
    best_c10 = 0
    best_rec = None

    for aux_name, aux_pts in aux_pool_named:
        AC = COORDS[aux_pts]
        # Scan all 3840 signed perms!
        min_drop = 999
        best_N_at_min_drop = -1
        best_cand = None
        for perm in permutations(range(5)):
            P = AC[:, perm]
            for sm in range(32):
                Q = P.copy()
                for d in range(5):
                    if (sm >> d) & 1:
                        Q[:, d] = (7 - Q[:, d]) % 7
                grid = np.zeros((7,7,7,7,7), dtype=np.float64)
                grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
                FQc = np.conj(np.fft.fftn(grid))
                drops = np.round(np.fft.ifftn(F_bad2 * FQc).real).astype(np.int32)
                mn = int(drops.min())
                if mn <= min_drop:
                    hits_any = np.round(np.fft.ifftn(F_any1 * FQc).real).astype(np.int32)
                    # For all t with drops[t] == mn, find max N = 367 - hits_any[t]
                    locs = np.argwhere(drops == mn)
                    for t in locs:
                        tt = tuple(t)
                        nN = 367 - int(hits_any[tt])
                        if mn < min_drop or nN > best_N_at_min_drop:
                            min_drop = mn
                            best_N_at_min_drop = nN
                            best_cand = (perm, sm, tuple(int(x) for x in t), Q)
        if best_cand is not None:
            perm, sm, t, Q = best_cand
            X_cand = sorted(pack_arr((Q + np.array(t)) % 7).tolist())
            q2 = score_q2_asym(B, P0, P1, X_cand)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            log(f"    aux={aux_name}: min_drop={min_drop}, c_clean={q2['c_clean']}, N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                f"card10={q2['card10']} ({q2['rate10']:.8f}), pure-BPZ={bpz_r:.10f} ({bpz_info})")
            if bpz_r > WAVE25_RATE or q2["card10"] >= TARGET_D10:
                log(f"    *** BREAKTHROUGH BEAT WAVE25 ({WAVE25_RATE:.10f})!! SAVING WITNESS! ***")
                outp = os.path.join(OUT_DIR, f"BREAKTHROUGH_{tag}_{aux_name}.json")
                with open(outp, "w") as f:
                    json.dump({"B": B, "P0": P0, "P1": P1, "X": X_cand, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
            if bpz_r > best_bpz:
                best_bpz = bpz_r
                best_c10 = q2["card10"]
                best_rec = (aux_name, q2, bpz_r, bpz_info, X_cand)
    return best_rec

# Test X_tandon (b=10!) against ALL 64.5M symmetries of ref367 AND X_tandon!
scan_all_64M_aux(B_X, P0_X, P1_X, [("ref367", ref), ("X_tandon", X_tan)], "Xtandon_b10")

# ALSO test flipping each subset of alt choices / baseR5's b=8 against X_tandon orbit!
scan_all_64M_aux(D["tB5"], D["tPH5"], D["tPV5"], [("X_tandon", X_tan)], "baseR5_b8_vs_Xtan")

# ALSO check if X_tandon itself has near-automorphisms with overlap >= 300!
in_xt = np.zeros(16807, dtype=np.int8)
in_xt[X_tan] = 1
F_xt = np.fft.fftn(in_xt.reshape(7,7,7,7,7))
XT_C = COORDS[X_tan]
xt_syms = {}
for perm in permutations(range(5)):
    P = XT_C[:, perm]
    for sm in range(32):
        Q = P.copy()
        for d in range(5):
            if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
        grid = np.zeros((7,7,7,7,7), dtype=np.float64)
        grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
        ov = np.round(np.fft.ifftn(F_xt * np.conj(np.fft.fftn(grid))).real).astype(np.int32)
        for t in np.argwhere((ov >= 300) & (ov < 367)):
            pts = tuple(sorted(pack_arr((Q + t) % 7).tolist()))
            if pts not in xt_syms:
                xt_syms[pts] = int(ov[tuple(t)])
log(f"=== X_tandon near-automorphisms (ov >= 300): {len(xt_syms)} found, top overlaps = {sorted(xt_syms.values(), reverse=True)[:15]} ===")
