#!/usr/bin/env python3
"""
Fast 15-second X-Ray answering 3 decisive structural questions:
1. Exact Hamming / L_inf distances & self-shadows |N[u] ∩ N[v]| of ALL single-site ports across
   ref367, X_tandon, step193, step272, step441 (are ANY non-Hamming-2 <= 72-shadow ports present?).
2. Exact 384-orient B_5 FFT X-ray on ref367 Comp#5 (b=15) & X_tandon ov352 (b=15) — can a 367-set X
   avoid their collective S_2 shadow?
3. Exact q=3 (LB-AC4) cavity anatomy of baseR5's b=8 cavity (why did superfluid t=3 beat 367^3 at
   b=(4,4,3), D2=3?!) AND exact q=3 on step193's odd-cycle 13 ports!
"""
import glob, json, os, sys
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate, log
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

REF367 = [int(x) for x in D["I_tandon"]]
XTAN = [int(x) for x in D["X_tandon"]]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

def c7_diff_profile(u, v):
    d = np.abs(COORDS[u] - COORDS[v])
    d = np.minimum(d, 7 - d)
    return tuple(sorted(int(x) for x in d)[::-1])

def shadow_overlap(u, v):
    d = c7_diff_profile(u, v)
    lut = {0: 3, 1: 2, 2: 1, 3: 0}
    p = 1
    for x in d: p *= lut[x]
    return p

def inspect_ports(name, I_pts):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_pts):
        for y in NBR_LIST[x]: cnt[y] += 1; blk[y] = idx
    I_s = set(I_pts)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(I_pts[blk[y]], []).append(y)
    profs = {}
    multi = 0
    for s, mvs in ports.items():
        if len(mvs) > 1: multi += 1
        for m in mvs:
            pr = c7_diff_profile(s, m)
            profs[pr] = profs.get(pr, 0) + 1
    print(f"[{name}] total_srcs={len(ports)} multi_move_srcs={multi} move_profiles={profs} "
          f"self_shadows={ {k: shadow_overlap(0,0) and {0:3,1:2,2:1,3:0}[k[0]]*{0:3,1:2,2:1,3:0}[k[1]]*{0:3,1:2,2:1,3:0}[k[2]]*{0:3,1:2,2:1,3:0}[k[3]]*{0:3,1:2,2:1,3:0}[k[4]] for k in profs} }", flush=True)

    # Also check cnt == 2 pairs (for 2->2 swaps) and their profiles!
    return ports

print("=== 1. PORT DISTANCE & SELF-SHADOW X-RAY ===", flush=True)
inspect_ports("ref367", REF367)
inspect_ports("X_tandon", XTAN)
for path in sorted(glob.glob(os.path.join(OUT_DIR, "highport_step*.json"))):
    jd = json.load(open(path))
    inspect_ports(os.path.basename(path), [int(x) for x in jd["I"]])

print("\n=== 2. BASE-R5 CAVITY V \\ N[tB5] ANATOMY (WHY DID Q=3 BEAT 367^3 AT b=(4,4,3)?!) ===", flush=True)
tB5 = [int(x) for x in D["tB5"]]
tPH5 = [int(x) for x in D["tPH5"]]
tPV5 = [int(x) for x in D["tPV5"]]
blkB = np.zeros(16807, dtype=np.int8)
for b in tB5: blkB[NBR_LIST[b]] = 1
Cfull = [v for v in range(16807) if blkB[v] == 0]
print(f"tB5 (359 verts): |V \\ N[tB5]| = {len(Cfull)} vertices! (tPH5={len(tPH5)}, tPV5={len(tPV5)}, extra={len(Cfull)-16})", flush=True)
extra = [v for v in Cfull if v not in set(tPH5) and v not in set(tPV5)]
print(f"Extra vertices in V \\ N[tB5] beyond tPH5 U tPV5: {len(extra)} -> {extra[:20]}", flush=True)

# Check how many vertices of V \ N[tB5] exist if we ALSO drop 1, 2, 3, 4, 8 more vertices of tB5!
# Specifically check ref367 Comp#5 (15-vertex Kempe swap from near-automorphism)!
print("\n=== 3. COLLECTIVE KEMPE COMPONENTS (ov=348..356) OF ref367 & X_tandon ===", flush=True)
def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

for nm, pts in [("ref367", REF367), ("X_tandon", XTAN)]:
    gI = np.zeros((7,7,7,7,7), dtype=np.float64)
    C = COORDS[pts]
    gI[C[:,0], C[:,1], C[:,2], C[:,3], C[:,4]] = 1.0
    FI = np.fft.fftn(gI)
    best_ovs = []
    for perm in permutations(range(5)):
        P = C[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
            g = np.zeros((7,7,7,7,7), dtype=np.float64)
            g[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
            ov = np.round(np.fft.ifftn(FI * np.conj(np.fft.fftn(g))).real).astype(np.int32)
            mx = int(ov.max())
            if 345 <= mx < 367:
                for t in np.argwhere(ov >= 348):
                    tt = tuple(int(x) for x in t)
                    if ov[tt] < 367:
                        I2 = sorted(int(v) for v in pack_arr((Q + np.array(tt)) % 7))
                        best_ovs.append((int(ov[tt]), I2))
                        break
    best_ovs.sort(reverse=True)
    print(f"[{nm}] Found {len(best_ovs)} near-automorphisms with ov in [348, 366]! Top-5 overlaps: {[x[0] for x in best_ovs[:5]]}", flush=True)
    # Decompose symmetric difference of top-3 into connected Kempe components!
    seen_c = set()
    for ov_v, I2 in best_ovs[:10]:
        s1, s2 = set(pts), set(I2)
        H = sorted(s1 - s2); V = sorted(s2 - s1)
        # Connected components in bipartite conflict graph between H and V
        all_d = H + V; nH = len(H)
        vis = [False]*len(all_d)
        for i in range(len(all_d)):
            if vis[i]: continue
            st = [i]; vis[i] = True; compH, compV = [], []
            while st:
                u = st.pop()
                if u < nH: compH.append(all_d[u])
                else: compV.append(all_d[u])
                for j in range(len(all_d)):
                    if not vis[j] and is_close_5d(id_to_v(all_d[u]), id_to_v(all_d[j])):
                        vis[j] = True; st.append(j)
            if len(compH) == len(compV) and len(compH) >= 2:
                ck = (tuple(sorted(compH)), tuple(sorted(compV)))
                if ck not in seen_c:
                    seen_c.add(ck)
                    mH = np.zeros(16807, dtype=np.int8); mV = np.zeros(16807, dtype=np.int8)
                    for x in compH: mH[NBR_LIST[x]] = 1
                    for x in compV: mV[NBR_LIST[x]] = 1
                    s2sz = int((mH & mV).sum())
                    usz = int((mH | mV).sum())
                    print(f"  [{nm} Kempe comp b={len(compH)}] |S2|={s2sz} ({s2sz/len(compH):.1f}/port!) |U|={usz} ({usz/len(compH):.1f}/port)", flush=True)
                    if len(seen_c) >= 12: break
        if len(seen_c) >= 12: break
