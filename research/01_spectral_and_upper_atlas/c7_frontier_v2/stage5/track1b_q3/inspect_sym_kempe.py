#!/usr/bin/env python3
"""
Fast forensic X-ray of:
1. Whether X_tandon is isomorphic to ref367 (and what its symmetries/soft spots are!)
2. All 10 nontrivial near-automorphisms of ref367 (Sym#0..Sym#9) and ALL their
   Kempe components -> generating a HUGE family of EXACT 367-vertex independent sets
   at b = 1..30 from ref367, AND checking q=2 (LB-S3-1 + BPZ S3b!) & q=3 (LB-AC4)!
"""
import json, math, os, sys, time
from itertools import permutations, product
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d, hamming_c7,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate, verify_indep_5d, log, WAVE25_RATE
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

ref = D["I_tandon"]
X_tan = D["X_tandon"]

# Precompute coords
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
REF_C = COORDS[ref]
XTAN_C = COORDS[X_tan]

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

def canonical_shift_set(pts_c):
    s = (pts_c.sum(axis=0) % 7)
    sh = (s * 5) % 7  # 367^-1 mod 7 = 5
    shifted = (pts_c - sh) % 7
    return tuple(sorted(pack_arr(shifted).tolist()))

# Check if X_tandon is in the D_7 wr S_5 orbit of ref367!
canon_X = canonical_shift_set(XTAN_C)
found_iso = False
for perm in permutations(range(5)):
    P = REF_C[:, perm]
    for sm in range(32):
        Q = P.copy()
        for d in range(5):
            if (sm >> d) & 1:
                Q[:, d] = (7 - Q[:, d]) % 7
        if canonical_shift_set(Q) == canon_X:
            found_iso = True
            log(f"  X_tandon IS in D_7 wr S_5 orbit of ref367! perm={perm}, sign_mask={sm}")
            break
    if found_iso:
        break
if not found_iso:
    log("  WHOA! X_tandon is NOT in the D_7 wr S_5 orbit of ref367! It is a DISTINCT 367-set!!")

# Check X_tandon covering multiplicity & private ports!
cnt_x = [0]*16807
for x in X_tan:
    for y in closed_nbrs_5d(x):
        cnt_x[y] += 1
priv_x = sum(1 for x in X_tan if any(y != x and cnt_x[y] == 1 for y in closed_nbrs_5d(x)))
hist_x = {}
for c in cnt_x: hist_x[c] = hist_x.get(c, 0) + 1
log(f"  X_tandon covering hist: {sorted(hist_x.items())}, single-site private moves={priv_x}")

# Find all near-automorphisms of ref367 with overlap >= 300 (using numpy fast convolution)
ref_set = set(ref)
in_ref = np.zeros(16807, dtype=np.int8)
in_ref[ref] = 1

# Fast FFT-based or direct shift overlap for all 3840 signed perms!
# Even faster: FFT on (7,7,7,7,7) grid takes 0.3ms per perm? Wait: 3840 * 0.3ms = 1.1s!
F_ref = np.fft.fftn(in_ref.reshape(7,7,7,7,7))
near_syms = []
for perm in permutations(range(5)):
    P = REF_C[:, perm]
    for sm in range(32):
        Q = P.copy()
        for d in range(5):
            if (sm >> d) & 1:
                Q[:, d] = (7 - Q[:, d]) % 7
        grid = np.zeros((7,7,7,7,7), dtype=np.float64)
        grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
        # overlap(t) = sum_q in_ref[q + t] = IFFT(F_ref * conj(F_Q))
        ov = np.round(np.fft.ifftn(F_ref * np.conj(np.fft.fftn(grid))).real).astype(np.int32)
        hi = np.argwhere((ov >= 300) & (ov < 367))
        for t in hi:
            pts = sorted(pack_arr((Q + t) % 7).tolist())
            near_syms.append((int(ov[tuple(t)]), perm, sm, tuple(int(x) for x in t), pts))

# Deduplicate by actual vertex set!
seen_sets = {}
for ov, perm, sm, t, pts in sorted(near_syms, reverse=True):
    key = tuple(pts)
    if key not in seen_sets:
        seen_sets[key] = (ov, perm, sm, t, pts)

log(f"=== Found {len(seen_sets)} DISTINCT near-automorphisms of ref367 with overlap >= 300 ===")
all_kempe_comps = [] # list of (H_tuple, V_tuple) independent Kempe swaps on ref367!
seen_comps = set()

for idx, (key, (ov, perm, sm, t, I1)) in enumerate(seen_sets.items()):
    s1 = set(I1)
    P0 = sorted(ref_set - s1)
    P1 = sorted(s1 - ref_set)
    # Find Kempe connected components of bipartite graph G[P0 U P1]
    n = len(P0)
    vis = [False]*(2*n)
    comps = []
    for s in range(2*n):
        if vis[s]: continue
        st = [s]; vis[s] = True
        c0, c1 = [], []
        while st:
            x = st.pop()
            if x < n:
                c0.append(P0[x])
                for y in range(n):
                    if not vis[n+y] and is_close_5d(id_to_v(P0[x]), id_to_v(P1[y])):
                        vis[n+y] = True; st.append(n+y)
            else:
                c1.append(P1[x-n])
                for y in range(n):
                    if not vis[y] and is_close_5d(id_to_v(P1[x-n]), id_to_v(P0[y])):
                        vis[y] = True; st.append(y)
        c0.sort(); c1.sort()
        comps.append((tuple(c0), tuple(c1)))
        if (tuple(c0), tuple(c1)) not in seen_comps:
            seen_comps.add((tuple(c0), tuple(c1)))
            all_kempe_comps.append((tuple(c0), tuple(c1)))
    comp_sizes = [(len(a), len(b)) for a, b in comps]
    # Also compute Hamming distances of each component!
    log(f"  NearSym#{idx}: ov={ov} (b={n}), perm={perm}, sm={sm}, t={t}, Kempe comps={comp_sizes}")

log(f"=== Total DISTINCT Kempe swap components discovered on ref367: {len(all_kempe_comps)} ===")
for i, (c0, c1) in enumerate(all_kempe_comps):
    # Compute overlap size |N[c0] ∩ N[c1]|!
    m0 = set()
    for v in c0: m0.update(closed_nbrs_5d(v))
    m1 = set()
    for v in c1: m1.update(closed_nbrs_5d(v))
    ov_sz = len(m0 & m1)
    # Check how many vertices of X_tandon hit N[c0] ∩ N[c1]
    hit_xtan = sum(1 for x in X_tan if x in (m0 & m1))
    # Check if c0, c1 are single-site Hamming-2 moves from baseR5!
    in_S5 = sum(1 for v in c0 if v in set(D["tS5"]))
    log(f"  Comp#{i}: size=({len(c0)},{len(c1)}), |N[H]∩N[V]|={ov_sz} ({ov_sz/len(c0):.1f}/pt), "
        f"hits_X_tan={hit_xtan}, in_tS5={in_S5}")

# WAIT A SECOND! Check PAIRWISE COMPATIBILITY of ALL these Kempe components!
# Two components (H_a, V_a) and (H_b, V_b) can be combined into a larger collective port (H_a U H_b, V_a U V_b)
# whenever H_a ∩ H_b = empty AND Sep(V_a, V_b) (AND Sep(H_a, V_b), Sep(H_b, V_a) -> wait: we only need
# I0 = B U H, I1 = B U V to BOTH be independent sets! Since H_a, H_b are subsets of ref367, H_a U H_b is ALWAYS
# independent! And V_a U V_b is independent iff Sep(V_a, V_b) AND Sep(V_a, B) which holds iff V_a doesn't conflict
# with any remaining vertex of ref367 \ (H_a U H_b), which ALREADY holds since V_a only conflicts with H_a!)
# WAIT A SECOND!! CHECK THAT!!
# If H_a ∩ H_b = empty and Sep(V_a, V_b), then flipping BOTH a and b gives a VALID 367-vertex independent set!
# Even MORE: if we include ALL 8 single-site moves of baseR5 as 8 individual size-(1,1) components, let's add them!
S5 = D["tS5"]; PH5 = D["tPH5"]; PV5 = D["tPV5"]
# Match each s in S5 to its unique alternative p in (PH5 U PV5) \ {s}
for s in S5:
    alt = [p for p in set(PH5) | set(PV5) if p != s and is_close_5d(id_to_v(s), id_to_v(p))]
    for p in alt:
        k = ((s,), (p,))
        if k not in seen_comps:
            seen_comps.add(k)
            all_kempe_comps.append(k)

log(f"=== Total Kempe components including baseR5's 8 single-site ports: {len(all_kempe_comps)} ===")
for i, (c0, c1) in enumerate(all_kempe_comps):
    m0 = set(); m1 = set()
    for v in c0: m0.update(closed_nbrs_5d(v))
    for v in c1: m1.update(closed_nbrs_5d(v))
    log(f"  AllComp#{i}: size={len(c0)}, |N[H]∩N[V]|={len(m0 & m1)}")
