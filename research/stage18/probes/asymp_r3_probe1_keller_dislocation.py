"""
Stage 18 Mind 2 Round 3 Probe 1 (Task 2A — Corridor 2):
1. Construct & test O(1)-coordinate-tied super-dense lattices & exact Keller-Mackey
   piecewise-modular sawtooth / coset-shift dislocations in (R/7Z)^d (d = 3..7).
2. Verify Theorem 3C (Generalized k-Coordinate Sawtooth Threshold: sum 2*eps/(eta_j + 2*eps) >= 1)
   and explicitly test rescuing M0 = 33 (d=3, where 0 lattices exist!), M0 = 108 (d=4),
   and M0 = 367 / 1110+ (d=5, 6) via continuous non-subgroup coset shifts!
3. Compute Mind 4's exact Goldilocks Soliton-Foam diagnostics (v_edges/rand, giant void %,
   slit twins +-3 e_j, 3-occ 1D lines, Keller twins +-2 e_j) on continuous lattices vs.
   coset-shifted non-lattice packings vs. optimal C_7^d packings.
4. Measure the Secondary-Collision Cascade (near-miss vectors in [2, 2+2*eps)) across d=3..9.
"""
import math
import time
import numpy as np
from scipy.optimize import minimize
from itertools import product

rng = np.random.default_rng(1831)

def torus_linf_matrix(pts):
    """Exact pairwise L_inf distance matrix on (R/7Z)^d."""
    diff = pts[:, None, :] - pts[None, :, :]
    diff -= 7.0 * np.round(diff / 7.0)
    adiff = np.abs(diff)
    linf = np.max(adiff, axis=2)
    np.fill_diagonal(linf, 7.0)
    return linf

def floor_and_verify_c7(pts):
    """Map continuous open-2 packing in (R/7Z)^d to Z_7^d via floor mod 7 and verify 0 edges."""
    X = np.floor(pts % 7.0).astype(np.int64) % 7
    M, d = X.shape
    diff = X[:, None, :] - X[None, :, :]
    diff = np.abs((diff + 3) % 7 - 3)
    linf = np.max(diff, axis=2)
    np.fill_diagonal(linf, 7)
    edges = int(np.sum(linf <= 1)) // 2
    # Also check unique rows
    uniq = len({tuple(r) for r in X.tolist()})
    return X, edges, uniq

def soliton_foam_diagnostics(X_int):
    """
    Compute Mind 4's exact Goldilocks Soliton-Foam order parameters on an independent set X_int in Z_7^d:
      - |V(S)| = #{z in Z_7^d : (z + {0,1}^d) cap S = empty}
      - void edge clustering ratio v_edges / rand
      - giant void component fraction (L1-connected in V(S))
      - Keller twins (+-2 e_j per pt), slit twins (+-3 e_j total), 1D lines with occ >= 3
    """
    M, d = X_int.shape
    N = 7 ** d
    # Encode vertices as base-7 ints
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    occ = np.zeros(N, dtype=bool)
    idx_S = X_int @ pows
    occ[idx_S] = True

    # Void set V(S): z is in V iff none of z + {0,1}^d is in S
    # Equivalently, mark every z = s - u (mod 7) for s in S, u in {0,1}^d as covered!
    cov = np.zeros(N, dtype=bool)
    offsets = np.array(list(product([0, 1], repeat=d)), dtype=np.int64)
    for s in X_int:
        zs = (s[None, :] - offsets) % 7
        cov[zs @ pows] = True
    void_mask = ~cov
    nV = int(np.sum(void_mask))
    pV = nV / float(N)

    # Count void edges along +-e_j (in Z_7^d)
    void_idx = np.where(void_mask)[0]
    # Decode void coords
    v_coords = np.zeros((nV, d), dtype=np.int64)
    tmp = void_idx.copy()
    for j in range(d - 1, -1, -1):
        v_coords[:, j] = tmp % 7
        tmp //= 7

    v_edges = 0
    adj_v = {int(u): [] for u in void_idx}
    for j in range(d):
        shifted = v_coords.copy()
        shifted[:, j] = (shifted[:, j] + 1) % 7
        nbr_idx = shifted @ pows
        in_v = void_mask[nbr_idx]
        v_edges += int(np.sum(in_v))
        # Build undirected adjacency for giant component
        us = void_idx[in_v]
        vs = nbr_idx[in_v]
        for u, v in zip(us.tolist(), vs.tolist()):
            adj_v[u].append(v)
            adj_v[v].append(u)
    expected_rand_edges = d * N * (pV ** 2)
    v_ratio = v_edges / expected_rand_edges if expected_rand_edges > 0 else 0.0

    # BFS connected components of V(S)
    visited = set()
    comp_sizes = []
    for u in void_idx.tolist():
        if u not in visited:
            q = [u]; visited.add(u); head = 0
            while head < len(q):
                cur = q[head]; head += 1
                for w in adj_v[cur]:
                    if w not in visited:
                        visited.add(w); q.append(w)
            comp_sizes.append(len(q))
    comp_sizes.sort(reverse=True)
    giant_frac = comp_sizes[0] / float(nV) if nV > 0 else 0.0

    # Keller twins (+-2 e_j), slit twins (+-3 e_j), and 1D line occupancy >= 3
    keller_pairs = 0
    slit_pairs = 0
    lines_occ3 = 0
    for j in range(d):
        # Check shifts +2 e_j and +3 e_j
        s2 = X_int.copy(); s2[:, j] = (s2[:, j] + 2) % 7
        keller_pairs += int(np.sum(occ[s2 @ pows]))
        s3 = X_int.copy(); s3[:, j] = (s3[:, j] + 3) % 7
        slit_pairs += int(np.sum(occ[s3 @ pows]))
        # Count 1D lines along axis j with >= 3 occupied vertices
        # Project out coordinate j
        other = np.delete(X_int, j, axis=1)
        pows_o = np.array([7 ** (d - 2 - r) for r in range(d - 1)], dtype=np.int64)
        line_ids = other @ pows_o
        _, counts = np.unique(line_ids, return_counts=True)
        lines_occ3 += int(np.sum(counts >= 3))

    return dict(M=M, d=d, nV=nV, v_ratio=v_ratio, n_comps=len(comp_sizes),
                giant_frac=giant_frac, keller_per_pt=2.0*keller_pairs/M,
                slit_pairs=slit_pairs, lines_occ3=lines_occ3)

print("=== 1. EXPLICIT RESCUE OF M0 = 33 (d=3, ZERO LATTICES!) VIA 2-COORD-TIED KELLER-MACKEY DISLOCATION ===")
# Find the BEST cyclic lattice of order M = 33 in T_7^3 maximizing the SECOND-LARGEST coordinate
# of all short vectors v in D(Lambda_0) (so every short vector has k >= 2 tied coordinates!).
M33 = 33
ns33 = np.arange(1, 17, dtype=np.int64)
best_tied33 = (0.0, None)
for a1 in range(1, 17):
    if math.gcd(a1, 33) not in (1, 3, 11):
        continue
    for a2 in range(a1, 17):
        for a3 in range(a2, 17):
            a = np.array([a1, a2, a3], dtype=np.int64)
            rem = (ns33[:, None] * a[None, :]) % M33
            dist = np.minimum(rem, M33 - rem) * (7.0 / M33)
            linf = np.max(dist, axis=1)
            bad = np.where(linf < 2.0 - 1e-9)[0]
            if len(bad) == 0:
                continue
            # Sort coords of each bad vector descending; check min of 2nd-largest coord!
            s_bad = np.sort(dist[bad], axis=1)[:, ::-1]
            min_2nd = float(np.min(s_bad[:, 1]))
            min_1st = float(np.min(s_bad[:, 0]))
            score = min_2nd + 0.01 * min_1st - 0.02 * len(bad)
            if score > best_tied33[0]:
                best_tied33 = (score, (a.tolist(), len(bad), min_1st, min_2nd, dist[bad]))

a33, nbad33, m1_33, m2_33, bad_vecs33 = best_tied33[1]
print(f"Best 2-coord-tied M=33 lattice in T_7^3: a={a33}, |D|/2={nbad33}, min_1st={m1_33:.4f}, min_2nd={m2_33:.4f}")
for bv in bad_vecs33:
    print(f"  short vector |v| = {np.round(bv, 4)} (gaps eta = {np.round(2.0 - bv, 4)})")

# Now try to DISLOCATE this M=33 lattice via (a) periodic sawtooth delta(n) (period q = 3, 11)
# AND (b) continuous non-subgroup shift delta(n) in R^3 (n = 0..32) using soft-L_inf relaxation!
pts33_base = ((np.arange(33)[:, None] * np.array(a33)[None, :]) % 33) * (7.0 / 33.0)

def continuous_dislocate(pts_init, n_steps=1200, lr=0.06, beta=16.0, jitter=0.05):
    X = (pts_init + rng.uniform(-jitter, jitter, size=pts_init.shape)) % 7.0
    M, d = X.shape
    V = np.zeros_like(X)
    best_nc = M * M; best_md = 0.0; best_X = X.copy()
    for step in range(n_steps):
        diff = X[:, None, :] - X[None, :, :]
        diff -= 7.0 * np.round(diff / 7.0)
        adiff = np.abs(diff)
        linf = np.max(adiff, axis=2)
        np.fill_diagonal(linf, 7.0)
        md = float(np.min(linf))
        mask = linf < 2.0
        nc = int(np.sum(mask)) // 2
        if nc < best_nc or (nc == best_nc and md > best_md):
            best_nc = nc; best_md = md; best_X = X.copy()
        if nc == 0:
            return best_X, 0, md, step
        ii, jj = np.where(np.triu(mask, k=1))
        d_ij = diff[ii, jj]; a_ij = adiff[ii, jj]; l_ij = linf[ii, jj]
        gap = 2.03 - l_ij
        w = np.exp(beta * (a_ij - l_ij[:, None]))
        w /= np.sum(w, axis=1, keepdims=True)
        f_ij = (gap[:, None] * w) * np.where(d_ij >= 0, 1.0, -1.0)
        G = np.zeros_like(X)
        np.add.at(G, ii, f_ij); np.add.at(G, jj, -f_ij)
        gnorm = float(np.max(np.abs(G)))
        V = 0.80 * V + (lr / max(0.5, gnorm)) * G
        if step % 150 == 149:
            V *= 0.3
        X = (X + V) % 7.0
    return best_X, best_nc, best_md, n_steps

# Test BOTH coset-shift (q=3 cosets of Z_11 inside Z_33!) AND full dislocation on M=33!
print("\nTesting Keller-Mackey Coset-Shift (3 shifted copies of Z_11) on d=3, M=33:")
# 3 cosets of 11-point sublattice! Wait: a sublattice of order 11 in T_7^3 has generator b = (b1,b2,b3)/11!
# Shift 3 copies by continuous real vectors s_0=(0,0,0), s_1, s_2 in [0, 7)^3!
# CHECK IF 3 SHIFTED COPIES OF AN 11-POINT LATTICE GIVE A ZERO-CONFLICT M=33 PACKING!!
best_coset33 = (999, None)
found_33_coset = None
# First find all valid order-11 cyclic lattices in T_7^3
ns11 = np.arange(1, 6)
valid_11 = []
for b1 in [1]:
    for b2 in range(1, 6):
        for b3 in range(b2, 6):
            rem = (ns11[:, None] * np.array([b1, b2, b3])[None, :]) % 11
            dist = np.minimum(rem, 11 - rem) * (7.0 / 11.0)
            if np.min(np.max(dist, axis=1)) >= 2.0 - 1e-9:
                valid_11.append([b1, b2, b3])
print(f"  Valid order-11 cyclic sublattices in T_7^3: {len(valid_11)} (e.g. {valid_11[:5]})")

# For each valid 11-sublattice L11, find maximal independent set of continuous shifts s in T_7^3!
# Actually test 3 shifted copies L11, L11 + s1, L11 + s2:
# s1 must avoid L11 + (-2, 2)^3, s2 must avoid (L11 union L11+s1) + (-2, 2)^3!
for b in valid_11:
    L11 = ((np.arange(11)[:, None] * np.array(b)[None, :]) % 11) * (7.0 / 11.0)
    # Sample 4000 candidate shifts in [0, 7)^3 and filter those with min L_inf dist to L11 >= 2.0!
    cands = rng.uniform(0.0, 7.0, size=(6000, 3))
    diff = cands[:, None, :] - L11[None, :, :]
    diff -= 7.0 * np.round(diff / 7.0)
    d_to_L = np.min(np.max(np.abs(diff), axis=2), axis=1)
    good = cands[d_to_L >= 2.0 - 1e-9]
    if len(good) >= 2:
        # Check if any pair (s1, s2) in good has min L_inf dist(s1 - s2, L11) >= 2.0!
        # Vectorize over up to 400 good shifts
        g_sub = good[:400]
        # Need s1 - s2 not in L11 + (-2,2)^3!
        for i in range(len(g_sub)):
            s1 = g_sub[i]
            # Check all j > i
            sdiff = g_sub[i+1:] - s1[None, :] # (K, 3)
            # Distance of each sdiff to L11
            dd = sdiff[:, None, :] - L11[None, :, :]
            dd -= 7.0 * np.round(dd / 7.0)
            md = np.min(np.max(np.abs(dd), axis=2), axis=1)
            ok_j = np.where(md >= 2.0 - 1e-9)[0]
            if len(ok_j) > 0:
                s2 = g_sub[i + 1 + int(ok_j[0])]
                pts33 = np.vstack([L11, (L11 + s1) % 7.0, (L11 + s2) % 7.0])
                lm = torus_linf_matrix(pts33)
                found_33_coset = (b, s1, s2, float(np.min(lm)), pts33)
                break
    if found_33_coset:
        break

if found_33_coset:
    b, s1, s2, md, pts33 = found_33_coset
    X33, e33, u33 = floor_and_verify_c7(pts33)
    diag33 = soliton_foam_diagnostics(X33)
    print(f"  EXACT COSET-SHIFT RESCUE OF M=33 (3 x L_11) FOUND! b={b}, min_linf={md:.4f}, C_7^3 edges={e33}, uniq={u33}")
    print(f"  Soliton-Foam of 3xL_11 (M=33): {diag33}")
else:
    print("  No 3-coset shift of L_11 found.")

# Compare with continuous lattice M=31 (a=[1,3,9]) Soliton-Foam!
pts31 = ((np.arange(31)[:, None] * np.array([1, 3, 9])[None, :]) % 31) * (7.0 / 31.0)
X31, e31, u31 = floor_and_verify_c7(pts31)
print(f"  Soliton-Foam of optimal 3D lattice L_31 (M=31, edges={e31}): {soliton_foam_diagnostics(X31)}")

# Also check if full continuous dislocation from 2-coord-tied M=33 lattice succeeds!
X33_rel, nc33, md33, st33 = continuous_dislocate(pts33_base, n_steps=1000, lr=0.08, jitter=0.15)
print(f"  Dislocation from 2-coord-tied M=33 lattice: confs={nc33}, min_linf={md33:.4f}, steps={st33}")

print("\n=== 2. SCALING CONTINUOUS COSET-SHIFT KELLER-MACKEY PACKINGS TO d = 4, 5, 6, 7 ===")
# Generalize the exact 3 x L_11 construction to d = 4, 5, 6, 7!
# Take a continuous cyclic lattice L_q of order q in T_7^d (with q = M / m, m in {3, 4, 5, 7, 11})
# and pack m continuous real shifted copies L_q + s_0, ..., L_q + s_{m-1} in T_7^d!
# Note: s_i - s_j must avoid the excluded set E(L_q) = L_q + (-2, 2)^d!
# THAT IS LITERALLY A CONTINUOUS NON-BRICK COSET-SHIFT PACKING IN (R/7Z)^d!
def test_coset_shift_packing(d, q, n_trials_L=40, n_cands=8000):
    """Find a valid order-q cyclic lattice L_q in T_7^d and pack maximal shifted copies L_q + s_r."""
    ns = np.arange(1, q // 2 + 1, dtype=np.int64)
    best_m = 0
    best_info = None
    for trial in range(n_trials_L):
        # Sample cyclic generator a in {1..q-1}^d with a[0] = 1
        a = rng.integers(1, q, size=d)
        a[0] = 1
        rem = (ns[:, None] * a[None, :]) % q
        dist = np.minimum(rem, q - rem) * (7.0 / q)
        if np.min(np.max(dist, axis=1)) < 2.0 - 1e-9:
            continue
        Lq = ((np.arange(q)[:, None] * a[None, :]) % q) * (7.0 / q)
        # Measure the FREE HOLE FRACTION vol(T_7^d \ (Lq + (-2,2)^d)) / 7^d by Monte Carlo!
        cands = rng.uniform(0.0, 7.0, size=(n_cands, d))
        # Batch distance check to keep memory small
        good_list = []
        bs = 1000
        for start in range(0, n_cands, bs):
            cb = cands[start:start+bs]
            diff = cb[:, None, :] - Lq[None, :, :]
            diff -= 7.0 * np.round(diff / 7.0)
            d_min = np.min(np.max(np.abs(diff), axis=2), axis=1)
            ok = cb[d_min >= 2.0 - 1e-9]
            if len(ok) > 0:
                good_list.append(ok)
        if not good_list:
            hole_frac = 0.0
            m_pack = 1
            shifts = [np.zeros(d)]
        else:
            good = np.vstack(good_list)
            hole_frac = len(good) / float(n_cands)
            # Greedy independent packing of shifts s_0=0, s_1, ... in `good`
            # where s_r - s_k avoids Lq + (-2,2)^d!
            shifts = [np.zeros(d)]
            for s in good[:1500]:
                # Check s against all existing shifts mod Lq
                ok_all = True
                for prev in shifts[1:]:
                    delta = (s - prev)[None, :] - Lq
                    delta -= 7.0 * np.round(delta / 7.0)
                    if np.min(np.max(np.abs(delta), axis=1)) < 2.0 - 1e-9:
                        ok_all = False
                        break
                if ok_all:
                    shifts.append(s)
            m_pack = len(shifts)
        M_tot = m_pack * q
        if M_tot > best_m:
            best_m = M_tot
            best_info = (a.tolist(), m_pack, hole_frac, Lq, shifts)
    return best_m, best_info

for d, q_list in [(3, [11, 13, 17]), (4, [27, 36, 43, 53]), (5, [73, 101, 121, 151]), (6, [251, 353, 503]), (7, [701, 1009])]:
    best_d = (0, None)
    for q in q_list:
        M_tot, info = test_coset_shift_packing(d, q, n_trials_L=30 if d <= 5 else 15, n_cands=5000 if d <= 5 else 2500)
        if M_tot > best_d[0]:
            best_d = (M_tot, (q, info))
    if best_d[1] is None:
        print(f"  d={d}: 0 valid random cyclic sublattices found in q={q_list} (coverage depth q*(4/7)^d >> 1!)")
        continue
    M_tot, (q, info) = best_d
    if info is not None:
        a, m_pack, hf, Lq, shifts = info
        rate = M_tot ** (1.0 / d)
        msg = f"  d={d}: best coset-shift M={m_pack}*{q}={M_tot:4d} (rate={rate:.5f}), free_hole_frac={hf:.4f}"
        if d <= 4:
            pts = np.vstack([(Lq + s) % 7.0 for s in shifts])
            Xi, ei, ui = floor_and_verify_c7(pts)
            sf = soliton_foam_diagnostics(Xi)
            msg += f" | edges={ei}, v_ratio={sf['v_ratio']:.3f}, giant={sf['giant_frac']:.3f}, slit={sf['slit_pairs']}, occ3={sf['lines_occ3']}"
        print(msg)

print("\n=== 3. SECONDARY-COLLISION CASCADE / FREE-HOLE COLLAPSE LAW (d = 3..10) ===")
# Quantify the exact high-d Free-Hole Volume Decay for ANY sublattice L_q of size q = R_sub^d:
# By Minkowski/volume inclusion, vol(L_q + (-2,2)^d) <= q * 4^d, while exact uncovered hole fraction
# on a typical L_q decays as exp(-q * (4/7)^d) -> 0 sharply as soon as q > (7/4)^d = 1.75^d!
# WAIT A SECOND!! CHECK THAT THRESHOLD!!
# If q > (7/4)^d = 1.75^d, a random shift s collides with L_q with expected overlaps q*(4/7)^d >> 1!
# So for m-coset shifting to have O(1) free holes, EITHER q <= 1.75^d (forcing m >= (3.26/1.75)^d = 1.86^d shifts!),
# OR the excluded cubes L_q + (-2,2)^d must MASSIVELY OVERLAP (factor >= (4*R_sub/7)^d = (1.86)^d overlap)!
for d in [3, 4, 5, 6, 7, 8, 9, 10]:
    # For M = 3.26^d split into m = 3 cosets of size q = 3.26^d / 3:
    q_sub = (3.26 ** d) / 3.0
    exp_cov = q_sub * ((4.0 / 7.0) ** d) # average coverage depth of (-2, 2)^d balls around L_q!
    print(f"  d={d:2d}: 3-coset sublattice q={q_sub:8.1f}, avg (-2,2)^d coverage depth = q*(4/7)^d = {exp_cov:9.2f}x (random hole prob ~ exp(-depth) = {math.exp(-min(exp_cov, 700)):.2e})")
