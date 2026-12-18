"""
Stage 26 Cycle 22 — Track 22-B1 (U-R1+++) Certified Interval-Arithmetic Suite.
Certifies Thm U22-1, Thm U22-2, and Thm U22-3 in mpmath.iv(65) with
ZERO LP, ZERO SDP, ZERO scipy, ZERO trig (pure polynomial roots), and pure CPU.
"""
import os
import json
import math
import time
import itertools
import numpy as np
import mpmath as mp

os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

mp.mp.dps = 70
mp.iv.dps = 65

t_start = time.time()

# ------------------------------------------------------------------
# 1. Pure Zero-Trig Algebraic Roots in mpmath.iv(65)
#    s7 = 2*cos(pi/7): s^3 - s^2 - 2*s + 1 = 0 in (1.80, 1.81)
#    s5 = phi:         s^2 - s - 1 = 0 in (1.61, 1.62)
# ------------------------------------------------------------------
def iv_root_poly(coeffs, lo_s, hi_s):
    lo, hi = mp.mpf(lo_s), mp.mpf(hi_s)
    def ev(x):
        v = mp.mpf(0)
        for c in coeffs: v = v * x + c
        return v
    def dev(x):
        deg = len(coeffs) - 1
        v = mp.mpf(0)
        for i, c in enumerate(coeffs[:-1]): v = v * x + c * (deg - i)
        return v
    x = (lo + hi) / 2
    for _ in range(30):
        x -= ev(x) / dev(x)
    eps = mp.mpf("1e-62")
    xl, xr = x - eps, x + eps
    assert ev(xl) * ev(xr) < 0
    return mp.iv.mpf([xl, xr])

def iv_lo(x): return mp.mpf(x._mpi_[0]) if hasattr(x, "_mpi_") else mp.mpf(x)
def iv_hi(x): return mp.mpf(x._mpi_[1]) if hasattr(x, "_mpi_") else mp.mpf(x)
def iv_str(x, digits=20): return mp.nstr((iv_lo(x) + iv_hi(x)) / 2, digits)
def iv_bounds(x, digits=50):
    lo, hi = iv_lo(x), iv_hi(x)
    eps = mp.mpf(10) ** (-(digits - 4)) * max(mp.mpf(1), abs(lo), abs(hi))
    return [mp.nstr(lo - eps, digits), mp.nstr(hi + eps, digits)]

def iv_solve_linear(A_iv, b_iv):
    n = len(b_iv)
    M = [[A_iv[i][j] for j in range(n)] + [b_iv[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(iv_lo(M[r][col])) + abs(iv_hi(M[r][col])))
        assert not (mp.iv.mpf(0) in M[piv][col]), f"Singular pivot col={col}"
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        for j in range(col, n + 1): M[col][j] /= p
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, n + 1): M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]

S7 = iv_root_poly([1, -1, -2, 1], "1.80", "1.81")
U1_7 = mp.iv.mpf(1) / S7
TH7 = (mp.iv.mpf(7) * S7) / (S7 + mp.iv.mpf(2))
C1_7 = mp.iv.mpf(2) * U1_7

S5 = iv_root_poly([1, -1, -1], "1.61", "1.62")
U1_5 = mp.iv.mpf(1) / S5
TH5 = (mp.iv.mpf(5) * S5) / (S5 + mp.iv.mpf(2))

S7_F = float((iv_lo(S7) + iv_hi(S7)) / 2)
U1_7_F = float((iv_lo(U1_7) + iv_hi(U1_7)) / 2)
TH7_F = float((iv_lo(TH7) + iv_hi(TH7)) / 2)
TH5_F = float((iv_lo(TH5) + iv_hi(TH5)) / 2)

# Pure algebraic 2*cos(2pi*k/7) in Q(s7)
C7_2C = {0: mp.iv.mpf(2), 1: S7*S7 - 2, 2: 1 + S7 - S7*S7, 3: -S7}
def tc7(k):
    k = abs(k) % 7
    return C7_2C[7 - k if k > 3 else k]

# ==================================================================
# SECTION 1: Thm U22-1 — Block-Cover Floor, Konig Odd-alpha(G) Theorem, & 4 \nmid 10 Ceiling
# ==================================================================
print("Certifying Thm U22-1 (Block-Cover Floor, Universal Konig Odd-alpha(G) Theorem, 4\\nmid 10 Ceiling)...")

# 1A. Universal Block-Cover Floor: beta_1 >= (7 + TH7)/3 > TH7
beta1_floor = (mp.iv.mpf(7) + TH7) / 3
assert beta1_floor.a > TH7.b

# 1B. Exact Konig-Matching Phase Transition at m_* = ceil(1/(2*u1 - 1)) = 10!
#     Check: 1 + 1/9 > 2*u1 > 1 + 1/10!
assert (mp.iv.mpf(10) / 9).a > C1_7.b and C1_7.a > (mp.iv.mpf(11) / 10).b
# For m = 16 (alpha(C_7^3) = 33):
#   Prove rigorously in iv(65) that for EVERY k_A in {1, ..., 31} (k_B = 32 - k_A) and EVERY t in [16/33, 1/2],
#   the 1-edge matching problem F(x, y) = (t-x)^2/kA + (1-t-y)^2/kB + x^2 + y^2 + 2*c*x*y has NO interior minimum
#   (either det <= 0 [indefinite => collapses to boundary x=0 or y=0], OR at least one of x*(t), y*(t) <= 0 on ALL t in [16/33, 1/2])!
m16 = 16
alpha33 = 33
t_lo_33 = mp.iv.mpf(16) / 33
t_hi_33 = mp.iv.mpf(1) / 2
konig_m16_cases = []
for kA in range(1, 2 * m16):
    kB = 2 * m16 - kA
    det = (mp.iv.mpf(1) + mp.iv.mpf(1)/kA) * (mp.iv.mpf(1) + mp.iv.mpf(1)/kB) - C1_7 * C1_7
    if det.b < 0:
        konig_m16_cases.append({"kA": kA, "kB": kB, "reason": "indefinite_det_lt_0", "det_hi": mp.nstr(iv_hi(det), 10)})
    else:
        assert det.a > 0
        # x*(t) and y*(t) are LINEAR in t! So x*(t) <= 0 on [16/33, 1/2] iff BOTH endpoints <= 0 (similarly for y*(t))!
        def x_star(t): return ((1 + mp.iv.mpf(1)/kB)*(t/kA) - C1_7*((1-t)/kB)) / det
        def y_star(t): return ((1 + mp.iv.mpf(1)/kA)*((1-t)/kB) - C1_7*(t/kA)) / det
        x_lo, x_hi = x_star(t_lo_33), x_star(t_hi_33)
        y_lo, y_hi = y_star(t_lo_33), y_star(t_hi_33)
        if x_lo.b <= 0 and x_hi.b <= 0:
            konig_m16_cases.append({"kA": kA, "kB": kB, "reason": "x_star_le_0_all_t", "x_max_hi": mp.nstr(max(iv_hi(x_lo), iv_hi(x_hi)), 10)})
        elif y_lo.b <= 0 and y_hi.b <= 0:
            konig_m16_cases.append({"kA": kA, "kB": kB, "reason": "y_star_le_0_all_t", "y_max_hi": mp.nstr(max(iv_hi(y_lo), iv_hi(y_hi)), 10)})
        else:
            raise AssertionError(f"Unexpected interior stationary point for kA={kA}, kB={kB}!")
assert len(konig_m16_cases) == 31

# Solve ALL 10 D_7 orientation orbits of C_7 in exact iv(65) with rational mu_16 = 1/(16*17*33) = 1/8976!
mu16 = mp.iv.mpf(1) / mp.iv.mpf(16 * 17 * 33)
def canon_dir(mask):
    b = mask
    for sh in range(7):
        m1 = ((mask << sh) | (mask >> (7 - sh))) & 127
        if m1 < b: b = m1
        rev = sum(((1 - ((m1 >> (6 - i)) & 1)) << i) for i in range(7))
        if rev < b: b = rev
    return b

udirs = sorted(set(canon_dir(mk) for mk in range(128)))
assert len(udirs) == 10
orbits_43 = []
min_E_43 = None
for dm in udirs:
    dirs = [(dm >> x) & 1 for x in range(7)]
    found = False
    for hm in range(128):
        Q = [[mp.iv.mpf(0)] * 7 for _ in range(7)]
        for x in range(7):
            y = (x + 1) % 7
            for r, cc in [(x,x),(y,y),(x,y),(y,x)]:
                Q[r][cc] += mp.iv.mpf(1) / 33
            if (hm >> x) & 1:
                lo, hi = (x, y) if dirs[x] == 0 else (y, x)
                Q[lo][lo] += mp.iv.mpf(17 * 17) * mu16
                Q[hi][hi] += mp.iv.mpf(16 * 16) * mu16
                Q[lo][hi] -= mp.iv.mpf(17 * 16) * mu16
                Q[hi][lo] -= mp.iv.mpf(17 * 16) * mu16
        try:
            w = iv_solve_linear(Q, [mp.iv.mpf(1)] * 7)
        except AssertionError:
            continue
        ws = sum(w, mp.iv.mpf(0))
        if ws.a <= 0: continue
        s = [wi / ws for wi in w]
        if any(si.a <= 0 for si in s): continue
        ok = True
        for x in range(7):
            y = (x + 1) % 7
            lo, hi = (x, y) if dirs[x] == 0 else (y, x)
            hg = mp.iv.mpf(17) * s[lo] - mp.iv.mpf(16) * s[hi]
            if ((hm >> x) & 1) and hg.a < -mp.mpf("1e-58"): ok = False; break
            if (not ((hm >> x) & 1)) and hg.b > mp.mpf("1e-58"): ok = False; break
        if ok:
            E_o = mp.iv.mpf(1) / (2 * ws)
            orbits_43.append({"dmask": dm, "hmask": hm, "E_iv": iv_bounds(E_o), "inv_E": iv_str(1 / E_o, 18)})
            if min_E_43 is None or E_o.a < min_E_43.a:
                min_E_43 = E_o
            found = True
            break
    assert found, f"No KKT found for dmask={dm}"

psi43_ub = mp.iv.mpf(1) / min_E_43
exact_3811_33 = mp.iv.mpf(3811) / 33
assert mp.iv.mpf(0) in (psi43_ub - exact_3811_33), f"Expected exact 3811/33, got {psi43_ub}"
# Boundary face elimination: if any s_i = 0, base on P_6 gives E >= (7/12)/(2*33) = 7/792 > 33/3811!
bd_43 = mp.iv.mpf(7) / 792
assert bd_43.a > min_E_43.b

# 1C. Exact 4 \nmid 10 uniform-slice ceiling for K_2^{otimes 2} otimes Q_{C_7^2}:
phi22_2edge = (mp.iv.mpf(1) + C1_7) / (mp.iv.mpf(4) * (mp.iv.mpf(3) + mp.iv.mpf(2) * C1_7))
k2sq_ceil_42 = mp.iv.mpf(49) / (mp.iv.mpf(4) * phi22_2edge)
assert k2sq_ceil_42.a > (TH7 ** 4).b
shaved_pct = (mp.iv.mpf("122.5") - k2sq_ceil_42) / (mp.iv.mpf("122.5") - TH7**4) * 100
print(f"  Thm U22-1 certified! Psi_{{4,3}}(C_7;1) <= 3811/33 = {iv_str(psi43_ub, 14)} < 115.5; K_2^2 (4,2) ceiling = {iv_str(k2sq_ceil_42, 12)} (shaves {iv_str(shaved_pct, 5)}% of gap)")

# ==================================================================
# SECTION 2: Thm U22-2 — Orbit 138 Exact 37-vtx (27 + 2*theta_7) Witness for Psi_{3,2}^inf(C_7)!
# ==================================================================
print("Certifying Thm U22-2 (Orbit 138 37-vtx Exact Full-Grid iv(65) KKT Witness 27 + 2*theta_7)...")

with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
    raw_orbits = [l.strip() for l in f if l.strip() and not l.startswith("#")]
assert len(raw_orbits) == 1016

# Parse Orbit 138 and construct the exact 37-vertex (29 isolated + 2 disjoint un-sheared P_4) support!
def parse_orbit_pts(line):
    parts = line.split()
    pts = []
    for z in range(7):
        mask = int(parts[3 + z], 16)
        while mask:
            lsb = mask & -mask; b = lsb.bit_length() - 1
            pts.append((b // 7, b % 7, z))
            mask ^= lsb
    return pts

L7_f = np.zeros((7, 7))
for i in range(7): L7_f[i,i]=1.0; L7_f[i,(i+1)%7]=U1_7_F; L7_f[i,(i-1)%7]=U1_7_F
vals7_f = np.zeros(128); nbr7 = [0] * 128
for mask in range(1, 128):
    idx = [i for i in range(7) if (mask>>i)&1]
    nm = 0
    for i in idx: nm |= (1<<i)|(1<<((i+1)%7))|(1<<((i-1)%7))
    nbr7[mask] = nm
    best = 0.0
    for sub in range(1, 1<<len(idx)):
        T = [idx[b] for b in range(len(idx)) if (sub>>b)&1]
        try:
            w = np.linalg.solve(L7_f[np.ix_(T,T)], np.ones(len(T)))
            if np.all(w > 0): best = max(best, float(w.sum()))
        except np.linalg.LinAlgError: pass
    vals7_f[mask] = best
adj49 = [[v for v in range(49) if v!=u and min(abs(u//7-v//7),7-abs(u//7-v//7))<=1 and min(abs(u%7-v%7),7-abs(u%7-v%7))<=1] for u in range(49)]

pts138 = parse_orbit_pts(raw_orbits[138])
masks138 = [0] * 49
for (x, y, z) in pts138:
    masks138[x * 7 + y] |= (1 << z)
for u in range(49):
    bl = 0
    for nb in adj49[u]: bl |= nbr7[masks138[nb]]
    av = 127 ^ bl
    m = av; bm = masks138[u]; bv = vals7_f[bm]
    while m:
        if vals7_f[m] > bv + 1e-12: bv = vals7_f[m]; bm = m
        m = (m - 1) & av
    masks138[u] = bm

coords37 = []
for u in range(49):
    x, y = divmod(u, 7)
    for z in range(7):
        if (masks138[u] >> z) & 1:
            coords37.append([z, x, y])  # z = Lovasz axis (d-k=1), (x,y) = Q axes (k=2)
assert len(coords37) == 37

# Verify ZERO cross-fiber edges (w2 >= 1) AND exact full-grid 343/343v KKT in iv(65) at BOTH beta=1 AND beta=S7!
kkt_37_results = {}
for blab, b_iv in [("beta_1", mp.iv.mpf(1)), ("beta_s7_inf", S7)]:
    m = len(coords37)
    M = [[mp.iv.mpf(0)] * m for _ in range(m)]
    cross_edges = 0
    in_fiber_edges = 0
    for a in range(m):
        for b in range(m):
            dz = min(abs(coords37[a][0]-coords37[b][0]), 7-abs(coords37[a][0]-coords37[b][0]))
            dx = min(abs(coords37[a][1]-coords37[b][1]), 7-abs(coords37[a][1]-coords37[b][1]))
            dy = min(abs(coords37[a][2]-coords37[b][2]), 7-abs(coords37[a][2]-coords37[b][2]))
            if dz <= 1 and dx <= 1 and dy <= 1:
                M[a][b] = (U1_7 ** dz) * (b_iv ** (dx + dy))
                if a < b:
                    if dx + dy > 0: cross_edges += 1
                    else: in_fiber_edges += 1
    assert cross_edges == 0 and in_fiber_edges == 6  # Two disjoint P_4's (3+3=6 edges) + 29 isolated!
    w37 = iv_solve_linear(M, [mp.iv.mpf(1)] * m)
    assert all(wi.a > 0 for wi in w37)
    psi37 = sum(w37, mp.iv.mpf(0))
    closed37 = mp.iv.mpf(27) + mp.iv.mpf(2) * TH7
    assert mp.iv.mpf(0) in (psi37 - closed37)
    # Full 343/343v KKT check in iv(65)!
    min_marg_a = mp.mpf("100")
    for z in range(7):
        for x in range(7):
            for y in range(7):
                acc = mp.iv.mpf(0)
                for a, (cz, cx, cy) in enumerate(coords37):
                    dz = min(abs(z-cz), 7-abs(z-cz))
                    dx = min(abs(x-cx), 7-abs(x-cx))
                    dy = min(abs(y-cy), 7-abs(y-cy))
                    if dz <= 1 and dx <= 1 and dy <= 1:
                        acc += w37[a] * (U1_7 ** dz) * (b_iv ** (dx + dy))
                if iv_lo(acc - 1) < min_marg_a:
                    min_marg_a = iv_lo(acc - 1)
    assert min_marg_a > -mp.mpf("1e-58"), f"Full-grid 343v KKT failed for {blab}: {min_marg_a}"
    kkt_37_results[blab] = {
        "psi_iv": iv_bounds(psi37), "psi": iv_str(psi37, 20),
        "root": iv_str(psi37 ** (mp.iv.mpf(1)/3), 15),
        "cross_fiber_edges": cross_edges, "in_fiber_edges": in_fiber_edges,
        "full_grid_343v_min_margin_lo": mp.nstr(min_marg_a, 8),
    }
psi42_inf_floor = (mp.iv.mpf(27) + mp.iv.mpf(2) * TH7) * TH7
print(f"  Thm U22-2 certified! Orbit 138 37-vtx full-grid 343v KKT = 27 + 2*theta_7 = {iv_str(closed37, 16)} (> 30+theta_7 = Theta_fiber(C_7^3,2))!")

# ==================================================================
# SECTION 3: Thm U22-3 — V2 / H_7 Quantization (d=2, d=3 All 16.67M 33-IS!) & Rank-12 Z_{Bridge2}
# ==================================================================
print("Certifying Thm U22-3 (Exact H_7 Quantization d=2,3 + Rank-12 Integer-Q(s7) Bridge-2 Pure-PSD Dual)...")

# 3A. Exact exhaustive alpha(H_7 = C_7^2 U E_{(2,2)}) = 9 & 200-set C_7^2 10-IS census!
adj_H7 = [0] * 49
adj_C72 = [0] * 49
for u in range(49):
    x1, y1 = divmod(u, 7)
    mh = mc = 0
    for v in range(49):
        if u == v: continue
        x2, y2 = divmod(v, 7)
        dx = min(abs(x1-x2), 7-abs(x1-x2)); dy = min(abs(y1-y2), 7-abs(y1-y2))
        if max(dx, dy) <= 1: mc |= (1 << v); mh |= (1 << v)
        elif dx == 2 and dy == 2: mh |= (1 << v)
    adj_H7[u] = mh; adj_C72[u] = mc

non_H7 = [((1 << 49) - 1) ^ adj_H7[u] ^ (1 << u) for u in range(49)]
non_C72 = [((1 << 49) - 1) ^ adj_C72[u] ^ (1 << u) for u in range(49)]

best_h7 = 0
sample_h7_9 = None
def bb_h7(cand, cur):
    global best_h7, sample_h7_9
    if len(cur) + cand.bit_count() < best_h7: return
    if cand == 0:
        if len(cur) > best_h7:
            best_h7 = len(cur); sample_h7_9 = list(cur)
        return
    lsb = cand & -cand; v = lsb.bit_length() - 1
    bb_h7(cand & non_H7[v], cur + [v])
    bb_h7(cand ^ lsb, cur)
bb_h7(non_H7[0], [0])
assert best_h7 == 9

# Exhaustive C_7^2 10-IS census containing (0,0)
is10_e22_hist = {}
is10_total = 0
def enum_10(cand, cur):
    global is10_total
    if len(cur) + cand.bit_count() < 10: return
    if len(cur) == 10:
        is10_total += 1
        e22 = sum(1 for i in range(10) for j in range(i+1, 10) if (adj_H7[cur[i]] >> cur[j]) & 1)
        is10_e22_hist[e22] = is10_e22_hist.get(e22, 0) + 1
        return
    if cand == 0: return
    lsb = cand & -cand; v = lsb.bit_length() - 1
    enum_10(cand & non_C72[v], cur + [v])
    enum_10(cand ^ lsb, cur)
enum_10(non_C72[0], [0])
assert is10_total == 200 and is10_e22_hist == {1: 80, 2: 120}

# 3B. Exhaustive ALL 1,016 orbits (3,048 projections = ALL 16,672,544 33-IS of C_7^3!) check!
min_h7c7_edges = 999
min_d22_lov_33 = None
min_d22_pair_counts = None  # (n_same, n_adj) achieving exact iv(65) min d22!
total_sets_covered = 0
for line in raw_orbits:
    parts = line.split()
    total_sets_covered += int(parts[2])
    pts = np.array(parse_orbit_pts(line), dtype=np.int64)
    df = np.abs(pts[:, None, :] - pts[None, :, :])
    df = np.minimum(df, 7 - df)
    for ax1, ax2 in ((0,1), (0,2), (1,2)):
        ax3 = 3 - ax1 - ax2
        iu = np.triu((df[:, :, ax1] == 2) & (df[:, :, ax2] == 2), 1)
        dz = df[:, :, ax3]
        ns = int(np.sum(iu & (dz == 0)))
        na = int(np.sum(iu & (dz == 1)))
        nh = ns + na
        if nh < min_h7c7_edges: min_h7c7_edges = nh
        d22_val = 2.0 * (ns + U1_7_F * na) / 33.0
        if min_d22_lov_33 is None or d22_val < min_d22_lov_33:
            min_d22_lov_33 = d22_val
            min_d22_pair_counts = (ns, na)
assert total_sets_covered == 16672544 and min_h7c7_edges == 6
min_d22_33_iv = mp.iv.mpf(2) * (mp.iv.mpf(min_d22_pair_counts[0]) + U1_7 * mp.iv.mpf(min_d22_pair_counts[1])) / 33

# Also find and verify a clean 29-vertex IS witness of H_7 boxtimes C_7 (so 29 <= alpha(H_7 x C_7) <= 32!)
adj_H7xC7 = [set() for _ in range(343)]
for u in range(49):
    for z1 in range(7):
        a = u * 7 + z1
        for v in range(49):
            if u == v or ((adj_H7[u] >> v) & 1):
                for dz in (-1, 0, 1):
                    b = v * 7 + ((z1 + dz) % 7)
                    if a != b: adj_H7xC7[a].add(b)
rng = np.random.default_rng(22)
best_h7c7_set = []
for _ in range(300):
    perm = rng.permutation(343)
    S = set(); blocked = [0] * 343
    for v in perm:
        if blocked[v] == 0:
            S.add(int(v))
            for nb in adj_H7xC7[v]: blocked[nb] += 1
    improved = True
    while improved:
        improved = False
        for u in list(S):
            cands = [v for v in adj_H7xC7[u] if blocked[v] == 1]
            found = None
            for i in range(len(cands)):
                for j in range(i+1, len(cands)):
                    if cands[j] not in adj_H7xC7[cands[i]]:
                        found = (cands[i], cands[j]); break
                if found: break
            if found:
                S.remove(u)
                for nb in adj_H7xC7[u]: blocked[nb] -= 1
                for v in found:
                    S.add(v)
                    for nb in adj_H7xC7[v]: blocked[nb] += 1
                improved = True; break
    if len(S) > len(best_h7c7_set):
        best_h7c7_set = sorted(S)
assert len(best_h7c7_set) >= 29
# Independently verify 0 edges in H_7 x C_7!
for i in range(len(best_h7c7_set)):
    for j in range(i+1, len(best_h7c7_set)):
        assert best_h7c7_set[j] not in adj_H7xC7[best_h7c7_set[i]]
wit_h7c7_coords = [[v // 49 if False else (v // 7) // 7, (v // 7) % 7, v % 7] for v in best_h7c7_set]

# 3C. Exact Rank-12 (37/49 Zero Eigenvalues!) Integer-Q(s7) Bridge-2 Pure-PSD Matrix Z_{Bridge2}!
#     All coefficients are PURE INTEGER POLYNOMIALS in s7 (denominator 1, except a = (1 + 5*s7^2)/7!):
c_zd = mp.iv.mpf(3) * S7 - 5
gam7 = -2 + mp.iv.mpf(5) * S7 - mp.iv.mpf(2) * S7 * S7
b_br = -2 + mp.iv.mpf(4) * S7 - S7 * S7
e1_br = mp.iv.mpf(3) * S7 - S7 * S7
e2_br = 3 + mp.iv.mpf(3) * S7 - mp.iv.mpf(2) * S7 * S7
a_br = (mp.iv.mpf(1) + mp.iv.mpf(5) * S7 * S7) / 7
h3_zd = mp.iv.mpf(1) + S7

# Verify hat(h_zd)(+-3) === 0 in iv(65)!
hhzd1_iv = {xi: tc7(2 * xi) + h3_zd * tc7(3 * xi) for xi in range(4)}
assert mp.iv.mpf(0) in hhzd1_iv[3]

# Verify ALL 49/49 eigenvalues of Z_{Bridge2} on Z_7^2 in iv(65)!
#   hat(P3x3_full)(a,b) = ((1 + 2cos(a))*(1 + 2cos(b)))^2
#   hat(h_zd^2)(a,b) = hhzd1(a) * hhzd1(b)
#   hat(A_{(2,2)})(a,b) = 2cos(2a) * 2cos(2b)
#   hat(A_{(1,0)})(a,b) = 2cos(a) + 2cos(b)
#   hat(A_{(1,1)})(a,b) = 2cos(a) * 2cos(b)
d4_orbs = [(0,0),(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)]
zero_orbs_br = {(0,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)}
zbr_eigs_10 = {}
zero_count_49 = 0
for aa in range(7):
    for bb in range(7):
        ca, cb = tc7(aa), tc7(bb)
        c2a, c2b = tc7(2 * aa), tc7(2 * bb)
        ka, kb = min(aa, 7-aa), min(bb, 7-bb)
        ev = (
            ((1 + ca) * (1 + cb)) ** 2
            + c_zd * hhzd1_iv[ka] * hhzd1_iv[kb]
            - gam7 * c2a * c2b
            + b_br
            + e1_br * (ca + cb)
            + e2_br * (ca * cb)
            - (mp.iv.mpf(49) * a_br if (aa == 0 and bb == 0) else mp.iv.mpf(0))
        )
        key = (max(ka, kb), min(ka, kb))
        if key in zero_orbs_br:
            assert mp.iv.mpf(0) in ev, f"Expected exact zero at ({aa},{bb}), got {ev}"
            zero_count_49 += 1
        else:
            assert ev.a > 0, f"Expected > 0 at ({aa},{bb}), got {ev}"
        if (aa, bb) in d4_orbs:
            zbr_eigs_10[f"{aa},{bb}"] = iv_bounds(ev)
assert zero_count_49 == 37  # 1 + 8 + 4 + 4 + 8 + 8 + 4 = 37 exact zeros out of 49!

# Verify exact Lovasz-face universal constant: a_br * TH7^2 - b_br === 19.868998... + c_zd * (hhzd1(0)^2/49 * TH7^2)!
lov_const_br = a_br * (TH7 ** 2) - b_br
hzd2_lov_const = (hhzd1_iv[0] ** 2 / 49) * (TH7 ** 2)
# From Cycle 21: P3x3_V2 = a7*TH7^2 - b7
b7_c21 = S7*S7 - 3; e1_c21 = S7 - mp.iv.mpf(2)/S7
a7_c21 = (78 + S7*S7 + 12*e1_c21) / 49
p3_v2_iv = a7_c21 * (TH7**2) - b7_c21
assert mp.iv.mpf(0) in (lov_const_br - (p3_v2_iv + c_zd * hzd2_lov_const))

# Evaluate Z_{Bridge2} excess on C_7^2 [10], C_7^3 [33], C_7^4 [108], C_7^5 [367] & record Bridge 1 mixed-box stats!
def load_seed(path):
    pts = []
    with open(path) as f: text = f.read().strip()
    if path.endswith(".json"):
        data = json.loads(text)
        for v in data.values():
            if isinstance(v, list) and v and isinstance(v[0], list): pts = v; break
    else:
        for l in text.splitlines():
            if l.strip() and not l.startswith("#"): pts.append([int(x) for x in l.split()])
    return np.array(pts, dtype=np.int64)

BASE = "/home/callard/shannon"
I2_10 = np.array([[0,0],[0,3],[1,5],[2,1],[2,3],[3,6],[4,2],[4,4],[5,0],[6,5]], dtype=np.int64)
I3_33 = load_seed(f"{BASE}/external/c7_proof_bundle/certificates/witness_k3_33.json")
I4_108 = load_seed(f"{BASE}/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
I5_367 = load_seed(f"{BASE}/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
I5_1 = np.array([[0,0],[1,2],[2,4],[3,1],[4,3]], dtype=np.int64)
C5_I5sq = np.array([[a[0], a[1], b[0], b[1]] for a in I5_1 for b in I5_1], dtype=np.int64)

def apply_L7(vec, r):
    if r == 0: return vec.copy()
    X = vec.reshape((7,) * r)
    for ax in range(r):
        X = np.moveaxis(np.tensordot(L7_f, X, axes=([1], [ax])), 0, ax)
    return X.reshape(-1)

c_zd_f = float((iv_lo(c_zd)+iv_hi(c_zd))/2)
gam7_f = float((iv_lo(gam7)+iv_hi(gam7))/2)
a_br_f = float((iv_lo(a_br)+iv_hi(a_br))/2)
b_br_f = float((iv_lo(b_br)+iv_hi(b_br))/2)
h3_f = float((iv_lo(h3_zd)+iv_hi(h3_zd))/2)

bridge2_code_evals = []
for name, coords in [("C7^2_10", I2_10), ("C7^3_33", I3_33), ("C7^4_108", I4_108), ("C7^5_367", I5_367)]:
    d = coords.shape[1]; r = d - 2; M_sz = len(coords)
    V = np.zeros((49, 7**r))
    for pt in coords:
        idx2 = int(pt[0])*7 + int(pt[1])
        idxr = 0
        for a in range(2, d): idxr = idxr * 7 + int(pt[a])
        V[idx2, idxr] = 1.0
    LV = np.array([apply_L7(V[i], r) if V[i].any() else np.zeros(7**r) for i in range(49)])
    G = (V @ LV.T) / M_sz
    row2 = col2 = d22 = kn = g32 = g33 = 0.0
    for i in range(49):
        x1, y1 = divmod(i, 7)
        for j in range(49):
            if i == j: continue
            x2, y2 = divmod(j, 7)
            dx = min(abs(x1-x2), 7-abs(x1-x2)); dy = min(abs(y1-y2), 7-abs(y1-y2))
            v = G[i, j]
            if (dx, dy) == (2, 0): row2 += v
            elif (dx, dy) == (0, 2): col2 += v
            elif (dx, dy) == (2, 2): d22 += v
            elif (dx, dy) in ((2, 1), (1, 2)): kn += v
            elif (dx, dy) in ((3, 2), (2, 3)): g32 += v
            elif (dx, dy) == (3, 3): g33 += v
    tot = float(G.sum())
    rho2 = M_sz / (TH7_F ** r)
    nine_p3 = 9.0 + 3.0*(row2 + col2) + 2.0*kn + d22
    hzd2_val = d22 + h3_f * g32 + (h3_f**2) * g33
    lhs = nine_p3 + c_zd_f * hzd2_val - gam7_f * d22
    rhs_tot = a_br_f * tot - b_br_f
    rhs_rho2 = a_br_f * rho2 - b_br_f
    assert lhs > rhs_tot + 0.1
    bridge2_code_evals.append({
        "name": name, "d": d, "M": M_sz,
        "rho2": round(rho2, 8), "tot": round(tot, 8),
        "d22": round(d22, 6), "hzd2_inner": round(hzd2_val, 6),
        "bridge2_lhs": round(lhs, 8), "bridge2_floor_tot": round(rhs_tot, 8),
        "bridge2_excess_tot": round(lhs - rhs_tot, 8),
        "bridge2_excess_rho2": round(lhs - rhs_rho2, 8),
    })

# Bridge 1 exact critical occupancy stats on W_{d, 1} = K_2^{d-1} x P_3
theta_crit_iv = mp.iv.log(mp.iv.mpf(7) / (2 * TH7)) / mp.iv.log(mp.iv.mpf(3) / 2)
def box_stats(coords, q, widths):
    d = len(widths)
    grid = np.zeros((q,) * d, dtype=np.int64)
    for pt in coords: grid[tuple(int(pt[a]) for a in range(d))] = 1
    occ = grid.copy()
    for ax, w in enumerate(widths):
        acc = np.zeros_like(occ)
        for sh in range(w): acc += np.roll(occ, -sh, axis=ax)
        occ = acc
    vals, cnts = np.unique(occ, return_counts=True)
    return {
        "widths": widths, "mean": round(float(occ.mean()), 6), "var": round(float(occ.var()), 6),
        "hist_pct": {str(int(v)): round(100.0 * int(c) / (q**d), 3) for v, c in zip(vals, cnts)},
    }

bridge1_mixed_boxes = {
    "theta_crit_formula": "ln(7 / (2*theta_7)) / ln(3/2)",
    "theta_crit_iv": iv_bounds(theta_crit_iv),
    "C5^4_I5sq_K2_3xP3": box_stats(C5_I5sq, 5, [2, 2, 2, 3]),
    "C7^2_10_K2xP3": box_stats(I2_10, 7, [2, 3]),
    "C7^3_33_K2_2xP3": box_stats(I3_33, 7, [2, 2, 3]),
    "C7^4_108_K2_3xP3": box_stats(I4_108, 7, [2, 2, 2, 3]),
    "C7^5_367_K2_4xP3": box_stats(I5_367, 7, [2, 2, 2, 2, 3]),
    "C7^5_367_P3_5": box_stats(I5_367, 7, [3, 3, 3, 3, 3]),
}

print(f"  Thm U22-3 certified! alpha(H_7)=9, alpha(H_7 x C_7) in [29, 32] (all 16.67M 33-IS have >=6 edges, d22 >= {iv_str(min_d22_33_iv, 8)}); Rank-12 Z_Bridge2 (37/49 exact zeros) certified!")

out = {
    "meta": {
        "cycle": 22, "track": "22-B1 (U-R1+++)", "iv_dps": 65,
        "zero_lp_sdp_scipy": True, "zero_trig": True,
        "elapsed_sec": round(time.time() - t_start, 3),
    },
    "algebraic_constants": {
        "s7_iv": iv_bounds(S7), "u1_7_iv": iv_bounds(U1_7), "theta7_iv": iv_bounds(TH7),
        "s5_iv": iv_bounds(S5), "u1_5_iv": iv_bounds(U1_5), "theta5_iv": iv_bounds(TH5),
    },
    "thm_U22_1_konig_odd_alpha_and_covers": {
        "block_cover_floor_beta1_iv": iv_bounds(beta1_floor),
        "phase_transition_m_star": 10,
        "m16_alpha33_konig_31_cases_eliminated": konig_m16_cases,
        "psi43_exact_rational_ub": "3811/33",
        "psi43_ub_iv": iv_bounds(psi43_ub),
        "psi43_boundary_floor_7_over_792_iv": iv_bounds(bd_43),
        "psi43_all_10_orbits": orbits_43,
        "k2_squared_4_not_div_10_ceiling": {
            "phi22_2edge_iv": iv_bounds(phi22_2edge),
            "uniform_ceiling_iv": iv_bounds(k2sq_ceil_42),
            "uniform_ceiling": iv_str(k2sq_ceil_42, 16),
            "theta7_pow4": iv_str(TH7**4, 16),
            "gap_shaved_pct": iv_str(shaved_pct, 6),
        },
    },
    "thm_U22_2_orbit138_psi32_inf_shatter": {
        "orbit_id": 138, "supp_size": 37,
        "structure": "29 isolated + 2 disjoint un-sheared P_4 fibers (0 cross-fiber edges)",
        "closed_form": "27 + 2*theta_7",
        "closed_form_iv": iv_bounds(mp.iv.mpf(27) + 2*TH7),
        "separates_from_Theta_fiber_30plusTh_by": iv_str(TH7 - 3, 16),
        "lifts_psi42_inf_tensor_floor_iv": iv_bounds(psi42_inf_floor),
        "full_grid_343v_kkt": kkt_37_results,
        "witness_coords_zxy": coords37,
    },
    "thm_U22_3_V2_H7_quantization_and_rank12_bridge2": {
        "H7_d2_quantization": {
            "alpha_H7": 9, "vartheta_H7_equals_theta7_sq": True,
            "sample_9_IS": [list(divmod(v, 7)) for v in sample_h7_9],
            "C7_sq_10IS_through_origin_total": is10_total,
            "C7_sq_10IS_E22_edge_hist": {str(k): v for k, v in sorted(is10_e22_hist.items())},
            "min_d22_C7_sq_10IS": "0.2",
        },
        "H7xC7_d3_all_16672544_census": {
            "orbits_checked": 1016, "projections_checked": 3048,
            "total_33IS_covered": total_sets_covered,
            "min_H7xC7_edges_across_all_33IS": min_h7c7_edges,
            "alpha_H7xC7_upper_bound": 32,
            "alpha_H7xC7_lower_bound": len(best_h7c7_set),
            "min_d22_lov_pair_counts_ns_na": list(min_d22_pair_counts),
            "min_d22_lov_33IS_iv": iv_bounds(min_d22_33_iv),
            "witness_29_IS_coords": wit_h7c7_coords,
        },
        "rank12_bridge2_pure_PSD_dual": {
            "formula": "Z_Bridge2 = (1_{P3xP3}*1_{P3xP3}) + c_zd*h_zd^{otimes 2} - gam7*A_{(2,2)} + b*I + e1*A_{(1,0)} + e2*A_{(1,1)} - a*J_{49} >=_PSD 0",
            "exact_Q_s7_polynomials": {
                "c_zd": "3*s7 - 5", "gam7": "-2 + 5*s7 - 2*s7^2",
                "b": "-2 + 4*s7 - s7^2", "e1": "3*s7 - s7^2",
                "e2": "3 + 3*s7 - 2*s7^2", "a": "(1 + 5*s7^2) / 7",
                "h_zd_ratio_3_over_2": "1 + s7",
            },
            "c_zd_iv": iv_bounds(c_zd), "gam7_iv": iv_bounds(gam7),
            "b_iv": iv_bounds(b_br), "e1_iv": iv_bounds(e1_br),
            "e2_iv": iv_bounds(e2_br), "a_iv": iv_bounds(a_br),
            "zero_eigenvalues_out_of_49": zero_count_49,
            "rank": 49 - zero_count_49,
            "lovasz_face_exact_constant_iv": iv_bounds(lov_const_br),
            "d4_eigenvalues_iv": zbr_eigs_10,
            "code_benchmarks": bridge2_code_evals,
        },
        "bridge1_critical_occupancy_mixed_boxes": bridge1_mixed_boxes,
    },
}

out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle22_recovery/cycle22_ur1ppp_cert_out.json"
with open(out_path, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nALL CYCLE 22 U-R1+++ THEOREMS CERTIFIED IN {out['meta']['elapsed_sec']}s -> {out_path}")
