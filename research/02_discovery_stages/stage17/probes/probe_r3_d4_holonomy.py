import itertools, math, cmath, time
from collections import defaultdict, deque
import numpy as np

t0 = time.time()
print("=================================================================")
print("R3-B PROBE 4: C_7^4 [16]*7 (sixteen_adj), 2D Plaquette Holonomy, & WC1 K_3(J_t)")
print("=================================================================")

def c7_adj(u, v):
    d = abs(u - v)
    return min(d, 7 - d) <= 1

# 1. Fast randomized ILS to sample diverse M=33 and M=32 independent sets of C_7^3!
n3 = 343
coords3 = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
adj3 = [[] for _ in range(n3)]
for i in range(n3):
    x1, y1, z1 = coords3[i]
    for j in range(i + 1, n3):
        x2, y2, z2 = coords3[j]
        if c7_adj(x1, x2) and c7_adj(y1, y2) and c7_adj(z1, z2):
            adj3[i].append(j)
            adj3[j].append(i)

rng = np.random.default_rng(31415)
sets_33 = []
sets_32 = []
seen_33 = set()
seen_32 = set()

for trial in range(40):
    S = set()
    conf = [0] * n3
    order = list(range(n3))
    rng.shuffle(order)
    for v in order:
        if conf[v] == 0:
            S.add(v)
            for u in adj3[v]: conf[u] += 1
    for step in range(3000):
        free = [v for v in range(n3) if v not in S and conf[v] == 0]
        if free:
            v = free[int(rng.integers(len(free)))]
            S.add(v)
            for u in adj3[v]: conf[u] += 1
            if len(S) == 32:
                key = frozenset(S)
                if key not in seen_32 and len(sets_32) < 80:
                    seen_32.add(key); sets_32.append(sorted(S))
            if len(S) == 33:
                key = frozenset(S)
                if key not in seen_33:
                    seen_33.add(key); sets_33.append(sorted(S))
                break
            continue
        one_conf = [v for v in range(n3) if v not in S and conf[v] == 1]
        if not one_conf: break
        v = one_conf[int(rng.integers(len(one_conf)))]
        w = next(u for u in adj3[v] if u in S)
        S.remove(w)
        for u in adj3[w]: conf[u] -= 1
        S.add(v)
        for u in adj3[v]: conf[u] += 1
        if len(S) == 32:
            key = frozenset(S)
            if key not in seen_32 and len(sets_32) < 80:
                seen_32.add(key); sets_32.append(sorted(S))

# Also derive size-32 sets by deleting 1 vertex from size-33 sets!
for S33 in sets_33[:5]:
    for idx in range(0, 33, 5):
        sub = S33[:idx] + S33[idx+1:]
        key = frozenset(sub)
        if key not in seen_32:
            seen_32.add(key); sets_32.append(sub)

print(f"Sampled {len(sets_33)} distinct M=33 IS and {len(sets_32)} distinct M=32 IS of C_7^3 ({time.time()-t0:.1f}s)")

# Measure Fourier hyperuniformity of M=33 and M=32 IS in C_7^3 at low modes!
omega = cmath.exp(2j * math.pi / 7)
def low_mode_stats(sets, label):
    axis_amps = []
    min_nonzero_amps = []
    max_amps = []
    for S in sets:
        f = np.zeros((7, 7, 7))
        for v in S: f[coords3[v]] = 1.0
        fh = np.abs(np.fft.fftn(f))
        # Axis modes (1,0,0), (0,1,0), (0,0,1)
        ax_m = [fh[1,0,0], fh[0,1,0], fh[0,0,1]]
        axis_amps.append(min(ax_m))
        fh_no0 = fh.copy(); fh_no0[0,0,0] = 999.0
        min_nonzero_amps.append(np.min(fh_no0))
        fh_no0[0,0,0] = 0.0
        max_amps.append(np.max(fh_no0))
    print(f"  {label}: min_axis|F_J| avg={np.mean(axis_amps):.3f} (range [{np.min(axis_amps):.3f}, {np.max(axis_amps):.3f}]), "
          f"min_any|F_J| avg={np.mean(min_nonzero_amps):.3f}, max_Bragg|F_J| avg={np.mean(max_amps):.2f}")

low_mode_stats(sets_33, "C_7^3 M=33")
low_mode_stats(sets_32, "C_7^3 M=32")

# Test 16+16=32 splits (sixteen_adj edges!) for antipodal phase locking vs random splits!
print("\n=== Testing sixteen_adj (16+16=32) Phase-Locking & Local Neighborhood Connectivity ===")
# Take a size-32 set J, find its tightest hyperuniform mode xi*, and check:
# (a) random 16+16 splits, (b) structured splits (splitting by half-space along xi* — the exact analog of Comp #0 in five_adj!)
# AND check whether a 16-set S from a structured split can reach OTHER size-32 sets J' (neighboring edges in sixteen_adj)!
J0 = sets_32[0]
fJ = np.zeros((7, 7, 7))
for v in J0: fJ[coords3[v]] = 1.0
fhJ = np.abs(np.fft.fftn(fJ))
fhJ[0, 0, 0] = 999.0
xi_best = tuple(int(c) for c in np.unravel_index(np.argmin(fhJ), fhJ.shape))
amp_J_best = float(fhJ[xi_best])
print(f"  Sample J0 (M=32): tightest mode xi*={xi_best}, |F_J(xi*)|={amp_J_best:.4f}")

# Check random 16+16 splits vs hemisphere-polarized 16+16 splits along xi*
pts_J0 = [coords3[v] for v in J0]
# Sort pts_J0 by phase <xi*, p> mod 7
pts_sorted = sorted(pts_J0, key=lambda p: (xi_best[0]*p[0] + xi_best[1]*p[1] + xi_best[2]*p[2]) % 7)
S_hemi = pts_sorted[:16]
Sp_hemi = pts_sorted[16:]

def fourier_at(pts, xi):
    return sum(omega ** ((xi[0]*x + xi[1]*y + xi[2]*z) % 7) for x, y, z in pts)

z1 = fourier_at(S_hemi, xi_best)
z2 = fourier_at(Sp_hemi, xi_best)
eps_hemi = ((cmath.phase(z2) - cmath.phase(z1)) / (2 * math.pi) - 0.5) % 1.0
if eps_hemi > 0.5: eps_hemi -= 1.0
print(f"  Hemisphere split on J0 along xi*: |F_S|={abs(z1):.3f}, |F_S'|={abs(z2):.3f}, |eps|={abs(eps_hemi):.5f} (7*|eps|={7*abs(eps_hemi):.4f} vs 0.5)")

# Now test ALL 32-extensions of S_hemi (neighbors of S_hemi in sixteen_adj!)
# Vertices available outside closed neighborhood of S_hemi in C_7^3:
nb_hemi = set()
for x, y, z in S_hemi:
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                nb_hemi.add(((x+dx)%7, (y+dy)%7, (z+dz)%7))
avail_hemi = [i for i in range(n3) if coords3[i] not in nb_hemi]
print(f"  Available vertices outside N[S_hemi] in C_7^3: {len(avail_hemi)} (need IS of size 16 for edge in sixteen_adj!)")

# Also check a RANDOM 16-subset S_rand of J0: how many vertices are outside N[S_rand], and what is its max IS?
perm = rng.permutation(32)
S_rand = [pts_J0[i] for i in perm[:16]]
Sp_rand = [pts_J0[i] for i in perm[16:]]
zr1, zr2 = fourier_at(S_rand, xi_best), fourier_at(Sp_rand, xi_best)
eps_rand = ((cmath.phase(zr2) - cmath.phase(zr1)) / (2 * math.pi) - 0.5) % 1.0
if eps_rand > 0.5: eps_rand -= 1.0
nb_rand = set()
for x, y, z in S_rand:
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                nb_rand.add(((x+dx)%7, (y+dy)%7, (z+dz)%7))
avail_rand = [i for i in range(n3) if coords3[i] not in nb_rand]
print(f"  Random split on J0 along xi*:     |F_S|={abs(zr1):.3f}, |F_S'|={abs(zr2):.3f}, |eps|={abs(eps_rand):.5f}, avail outside N[S_rand]={len(avail_rand)}")

# Measure avail_count across 200 random 16-subsets of J0 vs hemisphere splits!
av_rands = []
for _ in range(100):
    perm = rng.permutation(32)
    Sr = [pts_J0[i] for i in perm[:16]]
    nb = set()
    for x, y, z in Sr:
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    nb.add(((x+dx)%7, (y+dy)%7, (z+dz)%7))
    av_rands.append(343 - len(nb))
print(f"  Distribution of |V \\ N[S]| for random 16-subsets of J0: min={min(av_rands)}, mean={np.mean(av_rands):.1f}, max={max(av_rands)} (vs hemi={len(avail_hemi)}!)")

# 2. Construct an explicit M=108 (or near-108) independent set of C_7^4 and dissect 1D slices & 2D (C_7^2 x C_7^2) plaquettes!
print("\n=== Constructing Real C_7^4 Witness (M>=105..108) & Dissecting 2D Plaquette Holonomy ===")
# Fast M=108 construction in C_7^4: use known modular packing or fast ILS!
# Wait: Baumert's C_7^4 M=108 can be found quickly OR via exact cyclic shift / ILS on 2401 vertices.
# Let's check a super-fast cyclic/linear seed + 1-2 swap ILS on C_7^4 (takes ~3s in numpy bitmasks? Even simpler: precompute 80 neighbors per vertex!)
n4 = 2401
coords4 = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)]
# Fast index map
idx4 = {c: i for i, c in enumerate(coords4)}
adj4 = []
offsets4 = [(da, db, dc, dd) for da in (-1,0,1) for db in (-1,0,1) for dc in (-1,0,1) for dd in (-1,0,1) if (da,db,dc,dd) != (0,0,0,0)]
for a, b, c, d in coords4:
    adj4.append([idx4[((a+da)%7, (b+db)%7, (c+dc)%7, (d+dd)%7)] for da, db, dc, dd in offsets4])

# Start from product C_7^2(10) x C_7^2(10) = 100 and run 1-2 plateau swap ILS to climb to 108!
pts10 = [(0,0),(3,1),(5,1),(1,2),(4,3),(6,3),(2,4),(4,5),(6,5),(2,6)]
best_S4 = set()
for restart in range(6):
    S = set()
    conf = [0] * n4
    if restart == 0:
        seed = [idx4[(x1, y1, x2, y2)] for x1, y1 in pts10 for x2, y2 in pts10]
    else:
        # Start from shifted/random order
        seed = list(range(n4))
        rng.shuffle(seed)
    for v in seed:
        if conf[v] == 0:
            S.add(v)
            for u in adj4[v]: conf[u] += 1
    for step in range(4000):
        free = [v for v in range(n4) if v not in S and conf[v] == 0]
        if free:
            v = free[int(rng.integers(len(free)))]
            S.add(v)
            for u in adj4[v]: conf[u] += 1
            continue
        one_conf = [v for v in range(n4) if v not in S and conf[v] == 1]
        if not one_conf: break
        v = one_conf[int(rng.integers(len(one_conf)))]
        w = next(u for u in adj4[v] if u in S)
        S.remove(w)
        for u in adj4[w]: conf[u] -= 1
        S.add(v)
        for u in adj4[v]: conf[u] += 1
    if len(S) > len(best_S4):
        best_S4 = set(S)
    if len(best_S4) >= 108:
        break

# Verify independence of best_S4
for u in best_S4:
    for v in adj4[u]:
        assert v not in best_S4
M4 = len(best_S4)
pts4 = [coords4[v] for v in best_S4]
print(f"Verified C_7^4 IS of size M = {M4} ({time.time()-t0:.1f}s)")

# 1D slice profiles along all 4 axes
for ax in range(4):
    cnts = [0] * 7
    for p in pts4: cnts[p[ax]] += 1
    pairs_sum = [cnts[t] + cnts[(t+1)%7] for t in range(7)]
    print(f"  Axis {ax} slice sizes: {cnts}, adj pair sums: {pairs_sum} (max={max(pairs_sum)})")

# 2D (C_7^2 x C_7^2) Plaquette analysis across all 6 axis-pairs!
print("\n=== 2D Plaquette Holonomy on C_7^4 = C_7^2 x C_7^2 ===")
for ax1, ax2 in [(0, 1), (0, 2), (2, 3)]:
    rem_ax = [k for k in range(4) if k not in (ax1, ax2)]
    fibers = defaultdict(list)
    for p in pts4:
        fibers[(p[ax1], p[ax2])].append((p[rem_ax[0]], p[rem_ax[1]]))
    plaq_sizes = []
    hist = defaultdict(int)
    for u in range(7):
        for v in range(7):
            sz = sum(len(fibers[((u+du)%7, (v+dv)%7)]) for du in (0, 1) for dv in (0, 1))
            plaq_sizes.append(sz)
            hist[sz] += 1
    print(f"  Base axes ({ax1},{ax2}): avg |J_uv|={np.mean(plaq_sizes):.3f} (M=112 needs 9.143!), hist={dict(sorted(hist.items()))}")

    # Check 2D Fourier phase vorticity of fiber order parameter Z_{u,v} = hat(1_{F_{u,v}})(xi) on the 7x7 base torus!
    # Pick xi = (1, 0) in fiber C_7^2
    xi_f = (1, 0)
    Z = np.zeros((7, 7), dtype=complex)
    J_amp = np.zeros((7, 7))
    for u in range(7):
        for v in range(7):
            Z[u, v] = sum(omega ** ((xi_f[0]*x + xi_f[1]*y) % 7) for x, y in fibers[(u, v)])
    for u in range(7):
        for v in range(7):
            J_amp[u, v] = abs(Z[u, v] + Z[(u+1)%7, v] + Z[u, (v+1)%7] + Z[(u+1)%7, (v+1)%7])
    # Check 2D antipodal spin-slaving ratio:
    # B_2 Z = J_hat => sum |B_2 Z|^2 >= 16 sin^4(pi/14) sum |Z|^2 = 0.03923 * sum |Z|^2
    e_Z = float(np.sum(np.abs(Z)**2))
    e_J = float(np.sum(J_amp**2))
    print(f"    Fiber mode xi=(1,0): sum|Z|^2={e_Z:.2f}, sum|J|^2={e_J:.2f}, ratio={e_J/(e_Z+1e-12):.4f} (2D lower bound 16 sin^4(pi/14) = {16*math.sin(math.pi/14)**4:.4f})")

# 3. Check WC1 K_3(J_t) evolution along five_adj!
print("\n=== Checking WC1 K_3(J_t) Nerve & Length-3 Slit Evolution on C_7^2 Size-10 Orbits ===")
# On C_7^2, remember from probe_phase_winding.py there are 3 Fourier groups of size-10 IS!
# Check the 4-box Cech nerve f-vector and length-3 slit count on a representative of each group!
is_c7 = {k: [] for k in range(4)}
for mask in range(1 << 7):
    pts = [i for i in range(7) if (mask >> i) & 1]
    if all(not c7_adj(pts[i], pts[j]) for i in range(len(pts)) for j in range(i+1, len(pts))):
        is_c7[len(pts)].append(mask)
all_m = set().union(*is_c7.values())
pop = {m: bin(m).count("1") for m in all_m}
compat = defaultdict(list)
for m1 in all_m:
    for m2 in all_m:
        if (m1 & m2) == 0 and (m1 | m2) in all_m:
            compat[m1].append(m2)
indep10 = []
for m0 in is_c7[1] + is_c7[2]:
    st = [(m0, [m0], pop[m0])]
    while st:
        curr, path, tot = st.pop()
        if len(path) == 7:
            if tot == 10 and m0 in compat[curr]: indep10.append(tuple(path))
            continue
        rem = 7 - len(path)
        if tot + ((rem + 1) // 2) * 3 < 10: continue
        for nxt in compat[curr]:
            if tot + pop[nxt] <= 10: st.append((nxt, path + [nxt], tot + pop[nxt]))

def cech_stats_2d(pts):
    # Edges of K_3(J): pairs with L_inf dist in {2, 3} on T_7^2 (actually all pairs within a 4x4 box)
    edges = 0
    slit3 = 0
    even_e = 0
    for i in range(len(pts)):
        for j in range(i+1, len(pts)):
            dx = (pts[j][0] - pts[i][0]) % 7
            dy = (pts[j][1] - pts[i][1]) % 7
            if dx > 3: dx -= 7
            if dy > 3: dy -= 7
            # In a 4x4 box iff |dx| <= 3 and |dy| <= 3 -> ALWAYS TRUE on Z_7^2! Wait: max dist on Z_7 is 3!
            # Check WC1 definition: A is a simplex iff A subset z + {0,1,2,3}^2. For pairs, always true on Z_7!
            # Wait: check exact edges in K_3(J) = pairs! (10 choose 2 = 45!)
            edges += 1
            if abs(dx) == 3 or abs(dy) == 3: slit3 += 1
            if (dx % 2 == 0) and (dy % 2 == 0): even_e += 1
    # Count 1D length-3 gaps (void runs of length 3 in rows/cols? Or void vertices in Z_7^2 \ (J + {0,1}^2)!)
    cov = set()
    for x, y in pts:
        for dx in (0, 1):
            for dy in (0, 1):
                cov.add(((x+dx)%7, (y+dy)%7))
    voids = sorted(set((x, y) for x in range(7) for y in range(7)) - cov)
    # Row/col counts of voids!
    rv = [sum(1 for x, y in voids if y == r) for r in range(7)]
    cv = [sum(1 for x, y in voids if x == c) for c in range(7)]
    return edges, slit3, even_e, sorted(rv), sorted(cv)

seen_sig = {}
for S in indep10:
    pts = tuple(sorted((x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1))
    f = np.zeros((7, 7))
    for p in pts: f[p] = 1.0
    fh = np.abs(np.fft.fftn(f))
    sig = tuple(sorted(round(float(v), 4) for v in fh.flatten()[1:]))
    if sig not in seen_sig:
        seen_sig[sig] = (pts, cech_stats_2d(pts))
for gi, (sig, (pts, st)) in enumerate(seen_sig.items()):
    print(f"  Size-10 Fourier Group {gi}: K_3 edges={st[0]}, slit3={st[1]}, even={st[2]}, void_row_counts={st[3]}, void_col_counts={st[4]}")
