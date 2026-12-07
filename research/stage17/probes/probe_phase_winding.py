import itertools, cmath, math
from collections import defaultdict, deque
import numpy as np

def c7_adj(u, v):
    d = abs(u - v)
    return min(d, 7 - d) <= 1

is_c7 = {k: [] for k in range(4)}
for mask in range(1 << 7):
    pts = [i for i in range(7) if (mask >> i) & 1]
    if all(not c7_adj(pts[i], pts[j]) for i in range(len(pts)) for j in range(i+1, len(pts))):
        is_c7[len(pts)].append(mask)
all_is_masks = set().union(*is_c7.values())
pop = {m: bin(m).count("1") for m in all_is_masks}
compat = defaultdict(list)
for m1 in all_is_masks:
    for m2 in all_is_masks:
        if (m1 & m2) == 0 and (m1 | m2) in all_is_masks:
            compat[m1].append(m2)

indep10 = []
for m0 in is_c7[1] + is_c7[2]:
    stack = [(m0, [m0], pop[m0])]
    while stack:
        curr, path, total = stack.pop()
        d = len(path)
        if d == 7:
            if total == 10 and m0 in compat[curr]:
                indep10.append(tuple(path))
            continue
        rem = 7 - d
        if total + ((rem + 1) // 2) * 3 < 10:
            continue
        for nxt in compat[curr]:
            nt = total + pop[nxt]
            if nt <= 10:
                stack.append((nxt, path + [nxt], nt))

# Compute Fourier magnitudes |hat(1_J)(xi)| for all 980 size-10 IS of C_7^2!
omega = cmath.exp(2j * math.pi / 7)
def fourier_vals(pts):
    res = {}
    for kx in range(7):
        for ky in range(7):
            s = sum(omega ** ((kx * x + ky * y) % 7) for x, y in pts)
            res[(kx, ky)] = s
    return res

# Check distinct spectra of the 20 translation orbits of size-10 IS
pts_list = [tuple(sorted((x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1)) for S in indep10]
print("=== Fourier spectrum of size-10 independent sets J in C_7^2 ===")
max_by_xi = defaultdict(float)
min_by_xi = defaultdict(lambda: 999.0)
for pts in pts_list[:200]: # check all 980? 980 is tiny!
    pass
for pts in pts_list:
    fv = fourier_vals(pts)
    for xi, val in fv.items():
        if xi == (0, 0): continue
        a = abs(val)
        if a > max_by_xi[xi]: max_by_xi[xi] = a
        if a < min_by_xi[xi]: min_by_xi[xi] = a

# Group orbits by spectrum
spec_groups = defaultdict(list)
for idx, pts in enumerate(pts_list):
    fv = fourier_vals(pts)
    # sorted rounded magnitudes
    sig = tuple(sorted(round(abs(v), 4) for xi, v in fv.items() if xi != (0, 0)))
    spec_groups[sig].append(pts)
print(f"Distinct Fourier magnitude multisets among 980 size-10 IS: {len(spec_groups)}")
for i, (sig, grp) in enumerate(spec_groups.items()):
    fv = fourier_vals(grp[0])
    # Show modes with |hat(1_J)(xi)| < 1.0 or > 2.5
    small = [(xi, round(abs(v), 3)) for xi, v in fv.items() if xi != (0,0) and abs(v) < 0.8]
    big = [(xi, round(abs(v), 3)) for xi, v in fv.items() if xi != (0,0) and abs(v) > 2.5]
    print(f"  Group {i}: count={len(grp)} (={len(grp)//49} orbits), min|F|={sig[0]}, max|F|={sig[-1]}, #big(>2.5)={len(big)}, #small(<0.8)={len(small)}")

# Build five_adj and check Bloch transfer matrices T(xi) on Component #5 (size 245) and Component #0 (size 2352)!
five_adj = defaultdict(set)
for pts in pts_list:
    ptset = set(pts)
    for comb in itertools.combinations(pts, 5):
        if pts[0] in comb:
            comp = tuple(sorted(ptset - set(comb)))
            five_adj[comb].add(comp)
            five_adj[comp].add(comb)

visited = set()
nonbip_comps = []
bip_comps = []
for v in five_adj:
    if v in visited: continue
    comp = []
    q = deque([v])
    visited.add(v)
    color = {v: 0}
    is_bip = True
    while q:
        u = q.popleft()
        comp.append(u)
        for w in five_adj[u]:
            if w not in visited:
                visited.add(w)
                color[w] = 1 - color[u]
                q.append(w)
            elif color[w] == color[u]:
                is_bip = False
    if is_bip: bip_comps.append(comp)
    else: nonbip_comps.append(comp)

def shift_pts(pts, dx, dy):
    return tuple(sorted(((x + dx) % 7, (y + dy) % 7) for x, y in pts))

# Test Fourier phase antipodal deviation on ALL 6 non-bipartite components!
print("\n=== Testing Fourier phase winding theta_xi(S) = arg(hat(1_S)(xi))/(2pi) on non-bip components ===")
for ci, C in enumerate(nonbip_comps):
    # Check each nonzero mode xi in Z_7^2:
    # For every edge (u, v) in C, compute wrap(theta_xi(v) - theta_xi(u) - 0.5)
    # Also track min |hat(1_u)(xi)| over u in C!
    best_modes = []
    for kx in range(7):
        for ky in range(7):
            if (kx, ky) == (0, 0): continue
            vals = {}
            min_amp = 999.0
            for u in C:
                z = sum(omega ** ((kx * x + ky * y) % 7) for x, y in u)
                a = abs(z)
                if a < min_amp: min_amp = a
                vals[u] = cmath.phase(z) / (2 * math.pi) if a > 1e-9 else None
            if min_amp < 1e-6:
                continue
            max_eps = 0.0
            for u in C:
                tu = vals[u]
                for v in five_adj[u]:
                    tv = vals[v]
                    diff = (tv - tu - 0.5) % 1.0
                    if diff > 0.5: diff -= 1.0
                    if abs(diff) > max_eps:
                        max_eps = abs(diff)
            if max_eps < 0.15:
                best_modes.append(((kx, ky), round(min_amp, 4), round(max_eps, 5), round(7 * max_eps, 5)))
    best_modes.sort(key=lambda x: x[2])
    print(f"Comp #{ci} (size={len(C)}): top modes with 7*max_eps < 0.5?")
    for m in best_modes[:6]:
        print(f"    xi={m[0]}: min|F_S|={m[1]}, max|eps|={m[2]}, 7*max|eps|={m[3]} ({'BLOCKS 7-CYCLE!' if m[3] < 0.5 else 'fails'})")

# Check Bloch transfer matrix eigenvalues & Tr(T(xi)^7) for Comp #5 (5x5)!
print("\n=== Bloch Transfer Matrix T(xi) spectral decomposition on Comp #5 (size 245 = 5x49) ===")
C5 = [C for C in nonbip_comps if len(C) == 245][0]
orb_rep = {}
orb_shift = {}
for u in C5:
    best, best_s = None, None
    for dx in range(7):
        for dy in range(7):
            su = shift_pts(u, dx, dy)
            if best is None or su < best:
                best, best_s = su, (dx, dy)
    orb_rep[u], orb_shift[u] = best, best_s
reps = sorted(set(orb_rep.values()))
r2i = {r: i for i, r in enumerate(reps)}
q_edges = defaultdict(list)
for r in reps:
    for w in five_adj[r]:
        rw, sw = orb_rep[w], orb_shift[w]
        q_edges[r2i[r]].append((r2i[rw], ((-sw[0]) % 7, (-sw[1]) % 7)))

total_tr7 = 0.0
tr7_vals = []
for kx in range(7):
    for ky in range(7):
        T = np.zeros((5, 5), dtype=complex)
        for i in range(5):
            for j, (dx, dy) in q_edges[i]:
                T[i, j] += omega ** ((kx * dx + ky * dy) % 7)
        eigs = np.linalg.eigvalsh(T)
        tr7 = float(np.sum(eigs ** 7))
        total_tr7 += tr7
        tr7_vals.append(((kx, ky), round(eigs[-1], 4), round(eigs[0], 4), round(tr7, 2)))
print(f"Sum_xi Tr(T(xi)^7) = {total_tr7:.6f}")
tr7_vals.sort(key=lambda x: x[3])
print("Most NEGATIVE Tr(T(xi)^7) Bloch sectors:")
for item in tr7_vals[:6]:
    print(f"  xi={item[0]}: lam_max={item[1]}, lam_min={item[2]}, Tr(T^7)={item[3]}")
print("Most POSITIVE Tr(T(xi)^7) Bloch sectors:")
for item in tr7_vals[-6:]:
    print(f"  xi={item[0]}: lam_max={item[1]}, lam_min={item[2]}, Tr(T^7)={item[3]}")
