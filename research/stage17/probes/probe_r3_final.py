import math, cmath, time
from collections import defaultdict, deque
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
print("=================================================================")
print("R3-B PROBE 5A: Exact E2_torus (= Galois m=1,3,5,7 average!) on Parseval Sphere Z_Lov (d=2,3,4)")
print("=================================================================")

def box_mult_1d(n, phi):
    return np.array([1.0 + cmath.exp(1j * (phi + 2.0 * math.pi * k / n)) for k in range(n)])

def make_zlov_mask(n, d):
    top = ((n - 1) // 2, (n + 1) // 2)
    mask = np.zeros((n,) * d, dtype=bool)
    mask[(0,) * d] = True
    for idx in np.ndindex(*((n,) * d)):
        if any(c in top for c in idx):
            mask[idx] = True
    return mask

def real_param_spec(n, d, mask):
    pairs = []
    seen = set([(0,) * d])
    for idx in np.ndindex(*((n,) * d)):
        if not mask[idx] or idx in seen: continue
        neg = tuple((-c) % n for c in idx)
        pairs.append((idx, neg))
        seen.add(idx); seen.add(neg)
    return pairs

# Verify the exact Galois-Torus Identity: E2_torus == (1/7^d) sum_{m in {1,3,5,7,9,11,13}^d} || |D_{m pi/7} f|^2 - B_d f ||_2^2
rng = np.random.default_rng(7)
f_rand = rng.normal(0, 1.0, size=(7, 7))
fh_r = np.fft.fftn(f_rand)
B2 = np.multiply.outer(box_mult_1d(7, 0.0), box_mult_1d(7, 0.0))
S_r = np.real(np.fft.ifftn(fh_r * B2))
# 3-point exact torus integral
pts3 = [0.0, 2*math.pi/3, 4*math.pi/3]
e_tor = sum(np.sum((np.abs(np.fft.ifftn(fh_r * np.multiply.outer(box_mult_1d(7, p1), box_mult_1d(7, p2))))**2 - S_r)**2) for p1 in pts3 for p2 in pts3) / 9.0
# 7-point Galois m in {1,3,5,7,9,11,13} average
ms = [1, 3, 5, 7, 9, 11, 13]
e_gal = sum(np.sum((np.abs(np.fft.ifftn(fh_r * np.multiply.outer(box_mult_1d(7, m1*math.pi/7), box_mult_1d(7, m2*math.pi/7))))**2 - S_r)**2) for m1 in ms for m2 in ms) / 49.0
# Real-space formula ||B_2(f^2-f)||^2 + sum_{v != 0} ||B_{perp v}(f * T_v f)||^2
def b_perp(arr, v):
    res = arr.copy()
    for ax, vj in enumerate(v):
        if vj == 0: res = res + np.roll(res, -1, axis=ax)
    return res
e_real = np.sum(b_perp(f_rand**2 - f_rand, (0, 0))**2)
for v1 in (-1, 0, 1):
    for v2 in (-1, 0, 1):
        if (v1, v2) == (0, 0): continue
        gv = f_rand * np.roll(np.roll(f_rand, -v1, axis=0), -v2, axis=1)
        e_real += np.sum(b_perp(gv, (v1, v2))**2)
print(f"Identity Check on random f (7x7): E2_torus={e_tor:.10f}, E2_Galois7={e_gal:.10f}, E2_realspace={e_real:.10f}, max_diff={max(abs(e_tor-e_gal), abs(e_tor-e_real)):.2e}")

# Now optimize E2_torus on exact Parseval sphere ||f||_2^2 = M on Z_Lov for C_5^2, C_7^2, C_7^3, C_7^4!
# Also measure Term I ||B_d(f^2-f)||^2 vs Term II sum_{v!=0} ||B_{perp v} g_v||^2!
def opt_e2_torus_sphere(n, d, M, restarts=3, maxiter=250):
    mask = make_zlov_mask(n, d)
    pairs = real_param_spec(n, d, mask)
    nvars = 2 * len(pairs)
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))
    N_tot = n ** d
    R2 = (N_tot * M - M * M) / 2.0
    R = math.sqrt(R2)

    pts = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
    grid = list(np.ndindex(*((3,) * d)))
    M1_arr = []
    for g in grid:
        m1 = box_mult_1d(n, pts[g[0]])
        for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, pts[g[j]]))
        M1_arr.append(m1)
    B_mult = box_mult_1d(n, 0.0)
    for j in range(1, d): B_mult = np.multiply.outer(B_mult, box_mult_1d(n, 0.0))
    G_cnt = len(grid)

    def eval_raw(y):
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = y[0::2] + 1j * y[1::2]
        f_hat[pos_idx] = z
        f_hat[neg_idx] = np.conj(z)
        S = np.real(np.fft.ifftn(f_hat * B_mult))
        loss = 0.0
        grad_fhat = np.zeros((n,) * d, dtype=complex)
        for m1 in M1_arr:
            u = np.fft.ifftn(f_hat * m1)
            r = np.abs(u)**2 - S
            loss += np.sum(r**2) / G_cnt
            g_hat = (np.fft.fftn(2.0 * r * u) * np.conj(m1) - np.fft.fftn(r) * np.conj(B_mult)) / (G_cnt * N_tot)
            grad_fhat += 2.0 * g_hat
        gp = grad_fhat[pos_idx]
        gn = grad_fhat[neg_idx]
        g = np.empty(nvars)
        g[0::2] = np.real(gp + gn)
        g[1::2] = np.imag(gp - gn)
        return float(loss), g

    def obj_and_grad(x):
        nrm = np.linalg.norm(x) + 1e-15
        y = x * (R / nrm)
        loss, gy = eval_raw(y)
        gx = (R / nrm) * (gy - (np.dot(gy, y) / R2) * y)
        return loss, gx

    best_loss, best_f = 1e30, None
    for r in range(restarts):
        if r == 0 and n == 5 and d == 2:
            f0 = np.zeros((5, 5))
            for t in range(5): f0[t, (2*t)%5] = 1.0
            f0 += rng.normal(0, 0.05, size=(5, 5))
            fh0 = np.fft.fftn(f0)
            x0 = np.empty(nvars); x0[0::2] = np.real(fh0[pos_idx]); x0[1::2] = np.imag(fh0[pos_idx])
        else:
            x0 = rng.normal(0, 1.0, size=nvars)
        x0 *= R / np.linalg.norm(x0)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best_loss:
            best_loss = res.fun
            y = res.x * (R / np.linalg.norm(res.x))
            f_hat = np.zeros((n,) * d, dtype=complex)
            f_hat[(0,) * d] = M
            z = y[0::2] + 1j * y[1::2]
            f_hat[pos_idx] = z
            f_hat[neg_idx] = np.conj(z)
            best_f = np.real(np.fft.ifftn(f_hat))
    # Compute Term I = ||B_d(f^2 - f)||^2
    t1 = float(np.sum(np.abs(np.fft.ifftn(np.fft.fftn(best_f**2 - best_f) * B_mult))**2))
    t2 = best_loss - t1
    return best_loss, t1, t2, best_f

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
for name, n, d, M, rst, mi in [
    ("C_5^2 (M=5)", 5, 2, 5.0, 3, 250),
    ("C_7^2 (M=th^2)", 7, 2, theta7**2, 5, 350),
    ("C_7^3 (M=th^3)", 7, 3, theta7**3, 3, 250),
    ("C_7^4 (M=th^4)", 7, 4, theta7**4, 2, 120),
]:
    loss, t1, t2, f = opt_e2_torus_sphere(n, d, M, restarts=rst, maxiter=mi)
    print(f"  {name:15s}: E2_torus={loss:9.4f}, E2/(2^d M)={loss/((2**d)*M):.5f}, E2/M={loss/M:7.4f} | TermI(f^2-f)={t1:7.3f} ({100*t1/(loss+1e-12):.1f}%), TermII(edges)={t2:7.3f} ({100*t2/(loss+1e-12):.1f}%)")

print("\n=================================================================")
print("R3-B PROBE 5B: Exact Local Degree & Phase-Locking of sixteen_adj in C_7^3 (M=32)")
print("=================================================================")

def c7_adj(u, v):
    d = abs(u - v)
    return min(d, 7 - d) <= 1

n3 = 343
coords3 = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
adj3 = [[] for _ in range(n3)]
adj3_bits = [0] * n3
for i in range(n3):
    x1, y1, z1 = coords3[i]
    for j in range(i + 1, n3):
        x2, y2, z2 = coords3[j]
        if c7_adj(x1, x2) and c7_adj(y1, y2) and c7_adj(z1, z2):
            adj3[i].append(j); adj3[j].append(i)
            adj3_bits[i] |= 1 << j; adj3_bits[j] |= 1 << i

# Find a size-33 and size-32 IS quickly
S = set(); conf = [0] * n3
order = list(range(n3)); rng.shuffle(order)
for v in order:
    if conf[v] == 0:
        S.add(v)
        for u in adj3[v]: conf[u] += 1
for step in range(4000):
    free = [v for v in range(n3) if v not in S and conf[v] == 0]
    if free:
        v = free[int(rng.integers(len(free)))]
        S.add(v)
        for u in adj3[v]: conf[u] += 1
        if len(S) == 32: break
        continue
    one_conf = [v for v in range(n3) if v not in S and conf[v] == 1]
    if not one_conf: break
    v = one_conf[int(rng.integers(len(one_conf)))]
    w = next(u for u in adj3[v] if u in S)
    S.remove(w)
    for u in adj3[w]: conf[u] -= 1
    S.add(v)
    for u in adj3[v]: conf[u] += 1
    if len(S) == 32: break

J32 = sorted(S)
print(f"Found M={len(J32)} IS in C_7^3 ({time.time()-t0:.1f}s)")

# Exact branch-and-bound to find ALL size-16 independent sets in H = C_7^3 \ N[S16]!
def find_all_16_neighbors(S16, cap=50):
    forb = set(S16)
    for v in S16: forb.update(adj3[v])
    rem = [v for v in range(n3) if v not in forb]
    m = len(rem)
    # Build induced adjacency bitmasks on 0..m-1
    r_adj = [0] * m
    for i in range(m):
        for j in range(i + 1, m):
            if (adj3_bits[rem[i]] >> rem[j]) & 1:
                r_adj[i] |= 1 << j
                r_adj[j] |= 1 << i
    # Exact clique-cover / greedy upper bound for fast pruning!
    sols = []
    nodes = [0]
    def bb(avail, chosen):
        if len(sols) >= cap or nodes[0] > 80000:
            return
        nodes[0] += 1
        need = 16 - len(chosen)
        if need == 0:
            sols.append(tuple(sorted(rem[i] for i in chosen)))
            return
        if avail.bit_count() < need:
            return
        # Greedy coloring upper bound!
        tmp = avail
        colors = 0
        while tmp and colors < need:
            # Build one independent set? No, we want CLIQUE cover to upper-bound IS!
            # Wait: max IS <= number of cliques covering tmp. Pick vertex v, form greedy clique!
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            clq = lsb
            cand = tmp & r_adj[v]
            while cand:
                c_lsb = cand & -cand
                u = c_lsb.bit_length() - 1
                clq |= c_lsb
                cand &= r_adj[u]
            tmp &= ~clq
            colors += 1
        if colors < need:
            return
        # Branch on vertex of minimum degree in avail (or maximum degree to kill fast)
        # Pick highest degree in avail
        best_v = -1; best_deg = -1
        tmp = avail
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            dg = (avail & r_adj[v]).bit_count()
            if dg > best_deg:
                best_deg = dg; best_v = v
            tmp ^= lsb
        v_bit = 1 << best_v
        # Include best_v
        bb(avail & ~v_bit & ~r_adj[best_v], chosen + [best_v])
        # Exclude best_v
        bb(avail & ~v_bit, chosen)

    bb((1 << m) - 1, [])
    return sols, m, nodes[0]

# Test degree in sixteen_adj for:
# (a) 10 random 16-subsets of J32, (b) 3 hemisphere-polarized 16-subsets of J32!
fJ = np.zeros((7, 7, 7))
for v in J32: fJ[coords3[v]] = 1.0
fhJ = np.abs(np.fft.fftn(fJ)); fhJ[0,0,0] = 999.0
xi_best = tuple(int(c) for c in np.unravel_index(np.argmin(fhJ), fhJ.shape))

print(f"Testing exact degree in sixteen_adj (cap=50) for splits of J32 (tightest mode xi*={xi_best}, |F_J|={fhJ[xi_best]:.4f}):")
pts_sorted = sorted(J32, key=lambda v: (xi_best[0]*coords3[v][0] + xi_best[1]*coords3[v][1] + xi_best[2]*coords3[v][2]) % 7)
for label, sub in [
    ("Hemi-split A", tuple(sorted(pts_sorted[:16]))),
    ("Hemi-split B", tuple(sorted(pts_sorted[16:]))),
    ("Axis-x split", tuple(sorted(sorted(J32, key=lambda v: coords3[v][0])[:16]))),
    ("Rand split 1", tuple(sorted(rng.choice(J32, 16, replace=False).tolist()))),
    ("Rand split 2", tuple(sorted(rng.choice(J32, 16, replace=False).tolist()))),
    ("Rand split 3", tuple(sorted(rng.choice(J32, 16, replace=False).tolist()))),
]:
    sols, rem_n, nd = find_all_16_neighbors(sub, cap=50)
    # Check Fourier phase jump |eps| across all discovered neighbors in sixteen_adj!
    omega = cmath.exp(2j * math.pi / 7)
    def ft(s): return sum(omega ** ((xi_best[0]*coords3[v][0] + xi_best[1]*coords3[v][1] + xi_best[2]*coords3[v][2]) % 7) for v in s)
    z0 = ft(sub)
    eps_list = []
    for nb in sols:
        z1 = ft(nb)
        if abs(z0) > 1e-6 and abs(z1) > 1e-6:
            e = ((cmath.phase(z1) - cmath.phase(z0)) / (2*math.pi) - 0.5) % 1.0
            if e > 0.5: e -= 1.0
            eps_list.append(abs(e))
    max_e = max(eps_list) if eps_list else -1.0
    print(f"  {label:13s}: |V\\N[S]|={rem_n:2d}, deg_in_sixteen_adj={len(sols):2d}{'+' if len(sols)==50 else ' '} (bb_nodes={nd:5d}), |F_S(xi*)|={abs(z0):5.2f}, max|eps|={max_e:.5f} (7*max|eps|={7*max_e:.4f})")
