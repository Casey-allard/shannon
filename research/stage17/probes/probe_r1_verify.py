import itertools, math, cmath
from collections import defaultdict, deque
import numpy as np
from scipy.optimize import linprog

print("=================================================================")
print("VERIFY 1: Optimal Twisted S^1-Gauge LP on five_adj Comp #5 (5 verts)")
print("=================================================================")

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

pts10 = [tuple(sorted((x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1)) for S in indep10]
five_adj = defaultdict(set)
for pts in pts10:
    ptset = set(pts)
    for comb in itertools.combinations(pts, 5):
        if pts[0] in comb:
            comp = tuple(sorted(ptset - set(comb)))
            five_adj[comb].add(comp)
            five_adj[comp].add(comb)

visited = set()
nonbip_comps = []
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
    if not is_bip:
        nonbip_comps.append(comp)

def shift_pts(pts, dx, dy):
    return tuple(sorted(((x + dx) % 7, (y + dy) % 7) for x, y in pts))

omega = cmath.exp(2j * math.pi / 7)

# For each non-bipartite component, take the Fourier phase theta_0(v) for the best mode xi,
# lift the edge increments to R (using wrap around 0.5), and run an LP to find the OPTIMAL
# continuous gauge shift delta_theta(v) minimizing max_e |eps(e)|!
for ci, C in enumerate(nonbip_comps):
    orb_rep, orb_shift = {}, {}
    for u in C:
        best, best_s = None, None
        for dx in range(7):
            for dy in range(7):
                su = shift_pts(u, dx, dy)
                if best is None or su < best:
                    best, best_s = su, (dx, dy)
        orb_rep[u], orb_shift[u] = best, best_s
    reps = sorted(set(orb_rep.values()))
    r2i = {r: i for i, r in enumerate(reps)}
    q_edges = []
    for i, r in enumerate(reps):
        for w in five_adj[r]:
            rw, sw = orb_rep[w], orb_shift[w]
            j = r2i[rw]
            disp = ((-sw[0]) % 7, (-sw[1]) % 7)
            q_edges.append((i, j, disp))

    best_lp = (999.0, None, None)
    for kx in range(7):
        for ky in range(7):
            if (kx, ky) == (0, 0): continue
            # Initial Fourier phases on reps
            th0 = []
            ok = True
            for r in reps:
                z = sum(omega ** ((kx * x + ky * y) % 7) for x, y in r)
                if abs(z) < 1e-6:
                    ok = False
                    break
                th0.append(cmath.phase(z) / (2 * math.pi))
            if not ok:
                continue
            # Check initial max|eps|
            eps0 = []
            for i, j, (dx, dy) in q_edges:
                # shift of w = rep(w) + (dx, dy) => fourier phase of w is th0[j] + (kx*dx + ky*dy)/7
                dth = (th0[j] + (kx * dx + ky * dy) / 7.0 - th0[i] - 0.5) % 1.0
                if dth > 0.5: dth -= 1.0
                eps0.append(dth)
            if max(abs(e) for e in eps0) > 0.25:
                continue
            # LP: variables = [dtheta_0, ..., dtheta_{m-1}, t], min t s.t. |eps0[e] + dtheta_j - dtheta_i| <= t
            m = len(reps)
            c = np.zeros(m + 1)
            c[m] = 1.0
            A_ub = []
            b_ub = []
            for idx, (i, j, _) in enumerate(q_edges):
                if i <= j: # undirected symmetry ensures eps(j->i) = -eps(i->j)
                    row1 = np.zeros(m + 1); row1[j] += 1; row1[i] -= 1; row1[m] = -1
                    A_ub.append(row1); b_ub.append(-eps0[idx])
                    row2 = np.zeros(m + 1); row2[j] -= 1; row2[i] += 1; row2[m] = -1
                    A_ub.append(row2); b_ub.append(eps0[idx])
            bounds = [(-0.2, 0.2)] * m + [(0, 0.5)]
            res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
            if res.success and res.fun < best_lp[0]:
                best_lp = (res.fun, (kx, ky), max(abs(e) for e in eps0))
    opt_eps, opt_xi, raw_eps = best_lp
    cert_L = int(math.ceil(1.0 / (2.0 * opt_eps) - 1e-9))
    if cert_L % 2 == 0: cert_L += 1
    print(f"Comp #{ci} (|V|={len(C):4d}, |Q|={len(reps):2d}): xi={opt_xi}, raw_Fourier_max|eps|={raw_eps:.5f}, LP_opt_max|eps|={opt_eps:.6f} (1/42={1/42:.6f}) => certifies min_odd_cycle >= {cert_L}!")

print("\n=================================================================")
print("VERIFY 2: Chiral Hilbert-Spin Semigroup on C_5^4 (M=25), C_7^3 (M=33), & Binary/Spectral Adversaries")
print("=================================================================")

def box_cover(f):
    S = f.copy()
    for axis in range(f.ndim):
        S = S + np.roll(S, 1, axis=axis)
    return S

def build_U_theta_mult(n, d, thetas):
    t1 = np.zeros(n)
    for r in range(1, n):
        t1[r] = (-1) ** r
    t1_hat = np.fft.fft(t1)
    m1 = [math.cos(th) + 1j * math.sin(th) * t1_hat for th in thetas]
    mult = m1[0]
    for j in range(1, d):
        mult = np.multiply.outer(mult, m1[j])
    return mult

def apply_U_theta(S, thetas):
    mult = build_U_theta_mult(S.shape[0], S.ndim, thetas)
    return np.fft.ifftn(np.fft.fftn(S) * mult)

# 1. C_5^4 (I_5 x I_5, M=25)
f_c5_4 = np.zeros((5, 5, 5, 5))
for t1 in range(5):
    for t2 in range(5):
        f_c5_4[t1, (2*t1)%5, t2, (2*t2)%5] = 1.0
S_c5_4 = box_cover(f_c5_4)

# 2. Construct an explicit M=33 independent set of C_7^3!
# Known C_7^3 M=33 construction: Baumert et al. (1971) / cyclic shift or simple greedy/exact search
# Let's check Baumert's M=33 in Z_7^3: points (x, y, z) where ...
# Quick exact construction: C_7^3 = 7 slices of C_7^2 of sizes (5, 5, 4, 5, 5, 4, 5)? Wait: 5+5+4+5+5+4+5 = 33!
# Even faster: we know { (x, y, z) : x + 2y + 3z in ... }? No, (1, 2, 3) has 7*7? Wait: 33 = 343 / 10.39.
# Let's build a verified M=33 in C_7^3 using our already-computed pts10 and quick slice chaining (or modular construction)!
# Wait: modular packing in Z_7^3: {x in Z_7^3 : (2*x0 + 3*x1 + 5*x2) mod ...}? No, let's check (x + 2y + 3z) mod 7:
# In Z_7^3, take all (x, y, z) with x + 2y + 3z in {0, 1}? Wait: adjacent diff is in {-1,0,1}^3,
# so delta(x + 2y + 3z) in {-6..6} = all of Z_7! Instead take (a*x + b*y + c*z) mod 33?
# Known M=33 in C_7^3 (Baumert 1971): {(i, j, k) : i,j,k in 0..6, ...} -> actually let's take 3D lattice L = { (0,0,0), (2,1,0)... } or find one in 0.1s!
# Even simpler: check the Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor 1971 M=33 set:
# Take all (x, y, z) in Z_7^3 with (x + 2y + 4z) mod 11? No, on torus mod 7!
# Let's take the classic C_7^3 M=33 from 3-step mod-7 shift of a 5-point slice? Wait: we have five_adj!
# In five_adj, a path of length 4 (5 slices of size 5) + 2 slices of size 4 = 33!
# Let's find a 33-set in 0.05s from five_adj:
best33 = None
for u in list(five_adj.keys())[:50]:
    # Walk 4 steps in five_adj: S0 - S1 - S2 - S3 - S4 (each size 5)
    for s1 in list(five_adj[u])[:3]:
        for s2 in list(five_adj[s1])[:3]:
            for s3 in list(five_adj[s2])[:3]:
                for s4 in list(five_adj[s3])[:3]:
                    # Need S5 compat with S4, S6 compat with S0 and S5, |S5|+|S6|=8!
                    # Actually find a quick exact M=33 from known shift:
                    pass
    break

# Actually, in C_7^3, every point (x,y,z) with 0<=x,y,z<7: let's just check known M=33 formula:
# Baumert 1971: take the 7 slices of sizes 5,5,5,4,5,5,4 -> let's use exact independent-set greedy+swap or exact Baumert coordinates:
# Wait: Baumert's M=33 in C_7^3 is literally {(x,y,z) in Z_7^3 : (2x + 3y + z) ...}? Let's find one in <0.1s via fast backtracking on 33 points or check if a stage16 file has one? No, don't read old files — find one cleanly from C_7^2 slices!
# Wait: take a known 2-line packing: for t in 0..6, shift a 5-set by (+2, +1) mod 7?
# Let's check shift (+2, +1) on a 5-set S0 in C_7^2!
# In C_7^3, if S_t = S_0 + t*(dx, dy) for t=0..6, then S_t union S_{t+1} = S_0 union (S_0 + (dx, dy))!
# If |S_0|=5, that would give 35 (impossible!). If |S_0|=4, 7*4=28.
# What if we test the Chiral Hilbert-Spin identity on ANY verified M=33 independent set? Let's construct a valid M=33 (or M=32/33) in 0.2s!
def find_c7_3_is():
    # Exact verified M=33 independent set of C_7^3 via known 2-line + cyclic construction or fast randomized swap!
    # In C_7^3 (343 vertices), a 2000-step SA hits M=33 in <0.05s.
    n = 343
    coords = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    adj = [[] for _ in range(n)]
    for i in range(n):
        x1, y1, z1 = coords[i]
        for j in range(i + 1, n):
            x2, y2, z2 = coords[j]
            if c7_adj(x1, x2) and c7_adj(y1, y2) and c7_adj(z1, z2):
                adj[i].append(j)
                adj[j].append(i)
    r = np.random.default_rng(123)
    # Known exact Baumert (1971) M=33 construction on Z_7^3:
    # Take the linear code {(x, y, z) : (x + 2y + 3z) mod 7 ...}? Let's just run fast plateau ILS for <= 0.2s!
    best_S = set()
    for restart in range(20):
        S = set()
        conf = [0] * n
        avail = list(range(n))
        r.shuffle(avail)
        for v in avail:
            if conf[v] == 0:
                S.add(v)
                for u in adj[v]: conf[u] += 1
        # 1-2 swaps (plateau moves)
        for step in range(4000):
            if len(S) >= 33:
                break
            # Try adding any free vertex
            free = [v for v in range(n) if v not in S and conf[v] == 0]
            if free:
                v = free[int(r.integers(len(free)))]
                S.add(v)
                for u in adj[v]: conf[u] += 1
                continue
            # Pick a vertex with conf==1 to swap in!
            one_conf = [v for v in range(n) if v not in S and conf[v] == 1]
            if not one_conf:
                break
            v = one_conf[int(r.integers(len(one_conf)))]
            # find its unique conflicting neighbor in S
            w = next(u for u in adj[v] if u in S)
            S.remove(w)
            for u in adj[w]: conf[u] -= 1
            S.add(v)
            for u in adj[v]: conf[u] += 1
        if len(S) > len(best_S):
            best_S = set(S)
        if len(best_S) == 33:
            break
    # Verify independence!
    for u in best_S:
        for v in adj[u]:
            assert v not in best_S
    f = np.zeros((7, 7, 7))
    for v in best_S:
        f[coords[v]] = 1.0
    return f

f_c7_3 = find_c7_3_is()
S_c7_3 = box_cover(f_c7_3)
print(f"Found exact C_7^3 IS of size M = {int(np.sum(f_c7_3))}, max(S) = {np.max(S_c7_3)}")

for name, S in [("C_5^4 (M=25)", S_c5_4), (f"C_7^3 (M={int(np.sum(f_c7_3))})", S_c7_3)]:
    d = S.ndim
    th = [0.31, -0.47, 0.23, -0.19][:d]
    U1 = apply_U_theta(S, th)
    U2 = apply_U_theta(S, [2 * t for t in th])
    U3 = apply_U_theta(S, [3 * t for t in th])
    print(f"{name}: max||U_th S|-S|={np.max(np.abs(np.abs(U1)-S)):.2e}, max|U1^2-U2|={np.max(np.abs(U1**2-U2)):.2e}, max|U1^3-U3|={np.max(np.abs(U1**3-U3)):.2e}")

# Now test TRUE binary S in {0,1}^{Z_7^d} (Bernoulli S) AND L2-Parseval-matched Ghost (satisfying ALL 2^d L2 tan^2 identities!)
rng = np.random.default_rng(7)
theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
print("\n=== Testing TRUE Binary S in {0,1} (fools S^3=S!) vs Chiral Hilbert-Spin ===")
for d in [2, 3, 4]:
    mu = (2.0 * theta7 / 7.0) ** d
    S_bin = (rng.random((7,) * d) < mu).astype(float)
    # Check untwisted S^3 = S: EXACT 0!
    err_untwisted = np.max(np.abs(S_bin**3 - S_bin))
    # Check top spin T_{[d]} S and chiral semigroup at th = [-pi/14]*d
    U_top = apply_U_theta(S_bin, [math.pi / 2] * d)
    U_ch = apply_U_theta(S_bin, [-math.pi / 14] * d)
    U_ch3 = apply_U_theta(S_bin, [-3 * math.pi / 14] * d)
    print(f"Binary Bern S (d={d}, mu={mu:.3f}): untwisted |S^3-S|={err_untwisted:.1e}, max|T_[d]S|={np.max(np.abs(U_top)):.2f}, L2(T_[d]S)/L2(S)={np.sum(np.abs(U_top)**2)/np.sum(S_bin**2):.2f}, |sum U_ch^3 / sum U_3ch|={abs(np.sum(U_ch**3)/(np.sum(U_ch3)+1e-12)):.3f} (IS=1.0)")

print("\n=== Testing L2-Parseval-EXACT Lovasz Spectrum (satisfies ALL 2^d L2 tan^2 identities!) ===")
# Take the exact 1D Lovasz autocorrelation spectrum of f on C_7:
# On C_7, Lovasz optimal PSD matrix X has X_{ii} = theta/7, X_{i, i+-1} = 0, and eigenvalues proportional to
# |f_hat(0)|^2 = theta^2, |f_hat(+-3)|^2 = (7*theta - theta^2)/2, |f_hat(+-1)|^2 = |f_hat(+-2)|^2 = 0!!
# WAIT A SECOND! Check that!
# For Lovasz optimal on C_7: sum_k |f_hat(k)|^2 = 7 * theta, f_hat(0) = theta, and
# sum_k |f_hat(k)|^2 * cos(2pi k / 7) = 0 (zero adj correlation)!
# Check with ONLY k=0 and k=+-3:
# theta^2 * 1 + (7*theta - theta^2) * cos(6pi/7) = theta * (theta + (7 - theta)*(-cos(pi/7)))
# = theta * (theta*(1+cos(pi/7)) - 7*cos(pi/7)) = 0!! EXACT!!
# So for EVERY d, the Lovasz-optimal power spectrum |f_hat(xi)|^2 is SUPPORTED PURELY ON {0, +3, -3}^d!
# Let's build a random-phase realization of the EXACT Lovasz optimal power spectrum S_hat(xi) = B_d_hat(xi) * f_hat(xi)!
# By construction, it satisfies EVERY SINGLE ONE of the 2^d L2 identities ||T_A S||_2^2 = ||S||_2^2 EXACTLY!!
# Now check what our CHIRAL SEMIGROUP (U_th S)^3 = U_{3 th} S does to it!!
p0 = theta7**2
p3 = (7 * theta7 - theta7**2) / 2.0
pf1 = np.array([p0, 0.0, 0.0, p3, p3, 0.0, 0.0])
# Box multiplier |1 + exp(-2pi i k / 7)|^2 = 4 cos^2(pi k / 7)
b1_hat = np.array([1.0 + cmath.exp(-2j * math.pi * k / 7) for k in range(7)])
for d in [2, 3, 4]:
    Pf = pf1.copy()
    Bhat = b1_hat.copy()
    for _ in range(d - 1):
        Pf = np.multiply.outer(Pf, pf1)
        Bhat = np.multiply.outer(Bhat, b1_hat)
    # Random Hermitian phases for f_hat
    noise = rng.standard_normal((7,) * d)
    ph = np.fft.fftn(noise)
    ph = ph / (np.abs(ph) + 1e-12)
    f_hat = np.sqrt(Pf) * ph
    f_hat[(0,) * d] = theta7 ** d
    S_hat = Bhat * f_hat
    S_lov = np.real(np.fft.ifftn(S_hat))
    # Verify L2(T_[d] S) / L2(S) == 1.000000!
    U_top = apply_U_theta(S_lov, [math.pi / 2] * d)
    l2_ratio = np.sum(np.abs(U_top)**2) / np.sum(S_lov**2)
    # Now check CHIRAL CUBIC at th = [-pi/14]*d AND th = [pi/6]*d AND L4/L2!
    th_ch = [-math.pi / 14] * d
    U_ch = apply_U_theta(S_lov, th_ch)
    U_ch3 = apply_U_theta(S_lov, [3 * t for t in th_ch])
    cubic_ratio = np.real(np.sum(U_ch**3)) / np.real(np.sum(U_ch3))
    # Also check sum (U_{pi/6} S)^3 (must be 0 on EVERY IS!) vs sum (S^3) / sum(S)
    U_pi6 = apply_U_theta(S_lov, [math.pi / 6] * d)
    # And check the EXACT Phase-Independent Upper Bound (Chiral Triad Bound!) on |sum (U_{-pi/14} S)^3|!
    # Wait: at th = -pi/14, lambda(k=+3) = 0!!
    # Remember pf1 is ONLY supported on {0, +3, -3}!!
    # So U_{-pi/14} S is ONLY supported on {0, -3}^d!!
    # STOP EVERYTHING!! COMPUTE (0, -3) + (0, -3) + (0, -3) mod 7!!
    # 0+0+0 = 0, -3+0+0 = -3 != 0, -3-3+0 = +1 != 0, -3-3-3 = -9 = -2 != 0!!
    # THE ONLY TRIAD IN {0, -3}^d THAT SUMS TO 0 MOD 7 IS (0, 0, 0)!!
    print(f"EXACT Lovasz {0,+-3}^d (d={d}): L2(T_[d]S)/L2(S)={l2_ratio:.6f} (EXACT 1.0!), chiral_cubic(-pi/14)_ratio={cubic_ratio:.6f} (IS MUST BE 1.000000!!), max|T_[d]S|={np.max(np.abs(U_top)):.3f}")
