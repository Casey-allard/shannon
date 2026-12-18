import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
W1_LOV = np.array([1.0, T1 - 1.0, 1.0 / (T1 + 1.0), 0.0, 0.0, 1.0 / (T1 + 1.0), T1 - 1.0])
freqs = np.arange(7)

# 1. CHECK IF ANY POINT IN THE ENTIRE P((0,0,3))=0 FACE OF SYMMETRIC D_opt(C_7^3) SURVIVES ALL 63 HYBRID CHANNELS!
print("=== 1. EXHAUSTIVE SEARCH OVER P((0,0,3))=0 FACE OF SYMMETRIC D_opt(C_7^3) vs ALL 63 HYBRID CHANNELS ===")
d = 3; shape = (7, 7, 7); N = 343; M3 = THETA_C7 ** 3
W_lov3 = np.multiply.outer(np.multiply.outer(W1_LOV, W1_LOV), W1_LOV)
orbits = {}
for idx in np.ndindex(shape):
    if W_lov3[idx] > 1e-12: continue
    key = tuple(sorted(min(c, 7 - c) for c in idx))
    orbits.setdefault(key, []).append(idx)
orb_keys = sorted(orbits.keys())
shifts_h = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
A_sym = np.zeros((4, len(orb_keys)))
b_sym = np.array([N / M3 - 1.0, -1.0, -1.0, -1.0])
for si, ev in enumerate(shifts_h):
    for oi, key in enumerate(orb_keys):
        A_sym[si, oi] = sum(math.cos(2 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0) for xi in orbits[key])
A_z0 = np.vstack([A_sym, np.eye(1, len(orb_keys))])
b_z0 = np.append(b_sym, 0.0)
rng = np.random.default_rng(7)
z0_verts = []
for _ in range(60):
    rr = linprog(rng.normal(0, 1, len(orb_keys)), A_eq=A_z0, b_eq=b_z0, bounds=(0, 1.0), method='highs')
    if rr.success and not any(np.linalg.norm(rr.x - u) < 1e-6 for u in z0_verts):
        z0_verts.append(rr.x)

# Precompute distinct symmetric hybrid channels (up to perm of coords: 19 distinct non-(1,1,1) channels in {0,u1,u2,u3}^3)
lam_list = [0.0, U1, U2, U3]
w_list = [np.array([1.0 + 2.0 * lam * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]) / (1.0 + 2.0 * lam) for lam in lam_list]
hyb_ch = []
for r0 in range(4):
    for r1 in range(r0, 4):
        for r2 in range(r1, 4):
            if (r0, r1, r2) == (1, 1, 1): continue
            Wr = np.multiply.outer(np.multiply.outer(w_list[r0], w_list[r1]), w_list[r2])
            Dr = (7.0 ** 3) / ((1 + 2 * lam_list[r0]) * (1 + 2 * lam_list[r1]) * (1 + 2 * lam_list[r2]) * M3) - 1.0
            if abs(Dr) < 1e-10: continue
            hyb_ch.append(((r0, r1, r2), np.abs(Wr), abs(Dr)))

def eval_vec_min_hyb(vec):
    P = np.zeros(shape); P[0, 0, 0] = 1.0
    for oi, key in enumerate(orb_keys):
        for xi in orbits[key]: P[xi] = max(0.0, vec[oi])
    a_abs = np.sqrt(P)
    active = (a_abs > 1e-6)
    active[0, 0, 0] = False # exclude DC (which is tautologically >= 1 by Level-1 quadratic eq!)
    worst = 999.0; winfo = None
    for ch, absWr, absDr in hyb_ch:
        br = absWr * a_abs; br[0, 0, 0] = 0.0
        cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
        rats = cub[active] / (absDr * a_abs[active])
        mr = float(np.min(rats))
        if mr < worst:
            worst = mr; winfo = (ch, tuple(int(x) for x in np.argwhere(active)[int(np.argmin(rats))]))
    return worst, winfo

# Sample 200 random convex combinations of the 18 vertices to see if ANY point survives >= 1.0!
best_surv = 0.0; best_info = None; best_v = None
for trial in range(200):
    if trial < len(z0_verts):
        v = z0_verts[trial]
    elif trial < 100:
        # Random pair/triple mix
        k = rng.integers(2, 5)
        idxs = rng.choice(len(z0_verts), size=k, replace=False)
        wts = rng.dirichlet(np.ones(k))
        v = sum(wts[i] * z0_verts[idxs[i]] for i in range(k))
    else:
        wts = rng.dirichlet(np.ones(len(z0_verts)))
        v = sum(wts[i] * z0_verts[i] for i in range(len(z0_verts)))
    r, info = eval_vec_min_hyb(v)
    if r > best_surv:
        best_surv = r; best_info = info; best_v = v
print(f"  Max survival across 200 Dirichlet/edge samples of P((0,0,3))=0 face: min_pt = {best_surv:.5f} at {best_info}")
print(f"    best_v orbits: {[(orb_keys[i], round(float(best_v[i]), 5)) for i in range(len(orb_keys))]}")

# 2. CHECK P_+(C_7^d) = {f >= 0 : L^(1) f == 1} WITH REAL-IS WARM STARTS AT d=1, 2, 3 AND COMPARE TO f_lov^d!
print("\n=== 2. NONNEGATIVE LOVASZ-TILING POLYTOPE P_+(C_7^d): REAL-IS WARM-STARTED MAX ||f||_2^2 / theta^d ===")
# Get real 10-set and 33-set
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]: S2[p] = 1.0
# Quick 33-set in C_7^3
V3 = np.indices((7, 7, 7)).reshape(3, -1).T
diff3 = np.minimum(np.abs(V3[:, None, :] - V3[None, :, :]), 7 - np.abs(V3[:, None, :] - V3[None, :, :]))
adj3 = (np.max(diff3, axis=2) <= 1); np.fill_diagonal(adj3, False)
nbrs3 = [np.where(adj3[i])[0] for i in range(343)]
rng3 = np.random.default_rng(42)
S3 = None
for _ in range(30):
    in_s = np.zeros(343, dtype=bool); deg = np.zeros(343, dtype=int)
    for v in rng3.permutation(343):
        if deg[v] == 0: in_s[v] = True; deg[nbrs3[v]] += 1
    for _ in range(4000):
        free = np.where((~in_s) & (deg == 0))[0]
        if len(free) > 0: v = rng3.choice(free); in_s[v] = True; deg[nbrs3[v]] += 1; continue
        one = np.where((~in_s) & (deg == 1))[0]
        if len(one) == 0: break
        v = rng3.choice(one); u = [x for x in nbrs3[v] if in_s[x]][0]
        in_s[u] = False; deg[nbrs3[u]] -= 1; in_s[v] = True; deg[nbrs3[v]] += 1
        while True:
            free = np.where((~in_s) & (deg == 0))[0]
            if len(free) == 0: break
            w = rng3.choice(free); in_s[w] = True; deg[nbrs3[w]] += 1
        if np.sum(in_s) == 33:
            S3 = in_s.astype(float); break
    if S3 is not None: break

for d_p, S_real in [(2, S2.ravel()), (3, S3)]:
    shape_p = (7,) * d_p; N_p = 7 ** d_p; M_p = THETA_C7 ** d_p
    coords_p = np.indices(shape_p).reshape(d_p, -1).T
    cdiff_p = np.minimum(np.abs(coords_p[:, None, :] - coords_p[None, :, :]), 7 - np.abs(coords_p[:, None, :] - coords_p[None, :, :]))
    L1_mat = np.where(np.max(cdiff_p, axis=2) <= 1, U1 ** np.sum(cdiff_p, axis=2), 0.0)
    b_ones = np.ones(N_p)

    # Start Frank-Wolfe directly from S_real!
    f_cur = S_real.copy()
    for _ in range(25):
        res = linprog(-f_cur, A_eq=L1_mat, b_eq=b_ones, bounds=(0, 1.0), method='highs')
        if np.linalg.norm(res.x - f_cur) < 1e-9:
            break
        f_cur = res.x
    rho_warm = float(np.sum(f_cur ** 2)) / M_p
    n1 = int(np.sum(f_cur > 0.999)); n0 = int(np.sum(f_cur < 1e-6)); nf = N_p - n1 - n0
    # Also check: how many entries of S_real stay = 1 inside f_cur?
    ov = float(np.dot(f_cur, S_real)) / float(np.sum(S_real))
    print(f"  d={d_p} WARM-START from real IS ({int(S_real.sum())}): rho_+(d) = {rho_warm:.6f} (rho^(1/d)={rho_warm**(1/d_p):.6f}) | "
          f"defect 1-rho_+ = {1-rho_warm:.6f} | {n1} ones, {nf} frac, {n0} zeros | overlap with S_real={ov:.4f}")

# 3. ALSO CHECK d=4 P_+(C_7^4) VIA FAST SPARSE/GRADIENT PROJECTION OR NONNEGATIVE L-BFGS-B ON Z_Lov(C_7^4)!
print("\n=== 3. CHECK P_+(C_7^4) VIA PENALIZED NONNEGATIVE MAXIMIZATION OF ||f||_2^2 ON Z_Lov(C_7^4) ===")
d = 4; shape = (7, 7, 7, 7); N = 2401; M4 = THETA_C7 ** 4
L1_m = np.array(1.0)
for _ in range(4): L1_m = np.multiply.outer(L1_m, 1.0 + 2 * U1 * np.cos(2 * np.pi * freqs / 7.0))
# Minimize -||f||_2^2 / M4 + pen * ||L1 f - 1||_2^2 subject to 0 <= f <= 1!
def obj_d4(f_flat, pen):
    f = f_flat.reshape(shape)
    Lf = np.fft.ifftn(np.fft.fftn(f) * L1_m).real
    res = Lf - 1.0
    val = -float(np.sum(f * f)) / M4 + pen * float(np.sum(res * res))
    g = -2.0 * f / M4 + 2.0 * pen * np.fft.ifftn(np.fft.fftn(res) * L1_m).real
    return val, g.ravel()

best_rho4 = 0.0; best_res4 = 1e9
for trial in range(4):
    # Initialize from sparse binary-like seed
    f_init = (rng.uniform(0, 1, N) < (M4 / N)).astype(float)
    f_cur = f_init
    for pen in [1.0, 20.0, 500.0, 10000.0]:
        res = minimize(obj_d4, f_cur, args=(pen,), jac=True, method='L-BFGS-B', bounds=[(0.0, 1.0)] * N, options={'maxiter': 200})
        f_cur = res.x
    f = f_cur.reshape(shape)
    Lf = np.fft.ifftn(np.fft.fftn(f) * L1_m).real
    l_err = math.sqrt(float(np.mean((Lf - 1.0) ** 2)))
    rho4 = float(np.sum(f * f)) / M4
    print(f"  d=4 trial {trial}: rho_+(4)={rho4:.5f} (rho^(1/4)={rho4**0.25:.5f}), RMS(L1 f - 1)={l_err:.3e}, sum(f)/M4={f.sum()/M4:.5f}")
    if l_err < 1e-3 and rho4 > best_rho4:
        best_rho4 = rho4; best_res4 = l_err

# Also check d=2, 3 with the EXACT same L-BFGS-B continuation to verify it matches the LP exact optimum!
for d_chk in [2, 3]:
    sh = (7,) * d_chk; N_c = 7 ** d_chk; Mc = THETA_C7 ** d_chk
    Lm = np.array(1.0)
    for _ in range(d_chk): Lm = np.multiply.outer(Lm, 1.0 + 2 * U1 * np.cos(2 * np.pi * freqs / 7.0))
    def obj_c(ff, pen):
        f = ff.reshape(sh); Lf = np.fft.ifftn(np.fft.fftn(f) * Lm).real; r = Lf - 1.0
        return -float(np.sum(f*f))/Mc + pen*float(np.sum(r*r)), (-2*f/Mc + 2*pen*np.fft.ifftn(np.fft.fftn(r)*Lm).real).ravel()
    f_cur = (rng.uniform(0, 1, N_c) < (Mc / N_c)).astype(float)
    for pen in [1.0, 20.0, 500.0, 10000.0]:
        f_cur = minimize(obj_c, f_cur, args=(pen,), jac=True, method='L-BFGS-B', bounds=[(0.0, 1.0)] * N_c, options={'maxiter': 200}).x
    Lf = np.fft.ifftn(np.fft.fftn(f_cur.reshape(sh)) * Lm).real
    print(f"  [Check d={d_chk}]: rho_+={np.sum(f_cur**2)/Mc:.5f}, RMS(L1 f - 1)={math.sqrt(np.mean((Lf-1)**2)):.3e}")

print(f"\nDone in {time.time()-t0:.2f}s")
