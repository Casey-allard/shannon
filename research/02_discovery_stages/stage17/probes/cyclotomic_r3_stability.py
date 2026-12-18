import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
W1_LOV = np.array([1.0, T1 - 1.0, 1.0 / (T1 + 1.0), 0.0, 0.0, 1.0 / (T1 + 1.0), T1 - 1.0])

def build_zlov_mask(n, d):
    shape = (n,) * d
    top = (n - 1) // 2
    coords = np.indices(shape)
    mask = np.any((coords == top) | (coords == n - top), axis=0)
    mask[(0,) * d] = False
    return mask

def get_c7_3_witness():
    # Fast deterministic 33-set in C_7^3
    rng = np.random.default_rng(42)
    V = np.indices((7, 7, 7)).reshape(3, -1).T
    diff = np.abs(V[:, None, :] - V[None, :, :])
    adj = (np.max(np.minimum(diff, 7 - diff), axis=2) <= 1)
    np.fill_diagonal(adj, False)
    nbrs = [np.where(adj[i])[0] for i in range(343)]
    for _ in range(30):
        in_set = np.zeros(343, dtype=bool)
        deg = np.zeros(343, dtype=int)
        for v in rng.permutation(343):
            if deg[v] == 0:
                in_set[v] = True; deg[nbrs[v]] += 1
        for _ in range(4000):
            free = np.where((~in_set) & (deg == 0))[0]
            if len(free) > 0:
                v = rng.choice(free); in_set[v] = True; deg[nbrs[v]] += 1; continue
            one = np.where((~in_set) & (deg == 1))[0]
            if len(one) == 0: break
            v = rng.choice(one)
            u = [x for x in nbrs[v] if in_set[x]][0]
            in_set[u] = False; deg[nbrs[u]] -= 1
            in_set[v] = True; deg[nbrs[v]] += 1
            while True:
                free = np.where((~in_set) & (deg == 0))[0]
                if len(free) == 0: break
                w = rng.choice(free); in_set[w] = True; deg[nbrs[w]] += 1
            if np.sum(in_set) == 33:
                S = np.zeros((7, 7, 7))
                for idx in np.where(in_set)[0]:
                    S[tuple(V[idx])] = 1.0
                return S
    raise RuntimeError("Failed to find 33-set")

def get_c7_5_witness():
    w = np.array([1, 7, 5, 35, 25], dtype=int)
    grid = np.indices((7, 7, 7, 7, 7), dtype=np.int16).reshape(5, -1).T
    pts = grid[(grid @ w) % 44 == 43]
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    adj = (np.max(np.minimum(diff, 7 - diff), axis=2) <= 1)
    np.fill_diagonal(adj, False)
    alive = np.ones(len(pts), dtype=bool)
    indep = []
    while np.any(alive):
        deg = np.sum(adj & alive[None, :], axis=1)
        deg[~alive] = 999999
        u = int(np.argmin(deg))
        indep.append(u); alive[u] = False; alive[adj[u]] = False
    chosen = list(pts[indep])
    forb = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    for p in chosen:
        forb[np.ix_(*[((p[j] + np.array([-1, 0, 1])) % 7) for j in range(5)])] = True
    for fc in np.argwhere(~forb):
        if not forb[tuple(fc)]:
            chosen.append(fc)
            forb[np.ix_(*[((fc[j] + np.array([-1, 0, 1])) % 7) for j in range(5)])] = True
    S = np.zeros((7, 7, 7, 7, 7))
    for p in chosen:
        S[tuple(p)] = 1.0
    return S

# 1. DECOMPOSITION f = f_Lov + f_S0 ON REAL OPTIMAL WITNESSES C_7^1..C_7^5!
print("=== 1. EXACT ORTHOGONAL DECOMPOSITION f = f_Lov + f_S0 ON REAL OPTIMAL C_7^d WITNESSES ===")
S1 = np.zeros(7); S1[[0, 2, 4]] = 1.0
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]: S2[p] = 1.0
S3 = get_c7_3_witness()
S5 = get_c7_5_witness()

freqs = np.arange(7)
for name, S in [("C_7^1 (M=3)", S1), ("C_7^2 (M=10)", S2), ("C_7^3 (M=33)", S3), (f"C_7^5 (M={int(S5.sum())})", S5)]:
    d = S.ndim
    N = 7 ** d
    M = float(np.sum(S))
    mask_zlov = build_zlov_mask(7, d)
    mask_zlov[(0,) * d] = True
    Shat = np.fft.fftn(S)
    W_lov = np.array(1.0)
    L1_m, L2_m, L3_m = np.array(1.0), np.array(1.0), np.array(1.0)
    for _ in range(d):
        W_lov = np.multiply.outer(W_lov, W1_LOV)
        L1_m = np.multiply.outer(L1_m, 1.0 + 2 * U1 * np.cos(2 * np.pi * freqs / 7))
        L2_m = np.multiply.outer(L2_m, 1.0 + 2 * U2 * np.cos(2 * np.pi * freqs / 7))
        L3_m = np.multiply.outer(L3_m, 1.0 + 2 * U3 * np.cos(2 * np.pi * freqs / 7))

    # f = f_Lov + f_S0
    f_lov = np.fft.ifftn(np.where(mask_zlov, Shat, 0.0)).real
    f_s0 = S - f_lov
    # Subdivide S0 into B1 ({0,+-1}^d \ 0, seen by L2!) and B2 (n2>=1, n3=0, KILLED by L2!)
    coords = np.indices((7,) * d)
    n2 = np.sum((coords == 2) | (coords == 5), axis=0)
    n3 = np.sum((coords == 3) | (coords == 4), axis=0)
    B1_mask = (n3 == 0) & (n2 == 0)
    B1_mask[(0,) * d] = False
    B2_mask = (n3 == 0) & (n2 >= 1)

    e_tot = float(np.sum(np.abs(Shat) ** 2)) / N # = M
    e_dc = (M ** 2) / N
    e_z3 = float(np.sum(np.abs(Shat[n3 >= 1]) ** 2)) / N
    e_b1 = float(np.sum(np.abs(Shat[B1_mask]) ** 2)) / N
    e_b2 = float(np.sum(np.abs(Shat[B2_mask]) ** 2)) / N
    Delta = (THETA_C7 ** d) / M - 1.0
    dl_b1 = float(np.sum(W_lov[B1_mask] * np.abs(Shat[B1_mask]) ** 2)) / (M ** 2)
    dl_b2 = float(np.sum(W_lov[B2_mask] * np.abs(Shat[B2_mask]) ** 2)) / (M ** 2)

    # Compute G-LSCE ch2, ch3 defect of f_lov (unscaled & scaled to theta^d!)
    f_lov_hat = np.fft.fftn(f_lov)
    ch2_un = float(np.sum((np.fft.ifftn(f_lov_hat * L2_m).real * f_lov - f_lov) ** 2))
    ch3_un = float(np.sum((np.fft.ifftn(f_lov_hat * L3_m).real * f_lov - f_lov) ** 2))
    # Also compute exact 1-gauge WC2 m=3 defect of f_lov
    m1 = np.array(1.0 + 0j); m3 = np.array(1.0 + 0j)
    for _ in range(d):
        m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (np.pi / 7 + 2 * np.pi * freqs / 7)))
        m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3 * np.pi / 7 + 2 * np.pi * freqs / 7)))
    u1_l = np.fft.ifftn(f_lov_hat * m1)
    u3_l = np.fft.ifftn(f_lov_hat * m3)
    wc2_un = float(np.sum(np.abs(u1_l ** 3 - u3_l) ** 2)) / ((2 ** d) * M)

    print(f"  {name:16s} (Delta={Delta:.5f}):")
    print(f"    L2 energy / M: DC={e_dc/M:.4f}, Z3={e_z3/M:.4f}, B1({{0,+-1}})={e_b1/M:.5f}, B2(+-2 cav)={e_b2/M:.5f}")
    print(f"    Delta_Lov split: from B1={dl_b1:.5f} ({100*dl_b1/Delta:4.1f}%), from B2={dl_b2:.5f} ({100*dl_b2/Delta:4.1f}%)")
    print(f"    Defect of f_Lov alone: ch2/M={ch2_un/M:.4f}, ch3/M={ch3_un/M:.4f}, 1g_WC2/(2^d M)={wc2_un:.5f}")

# 2. CHECK C_5^2 AND C_5^4 EXACT ZERO OF FUSED (ALL-GAUGE WC2 + G-LSCE) AT I_5 AND I_5^2!
print("\n=== 2. EXACT ZERO CALIBRATION CHECK ON C_5^2 AND C_5^4 (I_5, I_5^2) ===")
I5_2 = np.zeros((5, 5))
for x in range(5): I5_2[x, (2 * x) % 5] = 1.0
I5_4 = np.multiply.outer(I5_2, I5_2)
phi5 = (1 + math.sqrt(5)) / 2
us5 = [1.0 / phi5, -phi5]
for name, S in [("C_5^2 (I_5)", I5_2), ("C_5^4 (I_5^2)", I5_4)]:
    d = S.ndim
    fq5 = np.arange(5)
    Shat = np.fft.fftn(S)
    # Check G-LSCE both channels
    gls = []
    for ur in us5:
        lm = np.array(1.0)
        for _ in range(d): lm = np.multiply.outer(lm, 1.0 + 2 * ur * np.cos(2 * np.pi * fq5 / 5))
        gls.append(float(np.sum((np.fft.ifftn(Shat * lm).real * S - S) ** 2)))
    # Check WC2 all 2^d gauges
    sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
    m3_max = 0.0
    for sg in sigmas:
        m1 = np.array(1.0 + 0j); m3 = np.array(1.0 + 0j)
        for j in range(d):
            th = sg[j] * np.pi / 5
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2 * np.pi * fq5 / 5)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3 * th + 2 * np.pi * fq5 / 5)))
        m3_max = max(m3_max, float(np.sum(np.abs(np.fft.ifftn(Shat * m1) ** 3 - np.fft.ifftn(Shat * m3)) ** 2)))
    print(f"  {name:14s}: G-LSCE ch1={gls[0]:.2e}, ch2={gls[1]:.2e} | WC2 max_gauge_m3={m3_max:.2e}")

# 3. CRITICAL M*(d) SWEEP: FOR CONTINUOUS SIGNED f (WITH Delta_Lov <= Delta_target), WHERE DOES FUSED (G-LSCE + ALL-GAUGE WC2) HIT ZERO?!
print("\n=== 3. CONTINUOUS SIGNED f CRITICAL M*(d) ON C_7^2 (UNCONSTRAINED FREQ, PENALIZING Delta_Lov <= Delta(M)) ===")
# Wait: for ANY continuous signed f on Z_7^2 with sum f = M, check if G-LSCE (ch1+ch2+ch3) + WC2 (all gauges) can hit 0 for M > 10!
# Recall at d=2, ch1+ch2+ch3 ALONE forces f in {0, 1} AND independent set (proved analytically!), so M MUST be <= 10!
# Let's check d=3!! Can continuous signed f on ALL of Z_7^3 (NO Z_Lov constraint, NO f>=0!) satisfy ch1+ch2+ch3 + all-gauge WC2 at M = 34, 35, 36.5?!
rng = np.random.default_rng(99)
d = 3
N = 343
shape = (7, 7, 7)
L_m = []
for ur in [U1, U2, U3]:
    lm = np.array(1.0)
    for _ in range(d): lm = np.multiply.outer(lm, 1.0 + 2 * ur * np.cos(2 * np.pi * freqs / 7))
    L_m.append(lm)
sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
D1_m, D3_m = [], []
for sg in sigmas:
    m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
    for j in range(d):
        th = sg[j] * np.pi / 7
        m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7)))
        m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3 * th + 2 * np.pi * freqs / 7)))
    D1_m.append(m1); D3_m.append(m3)

for M_t in [33.0, 34.0, 36.5173]:
    def loss_full(x_flat):
        x = x_flat.reshape(shape)
        # Fix sum(f) = M_t by shifting mean
        f = x + (M_t - float(np.sum(x))) / N
        fhat = np.fft.fftn(f)
        tot = 0.0
        g = np.zeros(shape)
        for lm in L_m:
            Lf = np.fft.ifftn(fhat * lm).real
            res = Lf * f - f
            tot += float(np.sum(res ** 2))
            g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
        w_g = 1.0 / len(sigmas)
        for m1, m3 in zip(D1_m, D3_m):
            u1 = np.fft.ifftn(fhat * m1)
            u3 = np.fft.ifftn(fhat * m3)
            diff = u1 ** 3 - u3
            tot += w_g * float(np.sum(np.abs(diff) ** 2))
            w1 = 3.0 * np.conj(u1) ** 2 * diff
            g += w_g * (2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
                        - 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real)
        g = g - float(np.mean(g))
        return tot, g.ravel()

    best = 1e99
    best_f = None
    # Start near S3 scaled AND random
    for trial in range(4):
        x0 = (S3 * (M_t / 33.0) + rng.normal(0, 0.05, shape)).ravel() if trial == 0 else rng.normal(0, 0.4, N)
        res = minimize(loss_full, x0, jac=True, method='L-BFGS-B', options={'maxiter': 500})
        if res.fun < best:
            best = res.fun
            x = res.x.reshape(shape)
            best_f = x + (M_t - float(np.sum(x))) / N
    print(f"  C_7^3 ALL-FREQ (sum f={M_t:7.4f}): best_loss={best:.4e} | f in [{best_f.min():.3f}, {best_f.max():.3f}] | ||f||_2^2={np.sum(best_f**2):.3f}")

print(f"\nDone in {time.time()-t0:.2f}s")
