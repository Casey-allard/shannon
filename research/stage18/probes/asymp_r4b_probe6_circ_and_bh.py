#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 6:
THE DECISIVE HIGH-d WAVE TEST (d=2..6):
  1. Test circulant & negacyclic bidiagonal tilted bases B_circ(d), B_neg(d) (columns: 3 on diag, +-1 on subdiag)
     for d = 2, 3, 4, 5, 6! (Note: B_neg(2) IS Mind 3's exact f_2* generator B_2!)
  2. Polish B_circ(d), B_neg(d) (and multi-start perturbed versions) at d=3, 4, 5, 6 across all 4 alphas!
  3. Properly recover d=3 C_3 x {-I} (3.275821 at alpha=0.60) and homotopy BOTH DOWN to alpha_*/0.556 and UP to 0.75!
  4. Ruthless d=3 basin-hopping (60 diverse chiral/Fourier/random-jump restarts + pairwise-swap kicks + L-BFGS-B)
     specifically targeting > 3.313824 at alpha_* and < s_2 = 0.194034 on M_3!
  5. Test d=6 (N=117,649!) fast factorized MM from B_neg(6), B_2^{x3}, and cyclic/subgroup waves at alpha_* and 0.60!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()

u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta7 = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta7) / 2.0
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
w1 = (1.0 + 2.0 * u1 * np.cos(2.0 * np.pi / 7.0)) / (1.0 + 2.0 * u1)
w2 = (1.0 + 2.0 * u1 * np.cos(4.0 * np.pi / 7.0)) / (1.0 + 2.0 * u1)
W_TAB = np.array([1.0, w1, w2, 0.0, 0.0, w2, w1])
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L(p, alpha, d):
    arr = p.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def mm_fast(p0, alpha, d, iters=500, eps_leak=0.0):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for it in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
        if eps_leak > 0.0 and (it + 1) % 150 == 0 and it + 150 < iters:
            p = (1.0 - eps_leak) * p + eps_leak / len(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def polish_full(p0, alpha, d, maxiter=600):
    N = 7 ** d
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-15: return 1e10, -np.ones_like(x)
        p = x / s
        Lp = apply_L(p, alpha, d)
        v = (th ** d) * float(np.dot(p, Lp))
        gp = (th ** d) * 2.0 * Lp
        return v, (gp - float(np.dot(gp, p))) / s
    res = minimize(obj, p0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-13})
    p = res.x / np.sum(res.x)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def det_mod7(B):
    return int(round(np.linalg.det(B))) % 7


def eval_B(B):
    d = B.shape[0]
    grid = np.meshgrid(*([[-1, 0, 1]] * d), indexing="ij")
    E = np.stack([g.ravel() for g in grid], axis=1)
    hw = np.sum(E != 0, axis=1)
    Xi = (E @ B.T) % 7
    nz = hw > 0
    Xi_nz, hw_nz = Xi[nz], hw[nz]
    k3 = np.sum((Xi_nz == 3) | (Xi_nz == 4), axis=1)
    n_k0 = int(np.sum(k3 == 0))
    n_k1 = int(np.sum(k3 == 1))
    k1_mask = (k3 == 1)
    W_vals = np.where((Xi_nz[k1_mask] == 3) | (Xi_nz[k1_mask] == 4), 1.0, W_TAB[Xi_nz[k1_mask]])
    s_red = float(np.sum((u1 ** (2 * hw_nz[k1_mask])) * np.prod(W_vals, axis=1))) / (d * (1.0 + 2.0 * u1)) if np.any(k1_mask) else 0.0
    return det_mod7(B), n_k0, n_k1, gamma_lov - s_red


def build_tilted_p(B, c=u1):
    d = B.shape[0]
    pts = np.indices((7,) * d).reshape(d, -1).T
    Y = (pts @ B) % 7
    p = np.prod(1.0 + 2.0 * c * np.cos(2.0 * np.pi * Y / 7.0), axis=1)
    p = np.maximum(p, 0.0)
    return p / np.sum(p)


print("=== 1. CIRCULANT & NEGACYCLIC BIDIAGONAL TILTED BASES B_circ(d), B_neg(d) FOR d=2..6 ===")
rng = np.random.default_rng(1818)
for d in [2, 3, 4, 5, 6]:
    # B_circ: col j has 3 at j, 1 at (j+1)%d
    B_circ = np.zeros((d, d), dtype=int)
    B_neg = np.zeros((d, d), dtype=int)
    for j in range(d):
        B_circ[j, j] = 3
        B_circ[(j + 1) % d, j] = 1
        B_neg[j, j] = 3
        B_neg[(j + 1) % d, j] = 1 if j + 1 < d else 6
    # Also try B_shift2: 3 at j, 2 at (j+1)%d (negacyclic)
    B_neg2 = np.zeros((d, d), dtype=int)
    for j in range(d):
        B_neg2[j, j] = 3
        B_neg2[(j + 1) % d, j] = 2 if j + 1 < d else 5

    for label, B in [("B_circ(3,1)", B_circ), ("B_neg(3,1)", B_neg), ("B_neg(3,2)", B_neg2)]:
        dt, nk0, nk1, s_raw = eval_B(B)
        print(f"  d={d} {label:12s}: det%7={dt}, n_k0={nk0:3d}/{3**d-1}, n_k1={nk1:3d}/{3**d-1}, s_raw={s_raw:.6f}")
        if d <= 5 or (d == 6 and nk0 == 0):
            # Build pB (both u1 and boosted c=0.60!) and polish!
            for c_val in ([u1, 0.60] if d <= 5 else [0.60]):
                pB = build_tilted_p(B, c=c_val)
                iters = 800 if d <= 3 else (500 if d == 4 else (250 if d == 5 else 120))
                v_as, p_as = mm_fast(pB + 1e-3 / (7 ** d), astar, d, iters=iters)
                if d <= 4:
                    v_as, p_as = polish_full(p_as, astar, d, maxiter=600)
                phi_as = (1.0 / v_as) ** (1.0 / d)
                # Also check 0.556 and 0.60 for promising ones!
                mark = " ***BEAT 3.313824!!***" if phi_as > 3.3138241 + 1e-7 else ""
                if phi_as > 3.3130 or d >= 5:
                    v_556, _ = mm_fast(p_as, 0.556, d, iters=iters // 2)
                    if d <= 4:
                        v_556, _ = polish_full(p_as, 0.556, d, maxiter=400)
                    v_60, _ = mm_fast(pB + 1e-3 / (7 ** d), 0.60, d, iters=iters)
                    if d <= 4:
                        v_60, _ = polish_full(p_as, 0.60, d, maxiter=400)
                    print(f"      c={c_val:.3f} -> a*:{phi_as:.10f} | .556:{(1/v_556)**(1/d):.10f} | .60:{(1/v_60)**(1/d):.8f} (nnz={np.sum(p_as>1e-5)}){mark}")

# === 2. EXACT RECOVERY & HOMOTOPY OF d=3 C_3 x {-I} (3.275821 AT alpha=0.60!) ===
print("\n=== 2. EXACT HOMOTOPY OF d=3 C_3 x {-I} (3.275821 AT a=0.60) DOWN TO a_* AND 0.556 ===")
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
pts_t = [tuple(int(v) for v in row) for row in pts3]
pt2i = {pt: i for i, pt in enumerate(pts_t)}
gens_c3 = [lambda p: (p[1], p[2], p[0]), lambda p: ((-p[0])%7, (-p[1])%7, (-p[2])%7)]
oid = np.full(343, -1, dtype=int); orbs = []
for i in range(343):
    if oid[i] != -1: continue
    id_cur = len(orbs); st = [i]; oid[i] = id_cur; mem = []
    while st:
        u = st.pop(); mem.append(u)
        for gn in gens_c3:
            v = pt2i[gn(pts_t[u])]
            if oid[v] == -1: oid[v] = id_cur; st.append(v)
    orbs.append(np.array(mem))
sz = np.array([len(o) for o in orbs], dtype=float)
# Build exact reduced matrix for C_3 x {-I} at 0.60 and find 3.2758205!
strides3 = np.array([49, 7, 1])
grid3 = np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij")
offs3 = np.stack([g.ravel() for g in grid3], axis=1)
hw3 = np.sum(offs3 != 0, axis=1)
reps = np.array([o[0] for o in orbs])
nbrs = (pts3[reps][:, None, :] + offs3[None, :, :]) % 7
nbr_orb = oid[np.sum(nbrs * strides3[None, None, :], axis=2)]
R60 = np.zeros((len(orbs), len(orbs)))
wts60 = 0.60 ** hw3
for ia in range(len(orbs)):
    np.add.at(R60[ia], nbr_orb[ia], wts60)
M60 = 0.5 * (R60 / sz[None, :] + (R60 / sz[None, :]).T)
# 40 fast starts on 60x60 matrix!
Q = rng.exponential(1.0, size=(40, len(orbs)))
Q[20:] = (rng.random((20, len(orbs))) < 0.25) * rng.random((20, len(orbs))) + 1e-3
Q /= np.sum(Q, axis=1, keepdims=True)
for _ in range(1500):
    Q = Q / np.maximum(Q @ M60, 1e-30)
    Q /= np.sum(Q, axis=1, keepdims=True)
best_idx = int(np.argmin(np.sum(Q * (Q @ M60), axis=1)))
q60 = Q[best_idx]
p_hom = np.zeros(343)
for k, o in enumerate(orbs): p_hom[o] = q60[k] / sz[k]
v60, p_hom = polish_full(p_hom, 0.60, 3, 700)
print(f"  Recovered alpha=0.600000: Phi_3^(1/3)={(1/v60)**(1/3):.10f} (nnz={np.sum(p_hom>1e-5)})")
# Homotopy UP to 0.75
p_up = p_hom.copy()
for a_st in [0.65, 0.70, 0.75]:
    vu, p_up = polish_full(p_up + 1e-4 / 343.0, a_st, 3, 600)
    print(f"    UP -> alpha={a_st:.6f}: Phi_3^(1/3)={(1/vu)**(1/3):.10f}, nnz={np.sum(p_up>1e-5)}")
# Homotopy DOWN to 0.556
p_dn = p_hom.copy()
for a_st in [0.585, 0.575, 0.568, 0.562, astar, 0.557, 0.556]:
    vd, p_dn = polish_full(p_dn + 1e-4 / 343.0, a_st, 3, 700)
    phi_d = (1.0 / vd) ** (1.0 / 3.0)
    mark = " ***BEATS 3.313824!!***" if (abs(a_st - astar) < 1e-6 and phi_d > 3.3138241 + 1e-7) else ""
    print(f"    DN -> alpha={a_st:.6f}: Phi_3^(1/3)={phi_d:.10f}, nnz={np.sum(p_dn>1e-5)}{mark}")

# === 3. RUTHLESS d=3 BASIN-HOPPING AT alpha_* (ESCAPING PRODUCT ATTRACTORS!) ===
print("\n=== 3. RUTHLESS d=3 BASIN-HOPPING AT alpha_* (80 DIVERSE FULL-SPACE STARTS!) ===")
# Include:
#   - Random 3D k=1 Fourier wave packets (weight 2 & 3!)
#   - Random sparse subsets of sizes 20..120
#   - High-temperature MM annealing (multiplicative noise kicks!)
P0 = np.zeros((80, 343))
for i in range(40):
    # Random k=1 Fourier wave packets!
    f_hat = np.zeros((7, 7, 7), dtype=complex)
    f_hat[0, 0, 0] = 1.0
    n_m = int(rng.integers(3, 15))
    for _ in range(n_m):
        pos = int(rng.integers(0, 3))
        xi = [int(rng.choice([0, 1, 6, 2, 5])) for _ in range(3)]
        xi[pos] = int(rng.choice([3, 4]))
        xi = tuple(xi)
        nxi = tuple((-x) % 7 for x in xi)
        amp = rng.uniform(0.2, 0.8) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        f_hat[xi] += amp; f_hat[nxi] += np.conj(amp)
    w = np.real(np.fft.ifftn(f_hat)).ravel()
    P0[i] = np.maximum(w, 0.0) ** rng.uniform(1.0, 2.5) + 1e-5
for i in range(40, 80):
    frac = rng.uniform(0.08, 0.45)
    P0[i] = (rng.random(343) < frac) * rng.exponential(1.0, size=343) + 1e-4

P0 /= np.sum(P0, axis=1, keepdims=True)
# Batched MM with temperature kicks!
P = P0.copy()
for it in range(1500):
    arr = P.reshape((80, 7, 7, 7))
    out = arr
    for ax in (1, 2, 3):
        out = out + astar * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    LP = out.reshape(80, 343)
    P = P / np.maximum(LP, 1e-30)
    P /= np.sum(P, axis=1, keepdims=True)
    if it in (300, 600, 900):
        P = 0.995 * P + 0.005 * rng.exponential(1.0, size=P.shape) / 343.0
        P /= np.sum(P, axis=1, keepdims=True)

arr = P.reshape((80, 7, 7, 7))
out = arr
for ax in (1, 2, 3):
    out = out + astar * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
vals = np.sum(P * out.reshape(80, 343), axis=1)
order = np.argsort(vals)
top_phis = []
best_p3_bh = None
for idx in order[:10]:
    vp, pp = polish_full(P[idx], astar, 3, maxiter=800)
    phi_p = (1.0 / vp) ** (1.0 / 3.0)
    top_phis.append((phi_p, int(np.sum(pp > 1e-5)), pp))
top_phis.sort(key=lambda t: -t[0])
for rk, (ph, nz, _) in enumerate(top_phis[:6]):
    mark = " ***BEATS 3.313824!!***" if ph > 3.3138241 + 1e-7 else ""
    print(f"  BH #{rk+1}: Phi_3(a*)^(1/3) = {ph:.10f}, nnz={nz}/343{mark}")

print(f"\nDone in {time.time() - t0:.2f}s")
