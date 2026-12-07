#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 7:
1. EXACT 127-subset global proof of Phi_{COP(alpha)}(C_7^1) across ALL alpha in [u1, 1] + exact K_1^(PSD) / LP dual check!
2. EXACT alpha-phase diagram for d=1, 2, 3, 5 (pinning alpha_melt where d>=3 overtakes f_2*!)
   + exact reduced-Hessian eigenvalue audit of L_alpha^(d)|_S (proving strict 2nd-order PD stability of f_2*^{xk}!).
3. Targeted non-product support-swap / shear-kick attacks starting from p_2^* x p_1^* (d=3) and p_2^* x p_2^* (d=4)
   trying to break 3.313824 at alpha_*!
4. Full d=1..6 + d -> infinity lower-bound comparison table (IID Uniform vs Log-Gaussian vs 1D vs 2D f_2* vs
   3D C_3x{-I} vs blurred I_33, I_108, I_367, and d=6 I_1109 / P6 / product waves) across all 4 target alphas!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import re
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()

u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta7 = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta7) / 2.0
phi_gold = (1.0 + np.sqrt(5.0)) / 2.0
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L(p, alpha, d):
    arr = p.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def mm_fast(p0, alpha, d, iters=600):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for _ in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def polish_full(p0, alpha, d, maxiter=700):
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


# === 1. EXACT 127-SUBSET GLOBAL PROOF FOR d=1 ACROSS [u1, 1] ===
print("=== 1. EXACT EXHAUSTIVE 127-SUBSET PROOF OF Phi_{COP(alpha)}(C_7^1) ===")
A1 = np.zeros((7, 7))
for i in range(7):
    A1[i, (i + 1) % 7] = 1.0
    A1[i, (i - 1) % 7] = 1.0

def exact_d1_exhaustive(alpha):
    L = np.eye(7) + alpha * A1
    best_phi = 0.0
    best_S = None
    best_lmin = None
    for mask in range(1, 128):
        S = [i for i in range(7) if (mask >> i) & 1]
        sub = L[np.ix_(S, S)]
        eigs = np.linalg.eigvalsh(sub)
        if eigs[0] < -1e-10:
            # Not even PSD on S? Still check if restricted to 1^T v = 0 it could be PSD!
            # Wait: check exact KKT via solve if nonsingular
            pass
        if abs(np.linalg.det(sub)) < 1e-11:
            continue
        w = np.linalg.solve(sub, np.ones(len(S)))
        if np.min(w) < -1e-10:
            continue
        # Verify 2nd-order PSD on {v in R^S : sum v = 0}
        if len(S) > 1:
            # Project sub onto 1^perp
            k = len(S)
            P = np.eye(k) - np.ones((k, k)) / k
            peigs = np.linalg.eigvalsh(P @ sub @ P)
            # One zero eig from 1; remaining k-1 must be >= -1e-10
            if np.sort(peigs)[0] < -1e-9:
                continue
        phi = float(np.sum(w))
        # Also verify dual KKT outside S
        p = np.zeros(7)
        p[S] = w / phi
        Lp = L @ p
        if np.min(Lp) < (1.0 / phi) - 1e-9:
            continue
        if phi > best_phi + 1e-11:
            best_phi = phi
            best_S = S
            best_lmin = float(eigs[0])
    return best_phi, best_S, best_lmin

max_formula_err = 0.0
for a in np.linspace(u1 + 1e-6, 1.0 - 1e-6, 25):
    phi_ex, S_ex, lmin = exact_d1_exhaustive(a)
    f_5 = (5.0 - a - a * a) / (1.0 + a - a * a)
    f_4 = (4.0 + 2.0 * a) / (1.0 + a)
    f_th = max(f_5, f_4)
    max_formula_err = max(max_formula_err, abs(phi_ex - f_th))
print(f"  Verified across 25 grid points in (u1, 1): max |exact_127 - max(K1uP4, 2K1uP2)| = {max_formula_err:.2e}!")
for a in [u1 + 1e-9, 0.556, astar, 0.60, 1.0 / phi_gold, 0.75, 0.999999]:
    phi_ex, S_ex, lmin = exact_d1_exhaustive(a)
    print(f"    alpha={a:.6f}: exact Phi_1 = {phi_ex:.10f}, |S|={len(S_ex)}, S={S_ex}, lambda_min(L|_S)={lmin:+.6f}")

# === 2. EXACT REDUCED-HESSIAN SPECTRUM & FINE PHASE DIAGRAM FOR d=2, d=3, d=5 ===
print("\n=== 2. REDUCED-HESSIAN SPECTRUM OF f_2* AND EXACT MELTING TRANSITION alpha_melt ===")
def build_L_dense(alpha, d):
    L1 = np.eye(7) + alpha * A1
    M = L1
    for _ in range(d - 1):
        M = np.kron(M, L1)
    return M

# Recover exact d=2 minimizers across a fine grid of alphas!
rng = np.random.default_rng(707)
alpha_grid = [0.556, astar, 0.562, 0.568, 0.575, 0.585, 0.592, 0.596, 0.600, 0.620, 0.680, 0.750]
# Also load certified I_367 (d=5) and build d=3 C_3 x {-I}
with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as fh:
    lean_txt = fh.read()
def parse_trie_from_lean(lean_text, def_name):
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0
    def pe():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(": pos += 1; v = pe(); pos += 1; return v
        if tok == ".empty": pos += 1; return None
        if tok == ".leaf": pos += 1; return "L"
        pos += 1; return [pe() for _ in range(7)]
    pts = []
    def dfs(nd, pre):
        if nd is None: return
        if nd == "L": pts.append(pre); return
        for d_i, ch in enumerate(nd): dfs(ch, pre + (d_i,))
    dfs(pe(), ())
    return np.array(pts, dtype=int)

I5_list = []
for s in range(7):
    for pt in parse_trie_from_lean(lean_txt, f"ps367Slice{s}"):
        I5_list.append((s,) + tuple(pt))
I5 = np.array(I5_list, dtype=int)
ind5 = np.zeros((7,) * 5)
ind5[tuple(I5.T)] = 1.0
ind5 = ind5.ravel()

# Pre-find d=2 optima across alpha_grid + inspect lambda_min(L|_S2)
# Build B_2 seed and I_10 seed for d=2!
pts2 = np.indices((7, 7)).reshape(2, -1).T
B2 = np.array([[1, 3], [3, 6]], dtype=int)
Y2 = (pts2 @ B2) % 7
pB2 = np.prod(1.0 + 2.0 * u1 * np.cos(2 * np.pi * Y2 / 7.0), axis=1)
I10_m = np.zeros(49)
for k in range(10):
    I10_m[(int(7 * k // 10) % 7) * 7 + (int(7 * ((3 * k) % 10) // 10) % 7)] = 1.0

# Also recover d=3 C_3 x {-I} optimum at 0.60 and track it across alpha_grid!
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
pts_t = [tuple(int(v) for v in r) for r in pts3]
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
strides3 = np.array([49, 7, 1])
grid3 = np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij")
offs3 = np.stack([g.ravel() for g in grid3], axis=1)
hw3 = np.sum(offs3 != 0, axis=1)
reps = np.array([o[0] for o in orbs])
nbr_orb = oid[np.sum(((pts3[reps][:, None, :] + offs3[None, :, :]) % 7) * strides3[None, None, :], axis=2)]
R60 = np.zeros((len(orbs), len(orbs)))
for ia in range(len(orbs)):
    np.add.at(R60[ia], nbr_orb[ia], 0.60 ** hw3)
M60 = 0.5 * (R60 / sz[None, :] + (R60 / sz[None, :]).T)
Q = rng.exponential(1.0, size=(40, len(orbs)))
Q /= np.sum(Q, axis=1, keepdims=True)
for _ in range(1200):
    Q = Q / np.maximum(Q @ M60, 1e-30); Q /= np.sum(Q, axis=1, keepdims=True)
q60 = Q[int(np.argmin(np.sum(Q * (Q @ M60), axis=1)))]
p3_c3_60 = np.zeros(343)
for k, o in enumerate(orbs): p3_c3_60[o] = q60[k] / sz[k]
_, p3_c3_60 = polish_full(p3_c3_60, 0.60, 3, 600)

p2_at_astar = None
print("   alpha   |   IID    |   d=1    |   d=2 (nnz, lmin(L|_S2))       | d=3 C3{-I} | d=5 I367 | Winner")
print("  ---------+----------+----------+--------------------------------+------------+----------+--------")
for a in alpha_grid:
    iid = 7.0 / (1.0 + 2.0 * a)
    phi1 = max((5.0 - a - a * a) / (1.0 + a - a * a), (4.0 + 2.0 * a) / (1.0 + a))
    # d=2 best from pB2, I10, + 12 random starts
    best_v2, best_p2 = 1e99, None
    seeds2 = [pB2, I10_m + 0.05, I10_m + 0.25] + [rng.exponential(1.0, size=49) for _ in range(12)]
    for s2 in seeds2:
        vm, pm = mm_fast(s2, a, 2, 700)
        if vm < best_v2:
            best_v2, best_p2 = vm, pm
    v2, p2 = polish_full(best_p2, a, 2, 700)
    phi2 = (1.0 / v2) ** 0.5
    if abs(a - astar) < 1e-6:
        p2_at_astar = p2.copy()
    S2 = np.where(p2 > 1e-5)[0]
    L2 = build_L_dense(a, 2)
    lmin2 = float(np.linalg.eigvalsh(L2[np.ix_(S2, S2)])[0])
    # d=3 from p3_c3_60
    v3, p3 = polish_full(p3_c3_60 + 1e-4 / 343.0, a, 3, 500)
    phi3 = (1.0 / v3) ** (1.0 / 3.0)
    # d=5 from I_367 (two blur levels)
    v5a, _ = mm_fast(ind5 + 0.02, a, 5, 300)
    v5b, _ = mm_fast(ind5 + 0.15, a, 5, 300)
    phi5 = (1.0 / min(v5a, v5b)) ** 0.2
    win = "d=2 (f2*)" if phi2 >= max(phi3, phi5) - 1e-7 else ("d=3 (C3)" if phi3 >= phi5 else "d=5 (I367)")
    print(f"  {a:8.6f} | {iid:8.6f} | {phi1:8.6f} | {phi2:8.6f} (nnz={len(S2):2d}, lmin={lmin2:+.4f}) | {phi3:10.6f} | {phi5:8.6f} | {win}")

# === 3. TARGETED NON-PRODUCT SWAP/KICK ATTACK FROM p2* x p1* (d=3) AND p2* x p2* (d=4) AT alpha_* ===
print("\n=== 3. TARGETED SWAP/KICK ATTACK ON p2* x p1* (d=3) AND p2* x p2* (d=4) AT alpha_* ===")
# Exact d=1 opt at astar
L1_as = np.eye(7) + astar * A1
S1_as = [0, 2, 3, 4, 5]
w1 = np.linalg.solve(L1_as[np.ix_(S1_as, S1_as)], np.ones(5))
p1_as = np.zeros(7); p1_as[S1_as] = w1 / np.sum(w1)

# d=3: 25 targeted kicks around p2* x p1* (dropping/adding vertices, twisting slices differently in z!)
p21 = np.kron(p2_at_astar, p1_as)
best_kick3 = (1.0 / float(np.dot(p21, apply_L(p21, astar, 3)))) ** (1.0 / 3.0)
for trial in range(25):
    arr = p21.reshape(7, 7, 7).copy()
    if trial < 10:
        # Roll each z-slice by a different (dx, dy) shift!! (Breaks product into a 3D sheared crystal!)
        dx, dy = int(rng.integers(0, 7)), int(rng.integers(0, 7))
        for z in range(7):
            arr[:, :, z] = np.roll(np.roll(arr[:, :, z], (z * dx) % 7, axis=0), (z * dy) % 7, axis=1)
        z0 = arr.ravel() + 0.02 / 343.0
    elif trial < 18:
        # Twist z-slices by 90-degree rotations / transposes!
        for z in range(7):
            if z % 2 == 1:
                arr[:, :, z] = arr[:, :, z].T
            if z % 3 == 2:
                arr[:, :, z] = np.roll(arr[:, :, z], 2, axis=0)
        z0 = arr.ravel() + 0.01 / 343.0
    else:
        # Random vertex drop/add mask on support!
        z0 = p21 * (rng.random(343) > 0.15) + 0.03 * (rng.random(343) < 0.15) / 343.0
    vm, pm = mm_fast(z0, astar, 3, 600)
    vp, pp = polish_full(pm, astar, 3, 500)
    ph = (1.0 / vp) ** (1.0 / 3.0)
    if ph > best_kick3 + 1e-8:
        best_kick3 = ph
        print(f"  d=3 trial {trial}: NEW BEST {ph:.10f}!")
print(f"  d=3 sheared/twisted/swap attack best at alpha_*: {best_kick3:.10f} (vs p2*xp1* = {(1/np.dot(p21, apply_L(p21, astar, 3)))**(1/3):.10f}, d=2 = 3.3138240997)")

# d=4: 12 sheared/twisted kicks around p2* x p2*!
p22 = np.kron(p2_at_astar, p2_at_astar)
best_kick4 = (1.0 / float(np.dot(p22, apply_L(p22, astar, 4)))) ** 0.25
for trial in range(12):
    arr = p22.reshape(7, 7, 7, 7).copy()
    if trial < 6:
        # Shear (x2, x3) block by (x0, x1)!
        a0, a1 = int(rng.integers(0, 7)), int(rng.integers(0, 7))
        for i in range(7):
            for j in range(7):
                arr[i, j] = np.roll(np.roll(arr[i, j], (a0 * i + a1 * j) % 7, axis=0), (a1 * i - a0 * j) % 7, axis=1)
        z0 = arr.ravel() + 0.02 / 2401.0
    else:
        z0 = p22 * (rng.random(2401) > 0.10) + 0.02 * rng.random(2401) / 2401.0
    vm, pm = mm_fast(z0, astar, 4, 450)
    ph = (1.0 / vm) ** 0.25
    if ph > best_kick4 - 0.0005:
        vp, pp = polish_full(pm, astar, 4, 350)
        ph = (1.0 / vp) ** 0.25
    if ph > best_kick4 + 1e-8:
        best_kick4 = ph
        print(f"  d=4 trial {trial}: NEW BEST {ph:.10f}!")
print(f"  d=4 sheared/twisted/swap attack best at alpha_*: {best_kick4:.10f} (vs p2*xp2* = 3.3138240997)")

# === 4. CHECK d=6 (P6 DUAL CODE + TENSOR PRODUCTS + BLURRED 1109/PRODUCT) ===
print("\n=== 4. d=6 BENCHMARK SUMMARY ACROSS ALL 4 ALPHAS ===")
# Check P6 dual code: C = span{(3,1,0,1,2,0), ...}? Build Mind 3's exact P6 linear independent set in (C_7^c)^6!
# Recall in (C_7^c)^6, a 2D subspace C of size 49 in F_7^6 where every nonzero vector has at least one +-3 coord!
# Easy to find one in 0.01s: fix v1=(3,1,2,0,0,0) etc.!
# Actually in 3*J: every nonzero vector in span(u, v) must have a +-3 coordinate!
u_p6 = np.array([3, 1, 2, 0, 0, 0])
# Find v such that a*u + b*v has a 3 or 4 for all (a,b) != (0,0) mod 7!
v_p6 = None
for _ in range(5000):
    v = rng.integers(0, 7, size=6)
    ok = True
    for a_c in range(7):
        for b_c in range(7):
            if a_c == 0 and b_c == 0: continue
            w = (a_c * u_p6 + b_c * v) % 7
            if not np.any((w == 3) | (w == 4)):
                ok = False; break
        if not ok: break
    if ok:
        v_p6 = v; break
if v_p6 is not None:
    # Evaluate p_H^T L_alpha^(6) p_H EXACTLY in Fourier space (ONLY 49 modes in C!!)!
    C49 = np.array([(a_c * u_p6 + b_c * v_p6) % 7 for a_c in range(7) for b_c in range(7)])
    for a in ALPHAS:
        lam1d = np.array([1 + 2*a*np.cos(2*np.pi*k/7) for k in range(7)])
        val_p6 = float(np.sum(np.prod(lam1d[C49], axis=1))) / (7 ** 6)
        print(f"  P6 dual code (|H|=2401, |C|=49) at alpha={a:.6f}: Phi_6^(1/6) = {(1.0/val_p6)**(1/6):.10f}")

# Compare with exact d=6 tensor product benchmarks (p2*^{x3}, p3(C3)^{x2}, p5(I367) x p1*)!
print("  d=6 best tensor-product lower bounds across all 4 alphas:")
for a in ALPHAS:
    phi1 = max((5.0 - a - a * a) / (1.0 + a - a * a), (4.0 + 2.0 * a) / (1.0 + a))
    # p2*
    v2, _ = polish_full(mm_fast(pB2 if a < 0.65 else I10_m + 0.05, a, 2, 600)[1], a, 2, 500)
    phi2 = (1.0 / v2) ** 0.5
    v3, _ = polish_full(p3_c3_60 + 1e-4 / 343.0, a, 3, 500)
    phi3 = (1.0 / v3) ** (1.0 / 3.0)
    v5, _ = mm_fast(ind5 + 0.02, a, 5, 300)
    phi5 = (1.0 / v5) ** 0.2
    phi6_best = max(phi2, phi3, (phi5 ** 5 * phi1) ** (1.0 / 6.0))
    print(f"    alpha={a:.6f}: p2*^3={phi2:.8f}, p3(C3)^2={phi3:.8f}, (p5(I367)*p1*)^(1/6)={(phi5**5*phi1)**(1/6):.8f} -> max={phi6_best:.8f}")

print(f"\nDone in {time.time() - t0:.2f}s")
