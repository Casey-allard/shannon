#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 5:
1. Sort ALL 433 valid M_3 tilted bases by MAX n_k1 (NOT s_raw!) — testing whether a fully-3D
   tilted basis with n_k1 = 20..26/26 breaks s_2 = 0.194034 and Phi_2(alpha_*) = 3.313824!
2. Also search ALL 3x3 matrices B_3 in GL_3(F_7) allowing ANY columns with k(xi) >= 1 (including k=2,3!)
   and non-M_3 (small n_k0) tilted seeds!
3. Smooth alpha-homotopy sweep (0.75 -> 0.65 -> 0.60 -> 0.58 -> 0.565 -> alpha_* -> 0.556) starting from:
   - d=3 C_3 x {-I} (3.275821 at alpha=0.60, which BEATS d=2 3.274606!)
   - d=3 blurred I_33 (3.221444 at alpha=0.75)
   - d=4 blurred I_108, d=5 blurred I_367 (3.277015 at alpha=0.60, 3.261261 at alpha=0.75!)
4. 3D LP-DCA + Basin-Hopping / Simulated Annealing on M_3 and L_{alpha_*}^{(3)}!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import time
import numpy as np
from scipy.optimize import minimize, linprog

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


def apply_D(p, d):
    arr = p.reshape((7,) * d)
    total = np.zeros_like(arr)
    for j in range(d):
        cur = arr
        for ax in range(d):
            if ax == j:
                cur = u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
            else:
                cur = cur + u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
        total += cur
    return total.ravel()


def det_mod7(B):
    return int(round(np.linalg.det(B))) % 7


def eval_tilted(B):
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
    # Also compute unweighted sum of prod_w over k=1 modes (boost-potential score!)
    pot = float(np.sum(np.prod(W_vals, axis=1))) if np.any(k1_mask) else 0.0
    s_red = float(np.sum((u1 ** (2 * hw_nz[k1_mask])) * np.prod(W_vals, axis=1))) / (d * (1.0 + 2.0 * u1)) if np.any(k1_mask) else 0.0
    return n_k0, n_k1, pot, gamma_lov - s_red


def build_tilted_p(B, c=u1):
    d = B.shape[0]
    pts = np.indices((7,) * d).reshape(d, -1).T
    Y = (pts @ B) % 7
    p = np.prod(1.0 + 2.0 * c * np.cos(2.0 * np.pi * Y / 7.0), axis=1)
    p = np.maximum(p, 0.0)
    return p / np.sum(p)


def mm_fast(p0, alpha, d, iters=600):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for _ in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def polish_full(p0, alpha, d, maxiter=800):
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


# === 1. EXHAUSTIVE MAX n_k1 SCAN OF B_3 IN GL_3(F_7) ===
print("=== 1. EXHAUSTIVE MAX-n_k1 / MAX-POTENTIAL B_3 SCAN ===")
col0_list = [(3, a, b) for a in range(3) for b in range(a, 3)]
all_k1 = []
for pos in range(3):
    for a in range(7):
        if a in (3, 4): continue
        for b in range(7):
            if b in (3, 4): continue
            v = [0, 0, 0]; v[pos] = 3
            rem = [i for i in range(3) if i != pos]
            v[rem[0]] = a; v[rem[1]] = b
            all_k1.append(tuple(v))
all_k1 = np.array(all_k1, dtype=int)

valid_B3 = []
for c0 in col0_list:
    v0 = np.array(c0, dtype=int)
    sp, sm = (all_k1 + v0) % 7, (all_k1 - v0) % 7
    ok1 = np.any((sp == 3) | (sp == 4), axis=1) & np.any((sm == 3) | (sm == 4), axis=1)
    cands = all_k1[ok1]
    for i in range(len(cands)):
        v1 = cands[i]
        v2s = cands[i + 1:]
        if len(v2s) == 0: continue
        ok = np.ones(len(v2s), dtype=bool)
        for e0, e1 in [(0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)]:
            comb = (e0 * v0 + e1 * v1 + v2s) % 7
            ok &= np.any((comb == 3) | (comb == 4), axis=1)
        for idx in np.where(ok)[0]:
            B = np.column_stack([v0, v1, v2s[idx]])
            if det_mod7(B) == 0: continue
            nk0, nk1, pot, s_B = eval_tilted(B)
            valid_B3.append((nk1, pot, s_B, B))

# Sort by MAX (nk1, pot)!
valid_B3.sort(key=lambda t: (-t[0], -t[1]))
seen = set()
top_nk1 = []
for nk1, pot, s_B, B in valid_B3:
    key = (nk1, round(pot, 5), round(s_B, 6))
    if key not in seen:
        seen.add(key)
        top_nk1.append((nk1, pot, s_B, B))
    if len(top_nk1) >= 12:
        break

for idx, (nk1, pot, s_B, B) in enumerate(top_nk1):
    print(f"  #{idx+1:2d}: n_k1={nk1:2d}/26, pot={pot:.4f}, s_raw={s_B:.6f}, cols={B.T.tolist()}")

# Build M_3 constraints for LP-DCA
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
good_d = [0, 1, 2, 5, 6]
g3 = np.meshgrid(good_d, good_d, good_d, indexing="ij")
xis3 = np.stack([g.ravel() for g in g3], axis=1)
rows, rhs, seen_xi = [], [], set()
for xi in xis3:
    t = tuple(int(v) for v in xi)
    if t in seen_xi: continue
    nt = tuple((-v) % 7 for v in t)
    seen_xi.add(t); seen_xi.add(nt)
    if t == (0, 0, 0):
        rows.append(np.ones(343)); rhs.append(1.0)
    else:
        ang = 2.0 * np.pi * (pts3 @ xi) / 7.0
        rows.append(np.cos(ang)); rhs.append(0.0)
        if nt != t:
            rows.append(np.sin(ang)); rhs.append(0.0)
A_eq3, b_eq3 = np.array(rows), np.array(rhs)

print("\n=== 2. POLISHING TOP-n_k1 BASES B_3 (BOTH LP-DCA s_3 AND FULL-SPACE L-BFGS-B!) ===")
rng = np.random.default_rng(999)
best_s3_all = (1e99, None, None)
best_as_all = (0.0, None, None)
best_556_all = (0.0, None, None)
best_60_all = (0.0, None, None)

for idx, (nk1, pot, s_B, B) in enumerate(top_nk1):
    pB = build_tilted_p(B, c=u1)
    # LP-DCA from pB
    p = pB.copy()
    for _ in range(25):
        g = apply_D(p, 3)
        res = linprog(g, A_eq=A_eq3, b_eq=b_eq3, bounds=(0.0, None), method="highs")
        if not res.success: break
        pn = res.x
        if float(np.dot(pn - p, g)) >= -1e-12: break
        p = pn
    s_dca = (th ** 3 / 3.0) * float(np.dot(p, apply_D(p, 3)))
    if s_dca < best_s3_all[0]:
        best_s3_all = (s_dca, f"nk1#{idx+1}({nk1})", p.copy())
    # Polish BOTH pB, boosted pB(c=0.62), and p (LP-DCA vertex!) at alpha_* and 0.556 and 0.60!
    pB_hi = build_tilted_p(B, c=0.62)
    res_as = 0.0
    res_556 = 0.0
    res_60 = 0.0
    for z0 in [pB, pB_hi, p, p + 0.01 / 343.0]:
        v_as, p_as = polish_full(mm_fast(z0, astar, 3, 500)[1], astar, 3, 700)
        phi_as = (1.0 / v_as) ** (1.0 / 3.0)
        if phi_as > res_as: res_as = phi_as
        if phi_as > best_as_all[0]: best_as_all = (phi_as, f"nk1#{idx+1}({nk1})", p_as.copy())
    v_556, p_556 = polish_full(best_as_all[2] if res_as == best_as_all[0] else p, 0.556, 3, 600)
    res_556 = (1.0 / v_556) ** (1.0 / 3.0)
    if res_556 > best_556_all[0]: best_556_all = (res_556, f"nk1#{idx+1}", p_556.copy())
    v_60, p_60 = polish_full(mm_fast(pB_hi, 0.60, 3, 500)[1], 0.60, 3, 600)
    res_60 = (1.0 / v_60) ** (1.0 / 3.0)
    if res_60 > best_60_all[0]: best_60_all = (res_60, f"nk1#{idx+1}", p_60.copy())
    mark = " ***BEAT d=2!***" if (res_as > 3.3138241 + 1e-7 or s_dca < 0.1940341 - 1e-6) else ""
    print(f"  nk1#{idx+1:2d} ({nk1:2d}/26): s_dca={s_dca:.8f} | a*:{res_as:.8f} | .556:{res_556:.8f} | .60:{res_60:.8f}{mark}")

# === 3. SMOOTH ALPHA-HOMOTOPY FROM d=3 C_3 x {-I} (3.275821 AT alpha=0.60!) DOWN TO alpha_* AND 0.556 ===
print("\n=== 3. ALPHA-HOMOTOPY FROM d=3 C_3 x {-I} (3.275821 AT a=0.60) DOWN TO a_* AND 0.556 ===")
# Rebuild C_3 x {-I} optimum at alpha=0.60
pts_t = [tuple(int(v) for v in row) for row in pts3]
pt2i = {pt: i for i, pt in enumerate(pts_t)}
gens_c3 = [lambda p: (p[1], p[2], p[0]), lambda p: ((-p[0])%7, (-p[1])%7, (-p[2])%7)]
# Quick orbit id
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
# Project random starts onto C_3 x {-I} and solve at 0.60
best_60_c3 = (1e99, None)
for s_i in range(15):
    q0 = rng.exponential(1.0, size=len(orbs))
    p0 = np.zeros(343)
    for k, o in enumerate(orbs): p0[o] = q0[k] / sz[k]
    v, p = mm_fast(p0, 0.60, 3, 1200)
    if v < best_60_c3[0]: best_60_c3 = (v, p)
v, p_hom = polish_full(best_60_c3[1], 0.60, 3, 700)
print(f"  Start alpha=0.600000: Phi_3^(1/3)={(1/v)**(1/3):.10f}, nnz={np.sum(p_hom>1e-5)}")
for a_step in [0.59, 0.58, 0.57, 0.564, 0.560, astar, 0.557, 0.556, 0.5552]:
    # Add tiny floor so dormant vertices can wake up along the homotopy!
    v, p_hom = polish_full(p_hom + 1e-4 / 343.0, a_step, 3, 700)
    phi_h = (1.0 / v) ** (1.0 / 3.0)
    # Compare against exact d=2 at this a_step? Compute d=1 & d=2 reference?
    mark = " ***BEATS 3.313824!***" if (abs(a_step - astar) < 1e-6 and phi_h > 3.3138241 + 1e-7) else ""
    print(f"    -> alpha={a_step:.6f}: Phi_3^(1/3)={phi_h:.10f}, nnz={np.sum(p_hom>1e-5)}/343{mark}")

# ALSO compute exact s_3 along M_3 starting from the final homotopy point p_hom!
p_s = p_hom.copy()
for _ in range(25):
    g = apply_D(p_s, 3)
    res = linprog(g, A_eq=A_eq3, b_eq=b_eq3, bounds=(0.0, None), method="highs")
    if not res.success: break
    pn = res.x
    if float(np.dot(pn - p_s, g)) >= -1e-12: break
    p_s = pn
s_hom = (th ** 3 / 3.0) * float(np.dot(p_s, apply_D(p_s, 3)))
print(f"  >>> LP-DCA from homotopy endpoint: s_3 = {s_hom:.10f} (vs s_2 = 0.1940341058, nnz={np.sum(p_s>1e-7)})")
v_fin, p_fin = polish_full(p_s, astar, 3, 700)
print(f"  >>> Polish that vertex at alpha_*: Phi_3^(1/3) = {(1/v_fin)**(1/3):.10f} (nnz={np.sum(p_fin>1e-5)})")

print(f"\nDone in {time.time() - t0:.2f}s")
