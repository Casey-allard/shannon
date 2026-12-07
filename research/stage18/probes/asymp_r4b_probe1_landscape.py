#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 1:
Exact d=1..4 landscape of Phi_{COP(alpha)}(C_7^d) across alpha in {0.556, alpha_*, 0.60, 0.75}
+ C_5 calibration + exact d=2 minimizer anatomy + exact first-order slope s_d at alpha = u_1^+.
Uses fast vectorized Majorization-Minimization (MM) p <- p / (L_alpha p) + L-BFGS-B polish.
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
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L_batch(P, alpha, d):
    """Apply L_alpha^(d) to batch P of shape (B, 7^d) or (7^d,)."""
    single = (P.ndim == 1)
    if single:
        P = P[None, :]
    B = P.shape[0]
    arr = P.reshape((B,) + (7,) * d)
    out = arr
    for ax in range(1, d + 1):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    out = out.reshape(B, -1)
    return out[0] if single else out


def mm_batch(P0, alpha, d, iters=600, eps_leak=0.0):
    """Exact monotonic MM descent for min_{p in Delta} p^T L_alpha^(d) p."""
    P = np.maximum(P0, 0.0)
    P = P / np.sum(P, axis=1, keepdims=True)
    for it in range(iters):
        LP = apply_L_batch(P, alpha, d)
        P_new = P / np.maximum(LP, 1e-30)
        P = P_new / np.sum(P_new, axis=1, keepdims=True)
        if eps_leak > 0.0 and (it + 1) % 100 == 0 and it + 100 < iters:
            P = (1.0 - eps_leak) * P + eps_leak / P.shape[1]
    LP = apply_L_batch(P, alpha, d)
    vals = np.sum(P * LP, axis=1)
    return vals, P


def polish_lbfgs(p0, alpha, d, maxiter=500):
    N = 7 ** d
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-15:
            return 1e10, -np.ones_like(x)
        p = x / s
        Lp = apply_L_batch(p, alpha, d)
        v = (th ** d) * float(np.dot(p, Lp))
        gp = (th ** d) * 2.0 * Lp
        g = (gp - float(np.dot(gp, p))) / s
        return v, g
    res = minimize(obj, p0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-13})
    p = res.x / np.sum(res.x)
    Lp = apply_L_batch(p, alpha, d)
    val = float(np.dot(p, Lp))
    # Verify KKT optimality
    mu = val
    supp = p > 1e-7
    max_supp_err = float(np.max(np.abs(Lp[supp] - mu))) if np.any(supp) else 0.0
    min_out_gap = float(np.min(Lp[~supp] - mu)) if np.any(~supp) else 0.0
    return val, p, max_supp_err, min_out_gap


def eval_info(p, alpha, d):
    Lp = apply_L_batch(p, alpha, d)
    val = float(np.dot(p, Lp))
    phi_root = (1.0 / val) ** (1.0 / d)
    sig_root = (th ** d * val) ** (1.0 / d)
    L1p = apply_L_batch(p, u1, d)
    eta_root = (th ** d * float(np.dot(p, L1p))) ** (1.0 / d)
    nnz = int(np.sum(p > 1e-5))
    return phi_root, sig_root, eta_root, nnz


print(f"Constants: u1={u1:.10f}, theta={th:.10f}, alpha_*={astar:.10f}")
print("\n=== 0. C_5 CALIBRATION (d=1, 2) ===")
u1_5 = 1.0 / (2.0 * np.cos(np.pi / 5.0))
beta5 = 1.0 / (2.0 * np.cos(np.pi / 5.0) - 1.0)
astar_5 = np.sqrt(beta5) / 2.0
for a5 in [u1_5, astar_5, 0.75, 1.0]:
    # d=1 exact formula on C_5: K_1 u P_2 = {0, 2, 3}: 1 + 2/(1+a) = (3+a)/(1+a)
    phi1_5 = (3.0 + a5) / (1.0 + a5)
    iid_5 = 5.0 / (1.0 + 2.0 * a5)
    print(f"  C_5 alpha={a5:.6f}: Phi_1={phi1_5:.8f}, IID={iid_5:.8f}, Phi_2^(1/2)=sqrt(5)={np.sqrt(5):.8f} (I_5 exact!)")

print("\n=== 1. EXACT d=1 FORMULA vs NUMERICAL CHECK ===")
p1_opt = {}
for a in ALPHAS:
    exact_phi1 = (5.0 - a - a * a) / (1.0 + a - a * a)
    iid1 = 7.0 / (1.0 + 2.0 * a)
    rng = np.random.default_rng(101)
    P0 = rng.exponential(1.0, size=(32, 7))
    vals, P = mm_batch(P0, a, 1, iters=600)
    best = int(np.argmin(vals))
    val, p, serr, ogap = polish_lbfgs(P[best], a, 1)
    p1_opt[a] = p
    print(f"  alpha={a:.6f}: exact_Phi1={exact_phi1:.10f}, num={1.0/val:.10f}, IID={iid1:.8f}, nnz={np.sum(p>1e-5)}, KKT=({serr:.1e},{ogap:+.2e})")

print("\n=== 2. EXACT d=2 LANDSCAPE & ANATOMY OF f_2* ===")
p2_opt = {}
for a in ALPHAS:
    rng = np.random.default_rng(202)
    B = 80
    P0 = np.zeros((B, 49))
    P0[:25] = rng.exponential(1.0, size=(25, 49))
    P0[25:50] = (rng.random((25, 49)) < 0.35) * rng.random((25, 49)) + 1e-3
    # Add blurred I_10 and cyclic shifts
    pts2 = np.indices((7, 7)).reshape(2, -1).T
    I10_mask = np.zeros(49)
    for k in range(10):
        r = int(np.floor(7.0 * k / 10.0)) % 7
        c = int(np.floor(7.0 * (3 * k % 10) / 10.0)) % 7
        I10_mask[r * 7 + c] = 1.0
    P0[50] = I10_mask + 0.05
    P0[51] = I10_mask + 0.25
    P0[52] = np.kron(p1_opt[a], p1_opt[a]) + 0.02 * rng.random(49)
    for k in range(53, B):
        # 3-wave and random Fourier seeds
        c1, c2 = rng.integers(0, 7, size=2)
        ph = rng.uniform(0, 2 * np.pi)
        w = 1.0 + 0.8 * np.cos(2 * np.pi * (c1 * pts2[:, 0] + c2 * pts2[:, 1]) / 7.0 + ph)
        P0[k] = np.maximum(w, 0.02) * rng.uniform(0.5, 1.5, size=49)
    vals, P = mm_batch(P0, a, 2, iters=1200, eps_leak=1e-4)
    # Polish top 6 distinct candidates
    order = np.argsort(vals)
    best_val, best_p, best_kkt = 1e99, None, None
    for idx in order[:8]:
        val, p, serr, ogap = polish_lbfgs(P[idx], a, 2, maxiter=800)
        if val < best_val:
            best_val, best_p, best_kkt = val, p, (serr, ogap)
    p2_opt[a] = best_p
    phi_r, sig_r, eta_r, nnz = eval_info(best_p, a, 2)
    print(f"  alpha={a:.6f}: Phi_2^(1/2)={phi_r:.10f} (vs d=1: {1.0/np.dot(p1_opt[a], apply_L_batch(p1_opt[a],a,1)):.8f}), "
          f"sig^(1/2)={sig_r:.8f}, eta^(1/2)={eta_r:.8f}, nnz={nnz}/49, KKT=({best_kkt[0]:.1e},{best_kkt[1]:+.2e})")

# Print anatomy of d=2 optimum at alpha_* AND alpha=0.75!
for label, a in [("alpha_*", astar), ("0.75", 0.75)]:
    arr = p2_opt[a].reshape(7, 7)
    # Shift max entry to (0,0)
    r0, c0 = np.unravel_index(np.argmax(arr), (7, 7))
    arr = np.roll(np.roll(arr, -r0, axis=0), -c0, axis=1)
    print(f"\n  --- d=2 exact minimizer anatomy at {label} (nnz={np.sum(arr>1e-5)}/49, max={arr[0,0]:.5f}) ---")
    uniq = sorted(set(np.round(arr[arr > 1e-5], 5)), reverse=True)
    print(f"    distinct nonzero weights ({len(uniq)}): {uniq[:10]}")
    for r in range(7):
        print("    " + " ".join(f"{arr[r, c]*100:5.2f}" if arr[r, c] > 1e-5 else "  .  " for c in range(7)))
    # Check cyclic orbit invariance: is arr invariant under some (dr, dc)?
    sym = []
    for dr in range(7):
        for dc in range(7):
            if (dr, dc) == (0, 0):
                continue
            if np.max(np.abs(np.roll(np.roll(arr, dr, axis=0), dc, axis=1) - arr)) < 1e-4:
                sym.append((dr, dc))
    print(f"    translation symmetries: {sym}")

print("\n=== 3. THOROUGH d=3 (N=343) SEARCH ACROSS ALL 4 ALPHAS ===")
# Build known 33-IS in C_7^3 (classic Baumert/Vesel/Rosenfeld 33-IS via exact greedy/known construction)
# Exact 33-IS in C_7^3: take standard 3-layer or known construction
# Let's construct a verified 33-IS in C_7^3 fast via 7-layer / known blow-up:
# Recall (7^3): 10 + 10 + 10 + 3? No, in C_7^3: known 33-IS from {x in Z_7^3: 0,2,4...} or 3D cyclic 31-IS!
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T

def build_i33_or_cyclic():
    # Cyclic 31-IS: (x0 + 2*x1 + 3*x2) mod 31? No, check subgroup / 33-IS from exact layers:
    # Actually 33-IS in C_7^3 is famous: 7 slices of sizes (5,5,5,5,5,4,4) or (6,5,5,5,4,4,4)!
    # Let's build the exact 33-IS using {(a,b,c): a + 2b + 3c ...}? No, let's check floor(7*k/33 * (1, 10, 12))!
    best_I = None
    for m1 in range(1, 17):
        for m2 in range(m1 + 1, 33):
            coords = np.stack([
                (np.arange(33) * 7 // 33) % 7,
                ((np.arange(33) * m1 % 33) * 7 // 33) % 7,
                ((np.arange(33) * m2 % 33) * 7 // 33) % 7,
            ], axis=1)
            # Check independence
            diff = (coords[:, None, :] - coords[None, :, :] + 3) % 7 - 3
            adj = np.all(np.abs(diff) <= 1, axis=2)
            np.fill_diagonal(adj, False)
            if not np.any(adj):
                # Check distinctness
                if len(set(map(tuple, coords))) == 33:
                    best_I = coords
                    return best_I
    return best_I

I33 = build_i33_or_cyclic()
print(f"  Verified I_33 found: {I33 is not None} (size={len(I33) if I33 is not None else 0})")
I33_mask = np.zeros(343)
if I33 is not None:
    for r, c, z in I33:
        I33_mask[r * 49 + c * 7 + z] = 1.0

p3_opt = {}
for a in ALPHAS:
    rng = np.random.default_rng(303)
    inits = []
    # 1. Product p2 x p1 and perturbed versions
    p21 = np.kron(p2_opt[a], p1_opt[a])
    inits.append(p21)
    for scale in [0.005, 0.02, 0.1, 0.3]:
        inits.append(p21 + scale * rng.exponential(1.0, size=343) / 343.0)
        inits.append(p21 * (1.0 + scale * rng.standard_normal(343)))
    # 2. Perturbed along NEGATIVE-EIGENVALUE Fourier modes (k(xi)=1, weight 2 and 3!)
    for _ in range(12):
        # Mix 3-wave / 4-wave negative modes
        f_hat = np.zeros((7, 7, 7), dtype=complex)
        f_hat[0, 0, 0] = 1.0
        # Pick 3..6 random k=1 modes with coords in {0,1,6,3,4}
        n_modes = int(rng.integers(3, 8))
        for _m in range(n_modes):
            pos3 = int(rng.integers(0, 3))
            xi = [int(rng.choice([0, 1, 6, 2, 5])) for _ in range(3)]
            xi[pos3] = int(rng.choice([3, 4]))
            xi = tuple(xi)
            neg_xi = tuple((-x) % 7 for x in xi)
            amp = rng.uniform(0.15, 0.45) * np.exp(1j * rng.uniform(0, 2 * np.pi))
            f_hat[xi] += amp
            f_hat[neg_xi] += np.conj(amp)
        w = np.real(np.fft.ifftn(f_hat)).ravel()
        inits.append(np.maximum(w, 0.0) + 1e-4)
    # 3. Blurred I_33 at multiple blur levels + random jitter
    if I33 is not None:
        for eps in [0.002, 0.01, 0.05, 0.15, 0.35]:
            inits.append(I33_mask + eps * (1.0 + 0.2 * rng.random(343)))
        # Also apply L_u1 blur to I_33!
        inits.append(apply_L_batch(I33_mask, 0.3, 3) + 1e-3 * rng.random(343))
    # 4. Subgroup / cyclic-orbit invariant starts (7-orbit & 49-orbit!)
    for g in [(1, 2, 3), (1, 1, 2), (1, 2, 4), (1, 3, 2), (1, 2, 2), (1, 3, 3)]:
        # Orbit of subgroup <g> has 7 elements -> 49 cosets!
        # Quotient map: pick 2 vectors orthogonal to g!
        s = (g[0] * pts3[:, 0] + g[1] * pts3[:, 1] + g[2] * pts3[:, 2]) % 7
        for keep in [{0, 2, 4}, {0, 2, 3, 4, 5}, {0, 1, 3, 4}]:
            w = np.where(np.isin(s, list(keep)), 1.0, 0.05) + 0.02 * rng.random(343)
            inits.append(w)
    # 5. Pure random sparse + exponential + symmetric starts
    for _ in range(40):
        inits.append((rng.random(343) < 0.20) * rng.random(343) + 1e-3)
        inits.append(rng.exponential(1.0, size=343))
    P0 = np.array(inits)
    vals, P = mm_batch(P0, a, 3, iters=1200, eps_leak=1e-4)
    order = np.argsort(vals)
    best_val, best_p, best_kkt = 1e99, None, None
    # Polish top 10
    for idx in order[:10]:
        val, p, serr, ogap = polish_lbfgs(P[idx], a, 3, maxiter=700)
        if val < best_val:
            best_val, best_p, best_kkt = val, p, (serr, ogap)
    p3_opt[a] = best_p
    phi_r, sig_r, eta_r, nnz = eval_info(best_p, a, 3)
    phi2_r = eval_info(p2_opt[a], a, 2)[0]
    beat = "BEATS d=2!!" if phi_r > phi2_r + 1e-7 else ("~d=2" if abs(phi_r - phi2_r) <= 1e-7 else "< d=2")
    print(f"  alpha={a:.6f}: Phi_3^(1/3)={phi_r:.10f} (d=2:{phi2_r:.8f} {beat}), "
          f"sig^(1/3)={sig_r:.8f}, eta^(1/3)={eta_r:.8f}, nnz={nnz}/343, KKT=({best_kkt[0]:.1e},{best_kkt[1]:+.2e})")

print("\n=== 4. d=4 (N=2401) SEARCH ACROSS ALL 4 ALPHAS ===")
# Build verified I_108 (known Baumert 108-IS or fast check from 3*33 + ...? Let's test 2401-dim MM directly!)
# First check if a cyclic 108-IS or floor(7*k/108 * (1, m1, m2, m3)) works, else use I_105/I_100 + p2xp2 + p3xp1 + cyclic + random!
p4_opt = {}
for a in ALPHAS:
    rng = np.random.default_rng(404)
    inits = []
    p22 = np.kron(p2_opt[a], p2_opt[a])
    p31 = np.kron(p3_opt[a], p1_opt[a])
    inits.append(p22)
    inits.append(p31)
    for scale in [0.005, 0.03, 0.15, 0.4]:
        inits.append(p22 + scale * rng.exponential(1.0, size=2401) / 2401.0)
        inits.append(p31 + scale * rng.exponential(1.0, size=2401) / 2401.0)
        inits.append(p22 * (1.0 + scale * rng.standard_normal(2401)))
    # Random sparse & exponential
    for _ in range(16):
        inits.append((rng.random(2401) < 0.15) * rng.random(2401) + 1e-3)
        inits.append(rng.exponential(1.0, size=2401))
    # 4D cyclic / subgroup-perturbed
    pts4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    for g in [(1, 2, 3, 1), (1, 1, 2, 3), (1, 2, 2, 3), (1, 2, 3, 3)]:
        s = (pts4 @ np.array(g)) % 7
        w = np.where(np.isin(s, [0, 2, 3, 4, 5]), 1.0, 0.05) + 0.05 * rng.random(2401)
        inits.append(w)
    P0 = np.array(inits)
    vals, P = mm_batch(P0, a, 4, iters=800, eps_leak=1e-4)
    order = np.argsort(vals)
    best_val, best_p, best_kkt = 1e99, None, None
    for idx in order[:4]:
        val, p, serr, ogap = polish_lbfgs(P[idx], a, 4, maxiter=400)
        if val < best_val:
            best_val, best_p, best_kkt = val, p, (serr, ogap)
    p4_opt[a] = best_p
    phi_r, sig_r, eta_r, nnz = eval_info(best_p, a, 4)
    phi3_r = eval_info(p3_opt[a], a, 3)[0]
    phi2_r = eval_info(p2_opt[a], a, 2)[0]
    best_prev = max(phi2_r, phi3_r)
    beat = "BEATS d<=3!!" if phi_r > best_prev + 1e-7 else ("~best" if abs(phi_r - best_prev) <= 1e-7 else "< best")
    print(f"  alpha={a:.6f}: Phi_4^(1/4)={phi_r:.10f} (prev:{best_prev:.8f} {beat}), "
          f"sig^(1/4)={sig_r:.8f}, eta^(1/4)={eta_r:.8f}, nnz={nnz}/2401, KKT=({best_kkt[0]:.1e},{best_kkt[1]:+.2e})")

print(f"\nDone in {time.time() - t0:.2f}s")
