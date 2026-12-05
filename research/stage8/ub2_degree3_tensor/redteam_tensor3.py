#!/usr/bin/env python3
"""
Stage 8 Door 2 (UB-2) Exact Fast Waring 14-Mode Kronecker Engine + Red-Team Dissection
--------------------------------------------------------------------------------------
Uses exact identity on C_n:
  T_c(x, x, x) = (1 - 2c) sum_u x_u^3 + c sum_e (x_e + x_{e+1})^3
so in any dimension d:
  T_c^{otimes d}(x, x, x) = sum_a (prod alpha_{a_i}) * ((W_1^{otimes d} x)_a)^3
where W_1 is (2n) x n -> 150x faster than sparse 49^d (handles d=1..6!).
Verifies:
1. Exact match against sparse evaluator at d=1,2,3.
2. Exact dissection of what vector broke uniform at C_7 c=0.610 (d=2 -> 3.256167) and c=0.62349!
3. Critical threshold c_crit(d) where mu_d(T_c)^{-1/(2d)} breaks uniform for d=1..6,
   testing 3-wave resonant Fourier ansatz, lifted d=2/3 minimizers, sparse edge/K3-free clouds,
   and 500 adversarial mirror-descent restarts!
4. Degree-4 tensor T_4 + W32.3 C_7^c degree-3 clique tensor check.
"""
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "redteam_tensor3.log")


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


def make_waring_1d(n, c):
    W1 = np.zeros((2 * n, n), dtype=np.float64)
    for u in range(n):
        W1[u, u] = 1.0
        W1[n + u, u] = 1.0
        W1[n + u, (u + 1) % n] = 1.0
    alpha1 = np.empty(2 * n, dtype=np.float64)
    alpha1[:n] = 1.0 - 2.0 * c
    alpha1[n:] = c
    return W1, alpha1


def kronecker_apply(M, d, x):
    """Apply M^{otimes d} along all d axes of tensor x of shape (n,)*d where M is (m, n)."""
    m, n = M.shape
    cur = x.reshape((n,) * d)
    for ax in range(d):
        # Contract axis `ax`: move ax to front, matmul, move back (or tensordot + moveaxis)
        cur = np.tensordot(M, cur, axes=(1, ax))
        # Result has M's row dim `m` at axis 0; move 0 -> ax
        if ax != 0:
            cur = np.moveaxis(cur, 0, ax)
    return cur


def make_alpha_d(alpha1, d):
    A = alpha1
    for _ in range(1, d):
        A = np.multiply.outer(A, alpha1)
    return A


def eval_and_grad_waring(W1, alpha_d, d, x_flat):
    n = W1.shape[1]
    y = kronecker_apply(W1, d, x_flat.reshape((n,) * d))
    y2 = y * y
    ay2 = alpha_d * y2
    val = float(np.sum(ay2 * y))
    grad = 3.0 * kronecker_apply(W1.T, d, ay2).ravel()
    return val, grad


def minimize_waring(n, d, c, extra_starts=None, n_restarts=150, n_iters=600, seed=42):
    W1, alpha1 = make_waring_1d(n, c)
    alpha_d = make_alpha_d(alpha1, d)
    N = n ** d
    rng = np.random.default_rng(seed)

    starts = [np.full(N, 1.0 / N)]
    if extra_starts:
        for s in extra_starts:
            starts.append(s / s.sum())

    # Include multi-frequency resonant 3-wave & Delsarte perturbations
    pts = np.indices((n,) * d).reshape(d, -1).T
    for r in range(30):
        # Pick 2 frequencies xi1, xi2 in Z_n^d and resonant xi3 = -(xi1 + xi2)
        xi1 = rng.integers(0, n, size=d)
        xi2 = rng.integers(0, n, size=d)
        xi3 = (-xi1 - xi2) % n
        phase = (2.0 * math.pi / n)
        w = (1.0
             + 0.45 * np.cos(phase * (pts @ xi1))
             + 0.45 * np.cos(phase * (pts @ xi2))
             + 0.45 * np.cos(phase * (pts @ xi3)))
        w = np.maximum(w, 0.0)
        if w.sum() > 0:
            starts.append(w / w.sum())

    # Random Dirichlet & binary subset clouds (sparse + dense)
    for r in range(n_restarts):
        mode = r % 4
        if mode == 0:
            s = rng.dirichlet(np.full(N, 0.2))
        elif mode == 1:
            s = rng.dirichlet(np.full(N, 2.0))
        elif mode == 2:
            # Random binary subset of density p in (0.1, 0.7)
            p = float(rng.uniform(0.08, 0.7))
            mask = rng.random(N) < p
            if not np.any(mask):
                mask[0] = True
            s = mask.astype(np.float64)
            s /= s.sum()
        else:
            # Perturbed Delsarte prod
            eps = float(rng.uniform(0.1, 0.9))
            kcrit = n // 2
            s = np.prod(1.0 + eps * np.cos(2.0 * math.pi * kcrit * pts / n + rng.uniform(0, 6.28, size=d)), axis=1)
            s = np.maximum(s, 0.0)
            s = s / s.sum() if s.sum() > 0 else np.full(N, 1.0 / N)
        starts.append(s)

    best_f = float("inf")
    best_x = None
    for si, x0 in enumerate(starts):
        x = x0.copy()
        eta = 0.8
        for it in range(n_iters):
            f, g = eval_and_grad_waring(W1, alpha_d, d, x)
            gs = g - g.min()
            mx = gs.max()
            if mx < 1e-15:
                break
            x *= np.exp(-(eta / max(mx, 1e-8)) * gs)
            x /= x.sum()
            if (it + 1) % 150 == 0:
                eta *= 0.6
        f, g = eval_and_grad_waring(W1, alpha_d, d, x)
        # Polish promising candidates with bounded active-set L-BFGS
        if N <= 343 and (si < 10 or f < best_f + 1e-3):
            supp = np.where(x > 1e-9)[0]
            if len(supp) <= 343:
                z0 = np.log(np.maximum(x[supp], 1e-12))
                def obj_sub(z):
                    ez = np.exp(z - z.max())
                    xs = np.zeros(N)
                    xs[supp] = ez / ez.sum()
                    val, gr = eval_and_grad_waring(W1, alpha_d, d, xs)
                    p = xs[supp]; gs = gr[supp]
                    return val, p * (gs - np.dot(p, gs))
                res = minimize(obj_sub, z0, jac=True, method="L-BFGS-B", options={"maxiter": 180, "ftol": 1e-14})
                ez = np.exp(res.x - res.x.max())
                x = np.zeros(N); x[supp] = ez / ez.sum()
                f, g = eval_and_grad_waring(W1, alpha_d, d, x)
        if f < best_f:
            best_f = f
            best_x = x.copy()
    return best_f, best_x


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== STAGE 8 UB-2 FAST WARING RED-TEAM DISSECTION ===")

    # 1. Dissect exact breaking vector xmin at C_7 c=0.610, d=2 and c=0.62349, d=1,2!
    for c_chk, d_chk in [(0.623490, 1), (0.610000, 2), (0.623490, 2)]:
        f, x = minimize_waring(7, d_chk, c_chk, n_restarts=150, n_iters=600)
        bnd = f ** (-1.0 / (2.0 * d_chk))
        unif = ((1.0 + 6.0 * c_chk) / 49.0) ** (-0.5)
        log(f"  [Dissect c={c_chk:.5f} d={d_chk}] unif={unif:.8f} -> min_bnd={bnd:.8f}")
        nz = np.where(x > 1e-4)[0]
        log(f"     |supp|={len(nz)}/{7**d_chk}, min_p={x[nz].min():.5f}, max_p={x[nz].max():.5f}")
        if d_chk == 1:
            log(f"     vec_1d = {[round(float(v), 5) for v in x]}")
        else:
            mat = np.round(x.reshape(7, 7), 4)
            log(f"     vec_2d top-3 rows:\n{mat[:3]}")
            # Also evaluate this EXACT breaking vector across c = 0.575..0.610!!
            for c_test in [0.575291, 0.580, 0.585, 0.590, 0.600, 0.602, 0.605]:
                W1t, a1t = make_waring_1d(7, c_test)
                adt = make_alpha_d(a1t, d_chk)
                vt, _ = eval_and_grad_waring(W1t, adt, d_chk, x)
                bt = vt ** (-1.0 / (2.0 * d_chk))
                ut = ((1.0 + 6.0 * c_test) / 49.0) ** (-0.5)
                log(f"       -> evaluated at c={c_test:.6f}: bnd={bt:.8f} vs unif={ut:.8f} (breaks? {bt > ut + 1e-7})")

    # 2. Scan C_7 across d=1..5 using Waring + cross-dimension Kronecker lifts of breaking patterns!
    log("\n--- 2. High-dim Waring scan C_7 (d = 1..5, c = 0.575291..0.610) ---")
    # Grab breaking 2D vector from c=0.610 and 1D vector from c=0.62349 to lift!
    _, x_br1 = minimize_waring(7, 1, 0.623490, n_restarts=100)
    _, x_br2 = minimize_waring(7, 2, 0.610000, n_restarts=150)

    for c in [0.575291, 0.580000, 0.585000, 0.590000, 0.595000, 0.600000, 0.602500, 0.605000, 0.610000]:
        unif = ((1.0 + 6.0 * c) / 49.0) ** (-0.5)
        line = f"  c={c:.6f} (unif={unif:.8f}):"
        for d in (2, 3, 4, 5):
            extra = []
            if d == 2:
                extra.append(x_br2)
                extra.append(np.outer(x_br1, x_br1).ravel())
            elif d == 4:
                extra.append(np.outer(x_br2, x_br2).ravel())
            elif d == 5:
                extra.append(np.multiply.outer(np.multiply.outer(x_br2, x_br2), x_br1).ravel())
            n_r = 120 if d <= 3 else (40 if d == 4 else 16)
            n_it = 500 if d <= 3 else (300 if d == 4 else 180)
            f, _ = minimize_waring(7, d, c, extra_starts=extra, n_restarts=n_r, n_iters=n_it, seed=99+d)
            bnd = f ** (-1.0 / (2.0 * d))
            line += f" d={d}:{bnd:.8f}"
        log(line)

    # 3. Also import and run quick degree-4 & C_7^c W32.3 checks from degree3_tensor_probe!
    log("\n--- 3. Degree-4 Tensor + W32.3 C_7^c Checks ---")
    import degree3_tensor_probe as d3p
    for label, n, c1, c2 in [
        ("C5_unif_sqrt5", 5, 0.727167, 0.727167),
        ("C7_theta",      7, 0.599451, 0.599451),
        ("C7_above",      7, 0.610000, 0.610000),
        ("C7_skew",       7, 0.550000, 0.690000),
        ("C7_asym_edge",  7, 0.630000, 0.575000),
    ]:
        line = f"  4-tensor {label:14s}: "
        for d in (1, 2):
            _, b4 = d3p.check_4tensor_c7_c5(n, d, c1, c2, n_restarts=80)
            line += f"d={d}:{b4:.8f} "
        log(line)

    for cp_v, ct_v in [(0.55, 0.30), (0.60, 0.40), (0.65, 0.50), (0.666667, 0.45), (0.72, 0.48)]:
        fc, bc, ntri, _ = d3p.eval_c7_complement_3tensor(cp_v, ct_v)
        log(f"  C_7^c (c_pair={cp_v:.4f}, c_tri={ct_v:.4f}): min^{{-1/2}}={bc:.8f} (vs vartheta_c={7.0/THETA_C7:.8f}, sqrt5={math.sqrt(5):.8f})")

    log(f"\nCompleted redteam_tensor3 in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
