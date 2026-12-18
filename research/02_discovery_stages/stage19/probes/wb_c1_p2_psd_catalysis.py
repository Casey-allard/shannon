#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 1 / Probe 2 -- "PSD-critical catalysis" test for the Binomial-Interpolation
reduction (wedge_b_c1.md, Sec. 3):
    mu_{a,b} := min_{p in Delta(Z_7^{a+b})} p^T ( w_{u1}^{(x)a} (x) w_1^{(x)b} ) p ,   w_s = I + s A_{C7}.
No-catalysis value (product of optima):  mu_{a,b} = theta^{-a} / alpha(C_7^b).
If mu_{a,b} = theta^{-a}/alpha_b for all a,b then Theta_COP(alpha) <= [(1-t)/theta + t/Theta]^{-1},
t = (alpha-u1)/(1-u1)  (harmonic interpolation; exact equivalence Theta_COP(alpha) < theta <=> Theta < theta).
Heuristic multi-start (MM + L-BFGS-B) search for catalytic violations; < 60 s CPU.
Also C_5 calibration (u1(C5)=1/phi): mu^{C5}_{1,1} vs (1/sqrt5)/2.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
import time
import numpy as np
from scipy.optimize import minimize

T0 = time.time()
rng = np.random.default_rng(1919)


def make_apply(n, alphas):
    dd = len(alphas)
    def ap(p):
        out = p.reshape((n,) * dd)
        acc = out
        for ax, s in enumerate(alphas):
            acc = acc + s * (np.roll(acc, 1, axis=ax) + np.roll(acc, -1, axis=ax))
        return acc.ravel()
    return ap


def search(n, alphas, nstarts, tcap):
    ap = make_apply(n, alphas); N = n ** len(alphas)
    def obj(x):
        s = x.sum(); q = x / s; Lq = ap(q); v = float(q @ Lq); g = 2 * Lq
        return v, (g - float(g @ q)) / s
    best = (np.inf, None); t = time.time()
    for k in range(nstarts):
        if time.time() - t > tcap: break
        kind = k % 3
        if kind == 0:
            x0 = rng.exponential(1.0, N)
        elif kind == 1:
            x0 = rng.exponential(1.0, N) * (rng.random(N) < 0.25) + 1e-9
        else:
            x0 = rng.exponential(1.0, N) ** 4 + 1e-9
        x0 /= x0.sum()
        for _ in range(200):                     # MM warm start
            x0 = x0 / np.maximum(ap(x0), 1e-30); x0 /= x0.sum()
        r = minimize(obj, x0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * N,
                     options={"maxiter": 3000, "ftol": 1e-15, "gtol": 1e-12})
        q = np.maximum(r.x, 0); q /= q.sum(); v = float(q @ ap(q))
        if v < best[0]: best = (v, q)
    return best


def run(n, a, b, alpha_b_val, nstarts, tcap):
    u1 = 1.0 / (2.0 * np.cos(np.pi / n)); th = n / (1.0 + 2.0 * u1)
    nocat = th ** (-a) / alpha_b_val
    v, q = search(n, [u1] * a + [1.0] * b, nstarts, tcap)
    print(f"  C_{n} mu_({a},{b}): heuristic min = {v:.10f}   no-catalysis = {nocat:.10f}   "
          f"ratio (nocat/min) = {nocat / v:.8f}   per-MS-coord catalytic factor = {(nocat / v) ** (1 / b):.6f}  "
          f"|supp|={(q > 1e-9).sum()}  t={time.time() - T0:.1f}s", flush=True)
    return v, q


print("theta(C7)=%.10f  u1=%.10f" % (7 / (1 + 1 / np.cos(np.pi / 7)), 1 / (2 * np.cos(np.pi / 7))))
run(5, 1, 1, 2, 60, 4)
run(7, 1, 1, 3, 80, 6)
run(7, 2, 1, 3, 40, 10)
run(7, 1, 2, 10, 40, 10)
run(7, 2, 2, 10, 12, 14)
run(5, 2, 2, 5, 20, 6)
print(f"total {time.time() - T0:.1f}s")
