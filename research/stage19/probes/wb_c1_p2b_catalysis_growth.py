#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 1 / Probe 2b -- quantify PSD-critical catalysis
  kappa_a := (1/mu_{a,1}) / theta^a ,  mu_{a,1} = m( w_{u1}^{(x)a} (x) (I + A_{C7}) )
kappa_a in [alpha(C7)=3, theta=3.3177]; kappa_a -> theta would mean TOTAL catalysis (flat Psi).
Also small-catalyst table: 1/m( w_{u1}^{C7} (x) (I + A_H) ) for H = K2, P3, P4, P5, C5, C7.
Multi-start MM + L-BFGS-B, seeded with tensor products of lower optima.  < 60 s CPU.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
import time
import numpy as np
from scipy.optimize import minimize
T0 = time.time(); rng = np.random.default_rng(2024)
u1 = 1 / (2 * np.cos(np.pi / 7)); TH = 7 / (1 + 2 * u1)


def cyc_apply(arr, ax, s):
    return arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))


def make_ap(a, H=None):
    """axes 0..a-1: C7 with u1; last axis: kernel I + A_H (H adjacency matrix, default C7)."""
    if H is None:
        H = np.zeros((7, 7))
        for i in range(7): H[i, (i + 1) % 7] = H[i, (i - 1) % 7] = 1
    K = np.eye(H.shape[0]) + H; nH = H.shape[0]; shape = (7,) * a + (nH,)
    def ap(p):
        arr = p.reshape(shape)
        for ax in range(a): arr = cyc_apply(arr, ax, u1)
        return np.tensordot(arr, K, axes=([a], [0])).ravel()
    return ap, int(np.prod(shape))


def opt(ap, N, seeds, tcap):
    def obj(x):
        s = x.sum(); q = x / s; Lq = ap(q); g = 2 * Lq
        return float(q @ Lq), (g - float(g @ q)) / s
    best = (np.inf, None); t = time.time()
    for x0 in seeds:
        if time.time() - t > tcap: break
        x0 = np.maximum(x0, 1e-12); x0 = x0 / x0.sum()
        for _ in range(150):
            x0 = x0 / np.maximum(ap(x0), 1e-30); x0 /= x0.sum()
        r = minimize(obj, x0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * N,
                     options={"maxiter": 4000, "ftol": 1e-15, "gtol": 1e-12})
        q = np.maximum(r.x, 0); q /= q.sum(); v = float(q @ ap(q))
        if v < best[0]: best = (v, q)
    return best


def rnd(N, k):
    out = []
    for i in range(k):
        x = rng.exponential(1.0, N)
        if i % 3 == 1: x *= rng.random(N) < 0.2
        if i % 3 == 2: x = x ** 4
        out.append(x + 1e-12)
    return out


print("== small catalysts: 1/m(w_u1 (x) (I+A_H)) vs no-catalysis theta*alpha(H) ==")
def path(n):
    H = np.zeros((n, n))
    for i in range(n - 1): H[i, i + 1] = H[i + 1, i] = 1
    return H
def cycle(n):
    H = path(n); H[0, n - 1] = H[n - 1, 0] = 1; return H
for name, H, al in [("K2", path(2), 1), ("P3", path(3), 2), ("P4", path(4), 2), ("P5", path(5), 3),
                    ("C5", cycle(5), 2), ("C7", cycle(7), 3)]:
    ap, N = make_ap(1, H)
    v, q = opt(ap, N, rnd(N, 40), 3.0)
    print(f"  H={name}: 1/m = {1/v:.10f}   theta*alpha(H) = {TH*al:.10f}   ratio = {1/v/(TH*al):.8f}", flush=True)

print("== kappa_a = (1/mu_{a,1})/theta^a ==")
best_prev = None
for a in (1, 2, 3):
    ap, N = make_ap(a)
    seeds = rnd(N, {1: 60, 2: 30, 3: 8}[a])
    if best_prev is not None:
        unif = np.ones(7) / 7
        P = best_prev.reshape((7,) * (a - 1) + (7,))
        seeds.insert(0, np.einsum("i,...->i...", unif, P).ravel())          # uniform (x) previous optimum
        seeds.insert(0, np.einsum("i,...->i...", unif, P).ravel() * (1 + 0.05 * rng.random(N)))
    v, q = opt(ap, N, seeds, {1: 6, 2: 12, 3: 25}[a])
    best_prev = q
    print(f"  a={a}: 1/mu_(a,1) = {1/v:.8f}   kappa_a = {1/v/TH**a:.8f}   (alpha=3, theta={TH:.6f})  "
          f"|supp|={(q>1e-9).sum()}  t={time.time()-T0:.1f}s", flush=True)
print(f"total {time.time()-T0:.1f}s")
