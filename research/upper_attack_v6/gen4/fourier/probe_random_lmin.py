#!/usr/bin/env python3
"""Test random linear subspaces U = W^perp at kappa in [0.30, 0.38] for n = 6..11:
1. Measure lambda_min^perp(Phi_U), 1 - lambda_min^perp, Var_nz(lambda), c(W), d_edge(U),
   and compare S4 ratio vs Phi_U^{(beta)} ratio vs global 1/(1+c(W))!
2. Measure exact bad-sublevel counts |B_tau| for tau = 0.5, 0.8, 0.9 vs lambda(0)!
"""
import math, itertools, time
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
alpha = 0.5 / c_pi7

def eval_random_subspaces(n, r, n_samples=15, seed=42):
    k = n - r
    rng = np.random.default_rng(seed)
    xs = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int16)
    lmins, vars_nz, cws, d_edges, s4_rats, glob_rats = [], [], [], [], [], []
    b50s, b80s, lam0s = [], [], []
    for _ in range(n_samples):
        P = rng.integers(0, 7, size=(r, k))
        # G = [-P^T | I_k] (k x n)
        G = np.zeros((k, n), dtype=np.int16)
        G[:, :r] = (-P.T) % 7
        G[:, r:] = np.eye(k, dtype=np.int16)
        us = (xs @ G) % 7
        mask = np.all((us == 0) | (us == 1) | (us == 6), axis=1)
        xs_e = xs[mask]
        wts = np.count_nonzero(us[mask], axis=1)
        arr = np.zeros((7,) * k, dtype=np.float64)
        arr[tuple(xs_e.T)] = alpha ** wts
        lam = np.fft.fftn(arr).real.ravel()
        lam0 = float(lam[0])
        nz = lam[1:]
        lmin = float(np.min(nz))
        var_nz = float(np.mean((nz - 1.0) ** 2))
        cW = lam0 * (theta7 ** n) / (7 ** k) - 1.0
        nz_wts = wts[wts > 0]
        d_edge = int(np.min(nz_wts)) if len(nz_wts) > 0 else n + 1
        glob = 1.0 / (1.0 + max(0.0, cW))
        if lmin > 0 and lam0 > 1:
            s4 = (1.0 - lmin) / ((1.0 + max(0.0, cW)) - lmin * (theta7 ** n) / (7 ** k))
        else:
            s4 = glob
        lmins.append(lmin); vars_nz.append(var_nz); cws.append(cW)
        d_edges.append(d_edge); s4_rats.append(s4); glob_rats.append(glob)
        b50s.append(int(np.sum(nz < 0.5))); b80s.append(int(np.sum(nz < 0.8))); lam0s.append(lam0)
    print(f"({n:2d},{r},{k}) kappa={r/n:.4f} | med c(W)={np.median(cws):.4f}, med lam0={np.median(lam0s):.3f}, "
          f"med d_edge={np.median(d_edges):.1f}, med Var_nz={np.median(vars_nz):.5f} | "
          f"lmin med={np.median(lmins):.4f} (min={min(lmins):.4f}), med |B_0.5|={np.median(b50s):.0f}, "
          f"med glob={np.median(glob_rats):.4f}, med S4={np.median(s4_rats):.4f} (S4^(1/n)={np.median(s4_rats)**(1/n):.5f})")

for n, r, ns in [(6, 2, 20), (8, 3, 20), (9, 3, 15), (10, 3, 10), (11, 4, 10), (10, 4, 15)]:
    eval_random_subspaces(n, r, ns)
