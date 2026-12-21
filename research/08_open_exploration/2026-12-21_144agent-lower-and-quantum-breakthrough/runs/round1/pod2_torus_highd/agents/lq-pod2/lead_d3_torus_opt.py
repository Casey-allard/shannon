#!/usr/bin/env python3
"""Lead probe: soft-cube max-min dispersion for unit cubes on (R/(7/2)Z)^3.

Slice bound: M_torus(3) <= floor(3.5 * M_torus(2)) = floor(3.5*10) = 35.
M=35 would give torus packing rate 3.271 and product records d=6,9,12,15.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
L = 3.5
HALF = L / 2


def cyc_and_grad(dx):
    """dx in [-L,L]; returns cyclic distance and sign of derivative wrt x_i."""
    ad = np.abs(dx)
    cd = np.minimum(ad, L - ad)
    sg = np.where(ad <= HALF, np.sign(dx), -np.sign(dx))
    return cd, sg


def energy_grad(x, M, beta=30.0):
    """x: flat (M*3). E = sum_{i<j} (max(0, 1 - d_soft))^2 with
    d_soft = (1/beta) log sum_k exp(beta * cyc_k), using stable logsumexp."""
    X = x.reshape(M, 3)
    iu = np.triu_indices(M, 1)
    dx = X[iu[0]] - X[iu[1]]  # (P,3) in (-L,L)
    ad = np.abs(dx)
    cd = np.minimum(ad, L - ad)
    sg = np.where(ad <= HALF, np.sign(dx), -np.sign(dx))
    z = beta * cd
    zmax = z.max(axis=1, keepdims=True)
    ez = np.exp(z - zmax)
    se = ez.sum(axis=1, keepdims=True)
    dsoft = (zmax[:, 0] + np.log(se[:, 0])) / beta
    viol = np.maximum(0.0, 1.0 - dsoft)
    E = float((viol ** 2).sum())
    if E == 0.0:
        return E, np.zeros_like(x)
    w = ez / se  # softmax weights (P,3)
    dE_ddsoft = -2.0 * viol  # (P,)
    # d dsoft/d x_i = sum_k w_k * sg_k ; d dsoft/d x_j = -...
    gpair = dE_ddsoft[:, None] * w * sg * beta / beta  # (P,3): note d dsoft/d cyc = w
    # gradient wrt dx = dE/ddsoft * w * sg
    gdx = dE_ddsoft[:, None] * w * sg
    g = np.zeros_like(X)
    np.add.at(g, iu[0], gdx)
    np.add.at(g, iu[1], -gdx)
    return E, g.reshape(-1)


def min_sep(X):
    M = len(X)
    iu = np.triu_indices(M, 1)
    dx = X[iu[0]] - X[iu[1]]
    ad = np.abs(dx) % L
    cd = np.minimum(ad, L - ad)
    d = cd.max(axis=1)
    return float(d.min()), float(np.mean(d))


def optimize(M, restarts=20, iters=600, seed=0, beta0=20.0, beta1=250.0, verbose=True):
    rng = np.random.default_rng(seed)
    best = (-1.0, None)
    for r in range(restarts):
        # initialization: jittered grid or random
        if r % 2 == 0:
            # random uniform
            X = rng.uniform(0, L, size=(M, 3))
        else:
            # start from rows of a 3D jittered lattice-like seed
            n = int(round(M ** (1 / 3)))
            base = np.array([[a, b, c] for a in range(n) for b in range(n) for c in range(n)], dtype=float)
            base = base * (L / n) + rng.normal(0, 0.04, size=(len(base), 3))
            if len(base) < M:
                extra = rng.uniform(0, L, size=(M - len(base), 3))
                base = np.concatenate([base, extra])
            X = base[:M] % L
        x = X.reshape(-1).copy()
        for bi in range(4):
            beta = beta0 * (beta1 / beta0) ** (bi / 3.0)
            res = minimize(energy_grad, x, args=(M, beta), jac=True, method="L-BFGS-B",
                           options={"maxiter": iters, "ftol": 1e-14, "gtol": 1e-10})
            x = res.x
            ms, md = min_sep(x.reshape(M, 3) % L)
            x = (x.reshape(M, 3) % L).reshape(-1)
            if ms > best[0]:
                best = (ms, x.reshape(M, 3).copy())
                if verbose:
                    print(f"  M={M} r={r} beta={beta:.0f} E={res.fun:.6g} minsep={ms:.9f} mean={md:.4f} best={best[0]:.9f}", flush=True)
            if ms >= 1.0 + 1e-6:
                return best
    return best


if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 35
    restarts = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    t0 = time.time()
    ms, X = optimize(M, restarts=restarts, seed=seed)
    print(f"M={M} best minsep={ms:.12f} after {time.time()-t0:.1f}s", flush=True)
    out = {"M": M, "d": 3, "best_minsep": ms, "seconds": time.time() - t0,
           "points_float": X.tolist() if X is not None else None, "seed": seed}
    (HERE / f"lead_d3_opt_M{M}_s{seed}.json").write_text(json.dumps(out))
