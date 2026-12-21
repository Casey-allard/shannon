#!/usr/bin/env python3
"""Phase 6 (b): search for a counterexample to the top-k singular-product
conjecture for d-representations of C7:

    prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.

We minimize  F(M) = - sum_{i<=k} log sigma_i(M)  over d-representations
(block-diagonal I_d, zero non-edge blocks, free edge blocks), with analytic
gradient, many random/structured seeds (identity, perturbations, phase twists,
large norms).  Reports minimum product found for d=1,2,3.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PAIRS = [(u, v) for u in range(7) for v in [(u + 1) % 7, (u - 1) % 7]]


def build(x, d):
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in PAIRS:
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = \
            (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
        k += 2 * d * d
    return M


def obj_grad(x, d, k, tau=1e-11):
    M = build(x, d)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    kk = min(k, len(s))
    # product of top kk singular values
    vals = np.maximum(s[:kk], tau)
    f = -float(np.sum(np.log(vals)))
    w = np.zeros_like(s)
    w[:kk] = -1.0 / vals
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    t = 0
    for (u, v) in PAIRS:
        blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
        g[t:t + 2 * d * d] = np.concatenate([blk.real.ravel(), blk.imag.ravel()])
        t += 2 * d * d
    return f, g


def prodtop(x, d, k, tau=1e-12):
    s = np.linalg.svd(build(x, d), compute_uv=False)
    kk = min(k, len(s))
    return float(np.prod(np.maximum(s[:kk], tau))), s


def main():
    rng = np.random.default_rng(20261224)
    res = {}
    for d in [1, 2, 3]:
        k = math.ceil(7 * d / 2)
        nv = len(PAIRS) * 2 * d * d
        seeds = [np.zeros(nv)]
        # small perturbations around identity
        for sc in [0.01, 0.05, 0.2, 0.5, 1.0]:
            for _ in range(2 if d < 3 else 1):
                seeds.append(rng.normal(size=nv) * sc)
        # random larger scales / sparse
        nrand = 60 if d == 1 else (30 if d == 2 else 8)
        for t in range(nrand):
            sc = 10 ** rng.uniform(-3, 0.5)
            x = rng.normal(size=nv) * sc
            if t % 3 == 0:
                x = np.round(x)
            seeds.append(x)
        best = (np.inf, None, None)
        for x0 in seeds:
            r = minimize(lambda z: obj_grad(z, d, k), x0, jac=True, method="L-BFGS-B",
                         options=dict(maxiter=500, ftol=1e-15, gtol=1e-11))
            pr, s = prodtop(r.x, d, k)
            if pr < best[0]:
                best = (pr, r.x.copy(), s.copy())
        res[str(d)] = dict(k=k, best_product=float(best[0]),
                           log_product=float(math.log(best[0])),
                           n_starts=len(seeds),
                           below_one=bool(best[0] < 1.0 - 1e-9),
                           sigma=[float(t) for t in best[2]])
        print(f"d={d} k={k}: min top-k product = {best[0]:.12f} "
              f"(below1={res[str(d)]['below_one']}); sigma[:k+2]="
              f"{[round(float(t),4) for t in best[2][:k+2]]}", flush=True)
    # explicit one-edge-block t=1.1 example
    d = 2
    x = np.zeros(len(PAIRS) * 2 * d * d)
    # pick one ordered edge block (0,1) and (1,0)? B1=I*t and B2=I*t
    # PAIRS index: find (0,1) and (1,0)
    for idx, (u, v) in enumerate(PAIRS):
        if (u, v) in [(0, 1), (1, 0)]:
            x[idx * 8:idx * 8 + 4] = 1.1 * np.eye(2).ravel()
    pr, s = prodtop(x, d, 7)
    print("one-edge t=1.1: top7 product=", pr, "sigma=", np.round(s, 4))
    res["one_edge_t1.1"] = dict(top7_product=pr, sigma=[float(t) for t in s])
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
