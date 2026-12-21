#!/usr/bin/env python3
"""Focused optimization of fractional Schatten-p G_p with exact rank thresholding.

Objective for M (d-representation):
    f_p(M) = (1/d) sum_{sigma_i > tau} sigma_i^p
Gradient: (1/d) p sigma_i^{p-1} u_i v_i^H restricted to free edge blocks.

Seeds include: identity, random, and the AP low-rank representations found by
block_representation_probe.py (if present).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def allowed_pairs(A):
    n = A.shape[0]
    return [(u, v) for u in range(n) for v in range(n) if u != v and A[u, v] == 1]


def build_M(x, A, d, pairs):
    n = A.shape[0]
    M = np.zeros((n * d, n * d), dtype=complex)
    for v in range(n):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in pairs:
        blk = x[k:k + 2 * d * d].reshape(2, d, d)
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk[0] + 1j * blk[1]
        k += 2 * d * d
    return M


def encode(M, A, d, pairs):
    x = []
    for (u, v) in pairs:
        blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
        x.extend(blk.real.ravel())
        x.extend(blk.imag.ravel())
    return np.array(x, dtype=float)


def obj_grad(x, A, d, pairs, p, tau=1e-9):
    M = build_M(x, A, d, pairs)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0)) / d
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    k = 0
    for (u, v) in pairs:
        blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
        g[k:k + 2 * d * d] = np.concatenate([blk.real.ravel(), blk.imag.ravel()])
        k += 2 * d * d
    return val, g


def value(M, d, p, tau=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p) / d)


def optimize(A, d, p, starts, seed=1, maxiter=1500, tau=1e-10):
    pairs = allowed_pairs(A)
    nvar = len(pairs) * 2 * d * d
    rng = np.random.default_rng(seed)
    cands = list(starts)
    for _ in range(6):
        cands.append(rng.normal(size=nvar) * rng.choice([0.02, 0.1, 0.4, 1.0, 3.0]))
    best = (np.inf, None, None)
    for x0 in cands:
        res = minimize(lambda x: obj_grad(x, A, d, pairs, p, tau), x0, jac=True,
                       method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-12))
        M = build_M(res.x, A, d, pairs)
        v = value(M, d, p, tau)
        if v < best[0]:
            best = (v, res.x.copy(), M.copy())
    v, x, M = best
    s = np.linalg.svd(M, compute_uv=False)
    return dict(value=v, sigma=[float(t) for t in s])


def main():
    res = {}
    targets = [("C5", 5, 2, 5), ("C7", 7, 2, 7), ("C7", 7, 1, 4)]
    for name, q, d, atr in targets:
        A = cycle_adj(q)
        pairs = allowed_pairs(A)
        # seeds
        nvar = len(pairs) * 2 * d * d
        starts = [np.zeros(nvar)]
        apfile = os.path.join(HERE, "..", "outputs",
                              f"block_representation_probe_{name}_d{d}_r{atr}_M.npy")
        if os.path.exists(apfile):
            Map = np.load(apfile)
            # make sure shape matches (it should)
            if Map.shape == (q * d, q * d):
                starts.append(encode(Map, A, d, pairs))
                # scaled versions toward identity
                M0 = np.eye(q * d, dtype=complex)
                for t in [0.2, 0.5, 1.0, 1.5, 2.0]:
                    starts.append(encode(M0 + t * (Map - M0), A, d, pairs))
        res[f"{name}_d{d}"] = {}
        for p in [0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5]:
            r = optimize(A, d, p, starts, seed=77 + int(100 * p))
            res[f"{name}_d{d}"][str(p)] = r
            print(f"{name} d={d} p={p}: G_p <= {r['value']:.6f}  "
                  f"sigma_top={[round(t,3) for t in r['sigma'][:4]]} "
                  f"nz={sum(1 for t in r['sigma'] if t>1e-10)}", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
