#!/usr/bin/env python3
"""Seeded basin search for G_p at d=2 and d=4 (padded clique witness).

Uses analytic-gradient L-BFGS-B with exact singular-value thresholding.
For each p: seeds = witness, witness + perturbations at several scales,
random D N D^{-1} block similarities, and a few random starts.
Reports the best value and whether it beats the witness 3.5*2^p.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PAIRS = [(u, v) for u in range(7) for v in [(u + 1) % 7, (u - 1) % 7]]
PS = [0.02, 0.1, 0.3, 0.5]


def witness(d):
    """Clique witness N_2 for d=2; N_2 kron I_{d/2} for even d>=2."""
    if d == 2:
        N = np.zeros((14, 14), dtype=complex)
        for v in range(7):
            N[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
        for i in range(7):
            u = i
            w = (i + 1) % 7
            N[2 * u + 0, 2 * w + 1] = 1
            N[2 * w + 1, 2 * u + 0] = 1
        return N
    assert d % 2 == 0
    N2 = witness(2)
    return np.kron(N2, np.eye(d // 2, dtype=complex))


def encode(M, d):
    x = []
    for (u, v) in PAIRS:
        blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
        x.extend(blk.real.ravel()); x.extend(blk.imag.ravel())
    return np.array(x, dtype=float)


def build_M(x, d):
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in PAIRS:
        blk = (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk
        k += 2 * d * d
    return M


def obj_grad(x, d, p, tau=1e-10):
    M = build_M(x, d)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0)) / d
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    k = 0
    for (u, v) in PAIRS:
        blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
        g[k:k + 2 * d * d] = np.concatenate([blk.real.ravel(), blk.imag.ravel()])
        k += 2 * d * d
    return val, g


def trueval(M, d, p, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p) / d)


def main():
    rng = np.random.default_rng(777)
    res = {}
    for d in [2, 4]:
        N = witness(d)
        assert np.allclose(N[0:d, 0:d], np.eye(d))
        res[f"d{d}"] = {}
        xN = encode(N, d)
        nv = len(xN)
        for p in PS:
            base = trueval(N, d, p)
            best = (base, xN.copy(), "witness")
            seeds = [(xN, "witness")]
            for scale in [0.05, 0.2, 0.5, 1.0, 2.0]:
                seeds.append((xN + rng.normal(size=nv) * scale, f"pert{scale}"))
            # random block-similarity of witness
            for t in range(4):
                D = np.zeros((7 * d, 7 * d), dtype=complex)
                for v in range(7):
                    E = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)) * (0.3 + t)
                    E = E + np.eye(d)
                    if abs(np.linalg.det(E)) < 1e-2:
                        E = E + 2 * np.eye(d)
                    D[v * d:(v + 1) * d, v * d:(v + 1) * d] = E
                M = D @ N @ np.linalg.inv(D)
                seeds.append((encode(M, d), f"sim{t}"))
            for x0, tag in seeds:
                r = minimize(lambda x: obj_grad(x, d, p), x0, jac=True,
                             method="L-BFGS-B",
                             options=dict(maxiter=800, ftol=1e-16, gtol=1e-12))
                M = build_M(r.x, d)
                val = trueval(M, d, p)
                if val < best[0]:
                    best = (val, r.x.copy(), tag)
            res[f"d{d}"][str(p)] = dict(witness=base, best=float(best[0]),
                                         tag=best[2],
                                         improved=bool(best[0] < base - 1e-7))
            print(f"d={d} p={p}: witness {base:.6f}, best {best[0]:.6f} ({best[2]})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
