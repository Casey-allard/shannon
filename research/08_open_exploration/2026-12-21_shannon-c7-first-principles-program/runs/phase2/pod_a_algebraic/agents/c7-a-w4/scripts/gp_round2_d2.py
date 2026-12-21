#!/usr/bin/env python3
"""Phase 2: broad multi-start analytic-gradient search for G_p at d=2,
non-block-circulant, with eps-homotopy smoothing + exact final polish.

Objective (exact): (1/2) sum_{sigma_i>tau} sigma_i^p.
Smoothed stage: (1/2) sum (sigma_i^2+eps^2)^{p/2}, gradient analytic.
Seeds: identity, clique witness, witness perturbations, random block-diagonal
similarity transforms D N D^{-1}, and random Gaussian/sparse/phase starts.
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PAIRS = [(u, v) for u in range(7) for v in [(u + 1) % 7, (u - 1) % 7]]
PS = [0.005, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9]


def witness():
    N = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        N[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    for i in range(7):
        u = i
        w = (i + 1) % 7
        N[2 * u + 0, 2 * w + 1] = 1
        N[2 * w + 1, 2 * u + 0] = 1
    return N


def encode(M):
    x = []
    for (u, v) in PAIRS:
        blk = M[2 * u:2 * u + 2, 2 * v:2 * v + 2]
        x.extend(blk.real.ravel()); x.extend(blk.imag.ravel())
    return np.array(x, dtype=float)


def build_M(x):
    M = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    k = 0
    for (u, v) in PAIRS:
        M[2 * u:2 * u + 2, 2 * v:2 * v + 2] = \
            (x[k:k + 4] + 1j * x[k + 4:k + 8]).reshape(2, 2)
        k += 8
    return M


def obj_grad(x, p, eps):
    M = build_M(x)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    if eps > 0:
        se = np.sqrt(s * s + eps * eps)
        val = float(np.sum(se ** p)) / 2.0
        w = p * s * (se ** (p - 2.0)) / 2.0
    else:
        mask = s > 1e-10
        val = float(np.sum(s[mask] ** p)) / 2.0
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0)) / 2.0
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    k = 0
    for (u, v) in PAIRS:
        blk = G[2 * u:2 * u + 2, 2 * v:2 * v + 2]
        g[k:k + 8] = np.concatenate([blk.real.ravel(), blk.imag.ravel()])
        k += 8
    return val, g


def trueval(M, p, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p) / 2.0)


def rand_sim(rng):
    N = witness()
    D = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        E = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        E = E + (0.5 + rng.random()) * np.eye(2)
        if abs(np.linalg.det(E)) < 1e-3:
            E = E + 2 * np.eye(2)
        D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = E
    return D @ N @ np.linalg.inv(D)


def main():
    rng = np.random.default_rng(20261222)
    N = witness()
    xN = encode(N)
    res = {}
    for p in PS:
        base = trueval(N, p)
        seeds = [(np.zeros(112), "identity"), (xN, "witness")]
        for sc in [0.05, 0.2, 0.5, 1.0, 2.0]:
            seeds.append((xN + rng.normal(size=112) * sc, f"wpert{sc}"))
        for t in range(2):
            seeds.append((encode(rand_sim(rng)), f"sim{t}"))
        for t in range(8):
            sc = 10 ** rng.uniform(-2.0, 0.7)
            x0 = rng.normal(size=112) * sc
            if t % 2 == 0:
                x0 = np.round(x0)
            seeds.append((x0, f"rand{t}"))
        best = (base, xN.copy(), "witness")
        for x0, tag in seeds:
            x = x0.copy()
            for eps in [1e-2, 1e-4, 1e-6]:
                r = minimize(lambda z: obj_grad(z, p, eps), x, jac=True, method="L-BFGS-B",
                             options=dict(maxiter=120, ftol=1e-14, gtol=1e-9))
                x = r.x
            r = minimize(lambda z: obj_grad(z, p, 0.0), x, jac=True, method="L-BFGS-B",
                         options=dict(maxiter=400, ftol=1e-16, gtol=1e-12))
            val = trueval(build_M(r.x), p)
            if val < best[0]:
                best = (val, r.x.copy(), tag)
        res[str(p)] = dict(witness=base, best=float(best[0]), tag=best[2],
                           improved=bool(best[0] < base - 1e-7),
                           n_seeds=len(seeds))
        print(f"d=2 p={p}: witness {base:.6f}, best {best[0]:.6f} ({best[2]}) "
              f"improved={res[str(p)]['improved']}", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
