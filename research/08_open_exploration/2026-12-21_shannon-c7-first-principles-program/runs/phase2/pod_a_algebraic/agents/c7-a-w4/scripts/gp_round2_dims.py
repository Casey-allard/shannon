#!/usr/bin/env python3
"""Phase 2: general (non-block-circulant) d=3,4,5,6 d-representation search.

Seeds: identity; direct sum N2 (+) I_{d-2}; padded clique N2 tensor I_{d/2}
(even d); perturbations and a few random starts.  Analytic gradient.
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PAIRS = [(u, v) for u in range(7) for v in [(u + 1) % 7, (u - 1) % 7]]
PS = [0.02, 0.1, 0.3, 0.5]


def witness2():
    N = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        N[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    for i in range(7):
        u = i; w = (i + 1) % 7
        N[2 * u + 0, 2 * w + 1] = 1
        N[2 * w + 1, 2 * u + 0] = 1
    return N


def make_seed(d, kind):
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    if kind == "identity":
        return M
    if kind == "witness" and d % 2 == 0:
        N2 = witness2()
        N = np.kron(N2, np.eye(d // 2, dtype=complex))
        return N
    if kind == "direct":
        for i in range(7):
            u = i; w = (i + 1) % 7
            M[u * d + 0, w * d + 1] = 1
            M[w * d + 1, u * d + 0] = 1
        return M
    raise ValueError(kind)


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
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = \
            (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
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
    rng = np.random.default_rng(909)
    res = {}
    for d in [3, 4, 5, 6]:
        res[str(d)] = {}
        kinds = ["identity", "direct"]
        if d % 2 == 0:
            kinds.append("witness")
        base_seed = make_seed(d, "witness" if d % 2 == 0 else "direct")
        xbase = encode(base_seed, d)
        nv = len(xbase)
        for p in PS:
            base_val = trueval(base_seed, d, p)
            best = (base_val, xbase.copy(), "base")
            seeds = []
            for k in kinds:
                seeds.append((encode(make_seed(d, k), d), k))
            for sc in [0.05, 0.3, 1.0]:
                seeds.append((xbase + rng.normal(size=nv) * sc, f"pert{sc}"))
            for t in range(2 if d <= 5 else 1):
                seeds.append((rng.normal(size=nv) * 0.3, f"rand{t}"))
            for x0, tag in seeds:
                r = minimize(lambda z: obj_grad(z, d, p), x0, jac=True, method="L-BFGS-B",
                             options=dict(maxiter=350 if d >= 6 else 500,
                                          ftol=1e-15, gtol=1e-11))
                v = trueval(build_M(r.x, d), d, p)
                if v < best[0]:
                    best = (v, r.x.copy(), tag)
            res[str(d)][str(p)] = dict(base=base_val, best=float(best[0]), tag=best[2],
                                       improved=bool(best[0] < base_val - 1e-7))
            print(f"d={d} p={p}: base {base_val:.6f}, best {best[0]:.6f} ({best[2]})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
