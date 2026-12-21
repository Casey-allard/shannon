#!/usr/bin/env python3
"""Analytic-gradient optimization of the fractional Schatten-p bound

    G_p(G) = inf_{d>=1, M a d-representation of G} ||M||_p^p / d ,
    ||M||_p^p = sum_i sigma_i(M)^p.

A d-representation has blocks M_uv in C^{d x d} with M_vv = I_d and
M_uv = 0_d whenever uv is a non-edge (u != v).

Laws: G_p >= alpha, G_p submultiplicative under strong product,
      G_p -> H_f (fractional Haemers) as p -> 0+, G_p = |V| for p >= 1.
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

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
    N = n * d
    M = np.zeros((N, N), dtype=complex)
    for v in range(n):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in pairs:
        blk = x[k:k + 2 * d * d].reshape(2, d, d)
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk[0] + 1j * blk[1]
        k += 2 * d * d
    return M


def obj_grad(x, A, d, pairs, p, eps=1e-7):
    M = build_M(x, A, d, pairs)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    if eps > 0:
        val = float(np.sum((s * s + eps * eps) ** (p / 2.0)))
        w = p * s * (s * s + eps * eps) ** (p / 2.0 - 1.0)
    else:
        val = float(np.sum(s ** p))
        w = p * (s ** (p - 1.0))
    G = (U * w) @ Vh  # p U diag(sigma^{p-1}) V^H  (regularised)
    gr = np.zeros_like(x)
    k = 0
    for (u, v) in pairs:
        blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
        gr[k:k + 2 * d * d] = np.concatenate([blk.real.ravel(), blk.imag.ravel()])
        k += 2 * d * d
    return val, gr


def true_value(M, p, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tol]
    return float(np.sum(s ** p))


def optimize(A, d, p, n_starts=12, seed=5, maxiter=600, eps=1e-7):
    pairs = allowed_pairs(A)
    nvar = len(pairs) * 2 * d * d
    rng = np.random.default_rng(seed)
    best = (np.inf, None)
    starts = [np.zeros(nvar)]
    for _ in range(n_starts):
        starts.append(rng.normal(0.0, 1.0, size=nvar) * rng.choice([0.05, 0.2, 0.5, 1.0]))
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, A, d, pairs, p, eps), x0, jac=True,
                       method="L-BFGS-B", options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-11))
        M = build_M(res.x, A, d, pairs)
        val = true_value(M, p) / d
        if val < best[0]:
            best = (val, res.x.copy(), M.copy())
    val, x, M = best
    s = np.linalg.svd(M, compute_uv=False)
    return dict(p=p, d=d, value=val, sigma=[float(t) for t in s],
                n_edges=len(pairs))


def main():
    res = {}
    for name, q, ds, ps in [
        ("C5", 5, [1, 2, 3], [0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0]),
        ("C7", 7, [1, 2], [0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0]),
    ]:
        A = cycle_adj(q)
        res[name] = {}
        for d in ds:
            res[name][str(d)] = {}
            for p in ps:
                r = optimize(A, d, p, n_starts=6, seed=100 + 10 * d + int(p * 10))
                res[name][str(d)][str(p)] = r
                print(f"{name} d={d} p={p:.2f} value={r['value']:.6f}", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
