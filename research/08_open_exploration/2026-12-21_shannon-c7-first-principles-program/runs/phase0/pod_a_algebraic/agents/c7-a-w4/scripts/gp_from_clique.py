#!/usr/bin/env python3
"""Explicit fractional-Haemers-optimal d=2 representation for odd cycles
from the clique partition P_i = {(i,0),(i+1,1)} of C_q[K_2], and local
Schatten-p optimization seeded from it.

N = sum_i 1_{P_i} 1_{P_i}^T  (disjoint supports; rank q, sigma = 2 for all q).
Profile: G_p(C_q) <= (q/2) 2^p  (q odd).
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


def clique_rep(q):
    """d=2 representation of C_q: N indexed by (i,a), nonzero on pairs
    {(i,0),(i+1,1)} with value 1."""
    N = np.zeros((2 * q, 2 * q), dtype=complex)
    for i in range(q):
        a = i * 2 + 0
        b = ((i + 1) % q) * 2 + 1
        N[a, a] = 1
        N[b, b] = 1
        N[a, b] = 1
        N[b, a] = 1
    return N


def verify_rep(N, A, d):
    n = A.shape[0]
    ok = True
    for u in range(n):
        bu = N[u * d:(u + 1) * d, u * d:(u + 1) * d]
        ok &= bool(np.allclose(bu, np.eye(d)))
        for v in range(n):
            if u != v and A[u, v] == 0:
                ok &= bool(np.allclose(N[u * d:(u + 1) * d, v * d:(v + 1) * d], 0))
    return ok


def allowed_pairs(A):
    n = A.shape[0]
    return [(u, v) for u in range(n) for v in range(n) if u != v and A[u, v] == 1]


def encode(M, A, d, pairs):
    x = []
    for (u, v) in pairs:
        blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
        x.extend(blk.real.ravel())
        x.extend(blk.imag.ravel())
    return np.array(x, dtype=float)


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


def obj_grad(x, A, d, pairs, p, tau=1e-10):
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


def true_val(M, d, p, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p) / d)


res = {}
for q in [5, 7]:
    A = cycle_adj(q)
    d = 2
    pairs = allowed_pairs(A)
    N = clique_rep(q)
    assert verify_rep(N, A, d)
    sN = np.linalg.svd(N, compute_uv=False)
    row = dict(valid=verify_rep(N, A, d), singular_values=[float(t) for t in sN[:12]])
    print(f"C{q} clique rep valid, rank={sum(1 for t in sN if t>1e-9)}, sigma[:6]={sN[:6]}")
    xN = encode(N, A, d, pairs)
    rng = np.random.default_rng(31)
    res[f"C{q}"] = {}
    for p in [0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75]:
        prof = float(np.sum(sN ** p) / d)
        best = (prof, xN)
        # local searches: exact seed and perturbed seeds
        for t in range(8):
            x0 = xN if t == 0 else xN + rng.normal(size=len(xN)) * rng.choice([0.01, 0.05, 0.2])
            r = minimize(lambda x: obj_grad(x, A, d, pairs, p), x0, jac=True,
                         method="L-BFGS-B", options=dict(maxiter=1200, ftol=1e-16, gtol=1e-12))
            v = true_val(build_M(r.x, A, d, pairs), d, p)
            if v < best[0]:
                best = (v, r.x.copy())
        res[f"C{q}"][str(p)] = dict(profile_clique=prof, best=float(best[0]))
        print(f"  C{q} p={p}: clique profile {prof:.5f} -> local best {best[0]:.5f}", flush=True)
if OUT:
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)
print("DONE")
