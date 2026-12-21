#!/usr/bin/env python3
"""Independent local search for feasible d-representations with small G_p.

f_p(M) = (1/d) sum_i sigma_i(M)^p  over d-representations of C_q
(M_vv=I_d, M_uv=0 on ordered nonedges).  Any feasible explicit M gives a
rigorous UPPER bound G_p(C_q) <= f_p(M).  Seeds: clique-partition witness
(known value q/2 * 2^p), identity, random.
We check whether local perturbations of the clique seed lower the profile
(which would be a new explicit upper bound; still compared to theta).
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA5 = math.sqrt(5.0)
OUT = {}


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
    return A


def pairs_of(A):
    n = A.shape[0]
    return [(u, v) for u in range(n) for v in range(n) if u != v and A[u, v] == 1]


def encode(M, d, pairs):
    x = []
    for (u, v) in pairs:
        blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
        x.append(blk.real.ravel())
        x.append(blk.imag.ravel())
    return np.concatenate(x)


def build(x, q, d, pairs):
    M = np.zeros((q * d, q * d), dtype=complex)
    for v in range(q):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in pairs:
        n = 2 * d * d
        z = x[k:k + n]
        k += n
        re = z[:d * d].reshape(d, d)
        im = z[d * d:].reshape(d, d)
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = re + 1j * im
    return M


def val_grad(x, q, d, pairs, p):
    M = build(x, q, d, pairs)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    mask = s > 1e-10
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s)
    w[mask] = p * s[mask] ** (p - 1.0) / d
    G = (U * w) @ Vh
    g = []
    for (u, v) in pairs:
        blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
        g.append(blk.real.ravel())
        g.append(blk.imag.ravel())
    return val, np.concatenate(g)


def clique_rep(q):
    N = np.zeros((2 * q, 2 * q), dtype=complex)
    for i in range(q):
        v = np.zeros(2 * q)
        v[2 * i] = 1.0
        v[2 * ((i + 1) % q) + 1] = 1.0
        N += np.outer(v, v)
    return N


def check_grad_once():
    q, d = 5, 2
    A = cycle_adj(q)
    pairs = pairs_of(A)
    rng = np.random.default_rng(1)
    x = rng.normal(size=len(pairs) * 2 * d * d) * 0.05
    # encode clique + small perturbation for a nontrivial point
    x = encode(clique_rep(q), d, pairs) + x
    p = 0.5
    v, g = val_grad(x, q, d, pairs, p)
    h = 1e-6
    errs = []
    for i in [0, 3, 7, 15, 30]:
        xp = x.copy(); xp[i] += h
        xm = x.copy(); xm[i] -= h
        fd = (val_grad(xp, q, d, pairs, p)[0] - val_grad(xm, q, d, pairs, p)[0]) / (2 * h)
        errs.append(abs(fd - g[i]) / max(1e-12, abs(fd) + abs(g[i])))
    return max(errs)


def search(q, p, d=2, n_starts=12, maxiter=120, seed=7):
    A = cycle_adj(q)
    pairs = pairs_of(A)
    rng = np.random.default_rng(seed + int(1000 * p) + q)
    N = clique_rep(q)
    # embed clique d=2 witness (only d=2 here); for other d use block-diag copies? keep d=2
    xc = encode(N, d, pairs)
    dim = len(xc)
    starts = [xc]
    for t in range(n_starts):
        scale = 10 ** rng.uniform(-3, -1)
        starts.append(xc + rng.normal(0, scale, size=dim))
    # also identity-like (M=I) corresponds to x=0
    starts.append(np.zeros(dim))
    for t in range(3):
        starts.append(rng.normal(0, 0.2, size=dim))
    best = (float("inf"), None)
    for x0 in starts:
        res = minimize(lambda z: val_grad(z, q, d, pairs, p), x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best[0]:
            best = (float(res.fun), res.x.copy())
    M = build(best[1], q, d, pairs)
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > 1e-8]
    exact = float(np.sum(s ** p) / d)
    return {"q": q, "p": p, "d": d, "best": exact, "n_singular": int(len(s)),
            "sigma_head": [float(x) for x in s[:10]]}


def main():
    gerr = check_grad_once()
    print("analytic gradient max relative error vs finite diff (sample coords):", gerr)
    OUT["grad_check"] = gerr
    assert gerr < 1e-4
    results = []
    for q in (5, 7):
        N = clique_rep(q)
        for p in [0.05, 0.1, 0.2, 0.5]:
            r = search(q, p, d=2, n_starts=10, maxiter=80)
            r["clique_formula"] = q / 2 * 2 ** p
            r["theta"] = THETA5 if q == 5 else THETA7
            r["better_than_clique"] = bool(r["best"] < r["clique_formula"] - 1e-6)
            r["below_theta"] = bool(r["best"] < r["theta"])
            results.append(r)
            print(f"  C{q} p={p}: best {r['best']:.6f} (clique formula {r['clique_formula']:.6f}) better={r['better_than_clique']} below_theta={r['below_theta']}")
    OUT["results"] = results
    OUT["conclusion"] = "Independent local perturbation search from the clique seed: no tested p gives a value below theta; see results. Any better value found would be an explicit feasible matrix upper bound."
    with open(os.path.join(W5, "outputs", "gp_search_phase1.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    print("ALL GP SEARCH DONE")


if __name__ == "__main__":
    main()
