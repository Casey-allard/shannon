#!/usr/bin/env python3
"""Phase 1 Target 2: G_p over block-circulant (Z7-equivariant / Fourier) d-representations.

A block-circulant d-representation of C7 is specified by B_+, B_- in C^{d x d}:
    M_{(i,a),(j,b)} = B_{j-i}[a,b],  B_0 = I_d,  B_{+-2}=B_{+-3}=0,
    B_{+1}=B_+, B_{-1}=B_-.
It is unitarily equivalent to the direct sum of symbols
    S_m = I_d + w^m B_+ + w^{-m} B_-,   m=0..6,  w=exp(2 pi i /7),
so  ||M||_p^p = sum_{m=0}^6 sum_j sigma_j(S_m)^p  and  G_p <= (1/d) * that.

We optimize this objective analytically over B_+,B_- for d=1..5 and p grid;
seeds include random, identity and the exact d=2 clique-partition witness
(B_+=E_{01}, B_-=E_{10}).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
W = np.exp(2j * np.pi / 7.0)
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95]


def symbols(Bp, Bm, d):
    S = []
    I = np.eye(d, dtype=complex)
    for m in range(7):
        S.append(I + (W ** m) * Bp + (W ** (-m)) * Bm)
    return S


def val_exact(Bp, Bm, d, p, tau=1e-11):
    tot = 0.0
    for S in symbols(Bp, Bm, d):
        s = np.linalg.svd(S, compute_uv=False)
        s = s[s > tau]
        tot += float(np.sum(s ** p))
    return tot / d


def obj_grad(x, d, p, tau=1e-11):
    Bp = (x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d)
    Bm = (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d)
    tot = 0.0
    Kp = np.zeros((d, d), dtype=complex)
    Km = np.zeros((d, d), dtype=complex)
    for m in range(7):
        S = np.eye(d, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm
        U, s, Vh = np.linalg.svd(S, full_matrices=False)
        mask = s > tau
        tot += float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
        G = (U * w) @ Vh  # df/dS in trace pairing
        Kp += (W ** (-m)) * G
        Km += (W ** m) * G
    val = tot / d
    Kp /= d
    Km /= d
    g = np.concatenate([Kp.real.ravel(), Kp.imag.ravel(),
                        Km.real.ravel(), Km.imag.ravel()])
    return float(val), g


def optimize(d, p, n_starts=14, seed=1, maxiter=1500, tau=1e-11):
    rng = np.random.default_rng(seed)
    nv = 4 * d * d
    starts = [np.zeros(nv)]
    # exact clique witness for d=2
    if d == 2:
        Bp = np.zeros((2, 2), dtype=complex); Bp[0, 1] = 1
        Bm = np.zeros((2, 2), dtype=complex); Bm[1, 0] = 1
        starts.append(np.concatenate([Bp.real.ravel(), Bp.imag.ravel(),
                                      Bm.real.ravel(), Bm.imag.ravel()]))
    for _ in range(n_starts):
        starts.append(rng.normal(size=nv) * rng.choice([0.02, 0.1, 0.4, 1.0, 2.0]))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, d, p, tau), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-12))
        Bp = (res.x[:d * d] + 1j * res.x[d * d:2 * d * d]).reshape(d, d)
        Bm = (res.x[2 * d * d:3 * d * d] + 1j * res.x[3 * d * d:]).reshape(d, d)
        v = val_exact(Bp, Bm, d, p, tau)
        if v < best[0]:
            best = (v, res.x.copy(), Bp.copy(), Bm.copy())
    v, x, Bp, Bm = best
    sig = []
    for S in symbols(Bp, Bm, d):
        s = np.linalg.svd(S, compute_uv=False)
        sig.extend([float(t) for t in s])
    return dict(value=v, Bp=[[complex(z) for z in row] for row in Bp],
                Bm=[[complex(z) for z in row] for row in Bm])


def main():
    res = {}
    for d in [1, 2, 3, 4, 5]:
        res[f"d{d}"] = {}
        for p in PS:
            r = optimize(d, p, n_starts=10 if d <= 3 else 6,
                         seed=100 * d + int(1000 * p))
            r["value"] = r["value"]
            res[f"d{d}"][str(p)] = r
            print(f"block-circulant d={d} p={p}: G_p <= {r['value']:.6f}", flush=True)
        # note best
        print(f"  d={d} best over p: {min(v['value'] for v in res[f'd{d}'].values()):.6f}", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1, default=str)
    print("DONE")


if __name__ == "__main__":
    main()
