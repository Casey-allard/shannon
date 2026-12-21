#!/usr/bin/env python3
"""d=7 block-circulant (Z7-Fourier) ansatz for G_p(C7); see gp_blockcirculant.py."""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
W = np.exp(2j * np.pi / 7.0)
PS = [0.005, 0.02, 0.1, 0.3, 0.5, 0.9]
D = 7


def symbol(Bp, Bm, d):
    return [np.eye(d, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm for m in range(7)]


def val_exact(Bp, Bm, p, tau=1e-11):
    tot = 0.0
    for S in symbol(Bp, Bm, D):
        s = np.linalg.svd(S, compute_uv=False)
        tot += float(np.sum(s[s > tau] ** p))
    return tot / D


def obj_grad(x, p, tau=1e-11):
    d = D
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
        G = (U * w) @ Vh
        Kp += (W ** (-m)) * G
        Km += (W ** m) * G
    Kp /= d
    Km /= d
    return float(tot / d), np.concatenate([Kp.real.ravel(), Kp.imag.ravel(),
                                           Km.real.ravel(), Km.imag.ravel()])


def optimize(p, n_starts=3, seed=1, maxiter=600):
    rng = np.random.default_rng(seed)
    nv = 4 * D * D
    starts = [np.zeros(nv)]
    for _ in range(n_starts):
        starts.append(rng.normal(size=nv) * rng.choice([0.03, 0.2, 1.0]))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, p), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-11))
        Bp = (res.x[:D * D] + 1j * res.x[D * D:2 * D * D]).reshape(D, D)
        Bm = (res.x[2 * D * D:3 * D * D] + 1j * res.x[3 * D * D:]).reshape(D, D)
        v = val_exact(Bp, Bm, p)
        if v < best[0]:
            best = (v, res.x.copy())
    return float(best[0])


def main():
    res = {}
    for p in PS:
        v = optimize(p, n_starts=3, seed=int(1000 * p) + 7)
        res[str(p)] = v
        print(f"d=7 block-circulant p={p}: G_p <= {v:.6f}", flush=True)
    print("note: padding gives d=2 clique witness value 3.5*2^p =",
          {str(p): round(3.5 * 2 ** p, 5) for p in PS})
    print("d=1 single-matrix F_p ~ 5.57..6.16; identity gives 7")
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
