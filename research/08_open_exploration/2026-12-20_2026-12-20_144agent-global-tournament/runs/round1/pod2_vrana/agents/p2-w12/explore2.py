#!/usr/bin/env python3
"""Second exploration: weak Schatten, diagonal-similarity Schatten, eigenvalue Schatten,
overlap-weighted singular values, on E-fitting matrices.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import minimize

def cycle_adj(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def sv(M):
    return np.linalg.svd(M, compute_uv=False)

def weak_schatten(M, p):
    s = sv(M)
    k = np.arange(1, len(s) + 1)
    return float(np.max(k * s ** p))

print("=== A. weak Schatten nu_{p,inf}(M)=max_i i sigma_i^p ===", flush=True)
rng = np.random.default_rng(42)
for p in (0.1, 0.25, 0.5, 0.75, 1.0):
    worst = 0.0
    for _ in range(300):
        A = rng.normal(size=(3, 3))
        B = rng.normal(size=(3, 3))
        r = weak_schatten(np.kron(A, B), p) / (weak_schatten(A, p) * weak_schatten(B, p))
        worst = max(worst, r)
    print(f"p={p}: max random tensor ratio weak(AxB)/(weak(A)weak(B)) = {worst:.4f}", flush=True)

for n in (5, 7):
    A = cycle_adj(n)
    for p in (0.25, 0.5, 0.75, 1.0):
        grid = np.linspace(-2, 2, 4001)
        vals = [weak_schatten(np.eye(n) + a * A, p) for a in grid]
        j = int(np.argmin(vals))
        print(f"C{n} sym weak-S p={p}: min={vals[j]:.6f} at a={grid[j]:.4f} (a=0 gives {weak_schatten(np.eye(n), p):.3f})", flush=True)
        # complex circulant 2 directed weights
        def fcomp(z, p=p, n=n):
            a, b = z[0] + 1j * z[1], z[2] + 1j * z[3]
            M = np.eye(n, dtype=complex)
            for i in range(n):
                M[i, (i + 1) % n] = a
                M[i, (i - 1) % n] = b
            return weak_schatten(M, p)
        best = (1e9, None)
        for trial in range(8):
            z0 = rng.normal(0, 0.6, 4) if trial else np.zeros(4)
            r = minimize(fcomp, z0, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 1500})
            if r.fun < best[0]:
                best = (r.fun, r.x)
        print(f"   complex-circulant min={best[0]:.6f} at {best[1]}", flush=True)

print("\n=== B. diagonal-similarity Schatten p: inf_M inf_D ||D M D^-1||_{S_p}^p ===", flush=True)
for n in (5, 7):
    A = cycle_adj(n)
    for p in (0.25, 0.35, 0.5):
        def f(z, p=p, n=n, A=A):
            d = np.exp(np.clip(z[:n], -4, 4))
            a = z[n]
            M = np.diag(d) @ (np.eye(n) + a * A) @ np.diag(1.0 / d)
            s = sv(M)
            return float(np.sum(s ** p))
        best = (1e9, None)
        for trial in range(6):
            z0 = rng.normal(0, 0.3, n + 1)
            r = minimize(f, z0, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-10})
            if r.fun < best[0]:
                best = (r.fun, r.x)
        print(f"C{n} diag-sim S_{p}^p: min={best[0]:.6f} a={best[1][n]:+.4f}", flush=True)

print("\n=== C. eigenvalue-Schatten sum |lambda|^p, general complex E-fitting ===", flush=True)
def eigpower(M, p):
    ev = np.linalg.eigvals(M)
    return float(np.sum(np.abs(ev) ** p))

# P3 validity probe
print("-- P3 (alpha=2) --", flush=True)
for p in (0.25, 0.5):
    def fp3(z, p=p):
        a, b, c, d = z
        M = np.array([[1.0, a, 0.0], [b, 1.0, c], [0.0, d, 1.0]], dtype=complex)
        return eigpower(M, p)
    best = (1e9, None)
    for trial in range(20):
        z0 = rng.normal(0, 1.0, 4) if trial else np.zeros(4)
        r = minimize(fp3, z0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 4000})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    # also complex: 8 real params
    def fp3c(z, p=p):
        a = z[0] + 1j * z[1]; b = z[2] + 1j * z[3]; c = z[4] + 1j * z[5]; d = z[6] + 1j * z[7]
        M = np.array([[1.0, a, 0.0], [b, 1.0, c], [0.0, d, 1.0]], dtype=complex)
        return eigpower(M, p)
    bestc = (1e9, None)
    for trial in range(20):
        z0 = rng.normal(0, 1.0, 8) if trial else np.zeros(8)
        r = minimize(fp3c, z0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 4000})
        if r.fun < bestc[0]:
            bestc = (r.fun, r.x)
    print(f"P3 p={p}: real min={best[0]:.6f} at {best[1]}; complex min={bestc[0]:.6f}", flush=True)

for n in (5, 7):
    A = cycle_adj(n)
    for p in (0.25, 0.5):
        # circulant real symmetric grid
        grid = np.linspace(-2, 2, 2001)
        vals = [eigpower(np.eye(n) + a * A, p) for a in grid]
        j = int(np.argmin(vals))
        # complex circulant
        def fc(z, p=p, n=n):
            a, b = z[0] + 1j * z[1], z[2] + 1j * z[3]
            M = np.eye(n, dtype=complex)
            for i in range(n):
                M[i, (i + 1) % n] = a
                M[i, (i - 1) % n] = b
            return eigpower(M, p)
        best = (1e9, None)
        for trial in range(10):
            z0 = rng.normal(0, 0.6, 4) if trial else np.zeros(4)
            r = minimize(fc, z0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 3000})
            if r.fun < best[0]:
                best = (r.fun, r.x)
        print(f"C{n} p={p}: sym min={vals[j]:.6f} at a={grid[j]:.4f}; complex-circulant min={best[0]:.6f}", flush=True)

print("\n=== D. overlap-weighted singular values sum sigma_i^p |<u_i,w_i>|^q ===", flush=True)
def overlap_spec(M, p, q):
    U, s, Vh = np.linalg.svd(M)
    # M = U diag(s) Vh ; right vectors = rows of Vh conjugate? overlap u_i^* conj(w_i)?
    # take w_i = Vh[i].conj() so M = sum s_i u_i w_i^*
    W = Vh.conj().T
    ov = np.abs(np.sum(U.conj() * W, axis=0))
    return float(np.sum((s ** p) * (ov ** q)))

# sanity tensor multiplicativity on random
for (p, q) in ((0.5, 1.0), (1.0, 1.0), (0.25, 2.0)):
    worst = 0.0
    for _ in range(100):
        A = rng.normal(size=(3, 3)); B = rng.normal(size=(3, 3))
        r = overlap_spec(np.kron(A, B), p, q) / (overlap_spec(A, p, q) * overlap_spec(B, p, q))
        worst = max(worst, r)
    print(f"p={p},q={q}: random tensor ratio max={worst:.4f}", flush=True)

for n in (5, 7):
    for (p, q) in ((0.5, 1.0), (1.0, 1.0), (0.25, 2.0)):
        def fo(z, p=p, q=q, n=n):
            # general complex E-fitting: diagonal 1, edges arbitrary
            M = np.eye(n, dtype=complex)
            k = 0
            for i in range(n):
                j = (i + 1) % n
                M[i, j] = z[k] + 1j * z[k + 1]
                M[j, i] = z[k + 2] + 1j * z[k + 3]
                k += 4
            return overlap_spec(M, p, q)
        # too many params for n=7 (28 real); use circulant complex 4 params first
        def foc(z, p=p, q=q, n=n):
            a, b = z[0] + 1j * z[1], z[2] + 1j * z[3]
            M = np.eye(n, dtype=complex)
            for i in range(n):
                M[i, (i + 1) % n] = a
                M[i, (i - 1) % n] = b
            return overlap_spec(M, p, q)
        best = (1e9, None)
        for trial in range(10):
            z0 = rng.normal(0, 0.6, 4) if trial else np.zeros(4)
            r = minimize(foc, z0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 3000})
            if r.fun < best[0]:
                best = (r.fun, r.x)
        print(f"C{n} overlap p={p},q={q}: complex-circulant min={best[0]:.6f} at {best[1]}", flush=True)
