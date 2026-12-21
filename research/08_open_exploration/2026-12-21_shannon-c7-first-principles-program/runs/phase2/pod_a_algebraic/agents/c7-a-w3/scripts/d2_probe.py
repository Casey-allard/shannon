#!/usr/bin/env python3
"""Exploratory d=2 block-representation probe for G_p(C7).

Parametrize 14x14 complex M with M_{i,i}=I_2, M_{i,i+1}=F_i, M_{i+1,i}=R_i
(indices mod 7), all other blocks zero.  F_i,R_i arbitrary complex 2x2.
Minimize on one hand sum(sigma^p)/2 and on the other hand sigma_7(M).
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

def build(x):
    x = x.reshape(14, 8)
    M = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        M[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
    for i in range(7):
        F = x[i].reshape(2, 2, 2)
        F = F[..., 0] + 1j * F[..., 1]
        R = x[7 + i].reshape(2, 2, 2)
        R = R[..., 0] + 1j * R[..., 1]
        j = (i + 1) % 7
        M[2*i:2*i+2, 2*j:2*j+2] = F
        M[2*j:2*j+2, 2*i:2*i+2] = R
    return M

def sv(x):
    return np.linalg.svd(build(x), compute_uv=False)

def clique_x():
    # N_q = sum 1_{P_i} 1_{P_i}^T, P_i={(i,0),(i+1,1)}
    # vertex (v,a) ordered as 2v+a. atom P_i has entries at 2i and 2((i+1)%7)+1
    N = np.zeros((14, 14))
    for i in range(7):
        a = 2 * i
        b = 2 * ((i + 1) % 7) + 1
        N[a, a] += 1; N[b, b] += 1; N[a, b] += 1; N[b, a] += 1
    # extract F_i = N[i-block, i+1-block], R_i reverse
    x = np.zeros(112)
    for i in range(7):
        j = (i + 1) % 7
        F = N[2*i:2*i+2, 2*j:2*j+2]
        R = N[2*j:2*j+2, 2*i:2*i+2]
        # encode real only
        x[i*8:(i+1)*8] = np.stack([F.real, F.imag]).transpose(1, 2, 0).reshape(-1)
        x[(7+i)*8:(7+i+1)*8] = np.stack([R.real, R.imag]).transpose(1, 2, 0).reshape(-1)
    return x

def main():
    rng = np.random.default_rng(20261221)
    out = {}
    xcl = clique_x(); scl = sv(xcl)
    out["clique_x_check"] = {"sv": sorted(scl.tolist(), reverse=True), "obj_p02": float((scl ** 0.2).sum() / 2)}
    res_p = {}
    for p in (0.02, 0.1, 0.3, 0.5, 0.8):
        best = 1e9; bestx = None
        for trial in range(6):
            if trial == 0:
                x0 = xcl.copy()
            elif trial < 3:
                x0 = xcl + rng.normal(0, 0.05, 112)
            else:
                x0 = rng.normal(0, 1.0, 112)
            f = lambda z: float((sv(z) ** p).sum() / 2)
            r = minimize(f, x0, method="L-BFGS-B", options={"maxiter": 150, "ftol": 1e-12, "gtol": 1e-9})
            if r.fun < best:
                best = r.fun; bestx = r.x.copy()
        res_p[str(p)] = {"best": float(best), "clique": float((scl ** p).sum() / 2),
                         "sv_best": sorted(sv(bestx).tolist(), reverse=True)}
    out["min_sum_sigma_p"] = res_p
    # minimize sigma_7 (7th largest singular value)
    best7 = 1e9; best7x = None
    for trial in range(8):
        x0 = xcl.copy() if trial == 0 else (xcl + rng.normal(0, 0.1, 112) if trial < 3 else rng.normal(0, 1.0, 112))
        def f7(z):
            s = np.sort(sv(z))[::-1]
            return float(s[6])
        r = minimize(f7, x0, method="L-BFGS-B", options={"maxiter": 120, "ftol": 1e-12})
        if r.fun < best7:
            best7 = r.fun; best7x = r.x.copy()
    out["min_sigma7"] = {"best": float(best7), "sv_best": sorted(sv(best7x).tolist(), reverse=True)}
    (OUT / "d2_probe.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
