#!/usr/bin/env python3
"""Independent block-circulant (translation-invariant) search for d=2,3.

M_{(i,a),(j,b)} = B_{j-i}[a,b], with B_0=I_d, B_{±2}=B_{±3}=0, B_{±1}=B_±.
Fourier decomposition: M is unitarily equivalent to direct sum over m=0..6 of
2x2/3x3 matrices S_m = I_d + w^m B_+ + w^{-m} B_- (w=e^{2pi i/7}).
Starts include the clique witness N7 (B_+=E_{0,1}, B_-=E_{1,0}) and random
complex matrices.  Writes ../outputs/06_block_circulant.json
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
TOL = 1e-9
W = np.exp(2j * np.pi * np.arange(7) / 7.0)


def score(M, p):
    s = np.linalg.svd(M, compute_uv=False)
    se = np.where(s > TOL, s, 0.0)
    return float(np.sum(se ** p) / 2.0)


def unpack_d2(x):
    # x: 16 real -> Bplus(2x2 complex), Bminus(2x2 complex)
    z = x[:8] + 1j * x[8:]
    return z[:4].reshape(2, 2), z[4:].reshape(2, 2)


def fourier_S(Bp, Bm, d):
    return [np.eye(d, dtype=complex) + (W[m] * Bp + W[(-m) % 7] * Bm) for m in range(7)]


def obj_block(x, d, p):
    if d == 2:
        Bp, Bm = unpack_d2(x)
    else:
        n = d * d
        z = x[:2*n] + 1j * x[2*n:]
        Bp = z[:n].reshape(d, d); Bm = z[n:].reshape(d, d)
    tot = 0.0
    for S in fourier_S(Bp, Bm, d):
        s = np.linalg.svd(S, compute_uv=False)
        se = np.where(s > TOL, s, 0.0)
        tot += float(np.sum(se ** p))
    return tot / d


def pack_start(Bp, Bm, d):
    n = d * d
    z = np.concatenate([Bp.reshape(-1), Bm.reshape(-1)])
    return np.concatenate([z.real, z.imag])


def n7_blocks():
    Bp = np.zeros((2, 2), dtype=complex); Bp[0, 1] = 1.0
    Bm = np.zeros((2, 2), dtype=complex); Bm[1, 0] = 1.0
    return Bp, Bm


def main():
    t0 = time.time()
    rng = np.random.default_rng(123987)
    out = {"tol": TOL, "results": {}}
    for d in (2, 3):
        for p in (0.02, 0.1, 0.5):
            best = None
            vals = []
            starts = []
            if d == 2:
                Bp, Bm = n7_blocks()
                starts.append(("N7", pack_start(Bp, Bm, 2)))
                for k in range(10):
                    starts.append((f"rand{k}", 0.5 * rng.standard_normal(4 * d * d)))
            else:
                for k in range(12):
                    starts.append((f"rand{k}", 0.5 * rng.standard_normal(4 * d * d)))
            for name, x0 in starts:
                res = minimize(lambda x: obj_block(x, d, p), x0, method="L-BFGS-B",
                               options={"maxiter": 180, "ftol": 1e-14, "gtol": 1e-10})
                val = float(res.fun)
                vals.append(val)
                if best is None or val < best["value"]:
                    best = {"value": val, "name": name, "nit": int(res.nit),
                            "x": [float(z) for z in res.x]}
                print("d", d, "p", p, name, "val", val, "best", best["value"], flush=True)
            out["results"][f"d{d}_p{p}"] = {
                "best_value": best["value"], "best_name": best["name"],
                "mean": float(np.mean(vals)), "median": float(np.median(vals)),
                "all": [float(v) for v in vals],
            }
    out["runtime_sec"] = time.time() - t0
    (OUT / "06_block_circulant.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "06_block_circulant.json", flush=True)


if __name__ == "__main__":
    main()
