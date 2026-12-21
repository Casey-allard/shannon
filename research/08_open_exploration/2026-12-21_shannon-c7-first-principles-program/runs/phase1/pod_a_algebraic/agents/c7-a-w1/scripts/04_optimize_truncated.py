#!/usr/bin/env python3
"""Smooth Riemannian/L-BFGS optimization of truncated C7^4 lift factors.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/04_optimize_truncated.py [k] [maxiter]

Writes ../outputs/04_optimize_k{k}.json and best factors ../outputs/opt_V_C7_4_k{k}.npy
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
N = 2401
K = int(sys.argv[1]) if len(sys.argv) > 1 else 120
MAXITER = int(sys.argv[2]) if len(sys.argv) > 2 else 300


def coords_all(d):
    C = np.zeros((7 ** d, d), dtype=int)
    for idx in range(7 ** d):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


def log(*a):
    print(*a)


def build_nonedges():
    C = coords_all(4)
    adj = np.ones((N, N), dtype=bool)
    for k in range(4):
        df = np.abs(C[:, None, k] - C[None, :, k])
        df = np.minimum(df, 7 - df)
        adj &= (df <= 1)
    np.fill_diagonal(adj, True)
    nonedge = ~adj
    iu, ju = np.nonzero(np.triu(nonedge, 1))
    return nonedge, iu.astype(np.int32), ju.astype(np.int32)


def stats(V, nonedge):
    G = V @ V.T
    d = np.diag(G)
    dots = G[nonedge]
    return {
        "max_nonedge": float(dots.max()),
        "min_nonedge": float(dots.min()),
        "diag_min": float(d.min()),
        "diag_max": float(d.max()),
        "n_positive": int(np.sum(dots > 0)),
        "n_gt_1e-7": int(np.sum(dots > 1e-7)),
        "q99": float(np.quantile(dots, 0.99)),
        "q999": float(np.quantile(dots, 0.999)),
        "q9999": float(np.quantile(dots, 0.9999)),
    }


def main():
    t0 = time.time()
    # build initial top-K spectral truncation
    Vfull = np.load(OUT / "witness_C7_4_rank146.npy").astype(np.float64)
    U, s, Vt = np.linalg.svd(Vfull, full_matrices=False)
    V0 = U[:, :K] * s[:K][None, :]
    V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
    nonedge, iu, ju = build_nonedges()
    log("initial stats k=", K, stats(V0, nonedge), "setup_sec", time.time() - t0)

    # normalize theta -> unit rows
    def unpack(theta):
        V = theta.reshape(N, K)
        nrm = np.linalg.norm(V, axis=1, keepdims=True)
        return V / np.maximum(nrm, 1e-300), nrm

    Wbuf = np.zeros((N, N), dtype=np.float64)

    def make_obj(beta):
        def obj(theta):
            V, nrm = unpack(theta)
            G = V @ V.T
            dots = G[iu, ju]
            m = float(dots.max())
            z = beta * (dots - m)
            ez = np.exp(z)
            Z = float(ez.sum())
            f = m + math.log(Z) / beta
            w = ez / Z
            Wbuf.fill(0.0)
            # objective is sum over unordered nonedges; symmetric weights
            Wbuf[iu, ju] = w
            Wbuf[ju, iu] = w
            Gv = Wbuf @ V
            proj = Gv - np.sum(Gv * V, axis=1, keepdims=True) * V
            grad = proj / np.maximum(nrm, 1e-300)
            return f, grad.ravel()
        return obj

    theta = V0.ravel()
    history = []
    for stage, (beta, iters) in enumerate([(2e4, 120), (1e5, 120), (5e5, 120), (2e6, 120)]):
        if MAXITER <= 0:
            break
        cap = min(iters, max(1, MAXITER // 4))
        t1 = time.time()
        res = minimize(make_obj(beta), theta, jac=True, method="L-BFGS-B",
                       options={"maxiter": cap, "maxcor": 15, "ftol": 1e-16,
                                "gtol": 1e-12, "maxls": 30})
        theta = res.x
        V, _ = unpack(theta)
        st = stats(V, nonedge)
        st["stage"] = stage
        st["beta"] = beta
        st["nit"] = int(res.nit)
        st["nfev"] = int(res.nfev)
        st["success"] = bool(res.success)
        st["message"] = res.message
        st["time_sec"] = time.time() - t1
        history.append(st)
        log("stage", stage, "beta", beta, st)
        np.save(OUT / f"opt_V_C7_4_k{K}.npy", V.astype(np.float64 if st["max_nonedge"] > -1e-7 else np.float32))
        if st["max_nonedge"] < -5e-7:
            break
    V, _ = unpack(theta)
    out = {
        "k": K,
        "maxiter_budget": MAXITER,
        "initial": stats(V0, nonedge),
        "history": history,
        "final": stats(V, nonedge),
        "runtime_sec": time.time() - t0,
        "best_file": f"opt_V_C7_4_k{K}.npy",
    }
    log("FINAL", out["final"])
    (OUT / f"04_optimize_k{K}.json").write_text(json.dumps(out, indent=2))
    log("wrote", OUT / f"04_optimize_k{K}.json")


if __name__ == "__main__":
    main()
