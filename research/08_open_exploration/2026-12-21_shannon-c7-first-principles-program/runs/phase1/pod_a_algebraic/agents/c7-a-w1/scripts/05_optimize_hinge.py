#!/usr/bin/env python3
"""Squared-hinge L-BFGS optimization of truncated C7^4 factors.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/05_optimize_hinge.py [k] [iterations]

Starts from the top-k spectral truncation of the rank-146 lift, row-normalized,
then minimizes sum_{nonedges} max(0, dot + delta)^2 / M via L-BFGS-B.
Writes ../outputs/05_hinge_k{k}.json and ../outputs/hinge_V_C7_4_k{k}.npy
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
N = 2401
K = int(sys.argv[1]) if len(sys.argv) > 1 else 120
ITERS = int(sys.argv[2]) if len(sys.argv) > 2 else 40


def log(*a):
    print(*a, flush=True)


def coords_all(d):
    C = np.zeros((7 ** d, d), dtype=int)
    for idx in range(7 ** d):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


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


def main():
    t0 = time.time()
    Vfull = np.load(OUT / "witness_C7_4_rank146.npy").astype(np.float64)
    U, s, Vt = np.linalg.svd(Vfull, full_matrices=False)
    V0 = U[:, :K] * s[:K][None, :]
    V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
    nonedge, iu, ju = build_nonedges()
    dots0_all = (V0 @ V0.T)[nonedge]
    log("initial max", float(dots0_all.max()), "n_pos_ordered", int(np.sum(dots0_all > 0)),
        "setup", time.time() - t0)

    def unpack(theta):
        V = theta.reshape(N, K)
        nrm = np.linalg.norm(V, axis=1, keepdims=True)
        return V / np.maximum(nrm, 1e-300), nrm

    Wbuf = np.zeros((N, N), dtype=np.float64)
    M = float(len(iu))

    def make_obj(delta):
        def obj(theta):
            V, nrm = unpack(theta)
            G = V @ V.T
            dots = G[iu, ju]
            z = np.maximum(dots + delta, 0.0)
            f = 0.5 * float(np.sum(z * z)) / M
            w = z / M
            Wbuf.fill(0.0)
            Wbuf[iu, ju] = w
            Wbuf[ju, iu] = w
            Gv = Wbuf @ V
            proj = Gv - np.sum(Gv * V, axis=1, keepdims=True) * V
            grad = proj / np.maximum(nrm, 1e-300)
            return f, grad.ravel()
        return obj

    theta = V0.ravel()
    history = []
    deltas = [0.0, 5e-7, 1e-6, 2e-6]
    per_stage = max(1, ITERS // len(deltas))
    for si, delta in enumerate(deltas):
        ts = time.time()
        res = minimize(make_obj(delta), theta, jac=True, method="L-BFGS-B",
                       options={"maxiter": per_stage, "maxcor": 20,
                                "ftol": 1e-22, "gtol": 1e-16, "maxls": 40})
        theta = res.x
        V, _ = unpack(theta)
        G = V @ V.T
        dots = G[nonedge]
        st = {
            "stage": si,
            "delta": delta,
            "nit": int(res.nit),
            "nfev": int(res.nfev),
            "fun": float(res.fun),
            "success": bool(res.success),
            "message": res.message,
            "time_sec": time.time() - ts,
            "max_nonedge": float(dots.max()),
            "n_positive_ordered": int(np.sum(dots > 0)),
            "n_positive_unordered": int(np.sum(G[iu, ju] > 0)),
            "q9999": float(np.quantile(dots, 0.9999)),
        }
        history.append(st)
        log("stage", si, "delta", delta,
            {k: st[k] for k in ("nit", "fun", "max_nonedge", "n_positive_unordered", "time_sec")})
        np.save(OUT / f"hinge_V_C7_4_k{K}.npy", V.astype(np.float64))
        if st["max_nonedge"] < -2e-6 and si < len(deltas) - 1:
            continue
    V, _ = unpack(theta)
    G = V @ V.T
    dots = G[nonedge]
    final = {
        "max_nonedge": float(dots.max()),
        "min_nonedge": float(dots.min()),
        "n_positive_ordered": int(np.sum(dots > 0)),
        "n_positive_unordered": int(np.sum(G[iu, ju] > 0)),
        "diag_min": float(G.diagonal().min()),
        "diag_max": float(G.diagonal().max()),
        "strict_negative": bool(dots.max() < 0),
    }
    out = {"k": K, "iterations_budget": ITERS, "history": history,
           "final": final, "runtime_sec": time.time() - t0}
    log("FINAL", final)
    (OUT / f"05_hinge_k{K}.json").write_text(json.dumps(out, indent=2))
    (OUT / f"05_hinge_k{K}.log").write_text("\n".join(str(x) for x in history) + "\n")
    log("wrote", OUT / f"05_hinge_k{K}.json")


if __name__ == "__main__":
    main()
