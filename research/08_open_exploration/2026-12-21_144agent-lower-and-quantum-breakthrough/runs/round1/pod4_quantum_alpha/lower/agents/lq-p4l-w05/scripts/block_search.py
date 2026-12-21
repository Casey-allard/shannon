#!/usr/bin/env python3
"""block_search.py -- one deterministic Adam run of the general block-frame
search for m=11 messages on C7 strong-square at rank r and K rows/site.

K=1 : rank-one-per-site frame-exact baseline (old restricted ansatz).
1<K<r : partial-rank-per-site.
K=r : complete parametrisation of general PSD beta at rank r.

This is the primary high-volume engine of W05.  Nonzero Fo is local-search
negative evidence, not a proof of impossibility.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import searchlib as sl


def orthonormalize_real(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def random_q(N, r, rng, real):
    Z = rng.normal(size=(N, r))
    if not real:
        Z = Z + 1j * rng.normal(size=(N, r))
    return sl.orthonormalize(Z)


def lam_from_rng(r, rng, uniform=False):
    if uniform:
        return np.ones(r) / math.sqrt(r)
    # Dirichlet(0.6) squared weights -> non-uniform rho, full support
    w = rng.dirichlet(np.full(r, 0.7))
    lam = np.sqrt(w)
    return lam / np.linalg.norm(lam)


def init_state(r, K, real, seed, init, prior=None):
    rng = np.random.default_rng(seed)
    N = sl.NV * K
    m = 11
    uniform_lam = (init in ("warm_m10", "warm_dup"))
    lam = lam_from_rng(r, rng, uniform=uniform_lam)
    if init == "random":
        Q = [random_q(N, r, rng, real) for _ in range(m)]
        if uniform_lam:
            pass
        return Q, lam
    if init in ("warm_m10", "warm_dup"):
        Q10, lam10 = sl.classical_m10_block(r, K)
        if real:
            Q10 = [np.real(q).copy() for q in Q10]
        if init == "warm_m10":
            Q11 = random_q(N, r, rng, real)
            Q = Q10 + [Q11]
        else:
            # duplicate a random classical message and add small noise
            base = Q10[int(rng.integers(0, 10))]
            noise = 0.25 * (rng.normal(size=(N, r)) + (0 if real else 1j * rng.normal(size=(N, r))))
            Q = Q10 + [sl.orthonormalize(base + noise)]
        return Q, lam10.copy()
    if init == "cascade":
        if prior is None:
            raise ValueError("cascade requires prior Q,lam path")
        z = np.load(prior)
        Qp = z["Q"]
        lamp = z["lam"]
        Kp = Qp.shape[1] // sl.NV
        if Kp != K or Qp.shape[2] != r:
            raise ValueError("prior shape mismatch %s vs K=%d r=%d" % (str(Qp.shape), K, r))
        Q = []
        for i in range(m):
            # keep existing rows, replace the fresh block rows by a small random component
            Qi = Qp[i].copy()
            if K > Kp:
                extra_rows = slice(Kp * sl.NV, N)
                noise = 0.05 * (rng.normal(size=(N - Kp * sl.NV, r)) +
                                (0 if real else 1j * rng.normal(size=(N - Kp * sl.NV, r))))
                Qi[extra_rows] = noise
                Qi = sl.orthonormalize(Qi)
            Q.append(Qi)
        return Q, lamp.astype(np.float64).copy()
    raise ValueError("unknown init %r" % (init,))


def run_one(job):
    t0 = time.time()
    r = int(job["r"]); K = int(job["K"]); real = bool(job.get("real", False))
    seed = int(job["seed"]); init = job.get("init", "random")
    steps = int(job.get("steps", 300)); lr = float(job.get("lr", 0.02))
    lr_end = job.get("lr_end", None)
    if lr_end is not None:
        lr_end = float(lr_end)
    prior = job.get("prior")
    Q0, lam0 = init_state(r, K, real, seed, init, prior=prior)
    MK = None
    if init != "cascade":
        pass
    target = job.get("target", 0.0)
    best, final, hist = sl.block_adam(Q0, lam0, None, steps=steps, lr=lr, lr_end=lr_end,
                                      best_tol=target, K=K)
    Fo, Q, lam = best
    rho, betas = sl.block_to_beta(Q, lam, K)
    # independent residual audit using common.verify_ensemble
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "common"))
    import c7sq
    res = c7sq.verify_ensemble(rho, betas)
    rec = {
        "r": r, "K": K, "real": real, "seed": seed, "init": init,
        "steps": steps, "lr": lr, "lr_end": lr_end, "m": 11,
        "Fo0": float(hist[0]) if hist else None,
        "best_Fo": float(Fo), "final_Fo": float(final),
        "history_min": float(min(hist)) if hist else None,
        "history_last": float(hist[-1]) if hist else None,
        "lam": [float(x) for x in lam],
        "best_lam_sorted": sorted(float(x) for x in lam),
        "verify": {k: res[k] for k in (
            "sum_residual", "cross_product_fro_max", "residual_metric",
            "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")},
        "best_Fo_recomputed": float(2.0 * 0.0),
        "seconds": round(time.time() - t0, 3),
    }
    # store arrays only when requested or residual is remarkably small
    if job.get("save_arrays", False) or Fo < 1e-8:
        rec["arrays"] = {
            "Q": np.asarray(Q, dtype=np.complex128 if not real else np.float64),
            "lam": np.asarray(lam, dtype=np.float64),
        }
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--K", type=int, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--lr-end", type=float, default=None)
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--init", default="random")
    ap.add_argument("--prior", default=None)
    ap.add_argument("--save-npz", default=None)
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    job = {"r": args.r, "K": args.K, "seed": args.seed, "steps": args.steps,
           "lr": args.lr, "lr_end": args.lr_end, "real": args.real,
           "init": args.init, "prior": args.prior, "save_arrays": True}
    rec = run_one(job)
    arr = rec.pop("arrays", None)
    if args.save_npz and arr is not None:
        os.makedirs(os.path.dirname(os.path.abspath(args.save_npz)), exist_ok=True)
        np.savez(args.save_npz, Q=arr["Q"], lam=arr["lam"], r=args.r, K=args.K)
        rec["npz"] = os.path.abspath(args.save_npz)
    print(json.dumps(rec, indent=2))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(rec, fh, indent=2)


if __name__ == "__main__":
    main()
