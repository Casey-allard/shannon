#!/usr/bin/env python3
"""Gradual-compression / soft-cube relaxation driver for lq-p2-w10.

Protocol: at each target diameter mu, minimise the soft-cube overlap energy
    E_mu(X) = 0.5 * sum_{i<j} (mu - dtilde_ij(X))_+^2
with L-BFGS-B.  If E_mu is (numerically) zero, mu is feasible for M points and
we increase mu.  The last feasible configuration is a packing of M points on
(R/3.5Z)^d with pairwise cyclic L_inf separation >= mu (up to the tiny
log-sum-exp smoothing bias which is always checked with the exact float max).
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

import torus_pack as tp

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEEDS = CAMPAIGN / "seeds"
SEED_FILE = {4: "d4_M108.txt", 5: "d5_M367.txt", 6: "d6_M1118.txt",
             7: "d7_M3686.txt", 8: "d8_M12143.txt"}


def build_init(args, rng):
    d = args.d
    if args.init == "sobol":
        return tp.sobol_uniform(args.M, d, seed=args.seed)
    if args.init == "random":
        return rng.random((args.M, d)) * tp.L
    if args.init == "npy":
        X = np.load(args.init_file).astype(np.float64)
        assert X.shape == (args.M, d), (X.shape, args.M, d)
        return np.mod(X, tp.L)
    if args.init.startswith("seed"):
        pts = tp.load_seed(SEEDS / SEED_FILE[d], d=d)
        Xs = tp.scale_seed_to_sep(pts)
        assert len(Xs) <= args.M
        need = args.M - len(Xs)
        if need == 0:
            X = Xs.copy()
        else:
            # farthest-point insertion from a large random candidate pool
            C = rng.random((args.cand, d)) * tp.L
            mind = np.full(len(C), np.inf)
            for i in range(0, len(Xs), 200):
                ch = Xs[i:i + 200]
                diff = tp.wrap_signed(C[:, None, :] - ch[None, :, :])
                dd = np.abs(diff).max(axis=2).min(axis=1)
                mind = np.minimum(mind, dd)
            sel = []
            cur = mind.copy()
            for _ in range(need):
                j = int(np.argmax(cur))
                sel.append(j)
                dd = np.abs(tp.wrap_signed(C - C[j])).max(axis=1)
                cur = np.minimum(cur, dd)
            X = np.vstack([Xs, C[sel]])
        if args.jitter > 0:
            X = np.mod(X + rng.normal(0.0, args.jitter, size=X.shape), tp.L)
        return X
    raise ValueError(args.init)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=6)
    ap.add_argument("--M", type=int, default=1198)
    ap.add_argument("--init", default="sobol")
    ap.add_argument("--init_file", default="")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jitter", type=float, default=0.0)
    ap.add_argument("--cand", type=int, default=20000)
    ap.add_argument("--mu0", type=float, default=0.4)
    ap.add_argument("--dmu", type=float, default=0.02)
    ap.add_argument("--mu_max", type=float, default=1.25)
    ap.add_argument("--iters", type=int, default=250)
    ap.add_argument("--beta", type=float, default=100.0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--k", type=int, default=320)
    ap.add_argument("--tol", type=float, default=1e-5)
    ap.add_argument("--out", default="run")
    ap.add_argument("--exact_polish", action="store_true")
    ap.add_argument("--exact_iters", type=int, default=300)
    args = ap.parse_args()

    out = HERE / args.out
    out.mkdir(parents=True, exist_ok=True)
    logf = open(out / "log.jsonl", "a")
    rng = np.random.default_rng(args.seed + 777)
    X = build_init(args, rng)
    n0 = len(X)
    ms0 = tp.min_sep_dense(X) if n0 <= 2000 else float("nan")
    print(f"[init] d={args.d} M={n0} minsep={ms0:.5f}", flush=True)
    logf.write(json.dumps({"event": "init", "M": n0, "d": args.d,
                           "minsep": ms0, "t": time.time()}) + "\n")
    logf.flush()

    mu = args.mu0
    best_mu = 0.0
    best_X = None
    stage = 0
    t00 = time.time()
    while mu <= args.mu_max + 1e-12:
        stage += 1
        t0 = time.time()
        Xb, Eb, res, hist = tp.run_lbfgs(
            X, mu, beta=args.beta, exact=False, maxiter=args.iters,
            sparse=True, ftol=1e-14, gtol=1e-10,
            workers=args.workers, k=args.k)
        ms = tp.min_sep_dense(Xb)
        # true (unsmoothed) total quadratic overlap energy at this mu
        Dm = tp.dist_dense(Xb)
        np.fill_diagonal(Dm, np.inf)
        over = np.maximum(0.0, mu - Dm)
        Etrue = float(0.5 * np.sum(over ** 2))
        ok = Eb < args.tol
        dt = time.time() - t0
        rec = {"event": "stage", "stage": stage, "mu": mu, "E": Eb,
               "Etrue": Etrue, "minsep_exact": ms, "nit": int(res.nit),
               "evals": int(hist["evals"]), "ok": bool(ok),
               "seconds": dt, "total_seconds": time.time() - t00}
        print(f"[stage {stage}] mu={mu:.4f} E={Eb:.3e} Etrue={Etrue:.3e} "
              f"minsep={ms:.5f} nit={res.nit} evals={hist['evals']} ok={ok} "
              f"t={dt:.1f}s", flush=True)
        logf.write(json.dumps(rec) + "\n")
        logf.flush()
        if ok:
            X = Xb
            best_mu = mu
            best_X = Xb.copy()
            np.save(out / "best_X.npy", best_X)
            (out / "best_meta.json").write_text(json.dumps(
                {"M": n0, "d": args.d, "mu": mu, "minsep": ms,
                 "Etrue": Etrue, "stage": stage, "seconds": time.time() - t00},
                indent=1) + "\n")
            mu = round(mu + args.dmu, 10)
        else:
            # jammed at this mu: stop compression
            np.save(out / "jammed_X.npy", Xb)
            (out / "jammed_meta.json").write_text(json.dumps(
                {"M": n0, "d": args.d, "mu": mu, "minsep": ms,
                 "E": Eb, "Etrue": Etrue, "stage": stage}, indent=1) + "\n")
            break

    if args.exact_polish and best_X is not None:
        # polish with the exact L_inf max potential at the best mu
        print(f"[exact polish] mu={best_mu}", flush=True)
        Xp, Ep, res, hist = tp.run_lbfgs(
            best_X, best_mu, beta=args.beta, exact=True,
            maxiter=args.exact_iters, sparse=True, ftol=1e-14, gtol=1e-12,
            workers=args.workers, k=args.k)
        msp = tp.min_sep_dense(Xp)
        print(f"[exact polish] E={Ep:.3e} minsep={msp:.6f} nit={res.nit} "
              f"evals={hist['evals']}", flush=True)
        np.save(out / "polished_X.npy", Xp)
        (out / "polished_meta.json").write_text(json.dumps(
            {"M": n0, "d": args.d, "mu": best_mu, "E": Ep, "minsep": msp,
             "nit": int(res.nit), "evals": int(hist["evals"])}, indent=1) + "\n")

    logf.close()
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
