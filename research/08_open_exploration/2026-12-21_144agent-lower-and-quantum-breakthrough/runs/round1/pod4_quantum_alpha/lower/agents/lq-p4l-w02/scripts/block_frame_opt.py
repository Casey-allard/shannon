#!/usr/bin/env python3
"""block_frame_opt.py -- general-PSD beta ensemble feasibility search on C7^2.

This is the FULL (not rank-one-per-site) PSD beta search in the block-frame
representation: every beta_i^u is an arbitrary r x r PSD matrix, written
beta_i^u = B_i^{u*} B_i^u, B_i^u in C^{r x r}.  Stacking B_i^u gives
W_i in C^{(49 r) x r} with W_i^* W_i = rho and cross condition
B_i^u (B_j^v)^* = 0 for i != j, u confusable v.  With rho = diag(lam^2),
W_i = Q_i diag(lam), Q_i^* Q_i = I_r.  Objective
    Fo = 2 sum_{i<j} sum_{u~v} ||B_i^u (B_j^v)^*||_F^2       (>= 0)
is exactly zero iff the zero-product conditions hold; the frame equalities
hold identically by the Stiefel parametrisation.

Optimiser: Adam on (complex Stiefel)^m x positive-sphere for lam, polar/SVD
retraction, mirroring the earlier rank-one-per-site search but with r rows per
site (fully general PSD).  Deterministic given --seed.

Usage (mandated interpreter):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/block_frame_opt.py --r 4 --steps 400 --seed 1 --init random \
      --out ../outputs/block_frame
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import w02lib as L


def init_state(m, r, seed, K=1, init="random", indep=None, noise=0.0, lam_kind="uniform"):
    rng = np.random.default_rng(seed)
    if init == "random":
        Q = L.random_Q(m, r, seed, K=K)
    elif init in ("warm", "warm_perturbed"):
        if indep is None:
            indep = L.classical_independent_set()
        W10, _ = L.classical_block_frame(indep, r=r, K=K)
        lam_uniform = np.ones(r) / np.sqrt(r)
        Q10 = list(L.W_to_Q(W10, lam_uniform))
        Q11 = L.random_Q(1, r, seed + 777, K=K)[0]
        Q = Q10 + [Q11]
        if init == "warm_perturbed" and noise > 0:
            Qp = []
            for Qi in Q:
                Z = rng.normal(size=Qi.shape) + 1j * rng.normal(size=Qi.shape)
                Qp.append(L.orthonormalize(Qi + noise * Z / np.sqrt(Qi.shape[0])))
            Q = Qp
        Q = np.asarray(Q)
    elif init == "npz":
        path = os.environ.get("W02_INIT_NPZ")
        if not path:
            raise ValueError("init=npz requires env W02_INIT_NPZ")
        with np.load(path) as z:
            betas_in = np.array(z["betas"], dtype=np.complex128)
        W_in = L.betas_to_W(betas_in)
        if W_in.shape[2] != K:
            raise ValueError("npz rank r=%d does not match K=%d" % (W_in.shape[3], K))
        Q, lam0 = L.W_to_stiefel_Q_lam(W_in)
        lam = lam0
        if noise > 0:
            rng2 = np.random.default_rng(seed + 12345)
            Qp = []
            for Qi in Q:
                Z = rng2.normal(size=Qi.shape) + 1j * rng2.normal(size=Qi.shape)
                Qp.append(L.orthonormalize(Qi + noise * Z / np.sqrt(Qi.shape[0])))
            Q = np.asarray(Qp)
        return np.asarray(Q), lam
    elif init == "warm_all":
        # all 11 messages start from classical m=10 pattern: message i uses the
        # cyclic vertices shifted by i (message 10 repeats message 0's pattern)
        if indep is None:
            indep = L.classical_independent_set()
        W10, _ = L.classical_block_frame(indep, r=r, K=K)
        Q10 = list(L.W_to_Q(W10, np.ones(r) / np.sqrt(r)))
        Q = np.asarray(Q10 + [Q10[0].copy()])
        if noise > 0:
            Qp = []
            for Qi in Q:
                Z = rng.normal(size=Qi.shape) + 1j * rng.normal(size=Qi.shape)
                Qp.append(L.orthonormalize(Qi + noise * Z / np.sqrt(Qi.shape[0])))
            Q = np.asarray(Qp)
    else:
        raise ValueError(init)
    if lam_kind == "uniform":
        lam = np.ones(r) / np.sqrt(r)
    elif lam_kind == "dirichlet":
        lam = L.unit_lam(r, seed=seed + 31, kind="dirichlet")
    else:
        raise ValueError(lam_kind)
    return Q, lam


def adam_run(Q0, lam0, steps, lr=0.01, log_every=50, tol_best=0.0, verbose=True):
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    m, nrows, r = Q.shape
    K = nrows // L.NV
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None, None)
    initial_Fo = None
    history = []
    t0 = time.time()
    for t in range(1, steps + 1):
        Fo, GQ, gl = L.block_obj_grad_Q(Q, lam, K)
        if initial_Fo is None:
            initial_Fo = float(Fo)
        if Fo < best[0]:
            best = (float(Fo), Q.copy(), lam.copy(), t)
        if log_every and (t == 1 or t % log_every == 0 or t == steps):
            history.append([int(t), float(Fo), float(best[0])])
            if verbose:
                print("  t=%d Fo=%.8g best=%.8g lam=%s dt=%.1fs" %
                      (t, Fo, best[0], np.round(lam, 4), time.time() - t0), flush=True)
        # Adam update on Stiefel
        b1, b2 = 0.9, 0.999
        mQ = b1 * mQ + (1 - b1) * GQ
        vQ = b2 * vQ + (1 - b2) * (np.abs(GQ) ** 2)
        mhat = mQ / (1 - b1 ** t)
        vhat = vQ / (1 - b2 ** t)
        Q = Q - lr * mhat / (np.sqrt(vhat) + 1e-12)
        for i in range(m):
            Q[i] = L.orthonormalize(Q[i])
        ml = b1 * ml + (1 - b1) * gl
        vl = b2 * vl + (1 - b2) * (gl ** 2)
        mlh = ml / (1 - b1 ** t)
        vlh = vl / (1 - b2 ** t)
        lam = lam - lr * mlh / (np.sqrt(vlh) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    Fo_best, _ = L.objective_blocks_stiefel(best[1], best[2], K)
    orth_err = float(max(np.max(np.abs(q.conj().T @ q - np.eye(r))) for q in best[1]))
    return {
        "best_Fo": float(best[0]),
        "best_Fo_recomputed": float(Fo_best),
        "best_step": int(best[3]),
        "initial_Fo": float(initial_Fo),
        "final_Fo": float(Fo),
        "best_lam": [float(x) for x in best[2]],
        "stiefel_error": orth_err,
        "history": history,
        "elapsed_sec": round(time.time() - t0, 2),
        "_Q": best[1],
        "_lam": best[2],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--K", type=int, default=0, help="rows/site; 0 means K=r (complete general PSD)")
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init", default="random",
                    choices=["random", "warm", "warm_perturbed", "warm_all", "npz"])
    ap.add_argument("--noise", type=float, default=0.0)
    ap.add_argument("--lam-kind", default="uniform", choices=["uniform", "dirichlet"])
    ap.add_argument("--log-every", type=int, default=50)
    ap.add_argument("--out", default=None, help="output directory")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--no-save", action="store_true")
    args = ap.parse_args()

    outdir = args.out or os.path.normpath(os.path.join(_HERE, "..", "outputs", "block_frame"))
    os.makedirs(outdir, exist_ok=True)
    Ktag = args.K if args.K > 0 else args.r
    tag = args.tag or ("r%d_K%s_%s_s%d" % (args.r, Ktag if args.K > 0 else "R", args.init, args.seed))
    rec_path = os.path.join(outdir, tag + ".json")

    K = args.K if args.K > 0 else args.r
    indep = L.classical_independent_set()
    Q0, lam0 = init_state(args.m, args.r, args.seed, K=K, init=args.init, indep=indep,
                          noise=args.noise, lam_kind=args.lam_kind)
    print("[block_frame_opt] tag=%s r=%d K=%d m=%d steps=%d lr=%g init=%s seed=%d" %
          (tag, args.r, K, args.m, args.steps, args.lr, args.init, args.seed), flush=True)
    res = adam_run(Q0, lam0, args.steps, lr=args.lr, log_every=args.log_every)
    Qbest, lambest = res.pop("_Q"), res.pop("_lam")

    # convert to general beta ensemble and audit residuals
    W = Qbest.reshape(args.m, L.NV, K, args.r) * lambest[None, None, None, :]
    rho, betas = L.W_to_betas_rho(W)
    rep = L.residual_report(betas, rho)
    Fo_beta = L.objective_from_betas(betas)
    rec = {
        "tag": tag, "r": args.r, "K": K, "m": args.m, "steps": args.steps, "lr": args.lr,
        "seed": args.seed, "init": args.init, "noise": args.noise,
        "lam_kind": args.lam_kind,
        "best_Fo_frame": res["best_Fo"],
        "best_Fo_recomputed": res["best_Fo_recomputed"],
        "best_step": res["best_step"],
        "initial_Fo": res["initial_Fo"],
        "final_Fo": res["final_Fo"],
        "best_lam": res["best_lam"],
        "stiefel_error": res["stiefel_error"],
        "Fo_beta": float(Fo_beta),
        "residual_report": rep,
        "elapsed_sec": res["elapsed_sec"],
        "history": res["history"],
        "witness_found": bool(rep["feasible_numeric_1e-12"]),
    }

    # save arrays of the best point (small) for diagnostics
    if not args.no_save:
        npz_path = os.path.join(outdir, tag + "_best.npz")
        np.savez_compressed(npz_path, Q=Qbest, lam=lambest, rho=rho, betas=betas)
        rec["best_npz"] = os.path.basename(npz_path)

    if rep["residual_metric"] < 1e-8:
        # independent audit with the shared common verifier + candidate save
        v = L.verify_common(rho, betas)
        rec["common_verify"] = v
        if rep["feasible_numeric_1e-12"]:
            cdir = os.path.join(outdir, "CANDIDATE_" + tag)
            man = L.save_best(cdir, "candidate", rho, betas, meta=rec)
            rec["candidate_dir"] = cdir
            rec["candidate_manifest"] = man
            print("[block_frame_opt] CANDIDATE SAVED", cdir, flush=True)

    with open(rec_path, "w") as fh:
        json.dump(rec, fh, indent=2)
    print("[block_frame_opt] done tag=%s best_Fo=%.8g residual_metric=%.3e lam=%s" %
          (tag, res["best_Fo"], rep["residual_metric"], np.round(lambest, 4)), flush=True)


if __name__ == "__main__":
    main()
