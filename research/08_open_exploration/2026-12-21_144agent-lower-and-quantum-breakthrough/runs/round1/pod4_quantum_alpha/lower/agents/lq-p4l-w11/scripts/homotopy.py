#!/usr/bin/env python3
"""W11 homotopy / continuation from a feasible m=10 code to m=11.

Starts from the exact classical m=10 code in the general-K block frame plus a
random 11th message.  Ramps the orthogonality weight w on all pairs involving
message 11 from ~0 to 1 while re-optimising Q and rho, tracking the residuals:
    mono  = Fo among messages 0..9
    cross = Fo of pairs involving message 11
    full  = mono + cross
A feasible m=11 code would show full -> 0.  Also logs the m=10 residual (which
should stay ~0 at w=0 and grow as the path bends).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as L


def audit(Q, theta):
    m, nv, K, r = Q.shape
    lam = L.softmax(theta)
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)
    rho = np.diag(lam.astype(np.complex128))
    sqrt_lam = np.sqrt(lam).astype(np.complex128)
    betas = sqrt_lam[None, None, :, None] * A * sqrt_lam[None, None, None, :]
    bm = L.beta_metrics(betas, rho, compute_cross=True)
    return {
        "lam": lam.tolist(),
        "beta": bm,
        "A": A,
        "rho": rho,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--Ks", type=str, default="1,r")
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--stage-steps", type=int, default=120)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--lr-final", type=float, default=0.002)
    ap.add_argument("--stages", type=str, default="0.005,0.02,0.05,0.1,0.2,0.4,0.7,1.0")
    ap.add_argument("--seedbase", type=int, default=20261221)
    args = ap.parse_args()
    r = args.r
    m = 11
    if args.Ks == "1,r":
        Ks = sorted(set([1, r]))
    else:
        Ks = [int(x) for x in args.Ks.split(",")]
    stages = [float(x) for x in args.stages.split(",")]
    L.ensure_dirs()
    out_path = L.OUT_DIR / f"homotopy_r{r}.json"
    records = []
    best_by_K = {}
    log = open(L.LOG_DIR / f"homotopy_r{r}.log", "a")
    t0 = time.time()

    def emit(rec):
        records.append(rec)
        L.write_json(out_path, {
            "description": "W11 weight-continuation homotopy m=10 -> m=11 (block frame)",
            "r": r, "stages": stages, "stage_steps": args.stage_steps,
            "runs": records,
            "best_by_K": {str(k): best_by_K[k] for k in sorted(best_by_K)},
            "updated": time.time(),
        })

    W_full = np.ones((m, m)) - np.eye(m)
    W_mono = np.zeros((m, m))
    W_mono[:10, :10] = 1.0
    W_cross = W_full - W_mono

    for K in Ks:
        for si in range(args.seeds):
            seed = args.seedbase + 2000 * r + 100 * K + si
            Q, th = L.blockframe_warm_init(r, K=K, seed=seed, theta_kind="uniform")
            init_full = L.blockframe_Fo_grad(Q, th)[0]
            run = {
                "r": r, "K": K, "seed": int(seed), "init_full_Fo": float(init_full),
                "stages": [],
            }
            best_full = float("inf")
            best_state = None
            for w in stages:
                Ww = W_mono + w * W_cross
                res = L.blockframe_adam(
                    Q, th, steps=args.stage_steps, lr=args.lr,
                    lr_final=args.lr_final, weights=Ww,
                    track_every=max(args.stage_steps // 2, 1),
                )
                Q, th = res["Q"], res["theta"]
                full = L.blockframe_Fo_grad(Q, th)[0]
                mono = L.blockframe_partial_Fo_grad(Q, th, W_mono)[0]
                cross = L.blockframe_partial_Fo_grad(Q, th, W_cross)[0]
                lam = L.softmax(th)
                run["stages"].append({
                    "w": float(w), "weighted_best": float(res["best_Fo"]),
                    "full_Fo": float(full), "mono_Fo": float(mono),
                    "cross_Fo": float(cross), "lam": lam.tolist(),
                })
                msg = (f"homotopy r={r} K={K} seed={seed} w={w:.3f} full={full:.5e} "
                       f"mono={mono:.3e} cross={cross:.5e} lam={np.round(lam,4)}")
                print(msg, flush=True)
                log.write(msg + "\n")
                log.flush()
                if full < best_full:
                    best_full = float(full)
                    best_state = (Q.copy(), th.copy())
            Qb, thb = best_state
            a = audit(Qb, thb)
            run["best_full_Fo"] = float(best_full)
            run["lam_best"] = a["lam"]
            run["beta_best"] = a["beta"]
            run["final_beta"] = audit(Q, th)["beta"]
            prev = best_by_K.get(K)
            if prev is None or best_full < prev[0]:
                prefix = f"homotopy_r{r}_K{K}_seed{seed}"
                meta = {
                    "method": "block-frame weight-continuation homotopy m=10->11",
                    "r": r, "K": K, "seed": int(seed), "best_full_Fo": float(best_full),
                    "beta_metrics": a["beta"], "lam": a["lam"],
                }
                man = L.save_arrays(prefix, a["rho"], a["A"], meta, use_betas=True)
                run["prefix"] = prefix
                run["manifest"] = str(L.ARRAY_DIR / (prefix + ".manifest.json"))
                best_by_K[K] = (float(best_full), prefix)
                log.write(f"    saved {prefix} common_metric="
                          f"{man['common_verify_betas']['residual_metric']:.3e}\n")
                log.flush()
            emit(run)
    log.write(f"done homotopy r={r} total={time.time()-t0:.1f}s\n")
    log.close()


if __name__ == "__main__":
    main()
