#!/usr/bin/env python3
"""W11 sweep of the exact general block-frame parametrisation.

    N = 49*K rows per site-block (K=1 is the old one-vector-per-site frame;
    K=r is COMPLETE for general PSD effects at Schmidt rank r).
    W_i = Q_i diag(lam), Q_i^* Q_i = I_r, rho = diag(lam^2).
    Fo = 2 sum_{i<j} sum_{u~v} ||W_i^u (W_j^v)^*||_F^2.

Runs deterministic Adam on (Stiefel)^m x simplex for m=11, r in the chosen
range, K in the chosen set, random and m=10-warm starts, uniform and
non-uniform initial rho.  Writes incrementally to outputs/blockframe_sweep_r{r}.json
and saves the best array per (r,K) under outputs/arrays/.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as L


def evaluate(Q, theta):
    """Independent metrics for a block-frame state."""
    m, nv, K, r = Q.shape
    lam = L.softmax(theta)
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)
    rho = np.diag(lam.astype(np.complex128))
    sqrt_lam = np.sqrt(lam).astype(np.complex128)
    betas = sqrt_lam[None, None, :, None] * A * sqrt_lam[None, None, None, :]
    bm = L.beta_metrics(betas, rho, compute_cross=True)
    Fo, _, _, diag = L.blockframe_Fo_grad(Q, theta)
    # Stiefel constraint residual
    Qf = Q.reshape(m, nv * K, r)
    orth_err = float(np.max(np.abs(np.einsum("mki,mkj->mij", Qf.conj(), Qf) - np.eye(r)[None])))
    return {
        "Fo_blockframe": float(Fo),
        "lam": lam.tolist(),
        "lam_min": float(np.min(lam)),
        "lam_entropy": float(-np.sum(lam * np.log(np.maximum(lam, 1e-300)))),
        "Q_orthogonality_err": orth_err,
        "beta": bm,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--Ks", type=str, default="all")
    ap.add_argument("--nrand", type=int, default=3)
    ap.add_argument("--nwarm", type=int, default=2)
    ap.add_argument("--steps", type=int, default=500)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--lr-final", type=float, default=0.0005)
    ap.add_argument("--seedbase", type=int, default=20261221)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()

    r = args.r
    m = 11
    if args.Ks == "all":
        Ks = sorted(set([1, min(2, r), min(4, r), r]))
    else:
        Ks = [int(x) for x in args.Ks.split(",")]
    out_path = Path(args.out) if args.out else (L.OUT_DIR / f"blockframe_sweep_r{r}.json")
    L.ensure_dirs()
    records = []
    best_by_K = {}
    if out_path.exists():
        try:
            old = json.loads(out_path.read_text())
            records = old.get("runs", [])
            for rec in records:
                k = rec["K"]
                if rec["Fo_blockframe"] < best_by_K.get(k, (float("inf"), None))[0]:
                    best_by_K[k] = (rec["Fo_blockframe"], rec["prefix"])
        except Exception:
            pass
    log = open(L.LOG_DIR / f"blockframe_r{r}.log", "a")
    t_start = time.time()

    def emit(rec):
        records.append(rec)
        out = {
            "description": "W11 general-K block-frame Adam sweep (m=11)",
            "r": r,
            "steps": args.steps,
            "lr": args.lr,
            "lr_final": args.lr_final,
            "runs": records,
            "best_by_K": {str(k): best_by_K[k] for k in sorted(best_by_K)},
            "updated": time.time(),
        }
        L.write_json(out_path, out)
        msg = (f"r={r} K={rec['K']:>2} init={rec['init']:<5} seed={rec['seed']:<10} "
               f"Fo={rec['Fo_blockframe']:.6e} best={rec['best_Fo_blockframe']:.6e} "
               f"cross={rec['beta']['cross_prod_fro_max']:.3e} "
               f"sum={rec['beta']['sum_residual_max_abs']:.2e} "
               f"lam_min={rec['lam_min']:.4f} t={rec['elapsed_sec']:.1f}s")
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    def run_one(K, init, seed, theta_kind, step_count=None):
        st = args.steps if step_count is None else step_count
        if init == "random":
            Q0 = L.blockframe_init(m, K, r, seed=seed)
            th0 = np.zeros(r) if theta_kind == "uniform" else np.random.default_rng(seed + 77).normal(size=r)
        else:
            Q0, th0 = L.blockframe_warm_init(r, K=K, seed=seed, theta_kind=theta_kind)
        res = L.blockframe_adam(
            Q0, th0, steps=st, lr=args.lr, lr_final=args.lr_final,
            track_every=max(st // 4, 1),
        )
        Q, th = res["Q"], res["theta"]
        ev = evaluate(Q, th)
        rec = {
            "r": r, "m": m, "K": K, "init": init, "theta_init": theta_kind,
            "seed": int(seed), "steps": int(st), "lr": args.lr,
            "lr_final": args.lr_final,
            "initial_Fo_blockframe": float(res["initial_Fo"]),
            "best_Fo_blockframe": float(res["best_Fo"]),
            "elapsed_sec": float(res["elapsed_sec"]),
            "history": res["history"],
        }
        rec.update(ev)
        prev = best_by_K.get(K)
        if prev is None or rec["Fo_blockframe"] < prev[0]:
            prefix = f"blockframe_r{r}_K{K}_{init}_seed{seed}"
            meta = {
                "method": "general-K block-frame Stiefel Adam",
                "r": r, "m": m, "K": K, "init": init, "theta_init": theta_kind,
                "seed": int(seed), "steps": int(st), "lr": args.lr,
                "lr_final": args.lr_final, "Fo_blockframe": rec["Fo_blockframe"],
                "beta_metrics": rec["beta"], "lam": rec["lam"],
            }
            rho = np.diag(np.asarray(rec["lam"], dtype=np.complex128))
            A = np.matmul(Q.conj().swapaxes(2, 3), Q)
            man = L.save_arrays(prefix, rho, A, meta, use_betas=True)
            rec["prefix"] = prefix
            rec["manifest"] = str(L.ARRAY_DIR / (prefix + ".manifest.json"))
            best_by_K[K] = (rec["Fo_blockframe"], prefix)
            log.write(f"    saved {prefix}: common residual metric="
                      f"{man['common_verify_betas']['residual_metric']:.3e}\n")
            log.flush()
        else:
            rec["prefix"] = None
        emit(rec)
        return rec

    for K in Ks:
        # random starts: alternate uniform / non-uniform initial rho
        for idx in range(args.nrand):
            seed = args.seedbase + 1000 * r + 100 * K + idx
            theta_kind = "uniform" if idx % 2 == 0 else "random"
            run_one(K, "random", seed, theta_kind)
        # m=10 warm starts
        for idx in range(args.nwarm):
            seed = args.seedbase + 1000 * r + 100 * K + 500 + idx
            theta_kind = "uniform" if idx % 2 == 0 else "random"
            run_one(K, "warm", seed, theta_kind)

    out = {
        "description": "W11 general-K block-frame Adam sweep (m=11)",
        "r": r, "steps": args.steps, "lr": args.lr, "lr_final": args.lr_final,
        "runs": records,
        "best_by_K": {str(k): best_by_K[k] for k in sorted(best_by_K)},
        "elapsed_total_sec": float(time.time() - t_start),
    }
    L.write_json(out_path, out)
    log.write(f"done r={r} total={time.time()-t_start:.1f}s\n")
    log.close()


if __name__ == "__main__":
    main()
