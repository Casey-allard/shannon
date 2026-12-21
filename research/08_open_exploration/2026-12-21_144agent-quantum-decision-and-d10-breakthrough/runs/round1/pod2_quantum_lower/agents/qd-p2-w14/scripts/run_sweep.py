#!/usr/bin/env python3
"""Multi-start factor-rank-s / block-frame-K sweep at d=7,8 on C7^2 (m=11).

For every d in {7,8} and s in {1,...,d} (s=1 is the rank-one-per-site frame
baseline; s=d is the full general PSD beta ensemble in d x d matrices) run:
  - 4 warm starts from the best prior round-1 r=d near-candidates, projected to
    factor rank s;
  - 3 m=10 independent-set classical warm starts + random 11th message;
  - 3 Haar-random complex starts;
  - (s>=2) 2 continuation starts obtained by embedding the best s-1 frame into
    the s-factor block frame with small random noise.
Optimiser: Adam on (Stiefel)^11 x positive sphere with cosine or constant lr,
followed by Riemannian projected-gradient line-search polish.  Every run is
logged; the best candidate per (d,s) (by residual_metric) is saved with exact
rho/beta arrays and a manifest including the shared c7sq.verify_ensemble result.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq  # noqa: E402
import engine as E  # noqa: E402
import factor_engine_ref as fe  # noqa: E402

OUT = HERE.parent / "outputs"
ARRAYS = OUT / "arrays"
LOGS = OUT / "logs"
for _d in (OUT, ARRAYS, LOGS):
    _d.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
def worker(job):
    """Run one optimisation job; returns metrics and best Q,lam arrays."""
    t0 = time.time()
    d, s = int(job["d"]), int(job["s"])
    Q0 = np.asarray(job["Q0"], dtype=np.complex128)
    lam0 = np.asarray(job["lam0"], dtype=np.float64)
    Fo0 = float(fe.objective_grad_fast(Q0, lam0, need_grad=False)[0])
    res = E.adam_run(Q0, lam0, steps=int(job["steps"]), lr=float(job["lr"]),
                     min_lr_ratio=float(job["min_lr_ratio"]),
                     lr_decay=job["lr_decay"], track_every=max(int(job["steps"]) // 8, 1))
    Fo_adam = float(res["best_Fo"])
    pol = E.gd_polish(res["Q"], res["lam"], iters=int(job["polish_iters"]))
    Fo_gd = float(pol["best_Fo"])
    if Fo_gd < res["best_Fo"]:
        Qb, lamb = pol["Q"], pol["lam"]
        chosen = "gd_polish"
    else:
        Qb, lamb = res["Q"], res["lam"]
        chosen = "adam"
    rho, betas, Y = E.frame_to_ensemble(Qb, lamb)
    fm = E.full_metrics(rho, betas)
    Qf = Qb.reshape(11, -1, d)
    qorth = float(np.max(np.abs(np.einsum("mki,mkj->mij", Qf.conj(), Qf) - np.eye(d)[None])))
    rec = {
        "d": d, "s": s, "kind": job["kind"], "tag": job["tag"],
        "seed": int(job["seed"]), "steps": int(job["steps"]),
        "lr": float(job["lr"]), "lr_decay": job["lr_decay"],
        "min_lr_ratio": float(job["min_lr_ratio"]),
        "polish_iters": int(job["polish_iters"]),
        "Fo_init": Fo0, "Fo_adam_best": Fo_adam, "Fo_gd_best": Fo_gd,
        "best_Fo": float(min(Fo_adam, Fo_gd)), "chosen": chosen,
        "rho_trace_re": fm["rho_trace_re"],
        "sum_residual": fm["sum_residual"],
        "cross_product_fro_max": fm["cross_product_fro_max"],
        "residual_metric": fm["residual_metric"],
        "min_eig_beta": fm["min_eig_beta"], "min_eig_rho": fm["min_eig_rho"],
        "qorth_err": qorth, "feasible_numeric_1e-12": fm["feasible_numeric_1e-12"],
        "traj": res["traj"], "elapsed_sec": time.time() - t0,
    }
    return {"rec": rec, "Q": Qb, "lam": lamb}


def build_jobs_for_stage(d, s, prior_cache, prev_best, warm_tags):
    jobs = []
    # warm prior starts
    for tag in warm_tags:
        rho0, beta0 = prior_cache[tag]
        Q0, lam0 = E.factor_frame_from_betas(rho0, beta0, s)
        jobs.append({"d": d, "s": s, "kind": "prior_warm", "tag": tag,
                     "seed": -1, "steps": 700, "lr": 0.01, "lr_decay": "cosine",
                     "min_lr_ratio": 0.01, "polish_iters": 80,
                     "Q0": Q0, "lam0": lam0})
    # m10 classical warm starts
    for i, (seed, lr, dec) in enumerate([(8401, 0.01, "cosine"),
                                         (8402, 0.01, "const"),
                                         (8403, 0.03, "cosine")]):
        Q0, lam0 = E.m10_warm_frame(s, d, seed=seed + 100 * d + 10 * s + i)
        jobs.append({"d": d, "s": s, "kind": "m10_warm",
                     "tag": f"m10_seed{seed + 100 * d + 10 * s + i}", "seed": seed,
                     "steps": 900, "lr": lr, "lr_decay": dec,
                     "min_lr_ratio": 0.01, "polish_iters": 80,
                     "Q0": Q0, "lam0": lam0})
    # Haar-random complex starts (longer)
    for i, (seed, lr, dec) in enumerate([(9411, 0.01, "cosine"),
                                         (9412, 0.01, "const"),
                                         (9413, 0.03, "cosine")]):
        Q0, lam0 = E.random_frame(s, d, seed=seed + 100 * d + 10 * s + i)
        jobs.append({"d": d, "s": s, "kind": "random",
                     "tag": f"random_seed{seed + 100 * d + 10 * s + i}", "seed": seed,
                     "steps": 1200, "lr": lr, "lr_decay": dec,
                     "min_lr_ratio": 0.01, "polish_iters": 80,
                     "Q0": Q0, "lam0": lam0})
    # continuation from best s-1 frame (s>=2)
    if s >= 2 and (d, s - 1) in prev_best:
        Qprev, lamprev = prev_best[(d, s - 1)]
        for i, noise in enumerate([1e-3, 5e-2]):
            Q0 = E.embed_frame_to_more_factors(Qprev, s - 1, s, d,
                                               seed=10777 + 100 * d + 10 * s + i,
                                               noise=noise)
            jobs.append({"d": d, "s": s, "kind": "continue_sminus1",
                         "tag": f"continue_s{s-1}_noise{noise:g}", "seed": i,
                         "steps": 700, "lr": 0.01, "lr_decay": "cosine",
                         "min_lr_ratio": 0.01, "polish_iters": 80,
                         "Q0": Q0, "lam0": lamprev.copy()})
    return jobs


def save_best(d, s, Qb, lamb, recs):
    rho, betas, Y = E.frame_to_ensemble(Qb, lamb)
    vres = c7sq.verify_ensemble(rho, betas)
    meta = {
        "agent": "qd-p2-w14", "d": d, "s_factor_rank": s,
        "param": "W_i=Q_i diag(lam), Q_i^*Q_i=I_d, beta_i^u=sum_{k=1}^s w w^*",
        "chosen_run": recs, "verify_ensemble": vres,
    }
    man = c7sq.save_candidate(str(ARRAYS), rho, betas, meta=meta,
                              prefix=f"d{d}_s{s}_best")
    # frame arrays too
    fr_dir = ARRAYS / "frames"
    fr_dir.mkdir(exist_ok=True)
    frame_path = fr_dir / f"d{d}_s{s}_frame.npz"
    np.savez(frame_path, Q=np.asarray(Qb, dtype=np.complex128),
             lam=np.asarray(lamb, dtype=np.float64),
             Y=np.asarray(Y, dtype=np.complex128))
    frame_manifest = {
        "npz": str(frame_path.relative_to(OUT)),
        "Q": c7sq.hash_array(np.asarray(Qb, dtype=np.complex128)),
        "lam": c7sq.hash_array(np.asarray(lamb, dtype=np.float64)),
        "Y": c7sq.hash_array(np.asarray(Y, dtype=np.complex128)),
    }
    with open(fr_dir / f"d{d}_s{s}_frame.manifest.json", "w") as f:
        json.dump(frame_manifest, f, indent=2)
    return {"rho": rho, "betas": betas, "verify": vres, "manifest": man,
            "frame_path": str(frame_path)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-workers", type=int, default=7)
    ap.add_argument("--d", type=int, default=0, help="restrict to one d (0=both)")
    ap.add_argument("--smax", type=int, default=0, help="stop at this s (0=all)")
    args = ap.parse_args()
    ds = [args.d] if args.d else [7, 8]
    summary_path = OUT / "sweep_summary.json"
    runs_path = OUT / "runs.jsonl"
    log_path = LOGS / "run_sweep.log"
    logf = open(log_path, "a")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    prior_by_d = {d: E.load_prior_candidates(d) for d in ds}
    # choose top 4 prior candidates per d by quick residual metric
    warm_tags = {}
    for d in ds:
        scored = []
        for tag, (rho, beta) in prior_by_d[d].items():
            fm = E.fast_residuals(rho, beta)
            scored.append((max(fm["sum_residual"], fm["cross_product_fro_max"]), tag))
        scored.sort()
        warm_tags[d] = [t for _, t in scored[:4]]
        log(f"[d={d}] prior warm tags: {warm_tags[d]}")

    # resume support: load existing best summary if present
    if summary_path.exists():
        with open(summary_path) as f:
            summary = json.load(f)
    else:
        summary = {"runs": [], "best": {}, "updated": None}
    done_keys = set()
    for r in summary.get("runs", []):
        if "error" not in r:
            done_keys.add((r["d"], r["s"], r["kind"], r["tag"], r["seed"]))

    prev_best = {}
    # reload existing best frames if resuming
    for d in ds:
        for s in range(1, d + 1):
            fp = ARRAYS / "frames" / f"d{d}_s{s}_frame.npz"
            sp = summary.get("best", {}).get(f"{d}_{s}")
            if fp.exists() and sp is not None:
                with np.load(fp) as z:
                    prev_best[(d, s)] = (np.asarray(z["Q"]), np.asarray(z["lam"]))
    ctx = mp.get_context("spawn")
    t_all = time.time()
    for s in range(1, 9):
        if args.smax and s > args.smax:
            break
        stage_jobs = []
        for d in ds:
            if s > d:
                continue
            jobs = build_jobs_for_stage(d, s, prior_by_d[d], prev_best, warm_tags[d])
            for j in jobs:
                key = (j["d"], j["s"], j["kind"], j["tag"], j["seed"])
                if key in done_keys:
                    continue
                stage_jobs.append(j)
        if not stage_jobs:
            continue
        log(f"=== stage s={s}: {len(stage_jobs)} jobs ===")
        stage_results = {}
        with ProcessPoolExecutor(max_workers=args.max_workers, mp_context=ctx) as ex:
            futs = {ex.submit(worker, j): j for j in stage_jobs}
            for fut in as_completed(futs):
                j = futs[fut]
                try:
                    out = fut.result()
                except Exception as e:  # noqa: BLE001
                    rec = {"d": j["d"], "s": j["s"], "kind": j["kind"],
                           "tag": j["tag"], "seed": j["seed"], "error": repr(e),
                           "traceback": traceback.format_exc()}
                    summary["runs"].append(rec)
                    log(f"  ERROR {rec}")
                    continue
                rec = out["rec"]
                summary["runs"].append(rec)
                with open(runs_path, "a") as f:
                    f.write(json.dumps(rec) + "\n")
                d, s_ = rec["d"], rec["s"]
                stage_results.setdefault((d, s_), []).append((rec, out["Q"], out["lam"]))
                log(f"  d={d} s={s_} {rec['kind']:15s} {rec['tag']:32s} "
                    f"Fo {rec['Fo_init']:.4g}->{rec['best_Fo']:.6g} "
                    f"cross {rec['cross_product_fro_max']:.3e} "
                    f"minEigB {rec['min_eig_beta']:.1e} t={rec['elapsed_sec']:.1f}s")
        # update best per (d,s) for this stage
        for (d, s_), lst in sorted(stage_results.items()):
            existing = summary.get("best", {}).get(f"{d}_{s_}")
            cands = []  # (metric, Fo, rec, Q, lam, is_existing)
            if existing is not None and (d, s_) in prev_best:
                Qe, le = prev_best[(d, s_)]
                cands.append((existing["residual_metric"], existing["best_Fo"],
                              existing, Qe, le, True))
            for rec, Qb, lamb in lst:
                cands.append((rec["residual_metric"], rec["best_Fo"], rec, Qb, lamb, False))
            cands.sort(key=lambda x: (x[0], x[1]))
            metric, fo, rec, Qb, lamb, is_existing = cands[0]
            if not is_existing:
                saved = save_best(d, s_, Qb, lamb, rec)
                summary.setdefault("best", {})[f"{d}_{s_}"] = {
                    "d": d, "s": s_, "best_Fo": rec["best_Fo"],
                    "residual_metric": rec["residual_metric"],
                    "cross_product_fro_max": rec["cross_product_fro_max"],
                    "sum_residual": rec["sum_residual"],
                    "min_eig_beta": rec["min_eig_beta"],
                    "min_eig_rho": rec["min_eig_rho"],
                    "chosen": rec["chosen"], "kind": rec["kind"],
                    "tag": rec["tag"],
                    "npz": saved["manifest"]["npz"],
                    "manifest": saved["manifest"]["npz"].replace(".npz", ".manifest.json"),
                    "frame_npz": str(Path(saved["frame_path"]).relative_to(OUT)),
                    "verify_metric": saved["verify"]["residual_metric"],
                    "verify_feasible_numeric_1e-12": saved["verify"]["feasible_numeric_1e-12"],
                }
            prev_best[(d, s_)] = (Qb, lamb)
            b = summary["best"][f"{d}_{s_}"]
            log(f"  BEST d={d} s={s_}: metric={b['residual_metric']:.6e} "
                f"Fo={b['best_Fo']:.8f} cross={b['cross_product_fro_max']:.6e} "
                f"minEigB={b['min_eig_beta']:.2e} tag={b['tag']}")
            if saved_is_feasible(b):
                with open(OUT / "FOUND_FEASIBLE.json", "w") as f:
                    json.dump(b, f, indent=2)
                log("  !!! numerical residual < 1e-12 candidate found; saved !!!")
        summary["updated"] = time.time()
        tmp = str(summary_path) + ".tmp"
        with open(tmp, "w") as f:
            json.dump(summary, f, indent=2)
        os.replace(tmp, summary_path)
        log(f"stage s={s} done, elapsed {time.time() - t_all:.1f}s")
    log(f"SWEEP COMPLETE elapsed {time.time() - t_all:.1f}s")
    logf.close()


def saved_is_feasible(b):
    return bool(b.get("verify_feasible_numeric_1e-12"))


if __name__ == "__main__":
    main()
