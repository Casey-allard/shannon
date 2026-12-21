#!/usr/bin/env python3
"""Multi-start d=8 (and d=6,7 calibration) search driver.

Usage:
  CUDA_VISIBLE_DEVICES="" python3 -B -W error search.py --worker 0 --workers 8 --phase main
  CUDA_VISIBLE_DEVICES="" python3 -B -W error search.py --list

Each worker runs jobs whose index % workers == worker, writes a compact
Q,lam .npz per job and appends one JSON record per job to
outputs/logs/<phase>_w<worker>.jsonl.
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
import engine as E
import seeds as S

OUT = HERE.parent / "outputs"
LOGDIR = OUT / "logs"
RAWDIR = OUT / "raw_arrays"


def build_jobs(phase="main"):
    jobs = []

    def add(**kw):
        kw.setdefault("real", False)
        kw.setdefault("variant", "random")
        kw.setdefault("source_r", None)
        kw.setdefault("which", "w05")
        kw.setdefault("eps", 1e-2)
        kw.setdefault("mix", 0.0)
        kw.setdefault("lam_kind", "uniform")
        jobs.append(kw)

    if phase in ("main", "r8"):
        # ---- r=8, K=1: rank-one-per-site projective frames (49 x 8) ----
        for s in range(4):
            add(r=8, K=1, seed=100 + s, family="random", schedule="cross")
        for s in range(2):
            add(r=8, K=1, seed=200 + s, family="random", real=True, schedule="cross")
        for s in range(3):
            add(r=8, K=1, seed=300 + s, family="dft",
                variant="random" if s < 2 else "structured", schedule="cross")
        add(r=8, K=1, seed=350, family="dft", real=True, variant="structured", schedule="cross")
        for s in range(2):
            add(r=8, K=1, seed=400 + s, family="weyl",
                variant="dft" if s == 0 else "random", schedule="cross")
        for s in range(2):
            add(r=8, K=1, seed=500 + s, family="theta",
                variant="phase" if s == 0 else "deterministic", schedule="cross")
        add(r=8, K=1, seed=510, family="theta", variant="phase", mix=0.3, schedule="cross")
        for r0 in (5, 6, 7):
            add(r=8, K=1, seed=600 + r0, family="prior", source_r=r0, schedule="cross")
        add(r=8, K=1, seed=608, family="prior", source_r=8,
            which="w11_r8_rank1", schedule="cross")
        # Fo-then-cross exploratory comparison on rank-one frames
        add(r=8, K=1, seed=700, family="random", schedule="fo_cross")
        add(r=8, K=1, seed=401, family="weyl", variant="dft", schedule="fo_cross")

        # ---- r=8, K=s=2..8 block-frame factor-rank search ----
        for s in (2, 3, 4, 5, 6, 7, 8):
            for j in range(2):
                add(r=8, K=s, seed=1000 + 10 * s + j, family="random", schedule="cross")
            add(r=8, K=s, seed=1100 + 10 * s, family="dft",
                variant="random" if s % 2 == 0 else "structured", schedule="cross")
            add(r=8, K=s, seed=1200 + 10 * s, family="prior", source_r=5, schedule="cross")
            add(r=8, K=s, seed=1300 + 10 * s, family="prior", source_r=6, schedule="cross")
            if s in (4, 7, 8):
                add(r=8, K=s, seed=1400 + 10 * s, family="prior", source_r=7, schedule="cross")
            if s in (2, 4, 8):
                add(r=8, K=s, seed=1500 + 10 * s, family="prior", source_r=8, schedule="cross")
            if s in (4, 8):
                add(r=8, K=s, seed=1600 + 10 * s, family="prior", source_r=4, schedule="cross")
            if s in (2, 4, 8):
                add(r=8, K=s, seed=1700 + 10 * s, family="theta", variant="phase",
                    mix=0.2 if s == 8 else 0.0, schedule="cross")
        for s in (1, 2, 4, 8):
            add(r=8, K=s, seed=2000 + s, family="random", real=True, schedule="cross")
        # extra Adam line-search test jobs (same seeds) - use different seed ids
        add(r=8, K=1, seed=801, family="random", schedule="adam_cross")
        add(r=8, K=8, seed=1081, family="random", schedule="adam_cross")

    if phase in ("main", "cal"):
        # ---- d=7 calibration ----
        add(r=7, K=1, seed=3101, family="random", schedule="cross")
        add(r=7, K=1, seed=3102, family="random", schedule="cross")
        add(r=7, K=1, seed=3103, family="random", real=True, schedule="cross")
        add(r=7, K=1, seed=3104, family="dft", variant="structured", schedule="cross")
        add(r=7, K=1, seed=3105, family="weyl", variant="dft", schedule="cross")
        add(r=7, K=1, seed=3106, family="theta", variant="phase", schedule="cross")
        add(r=7, K=1, seed=3107, family="prior", source_r=6, schedule="cross")
        add(r=7, K=1, seed=3108, family="prior", source_r=5, schedule="cross")
        for s in (2, 4, 7):
            add(r=7, K=s, seed=3200 + s, family="random", schedule="cross")
        add(r=7, K=7, seed=3301, family="dft", variant="random", schedule="cross")
        add(r=7, K=7, seed=3302, family="theta", variant="phase", schedule="cross")
        add(r=7, K=7, seed=3303, family="prior", source_r=6, schedule="cross")
        add(r=7, K=7, seed=3304, family="prior", source_r=5, schedule="cross")
        add(r=7, K=7, seed=3305, family="prior", source_r=7, schedule="cross")
        add(r=7, K=7, seed=3306, family="random", real=True, schedule="cross")
        # ---- d=6 calibration ----
        add(r=6, K=1, seed=3501, family="random", schedule="cross")
        add(r=6, K=1, seed=3502, family="random", schedule="cross")
        add(r=6, K=1, seed=3503, family="random", real=True, schedule="cross")
        add(r=6, K=1, seed=3504, family="dft", variant="structured", schedule="cross")
        add(r=6, K=1, seed=3505, family="theta", variant="phase", schedule="cross")
        add(r=6, K=1, seed=3506, family="prior", source_r=5, schedule="cross")
        for s in (2, 3, 6):
            add(r=6, K=s, seed=3600 + s, family="random", schedule="cross")
        add(r=6, K=6, seed=3701, family="dft", variant="random", schedule="cross")
        add(r=6, K=6, seed=3702, family="theta", variant="phase", schedule="cross")
        add(r=6, K=6, seed=3703, family="prior", source_r=5, schedule="cross")
        add(r=6, K=6, seed=3704, family="prior", source_r=6, schedule="cross")
        add(r=6, K=6, seed=3705, family="random", real=True, schedule="cross")

    # assign ids
    for j in jobs:
        fam = j["family"]
        parts = [f"r{j['r']}", f"K{j['K']}", "real" if j.get("real") else "cplx", fam]
        if fam == "prior":
            parts.append(f"from{j['source_r']}")
            if j.get("which") != "w05":
                parts.append(j["which"])
            parts.append(f"eps{j['eps']:g}")
        elif fam in ("dft", "weyl", "theta"):
            parts.append(str(j.get("variant")))
        if j.get("schedule", "cross") != "cross":
            parts.append(j["schedule"])
        parts.append(f"s{j['seed']}")
        j["id"] = "_".join(parts)
    return jobs


def make_seed(j):
    fam = j["family"]
    r, K, seed = j["r"], j["K"], j["seed"]
    if fam == "random":
        return S.random_seed(r, K, seed, real=j["real"], lam_kind=j["lam_kind"])
    if fam == "dft":
        return S.dft_seed(r, K, seed, real=j["real"], variant=j["variant"])
    if fam == "weyl":
        return S.weyl_seed(r, K, seed, fiducial=j["variant"])
    if fam == "theta":
        return S.theta_seed(r, K, seed, variant=j["variant"], mix=j["mix"])
    if fam == "prior":
        return S.embed_prior_seed(r, K, j["source_r"], which=j["which"],
                                  active_eps=j["eps"], seed=seed)
    raise ValueError(fam)


def run_job(j):
    t0 = time.time()
    Q, lam = make_seed(j)
    real = bool(j["real"])
    if real:
        Q = np.real(Q).astype(np.float64)
        lam = np.asarray(np.real(lam), dtype=np.float64)
    met0 = E.metrics_from_Q(Q, lam)
    best = {"cross": float(met0["cross_product_fro_max"]),
            "Fo": float(met0["Fo"]), "stage": "init",
            "Q": np.array(Q, copy=True), "lam": np.array(lam, copy=True)}

    def consider(Qc, lamc, stage):
        w2 = E.pair_norm_sq(Qc, lamc)
        cm = float(np.sqrt(max(float(w2.max()), 0.0)))
        if cm < best["cross"] - 1e-18 or stage == "init":
            if cm < best["cross"]:
                best.update(cross=cm, stage=stage, Q=np.array(Qc, copy=True),
                            lam=np.array(lamc, copy=True))

    schedule = j.get("schedule", "cross")
    stages = []
    if schedule == "cross":
        stages = [("cross", 200, 0.5), ("cross", 100, 0.1)]
    elif schedule == "fo_cross":
        stages = [("fo", 140, 0.5), ("cross", 160, 0.2)]
    elif schedule == "adam_cross":
        stages = [("adam_cross", 250, 0.0002)]
    else:
        raise ValueError(schedule)

    for st_name, steps, step0 in stages:
        if st_name in ("cross", "fo"):
            objective = (E.objective_grad_cross if st_name == "cross"
                         else E.objective_grad)

            def cb(it, Fo, Qc, lamc, st=st_name):
                if it % 25 == 0:
                    consider(Qc, lamc, f"{st}_cb{it}")

            res = E.riemannian_gd(Q, lam, steps=steps, step0=step0,
                                  real=real, objective=objective,
                                  callback=cb, callback_every=25)
            Q, lam = res["Q"], res["lam"]
            consider(Q, lam, f"{st_name}_end")
        elif st_name == "adam_cross":
            # Adam needs a reasonable lr relative to gradient scale; lam/Q
            # gradient magnitudes are imbalanced, so we run Adam on a
            # normalized version via a tiny lr and also track actual cross.
            res = E.adam_run(Q, lam, steps=steps, lr=step0, lr_final=step0 * 0.05,
                             real=real, objective=E.objective_grad_cross)
            Q, lam = res["Q"], res["lam"]
            # Adam can degrade the cross metric badly; compare to init only.
            consider(Q, lam, "adam_end")
    met = E.metrics_from_Q(best["Q"], best["lam"])
    # save compact Q,lam for best state
    RAWDIR.mkdir(parents=True, exist_ok=True)
    raw_path = RAWDIR / (j["id"] + ".npz")
    np.savez(raw_path, Q=best["Q"], lam=best["lam"])
    rec = {
        "id": j["id"], "r": j["r"], "K": j["K"], "real": bool(j["real"]),
        "family": j["family"], "seed": j["seed"], "variant": j.get("variant"),
        "source_r": j.get("source_r"), "which": j.get("which"),
        "eps": j.get("eps"), "mix": j.get("mix"), "schedule": schedule,
        "init_cross": float(met0["cross_product_fro_max"]),
        "init_Fo": float(met0["Fo"]),
        "best_cross": float(best["cross"]), "best_stage": best["stage"],
        "best_Fo": float(met["Fo"]),
        "residual_metric": float(met["residual_metric"]),
        "sum_residual": float(met["sum_residual"]),
        "cross_product_fro_max": float(met["cross_product_fro_max"]),
        "min_eig_beta": float(met["min_eig_beta"]),
        "min_eig_rho": float(met["min_eig_rho"]),
        "trace_rho": float(met["trace_rho"]),
        "lam": [float(x) for x in best["lam"]],
        "raw_array": str(raw_path),
        "elapsed_sec": float(time.time() - t0),
    }
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--phase", default="main")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--job", default=None)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()
    jobs = build_jobs(args.phase)
    if args.job:
        jobs = [j for j in jobs if j["id"] == args.job]
    if args.list:
        for k, j in enumerate(jobs):
            print(k, j["id"])
        print("total", len(jobs))
        return
    if args.job:
        sel = jobs
    else:
        sel = [j for k, j in enumerate(jobs) if k % args.workers == args.worker]
    if args.limit:
        sel = sel[:args.limit]
    LOGDIR.mkdir(parents=True, exist_ok=True)
    logpath = LOGDIR / f"{args.phase}_w{args.worker}.jsonl"
    print(f"worker {args.worker}/{args.workers}: {len(sel)} jobs -> {logpath}", flush=True)
    for j in sel:
        t = time.time()
        try:
            rec = run_job(j)
            status = "OK"
        except Exception as e:  # noqa
            rec = {"id": j["id"], "error": repr(e)}
            status = "ERR"
        with open(logpath, "a") as f:
            f.write(json.dumps(rec) + "\n")
        if status == "OK":
            print(f"[{args.worker}] {j['id']} init={rec['init_cross']:.3e} "
                  f"best={rec['best_cross']:.3e} Fo={rec['best_Fo']:.4g} "
                  f"min_eig={rec['min_eig_beta']:.1e} {rec['elapsed_sec']:.1f}s",
                  flush=True)
        else:
            print(f"[{args.worker}] {j['id']} ERROR {rec['error']}", flush=True)


if __name__ == "__main__":
    main()
