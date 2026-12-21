#!/usr/bin/env python3
"""Adam continuation / multi-start polish with actual cross-metric tracking."""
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
from search import OUT, LOGDIR, RAWDIR, load_records if False else None  # noqa

OUT = HERE.parent / "outputs"
LOGDIR = OUT / "logs"
RAWDIR = OUT / "raw_arrays"


def main_records():
    d = {}
    for p in sorted(LOGDIR.glob("main_w*.jsonl")):
        with open(p) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                r = json.loads(line)
                if "residual_metric" in r:
                    d[r["id"]] = r
    return d


def build_jobs():
    jobs = []

    def cont(base, tag, stages, r=None, K=None, real=None):
        jobs.append({"kind": "continue", "base": base, "tag": tag,
                     "stages": stages, "r": r, "K": K, "real": real})

    def fresh(tag, r, K, seed, real, family, stages, variant="random"):
        jobs.append({"kind": "fresh", "tag": tag, "r": r, "K": K, "seed": seed,
                     "real": real, "family": family, "variant": variant,
                     "stages": stages})

    # --- continue best r=8 K=8 state with several learning-rate schedules ---
    cont("r8_K8_cplx_random_adam_cross_s1081", "lr2e4_600",
         [(2e-4, 600, 2e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_random_adam_cross_s1081", "lr4e4_600",
         [(4e-4, 600, 4e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_random_adam_cross_s1081", "lr2e4_500_lr1e4_500",
         [(2e-4, 500, 2e-5), (1e-4, 500, 1e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_random_s1080", "lr2e4_500_lr1e4_400",
         [(2e-4, 500, 2e-5), (1e-4, 400, 1e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_dft_random_s1180", "lr2e4_600",
         [(2e-4, 600, 2e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_prior_from5_eps0.01_s1280", "lr2e4_500",
         [(2e-4, 500, 2e-5)], r=8, K=8, real=False)
    cont("r8_K8_cplx_prior_from4_eps0.01_s1680", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=8, real=False)
    cont("r8_K8_real_random_s2008", "lr2e4_500",
         [(2e-4, 500, 2e-5)], r=8, K=8, real=True)
    # --- block factor ranks K=2..7 ---
    cont("r8_K7_cplx_dft_structured_s1170", "lr2e4_500",
         [(2e-4, 500, 2e-5)], r=8, K=7, real=False)
    cont("r8_K7_cplx_random_s1070", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=7, real=False)
    cont("r8_K6_cplx_random_s1160", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=6, real=False)
    cont("r8_K5_cplx_dft_structured_s1150", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=5, real=False)
    cont("r8_K4_cplx_random_s1140", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=4, real=False)
    cont("r8_K3_cplx_dft_structured_s1130", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=3, real=False)
    cont("r8_K2_cplx_dft_random_s1120", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=2, real=False)
    # --- rank-one projective frames ---
    cont("r8_K1_cplx_weyl_random_s401", "lr1e4_400",
         [(1e-4, 400, 1e-5)], r=8, K=1, real=False)
    cont("r8_K1_cplx_dft_structured_s301", "lr1e4_400",
         [(1e-4, 400, 1e-5)], r=8, K=1, real=False)
    cont("r8_K1_real_random_s2001", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=8, K=1, real=True)
    # --- calibration d=7, d=6 ---
    cont("r7_K7_cplx_prior_from5_eps0.01_s3304", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=7, K=7, real=False)
    cont("r7_K4_cplx_random_s3204", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=7, K=4, real=False)
    cont("r7_K1_cplx_dft_structured_s3104", "lr1e4_400",
         [(1e-4, 400, 1e-5)], r=7, K=1, real=False)
    cont("r6_K6_cplx_prior_from5_eps0.01_s3703", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=6, K=6, real=False)
    cont("r6_K3_cplx_random_s3603", "lr2e4_400",
         [(2e-4, 400, 2e-5)], r=6, K=3, real=False)
    cont("r6_K1_cplx_dft_structured_s3504", "lr1e4_400",
         [(1e-4, 400, 1e-5)], r=6, K=1, real=False)
    # --- fresh random Adam multi-starts at r=8 K=8 (complex/real) and K=7 ---
    for j, sd in enumerate((3000, 3001, 3002, 3003, 3004, 3005)):
        fresh(f"fresh_K8_s{sd}", 8, 8, sd, False, "random",
              [(2e-4, 600, 1e-5)])
    fresh("fresh_K8_real_s3100", 8, 8, 3100, True, "random", [(2e-4, 600, 1e-5)])
    for sd in (3010, 3011):
        fresh(f"fresh_K7_s{sd}", 8, 7, sd, False, "random", [(2e-4, 600, 1e-5)])
    fresh("fresh_K8_dft_s3200", 8, 8, 3200, False, "dft",
          [(2e-4, 600, 1e-5)], variant="random")
    return jobs


def run_job(j, mrecs):
    t0 = time.time()
    stages = j["stages"]
    if j["kind"] == "continue":
        base = j["base"]
        rec0 = mrecs[base]
        r, K, real = rec0["r"], rec0["K"], bool(rec0["real"])
        with np.load(RAWDIR / (base + ".npz")) as z:
            Q = np.asarray(z["Q"], dtype=np.complex128)
            lam = np.asarray(z["lam"], dtype=np.float64)
        if real:
            Q = np.real(Q).astype(np.float64)
        family = rec0.get("family", "continued")
        variant = rec0.get("variant")
        seed = rec0.get("seed")
        source_r = rec0.get("source_r")
        which = rec0.get("which")
        eps = rec0.get("eps")
        base_tag = base
    else:
        r, K, real = j["r"], j["K"], bool(j["real"])
        family, variant, seed = j["family"], j.get("variant"), j["seed"]
        Q, lam = S.random_seed(r, K, seed, real=real, lam_kind="uniform") \
            if family == "random" else S.dft_seed(r, K, seed, real=real, variant=variant)
        if real:
            Q = np.real(Q).astype(np.float64)
            lam = np.asarray(np.real(lam), dtype=np.float64)
        source_r = which = eps = None
        base_tag = "fresh"

    met0 = E.metrics_from_Q(Q, lam)
    w2_0 = E.pair_norm_sq(Q, lam)
    best = [float(np.sqrt(max(float(w2_0.max()), 0.0))), Q.copy(), lam.copy(), "init", float(met0["Fo"])]

    def consider(Qc, lamc, stage, Fo_val):
        w2 = E.pair_norm_sq(Qc, lamc)
        cm = float(np.sqrt(max(float(w2.max()), 0.0)))
        if cm < best[0] - 1e-18:
            best[0] = cm
            best[1] = Qc.copy()
            best[2] = lamc.copy()
            best[3] = stage
            best[4] = float(Fo_val)

    for si, (lr, steps, lr_final) in enumerate(stages):
        def cb(t, Fo, Qc, lamc, si=si):
            if t % 25 == 0 or t == steps:
                consider(Qc, lamc, f"stage{si}_t{t}", Fo)
        res = E.adam_run(Q, lam, steps=steps, lr=lr, lr_final=lr_final,
                         real=real, objective=E.objective_grad_cross,
                         callback=cb, callback_every=25)
        Q, lam = res["Q"], res["lam"]
        consider(Q, lam, f"stage{si}_end", res["final_Fo"])
    met = E.metrics_from_Q(best[1], best[2])
    RAWDIR.mkdir(parents=True, exist_ok=True)
    if j["kind"] == "continue":
        job_id = f"p_{j['base']}_{j['tag']}"
    else:
        job_id = f"p_{j['tag']}"
    raw_path = RAWDIR / (job_id + ".npz")
    np.savez(raw_path, Q=best[1], lam=best[2])
    rec = {
        "id": job_id, "r": r, "K": K, "real": real, "family": family,
        "seed": seed, "variant": variant, "source_r": source_r,
        "which": which, "eps": eps, "schedule": "adam_polish",
        "stages": stages, "base_id": base_tag,
        "init_cross": float(met0["cross_product_fro_max"]),
        "init_Fo": float(met0["Fo"]),
        "best_cross": float(best[0]), "best_stage": best[3],
        "best_Fo": float(met["Fo"]),
        "residual_metric": float(met["residual_metric"]),
        "sum_residual": float(met["sum_residual"]),
        "cross_product_fro_max": float(met["cross_product_fro_max"]),
        "min_eig_beta": float(met["min_eig_beta"]),
        "min_eig_rho": float(met["min_eig_rho"]),
        "trace_rho": float(met["trace_rho"]),
        "lam": [float(x) for x in best[2]],
        "raw_array": str(raw_path),
        "elapsed_sec": float(time.time() - t0),
    }
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    jobs = build_jobs()
    if args.list:
        for k, j in enumerate(jobs):
            print(k, j)
        print("total", len(jobs))
        return
    mrecs = main_records()
    sel = [j for k, j in enumerate(jobs) if k % args.workers == args.worker]
    logpath = LOGDIR / f"polish_w{args.worker}.jsonl"
    print(f"polish worker {args.worker}/{args.workers}: {len(sel)} jobs", flush=True)
    for j in sel:
        try:
            rec = run_job(j, mrecs)
            status = "OK"
        except Exception as e:  # noqa
            rec = {"id": f"p_{j.get('base', j.get('tag'))}_{j.get('tag','')}",
                   "error": repr(e)}
            status = "ERR"
        with open(logpath, "a") as f:
            f.write(json.dumps(rec) + "\n")
        if status == "OK":
            print(f"[{args.worker}] {rec['id']} {rec['init_cross']:.3e} -> "
                  f"{rec['best_cross']:.3e} Fo={rec['best_Fo']:.4g} "
                  f"{rec['elapsed_sec']:.1f}s", flush=True)
        else:
            print(f"[{args.worker}] {rec['id']} ERROR {rec['error']}", flush=True)


if __name__ == "__main__":
    main()
