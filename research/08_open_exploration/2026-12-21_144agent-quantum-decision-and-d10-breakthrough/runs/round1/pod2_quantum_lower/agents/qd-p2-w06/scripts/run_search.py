#!/usr/bin/env python3
"""Multi-start driver for the d=7 (and d=5,6 calibration) rank-one frame search.

Run from the agent directory:
    CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        scripts/run_search.py --phase core7c
"""
from __future__ import annotations

import os
import sys
import json
import time
import argparse
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import numpy as np
import frame_engine as fe
import seeds


def build_seed(spec):
    typ = spec["type"]
    if typ == "random":
        return seeds.seed_random(spec.get("r", 7), spec.get("real", False),
                                 seed=spec.get("seed", 0),
                                 lam_mode=spec.get("lam_mode", "uniform"),
                                 cond=spec.get("cond"))
    if typ == "coloring":
        return seeds.seed_coloring(spec.get("r", 7), spec.get("real", False),
                                   mode=spec.get("mode", "shift"),
                                   seed=spec.get("seed", 0))
    if typ == "weyl":
        return seeds.seed_weyl(spec.get("r", 7), spec.get("real", False),
                               mode=spec.get("mode", "basis"),
                               seed=spec.get("seed", 0))
    if typ == "dft":
        return seeds.seed_dft(spec.get("r", 7), spec.get("real", False),
                              mode=spec.get("mode", "linear_phase"),
                              seed=spec.get("seed", 0))
    if typ == "eig_M":
        return seeds.seed_eig_M(spec.get("r", 7), spec.get("real", False),
                                mode=spec.get("mode", "top7_phase"),
                                seed=spec.get("seed", 0))
    if typ == "pad_prior":
        return seeds.seed_pad_prior(spec.get("rvar", 7),
                                    spec.get("r_target", 7),
                                    spec.get("real", False),
                                    pad_lam=spec.get("pad_lam", 1e-3),
                                    seed=spec.get("seed", 0))
    if typ == "povm":
        return seeds.seed_from_general_povm(spec["file"],
                                            r_target=spec.get("r_target", 7),
                                            real=spec.get("real", None),
                                            pad_lam=spec.get("pad_lam", 5e-3),
                                            seed=spec.get("seed", 0))
    raise ValueError("unknown seed type " + typ)


def worker(job):
    try:
        t0 = time.time()
        Q0, lam0 = build_seed(job["seed_spec"])
        r = int(job["r"])
        real = bool(job.get("real", False))
        W0 = Q0 * lam0[None, None, :]
        Fo0 = fe.c7sq.rank_one_objective(W0)
        cur_Q, cur_lam = Q0, lam0
        best_rec = None
        best_data = None
        stages = job.get("stages", [dict(maxiter=job.get("maxiter", 400))])
        for st in stages:
            rec, data = fe.run_lbfgs(
                cur_Q, cur_lam, r, real=real,
                maxiter=int(st.get("maxiter", 400)),
                maxfun=st.get("maxfun"),
                ftol=float(st.get("ftol", 1e-15)),
                gtol=float(st.get("gtol", 1e-10)),
                maxcor=int(st.get("maxcor", 30)),
                maxls=int(st.get("maxls", 40)))
            if best_rec is None or rec["Fo_fn"] < best_rec["Fo_fn"]:
                best_rec = rec
                best_data = data
            cur_Q, cur_lam = data["Q"], data["lam"]
        out = {
            "name": job["name"],
            "group": job["group"],
            "seed_spec": job["seed_spec"],
            "Fo0": float(Fo0),
            "rec": best_rec,
            "Q": best_data["Q"].astype(np.complex128 if not real else np.float64),
            "lam": best_data["lam"],
            "total_seconds": float(time.time() - t0),
        }
        return out
    except Exception as e:
        return {"name": job["name"], "group": job.get("group"),
                "error": repr(e), "traceback": traceback.format_exc()}


# ---------------------------------------------------------------------------
# job lists
# ---------------------------------------------------------------------------

def jobs_core7c():
    J = []
    def add(name, seed_spec, stages=None, r=7, real=False):
        J.append(dict(name=name, group=("d7_complex" if r == 7 else "d%d_complex" % r),
                      r=r, real=real, seed_spec=seed_spec,
                      stages=stages or [
                          dict(maxiter=500, ftol=1e-15, gtol=1e-10, maxcor=30, maxls=40),
                          dict(maxiter=500, ftol=1e-16, gtol=1e-12, maxcor=50, maxls=60),
                      ]))
    # warm starts from prior rank-one frames (padded)
    add("d7c_pad_prior7", dict(type="pad_prior", rvar=7, r_target=7, seed=0),
        stages=[dict(maxiter=1500, ftol=1e-16, gtol=1e-13, maxcor=50, maxls=80)])
    for s in range(4):
        add("d7c_pad_prior5_s%d" % s,
            dict(type="pad_prior", rvar=5, r_target=7, seed=s, pad_lam=1e-2))
    for s in range(2):
        add("d7c_pad_prior3_s%d" % s,
            dict(type="pad_prior", rvar=3, r_target=7, seed=s, pad_lam=1e-2))
    # random complex starts
    for s in range(20):
        lm = "uniform" if s % 3 else "random"
        add("d7c_rand_s%d" % s,
            dict(type="random", r=7, real=False, seed=100 + s, lam_mode=lm))
    for s, cond in [(0, 5), (1, 6), (2, 4)]:
        add("d7c_rand_rank%d" % cond,
            dict(type="random", r=7, real=False, seed=300 + s,
                 lam_mode="rank_k", cond=cond))
    # structured: colouring / clock-shift
    for s, mode in enumerate(["shift", "random_perm", "shift_phase",
                              "random_phase", "shift_phase", "random_perm"]):
        add("d7c_color_%s_s%d" % (mode, s),
            dict(type="coloring", r=7, real=False, mode=mode, seed=400 + s))
    for s, mode in enumerate(["basis", "random", "mixed", "random"]):
        add("d7c_weyl_%s_s%d" % (mode, s),
            dict(type="weyl", r=7, real=False, mode=mode, seed=500 + s))
    for s, mode in enumerate(["linear_phase", "random_phase", "none"]):
        add("d7c_dft_%s_s%d" % (mode, s),
            dict(type="dft", r=7, real=False, mode=mode, seed=600 + s))
    for s, mode in enumerate(["top7_phase", "top7_unitary", "bottom7_phase",
                              "bottom7_unitary", "middle7_dft",
                              "spread7_phase", "random7_unitary"]):
        add("d7c_eig_%s" % mode,
            dict(type="eig_M", r=7, real=False, mode=mode, seed=700 + s))
    # leading-eigenvector compression of prior general POVM arrays
    for nm, fn in [("r5real", "r2_best_5_real_povm5_real.npz"),
                   ("r3cplx", "r2_best_3_cplx_povm3_cplx.npz"),
                   ("r5cplx", "r2_best_5_cplx_povm5_cplx.npz"),
                   ("r7cplx", "r2_best_7_cplx_r7_w11_r7_K7_warm_seed20269421.npz")]:
        add("d7c_povmcomp_%s" % nm,
            dict(type="povm", file=os.path.join(seeds.R2_W05, fn),
                 r_target=7, real=None, seed=0))
    return J


def jobs_core7r():
    J = []
    def add(name, seed_spec, stages=None):
        J.append(dict(name=name, group="d7_real", r=7, real=True,
                      seed_spec=seed_spec,
                      stages=stages or [
                          dict(maxiter=500, ftol=1e-15, gtol=1e-10, maxcor=30, maxls=40),
                          dict(maxiter=500, ftol=1e-16, gtol=1e-12, maxcor=50, maxls=60)]))
    add("d7r_pad_prior7", dict(type="pad_prior", rvar=7, r_target=7, real=True, seed=0),
        stages=[dict(maxiter=1500, ftol=1e-16, gtol=1e-13, maxcor=50, maxls=80)])
    for s in range(3):
        add("d7r_pad_prior5_s%d" % s,
            dict(type="pad_prior", rvar=5, r_target=7, real=True, seed=s))
    for s in range(2):
        add("d7r_pad_prior3_s%d" % s,
            dict(type="pad_prior", rvar=3, r_target=7, real=True, seed=s))
    for s in range(12):
        lm = "uniform" if s % 3 else "random"
        add("d7r_rand_s%d" % s,
            dict(type="random", r=7, real=True, seed=800 + s, lam_mode=lm))
    for s, mode in enumerate(["shift", "random_perm", "random_perm_sign",
                              "random_perm_sign", "shift", "random_perm"]):
        add("d7r_color_%s_s%d" % (mode, s),
            dict(type="coloring", r=7, real=True, mode=mode, seed=900 + s))
    for s, mode in enumerate(["top7_phase", "bottom7_phase", "middle7_phase",
                              "spread7_phase", "random7_phase"]):
        add("d7r_eig_%s" % mode,
            dict(type="eig_M", r=7, real=True, mode=mode, seed=1000 + s))
    for s, mode in enumerate(["linear_phase", "none"]):
        add("d7r_dft_%s" % mode,
            dict(type="dft", r=7, real=True, mode=mode, seed=1100 + s))
    for nm, fn in [("r5real", "r2_best_5_real_povm5_real.npz"),
                   ("r3real", "r2_best_3_real_povm3_real.npz")]:
        add("d7r_povmcomp_%s" % nm,
            dict(type="povm", file=os.path.join(seeds.R2_W05, fn),
                 r_target=7, real=True, seed=0))
    return J


def jobs_cal56():
    J = []
    def add(name, r, real, seed_spec, stages=None):
        J.append(dict(name=name,
                      group=("d%d_%s" % (r, "real" if real else "complex")),
                      r=r, real=real, seed_spec=seed_spec,
                      stages=stages or [
                          dict(maxiter=500, ftol=1e-15, gtol=1e-10, maxcor=30, maxls=40),
                          dict(maxiter=400, ftol=1e-16, gtol=1e-12, maxcor=50, maxls=60)]))
    for r in (5, 6):
        add("d%dc_pad_prior%d" % (r, r), r, False,
            dict(type="pad_prior", rvar=r, r_target=r, real=False, seed=0),
            stages=[dict(maxiter=1200, ftol=1e-16, gtol=1e-13, maxcor=50, maxls=80)])
        add("d%dc_pad_prior5" % r if r != 5 else "d5c_pad_prior5_b", r, False,
            dict(type="pad_prior", rvar=5, r_target=r, real=False, seed=1, pad_lam=1e-2))
        add("d%dc_pad_prior3" % r, r, False,
            dict(type="pad_prior", rvar=3, r_target=r, real=False, seed=2, pad_lam=1e-2))
        for s in range(8):
            add("d%dc_rand_s%d" % (r, s), r, False,
                dict(type="random", r=r, real=False, seed=2000 + 100 * r + s,
                     lam_mode=("uniform" if s % 2 else "random")))
        for s, mode in enumerate(["shift", "random_perm", "shift_phase", "random_phase"]):
            add("d%dc_color_%s_s%d" % (r, mode, s), r, False,
                dict(type="coloring", r=r, real=False, mode=mode, seed=3000 + s))
        for s, mode in enumerate(["top_t7_phase", "bottom_t7_phase", "spread_t7_phase"]):
            add("d%dc_eig_%s" % (r, mode), r, False,
                dict(type="eig_M", r=r, real=False,
                     mode=mode.replace("_t7", ""), seed=3500 + s))
        # real calibration
        add("d%dr_pad_prior%d" % (r, r), r, True,
            dict(type="pad_prior", rvar=r, r_target=r, real=True, seed=0))
        for s in range(6):
            add("d%dr_rand_s%d" % (r, s), r, True,
                dict(type="random", r=r, real=True, seed=4000 + 100 * r + s,
                     lam_mode="uniform"))
        for s, mode in enumerate(["shift", "random_perm_sign"]):
            add("d%dr_color_%s_s%d" % (r, mode, s), r, True,
                dict(type="coloring", r=r, real=True, mode=mode, seed=4500 + s))
    # r5/r6 povm compression seeds
    add("d5c_povmcomp_r5c", 5, False,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_cplx_povm5_cplx.npz"), r_target=5, real=False, seed=0))
    add("d5r_povmcomp_r5r", 5, True,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_real_povm5_real.npz"), r_target=5, real=True, seed=0))
    add("d6c_povmcomp_r5r", 6, False,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_real_povm5_real.npz"), r_target=6, real=False, seed=0))
    return J


PHASES = {
    "core7c": jobs_core7c,
    "core7r": jobs_core7r,
    "cal56": jobs_cal56,
    "cal56quick": None,
}


def jobs_cal56quick():
    """Compact d=5,6 calibration batch (complex + real)."""
    J = []

    def add(name, r, real, seed_spec, stages=None):
        J.append(dict(name=name,
                      group=("d%d_%s" % (r, "real" if real else "complex")),
                      r=r, real=real, seed_spec=seed_spec,
                      stages=stages or [
                          dict(maxiter=400, ftol=1e-15, gtol=1e-10, maxcor=30, maxls=40),
                          dict(maxiter=250, ftol=1e-16, gtol=1e-12, maxcor=50, maxls=60)]))
    for r in (5, 6):
        add("q_d%dc_pad_prior%d" % (r, r), r, False,
            dict(type="pad_prior", rvar=r, r_target=r, real=False, seed=0),
            stages=[dict(maxiter=900, ftol=1e-16, gtol=1e-13, maxcor=50, maxls=80)])
        if r == 6:
            add("q_d6c_pad_prior5", r, False,
                dict(type="pad_prior", rvar=5, r_target=6, real=False, seed=1, pad_lam=1e-2))
        for s in range(2):
            add("q_d%dc_rand_s%d" % (r, s), r, False,
                dict(type="random", r=r, real=False, seed=6100 + 10 * r + s,
                     lam_mode=("uniform" if s == 0 else "random")))
        add("q_d%dc_color_shift_phase" % r, r, False,
            dict(type="coloring", r=r, real=False, mode="shift_phase", seed=6200 + r))
        add("q_d%dc_eig_top_phase" % r, r, False,
            dict(type="eig_M", r=r, real=False, mode="top_t7_phase", seed=6300 + r))
        add("q_d%dr_pad_prior%d" % (r, r), r, True,
            dict(type="pad_prior", rvar=r, r_target=r, real=True, seed=0),
            stages=[dict(maxiter=900, ftol=1e-16, gtol=1e-13, maxcor=50, maxls=80)])
        add("q_d%dr_rand_s0" % r, r, True,
            dict(type="random", r=r, real=True, seed=6400 + r, lam_mode="uniform"))
        add("q_d%dr_color_shift" % r, r, True,
            dict(type="coloring", r=r, real=True, mode="shift", seed=6500 + r))
    add("q_d5c_povmcomp_r5c", 5, False,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_cplx_povm5_cplx.npz"), r_target=5, real=False, seed=0))
    add("q_d5r_povmcomp_r5r", 5, True,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_real_povm5_real.npz"), r_target=5, real=True, seed=0))
    add("q_d6c_povmcomp_r5r", 6, False,
        dict(type="povm", file=os.path.join(seeds.R2_W05,
             "r2_best_5_real_povm5_real.npz"), r_target=6, real=False, seed=0))
    return J


PHASES["cal56quick"] = jobs_cal56quick


def jobs_realfix():
    """The four real-mode jobs that crashed on rank-deficient seed polar."""
    keep = {"d7r_dft_linear_phase", "d7r_dft_none",
            "d7r_povmcomp_r5real", "d7r_povmcomp_r3real"}
    return [j for j in jobs_core7r() if j["name"] in keep]


PHASES["realfix"] = jobs_realfix


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()
    jobs = PHASES[args.phase]()
    if args.limit:
        jobs = jobs[:args.limit]
    tag = args.tag or args.phase
    outdir = os.path.join(AGENT, "outputs")
    rundir = os.path.join(outdir, "runs")
    arrdir = os.path.join(rundir, "arrays")
    os.makedirs(arrdir, exist_ok=True)
    for j in jobs:
        j["tag"] = tag
    with open(os.path.join(rundir, "plan_%s.json" % tag), "w") as f:
        json.dump(jobs, f, indent=2)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    records_path = os.path.join(rundir, "records_%s.jsonl" % tag)
    t_all = time.time()
    n_done = 0
    print("[%s] %d jobs, %d workers" % (tag, len(jobs), args.workers), flush=True)
    with ctx.Pool(processes=args.workers) as pool, open(records_path, "w") as rf:
        for out in pool.imap_unordered(worker, jobs):
            n_done += 1
            if "error" in out:
                rf.write(json.dumps({"name": out["name"], "group": out["group"],
                                     "error": out["error"],
                                     "traceback": out["traceback"]}) + "\n")
                rf.flush()
                print("[%d/%d] ERROR %s: %s" % (n_done, len(jobs), out["name"],
                                                out["error"]), flush=True)
                continue
            Q = out.pop("Q")
            lam = out.pop("lam")
            np.savez_compressed(os.path.join(arrdir, out["name"] + ".npz"),
                                Q=Q, lam=lam)
            rec = out["rec"]
            rec["name"] = out["name"]
            rec["group"] = out["group"]
            rec["Fo0"] = out["Fo0"]
            rec["seed_spec"] = out["seed_spec"]
            rec["total_seconds"] = out["total_seconds"]
            rf.write(json.dumps(rec) + "\n")
            rf.flush()
            v = rec["verify"]
            print("[%d/%d] %-32s Fo0=%.4g Fo=%.6g resid=%.3e cross=%.3e nit=%d sec=%.1f"
                  % (n_done, len(jobs), out["name"], out["Fo0"], rec["Fo_fn"],
                     v["residual_metric"], v["cross_product_fro_max"],
                     rec["nit"], rec["total_seconds"]), flush=True)
    print("[%s] done in %.1f s" % (tag, time.time() - t_all), flush=True)


if __name__ == "__main__":
    main()
