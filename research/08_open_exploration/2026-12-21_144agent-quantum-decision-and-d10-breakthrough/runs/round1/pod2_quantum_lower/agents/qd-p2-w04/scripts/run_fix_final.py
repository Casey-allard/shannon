#!/usr/bin/env python3
"""Re-run low-rank and frame AP/DR/AP-z experiments after fixing the complex
transpose in apdr_lib.fast_cross, and update outputs/final_results.json.

Only fast_cross/fast_cross_all/fast_cross_full changed (transpose of beta_j^2
in the trace identity); the GNS Gc / lead seeds were real so their results are
unchanged.  Low-rank W05/W08 seeds and frame inputs have non-zero imaginary
parts, so their histories and best-iteration selection are recomputed here.
"""
from __future__ import annotations

import json
import os
import sys
import time

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
LOGS = os.path.join(OUT, "logs")
sys.path.insert(0, HERE)
import apdr_lib as L  # noqa: E402
import run_final as RF  # noqa: E402
import c7sq  # noqa: E402


def main():
    with open(os.path.join(OUT, "final_results.json")) as fh:
        results = json.load(fh)
    seeds = RF.build_seeds()
    log_path = os.path.join(LOGS, "run_fix_final.log")
    lf = open(log_path, "w")

    def log(msg):
        print(msg, flush=True)
        lf.write(msg + "\n")
        lf.flush()

    t0 = time.time()
    # ---- low-rank rerun ----
    log("== low-rank rerun with fixed fast_cross ==")
    for rnk in range(3, 13):
        seedname = "low_r%d" % rnk
        rho0, B0 = RF.load_rho_betas(seeds[seedname]["path"])
        base = results["seeds"][seedname]["verify"]["residual_metric"]
        for tag, kind, kw in (
                ("ap_z_eta10", "ap", dict(steps=8, eta=1.0, ztop=1)),
                ("ap_z_eta05", "ap", dict(steps=8, eta=0.5, ztop=1)),
                ("dr_z_lam07", "dr", dict(steps=8, eta=1.0, ztop=1, lam=0.7))):
            key = seedname + "_" + tag
            if kind == "ap":
                hist, best = RF.run_ap_z(key, B0, log=lambda m: None, **kw)
            else:
                hist, best = RF.run_dr_z(key, B0, log=lambda m: None, **kw)
            results["methods"][key] = {"seed": seedname, "params": kw, "baseline": base,
                                       "history": hist,
                                       "best_metric": None if best is None else best["metric"]}
            if best is not None:
                ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
                L.save_arrays(ap, best["rho"], best["B"])
                v = c7sq.verify_ensemble(best["rho"], best["B"])
                results["methods"][key]["best_verify"] = v
                results["methods"][key]["best_iteration"] = best["it"]
                results["arrays"][key] = {"path": ap, "verify": {k: v[k] for k in (
                    "residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
                log("  %-24s r=%2d seed=%.4e best=%.4e mineig_beta=%+.2e it=%d %s" % (
                    key, rnk, base, v["residual_metric"], v["min_eig_beta"], best["it"],
                    "IMPROVED" if v["residual_metric"] < base else "worse"))
            else:
                log("  %-24s r=%2d seed=%.4e best=None" % (key, rnk, base))

    # ---- frame rerun ----
    log("== frame rerun with fixed fast_cross ==")
    R1 = RF.R1
    frame_inputs = {}
    for rnk in (5, 12):
        z = np.load(os.path.join(R1, "lq-p4l-w01/outputs/best_frames/r%02d_best.npz" % rnk))
        frame_inputs["W01_r%d" % rnk] = z["W"].astype(np.complex128)
    for seedname in ("gc_r16", "gc_r25"):
        z = np.load(seeds[seedname]["path"])
        frame_inputs["top1_" + seedname] = L.frame_initial_from_psd(z["betas"], top=1)
    rng = np.random.default_rng(20261221)
    frame_inputs["random_r12"] = rng.normal(size=(11, 49, 12)) + 1j * rng.normal(size=(11, 49, 12))
    frame_inputs["random_r16"] = rng.normal(size=(11, 49, 16)) + 1j * rng.normal(size=(11, 49, 16))
    frame_baselines = {}
    for fname, W0 in frame_inputs.items():
        rho, betas = c7sq.frame_to_betas(W0)
        tr = float(np.trace(rho).real)
        v = c7sq.verify_ensemble(L.herm(rho / tr), L.herm(betas / tr))
        frame_baselines[fname] = {k: v[k] for k in ("residual_metric", "cross_product_fro_max",
                                                     "sum_residual", "min_eig_beta")}
        log("  frame baseline %-16s metric=%.4e mineig_beta=%+.2e" % (
            fname, v["residual_metric"], v["min_eig_beta"]))
    results["frame_baselines"] = frame_baselines
    for fname, W0 in frame_inputs.items():
        S = W0.shape[-1]
        steps = 10 if S <= 12 else 8
        key = "frame_" + fname
        hist, best = RF.run_frame_ap(key, W0, steps=steps, eta=1.0, log=lambda m: None)
        results["methods"][key] = {"frame_input": fname, "r": int(S), "params": {"steps": steps, "eta": 1.0},
                                   "history": hist, "best_metric": None if best is None else best["metric"]}
        if best is not None:
            ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
            L.save_arrays(ap, best["rho"], best["B"])
            v = c7sq.verify_ensemble(best["rho"], best["B"])
            results["methods"][key]["best_verify"] = v
            results["methods"][key]["best_iteration"] = best["it"]
            results["arrays"][key] = {"path": ap, "verify": {k: v[k] for k in (
                "residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
            log("  %-24s r=%2d frame_base=%.4e best=%.4e mineig_beta=%+.2e it=%d" % (
                key, S, frame_baselines[fname]["residual_metric"], v["residual_metric"],
                v["min_eig_beta"], best["it"]))
        else:
            log("  %-24s r=%2d best=None" % (key, S))

    # ---- re-verify every saved final array with c7sq.verify_ensemble ----
    log("== re-verify all saved final arrays ==")
    verified = {}
    for fn in sorted(os.listdir(ARRAYS)):
        if not fn.endswith(".npz"):
            continue
        z = np.load(os.path.join(ARRAYS, fn))
        if "rho" not in z.files or "betas" not in z.files:
            verified[fn] = {"error": "missing rho/betas"}
            continue
        rho = z["rho"]
        B = z["betas"]
        if rho.ndim != 2 or B.ndim != 4:
            verified[fn] = {"error": "bad shapes", "rho_shape": list(rho.shape), "betas_shape": list(B.shape)}
            continue
        v = c7sq.verify_ensemble(rho, B)
        verified[fn] = {
            "r": int(B.shape[-1]),
            "residual_metric": v["residual_metric"],
            "cross_product_fro_max": v["cross_product_fro_max"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"],
            "min_eig_rho": v["min_eig_rho"],
            "hermiticity_beta_max": v["hermiticity_beta_max"],
            "feasible_numeric_1e-12": v["feasible_numeric_1e-12"],
            "sha256_rho": c7sq.hash_array(rho)["sha256"],
            "sha256_betas": c7sq.hash_array(B)["sha256"],
        }
        log("  %-42s r=%2d metric=%.4e mineig_beta=%+.2e" % (
            fn, v["r"], v["residual_metric"], v["min_eig_beta"]))
    with open(os.path.join(OUT, "verified_final_arrays.json"), "w") as fh:
        json.dump(verified, fh, indent=2)
    results["elapsed_fix_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "final_results.json"), "w") as fh:
        json.dump(results, fh, indent=2)
    log("done in %.1fs" % (time.time() - t0))
    lf.close()


if __name__ == "__main__":
    main()
