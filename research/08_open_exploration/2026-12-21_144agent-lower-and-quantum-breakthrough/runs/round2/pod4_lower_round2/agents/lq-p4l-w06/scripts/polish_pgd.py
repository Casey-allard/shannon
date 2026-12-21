#!/usr/bin/env python3
"""Round-2 W06: polish GNS rank d^2 near-candidates (d=4,5,6) with projected
gradient on general PSD beta ensembles with moving common rho.

At each outer step:
  X = betas - alpha * grad_F(betas)
  (X, rho) = proj_free(X, proj_iters)   # PSD + equal-sum + PSD trace-1 rho
  line search on alpha to decrease F.
Starting point: normalized GNS extraction from gns_extract.py
(rho=H0/TrH0, betas=G/TrH0); for d=5,6 a feasibility projection first clips the
tiny negative eigenvalues.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import r2lib as L
import polish_ops as O


def run_d(d, steps, alpha0, proj_iters, seed, log_every=1, alpha_max=1e7):
    c7sq = L.c7sq
    z = np.load(L.ARRAYS / f"gns_norm_d{d}.npz")
    rho0 = z["rho"]
    b0 = z["betas"]
    # initial feasibility projection to a clean PSD equal-sum trace-1 state
    t0 = time.time()
    b, rho = O.proj_free(b0.copy(), iters=10)
    init_diag = O.diagnostics(b, rho)
    F, mc, G = O.obj_grad(b)
    rec = {
        "d": int(d), "r": int(rho.shape[0]), "steps_requested": steps,
        "alpha0_requested": alpha0, "proj_iters": proj_iters,
        "seed": seed,
        "initial_projected": {"F": float(F), "cross_fro_max": float(mc), **init_diag},
        "initial_projection_seconds": round(time.time() - t0, 2),
        "history": [],
    }
    best = {"mc": mc, "F": F, "b": b.copy(), "rho": rho.copy(), "step": 0,
            "diag": init_diag}
    alpha = float(alpha0)
    tstart = time.time()
    for step in range(1, steps + 1):
        F, mc, G = O.obj_grad(b)
        accepted = False
        trial_alpha = alpha
        for ls in range(14):
            X = b - trial_alpha * G
            try:
                Y, rhop = O.proj_free(X, iters=proj_iters)
            except ValueError:
                trial_alpha *= 0.3
                continue
            Fnew, mcnew = O.obj_grad(Y, want_grad=False)
            if Fnew < F - max(1e-18, 1e-12 * abs(F)):
                accepted = True
                break
            trial_alpha *= 0.35
        if not accepted:
            rec["stopped"] = "line_search_failed"
            rec["stop_step"] = step
            break
        # accept
        b, rho = Y, rhop
        F, mc = Fnew, mcnew
        alpha = min(alpha_max, trial_alpha * 1.6)
        dg = O.diagnostics(b, rho)
        if mc < best["mc"] or (mc == best["mc"] and F < best["F"]):
            best = {"mc": mc, "F": F, "b": b.copy(), "rho": rho.copy(),
                    "step": step, "diag": dg}
        if step % log_every == 0 or step == steps:
            h = {"step": step, "alpha_used": float(trial_alpha),
                 "alpha_next": float(alpha), "F": float(F),
                 "cross_fro_max": float(mc), **dg,
                 "elapsed_s": round(time.time() - tstart, 2)}
            rec["history"].append(h)
            print(f"d={d} step={step} alpha={trial_alpha:.3g} F={F:.6e} "
                  f"mc={mc:.6e} mineig={dg['min_eig_betas']:.2e} "
                  f"sumres={dg['sum_residual_max_abs']:.1e} "
                  f"rho_min={dg['min_eig_rho']:.2e}", flush=True)
    rec["final"] = {"F": float(F), "cross_fro_max": float(mc), **O.diagnostics(b, rho)}
    rec["seconds_pgd"] = round(time.time() - tstart, 2)
    rec["best_step"] = int(best["step"])
    rec["best_F"] = float(best["F"])
    rec["best_cross_fro_max"] = float(best["mc"])
    rec["best_diag"] = best["diag"]
    # independent verification with common.verify_ensemble on the best candidate
    tv = time.time()
    ver = c7sq.verify_ensemble(best["rho"], best["b"])
    rec["verify_ensemble_best"] = ver
    rec["verify_seconds"] = round(time.time() - tv, 2)
    rec["improvement_cross_factor_initial_to_best"] = float(mc / best["mc"]) if best["mc"] > 0 else None
    # save arrays + manifest
    tag = f"polished_d{d}"
    npz = L.ARRAYS / f"{tag}.npz"
    np.savez_compressed(npz, rho=best["rho"].astype(np.complex128),
                        betas=best["b"].astype(np.complex128))
    rec["npz"] = str(npz.relative_to(L.AGENT))
    rec["npz_sha256"] = L.sha_file(npz)
    rec["rho_hash"] = c7sq.hash_array(best["rho"].astype(np.complex128))
    rec["betas_hash"] = c7sq.hash_array(best["b"].astype(np.complex128))
    rec["initial_gns_verify"] = {
        "cross_product_fro_max": None, "note": "see gns_extract.json",
    }
    # also save starting projected arrays as control
    npz0 = L.ARRAYS / f"start_projected_d{d}.npz"
    np.savez_compressed(npz0, rho=rho0.astype(np.complex128), betas=b0.astype(np.complex128))
    rec["start_npz"] = str(npz0.relative_to(L.AGENT))
    rec["start_npz_sha256"] = L.sha_file(npz0)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ds", default="4")
    ap.add_argument("--steps", default="0")
    ap.add_argument("--alpha0", default="300")
    ap.add_argument("--proj_iters", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--out", default="polish.json")
    args = ap.parse_args()
    ds = [int(x) for x in args.ds.split(",")]
    steps_list = [int(x) for x in args.steps.split(",")]
    if len(steps_list) == 1:
        steps_list = steps_list * len(ds)
    alpha_list = [float(x) for x in str(args.alpha0).split(",")]
    if len(alpha_list) == 1:
        alpha_list = alpha_list * len(ds)
    out = {"agent": "lq-p4l-w06", "method": "rho-free projected gradient with PSD/equal-sum alternating projections",
           "runs": []}
    for d, steps, alpha0 in zip(ds, steps_list, alpha_list):
        rec = run_d(d, steps, alpha0, args.proj_iters, args.seed)
        out["runs"].append(rec)
    L.write_json(args.out, out)
    for rec in out["runs"]:
        print("SUMMARY d=%d: initial_norm_cross_not_recomputed best_F=%.4e best_cross=%.4e verify=%s"
              % (rec["d"], rec["best_F"], rec["best_cross_fro_max"],
                 rec["verify_ensemble_best"].get("residual_metric")))


if __name__ == "__main__":
    main()
