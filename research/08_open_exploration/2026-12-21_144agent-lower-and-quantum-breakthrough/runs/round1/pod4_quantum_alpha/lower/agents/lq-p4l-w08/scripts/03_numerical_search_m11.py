#!/usr/bin/env python3
"""W08 -- numerical construction search for an m=11 alpha*(C7^2) POVM code.

Uses the exact rank-one frame ansatz: W_i in C^{49 x r}, W_i^* W_i = rho
(diagonal rho = diag(lam^2) WLOG), and
    Fo(W) = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2
with M the 441-entry confusability mask (49*9).  Fo = 0 iff the ensemble is a
valid 11-message alpha* code (rank-one beta_i^u = w_i^u w_i^{u*}).

Parametrisation W_i = Q_i diag(lam), Q_i^* Q_i = I_r; Adam on the complex
Stiefel product with SVD polar retraction (same family as the 2026-12-20
povm_search.py but with a corrected complex gradient, larger ranks r=3..12,
more restarts, and structured warm starts).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/03_numerical_search_m11.py
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import w08_lib as L  # noqa: E402

MIS_CACHE = os.path.join(OUT, "classical_mis_structure.json")


def task_run(cfg):
    """One deterministic Adam restart."""
    kind = cfg["kind"]
    r = cfg["r"]
    seed = cfg["seed"]
    steps = cfg["steps"]
    lr = cfg["lr"]
    t0 = time.time()
    if kind == "random":
        Q = L.random_Q(11, r, seed)
        lam = np.ones(r) / np.sqrt(r)
        init_desc = "Haar-like complex Gaussian polar-orthonormalised"
    elif kind == "warm_classical":
        with open(MIS_CACHE) as fh:
            data = json.load(fh)
        I = [L.VID[tuple(p)] for p in data["orbits"][cfg.get("orbit", 0)]["representative_vertices"]]
        # feasible m=10 cyclic frame: message i uses e_j (j=0..r-1) at I[(i+j)%10]
        rng = np.random.default_rng(seed + 99991)
        Q10 = []
        for i in range(10):
            Z = np.zeros((49, r), dtype=complex)
            for j in range(r):
                Z[I[(i + j) % 10], j] = 1.0
            # tiny symmetry-breaking noise
            Z = Z + cfg.get("noise", 0.0) * (rng.normal(size=Z.shape) + 1j * rng.normal(size=Z.shape))
            Q10.append(L.orthonormalize(Z))
        Z11 = rng.normal(size=(49, r)) + 1j * rng.normal(size=(49, r))
        Q = Q10 + [L.orthonormalize(Z11)]
        lam = np.ones(r) / np.sqrt(r)
        init_desc = "cyclic classical m=10 frame + random 11th, noise=%g" % cfg.get("noise", 0.0)
    else:
        raise ValueError(kind)

    res = L.adam(Q, lam, steps=steps, lr=lr, beta1=0.9, beta2=0.999)
    W = L.make_W(res["best_Q"], res["best_lam"])
    resout = {
        "kind": kind, "r": r, "m": 11, "seed": seed, "steps": steps, "lr": lr,
        "init": init_desc, "best_Fo": res["best_Fo"],
        "steps_done": res["steps_done"],
        "hist_first": res["hist_first"], "hist_last": res["hist_last"],
        "hist_best_at": res["hist_best_at"],
        "best_lam": [float(x) for x in res["best_lam"]],
        "runtime_sec": round(time.time() - t0, 2),
    }
    if res["best_Fo"] < 1e-6:
        # full independent residual audit via common.c7sq.verify_ensemble
        fr = L.full_residuals(W)
        resout["common_verify"] = fr
    if res["best_Fo"] < 1e-10:
        # save candidate arrays in the witness format expected by Pod-6
        rho, betas = L.c7sq.frame_to_betas(W)
        outdir = os.path.join(OUT, "candidates")
        os.makedirs(outdir, exist_ok=True)
        prefix = f"m11_r{r}_seed{seed}_{kind}"
        L.c7sq.save_candidate(outdir, rho, betas, meta=resout, prefix=prefix)
        resout["candidate_prefix"] = prefix
    if cfg.get("keep_arrays") or res["best_Fo"] < 1e-4:
        adir = os.path.join(OUT, "best_arrays")
        os.makedirs(adir, exist_ok=True)
        np.savez(os.path.join(adir, f"best_r{r}_seed{seed}_{kind}.npz"),
                 W=np.asarray(W, dtype=np.complex128), Fo=np.array([res["best_Fo"]]),
                 lam=np.asarray(res["best_lam"]))
    return resout


def main():
    t0 = time.time()
    jobs = []
    # broad random-restart sweep m=11
    for r in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12):
        for s in range(3):
            jobs.append({"kind": "random", "r": r, "seed": 20261221 + 1000 * r + s,
                         "steps": 1500, "lr": 0.02, "keep_arrays": (s == 0)})
    # structured warm starts from the classical cyclic m=10 code
    for r in (3, 4, 5, 6, 7, 8):
        for s in range(2):
            jobs.append({"kind": "warm_classical", "r": r,
                         "seed": 20261221 + 5000 + 1000 * r + s,
                         "steps": 1500, "lr": 0.02, "keep_arrays": (s == 0),
                         "noise": 0.0 if s == 0 else 0.03})
    print(f"launching {len(jobs)} deterministic Adam restarts ...", flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=7) as ex:
        for res in ex.map(task_run, jobs):
            results.append(res)
            print(f"  r={res['r']:2d} {res['kind']:14s} seed={res['seed']} "
                  f"best_Fo={res['best_Fo']:.8g} last={res['hist_last']:.6g} "
                  f"t={res['runtime_sec']:.1f}s", flush=True)
    best = min(results, key=lambda d: d["best_Fo"])
    summary = {
        "agent": "lq-p4l-w08",
        "description": "m=11 rank-one frame search on C7 strong C7; Adam on complex Stiefel product, ranks 3..12.",
        "objective": "Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 ; Fo=0 iff feasible rank-one beta ensemble",
        "gradient": "corrected complex descent gradient: dFo/dW_i = sum_j 4 (M o (W_i W_j^*)) conj(W_j)",
        "num_restarts": len(results),
        "best_Fo": best["best_Fo"],
        "best_run": best,
        "best_by_r": {str(r): min(d["best_Fo"] for d in results if d["r"] == r)
                      for r in sorted(set(d["r"] for d in results))},
        "best_by_kind": {k: min(d["best_Fo"] for d in results if d["kind"] == k)
                         for k in sorted(set(d["kind"] for d in results))},
        "witness_found": any(d["best_Fo"] < 1e-10 for d in results),
        "runs": results,
        "runtime_sec": round(time.time() - t0, 2),
    }
    path = os.path.join(OUT, "m11_numerical_search.json")
    with open(path, "w") as fh:
        json.dump(summary, fh, indent=1)
    print("best:", summary["best_Fo"], "by_r:", summary["best_by_r"],
          "witness_found:", summary["witness_found"])
    print("wrote", path, "runtime", summary["runtime_sec"])


if __name__ == "__main__":
    main()
