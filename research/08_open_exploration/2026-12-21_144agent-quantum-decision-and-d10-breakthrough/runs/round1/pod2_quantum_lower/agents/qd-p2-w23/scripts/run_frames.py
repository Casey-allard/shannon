#!/usr/bin/env python3
"""Bounded second-order Hessian analysis + trust-region Newton-CG refinement
and negative-curvature escape for projective frames at local Hilbert dimension
d = r = 7..11 (plus 12 as an extra), m=11, C7^{box2}.

For each rank:
  1. choose the better prior first-order frame seed (W01/W07),
  2. compute smallest Riemannian Hessian eigenvalues via deflated Lanczos
     (exact gauge nullspace removed analytically; HVP by central differences
     of the analytic gradient along the polar retraction),
  3. run a bounded trust-region Newton-CG refinement (Steihaug-CG with HVP),
  4. recompute spectrum; if negative curvature is found, line-search along the
     eigenvector and repeat (repeated saddle escape), then save arrays,
  5. report authoritative common/c7sq.verify_ensemble residuals.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hesslib as hl  # noqa: E402
import optlib as ol  # noqa: E402

AGENT = hl.AGENT
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
LOGS = os.path.join(OUT, "logs")
os.makedirs(ARRAYS, exist_ok=True)
os.makedirs(LOGS, exist_ok=True)

R1 = hl.OLD + "/runs/round1/pod4_quantum_alpha/lower/agents"
W01 = R1 + "/lq-p4l-w01/outputs/best_frames"
W07 = R1 + "/lq-p4l-w07/outputs/frame_best"


def load_frame_path(path):
    z = np.load(path)
    return hl.frame_to_block(z["Q"], z["lam"])


def pick_seed(r):
    cands = []
    p1 = f"{W01}/r{r:02d}_best.npz"
    if os.path.exists(p1):
        cands.append(("w01", p1))
    p2 = f"{W07}/best_frame_r{r}.npz"
    if os.path.exists(p2):
        cands.append(("w07", p2))
    best = None
    for tag, p in cands:
        Q, lam = load_frame_path(p)
        Fo = hl.fo_fast(Q, lam)
        if best is None or Fo < best[0]:
            best = (Fo, tag, p, Q, lam)
    return best


def full_res(Q, lam):
    rho, betas = ol._rho_betas(Q, lam)
    res = hl.c7sq.verify_ensemble(rho, betas)
    return {k: res[k] for k in ("residual_metric", "cross_product_fro_max",
                                "sum_residual", "min_eig_beta", "min_eig_rho",
                                "feasible_numeric_1e-12")}


def second_derivative_check(Q, lam, V, v, eps=1e-3):
    """Direct FD second derivative of Fo along the retraction curve."""
    F0 = hl.fo_fast(Q, lam)
    a = hl.retract(Q, lam, V, v, eps)
    b = hl.retract(Q, lam, V, v, -eps)
    if a is None or b is None:
        return None
    Fp = hl.fo_fast(a[0], a[1])
    Fm = hl.fo_fast(b[0], b[1])
    curv_fd = (Fp - 2.0 * F0 + Fm) / (eps * eps)
    HV, Hv = hl.hvp(Q, lam, V, v, eps=3e-6)
    curv_hvp = float(np.real(np.sum(V.conj() * HV)) + np.dot(v, Hv))
    return {"curvature_fd": float(curv_fd), "curvature_hvp": float(curv_hvp)}


def main():
    t_all = time.time()
    out = {"agent": "qd-p2-w23", "pod": "pod2_quantum_lower",
           "assignment": "Second-order saddle escape / Newton-CG refinement at d=7..11",
           "objective": "Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2, W_i=Q_i diag(lam), Q_i in St(49,r), ||lam||=1",
           "ranks": {}, "runtime_sec": 0.0}
    ranks = [7, 8, 9, 10, 11, 12]
    for r in ranks:
        tr = time.time()
        Fo0, tag, path, Q0, lam0 = pick_seed(r)
        rec = {"seed_tag": tag, "seed_path": path, "r": int(r),
               "Fo_seed": float(Fo0)}
        print(f"=== r={r} seed {tag} Fo={Fo0:.12g} ===", flush=True)
        # initial spectrum
        e0 = hl.lanczos_smallest(Q0, lam0, k=5, steps=80, eps=3e-6,
                                 deflate=True, seed=1)
        rec["spectrum_seed"] = {"eigenvalues": e0["eigenvalues"],
                                 "residuals": e0["residuals"],
                                 "gauge_dim": e0["gauge_dim"],
                                 "steps": e0["steps"], "matvecs": e0["matvecs"]}
        _, gQ, gl = hl.fo_grad(Q0, lam0)
        rec["seed_gnorm_coord"] = hl.gradient_norm_coord(gQ, gl)
        rec["seed_residual"] = full_res(Q0, lam0)
        rec["seed_rim"] = ol.frame_residual_metrics(Q0, lam0)
        print(" seed eigs", [f"{x:.4g}" for x in e0["eigenvalues"]],
              "gnorm", f"{rec['seed_gnorm_coord']:.3e}",
              "res", f"{rec['seed_rim']['residual_metric']:.4e}", flush=True)
        # trust-region refinement
        trr = ol.trust_region_newton(Q0, lam0, max_outer=10, delta0=0.2,
                                     delta_max=5.0, gtol=1e-10, max_cg=20,
                                     tol_cg=1e-8, eps=3e-6, verbose=False)
        Q, lam = trr["Q"], trr["lam"]
        rec["tr"] = {k: trr[k] for k in ("Fo", "gnorm", "status", "outer_iters",
                                         "n_hvp", "sec")}
        rec["Fo_after_tr"] = trr["Fo"]
        rec["rim_after_tr"] = ol.frame_residual_metrics(Q, lam)
        rec["residual_after_tr"] = full_res(Q, lam)
        print(" after TR Fo", f"{trr['Fo']:.12g}", "gnorm", f"{trr['gnorm']:.2e}",
              "iters", trr["outer_iters"], "res", f"{rec['rim_after_tr']['residual_metric']:.4e}",
              flush=True)
        # spectrum after refinement + escape loop
        escapes = []
        curQ, curlam = Q, lam
        spec = None
        for rnd in range(3):
            e = hl.lanczos_smallest(curQ, curlam, k=5, steps=80, eps=3e-6,
                                    deflate=True, seed=10 + rnd)
            spec = e
            ev = e["eigenvalues"]
            print(f"  round {rnd}: eigs {[f'{x:.4g}' for x in ev]} "
                  f"res_ritz {[f'{x:.1e}' for x in e['residuals']]}", flush=True)
            if ev[0] >= -1e-5:
                break
            # follow most negative curvature eigenvector
            V, v = e["vectors"][0]
            Fo_before = hl.fo_fast(curQ, curlam)
            esc = ol.escape_along(curQ, curlam, V, v, Fo_before)
            if esc["t"] == 0.0 or esc["Fo"] >= Fo_before:
                print("  no descent along negative eigenvector; stop", flush=True)
                break
            curQ, curlam = esc["Q"], esc["lam"]
            esc_rec = {"round": rnd, "eig_min": float(ev[0]),
                       "ritz_residual": float(e["residuals"][0]),
                       "t": float(esc["t"]), "Fo_before": float(Fo_before),
                       "Fo_after": float(esc["Fo"])}
            # re-run short TR from escaped point
            tr2 = ol.trust_region_newton(curQ, curlam, max_outer=6,
                                         delta0=0.1, delta_max=5.0,
                                         gtol=1e-10, max_cg=20, eps=3e-6)
            curQ, curlam = tr2["Q"], tr2["lam"]
            esc_rec["Fo_after_tr"] = float(tr2["Fo"])
            esc_rec["gnorm_after_tr"] = float(tr2["gnorm"])
            escapes.append(esc_rec)
            print("  escaped t=", esc_rec["t"], "Fo", f"{esc_rec['Fo_after']:.8g}",
                  "-> tr", f"{esc_rec['Fo_after_tr']:.8g}", flush=True)
        rec["escapes"] = escapes
        rec["spectrum_final"] = {"eigenvalues": spec["eigenvalues"],
                                  "residuals": spec["residuals"],
                                  "gauge_dim": spec["gauge_dim"],
                                  "steps": spec["steps"],
                                  "matvecs": spec["matvecs"]}
        rec["Fo_final"] = float(hl.fo_fast(curQ, curlam))
        rec["rim_final"] = ol.frame_residual_metrics(curQ, curlam)
        rec["residual_final"] = full_res(curQ, curlam)
        _, gfQ, gfl = hl.fo_grad(curQ, curlam)
        rec["final_gnorm_coord"] = hl.gradient_norm_coord(gfQ, gfl)
        # curvature check along smallest eigenvector at final point
        if spec["vectors"]:
            V, v = spec["vectors"][0]
            rec["final_curvature_check"] = second_derivative_check(curQ, curlam, V, v)
        # save final arrays
        npz = os.path.join(ARRAYS, f"frame_r{r}_final.npz")
        man = ol.save_state(npz, curQ, curlam,
                            meta={"r": int(r), "Fo_final": rec["Fo_final"],
                                  "residual_final": rec["residual_final"]})
        rec["saved_npz"] = npz
        rec["saved_manifest"] = man
        rec["sec"] = round(time.time() - tr, 2)
        out["ranks"][str(r)] = rec
        print(" FINAL r", r, "Fo", f"{rec['Fo_final']:.12g}",
              "res", f"{rec['rim_final']['residual_metric']:.4e}",
              "eigmin", f"{spec['eigenvalues'][0]:.4g}", "sec", rec["sec"],
              flush=True)
        with open(os.path.join(OUT, "frames_results.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    out["runtime_sec"] = round(time.time() - t_all, 2)
    with open(os.path.join(OUT, "frames_results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("DONE frames runtime", out["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
