#!/usr/bin/env python3
"""Multi-start d=10 local-dimension search driver for qd-p2-w11.

Presets:
  rank1_cx   : complex rank-one-per-site frames W_i (49 x 10), K=1
  rank1_real : real symmetric rank-one-per-site frames
  block_cx   : complex block frames r=10, factor rank s=2..10
  block_real : real block frames r=10, s=2,3,5,10
Every run is exact-sum by construction (Q_i^*Q_i=I_10, rho=diag(lam^2)).
Results are appended to outputs/results_<preset>.json.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
OUT = os.path.join(MY, "outputs")
ARR = os.path.join(OUT, "arrays")
sys.path.insert(0, HERE)
import lib_d10 as L
import seeds_d10 as S

os.makedirs(ARR, exist_ok=True)


def _json_default(x):
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, np.integer):
        return int(x)
    raise TypeError(str(type(x)))


def save_result(preset, results):
    path = os.path.join(OUT, f"results_{preset}.json")
    with open(path, "w") as f:
        json.dump(results, f, indent=2, default=_json_default)
    return path


CAMPAIGN = os.path.abspath(os.path.join(MY, "../../../../.."))
SIBLING = os.path.dirname(CAMPAIGN)
PRIOR_R2_COMMON = os.path.join(
    SIBLING, "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
    "pod4_lower_round2/common")
PRIOR_R1_W01 = os.path.join(
    SIBLING, "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/"
    "pod4_quantum_alpha/lower/agents/lq-p4l-w01/outputs/best_frames")


def verify_with_common(Q, theta):
    """Independent audit using the prior campaign's common/c7sq.py."""
    if PRIOR_R2_COMMON not in sys.path:
        sys.path.insert(0, PRIOR_R2_COMMON)
    import c7sq
    lam, rho, betas, W = L.frame_to_arrays(Q, theta)
    return c7sq.verify_ensemble(rho, betas, tol=1e-12)


def run_one(name, Q0, theta0, adam_steps, lbfgs_iter, lr=0.015,
            m_mem=15, stage_best=None, verbose=True):
    t0 = time.time()
    Q0 = np.asarray(Q0, dtype=np.complex128)
    theta0 = np.asarray(theta0, dtype=np.float64)
    Fo_init = float(L.objective_grad(Q0, theta0, need_grad=False)[0])
    rec = {"name": name, "shape": list(Q0.shape), "Fo_initial": Fo_init,
           "adam_steps": int(adam_steps), "lbfgs_iter": int(lbfgs_iter),
           "lr": float(lr)}
    Q, theta = Q0, theta0
    if adam_steps > 0:
        t1 = time.time()
        ares = L.adam_run(Q, theta, steps=adam_steps, lr=lr, lr_decay="cosine",
                          min_lr_ratio=0.02)
        rec["Fo_after_adam"] = float(ares["best_Fo"])
        rec["adam_best_step"] = int(ares["best_step"])
        rec["adam_sec"] = time.time() - t1
        Q, theta = ares["Q"], ares["theta"]
    else:
        rec["Fo_after_adam"] = Fo_init
    if lbfgs_iter > 0:
        t1 = time.time()
        lres = L.riemann_lbfgs(Q, theta, max_iter=lbfgs_iter, m_mem=m_mem,
                               c1=1e-4, max_step=10.0, gtol=1e-14)
        rec["Fo_after_lbfgs"] = float(lres["Fo"])
        rec["lbfgs_iters_run"] = int(lres["iter"])
        rec["lbfgs_sec"] = time.time() - t1
        if lres["Fo"] <= rec["Fo_after_adam"]:
            Q, theta = lres["Q"], lres["theta"]
        else:
            rec["note"] = "kept Adam best"
    # full audit (eigendecomposition + residual metric)
    t1 = time.time()
    audit, rho, betas, W = L.audit_frame(Q, theta, check_eigs=True, dense_check=False)
    rec["audit_sec"] = time.time() - t1
    for k in ("Fo_fast", "sum_residual", "cross_product_fro_max",
              "residual_metric", "min_eig_rho", "min_eig_beta",
              "hermiticity_rho", "hermiticity_beta_max",
              "feasible_numeric_1e-12", "trace_rho_real", "lam_min"):
        rec[k] = audit[k]
    rec["theta"] = [float(x) for x in theta]
    rec["elapsed_sec"] = time.time() - t0
    if verbose:
        print(f"[{name}] Fo {Fo_init:.6e} -> {rec['Fo_fast']:.6e} "
              f"resid {rec['residual_metric']:.3e} cross {rec['cross_product_fro_max']:.3e} "
              f"sum {rec['sum_residual']:.2e} mineig_b {rec['min_eig_beta']:.2e} "
              f"({rec['elapsed_sec']:.1f}s)", flush=True)
    if stage_best is not None:
        if (rec["residual_metric"] < stage_best["rec"]["residual_metric"] or
                (rec["residual_metric"] == stage_best["rec"]["residual_metric"]
                 and rec["Fo_fast"] < stage_best["rec"]["Fo_fast"])):
            stage_best["rec"] = rec
            stage_best["Q"] = Q
            stage_best["theta"] = theta
            stage_best["rho"] = rho
            stage_best["betas"] = betas
    return rec, Q, theta, rho, betas


def build_preset(preset):
    """Yield (name, Q0, theta0, adam_steps, lbfgs_iter, lr, m_mem) lazily."""
    if preset == "rank1_cx":
        for seed in (101, 102, 103, 104, 105):
            Q, th = S.random_seed(seed, s=1, real=False, theta_scale=0.15)
            yield f"random_cx_s{seed}", Q, th, 450, 200, 0.015, 15
        for seed in (1, 2):
            Q, th = S.classical_latin_seed(seed=seed, real=False)
            yield f"classical_latin_s{seed}", Q, th, 250, 180, 0.015, 15
        for seed in (0, 1):
            Q, th = S.etf_clock_shuffle_seed(seed=seed, real=False)
            yield f"etf_clock_s{seed}", Q, th, 150, 220, 0.012, 15
        for variant in ("diag11", "shift"):
            Q, th = S.dft_seed(variant=variant, seed=0)
            yield f"dft_{variant}", Q, th, 250, 150, 0.015, 15
        Q, th = S.weyl_seed(seed=0)
        yield "weyl_s0", Q, th, 250, 150, 0.015, 15
        for kind in ("phase", "translate"):
            Q, th = S.theta_seed(kind=kind, seed=0)
            yield f"theta_{kind}", Q, th, 200, 160, 0.015, 15
        pb = S.prior_best_paths()
        for r in range(3, 10):
            rho, betas = S.load_prior_arrays(pb[r]["residual"])
            Q, th = S.embed_prior_rank1(rho, betas, seed=r)
            yield f"prior_r{r}_bestres_embed", Q, th, 80, 100, 0.012, 12
        # prior round-1 rank-one frames padded to 10
        pr1 = PRIOR_R1_W01
        for r0 in (8, 9, 10):
            p = os.path.join(pr1, f"r{r0:02d}_best.npz")
            if not os.path.isfile(p):
                continue
            with np.load(p, allow_pickle=False) as z:
                W0 = np.asarray(z["W"])
            Wp = S.pad_frame_W(W0, r=10, seed=r0)
            Q, th = S.frame_from_W(Wp)
            yield f"prior_W01_r{r0}_pad10", Q, th, 80, 120, 0.012, 12
    elif preset == "rank1_real":
        for seed in (201, 202, 203, 204):
            Q, th = S.random_seed(seed, s=1, real=True, theta_scale=0.1)
            yield f"random_real_s{seed}", Q, th, 450, 200, 0.015, 15
        Q, th = S.classical_latin_seed(seed=11, real=True)
        yield "classical_latin_real", Q, th, 250, 180, 0.015, 15
        Q, th = S.etf_clock_shuffle_seed(seed=0, real=True)
        yield "etf_clock_real", Q, th, 150, 180, 0.012, 15
        Q, th = S.theta_seed(kind="phase", seed=21, real=True)
        yield "theta_phase_real", Q, th, 200, 160, 0.015, 15
    elif preset == "block_cx":
        # rank-one clock-ETF seed lifted into block frame K=s (add zero rows)
        Qr, thr = S.etf_clock_shuffle_seed(seed=0, real=False)
        pb = S.prior_best_paths()
        for s in range(2, 11):
            Q, th = S.random_seed(4000 + s, s=s, real=False, theta_scale=0.15)
            a_steps = 250 if s <= 6 else 150
            l_it = 120 if s <= 6 else 60
            yield f"block_random_s{s}", Q, th, a_steps, l_it, 0.015, 15
            # lift exact rank-one clock ETF
            Ql = np.zeros((11, 49, s, 10), dtype=np.complex128)
            Ql[:, :, 0, :] = Qr[:, :, 0, :]
            yield f"block_etf_lift_s{s}", Ql, thr, 80, 100 if s <= 6 else 60, 0.012, 12
            # prior embedding
            r0 = s if 3 <= s <= 9 else (3 if s == 2 else 9)
            rho, betas = S.load_prior_arrays(pb[r0]["residual"])
            Qe, the = S.embed_prior_beta(rho, betas, s=s, r=10, seed=s)
            yield f"block_prior_r{r0}_s{s}", Qe, the, 60, 80 if s <= 6 else 50, 0.012, 12
            if s in (2, 3):
                Qc, thc = S.classical_latin_seed(seed=s, real=False)
                Qcb = np.zeros((11, 49, s, 10), dtype=np.complex128)
                Qcb[:, :, 0, :] = Qc[:, :, 0, :]
                yield f"block_classical_lift_s{s}", Qcb, thc, 120, 80, 0.012, 12
    elif preset == "block_real":
        Qr, thr = S.etf_clock_shuffle_seed(seed=0, real=True)
        pb = S.prior_best_paths()
        for s in (2, 3, 5, 10):
            Q, th = S.random_seed(5000 + s, s=s, real=True, theta_scale=0.1)
            yield f"block_random_real_s{s}", Q, th, 250 if s <= 5 else 150, 120 if s <= 5 else 60, 0.015, 15
            Ql = np.zeros((11, 49, s, 10), dtype=np.complex128)
            Ql[:, :, 0, :] = Qr[:, :, 0, :]
            Ql = Ql.real + 0j
            # re-orthonormalise real lifted frame
            for i in range(11):
                Ql[i] = L.orthonormalize(Ql[i].reshape(1, 49 * s, 10))[0].reshape(49, s, 10)
            yield f"block_etf_lift_real_s{s}", Ql, thr, 80, 100 if s <= 5 else 60, 0.012, 12
            # real prior embedding: take real part of real-symmetric prior r=4
            r0 = 4 if s >= 4 else 3
            rho, betas = S.load_prior_arrays(pb[r0]["residual"])
            rho_r = rho.real.astype(np.complex128)
            betas_r = betas.real.astype(np.complex128)
            Qe, the = S.embed_prior_beta(rho_r, betas_r, s=s, r=10, seed=50 + s)
            yield f"block_prior_real_r{r0}_s{s}", Qe, the, 60, 70 if s <= 5 else 50, 0.012, 12
    else:
        raise ValueError(preset)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", required=True,
                    choices=["rank1_cx", "rank1_real", "block_cx", "block_real"])
    ap.add_argument("--max-runs", type=int, default=0)
    args = ap.parse_args()
    preset = args.preset
    results = {"preset": preset, "started_unix": time.time(), "runs": []}
    stage_best = {"rec": {"residual_metric": float("inf"), "Fo_fast": float("inf")}}
    t0 = time.time()
    for idx, (name, Q0, theta0, adam_steps, lbfgs_iter, lr, m_mem) in enumerate(build_preset(preset)):
        if args.max_runs and idx >= args.max_runs:
            break
        rec, Q, theta, rho, betas = run_one(
            name, Q0, theta0, adam_steps, lbfgs_iter, lr=lr, m_mem=m_mem,
            stage_best=stage_best)
        results["runs"].append(rec)
        save_result(preset, results)
    if stage_best is not None:
        rec = stage_best["rec"]
        # independent audit with prior common/c7sq.py
        common_res = verify_with_common(stage_best["Q"], stage_best["theta"])
        rec["common_verify"] = {k: common_res[k] for k in
                                ("residual_metric", "sum_residual",
                                 "cross_product_fro_max", "min_eig_rho",
                                 "min_eig_beta", "feasible_numeric_1e-12")}
        man = L.save_candidate(
            ARR, f"best_{preset}", stage_best["Q"], stage_best["theta"],
            audit={k: rec[k] for k in ("Fo_fast", "sum_residual",
                                        "cross_product_fro_max", "residual_metric",
                                        "min_eig_rho", "min_eig_beta",
                                        "feasible_numeric_1e-12")},
            meta={"preset": preset, "name": rec["name"],
                  "common_verify": rec["common_verify"]})
        results["stage_best"] = rec
        results["stage_best_manifest"] = man
        results["elapsed_sec"] = time.time() - t0
        save_result(preset, results)
        print("STAGE BEST", preset, rec["name"],
              "Fo", rec["Fo_fast"], "residual", rec["residual_metric"],
              "common", rec["common_verify"]["residual_metric"], flush=True)
    print("done", preset, "elapsed", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
