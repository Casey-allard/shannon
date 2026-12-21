#!/usr/bin/env python3
"""Round-2 R2-6 warm-start baseline packaging (zero optimisation steps).

Round-2 wrap-up was called before the Adam search batches were launched.  This
script ONLY converts the existing read-only Round-1 near-candidates into the
Round-2 factor-rank-s form Y (11,49,r,s), projects them into the validated
frame-exact parametrisation (Q,lam) via factor_engine.frame_project, verifies
them with common/c7sq.verify_ensemble, saves the arrays + metadata manifests
under outputs/best/, and writes the best-known-per-(r,s) summary.  It performs
NO optimisation / no new search.

Saved arrays are numerical near-candidates / controls only; they are NOT
povm_code witnesses (all residuals are >> 1e-12).  A FOUND_FEASIBLE.json marker
is written only if some ensemble passes feasible_numeric_1e-12.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
RUNS = AGENT.parents[3]
R1L = RUNS / "round1" / "pod4_quantum_alpha" / "lower" / "agents"
COMMON = AGENT.parents[1] / "common"
OUT = AGENT / "outputs"
BEST = OUT / "best"
OUT.mkdir(parents=True, exist_ok=True)
BEST.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(COMMON))
import factor_engine as fe  # noqa: E402
import c7sq  # noqa: E402

now = lambda: time.strftime("%Y-%m-%dT%H:%M:%S")


def main():
    records = []
    summary = {}
    # --- engine equivalence check (fast vs original objective/gradient) ---
    rng = np.random.default_rng(0)
    Qc, lamc = fe.random_init(3, 2, 2, 0)
    Qc = Qc.reshape(3, 49, 2, 2)
    F1, G1, g1 = fe.objective_grad_fast(Qc, lamc)
    F2, G2, g2 = fe.objective_grad(Qc, lamc)
    check = {"fast_vs_orig_Fo_absdiff": abs(F1 - F2),
             "fast_vs_orig_grad_maxdiff": float(np.max(np.abs(G1 - G2))),
             "fast_vs_orig_gl_maxdiff": float(np.max(np.abs(g1 - g2))),
             "fast_vs_orig_pass": bool(abs(F1 - F2) < 1e-12 and np.max(np.abs(G1 - G2)) < 1e-12
                                       and np.max(np.abs(g1 - g2)) < 1e-12)}
    print("engine equivalence:", check, flush=True)

    def record(r, s, init, source, Y_in, rho_hint=None, note=""):
        W = fe.W_from_Y(Y_in)
        Q, lam = fe.frame_project(W)
        rho, betas, Y = fe.ensemble_from_Q(Q, lam)
        v = c7sq.verify_ensemble(rho, betas)
        rec = {"round": 2, "agent": "lq-p4l-w03", "task": "R2-6",
               "r": int(r), "s": int(s), "init": init, "source": source,
               "steps": 0, "time": now(),
               "Fo": float(fe.objective_grad_fast(Q, lam, need_grad=False)[0]),
               "verify": {k: v[k] for k in (
                   "sum_residual", "cross_product_fro_max", "residual_metric",
                   "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12",
                   "hermiticity_rho", "hermiticity_beta_max")},
               "note": note}
        fname = f"best_r{r}_s{s}.npz"
        path = BEST / fname
        np.savez(path, Y=np.asarray(Y, dtype=np.complex128),
                 rho=np.asarray(rho, dtype=np.complex128),
                 Q=np.asarray(Q, dtype=np.complex128),
                 lam=np.asarray(lam, dtype=np.float64),
                 betas=np.asarray(betas, dtype=np.complex128),
                 r=np.int64(r), s=np.int64(s))
        meta = {
            "file": fname, "r": int(r), "s": int(s), "init": init, "source": source,
            "steps": 0, "Fo": rec["Fo"], "verify": rec["verify"], "time": now(),
            "note": ("Round-2 warm-start baseline (zero optimisation steps); "
                     "numerical near-candidate/control only, NOT a witness unless "
                     "all residuals <1e-12. " + note),
            "hashes": {"Y": c7sq.hash_array(Y), "rho": c7sq.hash_array(rho),
                       "Q": c7sq.hash_array(Q), "lam": c7sq.hash_array(lam),
                       "betas": c7sq.hash_array(betas)},
        }
        with open(BEST / f"best_r{r}_s{s}.meta.json", "w") as fh:
            json.dump(meta, fh, indent=2)
        key = f"{r}_{s}"
        prev = summary.get(key)
        if prev is None or rec["verify"]["residual_metric"] < prev["residual_metric"]:
            summary[key] = {"r": int(r), "s": int(s),
                            "residual_metric": rec["verify"]["residual_metric"],
                            "cross_product_fro_max": rec["verify"]["cross_product_fro_max"],
                            "sum_residual": rec["verify"]["sum_residual"],
                            "min_eig_beta": rec["verify"]["min_eig_beta"],
                            "Fo": rec["Fo"], "init": init, "steps": 0,
                            "npz": str(path)}
        records.append(rec)
        print(f"r={r} s={s} init={init} Fo={rec['Fo']:.4g} "
              f"cross={rec['verify']['cross_product_fro_max']:.4e} "
              f"sum={rec['verify']['sum_residual']:.3e} "
              f"metric={rec['verify']['residual_metric']:.4e}", flush=True)
        return rec

    # --- W07 factor-rank s=2 warm starts (convention beta=(L Yraw)(L Yraw)^*) ---
    for r in (9, 10, 11, 12):
        p = R1L / "lq-p4l-w07" / "outputs" / "psd_best" / f"best_psd_r{r}_s2.npz"
        with np.load(p) as z:
            Yraw = np.asarray(z["Y"], dtype=complex)
            L = np.asarray(z["L"], dtype=complex)
            rho_hint = np.asarray(z["rho"], dtype=complex)
        Y = np.einsum("ab,iubc->iuac", L, Yraw)
        record(r, 2, "w07", str(p), Y, rho_hint=rho_hint,
               note="beta=(L Yraw)(L Yraw)^*; Round-1 W07 cross residual reproduced")

    # --- W05 general-POVM candidates factored to s (exact at s=r, truncated below) ---
    w05 = {
        "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz": (5, [2, 3, 4, 5]),
        "lq-p4l-w05/outputs/candidates/povm_3_cplx_best.npz": (3, [2, 3]),
        "lq-p4l-w05/outputs/candidates/povm_4_real_best.npz": (4, [2, 3, 4]),
    }
    for rel, (r, ss) in w05.items():
        p = R1L / rel
        with np.load(p) as z:
            betas = np.asarray(z["betas"], dtype=complex)
        for s in ss:
            Y = fe.factor_betas_to_Y(betas, r, s)
            record(r, s, "w05_factor", str(p), Y,
                   note=("exact spectral factor at s=r" if s == r else
                         "top-s truncated spectral factor (sum condition approximate)"))

    # --- W02 PGD r=3 candidates factored to s ---
    for rel in ("lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz",
                "lq-p4l-w02/outputs/ap_dr/pgd_r3_free_s0_final.npz"):
        p = R1L / rel
        with np.load(p) as z:
            betas = np.asarray(z["betas"], dtype=complex)
        for s in (2, 3):
            Y = fe.factor_betas_to_Y(betas, 3, s)
            record(3, s, "w02_factor", str(p), Y,
                   note=("exact spectral factor at s=r" if s == 3 else
                         "top-s truncated spectral factor (sum condition approximate)"))

    # --- write outputs ---
    with open(OUT / "warm_baseline.json", "w") as fh:
        json.dump({"time": now(), "engine_check": check,
                   "records": records, "summary": summary}, fh, indent=2)
    with open(OUT / "best_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
    any_feasible = any(r["verify"]["feasible_numeric_1e-12"] for r in records)
    with open(OUT / "summary.json", "w") as fh:
        json.dump({
            "round": 2, "agent": "lq-p4l-w03", "task": "R2-6",
            "time": now(),
            "status": "numerical",
            "searches_launched": 0,
            "searches_completed": 0,
            "note": ("Round-2 wrap-up directive was received before the Adam search "
                     "batches (factor_search.py plans warm/low/high) were launched. "
                     "Only warm-start conversion/projection baselines (zero optimisation "
                     "steps) were computed and saved here. No factor-rank-s optimisation "
                     "improvement over Round-1 residuals is claimed."),
            "engine_check": check,
            "best_per_r_s": summary,
            "best_overall_cross_product_fro_max": min(
                (v["cross_product_fro_max"] for v in summary.values()), default=None),
            "any_feasible_numeric_1e-12": bool(any_feasible),
            "witness_found": False,
            "m11_povm_code_manifest_written": False,
        }, fh, indent=2)
    if any_feasible:
        with open(OUT / "FOUND_FEASIBLE.json", "w") as fh:
            json.dump({"time": now(), "records": [r for r in records
                                                  if r["verify"]["feasible_numeric_1e-12"]]},
                      fh, indent=2)
    print("SUMMARY best cross_product_fro_max:",
          min((v["cross_product_fro_max"] for v in summary.values()), default=None),
          "any_feasible:", any_feasible, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
