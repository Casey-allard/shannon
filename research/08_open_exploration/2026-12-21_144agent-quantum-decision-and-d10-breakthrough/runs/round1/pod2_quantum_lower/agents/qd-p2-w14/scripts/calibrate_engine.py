#!/usr/bin/env python3
"""Independent calibration of engine.py against c7sq.py definitions and finite
differences.  Writes outputs/audit/calibration.json."""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq
import engine as E
import factor_engine_ref as fe

OUT = HERE.parent / "outputs" / "audit"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    rec = {}
    rng = np.random.default_rng(12345)
    # ---- 1. fast residual vs shared c7sq.verify_ensemble on random frames ----
    checks = []
    for (d, s) in [(7, 2), (8, 4), (7, 7)]:
        Q, lam = E.random_frame(s, d, seed=100 + 10 * d + s)
        rho, betas, Y = E.frame_to_ensemble(Q, lam)
        fr = E.fast_residuals(rho, betas)
        v = c7sq.verify_ensemble(rho, betas)
        err_sum = abs(fr["sum_residual"] - v["sum_residual"])
        err_cross = abs(fr["cross_product_fro_max"] - v["cross_product_fro_max"])
        checks.append({"d": d, "s": s, "fast_sum": fr["sum_residual"],
                       "c7sq_sum": v["sum_residual"],
                       "fast_cross": fr["cross_product_fro_max"],
                       "c7sq_cross": v["cross_product_fro_max"],
                       "err_sum": err_sum, "err_cross": err_cross})
        assert err_sum < 1e-14 and err_cross < 1e-13, checks[-1]
    rec["fast_vs_c7sq_random_frames"] = checks

    # ---- 2. objective equals 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v) ----
    for (d, s) in [(7, 2), (8, 8)]:
        Q, lam = E.random_frame(s, d, seed=77 + d)
        Fo, GQ, gl = fe.objective_grad_fast(Q, lam)
        rho, betas, Y = E.frame_to_ensemble(Q, lam)
        tr_sum = 0.0
        for i in range(11):
            for j in range(i + 1, 11):
                # sum over ordered conf pairs (u,v): Tr(beta_i^u beta_j^v)
                idx_all = [(u, v) for u in range(49) for v in range(49) if c7sq.M[u, v] > 0]
                val = sum(np.trace(betas[i, u] @ betas[j, v]) for (u, v) in idx_all)
                tr_sum += 2.0 * val.real
        Fo_dense = fe.objective_dense(Q.reshape(11, -1, s, d), lam, s)
        rec[f"objective_d{7 if d==7 else 8}_s{s}"] = {
            "Fo_fast": float(Fo), "Fo_dense": float(Fo_dense),
            "Fo_beta_trace": float(tr_sum),
            "abs_fast_dense": abs(float(Fo) - float(Fo_dense)),
            "abs_fast_beta": abs(float(Fo) - float(tr_sum)),
        }
        assert abs(Fo - Fo_dense) < 1e-11 and abs(Fo - tr_sum) < 1e-11, rec

    # ---- 3. finite-difference gradient check (Euclidean, small size d=3,s=2) ----
    d, s, m = 3, 2, 2  # note: objective uses m=11 internally in fe; so use full m=11
    Q, lam = E.random_frame(s, 4, seed=5)
    Fo, GQ, gl = fe.objective_grad_fast(Q, lam)
    eps = 1e-6
    # projected (Riemannian) gradient direction on Q is tangent to the Stiefel
    # manifold, so the Euclidean finite difference along it must match the
    # Riemannian directional derivative 2 Re Tr(GQ^H DQ).
    DQ = GQ / np.linalg.norm(GQ)
    Fo_p = fe.objective_grad_fast(Q + eps * DQ, lam, need_grad=False)[0]
    Fo_m = fe.objective_grad_fast(Q - eps * DQ, lam, need_grad=False)[0]
    fd = (Fo_p - Fo_m) / (2 * eps)
    an = 2.0 * float(np.real(np.sum(np.conj(GQ) * DQ)))
    # lam direction
    dl = rng.normal(size=lam.shape)
    dl /= np.linalg.norm(dl)
    Fp = fe.objective_grad_fast(Q, lam + eps * dl, need_grad=False)[0]
    Fm = fe.objective_grad_fast(Q, lam - eps * dl, need_grad=False)[0]
    fd_l = (Fp - Fm) / (2 * eps)
    an_l = float(np.dot(gl, dl))
    rec["gradient_fd"] = {"directional_Q_fd": fd, "directional_Q_analytic": an,
                          "rel_err_Q": abs(fd - an) / max(abs(an), 1e-30),
                          "directional_lam_fd": fd_l, "directional_lam_analytic": an_l,
                          "rel_err_lam": abs(fd_l - an_l) / max(abs(an_l), 1e-30)}
    assert abs(fd - an) / max(abs(an), 1e-30) < 1e-6
    assert abs(fd_l - an_l) / max(abs(an_l), 1e-30) < 1e-6

    # ---- 4. warm conversion from prior candidate at s=d is lossless ----
    prior = E.load_prior_candidates(8)
    assert "w01_r8_r08_best" in prior
    rho0, beta0 = prior["w01_r8_r08_best"]
    v0 = c7sq.verify_ensemble(rho0, beta0)
    Q, lam = E.factor_frame_from_betas(rho0, beta0, 8)
    rho1, beta1, Y = E.frame_to_ensemble(Q, lam)
    v1 = c7sq.verify_ensemble(rho1, beta1)
    rec["warm_conversion_s8"] = {
        "prior_tag": "w01_r8_r08_best",
        "prior_metric": v0["residual_metric"],
        "converted_metric": v1["residual_metric"],
        "prior_cross": v0["cross_product_fro_max"],
        "converted_cross": v1["cross_product_fro_max"],
        "converted_sum": v1["sum_residual"],
        "converted_min_eig_beta": v1["min_eig_beta"],
        "Qorth_err": float(np.max(np.abs(
            np.einsum("mki,mkj->mij", Q.reshape(11, -1, 8).conj(),
                      Q.reshape(11, -1, 8)) - np.eye(8)[None]))),
    }

    # ---- 5. timing benchmark ----
    timings = []
    for (d, s, steps) in [(7, 1, 200), (7, 7, 200), (8, 8, 200), (8, 2, 200)]:
        Q, lam = E.random_frame(s, d, seed=11)
        t0 = time.time()
        res = E.adam_run(Q, lam, steps=steps, lr=0.01, min_lr_ratio=0.01)
        dt = time.time() - t0
        timings.append({"d": d, "s": s, "steps": steps, "sec": dt,
                        "ms_per_step": 1000 * dt / steps,
                        "Fo_start": float(fe.objective_grad_fast(Q, lam, need_grad=False)[0]),
                        "best_Fo": res["best_Fo"],
                        "final_Fo": res["final_Fo"]})
    rec["timings"] = timings
    with open(OUT / "calibration.json", "w") as f:
        json.dump(rec, f, indent=2)
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
