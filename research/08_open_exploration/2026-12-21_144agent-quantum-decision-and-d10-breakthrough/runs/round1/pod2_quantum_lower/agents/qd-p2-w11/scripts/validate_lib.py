#!/usr/bin/env python3
"""Finite-difference validation of lib_d10 objective/gradient and audit."""
import os
import sys
import json
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib_d10 as L


def fd_check(m=11, s=2, r=10, seed=0):
    rng = np.random.default_rng(seed)
    Q = L.random_Q(m, s, r, seed=1234 + seed)
    theta = rng.normal(size=r) * 0.3
    Fo, GQ, gt = L.objective_grad(Q, theta)
    lam, rho, betas, W = L.frame_to_arrays(Q, theta)
    Fo_d = L.dense_Fo(W)
    Fo_fast, _, _ = L.objective_grad(Q, theta, need_grad=False)
    # random complex tangent-like direction (no need for tangent for FD)
    dQ = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    dQ *= 1e-6 / np.linalg.norm(dQ)
    Qp = Q + dQ
    Fp, _, _ = L.objective_grad(Qp, theta, need_grad=False)
    Fm, _, _ = L.objective_grad(Q - dQ, theta, need_grad=False)
    fd_Q = (Fp - Fm) / 2
    an_Q = float(np.sum((np.conj(GQ) * dQ).real))
    dtheta = rng.normal(size=r) * 1e-6
    Ftp, _, _ = L.objective_grad(Q, theta + dtheta, need_grad=False)
    Ftm, _, _ = L.objective_grad(Q, theta - dtheta, need_grad=False)
    fd_t = (Ftp - Ftm) / 2
    an_t = float(np.dot(gt, dtheta))
    # Riemannian tangent check: perturb along tangent direction
    Gt = L.tangent_project(Q, GQ)
    dQt = Gt * (1e-6 / max(np.linalg.norm(Gt), 1e-300))
    Fp2, _, _ = L.objective_grad(Q + dQt, theta, need_grad=False)
    an_tan = float(np.sum((np.conj(GQ) * dQt).real))
    out = {
        "s": s, "r": r, "Fo_fast": Fo_fast, "Fo_dense": Fo_d,
        "Fo_rel_diff": abs(Fo_fast - Fo_d) / max(abs(Fo_d), 1e-300),
        "fd_Q": fd_Q, "an_Q": an_Q,
        "grad_Q_rel_err": abs(fd_Q - an_Q) / max(abs(an_Q), 1e-300),
        "fd_theta": fd_t, "an_theta": an_t,
        "grad_theta_rel_err": abs(fd_t - an_t) / max(abs(an_t), 1e-300),
        "tangent_dir_an": an_tan,
        "fd_Q_non_tangent_note": "direction is not restricted to Stiefel tangent, plain Euclidean FD",
    }
    return out


def main():
    outdir = os.path.join(os.path.dirname(HERE), "outputs")
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    results = []
    for s in (1, 2, 4, 10):
        results.append(fd_check(s=s, r=10, seed=s))
    # small correctness: m=10 trivial blocking? Use known m=10 classical calibration:
    # identity-like seed check only for constraint exactness.
    rng = np.random.default_rng(7)
    Q = L.random_Q(11, 1, 10, 42)
    theta = np.log(np.abs(rng.normal(size=10)) + 0.1)
    t1 = time.time()
    for _ in range(50):
        Fo, Gt, gt = L.Fo_grad_riemann(Q, theta)
    t2 = time.time()
    summary = {"fd": results, "time_per_eval_grad_riemann_s": (t2 - t1) / 50.0,
               "audit_sample": None}
    audit, rho, betas, W = L.audit_frame(Q, theta)
    summary["audit_sample"] = {k: v for k, v in audit.items() if k != "theta"}
    with open(os.path.join(outdir, "validation.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2)[:3000])


if __name__ == "__main__":
    main()
