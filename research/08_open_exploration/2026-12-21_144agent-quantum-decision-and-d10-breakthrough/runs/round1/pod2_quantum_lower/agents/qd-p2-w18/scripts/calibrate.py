#!/usr/bin/env python3
"""Calibration: finite-difference validation of the block-frame gradients,
exactness of the diagonal-only (empty-graph) m=11 initial ensembles, and the
classical m=10 independent-set code."""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import homotopy_lib as H
import c7sq


def fd_gradient_check(d=3, K=3, m=5, seed=1, Mw=None, verbose=True):
    rng = np.random.default_rng(seed)
    Z = rng.normal(size=(m, H.NV * K, d)) + 1j * rng.normal(size=(m, H.NV * K, d))
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    Q = (U @ Vh).reshape(m, H.NV, K, d)
    theta = rng.normal(size=d) * 0.3
    if Mw is None:
        Mw = 0.3 * H.IDENT + 0.7 * H.OFF
    F, GQ, gth, diag = H.objective_grad(Q, theta, Mw)
    assert abs(H.stiefel_violation(Q)) < 1e-12
    # Q gradient: dF = 2 Re sum conj(G_Q) * dQ
    errs = []
    for _ in range(6):
        dQ = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
        # project to tangent so Q+t dQ stays (to first order) on Stiefel
        dQt = H.stiefel_project(Q, dQ)
        eps = 1e-6
        Fp, _, _, _ = H.objective_grad(Q + eps * dQt, theta, Mw, need_grad=False)
        Fm, _, _, _ = H.objective_grad(Q - eps * dQt, theta, Mw, need_grad=False)
        fd = (Fp - Fm) / (2 * eps)
        an = 2.0 * float(np.real(np.sum(GQ.conj() * dQt)))
        errs.append((fd, an, abs(fd - an) / max(abs(fd), 1e-30)))
    # theta gradient
    dth = rng.normal(size=d)
    eps = 1e-6
    Fp, _, _, _ = H.objective_grad(Q, theta + eps * dth, Mw, need_grad=False)
    Fm, _, _, _ = H.objective_grad(Q, theta - eps * dth, Mw, need_grad=False)
    fd_th = (Fp - Fm) / (2 * eps)
    an_th = float(np.dot(gth, dth))
    th_rel = abs(fd_th - an_th) / max(abs(fd_th), 1e-30)
    out = {
        "d": d, "K": K, "m": m,
        "F": F,
        "Q_rel_errs": [float(e[2]) for e in errs],
        "Q_fd_an": [(float(e[0]), float(e[1])) for e in errs],
        "theta_fd": float(fd_th), "theta_an": float(an_th),
        "theta_rel_err": float(th_rel),
        "max_Q_rel_err": float(max(e[2] for e in errs)),
    }
    if verbose:
        print(json.dumps(out, indent=1))
    return out


def check_diagonal_init(d=5, K=None, seed=3, mode="independent", m=11):
    if K is None:
        K = d
    Q, theta = H.init_diagonal(m=m, d=d, K=K, seed=seed, mode=mode)
    Fdiag, _, _, diag = H.objective_grad(Q, theta, H.IDENT)
    au = H.audit(Q, theta)
    out = {
        "d": d, "K": K, "mode": mode, "seed": seed,
        "F_diag_mask": float(Fdiag),
        "stiefel_violation": H.stiefel_violation(Q),
        "min_eig_A": float(diag["min_eig_A"]),
        "sum_residual": au["sum_residual"],
        "cross_product_fro_max_fullM": au["cross_product_fro_max"],
        "Fo_trace_fullM": au["Fo_trace"],
        "min_eig_beta": au["min_eig_beta"],
        "min_eig_rho": au["min_eig_rho"],
        "hermiticity_beta_max": au["hermiticity_beta_max"],
        "rho_fro": au["rho_fro"],
    }
    print(json.dumps(out, indent=1))
    return out


def check_classical_m10():
    indep = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)
    ok = True
    for a in range(10):
        for b in range(a + 1, 10):
            if c7sq.confusable(c7sq.VERT[indep[a]], c7sq.VERT[indep[b]]):
                ok = False
    # find a maximum independent set greedily / verify size 10
    rho = np.ones((1, 1), dtype=np.complex128)
    betas = np.zeros((10, H.NV, 1, 1), dtype=np.complex128)
    for i in range(10):
        betas[i, indep[i], 0, 0] = 1.0
    au = c7sq.verify_ensemble(rho, betas)
    # also block-frame embedding K=1, d=1 at t=0
    Q = np.zeros((10, H.NV, 1, 1), dtype=np.complex128)
    for i in range(10):
        Q[i, indep[i], 0, 0] = 1.0
    out = {"indep": indep.tolist(), "pairwise_nonconfusable": bool(ok),
           "verify_m10": {k: au[k] for k in ("sum_residual", "cross_product_fro_max",
                                               "residual_metric", "min_eig_beta",
                                               "feasible_numeric_1e-12")},
           "size": len(indep)}
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    t0 = time.time()
    res = {}
    res["classical_m10"] = check_classical_m10()
    res["diag_init_d3"] = check_diagonal_init(d=3, seed=3, mode="same")
    res["diag_init_d5_indep"] = check_diagonal_init(d=5, seed=11, mode="independent")
    res["diag_init_d7_same"] = check_diagonal_init(d=7, seed=5, mode="same")
    res["grad_d3_same"] = fd_gradient_check(d=3, K=3, m=5, seed=1, Mw=H.mask_from_w(0.5))
    res["grad_d3_K1"] = fd_gradient_check(d=3, K=1, m=4, seed=2, Mw=H.mask_from_w(0.5))
    res["grad_d4_randomMw"] = fd_gradient_check(d=4, K=4, m=4, seed=4, Mw=H.mask_from_w(0.9))
    # small Adam smoke test at t=0 then w=0.05, d=3
    Q, theta = H.init_diagonal(m=11, d=3, K=3, seed=7, mode="independent")
    st = H.adam_stage(Q, theta, H.IDENT, steps=20, lr=0.02, log_every=10, verbose=True,
                      eval_audit_every=10)
    res["adam_smoke_t0"] = {"F_end": st["F_end"], "elapsed": st["elapsed_sec"],
                             "min_eig_A": st["history"][-1]["min_eig_A"]}
    st2 = H.adam_stage(st["Q"], st["theta"], H.mask_from_w(0.05), steps=30, lr=0.02,
                       log_every=10, verbose=True, eval_audit_every=15)
    res["adam_smoke_w005"] = {"F_end": st2["F_end"], "elapsed": st2["elapsed_sec"]}
    res["total_sec"] = time.time() - t0
    H.write_json(H.OUT_DIR / "calibration.json", res)
    print("saved calibration.json, total", time.time() - t0)
