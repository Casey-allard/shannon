#!/usr/bin/env python3
"""Validate frame9.py: dense vs fast objective, analytic vs finite-diff grads,
penalty-L-BFGSB gradient, seed structure, c7sq.verify_ensemble consistency."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frame9 as f9  # noqa: E402

PRIOR_COMMON = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
                "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
                "runs/round2/pod4_lower_round2/common")
sys.path.insert(0, PRIOR_COMMON)
import c7sq  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")


def report(name, obj):
    print(name, json.dumps(obj, sort_keys=True))


def main():
    os.makedirs(OUT, exist_ok=True)
    log = {}
    # 1. fast vs dense objective
    for real in (False, True):
        for K in (1, 2, 3):
            Q, lam = f9.seed_random(11, K, 9, seed=3, real=real)
            Fo, _, _ = f9.objective_grad(Q, lam)
            Fd = f9.objective_dense(Q, lam)
            rel = abs(Fo - Fd) / max(abs(Fd), 1e-300)
            assert rel < 1e-11, (real, K, Fo, Fd, rel)
            log[f"fast_vs_dense_real{real}_K{K}"] = {"Fo": Fo, "dense": Fd, "rel": rel}
    report("fast_vs_dense", "OK")

    # 2. finite difference gradient wrt Q (tangent) and lam
    for real in (False, True):
        Q, lam = f9.seed_random(11, 2, 9, seed=5, real=real)
        Fo, GQ, gl = f9.objective_grad(Q, lam)
        rng = np.random.default_rng(1)
        dtype = np.float64 if real else np.complex128
        if real:
            D = rng.normal(size=Q.shape).astype(dtype)
        else:
            D = (rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)).astype(dtype)
        D = f9.tangent_project(Q, D)
        D = D / np.linalg.norm(D)
        eps = 1e-6
        Qp = f9.orthonormalize_Q(Q + eps * D, dtype=dtype)
        Qm = f9.orthonormalize_Q(Q - eps * D, dtype=dtype)
        Fp = f9.objective_grad(Qp, lam, need_grad=False)[0]
        Fm = f9.objective_grad(Qm, lam, need_grad=False)[0]
        # at first order Q+-eps D differs from polar by O(eps^2)
        dirderiv_fd = (Fp - Fm) / (2 * eps)
        dirderiv_an = float(2.0 * np.sum((np.conj(GQ) * D).real))
        rel = abs(dirderiv_fd - dirderiv_an) / max(abs(dirderiv_an), 1e-14)
        assert rel < 2e-5, (real, dirderiv_fd, dirderiv_an, rel)
        Dl = rng.normal(size=lam.shape)
        Fp = f9.objective_grad(Q, lam + eps * Dl, need_grad=False)[0]
        Fm = f9.objective_grad(Q, lam - eps * Dl, need_grad=False)[0]
        fd = (Fp - Fm) / (2 * eps)
        an = float(np.dot(gl, Dl))
        rel2 = abs(fd - an) / max(abs(an), 1e-14)
        assert rel2 < 2e-5, (real, fd, an, rel2)
        log[f"gradcheck_real{real}"] = {"Q_rel": rel, "lam_rel": rel2}
    report("gradcheck_manifold", "OK")

    # 2b. residual-aligned R objective: direct vs fast and finite differences
    for real in (False, True):
        Q, lam = f9.seed_random(4, 1, 3, seed=2, real=real)
        R, GR, glR = f9.objective_grad_R(Q, lam)
        rho, betas, _ = f9.frame_to_betas(Q, lam)
        Rd = 0.0
        for i in range(4):
            for j in range(i + 1, 4):
                for u in range(f9.NV):
                    for v in range(f9.NV):
                        if f9.M[u, v]:
                            Rd += float(np.sum(np.abs(betas[i, u] @ betas[j, v]) ** 2))
        assert abs(R - Rd) / max(Rd, 1e-300) < 1e-12
        rng = np.random.default_rng(3)
        D = rng.normal(size=Q.shape) + (0 if real else 1j * rng.normal(size=Q.shape))
        D = f9.tangent_project(Q, D)
        D = D / np.linalg.norm(D)
        eps = 1e-6
        Qp = f9.orthonormalize_Q(Q + eps * D)
        Qm = f9.orthonormalize_Q(Q - eps * D)
        fd = (f9.objective_grad_R(Qp, lam, need_grad=False)[0]
              - f9.objective_grad_R(Qm, lam, need_grad=False)[0]) / (2 * eps)
        an = float(2.0 * np.sum((np.conj(GR) * D).real))
        relR = abs(fd - an) / max(abs(an), 1e-30)
        Dl = rng.normal(size=lam.shape)
        fdl = (f9.objective_grad_R(Q, lam + eps * Dl, need_grad=False)[0]
               - f9.objective_grad_R(Q, lam - eps * Dl, need_grad=False)[0]) / (2 * eps)
        anl = float(np.dot(glR, Dl))
        relRl = abs(fdl - anl) / max(abs(anl), 1e-30)
        assert relR < 2e-5 and relRl < 2e-5, (real, relR, relRl)
        log[f"gradcheck_R_real{real}"] = {"direct_rel": abs(R - Rd) / max(Rd, 1e-300),
                                          "Q_rel": relR, "lam_rel": relRl}
    report("gradcheck_R", "OK")

    # 3. penalty objective gradient finite difference (small)
    for real in (False, True):
        m, K, r = 4, 2, 3
        rng = np.random.default_rng(2)
        dtype = np.float64 if real else np.complex128
        shape = (m, f9.NV * K, r)
        if real:
            W = rng.normal(size=shape).astype(dtype)
        else:
            W = (rng.normal(size=shape) + 1j * rng.normal(size=shape)).astype(dtype)
        x = f9._pack(W, dtype)
        f0, g0, info = f9.penalty_objective_grad(x, shape, dtype, 3.0, 2.0)
        idxs = rng.choice(x.size, 12, replace=False)
        maxrel = 0.0
        for idx in idxs:
            eps = 1e-6
            xp = x.copy(); xp[idx] += eps
            xm = x.copy(); xm[idx] -= eps
            fp = f9.penalty_objective_grad(xp, shape, dtype, 3.0, 2.0)[0]
            fm = f9.penalty_objective_grad(xm, shape, dtype, 3.0, 2.0)[0]
            fd = (fp - fm) / (2 * eps)
            rel = abs(fd - g0[idx]) / max(abs(g0[idx]), 1e-8)
            maxrel = max(maxrel, rel)
        assert maxrel < 3e-5, (real, maxrel)
        log[f"penalty_grad_real{real}"] = maxrel
    report("gradcheck_penalty", "OK")

    # 4. frame_project exact-sum and c7sq verify consistency
    for real in (False, True):
        dtype = np.float64 if real else np.complex128
        Q, lam = f9.seed_random(11, 2, 9, seed=7, real=real)
        rho, betas, Y = f9.frame_to_betas(Q, lam)
        v = c7sq.verify_ensemble(rho, betas)
        # compute c7sq-style W from Q
        X = Q * lam[None, None, None, :]            # (m,49,K,9)
        Wc = np.conj(X)                              # c7sq rows w (not w^*)
        betas2 = np.zeros(betas.shape, dtype=np.complex128)
        for k in range(Wc.shape[2]):
            _, bk = c7sq.frame_to_betas(Wc[:, :, k, :])
            betas2 += bk
        diff = float(np.max(np.abs(betas - betas2)))
        assert diff < 1e-12
        log[f"verify_consistency_real{real}"] = {"max_beta_diff": diff,
                                                 "sum_residual": v["sum_residual"],
                                                 "residual_metric": v["residual_metric"],
                                                 "min_eig_rho": v["min_eig_rho"],
                                                 "min_eig_beta": v["min_eig_beta"]}
    report("verify_consistency", "OK")

    # 5. seed checks
    for name, fn in [
        ("random", lambda real: f9.seed_random(11, 2, 9, 11, real=real)),
        ("dft", lambda real: f9.seed_dft(11, 2, 9, 11, real=real)),
        ("clock", lambda real: f9.seed_clock_shift(11, 2, 9, 11, real=real)),
        ("lovasz", lambda real: f9.seed_lovasz(11, 2, 9, 11, real=real)),
        ("m10", lambda real: f9.seed_m10_classical(11, 2, 9, 11, real=real)),
    ]:
        for real in (False, True):
            Q, lam = fn(real)
            gram = np.einsum("iuka,iukb->iab", np.conj(Q), Q)
            err = float(np.max(np.abs(gram - np.eye(9))))
            Fo = f9.objective_grad(Q, lam, need_grad=False)[0]
            assert err < 1e-10, (name, real, err)
            assert np.isfinite(Fo)
            log[f"seed_{name}_real{real}"] = {"orth_err": err, "Fo": Fo}
    report("seeds", "OK")

    # 6. small L-BFGS-B penalty smoke
    W0 = f9._unpack(f9._pack(f9.seed_random(4, 1, 3, 1)[0].reshape(4, -1, 3), np.complex128), (4, 49, 3), np.complex128)
    r = f9.lbfgsb_raw(W0, mu_sum=50.0, mu_trace=50.0, maxiter=30, dtype=np.complex128)
    Q, lam = f9.frame_project(r["W"], dtype=np.complex128)
    Q = Q.reshape(Q.shape[0], f9.NV, 1, Q.shape[-1])
    rho, betas, _ = f9.frame_to_betas(Q, lam)
    v = c7sq.verify_ensemble(rho, betas)
    log["lbfgsb_smoke"] = {"Fo_before": f9.objective_grad(f9.seed_random(4, 1, 3, 1)[0], np.ones(3) / np.sqrt(3), need_grad=False)[0],
                           "Fo_after": f9.objective_grad(Q, lam, need_grad=False)[0],
                           "nit": r["nit"], "sum_residual": v["sum_residual"],
                           "residual_metric": v["residual_metric"], "info": r["info"]}
    assert v["sum_residual"] < 1e-12
    report("lbfgsb_smoke", json.dumps(log["lbfgsb_smoke"], sort_keys=True))

    with open(os.path.join(OUT, "validate_engine.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    print("ALL VALIDATION PASSED")


if __name__ == "__main__":
    main()
