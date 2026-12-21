#!/usr/bin/env python3
"""Validate the qd-p2-w19 block-frame engine against dense formulas,
finite differences, the classical m=10 control, and prior candidate arrays."""
from __future__ import annotations

import json
import time

import numpy as np

import searchlib as S


def dense_Fo(rho, betas):
    """2 sum_{i<j} sum_{u,v} M[u,v] Tr(beta_i^u beta_j^v) (dense reference)."""
    m = betas.shape[0]
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            P = betas[i] @ betas[j]          # contract last/first? do explicit
            # Tr over matrix products: sum_{u,v} M[u,v] Tr(B_i^u B_j^v)
            T = np.einsum("uab,vba,uv->", betas[i], betas[j], S.M)
            Fo += 2.0 * float(T.real)
    return Fo


def main():
    rng = np.random.default_rng(20261221)
    out = {"agent": "qd-p2-w19", "checks": {}}

    # ---- 1. gradient finite differences, r=4 ---------------------------------
    r = 4
    Z = rng.normal(size=(11, 49, r, r)) + 1j * rng.normal(size=(11, 49, r, r))
    Q = S.orthonormalize_batch(Z)
    lam = rng.dirichlet(np.ones(r))
    lam = np.sqrt(lam)
    Fo0, GQ, gl = S.objective_grad(Q, lam)
    # random real direction in Q, projected to the Stiefel tangent space
    D = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    Qf = Q.reshape(Q.shape[0], -1, r)
    Df = D.reshape(D.shape[0], -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Df)
    Gram = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    D = (Df - np.matmul(Qf, Gram)).reshape(Q.shape)
    eps = 1e-6
    Fp = S.objective_grad(Q + eps * D, lam, need_grad=False)[0]
    Fm = S.objective_grad(Q - eps * D, lam, need_grad=False)[0]
    fd = (Fp - Fm) / (2 * eps)
    an = 2.0 * float(np.real(np.sum(GQ.conj() * D)))
    # lam direction
    dl = rng.normal(size=r)
    Fp = S.objective_grad(Q, lam + eps * dl, need_grad=False)[0]
    Fm = S.objective_grad(Q, lam - eps * dl, need_grad=False)[0]
    fd_l = (Fp - Fm) / (2 * eps)
    an_l = float(np.dot(gl, dl))
    out["checks"]["finite_diff_Q"] = {
        "Fo0": float(Fo0), "fd": float(fd), "analytic": float(an),
        "abs_err": float(abs(fd - an)),
        "rel_err": float(abs(fd - an) / max(abs(an), 1e-30)),
        "pass": bool(abs(fd - an) <= 2e-6 * max(1.0, abs(an))),
    }
    out["checks"]["finite_diff_lam"] = {
        "fd": float(fd_l), "analytic": float(an_l),
        "abs_err": float(abs(fd_l - an_l)),
        "rel_err": float(abs(fd_l - an_l) / max(abs(an_l), 1e-30)),
        "pass": bool(abs(fd_l - an_l) <= 2e-6 * max(1.0, abs(an_l))),
    }

    # ---- 2. dense objective equivalence, r=3..6 ------------------------------
    dense_checks = []
    for rr in (3, 4, 6):
        Z = rng.normal(size=(11, 49, rr, rr)) + 1j * rng.normal(size=(11, 49, rr, rr))
        Q = S.orthonormalize_batch(Z)
        lam = rng.dirichlet(np.ones(rr))
        lam = np.sqrt(lam)
        Fo = S.objective_grad(Q, lam, need_grad=False)[0]
        rho, betas = S.ensemble_from_Q(Q, lam)
        Fd = dense_Fo(rho, betas)
        v = S.official_residual(rho, betas)
        dense_checks.append({
            "r": rr, "Fo_fast": float(Fo), "Fo_dense": float(Fd),
            "abs_diff": float(abs(Fo - Fd)),
            "sum_residual": v["sum_residual"],
            "pass": bool(abs(Fo - Fd) <= 1e-9 * max(1.0, abs(Fd))),
        })
    out["checks"]["dense_objective"] = dense_checks

    # ---- 2b. F2 objective: dense equivalence and finite differences ----------
    rr = 4
    Z = rng.normal(size=(11, 49, 2, rr)) + 1j * rng.normal(size=(11, 49, 2, rr))
    Q = S.orthonormalize_batch(Z)
    lam = np.sqrt(rng.dirichlet(np.ones(rr)))
    F2, GQ, gl = S.f2_objective_grad(Q, lam)
    rho, betas = S.ensemble_from_Q(Q, lam)
    B2 = betas @ betas
    F2d = 0.0
    for i in range(11):
        for j in range(i + 1, 11):
            F2d += float(np.einsum("uab,vba,uv->", B2[i], B2[j], S.M).real)
    D = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    Qf = Q.reshape(Q.shape[0], -1, rr)
    Df = D.reshape(D.shape[0], -1, rr)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Df)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    D = (Df - np.matmul(Qf, G)).reshape(Q.shape)
    eps = 1e-6
    fdq = (S.f2_objective_grad(Q + eps * D, lam, need_grad=False)[0] -
           S.f2_objective_grad(Q - eps * D, lam, need_grad=False)[0]) / (2 * eps)
    anq = 2.0 * float(np.real(np.sum(GQ.conj() * D)))
    dl = rng.normal(size=rr)
    fdl = (S.f2_objective_grad(Q, lam + eps * dl, need_grad=False)[0] -
           S.f2_objective_grad(Q, lam - eps * dl, need_grad=False)[0]) / (2 * eps)
    anl = float(np.dot(gl, dl))
    out["checks"]["f2_dense_and_gradient"] = {
        "F2_fast": float(F2), "F2_dense": float(F2d),
        "dense_abs_diff": float(abs(F2 - F2d)),
        "fd_Q": float(fdq), "analytic_Q": float(anq),
        "Q_rel_err": float(abs(fdq - anq) / max(abs(anq), 1e-30)),
        "fd_lam": float(fdl), "analytic_lam": float(anl),
        "lam_rel_err": float(abs(fdl - anl) / max(abs(anl), 1e-30)),
        "pass": bool(abs(F2 - F2d) <= 1e-10 * max(1.0, abs(F2d)) and
                     abs(fdq - anq) <= 2e-6 * max(1.0, abs(anq)) and
                     abs(fdl - anl) <= 2e-6 * max(1.0, abs(anl))),
    }

    # ---- 3. classical m=10 control: Fo = 0 exactly ---------------------------
    m10_checks = []
    for rr in (1, 3, 7, 11):
        W = np.zeros((10, 49, rr), dtype=np.complex128)
        v = np.ones(rr, dtype=np.complex128) / np.sqrt(rr)
        for i, idx in enumerate(S.INDEP10):
            W[i, idx, :] = v
        Q, lam = S.state_from_W(W, rr, eps=0.0)
        # state_from_W gives K=r; evaluate m=10
        Fo = S.objective_grad(Q, lam, need_grad=False)[0]
        rho, betas = S.ensemble_from_Q(Q, lam)
        vv = S.official_residual(rho, betas)
        m10_checks.append({
            "r": rr, "Fo": float(Fo), "residual_metric": vv["residual_metric"],
            "sum_residual": vv["sum_residual"], "min_eig_beta": vv["min_eig_beta"],
            "pass": bool(Fo < 1e-20 and vv["residual_metric"] < 1e-11),
        })
    out["checks"]["classical_m10_control"] = m10_checks

    # ---- 4. prior array conversion roundtrip ---------------------------------
    table_path = S.OUT / "prior_best_by_rank.json"
    roundtrip = []
    if table_path.exists():
        with open(table_path) as f:
            tab = json.load(f)
        for rr in (3, 5, 9, 11):
            if str(rr) not in tab:
                continue
            rec = tab[str(rr)]["best"]
            z = S.load_npz_arrays(rec["path"])
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
            v0 = S.official_residual(rho, betas)
            Q, lam = S.state_from_betas(rho, betas, rr)
            Fo = S.objective_grad(Q, lam, need_grad=False)[0]
            rho2, betas2 = S.ensemble_from_Q(Q, lam)
            v1 = S.official_residual(rho2, betas2)
            dense_ref = dense_Fo(rho2, betas2)
            roundtrip.append({
                "r": rr, "source": rec["path"],
                "source_residual": v0["residual_metric"],
                "converted_residual": v1["residual_metric"],
                "Fo_fast": float(Fo), "Fo_dense": float(dense_ref),
                "pass": bool(abs(v0["residual_metric"] - v1["residual_metric"]) <=
                             1e-6 * max(v0["residual_metric"], 1e-12) + 1e-14),
            })
    out["checks"]["prior_conversion_roundtrip"] = roundtrip

    # ---- 5. timing of Adam steps ---------------------------------------------
    timing = []
    for rr in (3, 5, 7, 9, 11):
        Q, lam = S.random_stiefel_seed(rr, np.random.default_rng(100 + rr))
        t0 = time.time()
        S.adam_run(Q, lam, steps=5, lr=0.03)
        dt = (time.time() - t0) / 5.0
        timing.append({"r": rr, "K": rr, "sec_per_adam_step": float(dt)})
    out["checks"]["timing"] = timing

    # ---- 6. determinism: repeated Adam run identical -------------------------
    Q, lam = S.random_stiefel_seed(4, np.random.default_rng(7))
    a = S.adam_run(Q, lam, steps=8, lr=0.03)
    b = S.adam_run(Q, lam, steps=8, lr=0.03)
    out["checks"]["determinism"] = {
        "Fo_best_a": a["best_Fo"], "Fo_best_b": b["best_Fo"],
        "max_Q_diff": float(np.max(np.abs(a["Q"] - b["Q"]))),
        "pass": bool(np.max(np.abs(a["Q"] - b["Q"])) == 0.0),
    }

    all_pass = True
    for k, v in out["checks"].items():
        if isinstance(v, dict) and "pass" in v:
            all_pass &= bool(v["pass"])
        elif isinstance(v, list):
            for item in v:
                if isinstance(item, dict) and "pass" in item:
                    all_pass &= bool(item["pass"])
    out["all_pass"] = bool(all_pass)
    S.write_json(S.OUT / "engine_validation.json", out)
    print(json.dumps(out, indent=2))
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
