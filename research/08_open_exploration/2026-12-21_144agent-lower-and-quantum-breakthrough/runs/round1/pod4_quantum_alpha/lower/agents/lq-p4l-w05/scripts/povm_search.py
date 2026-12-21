#!/usr/bin/env python3
"""povm_search.py -- direct general-POVM exact-sum search (c), with all
A_i^u >= 0, sum_u A_i^u = I_r, rho=diag(lam) and objective
    O = 2 sum_{i<j} sum_{u,v} M_uv || A_i^u rho A_j^v ||_F^2 .
Parametrisation: X_i^u = L_i^u L_i^{u*}, S_i=sum_u X_i^u,
A_i^u = S_i^{-1/2} X_i^u S_i^{-1/2};  L lower triangular.
This covers the general PSD beta ensemble via beta_i^u = rho^{1/2} A_i^u rho^{1/2}.
L-BFGS-B with analytic gradient (validated in test_gradients.py).
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys
import time
import warnings

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import searchlib as sl

ROOT = os.path.dirname(HERE)
COMMON = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "common")


def random_povm(r, rng, real=False, scale=0.5):
    """Random exact-sum POVM A (NV,r,r) and a random rho."""
    m = 1
    # build via L of shape (NV,r,r)
    Z = rng.normal(size=(sl.NV, r, r))
    if not real:
        Z = Z + 1j * rng.normal(size=(sl.NV, r, r))
    L = np.zeros_like(Z)
    for a in range(r):
        L[:, a, a] = np.abs(Z[:, a, a]) * scale + 0.05
        for b in range(a):
            L[:, a, b] = Z[:, a, b] * scale
    X = L @ np.swapaxes(L.conj(), -1, -2) if not real else L @ np.swapaxes(L, -1, -2)
    S = X.sum(axis=0)
    w, V = np.linalg.eigh(0.5 * (S + S.conj().T))
    Y = (V * (np.maximum(w, 1e-14) ** -0.5)[None, :]) @ V.conj().T
    A = Y @ X @ Y
    A = 0.5 * (A + np.swapaxes(A.conj(), -1, -2))
    return A


def rank_one_A_from_Q(Q, r):
    """A_i^u = q_i^u q_i^{u*} for Q_i (NV x r) isometry."""
    Q = np.asarray(Q)
    A = Q[:, :, :, None] * Q[:, :, None, :].conj()
    return A


def initial_params(params, job, rng):
    r = params.r; real = params.real; m = 11
    init = job.get("init", "random")
    if init == "random":
        L = params.random_L(rng, scale=float(job.get("scale", 0.4)))
        w = rng.dirichlet(np.full(r, 0.8))
        lam = np.sqrt(w); lam /= lam.sum()  # softmax uses ratios only; normalize arbitrary
        # our lam parameter is actual lambda=diag rho; ensure sum1
        lam = w / w.sum()
        return params.pack(L, lam)
    if init in ("warm_m10", "warm_dup"):
        Q10, lam10 = sl.classical_m10_block(r, 1)  # K=1
        if real:
            Q10 = [np.real(q).copy() for q in Q10]
        A = np.zeros((m, sl.NV, r, r), dtype=np.complex128 if not real else np.float64)
        A[:10] = rank_one_A_from_Q(Q10, r)
        A[10] = random_povm(r, rng, real=real)
        if init == "warm_dup":
            # perturb message 10 slightly (blend with random POVM)
            A[10] = 0.6 * A[10] + 0.4 * random_povm(r, rng, real=real)
        lam = (lam10 ** 2)
        lam = lam / lam.sum()
        return params.from_A(A, lam)
    if init == "warm_block":
        path = job["prior"]
        z = np.load(path)
        Q = z["Q"]; lamQ = z["lam"]; K = int(z["K"]); rr = int(z["r"])
        if rr != r:
            raise ValueError("prior r mismatch")
        rho, betas = sl.block_to_beta(Q, lamQ, K)
        lams = np.real(np.diag(rho))
        lams = np.maximum(lams, 1e-14); lams /= lams.sum()
        rhohalf = np.sqrt(lams)
        inv = 1.0 / rhohalf
        A = betas * inv[None, None, :, None] * inv[None, None, None, :]
        # add jitter to avoid rank-deficiency in Cholesky
        if job.get("jitter", 0.0) > 0:
            A = A + float(job["jitter"]) * np.eye(r)[None, None, :, :] / sl.NV
            A = A / A.sum(axis=1, keepdims=True)
        return params.from_A(A, lams)
    raise ValueError(init)


def run_one(job):
    t0 = time.time()
    r = int(job["r"]); real = bool(job.get("real", False)); seed = int(job["seed"])
    rng = np.random.default_rng(seed)
    params = sl.POVMParams(11, r, real=real)
    p0 = initial_params(params, job, rng)
    maxiter = int(job.get("maxiter", 250))
    maxfun = int(job.get("maxfun", 400))
    calls = {"n": 0, "best": float("inf")}

    def fun(p):
        O, g = sl.povm_obj_grad_fast(p, params, need_grad=True)
        calls["n"] += 1
        if O < calls["best"]:
            calls["best"] = float(O)
        return O, g

    O0, _ = fun(p0)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        res = minimize(fun, p0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxfun": maxfun,
                                "ftol": 1e-15, "gtol": 1e-11,
                                "maxcor": int(job.get("maxcor", 25)),
                                "maxls": 50})
    O1, _ = sl.povm_obj_grad_fast(res.x, params, need_grad=False)
    L, lam = params.unpack(res.x)
    X = np.matmul(L, L.conj().transpose(0, 1, 3, 2)) if not real else np.matmul(L, L.transpose(0, 1, 3, 2))
    S = X.sum(axis=1)
    Y = []
    for i in range(11):
        w, V, Yi = sl._eig_inv_sqrt(S[i]); Y.append(Yi)
    Y = np.asarray(Y)[:, None, :, :]
    A = np.matmul(np.matmul(Y, X), Y)
    rho = np.diag(lam)
    rhohalf = np.diag(np.sqrt(lam))
    betas = rhohalf[None, None, :, :] @ A @ rhohalf[None, None, :, :]
    sys.path.insert(0, COMMON)
    import c7sq
    ver = c7sq.verify_ensemble(rho.astype(np.complex128), betas.astype(np.complex128))
    rec = {
        "r": r, "real": real, "seed": seed, "init": job.get("init", "random"),
        "O0": float(O0), "O_final": float(O1), "best_O_during": calls["best"],
        "nit": int(getattr(res, "nit", -1)), "nfev": int(calls["n"]),
        "status": int(res.status), "message": str(res.message),
        "lam": [float(x) for x in lam],
        "verify": {k: ver[k] for k in (
            "sum_residual", "cross_product_fro_max", "residual_metric",
            "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")},
        "seconds": round(time.time() - t0, 3),
    }
    if job.get("save_arrays", False) or O1 < 1e-8:
        rec["arrays"] = {"A": A.astype(np.complex128), "lam": lam.astype(np.float64)}
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init", default="random")
    ap.add_argument("--prior", default=None)
    ap.add_argument("--maxiter", type=int, default=250)
    ap.add_argument("--maxfun", type=int, default=400)
    ap.add_argument("--scale", type=float, default=0.4)
    ap.add_argument("--jitter", type=float, default=0.0)
    ap.add_argument("--json", default=None)
    ap.add_argument("--save-npz", default=None)
    args = ap.parse_args()
    job = {"r": args.r, "real": args.real, "seed": args.seed, "init": args.init,
           "prior": args.prior, "maxiter": args.maxiter, "maxfun": args.maxfun,
           "scale": args.scale, "jitter": args.jitter, "save_arrays": True}
    rec = run_one(job)
    arr = rec.pop("arrays", None)
    if args.save_npz and arr is not None:
        np.savez(args.save_npz, A=arr["A"], lam=arr["lam"], r=args.r)
        rec["npz"] = os.path.abspath(args.save_npz)
    print(json.dumps(rec, indent=2))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(rec, fh, indent=2)


if __name__ == "__main__":
    main()
