#!/usr/bin/env python3
"""r2_polish.py -- Round-2 continuation / perturbation / warm-start search in
the exact-sum general-POVM parametrisation (r=2..8).

Loads a numerical near-candidate (round-1 own POVM A/lam, or beta ensemble from
W02/W07/W11, or Q/lam frame from W01), converts it to the exact-sum diagonal-rho
POVM coordinates A_i^u = U^* rho^{-1/2} beta_i^u rho^{-1/2} U, packs lower
Cholesky factors L, and runs L-BFGS-B with analytic gradients.

Saved outputs are numerical near-candidates only. A common.save_candidate
manifest is emitted ONLY if all independent verify_ensemble residuals are
< 1e-12 (none expected at wrap time).
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import sys
import time
import warnings

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
LOWER = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(LOWER, "common"))
import searchlib as sl
import c7sq


def _sym(A):
    return 0.5 * (A + A.conj().transpose(0, 1, 3, 2))


def load_near_candidate(path, r, real=False):
    """Return diagonal-rho exact-sum POVM A (11,49,r,r) and lam (r,)."""
    z = np.load(path)
    keys = set(z.files)
    if "betas" in keys:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        tr = float(np.real(np.trace(rho)))
        rho = rho / tr
        betas = betas / tr
        w, V = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        w = np.maximum(w, 0.0)
        lam = w / w.sum()
        inv = 1.0 / np.sqrt(np.maximum(w, 1e-300))
        irh = (V * inv[None, :]) @ V.conj().T
        rh = (V * np.sqrt(w)[None, :]) @ V.conj().T
        A = irh[None, None, :, :] @ betas @ irh[None, None, :, :]
        # conjugate into the eigenbasis of rho
        A = np.einsum("ab,iubc,cd->iuad", V.conj().T, A, V, optimize=True)
    elif "A" in keys and "rho" in keys:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        A = np.asarray(z["A"], dtype=np.complex128)
        tr = float(np.real(np.trace(rho)))
        rho = rho / tr; A = A / tr
        w, V = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        lam = np.maximum(w, 0.0); lam = lam / lam.sum()
        A = np.einsum("ab,iubc,cd->iuad", V.conj().T, A, V, optimize=True)
    elif "Q" in keys:
        Q = np.asarray(z["Q"], dtype=np.complex128)
        A = Q[:, :, :, None] * Q[:, :, None, :].conj()
        rho = np.asarray(z["rho"], dtype=np.complex128)
        tr = float(np.real(np.trace(rho)))
        rho = rho / tr; A = A / tr
        w, V = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        lam = np.maximum(w, 0.0); lam = lam / lam.sum()
        A = np.einsum("ab,iubc,cd->iuad", V.conj().T, A, V, optimize=True)
    elif "Y" in keys:
        Y = np.asarray(z["Y"], dtype=np.complex128)
        betas = np.einsum("iuka,iulb->iukl", Y, Y.conj(), optimize=True) if Y.ndim == 4 else None
        rho = np.asarray(z["rho"], dtype=np.complex128)
        # Y is (m,49,r,s): beta_i^u = sum_k Y[i,u,:,k] Y^* -> (m,49,r,r)
        if Y.ndim == 4:
            betas = np.einsum("iuka,iula->iukl", Y, Y.conj(), optimize=True)
        rho = rho / float(np.real(np.trace(rho)))
        betas = betas / float(np.real(np.trace(np.asarray(z["rho"]))))
        w, V = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        w = np.maximum(w, 0.0); lam = w / w.sum()
        irh = (V * (1.0 / np.sqrt(np.maximum(w, 1e-300)))[None, :]) @ V.conj().T
        A = irh[None, None, :, :] @ betas @ irh[None, None, :, :]
        A = np.einsum("ab,iubc,cd->iuad", V.conj().T, A, V, optimize=True)
    else:
        raise ValueError("unrecognised npz keys %s" % sorted(keys))
    A = _sym(A)
    if real:
        if np.max(np.abs(A.imag)) > 1e-6:
            raise ValueError("real mode requested but candidate has imag %.3e" % np.max(np.abs(A.imag)))
        A = np.real(A).astype(np.float64)
    # exact-sum projection by construction should already hold; report mismatch
    return A, lam.astype(np.float64)


def run_job(job):
    t0 = time.time()
    r = int(job["r"]); real = bool(job.get("real", False)); seed = int(job.get("seed", 0))
    name = job.get("name") or os.path.basename(job.get("source") or "random")
    init = job.get("init", "continue")
    noise = float(job.get("noise", 0.0))
    rng = np.random.default_rng(seed)
    params = sl.POVMParams(11, r, real=real)
    if init == "random" or not job.get("source"):
        L0 = params.random_L(rng, scale=float(job.get("scale", 0.4)))
        w = rng.dirichlet(np.full(r, 0.8))
        lam0 = w / w.sum()
        p = params.pack(L0, lam0)
        source_desc = "random"
    else:
        A, lam = load_near_candidate(job["source"], r, real=real)
        p = params.from_A(A, lam)
        source_desc = job["source"]
    if init == "perturb" or (noise > 0 and init != "random"):
        L, lam0 = params.unpack(p)
        scale = float(np.sqrt(np.mean(np.abs(L) ** 2)))
        if real:
            L = L + noise * scale * rng.normal(size=L.shape)
        else:
            L = L + noise * scale * (rng.normal(size=L.shape) + 1j * rng.normal(size=L.shape)) / math.sqrt(2.0)
        lam1 = lam0 * np.exp(0.15 * noise * rng.normal(size=r))
        lam1 = lam1 / lam1.sum()
        p = params.pack(L, lam1)
    maxiter = int(job.get("maxiter", 600))
    maxfun = int(job.get("maxfun", 900))
    gtol = float(job.get("gtol", 1e-13))
    ftol = float(job.get("ftol", 1e-16))
    maxcor = int(job.get("maxcor", 40))
    calls = {"n": 0, "best": float("inf")}

    def fun(q):
        O, g = sl.povm_obj_grad_fast(q, params, need_grad=True)
        calls["n"] += 1
        if O < calls["best"]:
            calls["best"] = float(O)
        if calls["n"] % 100 == 0:
            print("    [%s r=%d] nfev=%d O=%.8g" % (name, r, calls["n"], O), flush=True)
        return float(O), g

    O0, g0 = fun(p)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        res = minimize(fun, p, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxfun": maxfun,
                                "ftol": ftol, "gtol": gtol, "maxcor": maxcor,
                                "maxls": 100})
    O1, _ = sl.povm_obj_grad_fast(res.x, params, need_grad=False)
    L, lam = params.unpack(res.x)
    Lh = L.conj().transpose(0, 1, 3, 2) if not real else L.transpose(0, 1, 3, 2)
    X = np.matmul(L, Lh)
    if not real:
        X = 0.5 * (X + X.conj().transpose(0, 1, 3, 2))
    # rebuild A from X by exact normalization S^{-1/2}
    S = X.sum(axis=1)
    Ys = []
    for i in range(11):
        w, V, Yi = sl._eig_inv_sqrt(S[i]); Ys.append(Yi)
    Y = np.asarray(Ys)[:, None, :, :]
    A = np.matmul(np.matmul(Y, X), Y)
    if not real:
        A = 0.5 * (A + A.conj().transpose(0, 1, 3, 2))
    else:
        A = 0.5 * (A + A.transpose(0, 1, 3, 2))
    rho = np.diag(lam).astype(np.complex128)
    rh = np.diag(np.sqrt(lam))
    betas = rh[None, None, :, :] @ A @ rh[None, None, :, :]
    ver = c7sq.verify_ensemble(rho, betas.astype(np.complex128))
    rec = {
        "name": name, "r": r, "real": real, "seed": seed, "init": init,
        "noise": noise, "source": source_desc, "O0_packed": float(O0),
        "O_final": float(O1), "best_O_during": calls["best"],
        "nit": int(getattr(res, "nit", -1)), "nfev": int(calls["n"]),
        "status": int(res.status), "message": str(res.message),
        "lam": [float(x) for x in lam],
        "verify": {k: ver[k] for k in (
            "sum_residual", "cross_product_fro_max", "residual_metric",
            "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")},
        "seconds": round(time.time() - t0, 3),
    }
    if ver["feasible_numeric_1e-12"]:
        # explicit candidate via shared helper; this is the only path that
        # writes a common candidate manifest
        rec["ALERT_feasible"] = True
        rec["arrays"] = {"A": A.astype(np.complex128), "lam": lam.astype(np.float64)}
        rec["betas"] = betas.astype(np.complex128)
        rec["rho"] = rho
    else:
        rec["ALERT_feasible"] = False
    if job.get("return_arrays", True):
        rec["arrays"] = {"A": A.astype(np.complex128), "lam": lam.astype(np.float64)}
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", required=True)
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--name", default=None)
    ap.add_argument("--init", default="continue")
    ap.add_argument("--noise", type=float, default=0.0)
    ap.add_argument("--maxiter", type=int, default=600)
    ap.add_argument("--maxfun", type=int, default=900)
    args = ap.parse_args()
    job = vars(args).copy()
    rec = run_job(job)
    rec.pop("arrays", None)
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
