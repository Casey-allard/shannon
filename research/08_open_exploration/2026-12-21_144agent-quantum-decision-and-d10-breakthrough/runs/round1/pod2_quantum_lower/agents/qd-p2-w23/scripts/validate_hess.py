#!/usr/bin/env python3
"""Validation of hesslib: analytic gradient vs finite differences, dense
Hessian vs HVP/Lanczos on a small (m=3,r=2) instance, and symmetry/timing on
the real m=11 seeds."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.linalg import qr as scipy_qr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hesslib as hl  # noqa: E402


def dense_hessian_test(m=3, r=2, K=1, seed=4, eps=1e-6, k=6):
    rng = np.random.default_rng(seed)
    Q = rng.normal(size=(m, hl.NV, K, r)) + 1j * rng.normal(size=(m, hl.NV, K, r))
    # polar project to Stiefel product exactly
    Qf = Q.reshape(m, -1, r)
    U, sv, Vh = np.linalg.svd(Qf, full_matrices=False)
    Q = (U @ Vh).reshape(Q.shape)
    lam = rng.uniform(0.2, 0.8, size=r)
    lam /= np.linalg.norm(lam)
    n = 2 * Q.size + r
    # build orthonormal tangent basis by projecting ambient basis vectors
    cols = []
    for j in range(n):
        x = np.zeros(n)
        x[j] = 1.0
        V, v = hl.unpack_tangent(x, Q)
        V, v = hl.tangent_project(Q, lam, V, v)
        cols.append(hl.pack_tangent(V, v))
    B = np.array(cols).T  # (n, n)
    Qb, Rb, piv = scipy_qr(B, mode="economic", pivoting=True)
    rank = int(np.sum(np.abs(np.diag(Rb)) > 1e-10))
    U = Qb[:, :rank]
    # project again / re-orthonormalize
    U, _ = np.linalg.qr(U)
    # restrict to actual tangent at base (should already be tangent)
    # apply H to each basis vector and form dense matrix
    t0 = time.time()
    HU = np.zeros((n, rank))
    Hred = np.zeros((rank, rank))
    ev = []
    for j in range(rank):
        V, v = hl.unpack_tangent(U[:, j], Q)
        HV, Hv = hl.hvp(Q, lam, V, v, eps=eps)
        y = hl.pack_tangent(HV, Hv)
        HU[:, j] = y
        Hred[:, j] = U.T @ y
    sym_err = float(np.max(np.abs(Hred - Hred.T))) / max(float(np.max(np.abs(Hred))), 1e-30)
    w = np.linalg.eigvalsh(0.5 * (Hred + Hred.T))
    # eigsh on the full operator
    res = hl.smallest_eigs(Q, lam, k=k, eps=eps, tol=1e-9, maxiter=500)
    wmax = hl.largest_eig(Q, lam, eps=eps, tol=1e-9, maxiter=500)
    return {
        "m": m, "r": r, "K": K, "ambient_dim": n, "tangent_dim": rank,
        "dense_sym_rel_err": sym_err,
        "dense_min_eigs": [float(x) for x in w[:k]],
        "dense_max_eig": float(w[-1]),
        "eigsh_min_eigs": res["eigenvalues"],
        "eigsh_max_eig": wmax,
        "max_abs_diff_min": float(np.max(np.abs(w[:k] - np.array(res["eigenvalues"])))),
        "abs_diff_max": abs(wmax - w[-1]),
        "dense_sec": round(time.time() - t0, 2),
    }


def main():
    out = {}
    P = hl.OLD + ("/runs/round1/pod4_quantum_alpha/lower/agents/"
                  "lq-p4l-w01/outputs/best_frames/r07_best.npz")
    z = np.load(P)
    Q, lam = hl.frame_to_block(z["Q"], z["lam"])
    Fo = hl.fo_value(Q, lam)
    _, GQ, glam = hl.fo_grad(Q, lam)
    print("real r=7 seed Fo=", Fo, "gnorm_raw=", hl.gradient_norm(GQ, glam),
          "gnorm_coord=", hl.gradient_norm_coord(GQ, glam), flush=True)
    out["frame_r7_seed"] = {
        "Fo": Fo, "gnorm_raw": hl.gradient_norm(GQ, glam),
        "gnorm_coord": hl.gradient_norm_coord(GQ, glam),
    }
    # gradient check
    t0 = time.time()
    gc = hl.check_gradient(Q[:, :, :, :], lam, seed=3, n_dirs=4)
    out["gradient_check_real"] = gc
    print("gradient_check_real", gc, "sec", round(time.time() - t0, 2), flush=True)
    # timing
    t0 = time.time()
    for _ in range(10):
        hl.fo_grad(Q, lam)
    out["fo_grad_sec"] = (time.time() - t0) / 10
    rng = np.random.default_rng(7)
    V = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    v = rng.normal(size=lam.shape)
    V, v = hl.tangent_project(Q, lam, V, v)
    t0 = time.time()
    for _ in range(5):
        hl.hvp(Q, lam, V, v, eps=1e-6)
    out["hvp_sec"] = (time.time() - t0) / 5
    sym = hl.check_hvp_symmetry(Q, lam, seed=5, eps=1e-6)
    out["hvp_symmetry_real"] = sym
    print("hvp symmetry r=7:", sym, "fo_grad_sec", out["fo_grad_sec"],
          "hvp_sec", out["hvp_sec"], flush=True)

    dh = dense_hessian_test(m=3, r=2, K=1, seed=4, eps=1e-6, k=5)
    out["dense_small_m3_r2"] = dh
    print("dense_small:", json.dumps(dh, indent=1), flush=True)
    with open(os.path.join(hl.AGENT, "outputs", "validate_hess.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote validate_hess.json")


if __name__ == "__main__":
    main()
