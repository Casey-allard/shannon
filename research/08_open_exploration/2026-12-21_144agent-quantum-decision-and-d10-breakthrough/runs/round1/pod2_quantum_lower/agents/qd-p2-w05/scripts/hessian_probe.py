#!/usr/bin/env python3
"""Second-variation probe at the uniform fixed point beta_i^u = rho/49.

At beta=X=rho/49 (all (i,u) identical) the first variation of
F = sum_{i<j} sum_{u,v} M_uv ||beta_i^u beta_j^v||_F^2
vanishes on the equal-sum tangent (sum_u delta_i^u = 0 for each i).
Quadratic form for such delta (supported on supp(rho)):
  Q(delta) = 90 sum_{i,u} Tr(delta_i^u^2 X^2)
             + 1/2 sum_{i!=j} sum_{u,v} M_uv Tr(L_i^u L_j^v),
  L_i^u = X delta_i^u + delta_i^u X.
We verify this formula against finite differences and look for negative
curvature directions (saddles)."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q


def quadratic_form(X, delta):
    """delta: (m,nv,r,r) Hermitian with sum_u delta_i^u = 0 for each i."""
    m, nv, r, _ = delta.shape
    X = Q.herm(X)
    X2 = X @ X
    term1 = 0.0
    for i in range(m):
        for u in range(nv):
            D = delta[i, u]
            term1 += float(np.einsum("ab,ba->", D @ D, X2).real)
    term1 *= 90.0
    L = X[None, None] @ delta + delta @ X[None, None]
    L = Q.herm(L)
    flat = L.reshape(m, nv, -1)
    Ltot = L.sum(axis=0)  # (nv,r,r)
    ftot = Ltot.reshape(nv, -1)
    Gtot = np.einsum("ua,va->uv", np.conj(ftot), ftot).real
    term3a = float(np.sum(Q.M * Gtot))
    Gall = np.einsum("iua,jva->iujv", np.conj(flat), flat).real
    term3b = 0.0
    for i in range(m):
        term3b += float(np.sum(Q.M * Gall[i, :, i, :]))
    term3 = 0.5 * (term3a - term3b)
    return {"term1_90TrD2X2": term1, "term3_cross": term3,
            "Q_analytic": term1 + term3}


def make_delta(rng, rho, kind="random_herm"):
    r = rho.shape[0]
    m, nv = 11, 49
    w, V = np.linalg.eigh(Q.herm(rho))
    supp = w > 1e-10
    Vs = V[:, supp]
    k = Vs.shape[1]
    if kind == "random_herm":
        Z = rng.normal(size=(m, nv, k, k)) + 1j * rng.normal(size=(m, nv, k, k))
        Z = 0.5 * (Z + Z.conj().swapaxes(-1, -2))
        Z = Z - Z.mean(axis=1, keepdims=True)
        D = np.einsum("ra,iuab,sb->iurs", Vs, Z, Vs.conj())
    elif kind == "diag_random":
        Z = rng.normal(size=(m, nv, k))
        Z = Z - Z.mean(axis=1, keepdims=True)
        D = np.einsum("iua,ra,sa->iurs", Z, Vs, Vs.conj())
    elif kind == "site_only":
        # same delta on all messages, sum_u delta = 0
        Z = rng.normal(size=(nv, k, k)) + 1j * rng.normal(size=(nv, k, k))
        Z = 0.5 * (Z + Z.conj().swapaxes(-1, -2))
        Z = Z - Z.mean(axis=0, keepdims=True)
        D = np.einsum("ra,uab,sb->urs", Vs, Z, Vs.conj())
        D = np.repeat(D[None], m, axis=0)
    D = Q.herm(D)
    nrm = np.linalg.norm(D)
    return D / nrm


def main():
    rho, b = Q.load_npz(os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz"))
    rho = Q.herm(rho)
    B = Q.herm(b)
    X = rho / 49.0
    out = {"agent": "qd-p2-w05", "point": "prior polished_d6 = uniform rho/49",
           "F0_formula": float(np.sum(np.linalg.eigvalsh(rho) ** 4)) * 24255 / 2401 ** 2}
    F0, mc0, _ = Q.cross_grad(B)
    out["F0"] = F0
    out["mc0"] = mc0
    rng = np.random.default_rng(20261221)
    results = []
    for kind in ("random_herm", "diag_random", "site_only"):
        for trial in range(8):
            D0 = make_delta(rng, rho, kind)
            assert np.max(np.abs(D0.sum(axis=1))) < 1e-13, np.max(np.abs(D0.sum(axis=1)))
            qf = quadratic_form(X, D0)
            t = 1e-2
            Fp, _, _ = Q.cross_grad(B + t * D0)
            Fm, _, _ = Q.cross_grad(B - t * D0)
            Qfd = (Fp - 2 * F0 + Fm) / t ** 2
            lin = (Fp - Fm) / (2 * t)
            rec = {"kind": kind, "trial": trial,
                   "Q_analytic": qf["Q_analytic"],
                   "term1": qf["term1_90TrD2X2"], "term3": qf["term3_cross"],
                   "Q_fd": float(Qfd), "linear_fd": float(lin),
                   "Fp": float(Fp), "Fm": float(Fm),
                   "rel_err": float(abs(Qfd - qf["Q_analytic"]) / max(abs(Qfd), 1e-30))}
            results.append(rec)
            print(f"{kind} trial {trial}: Q_an={rec['Q_analytic']:.6e} Q_fd={rec['Q_fd']:.6e} "
                  f"lin={lin:.2e} relerr={rec['rel_err']:.2e}", flush=True)
    out["random_directions"] = results
    Qs = np.array([x["Q_analytic"] for x in results])
    out["Q_summary"] = {"min": float(Qs.min()), "median": float(np.median(Qs)),
                        "max": float(Qs.max()), "n_negative": int((Qs < 0).sum())}
    print("Q summary", out["Q_summary"])
    w, V = np.linalg.eigh(rho)
    out["rho_eigs"] = [float(x) for x in w[::-1]]
    Q.write_json("hessian_probe.json", out)
    print("wrote", os.path.join(Q.OUTPUTS, "hessian_probe.json"))


if __name__ == "__main__":
    main()
