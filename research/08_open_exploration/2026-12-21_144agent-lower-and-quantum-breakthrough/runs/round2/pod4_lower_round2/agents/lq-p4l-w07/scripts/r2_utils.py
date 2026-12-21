#!/usr/bin/env python3
"""Shared utilities for R2-6 high-rank targeted search (lq-p4l-w07)."""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
R1_LOWER = CAMPAIGN / "runs/round1/pod4_quantum_alpha/lower"
R1_W07 = R1_LOWER / "agents/lq-p4l-w07"

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import graphutil as gu  # noqa: E402
import round1_psd_psd_search as ps  # noqa: E402

NV = 49
CONF_U = gu.CONF_U
CONF_V = gu.CONF_V


def load_factor(path):
    z = np.load(path)
    Ys = z["Y"]
    Y = [Ys[i].astype(np.complex128) for i in range(Ys.shape[0])]
    L = z["L"].astype(np.complex128)
    L = ps.normalize_L(L)
    Y = ps.retract_Y(Y)
    return Y, L


def residual_metrics(Y, L):
    """Vectorised independent residual audit of beta_i^u = L Y_i^u Y_i^{u*} L^*."""
    m = len(Y)
    r = L.shape[0]
    Ln = L / math.sqrt(float(np.real(np.trace(L.conj().T @ L))))
    rho = Ln @ Ln.conj().T
    betas = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        W = np.einsum("ab,ubc->uac", Ln, Y[i])
        betas[i] = W @ W.conj().transpose(0, 2, 1)
    worst = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            P = betas[i][CONF_U] @ betas[j][CONF_V]
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    sum_res = max(float(np.max(np.abs(betas[i].sum(axis=0) - rho))) for i in range(m))
    herm = max(float(np.max(np.abs(betas[i, u] - betas[i, u].conj().T)))
               for i in range(m) for u in range(NV))
    mineig = min(float(np.min(np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T))))
                 for i in range(m) for u in range(NV))
    mineig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    return {
        "rho_trace": float(np.real(np.trace(rho))),
        "sum_residual": sum_res,
        "hermiticity_beta_max": herm,
        "min_eig_beta": mineig,
        "min_eig_rho": mineig_rho,
        "max_cross_product_fro": worst,
        "residual_metric": float(max(worst, sum_res, herm, max(0.0, -mineig), max(0.0, -mineig_rho))),
    }


def pad_factor(Y, s_target, seed=0, noise=0.05):
    m = len(Y)
    s0 = Y[0].shape[2]
    r = Y[0].shape[1]
    if s_target <= s0:
        return [Yi[:, :, :s_target].copy() for Yi in Y]
    rng = np.random.default_rng(seed)
    Ynew = []
    for Yi in Y:
        extra = (rng.normal(size=(NV, r, s_target - s0)) +
                 1j * rng.normal(size=(NV, r, s_target - s0))) * noise
        Ynew.append(np.concatenate([Yi, extra], axis=2))
    return ps.retract_Y(Ynew)


def save_factor_best(name, Y, L, rec, extra=None):
    Ys = np.stack(Y, axis=0).astype(np.complex128)
    Ln = ps.normalize_L(L).astype(np.complex128)
    Ln = Ln / math.sqrt(float(np.real(np.trace(Ln.conj().T @ Ln))))
    rho = (Ln @ Ln.conj().T).astype(np.complex128)
    npz = OUT / (name + ".npz")
    np.savez(npz, Y=Ys, L=Ln, rho=rho)
    man = {
        "file": npz.name, "kind": "factor_rank_s_PSD_search_array",
        "certificate": False,
        "note": "Near-candidate factor array only; NOT a povm_code manifest unless residual<1e-12.",
        "record": rec,
        "extra": extra or {},
        "Y": gu.hash_array(Ys), "L": gu.hash_array(Ln), "rho": gu.hash_array(rho),
    }
    with open(OUT / (name + ".search_manifest.json"), "w") as fh:
        json.dump(man, fh, indent=2)
    return str(npz), man


def factor_to_blockframe(Y, L, K, seed=0, noise=1e-3):
    """Build (Q list, lam) for block-frame K rows/site from factor (Y,L,s<=K).

    Base rows are the exact rank-s block-frame coordinates of the factor
    solution; for K>s additional rows per site receive small random noise and
    Q_i is polar-retracted to an isometry (lam is kept as the factor rho
    eigenvalues).  K=s is exact up to the common-rho diagonalisation.
    """
    m = len(Y)
    r = L.shape[0]
    s0 = Y[0].shape[2]
    assert K >= s0
    Ln = L / math.sqrt(float(np.real(np.trace(L.conj().T @ L))))
    # rows (u,k) of W_i for k<s0: W_i[(u,k), a] = conj(B_i^u[a,k]), B=Ln Y_i^u
    Wbase = []
    for i in range(m):
        B = np.einsum("ab,ubc->uac", Ln, Y[i])  # (49,r,s0)
        Wi = np.conj(B.transpose(0, 2, 1))       # (49,s0,r)
        Wbase.append(Wi.reshape(NV * s0, r))
    rho = Wbase[0].conj().T @ Wbase[0]
    for i in range(1, m):
        assert np.max(np.abs(Wbase[i].conj().T @ Wbase[i] - rho)) < 1e-10
    ev, V = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    ev = np.maximum(ev, 1e-14)
    lam = np.sqrt(ev)
    lam = lam / np.linalg.norm(lam)
    # base isometry coordinates: Qbase = Wbase @ V / lam
    Qbase = [(Wbase[i] @ V) / lam[None, :] for i in range(m)]
    N = NV * K
    rng = np.random.default_rng(seed)
    Q = []
    for i in range(m):
        Qi = np.zeros((NV, K, r), dtype=np.complex128)
        Qi[:, :s0, :] = Qbase[i].reshape(NV, s0, r)
        if K > s0:
            Zi = (rng.normal(size=(NV, K - s0, r)) +
                  1j * rng.normal(size=(NV, K - s0, r))) * noise
            Qi[:, s0:, :] = Zi
        Qflat = Qi.reshape(N, r)
        # orthonormalise via polar/QR
        Q.append(gu.polar(Qflat))
    return Q, lam


def blockframe_residual_metrics(Q, lam, K):
    """Residual metrics for block-frame K: beta_i^u = sum_k w_i^{u,k} w_i^{u,k*}."""
    m = len(Q)
    r = lam.size
    N = NV * K
    W = [Q[i] * lam[None, :] for i in range(m)]
    rho = (W[0].conj().T @ W[0])
    rho = 0.5 * (rho + rho.conj().T)
    rho = rho / np.real(np.trace(rho))
    # per-site betas
    betas = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        Wi = W[i].reshape(NV, K, r)
        # w_i^{u,k} column = conj(W row); beta = sum_k w w^*
        # W row = w^*, so w = conj(W row); w w^* = conj(Wrow)^T? compute directly:
        # beta = sum_k outer(conj(Wi[u,k,:]), Wi[u,k,:])
        betas[i] = np.einsum("uka,ukb->uab", Wi.conj(), Wi)
    worst = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            P = betas[i][CONF_U] @ betas[j][CONF_V]
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    sum_res = max(float(np.max(np.abs(betas[i].sum(axis=0) - rho))) for i in range(m))
    herm = max(float(np.max(np.abs(betas[i, u] - betas[i, u].conj().T)))
               for i in range(m) for u in range(NV))
    mineig = min(float(np.min(np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T))))
                 for i in range(m) for u in range(NV))
    mineig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    return {
        "rho_trace": float(np.real(np.trace(rho))),
        "sum_residual": sum_res,
        "hermiticity_beta_max": herm,
        "min_eig_beta": mineig,
        "min_eig_rho": mineig_rho,
        "max_cross_product_fro": worst,
        "residual_metric": float(max(worst, sum_res, herm, max(0.0, -mineig), max(0.0, -mineig_rho))),
    }


def save_block_best(name, Q, lam, K, rec, extra=None):
    Qs = np.stack(Q, axis=0).astype(np.complex128)
    lamf = lam.astype(np.float64)
    rho = np.diag(lamf ** 2).astype(np.complex128)
    npz = OUT / (name + ".npz")
    np.savez(npz, Q=Qs, lam=lamf, rho=rho, K=np.int64(K))
    man = {
        "file": npz.name, "kind": "blockframe_K_search_array",
        "certificate": False,
        "note": "Near-candidate block-frame array only; NOT a povm_code manifest unless residual<1e-12.",
        "record": rec, "extra": extra or {},
        "Q": gu.hash_array(Qs), "lam": gu.hash_array(lamf), "rho": gu.hash_array(rho),
    }
    with open(OUT / (name + ".search_manifest.json"), "w") as fh:
        json.dump(man, fh, indent=2)
    return str(npz), man
