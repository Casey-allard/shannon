#!/usr/bin/env python3
"""Operators for polishing general PSD beta ensembles on C7^2.

Objective:
  F(A) = sum_{i<j} sum_{u,v: M[u,v]=1} ||A_i^u A_j^v||_F^2
       = sum_{i<j} sum_{u,v} M[u,v] Tr((A_i^u)^2 (A_j^v)^2)   (A Hermitian)
Gradient (Hermitian A):
  S_j^u = sum_v M[u,v] (A_j^v)^2,
  Q_i^u = sum_{j!=i} S_j^u,
  G_i^u = A_i^u Q_i^u + Q_i^u A_i^u,   dF = Tr(dA_i^u G_i^u).
Residual metric compatible with common.verify_ensemble:
  cross_product_fro_max = sqrt(max_{i<j,(u,v):M=1} T_{ij}^{uv}),
  T_{ij}^{uv} = Tr((A_i^u)^2 (A_j^v)^2) = ||A_i^u A_j^v||_F^2.
"""
from __future__ import annotations

import numpy as np
import r2lib as L

M = L.M
NV = L.NV
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
US = np.array([p[0] for p in CONF], dtype=int)
VS = np.array([p[1] for p in CONF], dtype=int)
assert len(CONF) == 441


def obj_grad(betas, want_grad=True):
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = betas @ betas
    sq_us = [sq[i][US] for i in range(m)]
    sq_vs = [sq[i][VS] for i in range(m)]
    F = 0.0
    Tmax = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            # T = Tr(sq_i sq_j) = sum conj(sq_i)*sq_j (both Hermitian)
            T = np.einsum("kab,kab->k", np.conj(sq_us[i]), sq_vs[j]).real
            F += float(T.sum())
            t = float(T.max())
            if t > Tmax:
                Tmax = t
    mc = float(np.sqrt(max(Tmax, 0.0)))
    if not want_grad:
        return F, mc
    Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    Stot = sum(Ss)
    G = np.empty_like(betas)
    for i in range(m):
        Q = Stot - Ss[i]
        G[i] = betas[i] @ Q + Q @ betas[i]
        G[i] = 0.5 * (G[i] + G[i].conj().swapaxes(-1, -2))
    return F, mc, G


def psd_proj(A):
    """Euclidean projection of a batch of Hermitian matrices onto PSD cone."""
    H = 0.5 * (A + A.conj().swapaxes(-1, -2))
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * wp[..., None, :]) @ V.conj().swapaxes(-1, -2)


def psd_single(A):
    H = 0.5 * (A + A.conj().T)
    w, V = np.linalg.eigh(H)
    return (V * np.maximum(w, 0.0)) @ V.conj().T


def shift_sum(X, rho):
    D = rho[None, :, :] - X.sum(axis=1)
    return X + D[:, None, :, :] / NV


def proj_fixed_rho(X, rho, iters=5):
    """Alternating projections onto {PSD} and {sum_u X_i^u = rho} (rho fixed)."""
    for _ in range(iters):
        X = psd_proj(X)
        X = shift_sum(X, rho)
    return X


def proj_free(X, iters=5):
    """Alternating projections onto {A_i^u PSD, sum_u A_i^u = rho same for all i,
    rho PSD, Tr rho = 1}.  Returns (X, rho)."""
    rho = None
    for _ in range(iters):
        X = psd_proj(X)
        sums = X.sum(axis=1)
        rho_raw = sums.mean(axis=0)
        rho_c = psd_single(0.5 * (rho_raw + rho_raw.conj().T))
        tr = float(np.trace(rho_c).real)
        if tr <= 0:
            raise ValueError("proj_free: nonpositive trace")
        rho = rho_c / tr
        X = X / tr
        D = rho[None, :, :] - X.sum(axis=1)
        X = X + D[:, None, :, :] / NV
    return X, rho


def diagnostics(betas, rho):
    H = 0.5 * (betas + betas.conj().swapaxes(-1, -2))
    ev = np.linalg.eigvalsh(H)
    sum_res = float(np.max(np.abs(betas.sum(axis=1) - rho[None, :, :])))
    herm = float(np.max(np.abs(betas - betas.conj().swapaxes(-1, -2))))
    rho_h = 0.5 * (rho + rho.conj().T)
    evr = np.linalg.eigvalsh(rho_h)
    return {
        "min_eig_betas": float(ev.min()),
        "max_hermiticity_err_betas": herm,
        "sum_residual_max_abs": sum_res,
        "min_eig_rho": float(evr.min()),
        "trace_rho": float(np.trace(rho_h).real),
    }
