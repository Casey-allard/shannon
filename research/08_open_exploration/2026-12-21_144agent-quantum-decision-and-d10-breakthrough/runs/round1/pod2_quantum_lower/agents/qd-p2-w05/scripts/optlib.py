#!/usr/bin/env python3
"""Optimized ensemble operators, projections and factor tools for agent qd-p2-w05."""
from __future__ import annotations

import numpy as np

import qdl as Q

M = Q.M
NV = Q.NV
CONF = Q.CONF
US = Q.US
VS = Q.VS


def cross_eval_grad(betas, want_grad=True):
    """F = sum_{i<j} sum_{u,v} M_uv ||beta_i^u beta_j^v||_F^2, mc and gradient."""
    B = Q.herm(betas)
    m, nv, r, _ = B.shape
    sq = B @ B
    Sq = sq.reshape(m, nv, -1)
    F = 0.0
    Tmax = 0.0
    Ss = None
    if want_grad:
        Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            T = (Sq[i] @ Sq[j].conj().T).real
            F += float(np.sum(M * T))
            Tmax = max(Tmax, float(np.max(T[M > 0])))
    mc = float(np.sqrt(max(Tmax, 0.0)))
    if not want_grad:
        return F, mc
    Stot = sum(Ss)
    G = np.empty_like(B)
    for i in range(m):
        Qm = Stot - Ss[i]
        g = B[i] @ Qm + Qm @ B[i]
        G[i] = Q.herm(g)
    return F, mc, G


def pair_table(betas):
    """Return arrays (i,j,u,v,T) for all i<j and confusable ordered (u,v)."""
    B = Q.herm(betas)
    m, nv, r, _ = B.shape
    sq = B @ B
    Sq = sq.reshape(m, nv, -1)
    recs = []
    for i in range(m):
        for j in range(i + 1, m):
            T = (Sq[i] @ Sq[j].conj().T).real
            for u, v in CONF:
                recs.append((i, j, u, v, float(T[u, v])))
    arr = np.array(recs, dtype=float)
    return arr


def psd_proj(A):
    return Q.psd_proj(A)


def proj_c2_beta(X):
    """Projection onto {sum_u beta_i^u = rho common, rho PSD trace 1}."""
    sums = X.sum(axis=1)  # (m,r,r)
    sbar = sums.mean(axis=0)
    rho = Q.psd_single(0.5 * (sbar + sbar.conj().T))
    tr = float(np.trace(rho).real)
    if tr <= 0:
        raise ValueError("nonpositive trace in C2 projection")
    rho = rho / tr
    return X + (rho[None] - sums)[:, None, :, :] / NV, rho


def proj_feasible_dykstra(X, iters=12):
    """Dykstra projection onto
       {beta_i^u PSD, sum_u beta_i^u = rho common, rho PSD trace1}.
    Returns (Xproj, rho, info)."""
    X = np.asarray(X, dtype=np.complex128)
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    rho = None
    Y = X
    for it in range(iters):
        Y = psd_proj(X + p)
        p = X + p - Y
        rho = Y.sum(axis=1).mean(axis=0)
        X = Y + q
        X, rho = proj_c2_beta(X)
        q = Y + q - X
    # check
    Yp = psd_proj(X + p)
    Xp, rho = proj_c2_beta(Yp)
    info = {"mineig": float(np.linalg.eigvalsh(Q.herm(Xp)).min()),
            "sumres": float(np.max(np.abs(Xp.sum(axis=1) - rho[None]))),
            "rho_mineig": float(np.linalg.eigvalsh(Q.herm(rho)).min()),
            "trace_rho": float(np.trace(rho).real)}
    return Xp, rho, info


def proj_A_message_dykstra(X, iters=15):
    """Dykstra projection onto {A_i^u PSD, sum_u A_i^u = I} for each message."""
    m, nv, k, _ = X.shape
    I = np.eye(k, dtype=np.complex128)
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    Xc = X.copy()
    for it in range(iters):
        Y = psd_proj(Xc + p)
        p = Xc + p - Y
        S = Y.sum(axis=1)
        Xc = Y + q + (I[None] - S)[:, None, :, :] / nv
        q = Y + q - Xc
    Yp = psd_proj(Xc + p)
    Xc = Yp + q + (I[None] - Yp.sum(axis=1))[:, None, :, :] / nv
    info = {"mineig": float(np.linalg.eigvalsh(Q.herm(Xc)).min()),
            "sumerr": float(np.max(np.abs(Xc.sum(axis=1) - I[None])))}
    return Xc, info


def sqrt_psd(rho):
    rho = Q.herm(rho)
    w, V = np.linalg.eigh(rho)
    wp = np.maximum(w, 0.0)
    return (V * np.sqrt(wp)) @ V.conj().T


def invsqrt_psd_support(rho, thr=1e-12):
    """Return V_s, lam_s (k,) positive eigenvalues and support."""
    rho = Q.herm(rho)
    w, V = np.linalg.eigh(rho)
    s = w > thr
    return V[:, s], w[s], s


def factor_psd_matrix(A):
    """Return Y (r,r) with Y Y^* = PSD-projected Hermitian A."""
    H = Q.herm(A)
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * np.sqrt(wp)) @ V.conj().T


def factor_batch(betas, s=None):
    """Factor beta_i^u = Y_i^u Y_i^{u*} with Y shape (m,nv,r,r_eff)."""
    B = Q.herm(betas)
    m, nv, r, _ = B.shape
    w, V = np.linalg.eigh(B)
    w = np.maximum(w, 0.0)
    if s is None:
        s = r
    # keep s largest eigenvalues
    ws = w[..., -s:]
    Vs = V[..., -s:]
    Y = (Vs * np.sqrt(ws)[..., None, :])
    return Y  # (m,nv,r,s)


def beta_from_factor(Y):
    B = Y @ Y.conj().swapaxes(-1, -2)
    return 0.5 * (B + B.conj().swapaxes(-1, -2))


def factor_grad(G, Y):
    return 2.0 * (G @ Y)
