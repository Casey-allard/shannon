#!/usr/bin/env python3
"""Projection primitives for alternating projections / Dykstra / Douglas-Rachford
on general PSD beta ensembles at m=11 for C7 strong-square.

State B: complex array (m=11, NV=49, r, r) of Hermitian PSD effects beta_i^u.
rho is implied by rho = sum_u beta_i^u (after equal-sum projection).

Constraint sets:
  C1: every beta_i^u is PSD (batched eigenvalue clipping / optional rank trunc).
  C2: sum_u beta_i^u = rho, same across messages i.
  C4: Tr rho = 1.
  C3: beta_i^u beta_j^v = 0 for i != j, M[u,v] = 1 (nonconvex).

No floating point residual is a certificate; every candidate is only a
numerical near-candidate unless independently verified < 1e-12 and lifted to
an exact algebraic object over Q(zeta7) separately.
"""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
PRIOR_R2 = os.path.join(
    ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
sys.path.insert(0, os.path.join(PRIOR_R2, "common"))
import c7sq  # noqa: E402

M = c7sq.M
MASK = M > 0
NV = 49
M_MSG = 11
# closed-neighborhood index table: NB[u] = list of v with M[u,v]=1
NB = np.array([[v for v in range(NV) if M[u, v] > 0] for u in range(NV)], dtype=np.int64)
assert NB.shape == (NV, 9)


def herm(B):
    return 0.5 * (B + np.swapaxes(B.conj(), -1, -2))


def fast_cross(B):
    """Exact max_{i<j, M[u,v]=1} ||beta_i^u beta_j^v||_F via trace identity.

    Tr(beta_i^2 beta_j^2) = vec(beta_i^2) . vec((beta_j^2)^T); the transpose
    (not plain reshape) is essential for complex Hermitian effects.
    """
    B = herm(B)
    B2 = B @ B
    r = B.shape[-1]
    B2t = np.swapaxes(B2, -1, -2)
    maxsq = 0.0
    for i in range(M_MSG):
        Ai = B2[i].reshape(NV, r * r)
        for j in range(i + 1, M_MSG):
            T = Ai @ B2t[j].reshape(NV, r * r).T
            val = float(np.max(np.abs(T.real[MASK])))
            if val > maxsq:
                maxsq = val
    return float(np.sqrt(max(0.0, maxsq)))


def fast_cross_all(B):
    """Return per-message-pair max Frobenius residual dict + overall max."""
    B = herm(B)
    B2 = B @ B
    r = B.shape[-1]
    B2t = np.swapaxes(B2, -1, -2)
    out = {}
    mx = 0.0
    for i in range(M_MSG):
        Ai = B2[i].reshape(NV, r * r)
        for j in range(i + 1, M_MSG):
            T = Ai @ B2t[j].reshape(NV, r * r).T
            v = float(np.sqrt(max(0.0, float(np.max(np.abs(T.real[MASK]))))))
            out["%d,%d" % (i, j)] = v
            if v > mx:
                mx = v
    return mx, out


def fast_cross_full(B):
    """Exact max over ordered (u,v) and all ordered message pairs (slower)."""
    B = herm(B)
    B2 = B @ B
    r = B.shape[-1]
    B2t = np.swapaxes(B2, -1, -2)
    vals = np.empty((M_MSG, M_MSG, NV, NV), dtype=np.float64)
    for i in range(M_MSG):
        Ai = B2[i].reshape(NV, r * r)
        for j in range(M_MSG):
            T = Ai @ B2t[j].reshape(NV, r * r).T
            vals[i, j] = T.real
    vals = np.clip(vals, 0.0, None)
    return float(np.sqrt(vals.max()))


def residual_metric(B, rho=None):
    """Fast residual metric: max(cross, sum residual after deriving rho)."""
    B = herm(B)
    cross = fast_cross(B)
    S = B.sum(axis=1)
    if rho is None:
        rho = S.mean(axis=0)
    sum_res = float(np.max(np.abs(S - rho[None])))
    return max(cross, sum_res), cross, sum_res


def proj_psd(B):
    """Exact Frobenius projection onto the PSD cone (batched eigclip)."""
    H = herm(B)
    w, V = np.linalg.eigh(H)
    w = np.clip(w, 0.0, None)
    return (V * w[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)


def proj_psd_rank(B, rank):
    """Keep only top-`rank` positive eigenvalues of every matrix (rank trunc)."""
    H = herm(B)
    w, V = np.linalg.eigh(H)
    w = np.clip(w, 0.0, None)
    if rank >= w.shape[-1]:
        wp = w
    else:
        wp = np.zeros_like(w)
        wp[..., -rank:] = w[..., -rank:]
    return (V * wp[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)


def proj_psd_energy(B, frac=1.0, eps=1e-14):
    """Keep eigenvalues completing `frac` of positive trace per matrix."""
    H = herm(B)
    w, V = np.linalg.eigh(H)
    w = np.clip(w, 0.0, None)
    # w ascending; cumulative from top
    cs = np.cumsum(w[..., ::-1], axis=-1)
    tot = cs[..., -1:]
    keep_desc = cs <= np.maximum(frac * tot, eps)
    keep_desc[..., 0] = True
    keep = keep_desc[..., ::-1]
    wp = np.where(keep, w, 0.0)
    return (V * wp[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)


def affine_scale(B):
    """Retraction to equal message sums + Tr rho=1 by trace-normalising rho.

    Prior W06/W08 scheme: rho = mean_i S_i; scale all by 1/Tr(rho); redistribute
    the equal-sum mismatch uniformly across the 49 sites.
    """
    m, nv, r, _ = B.shape
    S = B.sum(axis=1)
    rho = S.mean(axis=0)
    rho = herm(rho)
    tr = float(np.trace(rho).real)
    if tr > 1e-300:
        B = B / tr
        S = S / tr
        rho = rho / tr
    S = B.sum(axis=1)
    B = B + (rho[None, None] - S[:, None]) / float(nv)
    B = herm(B)
    rho2 = B.sum(axis=1).mean(axis=0)
    return B, rho2


def affine_exact(B):
    """Exact Frobenius projection onto {S_i=rho on all i, Tr rho=1}."""
    m, nv, r, _ = B.shape
    S = B.sum(axis=1)
    Sbar = herm(S.mean(axis=0))
    tr = float(np.trace(Sbar).real)
    rho = Sbar + ((1.0 - tr) / float(r)) * np.eye(r, dtype=np.complex128)
    delta = rho[None] - S
    B2 = B + delta[:, None, :, :] / float(nv)
    return herm(B2), rho


def proj_Q(B, iters=5, affine="scale", pre_psd=True, rank_cap=None):
    """Alternating projection onto C1 (PSD) and C2+C4 (equal sums, trace 1)."""
    def psd(X):
        if rank_cap is not None and rank_cap > 0:
            return proj_psd_rank(X, int(rank_cap))
        return proj_psd(X)
    X = B
    if pre_psd:
        X = psd(X)
    for _ in range(iters):
        if affine == "scale":
            X, rho = affine_scale(X)
        else:
            X, rho = affine_exact(X)
        X = psd(X)
    if affine == "scale":
        X, rho = affine_scale(X)
    else:
        X, rho = affine_exact(X)
    return X, rho


def _range_support(B, rank_tol=1e-10):
    """Orthogonal projectors onto ranges of all beta_i^u, plus eigenvalues."""
    H = herm(B)
    w, V = np.linalg.eigh(H)
    wmax = np.maximum(w[..., -1:], 1e-300)
    mask = w > rank_tol * wmax
    Vm = V * mask[..., None, :]
    P = Vm @ np.swapaxes(Vm.conj(), -1, -2)
    return P, w, V, mask


def orth_support_kill(B, rank_tol=1e-10, eta=1.0):
    """One Jacobi sweep of range-subspace orthogonal projection.

    For each (i,u), compute the projector Q onto the span of ranges of all
    beta_j^v with j != i, v in N(u); replace beta_i^u by
    (1-eta) beta_i^u + eta (I-Q) beta_i^u (I-Q).
    eta=1 is the hard projection; eta<1 is damped.
    """
    B = herm(B)
    m, nv, r, _ = B.shape
    P, w, V, mask = _range_support(B, rank_tol=rank_tol)
    S = np.zeros((m, nv, r, r), dtype=np.complex128)
    for j in range(m):
        # (nv,9,r,r) -> sum over neighbors
        S[j] = P[j][NB].sum(axis=1)
    TOT = S.sum(axis=0)
    Qin = TOT[None, :, :, :] - S  # (m,nv,r,r)
    qe, qV = np.linalg.eigh(herm(Qin))
    qmask = qe > 1e-7  # sum of projectors has integer eigenvalues; tol is robust
    Qcols = qV * qmask[..., None, :]
    QQ = Qcols @ np.swapaxes(Qcols.conj(), -1, -2)
    eye = np.eye(r, dtype=np.complex128)
    Pperp = eye[None, None] - QQ
    Bproj = Pperp @ B @ Pperp
    if eta < 1.0:
        Bproj = (1.0 - eta) * B + eta * Bproj
    return herm(Bproj), {"rank_before": float(np.mean(mask.sum(axis=-1))),
                         "kill_ratio": float(np.linalg.norm(Bproj) / max(np.linalg.norm(B), 1e-300))}


def zmap(B, top=1, tol=1e-10, eta=1.0, frac=None):
    """Soft range-orthogonalisation map T_Z (W02-style, eigenvalue weighted).

    For each (i,u): forbidden aggregate F_i^u = sum_{j!=i} sum_{v in N(u)} beta_j^v
    (PSD if B PSD). Let Q be the projector onto its top-`top` eigenvectors
    (or those above `frac` relative eigenvalue); map beta_i^u ->
    (I-Q) beta_i^u (I-Q), optionally damped eta.
    """
    B = herm(B)
    m, nv, r, _ = B.shape
    S = np.zeros((m, nv, r, r), dtype=np.complex128)
    for j in range(m):
        S[j] = B[j][NB].sum(axis=1)
    TOT = S.sum(axis=0)
    F = TOT[None] - S  # (m,nv,r,r) forbidden aggregate
    w, V = np.linalg.eigh(herm(F))
    if frac is not None:
        wmax = np.maximum(w[..., -1:], 1e-300)
        mask = w > frac * wmax
    elif top is not None and top > 0:
        mask = np.zeros_like(w, dtype=bool)
        mask[..., -int(top):] = True
        # relative floor against block max
        wmax = np.maximum(w[..., -1:], 1e-300)
        mask &= w > tol * wmax
    else:
        wmax = np.maximum(w[..., -1:], 1e-300)
        mask = w > tol * wmax
    Vm = V * mask[..., None, :]
    Q = Vm @ np.swapaxes(Vm.conj(), -1, -2)
    R = np.eye(r, dtype=np.complex128)[None, None] - Q
    Bproj = R @ B @ R
    if eta < 1.0:
        Bproj = (1.0 - eta) * B + eta * Bproj
    return herm(Bproj)


def orth_pair_rotate_dir(B, i, j, damp=1.0, rank_tol=1e-10):
    """(experimental) pairwise principal-angle rotation between messages i,j."""
    raise NotImplementedError


def frame_from_betas_sqrt(B):
    """Return square-root factors X (m,nv,r,r) with X X^H = beta (Hermitian)."""
    H = herm(B)
    w, V = np.linalg.eigh(H)
    w = np.clip(w, 0.0, None)
    X = (V * np.sqrt(w)[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)
    return X


def betas_from_factors(X):
    """Given factors X (m,nv,r,s), return beta_i^u = X_i^u X_i^{u*}."""
    return herm(X @ np.swapaxes(X.conj(), -1, -2))


# ---------------- frame (W rows) primitives ----------------

def frame_orth_kill(W, eta=1.0, tol=1e-12):
    """W: (m,nv,r) complex, rows w_i^u as vectors. Project each w_i^u
    orthogonal to all w_j^v (j != i, v in N(u)) using one Jacobi sweep.

    Uses Gram matrices of the 90 neighbor vectors per (i,u): G = Z^H Z (r x r)
    where columns are neighbor vectors; P_kill = I - G^{1/2}... -> projector
    onto span(Z) is Z (Z^H Z)^+ Z^H.
    """
    m, nv, r = W.shape
    # Precompute per-(j,u) Gram matrix of neighbor stack Z_{j,u} (r x 90)
    # and projector P_{j,u} = Z (Z^H Z)^+ Z^H, as a sum over v in N(u)
    # Build per-(j,v) rank-one projectors weighted? We need span of 9 vectors
    # per j, union over j != i.
    proj = np.zeros((m, nv, r, r), dtype=np.complex128)
    for j in range(m):
        # Z: (nv, r, 9) columns are neighbor vectors W[j, NB[u]]
        Z = np.transpose(W[j][NB], (0, 2, 1))  # (nv, r, 9)
        # Gram (nv,9,9)
        G = np.conj(np.transpose(Z, (0, 2, 1))) @ Z
        # pseudoinverse via eigh
        ge, gV = np.linalg.eigh(herm(G))
        gmax = np.maximum(ge[..., -1:], 1e-300)
        ginv = np.where(ge > tol * gmax, 1.0 / np.maximum(ge, 1e-300), 0.0)
        # P = Z G+ Z^H
        ZG = Z @ (gV * ginv[..., None, :]) @ np.swapaxes(gV.conj(), -1, -2)
        proj[j] = ZG @ np.swapaxes(Z.conj(), -1, -2)
    TOT = proj.sum(axis=0)
    Qin = TOT[None] - proj
    qe, qV = np.linalg.eigh(herm(Qin))
    qe = np.clip(qe, 0.0, None)
    QQ = (qV * qe[..., None, :]) @ np.swapaxes(qV.conj(), -1, -2)
    Pperp = np.eye(r, dtype=np.complex128)[None, None] - QQ
    # W rows as vectors: project each vector by Pperp
    Wproj = np.einsum("iura,iua->iur", Pperp, W)
    if eta < 1.0:
        Wproj = (1.0 - eta) * W + eta * Wproj
    return Wproj


def frame_equal_gram(W, eps=1e-14, mode="sqrt_mean"):
    """Project W (m,nv,r) to equal Gram sum_u w_i^u w_i^{u*} = rho, Tr rho=1.

    Uses polar retraction F_i -> rho^{1/2} G_i^{-1/2} F_i, F_i = [w_i^1..w_i^49].
    """
    m, nv, r = W.shape
    F = np.transpose(W, (0, 2, 1))  # (m,r,nv)
    G = F @ np.swapaxes(F.conj(), -1, -2)  # (m,r,r) = sum w w^H
    G = herm(G)
    gew, gV = np.linalg.eigh(G)
    gew = np.clip(gew, 0.0, None)
    if mode == "sqrt_mean":
        Ghalf = (gV * np.sqrt(gew)[..., None, :]) @ np.swapaxes(gV.conj(), -1, -2)
        S = Ghalf.sum(axis=0)
        R = S @ S / float(m * m)
        R = herm(R)
    else:
        R = herm(G.mean(axis=0))
    tr = float(np.trace(R).real)
    if tr > 1e-300:
        R = R / tr
    Rew, RV = np.linalg.eigh(R)
    Rew = np.clip(Rew, 0.0, None)
    Rhalf = (RV * np.sqrt(Rew)[..., None, :]) @ np.swapaxes(RV.conj(), -1, -2)
    Gisqrt = (gV * np.where(gew > eps, 1.0 / np.sqrt(np.maximum(gew, eps)), 0.0)[..., None, :]) @ np.swapaxes(gV.conj(), -1, -2)
    Fnew = Rhalf[None] @ Gisqrt @ F
    Wnew = np.transpose(Fnew, (0, 2, 1))
    return Wnew


def vector_orth_project(x, y):
    """Exact nearest orthogonal pair (x',y') minimizing ||x-x'||^2+||y-y'||^2
    for complex vectors x,y, batched over leading axis.  Both x,y may be 0."""
    x = np.asarray(x)
    y = np.asarray(y)
    a2 = np.sum(np.abs(x) ** 2, axis=-1)
    b2 = np.sum(np.abs(y) ** 2, axis=-1)
    c = np.sum(np.conj(x) * y, axis=-1)
    s = np.abs(c)
    phase = np.where(s > 0, c / np.maximum(s, 1e-300), 1.0)
    ys = y * np.conj(phase)[..., None]
    a = np.sqrt(np.maximum(a2, 0.0))
    alpha = np.where(a > 0, s / np.maximum(a, 1e-300), 0.0)
    beta = np.sqrt(np.maximum(b2 - alpha ** 2, 0.0))
    e1 = np.where(a[..., None] > 0, x / np.maximum(a[..., None], 1e-300), 0.0)
    u = ys - alpha[..., None] * e1
    e2 = np.where(beta[..., None] > 0, u / np.maximum(beta[..., None], 1e-300), 0.0)
    p = a2 + beta ** 2
    q = -alpha * beta
    r = alpha ** 2
    phi = 0.5 * np.arctan2(2.0 * q, p - r)
    cph = np.cos(phi)
    sph = np.sin(phi)
    xp = (a * cph)[..., None] * (cph[..., None] * e1 + sph[..., None] * e2)
    coeff = -alpha * sph + beta * cph
    yp_s = coeff[..., None] * (-sph[..., None] * e1 + cph[..., None] * e2)
    yp = yp_s * phase[..., None]
    # if one vector is zero, leave pair unchanged
    keep = (a2 > 0) & (b2 > 0)
    xp = np.where(keep[..., None], xp, x)
    yp = np.where(keep[..., None], yp, y)
    return xp, yp


def frame_orth_sweep(W, eta=1.0, msg_pairs=None, shifts=None):
    """Gauss-Seidel pairwise orthogonality projection on W (m,49,r) vectors."""
    W = W.copy()
    m = W.shape[0]
    if msg_pairs is None:
        msg_pairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
    if shifts is None:
        shifts = list(range(9))
    for (i, j) in msg_pairs:
        for sh in shifts:
            idx = NB[:, sh]
            x = W[i]
            y = W[j][idx]
            xp, yp = vector_orth_project(x, y)
            if eta < 1.0:
                xp = (1 - eta) * x + eta * xp
                yp = (1 - eta) * y + eta * yp
            W[i] = xp
            Wj = W[j]
            Wj[idx] = yp
            W[j] = Wj
    return W


def frame_gram_project(W, eps=1e-14):
    """Polar projection to equal Gram G_i = sum_u w_i^u w_i^{uH}, Tr=1."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r = W.shape
    G = np.einsum("iuk,iul->ikl", W, W.conj())
    G = herm(G)
    gew, gV = np.linalg.eigh(G)
    gew = np.clip(gew, 0.0, None)
    R = herm(G.mean(axis=0))
    tr = float(np.trace(R).real)
    if tr > 1e-300:
        R = R / tr
    rew, rV = np.linalg.eigh(R)
    rew = np.clip(rew, 0.0, None)
    Rhalf = (rV * np.sqrt(rew)[..., None, :]) @ np.swapaxes(rV.conj(), -1, -2)
    Gisqrt = (gV * np.where(gew > eps, 1.0 / np.sqrt(np.maximum(gew, eps)), 0.0)[..., None, :]) @ np.swapaxes(gV.conj(), -1, -2)
    A = Rhalf[None] @ Gisqrt  # (m,r,r); Wnew_i = W_i A_i^T
    Wnew = np.einsum("iuk,ilk->iul", W, A)
    return Wnew


def frame_state(W):
    """Return rho, betas (from common c7sq.frame_to_betas) and fast metrics."""
    W = np.asarray(W, dtype=np.complex128)
    rho, betas = c7sq.frame_to_betas(W)
    cross = fast_cross(betas)
    S = betas.sum(axis=1)
    sumres = float(np.max(np.abs(S - rho[None])))
    return rho, betas, max(cross, sumres), cross, sumres


def frame_initial_from_psd(B, top=1):
    """Rank-`top` spectral truncation factor W for the frame ansatz.

    For top=1 returns W (m,nv,r) with w_i^u = sqrt(lambda_max) * v_max.
    For top>1 returns W (m,nv,top*r) containing the top eigenpairs.
    """
    H = herm(B)
    w, V = np.linalg.eigh(H)
    idx = np.argsort(-w, axis=-1)[..., :top]  # (m,nv,top)
    wsel = np.take_along_axis(w, idx, axis=-1)  # (m,nv,top)
    Vsel = np.take_along_axis(V, idx[..., None, :], axis=-1)  # (m,nv,r,top)
    W = (Vsel * np.sqrt(np.clip(wsel, 0.0, None))[..., None, :]).reshape(w.shape[0], w.shape[1], -1)
    return W


def save_arrays(path, rho, betas, extra=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    payload = {"rho": np.asarray(rho, np.complex128), "betas": np.asarray(betas, np.complex128)}
    if extra:
        payload.update(extra)
    np.savez(path, **payload)


def verify_candidate(rho, betas):
    return c7sq.verify_ensemble(rho, betas)
