#!/usr/bin/env python3
"""qd-p2-w19 search library: general PSD beta ensembles on C7 strong-square at m=11.

Conventions are fixed by PRIOR/common/c7sq.py (read-only):
  VERT = Z7 x Z7, M[u,v]=1 iff u,v confusable (closed neighborhood, 9 per row),
  rho (r,r) PSD trace 1, beta_i^u (r,r) PSD, sum_u beta_i^u = rho,
  beta_i^u beta_j^v = 0 for i != j and M[u,v]=1.

General block-frame representation (complete at K=r, from prior W01/W03):
  Q_i in C^(49 K x r), Q_i^* Q_i = I_r, lam in R^r_{>0}, ||lam||_2 = 1,
  rho = diag(lam^2),  W_i = Q_i diag(lam) (K blocks per vertex),
  beta_i^u = (W_i^u)^* W_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*,
  Fo = 2 sum_{i<j} sum_{u~v} ||W_i^u (W_j^v)^*||_F^2
     = sum_{i,j,u,v} M[u,v] Tr(beta_i^u beta_j^v)    (the i=j diagonal is 0
       because beta_i^u beta_i^v is PSD and only enters as Tr>=0? NO -- see
       note below).

Important: the fast objective below is EXACTLY
  Fo = sum_i sum_u Tr(T_i^u (A^u - S_i^u))
     = sum_{i != j} sum_{u,v} M[u,v] Tr(beta_i^u beta_j^v)
     = 2 sum_{i<j} sum_{u,v} M[u,v] Tr(beta_i^u beta_j^v),
which vanishes iff every confusable cross product beta_i^u beta_j^v is zero
(because beta_i^u, beta_j^v are PSD, Tr(beta_i^u beta_j^v) >= 0).  This is
NOT the same normalisation as the official max-Frobenius residual metric in
c7sq.verify_ensemble; both are tracked for saved candidates.

All arithmetic uses the pinned interpreter and env:
  CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
REPO = CAMPAIGN.parents[2]
PRIOR = (REPO / "research" / "08_open_exploration" /
         "2026-12-21_144agent-lower-and-quantum-breakthrough" /
         "runs" / "round2" / "pod4_lower_round2")
COMMON_PATH = PRIOR / "common" / "c7sq.py"
ROUND1_LOWER = (REPO / "research" / "08_open_exploration" /
                "2026-12-21_144agent-lower-and-quantum-breakthrough" /
                "runs" / "round1" / "pod4_quantum_alpha" / "lower")
OUT = AGENT / "outputs"
ARRAYS = AGENT / "arrays"
LOGS = AGENT / "logs"
for _d in (OUT, ARRAYS, LOGS):
    _d.mkdir(parents=True, exist_ok=True)

_spec = importlib.util.spec_from_file_location("c7sq_prior", str(COMMON_PATH))
c7sq = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c7sq)

N = 7
NV = 49
M = np.asarray(c7sq.M, dtype=np.float64)
VERT = list(c7sq.VERT)
VERT_INDEX = {v: i for i, v in enumerate(VERT)}
MASK = M > 0.5
M_INT = MASK.astype(np.int64)
M_IMAG = M.astype(np.complex128)
SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
SHIDX = np.zeros((len(SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        SHIDX[_si, _u] = VERT_INDEX[((_a + _d1) % 7, (_b + _d2) % 7)]
assert len(SHIFTS) == 9 and int(M_INT.sum()) == 441

# Maximum independent sets of C7 strong C7 (from prior W01, re-checked here).
INDEP10 = (0, 2, 12, 15, 17, 26, 29, 31, 41, 46)
INDEP10B = (1, 3, 13, 16, 18, 21, 30, 32, 35, 47)
for _I in (INDEP10, INDEP10B):
    assert len(_I) == 10
    assert sum(M_INT[i, j] for i in _I for j in _I if i != j) == 0


# --------------------------------------------------------------------------
# Fast block-frame objective / gradient / Stiefel retraction
# (adapted from prior lq-p4l-w03 factor_engine.py; independently validated in
#  scripts/validate_engine.py, including finite differences and m=10 Fo=0).
# --------------------------------------------------------------------------

def orthonormalize_batch(Q, clamp=1e-12):
    """Polar projection of (m, ..., r) complex array onto Stiefel (m, ..., r)."""
    Q = np.asarray(Q, dtype=np.complex128)
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginv = np.matmul(V * (w ** -0.5)[..., None, :], np.conj(np.swapaxes(V, -1, -2)))
    out = np.matmul(Qf, Ginv)
    return out.reshape(Q.shape)


def objective_grad(Q, lam, need_grad=True):
    """Fo (block-frame squared-trace objective) and projected gradient.

    Q : (m, 49, K, r) complex, columns orthonormal per message.
    lam : (r,) positive, ||lam||=1.
    Returns (Fo, GQ, gl) with GQ the Riemannian (Stiefel tangent) gradient
    under dFo = 2 Re <GQ, dQ> = 2 Re Tr(GQ^* dQ), and gl = dFo/dlam.
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))          # (m,49,r,K)
    T = np.matmul(Xh, X)                           # (m,49,r,r) = beta
    S = np.zeros_like(T)
    for si in range(len(SHIFTS)):
        S += T[:, SHIDX[si], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    Fo = float(np.sum(T * np.swapaxes(B, -1, -2)).real)
    if not need_grad:
        return Fo, None, None
    GX = 2.0 * np.matmul(X, B)                     # (m,49,K,r)
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return Fo, GQ, gl


def f2_objective_grad(Q, lam, need_grad=True):
    """Exact squared-Frobenius surrogate objective
        F2 = sum_{i<j} sum_{u,v} M[u,v] ||beta_i^u beta_j^v||_F^2
           = sum_{i<j} sum_{u~v} Tr((beta_i^u)^2 (beta_j^v)^2).
    Its vanishing is equivalent to zero confusable cross products; unlike the
    trace objective Fo it is directly aligned with the official max-Frobenius
    residual metric.  Returns (F2, GQ, gl) with dF2 = 2 Re<GQ,dQ> + gl.dlam.
    (Gradient formula G = B T + T B verified by finite differences in
    validate_engine.py.)"""
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    B = np.matmul(Xh, X)                            # (m,49,r,r)
    B2 = np.matmul(B, B)
    S2 = np.zeros_like(B2)
    for si in range(len(SHIFTS)):
        S2 += B2[:, SHIDX[si], :, :]
    Stot = S2.sum(axis=0)
    T = Stot[None, :, :, :] - S2
    F2 = 0.5 * float(np.sum((B2 * np.swapaxes(T, -1, -2)).real))
    if not need_grad:
        return F2, None, None
    G = np.matmul(B, T) + np.matmul(T, B)           # Hermitian (r,r)
    GX = np.matmul(X, G)                            # dF2 = 2 Re<GX,dX>
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return F2, GQ, gl


class AdamStateF2:
    """Adam on (Stiefel)^m x positive unit sphere for the F2 objective."""

    def __init__(self, Q0, lam0, beta1=0.9, beta2=0.999, eps=1e-12):
        self.Q = np.asarray(Q0, dtype=np.complex128).copy()
        self.lam = np.asarray(lam0, dtype=np.float64).copy()
        self.lam = np.maximum(self.lam, 1e-12)
        self.lam = self.lam / np.linalg.norm(self.lam)
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps

    def step(self, lr, t):
        F, GQ, gl = f2_objective_grad(self.Q, self.lam, need_grad=True)
        self.mQ = self.beta1 * self.mQ + (1 - self.beta1) * GQ
        self.vQ = self.beta2 * self.vQ + (1 - self.beta2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - self.beta1 ** t)
        vhat = self.vQ / (1 - self.beta2 ** t)
        self.Q = orthonormalize_batch(self.Q - lr * mhat / (np.sqrt(vhat) + self.eps))
        self.ml = self.beta1 * self.ml + (1 - self.beta1) * gl
        self.vl = self.beta2 * self.vl + (1 - self.beta2) * (gl ** 2)
        mhat = self.ml / (1 - self.beta1 ** t)
        vhat = self.vl / (1 - self.beta2 ** t)
        lam = self.lam - lr * mhat / (np.sqrt(vhat) + self.eps)
        lam = np.maximum(lam, 1e-10)
        nrm = float(np.linalg.norm(lam))
        if not np.isfinite(nrm) or nrm <= 0:
            lam = np.ones_like(lam) / np.sqrt(len(lam))
        else:
            lam = lam / nrm
        self.lam = lam
        return F


def adam_run_f2(Q0, lam0, steps=100, lr=0.03, lr_decay="cosine",
                min_lr_ratio=0.05, record_history=False):
    """Run F2-objective Adam for `steps`; return best state and values."""
    Q0 = np.asarray(Q0, dtype=np.complex128)
    lam0 = np.asarray(lam0, dtype=np.float64)
    F0, _, _ = f2_objective_grad(Q0, lam0, need_grad=False)
    st = AdamStateF2(Q0, lam0)
    best = (float(F0), st.Q.copy(), st.lam.copy())
    hist = [] if record_history else None
    last = float(F0)
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) *
                         0.5 * (1 + np.cos(np.pi * (t - 1) / max(steps, 1))))
        elif lr_decay == "linear":
            lr_t = lr * (1.0 - (t - 1) / max(steps, 1) + 1e-12)
        else:
            lr_t = lr
        F = st.step(lr_t, t)
        last = float(F)
        if record_history:
            hist.append(last)
        if F < best[0]:
            best = (float(F), st.Q.copy(), st.lam.copy())
    return {
        "Fo0": float(F0), "best_Fo": float(best[0]), "final_Fo": float(last),
        "Q": best[1], "lam": best[2], "history": hist,
    }


def ensemble_from_Q(Q, lam):
    """Return rho (r,r), betas (m,49,r,r) from block frame (Q,lam)."""
    Q = np.asarray(Q, dtype=np.complex128)
    lam = np.asarray(lam, dtype=np.float64)
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    betas = np.matmul(Xh, X)                       # (m,49,r,r)
    rho = betas[0].sum(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    # Normalise numerically to trace 1 (lam is already unit norm).
    tr = float(np.trace(rho).real)
    if tr > 0 and abs(tr - 1.0) > 1e-15:
        betas = betas / tr
        rho = rho / tr
    return rho, betas


class AdamState:
    """Adam on (Stiefel)^m x positive unit sphere, fast block-frame engine."""

    def __init__(self, Q0, lam0, beta1=0.9, beta2=0.999, eps=1e-12):
        self.Q = np.asarray(Q0, dtype=np.complex128).copy()
        self.lam = np.asarray(lam0, dtype=np.float64).copy()
        self.lam = np.maximum(self.lam, 1e-12)
        self.lam = self.lam / np.linalg.norm(self.lam)
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps

    def step(self, lr, t):
        Fo, GQ, gl = objective_grad(self.Q, self.lam, need_grad=True)
        self.mQ = self.beta1 * self.mQ + (1 - self.beta1) * GQ
        self.vQ = self.beta2 * self.vQ + (1 - self.beta2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - self.beta1 ** t)
        vhat = self.vQ / (1 - self.beta2 ** t)
        self.Q = orthonormalize_batch(self.Q - lr * mhat / (np.sqrt(vhat) + self.eps))
        self.ml = self.beta1 * self.ml + (1 - self.beta1) * gl
        self.vl = self.beta2 * self.vl + (1 - self.beta2) * (gl ** 2)
        mhat = self.ml / (1 - self.beta1 ** t)
        vhat = self.vl / (1 - self.beta2 ** t)
        lam = self.lam - lr * mhat / (np.sqrt(vhat) + self.eps)
        lam = np.maximum(lam, 1e-10)
        nrm = float(np.linalg.norm(lam))
        if not np.isfinite(nrm) or nrm <= 0:
            lam = np.ones_like(lam) / np.sqrt(len(lam))
        else:
            lam = lam / nrm
        self.lam = lam
        return Fo


def adam_run(Q0, lam0, steps=100, lr=0.03, lr_decay="cosine", min_lr_ratio=0.05,
             record_history=False):
    """Run Adam for `steps`; return best-Fo state, initial/final Fo and history."""
    Q0 = np.asarray(Q0, dtype=np.complex128)
    lam0 = np.asarray(lam0, dtype=np.float64)
    Fo0, _, _ = objective_grad(Q0, lam0, need_grad=False)
    st = AdamState(Q0, lam0)
    best = (float(Fo0), st.Q.copy(), st.lam.copy())
    hist = [] if record_history else None
    last = float(Fo0)
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) *
                         0.5 * (1 + np.cos(np.pi * (t - 1) / max(steps, 1))))
        elif lr_decay == "linear":
            lr_t = lr * (1.0 - (t - 1) / max(steps, 1) + 1e-12)
        else:
            lr_t = lr
        Fo = st.step(lr_t, t)
        last = float(Fo)
        if record_history:
            hist.append(last)
        if Fo < best[0]:
            best = (float(Fo), st.Q.copy(), st.lam.copy())
    return {
        "Fo0": float(Fo0), "best_Fo": float(best[0]), "final_Fo": float(last),
        "Q": best[1], "lam": best[2], "history": hist,
    }


def perturb_state(Q, lam, rng, noise=0.15, lam_noise=0.25):
    """Basin-hopping perturbation: additive complex noise + Stiefel retract,
    multiplicative log-normal perturbation of lam."""
    Q = np.asarray(Q, dtype=np.complex128)
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    scale = float(np.sqrt(np.mean(np.abs(Qf) ** 2)))
    Z = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    Qp = orthonormalize_batch(Q + (noise * scale) * Z)
    lam = np.asarray(lam, dtype=np.float64)
    lp = lam * np.exp(lam_noise * rng.normal(size=lam.shape))
    lp = np.maximum(lp, 1e-12)
    lp = lp / np.linalg.norm(lp)
    return Qp, lp


# --------------------------------------------------------------------------
# Conversions
# --------------------------------------------------------------------------

def _regularize_spectrum(w, floor_rel=1e-10, eps=1e-10):
    """Split eigenvalues into active (strictly positive) and a positive floor
    on inactive directions; sum is normalised to 1."""
    w = np.clip(np.asarray(w, dtype=np.float64), 0.0, None)
    tr = float(np.sum(w))
    if tr <= 0:
        raise ValueError("zero spectrum")
    w = w / tr
    wmax = float(np.max(w))
    active = w > max(1e-13, floor_rel * wmax)
    na = int(np.sum(active))
    if na == 0:
        raise ValueError("no active eigenvalues")
    wr = np.where(active, w * (1.0 - eps), eps / max(1, len(w) - na))
    wr = wr / float(np.sum(wr))
    return wr, active, na


def _orth_complement(A, r):
    """Return an r x (r-na) matrix with orthonormal columns orthogonal to the
    columns of A (r x na)."""
    na = A.shape[1]
    if na >= r:
        return np.zeros((r, 0), dtype=np.complex128)
    # QR of [A, random] gives an orthonormal basis; take the trailing columns.
    rng = np.random.default_rng(9876 + r * 31 + na)
    Z = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    Mx = np.concatenate([A, Z], axis=1)
    Qm, _ = np.linalg.qr(Mx, mode="reduced")
    # Qm is r x r; first na columns span A; trailing columns complement.
    return Qm[:, na:]


def state_from_W(W, r, eps=1e-4):
    """Build a K=1 block-frame (Q,lam) from rank-one frames W (m,49,r).

    W_i^* W_i should be the same rho for all i.  rho is diagonalised by a
    common right unitary; the frame becomes the K=1 block rows.
    Rank-deficient rho is regularised with weight eps on an exact orthonormal
    complement in C^49 (inactive frame columns), so the seed is a valid point
    of the Stiefel manifold while the active message subspace is unchanged."""
    W = np.asarray(W, dtype=np.complex128)
    m = W.shape[0]
    assert W.shape[1:] == (NV, r)
    H = W[0].conj().T @ W[0]
    H = 0.5 * (H + H.conj().T)
    tr = float(np.trace(H).real)
    if tr <= 0:
        raise ValueError("zero frame Gram")
    W = W / np.sqrt(tr)
    H = H / tr
    w, U = np.linalg.eigh(H)
    idx = np.argsort(w)[::-1]
    w = np.clip(w[idx], 0.0, None)
    U = U[:, idx]
    wr, active, na = _regularize_spectrum(w, eps=eps)
    lam = np.sqrt(wr)
    lam = lam / np.linalg.norm(lam)
    Wp = np.matmul(W, U)
    act_idx = np.where(active)[0]
    inact_idx = np.where(~active)[0]
    Q = np.zeros((m, NV, 1, r), dtype=np.complex128)
    for j, a in enumerate(act_idx):
        if w[a] > 0:
            Q[:, :, 0, a] = Wp[:, :, a] / np.sqrt(w[a])
    if len(inact_idx) > 0:
        rng = np.random.default_rng(24680 + r)
        for i in range(m):
            A = Q[i, :, 0, :][:, act_idx]            # 49 x na
            Z = rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
            Mx = np.concatenate([A, Z], axis=1)
            Qm, _ = np.linalg.qr(Mx, mode="reduced")  # 49 x r
            for j, a in enumerate(inact_idx):
                Q[i, :, 0, a] = Qm[:, na + j]
    # Guard against seeds whose messages do not share a common Gram matrix.
    Qf = Q.reshape(m, -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    orth_err = float(np.max(np.abs(G - np.eye(r)[None])))
    if not np.isfinite(orth_err) or orth_err > 1e-10:
        Q = orthonormalize_batch(Q)
    return Q, lam


def state_from_betas(rho, betas, r, eps=1e-12):
    """Exact block-frame conversion (K=r) of a general PSD ensemble with
    nominal rank r.  beta_i^u = B_i^u B_i^u with B=sqrt(beta) Hermitian.

    Uses the Hellinger square roots in the eigenbasis of rho.  Inactive rho
    directions (eigenvalue 0) are completed exactly at vertex 0 in the block
    row space, with a weight floor `eps`."""
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    assert rho.shape == (r, r) and betas.shape == (11, NV, r, r)
    rho = 0.5 * (rho + rho.conj().T)
    ev, U = np.linalg.eigh(rho)
    idx = np.argsort(ev)[::-1]
    ev = np.clip(ev[idx], 0.0, None)
    U = U[:, idx]
    tr = float(np.sum(ev))
    if tr <= 0:
        raise ValueError("zero rho")
    ev = ev / tr
    wr, active, na = _regularize_spectrum(ev, eps=eps)
    Bt = np.einsum("ab,iubc,cd->iuad", U.conj().T, betas / tr, U)
    Bt = 0.5 * (Bt + np.swapaxes(Bt.conj(), -1, -2))
    lam = np.sqrt(wr)
    lam = lam / np.linalg.norm(lam)
    m = betas.shape[0]
    Q = np.zeros((m, NV, r, r), dtype=np.complex128)
    act_idx = np.where(active)[0]
    inact_idx = np.where(~active)[0]
    # active columns: divide by sqrt(ev) (unregularised) so columns are exactly
    # orthonormal; the weight lam^2=(1-eps)*ev is carried by lam.
    for i in range(m):
        for u in range(NV):
            w, V = np.linalg.eigh(Bt[i, u])
            w = np.clip(w, 0.0, None)
            Bh = (V * np.sqrt(w)[None, :]) @ V.conj().T
            for a in act_idx:
                Q[i, u, :, a] = Bh[:, a] / np.sqrt(ev[a])
    # inactive columns: at vertex 0 (u=0), vectors in block-row C^r orthogonal
    # to the active columns at that vertex.
    if len(inact_idx) > 0:
        for i in range(m):
            A0 = Q[i, 0, :, act_idx]             # r x na
            Vc = _orth_complement(A0, r)          # r x (r-na)
            for j, a in enumerate(inact_idx):
                Q[i, 0, :, a] = Vc[:, j]
    return Q, lam


def save_state_npz(path, Q, lam, extra=None):
    """Save Q, lam, rho, betas and official residuals for a block-frame state."""
    rho, betas = ensemble_from_Q(Q, lam)
    data = {
        "Q": np.asarray(Q, dtype=np.complex128),
        "lam": np.asarray(lam, dtype=np.float64),
        "rho": np.asarray(rho, dtype=np.complex128),
        "betas": np.asarray(betas, dtype=np.complex128),
    }
    if extra:
        for k, v in extra.items():
            data[k] = np.asarray(v)
    np.savez(path, **data)
    return rho, betas


def official_residual(rho, betas):
    """Authoritative common/c7sq.verify_ensemble residual summary."""
    v = c7sq.verify_ensemble(np.asarray(rho, dtype=np.complex128),
                             np.asarray(betas, dtype=np.complex128))
    keep = ("residual_metric", "cross_product_fro_max", "sum_residual",
            "min_eig_rho", "min_eig_beta", "hermiticity_rho",
            "hermiticity_beta_max", "feasible_numeric_1e-12", "r", "m", "dim")
    return {k: v[k] for k in keep}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    return path


# --------------------------------------------------------------------------
# Structured seed families
# --------------------------------------------------------------------------

def _hash_array_summary(a):
    c = np.ascontiguousarray(a)
    return {"shape": list(c.shape), "dtype": str(c.dtype),
            "sha256": hashlib.sha256(c.tobytes()).hexdigest()}


def _rand_phases(rng, r):
    """Random unit phases per row and message."""
    return np.exp(2j * np.pi * rng.random((11, NV, 1)))


def _dihedral_aut(rng, kind="translation"):
    """Return list of 11 automorphism maps u -> u' of C7 strong C7."""
    maps = []
    if kind == "translation":
        # 10 shifts from a maximum independent set + 1 confusable extra shift
        shifts = [VERT[i] for i in INDEP10]
        shifts.append((1, 0))
        for t in shifts:
            maps.append(lambda u, t=t: ((u[0] + t[0]) % 7, (u[1] + t[1]) % 7))
    elif kind == "random_aut":
        for _ in range(11):
            sa = 1 if rng.random() < 0.5 else -1
            sb = 1 if rng.random() < 0.5 else -1
            ca = int(rng.integers(0, 7))
            cb = int(rng.integers(0, 7))
            swap = bool(rng.integers(0, 2))
            def f(u, sa=sa, sb=sb, ca=ca, cb=cb, swap=swap):
                a, b = u
                if swap:
                    a, b = b, a
                return ((sa * a + ca) % 7, (sb * b + cb) % 7)
            maps.append(f)
    elif kind == "clique_lines":
        # translation shifts along the 7 diagonal lines (b-a constant) plus
        # row/column lines; an 11-element shift multiset.
        shifts = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6),
                  (1, 0), (2, 0), (0, 1), (0, 2)]
        for t in shifts:
            maps.append(lambda u, t=t: ((u[0] + t[0]) % 7, (u[1] + t[1]) % 7))
    else:
        raise ValueError(kind)
    return maps


def _frames_from_base(Wbase, rng, kind="translation", phases=True):
    """W_i^u = phase_i(u) * Wbase[sigma_i(u)] (common Gram preserved)."""
    Wbase = np.asarray(Wbase, dtype=np.complex128)
    r = Wbase.shape[1]
    maps = _dihedral_aut(rng, kind)
    W = np.zeros((11, NV, r), dtype=np.complex128)
    for i in range(11):
        for u in range(NV):
            W[i, u] = Wbase[VERT_INDEX[maps[i](VERT[u])]]
    if phases:
        W = W * _rand_phases(rng, r)
    return W


def gram_rows_spectral(d):
    """Top-d PSD spectral Gram factor of M (49 x d rows)."""
    ev, V = np.linalg.eigh(M)
    idx = np.argsort(ev)[::-1]
    ev = ev[idx]
    V = V[:, idx]
    keep = ev > 1e-10
    ev = ev[keep][:d]
    V = V[:, keep][:, :d]
    return V * np.sqrt(ev)[None, :]


def gram_rows_theta_sdp(d, cache_path=None):
    """Rows g_u in C^d of the Lovasz-theta optimal Gram X of C7 strong C7.

    theta(G) = max <J,X> s.t. Tr X=1, X>=0, X_uv=0 on confusable edges.
    Solved once with cvxpy/CLARABEL and cached in outputs/theta_gram.npz.
    """
    if cache_path is None:
        cache_path = OUT / "theta_gram.npz"
    X = None
    if cache_path.exists():
        z = np.load(cache_path)
        X = np.asarray(z["X"], dtype=np.float64)
    if X is None:
        import cvxpy as cp
        Xv = cp.Variable((NV, NV), symmetric=True)
        cons = [Xv >> 0, cp.trace(Xv) == 1.0]
        for u in range(NV):
            for v in range(u + 1, NV):
                if M_INT[u, v]:
                    cons.append(Xv[u, v] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(Xv)), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        if Xv.value is None:
            raise RuntimeError("theta SDP failed: " + str(prob.status))
        X = np.asarray(Xv.value, dtype=np.float64)
        X = 0.5 * (X + X.T)
        np.savez(cache_path, X=X, theta=np.asarray(prob.value),
                 status=np.asarray(str(prob.status)))
    ev, V = np.linalg.eigh(X)
    idx = np.argsort(ev)[::-1]
    ev = np.clip(ev[idx], 0.0, None)
    V = V[:, idx]
    return V[:, :d] * np.sqrt(ev[:d])[None, :]


def base_matrix_theta(d, r, rng, variant="theta"):
    """Build a 49 x r base frame from a theta/spectral Gram factorisation.

    variant 'theta': Lovasz-theta optimal Gram rows; 'spectral': top-d PSD
    eigenspace of M; 'spectral_neg': top-d including negative eigs (Gram of
    M + shift).  A random d x r isometry mixes the ambient d coordinates."""
    if variant == "theta":
        G = gram_rows_theta_sdp(d)
    elif variant == "spectral":
        G = gram_rows_spectral(d)
    elif variant == "spectral_full":
        ev, V = np.linalg.eigh(M)
        idx = np.argsort(np.abs(ev))[::-1]
        ev = ev[idx][:d]
        V = V[:, idx][:, :d]
        G = V * np.sqrt(np.maximum(ev, 0.0))[None, :]
    else:
        raise ValueError(variant)
    # random isometry C^d -> C^r (d >= r)
    Z = rng.normal(size=(d, r)) + 1j * rng.normal(size=(d, r))
    U, _, Vh = np.linalg.svd(Z, full_matrices=False)
    R = U @ Vh
    Wb = G @ R
    # normalise frame trace to 1 via state_from_W (it divides by trace)
    return np.asarray(Wb, dtype=np.complex128)


def base_matrix_fourier(d, r, rng, variant="random_chars"):
    """49 x r Fourier/character base frame on Z7^2."""
    chars = [(p, q) for p in range(7) for q in range(7)]
    if variant == "line_chars":
        # r characters along a line (p, 2p) or similar
        chosen = [(a, (2 * a) % 7) for a in range(r)]
    elif variant == "box_chars":
        chosen = chars[:r]
    else:
        idx = rng.choice(len(chars), size=min(r, len(chars)), replace=False)
        chosen = [chars[int(j)] for j in idx]
    Wb = np.zeros((NV, r), dtype=np.complex128)
    w7 = np.exp(2j * np.pi / 7.0)
    for u, (a, b) in enumerate(VERT):
        for col, (p, q) in enumerate(chosen):
            Wb[u, col] = w7 ** ((p * a + q * b) % 7)
    return Wb / 7.0


def base_matrix_hadamard(d, r, rng, variant="dft_rows"):
    """49 x r base frame with rows drawn from a complex Hadamard/DFT matrix
    of order d (d = local dimension)."""
    F = np.exp(2j * np.pi * np.outer(np.arange(d), np.arange(d)) / d) / np.sqrt(d)
    Wb = np.zeros((NV, r), dtype=np.complex128)
    # linear map Z7^2 -> Z_d used to select a Hadamard row per vertex
    c1, c2 = int(rng.integers(1, 7)), int(rng.integers(0, 7))
    cols = rng.choice(d, size=min(r, d), replace=False)
    for u, (a, b) in enumerate(VERT):
        row = (c1 * a + c2 * b) % d
        for j, col in enumerate(cols):
            Wb[u, j] = F[row, int(col)]
    return Wb


def base_matrix_classical(r):
    """49 x r classical m=10 independent-set frame (rank-1 messages).

    Row g_i (i=0..9) of W_i is nonzero with constant vector 1/sqrt(r) on all
    r coordinates; other rows zero.  W_i^* W_i = (1/r) J_r = rho for all i,
    and Fo=0 for the 10 classical messages (padded to m=11 in the seed)."""
    I = [VERT[i] for i in INDEP10]
    v = np.ones(r, dtype=np.complex128) / np.sqrt(r)
    W = np.zeros((11, NV, r), dtype=np.complex128)
    for i in range(10):
        W[i, VERT_INDEX[I[i]], :] = v
    # 11th message: duplicate of message 0 (or optional vertex insertion)
    W[10, VERT_INDEX[I[0]], :] = v
    return W


def base_matrix_c7_umbrella(r, rng):
    """Clique-cover-inspired C7 umbrella / theta representation lifted to
    C7 strong C7 by diagonal line embeddings (7 lines b-a=const)."""
    # theta(C7) Gram from the 7x7 theta SDP, or analytic rank-3 umbrella.
    # Use the analytic optimum Gram of C7: solve small SDP quickly via cvxpy?
    # Instead use the positive spectral Gram of the 7-cycle closed-neighbour
    # matrix B; build per diagonal-line vectors of dimension 3 (top 3 eigvecs)
    # and lift each line by an independent random phase.
    B = np.zeros((7, 7))
    for i in range(7):
        for j in range(7):
            if min((i - j) % 7, (j - i) % 7) <= 1:
                B[i, j] = 1.0
    ev, V = np.linalg.eigh(B)
    idx = np.argsort(ev)[::-1]
    ev = ev[idx]
    V = V[:, idx]
    # 3-dimensional per-line frame (top 3 eigenvectors of the C7 closed-nbhd)
    k = min(3, r)
    Gl = V[:, :k] * np.sqrt(np.maximum(ev[:k], 0.0))[None, :]
    W = np.zeros((11, NV, r), dtype=np.complex128)
    # assign each vertex to one of 7 diagonal lines t=b-a mod 7; rows mix
    # a line-dependent random unitary and message shifts.
    for t in range(7):
        idxs = [VERT_INDEX[(a, (a + t) % 7)] for a in range(7)]
        Z = rng.normal(size=(k, r)) + 1j * rng.normal(size=(k, r))
        U, _, Vh = np.linalg.svd(Z, full_matrices=False)
        R = U @ Vh
        Bt = Gl @ R
        # message i gets line t shifted by i along the line
        for i in range(11):
            for jj, uidx in enumerate(idxs):
                W[i, uidx, :] += Bt[(jj + i) % 7, :] * np.exp(2j * np.pi * i * t / 7.0)
    return W


def random_stiefel_seed(r, rng, real=False, sparse_blocks=1):
    """Random full-rank general-PSD Stiefel seed (m,49,K=r,r)."""
    m, K = 11, r
    Z = rng.normal(size=(m, NV, K, r)) + 1j * rng.normal(size=(m, NV, K, r))
    if real:
        Z = Z.real + 0j
    if sparse_blocks < K:
        mask = np.zeros((K, 1))
        mask[:sparse_blocks, 0] = 1.0
        Z *= mask[None, None, :, :]
    Q = orthonormalize_batch(Z)
    lam = rng.dirichlet(np.ones(r))
    lam = np.sqrt(lam)
    return Q, lam


def random_frame_seed(r, rng, kind="gaussian", real=False):
    """Random rank-one frame seeds embedded at K=r block 0."""
    W = np.zeros((11, NV, r), dtype=np.complex128)
    if kind == "gaussian":
        Z = rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
        if real:
            Z = Z.real + 0j
        Wb = Z
    elif kind == "sparse":
        Wb = np.zeros((NV, r), dtype=np.complex128)
        nnz = max(1, int(rng.integers(1, 4)))
        for col in range(r):
            rows = rng.choice(NV, size=min(nnz, NV), replace=False)
            Wb[rows, col] = rng.normal(size=len(rows)) + 1j * rng.normal(size=len(rows))
    else:
        raise ValueError(kind)
    # random right unitary does not change Gram; use translation+phases
    maps = _dihedral_aut(rng, "random_aut")
    for i in range(11):
        for u in range(NV):
            W[i, u] = Wb[VERT_INDEX[maps[i](VERT[u])]]
    W = W * _rand_phases(rng, r)
    return state_from_W(W, r)


def classical_plus_extra_seed(r, rng, extra_mode="duplicate", rho_mix=0.0):
    """Clique/classical-code-inspired seeds: m=10 independent set + an 11th
    message inserted at a vertex outside the code (or a duplicate/perturbed
    copy), embedded in rank r."""
    I = [VERT[i] for i in INDEP10]
    v = np.ones(r, dtype=np.complex128) / np.sqrt(r)
    W = np.zeros((11, NV, r), dtype=np.complex128)
    for i in range(10):
        W[i, VERT_INDEX[I[i]], :] = v
    if extra_mode == "duplicate":
        W[10, VERT_INDEX[I[0]], :] = v
    elif extra_mode == "outside":
        inside = set(INDEP10)
        outside = [u for u in range(NV) if u not in inside]
        idx = int(rng.choice(outside))
        # random unit vector; start orthogonal-ish to conflicting code vectors
        z = rng.normal(size=r) + 1j * rng.normal(size=r)
        z = z / np.linalg.norm(z)
        W[10, idx, :] = z
        # compromise: keep common Gram = (1/r) I by spiking only at one row
        # (not equal to rho); Adam will correct; for the seed we bypass
        # state_from_W's exact common-Gram requirement by adding uniform
        # background so W10^*W10 ~ (1/r) I + tiny.
    else:
        raise ValueError(extra_mode)
    return state_from_W(W, r)


# --------------------------------------------------------------------------
# Prior warm seeds
# --------------------------------------------------------------------------

def load_prior_best_table(path=None):
    if path is None:
        path = OUT / "prior_best_by_rank.json"
    with open(path, "r") as f:
        return json.load(f)


def load_npz_arrays(path):
    with np.load(path, allow_pickle=True) as z:
        return {k: np.asarray(z[k]) for k in z.files}


def summary_record(agent_seed, d, r, family, tag, res, steps, lr, dt, extra=None):
    rec = {
        "agent": "qd-p2-w19", "d": int(d), "r": int(r),
        "family": family, "tag": tag, "steps": int(steps), "lr": float(lr),
        "Fo0": float(res["Fo0"]), "Fo_best": float(res["best_Fo"]),
        "Fo_final": float(res["final_Fo"]), "seconds": float(dt),
    }
    if extra:
        rec.update(extra)
    return rec
