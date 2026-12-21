#!/usr/bin/env python3
"""Efficient general block-frame engine for the m-message ensemble on C7^2.

Exact general-PSD-beta reformulation (lead insight):
  beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*,   K >= 1
  W_i (N x r), N = 49*K, rows indexed (u,k) equal to w_{i,u,k}^*,
  W_i^* W_i = rho  for all i,  W_i = Q_i diag(lam),  Q_i^* Q_i = I_r,
  MK o (W_i W_j^*) = 0  for i != j,  MK = M kron ones(K,K).
K = r is the exact general PSD beta ensemble at Schmidt rank r; K=1 is the
restricted rank-one-per-site frame ansatz.

Blockwise residuals
-------------------
Write X_i^u in C^{K x r} for the rows of message i at vertex u.  Then
    T_i^u := (X_i^u)^* X_i^u  (r x r Hermitian PSD)
    S_i^u := sum_{v ~ u} T_i^v    (M_{uv} = 1 iff u=v or confusable)
    A^u   := sum_j S_j^u
    Fo    := sum_i sum_u Tr(T_i^u (A^u - S_i^u))
           = 2 sum_{i<j} sum_{u,v} M_{uv} Tr(T_i^u T_j^v)
           = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2
    G_i^u := dFo/dW_i^u (Euclidean, dFo = 2 Re Tr(G^H dW)) = 2 X_i^u (A^u-S_i^u).

This is O(m * 49 * K * r^2) per evaluation, much faster than the dense
N x N products.  All conventions are checked against the dense formula and
finite differences in validate_block_frame.py.
"""
from __future__ import annotations

import os
import sys

import numpy as np

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert (M == M.T).all() and int(M.sum()) == NV * 9


def make_MK(K):
    """Block mask M kron ones(K,K); shape (49K, 49K)."""
    return np.kron(M, np.ones((K, K)))


def orthonormalize(Q):
    """Polar projection of a (..., N, r) array onto the complex Stiefel manifold."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def orthonormalize_batch(Q):
    """Polar projection for Q of shape (m, 49, K, r): flatten each message to
    (49K, r) and polar-project onto the Stiefel manifold."""
    Q = np.asarray(Q)
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    U, s, Vh = np.linalg.svd(Qf, full_matrices=False)
    return (U @ Vh).reshape(Q.shape)


def stiefel_project(Q, G):
    """Tangent-space projection of G at Q: G - Q (Q^* G)_sym."""
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def objective_dense(Q, lam, K, MK=None):
    """Dense reference objective: 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2."""
    m = Q.shape[0]
    Nk = NV * K
    W = (Q * lam[None, None, None, :]).reshape(m, Nk, -1)
    if MK is None:
        MK = make_MK(K)
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Kres = MK * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(Kres) ** 2))
    return Fo


def objective_grad(Q, lam, MK=None, need_grad=True):
    """Efficient objective and Riemannian gradient on the Stiefel product.

    Q : ndarray (m, 49, K, r) complex, orthonormal columns per message.
    lam : ndarray (r,) real > 0.
    Returns (Fo, GQ, gl) where GQ is the projected gradient on the product
    of Stiefel manifolds and gl = dFo/dlam.
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    # T[i,u,a,b] = sum_k conj(X[i,u,k,a]) X[i,u,k,b]
    T = np.einsum("iuka,iukb->iuab", X.conj(), X)
    # S[i,u,a,b] = sum_v M[u,v] T[i,v,a,b]
    S = np.einsum("uv,ivab->iuab", M, T)
    A = S.sum(axis=0)                       # (49, r, r)
    B = A[None, :, :, :] - S                # (m, 49, r, r)
    Fo = float(np.einsum("iuab,iuba->", T, B).real)
    if not need_grad:
        return Fo, None, None
    # dFo/dX[i,u,k,a] = 2 sum_b X[i,u,k,b] B[i,u,b,a]
    GX = 2.0 * np.einsum("iukb,iuba->iuka", X, B)
    # chain through X = Q diag(lam)
    GQraw = GX * lam[None, None, None, :]
    Gram = np.einsum("iuka,iukb->iab", Q.conj(), GQraw)      # Q^* GQraw
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, 1, 2)))
    GQ = GQraw - np.einsum("iukb,iba->iuka", Q, Asym)
    gl = 2.0 * np.einsum("iukb,iukb->b", Q.conj(), GX).real
    return Fo, GQ, gl


def frame_to_W(Q, lam):
    """W shape (m, 49*K, r)."""
    m = Q.shape[0]
    return (Q * lam[None, None, None, :]).reshape(m, -1, Q.shape[-1])


def frame_to_betas(Q, lam, K):
    """Return rho (r,r) and betas (m,49,r,r) for the ensemble.

    row (u,k) of W_i equals w_{i,u,k}^*  =>  beta_i^u = sum_k w w^* =
    sum_k conj(row)^T row  (i.e. X.conj().T @ X for X = rows (u,*) ).
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    W = frame_to_W(Q, lam)                      # (m, N, r)
    Wb = W.reshape(m, NV, K, r)
    betas = np.einsum("iuka,iukb->iuab", Wb.conj(), Wb)   # (m,49,r,r)
    rho = betas[0].sum(axis=0)
    return rho, betas


def betas_to_residuals(rho, betas):
    """Light self-contained residual audit (same quantities as common.verify_ensemble)."""
    m, nv, r, _ = betas.shape
    sum_res = 0.0
    for i in range(m):
        sum_res = max(sum_res, float(np.max(np.abs(betas[i].sum(axis=0) - rho))))
    conf_pairs = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf_pairs:
                worst = max(worst, float(np.linalg.norm(betas[i, u] @ betas[j, v])))
    return {"sum_residual": sum_res, "cross_product_fro_max": worst,
            "residual_metric": max(sum_res, worst)}


def save_npz(path, Q, lam, K, extra=None):
    """Save W/Q/lam/betas arrays deterministically (complex128) + basic metadata."""
    rho, betas = frame_to_betas(Q, lam, K)
    data = dict(Q=np.asarray(Q, dtype=np.complex128),
                lam=np.asarray(lam, dtype=np.float64),
                rho=np.asarray(rho, dtype=np.complex128),
                betas=np.asarray(betas, dtype=np.complex128))
    if extra:
        for k, v in extra.items():
            data[k] = np.asarray(v)
    np.savez(path, **data)
    return path


def load_npz(path):
    with np.load(path) as z:
        return {k: np.asarray(z[k]) for k in z.files}


class AdamState:
    """Adam on (Stiefel)^m x (positive sphere)^r (batched)."""
    def __init__(self, Q0, lam0, beta1=0.9, beta2=0.999, eps=1e-12):
        self.Q = np.asarray(Q0).copy()
        self.lam = np.asarray(lam0).copy()
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps

    def step(self, lr, t):
        lam = self.lam
        Fo, GQ, gl = objective_grad(self.Q, lam)
        self.mQ = self.beta1 * self.mQ + (1 - self.beta1) * GQ
        self.vQ = self.beta2 * self.vQ + (1 - self.beta2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - self.beta1 ** t)
        vhat = self.vQ / (1 - self.beta2 ** t)
        self.Q = orthonormalize_batch(self.Q - lr * mhat / (np.sqrt(vhat) + self.eps))
        self.ml = self.beta1 * self.ml + (1 - self.beta1) * gl
        self.vl = self.beta2 * self.vl + (1 - self.beta2) * (gl ** 2)
        mhat = self.ml / (1 - self.beta1 ** t)
        vhat = self.vl / (1 - self.beta2 ** t)
        lam = lam - lr * mhat / (np.sqrt(vhat) + self.eps)
        lam = np.maximum(lam, 1e-8)
        self.lam = lam / np.sqrt(np.sum(lam ** 2))
        return Fo

    def Eval(self):
        Fo, _, _ = objective_grad(self.Q, self.lam, need_grad=False)
        return Fo


def adam_run(Q0, lam0, steps=300, lr=0.02, lr_decay="cosine", min_lr_ratio=0.05):
    """Run Adam with optional cosine decay; return best (Fo, Q, lam, history)."""
    st = AdamState(Q0, lam0)
    best = (float("inf"), np.asarray(st.Q).copy(), st.lam.copy())
    hist = []
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) * 0.5 * (1 + np.cos(np.pi * (t - 1) / steps)))
        elif lr_decay == "const":
            lr_t = lr
        else:
            lr_t = lr
        Fo = st.step(lr_t, t)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = (float(Fo), np.asarray(st.Q).copy(), st.lam.copy())
    # recompute best exactly
    Fo_b = objective_dense(best[1], best[2], Q0.shape[2])
    return {"best_Fo_block": float(best[0]), "best_Fo_dense": float(Fo_b),
            "Q": best[1], "lam": best[2], "history": hist, "final_Fo": float(hist[-1])}


def random_init(m, K, r, seed, kind="complex", lam0=None):
    rng = np.random.default_rng(seed)
    Nk = NV * K
    if kind == "complex":
        Z = rng.normal(size=(m, Nk, r)) + 1j * rng.normal(size=(m, Nk, r))
    else:
        Z = rng.normal(size=(m, Nk, r)) + 0j
    Q = orthonormalize(Z)
    if lam0 is None:
        lam0 = np.ones(r) / np.sqrt(r)
    return Q, lam0.copy()


if __name__ == "__main__":
    # smoke test
    Q, lam = random_init(3, 1, 2, 0)
    print("smoke Fo", objective_grad(Q, lam)[0])


# =============================================================================
# Round-2 additions: fast shift-convolution engine, Y/frame conversions
# =============================================================================
_SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
_SHIDX = np.zeros((len(_SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(_SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        _SHIDX[_si, _u] = VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))


def objective_grad_fast(Q, lam, need_grad=True):
    """Optimized blockwise objective/gradient using the 9 torus shifts."""
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))          # (m,49,r,s)
    T = np.matmul(Xh, X)                           # (m,49,r,r)
    S = np.zeros_like(T)
    for si in range(len(_SHIFTS)):
        S += T[:, _SHIDX[si], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    Fo = float(np.sum(T * np.swapaxes(B, -1, -2)).real)
    if not need_grad:
        return Fo, None, None
    GX = 2.0 * np.matmul(X, B)                     # (m,49,s,r)
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return Fo, GQ, gl


def orthonormalize_batch_fast(Q, clamp=1e-12):
    """Polar projection via r x r Gram eigendecomposition (batched)."""
    Q = np.asarray(Q)
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginv = np.matmul(V * (w ** -0.5)[..., None, :], np.conj(np.swapaxes(V, -1, -2)))
    return np.matmul(Qf, Ginv).reshape(Q.shape)


class AdamStateFast:
    """Adam on (Stiefel)^m x positive sphere with fast objective/gradient."""
    def __init__(self, Q0, lam0, beta1=0.9, beta2=0.999, eps=1e-12):
        self.Q = np.asarray(Q0).copy()
        self.lam = np.asarray(lam0).copy()
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps

    def step(self, lr, t):
        lam = self.lam
        Fo, GQ, gl = objective_grad_fast(self.Q, lam, need_grad=True)
        self.mQ = self.beta1 * self.mQ + (1 - self.beta1) * GQ
        self.vQ = self.beta2 * self.vQ + (1 - self.beta2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - self.beta1 ** t)
        vhat = self.vQ / (1 - self.beta2 ** t)
        self.Q = orthonormalize_batch_fast(self.Q - lr * mhat / (np.sqrt(vhat) + self.eps))
        self.ml = self.beta1 * self.ml + (1 - self.beta1) * gl
        self.vl = self.beta2 * self.vl + (1 - self.beta2) * (gl ** 2)
        mhat = self.ml / (1 - self.beta1 ** t)
        vhat = self.vl / (1 - self.beta2 ** t)
        lam = lam - lr * mhat / (np.sqrt(vhat) + self.eps)
        lam = np.maximum(lam, 1e-8)
        self.lam = lam / np.sqrt(np.sum(lam ** 2))
        return Fo


def adam_run_fast(Q0, lam0, steps=1000, lr=0.02, lr_decay="cosine",
                  min_lr_ratio=0.05, eval_every=0, callback=None):
    """Fast Adam with optional cosine decay; returns best state and history."""
    st = AdamStateFast(Q0, lam0)
    best = (float("inf"), np.asarray(st.Q).copy(), st.lam.copy())
    hist = []
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) * 0.5 *
                         (1 + np.cos(np.pi * (t - 1) / steps)))
        elif lr_decay == "const":
            lr_t = lr
        else:
            lr_t = lr
        Fo = st.step(lr_t, t)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = (float(Fo), np.asarray(st.Q).copy(), st.lam.copy())
        if callback is not None and eval_every and (t % eval_every == 0):
            callback(t, Fo)
    return {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
            "history": hist, "final_Fo": float(hist[-1]) if hist else float("nan")}


# ---- Y <-> frame conversions -------------------------------------------------
def W_from_Y(Y):
    """Y (m,49,r,s) -> W (m,49*s,r) with beta=Y Y^* and W_i^*W_i=sum_u beta_i^u."""
    m = Y.shape[0]
    r = Y.shape[2]
    s = Y.shape[3]
    return np.conj(Y.transpose(0, 1, 3, 2)).reshape(m, NV * s, r)


def frame_to_Y(Q, lam):
    """Q (m,49,s,r), lam (r,) -> Y (m,49,r,s) with beta_i^u = Y_i^u Y_i^{u*}."""
    m, _, s, r = Q.shape
    W = (Q * lam[None, None, None, :]).reshape(m, NV, s, r)
    return np.conj(W.transpose(0, 1, 3, 2))


def frame_project(W):
    """Project arbitrary W (m,N,r) to frame-exact (Q,lam): polar + averaged H."""
    W = np.asarray(W)
    m, N, r = W.shape
    Qs = np.zeros_like(W, dtype=complex)
    Hbar = np.zeros((r, r), dtype=complex)
    for i in range(m):
        U, sv, Vh = np.linalg.svd(W[i], full_matrices=False)
        Qs[i] = U @ Vh
        Hbar += Vh.conj().T @ np.diag(sv) @ Vh
    Hbar /= m
    Hbar = 0.5 * (Hbar + Hbar.conj().T)
    w, R = np.linalg.eigh(Hbar)
    w = np.clip(w, 0.0, None)
    # Hbar is rho^{1/2}; its eigenvalues are lam (rho = diag(lam^2)),
    # so lam = w normalized to unit norm (exact reparametrisation W_i -> W_i R).
    ss = float(np.sum(w ** 2))
    if ss <= 0:
        lam = np.ones(r) / np.sqrt(r)
    else:
        lam = w / np.sqrt(ss)
    Qs = Qs @ R
    return Qs.reshape(m, NV, -1, r), lam


def factor_betas_to_Y(betas, r, s):
    """Truncated spectral factors Y (m,49,r,s) of PSD betas (m,49,r,r): beta ~ Y Y^*."""
    m = betas.shape[0]
    Y = np.zeros((m, NV, r, s), dtype=complex)
    for i in range(m):
        for u in range(NV):
            ev, V = np.linalg.eigh(0.5 * (betas[i, u] + betas[i, u].conj().T))
            idx = np.argsort(ev)[::-1][:s]
            Y[i, u] = V[:, idx] * np.sqrt(np.clip(ev[idx], 0.0, None))[None, :]
    return Y


def ensemble_from_Q(Q, lam):
    """Return rho (r,r), betas (m,49,r,r), Y (m,49,r,s) from frame (Q,lam)."""
    m, _, s, r = Q.shape
    Y = frame_to_Y(Q, lam)
    betas = np.einsum("iuak,iubk->iuab", Y, Y.conj())
    rho = betas[0].sum(axis=0)
    return rho, betas, Y
