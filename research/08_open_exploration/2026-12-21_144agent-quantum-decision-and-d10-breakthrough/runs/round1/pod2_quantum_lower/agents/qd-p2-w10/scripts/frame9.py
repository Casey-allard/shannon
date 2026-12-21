#!/usr/bin/env python3
"""qd-p2-w10 engine: d=9 local-dimension projective / block-frame search on C7^2.

Exact problem conventions are those of PRIOR/common/c7sq.py (read-only):
  VERT 49 vertices of C7 strong C7; M[u,v]=1 iff u,v confusable (u==v or edge).
  m=11 messages; rho r x r PSD trace 1; beta_i^u PSD r x r;
     sum_u beta_i^u = rho   for all i,
     beta_i^u beta_j^v = 0 for i != j and M[u,v]=1.

Block-frame factor ansatz (general PSD beta, factor rank K):
  beta_i^u = Y_i^u Y_i^{uH},  Y_i^u shape (r, K)
  X_i^u := Y_i^{uH} shape (K, r);  rows of W_i are (u,k) with w_{i,u,k}^* = X_i^u[k].
  W_i = Q_i diag(lam), Q_i shape (49,K,r), Q_i^* Q_i = I_r, lam real > 0,
  ||lam||_2 = 1  ==>  sum_u beta_i^u = diag(lam^2) = rho for every i (exact sum).
  Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2
     = 2 sum_{i<j} ||Y_i^{uH} Y_j^v||^2 summed over confusable u,v
     = sum_i sum_u Tr(T_i^u (A^u - S_i^u)),  T_i^u = X_i^{uH} X_i^u.
  Fo = 0 iff exact zero-error ensemble (zero set equivalence only; Fo is not
  the verifier's Frobenius residual metric on beta products).

K=1 is rank-one-per-site projective frames W_i (49 x r).  K=s is factor rank s.
K=r is complete for general PSD beta at Schmidt rank r.

Optimisers:
  * Adam on (Stiefel)^m x positive sphere (exact-sum by parametrisation),
  * scipy L-BFGS-B on raw W with a smooth exact-sum penalty (then frame
    projection to the exact-sum manifold),
  * frame_project: polar projection to W_i=Q_i diag(lam) with shared rho.

All formulas are validated against the dense objective and finite differences
in validate_engine.py.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]
M = np.array([[1.0 if all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(VERT[u], VERT[v]))
               else 0.0 for v in range(NV)] for u in range(NV)], dtype=np.float64)
assert (M == M.T).all() and int(M.sum()) == NV * 9

_SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
_SHIDX = np.zeros((len(_SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(_SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        _SHIDX[_si, _u] = VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))
assert all(M[u, _SHIDX[si, u]] == 1.0 for si in range(9) for u in range(NV))


# ---------------------------------------------------------------------------
# Stiefel / exact-sum helpers
# ---------------------------------------------------------------------------
def orthonormalize(Z, dtype=np.complex128, clamp=1e-13):
    """Polar orthonormalise last two axes: Z (..., N, r) -> Q with Q^*Q=I_r.

    For r small this uses the r x r Gram eigendecomposition (batched).
    Works for real (dtype float64) and complex arrays.
    """
    Z = np.asarray(Z, dtype=dtype)
    lead = Z.shape[:-2]
    N_, r = Z.shape[-2], Z.shape[-1]
    Zf = Z.reshape(-1, N_, r)
    G = np.matmul(np.conj(np.swapaxes(Zf, -1, -2)), Zf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginv = np.matmul(V * (w ** -0.5)[..., None, :], np.conj(np.swapaxes(V, -1, -2)))
    Q = np.matmul(Zf, Ginv)
    return Q.reshape(*lead, N_, r)


def orthonormalize_Q(Q, dtype=None):
    """Orthonormalise every message frame Q_i of shape (m,49,K,r) at once."""
    if dtype is None:
        dtype = Q.dtype
    m = Q.shape[0]
    r = Q.shape[-1]
    return orthonormalize(Q.reshape(m, -1, r), dtype=dtype).reshape(Q.shape)


def tangent_project(Q, G):
    """Project ambient gradient G onto tangent space of (Stiefel)^m at Q.

    The Stiefel constraint is per message: flatten (49,K) into N=49K and use
    Q_i^* G_i summed over all vertices/blocks (not per vertex).
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    Gf = G.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)   # (m,r,r)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    return (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)


def objective_grad(Q, lam, need_grad=True):
    """Fast Fo and Riemannian gradient on (Stiefel)^m x sphere.

    Q : (m,49,K,r) with Q_i^* Q_i = I_r.  lam : (r,) real.
    Returns (Fo, GQ, gl); GQ is the tangent-space gradient (Q^* GQ skew),
    gl = dFo/dlam.
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)                               # (m,49,r,r)
    S = np.zeros_like(T)
    for si in range(len(_SHIFTS)):
        S += T[:, _SHIDX[si], :, :]
    A = S.sum(axis=0)                                   # (49,r,r)
    B = A[None, :, :, :] - S
    Fo = float(np.sum(T * np.swapaxes(B, -1, -2)).real)
    if not need_grad:
        return Fo, None, None
    GX = 2.0 * np.matmul(X, B)                          # (m,49,K,r)
    GQraw = GX * lam[None, None, None, :]
    GQ = tangent_project(Q, GQraw)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return Fo, GQ, gl


def objective_grad_R(Q, lam, need_grad=True):
    """Residual-aligned energy R = sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2.

    beta_i^u = T_i^u = X_i^{uH} X_i^u.  R is quartic in T (degree 8 in X) and
    its gradient uses D_i^u = (T_i^u H_i^u + H_i^u T_i^u)/2 with
    H_i^u = sum_{j!=i} sum_v M_uv (T_j^v)^2.
    Returns (R, GQ, gl) with the same tangent-gradient convention as
    objective_grad.
    """
    m = Q.shape[0]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)                               # (m,49,r,r)
    Qsq = np.matmul(T, T)                              # (m,49,r,r)
    Sq_all = Qsq.sum(axis=0)                           # (49,r,r)
    A = np.zeros_like(Sq_all)
    for si in range(len(_SHIFTS)):
        A += Sq_all[_SHIDX[si]]
    S = np.zeros_like(Qsq)
    for si in range(len(_SHIFTS)):
        S += Qsq[:, _SHIDX[si], :, :]
    H = A[None, :, :, :] - S
    R = 0.5 * float(np.sum(Qsq * np.swapaxes(H, -1, -2)).real)
    if not need_grad:
        return R, None, None
    # 2 Re Tr((X D)^H dX) with D=(TH+HT)/2 equals 2 Re Tr(GX^H dX) for
    # GX=X(TH+HT); the factor 2 below was checked by finite differences.
    GX = np.matmul(X, np.matmul(T, H) + np.matmul(H, T))
    GQraw = GX * lam[None, None, None, :]
    GQ = tangent_project(Q, GQraw)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return R, GQ, gl


def objective_dense(Q, lam):
    """Dense reference objective 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2."""
    m = Q.shape[0]
    K = Q.shape[2]
    r = Q.shape[-1]
    W = (Q * lam[None, None, None, :]).reshape(m, NV * K, r)
    MK = np.kron(M, np.ones((K, K)))
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Kres = MK * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(Kres) ** 2))
    return Fo


def frame_to_betas(Q, lam):
    """Return rho (r,r), betas (m,49,r,r), Y (m,49,r,K) from exact-sum frame."""
    m, _, K, r = Q.shape
    X = Q * lam[None, None, None, :]                   # rows w^*
    Y = np.conj(np.swapaxes(X, -1, -2))               # Y_i^u = X_i^{uH}, shape (m,49,r,K)
    betas = np.matmul(Y, np.conj(np.swapaxes(Y, -1, -2)))
    rho = betas[0].sum(axis=0)
    return rho, betas, Y


def frame_project(W, dtype=np.complex128, eps_lam=1e-7):
    """Project arbitrary W (m,N,r) to exact-sum frame W_i=Q_i diag(lam).

    Hbar = (1/m) sum_i sqrt(W_i^* W_i) = average Gram root; eigendecompose;
    lam = positive eigenvalues normalised to unit norm; Q_i = polar(W_i) R.
    """
    W = np.asarray(W, dtype=dtype)
    m, N_, r = W.shape
    Qs = np.zeros_like(W)
    Hbar = np.zeros((r, r), dtype=dtype)
    for i in range(m):
        U, sv, Vh = np.linalg.svd(W[i], full_matrices=False)
        Qs[i] = U @ Vh
        Hbar += (Vh.conj().T * sv[None, :]) @ Vh
    Hbar /= m
    Hbar = 0.5 * (Hbar + Hbar.conj().T)
    w, R = np.linalg.eigh(Hbar)
    w = np.clip(w, 0.0, None)
    if float(np.sum(w ** 2)) <= 0:
        lam = np.ones(r) / np.sqrt(r)
    else:
        lam = w / np.sqrt(float(np.sum(w ** 2)))
    lam = lam + eps_lam
    lam = lam / np.sqrt(float(np.sum(lam ** 2)))
    Qs = np.matmul(Qs, R)
    return Qs.reshape(m, -1, r), lam.astype(np.float64)


def ensemble_from_Q(Q, lam):
    rho, betas, Y = frame_to_betas(Q, lam)
    return rho, betas, Y


def betas_from_raw_W(W):
    """Raw W (m,N,r) rows w^* (any); return rho=betas[0].sum and betas."""
    W = np.asarray(W)
    m, N_, r = W.shape
    G = np.matmul(np.conj(np.swapaxes(W, -1, -2)), W)   # W_i^* W_i
    betas = np.zeros((m, NV, r, r), dtype=W.dtype)
    # block k of W rows (u,k): beta = sum_k conj(W[u,k])^T W[u,k]
    K = N_ // NV
    Wb = W.reshape(m, NV, K, r)
    betas = np.einsum("iuka,iukb->iuab", Wb.conj(), Wb)
    rho = betas[0].sum(axis=0)
    return rho, betas, G


# ---------------------------------------------------------------------------
# Adam on exact-sum manifold
# ---------------------------------------------------------------------------
class AdamState:
    def __init__(self, Q0, lam0, beta1=0.9, beta2=0.999, eps=1e-12, objective="Fo"):
        self.objective = objective
        self.Q = np.asarray(Q0).copy()
        self.lam = np.asarray(lam0, dtype=np.float64).copy()
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps
        self.dtype = self.Q.dtype

    def step(self, lr, t):
        if self.objective == "R":
            Fo, GQ, gl = objective_grad_R(self.Q, self.lam, need_grad=True)
        else:
            Fo, GQ, gl = objective_grad(self.Q, self.lam, need_grad=True)
        b1, b2 = self.beta1, self.beta2
        self.mQ = b1 * self.mQ + (1 - b1) * GQ
        self.vQ = b2 * self.vQ + (1 - b2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - b1 ** t)
        vhat = self.vQ / (1 - b2 ** t)
        Qnew = self.Q - lr * mhat / (np.sqrt(vhat) + self.eps)
        self.Q = orthonormalize_Q(Qnew, dtype=self.dtype)
        self.ml = b1 * self.ml + (1 - b1) * gl
        self.vl = b2 * self.vl + (1 - b2) * (gl ** 2)
        mhatl = self.ml / (1 - b1 ** t)
        vhatl = self.vl / (1 - b2 ** t)
        lam = self.lam - lr * mhatl / (np.sqrt(vhatl) + self.eps)
        lam = np.maximum(lam, 1e-10)
        self.lam = lam / np.sqrt(float(np.sum(lam ** 2)))
        return Fo


def adam_run(Q0, lam0, steps=1000, lr=0.05, lr_decay="cosine", min_lr_ratio=0.02,
             callback=None, callback_every=0, objective="Fo"):
    """Adam with cosine decay; tracks best by Fo (or R).  Returns dict."""
    st = AdamState(Q0, lam0, objective=objective)
    if objective == "R":
        Fo0 = objective_grad_R(Q0, lam0, need_grad=False)[0]
    else:
        Fo0 = objective_grad(Q0, lam0, need_grad=False)[0]
    best = (float("inf"), np.asarray(st.Q).copy(), st.lam.copy())
    hist = []
    t0 = time.time()
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) * 0.5 *
                         (1 + np.cos(np.pi * (t - 1) / max(steps - 1, 1))))
        elif lr_decay == "linear":
            lr_t = lr * (1 - (1 - min_lr_ratio) * (t - 1) / max(steps - 1, 1))
        else:
            lr_t = lr
        Fo = st.step(lr_t, t)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = (float(Fo), np.asarray(st.Q).copy(), st.lam.copy())
        if callback is not None and callback_every and t % callback_every == 0:
            callback(t, Fo)
    out = {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
           "history": hist, "final_Fo": float(hist[-1]) if hist else float("nan"),
           "elapsed": time.time() - t0}
    if objective == "R":
        out["best_R"] = out["best_Fo"]
        out["best_Fo"] = float(objective_grad(best[1], best[2], need_grad=False)[0])
    return out


def multi_stage_adam(Q0, lam0, stages=((1000, 0.05), (1000, 0.01), (1000, 0.002))):
    """Run Adam in stages, warm-starting each from the previous best."""
    Q, lam = np.asarray(Q0).copy(), np.asarray(lam0, dtype=np.float64).copy()
    logs = []
    total_elapsed = 0.0
    best_before = None
    for (steps, lr) in stages:
        Fo0 = objective_grad(Q, lam, need_grad=False)[0]
        res = adam_run(Q, lam, steps=steps, lr=lr, lr_decay="cosine", min_lr_ratio=0.02)
        total_elapsed += res["elapsed"]
        logs.append({"steps": int(steps), "lr": float(lr), "Fo_start": float(Fo0),
                     "best_Fo": float(res["best_Fo"]), "final_Fo": float(res["final_Fo"]),
                     "elapsed": float(res["elapsed"])})
        Q, lam = res["Q"], res["lam"]
    return {"Q": Q, "lam": lam, "best_Fo": float(objective_grad(Q, lam, need_grad=False)[0]),
            "stages": logs, "elapsed": float(total_elapsed)}


# ---------------------------------------------------------------------------
# L-BFGS-B on raw W with exact-sum penalty
# ---------------------------------------------------------------------------
def _pack(W, dtype):
    if np.iscomplexobj(W):
        return np.concatenate([W.real.ravel(), W.imag.ravel()])
    return W.real.ravel().copy()


def _unpack(x, shape, dtype):
    n = int(np.prod(shape))
    if np.issubdtype(dtype, np.complexfloating):
        return (x[:n] + 1j * x[n:]).reshape(shape).astype(dtype)
    return x[:n].reshape(shape).astype(dtype)


def penalty_objective_grad(x, shape, dtype, mu_sum, mu_trace):
    """Fo(W) + mu_sum*sum_i||G_i-Gbar||_F^2 + mu_trace*(Re tr Gbar - 1)^2.

    Gradients use dF = 2 Re Tr(G^H dW), packed as 2*[Re G, Im G].
    """
    W = _unpack(np.asarray(x, dtype=np.float64), shape, dtype)
    m, N_, r = W.shape
    K = N_ // NV
    Wb = W.reshape(m, NV, K, r)
    Xh = np.conj(np.swapaxes(Wb, -1, -2))
    T = np.matmul(Xh, Wb)                               # (m,49,r,r)
    S = np.zeros_like(T)
    for si in range(len(_SHIFTS)):
        S += T[:, _SHIDX[si], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    Fo = float(np.sum(T * np.swapaxes(B, -1, -2)).real)
    GX = 2.0 * np.matmul(Wb, B)
    # gradient of Fo wrt W (in dF=2 Re Tr(G^H dW) convention is G=GX? check:
    # factor_engine: dFo/dX=2 X B, with dFo=2 Re Tr(G^H dX) => G = GX.
    G = GX.copy()
    # G_i = W_i^* W_i = T_i summed over u?  T[i,u] = W_{iu}^* W_{iu}; sum_u
    G_i = T.sum(axis=1)                                 # (m,r,r)
    Gbar = G_i.mean(axis=0)
    E_i = G_i - Gbar
    pen_sum = float(np.sum(np.abs(E_i) ** 2))
    G += 2.0 * mu_sum * (Wb @ E_i[:, None, :, :])       # each j: 2 W_j E_j, broadcast over u
    t = float(Gbar.real.trace())
    pen_tr = mu_trace * (t - 1.0) ** 2
    G += (2.0 * mu_trace * (t - 1.0) / m) * Wb
    # pack gradient for real variables
    if np.issubdtype(dtype, np.complexfloating):
        grad = np.concatenate([2.0 * G.real.ravel(), 2.0 * G.imag.ravel()])
    else:
        grad = 2.0 * G.real.ravel()
    return Fo + mu_sum * pen_sum + pen_tr, grad, {"Fo": Fo, "pen_sum": pen_sum,
                                                  "pen_trace": pen_tr,
                                                  "sum_res": float(np.max(np.abs(E_i)))}


def lbfgsb_raw(W0, mu_sum=10.0, mu_trace=10.0, maxiter=300, dtype=np.complex128,
               ftol=1e-15, gtol=1e-10, maxcor=25, verbose=False):
    """L-BFGS-B on raw W with exact-sum penalty; returns raw W, info."""
    from scipy.optimize import minimize
    W0 = np.asarray(W0, dtype=dtype)
    shape = W0.shape
    x0 = _pack(W0, dtype)
    cnt = {"n": 0}

    def fg(x):
        f, g, info = penalty_objective_grad(x, shape, dtype, mu_sum, mu_trace)
        cnt["n"] += 1
        return f, g

    t0 = time.time()
    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": int(maxiter), "maxcor": int(maxcor),
                            "ftol": ftol, "gtol": gtol, "maxls": 40})
    W = _unpack(res.x, shape, dtype)
    f, g, info = penalty_objective_grad(res.x, shape, dtype, mu_sum, mu_trace)
    return {"W": W, "success": bool(res.success), "status": int(res.status),
            "message": str(res.message), "nit": int(getattr(res, "nit", -1)),
            "nfev": int(cnt["n"]), "fun": float(f), "info": info,
            "elapsed": time.time() - t0}


# ---------------------------------------------------------------------------
# Structured seed generators (return raw Z (m,49,K,r), lam; caller orthogonalises)
# ---------------------------------------------------------------------------
def seed_random(m, K, r, seed=0, real=False):
    rng = np.random.default_rng(seed)
    shape = (m, NV * K, r)
    if real:
        Z = rng.normal(size=shape).astype(np.float64)
        dtype = np.float64
    else:
        Z = (rng.normal(size=shape) + 1j * rng.normal(size=shape)).astype(np.complex128)
        dtype = np.complex128
    Q = orthonormalize(Z, dtype=dtype).reshape(m, NV, K, r)
    lam = np.ones(r) / np.sqrt(r)
    return Q, lam


def _freq_list():
    # 9 frequencies of Z7^2 (a 3x3 grid) for complex DFT-like seed
    return [(p, q) for p in (-1, 0, 1) for q in (-1, 0, 1)]


def seed_dft(m, K, r, seed=0, real=False, variant=0):
    """DFT/character-like structured frame seed on Z7^2 x message phase shifts.

    Complex: 9 characters chi_{(p,q)}(a,b)=exp(2pi i (pa+qb)/7)/7.
    Real:    DC + 4 cos/sin frequency pairs (9 real orthonormal functions).
    Messages get lattice shifts (s_i,t_i) and frequency-dependent phase twists;
    for K>1 extra blocks use different frequencies / twists; all columns are
    polar-orthonormalised per message.
    """
    rng = np.random.default_rng(seed)
    m_g = m
    inds = np.arange(NV)
    A = np.array([VERT[u][0] for u in inds])
    B = np.array([VERT[u][1] for u in inds])
    if real:
        # DC + 4 pairs chosen deterministically or randomly
        rng2 = np.random.default_rng(seed + 1000)
        allpairs = []
        for p in range(4):
            for q in range(4):
                if p == 0 and q == 0:
                    continue
                if (p, q) in allpairs:
                    continue
                # orbit representative under sign
                if (7 - p, 7 - q) in allpairs:
                    continue
                allpairs.append((p, q))
        if variant == 0:
            pairs = [(1, 0), (0, 1), (1, 1), (1, 6)]
        else:
            pairs = [allpairs[int(i)] for i in rng2.choice(len(allpairs), 4, replace=False)]
        D = np.zeros((NV, 9), dtype=np.float64)
        D[:, 0] = 1.0 / 7.0
        for j, (p, q) in enumerate(pairs):
            th = 2 * np.pi * (p * A + q * B) / 7.0
            D[:, 1 + 2 * j] = np.cos(th) / (7.0 / np.sqrt(2.0))
            D[:, 2 + 2 * j] = np.sin(th) / (7.0 / np.sqrt(2.0))
        # check orthonormal
        Z = np.zeros((m_g, NV, K, 9), dtype=np.float64)
        # message shifts and pair phases
        shifts = [((i * 3 + 2) % 7, (i * 5 + 1) % 7) for i in range(m_g)]
        for i in range(m_g):
            s, t = shifts[i]
            # shift only rotates cos/sin pairs; amplitude static
            for j in range(K):
                for pj in range(4):
                    p, q = pairs[pj]
                    ph = 2 * np.pi * (p * s + q * t) / 7.0
                    th = 2 * np.pi * (p * A + q * B) / 7.0 + ph + rng.uniform(0, 2 * np.pi)
                    blk = (j * 7 + 0) % NV
                    # use block j to twist frequency set
                    Z[i, :, j, 0] += 0.0
                    cc, ss = np.cos(th), np.sin(th)
                    if j == 0:
                        Z[i, :, j, 1 + 2 * pj] += cc / (7.0 / np.sqrt(2.0))
                        Z[i, :, j, 2 + 2 * pj] += ss / (7.0 / np.sqrt(2.0))
                    else:
                        # extra block: use shifted frequencies p_j+q*...
                        p2, q2 = (p * (j + 1)) % 7, (q * (j + 1) + j) % 7
                        th2 = 2 * np.pi * (p2 * A + q2 * B) / 7.0 + (j + 1) * ph
                        Z[i, :, j, 1 + 2 * pj] += np.cos(th2) / (7.0 / np.sqrt(2.0))
                        Z[i, :, j, 2 + 2 * pj] += np.sin(th2) / (7.0 / np.sqrt(2.0))
                    Z[i, :, j, 0] += 1.0 / 7.0
        # subtle: compress to r=9 target (block columns already 9)
        Z = Z.reshape(m_g, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.float64).reshape(m_g, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam
    else:
        freqs = _freq_list()
        Z = np.zeros((m_g, NV, K, 9), dtype=np.complex128)
        shifts = [((i * 3 + 2) % 7, (i * 5 + 1) % 7) for i in range(m_g)]
        for i in range(m_g):
            s, t = shifts[i]
            for j in range(K):
                for l, (p, q) in enumerate(freqs):
                    p2 = p + j * ((i % 3) - 1)
                    q2 = q + j * ((i % 2) + 1)
                    # message-dependent twist so messages are not pure shifts
                    th = 2 * np.pi * (p2 * (A + s) + q2 * (B + t)) / 7.0
                    th += rng.uniform(0, 2 * np.pi)
                    Z[i, :, j, l] = np.exp(1j * th) / 7.0
        Z = Z.reshape(m_g, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.complex128).reshape(m_g, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam


def _weyl7(real=False):
    """7-dim Weyl-Heisenberg clock X, shift Z; real Fourier representation."""
    w = np.exp(2j * np.pi / 7.0)
    Xc = np.zeros((7, 7), dtype=np.complex128)         # shift |k> -> |k+1>
    for k in range(7):
        Xc[(k + 1) % 7, k] = 1.0
    Zc = np.diag(w ** np.arange(7)).astype(np.complex128)
    if not real:
        return Xc, Zc
    # real orthogonal representation in Fourier basis: shift = diag(e^{2pi i f/7})
    # on Fourier basis; clock = translation (permutation in Fourier basis) is not
    # real either.  Use real rotation blocks: shift acts on cos/sin pairs as
    # rotations by 2pi f/7; clock = cyclic permutation of the 7 time samples
    # conjugated by real DFT.  Both real orthogonal.
    # real DFT basis: column 0 = 1/sqrt7; pairs c_f, s_f.
    C = np.zeros((7, 7))
    C[:, 0] = 1 / np.sqrt(7)
    for f in range(1, 4):
        C[:, 2 * f - 1] = np.sqrt(2 / 7) * np.cos(2 * np.pi * f * np.arange(7) / 7)
        C[:, 2 * f] = np.sqrt(2 / 7) * np.sin(2 * np.pi * f * np.arange(7) / 7)
    # shift in time = diagonal rotation on each pair in Fourier basis
    D = np.zeros((7, 7))
    D[0, 0] = 1.0
    for f in range(1, 4):
        th = 2 * np.pi * f / 7.0
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        idx = [2 * f - 1, 2 * f]
        D[np.ix_(idx, idx)] = R
    # First generator: time cyclic shift (rotates every Fourier pair by 2*pi*f/7).
    P = C @ D @ C.T
    # Second real orthogonal generator of order 7: rotate only the f=1 Fourier
    # pair by 2*pi/7, leaving the other modes fixed.  It does not commute with P,
    # so the orbit under P^a Q^b (a,b in Z7) spans a full Z7^2-like pattern.
    D1 = np.eye(7)
    th1 = 2 * np.pi / 7.0
    R1 = np.array([[np.cos(th1), -np.sin(th1)], [np.sin(th1), np.cos(th1)]])
    D1[np.ix_([1, 2], [1, 2])] = R1
    Qmat = C @ D1 @ C.T
    return P, Qmat


def seed_clock_shift(m, K, r, seed=0, real=False):
    """Clock/shift (Weyl-Heisenberg-like) orbit seed in C^7 padded to C^9.

    Complex: rows (a,b) are X^a Z^b (X^{alpha_i} Z^{beta_i} v_{i,k}) in C^7
    embedded in the first 7 coordinates of C^9, plus 2 structured extra coords
    (character phases).  Real: orbit of generic vector under the real
    orthogonal Fourier-clock and time-shift matrices in R^7 padded to R^9.
    """
    rng = np.random.default_rng(seed)
    w = np.exp(2j * np.pi / 7.0)
    if not real:
        Xc = np.zeros((7, 7), dtype=np.complex128)
        for k in range(7):
            Xc[(k + 1) % 7, k] = 1.0
        Zc = np.diag(w ** np.arange(7)).astype(np.complex128)
        # G[a,b] = X^a Z^b
        shifts = []
        rngs = np.random.default_rng(seed + 77)
        for i in range(m):
            a_i = int(rngs.integers(0, 7))
            b_i = int(rngs.integers(0, 7))
            shifts.append((a_i, b_i))
        Z = np.zeros((m, NV, K, 9), dtype=np.complex128)
        for i in range(m):
            ai, bi = shifts[i]
            for k in range(K):
                v7 = rngs.normal(size=7) + 1j * rngs.normal(size=7)
                v7 = v7 / np.linalg.norm(v7)
                # seed-dependent displacement per block
                Xak = np.linalg.matrix_power(Xc, (ai + 2 * k) % 7)
                Zbk = np.linalg.matrix_power(Zc, (bi + 3 * k) % 7)
                base = Xak @ Zbk @ v7
                for u, (a, b) in enumerate(VERT):
                    vec = Xc @ Xc  # placeholder not used
                    ua = np.linalg.matrix_power(Xc, a)
                    zb = np.linalg.matrix_power(Zc, b)
                    val = ua @ zb @ base
                    Z[i, u, k, :7] = val
                    # extra 2 coords: structured character terms with k-phase
                    Z[i, u, k, 7] = 0.35 * np.exp(2j * np.pi * ((a + 2 * b + i) % 7) / 7.0 + 1j * k * 0.7)
                    Z[i, u, k, 8] = 0.35 * np.exp(2j * np.pi * ((2 * a + b + 3 * i) % 7) / 7.0 - 1j * k * 0.4)
        Z = Z.reshape(m, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.complex128).reshape(m, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam
    else:
        P, Rmat = _weyl7(real=True)
        # two real orthogonal generators: time permutation P and Fourier rotation Rmat
        Z = np.zeros((m, NV, K, 9), dtype=np.float64)
        shifts = [((i * 3 + 1) % 7, (i * 2 + 4) % 7) for i in range(m)]
        for i in range(m):
            ai, bi = shifts[i]
            for k in range(K):
                v7 = rng.normal(size=7)
                v7 = v7 / np.linalg.norm(v7)
                base = np.linalg.matrix_power(Rmat, (ai + k) % 7) @ np.linalg.matrix_power(P, (bi + 2 * k) % 7) @ v7
                for u, (a, b) in enumerate(VERT):
                    val = np.linalg.matrix_power(Rmat, a) @ np.linalg.matrix_power(P, b) @ base
                    Z[i, u, k, :7] = val
                    Z[i, u, k, 7] = 0.3 * np.cos(2 * np.pi * ((a + 2 * b + i + k) % 7) / 7.0)
                    Z[i, u, k, 8] = 0.3 * np.sin(2 * np.pi * ((2 * a + b + 3 * i + k) % 7) / 7.0)
        Z = Z.reshape(m, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.float64).reshape(m, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam


def _c7_orthorep():
    """3D real orthonormal representation of C7: unit u_j in R^3, u_j . u_{j+1}=0."""
    # Solve numerically: fix u0=e1,u1=e2; remaining angles via least squares.
    from scipy.optimize import least_squares
    # parameterise u_2..u_6 on S^2 (2 angles each) with u_0=e1,u_1=e2
    def unpack(p):
        us = [np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])]
        for j in range(5):
            th, ph = p[2 * j], p[2 * j + 1]
            us.append(np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]))
        return us
    def resid(p):
        us = unpack(p)
        out = [np.dot(us[j], us[(j + 1) % 7]) for j in range(7)]
        out += [np.dot(us[j], us[j]) - 1 for j in range(7)]
        return np.array(out)
    best = None
    for trial in range(30):
        rng = np.random.default_rng(trial)
        p0 = rng.uniform(0, np.pi, size=10)
        sol = least_squares(resid, p0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        err = float(np.max(np.abs(resid(sol.x))))
        if best is None or err < best[0]:
            best = (err, sol.x)
    us = unpack(best[1])
    U = np.stack(us, axis=0)
    return U, best[0]


def seed_lovasz(m, K, r, seed=0, real=False, mode=0):
    """Lovasz-theta orthogonal representation seed in R^9 = R^3 tensor R^3.

    The 49 rows are v_a tensor v_b (v_j the 3D orthonormal rep of C7), which is
    an orthogonal representation of confusable pairs of C7 strong C7 in dim 9.
    Messages multiply rows by structured phases/weights and rotate, then polar.
    """
    rng = np.random.default_rng(seed)
    U3, err = _c7_orthorep()
    R49 = np.zeros((NV, 9), dtype=np.float64)
    for u, (a, b) in enumerate(VERT):
        R49[u] = np.kron(U3[a], U3[b])
    # columns not exactly orthonormal; polar project to isometry
    R0 = orthonormalize(R49, dtype=np.float64)
    A = np.array([VERT[u][0] for u in range(NV)])
    B = np.array([VERT[u][1] for u in range(NV)])
    if real:
        Z = np.zeros((m, NV, K, 9), dtype=np.float64)
        for i in range(m):
            # random orthogonal rotation + row weights
            G = rng.normal(size=(9, 9))
            O = np.linalg.qr(G)[0]
            for k in range(K):
                wt = rng.uniform(0.3, 1.0, size=NV)
                if mode == 1:
                    wt = np.cos(2 * np.pi * ((i + 1) * A + (k + 1) * B) / 7.0)
                Z[i, :, k, :] = R0 @ O @ np.diag(np.ones(9))
                Z[i, :, k, :] *= (wt * rng.uniform(0.5, 1.5))[:, None]
        Z = Z.reshape(m, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.float64).reshape(m, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam
    else:
        Z = np.zeros((m, NV, K, 9), dtype=np.complex128)
        for i in range(m):
            Gc = rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9))
            O = orthonormalize(Gc, dtype=np.complex128)
            for k in range(K):
                phase = np.exp(2j * np.pi * (((i + 1) * A + (2 * k + 1) * B + i * k) % 7) / 7.0)
                wt = rng.uniform(0.3, 1.0, size=NV)
                Z[i, :, k, :] = (R0 @ O) * (wt * phase)[:, None]
        Z = Z.reshape(m, NV * K, 9)
        Q = orthonormalize(Z, dtype=np.complex128).reshape(m, NV, K, 9)
        lam = np.ones(9) / 3.0
        return Q, lam


def _independent_set():
    from scipy.optimize import milp, LinearConstraint, Bounds
    edges = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
    Amat = np.zeros((len(edges), NV))
    for k, (u, v) in enumerate(edges):
        Amat[k, u] = Amat[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Amat, -np.inf, 1.0))
    ind = [int(x) for x in np.where(np.asarray(res.x) > 0.5)[0]]
    assert len(ind) == 10, len(ind)
    return ind


_IND_CACHE = []


def seed_m10_classical(m, K, r, seed=0, real=False):
    """10-message classical independent-set frame + random 11th message."""
    global _IND_CACHE
    if not _IND_CACHE:
        _IND_CACHE = _independent_set()
    indep = _IND_CACHE
    rng = np.random.default_rng(seed)
    dtype = np.float64 if real else np.complex128
    Z = np.zeros((m, NV, K, r), dtype=dtype)
    for i in range(10):
        for j in range(r):
            u = indep[(i + j) % 10]
            Z[i, u, 0, j] = 1.0
    # 11th message random
    if real:
        Z[10] = rng.normal(size=(NV, K, r))
    else:
        Z[10] = rng.normal(size=(NV, K, r)) + 1j * rng.normal(size=(NV, K, r))
    Z = Z.reshape(m, NV * K, r)
    Q = orthonormalize(Z, dtype=dtype).reshape(m, NV, K, r)
    lam = np.ones(r) / np.sqrt(r)
    return Q, lam


def seed_from_betas(betas, K, r, dtype=np.complex128, seed=0, perturb=0.0):
    """Embed prior betas (11,49,r0,r0) into r-space frame with factor rank K.

    Spectral factor Y (11,49,r0,K) of the PSD betas, embed in r columns, then
    frame_project to exact-sum (Q,lam).  Optional relative random perturbation.
    """
    from numpy.linalg import eigh
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r0, _ = betas.shape
    assert r0 <= r
    rng = np.random.default_rng(seed)
    W = np.zeros((m, NV, K, r), dtype=dtype)
    for i in range(m):
        for u in range(nv):
            H = 0.5 * (betas[i, u] + betas[i, u].conj().T)
            ev, V = eigh(H)
            idx = np.argsort(ev)[::-1][:K]
            Y = V[:, idx] * np.sqrt(np.clip(ev[idx], 0.0, None))[None, :]  # r0 x K
            klen = Y.shape[1]
            if not np.issubdtype(dtype, np.complexfloating):
                # real target: keep real part (seed only)
                Yr = np.real(Y)
                W[i, u, :klen, :r0] = Yr.T
            else:
                W[i, u, :klen, :r0] = Y.conj().T
    if perturb > 0:
        if np.issubdtype(dtype, np.complexfloating):
            W = W + perturb * (rng.normal(size=W.shape) + 1j * rng.normal(size=W.shape))
        else:
            W = W + perturb * rng.normal(size=W.shape)
    W = W.reshape(m, NV * K, r)
    Qf, lam = frame_project(W, dtype=dtype)
    return Qf.reshape(m, NV, K, r), lam


if __name__ == "__main__":
    # tiny smoke check
    import json
    for real in (False, True):
        Q, lam = seed_random(11, 2, 9, 0, real=real)
        Fo, GQ, gl = objective_grad(Q, lam)
        print("real" if real else "complex", "Fo", Fo, "dense", objective_dense(Q, lam))
