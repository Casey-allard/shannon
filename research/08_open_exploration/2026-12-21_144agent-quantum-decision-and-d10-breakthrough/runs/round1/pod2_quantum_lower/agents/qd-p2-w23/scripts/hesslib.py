#!/usr/bin/env python3
"""Riemannian factor-manifold objective/gradient/Hessian-vector engine for
the m=11 entanglement-assisted zero-error ensemble on C7^{box2}.

Two exact equal-sum factor parameterizations are supported:

1. Frame ansatz (K=1; rank-one beta_i^u = w_i^u (w_i^u)^*):
       W_i = Q_i diag(lam),  Q_i in St(49, r),  ||lam||=1
       beta_i^u = lam_a lam_b conj(Q_i[u,a]) Q_i[u,b]
       rho = W_i^* W_i = diag(lam^2), Tr rho = 1
       Fo(Q,lam) = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2
                 = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v).

2. Block-frame ansatz (per-site rank <= K; K=r is fully general PSD beta):
       Q_i in St(49K, r) (rows indexed (u,k)), W_i = Q_i diag(lam)
       beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*
       rho = W_i^* W_i = diag(lam^2), Tr rho = 1
       Fo(Q,lam) = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2,  MK = M kron ones(K,K)
                 = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v).

The objective is a smooth real function on the product manifold
    prod_i St(49K, r) x S^{r-1}_{>0}.
The Riemannian Hessian-vector product is obtained by central differences of
the analytic Riemannian gradient along the polar retraction.  Random-vector
symmetry and direct finite-difference curvature checks are in validate_hess.py.
"""
from __future__ import annotations

import os
import sys

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
OLD = ROOT + ("/research/08_open_exploration/"
              "2026-12-21_144agent-lower-and-quantum-breakthrough")
COMMON = OLD + "/runs/round2/pod4_lower_round2/common"
if COMMON not in sys.path:
    sys.path.insert(0, COMMON)
import c7sq  # noqa: E402

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]
M = c7sq.M

# torus-shift index table: (sum_{v~u} f[v])[u] = sum_s f[SHIDX[s,u]]
_SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
_VID = {(i, j): i * 7 + j for i in range(7) for j in range(7)}
SHIDX = np.zeros((9, NV), dtype=np.int64)
for _s, (_d1, _d2) in enumerate(_SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        SHIDX[_s, _u] = _VID[((_a + _d1) % 7, (_b + _d2) % 7)]
assert np.array_equal(M.astype(bool), (M > 0))
assert all(M[u, SHIDX[s, u]] > 0 for s in range(9) for u in range(NV))


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def frame_to_block(Q, lam, K=None):
    """Q (m,49,r) -> (m,49,1,r); (m,49,K,r) unchanged; W = Q*lam."""
    Q = np.asarray(Q, dtype=np.complex128)
    if Q.ndim == 3:
        Q = Q[:, :, None, :]
    lam = np.asarray(lam, dtype=np.float64)
    return Q, lam


def block_to_W(Q, lam):
    return (Q * lam[None, None, None, :]).reshape(Q.shape[0], -1, Q.shape[-1])


def block_to_betas(Q, lam):
    """beta_i^u = sum_k w w^* (rows W=(Q*lam) reshaped (m,49,K,r))."""
    m, nv, K, r = Q.shape
    X = Q * lam[None, None, None, :]
    T = np.einsum("iuka,iukb->iuab", X.conj(), X)
    rho = T.sum(axis=1)
    return rho, T


def fo_value(Q, lam):
    """Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2 via blockwise Tr(T_i T_j)."""
    m, nv, K, r = Q.shape
    X = Q * lam[None, None, None, :]
    T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)   # (m,49,r,r)
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Sij = np.einsum("uab,vba->uv", T[i], T[j])
            Fo += 2.0 * float(np.sum(Sij.real * M))
    return Fo


def fo_grad(Q, lam):
    """Return (Fo, GQ, glam): analytic Riemannian gradient on prod St x S.

    GQ shape (m,49,K,r), tangent: Gram(Q^* GQ) skew-Hermitian;
    glam shape (r,), tangent: lam . glam = 0.
    Convention: dFo = 2 Re <GQraw, dQ> + <gl, dlam>; GQ = P_Q(GQraw),
    glam = P_lam(gl).  Verified against finite differences.
    """
    m, nv, K, r = Q.shape
    X = Q * lam[None, None, None, :]
    # T[i,u,a,b] = sum_k conj(X[i,u,k,a]) X[i,u,k,b] = beta_i^u
    T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)
    S = np.zeros_like(T)
    for s in range(9):
        S += T[:, SHIDX[s], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    Fo = float(np.sum(T * np.swapaxes(B, -1, -2)).real)
    # dFo/dX = 2 X B ; shapes (m,49,K,r)
    GX = 2.0 * np.matmul(X, B)
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((Q.conj() * GX).real, axis=(0, 1, 2))
    glam = gl - lam * float(np.dot(lam, gl))
    return Fo, GQ, glam


def fo_fast(Q, lam):
    """Fast Fo evaluation (same expression as inside fo_grad, no gradient)."""
    X = Q * lam[None, None, None, :]
    T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)
    S = np.zeros_like(T)
    for s in range(9):
        S += T[:, SHIDX[s], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    return float(np.sum(T * np.swapaxes(B, -1, -2)).real)


def tangent_project(Q, lam, GQ, glam):
    """Orthogonal projection of ambient (GQ, glam) onto tangent at (Q,lam)."""
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    Gf = GQ.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQt = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gt = np.asarray(glam, dtype=np.float64)
    gt = gt - lam * float(np.dot(lam, gt))
    return GQt, gt


def tangent_project_array(Q, lam, GQ, glam):
    """Same but accepts leading batch axis (e.g. (b,m,49,K,r)) for vectorised
    projections along direction batches."""
    m = Q.shape[-3]
    r = Q.shape[-1]
    Qf = Q.reshape(Q.shape[:-3] + (m, -1, r))
    Gf = GQ.reshape(GQ.shape[:-3] + (m, -1, r))
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQt = (Gf - np.matmul(Qf, Asym)).reshape(GQ.shape)
    gt = glam - lam * np.sum(lam * glam, axis=-1, keepdims=True)
    return GQt, gt


def retract(Q, lam, V, v, t=1.0):
    """Polar retraction on prod St(49K,r) x S^{r-1}.  Returns None if the
    lam step would leave the positive orthant."""
    Qp = Q + t * V
    m = Qp.shape[0]
    r = Qp.shape[-1]
    F = Qp.reshape(m, -1, r)
    # polar factor = F (F^* F)^{-1/2}; F^* F is only r x r (r <= 16)
    Z = np.matmul(np.conj(np.swapaxes(F, -1, -2)), F)
    Z = 0.5 * (Z + np.conj(np.swapaxes(Z, -1, -2)))
    w, Ue = np.linalg.eigh(Z)
    w = np.maximum(w, 1e-300)
    Zih = np.matmul(Ue * (w ** -0.5)[..., None, :],
                    np.conj(np.swapaxes(Ue, -1, -2)))
    Qn = np.matmul(F, Zih).reshape(Q.shape)
    ln = lam + t * v
    nrm = float(np.linalg.norm(ln))
    if nrm == 0.0 or np.any(ln <= 0.0):
        return None
    return Qn, ln / nrm


def gradient_norm(GQ, glam):
    """Raw gradient norm (2 Re <GQ,V> + glam.v convention)."""
    return float(np.sqrt(np.sum(np.abs(GQ) ** 2) + np.sum(glam ** 2)))


def gradient_norm_coord(GQ, glam):
    """Euclidean norm of the real coordinate gradient h=(2GQ, glam)."""
    return float(np.sqrt(4.0 * np.sum(np.abs(GQ) ** 2) + np.sum(glam ** 2)))


def hvp(Q, lam, V, v, eps=1e-6, project=True):
    """Riemannian Hessian-vector product H[V,v] (central difference along the
    polar retraction, projected back to the tangent space at the base point).

    Returned (HQ, Hl) use the real-coordinate Euclidean metric
    <(V,v),(W,w)> = Re Tr(V^*W) + v.w, for which dFo = 2 Re<GQ,dQ> + glam.dv
    means the coordinate gradient is h=(2 GQ, glam).  Hence the Q component
    carries the factor 2 (Riemannian Hessian as a self-adjoint operator)."""
    a = retract(Q, lam, V, v, eps)
    b = retract(Q, lam, V, v, -eps)
    if a is None or b is None:
        raise ValueError("hvp step leaves positive lam orthant")
    Qp, lamp = a
    Qm, lamm = b
    _, GQp, glp = fo_grad(Qp, lamp)
    _, GQm, glm = fo_grad(Qm, lamm)
    HQ = (GQp - GQm) / (2.0 * eps)
    Hl = (glp - glm) / (2.0 * eps)
    if project:
        HQ, Hl = tangent_project(Q, lam, HQ, Hl)
    return 2.0 * HQ, Hl


# ---------------------------------------------------------------------------
# real tangent-coordinate packing (orthonormal Euclidean metric)
# ---------------------------------------------------------------------------
def pack_tangent(V, v):
    return np.concatenate([V.real.ravel(), V.imag.ravel(), np.asarray(v).ravel()])


def unpack_tangent(x, Q):
    n = Q.size
    Vr = x[:n].reshape(Q.shape)
    Vi = x[n:2 * n].reshape(Q.shape)
    v = x[2 * n:].reshape(Q.shape[-1])
    return Vr + 1j * Vi, v.astype(np.float64)


def smallest_eigs(Q, lam, k=6, eps=1e-6, tol=1e-7, maxiter=200,
                  ncv=None, return_vectors=True):
    """k smallest eigenvalues of the Riemannian Hessian of Fo at (Q,lam).

    Also returns largest eigenvalue estimate via which='LA' on request.
    Vectors returned as complex tangent pairs (V, v).
    """
    Q = np.asarray(Q, dtype=np.complex128)
    lam = np.asarray(lam, dtype=np.float64)
    r = Q.shape[-1]
    n = 2 * Q.size + r
    calls = {"n": 0}

    def matvec(x):
        calls["n"] += 1
        V, v = unpack_tangent(x, Q)
        HV, Hv = hvp(Q, lam, V, v, eps=eps, project=True)
        return pack_tangent(HV, Hv)

    op = LinearOperator((n, n), matvec=matvec, dtype=np.float64)
    if ncv is None:
        ncv = min(n, max(2 * k + 1, 20))
    evals, evecs = eigsh(op, k=k, which="SA", tol=tol, maxiter=maxiter,
                         ncv=ncv)
    order = np.argsort(evals)
    evals = evals[order]
    evecs = evecs[:, order]
    vecs = []
    if return_vectors:
        for j in range(k):
            V, v = unpack_tangent(evecs[:, j], Q)
            vecs.append((V, v))
    return {"eigenvalues": [float(x) for x in evals],
            "vectors": vecs, "n": int(n), "matvecs": calls["n"]}


def largest_eig(Q, lam, eps=1e-6, tol=1e-6, maxiter=200):
    """Largest eigenvalue of Riemannian Hessian of Fo (which='LA')."""
    r = lam.size
    n = 2 * Q.size + r

    def matvec(x):
        V, v = unpack_tangent(x, Q)
        HV, Hv = hvp(Q, lam, V, v, eps=eps, project=True)
        return pack_tangent(HV, Hv)

    op = LinearOperator((n, n), matvec=matvec, dtype=np.float64)
    ev, _ = eigsh(op, k=1, which="LA", tol=tol, maxiter=maxiter)
    return float(ev[0])


# ---------------------------------------------------------------------------
# finite-difference gradient check and dense Hessian symmetry diagnostics
# ---------------------------------------------------------------------------
def check_gradient(Q, lam, seed=0, n_dirs=4, eps=1e-6):
    rng = np.random.default_rng(seed)
    Fo, GQ, glam = fo_grad(Q, lam)
    errs = []
    for _ in range(n_dirs):
        V = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
        v = rng.normal(size=lam.shape)
        V, v = tangent_project(Q, lam, V, v)
        V /= max(np.linalg.norm(V), 1e-300)
        v /= max(np.linalg.norm(v), 1e-300)
        pred = 2.0 * float(np.real(np.sum(GQ.conj() * V))) + float(np.dot(glam, v))
        # directional derivative of gradient should equal 2 Re <GQ,V> + glam.v
        # (note gradient convention: dFo = 2 Re <GQraw,dQ> + gl*dlam =>
        #  dFo along tangent = 2 Re <GQ,V> + glam.v).
        Qp, lamp = retract(Q, lam, V, v, eps)
        Qm, lamm = retract(Q, lam, V, v, -eps)
        Fp = fo_value(Qp, lamp)
        Fm = fo_value(Qm, lamm)
        num = (Fp - Fm) / (2 * eps)
        errs.append(abs(num - pred) / max(abs(num), abs(pred), 1e-14))
    return {"max_rel_err": float(max(errs)), "errs": [float(e) for e in errs]}


def check_hvp_symmetry(Q, lam, seed=1, eps=1e-6):
    rng = np.random.default_rng(seed)
    V = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    v = rng.normal(size=lam.shape)
    V, v = tangent_project(Q, lam, V, v)
    V /= np.linalg.norm(V)
    v /= max(np.linalg.norm(v), 1e-300)
    W = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    w = rng.normal(size=lam.shape)
    W, w = tangent_project(Q, lam, W, w)
    W /= np.linalg.norm(W)
    w /= max(np.linalg.norm(w), 1e-300)
    HV, Hv = hvp(Q, lam, V, v, eps=eps)
    HW, Hw = hvp(Q, lam, W, w, eps=eps)
    a = float(np.real(np.sum(W.conj() * HV))) + float(np.dot(w, Hv))
    b = float(np.real(np.sum(V.conj() * HW))) + float(np.dot(v, Hw))
    return {"<W,HV>": a, "<V,HW>": b, "abs_asym": abs(a - b),
            "rel_asym": abs(a - b) / max(abs(a), abs(b), 1e-14)}


# ---------------------------------------------------------------------------
# Gauge nullspace and matrix-free deflated Lanczos
# ---------------------------------------------------------------------------
def gauge_basis(Q, lam):
    """Orthonormal real-coordinate basis of the exact Fo gauge nullspace.

    Symmetries of Fo on the factor manifold:
      (a) message phases  Q_i -> e^{i a_i} Q_i  (m directions),
      (b) right diagonal phase  Q_i -> Q_i diag(e^{i b_a}) (r directions),
    with one relation (global phase), giving rank m + r - 1 for generic Q.
    Returns array G of shape (n, g) with orthonormal columns.
    """
    m, nv, K, r = Q.shape
    cols = []
    for i in range(m):
        V = np.zeros_like(Q)
        V[i] = 1j * Q[i]
        cols.append(pack_tangent(V, np.zeros(r)))
    for a in range(r):
        V = np.zeros_like(Q)
        V[:, :, :, a] = 1j * Q[:, :, :, a]
        cols.append(pack_tangent(V, np.zeros(r)))
    B = np.array(cols).T
    Qb, Rb = np.linalg.qr(B, mode="reduced")
    sv = np.abs(np.diag(Rb))
    rank = int(np.sum(sv > 1e-10 * max(sv.max(), 1e-30)))
    return Qb[:, :rank]


def lanczos_smallest(Q, lam, k=6, steps=120, eps=1e-6, deflate=True,
                     seed=0, verbose=False):
    """Full-reorthogonalization Lanczos for the k smallest eigenvalues of the
    Riemannian Hessian of Fo at (Q,lam), optionally deflating the exact gauge
    nullspace.  Returns Ritz values, residual estimates and tangent vectors.
    """
    r = lam.size
    n = 2 * Q.size + r
    G = gauge_basis(Q, lam) if deflate else None
    if G is not None:
        def proj(x):
            return x - G @ (G.T @ x)
    else:
        def proj(x):
            return x
    calls = {"n": 0}

    def op(x):
        calls["n"] += 1
        V, v = unpack_tangent(x, Q)
        HV, Hv = hvp(Q, lam, V, v, eps=eps, project=True)
        return proj(pack_tangent(HV, Hv))

    rng = np.random.default_rng(seed)
    q = rng.normal(size=n)
    q = proj(q)
    q /= np.linalg.norm(q)
    Qb = []
    alphas = []
    betas = []
    beta_prev = 0.0
    for j in range(steps):
        Qb.append(q)
        w = op(q)
        a = float(np.dot(q, w))
        alphas.append(a)
        w = w - a * q
        if j > 0:
            w = w - beta_prev * Qb[j - 1]
        # double full reorthogonalization
        W = np.array(Qb)
        for _ in range(2):
            w = w - W.T @ (W @ w)
        b = float(np.linalg.norm(w))
        if b < 1e-13:
            break
        betas.append(b)
        beta_prev = b
        q = w / b
    m = len(alphas)
    # tridiagonal T (m x m)
    from scipy.linalg import eigh_tridiagonal
    ev, S = eigh_tridiagonal(np.array(alphas), np.array(betas[:m - 1]) if m > 1 else np.array([]))
    order = np.argsort(ev)
    idx = order[:k]
    vals = ev[idx]
    res = []
    vecs = []
    W = np.array(Qb[:m])
    beta_last = betas[m - 1] if len(betas) >= m else 0.0
    for jj in idx:
        c = S[:, jj]
        x = W.T @ c
        rn = abs(beta_last * c[-1])
        res.append(float(rn))
        vecs.append((x, float(ev[jj])))
    if verbose:
        print("lanczos steps", m, "matvecs", calls["n"],
              "ritz", [float(x) for x in vals], "res", res, flush=True)
    out_vecs = []
    for x, th in vecs:
        V, v = unpack_tangent(x, Q)
        out_vecs.append((V, v))
    return {"eigenvalues": [float(x) for x in vals],
            "residuals": res, "vectors": out_vecs,
            "matvecs": calls["n"], "steps": m,
            "gauge_dim": 0 if G is None else int(G.shape[1]),
            "ritz_all": [float(x) for x in ev]}


def refine_rayleigh(Q, lam, V, v, eps=1e-6, iters=12):
    """A few Rayleigh-quotient / residual iterations?  Returns current
    Rayleigh quotient <V,HV>/<V,V> and residual ||HV - rho V||."""
    nV = float(np.real(np.sum(V.conj() * V)) + np.dot(v, v))
    HV, Hv = hvp(Q, lam, V, v, eps=eps)
    rho = float(np.real(np.sum(V.conj() * HV)) + np.dot(v, Hv)) / max(nV, 1e-300)
    RV = HV - rho * V
    Rv = Hv - rho * v
    return rho, float(np.sqrt(np.real(np.sum(RV.conj() * RV)) + np.dot(Rv, Rv)))
