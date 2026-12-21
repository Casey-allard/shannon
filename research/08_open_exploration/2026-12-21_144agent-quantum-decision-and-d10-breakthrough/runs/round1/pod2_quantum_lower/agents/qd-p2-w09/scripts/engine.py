#!/usr/bin/env python3
"""qd-p2-w09 engine: exact-sum block-frame objective/gradients on C7^2.

Conventions (identical to the prior validated factor_engine.py):
  beta_i^u = Y_i^u Y_i^{u*},  Y_i^u shape (r, K),  K = factor rank.
  W_i shape (NV*K, r), W_i[(u,k),a] = conj(Y_i^u[a,k]).
  Frame-exact parametrisation: W_i = Q_i diag(lam), Q_i^* Q_i = I_r,
  lam >= 0, ||lam||_2 = 1, so rho = sum_u beta_i^u = diag(lam^2), Tr rho = 1.
  Objective: Fo = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2
                = sum_i sum_u Tr(T_i^u (A^u - S_i^u)),
  with T_i^u = (X_i^u)^* X_i^u, X_i^u = Q_i^u diag(lam), S_i^u = sum_{v~u} T_i^v,
  A^u = sum_i S_i^u.  Exact-sum residual is identically zero by construction.
"""
from __future__ import annotations

import numpy as np

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert (M == M.T).all() and int(M.sum()) == NV * 9

_SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
SHIDX = np.zeros((len(_SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(_SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        SHIDX[_si, _u] = VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))


# ----------------------------------------------------------------------------
# Stiefel utilities
# ----------------------------------------------------------------------------
def orthonormalize_batch(Q, clamp=1e-13):
    """Polar projection of Q (m, ..., r) onto columns orthonormal (batched)."""
    Q = np.asarray(Q)
    r = Q.shape[-1]
    Qf = Q.reshape(Q.shape[0], -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginv = np.matmul(V * (w ** -0.5)[..., None, :], np.conj(np.swapaxes(V, -1, -2)))
    return np.matmul(Qf, Ginv).reshape(Q.shape)


def orthonormalize_one(Z, clamp=1e-13):
    """Polar projection of a single (N, r) matrix."""
    G = Z.conj().T @ Z
    G = 0.5 * (G + G.conj().T)
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginv = (V * (w ** -0.5)[None, :]) @ V.conj().T
    return Z @ Ginv


# ----------------------------------------------------------------------------
# Objective and Riemannian gradient
# ----------------------------------------------------------------------------
def objective_grad(Q, lam, need_grad=True):
    """Fo and projected gradient on (Stiefel)^m x positive unit sphere.

    Q: (m, 49, K, r) complex; lam: (r,) real > 0 with ||lam||=1.
    Returns (Fo, GQ projected, gl = dFo/dlam).
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))          # (m,49,r,K)
    T = np.matmul(Xh, X)                           # (m,49,r,r)
    S = np.zeros_like(T)
    for si in range(len(_SHIFTS)):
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


def dense_Fo(Q, lam):
    """Dense reference: 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2, no mask tensor."""
    m = Q.shape[0]
    K = Q.shape[2]
    W = (Q * lam[None, None, None, :]).reshape(m, NV * K, Q.shape[-1])
    mk = np.kron(M, np.ones((K, K)))
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Kres = mk * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(Kres) ** 2))
    return Fo


def frame_to_betas(Q, lam):
    """Return rho (r,r), betas (m,49,r,r)."""
    m = Q.shape[0]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)                           # (m,49,r,r)
    rho = T[0].sum(axis=0)
    return rho, T


def metrics_from_Q(Q, lam):
    """Exact-sum ensemble + self-contained residual audit."""
    rho, betas = frame_to_betas(Q, lam)
    m, nv, r, _ = betas.shape
    sum_res = 0.0
    for i in range(m):
        sum_res = max(sum_res, float(np.max(np.abs(betas[i].sum(axis=0) - rho))))
    herr = max(float(np.max(np.abs(b - b.conj().T))) for b in betas.reshape(-1, r, r))
    # cross products at confusable pairs, vectorised over the 441 pairs
    cu = np.repeat(np.arange(nv), nv)[M.reshape(-1) > 0]
    cv = np.tile(np.arange(nv), nv)[M.reshape(-1) > 0]
    worst = 0.0
    for i in range(m):
        Bi = betas[i, cu]
        for j in range(i + 1, m):
            P = np.matmul(Bi, betas[j, cv])
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    min_eig = min(float(np.min(np.linalg.eigvalsh(0.5 * (b + b.conj().T))))
                  for b in betas.reshape(-1, r, r))
    min_eig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    Fo, _, _ = objective_grad(Q, lam, need_grad=False)
    return {
        "Fo": float(Fo),
        "sum_residual": float(sum_res),
        "cross_product_fro_max": float(worst),
        "residual_metric": float(max(sum_res, worst)),
        "min_eig_beta": float(min_eig),
        "min_eig_rho": float(min_eig_rho),
        "hermiticity_beta_max": float(herr),
        "rho_fro": float(np.linalg.norm(rho)),
        "trace_rho": float(np.trace(rho).real),
    }


# ----------------------------------------------------------------------------
# Seed conversion helpers
# ----------------------------------------------------------------------------
def W_from_Y(Y):
    """Y (m,49,r,K) with beta=Y Y^* -> W (m,49*K,r) with W[(u,k),a]=conj(Y[u,a,k])."""
    m = Y.shape[0]
    r = Y.shape[2]
    s = Y.shape[3]
    return np.conj(Y.transpose(0, 1, 3, 2)).reshape(m, NV * s, r)


def frame_project(W):
    """Project arbitrary W (m, N, r) to exact-sum frame (Q,lam).

    Q satisfies Q_i^*Q_i=I_r and rho=diag(lam^2), lam>=0, ||lam||=1.
    Follows prior W03/W07 frame_project (SVD polar + common Hbar eigenbasis).
    """
    W = np.asarray(W, dtype=np.complex128)
    m, N, r = W.shape
    Qs = np.zeros_like(W)
    Hbar = np.zeros((r, r), dtype=complex)
    for i in range(m):
        U, sv, Vh = np.linalg.svd(W[i], full_matrices=False)
        Qs[i] = U @ Vh
        Hbar += Vh.conj().T @ np.diag(sv) @ Vh
    Hbar /= m
    Hbar = 0.5 * (Hbar + Hbar.conj().T)
    w, R = np.linalg.eigh(Hbar)
    w = np.clip(w, 0.0, None)
    ss = float(np.sum(w ** 2))
    if ss <= 0:
        lam = np.ones(r) / np.sqrt(r)
    else:
        lam = w / np.sqrt(ss)
    Qs = Qs @ R
    return Qs.reshape(m, NV, -1, r), lam


def betas_to_Q(W_target):
    """Given target W (m,N,r) with W_i^*W_i = rho common, return frame (Q,lam).

    Unlike frame_project this keeps W_i = Q_i diag(lam) exactly when rho is
    diagonal already.  Falls back to frame_project otherwise.
    """
    W = np.asarray(W, dtype=np.complex128)
    m, N, r = W.shape
    rho = sum(W[i].conj().T @ W[i] for i in range(m)) / m
    rho = 0.5 * (rho + rho.conj().T)
    vals, U = np.linalg.eigh(rho)
    order = np.argsort(vals)[::-1]
    vals = np.clip(vals[order], 0.0, None)
    U = U[:, order]
    if vals.sum() <= 0:
        return frame_project(W)
    lam = np.sqrt(vals / vals.sum())
    # Rotate W_i -> W_i U, then columns with lam>0 divided by lam are orthonormal.
    Q = np.zeros_like(W)
    tol = 1e-12 * max(float(lam.max()), 1.0)
    active = lam > tol
    for i in range(m):
        Wi = W[i] @ U
        Qi = Q[i]
        if np.any(active):
            Qi[:, active] = Wi[:, active] / lam[active][None, :]
        # complete inactive columns orthonormally
        if not np.all(active):
            na = int(np.sum(~active))
            Z = np.random.default_rng(12345 + i).normal(size=(N, na)) + \
                1j * np.random.default_rng(54321 + i).normal(size=(N, na))
            if np.any(active):
                Za = Z - Qi[:, active] @ (Qi[:, active].conj().T @ Z)
            else:
                Za = Z
            Qi[:, ~active] = orthonormalize_one(Za, clamp=1e-12)
    # tiny positive lam for inactive columns, renormalized
    if not np.all(active):
        eps = 1e-4
        lam2 = lam.copy()
        lam2[~active] = eps / np.sqrt(max(1, int(np.sum(~active))))
        lam2 = lam2 / np.linalg.norm(lam2)
        # Q remains orthonormal
        lam = lam2
    return Q.reshape(m, NV, 1, r), lam


def load_prior_ensemble(path):
    """Load rho/betas from a prior .npz (many key conventions)."""
    z = np.load(path)
    keys = set(z.files)
    if "rho" in keys and "betas" in keys:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        return rho, betas, z
    if "Y" in keys and "rho" in keys:
        Y = np.asarray(z["Y"], dtype=np.complex128)   # (m,49,r,s)
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.matmul(Y, Y.conj().swapaxes(-1, -2))
        return rho, betas, z
    if "Q" in keys and "lam" in keys:
        Q = np.asarray(z["Q"], dtype=np.complex128)
        lam = np.asarray(z["lam"], dtype=np.float64)
        if Q.ndim == 3:   # W01 frames: Q (m,49,r) rows w_i^u
            W = Q
            # W01 convention: beta = w w^*, rho=sum; W matrix rows vectors
            betas = np.einsum("iua,iub->iuab", W, W.conj())
            rho = betas[0].sum(axis=0)
            return rho, betas, z
        elif Q.ndim == 4:
            rho, betas = frame_to_betas(Q, lam)
            return rho, betas, z
    raise ValueError(f"unrecognised prior array keys {sorted(keys)} in {path}")


def prior_to_frame(rho, betas, target_r, K_target, seed=0, active_eps=1e-3):
    """Embed a prior ensemble at rank rho.shape[0] into target_r and factor K.

    Returns Q (m,49,K_target,target_r), lam (target_r,).
    """
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    r0 = rho.shape[0]
    assert target_r >= r0
    # normalize trace to 1
    tr = float(np.trace(rho).real)
    if tr > 0 and abs(tr - 1.0) > 1e-10:
        rho = rho / tr
        betas = betas / tr
    rho = 0.5 * (rho + rho.conj().T)
    # embed
    rho8 = np.zeros((target_r, target_r), dtype=complex)
    rho8[:r0, :r0] = rho
    beta8 = np.zeros((m, NV, target_r, target_r), dtype=complex)
    beta8[:, :, :r0, :r0] = betas
    # diagonalise rho
    vals, U = np.linalg.eigh(rho8)
    order = np.argsort(vals)[::-1]
    vals = np.clip(vals[order], 0.0, None)
    U = U[:, order]
    if vals.sum() <= 0:
        raise ValueError("zero rho")
    vals = vals / vals.sum()
    brot = np.matmul(np.matmul(U.conj().T[None, None], beta8), U[None, None])
    brot = 0.5 * (brot + brot.conj().swapaxes(-1, -2))
    # spectral factors with per-site rank K_target
    Y = np.zeros((m, NV, target_r, K_target), dtype=complex)
    for i in range(m):
        for u in range(NV):
            mu, V = np.linalg.eigh(0.5 * (brot[i, u] + brot[i, u].conj().T))
            L = min(K_target, target_r)
            idx = np.argsort(mu)[::-1][:L]
            mu_top = np.clip(mu[idx], 0.0, None)
            # Y_{a,k} = sqrt(mu_k) V_{a,k}
            Y[i, u, :, :L] = V[:, idx] * np.sqrt(mu_top)[None, :]
    W = W_from_Y(Y)   # (m, 49*K, target_r)
    lam = np.sqrt(vals)
    # Build Q columns from W / lam where lam>tol; complete others
    Q = np.zeros((m, NV * K_target, target_r), dtype=complex)
    tol = 1e-10
    active = lam > tol
    rng = np.random.default_rng(seed)
    for i in range(m):
        Wi = W[i]
        Qi = Q[i]
        if np.any(active):
            Qi[:, active] = Wi[:, active] / lam[active][None, :]
        if not np.all(active):
            na = int(np.sum(~active))
            Z = rng.normal(size=(NV * K_target, na)) + 1j * rng.normal(size=(NV * K_target, na))
            if np.any(active):
                Z = Z - Qi[:, active] @ (Qi[:, active].conj().T @ Z)
            Qi[:, ~active] = orthonormalize_one(Z, clamp=1e-12)
    # orthonormalize all Q columns lightly (fixes numerical drift on active)
    Q = orthonormalize_batch(Q.reshape(m, NV, K_target, target_r), clamp=1e-13)
    if not np.all(active):
        lam = lam.copy()
        lam[~active] = active_eps / np.sqrt(max(1, int(np.sum(~active))))
        lam = lam / np.linalg.norm(lam)
    return Q, lam


def save_candidate(outdir, prefix, Q, lam, meta=None, extra=None):
    """Save Q, lam, rho, betas plus JSON manifest and residual audit."""
    import json
    import os
    os.makedirs(outdir, exist_ok=True)
    rho, betas = frame_to_betas(Q, lam)
    data = dict(Q=np.asarray(Q, dtype=np.complex128),
                lam=np.asarray(lam, dtype=np.float64),
                rho=np.asarray(rho, dtype=np.complex128),
                betas=np.asarray(betas, dtype=np.complex128))
    if extra:
        for k, v in extra.items():
            data[k] = np.asarray(v)
    npz = os.path.join(outdir, prefix + ".npz")
    np.savez(npz, **data)
    met = metrics_from_Q(Q, lam)
    man = {"npz": os.path.basename(npz), "metrics": {k: float(v) for k, v in met.items()},
           "meta": meta or {}}
    with open(os.path.join(outdir, prefix + ".manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    return man


# ----------------------------------------------------------------------------
# Direct verifier-metric-compatible objective: sum of squared Frobenius norms
# of cross products  Fcross = sum_{i<j,u,v} M_uv ||T_i^u T_j^v||_F^2
# ----------------------------------------------------------------------------
def objective_grad_cross(Q, lam, need_grad=True):
    """Fcross = sum_{i<j,u,v} M_uv ||beta_i^u beta_j^v||_F^2 and gradient.

    beta_i^u = T_i^u = X_i^{u*} X_i^u, X_i = Q_i diag(lam).
    Using ||T_i T_j||_F^2 = Tr(T_i^2 T_j^2) for Hermitian T, the exact
    gradient wrt X_i^u is X_i^u G_i^u with
    G_i^u = {T_i^u, sum_{j != i} sum_v M_uv (T_j^v)^2}.
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)                           # (m,49,r,r) beta
    Q2 = np.matmul(T, T)                           # T^2 (Hermitian)
    S2 = np.zeros_like(Q2)
    for si in range(len(_SHIFTS)):
        S2 += Q2[:, SHIDX[si], :, :]
    Htot = S2.sum(axis=0)                          # (49,r,r)
    Gneigh = Htot[None, :, :, :] - S2              # (m,49,r,r)
    Fcross = 0.5 * float(np.sum(Q2 * np.swapaxes(Gneigh, -1, -2)).real)
    if not need_grad:
        return Fcross, None, None
    TG = np.matmul(T, Gneigh)
    Gi = TG + np.conj(np.swapaxes(TG, -1, -2))     # {T_i, G_i} = T G + G T
    GX = np.matmul(X, Gi)                          # dF/dX
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    return Fcross, GQ, gl


# ----------------------------------------------------------------------------
# Weighted cross-product objective for iteratively reweighted minimax search
# ----------------------------------------------------------------------------
PAIRS = [(i, j) for i in range(11) for j in range(i + 1, 11)]


def pair_norm_sq(Q, lam):
    """Return w2 (55,49,49) with ||T_i^u T_j^v||_F^2 on conf pairs, 0 else."""
    X = Q * lam[None, None, None, :]
    T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)
    n = len(PAIRS)
    w2 = np.zeros((n, NV, NV), dtype=np.float64)
    # vectorised over conf pairs (441 ordered pairs)
    cu = np.repeat(np.arange(NV), NV)[M.reshape(-1) > 0]
    cv = np.tile(np.arange(NV), NV)[M.reshape(-1) > 0]
    for k, (i, j) in enumerate(PAIRS):
        P = np.matmul(T[i, cu], T[j, cv])
        vals = np.sum(np.abs(P) ** 2, axis=(1, 2)).real
        w2[k, cu, cv] = vals
    return w2


def weighted_objective(Wlist):
    """Return objective function Fo_w(Q,lam,need_grad) for weights Wlist (55,49,49).

    Fo_w = sum_{i<j,u,v} W_ij[u,v] ||T_i^u T_j^v||_F^2
    = 0.5 sum_i sum_u Tr(T_i^u^2 H_i^u), H_i = sum_{j!=i} W_{ij} . T_j^2.
    Gradient wrt X_i: X_i {T_i, H_i}, then chain to (Q,lam).
    """
    Wlist = np.asarray(Wlist, dtype=np.float64)

    def obj(Q, lam, need_grad=True):
        m = Q.shape[0]
        r = Q.shape[-1]
        X = Q * lam[None, None, None, :]
        T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)
        Q2 = np.matmul(T, T)
        H = np.zeros_like(Q2)
        for k, (i, j) in enumerate(PAIRS):
            W = Wlist[k]
            if not np.any(W):
                continue
            # H_ij^u = sum_v W[u,v] Q2_j^v ; H_ji^v = sum_u W[u,v] Q2_i^u
            H[i] += np.tensordot(W, Q2[j], axes=([1], [0]))
            H[j] += np.tensordot(W.T, Q2[i], axes=([1], [0]))
        F = 0.5 * float(np.sum(Q2 * np.swapaxes(H, -1, -2)).real)
        if not need_grad:
            return F, None, None
        TH = np.matmul(T, H)
        Gi = TH + np.conj(np.swapaxes(TH, -1, -2))
        GX = np.matmul(X, Gi)
        GQraw = GX * lam[None, None, None, :]
        Qf = Q.reshape(m, -1, r)
        Gf = GQraw.reshape(m, -1, r)
        Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
        Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
        GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
        gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
        return F, GQ, gl

    return obj


def unit_weight():
    W = np.zeros((len(PAIRS), NV, NV), dtype=np.float64)
    W[:, M > 0] = 1.0
    return W


# ----------------------------------------------------------------------------
# Optimizers
# ----------------------------------------------------------------------------
class AdamState:
    """Adam on (Stiefel)^m x positive unit sphere with analytic gradients."""

    def __init__(self, Q0, lam0, real=False, beta1=0.9, beta2=0.999, eps=1e-12):
        self.real = bool(real)
        if self.real:
            self.Q = np.asarray(np.real(Q0), dtype=np.float64).copy()
            self.lam = np.asarray(np.real(lam0), dtype=np.float64).copy()
        else:
            self.Q = np.asarray(Q0, dtype=np.complex128).copy()
            self.lam = np.asarray(lam0, dtype=np.float64).copy()
        self.mQ = np.zeros_like(self.Q)
        self.vQ = np.zeros_like(self.Q)
        self.ml = np.zeros_like(self.lam)
        self.vl = np.zeros_like(self.lam)
        self.beta1, self.beta2, self.eps = beta1, beta2, eps

    def step(self, lr, t, objective=objective_grad):
        lam = self.lam
        Fo, GQ, gl = objective(self.Q, lam, need_grad=True)
        if self.real:
            GQ = np.real(GQ)
            gl = np.real(gl)
        self.mQ = self.beta1 * self.mQ + (1 - self.beta1) * GQ
        self.vQ = self.beta2 * self.vQ + (1 - self.beta2) * (np.abs(GQ) ** 2)
        mhat = self.mQ / (1 - self.beta1 ** t)
        vhat = self.vQ / (1 - self.beta2 ** t)
        self.Q = orthonormalize_batch(self.Q - lr * mhat / (np.sqrt(vhat) + self.eps))
        if self.real:
            self.Q = np.real(self.Q)
        self.ml = self.beta1 * self.ml + (1 - self.beta1) * gl
        self.vl = self.beta2 * self.vl + (1 - self.beta2) * (gl ** 2)
        mhat = self.ml / (1 - self.beta1 ** t)
        vhat = self.vl / (1 - self.beta2 ** t)
        lam = lam - lr * mhat / (np.sqrt(vhat) + self.eps)
        lam = np.maximum(lam, 1e-10)
        self.lam = lam / np.linalg.norm(lam)
        return Fo

    def Eval(self, objective=objective_grad):
        Fo, _, _ = objective(self.Q, self.lam, need_grad=False)
        return Fo


def adam_run(Q0, lam0, steps=500, lr=0.01, lr_final=None, lr_decay="cosine",
             real=False, beta1=0.9, beta2=0.999, eps=1e-12,
             callback=None, callback_every=0, track_best=True,
             objective=objective_grad):
    """Run Adam with cosine/const lr. Returns best state dict and Fo history."""
    st = AdamState(Q0, lam0, real=real, beta1=beta1, beta2=beta2, eps=eps)
    if lr_final is None:
        lr_final = lr * 0.02
    best = [float("inf"), st.Q.copy(), st.lam.copy()]
    hist = []
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            frac = 0.5 * (1 + np.cos(np.pi * (t - 1) / max(steps, 1)))
            lr_t = lr_final + (lr - lr_final) * frac
        else:
            lr_t = lr
        Fo = st.step(lr_t, t, objective=objective)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = [float(Fo), st.Q.copy(), st.lam.copy()]
        if callback is not None and callback_every and t % callback_every == 0:
            callback(t, float(Fo), st.Q, st.lam)
    return {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
            "final_Fo": float(hist[-1]) if hist else float("nan"),
            "history": hist}


def riemannian_gd(Q0, lam0, steps=500, step0=0.1, c=1e-4, real=False,
                  callback=None, callback_every=0, objective=objective_grad):
    """Riemannian gradient descent with Armijo backtracking on Fo.

    Retraction: polar projection on Q, projection to positive sphere on lam.
    Backtracking uses the prescribed decrease c*step*(||GQ||^2+||gl_tan||^2).
    """
    Q = np.asarray(Q0).copy()
    lam = np.asarray(lam0, dtype=np.float64).copy()
    if real:
        Q = np.real(Q).astype(np.float64)
    best = [float("inf"), Q.copy(), lam.copy()]
    hist = []
    step = float(step0)
    for it in range(1, steps + 1):
        Fo, GQ, gl = objective(Q, lam, need_grad=True)
        if real:
            GQ = np.real(GQ); gl = np.real(gl)
        if Fo < best[0]:
            best = [Fo, Q.copy(), lam.copy()]
        hist.append(float(Fo))
        # tangent gradient on sphere
        glt = gl - lam * float(np.dot(lam, gl))
        gnorm2 = float(np.sum(np.abs(GQ) ** 2) + np.sum(glt ** 2))
        if gnorm2 < 1e-30:
            break
        accepted = False
        for _ in range(40):
            Qn = orthonormalize_batch(Q - step * GQ)
            if real:
                Qn = np.real(Qn)
            ln = np.maximum(lam - step * glt, 1e-12)
            ln = ln / np.linalg.norm(ln)
            Fn, _, _ = objective(Qn, ln, need_grad=False)
            if Fn <= Fo - c * step * gnorm2 or Fn < Fo:
                Q, lam = Qn, ln
                accepted = True
                # grow step mildly
                step *= 1.15
                break
            step *= 0.5
        if not accepted:
            break
        if step > 10.0:
            step = 10.0
        if callback is not None and callback_every and it % callback_every == 0:
            callback(it, float(Fo), Q, lam)
    Fo_end, _, _ = objective(Q, lam, need_grad=False)
    if Fo_end < best[0]:
        best = [float(Fo_end), Q.copy(), lam.copy()]
    return {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
            "final_Fo": float(Fo_end), "history": hist}


def irls_minimax(Q0, lam0, outer=12, inner=15, power=4.0, step0=0.2,
                 real=False, mode="power", verbose=None):
    """Iteratively reweighted minimax search on max ||beta_i^u beta_j^v||_F.

    Outer loop recomputes pair weights from w2 = ||T_i^u T_j^v||_F^2;
    inner loop runs Riemannian GD with Armijo line search on the weighted
    quadratic surrogate.  power=4 targets sum w2^2; mode="exp" uses
    exp(beta*(w2/max-1)) weights.
    """
    Q = np.asarray(Q0).copy()
    lam = np.asarray(lam0, dtype=np.float64).copy()
    if real:
        Q = np.real(Q).astype(np.float64)
    w2 = pair_norm_sq(Q, lam)
    mx = float(w2.max())
    best = [float(np.sqrt(max(mx, 0.0))), Q.copy(), lam.copy()]
    hist = []
    for out in range(outer):
        w2 = pair_norm_sq(Q, lam)
        mx = float(max(w2.max(), 1e-300))
        if mode == "exp":
            beta = float(power)
            W = np.exp(beta * (w2 / mx - 1.0))
            W[w2 <= 0] = 0.0
        else:
            W = (w2 / mx + 1e-14) ** (power / 2.0 - 1.0)
        obj = weighted_objective(W)
        res = riemannian_gd(Q, lam, steps=inner, step0=step0,
                            objective=obj, real=real)
        Q, lam = res["Q"], res["lam"]
        w2n = pair_norm_sq(Q, lam)
        cur = float(np.sqrt(max(w2n.max(), 0.0)))
        hist.append({"outer": out, "max_cross": cur, "F_weighted": res["best_Fo"],
                     "inner_final": res["final_Fo"]})
        if cur < best[0]:
            best = [cur, Q.copy(), lam.copy()]
        if verbose is not None:
            verbose(out, cur, res["final_Fo"])
    return {"best_cross_max": best[0], "Q": best[1], "lam": best[2],
            "final_cross_max": hist[-1]["max_cross"] if hist else best[0],
            "history": hist}
