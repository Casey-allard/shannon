#!/usr/bin/env python3
"""Second-order engine in direct general-PSD beta coordinates for

    F2(beta) = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2
             = sum_{i<j} sum_{u~v} Tr( (beta_i^u)^2 (beta_j^v)^2 )
             = 1/2 sum_i sum_u Tr( (beta_i^u)^2 D_i^u ),
    D_i^u = sum_{j != i} sum_{v~u} (beta_j^v)^2.

Gradient (Hermitian):  G_i^u = 1/2 { beta_i^u, D_i^u }.

Manifold of feasible equal-sum ensembles (linear affine constraint):
    beta_i^u Hermitian,  sum_u beta_i^u = rho common,  Tr rho = 1.
Tangent directions are Hermitian arrays h with sum_u h_i^u common and
trace-free.  PSD is additionally enforced in the line search (the seeds with
min eig beta > 0 are interior; boundary seeds from W06 are projected).
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import hesslib as hl  # noqa: E402

NV = hl.NV
M = hl.M
SHIDX = hl.SHIDX


def herm(b):
    return 0.5 * (b + np.swapaxes(b.conj(), -1, -2))


def f2_grad(b, need_grad=True):
    b = herm(np.asarray(b, dtype=np.complex128))
    B2 = np.matmul(b, b)
    S2 = np.zeros_like(B2)
    for s in range(9):
        S2 += B2[:, SHIDX[s], :, :]
    Stot = S2.sum(axis=0)
    T = Stot[None] - S2
    F = 0.5 * float(np.real(np.einsum("iuab,iuba->", B2, T)))
    if not need_grad:
        return F, None
    # dF/db = {b, T} = b T + T b  (gradient with dF = <G, db>_F)
    G = np.matmul(b, T) + np.matmul(T, b)
    G = herm(G)
    return F, G


def ip(A, B):
    """Frobenius inner product sum_{i,u} Tr(A_i^u B_i^u) for Hermitian."""
    return float(np.real(np.einsum("iuab,iuba->", A, B)))


def tangent_project(G):
    """Orthogonal projection onto {h Hermitian: sum_u h_i^u common, trace 0}."""
    G = herm(G)
    m = G.shape[0]
    r = G.shape[-1]
    per = G.sum(axis=1) / float(NV)          # (m,r,r)
    mbar = per.mean(axis=0)
    H = G - per[:, None, :, :] + mbar[None, None, :, :]
    tr = float(np.trace(mbar).real)
    # sum_u H_i^u = NV * mbar - NV*c*I; choose c = tr/r to make its trace 0
    H = H - (tr / r) * np.eye(r)[None, None, :, :]
    return herm(H)


_TRIU = {}


def _triu(r):
    if r not in _TRIU:
        _TRIU[r] = np.triu_indices(r, 1)
    return _TRIU[r]


def pack_herm(A):
    r = A.shape[-1]
    diag = np.diagonal(A, axis1=-2, axis2=-1).real.reshape(-1)
    iu, ju = _triu(r)
    up = A[..., iu, ju].reshape(-1)
    return np.concatenate([diag, np.sqrt(2.0) * up.real,
                           np.sqrt(2.0) * up.imag])


def unpack_herm(x, shape):
    m, nv, r, _ = shape
    nt = m * nv
    nu = r * (r - 1) // 2
    diag = x[:nt * r].reshape(m, nv, r)
    upr = x[nt * r:nt * r + nt * nu].reshape(m, nv, nu) / np.sqrt(2.0)
    upi = x[nt * r + nt * nu:].reshape(m, nv, nu) / np.sqrt(2.0)
    A = np.zeros((m, nv, r, r), dtype=np.complex128)
    idx = np.arange(r)
    A[..., idx, idx] = diag
    iu, ju = _triu(r)
    up = upr + 1j * upi
    A[..., iu, ju] = up
    A[..., ju, iu] = np.conj(up)
    return A


def beta_hvp(b, v, eta=1e-5):
    """Hessian-vector product of F2 restricted to the linear tangent space."""
    _, Gp = f2_grad(b + eta * v)
    _, Gm = f2_grad(b - eta * v)
    H = (Gp - Gm) / (2.0 * eta)
    return tangent_project(H)


def beta_gauge_basis(b):
    """Orthonormal real-coordinate basis of the simultaneous-unitary gauge
    orbit {beta_i^u -> U beta_i^u U^*} (U in U(r)) at b.

    Generators: delta beta_i^u = i [H, beta_i^u], H Hermitian (r^2 real dims).
    """
    r = b.shape[-1]
    Hlist = []
    for a in range(r):
        H = np.zeros((r, r), dtype=np.complex128)
        H[a, a] = 1.0
        Hlist.append(H)
    for a in range(r):
        for c in range(a + 1, r):
            H = np.zeros((r, r), dtype=np.complex128)
            H[a, c] = 1.0
            H[c, a] = 1.0
            Hlist.append(H)
            H = np.zeros((r, r), dtype=np.complex128)
            H[a, c] = 1j
            H[c, a] = -1j
            Hlist.append(H)
    cols = []
    for H in Hlist:
        V = 1j * (np.matmul(H[None, None], b) - np.matmul(b, H[None, None]))
        V = tangent_project(V)
        cols.append(pack_herm(V))
    B = np.array(cols).T
    Qb, Rb = np.linalg.qr(B, mode="reduced")
    sv = np.abs(np.diag(Rb))
    rank = int(np.sum(sv > 1e-10 * max(sv.max(), 1e-30)))
    return Qb[:, :rank]


def beta_lanczos(b, k=6, steps=60, eta=1e-5, seed=0, verbose=False,
                 deflate=False):
    """Full-reorthogonalization Lanczos for the k smallest eigenvalues of the
    Hessian of F2 on the equal-sum trace-free Hermitian tangent space."""
    b = herm(b)
    shape = b.shape
    n = b.size  # = m*49*r^2 real coordinates (Hermitian)
    calls = {"n": 0}

    G = beta_gauge_basis(b) if deflate else None

    def proj(x):
        if G is None:
            return x
        return x - G @ (G.T @ x)

    def op(x):
        calls["n"] += 1
        v = unpack_herm(x, shape)
        v = tangent_project(v)
        H = beta_hvp(b, v, eta=eta)
        return proj(pack_herm(H))

    rng = np.random.default_rng(seed)
    q = tangent_project(unpack_herm(rng.normal(size=n), shape))
    x = proj(pack_herm(q))
    x /= np.linalg.norm(x)
    Qb = []
    alphas = []
    betas = []
    beta_prev = 0.0
    for j in range(steps):
        Qb.append(x)
        w = op(x)
        a = float(np.dot(x, w))
        alphas.append(a)
        w = w - a * x
        if j > 0:
            w = w - beta_prev * Qb[j - 1]
        W = np.array(Qb)
        for _ in range(2):
            w = w - W.T @ (W @ w)
        nrm = float(np.linalg.norm(w))
        if nrm < 1e-13:
            break
        betas.append(nrm)
        beta_prev = nrm
        x = w / nrm
    m = len(alphas)
    from scipy.linalg import eigh_tridiagonal
    ev, S = eigh_tridiagonal(np.array(alphas),
                             np.array(betas[:m - 1]) if m > 1 else np.array([]))
    order = np.argsort(ev)
    idx = order[:k]
    vals = ev[idx]
    W = np.array(Qb[:m])
    beta_last = betas[m - 1] if len(betas) >= m else 0.0
    vecs = []
    res = []
    for jj in idx:
        c = S[:, jj]
        x = W.T @ c
        res.append(float(abs(beta_last * c[-1])))
        vecs.append(unpack_herm(x, shape))
    if verbose:
        print("beta lanczos steps", m, "matvecs", calls["n"],
              "ritz", [float(x) for x in vals], "res", res, flush=True)
    return {"eigenvalues": [float(x) for x in vals],
            "residuals": res, "vectors": vecs,
            "matvecs": calls["n"], "steps": m,
            "gauge_dim": 0 if G is None else int(G.shape[1]),
            "ritz_all": [float(x) for x in ev]}


def metric_beta(b):
    """Authoritative residual audit with common/c7sq.verify_ensemble."""
    b = herm(np.asarray(b, dtype=np.complex128))
    s = b.sum(axis=1)
    rho = s.mean(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    tr = float(np.trace(rho).real)
    if tr > 0:
        rho = rho / tr
        b = b / tr
    res = hl.c7sq.verify_ensemble(rho, b)
    return res


def project_psd_equal(b, iters=12, clip=True):
    """Approximate retraction to PSD + equal message sums + trace 1
    (same construction as prior W08 r2_02_polish.py)."""
    b = b.copy()
    m, n, r, _ = b.shape
    for _ in range(iters):
        h = herm(b)
        e, V = np.linalg.eigh(h)
        if clip:
            e = np.clip(e, 0.0, None)
        b = (V * e[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)
        s = b.sum(axis=1)
        rho = s.mean(axis=0)
        tr = float(np.trace(rho).real)
        if tr > 0:
            rho = rho / tr
        b = b + (rho[None, None] - s[:, None]) / float(n)
    return herm(b)


def beta_residual_fast(b):
    """max_{i<j,u~v} ||beta_i^u beta_j^v||_F (vectorised)."""
    b = herm(b)
    B2 = np.matmul(b, b)
    m = b.shape[0]
    worst = 0.0
    mask = M > 0
    for i in range(m):
        for j in range(i + 1, m):
            S = np.einsum("uab,vba->uv", B2[i], B2[j])
            mx = float(np.max(S.real[mask]))
            if mx > worst:
                worst = mx
    return float(np.sqrt(max(worst, 0.0)))


def beta_escape_line_search(b, v, F0, t_grid=None, psd_guard=True):
    """Line search along tangent Hermitian direction v (coordinate norm 1)."""
    if t_grid is None:
        t_grid = [1.0, 0.5, 0.25, 0.12, 0.06, 0.03, 0.015, 0.007, 0.003,
                  0.0015, 0.0007, 0.0003, 0.0001]
    best = {"F": F0, "t": 0.0, "b": b, "psd_used": False}
    for t in t_grid:
        cand = herm(b + t * v)
        if psd_guard:
            mine = float(np.min(np.linalg.eigvalsh(cand)))
            if mine < -1e-13:
                cand = project_psd_equal(cand, iters=6)
                used = True
            else:
                used = False
        else:
            used = False
        Fc, _ = f2_grad(cand, need_grad=False)
        if np.isfinite(Fc) and Fc < best["F"]:
            best = {"F": float(Fc), "t": float(t), "b": cand, "psd_used": used}
    return best


def beta_pgd_refine(b, steps=15, F0=None, log=None):
    """A few coarse projected-gradient steps in beta space with backtracking."""
    b = herm(b)
    F, G = f2_grad(b)
    if F0 is None:
        F0 = F
    best_b, best_F = b.copy(), F
    lr = 0.05
    for it in range(steps):
        d = tangent_project(G)
        gn = float(np.sqrt(max(ip(d, d), 0.0)))
        if gn < 1e-14:
            break
        accepted = False
        for bt in range(20):
            cand = herm(b - lr * d / max(gn, 1e-300))
            mine = float(np.min(np.linalg.eigvalsh(cand)))
            if mine < -1e-12:
                cand = project_psd_equal(cand, iters=6)
            Fc, Gc = f2_grad(cand)
            if np.isfinite(Fc) and Fc < F * (1.0 - 1e-13):
                b, F, G = cand, Fc, Gc
                lr = min(lr * 1.3, 0.5)
                accepted = True
                break
            lr *= 0.5
        if not accepted:
            break
        if F < best_F:
            best_b, best_F = b.copy(), F
    return best_b, float(best_F), {"lr": float(lr)}
