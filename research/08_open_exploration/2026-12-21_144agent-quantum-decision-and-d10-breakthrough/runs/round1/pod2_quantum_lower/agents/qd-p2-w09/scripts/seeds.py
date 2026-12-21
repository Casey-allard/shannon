#!/usr/bin/env python3
"""Seed generators for the d=8 (and d=6,7 calibration) C7^2 POVM search.

Families:
  random       - Haar complex / real exact-sum frames (Stiefel product)
  dft          - clock/shift phase (DFT-like) row frames, projected to exact sum
  weyl         - Weyl-Heisenberg (clock-shift) orbit of fiducial vectors in C^7
                 padded to r>=7, projected to exact sum
  theta        - Lovasz-theta optimal Gram representation of C7 strong C7
                 (symmetry-reduced LP, theta=11.0069156990), top-r eigvecs,
                 message-dependent phases, projected to exact sum
  prior        - embeddings of prior d=4/5/6/7/8 near-candidates (read-only)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as E

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
OUT = HERE.parent / "outputs"
THETA_CACHE = OUT / "theta_c7sq_gram.npz"


# ----------------------------------------------------------------------------
# random
# ----------------------------------------------------------------------------
def random_seed(r, K, seed=0, real=False, lam_kind="uniform"):
    rng = np.random.default_rng(seed)
    shape = (11, E.NV, K, r)
    if real:
        Z = rng.normal(size=shape)
        Q = np.real(E.orthonormalize_batch(Z))
    else:
        Z = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        Q = E.orthonormalize_batch(Z)
    if lam_kind == "random":
        lam = rng.uniform(0.1, 1.0, size=r)
    else:
        lam = np.ones(r)
    lam = lam / np.linalg.norm(lam)
    return Q, lam


# ----------------------------------------------------------------------------
# DFT / clock-shift phases
# ----------------------------------------------------------------------------
def dft_seed(r, K, seed=0, real=False, variant="random"):
    """Rows W_i[(u,k), a] = c * omega^(p*x + q*y) on Z7^2; frame_project."""
    rng = np.random.default_rng(seed)
    omega = np.exp(2j * np.pi / 7.0)
    # frequencies per (block,column)
    if variant == "structured":
        p = np.zeros((K, r), dtype=int)
        q = np.zeros((K, r), dtype=int)
        for kk in range(K):
            for a in range(r):
                p[kk, a] = (a + kk) % 7
                q[kk, a] = ((a * a + kk * a) % 7)
    else:
        p = rng.integers(0, 7, size=(K, r))
        q = rng.integers(0, 7, size=(K, r))
    if real:
        C = rng.normal(size=(11, K, r))
    else:
        C = rng.normal(size=(11, K, r)) + 1j * rng.normal(size=(11, K, r))
    W = np.zeros((11, E.NV * K, r), dtype=np.float64 if real else np.complex128)
    for u, (x, y) in enumerate(E.VERT):
        for kk in range(K):
            for a in range(r):
                ph = p[kk, a] * x + q[kk, a] * y
                val = np.cos(2 * np.pi * ph / 7.0) if real else omega ** (ph % 7)
                W[:, u * K + kk, a] = C[:, kk, a] * val
    Q, lam = E.frame_project(W)
    if real:
        Q = np.real(Q)
    return Q, lam


# ----------------------------------------------------------------------------
# Weyl-Heisenberg clock-shift orbit (C^7 padded to C^r)
# ----------------------------------------------------------------------------
def weyl_seed(r, K, seed=0, fiducial="dft"):
    assert r >= 7, "Weyl-Heisenberg seed requires r>=7"
    rng = np.random.default_rng(seed)
    omega = np.exp(2j * np.pi / 7.0)
    Zdiag = omega ** np.arange(7)
    # X^a Z^b psi: (Z^b psi)_j = omega^(j b) psi_j ; (X^a v)_j = v[(j-a) mod 7]
    W = np.zeros((11, E.NV * K, r), dtype=np.complex128)
    for i in range(11):
        for kk in range(K):
            if fiducial == "dft":
                j0 = (i + kk) % 7
                psi = np.exp(2j * np.pi * np.arange(7) * j0 / 7.0) / np.sqrt(7.0)
                psi = psi * np.exp(1j * rng.uniform(0, 2 * np.pi))
            else:
                psi = rng.normal(size=7) + 1j * rng.normal(size=7)
                psi = psi / np.linalg.norm(psi)
            for u, (a, b) in enumerate(E.VERT):
                v = (Zdiag ** b) * psi
                v = v[(np.arange(7) - a) % 7]
                W[i, u * K + kk, :7] = v
    Q, lam = E.frame_project(W)
    return Q, lam


# ----------------------------------------------------------------------------
# Lovasz-theta orthogonal representation
# ----------------------------------------------------------------------------
def theta_gram():
    if THETA_CACHE.exists():
        with np.load(THETA_CACHE) as z:
            return np.asarray(z["X"], dtype=np.float64)
    # symmetry-reduced LP (translation + inversion invariant optimal Gram)
    from scipy.optimize import linprog
    N = 7
    D = [(a, b) for a in range(N) for b in range(N)]
    idx = {d: i for i, d in enumerate(D)}
    Aeq, beq = [], []
    for d in D:
        dn = ((-d[0]) % N, (-d[1]) % N)
        if d < dn:
            row = np.zeros(49)
            row[idx[d]] = 1
            row[idx[dn]] = -1
            Aeq.append(row)
            beq.append(0)
    row = np.zeros(49)
    row[idx[(0, 0)]] = 1
    Aeq.append(row)
    beq.append(1.0 / 49.0)
    for da in (-1, 0, 1):
        for db in (-1, 0, 1):
            if da == 0 and db == 0:
                continue
            row = np.zeros(49)
            row[idx[(da % N, db % N)]] = 1
            Aeq.append(row)
            beq.append(0)
    Aub, bub = [], []
    for p in range(N):
        for q in range(N):
            c = np.array([np.cos(2 * np.pi * (p * a + q * b) / 7) for a, b in D])
            Aub.append(-c)
            bub.append(0)
    res = linprog(-np.ones(49), A_ub=np.array(Aub), b_ub=np.array(bub),
                  A_eq=np.array(Aeq), b_eq=np.array(beq),
                  bounds=[(None, None)] * 49, method="highs")
    assert res.status == 0, res.message
    f = res.x
    X = np.zeros((49, 49))
    for u, (a, b) in enumerate(E.VERT):
        for v, (c, d) in enumerate(E.VERT):
            X[u, v] = f[idx[((c - a) % N, (d - b) % N)]]
    np.savez(THETA_CACHE, X=X, f=f)
    return X


def theta_V(r):
    """Top-r scaled eigenvectors of theta Gram: V (49,r), X_r = V V^*."""
    X = theta_gram()
    w, U = np.linalg.eigh(0.5 * (X + X.T))
    order = np.argsort(w)[::-1]
    w = np.clip(w[order], 0.0, None)
    U = U[:, order]
    t = min(r, len(w))
    V = U[:, :t] * np.sqrt(w[:t])[None, :]
    if t < r:
        V = np.concatenate([V, np.zeros((49, r - t))], axis=1)
    return V


def theta_seed(r, K=1, seed=0, variant="phase", mix=0.0):
    """Message-dependent phase copies of theta rows (K blocks), exact-sum projected."""
    rng = np.random.default_rng(seed)
    V = theta_V(r)
    W = np.zeros((11, E.NV * K, r), dtype=np.complex128)
    if variant == "phase":
        for i in range(11):
            for kk in range(K):
                ph = rng.uniform(0, 2 * np.pi, size=E.NV)
                coef = np.exp(1j * rng.uniform(0, 2 * np.pi)) / np.sqrt(K)
                W[i, :, :] = W[i, :, :]  # placeholder
                W[i, kk::K, :] = coef * (np.exp(1j * ph)[:, None] * V)
    elif variant == "deterministic":
        omega = np.exp(2j * np.pi / 7.0)
        for i in range(11):
            for kk in range(K):
                ph = np.array([omega ** ((i + 1) * (a + 2 * b) + kk * a) for (a, b) in E.VERT])
                coef = 1.0 / np.sqrt(K)
                W[i, kk::K, :] = coef * (ph[:, None] * V)
    else:
        raise ValueError(variant)
    if mix > 0:
        R = rng.normal(size=(11, E.NV * K, r)) + 1j * rng.normal(size=(11, E.NV * K, r))
        # normalize R rows so mix is relative
        Rn = E.orthonormalize_batch(R.reshape(11, E.NV, K, r)).reshape(W.shape)
        W = (1 - mix) * W + mix * Rn
    Q, lam = E.frame_project(W)
    return Q, lam


# ----------------------------------------------------------------------------
# prior-array embeddings
# ----------------------------------------------------------------------------
PRIOR_SOURCES = {
    4: PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_4_cplx_povm4_cplx.npz",
    5: PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_5_cplx_povm5_cplx.npz",
    6: PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_6_cplx_r6_w11_r6_K4_warm_seed20268121.npz",
    7: PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_7_cplx_r7_w11_r7_K7_warm_seed20269421.npz",
    8: PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_8_cplx_r8_w11_r8_K8_warm_seed20270521.npz",
}


def load_prior_rb(r0, which="w05"):
    """Return rho, betas for prior rank r0."""
    if which == "w11_r8_rank1":
        p = PRIOR / "agents/lq-p4l-w11/outputs/arrays/r2_blockframe_r8_best.npz"
        z = np.load(p)
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        z.close()
        return rho, betas
    p = PRIOR_SOURCES[r0]
    z = np.load(p)
    A = np.asarray(z["A"], dtype=np.complex128)
    lamv = np.asarray(z["lam"], dtype=np.float64)
    z.close()
    sl = np.sqrt(lamv).astype(np.complex128)
    betas = sl[None, None, :, None] * A * sl[None, None, None, :]
    rho = np.diag(lamv.astype(np.complex128))
    return rho, betas


def embed_prior_seed(r_target, K, r0, which="w05", active_eps=1e-2, seed=0):
    """Embed a prior rank-r0 near-candidate into target rank r_target, factor K."""
    rho, betas = load_prior_rb(r0, which=which)
    Q, lam = E.prior_to_frame(rho, betas, r_target, K, seed=seed,
                              active_eps=active_eps)
    return Q, lam


if __name__ == "__main__":
    # quick self-test
    Q, lam = random_seed(8, 1, 0)
    print("random r8 K1", E.metrics_from_Q(Q, lam)["cross_product_fro_max"])
    Q, lam = dft_seed(8, 1, 0)
    print("dft r8 K1", E.metrics_from_Q(Q, lam)["cross_product_fro_max"])
    Q, lam = weyl_seed(8, 1, 0)
    print("weyl r8 K1", E.metrics_from_Q(Q, lam)["cross_product_fro_max"])
    Q, lam = theta_seed(8, 1, 0)
    print("theta r8 K1", E.metrics_from_Q(Q, lam)["cross_product_fro_max"])
    Q, lam = embed_prior_seed(8, 8, 5, active_eps=1e-2)
    print("embed r5->r8 K8", E.metrics_from_Q(Q, lam)["cross_product_fro_max"])
