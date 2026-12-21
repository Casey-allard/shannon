#!/usr/bin/env python3
"""Round-2 W11 helper library: conversions and exact-sum POVM L-BFGS-B
objectives with analytic gradients (using w05_searchlib.py, copied read-only
from round1 W05).

Provided:
  beta_to_blockframe(beta, rho)  -> Q (m,49,r,r), theta  (K=r general block frame)
  beta_to_A_diag(beta, rho)      -> A (m,49,r,r), lam (r,) with rho=diag(lam)
  povm_pack_from_candidate        -> params, p0, lam, A
  povm_objective_grad(p, params, kind, W4=None) -> (val, grad)
     kinds: 'A'     : W05 O_A = 2 sum_{i<j,u~v} ||A_i^u rho A_j^v||_F^2
            'beta2' : sum_{i<j,u~v} W_uv ||beta_i^u beta_j^v||_F^2
            'trace' : 2 sum_{i<j,u~v} W_uv Tr(beta_i^u beta_j^v)
  make_weights_from_beta(beta, rho, power) -> W4 IRLS pair weights over conf pairs
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as WL
import w05_searchlib as SL

c7sq = WL.c7sq
NV = WL.NV
M = WL.M
CONF_U, CONF_V = WL.CONF_U, WL.CONF_V
AGENT_DIR = WL.AGENT_DIR
OUT_DIR = WL.OUT_DIR
ARRAY_DIR = WL.ARRAY_DIR
LOG_DIR = WL.LOG_DIR

# round-1 read-only roots
R1_RUNS = AGENT_DIR.parents[3] / "round1" / "pod4_quantum_alpha"
R1_LOWER = R1_RUNS / "lower" / "agents"


def beta_to_A_diag(beta, rho):
    """Rotate rho to diagonal and build A = rho^{-1/2} beta rho^{-1/2}."""
    beta = np.asarray(beta, dtype=np.complex128)
    rho = np.asarray(rho, dtype=np.complex128)
    rho = 0.5 * (rho + rho.conj().T)
    vals, U = np.linalg.eigh(rho)
    vals = np.clip(vals, 0.0, None)
    # rotate beta to the eigenbasis of rho
    brot = np.einsum("ab,iubc,cd->iuad", U.conj().T, beta, U, optimize=True)
    brot = 0.5 * (brot + brot.conj().swapaxes(2, 3))
    s = np.sqrt(np.clip(vals, 1e-300, None))
    inv = np.where(vals > 1e-14, 1.0 / s, 0.0)
    A = brot * inv[None, None, :, None] * inv[None, None, None, :]
    A = 0.5 * (A + A.conj().swapaxes(2, 3))
    # enforce exact sum_u A_i^u = I by whitening each message if needed
    Ssum = A.sum(axis=1)
    serr = float(np.max(np.abs(Ssum - np.eye(len(vals))[None])))
    if serr > 1e-13:
        for i in range(A.shape[0]):
            w, V = np.linalg.eigh(0.5 * (Ssum[i] + Ssum[i].conj().T))
            w = np.maximum(w, 1e-15)
            Yi = (V * (w ** -0.5)[None, :]) @ V.conj().T
            A[i] = np.einsum("ab,iubc,cd->iuad", Yi, A[i], Yi, optimize=True)
            A[i] = 0.5 * (A[i] + A[i].conj().swapaxes(2, 3))
    lam = vals.astype(np.float64)
    return A, lam, brot, vals, serr


def beta_to_blockframe(beta, rho, rank_floor=1e-13):
    """Exact-sum general beta -> general-K block frame (K=r) Q, theta.

    Uses the eigenbasis of rho; beta_i^u = sum_k w_k w_k^* is spectrally
    factorised into rows of W_i^u, then Q_i^u = W_i^u diag(1/sqrt(lam)).
    Requires lambda_a > rank_floor (positive definite rho on support).
    """
    beta = np.asarray(beta, dtype=np.complex128)
    rho = np.asarray(rho, dtype=np.complex128)
    m, nv, r, _ = beta.shape
    rho = 0.5 * (rho + rho.conj().T)
    vals, U = np.linalg.eigh(rho)
    vals = np.clip(vals, 0.0, None)
    if np.min(vals) <= rank_floor:
        raise ValueError(f"rho is not positive definite: min eig {np.min(vals):.3e}")
    brot = np.einsum("ab,iubc,cd->iuad", U.conj().T, beta, U, optimize=True)
    brot = 0.5 * (brot + brot.conj().swapaxes(2, 3))
    s = np.sqrt(vals)
    Q = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            mu, V = np.linalg.eigh(0.5 * (brot[i, u] + brot[i, u].conj().T))
            mu = np.clip(mu, 0.0, None)
            Wr = np.sqrt(mu)[:, None] * V.conj().T  # rows w_k^dagger; W^*? W[r,a]=sqrt(mu_r) v_r[a]^*
            # W_i^u = rows w_k^dag ; Q = W diag(1/s)
            Q[i, u] = Wr * (1.0 / s)[None, :]
    theta = np.log(vals)
    theta = theta - theta.max()
    return Q, theta, vals, U, brot


def blockframe_to_beta(Q, theta):
    lam = WL.softmax(theta)
    m, nv, K, r = Q.shape
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)
    s = np.sqrt(lam).astype(np.complex128)
    beta = s[None, None, :, None] * A * s[None, None, None, :]
    return beta, np.diag(lam.astype(np.complex128)), A, lam


def povm_pack_from_candidate(beta, rho):
    A, lam, brot, vals, serr = beta_to_A_diag(beta, rho)
    r = len(lam)
    params = SL.POVMParams(11, r, real=False)
    p0 = params.from_A(A, lam)
    return params, p0, lam, A, brot, vals, serr


def _forward(p, params):
    L, lam = params.unpack(p)
    L = L.astype(np.complex128, copy=False)
    Lh = L.conj().transpose(0, 1, 3, 2)
    X = np.matmul(L, Lh)
    X = 0.5 * (X + X.conj().transpose(0, 1, 3, 2))
    S = X.sum(axis=1)
    Ys, eigs = [], []
    for i in range(11):
        w, V, Y = SL._eig_inv_sqrt(S[i])
        Ys.append(Y)
        eigs.append((w, V))
    Y = np.asarray(Ys)
    Yb = Y[:, None, :, :]
    A = np.matmul(np.matmul(Yb, X), Yb)
    A = 0.5 * (A + A.conj().swapaxes(2, 3))
    return L, lam, X, Ys, eigs, A


def _backprop(L, X, Ys, eigs, A, lam, G_A, g_lam, params):
    m, r = params.m, params.r
    grad = np.zeros(params.n)
    k = 0
    for i in range(m):
        Yi = Ys[i]
        Xi = X[i]
        GA = G_A[i]
        YG = np.matmul(Yi, GA)
        H = np.matmul(Xi, YG).sum(axis=0) + np.matmul(np.matmul(GA, Yi), Xi).sum(axis=0)
        H = 0.5 * (H + H.conj().T)
        w, V = eigs[i]
        Heig = V.conj().T @ H @ V
        sq = np.sqrt(w)
        Kmat = -1.0 / (sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :]))
        GS = V @ (Kmat * Heig) @ V.conj().T
        GX = np.matmul(np.matmul(Yi, GA), Yi) + GS
        GL = 2.0 * np.matmul(GX, L[i])
        for u in range(NV):
            g = SL._extract_L_grad(GL[u], r, False)
            n = len(g)
            grad[k:k + n] = g
            k += n
    assert k == params.nL
    if r > 1:
        dot = float(np.dot(g_lam, lam))
        for a in range(r - 1):
            grad[params.nL + a] = lam[a] * (g_lam[a] - dot)
    return grad


def _weights_array(W4, i, j):
    if W4 is None:
        return M
    return W4[i, j]


def povm_objective_grad(p, params, kind="A", W4=None, beta_only_return=False):
    """L-BFGS-B objective/gradient for exact-sum POVM parameters p.

    kind='A'     : W05 O_A (uses its own analytic g_lam).
    kind='beta2' : sum_{i<j,u~v} W4[i,j,u,v] ||beta_i^u beta_j^v||_F^2.
    kind='trace' : 2 sum_{i<j,u~v} W4[i,j,u,v] Tr(beta_i^u beta_j^v) = Fo.
    """
    L, lam, X, Ys, eigs, A = _forward(p, params)
    r = params.r
    s = np.sqrt(lam).astype(np.float64)
    beta = A * s[None, None, :, None] * s[None, None, None, :]
    if kind == "A":
        O, G_A, g_lam = SL.povm_objective_fast(A, lam, need_grad=True)
        grad = _backprop(L, X, Ys, eigs, A, lam, G_A, g_lam, params)
        return float(O), grad
    if kind == "beta2":
        C = np.matmul(beta, beta)  # (m,NV,r,r) = beta^2
        G_beta = np.zeros_like(beta)
        O = 0.0
        for i in range(11):
            for j in range(i + 1, 11):
                Wm = _weights_array(W4, i, j)  # (NV,NV)
                # MCj[u] = sum_v Wm[u,v] C_j[v] ; MCi[v] = sum_u Wm[u,v] C_i[u]
                MCj = np.einsum("uv,vab->uab", Wm, C[j], optimize=True)
                MCi = np.einsum("uv,uab->vab", Wm, C[i], optimize=True)
                tr = np.einsum("uab,uba->", C[i], MCj, optimize=True)
                O += float(np.real(tr))
                G_beta[i] += np.matmul(beta[i], MCj) + np.matmul(MCj, beta[i])
                G_beta[j] += np.matmul(beta[j], MCi) + np.matmul(MCi, beta[j])
        # chain beta = diag(s) A diag(s) => G_A = s G_beta s
        G_A = G_beta * s[None, None, :, None] * s[None, None, None, :]
        # g_lam: dF/dlam_a = sum_{i,u} Re[(A_i^u @ diag(s) @ G_beta_i^u)_{aa}] / s_a
        ASG = np.matmul(A, s[None, None, :, None] * G_beta)
        g_lam = np.real(np.einsum("iuaa->a", ASG)) / s
        grad = _backprop(L, X, Ys, eigs, A, lam, G_A, g_lam, params)
        return float(O), grad
    if kind == "trace":
        G_beta = np.zeros_like(beta)
        O = 0.0
        for i in range(11):
            for j in range(i + 1, 11):
                Wm = _weights_array(W4, i, j)
                # O_pair = 2 sum_{u,v} Wm[u,v] Tr(beta_i^u beta_j^v)
                MBj = np.einsum("uv,vab->uab", Wm, beta[j], optimize=True)
                tr = np.einsum("uab,uba->", beta[i], MBj, optimize=True)
                O += 2.0 * float(np.real(tr))
                G_beta[i] += 2.0 * MBj
                G_beta[j] += 2.0 * np.einsum("uv,uab->vab", Wm, beta[i], optimize=True)
        G_A = G_beta * s[None, None, :, None] * s[None, None, None, :]
        ASG = np.matmul(A, s[None, None, :, None] * G_beta)
        g_lam = np.real(np.einsum("iuaa->a", ASG)) / s
        grad = _backprop(L, X, Ys, eigs, A, lam, G_A, g_lam, params)
        return float(O), grad
    raise ValueError(kind)


def make_weights_from_beta(beta, rho, power=2.0, max_ratio=50.0):
    """IRLS weights W4[i,j,u,v] = (||beta_i^u beta_j^v||_F / rms)^power on M=1."""
    m, nv, r, _ = beta.shape
    W4 = np.zeros((m, m, nv, nv), dtype=np.float64)
    vals = []
    for i in range(m):
        for j in range(i + 1, m):
            Z = np.einsum("pac,pcb->pab", beta[i][CONF_U], beta[j][CONF_V], optimize=True)
            nz = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
            vals.append(nz)
            Wtmp = np.zeros((nv, nv))
            Wtmp[CONF_U, CONF_V] = nz
            W4[i, j] = Wtmp
            W4[j, i] = Wtmp.T
    allv = np.concatenate(vals)
    scale = max(float(np.mean(allv)), 1e-300)
    if power == 0.0:
        W4[:] = 0.0
        for i in range(m):
            for j in range(i + 1, m):
                W4[i, j] = M
                W4[j, i] = M
        return W4, scale
    W4 = np.minimum((W4 / scale) ** power, max_ratio)
    W4 *= M[None, None, :, :]
    W4[:, :, CONF_U, CONF_V] = W4[:, :, CONF_U, CONF_V]
    # ensure zero diagonal / non-conf pairs are zero
    W4[:, :, :, :] *= M[None, None, :, :]
    return W4, scale


def audit_candidate(rho, beta):
    rho = 0.5 * (rho + rho.conj().T)
    beta = np.asarray(beta, dtype=np.complex128)
    vc = c7sq.verify_ensemble(rho, beta, tol=1e-12)
    bm = WL.beta_metrics(beta, rho)
    return {"common_verify": vc, "beta_metrics": bm}


def save_candidate(prefix, rho, beta, meta):
    """Save explicit arrays + manifest under our outputs/arrays and verify."""
    ARRAY_DIR.mkdir(parents=True, exist_ok=True)
    rho = np.asarray(rho, dtype=np.complex128)
    rho = 0.5 * (rho + rho.conj().T)
    beta = np.asarray(beta, dtype=np.complex128)
    npz_path = ARRAY_DIR / (prefix + ".npz")
    np.savez(npz_path, rho=rho, betas=beta)
    vc = c7sq.verify_ensemble(rho, beta, tol=1e-12)
    bm = WL.beta_metrics(beta, rho)
    man = {
        "prefix": prefix,
        "npz": str(npz_path),
        "arrays": {"rho": c7sq.hash_array(rho), "betas": c7sq.hash_array(beta)},
        "meta": meta,
        "common_verify_betas": vc,
        "beta_metrics": bm,
    }
    with open(ARRAY_DIR / (prefix + ".manifest.json"), "w") as fh:
        json.dump(WL.jsonable(man), fh, indent=2)
    return man
