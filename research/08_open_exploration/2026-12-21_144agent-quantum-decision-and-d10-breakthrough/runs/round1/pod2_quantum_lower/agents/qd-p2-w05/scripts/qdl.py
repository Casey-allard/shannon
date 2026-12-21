#!/usr/bin/env python3
"""Local (agent qd-p2-w05) shared numeric machinery for the quantum-lower
ensemble on C7 strong-square.

Conventions follow the read-only PRIOR common/c7sq.py:
  rho (r,r) PSD trace 1, betas (m=11, NV=49, r, r) PSD Hermitian,
  sum_u betas[i,u] = rho,  betas[i,u] @ betas[j,v] = 0 for i!=j, M[u,v]=1.
No floating point result is a certificate.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time

import numpy as np

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMPAIGN = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
)
PRIOR = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2",
)
PRIOR_R1 = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha",
)
AGENT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ARRAYS = os.path.join(AGENT, "arrays")
OUTPUTS = os.path.join(AGENT, "outputs")
LOGS = os.path.join(AGENT, "logs")

# load shared read-only c7sq module directly from PRIOR
_C7SQ_PATH = os.path.join(PRIOR, "common", "c7sq.py")
_spec = importlib.util.spec_from_file_location("prior_c7sq", _C7SQ_PATH)
c7sq = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c7sq)

M = c7sq.M
NV = c7sq.NV
VERT = c7sq.VERT
M_BOOL = M > 0
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
US = np.array([p[0] for p in CONF], dtype=int)
VS = np.array([p[1] for p in CONF], dtype=int)
assert len(CONF) == 441
OFFDIAG_CONF = [(u, v) for u in range(NV) for v in range(NV) if u != v and M[u, v] > 0]
assert len(OFFDIAG_CONF) == 392


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(name, obj):
    path = name if os.path.isabs(name) else os.path.join(OUTPUTS, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=False)
    return path


def load_npz(path):
    z = np.load(path)
    return np.asarray(z["rho"], dtype=np.complex128), np.asarray(z["betas"], dtype=np.complex128)


def herm(A):
    return 0.5 * (A + A.conj().swapaxes(-1, -2))


def min_eig_batch(A):
    ev = np.linalg.eigvalsh(herm(A))
    return ev


def psd_proj(A):
    H = herm(A)
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * wp[..., None, :]) @ V.conj().swapaxes(-1, -2)


def psd_single(A):
    H = 0.5 * (A + A.conj().T)
    w, V = np.linalg.eigh(H)
    return (V * np.maximum(w, 0.0)) @ V.conj().T


def shift_sum(X, rho):
    D = rho[None, :, :] - X.sum(axis=1)
    return X + D[:, None, :, :] / NV


def proj_fixed_rho(X, rho, iters=5):
    for _ in range(iters):
        X = psd_proj(X)
        X = shift_sum(X, rho)
    return X


def proj_free(X, iters=5):
    """Alternating projections onto PSD betas with common PSD trace-1 sum."""
    rho = None
    for _ in range(iters):
        X = psd_proj(X)
        sums = X.sum(axis=1)
        rho_raw = sums.mean(axis=0)
        rho_c = psd_single(0.5 * (rho_raw + rho_raw.conj().T))
        tr = float(np.trace(rho_c).real)
        if tr <= 0:
            raise ValueError("proj_free: nonpositive trace")
        rho = rho_c / tr
        X = X / tr
        D = rho[None, :, :] - X.sum(axis=1)
        X = X + D[:, None, :, :] / NV
    return X, rho


def pair_residuals(betas, want_sq=False):
    """Return (i,j,u,v,T) arrays for all i<j, confusable (u,v), where
    T = ||beta_i^u beta_j^v||_F^2.  Also returns F=sum T and mc=sqrt(max T)."""
    B = herm(betas)
    m = B.shape[0]
    sq = B @ B
    rec_i, rec_j, rec_u, rec_v, vals = [], [], [], [], []
    F = 0.0
    Tmax = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("kab,kab->k", np.conj(sq[i][US]), sq[j][VS]).real
            T = np.maximum(T, 0.0)
            F += float(T.sum())
            t = float(T.max())
            if t > Tmax:
                Tmax = t
            rec_i.append(np.full(len(T), i, dtype=np.int16))
            rec_j.append(np.full(len(T), j, dtype=np.int16))
            rec_u.append(US.astype(np.int16))
            rec_v.append(VS.astype(np.int16))
            vals.append(T)
    ii = np.concatenate(rec_i)
    jj = np.concatenate(rec_j)
    uu = np.concatenate(rec_u)
    vv = np.concatenate(rec_v)
    TT = np.concatenate(vals)
    out = {"F": F, "Tmax": Tmax, "mc": float(np.sqrt(max(Tmax, 0.0))),
           "i": ii, "j": jj, "u": uu, "v": vv, "T": TT}
    return out


def cross_grad(betas):
    """F and Hermitian gradient in beta coordinates."""
    B = herm(betas)
    m = B.shape[0]
    sq = B @ B
    F = 0.0
    Tmax = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("kab,kab->k", np.conj(sq[i][US]), sq[j][VS]).real
            F += float(T.sum())
            t = float(T.max())
            if t > Tmax:
                Tmax = t
    Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    Stot = sum(Ss)
    G = np.empty_like(B)
    for i in range(m):
        Q = Stot - Ss[i]
        g = B[i] @ Q + Q @ B[i]
        G[i] = herm(g)
    return F, float(np.sqrt(max(Tmax, 0.0))), G


def diagnostics(betas, rho=None, pair_info=None):
    B = herm(betas)
    ev = min_eig_batch(B)
    if rho is None:
        rho = B[0].sum(axis=0)
    rho_h = 0.5 * (rho + rho.conj().T)
    evr = np.linalg.eigvalsh(rho_h)
    sum_err = np.max(np.abs(B.sum(axis=1) - rho_h[None, :, :]))
    herm_err = np.max(np.abs(betas - betas.conj().swapaxes(-1, -2)))
    d = {
        "min_eig_betas": float(ev.min()),
        "max_hermiticity_err_betas": float(herm_err),
        "sum_residual_max_abs": float(sum_err),
        "min_eig_rho": float(evr.min()),
        "trace_rho": float(np.trace(rho_h).real),
        "rho_herm_err": float(np.max(np.abs(rho - rho.conj().T))),
    }
    # rank profile of beta
    for thr in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2):
        d[f"rank_beta_gt_{thr:g}"] = int((ev > thr).sum())
    return d


def verify_common(rho, betas, tol=1e-12):
    return c7sq.verify_ensemble(rho, betas, tol=tol)


def save_arrays(prefix, rho, betas, meta=None):
    os.makedirs(ARRAYS, exist_ok=True)
    npz = os.path.join(ARRAYS, prefix + ".npz")
    np.savez_compressed(npz, rho=np.asarray(rho, dtype=np.complex128),
                        betas=np.asarray(betas, dtype=np.complex128))
    man = {
        "npz": npz,
        "sha256": sha256_file(npz),
        "rho": c7sq.hash_array(np.asarray(rho, dtype=np.complex128)),
        "betas": c7sq.hash_array(np.asarray(betas, dtype=np.complex128)),
        "meta": meta or {},
    }
    with open(os.path.join(ARRAYS, prefix + ".manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    return man
