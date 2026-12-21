#!/usr/bin/env python3
"""Shared helpers for W06 structured/symmetry-adapted POVM searches on C7^2.

Only reads the shared `common/c7sq.py` definitions (never modifies them).
All exact definitions follow common/c7sq.py:
    W_i is 49 x r, rows (w_i^u)^*.
    frame condition  W_i^* W_i = rho   (same rho for all messages i)
    zero-error       M o (W_i W_j^*) = 0   for i != j.
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent           # .../agents/lq-p4l-w06/scripts
AGENT_DIR = HERE.parent                          # .../agents/lq-p4l-w06
LOWER = AGENT_DIR.parents[1]                     # .../lower
COMMON = LOWER / "common" / "c7sq.py"
OUTDIR = AGENT_DIR / "outputs"


def load_c7sq():
    spec = importlib.util.spec_from_file_location("c7sq_common", str(COMMON))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


c7sq = load_c7sq()
M = c7sq.M              # (49,49) 0/1 confusability mask incl diagonal
NV = c7sq.NV            # 49
VERT = c7sq.VERT        # list of (i,j)
EDGES = c7sq.EDGES      # 196 unordered edges
N = c7sq.N              # 7


def rho_from_w(W):
    """Common frame operator candidate = average of W_i^* W_i."""
    rho = 0
    for Wi in W:
        rho = rho + Wi.conj().T @ Wi
    return rho / len(W)


def residuals(W):
    """Return dict of numeric diagnostics for a list of (49,r) frames.

    * frame_max_abs: max |W_i^* W_i - rho| over entries (rho = mean frame op)
    * Fo: 2 * sum_{i<j} ||M o (W_i W_j^*)||_F^2  (common rank_one_objective)
    * cross_max_abs: max entry modulus of M o (W_i W_j^*) over i<j
    * row_orth_max: max |<w_i^u, w_i^u>|?  (not a constraint; diagnostic)
    """
    W = [np.asarray(w, dtype=np.complex128) for w in W]
    m = len(W)
    r = W[0].shape[1]
    frames = [w.conj().T @ w for w in W]
    rho = sum(frames) / m
    frame_max = max(float(np.max(np.abs(f - rho))) for f in frames)
    Fo = 0.0
    cross_max = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            cross_max = max(cross_max, float(np.max(np.abs(K))))
    return {
        "m": m, "r": r,
        "Fo": Fo, "cross_max_abs": cross_max,
        "frame_max_abs": frame_max,
        "rho_fro": float(np.linalg.norm(rho)),
        "rho_eigs": [float(x) for x in np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))],
    }


def Fo_and_grad(W):
    """Fo(W) and Euclidean gradients wrt each W_i (list of 49xr)."""
    W = [np.asarray(w, dtype=np.complex128) for w in W]
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W]
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ W[i])
    return Fo, G


def orthonormalize(Q):
    """Polar projection onto complex Stiefel {Q: Q^* Q = I_r}; 49 x r."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def whiten_columns(W):
    """Given W with W^* W positive definite, return list X_i = W_i rho^{-1/2}
    so that X_i^* X_i = I_r (frame-exact isometries)."""
    rho = rho_from_w(W)
    evals, evecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    evals = np.maximum(evals, 1e-300)
    rho_mhalf = evecs @ np.diag(evals ** -0.5) @ evecs.conj().T
    return [np.asarray(w) @ rho_mhalf for w in W], rho


def from_isometries(X, rho_diag):
    """Given isometries X_i (X_i^*X_i=I), return frames W_i = X_i diag(sqrt(rho_diag))
    whose common frame operator is diag(rho_diag)."""
    s = np.sqrt(np.asarray(rho_diag, dtype=float))
    return [x * s[None, :] for x in X]


def save_json(name, obj):
    OUTDIR.mkdir(parents=True, exist_ok=True)
    p = OUTDIR / name
    with open(p, "w") as f:
        json.dump(obj, f, indent=2)
    return p


def percentile_weights(r):
    """uniform rho = I/r"""
    return np.ones(r) / r
