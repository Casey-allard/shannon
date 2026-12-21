#!/usr/bin/env python3
"""Small independent PSD projection helpers (no imports from prior agents)."""
from __future__ import annotations

import numpy as np


def psd_proj(A):
    """Euclidean projection of a batch of Hermitian matrices onto PSD cone."""
    H = 0.5 * (A + A.conj().swapaxes(-1, -2))
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * wp[..., None, :]) @ V.conj().swapaxes(-1, -2)


def psd_single(A):
    H = 0.5 * (A + A.conj().T)
    w, V = np.linalg.eigh(H)
    return (V * np.maximum(w, 0.0)) @ V.conj().T


def diag(betas, rho):
    H = 0.5 * (betas + betas.conj().swapaxes(-1, -2))
    ev = np.linalg.eigvalsh(H)
    sum_res = float(np.max(np.abs(betas.sum(axis=1) - rho[None])))
    herm = float(np.max(np.abs(betas - betas.conj().swapaxes(-1, -2))))
    rho_h = 0.5 * (rho + rho.conj().T)
    evr = np.linalg.eigvalsh(rho_h)
    return {
        "min_eig_betas": float(ev.min()),
        "max_hermiticity_err_betas": herm,
        "sum_residual_max_abs": sum_res,
        "min_eig_rho": float(evr.min()),
        "trace_rho": float(np.trace(rho_h).real),
    }
