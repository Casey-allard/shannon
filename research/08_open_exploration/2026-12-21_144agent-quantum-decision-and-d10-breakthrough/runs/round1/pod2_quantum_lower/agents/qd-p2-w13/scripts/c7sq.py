#!/usr/bin/env python3
"""Shared exact definitions for the Lower-half Pod-4 search on C7^2.

NO floating-point claim is a witness.  This module only fixes the
conventions, builds the C7^2 confusability mask, and provides independent
residual / hashing helpers used by the exact verifier.

Exact unrestricted entanglement-assisted zero-error ensemble (CLMW / Li-Zuiddam):
finite r >= 1, PSD rho (r x r), PSD beta_i^u (i=0..m-1, u in V = 49 vertices):
    sum_{u in V} beta_i^u = rho                 for every i
    beta_i^u beta_j^v = 0                       for every i != j and u ~ v
where u ~ v means u == v or {u,v} is an edge of C7 strong-product C7.
Equivalently (Schmidt basis): A_i^u = rho^{-1/2} beta_i^u rho^{-1/2}
satisfies sum_u A_i^u = I_r and A_i^u rho A_j^v = 0 for i != j, u ~ v.

A rank-one-per-site frame ansatz writes beta_i^u = w_i^u (w_i^u)^* with
W_i (49 x r) rows (w_i^u)^*; then W_i^* W_i = rho for all i and
M o (W_i W_j^*) = 0 for i != j.  GENERAL beta_i^u may have rank > 1, so a
rank-one-per-site search is a genuine restriction (a sum of rank-one terms at
one site is allowed and may be required).
"""
from __future__ import annotations

import hashlib
import json
import os
from fractions import Fraction

import numpy as np

N = 7
NV = N * N
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    """Closed-neighborhood confusability on C7 strong-product C7."""
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert M.shape == (NV, NV)
assert (M == M.T).all()
assert int(M.sum()) == NV * 9

# unordered confusable pairs u<v (196 edges)
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196


def hamiltonian():
    """Linear functional used by the SDP relaxation: returns (M, 1)."""
    return M.copy()


def hash_array(a):
    """Deterministic shape/dtype/bytes sha256 receipt for a numpy array."""
    a = np.asarray(a)
    c = np.ascontiguousarray(a)
    return {
        "shape": list(c.shape),
        "dtype": str(c.dtype),
        "sha256": hashlib.sha256(c.tobytes()).hexdigest(),
    }


def _herm_err(x):
    return float(np.max(np.abs(x - x.conj().T))) if x.size else 0.0


def verify_ensemble(rho, betas, tol=1e-12):
    """Independent numerical residual audit of a general beta-ensemble.

    Parameters
    ----------
    rho : (r,r) ndarray
    betas : (m, NV, r, r) ndarray (index [i][u] = beta_i^u)

    Returns a JSON-serialisable dict.  `feasible_tol` is True only when every
    residual is <= tol (still NOT an exact certificate by itself; exact
    algebraic verification is separate).
    """
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert r == r2 and rho.shape == (r, r) and nv == NV
    out = {"m": int(m), "r": int(r), "dim": int(NV)}

    herr_rho = _herm_err(rho)
    herr_beta = max(_herm_err(betas[i, u]) for i in range(m) for u in range(NV))

    # Hermitian parts for minimum eigenvalue
    def min_eig(x):
        h = 0.5 * (x + x.conj().T)
        return float(np.min(np.linalg.eigvalsh(h)))

    min_eig_rho = min_eig(rho)
    min_eig_beta = min(min_eig(betas[i, u]) for i in range(m) for u in range(NV))

    # sum_u beta_i^u = rho
    sum_res = 0.0
    for i in range(m):
        s = betas[i].sum(axis=0)
        sum_res = max(sum_res, float(np.max(np.abs(s - rho))))

    # cross-message zero products at confusable pairs
    # compute only pairs where M[u,v]=1
    conf_pairs = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
    worst_prod = 0.0
    worst_trace = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf_pairs:
                k = betas[i, u] @ betas[j, v]
                nrm = float(np.linalg.norm(k))
                if nrm > worst_prod:
                    worst_prod = nrm
                if nrm > 1e-14:
                    tr = abs(np.trace(k))
                    if tr > worst_trace:
                        worst_trace = float(tr)

    # relative residuals
    rho_norm = float(np.linalg.norm(rho))
    out.update({
        "rho_fro": rho_norm,
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": float(herr_beta),
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": float(min_eig_beta),
        "sum_residual": float(sum_res),
        "sum_residual_rel": float(sum_res / max(rho_norm, 1e-300)),
        "cross_product_fro_max": float(worst_prod),
        "cross_product_fro_rel": float(worst_prod / max(rho_norm ** 2, 1e-300)),
        "trace_product_abs_max_nontrivial": float(worst_trace),
    })
    out["residual_metric"] = max(
        out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        herr_rho <= tol and herr_beta <= tol and min_eig_rho >= -tol
        and min_eig_beta >= -tol and out["sum_residual"] <= tol
        and out["residual_metric"] <= tol)
    return out


def frame_to_betas(W):
    """W: list/array (m, NV, r) complex rows w_i^u (as vectors).
    Returns rho (frame of message 0), betas (m,NV,r,r) with beta=w w^*."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r = W.shape
    betas = np.einsum("iuk,iul->iukl", W, W.conj())
    rho = betas[0].sum(axis=0)
    return rho, betas


def mask_mul(A, B):
    """M o (A B) where rows are indexed by vertices."""
    return M * (A @ B.conj().T)


def rank_one_objective(W):
    """Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 (baseline POVM-search objective)."""
    W = np.asarray(W)
    m = W.shape[0]
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
    return Fo


def save_candidate(outdir, rho, betas, meta=None, prefix="candidate"):
    """Save explicit arrays to .npz plus shape/dtype hashes and a manifest."""
    os.makedirs(outdir, exist_ok=True)
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    npz = os.path.join(outdir, prefix + ".npz")
    np.savez(npz, rho=rho, betas=betas)
    man = {
        "npz": os.path.basename(npz),
        "rho": hash_array(rho),
        "betas": hash_array(betas),
        "meta": meta or {},
    }
    with open(os.path.join(outdir, prefix + ".manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    return man


def load_candidate(npz_path):
    z = np.load(npz_path)
    return z["rho"], z["betas"]


# ---------- exact rational verification (no float-only claims) ----------

def _to_fraction_matrix(a):
    """Convert a (possibly string/int/Fraction) matrix to nested Fractions."""
    out = []
    for row in a:
        r = []
        for x in row:
            if isinstance(x, Fraction):
                r.append(x)
            elif isinstance(x, int):
                r.append(Fraction(x))
            elif isinstance(x, str):
                r.append(Fraction(x))
            elif isinstance(x, float):
                r.append(Fraction(x))
            else:
                r.append(Fraction(x))
        out.append(r)
    return out


def exact_verify_rational(rho, betas, conf=None):
    """Exact rational check (Fraction arithmetic only) of the ensemble.

    rho: r x r of int/Fraction/str; betas: m x NV x r x r likewise.
    Returns exact flags: hermitian, sum_equality, cross_zero_products, and
    a list of violated items (first few).  PSD is checked separately by an
    exact principal-minor / rational LDL certificate (see callers).
    """
    rho = _to_fraction_matrix(rho)
    m = len(betas)
    r = len(rho)
    B = [[[_to_fraction_matrix(betas[i][u]) for u in range(NV)] for i in range(m)]][0]
    bad = []
    herm = True
    for a in range(r):
        for b in range(r):
            if rho[a][b] != rho[b][a]:
                herm = False
                bad.append(("rho_herm", a, b))
    for i in range(m):
        for u in range(NV):
            for a in range(r):
                for b in range(r):
                    if B[i][u][a][b] != B[i][u][b][a]:
                        herm = False
                        bad.append(("beta_herm", i, u, a, b))
    sum_ok = True
    for i in range(m):
        for a in range(r):
            for b in range(r):
                s = sum(B[i][u][a][b] for u in range(NV))
                if s != rho[a][b]:
                    sum_ok = False
                    bad.append(("sum", i, a, b))
    cross_ok = True
    ncheck = 0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in EDGES:
                for a in range(r):
                    for b in range(r):
                        s = sum(B[i][u][a][c] * B[j][v][c][b] for c in range(r))
                        ncheck += 1
                        if s != 0:
                            cross_ok = False
                            if len(bad) < 20:
                                bad.append(("cross", i, j, u, v, a, b))
            # diagonal u == v
            for u in range(NV):
                for a in range(r):
                    for b in range(r):
                        s = sum(B[i][u][a][c] * B[j][u][c][b] for c in range(r))
                        ncheck += 1
                        if s != 0:
                            cross_ok = False
                            if len(bad) < 20:
                                bad.append(("cross_same", i, j, u, a, b))
    return {
        "hermitian_exact": herm,
        "sum_exact": sum_ok,
        "cross_zero_exact": cross_ok,
        "n_cross_entries_checked": ncheck,
        "violations": bad[:20],
    }
