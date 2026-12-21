#!/usr/bin/env python3
"""Shared library for qd-p2-w08: d=7 Z7^2 / Weyl-Heisenberg covariant
general-PSD beta and block-frame search on C7 strong-square.

All conventions match the pinned PRIOR/common/c7sq.py (read-only import).
Only writes under this agent's directory are ever performed by callers.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUTPUTS = AGENT_DIR / "outputs"

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
PRIOR = (ROOT / "research/08_open_exploration/"
         "2026-12-21_144agent-lower-and-quantum-breakthrough")
PRIOR_COMMON = PRIOR / "runs/round2/pod4_lower_round2/common"
if str(PRIOR_COMMON) not in sys.path:
    sys.path.insert(0, str(PRIOR_COMMON))
import c7sq  # noqa: E402

VERT = c7sq.VERT
NV = c7sq.NV
M = c7sq.M
EDGES = c7sq.EDGES
w7 = np.exp(2j * np.pi / 7.0)

# 9 torus shifts d in N = {-1,0,1}^2. Confusable pairs are exactly
# (u, u+d) for d in SHIFTS.
SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
VID = {(i, j): i * 7 + j for i in range(7) for j in range(7)}
SHIFT_TO = np.zeros((len(SHIFTS), NV), dtype=np.int64)
for si, (d1, d2) in enumerate(SHIFTS):
    for u, (a, b) in enumerate(VERT):
        SHIFT_TO[si, u] = VID[((a + d1) % 7, (b + d2) % 7)]
assert set(zip(SHIFT_TO.reshape(-1).tolist(),
               np.tile(np.arange(NV), len(SHIFTS)).tolist())) == \
    set(zip([u for u in range(NV) for v in range(NV) if M[u, v] > 0],
            [v for u in range(NV) for v in range(NV) if M[u, v] > 0]))


# ---------------------------------------------------------------------------
# Weyl-Heisenberg 7x7 clock-shift operators
# ---------------------------------------------------------------------------
def build_weyl(n=7):
    """Return D[a,b] = X^a Z^b (7x7), a,b in Z_n.

    X = cyclic shift (X|k> = |k+1 mod n>), Z = clock diag(w^k).
    """
    w = np.exp(2j * np.pi / n)
    X = np.zeros((n, n), dtype=np.complex128)
    for k in range(n):
        X[(k + 1) % n, k] = 1.0
    Z = np.diag(w ** np.arange(n)).astype(np.complex128)
    D = {}
    for a in range(n):
        for b in range(n):
            D[(a, b)] = np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
    return X, Z, D


def weyl_checks(n=7):
    """Exact-precision checks of the Weyl system identities."""
    X, Z, D = build_weyl(n)
    w = np.exp(2j * np.pi / n)
    max_unit = max(float(np.max(np.abs(D[u] @ D[u].conj().T - np.eye(n))))
                   for u in D)
    # Weyl relation D_u D_v = w^{phi(u,v)} D_{u+v}
    phi = {}
    max_weyl = 0.0
    for (a, b), Du in D.items():
        for (c, d), Dv in D.items():
            u2 = ((a + c) % n, (b + d) % n)
            Mij = Du @ Dv
            best = None
            for k in range(n):
                err = float(np.max(np.abs(Mij - (w ** k) * D[u2])))
                if best is None or err < best[0]:
                    best = (err, k)
            max_weyl = max(max_weyl, best[0])
            phi[((a, b), (c, d))] = best[1]
    # conjugation character: D_t D_u D_t^* = w^{expo(t,u)} D_u
    conj_expo = {}
    max_conj = 0.0
    for t in D:
        for u in D:
            Mij = D[t] @ D[u] @ D[t].conj().T
            best = None
            for k in range(n):
                err = float(np.max(np.abs(Mij - (w ** k) * D[u])))
                if best is None or err < best[0]:
                    best = (err, k)
            max_conj = max(max_conj, best[0])
            conj_expo[(t, u)] = best[1]
    # orthogonality Tr(D_u^* D_v) = n delta_uv
    orth = max(abs(np.trace(D[u].conj().T @ D[v]) - (n if u == v else 0))
               for u in D for v in D)
    # orthonormal basis of M_n: expansion B = (1/n) sum_u c_u D_u, c_u=Tr(D_u^* B)
    rng = np.random.default_rng(20261221)
    B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    B = 0.5 * (B + B.conj().T)
    cs = {u: np.trace(D[u].conj().T @ B) for u in D}
    Brec = sum(cs[u] * D[u] for u in D) / n
    basis_err = float(np.max(np.abs(B - Brec)))
    # twirl identity sum_u D_u B D_u^* = n * Tr(B) I_n (n^2 terms)
    tw = sum(D[u] @ B @ D[u].conj().T for u in D)
    twirl_err = float(np.max(np.abs(tw - n * np.trace(B) * np.eye(n))))
    # conjugation orbits on M_n: the 49 operators D_u are simultaneous
    # eigenvectors with characters w^{conj_expo(t,u)}
    # verify character is linear in t for each u: expo(t,u) = const(t)*? check
    char_lin = True
    for u in D:
        for t1 in D:
            for t2 in D:
                t12 = ((t1[0] + t2[0]) % n, (t1[1] + t2[1]) % n)
                if (conj_expo[t1, u] + conj_expo[t2, u] - conj_expo[t12, u]) % n:
                    char_lin = False
    # PSD projection onto commutant of the Weyl group = scalars
    return {
        "n": n,
        "max_unitarity_error": max_unit,
        "max_weyl_relation_error": max_weyl,
        "max_conjugation_relation_error": max_conj,
        "max_orthogonality_error": float(orth),
        "basis_expansion_error": basis_err,
        "twirl_identity_error": twirl_err,
        "conjugation_exponents_linear_in_t": bool(char_lin),
        "conjugation_expo": {f"{t}": {f"{u}": int(conj_expo[t, u]) for u in D}
                             for t in D},
    }


# ---------------------------------------------------------------------------
# JSON / hash helpers
# ---------------------------------------------------------------------------
def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (complex, np.complexfloating)):
        return {"re": float(np.real(o)), "im": float(np.imag(o))}
    return o


def save_json(name, obj, subdir="outputs"):
    d = AGENT_DIR / subdir
    d.mkdir(parents=True, exist_ok=True)
    p = d / name
    with open(p, "w") as f:
        json.dump(_jsonable(obj), f, indent=2, sort_keys=True)
    return p


def load_json(path):
    with open(path) as f:
        return json.load(f)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# residual metrics
# ---------------------------------------------------------------------------
def factor_to_betas(Y):
    """Y: (m, NV, r, s) complex -> betas (m, NV, r, r) PSD via Y Y^*."""
    Y = np.asarray(Y, dtype=np.complex128)
    return np.einsum("iura,iusa->iurs", Y, Y.conj())


def y_from_betas(betas, tol=1e-13):
    """Exact-ish factor Y (m,NV,r,r) from PSD betas using eigh (rank<=r)."""
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = betas.shape
    Y = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            H = 0.5 * (betas[i, u] + betas[i, u].conj().T)
            ev, U = np.linalg.eigh(H)
            ev = np.maximum(ev, 0.0)
            Y[i, u] = U * np.sqrt(ev)[None, :]
    return Y


def metrics_from_betas(rho, betas):
    """Call the pinned common.verify_ensemble (independent metric)."""
    return c7sq.verify_ensemble(np.asarray(rho, dtype=np.complex128),
                                np.asarray(betas, dtype=np.complex128))


def fast_metrics(rho, betas):
    """Faster than verify_ensemble for loop use; same definitions.

    residual_metric = max(sum_residual, cross_product_fro_max).
    """
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = betas.shape
    sums = betas.sum(axis=1)
    sum_res = float(np.max(np.abs(sums - rho[None, :, :])))
    herm_r = float(np.max(np.abs(rho - rho.conj().T)))
    herm_b = float(np.max(np.abs(betas - betas.conj().transpose(0, 1, 3, 2))))
    min_eig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    min_eig_b = min(float(np.min(np.linalg.eigvalsh(
        0.5 * (betas[i, u] + betas[i, u].conj().T))))
        for i in range(m) for u in range(nv))
    worst = 0.0
    # ordered confusable pairs (mask symmetric)
    uu, vv = np.nonzero(M > 0)
    for i in range(m):
        for j in range(i + 1, m):
            P = np.einsum("uab,vbc->uvac", betas[i], betas[j])
            vals = np.linalg.norm(P[uu, vv].reshape(-1, r * r), axis=1)
            w = float(vals.max()) if vals.size else 0.0
            if w > worst:
                worst = w
    return {
        "sum_residual": sum_res,
        "cross_product_fro_max": worst,
        "residual_metric": max(sum_res, worst),
        "hermiticity_rho": herm_r,
        "hermiticity_beta_max": herm_b,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_b,
        "rho_fro": float(np.linalg.norm(rho)),
    }


# ---------------------------------------------------------------------------
# Projection / factor helpers
# ---------------------------------------------------------------------------
def hermitian_part(A):
    return 0.5 * (A + A.conj().T)


def psd_project(A, clamp=0.0):
    H = hermitian_part(np.asarray(A, dtype=np.complex128))
    ev, U = np.linalg.eigh(H)
    ev = np.maximum(ev, clamp)
    return (U * ev[None, :]) @ U.conj().T


def twirl_weyl(B, D):
    """sum_u D_u B D_u^* (= 7 Tr(B) I for the 7-dim Weyl system)."""
    return sum(D[u] @ B @ D[u].conj().T for u in D)


def twirl_weyl_avg(B, D):
    return twirl_weyl(B, D) / len(D)
