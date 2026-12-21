#!/usr/bin/env python3
"""Core library for qd-p2-w13: non-commuting projective reps / twisted covariance at d=7,8.

All definitions match PRIOR/common/c7sq.py (copied to ./c7sq.py):
  V = Z7^2, VERT[x*7+y] = (x,y); u~v iff both coordinate differences are in {-1,0,1} mod 7.
  Unrestricted EA zero-error ensemble: rho >= 0, Tr rho = 1, beta_i^u >= 0,
      sum_u beta_i^u = rho,  beta_i^u beta_j^v = 0  for i != j and u ~ v.

Numerical positive-definiteness / solver results are NEVER claimed as exact witnesses.
"""
from __future__ import annotations

import hashlib
import json
import os

import numpy as np

import c7sq

N = 7
NV = 49
VERT = c7sq.VERT
M = c7sq.M
EDGES = c7sq.EDGES
OMEGA = np.exp(2j * np.pi / 7.0)

# site displacements d = v-u in N = {-1,0,1}^2 (mod 7); the closed neighborhood
# of any site is u + D.
D2 = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
D2 = [(a % 7, b % 7) for a, b in D2]
NINE = D2
assert len(NINE) == 9
IDX = {vert: k for k, vert in enumerate(VERT)}


def site_index(a, b):
    return (a % 7) * 7 + (b % 7)


def disp_index(d):
    return site_index(d[0], d[1])


D2_IDX = [disp_index(d) for d in D2]  # index offsets for u -> u+d


# ---------------------------------------------------------------------------
# exact structural building blocks
# ---------------------------------------------------------------------------

def X(dim=7):
    """Clock shift:  X|j> = |j+1 mod dim>."""
    x = np.zeros((dim, dim), dtype=np.complex128)
    for j in range(dim):
        x[(j + 1) % dim, j] = 1.0
    return x


def Z(dim=7):
    """Phase:  Z|j> = omega^j |j>."""
    return np.diag(np.array([np.exp(2j * np.pi * j / dim) for j in range(dim)],
                            dtype=np.complex128))


def weyl_ops_7(flux=1):
    """W_{a,b} = X^a Z^{flux*b}, a,b in Z7.  (49,7,7) complex128.

    Flux s: Z X = omega X Z gives  W_v W_w = omega^{a' b ...} ; the commutator
    phase of W_{(a,b)} and W_{(a',b')} is omega^{flux*(a'b - a b')}.
    """
    x, z = X(7), Z(7)
    xp = [np.linalg.matrix_power(x, a) for a in range(7)]
    zp = [np.linalg.matrix_power(z, b) for b in range(7)]
    W = np.zeros((49, 7, 7), dtype=np.complex128)
    for a in range(7):
        for b in range(7):
            W[site_index(a, b)] = xp[a] @ zp[(flux * b) % 7]
    return W


def fourier_7():
    """F_{jk} = omega^{jk}/sqrt(7); F^2 = parity, F^4 = I."""
    return np.exp(2j * np.pi * np.outer(np.arange(7), np.arange(7)) / 7.0) / np.sqrt(7.0)


# ---------------------------------------------------------------------------
# graph automorphism group G_aut = Z7^2 semidirect D8 (order 392)
#   stabilizer of 0: D8 = <r, s>, r:(x,y)->(-y,x) (order4), s:(x,y)->(y,x) (order2)
# ---------------------------------------------------------------------------

def aut_apply(u, kind):
    """Apply a generator to a site u=(x,y) in Z7^2."""
    x, y = u
    if kind == "tx":
        return ((x + 1) % 7, y)
    if kind == "ty":
        return (x, (y + 1) % 7)
    if kind == "r":     # rotation by 90 degrees: (x,y)->(-y,x)
        return ((-y) % 7, x)
    if kind == "s":     # coordinate swap
        return (y, x)
    raise ValueError(kind)


def aut_perm(kind):
    """Permutation array p with p[u] = index of g(u)."""
    return np.array([site_index(*aut_apply(v, kind)) for v in VERT], dtype=np.int64)


def compose(p, q):
    """(p o q)[u] = p[q[u]]."""
    return np.asarray(p)[np.asarray(q)]


def perm_inverse(p):
    inv = np.empty_like(p)
    inv[p] = np.arange(len(p))
    return inv


def order_perm(p):
    n = 1
    q = p.copy()
    while not np.array_equal(q, np.arange(len(p))):
        q = compose(p, q)
        n += 1
    return n


def d8_elements():
    """The 8 linear maps in the stabilizer of 0, as 2x2 matrices over F7."""
    r = np.array([[0, -1], [1, 0]]) % 7
    s = np.array([[0, 1], [1, 0]]) % 7
    elems = {}
    cur = np.eye(2, dtype=int)
    for k in range(4):
        elems[f"r{k}"] = (cur % 7).copy()
        elems[f"r{k}s"] = ((cur @ s) % 7).copy()
        cur = (cur @ r) % 7
    return elems


def perm_from_matrix(A):
    """Permutation of the 49 sites induced by linear map A (2x2 mod 7)."""
    out = []
    for (x, y) in VERT:
        nx = (A[0, 0] * x + A[0, 1] * y) % 7
        ny = (A[1, 0] * x + A[1, 1] * y) % 7
        out.append(site_index(nx, ny))
    return np.array(out, dtype=np.int64)


def subgroup_closure(gens):
    """Generate the permutation group from generator perms (list of arrays)."""
    ident = tuple(range(NV))
    seen = {ident}
    frontier = [ident]
    gens = [tuple(int(v) for v in g) for g in gens]
    while frontier:
        new = []
        for cur in frontier:
            for g in gens:
                nxt = tuple(int(g[cur[i]]) for i in range(NV))
                if nxt not in seen:
                    seen.add(nxt)
                    new.append(nxt)
        frontier = new
    return seen


# ---------------------------------------------------------------------------
# fast residual auditor (vectorised; identical metric to c7sq.verify_ensemble)
# ---------------------------------------------------------------------------

def fast_verify(rho, betas, tol=1e-12):
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert r == r2 and rho.shape == (r, r) and nv == NV
    herr_rho = float(np.max(np.abs(rho - rho.conj().T)))
    herr_beta = float(np.max(np.abs(betas - np.conj(np.transpose(betas, (0, 1, 3, 2))))))
    hrho = 0.5 * (rho + rho.conj().T)
    hb = 0.5 * (betas + np.conj(np.transpose(betas, (0, 1, 3, 2))))
    min_eig_rho = float(np.min(np.linalg.eigvalsh(hrho)))
    min_eig_beta = float(np.min(np.linalg.eigvalsh(hb)))
    # sum_u beta_i^u - rho
    sum_res = float(np.max(np.abs(betas.sum(axis=1) - rho[None, :, :])))
    # cross products over edges u~v and i<j: for each shift d in D2
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for d in D2:
                dx, dy = d
                # v = u + d, using array rolls on the (7,7) vertex grid
                a = betas[i].reshape(7, 7, r, r)
                b = betas[j].reshape(7, 7, r, r)
                bs = np.roll(np.roll(b, -dx, axis=0), -dy, axis=1)  # bs[x,y] = b[x+dx,y+dy]
                prod = a @ bs  # batched 49 matmuls (7x7 grid)
                # Frobenius norm of each site product, then max over sites
                nrm = float(np.sqrt(np.max(np.sum(np.abs(prod) ** 2, axis=(-2, -1)))))
                if nrm > worst:
                    worst = nrm
    rho_norm = float(np.linalg.norm(rho))
    out = {
        "m": int(m), "r": int(r), "dim": int(NV),
        "rho_fro": rho_norm,
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": herr_beta,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_beta,
        "sum_residual": sum_res,
        "sum_residual_rel": sum_res / max(rho_norm, 1e-300),
        "cross_product_fro_max": worst,
        "cross_product_fro_rel": worst / max(rho_norm ** 2, 1e-300),
    }
    out["residual_metric"] = max(out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        herr_rho <= tol and herr_beta <= tol and min_eig_rho >= -tol
        and min_eig_beta >= -tol and out["sum_residual"] <= tol
        and out["residual_metric"] <= tol)
    return out


def materialize_covariant(Bs, Us, sector=None):
    """Build (rho, betas) from seeds B_i at site 0 and site map Us[u] (unitary-ish
    action on the r-dim space, possibly only up to projective phase which cancels
    in conjugation).

    beta_i^u = Us[u] B_i Us[u]^*,  rho = sum_u beta_0^u (must equal all i sums).
    """
    Bs = np.asarray(Bs, dtype=np.complex128)
    m = Bs.shape[0]
    r = Bs.shape[1]
    betas = np.empty((m, NV, r, r), dtype=np.complex128)
    for u in range(NV):
        U = np.asarray(Us[u], dtype=np.complex128)
        for i in range(m):
            betas[i, u] = U @ Bs[i] @ U.conj().T
    rho = betas[0].sum(axis=0)
    # average rho over messages if symmetric (keeps trace normalisation honest)
    rho = betas.sum(axis=1).mean(axis=0)
    return rho, betas


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def jdump(obj, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=True, default=_json_default)
    return path


def _json_default(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.complexfloating, complex)):
        return [float(np.real(x)), float(np.imag(x))]
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save_npz(path, **arrays):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **{k: np.asarray(v) for k, v in arrays.items()})
    return {"path": path, "sha256": sha256_file(path)}


def herm(A):
    return 0.5 * (A + A.conj().T)


def psd_project(A, eps=0.0):
    """Hermitian PSD projection (clip negative eigenvalues to eps or 0)."""
    Ah = herm(A)
    w, V = np.linalg.eigh(Ah)
    w = np.maximum(w, eps)
    return (V * w) @ V.conj().T
