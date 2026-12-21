#!/usr/bin/env python3
"""Core exact/deterministic helpers for subgroup-quotient codes Z_7^13 / H.

All arithmetic on vectors over F_7 is exact integer arithmetic (numpy int8/int64).
Discovery/statistics use deterministic integer maps and float eigenvalues only
for guidance; certification scripts do not rely on floats.
"""
from __future__ import annotations

import itertools
import numpy as np

P = 7
D = 13
CUBE_N = 3 ** D  # 1,594,323

# coordinates in {-1,0,1} mapped into F_7 as 6,0,1
_CUBE_CACHE = {}


def all_cube(d=D, dtype=np.int8):
    """Return array (3^d, d) with entries in {0,1,6} (= {0,1,-1} mod 7)."""
    key = (d, dtype)
    if key in _CUBE_CACHE:
        return _CUBE_CACHE[key]
    arr = np.zeros((1, 0), dtype=dtype)
    for _ in range(d):
        m = arr.shape[0]
        col = np.empty((m * 3, 1), dtype=dtype)
        col[:m] = 6
        col[m : 2 * m] = 0
        col[2 * m :] = 1
        arr = np.concatenate([np.concatenate([arr, arr, arr], axis=0), col], axis=1)
    _CUBE_CACHE[key] = arr
    return arr


def all_coeffs(k, dtype=np.int8):
    """All coefficient vectors in F_7^k, shape (7^k, k); row 0 is zero."""
    arr = np.zeros((1, 0), dtype=dtype)
    for _ in range(k):
        m = arr.shape[0]
        blocks = [arr for _ in range(P)]
        col = np.empty((m * P, 1), dtype=dtype)
        for a in range(P):
            col[a * m : (a + 1) * m, 0] = a
        arr = np.concatenate([np.concatenate(blocks, axis=0), col], axis=1)
    return arr


def rref_mod7(M):
    """Row-reduce an (r x 13) integer matrix over F_7. Returns RREF rows (list of lists)."""
    M = [[int(x) % P for x in row] for row in M]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        pivrow = None
        for i in range(r, rows):
            if M[i][c] % P != 0:
                pivrow = i
                break
        if pivrow is None:
            continue
        M[r], M[pivrow] = M[pivrow], M[r]
        inv = pow(M[r][c], P - 2, P)
        M[r] = [(x * inv) % P for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % P != 0:
                f = M[i][c] % P
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(cols)]
        piv.append(c)
        r += 1
    return M[:r], piv


def random_subspace(k, d=D, rng=None):
    rng = rng or np.random.default_rng()
    while True:
        M = rng.integers(0, P, size=(k, d)).astype(np.int64)
        R, piv = rref_mod7(M)
        if len(piv) == k:
            return np.array(R, dtype=np.int8), piv


def project_setup(basis, piv=None, dtype=np.int64):
    """Given RREF basis (k x d) of H, build coset projection F_7^d -> F_7^{d-k}.

    Returns dict: piv, nonpiv, Rsub (k x (d-k) matrix in RREF), weights, m=d-k.
    The coset index is sum_j y_j * 7^j where y = x[np] - x[piv] @ Rsub (mod 7),
    with y the unique coset representative vanishing on pivot coordinates.
    Row i of basis has 1 at piv[i].
    """
    basis = np.asarray(basis, dtype=np.int64) % P
    k, d = basis.shape
    piv = [] if piv is None else list(piv)
    if not piv:
        # find pivots from RREF
        R, piv = rref_mod7(basis)
    pivot_set = set(int(p) for p in piv)
    npiv = [j for j in range(d) if j not in pivot_set]
    # reorder basis rows to match piv order
    R = np.array(basis, dtype=np.int64) % P
    # assume basis already in RREF with pivots piv (rows ordered)
    Rsub = R[:, npiv] % P  # (k, m)
    m = d - k
    weights = (P ** np.arange(m, dtype=np.int64))
    return {"piv": [int(p) for p in piv], "npiv": npiv, "Rsub": Rsub.astype(np.int64),
            "weights": weights, "m": m, "R": R, "k": k, "d": d}


def coset_indices(proj, X):
    """Map array X (N x d) over F_7 to coset indices (N,) int64 in [0,7^m)."""
    X = np.asarray(X)
    piv = proj["piv"]
    npiv = proj["npiv"]
    Rsub = proj["Rsub"]
    Y = X[:, npiv].astype(np.int64) - (X[:, piv].astype(np.int64) @ Rsub) % P
    Y %= P
    idx = Y @ proj["weights"]
    return idx


def coset_index_one(proj, x):
    x = np.asarray(x, dtype=np.int64) % P
    y = (x[proj["npiv"]] - (x[proj["piv"]] @ proj["Rsub"])) % P
    return int(y @ proj["weights"])


def decode_index(idx, m):
    """Decode integer index into base-7 digit vector (m,)."""
    out = np.empty(m, dtype=np.int64)
    for j in range(m):
        out[j] = idx % P
        idx //= P
    return out


def decode_indices(idx, m):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty((idx.shape[0], m), dtype=np.int64)
    t = idx.copy()
    for j in range(m):
        out[:, j] = t % P
        t //= P
    return out


def encode_digits(Y):
    """Encode digits (N x m) into base-7 integer indices (weights starting at 7^0)."""
    Y = np.asarray(Y, dtype=np.int64)
    m = Y.shape[1]
    w = (P ** np.arange(m, dtype=np.int64))
    return Y @ w


def subspace_avoids_cube(basis, d=D, batch=200000):
    """Deterministic exact test H ∩ B = {0}: enumerate all 7^k codewords.

    Returns (ok, info) where info has counts of nonzero codewords in B (should be 0).
    """
    basis = np.asarray(basis, dtype=np.int64) % P
    k = basis.shape[0]
    total = P ** k
    bad = 0
    first = None
    start = 0
    while start < total:
        end = min(total, start + batch)
        Z = np.zeros((end - start, k), dtype=np.int64)
        t = np.arange(start, end, dtype=np.int64)
        for j in range(k):
            Z[:, j] = (t // (P ** j)) % P
        W = (Z @ basis) % P
        # cyclic norm max per row
        cyc = np.minimum(W, P - W)
        isbad = ~(cyc.max(axis=1) >= 2)
        # exclude zero row
        nz = np.any(W != 0, axis=1)
        badmask = isbad & nz
        nb = int(badmask.sum())
        if nb:
            bad += nb
            if first is None:
                first = W[badmask][0].tolist()
        start = end
    return bad == 0, {"nonzero_cube_codewords": bad, "first": first}


def full_cube_map(proj):
    """Return coset index array for all 3^13 cube vectors (int64, length 1,594,323)."""
    B = all_cube().astype(np.int64)
    return coset_indices(proj, B)


# ---------------------------------------------------------------------------
# Fast exact cube projection exploiting the product structure of B={-1,0,1}^d
# ---------------------------------------------------------------------------

def cube_coset_indices(proj):
    """Exact coset indices of all 3^d cube vectors, built coordinate-wise.

    For coordinate j the cube value x_j in {-1,0,1} (mod 7: 6,0,1) contributes
    x_j * (e_{npiv(j)} - Rsub[j]) to the coset-reduced vector y in F_7^m.
    Returns int64 array (3^d,) with base-7 encoded coset indices.
    """
    d = proj["d"]
    m = proj["m"]
    piv = proj["piv"]
    npiv = proj["npiv"]
    Rsub = proj["Rsub"] % P
    pivpos = {int(c): i for i, c in enumerate(piv)}
    nppos = {int(c): i for i, c in enumerate(npiv)}
    # table per coordinate: three m-vectors for values 6(-1), 0, 1
    tables = []
    for j in range(d):
        base = np.zeros(m, dtype=np.int8)
        if j in nppos:
            base[nppos[j]] = 1
        if j in pivpos:
            base = (base.astype(np.int16) - Rsub[pivpos[j]].astype(np.int16)) % P
        base = base.astype(np.int8)
        neg = (-base.astype(np.int16)) % P
        tables.append((neg.astype(np.int8), np.zeros(m, dtype=np.int8), base))
    Y = np.zeros((1, m), dtype=np.int8)
    for j in range(d):
        t = tables[j]
        a = (Y.astype(np.int16) + t[0]) % P
        b = Y.astype(np.int16) % P
        c = (Y.astype(np.int16) + t[2]) % P
        Y = np.concatenate([a, b, c], axis=0).astype(np.int8)
    W = proj["weights"]
    return Y.astype(np.int64) @ W


def cube_coset_indices_ref(proj, B):
    """Reference (slower) projection of explicit cube array B."""
    return coset_indices(proj, B.astype(np.int64))
