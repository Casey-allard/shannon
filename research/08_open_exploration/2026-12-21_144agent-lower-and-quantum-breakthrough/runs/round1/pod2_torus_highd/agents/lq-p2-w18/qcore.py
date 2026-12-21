#!/usr/bin/env python3
r"""Core toolkit for subgroup-quotient discrete codes Z_7^d / H, d=11.

C = union_{r in I} (r + H),  H a k-dim F7 subspace of F7^11.
Zero-conflict on C7^{boxtimes 11} iff
   (1) H ∩ B = {0},   B = {-1,0,1}^11  (centered cube, includes 0)
   (2) I is independent in Cayley graph Cay(G, F\{0}),  G = F7^11/H,
       F = image of B under the quotient map (= pi(B)).
|C| = |I| * 7^k.

Discovery-only floats may appear in eigenvalue audit; all combinatorics exact ints.
"""
from __future__ import annotations

import itertools
import numpy as np

D = 11
# centered representatives in {-1,0,1} encoded mod 7
CB = np.array([0, 1, 6], dtype=np.int8)


def gen_B():
    """All 3^11 vectors of {-1,0,1}^11, as residues mod 7 in [0,6]."""
    arr = np.array(list(itertools.product(CB.tolist(), repeat=D)), dtype=np.int8)
    return arr


def f7_rank(M):
    """Exact rank over F7 of integer matrix M."""
    A = np.array(M, dtype=np.int64) % 7
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]) % 7, -1, 7)
        A[r] = (A[r] * inv) % 7
        for rr in range(rows):
            if rr != r and A[rr, c] != 0:
                A[rr] = (A[rr] - A[rr, c] * A[r]) % 7
        r += 1
    return r


def rref_f7(M):
    """RREF over F7. Returns (R, pivots). Requires full row rank."""
    A = np.array(M, dtype=np.int64) % 7
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]) % 7, -1, 7)
        A[r] = (A[r] * inv) % 7
        for rr in range(rows):
            if rr != r and A[rr, c] != 0:
                A[rr] = (A[rr] - A[rr, c] * A[r]) % 7
        piv.append(c)
        r += 1
    assert r == rows, "not full row rank"
    return A, piv


def quotient_matrix(R, piv):
    """Q (m x D): pi(x) = Q x mod 7, kernel = rowspace(R)."""
    rows, cols = R.shape
    k = rows
    m = cols - k
    pivset = set(piv)
    free = [j for j in range(cols) if j not in pivset]
    Q = np.zeros((m, cols), dtype=np.int64)
    for a, j in enumerate(free):
        Q[a, j] = 1
        for h in range(k):
            Q[a, piv[h]] = (-R[h, j]) % 7
    return Q, free


def image_F(Q, B=None):
    """Return unique images of B under Q, as residue coordinate array (|F| x m),
    plus encoded base-7 integer ids (sorted)."""
    if B is None:
        B = gen_B()
    m = Q.shape[0]
    M = (B.astype(np.int64) @ Q.T) % 7
    POW = (7 ** np.arange(m, dtype=np.int64))
    enc = M @ POW
    uniq, idx = np.unique(enc, return_index=True)
    Fc = M[idx].astype(np.uint8)
    return Fc, uniq


def encode_coords(C, m):
    POW = (7 ** np.arange(m, dtype=np.int64))
    return (C.astype(np.int64) @ POW)


def decode_enc(v, m):
    v = int(v)
    out = []
    for _ in range(m):
        out.append(v % 7)
        v //= 7
    return np.array(out, dtype=np.int64)


def greedy_independent(Fc, m, rng, order=None):
    """Random-order greedy independent set in Cay(G, F\\{0}).
    Fc: forbidden offsets (|F| x m), includes 0.
    Returns (S sorted encoded ids, avail)."""
    n = 7 ** m
    POW = (7 ** np.arange(m, dtype=np.int64))
    avail = np.ones(n, dtype=bool)
    if order is None:
        order = rng.permutation(n)
    S = []
    # ignore zero offset for neighbour removal (self already marked)
    Fnz = Fc[~((Fc == 0).all(axis=1))]
    for vv in order:
        v = int(vv)
        if not avail[v]:
            continue
        S.append(v)
        # decode
        x = decode_enc(v, m)
        nbr = ((Fnz.astype(np.int64) + x) % 7) @ POW
        avail[v] = False
        avail[nbr] = False
    return np.array(S, dtype=np.int64), avail


def make_F_encoded_set(Fc, m):
    return set(encode_coords(Fc, m).tolist())


def check_independent(S, Fenc_set, m):
    POW = (7 ** np.arange(m, dtype=np.int64))
    S = np.asarray(S, dtype=np.int64)
    if len(set(S.tolist())) != len(S):
        return False
    Sc = np.zeros((len(S), m), dtype=np.int64)
    tmp = S.copy()
    for j in range(m):
        Sc[:, j] = tmp % 7
        tmp //= 7
    for i in range(len(S)):
        dif = (Sc[i + 1:] - Sc[i]) % 7
        enc = dif @ POW
        for val in enc.tolist():
            if val in Fenc_set:
                return False
    return True


def hoffman_audit(Q, m):
    """Enumerate H^perp = rowspace(Q), compute lambda_xi = prod_i (1+2cos(2pi xi_i/7)).
    Returns dict with lambda_min, argmin, hoffman_bound for D=|F|=3^11."""
    # enumerate all coefficients in F7^m
    coeffs = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int64)
    # xi = coeffs @ Q mod 7
    # to save memory, chunk
    a = 1.0 + 2.0 * np.cos(2 * np.pi / 7.0)
    b = 1.0 + 2.0 * np.cos(4 * np.pi / 7.0)
    c = 1.0 + 2.0 * np.cos(6 * np.pi / 7.0)
    val = np.array([1.0, a, b, c, c, b, a])
    lam_min = np.inf
    argmin = None
    lams = np.empty(len(coeffs), dtype=np.float64)
    CH = 200000
    for st in range(0, len(coeffs), CH):
        cc = coeffs[st:st + CH]
        xi = (cc @ Q) % 7
        lx = np.ones(len(cc), dtype=np.float64)
        for j in range(D):
            lx *= val[xi[:, j]]
        lams[st:st + CH] = lx
    # index corresponding to xi=0 is coeffs all zero -> first
    lam_min = float(lams.min())
    argmin = int(lams.argmin())
    Dtot = 3 ** D
    nG = 7 ** m
    hoff = nG * (-lam_min) / (Dtot - lam_min) if lam_min < 0 else float(nG)
    return {"lambda_min": lam_min, "lambda_max": float(lams.max()),
            "hoffman_bound": hoff, "argmin_coeff": coeffs[argmin].tolist(),
            "argmin_xi": ((coeffs[argmin] @ Q) % 7).tolist()}


if __name__ == "__main__":
    B = gen_B()
    print("B shape", B.shape)
