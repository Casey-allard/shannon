#!/usr/bin/env python3
"""p93-w2: exact constraint solver for n18 hitting-preserving column moves.

Given a set U of nonzero c in F7^6 (rows), find/sample all v in F7^6 with
u.v in {3,4} for every u in U.  Method:
  * canonicalise u ~ -u (same constraint), deduplicate;
  * pick a maximal independent subset B of U as a basis (rows in U);
  * express U = A B; enumerate y in {3,4}^rank(B), keep those with A y in
    {3,4}^{|U|}; for each surviving y solve B v = y (RREF, free coords all
    values) -> exact feasible set, sampled or enumerated.
Correctness: every u is linear combo of B; for v with B v = y, u.v = (A y)_u.
"""
from __future__ import annotations
import itertools
import numpy as np

P = 7
INV7 = [0, 1, 4, 5, 2, 3, 6]


def encode(V):
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    key = np.zeros(V.shape[:-1], dtype=np.int64)
    p = 1
    for i in range(V.shape[-1]):
        key += V[..., i] * p
        p *= 7
    return key


def canon_rows(U):
    """Keep one of {u,-u}; return unique rows int32."""
    U = np.mod(np.asarray(U, dtype=np.int64), 7)
    if U.ndim == 1:
        U = U.reshape(1, -1)
    if len(U) == 0:
        return U.astype(np.int32)
    key = encode(U)
    neg = encode((-U) % 7)
    k = np.minimum(key, neg)
    _, idx = np.unique(k, return_index=True)
    return U[idx].astype(np.int32)


def canon_vecs(V):
    """Canonicalise v ~ -v to first nonzero entry <=3 (half of F7^6)."""
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    if V.ndim == 1:
        V = V.reshape(1, -1)
    key = encode(V)
    neg = encode((-V) % 7)
    keep = key <= neg
    return np.where(keep[:, None], V, (-V) % 7).astype(np.int32)


def pick_basis(U):
    """Return independent subset indices (greedy Gaussian elimination mod 7)."""
    U = np.asarray(U, dtype=np.int64) % 7
    m = len(U)
    basis = []
    pivots = []          # (col, row maybe)
    # maintain echelon rows
    E = []
    epiv = []
    for i in range(m):
        row = U[i].copy()
        for er, pc in zip(E, epiv):
            if row[pc]:
                row = (row - row[pc] * er) % 7
        nz = np.nonzero(row)[0]
        if len(nz):
            pc = int(nz[0])
            iv = INV7[int(row[pc])]
            row = (row * iv) % 7
            E.append(row)
            epiv.append(pc)
            basis.append(i)
    return basis, np.array(E, dtype=np.int64), np.array(epiv, dtype=np.int64)


def rref_rows(B):
    """Full RREF of B (r x 6); returns R (r x 6), pivots list."""
    A = np.array(B, dtype=np.int64) % 7
    r, n = A.shape
    piv = []
    rank = 0
    for c in range(n):
        pr = -1
        for i in range(rank, r):
            if A[i, c]:
                pr = i
                break
        if pr < 0:
            continue
        if pr != rank:
            A[[rank, pr]] = A[[pr, rank]]
        iv = INV7[int(A[rank, c])]
        A[rank] = (A[rank] * iv) % 7
        for i in range(r):
            if i != rank and A[i, c]:
                f = int(A[i, c])
                A[i] = (A[i] - f * A[rank]) % 7
        piv.append(c)
        rank += 1
        if rank == r:
            break
    return A, piv


_T53 = None
_V3 = None


def _tables():
    global _T53, _V3
    if _T53 is None:
        # all y in {3,4}^r for r up to 6 (64 rows)
        Y = np.zeros((64, 6), dtype=np.int64)
        for r in range(7):
            pass
        # per-r handled separately via itertools
        _T53 = {}
        _V3 = {}
    return _T53, _V3


def all_y(r):
    if r == 0:
        return np.zeros((1, 0), dtype=np.int64)
    return np.array(list(itertools.product((3, 4), repeat=r)), dtype=np.int64)


def feasible(U_rows, rng=None, max_sample=None):
    """Exact feasible set for constraint rows U_rows (m x 6 int).
    Returns (V int32 canonical mod +-, info dict).
    If max_sample is not None and total feasible count exceeds it, a uniform
    random sample of canonical vectors is returned instead."""
    U = canon_rows(U_rows)
    m = len(U)
    if m == 0:
        # all v in F7^6; canonical half (including zero)
        N = 7 ** 6
        V = np.array([[x // 7 ** i % 7 for i in range(6)] for x in range(N)],
                     dtype=np.int64)
        Vc = canon_vecs(V)
        if max_sample is not None and len(Vc) > max_sample and rng is not None:
            sel = rng.choice(len(Vc), size=max_sample, replace=False)
            Vc = Vc[sel]
        return Vc.astype(np.int32), {"rank": 0, "m": 0, "total": len(Vc), "independent": 0}
    bidx, E, epiv = pick_basis(U)
    B = U[bidx]                      # r x 6
    r = len(bidx)
    # express every u as comb of B: solve coefficients (r x m)
    # RREF of B' = B.T?  Easier: since we have echelon E from pick_basis with
    # rows in U (not modified rows? E rows are reduced multiples of basis
    # rows, so E = P B for some invertible P).  Solve U = A B via RREF on B.
    R, piv = rref_rows(B)
    # B is r x 6 full row rank; piv list length r.
    # For each u, express u as combo of R rows (R = P B, P invertible);
    # then u = sum coeff_i R_i.
    Uc = U.astype(np.int64)
    coeff = np.zeros((r, m), dtype=np.int64)
    for i in range(r):
        # R_i = sum_j P_ij B_j, track mapping by reducing B with same ops
        pass
    # Simpler: compute P by applying the same row ops to identity.
    A = np.array(B, dtype=np.int64) % 7
    Pmat = np.eye(r, dtype=np.int64)
    rank = 0
    for c in range(6):
        pr = -1
        for i in range(rank, r):
            if A[i, c]:
                pr = i
                break
        if pr < 0:
            continue
        if pr != rank:
            A[[rank, pr]] = A[[pr, rank]]
            Pmat[[rank, pr]] = Pmat[[pr, rank]]
        iv = INV7[int(A[rank, c])]
        A[rank] = (A[rank] * iv) % 7
        Pmat[rank] = (Pmat[rank] * iv) % 7
        for i in range(r):
            if i != rank and A[i, c]:
                f = int(A[i, c])
                A[i] = (A[i] - f * A[rank]) % 7
                Pmat[i] = (Pmat[i] - f * Pmat[rank]) % 7
        rank += 1
        if rank == r:
            break
    Rmat = A                         # r x 6 RREF of B
    # Pmat @ B = Rmat (mod 7)
    # For u: solve z Rmat = u  (z length r).  Since Rmat has identity at piv
    # columns: z_i = u[piv_i]; check consistency on free cols.
    z = Uc[:, piv].T.copy()          # r x m  (z_i = u[piv_i])
    # verify Uc == z^T Rmat
    if not np.array_equal((z.T @ Rmat) % 7, Uc):
        raise RuntimeError("basis expression failed")
    # U = z^T Pmat B = (Pmat^T z)^T B  -> A_coeff = z^T Pmat  (m x r)
    Acoef = (Pmat.T @ z).T % 7       # m x r?  check: u = z R = z P B => coeff=(z P)
    # verify
    if not np.array_equal((Acoef @ B) % 7, Uc):
        raise RuntimeError("coeff check failed")
    # enumerate y in {3,4}^r
    Y = all_y(r)                     # (2^r, r)
    if r == 0:
        Ygood = Y
    else:
        Vals = (Acoef @ Y.T) % 7     # m x 2^r
        ok = ((Vals == 3) | (Vals == 4)).all(axis=0)
        Ygood = Y[ok]
    nfree = 6 - r
    free_cols = [c for c in range(6) if c not in set(int(x) for x in piv)]
    piv_cols = [int(x) for x in piv]
    total = len(Ygood) * (7 ** nfree)
    if total == 0:
        return np.zeros((0, 6), dtype=np.int32), {"rank": r, "m": m, "total": 0,
                                                    "good_y": int(len(Ygood))}
    want_all = max_sample is None or total <= max_sample
    if want_all:
        F = np.array([[x // 7 ** i % 7 for i in range(nfree)] for x in range(7 ** nfree)],
                     dtype=np.int64)
        nrep = len(Ygood)
        V = np.empty((nrep * 7 ** nfree, 6), dtype=np.int64)
        # C = Rmat[:, free_cols] (r x nfree)
        C = Rmat[:, free_cols]
        base = 0
        for y in Ygood:
            if nfree:
                vp = (y[None, :] - F @ C.T) % 7
                V[base:base + len(F), piv_cols] = vp
                V[base:base + len(F), free_cols] = F
            else:
                V[base, piv_cols] = y
            base += len(F)
        Vc = canon_vecs(V)
        return Vc.astype(np.int32), {"rank": r, "m": m, "total": total,
                                      "good_y": int(len(Ygood))}
    # sample uniformly: choose good y and free assignment uniformly
    sel_y = rng.integers(0, len(Ygood), size=max_sample)
    F = rng.integers(0, 7, size=(max_sample, nfree), dtype=np.int64)
    V = np.empty((max_sample, 6), dtype=np.int64)
    C = Rmat[:, free_cols]
    yy = Ygood[sel_y]
    vp = (yy - F @ C.T) % 7
    V[:, piv_cols] = vp
    if nfree:
        V[:, free_cols] = F
    Vc = canon_vecs(V)
    return Vc.astype(np.int32), {"rank": r, "m": m, "total": total,
                                  "good_y": int(len(Ygood)), "sampled": max_sample}


if __name__ == "__main__":
    import sys, time
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
    import lib91 as L
    # replicate baseline U_j and compare feasible counts with brute force
    idx = np.arange(1, 7 ** 6, dtype=np.int64)
    C6 = np.empty((len(idx), 6), dtype=np.int32)
    for i in range(6):
        C6[:, i] = ((idx // 7 ** i) % 7).astype(np.int32)
    ALL = (1 << len(C6)) - 1

    def mask(v):
        vals = (C6 @ np.asarray(v, dtype=np.int32)) % 7
        hit = ((vals == 3) | (vals == 4)).astype(np.uint8)
        return int.from_bytes(np.packbits(hit, bitorder="little").tobytes(), "little")
    ms = [mask(L.K18[:, j]) for j in range(18)]
    t0 = time.time()
    for j in range(18):
        o = 0
        for k in range(18):
            if k != j:
                o |= ms[k]
        U = ALL & ~o
        nb = (len(C6) + 7) // 8
        bits = np.unpackbits(np.frombuffer(int(U).to_bytes(nb, "little"), dtype=np.uint8),
                             bitorder="little")[:len(C6)]
        uj = C6[bits.astype(bool)]
        Vc, info = feasible(uj)
        # brute count for small lists
        print(j, "|U|", len(uj), "rank", info["rank"], "good_y", info.get("good_y"),
              "total full", info["total"], "canon", len(Vc), "sec", round(time.time() - t0, 3))
