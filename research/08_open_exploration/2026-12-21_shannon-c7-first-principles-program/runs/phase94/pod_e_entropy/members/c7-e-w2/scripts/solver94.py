#!/usr/bin/env python3
"""p94-w2: exact hitting-preserving column feasibility solver for arbitrary r.

Given constraint rows U (m x r) over F7, enumerate/sample canonical (mod +-1)
v in F7^r with u.v in {3,4} for every u in U.
Generalises phase93 w2 solver18.feasible (r=6) to r=7 (n21) and r=3 (n9).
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
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    if V.ndim == 1:
        V = V.reshape(1, -1)
    key = encode(V)
    neg = encode((-V) % 7)
    keep = key <= neg
    return np.where(keep[:, None], V, (-V) % 7).astype(np.int32)


def all_vectors(r):
    N = 7 ** r
    idx = np.arange(N, dtype=np.int64)
    V = np.empty((N, r), dtype=np.int16)
    for i in range(r):
        V[:, i] = ((idx // 7 ** i) % 7).astype(np.int16)
    return V


def feasible(U_rows, r, rng=None, max_sample=None):
    """Exact feasible set of canonical v (mod +-) in F7^r satisfying
    u.v in {3,4} for all rows u of U_rows.  Returns (V int32, info)."""
    U = canon_rows(U_rows)
    m = len(U)
    if m == 0:
        V = all_vectors(r).astype(np.int64)
        Vc = canon_vecs(V)
        info = {"rank": 0, "m": 0, "total": len(Vc)}
        if max_sample is not None and len(Vc) > max_sample and rng is not None:
            sel = rng.choice(len(Vc), size=max_sample, replace=False)
            Vc = Vc[sel]
            info["sampled"] = max_sample
        return Vc.astype(np.int32), info
    Ug = U.astype(np.int64)
    # greedy basis selection with echelon reduction
    E = []
    epiv = []
    basis_idx = []
    for i in range(m):
        row = Ug[i].copy()
        for er, pc in zip(E, epiv):
            if row[pc]:
                row = (row - int(row[pc]) * er) % 7
        nz = np.nonzero(row)[0]
        if len(nz):
            pc = int(nz[0])
            iv = INV7[int(row[pc])]
            row = (row * iv) % 7
            E.append(row)
            epiv.append(pc)
            basis_idx.append(i)
    rk = len(basis_idx)
    B = Ug[basis_idx]                      # rk x r
    # RREF of B with tracked row ops -> P B = Rmat
    A = B.copy()
    Pmat = np.eye(rk, dtype=np.int64)
    piv = []
    rank = 0
    for c in range(r):
        pr = -1
        for i in range(rank, rk):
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
        for i in range(rk):
            if i != rank and A[i, c]:
                f = int(A[i, c])
                A[i] = (A[i] - f * A[rank]) % 7
                Pmat[i] = (Pmat[i] - f * Pmat[rank]) % 7
        piv.append(c)
        rank += 1
        if rank == rk:
            break
    Rmat = A
    # express all U as coefficients wrt B: u = (z P) B where z = u at pivots
    z = Ug[:, piv].T.copy()                 # rk x m
    # verify Ug == z^T Rmat
    if not np.array_equal((z.T @ Rmat) % 7, Ug):
        raise RuntimeError("basis expression failed")
    Acoef = (Pmat.T @ z).T % 7              # m x rk ; u = Acoef @ B
    if not np.array_equal((Acoef @ B) % 7, Ug):
        raise RuntimeError("coeff check failed")
    Y = np.array(list(itertools.product((3, 4), repeat=rk)), dtype=np.int64) if rk else np.zeros((1, 0), dtype=np.int64)
    Vals = (Acoef @ Y.T) % 7 if rk else np.zeros((m, 1), dtype=np.int64)
    ok = ((Vals == 3) | (Vals == 4)).all(axis=0)
    Ygood = Y[ok]
    nfree = r - rk
    piv_cols = [int(x) for x in piv]
    free_cols = [c for c in range(r) if c not in set(piv_cols)]
    total_full = len(Ygood) * (7 ** nfree)
    info = {"rank": rk, "m": m, "good_y": int(len(Ygood)),
            "total_full": int(total_full), "nfree": nfree}
    if len(Ygood) == 0:
        return np.zeros((0, r), dtype=np.int32), info
    want_all = max_sample is None or total_full <= max_sample
    if want_all:
        F = all_vectors(nfree).astype(np.int64) if nfree else np.zeros((1, 0), dtype=np.int64)
        C = Rmat[:, free_cols] if nfree else np.zeros((rk, 0), dtype=np.int64)
        total = len(Ygood) * len(F)
        V = np.empty((total, r), dtype=np.int64)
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
        info["total_canon"] = len(Vc)
        return Vc.astype(np.int32), info
    # uniform sample (may repeat after canon; caller dedups if needed)
    n = int(max_sample)
    sel_y = rng.integers(0, len(Ygood), size=n)
    F = rng.integers(0, 7, size=(n, nfree), dtype=np.int64) if nfree else np.zeros((n, 0), dtype=np.int64)
    yy = Ygood[sel_y]
    V = np.empty((n, r), dtype=np.int64)
    C = Rmat[:, free_cols] if nfree else np.zeros((rk, 0), dtype=np.int64)
    vp = (yy - F @ C.T) % 7
    V[:, piv_cols] = vp
    if nfree:
        V[:, free_cols] = F
    Vc = canon_vecs(V)
    info["sampled"] = n
    return Vc.astype(np.int32), info


def uncovered_rows(K, j, C=None):
    """Rows c in F7^r \\ {0} not hit by any column of K except possibly j."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    if C is None:
        C = all_vectors(r)
    others = [k for k in range(n) if k != j]
    cov = np.zeros(len(C), dtype=bool)
    Cf = C.astype(np.float32)
    for k in others:
        v = K[:, k].astype(np.float32)
        p = np.rint(Cf @ v).astype(np.int16) % 7
        cov |= (p == 3) | (p == 4)
    unc = ~cov
    unc[0] = False
    return C[unc].astype(np.int64)


def hit_mask(v, C):
    v = np.asarray(v, dtype=np.float32)
    p = np.rint(C.astype(np.float32) @ v).astype(np.int16) % 7
    return (p == 3) | (p == 4)


def is_hitting(K, C=None):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    if C is None:
        C = all_vectors(r)
    Cf = C.astype(np.float32)
    cov = np.zeros(len(C), dtype=bool)
    for k in range(n):
        p = np.rint(Cf @ K[:, k].astype(np.float32)).astype(np.int16) % 7
        cov |= (p == 3) | (p == 4)
    cov[0] = True
    return bool(cov.all())


if __name__ == "__main__":
    import sys, time
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
    import lib94 as M
    C7 = all_vectors(7)
    t0 = time.time()
    tot = 0
    for j in range(21):
        U = uncovered_rows(M.K21, j, C7)
        V, info = feasible(U, 7)
        print("n21 col", j, "|U|", len(U), "rank", info["rank"], "good_y",
              info.get("good_y"), "total_canon", len(V), "sec", round(time.time() - t0, 2),
              flush=True)
        tot += len(V)
    print("n21 total feasible canon", tot, "elapsed", round(time.time() - t0, 2))
    C3 = all_vectors(3)
    tot9 = 0; t0 = time.time()
    for j in range(9):
        U = uncovered_rows(M.K9, j, C3)
        V, info = feasible(U, 3)
        print("n9 col", j, "|U|", len(U), "rank", info["rank"], "good_y",
              info.get("good_y"), "total_canon", len(V))
        tot9 += len(V)
    print("n9 total feasible canon", tot9, "elapsed", round(time.time() - t0, 2))
