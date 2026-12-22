"""N24 rank-8 structural search helpers: near_bad_sets, feasible column structure,
rref/eval helpers. Built on n24_lib.py (Phase72 w2).  All arithmetic over F7."""
from __future__ import annotations
import itertools, math, time
import numpy as np
import n24_lib as L

P = 7
S_FREE = (0, 1, 2, 5, 6)
ND = L._ND.astype(np.int16)          # (390624, 8) rows in S^8 minus 0


def _rref_rows_mod7(A):
    """RREF of rows A (m x 8) over F7; returns (R with r nonzero rows, pivots)."""
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape
    r = 0; piv = []
    for c in range(n):
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        col = M[:, c].copy(); col[r] = 0
        M = (M - col[:, None] * M[r][None, :]) % 7
        piv.append(c); r += 1
        if r == m:
            break
    return M[:r].copy(), tuple(piv)


def mat_inv_mod7(M):
    M = np.array(M, dtype=np.int64) % 7
    n = M.shape[0]
    A = np.hstack([M, np.eye(n, dtype=np.int64)])
    for r in range(n):
        nz = np.flatnonzero(A[r:, r])
        assert len(nz), "singular"
        pr = r + int(nz[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, r]), 5, 7)
        A[r] = (A[r] * inv) % 7
        col = A[:, r].copy(); col[r] = 0
        A = (A - col[:, None] * A[r][None, :]) % 7
    return A[:, n:]


def near_bad_sets(K):
    """For HITTING rank-8 K: per-coordinate unique-hit coefficient sets.

    E[j] = {a in F7^8\\{0} : (aK) has a coordinate in {3,4} ONLY at column j}.
    Returns list of dicts A (rows int8), cj (3/4), idx (position in enumeration).
    Non-pivot columns: a in S^8\\{0}; pivot column j: a_j in {3,4}, rest in S.
    """
    R = np.asarray(K, dtype=np.int16) % 7
    rr = L.rref_mod7(R)
    assert rr is not None
    R, piv = rr
    R = R.astype(np.int16)
    piv = list(piv)
    npr = [c for c in range(R.shape[1]) if c not in piv]
    out = [None] * R.shape[1]
    # non-pivot columns: a in S^8 minus zero
    Vn = (ND @ R[:, npr]) % 7                       # (390624, n-8)
    hit = (Vn == 3) | (Vn == 4)
    hc = hit.sum(axis=1)
    for t, c in enumerate(npr):
        sel = np.flatnonzero((hc == 1) & hit[:, t])
        out[c] = {"A": ND[sel].astype(np.int8).copy(),
                  "cj": Vn[sel, t].astype(np.int8).copy(), "idx": sel.astype(np.int32)}
    # pivot columns: a_j in {3,4}, other pivots in S; check nonpivot cols unhit
    S7 = np.array(list(itertools.product(S_FREE, repeat=7)), dtype=np.int16)
    for j, pj in enumerate(piv):
        others = [k for k in range(8) if k != j]
        As = []; cjs = []
        for val in (3, 4):
            A = np.zeros((len(S7), 8), dtype=np.int16)
            A[:, others] = S7
            A[:, j] = val
            Vn = (A @ R[:, npr]) % 7
            hit = (Vn == 3) | (Vn == 4)
            sel = np.flatnonzero(~hit.any(axis=1))
            As.append(A[sel].astype(np.int8))
            cjs.append(np.full(len(sel), val, dtype=np.int8))
        out[pj] = {"A": np.vstack(As).astype(np.int8),
                   "cj": np.concatenate(cjs), "idx": None}
    return out


def feasible_structure(Ej):
    """Sound solution structure of {v in F7^8 : a.v in {0,1} if cj=3 else {0,6}
    for every a in E[j]}.  Basis rows are selected from E itself, so each
    basis-row value y_t is in {0, bval_t}; all E rows then checked."""
    A_all = np.asarray(Ej["A"], dtype=np.int64) % 7
    cj_all = np.asarray(Ej["cj"], dtype=np.int64)
    m = len(A_all)
    if m == 0:
        return {"r": 0, "B": np.zeros((0, 8), dtype=np.int64),
                "Y": [np.zeros(0, dtype=np.int64)], "free": list(range(8)),
                "nviz": 7 ** 8, "pb": (), "R": np.zeros((0, 8), dtype=np.int64),
                "invCb": np.zeros((0, 0), dtype=np.int64)}
    # select row basis from E rows by incremental rank test
    B = []; sel = []; r = 0
    # incremental RREF of selected rows: maintain R rows (r x 8), pivs
    R = np.zeros((0, 8), dtype=np.int64); pb = []
    for idx in range(m):
        a = A_all[idx]
        if not np.any(a):
            continue
        cand = np.vstack([R, a[None, :]]) if r else a[None, :].copy()
        R2, pb2 = _rref_rows_mod7(cand)
        if len(pb2) > r:
            B.append(a.copy()); sel.append(idx)
            R, pb = R2, list(pb2); r = len(pb)
            if r == 8:
                break
    B = np.array(B, dtype=np.int64) % 7
    r = len(B); pb = list(pb)
    Cb = B[:, pb] % 7
    invCb = mat_inv_mod7(Cb)
    R = np.zeros((r, 8), dtype=np.int64)
    R[:, pb] = np.eye(r, dtype=np.int64)
    # R = invCb @ B
    R = (invCb @ B) % 7
    C = A_all[:, pb] % 7
    assert np.array_equal((C @ R) % 7, A_all)
    Cy = (C @ invCb) % 7      # a.v = Cy @ y  where y = B v
    yvals_row = np.where(cj_all[sel] == 3, 1, 6).astype(np.int64)
    bval_all = np.where(cj_all == 3, 1, 6).astype(np.int64)
    free = [k for k in range(8) if k not in pb]
    Y = []
    for mask in range(1 << r):
        y = np.where((mask >> np.arange(r)) & 1, yvals_row, 0).astype(np.int64)
        vals = (Cy @ y) % 7
        if np.all((vals == 0) | (vals == bval_all)):
            Y.append(y)
    return {"r": r, "B": B, "Y": Y, "free": free, "pb": pb, "R": R,
            "invCb": invCb, "nviz": len(Y) * (7 ** len(free)), "A": A_all,
            "cj": cj_all}


def enumerate_feasible(st, limit=None):
    """Yield ALL feasible v in F7^8 (including v=0)."""
    r = st["r"]; Y = st["Y"]; free = st["free"]; pb = list(st["pb"])
    if r == 0:
        for t in range(7 ** 8):
            v = np.zeros(8, dtype=np.int64)
            z = t
            for k in range(8):
                v[k] = z % 7; z //= 7
            yield v
            if limit and t + 1 >= limit:
                return
        return
    R = st["R"]; invCb = st["invCb"]
    nfree = len(free); per = 7 ** nfree
    yield np.zeros(8, dtype=np.int64)   # solves y=0, free=0
    count = 1
    for y in Y:
        if not np.any(y):
            continue
        rv = (invCb @ y) % 7
        for z in range(per):
            v = np.zeros(8, dtype=np.int64)
            zz = z
            for k, f in enumerate(free):
                v[f] = zz % 7; zz //= 7
            if free:
                v[pb] = (rv - (R[:, free] @ v[free])) % 7
            else:
                v[pb] = rv
            yield v
            count += 1
            if limit and count >= limit:
                return


def feasible_vectors_for_all(K, limit_per_col=None):
    """Precompute feasible replacement vectors v (nonzero) for every column."""
    E = near_bad_sets(K)
    out = []
    for j in range(K.shape[1]):
        st = feasible_structure(E[j])
        vs = [v for v in enumerate_feasible(st, limit=limit_per_col)]
        vs = [v for v in vs if np.any(v)]
        out.append({"j": j, "struct": st, "v": np.array(vs, dtype=np.int16).reshape(-1, 8),
                    "nviz": st["nviz"], "nE": len(E[j]["A"]), "r": st["r"]})
    return out


def replace_col(K, j, v):
    K2 = np.array(K, dtype=np.int64) % 7
    K2[:, j] = (K2[:, j] + np.asarray(v, dtype=np.int64)) % 7
    return K2
