"""n27_search_lib.py -- exact feasible single-column-replacement structure for rank-9 n=27 codes.

For a hitting RREF K (9x27), replacing column j by K[:,j]+v (v in F7^9, arbitrary
vector added to that coordinate column) preserves hitting iff for every word a
that (before replacement) hits ONLY at j: a.(K_j+v) in {3,4}, i.e. a.v in
{0,1} if a.K_j=3, {0,6} if a.K_j=4.  Rank is preserved iff the 9 columns of K'
still span F7^9 (checked by exact RREF).

E[j] is computed exhaustively:
  nonpivot j: a in S^9 minus {0}, S={0,1,2,5,6}, with exactly one hit among nonpivots,
              at j.  (pivot coords of aK are a_i in S -> never hit)
  pivot j  : a_j in {3,4}, other pivot coeffs in S, no hit among nonpivots.
"""
from __future__ import annotations
import itertools, math, time
import numpy as np
import n27_lib as L

P = 7
S_FREE = (0, 1, 2, 5, 6)
_ND9 = None
_S8 = None


def ND9():
    global _ND9
    if _ND9 is None:
        n = 5 ** 9 - 1
        idx = np.arange(1, 5 ** 9, dtype=np.int64)
        A = np.empty((n, 9), dtype=np.int8)
        s5 = np.array([0, 1, 2, 5, 6], dtype=np.int8)
        for j in range(8, -1, -1):
            A[:, j] = s5[idx % 5]
            idx //= 5
        _ND9 = A
    return _ND9


def S8():
    global _S8
    if _S8 is None:
        n = 5 ** 8
        idx = np.arange(n, dtype=np.int64)
        A = np.empty((n, 8), dtype=np.int8)
        s5 = np.array([0, 1, 2, 5, 6], dtype=np.int8)
        for j in range(7, -1, -1):
            A[:, j] = s5[idx % 5]
            idx //= 5
        _S8 = A
    return _S8


def rref_rows(A):
    """RREF of rows A (m x 9) over F7; returns (R r x 9 int64, pivots tuple)."""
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
    return M[:r].copy(), tuple(int(x) for x in piv)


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


def near_bad_sets(K, verbose=False):
    """Exhaustive unique-hit coefficient sets E[j] for hitting rank-9 RREF K."""
    rr = L.canonical(K)
    if rr is None:
        raise ValueError("rank<9")
    R, piv = rr
    R16 = R.astype(np.int16)
    piv = list(piv)
    npr = [c for c in range(27) if c not in piv]
    out = [None] * 27
    nd = ND9()
    Vn = np.empty((len(nd), len(npr)), dtype=np.int8)
    CH = 200000
    Rf = R[:, npr].astype(np.float32)
    for st in range(0, len(nd), CH):
        en = min(st + CH, len(nd))
        blk = nd[st:en].astype(np.float32)
        V = np.rint(blk @ Rf).astype(np.int16) % 7
        Vn[st:en] = V.astype(np.int8)
    hit = (Vn == 3) | (Vn == 4)
    hc = hit.sum(axis=1).astype(np.int8)
    nz_bad = int(np.sum(hc == 0))
    if verbose:
        print("  nonpivot-only bad count (must be 0):", nz_bad, flush=True)
    for t, c in enumerate(npr):
        sel = np.flatnonzero((hc == 1) & hit[:, t])
        out[c] = {"A": nd[sel].copy(), "cj": Vn[sel, t].copy()}
    s8 = S8()
    for j, pj in enumerate(piv):
        As = []; cjs = []
        for val in (3, 4):
            A = np.empty((len(s8), 9), dtype=np.int8)
            cols = [k for k in range(9) if k != j]
            A[:, cols] = s8
            A[:, j] = val
            blk = A.astype(np.float32)
            V = np.rint(blk @ Rf).astype(np.int16) % 7
            h = (V == 3) | (V == 4)
            sel = np.flatnonzero(~h.any(axis=1))
            As.append(A[sel].copy())
            cjs.append(np.full(len(sel), val, dtype=np.int8))
        out[pj] = {"A": np.vstack(As), "cj": np.concatenate(cjs)}
    return out


def _basis_of_rows(A, cj, rng):
    """Select actual rows of A (with their cj values) spanning all rows of A."""
    m = len(A)
    if m == 0:
        return np.zeros((0, 9), dtype=np.int64), (), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    A64 = A.astype(np.int64)
    B = np.zeros((0, 9), dtype=np.int64)
    cjB = np.zeros(0, dtype=np.int64)
    sel_all = np.zeros(0, dtype=np.int64)
    r = 0
    if m > 4000:
        sample = rng.choice(m, size=4000, replace=False)
    else:
        sample = np.arange(m)
    for i in sample:
        a = A64[i]
        if r:
            # reduce against RREF of B
            Rr, pbr = rref_rows(B)
            c = a[list(pbr)].copy()
            ar = (a - c @ Rr) % 7
        else:
            ar = a
        if np.any(ar):
            B = np.vstack([B, a[None, :]])
            cjB = np.append(cjB, cj[i])
            sel_all = np.append(sel_all, i)
            r += 1
            if r == 9:
                break
    while r < 9:
        if r == 0:
            nz = np.flatnonzero(np.any(A64 != 0, axis=1))
            if len(nz) == 0:
                break
            i = int(nz[0])
            B = A64[i][None, :].copy(); cjB = np.array([cj[i]], dtype=np.int64)
            sel_all = np.array([i], dtype=np.int64); r = 1
            continue
        Rr, pbr = rref_rows(B)
        invCb = mat_inv_mod7(B[:, list(pbr)])
        bad_idx = None
        CH = 300000
        pb = list(pbr)
        for st in range(0, m, CH):
            en = min(st + CH, m)
            blk = A64[st:en]
            c = (blk[:, pb] @ invCb) % 7
            proj = (c @ B) % 7
            resid = (blk - proj) % 7
            bad = np.flatnonzero(np.any(resid != 0, axis=1))
            if len(bad):
                bad_idx = st + bad
                break
        if bad_idx is None:
            break
        i = int(bad_idx[0])
        a = A64[i]
        B = np.vstack([B, a[None, :]])
        cjB = np.append(cjB, cj[i]); sel_all = np.append(sel_all, i); r += 1
    B = B % 7
    if r == 0:
        return B, (), cjB, sel_all
    Rr, pbr = rref_rows(B)
    return B, pbr, cjB, sel_all


def feasible_structure(Ej, rng, verbose=False):
    """Complete feasible delta set structure for column j.

    Condition: for every row a in E[j], a.v in {0,s_a} with s_a=1 if cj=3 else 6.
    Returns r, B (actual E rows), cjB, Y (basis value patterns), free, pb, R,
    invCb, nviz, A, cj.
    """
    A = np.asarray(Ej["A"], dtype=np.int64) % 7
    cj = np.asarray(Ej["cj"], dtype=np.int64)
    m = len(A)
    if m == 0:
        return {"r": 0, "B": np.zeros((0, 9), dtype=np.int64), "Y": [np.zeros(0, dtype=np.int64)],
                "free": list(range(9)), "pb": (), "R": np.zeros((0, 9), dtype=np.int64),
                "invCb": np.zeros((0, 0), dtype=np.int64), "nviz": 7 ** 9,
                "A": A, "cj": cj, "nE": 0, "cjB": np.zeros(0, dtype=np.int64)}
    B, pb, cjB, sel = _basis_of_rows(A, cj, rng)
    r = len(pb)
    pb = list(pb)
    Cb = B[:, pb] % 7
    invCb = mat_inv_mod7(Cb)
    R = (invCb @ B) % 7
    Cmat = np.empty((m, r), dtype=np.int64)
    CH = 300000
    for st in range(0, m, CH):
        en = min(st + CH, m)
        Cmat[st:en] = (A[st:en][:, pb] @ invCb) % 7
    # consistency: A == Cmat @ B mod 7
    for st in range(0, m, CH):
        en = min(st + CH, m)
        assert np.array_equal((Cmat[st:en] @ B) % 7, A[st:en])
    bval_all = np.where(cj == 3, 1, 6).astype(np.int64)
    s_t = np.where(cjB == 3, 1, 6).astype(np.int64)
    # consistency of cj as linear function: bval_all == Cmat @ s_t mod7
    chk = (Cmat @ s_t) % 7
    assert np.array_equal(chk, bval_all), "cj linear consistency failed"
    Y = []
    y = np.zeros(r, dtype=np.int64)
    vals = np.zeros(m, dtype=np.int64)
    g = 0
    for mask in range(1 << r):
        if mask == 0:
            ok = True
        else:
            g = mask ^ (mask >> 1)
            pg = (mask - 1) ^ ((mask - 1) >> 1)
            diff = g ^ pg
            t = int(diff.bit_length() - 1)
            if g & diff:
                vals = (vals + s_t[t] * Cmat[:, t]) % 7
            else:
                vals = (vals - s_t[t] * Cmat[:, t]) % 7
            ok = bool(np.all((vals == 0) | (vals == bval_all)))
        if ok:
            yg = np.zeros(r, dtype=np.int64)
            for t in range(r):
                if (g >> t) & 1:
                    yg[t] = s_t[t]
            Y.append(yg)
    Y = list({tuple(y.tolist()): y for y in Y}.values())
    free = [k for k in range(9) if k not in pb]
    return {"r": r, "B": B, "Y": Y, "free": free, "pb": pb, "R": R,
            "invCb": invCb, "nviz": len(Y) * (7 ** len(free)), "A": A, "cj": cj,
            "nE": m, "cjB": cjB}


def enumerate_feasible(st, limit=None):
    """Yield ALL feasible delta vectors v in F7^9 (including v=0)."""
    r = st["r"]; Y = st["Y"]; free = st["free"]; pb = list(st["pb"])
    if r == 0:
        n = 7 ** 9
        for t in range(n):
            v = np.zeros(9, dtype=np.int64); z = t
            for k in range(9):
                v[k] = z % 7; z //= 7
            yield v
            if limit and t + 1 >= limit:
                return
        return
    R = st["R"]; invCb = st["invCb"]; nfree = len(free); per = 7 ** nfree
    yield np.zeros(9, dtype=np.int64)
    count = 1
    for y in Y:
        if not np.any(y):
            continue
        rv = (invCb @ y) % 7
        for z in range(per):
            v = np.zeros(9, dtype=np.int64)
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


def sample_feasible(st, rng):
    r = st["r"]
    if r == 0:
        return rng.integers(0, 7, size=9, dtype=np.int64)
    Y = st["Y"]; free = st["free"]; pb = st["pb"]
    y = Y[int(rng.integers(0, len(Y)))]
    v = np.zeros(9, dtype=np.int64)
    nfree = len(free)
    if nfree:
        z = int(rng.integers(0, 7 ** nfree))
        for k, f in enumerate(free):
            v[f] = z % 7; z //= 7
    rv = (st["invCb"] @ y) % 7
    if nfree:
        v[list(pb)] = (rv - (st["R"][:, free] @ v[list(free)])) % 7
    else:
        v[pb] = rv
    return v


def sample_feasible_nonzero(st, rng, max_try=30):
    nv = st["nviz"]
    if nv <= 1:
        return None
    for _ in range(max_try):
        v = sample_feasible(st, rng)
        if np.any(v):
            return v
    return None


def feasible_delta_check(Ej, v):
    """Number of violated unique-hit constraints for delta v."""
    A = Ej["A"].astype(np.int16); cj = Ej["cj"].astype(np.int16)
    t = (A @ np.asarray(v, dtype=np.int16)) % 7
    allowed = np.where(cj == 3, (t == 0) | (t == 1), (t == 0) | (t == 6))
    return int(np.sum(~allowed))
