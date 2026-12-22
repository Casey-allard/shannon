#!/usr/bin/env python3
"""n27_lib.py -- Phase83 c7-e-w1 exact n27 rank9 evaluator (K27, D84931 baseline).

Adapted from Phase82 c7-e-w1 n24lib.py and Phase81 n27_lib.py.
Fast exact hitting: coefficient c in F7^9 is bad iff cR has no coordinate
in {3,4}; on pivot columns cR = c, so c restricted to A^9 with
A={0,1,2,5,6} suffices (5^9 = 1,953,125 rows), then 18 free columns checked.
Per-column single-hit tables E[j] are derived from the same restricted
enumeration (free j) or from {3,4}xA^8 (pivot j), avoiding full 7^9 scans.
Signed-kernel D via float32-BLAS MITM split 13+14.
Float64 fast prefix-trie stats; Decimal high-precision fast trie.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)

K27_BASE = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 4, 6, 2],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 2, 0],
]
# Brief prints rows 0..6 with 24 entries (K24 rows); canonical n27 is the
# block-diagonal K21 (padded with six zeros) (+) K6, pivots [0,1,2,3,4,7,11,21,22]
# as in Phase81 n27_lib.py.  Build it explicitly.
K21 = np.array([r[:21] for r in K27_BASE[:7]], dtype=np.int64)
K6 = np.array([K27_BASE[7][21:], K27_BASE[8][21:]], dtype=np.int64)
K27 = np.zeros((9, 27), dtype=np.int64)
K27[:7, :21] = K21
K27[7:, 21:] = K6
RANK = 9
NN = 27
BRIEF_PIVOTS = [0, 1, 2, 3, 4, 7, 11, 21, 22]
BRIEF_D = 84931
BRIEF_RPHI_FLOAT = 1.2437452145094772


# ---------- modular linear algebra ----------
def rref_mod7(K):
    A = np.array(K, dtype=np.int64) % 7
    nr, nc = A.shape
    r = 0
    piv = []
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if A[i, c]:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(nr):
            if i != r and A[i, c]:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % 7
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return A, tuple(int(x) for x in piv)


def _rank_mod(M):
    M = np.array(M, dtype=np.int64) % 7
    nr = M.shape[0]
    r = 0
    for c in range(M.shape[1]):
        pr = None
        for i in range(r, nr):
            if M[i, c]:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(nr):
            if i != r and M[i, c]:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % 7
        r += 1
    return r


def _inv_mod(M):
    d = M.shape[0]
    A = np.zeros((d, 2 * d), dtype=np.int64)
    A[:, :d] = M % 7
    A[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        p = None
        for i in range(c, d):
            if A[i, c]:
                p = i
                break
        assert p is not None
        if p != c:
            A[[c, p]] = A[[p, c]]
        inv = pow(int(A[c, c]), 5, 7)
        A[c] = (A[c] * inv) % 7
        for i in range(d):
            if i != c and A[i, c]:
                A[i] = (A[i] - int(A[i, c]) * A[c]) % 7
    return A[:, d:] % 7


# ---------- exact hitting ----------
_A_CACHE = {}
def _A_table(r):
    if r not in _A_CACHE:
        A = np.array(list(itertools.product([0, 1, 2, 5, 6], repeat=r)), dtype=np.int8)
        _A_CACHE[r] = A
    return _A_CACHE[r]


def hit_bad_pivots(R, piv, chunk=400000):
    R = np.asarray(R, dtype=np.int64) % 7
    r, n = R.shape
    piv = list(piv)
    free = [j for j in range(n) if j not in set(piv)]
    A = _A_table(r)
    Kf = R[:, free].astype(np.float32)
    bad = 0
    for st in range(0, len(A), chunk):
        en = min(st + chunk, len(A))
        V = np.rint(A[st:en].astype(np.float32) @ Kf).astype(np.int16) % 7
        ok = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.count_nonzero(~ok))
    return bad - 1  # exclude c=0


def hit_bad_fast(K):
    rr = rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    return hit_bad_pivots(R, piv)


def hit_bad_direct(K, chunk=500000):
    """Independent full enumeration of all 7^r - 1 nonzero coefficient rows."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    total = 7 ** r - 1
    Kf = K.astype(np.float32)
    pw = np.array([7 ** i for i in range(r)], dtype=np.int64)
    bad = 0
    for st in range(1, total + 1, chunk):
        en = min(st + chunk, total + 1)
        idx = np.arange(st, en, dtype=np.int64)
        co = np.empty((en - st, r), dtype=np.float32)
        for j in range(r):
            co[:, j] = (idx // pw[j]) % 7
        V = np.rint(co @ Kf).astype(np.int16) % 7
        ok = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.count_nonzero(~ok))
    return int(bad)


def hit_tables_restricted(R, piv, chunk=300000, want_bad=True):
    """Exact per-column single-hit coefficient tables E[j]={A,cj} for rank r.
    Uses restricted enumeration (A^r for free-column hits + {3,4}xA^(r-1)
    per pivot column); returns (bad, E, meta). bad is exact nonzero count."""
    R = np.asarray(R, dtype=np.int64) % 7
    r, n = R.shape
    piv = list(piv)
    pset = set(piv)
    free = [j for j in range(n) if j not in pset]
    Rf = R[:, free].astype(np.float32)
    A = _A_table(r)
    mA = len(A)
    nf = len(free)
    Vf = np.empty((mA, nf), dtype=np.int8)
    for st in range(0, mA, chunk):
        en = min(st + chunk, mA)
        V = np.rint(A[st:en].astype(np.float32) @ Rf).astype(np.int16) % 7
        Vf[st:en] = V.astype(np.int8)
    hit = (Vf == 3) | (Vf == 4)
    tf = hit.sum(axis=1)
    bad = int(np.count_nonzero(tf == 0)) - 1 if want_bad else None
    E = [None] * n
    # free columns
    for k, j in enumerate(free):
        sel = np.flatnonzero((tf == 1) & hit[:, k])
        E[j] = {"A": A[sel].copy(), "cj": Vf[sel, k].copy()}
        del sel
    del hit, tf, Vf
    # pivot columns
    A8 = _A_table(r - 1) if r >= 1 else None
    for i, j in enumerate(piv):
        m8 = len(A8)
        cc = np.empty((2 * m8, r), dtype=np.int8)
        for k in range(r):
            col = i if k == i else (k if k < i else k - 1)
            if k < i:
                cc[:m8, k] = A8[:, k]
                cc[m8:, k] = A8[:, k]
            elif k == i:
                cc[:m8, k] = 3
                cc[m8:, k] = 4
            else:
                cc[:m8, k] = A8[:, k - 1]
                cc[m8:, k] = A8[:, k - 1]
        keepA = []
        keepc = []
        for st in range(0, len(cc), chunk):
            en = min(st + chunk, len(cc))
            V = np.rint(cc[st:en].astype(np.float32) @ Rf).astype(np.int16) % 7
            ok = ~np.any((V == 3) | (V == 4), axis=1)
            ii = np.flatnonzero(ok)
            if len(ii):
                keepA.append(cc[st:en][ii].copy())
                keepc.append(cc[st:en][ii, i].copy())
        if keepA:
            E[j] = {"A": np.vstack(keepA), "cj": np.concatenate(keepc)}
        else:
            E[j] = {"A": np.zeros((0, r), dtype=np.int8), "cj": np.zeros(0, dtype=np.int8)}
        del cc
    return bad, E, {"r": r, "n": n, "piv": piv, "free": free, "mA": mA}


# ---------- feasible single-column replacement structure (dim=r) ----------
def feasible_column_structure(Ej, dim=9):
    A = np.asarray(Ej["A"], dtype=np.int64) % 7
    cj = np.asarray(Ej["cj"], dtype=np.int64)
    m = len(A)
    if m == 0:
        return {"r": 0, "Y": [np.zeros(0, dtype=np.int64)], "free": list(range(dim)),
                "R": np.zeros((0, dim), dtype=np.int64), "pb": (),
                "inv": np.zeros((0, 0), dtype=np.int64),
                "bval": np.zeros(0, dtype=np.int64), "total": 7 ** dim}
    B = []
    sel = []
    for idx in range(m):
        if not B:
            if np.any(A[idx]):
                B.append(A[idx].copy())
                sel.append(idx)
        else:
            cand = np.vstack([np.array(B), A[idx][None, :]])
            if _rank_mod(cand) > len(B):
                B.append(A[idx].copy())
                sel.append(idx)
        if len(B) == dim:
            break
    B = np.array(B, dtype=np.int64)
    r = len(B)
    R, pb = rref_mod7(B)
    pb = tuple(int(x) for x in pb)
    Bp = B[:, list(pb)] % 7
    inv = _inv_mod(Bp)
    C = (A[:, list(pb)] @ inv) % 7
    bval = np.where(cj == 3, 1, 6).astype(np.int64)
    Y = []
    # enumerate masks, pre-filter on basis rows, then all rows
    sel = np.array(sel, dtype=np.int64)
    for mask in range(1 << r):
        y = np.zeros(r, dtype=np.int64)
        for t in range(r):
            if (mask >> t) & 1:
                y[t] = bval[sel[t]]
        # check basis rows first (cheap)
        if not np.all((y == 0) | (y == bval[sel])):
            continue
        vals = (C @ y) % 7
        if np.all((vals == 0) | (vals == bval)):
            if not any(np.array_equal(y, yy) for yy in Y):
                Y.append(y)
    if not Y:
        Y = [np.zeros(r, dtype=np.int64)]
    free = [k for k in range(dim) if k not in pb]
    return {"r": r, "Y": Y, "free": free, "R": R, "pb": pb, "inv": inv,
            "bval": bval, "total": len(Y) * (7 ** (dim - r))}


def make_v(st, rng, dim=9, sparse=True, sparse_prob=0.82):
    Y = st["Y"]
    y = Y[int(rng.integers(len(Y)))]
    free = st["free"]
    pb = st["pb"]
    R = st["R"]
    inv = st["inv"]
    nfree = len(free)
    v = np.zeros(dim, dtype=np.int64)
    if nfree > 0:
        if sparse and rng.random() < sparse_prob:
            u = rng.random()
            if u < 0.16:
                k = 0
            elif u < 0.56:
                k = 1
            elif u < 0.82:
                k = 2
            elif u < 0.94:
                k = 3
            else:
                k = min(4, nfree)
            k = min(k, nfree)
            if k > 0:
                pos = rng.choice(nfree, size=k, replace=False)
                for p in pos:
                    c = free[int(p)]
                    if rng.random() < 0.65:
                        v[c] = int(rng.choice([1, 6]))
                    else:
                        v[c] = int(rng.integers(1, 7))
        else:
            for c in free:
                v[c] = int(rng.integers(0, 7))
    yv = (inv @ y) % 7
    if free:
        v[list(pb)] = (yv - (R[:, free] @ v[free])) % 7
    else:
        v[list(pb)] = yv % 7
    return v


def enum_feasible_columns(st, dim=9):
    r = st["r"]
    Y = st["Y"]
    free = st["free"]
    R = st["R"]
    pb = st["pb"]
    inv = st["inv"]
    nfree = dim - r
    per_y = 7 ** nfree
    total = len(Y) * per_y
    for t in range(total):
        y = Y[t // per_y]
        z = t % per_y
        v = np.zeros(dim, dtype=np.int64)
        for k, c in enumerate(free):
            v[c] = z % 7
            z //= 7
        yv = (inv @ y) % 7
        if free:
            v[list(pb)] = (yv - (R[:, free] @ v[free])) % 7
        else:
            v[list(pb)] = yv % 7
        yield v, y


# ---------- signed-kernel D MITM ----------
_ST_CACHE = {}

def signed_table(k):
    if k not in _ST_CACHE:
        n = 3 ** k
        idx = np.arange(n, dtype=np.int64)
        D = np.empty((n, k), dtype=np.int8)
        for j in range(k - 1, -1, -1):
            d = idx % 3
            idx //= 3
            D[:, j] = np.where(d == 0, 0, np.where(d == 1, 1, 6))
        _ST_CACHE[k] = D
    return _ST_CACHE[k]


_F_ST_CACHE = {}
def signed_table_f(k):
    if k not in _F_ST_CACHE:
        D = signed_table(k)
        _F_ST_CACHE[k] = (D.astype(np.float32), np.sum(D != 0, axis=1).astype(np.int8))
    return _F_ST_CACHE[k]


def _syn_keys(Df, Ksub, pw, chunk=400000, neg=False):
    m = len(Df)
    out = np.empty(m, dtype=np.int64)
    for st in range(0, m, chunk):
        en = min(st + chunk, m)
        S = np.rint(Df[st:en] @ Ksub).astype(np.int16) % 7
        if neg:
            S = (7 - S) % 7
        out[st:en] = S.astype(np.int64) @ pw
    return out


def buildD_split(K, nL=13, nR=14, chunk=400000):
    """MITM signed kernel of K (r x n) using split nL+nR; returns (D int8, wt int16)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    assert nL + nR == n
    DL = signed_table(nL)
    DR = signed_table(nR)
    wL = np.sum(DL != 0, axis=1).astype(np.int16)
    wR = np.sum(DR != 0, axis=1).astype(np.int16)
    DLf, _ = signed_table_f(nL)
    DRf, _ = signed_table_f(nR)
    pw = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    KL = K[:, :nL].astype(np.float32).T
    KR = K[:, nL:].astype(np.float32).T
    keyL = _syn_keys(DLf, KL, pw, chunk=chunk, neg=False)
    keyR = _syn_keys(DRf, KR, pw, chunk=chunk, neg=True)
    oL = np.argsort(keyL, kind="stable")
    ksL = keyL[oL]
    lo = np.searchsorted(ksL, keyR, "left")
    hi = np.searchsorted(ksL, keyR, "right")
    cnt = hi - lo
    sel = np.flatnonzero(cnt > 0)
    total = int(cnt[sel].sum())
    if total == 0:
        return np.zeros((0, n), dtype=np.int8), np.zeros(0, dtype=np.int16)
    mult = cnt[sel].astype(np.int64)
    starts = lo[sel].astype(np.int64)
    cum = np.cumsum(mult) - mult
    offs = np.arange(total, dtype=np.int64) - np.repeat(cum, mult)
    lpos = np.repeat(starts, mult) + offs
    li = oL[lpos]
    ri = np.repeat(sel, mult)
    D = np.concatenate([DL[li], DR[ri]], axis=1)
    wt = wL[li].astype(np.int16) + wR[ri].astype(np.int16)
    return D, wt


def buildD(K):
    r, n = K.shape
    return buildD_split(K, nL=(n - 1) // 2, nR=n - (n - 1) // 2)


# ---------- stats ----------
PHI_LOG3 = math.log(3.0)


def phi_m3(C):
    C = np.asarray(C, float)
    C = np.minimum(1.0, np.maximum(1.0 / 3.0, C))
    best = np.full_like(C, np.inf)
    for m in (2, 3):
        for k in range(1, m):
            pp = k / m
            var = C / m - 1.0 / (m * m)
            ok = var >= -1e-13
            d = np.sqrt(np.maximum(var, 0.0) / (pp * (1 - pp)))
            b = 1 / m + (1 - pp) * d
            a = 1 / m - pp * d
            ok &= (a >= -1e-11) & (b >= -1e-11)
            bb = np.maximum(b, 0.0)
            aa = np.maximum(a, 0.0)
            H = np.where(bb > 0, -k * bb * np.log(np.where(bb > 0, bb, 1.0)), 0.0) + \
                np.where(aa > 0, -(m - k) * aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.where(ok, np.minimum(best, H), best)
    best = np.where(C >= 1.0 - 1e-14, 0.0, best)
    best = np.where(C <= 1.0 / 3.0 + 1e-14, math.log(3), best)
    return best


def stats_fast(D, wt, n=None, want_levels=False):
    D = np.asarray(D)
    wt = np.asarray(wt, np.int64)
    if n is None:
        n = D.shape[1]
    u = np.array([U1 ** int(x) for x in range(int(wt.max()) + 1)], float)
    w = u[wt]
    r = w / w.sum()
    nd = len(D)
    Ea = float(np.sum(r * wt)); target = Ea * LN1U
    EC = np.empty(n); Eneg = np.empty(n); Ephi = np.empty(n)
    prefix = np.zeros(nd, dtype=np.int64)
    for i in range(n):
        if i == 0:
            inv = np.zeros(nd, dtype=np.int64); ng = 1
        else:
            uq, inv = np.unique(prefix, return_inverse=True); ng = len(uq)
        gm = np.bincount(inv, weights=r, minlength=ng)
        sym = np.bincount(inv * 7 + D[:, i].astype(np.int64), weights=r, minlength=ng * 7).reshape(ng, 7)
        C = np.sum(sym * sym, axis=1) / (gm * gm)
        EC[i] = float(np.sum(gm * C))
        Eneg[i] = float(np.sum(gm * (-np.log(C))))
        Ephi[i] = float(np.sum(gm * phi_m3(C)))
        prefix = inv * 7 + D[:, i].astype(np.int64)
    Cfull = float(np.sum(r * r))
    Rfull = -math.log(Cfull) - target
    out = {"D": int(nd), "E_a": Ea, "target": target, "C_full": Cfull,
           "R_full": Rfull,
           "R_J": float(-np.sum(np.log(EC)) - target),
           "R2": float(np.sum(Eneg) - target),
           "R_phi": float(np.sum(Ephi) - target),
           "Z": float(w.sum())}
    if want_levels:
        out["EC"] = EC.tolist(); out["Eneg"] = Eneg.tolist(); out["Ephi"] = Ephi.tolist()
    return out


def evalK(K, require_hit=True, full_hit=False, want_levels=False):
    rr = rref_mod7(K)
    if rr is None:
        return None, {"reason": "rank<9"}
    R, piv = rr
    if require_hit:
        bad = hit_bad_pivots(R, piv)
        if bad != 0:
            return None, {"reason": "not_hitting", "bad": int(bad)}
    if full_hit:
        bad = hit_bad_direct(R)
        if bad != 0:
            return None, {"reason": "not_hitting_direct", "bad": int(bad)}
    D, wt = buildD(R)
    st = stats_fast(D, wt, n=R.shape[1], want_levels=want_levels)
    rec = {"K": R.tolist(), "pivots": list(piv), "D": int(len(D)),
           "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"],
           "R_full": st["R_full"], "E_a": st["E_a"], "target": st["target"],
           "C_full": st["C_full"], "Z": st["Z"], "hit_bad": 0}
    return rec, {"Dmat": D, "wt": wt, "st": st}


# ---------- Decimal exact ----------
def decimal_pi(prec):
    """Machin formula pi = 16 atan(1/5) - 4 atan(1/239) at Decimal prec."""
    old = getcontext().prec
    getcontext().prec = prec + 20
    def atan_inv(q):
        q = Decimal(q)
        x = Decimal(1) / q
        x2 = x * x
        term = x
        s = x
        k = 1
        eps = Decimal(10) ** (-(prec + 15))
        while True:
            term = -term * x2
            t = term / Decimal(2 * k + 1)
            s += t
            if abs(t) < eps:
                break
            k += 1
        return s
    pi = Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)
    getcontext().prec = old
    return +pi


def dec_constants(prec=100):
    old = getcontext().prec
    getcontext().prec = prec + 25
    pi = decimal_pi(prec + 30)
    x = pi / 7
    term = Decimal(1); c = Decimal(1); x2 = x * x; k = 0
    while True:
        k += 1
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        c += term
        if abs(term) < Decimal(10) ** (-(prec + 20)):
            break
    u = Decimal(1) / (Decimal(2) * c)
    ln1u = -(u.ln())
    getcontext().prec = old
    return pi, c, u, ln1u


def _phi_arg_float(c):
    out = []
    if c <= 1.0 / 7 or c >= 1.0:
        return out
    for m in range(2, 8):
        V = c - 1.0 / m
        if V < -1e-15:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            bb = 1.0 / m + math.sqrt(V * l / (k * m))
            aa = 1.0 / m - math.sqrt(V * k / (l * m))
            if aa < -1e-13 or bb <= 0.0:
                continue
            aa = max(aa, 0.0)
            H = 0.0
            if bb > 0.0:
                H -= k * bb * math.log(bb)
            if aa > 0.0:
                H -= l * aa * math.log(aa)
            out.append((H, m, k))
    return out


def _phi_dec_fast(C, ln7=None):
    if ln7 is None:
        ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        return ln7
    if C >= 1:
        return Decimal(0)
    cands = _phi_arg_float(float(C))
    if not cands:
        return -C.ln()
    minh = min(h for h, _, _ in cands)
    keep = [(m, k) for h, m, k in cands if h <= minh + 1e-10]
    best = None
    for m, k in keep:
        l = m - k
        V = C - Decimal(1) / m
        if V < 0:
            V = Decimal(0)
        bb = Decimal(1) / m + (V * l / (k * m)).sqrt()
        aa = Decimal(1) / m - (V * k / (l * m)).sqrt()
        if aa < 0:
            aa = Decimal(0)
        H = Decimal(0)
        if bb > 0:
            H -= k * bb * bb.ln()
        if aa > 0:
            H -= l * aa * aa.ln()
        if best is None or H < best:
            best = H
    return best if best is not None else -C.ln()


def trie_decimal_fast(D, wt=None, order=None, prec=100, want_levels=False):
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        if order is not None:
            D = D[:, order]
        N, n = D.shape
        if wt is None:
            wt = np.sum(D != 0, axis=1).astype(np.int64)
        wt = np.asarray(wt, dtype=np.int64)
        D = np.where(D == 6, -1, np.where(D == 1, 1, 0)).astype(np.int8)
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        cnt_w = np.bincount(wt, minlength=maxw + 1).tolist()
        Z = sum((upow[w] * cnt_w[w] for w in range(maxw + 1)), Decimal(0))
        Ea_num = sum((upow[w] * cnt_w[w] * w for w in range(maxw + 1)), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        cnum = sum((upow[2 * w] * cnt_w[w] for w in range(maxw + 1)), Decimal(0))
        Cfull = cnum / (Z * Z)
        H = Decimal(0)
        for w in range(maxw + 1):
            if cnt_w[w]:
                pw = upow[w] / Z
                H -= Decimal(cnt_w[w]) * pw * pw.ln()
        EP, EL, EC, EH, nodes_list = [], [], [], [], []
        ln7_dec = Decimal(7).ln()
        phi_cache = {}
        negln_cache = {}
        codes = np.zeros(N, dtype=np.int64)
        cat_all = D.astype(np.int64) + 1
        for lev in range(n):
            key = codes * 3 + cat_all[:, lev]
            uniq, inv = np.unique(key, return_inverse=True)
            n_nodes = len(uniq)
            nodes_list.append(n_nodes)
            parents = uniq // 3
            starts = np.r_[0, np.flatnonzero(parents[1:] != parents[:-1]) + 1]
            ends = np.r_[starts[1:], n_nodes]
            counts = ends - starts
            branch_g = np.flatnonzero(counts > 1)
            ep = Decimal(0); el = Decimal(0); ec = Decimal(0); eh = Decimal(0)
            mass_sum_branch = Decimal(0)
            if len(branch_g):
                ordr = np.argsort(inv, kind="stable")
                node_counts = np.bincount(inv, minlength=n_nodes)
                offs = np.zeros(n_nodes + 1, dtype=np.int64)
                np.cumsum(node_counts, out=offs[1:])
                rowmass = [upow[w] for w in wt[ordr].tolist()]
                for g in branch_g:
                    a = int(starts[g]); b = int(ends[g])
                    ms = []
                    for j in range(a, b):
                        lo = int(offs[j]); hi = int(offs[j + 1])
                        ms.append(sum(rowmass[lo:hi], Decimal(0)))
                    M = sum(ms, Decimal(0))
                    scale = M / Z
                    mass_sum_branch += scale
                    s2 = sum((m * m for m in ms), Decimal(0))
                    C = s2 / (M * M)
                    if C < Decimal(1) / 7:
                        C = Decimal(1) / 7
                    if C > 1:
                        C = Decimal(1)
                    ph = phi_cache.get(C)
                    if ph is None:
                        ph = _phi_dec_fast(C, ln7_dec)
                        phi_cache[C] = ph
                    nl = negln_cache.get(C)
                    if nl is None:
                        nl = -C.ln()
                        negln_cache[C] = nl
                    ep += scale * ph
                    el += scale * nl
                    ec += scale * C
                    for m in ms:
                        if m > 0:
                            r_ = m / M
                            eh -= (m / Z) * r_.ln()
            ec += (Decimal(1) - mass_sum_branch)
            EP.append(ep); EL.append(el); EC.append(ec); EH.append(eh)
            codes = inv
        EPsum = sum(EP, Decimal(0)); ELsum = sum(EL, Decimal(0))
        Rphi = EPsum - target
        R2 = ELsum - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {"prec": prec, "D_size": int(N), "n": int(n),
               "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
               "Z": Z, "Ea": Ea, "target": target, "H": H, "C_full": Cfull,
               "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
               "HminusL": H - target, "lnZ": Z.ln()}
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC, "EH": EH, "nodes": nodes_list}
        return out
    finally:
        getcontext().prec = old


def dec_to_str(x, digits=None):
    if digits is None:
        return format(x, "f")
    q = Decimal(10) ** (-digits)
    return format(x.quantize(q), "f")


def save_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=str)
    import os
    os.replace(tmp, path)


if __name__ == "__main__":
    t0 = time.time()
    rr = rref_mod7(K27)
    R, piv = rr
    print("rank", len(piv), "pivots", piv, "R==K27", np.array_equal(R, K27), "t", round(time.time()-t0, 3))
    t0 = time.time(); bad = hit_bad_pivots(R, piv); print("bad restricted", bad, "t", round(time.time()-t0, 3))
    t0 = time.time(); D, wt = buildD(R); print("D", len(D), "t", round(time.time()-t0, 3))
    t0 = time.time(); st = stats_fast(D, wt); print("stats", st, "t", round(time.time()-t0, 3))
