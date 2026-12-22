#!/usr/bin/env python3
"""n24lib.py -- Phase82 c7-e-w1 exact n24 rank8 evaluator.

Fast exact hitting check via pivot-coordinate restriction:
  for K in RREF with pivots, any bad coefficient vector c (cK avoids {3,4}
  everywhere) must have c_piv in A^8, A={0,1,2,5,6}; enumerate A^r only.
Full signed-kernel D via float32-BLAS meet-in-the-middle split 12+12.
Order-sensitive prefix-trie stats (float64 fast, Decimal high precision).
Decimal fast trie adapted from Phase81 c7-e-w5 audit_fast_p81.py (peer reuse).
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

# brief canonical n24 record: K21 (phase81 canonical) blockdiag line(1,2,3)
K24_BASE = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3],
]
K21_BASE = [row[:21] for row in K24_BASE[:7]]
K24 = np.array(K24_BASE, dtype=np.int64)
P8 = (7 ** np.arange(8, dtype=np.int64))

# ---------- RREF ----------
def rref_mod7(K):
    """Return (R,pivots) or None if rank<rows. Rows = K.shape[0]; rank==rows."""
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


# ---------- exact hitting ----------
_A_CACHE = {}
def _A_table(r):
    if r not in _A_CACHE:
        A = np.array(list(itertools.product([0, 1, 2, 5, 6], repeat=r)), dtype=np.int8)
        _A_CACHE[r] = A.astype(np.float32)
    return _A_CACHE[r]


def hit_bad_pivots(R, piv):
    """Exact nonzero bad-coefficient count for R rank=rows in RREF with pivots.
    A nonzero c is bad iff cK has no coordinate in {3,4}. On pivot columns
    cK = c directly, so c (restricted to pivot slots) must lie in A^r.
    """
    R = np.asarray(R, dtype=np.int64) % 7
    r, n = R.shape
    piv = list(piv)
    free = [j for j in range(n) if j not in set(piv)]
    Af = _A_table(r)
    if not free:
        return 5 ** r - 1
    Kf = R[:, free].astype(np.float32)
    bad = 0
    CH = 400000
    for st in range(0, len(Af), CH):
        V = np.rint(Af[st:st + CH] @ Kf).astype(np.int16) % 7
        ok = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.count_nonzero(~ok))
    # c=0 is contained in A^r and is always no-hit; exclude it
    return bad - 1


def hit_bad_fast(K):
    rr = rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    return hit_bad_pivots(R, piv)


_CO_FULL = None
def hit_bad_direct(K, chunk=200000):
    """Independent direct enumeration of all 7^r - 1 nonzero coefficient rows."""
    global _CO_FULL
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


def hit_tables(K, chunk=200000):
    """Direct full enumeration: return bad count and E[j] (coeff vectors with
    exactly one hit at column j) as int8 arrays A_j and cj values."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    total = 7 ** r - 1
    Kf = K.astype(np.float32)
    pw = np.array([7 ** i for i in range(r)], dtype=np.int64)
    bad = 0
    Acols = [[] for _ in range(n)]
    cjcols = [[] for _ in range(n)]
    for st in range(1, total + 1, chunk):
        en = min(st + chunk, total + 1)
        idx = np.arange(st, en, dtype=np.int64)
        co32 = np.empty((en - st, r), dtype=np.float32)
        for j in range(r):
            co32[:, j] = (idx // pw[j]) % 7
        V = np.rint(co32 @ Kf).astype(np.int16) % 7
        forb = (V == 3) | (V == 4)
        tf = forb.sum(axis=1)
        bad += int(np.count_nonzero(tf == 0))
        idx1 = np.flatnonzero(tf == 1)
        for j in range(n):
            sel = idx1[forb[idx1, j]]
            if len(sel):
                Acols[j].append(co32[sel].astype(np.int8))
                cjcols[j].append(V[sel, j].astype(np.int8))
    out = []
    for j in range(n):
        if Acols[j]:
            A = np.vstack(Acols[j]).astype(np.int64)
            cj = np.concatenate(cjcols[j]).astype(np.int64)
        else:
            A = np.zeros((0, r), dtype=np.int64)
            cj = np.zeros(0, dtype=np.int64)
        out.append({"A": A, "cj": cj})
    return int(bad), out


# ---------- feasible single-column replacement structure (dimension r) ----------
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


def feasible_column_structure(Ej, dim=8):
    """For E[j]={A,cj} near-bad rows: solutions v in F_7^dim with
    a.v in {0, bval(a)} for all rows (bval=1 if cj==3 else 6).
    Returns basis data and list Y of r-vectors; all solutions are
    v = v0(y)+free(dim-r) giving |Y|*7^(dim-r) vectors.
    """
    A = np.asarray(Ej["A"], dtype=np.int64) % 7
    cj = np.asarray(Ej["cj"], dtype=np.int64)
    m = len(A)
    if m == 0:
        return {"r": 0, "Y": [np.zeros(0, dtype=np.int64)], "free": list(range(dim)),
                "R": np.zeros((0, dim), dtype=np.int64), "pb": (), "inv": np.zeros((0, 0), dtype=np.int64),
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
    # each row of A = C_row @ B  (since B rows are basis)
    bval = np.where(cj == 3, 1, 6).astype(np.int64)
    Y = []
    for mask in range(1 << r):
        y = np.zeros(r, dtype=np.int64)
        for t in range(r):
            if (mask >> t) & 1:
                y[t] = bval[sel[t]]
        vals = (C @ y) % 7
        ok = np.all((vals == 0) | (vals == bval))
        if ok and not any(np.array_equal(y, yy) for yy in Y):
            Y.append(y)
    free = [k for k in range(dim) if k not in pb]
    return {"r": r, "Y": Y, "free": free, "R": R, "pb": pb, "inv": inv,
            "bval": bval, "total": len(Y) * (7 ** (dim - r))}


def enum_feasible_columns(st, dim=8):
    """Yield all v in F7^dim satisfying the feasible-column constraints."""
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


def sample_feasible_column(st, rng, dim=8):
    """Uniform-ish random feasible v from structure (valid y + random free)."""
    y = st["Y"][int(rng.integers(len(st["Y"])))]
    free = st["free"]
    pb = st["pb"]
    R = st["R"]
    inv = st["inv"]
    v = np.zeros(dim, dtype=np.int64)
    for c in free:
        v[c] = int(rng.integers(7))
    yv = (inv @ y) % 7
    if free:
        v[list(pb)] = (yv - (R[:, free] @ v[free])) % 7
    else:
        v[list(pb)] = yv % 7
    return v


# ---------- signed-kernel D MITM ----------
D12 = np.array(list(itertools.product([0, 1, 6], repeat=12)), dtype=np.int8)
D12F = D12.astype(np.float32)
W12 = np.sum(D12 != 0, axis=1).astype(np.int8)
D11 = np.array(list(itertools.product([0, 1, 6], repeat=11)), dtype=np.int8)
D11F = D11.astype(np.float32)
W11 = np.sum(D11 != 0, axis=1).astype(np.int8)
D13 = None  # lazy


def buildD_split(K, left=D12, leftF=D12F, wl=W12, right=D12, rightF=D12F, wr=W12, nL=12, nR=12):
    """MITM signed kernel; returns (D int8 [m,24], wt int64 [m])."""
    K = np.asarray(K, dtype=np.int64) % 7
    KL = K[:, :nL].T.astype(np.float32)
    KR = K[:, nL:].T.astype(np.float32)
    pw = (7 ** np.arange(K.shape[0], dtype=np.int64))
    sL = np.rint(leftF @ KL).astype(np.int16) % 7
    sR = np.rint(rightF @ KR).astype(np.int16) % 7
    cL = sL.astype(np.int64) @ pw
    cR = ((7 - sR.astype(np.int64)) % 7) @ pw
    oL = np.argsort(cL, kind="stable")
    csL = cL[oL]
    uL, stL, cntL = np.unique(csL, return_index=True, return_counts=True)
    pos = np.searchsorted(uL, cR)
    posc = np.minimum(pos, len(uL) - 1)
    valid = (pos < len(uL)) & (uL[posc] == cR)
    idxR = np.flatnonzero(valid)
    if len(idxR) == 0:
        return np.zeros((0, 24), dtype=np.int8), np.zeros(0, dtype=np.int64)
    mult = cntL[posc[idxR]].astype(np.int64)
    starts = stL[posc[idxR]]
    total = int(mult.sum())
    offs = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(mult) - mult, mult)
    li = np.repeat(starts, mult) + offs
    ri = np.repeat(idxR, mult)
    DL = left[oL[li]]
    DR = right[ri]
    D = np.concatenate([DL, DR], axis=1)
    wt = wl[oL[li]].astype(np.int64) + wr[ri].astype(np.int64)
    return D, wt


_SPLIT_CACHE = {}
def _tables(m):
    if m not in _SPLIT_CACHE:
        A = np.array(list(itertools.product([0, 1, 6], repeat=m)), dtype=np.int8)
        _SPLIT_CACHE[m] = (A, A.astype(np.float32), np.sum(A != 0, axis=1).astype(np.int8))
    return _SPLIT_CACHE[m]

def buildD_n(K):
    """Generic n-column MITM split n//2 + (n-n//2); for n21 uses 10+11."""
    K = np.asarray(K, dtype=np.int64) % 7
    n = K.shape[1]
    if n == 24:
        return buildD_split(K)
    nL = n // 2
    nR = n - nL
    l, lf, lw = _tables(nL)
    r, rf, rw = _tables(nR)
    # buildD_split hardcodes 24 output concat but works for any nL/nR
    return buildD_split(K, left=l, leftF=lf, wl=lw, right=r, rightF=rf, wr=rw, nL=nL, nR=nR)

def buildD(K):
    return buildD_split(K)


def buildD_13_11(K):
    global D13
    if D13 is None:
        D13 = np.array(list(itertools.product([0, 1, 6], repeat=13)), dtype=np.int8)
    return buildD_split(K, left=D13, leftF=D13.astype(np.float32), wl=np.sum(D13 != 0, axis=1).astype(np.int8),
                        right=D11, rightF=D11F, wr=W11, nL=13, nR=11)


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


def stats_fast(D, wt, n=24, want_levels=False):
    """Safe contiguous-remap prefix trie stats (no int64 base-7 overflow)."""
    D = np.asarray(D)
    wt = np.asarray(wt, np.int64)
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
           "R_full": Rfull, "R_J": float(-np.sum(np.log(EC) - 0.0) - target),
           "R2": float(np.sum(Eneg) - target), "R_phi": float(np.sum(Ephi) - target),
           "Z": float(w.sum())}
    # R_J = -sum ln(EC) - target
    out["R_J"] = float(-np.sum(np.log(EC)) - target)
    if want_levels:
        out["EC"] = EC.tolist(); out["Eneg"] = Eneg.tolist(); out["Ephi"] = Ephi.tolist()
    return out


def eval_D(D, wt, n=24):
    return stats_fast(D, wt, n)


def evalK(K, require_hit=True, full_hit=False):
    """Full evaluate K: RREF(rank8), hitting check, D MITM, stats.
    Returns (rec, info) or (None, reason)."""
    rr = rref_mod7(K)
    if rr is None:
        return None, {"reason": "rank<8"}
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
    st = stats_fast(D, wt, n=R.shape[1])
    rec = {"K": R.tolist(), "pivots": list(piv), "D": int(len(D)),
           "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"],
           "R_full": st["R_full"], "E_a": st["E_a"], "target": st["target"],
           "C_full": st["C_full"], "Z": st["Z"], "hit_bad": 0}
    return rec, {"Dmat": D, "wt": wt, "st": st}


# ---------- Decimal exact (fast trie) ----------
_PI_STR = ("3.14159265358979323846264338327950288419716939937510"
           "58209749445923078164062862089986280348253421170679")


def dec_constants(prec=100):
    old = getcontext().prec
    getcontext().prec = prec + 25
    pi = Decimal(_PI_STR[:prec + 35]) if len(_PI_STR) >= prec + 35 else Decimal(_PI_STR)
    # extend pi by Machin formula if more digits requested (not needed here)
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


def _phi_dec_fast(C):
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
    """High-precision Decimal prefix-trie; adapted from Phase81 c7-e-w5."""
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
        # trie keys need signed digits {-1,0,1} so D+1 is radix-3 {0,1,2}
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
                    ph = _phi_dec_fast(C)
                    ep += scale * ph
                    el += scale * (-C.ln())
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
