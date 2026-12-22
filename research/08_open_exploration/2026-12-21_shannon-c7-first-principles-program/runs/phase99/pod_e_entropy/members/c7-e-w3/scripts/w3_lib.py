#!/usr/bin/env python3
"""p99-w3 self-contained helpers: high-precision constants, Decimal trie R_phi,
exact Q(u) polynomial evaluation for the n21 coset statistics.

No imports from shared lib94/95/96.  Only numpy + stdlib decimal.
"""
from __future__ import annotations
from decimal import Decimal, getcontext
from pathlib import Path
import math
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

K21 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0],
], dtype=np.int64) % 7
TSTAR = np.array([0,0,3,0,0,6,0], dtype=np.int64)

def encode7(V):
    V = np.asarray(V, dtype=np.int64) % 7
    out = np.zeros(V.shape[0], dtype=np.int64); mul = 1
    for j in range(V.shape[1]):
        out += V[:, j] * mul; mul *= 7
    return out

COSET_CODES = {c: int(encode7(((c*TSTAR) % 7)[None,:])[0]) for c in range(7)}

def ternary(k):
    arr = np.empty((3**k, k), dtype=np.int8)
    x = np.arange(3**k, dtype=np.int64)
    for j in range(k):
        arr[:, j] = (x % 3).astype(np.int8) - 1
        x //= 3
    return arr

def _add_code(a, b, r=7):
    a = np.array(a, dtype=np.int64, copy=True); b = np.array(b, dtype=np.int64, copy=True)
    out = np.zeros_like(a); mul = 1
    for _ in range(r):
        out += ((a % 7 + b % 7) % 7) * mul; a //= 7; b //= 7; mul *= 7
    return out

def _neg_code(a, r=7):
    a = np.array(a, dtype=np.int64, copy=True)
    out = np.zeros_like(a); mul = 1
    for _ in range(r):
        out += ((7 - (a % 7)) % 7) * mul; a //= 7; mul *= 7
    return out

def coset_rows(c, K=K21, m=10):
    """Independent MITM enumeration of D(t)={x in {-1,0,1}^n : K x = c*t* mod 7}.
    Returns rows (int8, n cols) and weights. Re-enumerates each call (~0.05s)."""
    n = K.shape[1]
    code = COSET_CODES[c]
    L = ternary(m); R = ternary(n-m)
    wL = (L != 0).sum(1).astype(np.int16); wR = (R != 0).sum(1).astype(np.int16)
    kL = encode7((L.astype(np.int64) @ K[:, :m].T) % 7)
    kR = encode7((R.astype(np.int64) @ K[:, m:].T) % 7)
    ordR = np.argsort(kR, kind='stable'); skR = kR[ordR]
    need = _add_code(np.full(kL.shape, code, dtype=np.int64), _neg_code(kL))
    lo = np.searchsorted(skR, need, 'left'); hi = np.searchsorted(skR, need, 'right')
    cnt = (hi - lo).astype(np.int64); total = int(cnt.sum())
    repL = np.repeat(np.arange(len(kL), dtype=np.int64), cnt)
    cum = np.cumsum(cnt) - cnt
    within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
    idxR = np.repeat(lo, cnt) + within
    rowsR = ordR[idxR]
    D = np.empty((total, n), dtype=np.int8)
    D[:, :m] = L[repL]; D[:, m:] = R[rowsR]
    wt = (wL[repL].astype(np.int32) + wR[rowsR].astype(np.int32)).astype(np.int16)
    return D, wt

# ---------------------------------------------------------------- Decimal constants
def dec_pi(prec):
    getcontext().prec = prec + 20
    def atan_inv(n):
        x = Decimal(1) / Decimal(n); x2 = x * x; term = x; s = x; k = 1
        eps = Decimal(10) ** (-(prec + 12))
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < eps: break
            s += add; k += 1
        return s
    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)

def dec_cos(x, prec):
    getcontext().prec = prec + 20
    term = Decimal(1); s = term; k = 1
    eps = Decimal(10) ** (-(prec + 12))
    while True:
        term = -term * x * x / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < eps: break
        s += term; k += 1
    return s

def dec_consts(prec=120):
    getcontext().prec = prec + 20
    pi = dec_pi(prec + 10)
    cos7 = dec_cos(pi / Decimal(7), prec + 10)
    u = Decimal(1) / (Decimal(2) * cos7)
    ln1u = (Decimal(1) / u).ln()
    ln7 = Decimal(7).ln()
    return dict(pi=pi, u=u, ln1u=ln1u, ln7=ln7)

# ---------------------------------------------------------------- Decimal trie R_phi
def _phi(C, ln7, eps):
    """min entropy of distribution with collision prob C on <=7 symbols."""
    if C <= Decimal(1) / Decimal(7) + eps:
        return ln7
    if C >= Decimal(1) - eps:
        return Decimal(0)
    m = 7
    for mm in (2, 3, 4, 5, 6, 7):
        if C >= Decimal(1) / Decimal(mm) - eps:
            m = mm
            break
    V = Decimal(m) * C - Decimal(1)
    if V < 0: V = Decimal(0)
    d = (V / Decimal(m - 1)).sqrt()
    a = (Decimal(1) - Decimal(m - 1) * d) / Decimal(m)
    if a < 0: a = Decimal(0)
    b = a + d
    if b > 1: b = Decimal(1)
    ent = Decimal(0)
    if b > 0: ent -= Decimal(m - 1) * b * b.ln()
    if a > 0: ent -= a * a.ln()
    return ent

def rphi_dec(D, wt, u, ln1u, ln7, prec=120, tol=Decimal('1e-80')):
    """Exact-precision triple-DP R_phi for rows D (ternary) with weights u^wt.
    Mirrors the audited stats_D functional independently in Decimal."""
    D = np.asarray(D)
    wt = np.asarray(wt, dtype=np.int64)
    m, n = D.shape
    wts = [u ** int(x) for x in wt.tolist()]
    Z = sum(wts, Decimal(0))
    W = [x / Z for x in wts]
    Ea = sum((W[i] * Decimal(int(wt[i])) for i in range(m)), Decimal(0))
    target = Ea * ln1u
    rows = D.tolist()
    # prefix tree via dictionaries: node id -> list of row indices; use trie nodes as dict
    # at each level group current prefixes by next value
    # Build codes incrementally using dictionaries keyed by tuple? use integer codes base3.
    codes = []
    for r in rows:
        c = 0
        for v in r:
            c = c * 3 + (v + 1)
        codes.append(c)
    rw = W
    EP = Decimal(0)
    # sort by code once; prefixes are contiguous at each level
    order = sorted(range(m), key=lambda i: codes[i])
    codes_s = [codes[i] for i in order]
    rw_s = [rw[i] for i in order]
    div = [3 ** (n - 1 - lev) for lev in range(n)]
    for lev in range(n):
        dv = div[lev]
        # group by code//dv = parent prefix, and within by child = code//dv (which is prefix including coordinate lev)
        starts = []
        last = None
        for i, c in enumerate(codes_s):
            p = c // dv
            if p != last:
                starts.append(i); last = p
        mp_total = Decimal(0)
        # parent groups: consecutive children sharing parent = p//3
        i = 0
        Nst = len(starts)
        while i < Nst:
            s0 = starts[i]
            parent = (codes_s[s0] // dv) // 3
            # collect all children with same parent
            j = i + 1
            while j < Nst and (((codes_s[starts[j]] // dv) // 3) == parent):
                j += 1
            # children i..j-1
            masses = []
            for k in range(i, j):
                e = starts[k + 1] if k + 1 < Nst else m
                sm = sum(rw_s[starts[k]:e], Decimal(0))
                masses.append(sm)
            mp = sum(masses, Decimal(0))
            C = sum(((x / mp) * (x / mp) for x in masses), Decimal(0))
            if C < Decimal(1) / Decimal(7): C = Decimal(1) / Decimal(7)
            if C > 1: C = Decimal(1)
            EP += mp * _phi(C, ln7, tol)
            i = j
    return EP - target, Z, Ea, target

# ---------------------------------------------------------------- Q(u) evaluation from integer counts
def poly_eval_weights(w, u):
    """sum_w w[w] u^w with integer w."""
    out = Decimal(0); up = Decimal(1)
    for x in w:
        if x: out += Decimal(int(x)) * up
        up *= u
    return out
