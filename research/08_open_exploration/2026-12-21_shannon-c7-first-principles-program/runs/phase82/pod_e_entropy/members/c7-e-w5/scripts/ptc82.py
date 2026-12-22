#!/usr/bin/env python3
"""c7-e-w5 Phase 82 independent PTC audit library.

Fresh implementation for Phase 82 (no w1/w2/w3 search code; no import of
audit_lib).  Objects:

K        : r x n matrix over F_7; C = rowspace(K).
hitting  : every nonzero coefficient word c in F_7^r yields a row cK with
           some coordinate in {3,4} (mod 7).
D        : { d in {-1,0,1}^n : K d^T = 0 mod 7 } (zero word included).
u        : 1/(2 cos(pi/7)),  Z = sum_{d in D} u^wt(d), p(d)=u^wt(d)/Z.
Prefix trie (level i = coordinate i): for a parent prefix with child masses m_c
and parent mass M, C = sum_c (m_c/M)^2,
  phi(C) = min Shannon entropy over distributions on <=7 atoms with collision C
           (ln 7 for C<=1/7, 0 at C=1; attained by two-valued distribution)
  Ea = sum_d p(d) wt(d), target = Ea * ln(1/u)
  Rphi  = sum_i E[phi(C_i)] - target
  R2    = sum_i E[-ln C_i] - target
  RJ    = sum_i (-ln E[C_i]) - target
  Rfull = -ln( sum_d p(d)^2 ) - target
  H-L   = H(p) - target = ln Z
"""
from __future__ import annotations

import hashlib
import math
import time
from decimal import Decimal, getcontext

import numpy as np

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)
INV7 = 1.0 / 7.0


# ---------------------------------------------------------------------------
# F_7 linear algebra
# ---------------------------------------------------------------------------
def rref7(rows):
    """Return (canonical RREF rows, pivot columns) of rowspace over F_7."""
    M = [[int(v) % P for v in row] for row in rows]
    if not M:
        return [], []
    ncols = len(M[0])
    piv = []
    r = 0
    for c in range(ncols):
        pr = None
        for i in range(r, len(M)):
            if int(M[i][c]) % P:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(int(M[r][c]) % P, P - 2, P)
        M[r] = [(int(v) * inv) % P for v in M[r]]
        for i in range(len(M)):
            if i != r and int(M[i][c]) % P:
                fac = int(M[i][c]) % P
                M[i] = [(int(M[i][j]) - fac * int(M[r][j])) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank7(rows):
    return len(rref7(rows)[0])


def blockdiag(mats):
    ncols = sum(len(m[0]) for m in mats)
    out = []
    off = 0
    for m in mats:
        for row in m:
            nr = [0] * ncols
            for j, v in enumerate(row):
                nr[off + j] = int(v) % P
            out.append(nr)
        off += len(m[0])
    return out


# ---------------------------------------------------------------------------
# Hitting test: exhaustive over all 7^r coefficient words
# ---------------------------------------------------------------------------
def hitting_exhaustive(K, chunk=300_000):
    R, piv = rref7(K)
    r = len(R)
    n = len(R[0]) if r else 0
    A = np.array(R, dtype=np.int64)
    total = P ** r
    bad_nz = 0
    bad_all = 0
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        m = end - start
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        dig = np.empty((m, r), dtype=np.int64)
        for j in range(r - 1, -1, -1):
            dig[:, j] = x % P
            x //= P
        V = (dig @ A) % P
        hit = np.any((V == 3) | (V == 4), axis=1)
        bad_all += int(np.sum(~hit))
        bad_nz += int(np.sum((~hit) & (idx != 0)))
    return {
        "rank": r, "n": n, "pivots": piv, "total_words": int(total),
        "nonzero_words": int(total - 1), "bad_nonzero": int(bad_nz),
        "bad_including_zero": int(bad_all), "hitting_ok": bad_nz == 0,
        "exhaustive": True,
    }


# ---------------------------------------------------------------------------
# D = ker(K) cap {-1,0,1}^n  (MITM, nullspace enumeration)
# ---------------------------------------------------------------------------
def ternary_vectors(m):
    total = 3 ** m
    idx = np.arange(total, dtype=np.int64)
    out = np.empty((total, m), dtype=np.int8)
    x = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = (x % 3).astype(np.int8) - 1
        x //= 3
    return out


def _b7(C):
    code = np.zeros(C.shape[0], dtype=np.int64)
    for j in range(C.shape[1]):
        code = code * P + C[:, j]
    return code


def D_mitm(K, split):
    """Exact D via meet in the middle: left split coordinates in left half."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    nl = int(split)
    nr = n - nl
    assert 0 < nl < n
    DL = ternary_vectors(nl)
    DR = ternary_vectors(nr)
    sL = (DL.astype(np.int64) @ K[:, :nl].T) % P
    sR = (DR.astype(np.int64) @ K[:, nl:].T) % P
    cR = _b7(sR)
    tL = _b7((-sL) % P)
    order = np.argsort(cR, kind="stable")
    cRs = cR[order]
    lo = np.searchsorted(cRs, tL, side="left")
    hi = np.searchsorted(cRs, tL, side="right")
    cnt = hi - lo
    tot = int(cnt.sum())
    D = np.empty((tot, n), dtype=np.int8)
    q = 0
    for i in np.nonzero(cnt)[0]:
        js = order[lo[i]:hi[i]]
        m = len(js)
        D[q:q + m, :nl] = DL[i]
        D[q:q + m, nl:] = DR[js]
        q += m
    return D


def D_nullspace(K, chunk=250_000):
    """Exact D by enumerating all free-coordinate box assignments."""
    R, piv = rref7(K)
    R = np.asarray(R, dtype=np.int64) % P
    r, n = R.shape
    free = [c for c in range(n) if c not in piv]
    nf = len(free)
    Rf = R[:, free].astype(np.int16)
    total = 3 ** nf
    chunks = []
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        m = end - start
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        F = np.empty((m, nf), dtype=np.int16)
        for j in range(nf - 1, -1, -1):
            F[:, j] = (x % 3).astype(np.int16) - 1
            x //= 3
        pv = (-(F @ Rf.T)) % P
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if np.any(ok):
            mok = int(ok.sum())
            V = np.zeros((mok, n), dtype=np.int8)
            V[:, free] = F[ok].astype(np.int8)
            pvok = pv[ok]
            V[:, piv] = np.where(pvok == 6, -1, pvok).astype(np.int8)
            chunks.append(V)
    if not chunks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(chunks)


def D_valid(K, D):
    D = np.asarray(D, dtype=np.int8)
    K = np.asarray(K, dtype=np.int64) % P
    syn = (D.astype(np.int64) @ K.T) % P
    syn_ok = bool(np.all(syn == 0)) if len(D) else True
    entries_ok = bool(np.all((D >= -1) & (D <= 1))) if len(D) else True
    A = lex_sorted(D)
    uniq = bool(len(A) == 0 or not np.any(np.all(A[1:] == A[:-1], axis=1)))
    return {"syndrome_zero": syn_ok, "entries_in_box": entries_ok,
            "rows_unique": uniq, "all_valid": syn_ok and entries_ok and uniq}


def lex_sorted(D):
    A = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    if A.ndim != 2 or A.shape[0] == 0:
        return A
    v = A.view(np.dtype((np.void, A.dtype.itemsize * A.shape[1]))).ravel()
    order = np.argsort(v, kind="stable")
    return A[order]


def D_digest_lex(D):
    A = lex_sorted(D)
    h = hashlib.sha256()
    h.update(A.tobytes())
    h.update(str(A.shape).encode())
    return h.hexdigest()


def D_sets_equal_lex(A, B):
    A = np.asarray(A, dtype=np.int8)
    B = np.asarray(B, dtype=np.int8)
    if A.shape != B.shape:
        return False
    return bool(np.array_equal(lex_sorted(A), lex_sorted(B)))


def weight_hist(D):
    wt = (np.asarray(D, dtype=np.int8) != 0).sum(axis=1)
    keys, cnts = np.unique(wt, return_counts=True)
    return {int(k): int(c) for k, c in zip(keys, cnts)}


# ---------------------------------------------------------------------------
# phi and float trie
# ---------------------------------------------------------------------------
def phi_float(C):
    c = float(C)
    if c <= INV7:
        return math.log(7.0)
    if c >= 1.0:
        return 0.0
    best = float("inf")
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
            if H < best:
                best = H
    if best == float("inf"):
        best = -math.log(c)
    return best


def trie_float(D, order=None, want_levels=False):
    D = np.asarray(D, dtype=np.int8)
    if order is not None:
        D = D[:, order]
    N, n = D.shape
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Cfull = float(np.dot(p, p))
    gidx = np.zeros(N, dtype=np.int64)
    mass = np.array([1.0], dtype=np.float64)
    EP = np.zeros(n)
    EL = np.zeros(n)
    EC = np.zeros(n)
    EH = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    for lev in range(n):
        cat = D[:, lev].astype(np.int64) + 1
        key = gidx * 3 + cat
        uniq, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent = (uniq // 3).astype(np.int64)
        mp = mass[parent]
        ratio = mc / mp
        Cp = np.bincount(parent, weights=ratio * ratio, minlength=len(mass)).astype(np.float64)
        C = np.clip(Cp, 1.0 / 7.0, 1.0)
        ph = np.array([phi_float(x) for x in C], dtype=np.float64)
        EP[lev] = float(np.sum(mass * ph))
        EL[lev] = float(np.sum(mass * (-np.log(C))))
        EC[lev] = float(np.sum(mass * C))
        EH[lev] = float(np.sum(mc * (-np.log(np.maximum(ratio, 1e-300)))))
        nodes[lev] = len(uniq)
        gidx = inv.astype(np.int64)
        mass = mc
    R2 = float(EL.sum() - target)
    Rphi = float(EP.sum() - target)
    RJ = float(np.sum(-np.log(EC)) - target)
    Rfull = float(-math.log(Cfull) - target)
    out = {
        "D_size": int(N), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "H": H, "C_full": Cfull, "lnZ": math.log(Z),
        "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
        "HminusL": H - target, "sum_EH_vs_H": float(EH.sum() - H),
    }
    if want_levels:
        out["levels"] = {"EP": EP.tolist(), "EL": EL.tolist(), "EC": EC.tolist(),
                         "EH": EH.tolist(), "nodes": nodes.tolist()}
    return out


# ---------------------------------------------------------------------------
# Decimal constants and trie
# ---------------------------------------------------------------------------
def _dec_pi(prec):
    old = getcontext().prec
    getcontext().prec = prec + 14

    def atan_inv(x):
        x = Decimal(x)
        x2 = x * x
        term = Decimal(1) / x
        total = term
        k = 1
        sign = -1
        eps = Decimal(10) ** (-(prec + 10))
        while True:
            term = term / x2
            k += 2
            add = term / k
            if abs(add) < eps:
                break
            total += sign * add
            sign = -sign
        return total

    pi = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec = old
    return pi


_DEC_CACHE = {}


def dec_constants(prec):
    """(pi, cos(pi/7), u, ln1u, theta) at Decimal precision prec."""
    if prec in _DEC_CACHE:
        return _DEC_CACHE[prec]
    old = getcontext().prec
    getcontext().prec = prec + 14
    pi = _dec_pi(prec + 14)
    x = pi / Decimal(7)
    x2 = x * x
    term = Decimal(1)
    total = Decimal(1)
    n = 0
    eps = Decimal(10) ** (-(prec + 10))
    while True:
        n += 1
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        total += term
        if abs(term) < eps:
            break
    cosv = total
    u = Decimal(1) / (2 * cosv)
    ln1u = (Decimal(1) / u).ln()
    theta = Decimal(7) * cosv / (Decimal(1) + cosv)
    getcontext().prec = old
    _DEC_CACHE[prec] = (pi, cosv, u, ln1u, theta)
    return _DEC_CACHE[prec]


_PHI_CACHE = {}


def phi_dec(C):
    """phi(C) at current Decimal precision (C is Decimal)."""
    key = (C, getcontext().prec)
    hit = _PHI_CACHE.get(key)
    if hit is not None:
        return hit
    prec = getcontext().prec
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        return ln7
    if C >= 1:
        return Decimal(0)
    best = None
    for m in range(2, 8):
        V = C - Decimal(1) / m
        if V < -Decimal(10) ** (-(prec - 4)):
            continue
        if V < 0:
            V = Decimal(0)
        for k in range(1, m):
            l = m - k
            bb = Decimal(1) / m + (V * l / (k * m)).sqrt()
            aa = Decimal(1) / m - (V * k / (l * m)).sqrt()
            if aa < -Decimal(10) ** (-(prec - 6)) or bb <= 0:
                continue
            if aa < 0:
                aa = Decimal(0)
            H = Decimal(0)
            if bb > 0:
                H -= k * bb * bb.ln()
            if aa > 0:
                H -= l * aa * aa.ln()
            if best is None or H < best:
                best = H
    if best is None:
        best = -C.ln()
    _PHI_CACHE[key] = best
    return best


def trie_decimal(D, order=None, prec=100, want_levels=False):
    """Exact high-precision Decimal prefix-trie metrics from D.

    Masses are propagated as Decimal sums of u^wt at the active precision.
    """
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u, theta = dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        if order is not None:
            D = D[:, order]
        N, n = D.shape
        wt = np.sum(D != 0, axis=1).astype(np.int64)
        wts = wt.tolist()
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        rows = [bytes(int(x) + 1 for x in D[i]) for i in range(N)]
        hist = weight_hist(D)
        Z = sum((Decimal(cnt) * upow[w] for w, cnt in hist.items()), Decimal(0))
        Ea_num = sum((Decimal(cnt) * w * upow[w] for w, cnt in hist.items()), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        cnum = sum((Decimal(cnt) * upow[2 * w] for w, cnt in hist.items()), Decimal(0))
        Cfull = cnum / (Z * Z)
        H = Decimal(0)
        for w, cnt in hist.items():
            pw = upow[w] / Z
            H -= Decimal(cnt) * pw * pw.ln()
        Rfull = -Cfull.ln() - target
        lnZ = Z.ln()
        HminusL = H - target

        parent_mass = {0: Z}
        pcodes = [0] * N
        EP = []
        EL = []
        EC = []
        EH = []
        nodes_list = []
        invZ = Decimal(1) / Z
        for lev in range(n):
            child = {}
            for i in range(N):
                c = pcodes[i] * 3 + rows[i][lev]
                pcodes[i] = c
                child[c] = child.get(c, Decimal(0)) + upow[wts[i]]
            bypar = {}
            for c, m in child.items():
                bypar.setdefault(c // 3, []).append(m)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            eh = Decimal(0)
            for par, ms in bypar.items():
                M = parent_mass[par]
                pi_ = M * invZ
                if len(ms) == 1:
                    # single child: C=1, phi=0, -ln C=0, EH=0
                    ec += pi_
                    continue
                s2 = Decimal(0)
                for m in ms:
                    s2 += m * m
                C = s2 / (M * M)
                if C < Decimal(1) / 7:
                    C = Decimal(1) / 7
                if C > 1:
                    C = Decimal(1)
                ep += pi_ * phi_dec(C)
                el += pi_ * (-C.ln())
                ec += pi_ * C
                for m in ms:
                    r_ = m / M
                    eh -= pi_ * r_ * r_.ln()
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            EH.append(eh)
            nodes_list.append(len(child))
            parent_mass = child
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        out = {
            "prec": prec, "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
            "theta": theta, "D_size": int(N), "n": int(n),
            "Z": Z, "Ea": Ea, "target": target, "H": H, "C_full": Cfull,
            "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "HminusL": HminusL, "lnZ": lnZ,
        }
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC, "EH": EH,
                             "nodes": nodes_list}
        return out
    finally:
        getcontext().prec = old


def dstr(x):
    if isinstance(x, Decimal):
        return format(x, "f")
    return x


DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full", "H",
            "HminusL", "lnZ"]


def dec_stats_str(td):
    return {k: dstr(td[k]) for k in DEC_KEYS}


def strip_private(rec):
    if isinstance(rec, dict):
        return {k: strip_private(v) for k, v in rec.items()
                if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(rec, list):
        return [strip_private(v) for v in rec]
    if isinstance(rec, Decimal):
        return dstr(rec)
    return rec
