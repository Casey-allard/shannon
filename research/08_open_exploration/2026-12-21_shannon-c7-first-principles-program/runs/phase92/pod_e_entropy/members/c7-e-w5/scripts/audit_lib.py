#!/usr/bin/env python3
r"""c7-e-w5 Phase 86 independent PTC audit library (own implementation).

Objects (n15 D563 audit)
------------------------
K        : r x n matrix over F_7; C = rowspace(K) <= F_7^n.
hitting  : every nonzero c in F_7^r has some coordinate of cK mod 7 in {3,4}.
D        : { d in {-1,0,1}^n : K d^T = 0 mod 7 }  (zero word included).
p(d)     : u^{wt(d)} / Z,  u = 1/(2 cos(pi/7)),  Z = sum_{d in D} u^{wt(d)}.
Prefix trie at level i (i=1..n): for a parent prefix, child masses m_c sum to
parent mass M; C_i = sum_c (m_c/M)^2.  With E over parent mass:
    target = Ea * ln(1/u),  Ea = sum_d p(d) wt(d)
    Rphi   = sum_i E[phi(C_i)] - target
    R2     = sum_i E[-ln C_i] - target
    RJ     = sum_i (-ln E[C_i]) - target
    Rfull  = -ln(sum_d p(d)^2) - target
    H-L    = H(p) - target = ln Z   (identity)
phi(C) = min Shannon entropy over distributions on <= 7 atoms with collision
probability C (attained by a two-valued distribution); phi(C)=ln 7 for C<=1/7,
phi(1)=0.
"""
from __future__ import annotations

import hashlib
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)
INV7 = 1.0 / 7.0


# ===========================================================================
# F_7 linear algebra
# ===========================================================================
def rref_mod7(K):
    M = [[int(v) % P for v in row] for row in K]
    if not M:
        return [], []
    ncols = len(M[0])
    piv = []
    r = 0
    for c in range(ncols):
        pr = None
        for i in range(r, len(M)):
            if M[i][c]:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], 5, P)
        M[r] = [(v * inv) % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    out = [row for row in M[:r] if any(row)]
    return out, piv


def rank_mod7(K):
    return len(rref_mod7(K)[0])


# ===========================================================================
# Hitting: two independent implementations
# ===========================================================================
def hitting_brute(K, chunk=4096):
    """Enumeration A: base-7 coefficient digits, vectorized matmul."""
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(R[0]) if r else (len(K[0]) if K else 0)
    A = np.array(R, dtype=np.int64) if r else np.zeros((0, n), dtype=np.int64)
    total = P ** r
    bad_nz = 0
    bad_all = 0
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        dig = np.empty((end - start, r), dtype=np.int64)
        for j in range(r - 1, -1, -1):
            dig[:, j] = x % P
            x //= P
        V = (dig @ A) % P if r else np.zeros((end - start, n), dtype=np.int64)
        hit = np.any((V == 3) | (V == 4), axis=1)
        bad_all += int(np.sum(~hit))
        bad_nz += int(np.sum((~hit) & (idx != 0)))
    return {
        "rank": r, "n": n, "pivots": piv, "total_words": int(total),
        "nonzero_words": int(total - 1), "bad_nonzero": int(bad_nz),
        "bad_including_zero": int(bad_all), "hitting_ok": bad_nz == 0,
        "exhaustive": True, "method": "base7_digits_vectorized",
    }


def hitting_brute_odometer(K):
    """Enumeration B: pure-Python odometer over rows (independent of numpy).

    Generates every coefficient vector in F7^r in lexicographic order and
    accumulates codewords by incremental row addition; counts nonzero words
    with no coordinate in {3,4}.
    """
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(R[0]) if r else (len(K[0]) if K else 0)
    rows = [[int(v) % P for v in row] for row in R]
    total = P ** r
    bad_nz = 0
    bad_all = 0
    if r == 0:
        return {"rank": 0, "n": n, "pivots": piv, "total_words": 1,
                "nonzero_words": 0, "bad_nonzero": 0,
                "bad_including_zero": 1, "hitting_ok": True,
                "exhaustive": True, "method": "odometer_python"}
    # nested counter increments
    coef = [0] * r
    word = [0] * n
    for idx in range(total):
        # test current word
        hit = False
        for v in word:
            if v == 3 or v == 4:
                hit = True
                break
        if not hit:
            bad_all += 1
            if idx != 0:
                bad_nz += 1
        if idx + 1 == total:
            break
        # increment coef from last position
        j = r - 1
        while True:
            if coef[j] + 1 < P:
                coef[j] += 1
                rj = rows[j]
                for c in range(n):
                    word[c] = (word[c] + rj[c]) % P
                break
            coef[j] = 0
            rj = rows[j]
            for c in range(n):
                word[c] = (word[c] - (P - 1) * rj[c]) % P
            j -= 1
    return {
        "rank": r, "n": n, "pivots": piv, "total_words": int(total),
        "nonzero_words": int(total - 1), "bad_nonzero": int(bad_nz),
        "bad_including_zero": int(bad_all), "hitting_ok": bad_nz == 0,
        "exhaustive": True, "method": "odometer_python",
    }


# ===========================================================================
# D = K^perp intersect {-1,0,1}^n
# ===========================================================================
def box_vectors(n, dtype=np.int8):
    total = 3 ** n
    idx = np.arange(total, dtype=np.int64)
    out = np.empty((total, n), dtype=dtype)
    x = idx.copy()
    for j in range(n - 1, -1, -1):
        out[:, j] = (x % 3).astype(dtype) - 1
        x //= 3
    return out


def _base7_codes(S):
    codes = np.zeros(S.shape[0], dtype=np.int64)
    for j in range(S.shape[1]):
        codes = codes * P + S[:, j]
    return codes


def build_D_mitm(K, split_left=None):
    """Exact D via meet-in-the-middle syndrome matching on {-1,0,1}^n."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    nl = n // 2 if split_left is None else int(split_left)
    nr = n - nl
    assert 0 < nl < n
    DL = box_vectors(nl)
    DR = box_vectors(nr)
    sL = (DL.astype(np.int64) @ K[:, :nl].T) % P
    sR = (DR.astype(np.int64) @ K[:, nl:].T) % P
    cR = _base7_codes(sR)
    tL = _base7_codes((-sL) % P)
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


def build_D_direct(K, block=2_000_000):
    """Brute-force D over all 3^n box vectors (chunked), independent check."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    total = 3 ** n
    Kt = K.T.astype(np.int64)
    chunks = []
    for start in range(0, total, block):
        end = min(start + block, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        V = np.empty((end - start, n), dtype=np.int8)
        for j in range(n - 1, -1, -1):
            V[:, j] = (x % 3).astype(np.int8) - 1
            x //= 3
        syn = (V.astype(np.int64) @ Kt) % P
        mask = np.all(syn == 0, axis=1)
        if np.any(mask):
            chunks.append(V[mask].copy())
    if not chunks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(chunks)


def build_D_syndrome_dp(K):
    """Exact D via dynamic programming over coordinates with explicit rows.

    Independent of MITM: incremental dictionary mapping syndrome tuple ->
    list of partial {-1,0,1} vectors (coordinate order forward).
    """
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    # states: dict from base-7 syndrome code to list of tuples (as bytes)
    states = {0: [()]}  # code 0, empty tuple
    pows = [P ** (r - 1 - j) for j in range(r)]
    for col in range(n):
        kv = [int(K[i, col]) for i in range(r)]
        new = {}
        for scode, vecs in states.items():
            digits = []
            x = scode
            for j in range(r - 1, -1, -1):
                digits.append(x % P)
                x //= P
            digits = digits[::-1]
            for a in (-1, 0, 1):
                nd = [(digits[j] + a * kv[j]) % P for j in range(r)]
                ncode = 0
                for j in range(r):
                    ncode = ncode * P + nd[j]
                lst = new.get(ncode)
                if lst is None:
                    lst = []
                    new[ncode] = lst
                for t in vecs:
                    lst.append(t + (a,))
        states = new
        # prune huge? n=15 fine
    vecs = states.get(0, [])
    if not vecs:
        return np.zeros((0, n), dtype=np.int8)
    return np.array(vecs, dtype=np.int8)


def D_digest_lex(D):
    A = np.asarray(D, dtype=np.int8)
    if A.ndim != 2 or A.shape[0] == 0:
        v = A
    else:
        Ac = np.ascontiguousarray(A)
        vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
        order = np.argsort(vv, kind="stable")
        v = Ac[order]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def D_sets_equal(A, B):
    A = np.asarray(A, dtype=np.int8)
    B = np.asarray(B, dtype=np.int8)
    if A.shape != B.shape:
        return False
    if A.shape[0] == 0:
        return True

    def srt(X):
        Xc = np.ascontiguousarray(X)
        vv = Xc.view(np.dtype((np.void, Xc.dtype.itemsize * Xc.shape[1]))).ravel()
        return Xc[np.argsort(vv, kind="stable")]

    return bool(np.array_equal(srt(A), srt(B)))


def D_valid(K, D):
    D = np.asarray(D, dtype=np.int8)
    K = np.asarray(K, dtype=np.int64) % P
    syn = (D.astype(np.int64) @ K.T) % P
    syn_ok = bool(np.all(syn == 0))
    entries_ok = bool(np.all((D >= -1) & (D <= 1)))
    Ac = np.ascontiguousarray(D)
    uniq = True
    if len(Ac) > 1:
        vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
        s = np.sort(vv)
        uniq = bool(not np.any(s[1:] == s[:-1]))
    return {"syndrome_zero": syn_ok, "entries_in_box": entries_ok,
            "rows_unique": uniq, "all_valid": syn_ok and entries_ok and uniq}


def weight_hist(D):
    wt = (np.asarray(D, dtype=np.int8) != 0).sum(axis=1)
    keys, cnts = np.unique(wt, return_counts=True)
    return {int(k): int(c) for k, c in zip(keys, cnts)}


# ===========================================================================
# phi(C) in float64 and Decimal
# ===========================================================================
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


def phi_float_vec(C):
    """Vectorized float64 evaluator of the same two-valued phi(C) extremizer."""
    C = np.asarray(C, dtype=np.float64)
    out = np.full(C.shape, math.log(7.0), dtype=np.float64)
    mid = (C > INV7) & (C < 1.0)
    if np.any(mid):
        c = C[mid]
        best = np.full(c.shape, np.inf, dtype=np.float64)
        for m in range(2, 8):
            V = c - 1.0 / m
            okV = V >= -1e-15
            V = np.maximum(V, 0.0)
            for k in range(1, m):
                l = m - k
                bb = 1.0 / m + np.sqrt(V * l / (k * m))
                aa = 1.0 / m - np.sqrt(V * k / (l * m))
                ok = okV & (aa >= -1e-13) & (bb > 0.0)
                aac = np.maximum(aa, 0.0)
                H = np.zeros_like(c)
                bpos = bb > 0.0
                if np.any(bpos):
                    H[bpos] -= k * bb[bpos] * np.log(bb[bpos])
                apos = aac > 0.0
                if np.any(apos):
                    H[apos] -= l * aac[apos] * np.log(aac[apos])
                best = np.minimum(best, np.where(ok, H, np.inf))
        out[mid] = np.where(np.isfinite(best), best, -np.log(c))
    out[C >= 1.0] = 0.0
    return out


# ---- Decimal helpers ------------------------------------------------------
def _dec_pi(prec):
    old = getcontext().prec
    getcontext().prec = prec + 12

    def atan_inv(x):
        x = Decimal(x)
        x2 = x * x
        term = Decimal(1) / x
        total = term
        k = 1
        sign = -1
        eps = Decimal(10) ** (-(prec + 8))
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


def dec_constants(prec=80):
    if prec in _DEC_CACHE:
        return _DEC_CACHE[prec]
    old = getcontext().prec
    getcontext().prec = prec + 12
    pi = _dec_pi(prec + 12)
    x = pi / Decimal(7)
    x2 = x * x
    term = Decimal(1)
    total = Decimal(1)
    n = 0
    eps = Decimal(10) ** (-(prec + 8))
    while True:
        n += 1
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        total += term
        if abs(term) < eps:
            break
    cosv = total
    u = Decimal(1) / (2 * cosv)
    ln1u = (Decimal(1) / u).ln()
    getcontext().prec = old
    _DEC_CACHE[prec] = (pi, cosv, u, ln1u)
    return _DEC_CACHE[prec]


_PHI_DEC_CACHE = {}


def phi_dec(C):
    key = (str(C), getcontext().prec)
    hit = _PHI_DEC_CACHE.get(key)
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
    _PHI_DEC_CACHE[key] = best
    return best


# ===========================================================================
# sequential prefix-trie metrics from D
# ===========================================================================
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
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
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
        ph = phi_float_vec(C)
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
        "HminusL": H - target,
    }
    if want_levels:
        out["levels"] = {
            "EP": EP.tolist(), "EL": EL.tolist(), "EC": EC.tolist(),
            "EH": EH.tolist(), "nodes": nodes.tolist(),
        }
    return out


def trie_decimal(D, order=None, prec=70, want_levels=False):
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        if order is not None:
            D = D[:, order]
        N, n = D.shape
        wt = np.sum(D != 0, axis=1).astype(np.int64)
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        wts = wt.tolist()
        rows = [bytes(int(x) + 1 for x in D[i]) for i in range(N)]
        parent_mass = {0: sum(upow[w] for w in wts)}
        Z = parent_mass[0]
        Ea_num = sum((upow[w] * w for w in wts), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        EP = []
        EL = []
        EC = []
        EH = []
        nodes_list = []
        pcodes = [0] * N
        for lev in range(n):
            child = {}
            for i in range(N):
                c = pcodes[i] * 3 + rows[i][lev]
                pcodes[i] = c
                child[c] = child.get(c, Decimal(0)) + upow[wts[i]]
            bypar = {}
            for c, m in child.items():
                par = c // 3
                bypar.setdefault(par, []).append(m)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            eh = Decimal(0)
            for par, ms in bypar.items():
                M = parent_mass[par]
                pi_ = M / Z
                s2 = sum((m * m for m in ms), Decimal(0))
                C = s2 / (M * M)
                if C < Decimal(1) / 7:
                    C = Decimal(1) / 7
                if C > 1:
                    C = Decimal(1)
                ph = phi_dec(C)
                ep += pi_ * ph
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
        EPsum = sum(EP, Decimal(0))
        ELsum = sum(EL, Decimal(0))
        Rphi = EPsum - target
        R2 = ELsum - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        cnum = sum((upow[2 * w] for w in wts), Decimal(0))
        Cfull = cnum / (Z * Z)
        Rfull = -Cfull.ln() - target
        H = -sum(((upow[w] / Z) * ((upow[w] / Z).ln()) for w in wts), Decimal(0))
        out = {
            "prec": prec,
            "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
            "theta": Decimal(7) * cosv / (Decimal(1) + cosv),
            "D_size": N, "n": n,
            "Z": Z, "Ea": Ea, "target": target, "H": H,
            "C_full": Cfull,
            "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "HminusL": H - target, "lnZ": Z.ln(),
        }
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC, "EH": EH}
        return out
    finally:
        getcontext().prec = old


def dec_to_str(d):
    return format(d, "f")


def strip_private(rec):
    if isinstance(rec, dict):
        return {k: strip_private(v) for k, v in rec.items()
                if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(rec, list):
        return [strip_private(v) for v in rec]
    if isinstance(rec, Decimal):
        return dec_to_str(rec)
    if isinstance(rec, (np.integer,)):
        return int(rec)
    if isinstance(rec, (np.floating,)):
        return float(rec)
    if isinstance(rec, np.ndarray):
        return rec.tolist()
    return rec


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


# ===========================================================================
# Phase 86 pinned baseline: n12 D153 canonical RREF
# ===========================================================================
K12_D153 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]

# Claimed values in the Phase 86 brief (plus exact prior Decimal100 record
# values from Phase 79 w5 for the full-metric cross-check)
BASELINE_CLAIMS = {
    "n": 12, "rank": 4, "pivots": [0, 1, 2, 3],
    "D": 153, "bad": 0, "nonzero_words": 2400,
    "R_phi_float": 0.5590882802896152,
    "R_phi_decimal_prefix": "0.55908828028961520566307259018894090429271738215182274541628341144610136818243",
    "R2_float": 0.3340663669789653,
    "R_J_float": 0.2517945674526476,
    "R_full_float": -0.1444046802902039,
    "HminusL_float": 1.1761385414818088,
    "Ea_float": 4.029036883450888,
    "target_float": 2.372549157898807,
    "C_full_float": 0.10772813676838939,
    "Z_float": 3.2418318034649176,
}

BASELINE_PRIOR_DECIMAL100 = {
    "R_phi": "0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782636",
    "R2": "0.334066366978965084828095065346015914409521362274986382485806866764185022175850082056033869470732872",
    "R_J": "0.251794567452647570041634318103863894010816005524718623369635308453843059984943287188065528842495724",
    "R_full": "-0.144404680290203882185296097222076819700675965628619798787723684166541654657437971203722799822910470",
    "HminusL": "1.176138541481808764265256877485563951333885878176616429529778055116336692560423889390074074130206879",
    "Ea": "4.029036883450887633830705052672430147220808873052307695151609878574340701658878755493587868512116756",
    "target": "2.372549157898806814555366787367824610071129318417654109270127978386558540363224091384023038987329352",
    "Z": "3.241831803464917607854822594353183732350978658331827305980591552789345934227889396310879558476419087",
    "C_full": "0.1077281367683893904074248906132270682783713125827829011153645588547604890886242047806947557966359891",
}

# Propagation reference constants (from brief)
N33_BASELINE_RPHI = 1.5059860904577344
N33_BASELINE_RPHI_DEC = (
    "1.5059860904577344141471524940455882911851170689301027727379036351985637737033313208868827464"
)
N21_RPHI_RECORD = 0.9468978101681209
N21_RPHI_DEC_PREFIX = "0.9468978101681192084840799038566473868923996867782800273216"
N21_D7721_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]

# ===========================================================================
# Phase 88 pinned baseline: new n9 D41 record RREF (Phase 87 new best,
# key 4d73b4b942934bd8; from PHASE88_BRIEF)
# ===========================================================================
K9_D41 = [
    [1, 0, 0, 5, 5, 4, 4, 0, 4],
    [0, 1, 0, 0, 0, 2, 0, 0, 3],
    [0, 0, 1, 0, 4, 4, 0, 5, 2],
]

BASELINE9_CLAIMS = {
    "n": 9, "rank": 3, "pivots": [0, 1, 2], "D": 41, "bad": 0,
    "nonzero_words": 342,
    # Phase 87 audited float64 values (re-derived in 01_audit_baseline.py)
    "R_phi_float": 0.42702612995651834,
    "R2_float": 0.24943751747963328,
    "R_J_float": 0.19909195389280154,
    "R_full_float": -0.026879713024961394,
    "HminusL_float": 0.8821039061113567,
    # Phase 87 audited Decimal180 values
    "R_phi_decimal180": "0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655020",
    "R2_decimal180": "0.24943751747963279123352791723932010299031457454552303726587728225327796526434253698609930133946964589384588503641001843416168392657717397629691459516921893302717019207116507012683",
    "R_J_decimal180": "0.19909195389280017798569595582518695292652912287802267370122805782275315184928994477986567221579215030979933416589125203649711371431594222330495545315392585764944086257924703176067",
    "R_full_decimal180": "-0.02687971302496185319842343999339333455810265783814974459537217025257118875112264105927298976352973201757626812753379636491797003486578912046840505193550541906393753290700215069408",
    "HminusL_decimal180": "0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944182",
    "D_weight_hist": {0: 1, 3: 2, 4: 4, 5: 4, 6: 6, 7: 14, 8: 8, 9: 2},
    "D_digest_lex": "2977a1aed73c3e789b6c806eb54ac9f13a8a68971d016f81204fc417e0168c55",
}

# n15 D563 record rows (Phase 85 pinned baseline) for n30 reference audit.
K15_D563 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]

# Phase 88 current n30 record = n21 D7721 (+) Phase-87 new n9 D41
# (Rphi = Rphi(n21) + Rphi(n9_new), verified in 03_audit_propagation.py).
N30_RECORD_FLOAT = 1.3739239401246374
N30_RECORD_DEC = (
    "1.37392394012463736499567552421208563648867188797191336012699232796926183582315919089089981866830496096307829659160994561164255728384122427229016520933190128299559564862922157860774"
)

# Historical records retained for provenance only.
N9_OLD_BASELINE_ROWS = [
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
N9_OLD_BASELINE_RPHI_DEC = (
    "0.42968279114913003946283157836310825381169401308805910881193561952196450116921909311204907314756670808405975112964250728043823769984410911103198251419865384319704202185522522315278"
)
N30_OLD_RECORD_N15SQ_DEC = (
    "1.374969912101972638782747962297746921391588197063639487425773986052489468869285469220524117391033169825312664841392568467282289947769234242506706844803381611836"
)

# ===========================================================================
# Phase 89 pinned baseline: n9 D47 order-optimized K_ORDER record
# (key da55594246baa296; from PHASE89_BRIEF / PHASE88_SYNTHESIS).
# ===========================================================================
K9_D47_PHASE89 = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
# K_ID identity-order representative (columns in order [0,2,1,3,4,5,6,7,8]).
K9_D47_ID = [
    [1, 0, 4, 5, 0, 6, 1, 6, 4],
    [0, 1, 0, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
ORDER_ID_TO_ORDER = [0, 2, 1, 3, 4, 5, 6, 7, 8]

BASELINE9_CLAIMS = {
    "n": 9, "rank": 3, "pivots": [0, 2, 4], "D": 47, "bad": 0,
    "nonzero_words": 342,
    "R_phi_float": 0.41896528721671156,
    "R2_float": 0.14275656579235196,
    "R_J_float": 0.08720945371309718,
    "R_full_float": -0.12452324283567706,
    "HminusL_float": 0.882103906111358,
    "R_phi_decimal180": "0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907177",
    "R2_decimal180": "0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850625",
    "R_J_decimal180": "0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615407",
    "R_full_decimal180": "-0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362255",
    "HminusL_decimal180": "0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944181",
    "D_weight_hist": {0: 1, 3: 2, 4: 2, 5: 4, 6: 10, 7: 18, 8: 10},
    "D_digest_lex": "e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc",
}

# Phase 89 current n30 record = n21 D7721 (+) Phase-88 order-optimized n9 D47.
N30_RECORD_FLOAT = 1.3658630973848302
N30_RECORD_DEC = (
    "1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931"
)
# n21 D7721 factor previous n30 record (= n21 (+) phase88 baseline D41 Rphi 0.427026...)
N30_PRIOR_RECORD_DEC = (
    "1.37392394012463736499567552421208563648867188797191336012699232796926183582315919089089981866830496096307829659160994561164255728384122427229016520933190128299559564862922157860774"
)
N30_PRIOR_RECORD_FLOAT = 1.3739239401246374

# ===========================================================================
# Phase 90: n9 D47 K_ORDER unchanged; additive n30, n48, n51 records.
# n48 = n21 D7721 (+) n18 D2069 (+) n9 ; n51 = n21^2 (+) n9.
# ===========================================================================
# n18 D2069 factor rows used by Phase-89 w2 n48 lift (rank 6, piv [0,1,2,3,5,9]).
K18_D2069_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
N48_RECORD_PREFIX = "2.1860118010448583527"
# Brief prints n51 R_phi rounded to 19 decimals (2.3127609075529493954...);
# exact prefix is ...3953 7...; keep the exact truncation prefix here.
N51_RECORD_PREFIX = "2.3127609075529493953"
N51_RECORD_BRIEF_ROUNDED = "2.3127609075529493954"
# Decimal prefixes pinned in the Phase-90 brief / Phase-89 audited factors.
N21_RPHI_FULL_PREFIX = (
    "0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387"
)
N18_RPHI_PREFIX = "0.82014870366"

# Phase-90 baseline n9 record is unchanged from Phase 89; alias for scripts.
K9_D47_PHASE90 = K9_D47_PHASE89


# ===========================================================================
# Phase 92 additions: independent nullspace enumeration of D
# ===========================================================================
def build_D_nullspace_enum(K, chunk=100_000):
    """Independent exact D over {-1,0,1}^n by nullspace enumeration.

    For RREF R with pivot columns piv and free columns F, each free-coordinate
    assignment f in {-1,0,1}^|F| uniquely determines the pivot values mod 7:
        x_P = -R[:, F] f  (mod 7).
    A box vector exists iff every pivot residue is 0, 1 or 6 (= +-1 mod 7).
    Enumerates all 3^|F| free assignments in chunks.
    """
    K = np.asarray(K, dtype=np.int64) % P
    Rl, piv = rref_mod7(K)
    R = np.asarray(Rl, dtype=np.int64) % P
    r, n = R.shape
    free = [c for c in range(n) if c not in piv]
    nf = len(free)
    Rf = R[:, free]
    total = 3 ** nf
    out_chunks = []
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        Fm = np.empty((end - start, nf), dtype=np.int64)
        for j in range(nf - 1, -1, -1):
            Fm[:, j] = x % 3 - 1
            x //= 3
        pv = (-(Fm @ Rf.T)) % P
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if np.any(ok):
            m = int(ok.sum())
            V = np.zeros((m, n), dtype=np.int8)
            Fok = Fm[ok]
            V[:, free] = Fok.astype(np.int8)
            pvok = pv[ok]
            V[:, piv] = (pvok - 7 * (pvok >= 4)).astype(np.int8)
            out_chunks.append(V)
    if not out_chunks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(out_chunks)
