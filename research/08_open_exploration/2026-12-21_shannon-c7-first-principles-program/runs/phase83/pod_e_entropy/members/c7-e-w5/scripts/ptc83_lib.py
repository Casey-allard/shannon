#!/usr/bin/env python3
r"""c7-e-w5 independent PTC audit library (own implementation; Phase 67 -> 70).

Objects
-------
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
import itertools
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
    """Return (r x n RREF rows, pivot columns) of span(rows) over F_7."""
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


def hitting_brute(K, chunk=250_000):
    """Exhaustively test hitting over every nonzero word of rowspace(K)."""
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
        "rank": r,
        "n": n,
        "pivots": piv,
        "total_words": int(total),
        "nonzero_words": int(total - 1),
        "bad_nonzero": int(bad_nz),
        "bad_including_zero": int(bad_all),
        "hitting_ok": bad_nz == 0,
        "exhaustive": True,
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
    """Exact D via meet-in-the-middle syndrome matching on {-1,0,1}^n.

    split_left: number of coordinates in the left half (default n//2).
    """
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


def build_D_direct(K, block=400_000):
    """Brute-force D over all 3^n vectors in {-1,0,1}^n (n<=15 feasible)."""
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


def cartesian_D(D1, D2):
    D1 = np.asarray(D1, dtype=np.int8)
    D2 = np.asarray(D2, dtype=np.int8)
    n1, n2 = D1.shape[1], D2.shape[1]
    out = np.empty((len(D1) * len(D2), n1 + n2), dtype=np.int8)
    out[:, :n1] = np.repeat(D1, len(D2), axis=0)
    out[:, n1:] = np.tile(D2, (len(D1), 1))
    return out


def D_digest(D):
    a = np.sort(np.asarray(D, dtype=np.int8), axis=0)
    h = hashlib.sha256()
    h.update(a.tobytes())
    h.update(str(a.shape).encode())
    return h.hexdigest()


def D_sets_equal(A, B):
    A = np.asarray(A, dtype=np.int8)
    B = np.asarray(B, dtype=np.int8)
    if A.shape != B.shape:
        return False
    return bool(np.array_equal(np.sort(A, axis=0), np.sort(B, axis=0)))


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
    """(pi, cos(pi/7), u, ln1u) as Decimals at given precision."""
    if prec in _DEC_CACHE:
        return _DEC_CACHE[prec]
    old = getcontext().prec
    getcontext().prec = prec + 12
    pi = _dec_pi(prec + 12)
    x = pi / Decimal(7)
    # cos(x) Taylor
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
    """phi(C) at current Decimal context precision; C is Decimal."""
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
# sequential prefix trie metrics from D (float64 and Decimal)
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
    # incremental prefix codes, base 3 with digit d+1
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
        "HminusL": H - target,
    }
    if want_levels:
        out["levels"] = {
            "EP": EP.tolist(), "EL": EL.tolist(), "EC": EC.tolist(),
            "EH": EH.tolist(), "nodes": nodes.tolist(),
        }
    return out


def trie_decimal(D, order=None, prec=70, want_levels=False):
    """High-precision Decimal trie metrics using exact weight-count masses."""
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
        for _ in range(maxw):
            upow.append(upow[-1] * u)
        # codes for prefixes: incremental base-3 integer
        codes = [0] * N
        # node_mass[level][code] = Decimal sum of p-mass numerators (u^wt)
        # At level i, nodes are prefixes of length i, code is base-3 integer.
        # We store for each code the counts per weight, so masses are exact
        # polynomials in u; and accumulate child masses from parent rows.
        wts = wt.tolist()
        rows = [bytes(int(x) + 1 for x in D[i]) for i in range(N)]
        parent_mass = {0: sum(upow[w] for w in wts)}  # prefix length 0
        Z = parent_mass[0]
        Ea_num = sum((upow[w] * w for w in wts), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        # p(d) as weights/Z: work with unnormalised masses (ratio invariant)
        EP = []
        EL = []
        EC = []
        EH = []
        nodes_list = []
        # per-row prefix codes
        pcodes = [0] * N
        for lev in range(n):
            child = {}
            for i in range(N):
                c = pcodes[i] * 3 + rows[i][lev]
                pcodes[i] = c
                child[c] = child.get(c, Decimal(0)) + upow[wts[i]]
            # group children by parent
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
                # H(child|parent) = -sum_c (m_c/M) ln(m_c/M), weighted by pi_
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
        # C_full = sum_d u^{2 wt} / Z^2
        cnum = sum((upow[2 * w] for w in wts if 2 * w < len(upow)), Decimal(0))
        # upow only built to maxw; extend if needed
        if 2 * maxw >= len(upow):
            while len(upow) <= 2 * maxw:
                upow.append(upow[-1] * u)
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


# ===========================================================================
# one-stop matrix audit
# ===========================================================================
def audit_matrix(K, label="", do_hitting=True, want_levels=False):
    Kmod = [[int(v) % P for v in row] for row in K]
    R, piv = rref_mod7(Kmod)
    n = len(Kmod[0])
    rec = {
        "label": label, "n": n, "K_input": Kmod,
        "rank": len(R), "pivots": piv, "K_rref": R,
    }
    if do_hitting:
        rec["hitting"] = hitting_brute(R)
    D = build_D_mitm(R)
    rec["D_mitm_size"] = int(len(D))
    rec["D_digest"] = D_digest(D)
    rec["stats"] = trie_float(D, want_levels=want_levels)
    rec["_D"] = D
    return rec


def strip_private(rec):
    if isinstance(rec, dict):
        return {k: strip_private(v) for k, v in rec.items()
                if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(rec, list):
        return [strip_private(v) for v in rec]
    if isinstance(rec, Decimal):
        return dec_to_str(rec)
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


# ---------------------------------------------------------------------------
# Phase 70 audit inputs (pinned verbatim from PHASE70_BRIEF)
# ---------------------------------------------------------------------------
# n18 final D2069 from Phase 69 w2 (canonical RREF, pivots [0,1,2,3,5,9]).
K18_D2069 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
LINE3 = [[1, 2, 3]]
K6MIN = [
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
]

# Brief-stated claims for factors and products (float64 renders).
FACTOR_CLAIMS = {
    "n18_D2069": {
        "n": 18, "rank": 6, "pivots": [0, 1, 2, 3, 5, 9], "D": 2069,
        "bad": 0, "nonzero_words": 117648,
        "R_phi": 0.8201487036600299,
        "R_phi_decimal70": "0.820148703660028165857767889573380878146407734779547047446448609530270",
        "R2": 0.5210083565049737, "R_J": 0.3715502260715797,
        "R_full": -0.3661345472349429, "HminusL": 1.764207812222712,
        "Ea": 6.359843424194515, "target": 3.7450739710074648,
        "Z": 5.836946568352741, "C_full": 0.03408358381113028,
    },
    "line_123": {
        "n": 3, "rank": 1, "pivots": [0], "D": 3, "nonzero_words": 6,
        "R_phi": 0.1524906629536505, "R2": 0.08125121108865302,
        "R_J": 0.08125121108865302, "R_full": 0.08125121108865302,
        "HminusL": 0.2940346353704522, "Z": 1.341830377654359,
    },
    "K6min": {
        "n": 6, "rank": 2, "pivots": [0, 1], "D": 11, "nonzero_words": 48,
        "R_phi": 0.29684740434135826, "R2": 0.17195478994956326,
        "R_J": 0.14589101945006488, "R_full": 0.04817111107854677,
        "HminusL": 0.5880692707409045, "Z": 1.8005087623960396,
    },
}

PRODUCT_CLAIMS = {
    "n21": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 5, 9, 18],
        "D": 6207, "bad": 0, "nonzero_words": 823542,
        "R_phi": 0.9726393666136804, "R2": 0.6022595675936267,
        "R_J": 0.4528014371602317, "R_full": -0.2848833361462899,
        "HminusL": 2.058242447593164,
    },
    "n24": {
        "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 5, 9, 18, 19],
        "D": 22759, "bad": 0, "nonzero_words": 5764800,
        "R_phi": 1.1169961080013882, "R2": 0.692963146454537,
        "R_J": 0.5174412455216446, "R_full": -0.3179634361563961,
        "HminusL": 2.3522770829636165,
    },
}

# Brief-quoted incumbents used only for the record comparison.
INCUMBENT_BRIEF = {
    "n21": {"R_phi": 0.9843323603923544, "construction": "n15_D563 oplus K6min (D6193, rank7)",
             "improvement_claimed": 0.0116929937787},
    "n24": {"R_phi": 1.1171677472001766, "construction": "n15_D563 oplus n9C1 (D23083, rank8)",
             "improvement_claimed": 0.0001716391988},
}
N9_BEST = 0.429682791149131


# ===========================================================================
# Phase 70 additions: true lexicographic row canonicalisation / digests
# (the Phase 69 D_digest/D_sets_equal used np.sort(axis=0), which sorts each
# column independently; the helpers below sort whole rows lexicographically).
# ===========================================================================
def row_sorted(D):
    A = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    if A.ndim != 2 or A.shape[0] == 0:
        return A
    v = A.view(np.dtype((np.void, A.dtype.itemsize * A.shape[1]))).ravel()
    order = np.argsort(v, kind="stable")
    return A[order]


def D_digest_lex(D):
    A = row_sorted(D)
    h = hashlib.sha256()
    h.update(A.tobytes())
    h.update(str(A.shape).encode())
    return h.hexdigest()


def D_sets_equal_lex(A, B):
    A = np.asarray(A, dtype=np.int8)
    B = np.asarray(B, dtype=np.int8)
    if A.shape != B.shape:
        return False
    return bool(np.array_equal(row_sorted(A), row_sorted(B)))


def D_valid(K, D):
    """Verify every row of D is in {-1,0,1}^n, in ker(K mod 7), and unique."""
    D = np.asarray(D, dtype=np.int8)
    K = np.asarray(K, dtype=np.int64) % P
    syn = (D.astype(np.int64) @ K.T) % P
    syn_ok = bool(np.all(syn == 0))
    entries_ok = bool(np.all((D >= -1) & (D <= 1)))
    A = row_sorted(D)
    uniq = bool(len(A) == 0 or not np.any(np.all(A[1:] == A[:-1], axis=1)))
    return {"syndrome_zero": syn_ok, "entries_in_box": entries_ok,
            "rows_unique": uniq, "all_valid": syn_ok and entries_ok and uniq}


def weight_hist(D):
    wt = (np.asarray(D, dtype=np.int8) != 0).sum(axis=1)
    keys, cnts = np.unique(wt, return_counts=True)
    return {int(k): int(c) for k, c in zip(keys, cnts)}


# ---------------------------------------------------------------------------
# Phase 72 inputs (baseline n21 / n24; PHASE72_BRIEF-pinned float claims)
# ---------------------------------------------------------------------------
K21_BASELINE = blockdiag([K18_D2069, LINE3])
K24_BASELINE = blockdiag([K18_D2069, K6MIN])

# Decimal70 reference strings recomputed independently in Phase 70 (same codes,
# same definitions) and float64 renders quoted from the PHASE72 brief.
PHASE72_BASELINE_CLAIMS = {
    "n21": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 5, 9, 18],
        "D": 6207, "bad": 0, "nonzero_words": 823542,
        "R_phi": 0.9726393666136968, "R2": 0.6022595675936300,
        "R_J": 0.4528014371602049, "R_full": -0.2848833361462852,
        "HminusL": 2.0582424475931655, "Ea": 7.1240913873057004,
        "target": 4.1951110180131739, "Z": 7.8321922181610724,
        "C_full": 0.0200359387223896,
        "R_phi_decimal70": "0.972639366613678489891888070566104040046654228573860533380319220145284",
        "R2_decimal70": "0.602259567593624873056207582478115411071384964887474165478092817839151",
        "R_J_decimal70": "0.452801437160229240846580921144384995760173104738643165296772212775064",
        "R_full_decimal70": "-0.284883336146291788626280169379802754860416113044931386272216832932647",
        "HminusL_decimal70": "2.058242447593165337464199535599736914834300286809078751677111596453965",
        "Z_decimal70": "7.832192218161070491736747279212101511871199076299168244956467855477274",
        "Ea_decimal70": "7.124091387305715147630922920511632249519334016390432454900598123834722",
        "target_decimal70": "4.195111018013183370664707268883296365721328509806431638959510352824930",
        "C_full_decimal70": "0.02003593872238952272655440609267481064234854480382935613934273561475037",
    },
    "n24": {
        "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 5, 9, 18, 19],
        "D": 22759, "bad": 0, "nonzero_words": 5764800,
        "R_phi": 1.1169961080014525, "R2": 0.6929631464546269,
        "R_J": 0.5174412455217761, "R_full": -0.3179634361563171,
        "HminusL": 2.3522770829636181, "Ea": 8.1302349818002639,
        "target": 4.7875913568376651, "Z": 10.5094734419566045,
        "C_full": 0.0114515759524865,
        "R_phi_decimal70": "1.116996108001386189917092215440440510720954257263294736839726795025941",
        "R2_decimal70": "0.692963146454534953992042759910214126804420939015882541122186682819878",
        "R_J_decimal70": "0.517441245521640401207222608616413869179175172938725870595268896249546",
        "R_full_decimal70": "-0.317963436156398116525530176110721667281780109611305434229560551326566",
        "HminusL_decimal70": "2.352277082963617528530513754971127902667771756353232859059556110235010",
        "Z_decimal70": "10.50947344195660018305304136868768907535843460067737604376126445834566",
        "Ea_decimal70": "8.130234981800392962332145696782028998844391649559822415054904669476732",
        "target_decimal70": "4.787591356837742190506420941124331591773515611406215307036299420190044",
        "C_full_decimal70": "0.01145157595248657615037154499143929385431844443729577865280608006805613",
    },
}


def weight_hist_dp_dense(K, verbose=False):
    """Exact weight histogram of D = {d in {-1,0,1}^n : K d^T = 0 mod 7}
    by dense dynamic programming over the syndrome group F_7^r.

    Independent algorithm from MITM: dp[w][s] = number of box vectors of
    weight w with syndrome s.  Counts are exact integers stored in float64
    (max total 3^24 < 2^53).  In-place descending weight update.
    """
    import time as _time
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    G = P ** r
    pw = np.array([P ** i for i in range(r)], dtype=np.int64)
    codes = np.arange(G, dtype=np.int64)
    digits = np.empty((r, G), dtype=np.int8)
    x = codes.copy()
    for i in range(r):
        digits[i] = (x % P).astype(np.int8)
        x //= P
    dp = np.zeros((n + 1, G), dtype=np.float64)
    dp[0, 0] = 1.0
    t0 = _time.time()
    for j in range(n):
        col = K[:, j].astype(np.int64)
        # For fixed output syndrome s, source syndromes are s - col (d=+1)
        # and s + col (d=-1).  Build their base-7 codes vectorised.
        dd = (digits.astype(np.int64) - col[:, None]) % P
        cminus = dd.T @ pw
        dd = (digits.astype(np.int64) + col[:, None]) % P
        cplus = dd.T @ pw
        wmax = min(j + 1, n)
        for w in range(wmax, 0, -1):
            dp[w] += dp[w - 1][cminus] + dp[w - 1][cplus]
        if verbose and (j + 1) % 4 == 0:
            print(f"      DP column {j+1}/{n} elapsed {_time.time()-t0:.2f}s", flush=True)
    counts = dp[:, 0]
    hist = {}
    for w in range(n + 1):
        val = float(counts[w])
        if val > 0:
            ival = int(round(val))
            assert abs(val - ival) < 1e-6, (w, val)
            hist[w] = ival
    return hist


# ===========================================================================
# Phase 73 inputs: new n21 D7317 baseline (late Phase72 w1, audited Pod V)
# ===========================================================================
K21_D7317 = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]

# PHASE73_BRIEF-pinned claims for the n21 D7317 baseline.  Brief prints:
#   Rphi `.9694505041325705–.9694505041328538`, R2 `.610968499084`,
#   RJ `.448792456566`, Rfull `-.419082599290`, Ea 7.405797397545,
#   target 4.360997153262, Cfull `.019411015709757`, Z 7.832192218161074.
# Also the Phase72 w1 candidate validation float64 renders (12-digit checks).
PHASE73_BASELINE_CLAIMS = {
    "n21_D7317": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 8, 12],
        "D": 7317, "bad": 0, "nonzero_words": 823542,
        "R_phi_lower": 0.9694505041325705,
        "R_phi_upper": 0.9694505041328538,
        "R_phi_w1": 0.9694505041325705,
        "R2_brief": 0.610968499084,
        "R2_w1": 0.6109684990837678,
        "R_J_brief": 0.448792456566,
        "R_J_w1": 0.44879245656571154,
        "R_full_brief": -0.419082599290,
        "R_full_w1": -0.41908259929044833,
        "Ea_brief": 7.405797397545,
        "Ea_w1": 7.405797397545261,
        "target_brief": 4.360997153262,
        "target_w1": 4.360997153261568,
        "C_full_brief": 0.019411015709757,
        "C_full_w1": 0.01941101570975692,
        "Z_brief": 7.832192218161074,
        "Z_w1": 7.832192218161074,
    }
}

# Prior Phase72 n21 baseline (for improvement comparison).
OLD_N21_R_PHI_FLOAT = 0.972639366613679
OLD_N21_R_PHI_DEC70 = "0.972639366613678489891888070566104040046654228573860533380319220145284"


def build_D_nullspace_enum(K, chunk=100_000):
    """Independent exact D over {-1,0,1}^n by nullspace enumeration.

    For RREF R with pivot columns P and free columns F, each free-coordinate
    assignment f in {-1,0,1}^|F| uniquely determines the pivot values mod 7:
        x_P = -R[:, F] f  (mod 7).
    A box vector exists for that f iff every pivot residue is 0, 1 or 6
    (= +-1 mod 7).  Enumerates all 3^|F| free assignments in chunks.
    """
    K = np.asarray(K, dtype=np.int64) % P
    R, piv = rref_mod7(K)
    R = np.asarray(R, dtype=np.int64) % P
    r, n = R.shape
    free = [c for c in range(n) if c not in piv]
    nf = len(free)
    Rf = R[:, free]                       # r x nf
    total = 3 ** nf
    out_chunks = []
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        F = np.empty((end - start, nf), dtype=np.int64)
        for j in range(nf - 1, -1, -1):
            F[:, j] = x % 3 - 1
            x //= 3
        pv = (-(F @ Rf.T)) % P             # m x r pivot values mod 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if np.any(ok):
            m = int(ok.sum())
            V = np.zeros((m, n), dtype=np.int8)
            Fok = F[ok]
            V[:, free] = Fok.astype(np.int8)
            pvok = pv[ok]
            V[:, piv] = (pvok - 7 * (pvok >= 4)).astype(np.int8)
            out_chunks.append(V)
    if not out_chunks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(out_chunks)

# Phase73 n21 baseline reference strings (from 01_audit_baseline.py, Dec70).
PHASE73_BASELINE_INFO = {
    "n21": {
        "K": K21_D7317,
        "R_phi": 0.9694505041325705,
        "R_phi_decimal70": "0.969450504132569365983096215693777508963289393326413803514678032092362",
        "R2_decimal70": "0.610968499083767203078104455065716654542623080765226625270470733703365",
        "D": 7317,
    }
}

# ===========================================================================
# Phase 74 inputs: current n21 ordered record (D7317, canonical RREF identity
# rows as pinned verbatim in PHASE74_BRIEF.md).
# ===========================================================================
K21_D7317_ORDERED = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]

# Phase73 ordered permutation of the original D7317 baseline: coordinate i of
# the new code is column perm[i] of the old code.
ORDERED_PERM = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]

# PHASE74_BRIEF-pinned Decimal70 strings for the current n21 ordered record.
PHASE74_BASELINE_CLAIMS = {
    "n21_ordered_D7317": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 5, 8, 12],
        "D": 7317, "bad": 0, "nonzero_words": 823542,
        "R_phi_decimal70": "0.967705039632149813510109386390231523125301096277345190896381269081021",
        "R2_decimal70": "0.611049131682853015043795257962750200898850731194912689903766371445300",
        "R_J_decimal70": "0.448789893720646983246346178048316280979755686768929408052016937124842",
        "R_full_decimal70": "-0.419082599290450171642647637737714910408120834064333623340635187083381",
        "R_phi_brief_low": 0.9677050396321487,
        "R_phi_brief_high": 0.9677050396324391,
        "R2_brief_low": 0.61104913168284,
        "R2_brief_high": 0.61104913168327,
        "R_J_brief_low": 0.44878989371868,
        "R_J_brief_high": 0.44878989372074,
        "R_full_brief": -0.41908259929045017,
        "Ea_brief": 7.405797397545264,
        "target_brief": 4.36099715326157,
        "C_full_brief": 0.01941101570975693,
        "Z_brief": 7.832192218161072,
    }
}

PHASE74_BASELINE_INFO = {
    "n21_ordered_D7317": {
        "K": K21_D7317_ORDERED,
        "R_phi": 0.9677050396321487,
        "R_phi_decimal70": "0.967705039632149813510109386390231523125301096277345190896381269081021",
        "R2_decimal70": "0.611049131682853015043795257962750200898850731194912689903766371445300",
        "D": 7317,
    }
}


# ===========================================================================
# Phase 76 inputs: current n21 D7633 record (canonical RREF, rank 7, pivots
# [0,1,2,3,4,5,13], pinned verbatim in PHASE76_BRIEF.md; independently audited
# in Phase 74 as witness 6badb91edf54ee9d).
# ===========================================================================
K21_D7633 = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
]

# PHASE76_BRIEF-pinned claims for the current n21 D7633 record.  The brief
# prints R_phi at Decimal70 and the remaining metrics as float64 renderings;
# the exact Decimal70 strings below are from my own Phase-74 independent audit
# of the identical matrix (witness 6badb91edf54ee9d) and are re-derived here.
PHASE76_BASELINE_CLAIMS = {
    "n21_D7633": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13],
        "D": 7633, "bad": 0, "nonzero_words": 823542,
        "R_phi_decimal70": "0.960679731741804039641112140823818700841429684718438040180020447470052",
        "R2_decimal70": "0.619839300116530914625225895026310399491834704606592080650891575723037",
        "R_J_decimal70": "0.436234254541010287314636003548777005794297743677654063981290767097744",
        "R_full_decimal70": "-0.494143490134384035591327990878578611209298636785359522033832416097700",
        "R_phi_float_brief": 0.9606797317418057,
        "R2_brief": 0.6198393001165323,
        "R_J_brief": 0.43623425454101294,
        "R_full_brief": -0.4941434901343822,
        "HminusL_brief": 2.058242447593175,
        "Ea_brief": 7.539485984017253,
        "target_brief": 4.43972136265206,
        "C_full_brief": 0.01934003706397179,
        "Z_brief": 7.832192218161073,
        "R_phi_decimal80_prefix": "0.9606797317418040396411121408238187008414296847184380401800204474696411",
    }
}

PHASE76_BASELINE_INFO = {
    "n21_D7633": {
        "K": K21_D7633,
        "R_phi": 0.9606797317418057,
        "R_phi_decimal70": "0.960679731741804039641112140823818700841429684718438040180020447470052",
        "R2_decimal70": "0.619839300116530914625225895026310399491834704606592080650891575723037",
        "D": 7633,
    }
}

# Phase-74 records for reference deltas (previous ordered D7317 baseline and
# previous .9609930033974079 D7633 intermediate).
PHASE74_D7317_ORDERED_R_PHI_DEC70 = "0.967705039632149813510109386390231523125301096277345190896381269081021"

# ===========================================================================
# Phase 77 inputs: preferred baseline = Phase-76 w1 "state_order1.json" best
# (w1-stateK presentation of the D7633 code; canonical RREF, rank 7, pivots
# [0,1,2,3,4,5,13]; matrix pinned verbatim in PHASE77_BRIEF.md).  The earlier
# Phase-76 pinned RREF K21_D7633 above is retained for delta comparisons.
# ===========================================================================
K21_STATEK = [
    [1, 0, 0, 0, 0, 0, 3, 0, 2, 0, 4, 1, 5, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 3, 0, 0, 6, 0, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 3],
    [0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 0, 0, 6, 2, 0, 6, 0, 1, 4],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 2, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 3, 0, 0, 0],
]

# PHASE77_BRIEF-pinned claims for the preferred w1-stateK n21 D7633 baseline.
# The brief prints R_phi/R2 at float64 and the exact Decimal70 R_phi range
# ...629745-...6293326; exact Decimal70 strings below are from the Phase-76
# independent audits of the same code class (w1-stateK R_phi ends ...629745).
PHASE77_BASELINE_CLAIMS = {
    "n21_stateK": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13],
        "D": 7633, "bad": 0, "nonzero_words": 823542,
        "R_phi_decimal70": "0.959411492900569953226176982030284551824448951862245609225569080629745",
        "R_phi_decimal70_alt": "0.959411492900569953226176982030284551824448951862245609225569080629743",
        "R2_decimal70": "0.609837116102777061303306688772968911329873373414245677691327961241081",
        "R_phi_float_brief": 0.9594114929005713,
        "R2_brief": 0.6098371161027787,
        "R_J_brief": 0.43516182021390915,
        "R_full_brief": -0.49414349013438263,
        "HminusL_brief": 2.0582424475931653,
        "Ea_brief": 7.5394859840172535,
        "target_brief": 4.439721362652061,
        "C_full_brief": 0.019340037063971798,
        "Z_brief": 7.832192218161073,
        "R_phi_decimal80_prefix": "0.95941149290056995322617698203028455182444895186224560922556908062933",
    }
}

PHASE77_BASELINE_INFO = {
    "n21_stateK": {
        "K": K21_STATEK,
        "R_phi": 0.9594114929005713,
        "R_phi_decimal70": "0.959411492900569953226176982030284551824448951862245609225569080629745",
        "R2_decimal70": "0.609837116102777061303306688772968911329873373414245677691327961241081",
        "D": 7633,
    }
}

# Phase-76 D7633 baseline (previous pinned RREF) and the Phase-76 best
# order-variant witness value, for exact delta comparisons.
PHASE76_D7633_R_PHI_DEC70 = "0.960679731741804039641112140823818700841429684718438040180020447470052"
PHASE76_D7633_R2_DEC70 = "0.619839300116530914625225895026310399491834704606592080650891575723037"
PHASE76_BEST_ORDER_R_PHI_DEC70 = "0.959411492900569953226176982030284551824448951862245609225569080629743"
PHASE76_BEST_ORDER_R2_DEC70 = "0.609837116102777061303306688772968911329873373414245677691327961241081"
PHASE76_BEST_ORDER_DEC80 = "0.9594114929005699532261769820302845518244489518622456092255690806293326477308866"


# ===========================================================================
# Phase 83 addition: chunked full MITM D builder (n=27, rank=9 feasible)
# ===========================================================================
def build_D_mitm_chunked(K, split_left=13, chunk=400_000):
    """Exact D via full MITM with chunked right-side syndrome computation."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    nl = int(split_left)
    nr = n - nl
    DL = box_vectors(nl)
    sL = (DL.astype(np.int64) @ K[:, :nl].T) % P
    tL = _base7_codes((-sL) % P)
    totR = 3 ** nr
    codes = np.empty(totR, dtype=np.int64)
    for start in range(0, totR, chunk):
        end = min(start + chunk, totR)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        V = np.empty((end - start, nr), dtype=np.int8)
        for j in range(nr - 1, -1, -1):
            V[:, j] = (x % 3).astype(np.int8) - 1
            x //= 3
        s = (V.astype(np.int64) @ K[:, nl:].T) % P
        codes[start:end] = _base7_codes(s)
    order = np.argsort(codes, kind="stable")
    cs = codes[order]
    lo = np.searchsorted(cs, tL, side="left")
    hi = np.searchsorted(cs, tL, side="right")
    cnt = hi - lo
    tot = int(cnt.sum())
    D = np.empty((tot, n), dtype=np.int8)
    cache = {}
    q = 0
    nz = np.nonzero(cnt)[0]
    for i in nz:
        js = order[lo[i]:hi[i]]
        m = len(js)
        D[q:q + m, :nl] = DL[i]
        for jj in js:
            jj = int(jj)
            v = cache.get(jj)
            if v is None:
                x = jj
                v = np.empty(nr, dtype=np.int8)
                for j in range(nr - 1, -1, -1):
                    v[j] = (x % 3) - 1
                    x //= 3
                cache[jj] = v
            D[q, nl:] = v
            q += 1
    assert q == tot
    return D
