#!/usr/bin/env python3
r"""c7-e-w5 Phase-67 independent PTC audit library (written from scratch).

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
# Record definitions (from PHASE69_BRIEF, copied verbatim as audit inputs)
# ---------------------------------------------------------------------------
# PHASE69 baseline n15 D563: canonical identity RREF rows, rank 5, pivots
# [0,1,2,5,9].  (This is the Phase-67 final n15 record in the column-permuted
# RREF representation used by Phase-67 w2.)
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
LINE3 = [[1, 2, 3]]
# PHASE69 baseline n18 D1689: block_diag(K15, line(1,2,3)); rank 6, pivots
# [0,1,2,5,9,15].
K18 = blockdiag([K15, LINE3])

# Thresholds for "new best" in Phase 69.
BASE_RPHI_N15 = 0.6874849560509868
BASE_RPHI_N18 = 0.8399756190046381

CLAIMS = {
    "n15": {
        "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563, "bad": 0,
        "nonzero_words": 16806,
        "R_phi": 0.6874849560509868, "R_phi_dec_claim": "0.68748495605098631939",
        "R2": 0.42503544806341464, "R_J": 0.30796384157479,
        "R_full": -0.2749749750577495, "HminusL": 1.4701731768522612,
        "Ea": 5.228641366336081, "target": 3.0789513795739736,
    },
    "n18": {
        "rank": 6, "pivots": [0, 1, 2, 5, 9, 15], "D": 1689, "bad": 0,
        "nonzero_words": 117648,
        "R_phi": 0.8399756190046381, "R_phi_dec_claim": "0.83997561900463664342",
        "R2": 0.5062866591520687, "R_J": 0.3892150526634497,
        "R_full": -0.19372376396909718, "HminusL": 1.764207812222712,
        "Ea": 5.992889329447282, "target": 3.528988426579691,
    },
}
N9_BEST = 0.429682791149131
