#!/usr/bin/env python3
r"""c7-e-w5 Phase-66 independent PTC audit library (written from scratch).

Conventions (matching PHASE66_BRIEF / phase63-65 records):
  * K is an r x n integer matrix over F_7; rowspace(K) <= F_7^n.
  * hitting: every nonzero word of rowspace(K) has a coordinate in {3,4}.
  * D = { d in {-1,0,1}^n : K d^T = 0 (mod 7) }  (includes the zero word).
  * p(d) proportional to u1^{wt(d)}, u1 = 1/(2 cos(pi/7)).
  * prefix trie: at level i (1..n) a parent prefix has child masses m_c,
    parent mass M = sum_c m_c, collision C = sum_c (m_c/M)^2.
  * Ea = sum_d p(d) wt(d); target = Ea * ln(1/u1).
  * R2    = sum_i E_parent[ -ln C ] - target
  * Rphi  = sum_i E_parent[ phi(C) ] - target
  * RJ    = -sum_i ln( E_parent[C] ) - target
  * Rfull = -ln( sum_d p(d)^2 ) - target
  * H-L   = H(p) - target = ln Z (identity checked numerically).
"""
from __future__ import annotations

import functools
import hashlib
import math

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
INV7 = 1.0 / 7.0


# --------------------------------------------------------------------------
# F_7 linear algebra
# --------------------------------------------------------------------------
def rref_mod7(K):
    """Return (nonzero RREF rows, pivot columns) over F_7."""
    M = [[int(v) % P for v in row] for row in K]
    if not M:
        return [], []
    ncols = len(M[0])
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] % P:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c] % P, P - 2, P)
        M[r] = [(v * inv) % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % P:
                f = M[i][c] % P
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(M):
            break
    R = []
    for row in M[:r]:
        if any(v % P for v in row):
            R.append([v % P for v in row])
    return R, pivots


def rank_mod7(K):
    return len(rref_mod7(K)[0])


# --------------------------------------------------------------------------
# rowspace hitting check (exhaustive, chunked over F_7^r coefficients)
# --------------------------------------------------------------------------
def hitting_brute(K, chunk=200_000):
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(R[0]) if R else len(K[0]) if K else 0
    A = np.array(R, dtype=np.int64) if r else np.zeros((0, n), dtype=np.int64)
    total = int(P ** r)
    bad_nonzero = 0
    bad_all = 0
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        digits = np.empty((end - start, r), dtype=np.int64)
        for j in range(r - 1, -1, -1):
            digits[:, j] = x % P
            x //= P
        V = (digits @ A) % P if r else np.zeros((end - start, n), dtype=np.int64)
        has = np.any((V == 3) | (V == 4), axis=1)
        nz = idx != 0
        bad_all += int(np.sum(~has))
        bad_nonzero += int(np.sum((~has) & nz))
    nonzero = total - 1
    return {
        "rank": r,
        "n": n,
        "pivots": piv,
        "total_words": total,
        "nonzero_words": nonzero,
        "bad_nonzero": bad_nonzero,
        "bad_including_zero": bad_all,
        "hitting_ok": bad_nonzero == 0,
    }


# --------------------------------------------------------------------------
# D = K^perp intersect {-1,0,1}^n
# --------------------------------------------------------------------------
def box_vectors(n, dtype=np.int8):
    """All 3^n vectors of {-1,0,1}^n in base-3 lexicographic order."""
    total = 3 ** n
    idx = np.arange(total, dtype=np.int64)
    out = np.empty((total, n), dtype=dtype)
    x = idx.copy()
    for j in range(n - 1, -1, -1):
        out[:, j] = (x % 3).astype(dtype) - 1
        x //= 3
    return out


def _encode_base7(syn):
    """syn: N x r array over F_7 -> int64 base-7 code."""
    r = syn.shape[1]
    codes = np.zeros(syn.shape[0], dtype=np.int64)
    for j in range(r):
        codes = codes * P + syn[:, j]
    return codes


def build_D_mitm(K, chunk_left=None):
    """Exact D via meet-in-the-middle syndrome matching (n split floor/ceil)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    nl = n // 2
    nr = n - nl
    DL = box_vectors(nl)
    DR = box_vectors(nr)
    synL = (DL.astype(np.int64) @ K[:, :nl].T) % P
    synR = (DR.astype(np.int64) @ K[:, nl:].T) % P
    codesR = _encode_base7(synR)
    targets = _encode_base7((-synL) % P)
    order = np.argsort(codesR, kind="stable")
    codesR_s = codesR[order]
    lo = np.searchsorted(codesR_s, targets, side="left")
    hi = np.searchsorted(codesR_s, targets, side="right")
    counts = hi - lo
    total = int(counts.sum())
    D = np.empty((total, n), dtype=np.int8)
    q = 0
    for i in np.nonzero(counts)[0]:
        js = order[lo[i]:hi[i]]
        m = len(js)
        D[q:q + m, :nl] = DL[i]
        D[q:q + m, nl:] = DR[js]
        q += m
    return D


def build_D_direct(K, block=500_000):
    """Brute-force D: enumerate all 3^n box vectors in chunks."""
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
    """Exact D of a block-diagonal product: D1 x D2 (row-major cartesian)."""
    D1 = np.asarray(D1, dtype=np.int8)
    D2 = np.asarray(D2, dtype=np.int8)
    n1 = D1.shape[1]
    n2 = D2.shape[1]
    m = len(D1) * len(D2)
    out = np.empty((m, n1 + n2), dtype=np.int8)
    out[:, :n1] = np.repeat(D1, len(D2), axis=0)
    out[:, n1:] = np.tile(D2, (len(D1), 1))
    return out


def D_digest(D):
    """Order-independent digest of the set D (column-sorted bytes)."""
    arr = np.sort(np.asarray(D, dtype=np.int8), axis=0)
    h = hashlib.sha256()
    h.update(arr.tobytes())
    h.update(str(arr.shape).encode())
    return h.hexdigest()


def D_sets_equal(Da, Db):
    Da = np.asarray(Da, dtype=np.int8)
    Db = np.asarray(Db, dtype=np.int8)
    if Da.shape != Db.shape:
        return False
    return bool(np.array_equal(np.sort(Da, axis=0), np.sort(Db, axis=0)))


# --------------------------------------------------------------------------
# phi(C): minimum Shannon entropy over distributions on <= 7 atoms with
# collision probability C.  Minimiser is two-valued (k atoms b > a, l atoms a).
# --------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def phi(C):
    C = float(C)
    if C <= INV7:
        return math.log(7.0)
    if C >= 1.0:
        return 0.0
    best = float("inf")
    for m in range(2, 8):
        V = C - 1.0 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            b = 1.0 / m + math.sqrt(V * l / (k * m))
            a = 1.0 / m - math.sqrt(V * k / (l * m))
            if a < -1e-12 or b <= 0.0:
                continue
            if a < 0.0:
                a = 0.0
            H = 0.0
            if k and b > 0.0:
                H -= k * b * math.log(b)
            if l and a > 0.0:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        return -math.log(C)
    return best


# --------------------------------------------------------------------------
# sequential prefix-trie functionals
# --------------------------------------------------------------------------
def trie_stats(D, stats=True):
    """Exact sequential prefix-trie statistics of p(d) ~ u1^{wt(d)} on D."""
    D = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    N, n = D.shape
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = U1 ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Cfull = float(np.dot(p, p))
    rows = [D[i].tobytes() for i in range(N)]
    plist = p.tolist()
    Eneg = 0.0
    Ephi = 0.0
    EC_levels = []
    for i in range(n):
        parent_mass = {}
        child_mass = {}
        for idx in range(N):
            row = rows[idx]
            key = row[:i]
            child = row[:i + 1]
            pi = plist[idx]
            parent_mass[key] = parent_mass.get(key, 0.0) + pi
            child_mass[child] = child_mass.get(child, 0.0) + pi
        C_by_parent = {}
        for child, cm in child_mass.items():
            par = child[:-1]
            lst = C_by_parent.get(par)
            if lst is None:
                C_by_parent[par] = [cm]
            else:
                lst.append(cm)
        eneg_i = 0.0
        ephi_i = 0.0
        ec = 0.0
        for par, masses in C_by_parent.items():
            M = parent_mass[par]
            if M <= 0.0:
                continue
            C = sum((cm / M) ** 2 for cm in masses)
            if C < INV7:
                C = INV7
            elif C > 1.0:
                C = 1.0
            eneg_i += M * (-math.log(C))
            ephi_i += M * phi(C)
            ec += M * C
        Eneg += eneg_i
        Ephi += ephi_i
        EC_levels.append(ec)
    R2 = Eneg - target
    Rphi = Ephi - target
    RJ = -sum(math.log(x) for x in EC_levels) - target
    Rfull = -math.log(Cfull) - target
    HL = H - target
    out = {
        "D_size": int(N),
        "n": int(n),
        "Z": Z,
        "Ea": Ea,
        "target": target,
        "H": H,
        "C_full": Cfull,
        "R_phi": float(Rphi),
        "R2": float(R2),
        "R_J": float(RJ),
        "R_full": float(Rfull),
        "HminusL": float(HL),
        "EC_levels": [float(x) for x in EC_levels],
        "wt_hist": {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))},
    }
    out["lnZ_minus_HminusL"] = float(math.log(Z) - HL)
    return out


def audit_matrix(K, label="", do_direct=None, do_hitting=True, do_stats=True):
    """Audit one matrix K (rank, hitting, D via MITM (+direct if asked), stats)."""
    K = [[int(v) % P for v in row] for row in K]
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(K[0])
    rec = {
        "label": label,
        "n": n,
        "K_input": K,
        "K_rref": R,
        "pivots": piv,
        "rank": r,
    }
    if do_hitting:
        rec.update(hitting_brute(R))
    Dm = build_D_mitm(R)
    rec["D_mitm_size"] = int(len(Dm))
    rec["D_digest"] = D_digest(Dm)
    if do_direct is None:
        do_direct = n <= 12
    if do_direct:
        Dd = build_D_direct(R)
        rec["D_direct_size"] = int(len(Dd))
        rec["D_direct_digest"] = D_digest(Dd)
        rec["D_methods_agree"] = D_sets_equal(Dm, Dd)
    if do_stats:
        rec["stats"] = trie_stats(Dm)
    else:
        rec["stats"] = None
    rec["_D"] = Dm
    return rec


def strip_private(rec):
    """Drop the numpy D array before JSON serialisation."""
    if isinstance(rec, dict):
        return {k: strip_private(v) for k, v in rec.items()
                if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(rec, list):
        return [strip_private(v) for v in rec]
    return rec


def blockdiag(mats):
    """Block-diagonal concatenation of matrices."""
    ncols = sum(len(m[0]) for m in mats)
    out = []
    off = 0
    for m in mats:
        w = len(m[0])
        for row in m:
            newrow = [0] * ncols
            for j, v in enumerate(row):
                newrow[off + j] = int(v) % P
            out.append(newrow)
        off += w
    return out


# --------------------------------------------------------------------------
# shared factor matrices
# --------------------------------------------------------------------------
LINE3 = [[1, 2, 3]]
K6MIN = [[0, 0, 0, 1, 2, 3], [3, 1, 2, 0, 0, 1]]
K9C1 = [
    [6, 4, 4, 4, 2, 1, 3, 6, 0],
    [6, 6, 1, 4, 2, 2, 0, 3, 4],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
K12D153 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
K15NEW = [
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
]
