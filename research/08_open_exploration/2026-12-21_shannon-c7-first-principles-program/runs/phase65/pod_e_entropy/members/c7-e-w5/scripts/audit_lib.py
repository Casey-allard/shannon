#!/usr/bin/env python3
r"""c7-e-w5 Phase-65 independent PTC audit library (written from scratch).

Objects audited for a 5x15 matrix K over F_7:
  * rank_7(K) == 5
  * hitting_16806: every nonzero vector in rowspace(K) has some coordinate in {3,4}
  * D = { d in {-1,0,1}^15 : K d^T = 0 (mod 7) }  (i.e. K^\perp intersect box; includes 0)
  * p(d) proportional to u1^{wt(d)}, u1 = 1/(2 cos(pi/7))
  * sequential prefix-trie functionals:
      R2   = sum_i E[-ln C_i] - L
      Rphi = sum_i E[phi(C_i)] - L
      RJ   = sum_i -ln(E[C_i]) - L
      Rfull= -ln(sum_d p_d^2) - L
      H-L  = H(p) - L,  L = E[wt] ln(1/u1)
    where C_i = sum over children of (child mass / parent mass)^2 for each
    prefix at level i, and phi(C) is the minimum Shannon entropy of a
    distribution on <=7 atoms with collision probability C.
"""
from __future__ import annotations

import functools
import itertools
import math

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)


# --------------------------------------------------------------------------
# finite-field linear algebra
# --------------------------------------------------------------------------
def rref_mod7(K):
    """Reduce integer matrix K over F_7 to RREF; return (R, pivots)."""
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
    return M[:r], pivots


def rank_mod7(K):
    return len(rref_mod7(K)[0])


def canonical_rows(K):
    """RREF rows as plain int lists, dropping zero rows."""
    R, piv = rref_mod7(K)
    return R, piv


# --------------------------------------------------------------------------
# hitting check on the row space
# --------------------------------------------------------------------------
def hitting_check(K):
    """Enumerate all 7^r words of rowspace(K); count nonzero words without
    a coordinate in {3,4} (bad).  Returns dict."""
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(R[0]) if R else 0
    A = np.array(R, dtype=np.int16)
    coeffs = np.array(list(itertools.product(range(P), repeat=r)), dtype=np.int16)
    V = (coeffs @ A) % P
    has = np.any((V == 3) | (V == 4), axis=1)
    nonzero = np.any(coeffs != 0, axis=1)
    bad_nonzero = int(np.sum(nonzero & (~has)))
    bad_all = int(np.sum(~has))
    return {
        "rank": r,
        "n": n,
        "total_words": int(len(coeffs)),
        "nonzero_words": int(np.sum(nonzero)),
        "bad_nonzero": bad_nonzero,
        "bad_including_zero": bad_all,
        "hitting_ok": (bad_nonzero == 0),
    }


# --------------------------------------------------------------------------
# D = K^perp intersect {-1,0,1}^n via meet-in-the-middle (exact)
# --------------------------------------------------------------------------
def _box(block):
    return np.array(list(itertools.product((-1, 0, 1), repeat=block)), dtype=np.int16)


def _encode_syndromes(syn):
    """syn: N x r array over F_7 -> base-7 integer codes."""
    r = syn.shape[1]
    codes = np.zeros(syn.shape[0], dtype=np.int64)
    for j in range(r):
        codes = codes * P + syn[:, j]
    return codes


def build_D_mitm(K, n=None):
    """Exact D = {d in {-1,0,1}^n : K d = 0 mod 7} via syndrome matching."""
    K = np.asarray(K, dtype=np.int64) % P
    if n is None:
        n = K.shape[1]
    assert K.shape[1] == n
    r = K.shape[0]
    nl = n // 2
    nr = n - nl
    DL = _box(nl)
    DR = _box(nr)
    synL = (DL.astype(np.int64) @ K[:, :nl].T) % P
    synR = (DR.astype(np.int64) @ K[:, nl:].T) % P
    codeL = _encode_syndromes(synL)
    codeR = _encode_syndromes(synR)
    # need synL + synR == 0 (mod 7) coordinatewise -> codeR == encode(-synL)
    negL = _encode_syndromes((-synL) % P)
    by_right = {}
    for j, c in enumerate(codeR.tolist()):
        by_right.setdefault(c, []).append(j)
    pieces = []
    for i, c in enumerate(negL.tolist()):
        js = by_right.get(c)
        if js is None:
            continue
        pieces.append((i, js))
    if not pieces:
        return np.zeros((0, n), dtype=np.int8)
    total = sum(len(js) for _, js in pieces)
    D = np.empty((total, n), dtype=np.int8)
    q = 0
    for i, js in pieces:
        m = len(js)
        D[q:q + m, :nl] = DL[i]
        D[q:q + m, nl:] = DR[js]
        q += m
    return D


def build_D_direct(K, n=None):
    """Second, brute-force D builder: enumerate all 3^n box vectors in chunks."""
    K = np.asarray(K, dtype=np.int64) % P
    if n is None:
        n = K.shape[1]
    nl = min(7, n)
    nr = n - nl
    DR = _box(nr)
    nR = len(DR)
    chunks = []
    Kt = K.T.astype(np.int16)
    for a in itertools.product((-1, 0, 1), repeat=nl):
        V = np.empty((nR, n), dtype=np.int16)
        V[:, :nl] = np.array(a, dtype=np.int16)
        V[:, nl:] = DR
        syn = (V @ Kt) % P
        mask = np.all(syn == 0, axis=1)
        if np.any(mask):
            chunks.append(V[mask].astype(np.int8))
    if not chunks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(chunks)


def D_signature(D):
    """Order-independent multiset signature for comparing D sets."""
    import hashlib
    arr = np.sort(np.asarray(D, dtype=np.int8), axis=0)
    h = hashlib.sha256()
    h.update(arr.tobytes())
    h.update(str(arr.shape).encode())
    return h.hexdigest()


# --------------------------------------------------------------------------
# phi(C) = minimum Shannon entropy on <=7 symbols with collision C
# --------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def phi(C):
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return math.log(7.0)
    best = float("inf")
    for m in range(2, 8):
        V = C - 1.0 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            # two values: k atoms at b>a, l atoms at a; mean 1/m, collision C
            d = math.sqrt(V * l / (k * m))  # b = 1/m + d
            b = 1.0 / m + d
            a = 1.0 / m - math.sqrt(V * k / (l * m))
            if a < -1e-12 or b <= 0.0:
                continue
            if a < 0.0:
                a = 0.0
            H = 0.0
            if b > 0.0:
                H -= k * b * math.log(b)
            if a > 0.0:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        return -math.log(C)
    return best


# --------------------------------------------------------------------------
# sequential prefix-trie functionals
# --------------------------------------------------------------------------
def trie_stats(D, wt=None, n=None):
    """Exact sequential statistics of p(d) ~ u1^{wt(d)} on support D."""
    D = np.asarray(D)
    if n is None:
        n = D.shape[1]
    if wt is None:
        wt = np.sum(D != 0, axis=1)
    wt = np.asarray(wt, dtype=np.float64)
    w = U1 ** wt
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt))
    target = Ea * LN1U
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Cfull = float(np.dot(p, p))
    # prefix levels
    Eneg = 0.0
    Ephi = 0.0
    EC_levels = []
    for i in range(n):
        # group by prefix length i
        parent_mass = {}
        child_mass = {}
        for idx in range(len(D)):
            key = tuple(int(v) for v in D[idx, :i])
            child = tuple(int(v) for v in D[idx, :i + 1])
            pi = float(p[idx])
            parent_mass[key] = parent_mass.get(key, 0.0) + pi
            child_mass[child] = child_mass.get(child, 0.0) + pi
        # aggregate child masses per parent
        C_by_parent = {}
        for child, cm in child_mass.items():
            par = child[:i]
            C_by_parent.setdefault(par, []).append(cm)
        for par, masses in C_by_parent.items():
            m = parent_mass[par]
            if m <= 0.0:
                continue
            C = sum((cm / m) ** 2 for cm in masses)
            C = min(1.0, max(1.0 / 7.0, C))
            Eneg += m * (-math.log(C))
            Ephi += m * phi(C)
        ec = 0.0
        for par, masses in C_by_parent.items():
            m = parent_mass[par]
            if m <= 0.0:
                continue
            C = sum((cm / m) ** 2 for cm in masses)
            C = min(1.0, max(1.0 / 7.0, C))
            ec += m * C
        EC_levels.append(ec)
    R2 = Eneg - target
    Rphi = Ephi - target
    RJ = -sum(math.log(ec) for ec in EC_levels) - target
    Rfull = -math.log(Cfull) - target
    HL = H - target
    return {
        "D_size": int(len(D)),
        "Z": Z,
        "Ea": Ea,
        "target": target,
        "H": H,
        "C_full": Cfull,
        "R2": float(R2),
        "R_phi": float(Rphi),
        "R_J": float(RJ),
        "R_full": float(Rfull),
        "HminusL": float(HL),
        "EC_levels": EC_levels,
        "wt_hist": {int(k): int(v) for k, v in zip(*np.unique(wt.astype(int), return_counts=True))},
    }


def audit_candidate(K, do_direct=False, label=""):
    """Full independent audit of one rank-5 5x15 candidate."""
    K = [[int(v) % P for v in row] for row in K]
    R, piv = canonical_rows(K)
    rec = {"label": label, "K_input": K, "K_rref": R, "pivots": piv, "rank": len(R)}
    rec.update(hitting_check(R))
    Dm = build_D_mitm(R)
    wt = np.sum(Dm != 0, axis=1)
    stats = trie_stats(Dm, wt)
    rec["D_mitm_size"] = int(len(Dm))
    rec["D_signature"] = D_signature(Dm)
    rec["stats"] = stats
    if do_direct:
        Dd = build_D_direct(R)
        rec["D_direct_size"] = int(len(Dd))
        rec["D_direct_signature"] = D_signature(Dd)
        rec["D_methods_agree"] = bool(
            np.array_equal(np.sort(Dm, axis=0), np.sort(Dd, axis=0))
        )
    return rec
