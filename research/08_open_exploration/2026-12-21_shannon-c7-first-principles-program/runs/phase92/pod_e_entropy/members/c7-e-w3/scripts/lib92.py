#!/usr/bin/env python3
"""Phase92 c7-e-w3 independent library (fresh implementation).

Objects:
  * GF(7) RREF/rank/nullspace
  * D = K^perp cap {0,+-1}^n by fresh meet-in-the-middle (and optional
    syndrome weight DP)
  * phi(C): minimum Shannon entropy over 7-symbol distributions with
    collision probability C (two-valued extremiser; handles C in [1/7,1])
  * direct sequential-trie evaluators (float64 and Decimal)
  * prefix-set cost functions cost_phi(S,j), cost_R2(S,j), cost_RJ(S,j)
    used to validate the decomposition and (small n) the exact subset DP.

No imports from other members' code.
"""
import itertools
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)

# n21 D7721 canonical RREF rows (Phase77 verified), pasted verbatim from brief.
K21 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]


# ---------------------------------------------------------------------------
# GF(7) linear algebra
# ---------------------------------------------------------------------------
def inv7(x):
    x %= P
    assert x != 0
    return pow(int(x), 5, P)


def rref_gf7(rows, ncols=None):
    A = np.asarray(rows, dtype=np.int64) % P
    if A.ndim == 1:
        A = A.reshape(1, -1)
    if ncols is None:
        ncols = A.shape[1]
    A = A[np.any(A != 0, axis=1)]
    pivots = []
    r = 0
    for c in range(ncols):
        if r >= A.shape[0]:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * inv7(A[r, c])) % P
        col = A[:, c].copy()
        col[r] = 0
        if np.any(col):
            A = (A - np.outer(col, A[r])) % P
        pivots.append(int(c))
        r += 1
    return A[:r].copy(), pivots


def rank_gf7(rows):
    return len(rref_gf7(rows)[1])


# ---------------------------------------------------------------------------
# D enumeration: fresh meet-in-the-middle
# ---------------------------------------------------------------------------
def _trits(m):
    """{0,+-1}^m in itertools.product((0,1,-1)) order; int8 rows.
    0->0, 1->1, -1->-1; mod7 residues 0,1,6."""
    A = np.array(list(itertools.product((0, 1, -1), repeat=m)), dtype=np.int8)
    return A


def mitm_D(K, split=None):
    """All d in {0,+-1}^n with K d^T = 0 (mod 7).  Returns (D int8, wt int16),
    rows sorted lexicographically by trit code (digits d+1 in base 3)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    a = n // 2 if split is None else split
    b = n - a
    L = _trits(a)
    R = _trits(b)
    Lm = np.where(L == -1, 6, L).astype(np.int64)
    Rm = np.where(R == -1, 6, R).astype(np.int64)
    SL = (Lm @ K[:, :a].T) % P
    SR = (Rm @ K[:, a:].T) % P
    pw = np.array([P ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    lkey = ((-SL) % P) @ pw
    rkey = SR @ pw
    order = np.argsort(rkey, kind="stable")
    rs = rkey[order]
    lo = np.searchsorted(rs, lkey, side="left")
    hi = np.searchsorted(rs, lkey, side="right")
    counts = hi - lo
    total = int(counts.sum())
    li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
    starts = lo[li]
    cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
    ridx = order[starts + cum]
    D = np.hstack([L[li], R[ridx]]).astype(np.int8)
    # verify kernel
    chk = (D.astype(np.int64) @ K.T) % P
    assert not np.any(chk), "MITM produced non-kernel row"
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    code = np.zeros(total, dtype=np.int64)
    for j in range(n):
        code = code * 3 + (D[:, j].astype(np.int64) + 1)
    o = np.argsort(code, kind="stable")
    D = D[o]
    wt = wt[o]
    assert len(np.unique(code[o])) == total, "duplicate rows"
    return D, wt


def dp_D_hist(K):
    """Exact count of d in {0,+-1}^n with Kd=0 by weight (syndrome DP)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    shape = (P,) * r
    dp = np.zeros(shape + (n + 1,), dtype=np.int64)
    dp[(0,) * r + (0,)] = 1
    for j in range(n):
        col = [int(x) for x in K[:, j]]
        sp = dp
        for ax in range(r):
            if col[ax] % P:
                sp = np.roll(sp, col[ax], axis=ax)
        sp = np.concatenate([np.zeros(shape + (1,), dtype=np.int64), sp[..., :-1]], axis=-1)
        sm = dp
        for ax in range(r):
            if col[ax] % P:
                sm = np.roll(sm, (-col[ax]) % P, axis=ax)
        sm = np.concatenate([np.zeros(shape + (1,), dtype=np.int64), sm[..., :-1]], axis=-1)
        dp = dp + sp + sm
    return np.array(dp[(0,) * r + (slice(None),)], dtype=np.int64)


# ---------------------------------------------------------------------------
# phi(C): minimum Shannon entropy over 7-symbol distributions with
# collision probability C = sum_i q_i^2.
# Two-valued extremiser: support m, k entries b=a+dd and m-k entries a.
# ---------------------------------------------------------------------------
def phi_float(C):
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return LN7
    best = float("inf")
    for m in range(2, 8):
        val = m * C - 1.0
        if val < -1e-13:
            continue
        val = max(val, 0.0)
        for k in range(1, m):
            l = m - k
            dd = math.sqrt(val / (k * l))
            a = (1.0 - k * dd) / m
            if a < -1e-12:
                continue
            b = a + dd
            if b <= 0.0:
                continue
            H = -k * b * math.log(b)
            if a > 1e-300:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        raise ValueError("phi failed at C=%r" % C)
    return best


def dec_u(prec=120):
    getcontext().prec = prec
    x = Decimal("0.5549581320873711914221948")
    for _ in range(120):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return +x


def phi_dec(C, ln7=None, prec=120):
    """High precision phi(C), C Decimal in [1/7,1]."""
    getcontext().prec = prec
    if ln7 is None:
        ln7 = Decimal(7).ln()
    if C >= 1:
        return Decimal(0)
    if C <= Decimal(1) / 7:
        return ln7
    tol = Decimal(10) ** (-(prec - 16))
    best = None
    for m in range(1, 8):
        if abs(C - Decimal(1) / m) < tol:
            H = Decimal(m).ln() if m > 1 else Decimal(0)
            if best is None or H < best:
                best = H
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            val = m * C - 1
            if val < 0:
                continue
            dd = (val / (k * l)).sqrt()
            a = (Decimal(1) - k * dd) / m
            b = a + dd
            if a < 0 or b <= 0:
                continue
            H = Decimal(0)
            if b > 0:
                H -= k * b * b.ln()
            if a > 0:
                H -= l * a * a.ln()
            if best is None or H < best:
                best = H
    if best is None:
        raise ValueError("phi_dec failed at C=%r" % C)
    return best


# ---------------------------------------------------------------------------
# Weights / probabilities
# ---------------------------------------------------------------------------
def weights_from_wt(wt, u=U1):
    return np.exp(np.asarray(wt, dtype=np.float64) * math.log(u))


# ---------------------------------------------------------------------------
# Direct sequential-trie metric evaluator (float64), from scratch.
# order = coordinate order (list/array of 0..n-1).
# ---------------------------------------------------------------------------
def trie_direct(D, p, order=None, want_levels=False):
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    dig = (D + 1).astype(np.int64)   # -1,0,1 -> 0,1,2
    target = float(np.dot(p, np.count_nonzero(D, axis=1)) * math.log(1.0 / U1))
    parent = np.zeros(m, dtype=np.int64)
    mass = np.array([1.0])
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    for lev in range(n):
        key = parent * 3 + dig[:, order[lev]]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk)).astype(np.float64)
        par = (uk // 3).astype(np.int64)
        mp = mass[par]
        ratio = mc / mp
        C = np.bincount(par, weights=ratio * ratio, minlength=len(mass)).astype(np.float64)
        Cc = np.clip(C, 1.0 / 7.0, 1.0)
        EC[lev] = float(mass @ Cc)
        EL[lev] = float(mass @ (-np.log(Cc)))
        EP[lev] = float(mass @ np.array([phi_float(c) for c in Cc]))
        nodes[lev] = len(uk)
        parent = inv.astype(np.int64)
        mass = mc
    C_full = float(np.dot(p, p))
    res = {
        "n": int(n), "D": int(m), "order": [int(x) for x in order],
        "target": target,
        "Ea": float(target / math.log(1.0 / U1)),
        "Z": float(np.exp(-(math.log(1.0 / U1)) * 0.0) * 0) if False else None,
        "C_full": C_full,
        "R_phi": float(EP.sum() - target),
        "R2": float(EL.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(C_full) - target),
        "EC": EC.tolist(), "EL_levels": EL.tolist(), "Ephi_levels": EP.tolist(),
        "nodes": nodes.tolist(),
    }
    if want_levels:
        res["mass_levels"] = None
    return res


# ---------------------------------------------------------------------------
# High precision Decimal direct trie (optional path; slow for large D).
# ---------------------------------------------------------------------------
def _dec_ln(x, prec=120):
    getcontext().prec = prec
    return x.ln()


def trie_decimal(D, wt, order=None, prec=120, mass_only=False):
    """High precision Decimal sequential trie.

    Returns target, Z, C_full, R_phi, R2, R_J, R_full, Ea and level lists.
    Uses phi_dec cache keyed on the Decimal collision value.
    """
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    m, n = D.shape
    u = dec_u(prec)
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    ln7 = Decimal(7).ln()
    ln1u = (-u.ln())
    w = []
    for k in range(n + 1):
        w.append(u ** k)
    w = w
    Z = sum((w[int(k)] for k in wt), Decimal(0))
    Ea = sum((Decimal(int(k)) * w[int(k)] for k in wt), Decimal(0)) / Z
    target = Ea * ln1u
    C_full = sum((w[int(k)] * w[int(k)] for k in wt), Decimal(0)) / (Z * Z)
    R_full = -C_full.ln() - target
    if mass_only:
        return {"Z": Z, "Ea": Ea, "target": target, "C_full": C_full,
                "R_full": R_full, "ln1u": ln1u, "u": u}
    p = [w[int(k)] / Z for k in wt]
    dig = (D + 1).astype(np.int64)
    # parent ids per level
    parent = np.zeros(m, dtype=np.int64)
    mass = [Decimal(1)]
    EP = Decimal(0)
    EL = Decimal(0)
    RJ = Decimal(0)
    phi_cache = {}
    for lev in range(n):
        key = parent * 3 + dig[:, order[lev]]
        uk, inv = np.unique(key, return_inverse=True)
        ng = len(uk)
        mc = [Decimal(0)] * ng
        for i in range(m):
            mc[int(inv[i])] += p[i]
        par = (uk // 3).astype(np.int64)
        C = [Decimal(0)] * len(mass)
        for g in range(ng):
            q = mc[g] / mass[int(par[g])]
            C[int(par[g])] += q * q
        EC = Decimal(0)
        for b in range(len(mass)):
            C[b] = min(max(C[b], Decimal(1) / 7), Decimal(1))
            if C[b] not in phi_cache:
                phi_cache[C[b]] = phi_dec(C[b], ln7=ln7, prec=prec)
            EP += mass[b] * phi_cache[C[b]]
            EL += mass[b] * (-C[b].ln())
            EC += mass[b] * C[b]
        RJ += -EC.ln()
        parent = inv.astype(np.int64)
        mass = mc
    return {
        "Z": Z, "Ea": Ea, "target": target, "C_full": C_full,
        "R_full": R_full, "R_phi": EP - target, "R2": EL - target,
        "R_J": RJ - target, "ln1u": ln1u, "u": u,
        "phi_cache_size": len(phi_cache),
    }


# ---------------------------------------------------------------------------
# Prefix-set cost functions.  Blocks = equivalence classes of rows on
# prefix coordinate set S.  Only depends on (S, j), not on order inside S.
# ---------------------------------------------------------------------------
def mask_to_coords(mask, n):
    return [j for j in range(n) if (mask >> j) & 1]


def costs_at_mask(D, p, mask, j, n=None, phi_cache=None):
    """Return (cost_phi, cost_R2, cost_RJ) for appending coordinate j after
    prefix set S=mask.  Blocks are the atoms of the projection on S.
    Independent reimplementation; uses integer grouping (no float keys)."""
    D = np.asarray(D)
    m = D.shape[0]
    if n is None:
        n = D.shape[1]
    if (mask >> j) & 1:
        raise ValueError("j already in S")
    # group rows by trit key on S
    key = np.zeros(m, dtype=np.int64)
    for b in range(n):
        if (mask >> b) & 1:
            key = key * 3 + (D[:, b].astype(np.int64) + 1)
    uk, inv = np.unique(key, return_inverse=True)
    ng = len(uk)
    gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
    ck = inv * 3 + (D[:, j].astype(np.int64) + 1)
    cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3).astype(np.float64)
    ratio = cm / gm[:, None]
    C = np.sum(ratio * ratio, axis=1)
    Cc = np.clip(C, 1.0 / 7.0, 1.0)
    if phi_cache is None:
        phi_cache = {}
    phis = np.empty(ng)
    for i, c in enumerate(Cc.tolist()):
        v = phi_cache.get(c)
        if v is None:
            v = phi_float(c)
            phi_cache[c] = v
        phis[i] = v
    return (float(np.dot(gm, phis)), float(np.dot(gm, -np.log(Cc))),
            float(-math.log(float(np.dot(gm, Cc)))))
