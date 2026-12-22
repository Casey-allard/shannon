#!/usr/bin/env python3
"""c7-e-w3 Phase81 independent library.

Written from scratch for this member (does NOT import any peer module).

Objects
-------
* signed kernel D(K) = {d in {0,+1,-1}^n : K d^T = 0 mod 7}, represented by
  digit symbols {0,1,6}; weight w(d) = u1^{wt(d)}, u1 = 1/(2 cos(pi/7)).
* exact prefix-trie functionals on the probability law p = w/Z:
    R_phi = sum_i E[phi(C_i)] - E[wt] ln(1/u1)
    R2    = sum_i E[-ln C_i]  - E[wt] ln(1/u1)
    R_J   = -sum_i ln E[C_i]  - E[wt] ln(1/u1)
    R_full= -ln C_full        - E[wt] ln(1/u1)
    C_full = sum p^2,  Z = sum w,  HminusL = ln Z
  where C_i is the conditional collision probability of the next coordinate
  given the prefix read so far and phi is the exact minimum-entropy function
  of a law with collision probability C (two-valued extremizer; on the
  reachable range C >= 1/3 only supports m=2,3 matter).
* kernel construction: brute force / signed meet-in-the-middle / Cartesian.
* Decimal high-precision trie for exact R_phi on moderate D.
"""
from __future__ import annotations

import itertools
import math
from decimal import Decimal, getcontext
import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
PHI_LOG3 = math.log(3.0)

# ---------------------------------------------------------------- matrices
K_LINE = [[1, 2, 3]]

K6 = [
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
]

K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]

# Phase79 factors_data.py main K15 (the factor that gives D=563).
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]

# Alternate K15 copy found in phase79 factors_data.py (for D-count audit only).
K15_ALT = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 6, 0, 0, 1, 0, 0],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 4, 0, 1],
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0],
]

K21 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]


def block_diag(A, B):
    A = np.asarray(A, dtype=np.int64)
    B = np.asarray(B, dtype=np.int64)
    m = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]), dtype=np.int64)
    m[:A.shape[0], :A.shape[1]] = A
    m[A.shape[0]:, A.shape[1]:] = B
    return m


# ---------------------------------------------------------------- exact algebra
def rref_mod7(M):
    """RREF over F7; returns (R int64, pivots tuple) or None if rows dependent."""
    A = np.array(M, dtype=np.int64) % 7
    nr, nc = A.shape
    r = 0
    piv = []
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if A[i, c] != 0:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(nr):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % 7
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return A, tuple(piv)


def hitting_bad_direct(K, chunk=1_000_000):
    """Exact count of nonzero coefficient vectors a in F7^rank with aK having
    NO coordinate in {3,4}.  Independently iterates all 7^rank - 1 vectors
    in chunks.  Works for rank up to 9 (7^9 = 40,353,607) in reasonable time."""
    K = np.asarray(K, dtype=np.int64) % 7
    rank, n = K.shape
    total = 7 ** rank - 1
    Kf = K.astype(np.float32)
    powers = np.array([7 ** i for i in range(rank)], dtype=np.int32)
    bad = 0
    for st in range(1, total + 1, chunk):
        en = min(st + chunk, total + 1)
        idx = np.arange(st, en, dtype=np.int64)
        co = np.empty((en - st, rank), dtype=np.int32)
        for j in range(rank):
            co[:, j] = (idx // powers[j]) % 7
        idx = None
        V = co.astype(np.float32) @ Kf
        V = np.rint(V).astype(np.int32) % 7
        ok = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.count_nonzero(~ok))
    return {"rank": rank, "n": n, "nonzero_total": int(total), "bad": bad,
            "hit": int(total - bad), "all_hit": bad == 0}


# ---------------------------------------------------------------- signed sets
def signed_all(k):
    """All 3^k signed digit vectors in {0,1,6}^k (int8, lexicographic base3)."""
    N = 3 ** k
    idx = np.arange(N, dtype=np.int64)
    D = np.empty((N, k), dtype=np.int8)
    q = idx.copy()
    for j in range(k):
        r = q % 3
        q //= 3
        D[:, j] = np.where(r == 0, 0, np.where(r == 1, 1, 6)).astype(np.int8)
    return D


def D_brute(K):
    """Brute-force signed kernel over all 3^n vectors (small n <= 15)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    out = []
    # chunk to bound memory
    step = 1_500_000
    D = signed_all(n)
    for st in range(0, len(D), step):
        blk = D[st:st + step]
        S = blk.astype(np.float32) @ K.astype(np.float32).T
        S = np.rint(S).astype(np.int32) % 7
        m = np.all(S == 0, axis=1)
        out.append(blk[m])
    Dk = np.vstack(out) if out else np.zeros((0, n), dtype=np.int8)
    return Dk


def syyndrome_keys(D, K):
    """Base-7 syndrome keys (int64) of rows D with respect to K."""
    r, n = K.shape
    S = D.astype(np.float32) @ K.astype(np.float32).T
    S = np.rint(S).astype(np.int32) % 7
    pw = np.array([7 ** i for i in range(r)], dtype=np.int64)
    return (S.astype(np.int64) * pw).sum(axis=1).astype(np.int64)


def D_mitm(K, split=None):
    """Signed kernel by meet-in-the-middle over two contiguous column halves.
    Returns (D int8 (m,n) in natural coordinate order with columns left|right,
    auxiliary dict with left/right counts)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    if split is None:
        split = n // 2
    KL = K[:, :split]
    KR = K[:, split:]
    DL = signed_all(split)
    DR = signed_all(n - split)
    # keys: left syndrome = KL * dL ; need KL dL + KR dR = 0 => keyL == key(-dR)
    SL = DL.astype(np.float32) @ KL.astype(np.float32).T
    SL = np.rint(SL).astype(np.int32) % 7
    SR = DR.astype(np.float32) @ KR.astype(np.float32).T
    SR = np.rint(SR).astype(np.int32) % 7
    pw = np.array([7 ** i for i in range(r)], dtype=np.int64)
    keyL = (SL.astype(np.int64) * pw).sum(axis=1)
    negR = ((7 - SR) % 7).astype(np.int64)
    keyR = (negR * pw).sum(axis=1)
    orderL = np.argsort(keyL, kind="stable")
    orderR = np.argsort(keyR, kind="stable")
    ksL = keyL[orderL]
    ksR = keyR[orderR]
    common = np.intersect1d(ksL, ksR, assume_unique=False)
    li0 = np.searchsorted(ksL, common, "left")
    li1 = np.searchsorted(ksL, common, "right")
    ri0 = np.searchsorted(ksR, common, "left")
    ri1 = np.searchsorted(ksR, common, "right")
    na = (li1 - li0).astype(np.int64)
    nb = (ri1 - ri0).astype(np.int64)
    counts = na * nb
    total = int(counts.sum())
    grp = np.repeat(np.arange(len(common)), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nb_g = nb[grp]
    a_off = pos // nb_g
    b_off = pos % nb_g
    Aidx = orderL[li0[grp] + a_off]
    Bidx = orderR[ri0[grp] + b_off]
    D = np.hstack([DL[Aidx], DR[Bidx]])
    aux = {"n_left": int(len(DL)), "n_right": int(len(DR)),
           "n_common_keys": int(len(common)),
           "sum_countL_x_countR": int(total)}
    return D, aux


def signed_weight(D):
    return np.count_nonzero(np.asarray(D) != 0, axis=1).astype(np.int8)


def cartesian_product(DA, DB):
    """Cartesian product (block concat order A then B) plus additive weights."""
    DA = np.asarray(DA, dtype=np.int8)
    DB = np.asarray(DB, dtype=np.int8)
    mA, mB = len(DA), len(DB)
    D = np.empty((mA * mB, DA.shape[1] + DB.shape[1]), dtype=np.int8)
    D[:, :DA.shape[1]] = np.repeat(DA, mB, axis=0)
    D[:, DA.shape[1]:] = np.tile(DB, (mA, 1))
    wA = signed_weight(DA)
    wB = signed_weight(DB)
    wt = np.repeat(wA, mB).astype(np.int16) + np.tile(wB, mA).astype(np.int16)
    return D, wt.astype(np.int8)


# ---------------------------------------------------------------- phi / trie
def phi_float(C):
    """Exact min-entropy extremizer phi(C) on [1/3,1] (support m=2,3)."""
    C = np.asarray(C, dtype=np.float64)
    out = np.full(C.shape, np.inf)
    for m in (2, 3):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = V >= 0.0
            Vp = np.maximum(V, 0.0)
            db = np.sqrt(Vp * (m - k) / (k * m))
            da = np.sqrt(Vp * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-15
            aa = np.maximum(a, 0.0)
            ent = -k * b * np.log(np.maximum(b, 1e-300))
            ent = ent - (m - k) * np.where(aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            out = np.where(ok, np.minimum(out, ent), out)
    out = np.where(C >= 1.0 - 1e-15, 0.0, out)
    out = np.where(C <= 1.0 / 3.0 + 1e-14, PHI_LOG3, out)
    if np.any(~np.isfinite(out)):
        raise RuntimeError("phi_float: C outside reachable [1/3,1]: %r" % (C[~np.isfinite(out)][:5],))
    return out


U_POW_CACHE = {}


def weights_from_wt(wt, n=None):
    m = int(np.max(wt)) if len(wt) else 0
    if n is None:
        n = m
    if n not in U_POW_CACHE:
        U_POW_CACHE[n] = np.array([U1 ** k for k in range(n + 1)], dtype=np.float64)
    return U_POW_CACHE[n][np.asarray(wt, dtype=np.int64)]


def trie_stats(D, wt=None, order=None, weights=None, want_levels=False):
    """Independently implemented prefix-trie metrics in float64.

    D: (m,n) int8 signed digits {0,1,6}; wt: Hamming weights; order: coordinate
    read order; weights: optional precomputed u1^wt (must match D,wt).
    """
    D = np.asarray(D)
    m, n = D.shape
    if wt is None:
        wt = signed_weight(D)
    wt = np.asarray(wt, dtype=np.int64)
    if weights is None:
        weights = weights_from_wt(wt, n)
    weights = np.asarray(weights, dtype=np.float64)
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    Z = float(weights.sum())
    p = weights / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    Cfull = float(np.dot(p, p))
    Ephi = np.zeros(n)
    Eneg = np.zeros(n)
    EC = np.zeros(n)
    ng = 1
    parent = np.zeros(m, dtype=np.int32)
    parent_mass = np.array([1.0], dtype=np.float64)
    for lev in range(n):
        col = int(order[lev])
        colv = D[:, col]
        dig = ((colv != 0).astype(np.int32) + (colv == 6).astype(np.int32))
        key = parent * 3 + dig
        L = 3 * ng
        counts = np.bincount(key, minlength=L)
        cm = np.bincount(key, weights=p, minlength=L)
        present = counts > 0
        cm3 = cm.reshape(ng, 3)
        ratio = cm3 / parent_mass[:, None]
        Cpar = np.sum(ratio * ratio, axis=1)
        Cc = np.clip(Cpar, 1.0 / 3.0, 1.0)
        Ephi[lev] = float(np.dot(parent_mass, phi_float(Cc)))
        Eneg[lev] = float(np.dot(parent_mass, -np.log(Cc)))
        EC[lev] = float(np.dot(parent_mass, Cc))
        rank = (np.cumsum(present) - 1).astype(np.int32)
        parent = rank[key]
        parent_mass = cm[present]
        ng = int(parent_mass.shape[0])
    out = {
        "D_size": int(m), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "C_full": Cfull,
        "R_phi": float(Ephi.sum() - target),
        "R2": float(Eneg.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(math.log(Z)),
    }
    if want_levels:
        out["Ephi"] = Ephi.tolist()
        out["Eneg"] = Eneg.tolist()
        out["EC"] = EC.tolist()
    return out


# ---------------------------------------------------------------- Decimal exact
_PI_STR = ("3.14159265358979323846264338327950288419716939937510"
           "58209749445923078164062862089986280348253421170679")


def decimal_constants(prec=100):
    getcontext().prec = prec + 25
    pi = Decimal(_PI_STR)
    x = pi / 7
    # cos(x) Taylor
    term = Decimal(1)
    c = Decimal(1)
    x2 = x * x
    k = 0
    while True:
        k += 1
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        c += term
        if abs(term) < Decimal(10) ** (-(prec + 15)):
            break
    u1 = Decimal(1) / (Decimal(2) * c)
    ln1u = -(u1.ln())
    return u1, ln1u


def phi_decimal(C, ln3, prec=100):
    getcontext().prec = prec + 25
    if C >= 1:
        return Decimal(0)
    if C <= Decimal(1) / Decimal(3) + Decimal(10) ** (-(prec + 5)):
        return ln3
    best = None
    for m in (2, 3):
        for k in range(1, m):
            V = C - Decimal(1) / Decimal(m)
            if V < 0:
                continue
            db = (V * Decimal(m - k) / Decimal(k * m)).sqrt()
            da = (V * Decimal(k) / Decimal((m - k) * m)).sqrt()
            b = Decimal(1) / Decimal(m) + db
            a = Decimal(1) / Decimal(m) - da
            if a < -Decimal(10) ** (-(prec + 5)):
                continue
            aa = a if a > 0 else Decimal(0)
            ent = -Decimal(k) * b * b.ln()
            if aa > 0:
                ent -= Decimal(m - k) * aa * aa.ln()
            if best is None or ent < best:
                best = ent
    if best is None:
        raise RuntimeError("phi_decimal no feasible branch for C=%s" % C)
    return best


def trie_decimal(D, wt, order=None, prec=100, want_levels=False):
    """High-precision Decimal evaluation of the same exact trie functionals.

    Group structure (which rows share prefixes) is obtained exactly with
    integer base-3 prefix codes; probability arithmetic is Decimal.
    Only moderate D (<= ~10^5) should be used directly.
    """
    getcontext().prec = prec + 30
    u1, ln1u = decimal_constants(prec + 5)
    getcontext().prec = prec + 30
    D = np.asarray(D)
    m, n = D.shape
    wt = np.asarray(wt, dtype=np.int64)
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    # exact Decimal weights
    powers = {}
    w_dec = np.empty(m, dtype=object)
    for k in range(int(wt.max()) + 1):
        powers[k] = u1 ** k
    for i in range(m):
        w_dec[i] = powers[int(wt[i])]
    Z = Decimal(0)
    for x in w_dec:
        Z += x
    p_dec = [x / Z for x in w_dec]
    Ea = Decimal(0)
    for i in range(m):
        Ea += p_dec[i] * wt[i]
    target = Ea * ln1u
    Cfull = Decimal(0)
    for x in p_dec:
        Cfull += x * x
    ln3 = Decimal(3).ln()
    cols = [D[:, int(c)] for c in order]
    # group structure per level via integer prefix codes
    codes = np.zeros(m, dtype=np.int64)
    uniq_prev = np.array([0], dtype=np.int64)  # prefix codes at level 0
    Ephi = []
    Eneg = []
    EC = []
    for lev in range(n):
        c = cols[lev]
        dig = ((c != 0).astype(np.int64) + (c == 6).astype(np.int64))
        codes = codes * 3 + dig
        uk, inv = np.unique(codes, return_inverse=True)
        # sum p_dec per group
        mass = [Decimal(0)] * len(uk)
        for r in range(m):
            mass[int(inv[r])] += p_dec[r]
        par = uk // 3
        idx = np.searchsorted(uniq_prev, par)
        if not np.all(uniq_prev[idx] == par):
            raise RuntimeError("decimal trie: parent code missing")
        # aggregate per parent (children of parent j are groups with
        # par == uniq_prev[j])
        pm = [Decimal(0)] * len(uniq_prev)
        group_C_num = [Decimal(0)] * len(uniq_prev)
        for gi in range(len(uk)):
            j = int(idx[gi])
            mc = mass[gi]
            pm[j] += mc
            group_C_num[j] += mc * mc
        ep = Decimal(0)
        en = Decimal(0)
        ec = Decimal(0)
        for j in range(len(uniq_prev)):
            mp = pm[j]
            if mp <= 0:
                continue
            C = group_C_num[j] / (mp * mp)
            ec += mp * C
            if C < 1:
                en += mp * (-C.ln())
                ep += mp * phi_decimal(C, ln3, prec)
        Ephi.append(ep)
        Eneg.append(en)
        EC.append(ec)
        codes = uk[inv]
        uniq_prev = uk
    R_phi = sum(Ephi) - target
    R2 = sum(Eneg) - target
    R_J = sum(-x.ln() for x in EC) - target
    R_full = -Cfull.ln() - target
    out = {
        "D_size": int(m), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "C_full": Cfull, "HminusL": Z.ln(),
        "R_phi": R_phi, "R2": R2, "R_J": R_J, "R_full": R_full,
    }
    if want_levels:
        out["Ephi"] = Ephi
        out["Eneg"] = Eneg
        out["EC"] = EC
    return out


def dec_str(x, digits=60):
    """Fixed-point decimal string with `digits` digits after the point."""
    q = Decimal(10) ** (-digits)
    return format(x.quantize(q), "f")
