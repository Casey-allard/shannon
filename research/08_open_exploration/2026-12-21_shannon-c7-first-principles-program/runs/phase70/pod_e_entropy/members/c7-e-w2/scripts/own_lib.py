#!/usr/bin/env python3
"""Own from-scratch evaluator for rank-d hitting subspaces K <= F_7^n (Phase70 w2).

Definitions (natural logarithms), identical mathematical objects to the
Phase69/68 semantics but re-implemented independently:
  u = 1/(2 cos(pi/7)), u_1 = u.
  D(K) = {d in {-1,0,1}^n : d K^T = 0 mod 7}, weight u^{wt(d)}.
  Z = sum_{d in D} u^{wt(d)}, q_d = u^{wt(d)}/Z.
  C_i = collision probability of signed coordinate i given coordinates < i
        under q (averaged over the prefix distribution).
  C_full = sum_d q_d^2, E_a = sum_d q_d wt(d), target = E_a log(1/u).
  R2     = sum_i E[-log C_i] - target
  R_phi  = sum_i E[phi(C_i)] - target   (phi = min 7-letter entropy at collision C)
  R_J    = -sum_i log(E[C_i]) - target
  R_full = -log(C_full) - target
  HminusL= sum_i E[H(Y_i | prefix)] - target

Implementation notes (deliberately different from the prior member library):
  * signed MITM joins residual vectors by sorting base-7 integer keys and
    np.searchsorted, rather than Python hash buckets;
  * sequential statistics partition the D list *lexicographically sorted*
    and recurse over contiguous ranges using prefix sums, rather than
    building Python index-group lists;
  * a separate Decimal (70-digit) trie uses the same range-partition scheme.
"""
import itertools
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)
LN7 = math.log(7.0)


# --------------------------------------------------------------------------
# linear algebra over F_7
# --------------------------------------------------------------------------
def rref_mod7(rows):
    """Canonical RREF over F_7. Returns (rows_tuple, pivots_tuple) or None."""
    M = [[int(x) % 7 for x in row] for row in rows]
    nr = len(M)
    nc = len(M[0]) if nr else 0
    piv = []
    r = 0
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if M[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], 5, 7)  # x^5 = x^{-1} in F_7^*
        M[r] = [(x * inv) % 7 for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % 7 for j in range(nc)]
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return tuple(tuple(row) for row in M), tuple(piv)


def block_diag(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = []
    for row in A:
        out.append([int(x) for x in row] + [0] * cb)
    for row in B:
        out.append([0] * ca + [int(x) for x in row])
    return out


def build_block_diag(parts):
    A = [[int(x) for x in r] for r in parts[0]]
    for B in parts[1:]:
        A = block_diag(A, B)
    return A


# --------------------------------------------------------------------------
# brute-force hitting check over all nonzero coefficient vectors
# --------------------------------------------------------------------------
def hitting_bad_brute(K, chunk=150000):
    Karr = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int16)
    d = Karr.shape[0]
    total = P ** d
    bad = 0
    for start in range(1, total, chunk):
        stop = min(start + chunk, total)
        idx = np.arange(start, stop, dtype=np.int64)
        coeff = np.empty((len(idx), d), dtype=np.int16)
        tmp = idx.copy()
        for j in range(d):
            coeff[:, j] = tmp % P
            tmp //= P
        V = (coeff.astype(np.int32) @ Karr.astype(np.int32)) % P
        bad += int(np.count_nonzero(~np.any((V == 3) | (V == 4), axis=1)))
    return bad


# --------------------------------------------------------------------------
# signed kernel by sorted-key meet in the middle
# --------------------------------------------------------------------------
def _half_table(Kpart):
    """Enumerate {-1,0,1}^k; return signed array, residual mod 7, key, wt."""
    k = Kpart.shape[1]
    N = 3 ** k
    idx = np.arange(N, dtype=np.int64)
    vals = np.empty((N, k), dtype=np.int8)
    tmp = idx.copy()
    for j in range(k):
        vals[:, j] = (tmp % 3).astype(np.int8) - 1  # -1,0,+1
        tmp //= 3
    syn = (vals.astype(np.int32) @ Kpart.T.astype(np.int32)) % P
    wt = np.count_nonzero(vals, axis=1).astype(np.int8)
    return vals, syn, wt


def _encode_base7(syn, d):
    code = np.zeros(syn.shape[0], dtype=np.int64)
    mul = 1
    for i in range(d):
        code += syn[:, i].astype(np.int64) * mul
        mul *= 7
    return code


def signed_kernel_mitm(K, split=None):
    """Exact D(K) as list[(signed tuple, weight u^wt)] by signed MITM."""
    Kmod = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int32)
    d, n = Kmod.shape
    n1 = n // 2 if split is None else int(split)
    n2 = n - n1
    Lvals, Lsyn, Lwt = _half_table(Kmod[:, :n1])
    Rvals, Rsyn, Rwt = _half_table(Kmod[:, n1:])
    Lcode = _encode_base7(Lsyn, d)
    Rneg = _encode_base7((P - Rsyn) % P, d)  # Lcode == Rneg  <=>  Lsyn+Rsyn=0
    order = np.argsort(Rneg, kind="stable")
    Rsorted = Rneg[order]
    lo = np.searchsorted(Rsorted, Lcode, side="left")
    hi = np.searchsorted(Rsorted, Lcode, side="right")
    cnt = hi - lo
    nz = np.nonzero(cnt > 0)[0]
    total = int(cnt[nz].sum())
    li = np.repeat(nz.astype(np.int64), cnt[nz])
    # gather right indices
    rj_parts = []
    for i in nz:
        rj_parts.append(order[lo[i]:hi[i]])
    rj = np.concatenate(rj_parts) if rj_parts else np.empty(0, dtype=np.int64)
    D = np.concatenate([Lvals[li], Rvals[rj]], axis=1)
    wt = Lwt[li].astype(np.int32) + Rwt[rj].astype(np.int32)
    assert D.shape == (total, n)
    out = []
    for row, w in zip(D.tolist(), wt.tolist()):
        out.append((tuple(int(x) for x in row), U ** w))
    return out


# --------------------------------------------------------------------------
# product / additive factor data
# --------------------------------------------------------------------------
def product_D(D1, D2):
    out = []
    for d1, w1 in D1:
        for d2, w2 in D2:
            out.append((d1 + d2, w1 * w2))
    return out


def weights_from_D(D):
    return [w for _, w in D]


# --------------------------------------------------------------------------
# phi: minimum 7-letter entropy at prescribed collision probability
# --------------------------------------------------------------------------
def phi_min_entropy(C):
    """Two-valued extremizer over support sizes m=1..7."""
    C = float(C)
    if C >= 1.0 - 1e-15:
        return 0.0
    if C <= 1.0 / 7.0 + 1e-15:
        return LN7
    best = float("inf")
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            rad = (m * C - 1.0) / (k * l)
            if rad < -1e-14:
                continue
            d = math.sqrt(max(rad, 0.0))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b > 1.0 + 1e-12:
                continue
            a = max(a, 0.0)
            b = min(b, 1.0)
            h = 0.0
            if b > 0.0:
                h -= k * b * math.log(b)
            if a > 0.0:
                h -= l * a * math.log(a)
            if h < best:
                best = h
    if best == float("inf"):
        best = -math.log(C) if C > 0 else 0.0
    return best


# --------------------------------------------------------------------------
# float sequential trie by sorted-range partition
# --------------------------------------------------------------------------
def sequential_stats(D, n=None, with_levels=True):
    if n is None:
        n = len(D[0][0])
    leaves = sorted(D, key=lambda x: x[0])
    ws = np.array([w for _, w in leaves], dtype=np.float64)
    pref = np.concatenate([[0.0], np.cumsum(ws)])
    Z = float(pref[-1])
    wts = np.array([sum(1 for x in d if x != 0) for d, _ in leaves], dtype=np.float64)
    Ea = float(np.dot(ws, wts)) / Z
    target = Ea * LN1U
    Cfull = float(np.dot(ws, ws)) / (Z * Z)
    EC = [0.0] * n
    Elog = [0.0] * n
    Ephi = [0.0] * n
    EH = [0.0] * n

    # stack entries: (lo, hi, depth, den, prob)
    stack = [(0, len(leaves), 0, Z, 1.0)]
    rows = [d for d, _ in leaves]
    while stack:
        lo, hi, depth, den, prob = stack.pop()
        if depth >= n or lo >= hi:
            continue
        # partition sorted rows [lo,hi) by coordinate `depth` (values -1,0,1)
        # because rows are sorted as tuples, groups by this coordinate are
        # contiguous in value order; scan linearly.
        groups = []
        s = lo
        cur = rows[lo][depth]
        for i in range(lo + 1, hi):
            v = rows[i][depth]
            if v != cur:
                groups.append((cur, s, i))
                cur = v
                s = i
        groups.append((cur, s, hi))
        C = 0.0
        H = 0.0
        for key, a, b in groups:
            w = float(pref[b] - pref[a])
            p = w / den
            C += p * p
            if p > 0.0:
                H -= p * math.log(p)
        EC[depth] += prob * C
        Elog[depth] += prob * (-math.log(C))
        Ephi[depth] += prob * phi_min_entropy(C)
        EH[depth] += prob * H
        if depth + 1 < n:
            for key, a, b in groups:
                w = float(pref[b] - pref[a])
                stack.append((a, b, depth + 1, w, prob * (w / den)))

    out = {
        "n": n,
        "D_size": len(leaves),
        "Z": Z,
        "E_a": Ea,
        "target": target,
        "C_full": Cfull,
        "R2": sum(Elog) - target,
        "R_phi": sum(Ephi) - target,
        "R_J": -sum(math.log(x) for x in EC) - target,
        "R_full": -math.log(Cfull) - target,
        "HminusL": sum(EH) - target,
    }
    if with_levels:
        out["EC"] = EC
        out["Elog"] = Elog
        out["Ephi"] = Ephi
        out["EH"] = EH
    return out


def additive_metrics(parts):
    """Exact additive concatenation of block-contiguous factor statistics."""
    n = sum(len(p["EC"]) for p in parts)
    EC = [x for p in parts for x in p["EC"]]
    Elog = [x for p in parts for x in p["Elog"]]
    Ephi = [x for p in parts for x in p["Ephi"]]
    EH = [x for p in parts for x in p["EH"]]
    Ea = sum(p["E_a"] for p in parts)
    target = sum(p["target"] for p in parts)
    Cf = 1.0
    Z = 1.0
    Dsize = 1
    for p in parts:
        Cf *= p["C_full"]
        Z *= p["Z"]
        Dsize *= p["D_size"]
    return {
        "n": n,
        "D_size": Dsize,
        "Z": Z,
        "E_a": Ea,
        "target": target,
        "C_full": Cf,
        "EC": EC,
        "Elog": Elog,
        "Ephi": Ephi,
        "EH": EH,
        "R2": sum(Elog) - target,
        "R_phi": sum(Ephi) - target,
        "R_J": -sum(math.log(x) for x in EC) - target,
        "R_full": -math.log(Cf) - target,
        "HminusL": sum(EH) - target,
    }


# --------------------------------------------------------------------------
# 70-digit Decimal trie (range partition, independent arithmetic)
# --------------------------------------------------------------------------
def _dec_cos_pi_over_7():
    """cos(pi/7) via Newton on 8x^3 - 4x^2 - 4x + 1 = 0."""
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(30):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return x


def dec_constants(prec=70):
    getcontext().prec = prec + 10
    c = _dec_cos_pi_over_7()
    u = Decimal(1) / (2 * c)
    ln1u = -u.ln()
    getcontext().prec = prec
    return +u, +ln1u


def dec_phi(C, prec=70):
    """Decimal two-valued extremizer for min 7-letter entropy at collision C."""
    getcontext().prec = prec + 10
    LN7 = Decimal(7).ln()
    tiny = Decimal(10) ** (-(prec - 10))
    if C <= Decimal(1) / Decimal(7) + tiny:
        return +(LN7)
    if C >= Decimal(1) - tiny:
        return Decimal(0)
    best = None
    for m in range(2, 8):
        dm = Decimal(m)
        for k in range(1, m):
            l = m - k
            rad = (dm * C - 1) / Decimal(k * l)
            if rad < -tiny:
                continue
            if rad < 0:
                rad = Decimal(0)
            d = rad.sqrt()
            a = (Decimal(1) - Decimal(k) * d) / dm
            b = a + d
            if a < -tiny or b > Decimal(1) + tiny:
                continue
            if a < 0:
                a = Decimal(0)
            if b > 1:
                b = Decimal(1)
            h = Decimal(0)
            if b > 0:
                h -= Decimal(k) * b * b.ln()
            if a > 0:
                h -= Decimal(l) * a * a.ln()
            if best is None or h < best:
                best = h
    if best is None:
        best = -C.ln() if C > 0 else Decimal(0)
    return +best


def decimal_stats(D, n=None, prec=70, with_levels=False):
    """70-digit Decimal sequential trie via sorted contiguous ranges."""
    getcontext().prec = prec + 10
    if n is None:
        n = len(D[0][0])
    leaves = sorted(D, key=lambda x: x[0])
    u, ln1u = dec_constants(prec)
    getcontext().prec = prec + 10
    wts_int = [sum(1 for x in d if x != 0) for d, _ in leaves]
    upows = [Decimal(1)]
    for _ in range(n):
        upows.append(upows[-1] * u)
    ws = [upows[w] for w in wts_int]
    pref = [Decimal(0)]
    for w in ws:
        pref.append(pref[-1] + w)
    Z = pref[-1]
    Ea = sum(ws[i] * wts_int[i] for i in range(len(ws))) / Z
    target = Ea * ln1u
    Cfull = sum((w / Z) ** 2 for w in ws)
    Ephi = [Decimal(0)] * n
    Elog = [Decimal(0)] * n
    EC = [Decimal(0)] * n
    EH = [Decimal(0)] * n
    rows = [d for d, _ in leaves]
    stack = [(0, len(leaves), 0, Z, Decimal(1))]
    while stack:
        lo, hi, depth, den, prob = stack.pop()
        if depth >= n or lo >= hi:
            continue
        groups = []
        s = lo
        cur = rows[lo][depth]
        for i in range(lo + 1, hi):
            v = rows[i][depth]
            if v != cur:
                groups.append((s, i))
                cur = v
                s = i
        groups.append((s, hi))
        C = Decimal(0)
        H = Decimal(0)
        gw = []
        for a, b in groups:
            w = pref[b] - pref[a]
            gw.append((a, b, w))
            p = w / den
            C += p * p
            if p > 0:
                H -= p * p.ln()
        EC[depth] += prob * C
        Elog[depth] += prob * (-C.ln())
        Ephi[depth] += prob * dec_phi(C, prec)
        EH[depth] += prob * H
        if depth + 1 < n:
            for a, b, w in gw:
                stack.append((a, b, depth + 1, w, prob * (w / den)))
    getcontext().prec = prec
    out = {
        "prec": prec,
        "n": n,
        "D_size": len(leaves),
        "u": str(+u)[:80],
        "Z": str(+Z)[:80],
        "E_a": str(+Ea)[:80],
        "target": str(+target)[:80],
        "C_full": str(+Cfull)[:80],
        "R_phi_dec": str(+(sum(Ephi) - target))[:80],
        "R_phi_float": float(sum(Ephi) - target),
        "R2_dec": str(+(sum(Elog) - target))[:80],
        "R2_float": float(sum(Elog) - target),
        "R_J_dec": str(+(-sum(c.ln() for c in EC) - target))[:80],
        "R_J_float": float(-sum(c.ln() for c in EC) - target),
        "R_full_dec": str(+(-Cfull.ln() - target))[:80],
        "R_full_float": float(-Cfull.ln() - target),
        "HminusL_dec": str(+(sum(EH) - target))[:80],
        "HminusL_float": float(sum(EH) - target),
    }
    if with_levels:
        out["EC_dec"] = [str(c)[:50] for c in EC]
        out["Ephi_dec"] = [str(e)[:50] for e in Ephi]
        out["Elog_dec"] = [str(e)[:50] for e in Elog]
        out["EH_dec"] = [str(e)[:50] for e in EH]
    return out
