#!/usr/bin/env python3
"""w1_lib.py -- independent from-scratch library for Phase 79 Pod E w1.

Objects (written for this member; no imports from other members' code):
  * GF(7) RREF / rank / canonical check / block diagonal
  * exact brute hitting over all 7^rank-1 nonzero codewords (+ staged product check)
  * signed kernel D(K) = {d in {0,+-1}^n : K d^T = 0 mod 7} by
      - full kernel enumeration over free variables (RREF), and
      - meet-in-the-middle over the n coordinate columns.
  * exact Cartesian product D1 x D2 and its weight histogram
  * float sequential-prefix-trie metrics (two independent implementations)
  * high precision Decimal sequential-prefix-trie metrics
  * two-valued collision-constrained entropy minimiser phi(C) (float & Decimal)
Definitions (natural logs):
  u1 = 1/(2 cos(pi/7)), p(d) = u1^wt(d) / Z, target = E[wt] ln(1/u1),
  C_i = collision probability of the next coordinate conditional on the prefix,
  R_phi = sum_i E[phi(C_i)] - target, R2 = sum_i E[-ln C_i] - target,
  R_J = -sum_i ln E[C_i] - target, R_full = -ln(sum_d p(d)^2) - target,
  HminusL = H - target = ln Z (H = Shannon entropy of the weighted D-vector),
  Ea = E[wt], Z = sum_d u1^wt, Cfull = sum_d p(d)^2.
"""
from __future__ import annotations

import itertools
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)


# ---------------------------------------------------------------------------
# GF(7) linear algebra
# ---------------------------------------------------------------------------
def rref_gf7(rows):
    """RREF over F_7.  Returns (RREF list-of-lists, pivot columns)."""
    A = [[int(x) % P for x in row] for row in rows]
    if not A:
        return [], []
    n = len(A[0])
    A = [row for row in A if any(row)]
    r = 0
    piv = []
    for c in range(n):
        pr = None
        for i in range(r, len(A)):
            if A[i][c] % P:
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c] % P, 5, P)
        A[r] = [(v * inv) % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % P:
                f = A[i][c] % P
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank_gf7(K):
    return len(rref_gf7(K)[1])


def is_canonical_rref(K, expected_pivots=None):
    K = [[int(x) % P for x in row] for row in K]
    R, piv = rref_gf7(K)
    ok = (len(R) == len(K)) and (R == K)
    if expected_pivots is not None:
        ok = ok and (piv == list(expected_pivots))
    return ok, piv


def block_diag(Ks):
    """Contiguous direct sum: block_diag(K1,...,Kt), columns in factor order."""
    ns = [len(K[0]) for K in Ks]
    n = sum(ns)
    rows = []
    off = 0
    for K, nj in zip(Ks, ns):
        for row in K:
            rows.append([0] * off + [int(x) % P for x in row] + [0] * (n - off - nj))
        off += nj
    return rows


# ---------------------------------------------------------------------------
# hitting over all nonzero codewords
# ---------------------------------------------------------------------------
def hitting_brute(K, chunk=200000):
    """Exact count over all nonzero coefficients in F_7^rank."""
    R, piv = rref_gf7(K)
    r = len(R)
    n = len(R[0])
    total = 7 ** r - 1
    A = np.array(R, dtype=np.int16)
    bad = 0
    hit_sum = 0
    hit_min = None
    hit_max = None
    for st in range(1, 7 ** r, chunk):
        en = min(st + chunk, 7 ** r)
        idx = np.arange(st, en, dtype=np.int64)
        co = np.empty((len(idx), r), dtype=np.int16)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            co[:, j] = (z % 7).astype(np.int16)
            z //= 7
        V = (co @ A) % 7
        hits = ((V == 3) | (V == 4)).sum(axis=1).astype(np.int64)
        bad += int(np.sum(hits == 0))
        hit_sum += int(hits.sum())
        mn = int(hits.min()); mx = int(hits.max())
        hit_min = mn if hit_min is None else min(hit_min, mn)
        hit_max = mx if hit_max is None else max(hit_max, mx)
    return {"rank": r, "n": n, "nonzero_total": int(total), "bad": int(bad),
            "hit_min": hit_min, "hit_max": hit_max, "hit_sum": int(hit_sum)}


def hitting_staged(K, col_chunks=None, coef_chunk=1000000):
    """Exact hitting count using column stages (prunes survivors early)."""
    R, piv = rref_gf7(K)
    r = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int16)
    if col_chunks is None:
        # roughly 4 stages
        g = max(1, n // 4)
        col_chunks = [(a, min(a + g, n)) for a in range(0, n, g)]
    total = 7 ** r - 1
    bad = 0
    for st in range(1, 7 ** r, coef_chunk):
        en = min(st + coef_chunk, 7 ** r)
        idx = np.arange(st, en, dtype=np.int64)
        co = np.empty((len(idx), r), dtype=np.int16)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            co[:, j] = (z % 7).astype(np.int16)
            z //= 7
        keep = np.ones(len(idx), dtype=bool)
        for a, b in col_chunks:
            if not keep.any():
                break
            V = (co[keep] @ A[:, a:b]) % 7
            ok = ~np.any((V == 3) | (V == 4), axis=1)
            # compact co to surviving rows
            kk = np.flatnonzero(keep)
            keep = np.zeros(len(idx), dtype=bool)
            keep[kk[ok]] = True
        bad += int(keep.sum())
    return {"rank": r, "n": n, "nonzero_total": int(total), "bad": int(bad)}


# ---------------------------------------------------------------------------
# D = kernel over {0,+-1}^n
# ---------------------------------------------------------------------------
def trit_table(m):
    """All vectors in {0,+-1}^m as int8 (row-major base-3 order)."""
    total = 3 ** m
    out = np.empty((total, m), dtype=np.int8)
    idx = np.arange(total, dtype=np.int64)
    for j in range(m - 1, -1, -1):
        out[:, j] = (idx % 3).astype(np.int8) - 1
        idx //= 3
    return out


def D_full_kernel(K, chunk=400000):
    """Full-kernel enumeration by free variables of the RREF.

    Every free coordinate ranges over {0,+-1}; the pivot coordinates are then
    forced (linear solve) and kept iff they too lie in {0,+-1}.  Returns
    (D int8 signed (m,n), wt int8 (m,), stats dict).
    """
    R, piv = rref_gf7(K)
    r = len(R)
    n = len(R[0])
    Rr = np.array(R, dtype=np.int16)
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    coef = Rr[:, free].astype(np.int16)         # r x F
    total_assign = 3 ** F
    out_D = []
    out_w = []
    for st in range(0, total_assign, chunk):
        en = min(st + chunk, total_assign)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((len(idx), F), dtype=np.int8)
        z = idx.copy()
        for j in range(F):
            Xf[:, j] = (z % 3).astype(np.int8) - 1
            z //= 3
        pv = (-(Xf.astype(np.int16) @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        cnt = int(ok.sum())
        if cnt == 0:
            continue
        X = np.zeros((cnt, n), dtype=np.int8)
        X[:, free] = Xf[ok]
        pvo = pv[ok]
        ps = np.where(pvo == 6, -1, pvo).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = ps[:, i]
        out_D.append(X)
        out_w.append((X != 0).sum(axis=1).astype(np.int8))
    if out_D:
        D = np.vstack(out_D)
        wt = np.concatenate(out_w)
    else:
        D = np.zeros((0, n), dtype=np.int8)
        wt = np.zeros(0, dtype=np.int8)
    return D, wt, {"free_vars": F, "assignments": int(total_assign)}


def D_mitm(K, split=None):
    """Independent MITM over coordinate columns.  Returns (D, wt)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    if split is None:
        split = n // 2
    a = split
    b = n - a
    left = trit_table(a)
    right = trit_table(b)
    lmod = np.where(left == -1, 6, left).astype(np.int16)
    rmod = np.where(right == -1, 6, right).astype(np.int16)
    SL = (lmod @ K[:, :a].T.astype(np.int16)) % 7
    SR = (rmod @ K[:, a:].T.astype(np.int16)) % 7
    pw = (P ** np.arange(r - 1, -1, -1)).astype(np.int64)
    lkey = ((-SL) % 7).astype(np.int64) @ pw
    rkey = SR.astype(np.int64) @ pw
    order = np.argsort(rkey, kind="stable")
    rs = rkey[order]
    lo = np.searchsorted(rs, lkey, side="left")
    hi = np.searchsorted(rs, lkey, side="right")
    counts = hi - lo
    total = int(counts.sum())
    if total == 0:
        return np.zeros((0, n), dtype=np.int8), np.zeros(0, dtype=np.int8)
    li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
    starts = lo[li]
    offs = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
    ridx = order[starts + offs]
    D = np.hstack([left[li].astype(np.int8), right[ridx].astype(np.int8)])
    wt = ((left != 0).sum(axis=1).astype(np.int16)[li]
          + (right != 0).sum(axis=1).astype(np.int16)[ridx]).astype(np.int8)
    return D, wt


def cartesian_D(D1, D2):
    """D1 x D2 with columns concatenated (rows: outer D1, inner D2)."""
    m1, n1 = D1.shape
    m2, n2 = D2.shape
    out = np.empty((m1 * m2, n1 + n2), dtype=np.int8)
    out[:, :n1] = np.repeat(D1, m2, axis=0)
    out[:, n1:] = np.tile(D2, (m1, 1))
    return out


def weight_hist(D_or_wt, n=None):
    wt = D_or_wt
    if getattr(wt, "ndim", 1) == 2:
        wt = (wt != 0).sum(axis=1)
    if n is None:
        n = int(wt.max()) if len(wt) else 0
    return np.bincount(wt.astype(np.int64), minlength=n + 1)


def byte_set(D):
    return {row.tobytes() for row in np.ascontiguousarray(D)}


def rows_in_kernel(D, K):
    """Boolean all rows d satisfy K d^T = 0 mod 7 (chunked)."""
    K = np.asarray(K, dtype=np.int64) % P
    ok = True
    for st in range(0, len(D), 200000):
        d = D[st:st + 200000].astype(np.int16)
        syn = (d @ K.T.astype(np.int16)) % 7
        if np.any(syn):
            return False
    return True


# ---------------------------------------------------------------------------
# phi(C)
# ---------------------------------------------------------------------------
def phi_scalar(C):
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return LN7
    best = float("inf")
    for m in range(2, 8):
        V = C - 1.0 / m
        if V < -1e-13:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            dd = math.sqrt(V * l / (k * m)) if (k * m) else 0.0  # delta = b-1/m
            a = 1.0 / m - (k / l) * dd
            b = 1.0 / m + dd
            if a < -1e-12 or b <= 0.0:
                continue
            a = max(0.0, a)
            H = -k * b * math.log(b)
            if a > 0.0:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        raise ValueError("phi failed C=%r" % C)
    return best


def phi_vec(C):
    C = np.asarray(C, dtype=np.float64)
    best = np.full(C.shape, np.inf)
    hi = C >= 1.0
    lo = C <= 1.0 / 7.0
    best[hi] = 0.0
    best[lo] = LN7
    mid = ~(hi | lo)
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            V = C - 1.0 / m
            ok = mid & (V >= -1e-13)
            Vp = np.maximum(V, 0.0)
            delta = np.sqrt(Vp * l / (k * m))
            b = 1.0 / m + delta
            a = 1.0 / m - (k / l) * delta
            ok &= (a >= -1e-12) & (b > 0)
            a2 = np.maximum(a, 0.0)
            safe = np.where(a2 > 0, a2, 1.0)
            ent = -k * b * np.log(b) - l * np.where(a2 > 0, a2 * np.log(safe), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    return best


def dec_u(prec=110):
    getcontext().prec = prec
    x = Decimal("0.5549581320873711914221948")
    for _ in range(200):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return +x


def phi_dec(C, ln7=None):
    if ln7 is None:
        ln7 = Decimal(7).ln()
    if C >= 1:
        return Decimal(0)
    if C <= Decimal(1) / 7:
        return ln7
    prec = getcontext().prec
    tol = Decimal(10) ** (-(prec - 20))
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
        raise ValueError("phi_dec failed C=%r" % C)
    return best


# ---------------------------------------------------------------------------
# float trie stats: vectorized
# ---------------------------------------------------------------------------
def trie_stats_vec(D, wt=None, order=None):
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if order is not None:
        D = D[:, order]
    if wt is None:
        wt = (D != 0).sum(axis=1)
    wt = np.asarray(wt, dtype=np.float64)
    W = U1 ** wt
    Z = float(W.sum())
    p = (W / Z).astype(np.float64)
    Ea = float(np.dot(p, wt))
    target = Ea * LN1U
    Cfull = float(np.dot(p, p))
    EC = np.zeros(n); EL = np.zeros(n); EP = np.zeros(n); EH = np.zeros(n)
    code = np.zeros(m, dtype=np.int64)
    uniq_prev = np.zeros(1, dtype=np.int64)
    mass_prev = np.ones(1, dtype=np.float64)
    for L in range(1, n + 1):
        code = code * 3 + (D[:, L - 1].astype(np.int64) + 1)
        uniq, inv = np.unique(code, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent_codes = uniq // 3
        idx = np.searchsorted(uniq_prev, parent_codes)
        ratio = mass / mass_prev[idx]
        C_par = np.bincount(idx, weights=ratio * ratio, minlength=len(uniq_prev)).astype(np.float64)
        mprev = mass_prev
        EC[L - 1] = float(np.sum(mprev * C_par))
        EL[L - 1] = float(np.sum(mprev * (-np.log(C_par))))
        EP[L - 1] = float(np.sum(mprev * phi_vec(C_par)))
        EH[L - 1] = float(np.sum(mass * (-np.log(ratio))))
        code = uniq[inv]
        uniq_prev = uniq
        mass_prev = mass
    return {
        "D": int(m), "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        "R_phi": float(EP.sum() - target),
        "R2": float(EL.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(EH.sum() - target),
        "EC": EC.tolist(), "EL": EL.tolist(), "EP": EP.tolist(), "EH": EH.tolist(),
    }


def trie_stats_dict(D, wt=None, order=None):
    """Second float implementation: explicit group splitting / dict buckets."""
    D = np.asarray(D, dtype=np.int8)
    if order is not None:
        D = D[:, order]
    m, n = D.shape
    if wt is None:
        wt = (D != 0).sum(axis=1)
    wt = np.asarray(wt, dtype=np.float64)
    W = U1 ** wt
    Z = float(W.sum())
    p = (W / Z).astype(np.float64)
    Ea = float(np.dot(p, wt))
    target = Ea * LN1U
    Cfull = float(np.dot(p, p))
    EC = np.zeros(n); EL = np.zeros(n); EP = np.zeros(n); EH = np.zeros(n)
    groups = [(np.arange(m), 1.0)]
    for lev in range(n):
        newgroups = []
        ec = el = ep = eh = 0.0
        digs = D[:, lev]
        for idxs, pm in groups:
            d = digs[idxs]
            child_masses = []
            for val in (-1, 0, 1):
                sel = idxs[d == val]
                if len(sel):
                    mm = float(p[sel].sum())
                    child_masses.append((sel, mm))
            C = 0.0
            for sel, mm in child_masses:
                q = mm / pm
                C += q * q
                eh -= mm * math.log(q)
                newgroups.append((sel, mm))
            ec += pm * C
            el += pm * (-math.log(C))
            ep += pm * phi_scalar(C)
        EC[lev] = ec; EL[lev] = el; EP[lev] = ep; EH[lev] = eh
        groups = newgroups
    return {
        "D": int(m), "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        "R_phi": float(EP.sum() - target),
        "R2": float(EL.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(EH.sum() - target),
        "EC": EC.tolist(), "EL": EL.tolist(), "EP": EP.tolist(), "EH": EH.tolist(),
    }


# ---------------------------------------------------------------------------
# Decimal trie stats
# ---------------------------------------------------------------------------
def trie_stats_decimal(D, prec=110, order=None, u_dec=None):
    """High precision sequential-prefix-trie metrics (Decimal)."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is not None:
        D = D[:, order]
    u = u_dec if u_dec is not None else dec_u(prec)
    ln1u = -u.ln()
    wt = (D != 0).sum(axis=1).astype(np.int64)
    upow = [Decimal(1)]
    for _ in range(n):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [x / Z for x in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    dig = (D + 1).astype(np.int64).tolist()
    ln_cache = {}
    phi_cache = {}
    ln7 = Decimal(7).ln()

    def dln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dphi(x):
        v = phi_cache.get(x)
        if v is None:
            v = phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    groups = [(list(range(m)), Decimal(1))]
    EC = []; EL = []; EP = []; EH = []
    for lev in range(n):
        newgroups = []
        ec = Decimal(0); el = Decimal(0); ep = Decimal(0); eh = Decimal(0)
        for idxs, pm in groups:
            b = [[], [], []]
            for r in idxs:
                b[dig[r][lev]].append(r)
            ms = [sum((p[r] for r in bb), Decimal(0)) for bb in b if bb]
            C = Decimal(0)
            for bb, mm in zip([bb for bb in b if bb], ms):
                q = mm / pm
                C += q * q
                eh -= mm * dln(q)
                newgroups.append((bb, mm))
            ec += pm * C
            el += pm * (-dln(C))
            ep += pm * dphi(C)
        EC.append(ec); EL.append(el); EP.append(ep); EH.append(eh)
        groups = newgroups
    Cfull = sum((x * x for x in p), Decimal(0))
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = -sum((dln(x) for x in EC), Decimal(0)) - target
    Rfull = -dln(Cfull) - target
    HL = sum(EH, Decimal(0)) - target
    return {
        "D": int(m), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "C_full": Cfull, "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
        "HminusL": HL, "EC": EC, "EL": EL, "EP": EP, "EH": EH,
    }


def dec_str(x, digits=60):
    return format(x, "." + str(digits) + "g")


def json_clean(o):
    if isinstance(o, dict):
        return {str(k): json_clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_clean(v) for v in o]
    if isinstance(o, Decimal):
        return dec_str(o, 80)
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o
