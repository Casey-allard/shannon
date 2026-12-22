#!/usr/bin/env python3
"""c7-e-w3 Phase 66 independent helper library.

Own code for Phase 66 (extends the Phase 65 w3 evaluator design): GF(7)
linear algebra, exact D enumeration (MITM, syndrome DP, full 3^n scan),
brute-force hitting, product construction, Cartesian-product D,
and double/Decimal sequential-trie metrics.
"""
import itertools
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)


# ---------------------------------------------------------------------------
# GF(7)
# ---------------------------------------------------------------------------
def inv7(x):
    x %= P
    assert x
    return pow(x, 5, P)


def rref_gf7(rows, ncols):
    A = [[int(v) % P for v in r] for r in rows]
    A = [r for r in A if any(r)]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] % P), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = inv7(A[r][c])
        A[r] = [(v * iv) % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % P:
                f = A[i][c] % P
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank_gf7(rows, ncols):
    return len(rref_gf7(rows, ncols)[1])


# ---------------------------------------------------------------------------
# Block-diagonal product of row generators
# ---------------------------------------------------------------------------
def block_product(factor_rows):
    """factor_rows = list of row-lists K_i (r_i x n_i). Return block-diag rows."""
    ns = [len(K[0]) for K in factor_rows]
    total = sum(ns)
    out = []
    off = 0
    for K, ni in zip(factor_rows, ns):
        for row in K:
            out.append([int(v) % P for v in row] + [0] * (total - off - ni))
        # pad left instead: rebuild cleanly
        off += ni
    # The loop above padded right only; rebuild properly.
    out = []
    off = 0
    for K, ni in zip(factor_rows, ns):
        left = [0] * off
        right = [0] * (total - off - ni)
        for row in K:
            out.append(left + [int(v) % P for v in row] + right)
        off += ni
    return out


# ---------------------------------------------------------------------------
# D = K^perp cap {0,+-1}^n enumeration
# ---------------------------------------------------------------------------
def mitm_D(K):
    """Exact meet-in-the-middle D enumeration (splits n//2 + rest)."""
    K = np.array(K, dtype=np.int64) % P
    d, n = K.shape
    n1 = n // 2
    n2 = n - n1
    left = np.array(list(itertools.product((0, 1, -1), repeat=n1)), dtype=np.int64)
    right = np.array(list(itertools.product((0, 1, -1), repeat=n2)), dtype=np.int64)
    Lm = np.where(left == -1, 6, left) % P
    Rm = np.where(right == -1, 6, right) % P
    Ls = (Lm @ K[:, :n1].T) % P
    Rs = (Rm @ K[:, n1:].T) % P
    pw = np.array([P ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    Lkey = Ls @ pw
    Rkey = Rs @ pw
    buckets = {}
    for j, key in enumerate(Rkey.tolist()):
        buckets.setdefault(key, []).append(j)
    rows = []
    for i in range(len(Ls)):
        tgt = int(((-Ls[i]) % P) @ pw)
        for j in buckets.get(tgt, []):
            rows.append(np.concatenate([left[i], right[j]]))
    if not rows:
        return np.zeros((0, n), dtype=np.int64)
    return np.array(rows, dtype=np.int64)


def full_box_scan(K, chunk=200000):
    """Scan all 3^n vectors in {0,+-1}^n; return exact D set and wall time."""
    import time
    K = np.array(K, dtype=np.int16) % P
    r, n = K.shape
    total = 3 ** n
    found = []
    t0 = time.time()
    # base-3 digit table for chunks built from integer indices
    for start in range(0, total, chunk):
        end = min(total, start + chunk)
        idx = np.arange(start, end, dtype=np.int64)
        D = np.empty((end - start, n), dtype=np.int16)
        x = idx.copy()
        for j in range(n - 1, -1, -1):
            digit = x % 3
            D[:, j] = np.where(digit == 2, -1, digit)
            x //= 3
        syn = (D @ K.T) % P
        mask = np.all(syn == 0, axis=1)
        if mask.any():
            # keep signed {-1,0,1} entries (do not reduce mod 7)
            found.append(D[mask].astype(np.int8))
    if found:
        out = np.concatenate(found, axis=0).astype(np.int8)
    else:
        out = np.zeros((0, n), dtype=np.int8)
    return out, time.time() - t0


def syndrome_dp(K, with_hist=False):
    """Exact count (and optional weight histogram) of D via DP over F7^r syndromes."""
    K = np.array(K, dtype=np.int64) % P
    r, n = K.shape
    if r > 7:
        raise ValueError("syndrome DP restricted to rank <= 7 in this helper")
    M = P ** r
    pw = np.array([P ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    idx = np.arange(M, dtype=np.int64)
    digs = np.empty((M, r), dtype=np.int8)
    x = idx.copy()
    for i in range(r - 1, -1, -1):
        digs[:, i] = x % P
        x //= P
    if with_hist:
        dp = np.zeros((n + 1, M), dtype=np.int64)
        dp[0, 0] = 1
    else:
        dp = np.zeros(M, dtype=np.int64)
        dp[0] = 1
    for j in range(n):
        col = K[:, j].astype(np.int8)
        plus = (((digs + col) % P).astype(np.int64) @ pw)
        minus = (((digs - col) % P).astype(np.int64) @ pw)
        if with_hist:
            new = dp.copy()
            for w in range(j + 1):
                src = dp[w]
                if src.any():
                    new[w + 1, plus] += src
                    new[w + 1, minus] += src
            dp = new
        else:
            new = dp.copy()
            new[plus] += dp
            new[minus] += dp
            dp = new
    if with_hist:
        hist = dp[:, 0].astype(object)
        return int(dp[:, 0].sum()), [int(v) for v in hist.tolist()]
    return int(dp[0])


def weight_hist(D):
    w = np.count_nonzero(D, axis=1)
    n = D.shape[1]
    return {str(k): int(v) for k, v in zip(*np.unique(w, return_counts=True))}, [int(v) for v in np.bincount(w, minlength=n + 1)]


def hist_convolution(hists):
    out = np.array(hists[0], dtype=np.int64)
    for h in hists[1:]:
        out = np.convolve(out, np.array(h, dtype=np.int64))
    return out


# ---------------------------------------------------------------------------
# Hitting: every nonzero codeword has a coordinate in {3,4} = {+-3}
# ---------------------------------------------------------------------------
def brute_hitting(K, chunk=50000):
    import time
    K = np.array(K, dtype=np.int64) % P
    r, n = K.shape
    total = P ** r - 1
    bad = 0
    hits_min = 10 ** 9
    hits_max = 0
    hits_sum = 0
    t0 = time.time()
    start = 1
    while start <= total:
        end = min(total + 1, start + chunk)
        idx = np.arange(start, end, dtype=np.int64)
        msgs = np.empty((len(idx), r), dtype=np.int8)
        x = idx.copy()
        for j in range(r - 1, -1, -1):
            msgs[:, j] = x % P
            x //= P
        V = (msgs.astype(np.int64) @ K) % P
        hit = (V == 3) | (V == 4)
        h = hit.sum(axis=1)
        bad += int((h == 0).sum())
        hits_min = min(hits_min, int(h.min()))
        hits_max = max(hits_max, int(h.max()))
        hits_sum += int(h.sum())
        start = end
    return {
        "nonzero_words": int(total),
        "bad": int(bad),
        "hitting_all": bool(bad == 0),
        "hits_per_word_min": int(hits_min),
        "hits_per_word_max": int(hits_max),
        "hits_per_word_mean": float(hits_sum / total),
        "wall_s": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Cartesian product D from factor D arrays / histograms
# ---------------------------------------------------------------------------
def cartesian_D(Ds):
    out = np.asarray(Ds[0], dtype=np.int8)
    for D in Ds[1:]:
        b = np.asarray(D, dtype=np.int8)
        a = out
        new = np.empty((len(a) * len(b), a.shape[1] + b.shape[1]), dtype=np.int8)
        new[:, : a.shape[1]] = np.repeat(a, len(b), axis=0)
        new[:, a.shape[1] :] = np.tile(b, (len(a), 1))
        out = new
    return out


# ---------------------------------------------------------------------------
# phi(C): minimum Shannon entropy on 7 symbols with sum r_j^2 = C
# ---------------------------------------------------------------------------
def phi_vec(C, ln=math.log, sqrt=math.sqrt):
    C = np.asarray(C, dtype=float)
    shape = C.shape
    Cf = C.reshape(-1)
    best = np.full(Cf.shape, np.inf)
    for m in range(1, 8):
        hit = np.abs(Cf - 1.0 / m) < 1e-14
        best = np.where(hit, np.minimum(best, math.log(m) if m > 1 else 0.0), best)
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            val = m * Cf - 1.0
            ok = val >= -1e-14
            vals = np.where(ok, np.maximum(val, 0.0), 0.0)
            dd = np.sqrt(vals / (k * l))
            a = (1.0 - k * dd) / m
            b = a + dd
            good = ok & (a >= -1e-13) & (b > 0)
            aa = np.where(a < 0, 0.0, a)
            bb = np.where(good, b, 1.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                H = -k * bb * np.log(bb) - l * np.where(aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.where(good, np.minimum(best, H), best)
    best = np.where(Cf >= 1.0 - 1e-15, 0.0, best)
    best = np.where(Cf <= 1.0 / 7.0 + 1e-15, math.log(7), best)
    return best.reshape(shape)


def trie_metrics(D, order=None, phi_fn=None, u=U1, ln1u=LN1U):
    """Double-precision sequential trie metrics from box-dual D."""
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    wt = np.sum(D != 0, axis=1).astype(float)
    logu = math.log(u)
    w = np.exp(wt * logu)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt))
    target = Ea * ln1u
    dig = (D[:, order] + 1).astype(np.int64)
    pref = np.zeros(m, dtype=np.int64)
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    EH = np.zeros(n)
    phi_fn = phi_fn or (lambda C: phi_vec(C))
    for i in range(n):
        pair = pref * 3 + dig[:, i]
        uniq, inv = np.unique(pair, return_inverse=True)
        mass = np.bincount(inv, weights=p)
        parent_codes, pinv = np.unique(uniq // 3, return_inverse=True)
        pmass = np.bincount(pinv, weights=mass)
        C = np.bincount(pinv, weights=(mass / pmass[pinv]) ** 2)
        EC[i] = float(pmass @ C)
        EL[i] = float(pmass @ (-np.log(C)))
        EP[i] = float(pmass @ np.asarray(phi_fn(C), dtype=float))
        EH[i] = float(-(mass * np.log(mass / pmass[pinv])).sum())
        pref = pair
    Cfull = float(np.dot(p, p))
    return {
        "D_size": int(m),
        "n": int(n),
        "order": [int(x) for x in order],
        "Z": Z,
        "Ea": Ea,
        "target": target,
        "C_full": Cfull,
        "EC": EC.tolist(),
        "EL_levels": EL.tolist(),
        "Ephi_levels": EP.tolist(),
        "EH_levels": EH.tolist(),
        "R2": float(EL.sum() - target),
        "R_phi": float(EP.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(EH.sum() - target),
    }


# ---------------------------------------------------------------------------
# High-precision Decimal arithmetic
# ---------------------------------------------------------------------------
def dec_u(prec=70):
    getcontext().prec = prec
    x = Decimal("0.5549581320873712")
    for _ in range(80):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return +x


def _dec_atan(x, prec):
    getcontext().prec = prec
    x = Decimal(x)
    term = x
    total = x
    k = 1
    eps = Decimal(10) ** (-(prec + 2))
    x2 = x * x
    while True:
        term = -term * x2
        add = term / (2 * k + 1)
        if abs(add) < eps:
            break
        total += add
        k += 1
    return total


def _dec_pi(prec=80):
    getcontext().prec = prec
    return +(16 * _dec_atan(Decimal(1) / 5, prec) - 4 * _dec_atan(Decimal(1) / 239, prec))


def _dec_cos(x, prec=80):
    getcontext().prec = prec
    x = Decimal(x)
    term = Decimal(1)
    total = Decimal(1)
    k = 1
    eps = Decimal(10) ** (-(prec + 2))
    x2 = x * x
    while True:
        term = -term * x2 / ((2 * k - 1) * (2 * k))
        if abs(term) < eps:
            break
        total += term
        k += 1
    return +total


def dec_u_trig(prec=80):
    getcontext().prec = prec
    pi = _dec_pi(prec)
    c = _dec_cos(pi / 7, prec)
    return +(Decimal(1) / (2 * c))


def phi_dec(C):
    getcontext().prec = max(getcontext().prec, 70)
    if C >= 1:
        return Decimal(0)
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        return ln7
    best = None
    for m in range(1, 8):
        if abs(C - Decimal(1) / m) < Decimal("1e-55"):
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
        raise ValueError("phi_dec failed for C=%r" % (C,))
    return best


def trie_metrics_dec(D, order=None, prec=70, u_dec=None, phi_cache=None):
    """High-precision sequential trie metrics (prefix integer codes, cache)."""
    getcontext().prec = prec
    D = np.asarray(D)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    u = u_dec if u_dec is not None else dec_u(prec)
    ln1u = -(u.ln())
    wt = np.count_nonzero(D, axis=1)
    upow = [Decimal(1)]
    for _ in range(n + 1):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [x / Z for x in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    dig = (D[:, order].astype(np.int16) + 1)
    pref = np.zeros(m, dtype=np.int64)
    if phi_cache is None:
        phi_cache = {}
    EC = []
    EL = []
    EP = []
    EH = []
    for i in range(n):
        pair = pref * 3 + dig[:, i].astype(np.int64)
        mass = {}
        for code, pi in zip(pair.tolist(), p):
            mass[code] = mass.get(code, Decimal(0)) + pi
        bypar = {}
        for code, v in mass.items():
            bypar.setdefault(code // 3, []).append(v)
        ec = Decimal(0)
        el = Decimal(0)
        ep = Decimal(0)
        eh = Decimal(0)
        for vals in bypar.values():
            pm = sum(vals, Decimal(0))
            C = sum(((v / pm) ** 2 for v in vals), Decimal(0))
            ec += pm * C
            el += pm * (-C.ln())
            if C in phi_cache:
                ph = phi_cache[C]
            else:
                ph = phi_dec(C)
                phi_cache[C] = ph
            ep += pm * ph
            for v in vals:
                q = v / pm
                eh -= v * q.ln()
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        pref = pair
    Cfull = sum((pi * pi for pi in p), Decimal(0))
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = -sum((x.ln() for x in EC), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    HL = sum(EH, Decimal(0)) - target
    return {
        "D_size": int(m),
        "n": int(n),
        "order": [int(x) for x in order],
        "Z": Z,
        "Ea": Ea,
        "target": target,
        "C_full": Cfull,
        "EC": EC,
        "EL_levels": EL,
        "Ephi_levels": EP,
        "EH_levels": EH,
        "R2": R2,
        "R_phi": Rphi,
        "R_J": RJ,
        "R_full": Rfull,
        "HminusL": HL,
    }


def sum_dec_metrics(ms):
    """Exact componentwise sums of factor Decimal metric dicts."""
    def s(key):
        return sum((m[key] for m in ms), Decimal(0))
    return {
        "Z": math.prod(1 for _ in []) if False else None,
        "R2": s("R2"),
        "R_phi": s("R_phi"),
        "R_J": s("R_J"),
        "R_full": s("R_full"),
        "HminusL": s("HminusL"),
        "Ea": s("Ea"),
        "target": s("target"),
    }
