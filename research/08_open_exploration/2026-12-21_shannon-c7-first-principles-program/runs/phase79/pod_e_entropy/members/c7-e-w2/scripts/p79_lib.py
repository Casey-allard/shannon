#!/usr/bin/env python3
"""Independent (w2) exact/Decimal verification library for Phase-79 additive
lattice products from the current n21 D7721 factor.

No prior-phase script is imported.  The only shared definitions are the
mathematical formulas (u1, phi/trie statistics, mod-7 RREF) stated in the
Phase-79 brief and prior phase reports.  Three independent kernel-D solvers
are implemented: exact RREF free-variable enumeration, meet-in-the-middle,
and an F7 syndrome DP histogram.  Metrics are evaluated both in float64 and
in high-precision Decimal.
"""
from __future__ import annotations

import decimal
import math
from decimal import Decimal
from functools import lru_cache

import numpy as np

MOD = 7
INV7 = pow(7, 5, 7)


# ---------------------------------------------------------------------------
# high precision u1 = 1 / (2 cos(pi/7)); x=2cos(pi/7) is the largest root of
# x^3 - x^2 - 2x + 1 = 0, so no transcendental cos/pi evaluation is needed.
# ---------------------------------------------------------------------------
def decimal_u1(prec=140):
    old = decimal.getcontext().prec
    decimal.getcontext().prec = prec + 25
    try:
        x = Decimal("1.8019377358048383")
        for _ in range(30):
            fx = x * x * x - x * x - 2 * x + 1
            dfx = 3 * x * x - 2 * x - 2
            x = x - fx / dfx
        res = x * x * x - x * x - 2 * x + 1
        if abs(res) > Decimal(10) ** (-(prec + 10)):
            raise AssertionError("u1 Newton did not converge")
        u = 1 / x
        ln1u = x.ln()  # ln(1/u1) = ln(x)
        decimal.getcontext().prec = prec
        out = (+u, +ln1u)
    finally:
        decimal.getcontext().prec = max(old, prec)
    return out


# ---------------------------------------------------------------------------
# linear algebra over F7
# ---------------------------------------------------------------------------
def rref(rows, n=None):
    if n is None:
        n = len(rows[0])
    A = [[int(v) % MOD for v in r] for r in rows if any(int(v) % MOD for v in r)]
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, len(A)):
            if A[i][c] % MOD:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % MOD, 5, MOD)
        A[r] = [(v * inv) % MOD for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % MOD:
                f = A[i][c] % MOD
                A[i] = [(A[i][j] - f * A[r][j]) % MOD for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def block_diag(Ks):
    n = sum(len(K[0]) for K in Ks)
    rows = []
    off = 0
    for K in Ks:
        for r in K:
            rows.append([0] * off + [int(x) % MOD for x in r] + [0] * (n - off - len(r)))
        off += len(K[0])
    return rows


# ---------------------------------------------------------------------------
# D solvers (all exact integer arithmetic)
# ---------------------------------------------------------------------------
def kernel_free_enum(K, chunk=500000):
    """Enumerate all x in {-1,0,1}^n with Kx=0 mod7 via RREF free vars."""
    R, piv = rref(K)
    rk = len(R)
    n = len(R[0])
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    coef = np.array([[R[i][c] for c in free] for i in range(rk)], dtype=np.int64)
    A = np.array(R, dtype=np.int64)
    out = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        po = pv[ok]
        po = np.where(po == 6, -1, po).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = po[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        out.append(X)
    D = np.vstack(out) if out else np.zeros((0, n), dtype=np.int8)
    return D, R, piv, free


def ternary_matrix(d):
    m = 3 ** d
    idx = np.arange(m, dtype=np.int64)
    X = np.empty((m, d), dtype=np.int8)
    for j in range(d):
        X[:, j] = (idx % 3 - 1).astype(np.int8)
        idx //= 3
    return X


def _syndrome_codes_and_complements(X, Kpart, rk):
    """Return base-7 syndrome code and its additive complement code."""
    S = (X.astype(np.int16) @ np.asarray(Kpart, dtype=np.int16).T) % 7
    pw = np.array([7 ** i for i in range(rk)], dtype=np.int64)
    codes = S.astype(np.int64) @ pw
    Scomp = (7 - S) % 7
    comp = Scomp.astype(np.int64) @ pw
    return codes, comp


def kernel_mitm(K, split=None, return_set=False):
    """Meet-in-the-middle exact solve/count of Kx=0, x in {-1,0,1}^n.

    splits columns into left/right halves; matches syndrome(left) with
    -syndrome(right).  If return_set, returns the exact set of D vectors
    (all solutions) as an (D,n) int8 array; otherwise returns the count.
    """
    R, piv = rref(K)
    rk = len(R)
    n = len(R[0])
    if split is None:
        split = n // 2
    KL = [row[:split] for row in R]
    KR = [row[split:] for row in R]
    XL = ternary_matrix(split)
    XR = ternary_matrix(n - split)
    cL, _ = _syndrome_codes_and_complements(XL, KL, rk)
    _, compR = _syndrome_codes_and_complements(XR, KR, rk)
    states = 7 ** rk
    if not return_set:
        counts = np.bincount(cL, minlength=states).astype(np.int64)
        return int(counts[compR].sum())
    # retrieve the exact matched pairs
    order = np.argsort(cL, kind="stable")
    sc = cL[order]
    lo = np.searchsorted(sc, compR, side="left")
    hi = np.searchsorted(sc, compR, side="right")
    total = int((hi - lo).sum())
    out = np.empty((total, n), dtype=np.int8)
    pos = 0
    for j in range(len(XR)):
        a, b = int(lo[j]), int(hi[j])
        if b > a:
            li = order[a:b]
            cnt = b - a
            out[pos:pos + cnt, :split] = XL[li]
            out[pos:pos + cnt, split:] = XR[j]
            pos += cnt
    assert pos == total
    return out


def kernel_dp_count(K):
    """Exact number of x in {-1,0,1}^n with Kx=0 mod7 via F7 syndrome DP."""
    R, piv = rref(K)
    rk = len(R)
    n = len(R[0])
    states = 7 ** rk
    # all syndrome vectors (states x rk) int16
    idx = np.arange(states, dtype=np.int64)
    S = np.empty((states, rk), dtype=np.int16)
    for i in range(rk):
        S[:, i] = idx % 7
        idx //= 7
    pw = np.array([7 ** i for i in range(rk)], dtype=np.int64)
    dp = np.zeros(states, dtype=np.int64)
    dp[0] = 1
    A = np.array(R, dtype=np.int64)
    for col in range(n):
        colv = A[:, col] % 7
        ndp = dp.copy()
        for a in (1, 6):
            T = (S + a * colv[None, :]) % 7
            code = T.astype(np.int64) @ pw
            ndp[code] += dp
        dp = ndp
    return int(dp[0])


def hit_check(K, chunk=400000):
    """Exact count of nonzero rowspace codewords with/without coordinate 3 or4."""
    R, piv = rref(K)
    rk = len(R)
    A = np.array(R, dtype=np.int16)
    total = 7 ** rk
    bad = 0
    hit = 0
    for st in range(1, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        cs = np.empty((en - st, rk), dtype=np.int16)
        t = idx.copy()
        for j in range(rk):
            cs[:, j] = t % 7
            t //= 7
        co = (cs.astype(np.int16) @ A) % 7
        h = np.any((co == 3) | (co == 4), axis=1)
        bad += int(np.sum(~h))
        hit += int(np.sum(h))
    return {"rank": rk, "nonzero_total": int(total - 1), "bad": int(bad),
            "hit": int(hit), "all_hit": bad == 0}


# ---------------------------------------------------------------------------
# float metrics
# ---------------------------------------------------------------------------
U1 = 1 / (2 * math.cos(math.pi / 7))
LN1U = math.log(1 / U1)


def phi_float(C):
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1 / 7:
        return math.log(7)
    best = 1e9
    for m in range(2, 8):
        V = C - 1 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            db = math.sqrt(V * (m - k) / (k * m))
            da = math.sqrt(V * k / ((m - k) * m))
            b = 1 / m + db
            a = 1 / m - da
            if a < -1e-12:
                continue
            a = max(0.0, a)
            ent = -k * b * math.log(b) - (m - k) * (a * math.log(a) if a > 0 else 0.0)
            if ent < best:
                best = ent
    return best


def stats_float(D, n):
    D = np.asarray(D, dtype=np.int8)
    wt = np.count_nonzero(D, axis=1).astype(np.int64)
    W = U1 ** wt.astype(float)
    Z = float(W.sum())
    p = W / Z
    mu = float(np.dot(p, wt))
    target = mu * LN1U
    # trie
    codes = np.zeros(len(D), dtype=np.int64)
    prev = {0: 1.0}
    EC = []
    EL = []
    EP = []
    for L in range(1, n + 1):
        codes = codes * 3 + (D[:, L - 1].astype(np.int64) + 1)
        # group mass by prefix code
        uniq, inv = np.unique(codes, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        par = uniq // 3
        # group child masses by parent (uniq is sorted, parents nondecreasing)
        ECv = 0.0
        ELv = 0.0
        EPv = 0.0
        j = 0
        while j < len(uniq):
            pc = int(par[j])
            k = j + 1
            while k < len(uniq) and int(par[k]) == pc:
                k += 1
            m = prev[pc]
            cm = mass[j:k]
            C = float(np.sum((cm / m) ** 2))
            ECv += m * C
            if C > 0.0:
                ELv += m * (-math.log(C))
            EPv += m * phi_float(C)
            j = k
        # rebuild prev efficiently
        prev = {int(u): float(mm) for u, mm in zip(uniq, mass)}
        EC.append(ECv)
        EL.append(ELv)
        EP.append(EPv)
    cf = float(np.dot(p, p))
    return {
        "n": n, "D_size": int(len(D)), "Z": float(Z), "Ea": float(mu),
        "target": float(target), "Cfull": float(cf),
        "Rphi": float(sum(EP) - target), "R2": float(sum(EL) - target),
        "RJ": float(sum(-math.log(x) for x in EC) - target),
        "Rfull": float(-math.log(cf) - target),
        "HminusL": float(math.log(Z)),
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL],
        "EP": [float(x) for x in EP],
    }


# ---------------------------------------------------------------------------
# high precision Decimal metrics
# ---------------------------------------------------------------------------
def make_decimal_state(prec=140):
    u1, ln1u = decimal_u1(prec)
    ctx = decimal.getcontext()
    ctx.prec = prec
    return u1, ln1u


def phi_decimal(C):
    """phi(C) at the current Decimal precision (same formula as prior phases)."""
    D = Decimal
    one = D(1)
    if C >= one:
        return D(0)
    if C <= one / D(7):
        return D(7).ln()
    best = None
    tiny = D(10) ** (-decimal.getcontext().prec + 15)
    for m in range(2, 8):
        V = C - one / D(m)
        if V < -tiny:
            continue
        if V < 0:
            V = D(0)
        for k in range(1, m):
            db = (V * D(m - k) / D(k * m)).sqrt()
            da = (V * D(k) / D((m - k) * m)).sqrt()
            b = one / D(m) + db
            a = one / D(m) - da
            if a < -tiny:
                continue
            if a < 0:
                a = D(0)
            ent = -D(k) * b * b.ln()
            if a > 0:
                ent -= D(m - k) * a * a.ln()
            if best is None or ent < best:
                best = ent
    return best if best is not None else D(0)


def stats_decimal(D, n, u1, ln1u, verbose=False):
    """Full trie statistics in Decimal.  D: (m,n) int8 array."""
    D = np.asarray(D, dtype=np.int8)
    D = D.tolist()
    m = len(D)
    weights_int = [sum(1 for x in row if x) for row in D]
    upow = [Decimal(1)]
    for _ in range(n):
        upow.append(upow[-1] * u1)
    W = [upow[w] for w in weights_int]
    Z = sum(W, Decimal(0))
    p = [w / Z for w in W]
    Ea = sum((pi * wi for pi, wi in zip(p, weights_int)), Decimal(0))
    target = Ea * ln1u
    codes = [0] * m
    prev = {0: Decimal(1)}
    EC = []
    EL = []
    EP = []
    phi_cache = {}
    for L in range(1, n + 1):
        dcol = L - 1
        new = {}
        for i in range(m):
            c = codes[i] * 3 + int(D[i][dcol]) + 1
            codes[i] = c
            new[c] = new.get(c, Decimal(0)) + p[i]
        # children grouped by parent; new keys are arbitrary-order dict
        children = {}
        for c, cm in new.items():
            children.setdefault(c // 3, []).append(cm)
        ECv = Decimal(0)
        ELv = Decimal(0)
        EPv = Decimal(0)
        for par, mass in prev.items():
            ch = children.get(par)
            if ch is None:
                continue
            if len(ch) == 1:
                # C = 1 exactly: EC contribution mass, entropy/phi zero
                ECv += mass
                continue
            s = Decimal(0)
            for cm in ch:
                r = cm / mass
                s += r * r
            C = s
            ECv += mass * C
            ELv += mass * (-C.ln())
            pv = phi_cache.get(C)
            if pv is None:
                pv = phi_decimal(C)
                phi_cache[C] = pv
            EPv += mass * pv
        prev = new
        EC.append(ECv)
        EL.append(ELv)
        EP.append(EPv)
        if verbose:
            print("  dec level", L, "parents", len(prev), "C>=1 count? EC",
                  float(ECv), flush=True)
    cf = sum((pi * pi for pi in p), Decimal(0))
    Rphi = sum(EP, Decimal(0)) - target
    R2 = sum(EL, Decimal(0)) - target
    RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
    Rfull = -cf.ln() - target
    return {
        "n": n, "D_size": int(m), "Z": Z, "Ea": Ea, "target": target,
        "Cfull": cf, "Rphi": Rphi, "R2": R2, "RJ": RJ, "Rfull": Rfull,
        "HminusL": Z.ln(),
        "EC": EC, "EL": EL, "EP": EP,
        "phi_cache_size": len(phi_cache),
    }


# ---------------------------------------------------------------------------
# product helpers
# ---------------------------------------------------------------------------
def product_D(Ds):
    """Exact Cartesian product D (row-major, factor order)."""
    out = Ds[0].astype(np.int8)
    for D2 in Ds[1:]:
        # repeat each current row len(D2) times, tile D2
        out = np.hstack([np.repeat(out, len(D2), axis=0),
                         np.tile(D2, (len(out), 1))])
    return np.ascontiguousarray(out, dtype=np.int8)


def dec_str(x, digits=100):
    if not isinstance(x, Decimal):
        return str(x)
    with decimal.localcontext() as ctx:
        ctx.prec = digits
        return str(+x)


# ---------------------------------------------------------------------------
# vectorized float trie (direct full-product D evaluation where feasible)
# ---------------------------------------------------------------------------
def phi_vec(C):
    C = np.asarray(C, dtype=float)
    lo = 1.0 / 7.0
    best = np.full(C.shape, np.inf)
    hi_mask = C >= 1.0
    lo_mask = C <= lo
    mid = ~(hi_mask | lo_mask)
    best[hi_mask] = 0.0
    best[lo_mask] = math.log(7)
    for m in range(2, 8):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = mid & (V >= -1e-14)
            Vp = np.maximum(V, 0.0)
            db = np.sqrt(Vp * (m - k) / (k * m))
            da = np.sqrt(Vp * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-12
            a2 = np.maximum(a, 0.0)
            safe_a = np.where(a2 > 0, a2, 1.0)
            ent = -k * b * np.log(b) - (m - k) * np.where(a2 > 0, a2 * np.log(safe_a), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    return best


def stats_float_np(D, n):
    """Vectorized float trie statistics directly on the full D array."""
    D = np.asarray(D, dtype=np.int8)
    wt = np.count_nonzero(D, axis=1).astype(np.int64)
    W = U1 ** wt.astype(float)
    Z = float(W.sum())
    p = (W / Z).astype(np.float64)
    mu = float(np.dot(p, wt))
    target = mu * LN1U
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    code = np.zeros(len(D), dtype=np.int64)
    uniq_prev = np.zeros(1, dtype=np.int64)
    mass_prev = np.ones(1, dtype=np.float64)
    for L in range(1, n + 1):
        code = code * 3 + (D[:, L - 1].astype(np.int64) + 1)
        uniq, inv = np.unique(code, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent_codes = uniq // 3
        idx = np.searchsorted(uniq_prev, parent_codes)
        assert np.all(uniq_prev[idx] == parent_codes)
        ratio_sq = (mass / mass_prev[idx]) ** 2
        C_par = np.bincount(idx, weights=ratio_sq, minlength=len(uniq_prev)).astype(np.float64)
        m = mass_prev
        EC[L - 1] = float(np.sum(m * C_par))
        EL[L - 1] = float(np.sum(m * (-np.log(C_par))))
        EP[L - 1] = float(np.sum(m * phi_vec(C_par)))
        code = uniq[inv]
        uniq_prev = uniq
        mass_prev = mass
    cf = float(np.dot(p, p))
    return {
        "n": n, "D_size": int(len(D)), "Z": float(Z), "Ea": float(mu),
        "target": float(target), "Cfull": float(cf),
        "Rphi": float(EP.sum() - target), "R2": float(EL.sum() - target),
        "RJ": float(np.sum(-np.log(EC)) - target),
        "Rfull": float(-math.log(cf) - target),
        "HminusL": float(math.log(Z)),
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL],
        "EP": [float(x) for x in EP],
    }
