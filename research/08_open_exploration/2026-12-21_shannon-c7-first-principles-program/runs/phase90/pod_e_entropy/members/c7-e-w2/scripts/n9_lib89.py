#!/usr/bin/env python3
"""Independent exact n9 rank-3 evaluator / search library (p89-w2, adapted from p88-w2).

Written from scratch for this member.  Reuses only the mathematical definitions
of Phase 51/61/65/81:
  D = { d in {-1,0,1}^9 : sum_j d_j v_j = 0 mod 7 }   (v_j = columns of K)
  w(d) = u^{wt(d)}, u = 1/(2 cos(pi/7)), Z = sum_d w(d), p = w/Z
  hitting: every nonzero c in F7^3 has some coordinate c.v_j in {3,4}.
  R_phi = sum_i E[phi(C_i)] - E[wt] ln(1/u); etc.

State is a tuple of 9 column indices in 0..342 (base-7 digits v_0 + 7 v_1 +
49 v_2 = vector in F7^3).  Hitting uses precomputed exact 342-bit
column masks; D uses exact RREF free-column ternary enumeration (3^6 = 729).
"""
from __future__ import annotations
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

P = 7
N = 9
R = 3
NVEC = 7 ** R            # 343
NWORDS = NVEC - 1        # 342 nonzero codewords
ALL = (1 << NWORDS) - 1

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN3 = math.log(3.0)

INV7 = [0, 1, 4, 5, 2, 3, 6]

# Phase89 current n9 record K_ORDER: canonical RREF, rank3, piv [0,2,4], D47, hitting bad0/342.
K9 = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
# Phase87 w1/w2 alternate representative (same exact metrics, D41)
K9_ALT_W1 = [
    [1, 0, 0, 2, 5, 3, 4, 4, 0],
    [0, 1, 0, 0, 0, 3, 5, 0, 0],
    [0, 0, 1, 0, 3, 6, 3, 0, 2],
]
K9_ALT_W2 = [
    [1, 0, 0, 5, 3, 0, 5, 6, 1],
    [0, 1, 0, 0, 0, 0, 0, 5, 3],
    [0, 0, 1, 0, 0, 5, 3, 1, 4],
]

# --- vector/codeword digit tables (little-endian base 7) -------------------
_V = np.arange(NVEC, dtype=np.int64)
VECDIG = np.empty((NVEC, R), dtype=np.int32)
for _i in range(R):
    VECDIG[:, _i] = (_V // (7 ** _i)) % 7

_T = np.arange(NWORDS, dtype=np.int64) + 1
COEFFS = np.empty((NWORDS, R), dtype=np.int32)
for _i in range(R):
    COEFFS[:, _i] = (_T // (7 ** _i)) % 7


def _build_masks():
    vals = (COEFFS.astype(np.int16) @ VECDIG.astype(np.int16).T) % 7
    hit = (vals == 3) | (vals == 4)
    packed = np.packbits(hit, axis=0, bitorder="little")  # (43, 343)
    masks = [0] * NVEC
    for v in range(NVEC):
        masks[v] = int.from_bytes(packed[:, v].tobytes(), "little")
    return masks


MASKS = _build_masks()

# --- sign-class (projective) representatives: masks[v] == masks[-v] --------
def _neg_code(v):
    d = (-VECDIG[v]) % 7
    return int(d[0] + 7 * d[1] + 49 * d[2])


CANON = np.array([min(v, _neg_code(v)) if v > 0 else 0 for v in range(NVEC)],
                 dtype=np.int32)
assert len(set(CANON[1:].tolist())) == 171
REPS = sorted(set(int(x) for x in CANON[1:].tolist()))
assert len(REPS) == 171
REP_MASKS = [MASKS[v] for v in REPS]
REP_INDEX = {v: i for i, v in enumerate(REPS)}


def canon_state(cols):
    return tuple(int(CANON[c]) for c in cols)


def state_bad(cols):
    u = 0
    for c in cols:
        u |= MASKS[int(c)]
    return NWORDS - u.bit_count()


def feasible_reps(cols, j, reps=None, allmask=None):
    """Canonical replacement vectors v for column j that keep hitting."""
    if reps is None:
        reps = REPS
    u = 0
    for k in range(N):
        if k != j:
            u |= MASKS[int(cols[k])]
    U = ALL & ~u
    if U == 0:
        return list(reps)
    m = MASKS
    return [v for v in reps if (m[v] & U) == U]


def all_feasible(cols, reps=None):
    """Per-column lists of canonical feasible replacement vectors."""
    if reps is None:
        reps = REPS
    u = 0
    for k in range(N):
        u |= MASKS[int(cols[k])]
    out = []
    for j in range(N):
        # remove column j from the union (12 ORs, cheap)
        o = 0
        for k in range(N):
            if k != j:
                o |= MASKS[int(cols[k])]
        U = ALL & ~o
        out.append([v for v in reps if (MASKS[v] & U) == U] if U else list(reps))
    return out


def covering_reps(U, reps=None):
    """Canonical v whose column mask covers the uncovered word set U."""
    if reps is None:
        reps = REPS
    if U == 0:
        return list(reps)
    return [v for v in reps if (MASKS[v] & U) == U]


# --- ternary free-column table for RREF D construction ---------------------
_TR = np.arange(3 ** 6, dtype=np.int64)
TRITS6 = np.empty((3 ** 6, 6), dtype=np.int8)
for _j in range(5, -1, -1):
    _r = _TR % 3
    _TR = _TR // 3
    TRITS6[:, _j] = np.where(_r == 0, -1, np.where(_r == 1, 0, 1)).astype(np.int8)

U_POW = np.array([U1 ** k for k in range(N + 1)], dtype=np.float64)


# ---------------------------------------------------------------------------
# vector / matrix helpers
# ---------------------------------------------------------------------------
def vec_code(digits):
    v = 0
    p = 1
    for x in digits:
        v += int(x) % 7 * p
        p *= 7
    return v


def mat_to_cols(M):
    """3 x 9 matrix -> tuple of 9 column codes."""
    out = []
    for j in range(N):
        out.append(vec_code([M[i][j] for i in range(R)]))
    return tuple(out)


def cols_to_mat(cols):
    M = [[0] * N for _ in range(R)]
    for j, c in enumerate(cols):
        d = VECDIG[c]
        for i in range(R):
            M[i][j] = int(d[i])
    return M


def cols_hit_count(cols):
    u = 0
    for c in cols:
        u |= MASKS[int(c)]
    return NWORDS - u.bit_count()


def cols_is_hitting(cols):
    return cols_hit_count(cols) == 0


def bad_of_matrix(M):
    u = 0
    for j in range(N):
        v = 0
        p = 1
        for i in range(R):
            v += int(M[i][j]) % 7 * p
            p *= 7
        u |= MASKS[v]
    return NWORDS - u.bit_count()


# ---------------------------------------------------------------------------
# RREF over F7 (rank-4, 12 columns)
# ---------------------------------------------------------------------------
def rref_mod7(M, n=N, r=R):
    A = [[int(x) % 7 for x in row] for row in M]
    piv = []
    rank = 0
    for c in range(n):
        pr = -1
        for i in range(rank, r):
            if A[i][c]:
                pr = i
                break
        if pr < 0:
            continue
        A[rank], A[pr] = A[pr], A[rank]
        iv = INV7[A[rank][c]]
        if iv != 1:
            A[rank] = [(x * iv) % 7 for x in A[rank]]
        row = A[rank]
        for i in range(r):
            if i != rank and A[i][c]:
                f = A[i][c]
                Ai = A[i]
                A[i] = [(Ai[j] - f * row[j]) % 7 for j in range(n)]
        piv.append(c)
        rank += 1
        if rank == r:
            break
    return A, piv


def rref_key_from_cols(cols):
    M = cols_to_mat(cols)
    A, piv = rref_mod7(M)
    if len(piv) < R:
        return None, None
    key = tuple(tuple(row) for row in A)
    return key, tuple(piv)


# ---------------------------------------------------------------------------
# signed kernel D from a canonical RREF key
# ---------------------------------------------------------------------------
def D_from_rref(key):
    """Return (D int8 m x 12 signed in {-1,0,1}, wt int16 m)."""
    K = np.asarray(key, dtype=np.int64)
    pivots = []
    for row in K:
        nz = np.flatnonzero(row % 7)
        pivots.append(int(nz[0]))
    pset = set(pivots)
    free = [c for c in range(N) if c not in pset]
    assert len(free) == N - R
    Kfree = K[:, free]
    s = (TRITS6.astype(np.int64) @ Kfree.T) % 7        # (729,3)
    pv = (-s) % 7
    ok = np.ones(len(pv), dtype=bool)
    for i in range(R):
        ok &= (pv[:, i] == 0) | (pv[:, i] == 1) | (pv[:, i] == 6)
    idx = np.flatnonzero(ok)
    m = len(idx)
    D = np.zeros((m, N), dtype=np.int8)
    D[:, free] = TRITS6[idx]
    for i in range(R):
        v = pv[idx, i]
        D[:, pivots[i]] = np.where(v == 6, -1, np.where(v == 1, 1, 0)).astype(np.int8)
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt


def D_from_cols(cols):
    key, piv = rref_key_from_cols(cols)
    if key is None:
        return None, None, None
    D, wt = D_from_rref(key)
    return D, wt, key


def D_bruteforce(cols):
    """Direct D from all 3^9 signed vectors: d in {-1,0,1}^9, sum_j d_j v_j = 0 mod 7."""
    import itertools
    cols = [int(c) for c in cols]
    DV = np.array([[int((c // (7 ** i)) % 7) for i in range(R)] for c in cols], dtype=np.int64)  # 9 x 3
    rows = []
    for tup in itertools.product((-1, 0, 1), repeat=N):
        d = np.array(tup, dtype=np.int64)
        if (d @ DV % 7 == 0).all():
            rows.append(tup)
    D = np.array(rows, dtype=np.int8)
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt


def D_rows_set(D):
    return set(tuple(int(x) for x in r) for r in np.asarray(D))


def D_sha256(D):
    import hashlib
    D = np.asarray(D, dtype=np.int8)
    # canonical order: lexicographic tuple sort
    rows = sorted(tuple(int(x) for x in r) for r in D)
    h = hashlib.sha256()
    for r in rows:
        h.update(bytes((x + 1) for x in r))
    return h.hexdigest(), rows


# ---------------------------------------------------------------------------
# exact phi on reachable C in [1/3, 1]
# ---------------------------------------------------------------------------
def phi_float(C):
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
            ok &= a >= -1e-14
            aa = np.maximum(a, 0.0)
            ent = -k * b * np.log(np.maximum(b, 1e-300))
            ent = ent - (m - k) * np.where(aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            out = np.where(ok, np.minimum(out, ent), out)
    out = np.where(C >= 1.0 - 1e-15, 0.0, out)
    out = np.where(C <= 1.0 / 3.0 + 1e-14, LN3, out)
    if np.any(~np.isfinite(out)):
        raise RuntimeError("phi_float: C outside reachable [1/3,1]")
    return out


# ---------------------------------------------------------------------------
# exact prefix-trie metrics in float64
# ---------------------------------------------------------------------------
def trie_stats(D, wt=None, order=None, want_levels=False):
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    if order is None:
        order = np.arange(n)
    w = U_POW[wt]
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    Cfull = float(np.dot(p, p))
    dig = (D.astype(np.int32) + 1)          # -1->0, 0->1, 1->2
    parent = np.zeros(m, dtype=np.int32)
    pmass = np.array([1.0], dtype=np.float64)
    ng = 1
    EP = np.zeros(n); EL = np.zeros(n); EC = np.zeros(n)
    for lev in range(n):
        col = int(order[lev])
        dcol = dig[:, col]
        key = parent * 3 + dcol
        L = 3 * ng
        cnt = np.bincount(key, minlength=L)
        cm = np.bincount(key, weights=p, minlength=L)
        present = cnt > 0
        cm3 = cm.reshape(ng, 3)
        ratio = cm3 / pmass[:, None]
        C = np.sum(ratio * ratio, axis=1)
        Cc = np.clip(C, 1.0 / 3.0, 1.0)
        EP[lev] = float(np.dot(pmass, phi_float(Cc)))
        EL[lev] = float(np.dot(pmass, -np.log(Cc)))
        EC[lev] = float(np.dot(pmass, Cc))
        rank = (np.cumsum(present) - 1).astype(np.int32)
        parent = rank[key]
        pmass = cm[present]
        ng = int(len(pmass))
    res = {
        "D_size": int(m), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "C_full": Cfull,
        "R_phi": float(EP.sum() - target),
        "R2": float(EL.sum() - target),
        "R_J": float(np.sum(-np.log(EC)) - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(math.log(Z)),
    }
    if want_levels:
        res.update(EP=EP.tolist(), EL=EL.tolist(), EC=EC.tolist())
    return res


def eval_cols(cols, want_levels=False):
    D, wt, key = D_from_cols(cols)
    if D is None:
        return None
    r = trie_stats(D, wt, want_levels=want_levels)
    r["key"] = key
    r["cols"] = tuple(int(c) for c in cols)
    return r


# ---------------------------------------------------------------------------
# high-precision Decimal trie (independent of float)
# ---------------------------------------------------------------------------
_PI_STR = ("3.14159265358979323846264338327950288419716939937510"
           "58209749445923078164062862089986280348253421170679"
           "82148086513282306647093844609550582231725359408128"
           "48111745028410270193852110555964462294895493038196")


def decimal_constants(prec=100):
    getcontext().prec = prec + 30
    pi = Decimal(_PI_STR)
    x = pi / 7
    term = Decimal(1)
    c = Decimal(1)
    x2 = x * x
    k = 0
    while True:
        k += 1
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        c += term
        if abs(term) < Decimal(10) ** (-(prec + 18)):
            break
    u1 = Decimal(1) / (Decimal(2) * c)
    ln1u = -(u1.ln())
    return u1, ln1u


def phi_decimal(C, ln3, prec=100):
    getcontext().prec = prec + 30
    if C >= 1:
        return Decimal(0)
    if C <= Decimal(1) / Decimal(3) + Decimal(10) ** (-(prec + 8)):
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
            if a < -Decimal(10) ** (-(prec + 6)):
                continue
            aa = a if a > 0 else Decimal(0)
            ent = -Decimal(k) * b * b.ln()
            if aa > 0:
                ent -= Decimal(m - k) * aa * aa.ln()
            if best is None or ent < best:
                best = ent
    if best is None:
        raise RuntimeError("phi_decimal no feasible branch C=%s" % C)
    return best


def trie_decimal(D, wt=None, order=None, prec=100, want_levels=False):
    old = getcontext().prec
    try:
        getcontext().prec = prec + 30
        u1, ln1u = decimal_constants(prec + 5)
        getcontext().prec = prec + 30
        D = np.asarray(D, dtype=np.int8)
        m, n = D.shape
        if wt is None:
            wt = np.count_nonzero(D, axis=1).astype(np.int64)
        wt = np.asarray(wt, dtype=np.int64)
        if order is None:
            order = np.arange(n)
        order = np.asarray(order, dtype=np.int64)
        maxw = int(wt.max())
        powers = [Decimal(1)]
        for _ in range(maxw):
            powers.append(powers[-1] * u1)
        w_dec = [powers[int(k)] for k in wt]
        Z = sum(w_dec, Decimal(0))
        p_dec = [x / Z for x in w_dec]
        Ea = sum((p_dec[i] * int(wt[i]) for i in range(m)), Decimal(0))
        target = Ea * ln1u
        Cfull = sum((x * x for x in p_dec), Decimal(0))
        ln3 = Decimal(3).ln()
        dig = (D.astype(np.int64) + 1)
        codes = np.zeros(m, dtype=np.int64)
        p_mass = {0: Decimal(1)}       # normalized parent masses keyed by prefix code
        Ephi = []
        Eneg = []
        EC = []
        for lev in range(n):
            col = int(order[lev])
            codes = codes * 3 + dig[:, col]
            child = {}
            for i in range(m):
                c = int(codes[i])
                child[c] = child.get(c, Decimal(0)) + p_dec[i]
            bypar = {}
            for c, mc in child.items():
                bypar.setdefault(c // 3, []).append(mc)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            for par, ms in bypar.items():
                M = p_mass[par]
                s2 = sum((x * x for x in ms), Decimal(0))
                C = s2 / (M * M)
                if C < Decimal(1) / 3:
                    C = Decimal(1) / 3
                if C > 1:
                    C = Decimal(1)
                ep += M * phi_decimal(C, ln3, prec)
                el += M * (-C.ln())
                ec += M * C
            Ephi.append(ep)
            Eneg.append(el)
            EC.append(ec)
            p_mass = child
        EPsum = sum(Ephi, Decimal(0))
        ELsum = sum(Eneg, Decimal(0))
        Rphi = EPsum - target
        R2 = ELsum - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {
            "prec": prec, "D_size": int(m), "n": int(n), "Z": Z, "Ea": Ea,
            "target": target, "C_full": Cfull, "R_phi": Rphi, "R2": R2,
            "R_J": RJ, "R_full": Rfull, "HminusL": Z.ln(),
        }
        if want_levels:
            out.update(EP=Ephi, EL=Eneg, EC=EC)
        return out
    finally:
        getcontext().prec = old


def dec_str(x, digits=80):
    """Fixed-point string rounded to `digits` fractional digits."""
    old = getcontext().prec
    try:
        getcontext().prec = digits + 30
        q = Decimal(10) ** (-digits)
        return format(x.quantize(q), "f")
    finally:
        getcontext().prec = old


# ---------------------------------------------------------------------------
# exact subset DP over all 9! coordinate orders (R_phi only)
# ---------------------------------------------------------------------------
def best_order_phi(D, wt=None):
    """Exact min over all orders of R_phi via Boolean-lattice DP (2^9 states)."""
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    p = U_POW[wt]
    p = p / p.sum()
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    dig = (D.astype(np.int32) + 1)
    nmask = 1 << n
    keys = np.zeros((nmask, m), dtype=np.int64)
    for mask in range(1, nmask):
        lb = mask & (-mask)
        b = lb.bit_length() - 1
        par = mask ^ lb
        keys[mask] = keys[par] * 3 + dig[:, b]
    cost = np.full((nmask, n), np.nan)
    for mask in range(nmask - 1):
        uq, inv = np.unique(keys[mask], return_inverse=True)
        inv = inv.astype(np.int32)
        ng = len(uq)
        gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
        for j in range(n):
            if (mask >> j) & 1:
                continue
            ck = inv * 3 + dig[:, j]
            cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3)
            ratio = cm / gm[:, None]
            C = np.sum(ratio * ratio, axis=1)
            Cc = np.clip(C, 1.0 / 3.0, 1.0)
            cost[mask, j] = float(np.dot(gm, phi_float(Cc)))
    INF = 1e100
    dp = np.full(nmask, INF)
    par_dp = np.full((nmask, n), -1, dtype=np.int8)
    dp[0] = 0.0
    for mask in range(nmask):
        base = dp[mask]
        row = cost[mask]
        for j in range(n):
            if (mask >> j) & 1:
                continue
            nv = mask | (1 << j)
            v = base + row[j]
            if v < dp[nv] - 1e-15:
                dp[nv] = v
                par_dp[nv, j] = 1
    full = nmask - 1
    perm = []
    mask = full
    while mask:
        cand = []
        for j in range(n):
            if (mask & (1 << j)):
                pm = mask ^ (1 << j)
                if abs(dp[pm] + cost[pm, j] - dp[mask]) < 1e-9:
                    cand.append(j)
        j = min(cand)
        perm.append(j)
        mask ^= (1 << j)
    perm = perm[::-1]
    return {
        "order": perm,
        "R_phi_opt": float(dp[full] - target),
        "sum_cost": float(dp[full]),
        "cost": cost,
    }


# ---------------------------------------------------------------------------
# baseline helpers
# ---------------------------------------------------------------------------
def baseline_cols():
    return mat_to_cols(K9)


def baseline_eval():
    """Full exact float baseline (identity order)."""
    cols = baseline_cols()
    key, piv = rref_key_from_cols(cols)
    D, wt = D_from_rref(key)
    r = trie_stats(D, wt)
    r["key"] = key
    r["pivots"] = piv
    r["cols"] = cols
    return r


if __name__ == "__main__":
    t0 = time.time()
    r = baseline_eval()
    print("baseline", {k: r[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full")})
    print("time", time.time() - t0)
