#!/usr/bin/env python3
"""c7-e-w2 Phase91 independent exact F7 toolkit for the n27 rank9 K27 record.

Definitions (inherited from Phase 51/61/65/81/90):
  * code C = rowspace over F7 of a rank-r r x n matrix K (generator columns v_j).
  * hitting: every nonzero c in F7^r has some coordinate c.v_j in {3,4}.
  * D = { d in {-1,0,1}^n : K d = 0 mod 7 } = C^perp cap ternary vectors.
  * R_phi = sum_levels E[phi(C_level)] - E[wt] ln(1/u), u = 1/(2 cos(pi/7)).
Both hitting and D depend only on the rowspace C (row gauge GL(r,7) invariant).

Baseline K27 = blockdiag(K18 D2069, K9 K_ORDER D47), rank9, D=97243.
"""
from __future__ import annotations
import math, hashlib, time
from decimal import Decimal, getcontext
import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN3 = math.log(3.0)
INV7 = [0, 1, 4, 5, 2, 3, 6]
U_POW = np.array([U1 ** k for k in range(40)], dtype=np.float64)

K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
K9 = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
K18 = np.array(K18, dtype=np.int64)
K9 = np.array(K9, dtype=np.int64)
K27 = np.zeros((9, 27), dtype=np.int64)
K27[:6, :18] = K18
K27[6:, 18:] = K9

BASE_RPHI_FLOAT_TOKEN = 1.2391139908767391
BASE_RPHI_DEC180 = ("1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221")

# --- basic helpers ---------------------------------------------------------
def as_mat(K, r=None):
    K = np.asarray(K, dtype=np.int64) % 7
    if K.ndim == 1:
        K = K.reshape(r, -1)
    return K


def rref_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    r, n = A.shape
    piv = []
    rank = 0
    for c in range(n):
        pr = -1
        for i in range(rank, r):
            if A[i, c]:
                pr = i
                break
        if pr < 0:
            continue
        if pr != rank:
            A[[rank, pr]] = A[[pr, rank]]
        iv = INV7[int(A[rank, c])]
        if iv != 1:
            A[rank] = (A[rank] * iv) % 7
        row = A[rank]
        for i in range(r):
            if i != rank and A[i, c]:
                f = int(A[i, c])
                A[i] = (A[i] - f * row) % 7
        piv.append(c)
        rank += 1
        if rank == r:
            break
    return A, piv


def rref_key(M):
    A, piv = rref_mod7(M)
    return tuple(tuple(int(x) for x in row) for row in A), tuple(piv)


def rank_mod7(M):
    return len(rref_mod7(M)[1])


def ternary_table(k, dtype=np.int8):
    """All 3^k vectors in {-1,0,1}^k; row i has base-3 digits minus 1."""
    idx = np.arange(3 ** k, dtype=np.int64)
    T = np.empty((3 ** k, k), dtype=dtype)
    for i in range(k):
        T[:, i] = ((idx // (3 ** i)) % 3 - 1).astype(dtype)
    return T


def encode_mod7(V):
    """V (..., r) int -> base-7 integer key (first coordinate least significant)."""
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    key = np.zeros(V.shape[:-1], dtype=np.int64)
    p = 1
    for i in range(V.shape[-1]):
        key += V[..., i] * p
        p *= 7
    return key


def neg_key(key, r):
    """Base-7 key of the negated vector mod 7."""
    key = np.asarray(key, dtype=np.int64)
    out = np.zeros(key.shape, dtype=np.int64)
    p = 1
    tmp = key.copy()
    for i in range(r):
        d = tmp % 7
        tmp //= 7
        out += ((7 - d) % 7) * p
        p *= 7
    return out


def decode_key(key, r):
    key = np.asarray(key, dtype=np.int64)
    V = np.empty(key.shape + (r,), dtype=np.int64)
    k = key.copy()
    for i in range(r):
        V[..., i] = k % 7
        k //= 7
    return V


# --- kernel D exact enumeration -------------------------------------------
def D_rref(K):
    """Exact D via RREF + ternary enumeration of the free coordinates.
    Only for n-r small enough (<= 14).  Returns D int8 (m,n), wt int16."""
    K = as_mat(K)
    r, n = K.shape
    R, piv = rref_mod7(K)
    if len(piv) < r:
        return None, None, None
    free = [c for c in range(n) if c not in set(piv)]
    f = len(free)
    T = ternary_table(f, dtype=np.int64)                # (3^f, f)
    # chunks to bound memory for f=14 (4.78M x 14 int64 would be 534MB)
    T32 = ternary_table(f, dtype=np.int16)
    Kfree = R[:, free].astype(np.int16)                  # (r,f)
    m_out = []
    chunk = max(1, 2000000 // max(f, 1))
    for s in range(0, T32.shape[0], chunk):
        Tc = T32[s:s + chunk].astype(np.int16)
        Sp = (Tc @ Kfree.T) % 7                          # (c, r)
        pv = (-Sp) % 7
        ok = np.ones(len(pv), dtype=bool)
        for i in range(r):
            ok &= (pv[:, i] == 0) | (pv[:, i] == 1) | (pv[:, i] == 6)
        idx = np.nonzero(ok)[0]
        if len(idx) == 0:
            continue
        Dc = np.zeros((len(idx), n), dtype=np.int8)
        Dc[:, free] = Tc[idx].astype(np.int8)
        for i in range(r):
            v = pv[idx, i]
            Dc[:, piv[i]] = np.where(v == 6, -1, np.where(v == 1, 1, 0)).astype(np.int8)
        m_out.append(Dc)
    D = np.concatenate(m_out) if m_out else np.zeros((0, n), dtype=np.int8)
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt, (R, tuple(piv))


def D_mitm(K, chunk=200000, verbose=False):
    """Exact D by meet-in-the-middle over ternary halves (n=27 => 3^13/3^14)."""
    K = as_mat(K)
    r, n = K.shape
    a = n // 2
    b = n - a
    # keep half sizes balanced
    KL = K[:, :a].astype(np.float32)
    KR = K[:, a:].astype(np.float32)
    TL = ternary_table(a, dtype=np.int8)
    TR = ternary_table(b, dtype=np.int8)

    def keys_for(T, Km):
        keys = np.empty(T.shape[0], dtype=np.int64)
        for s in range(0, T.shape[0], 1000000):
            e = min(T.shape[0], s + 1000000)
            Sf = T[s:e].astype(np.float32) @ Km.T
            Si = np.rint(Sf).astype(np.int16) % 7
            keys[s:e] = encode_mod7(Si)
        return keys

    kL = keys_for(TL, KL)
    kR = neg_key(keys_for(TR, KR), r)
    order = np.argsort(kL, kind="stable")
    sk = kL[order]
    lo = np.searchsorted(sk, kR, "left")
    hi = np.searchsorted(sk, kR, "right")
    cnt = hi - lo
    sel = np.nonzero(cnt > 0)[0]
    counts = cnt[sel].astype(np.int64)
    total = int(counts.sum())
    rep_r = np.repeat(sel, counts)
    starts = np.repeat(lo[sel].astype(np.int64), counts)
    cum = np.cumsum(counts) - counts
    within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
    left_idx = order[starts + within]
    D = np.empty((total, n), dtype=np.int8)
    D[:, :a] = TL[left_idx]
    D[:, a:] = TR[rep_r]
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt


def D_sha256(D):
    rows = sorted(tuple(int(x) for x in r) for r in np.asarray(D))
    h = hashlib.sha256()
    for r in rows:
        h.update(bytes((x + 1) for x in r))
    return h.hexdigest()


# --- exact phi / trie metrics in float64 ----------------------------------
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


def trie_stats(D, wt=None, order=None, want_levels=False):
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    if order is None:
        order = range(n)
    order = [int(x) for x in order]
    w = U_POW[wt]
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    Cfull = float(np.dot(p, p))
    dig = (D.astype(np.int32) + 1)
    parent = np.zeros(m, dtype=np.int32)
    pmass = np.array([1.0], dtype=np.float64)
    ng = 1
    EP = np.zeros(n); EL = np.zeros(n); EC = np.zeros(n)
    for lev in range(n):
        col = order[lev]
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


def hist_of_wt(wt):
    u, c = np.unique(np.asarray(wt), return_counts=True)
    return {int(a): int(b) for a, b in zip(u, c)}


# --- hitting ---------------------------------------------------------------
def hitting_scan(K, chunk=262144, stop_after_bad=False, skip_zero=True, verbose=False):
    """Exact scan of every c in F7^r (minus 0).  Returns dict with bad count.
    Uses float32 BLAS for the linear forms (exact: max |entry| = 6*6*r < 2^24)."""
    K = as_mat(K)
    r, n = K.shape
    Kf = K.astype(np.float32)
    total = 7 ** r
    bad = 0
    bad_examples = []
    hit_hist = np.zeros(n + 1, dtype=np.int64)
    for s in range(0, total, chunk):
        e = min(total, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        Cf = np.empty((e - s, r), dtype=np.float32)
        for i in range(r):
            Cf[:, i] = ((idx // (7 ** i)) % 7).astype(np.float32)
        prod = Cf @ Kf
        pi = np.rint(prod).astype(np.int16) % 7
        hit = (pi == 3) | (pi == 4)
        nh = hit.sum(axis=1)
        if s == 0 and skip_zero:
            # c=0 has nh=0; exclude it from counts
            nh = nh[1:]
            hit = hit[1:]
            # rebuild pi alignment not needed
        hit_hist += np.bincount(nh, minlength=n + 1)
        nbad = int((nh == 0).sum())
        bad += nbad
        if nbad and len(bad_examples) < 10:
            Cbad = decode_key(idx[1:] if (s == 0 and skip_zero) else idx, r)
            ex = Cbad[nh == 0]
            for row in ex[:10 - len(bad_examples)]:
                bad_examples.append([int(x) for x in row])
        if stop_after_bad and bad:
            break
    return {"bad": int(bad), "total": int(total - (1 if skip_zero else 0)),
            "hist": {int(i): int(hit_hist[i]) for i in range(n + 1) if hit_hist[i]},
            "bad_examples": bad_examples}


def hitting_factor_check(K_blocks):
    """Exact factor-wise hitting for direct sums: total bad = sum block bad."""
    out = []
    for Kb in K_blocks:
        out.append(hitting_scan(Kb))
    return out


# --- exact Decimal trie ----------------------------------------------------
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
            order = range(n)
        order = [int(x) for x in order]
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
        p_mass = {0: Decimal(1)}
        Ephi = []
        Eneg = []
        EC = []
        for lev in range(n):
            col = order[lev]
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
                    C = 1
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
    old = getcontext().prec
    try:
        getcontext().prec = digits + 30
        q = Decimal(10) ** (-digits)
        return format(x.quantize(q), "f")
    finally:
        getcontext().prec = old


# --- baseline D factor tables (lazy) --------------------------------------
_CACHE = {}


def baseline_factors():
    if "base" not in _CACHE:
        D18, wt18, meta18 = D_rref(K18)
        D9, wt9, meta9 = D_rref(K9)
        _CACHE["base"] = (D18, wt18, meta18, D9, wt9, meta9)
    return _CACHE["base"]


def baseline_D27():
    """Cartesian product D18 x D9 -> D27 rows (int8) and wt."""
    D18, wt18, _, D9, wt9, _ = baseline_factors()
    nA, nB = D18.shape[0], D9.shape[0]
    D27 = np.zeros((nA * nB, 27), dtype=np.int8)
    # rows ordered A-major
    D27[:, :18] = np.repeat(D18, nB, axis=0)
    D27[:, 18:] = np.tile(D9, (nA, 1))
    wt = np.repeat(wt18.astype(np.int32), nB) + np.tile(wt9.astype(np.int32), nA)
    return D27, wt.astype(np.int16)


if __name__ == "__main__":
    t0 = time.time()
    D27, wt = baseline_D27()
    r = trie_stats(D27, wt)
    print("baseline", {k: r[k] for k in ("D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL")})
    print("wt hist", hist_of_wt(wt))
    print("time", time.time() - t0)
