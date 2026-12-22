#!/usr/bin/env python3
"""Phase 67 c7-e-w3: independent from-scratch verification library.

No imports from other members' code.  Objects:
  * GF(7) rank / RREF / nullspace / canonical row space
  * hitting count by brute force over all nonzero codewords and by
    projective-line value-class coverage
  * D = K^perp cap {0,+-1}^n by
      - meet in the middle (MITM),
      - exact syndrome DP (weight histogram),
      - full 3^n scan (chunked),
      - Cartesian-product construction for block-diagonal codes
  * float sequential-trie metrics (R2, R_phi, R_J, R_full, HminusL, ...)
  * high precision Decimal (80 digit) versions of the same quantities
  * two-valued collision-constrained entropy minimiser phi(C)
"""
import itertools
import math
import time
from decimal import Decimal, getcontext

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)


# ---------------------------------------------------------------------------
# GF(7) linear algebra
# ---------------------------------------------------------------------------
def _inv7(x):
    x %= P
    assert x != 0
    return pow(int(x), 5, P)


def rref_gf7(rows, ncols=None):
    """Return (RREF rows as int64 ndarray, pivot columns)."""
    A = np.asarray(rows, dtype=np.int64) % P
    if A.ndim == 1:
        A = A.reshape(1, -1)
    if ncols is None:
        ncols = A.shape[1]
    if A.shape[0] == 0:
        return np.zeros((0, ncols), dtype=np.int64), []
    keep = np.any(A != 0, axis=1)
    A = A[keep]
    if A.shape[0] == 0:
        return np.zeros((0, ncols), dtype=np.int64), []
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
        A[r] = (A[r] * _inv7(A[r, c])) % P
        col = A[:, c].copy()
        col[r] = 0
        if np.any(col):
            A = (A - np.outer(col, A[r])) % P
        pivots.append(int(c))
        r += 1
    return A[:r].copy(), pivots


def rank_gf7(rows, ncols=None):
    return len(rref_gf7(rows, ncols)[1])


def nullspace_from_rref(R, pivots, ncols):
    """Basis rows x with R x^T = 0 over F7."""
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for i, pc in enumerate(pivots):
            x[pc] = (-int(R[i, f])) % P
        basis.append(x)
    return np.asarray(basis, dtype=np.int64), free


def nullspace_gf7(rows, ncols):
    R, piv = rref_gf7(rows, ncols)
    B, free = nullspace_from_rref(R, piv, ncols)
    return B, R, piv, free


def rref_key(K):
    """Canonical row-space key (tuple of tuples) and pivots."""
    R, piv = rref_gf7(K)
    return tuple(tuple(int(v) for v in row) for row in R), tuple(piv)


def is_rref(K):
    R, piv = rref_gf7(K)
    K = np.asarray(K, dtype=np.int64) % P
    return bool(K.shape == R.shape and np.array_equal(K, R)), piv


# ---------------------------------------------------------------------------
# hitting: brute force over all nonzero codewords, projective-line coverage
# ---------------------------------------------------------------------------
def coefficient_vectors(r):
    """All nonzero c in F7^r as int16 array (7^r - 1, r), row-major order."""
    idx = np.arange(1, P ** r, dtype=np.int64)
    out = np.empty((len(idx), r), dtype=np.int64)
    z = idx.copy()
    for j in range(r - 1, -1, -1):
        out[:, j] = z % P
        z //= P
    return out


def hitting_brute(K, coeffs=None):
    """All nonzero codewords (r=rank K); bad = no coordinate in {3,4}."""
    K = np.asarray(K, dtype=np.int64) % P
    r = K.shape[0]
    if coeffs is None:
        coeffs = coefficient_vectors(r)
    V = (coeffs @ K) % P
    hits = ((V == 3) | (V == 4)).sum(axis=1)
    bad = int(np.sum(hits == 0))
    # per-word weight (number of nonzero coordinates)
    wts = (V != 0).sum(axis=1)
    hist = np.bincount(hits, minlength=K.shape[1] + 1)
    res = {
        "n_nonzero_codewords": int(len(coeffs)),
        "bad": bad,
        "hit_min": int(hits.min()) if len(hits) else None,
        "hit_max": int(hits.max()) if len(hits) else None,
        "hit_mean": float(hits.mean()) if len(hits) else None,
        "hit_exact_sum": int(hits.sum()),
        "hit_hist": {int(i): int(hist[i]) for i in range(len(hist)) if hist[i]},
        "codeword_weight_min": int(wts.min()) if len(wts) else None,
        "codeword_weight_hist": {
            int(i): int(c) for i, c in enumerate(np.bincount(wts, minlength=K.shape[1] + 1))
            if c
        },
    }
    return res


def hitting_projective(K, coeffs=None):
    """For every projective line (rep first nonzero entry = 1):
    - number of +/- value classes {+-1},{+-2},{+-3} met by the representative,
    - number of its 6 nonzero multiples that are bad.
    Returns counts; checks sum(bad multiples) == brute bad count."""
    K = np.asarray(K, dtype=np.int64) % P
    r = K.shape[0]
    n = K.shape[1]
    if coeffs is None:
        coeffs = coefficient_vectors(r)
    # normalize coefficient vectors
    c = coeffs.copy()
    nz = c != 0
    first = np.argmax(nz, axis=1)
    fac = c[np.arange(len(c)), first]
    invfac = np.array([_inv7(x) for x in fac], dtype=np.int64)
    rep = (c * invfac[:, None]) % P
    # canonical line key as integer base 7
    pw = (P ** np.arange(r - 1, -1, -1, dtype=np.int64))
    keys = rep @ pw
    order = np.argsort(keys, kind="stable")
    keys_s = keys[order]
    ulines, start, counts = np.unique(keys_s, return_index=True, return_counts=True)
    nlines = len(ulines)
    # representative values for each line (first occurrence)
    reps_c = rep[order[start]]
    V = (reps_c @ K) % P
    cls = np.zeros_like(V)
    cls[V == 1] = 1
    cls[V == 6] = 1
    cls[V == 2] = 2
    cls[V == 5] = 2
    cls[V == 3] = 3
    cls[V == 4] = 3
    has = np.stack([(cls == k).any(axis=1) for k in (1, 2, 3)], axis=1)
    nclasses = has.sum(axis=1)
    bad_mult = 6 - 2 * nclasses
    # brute bad count grouped by line
    Vall = (coeffs @ K) % P
    badw = ~np.any((Vall == 3) | (Vall == 4), axis=1)
    # line id of every coefficient vector (same normalization)
    line_keys_all = keys
    # map each line key to index
    idx = np.searchsorted(ulines, line_keys_all)
    bad_by_line = np.bincount(idx[badw], minlength=nlines)
    res = {
        "n_lines": int(nlines),
        "line_sizes_all_6": bool(np.all(counts == 6)),
        "lines_missing_a_class": int(np.sum(nclasses < 3)),
        "bad_multiples_formula_sum": int(bad_mult.sum()),
        "bad_multiples_brute_sum": int(bad_by_line.sum()),
        "formula_matches_brute_per_line": bool(np.array_equal(bad_mult, bad_by_line)),
        "equivalence_hitting_iff_all_lines_cover_3_classes": bool(
            (int(np.sum(nclasses < 3)) == 0) == (int(bad_by_line.sum()) == 0)
        ),
    }
    return res


# ---------------------------------------------------------------------------
# D enumeration: meet-in-the-middle
# ---------------------------------------------------------------------------
def _trit_table(m):
    """All vectors in {0,+-1}^m as int8; rows order = itertools.product((0,1,-1))."""
    A = np.array(list(itertools.product((0, 1, -1), repeat=m)), dtype=np.int8)
    wt = np.count_nonzero(A, axis=1).astype(np.int16)
    mod = np.where(A == -1, 6, A).astype(np.int16)
    return A, mod, wt


def mitm_D(K, split=None, return_weights=False):
    """All d in {0,+-1}^n with K d^T = 0 mod 7, by MITM on syndrome vectors.

    K: r x n integer matrix (rank r, any generator basis).  Returns int8 D
    sorted lexicographically (and weights if requested)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    a = n // 2 if split is None else split[0]
    b = n - a
    left, lmod, lwt = _trit_table(a)
    right, rmod, rwt = _trit_table(b)
    SL = (lmod.astype(np.int64) @ K[:, :a].T) % P        # (3^a, r)
    SR = (rmod.astype(np.int64) @ K[:, a:].T) % P       # (3^b, r)
    pw = np.array([P ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    lkey = ((-SL) % P) @ pw
    rkey = SR @ pw
    order = np.argsort(rkey, kind="stable")
    rs = rkey[order]
    lo = np.searchsorted(rs, lkey, side="left")
    hi = np.searchsorted(rs, lkey, side="right")
    counts = hi - lo
    total = int(counts.sum())
    if total == 0:
        if return_weights:
            return np.zeros((0, n), dtype=np.int8), np.zeros((0,), dtype=np.int16)
        return np.zeros((0, n), dtype=np.int8)
    li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
    starts = lo[li]
    cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
    ridx = order[starts + cum]
    D = np.hstack([left[li].astype(np.int8), right[ridx].astype(np.int8)])
    wt = (lwt[li] + rwt[ridx]).astype(np.int16)
    # assert exactness
    chk = (D.astype(np.int64) @ K.T) % P
    assert not np.any(chk), "MITM D row not in kernel"
    # sort lexicographically for stable set comparisons
    keys = np.zeros(total, dtype=object)
    # encode rows base 3 to sort (vectorized)
    dcode = np.zeros(total, dtype=np.int64)
    for j in range(n):
        dcode = dcode * 3 + (D[:, j].astype(np.int64) + 1)
    o = np.argsort(dcode, kind="stable")
    D = D[o]
    wt = wt[o]
    if return_weights:
        return D, wt
    return D


def row_keys_int(D):
    """Encode rows of D in base 3 (values -1,0,1 -> 0,1,2) as int64."""
    D = np.asarray(D, dtype=np.int64)
    code = np.zeros(D.shape[0], dtype=np.int64)
    for j in range(D.shape[1]):
        code = code * 3 + (D[:, j] + 1)
    return code


# ---------------------------------------------------------------------------
# D via exact syndrome DP (weight histogram; optional set reconstruction)
# ---------------------------------------------------------------------------
def dp_D_hist(K, return_dp=False):
    """Exact count of d in {0,+-1}^n by weight and syndrome.

    DP over states F7^r (encoded as an r-dimensional array) with a weight
    polynomial of length n+1.  Histogram = coefficient of syndrome 0."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    shape = (P,) * r
    dp = np.zeros(shape + (n + 1,), dtype=np.int64)
    dp[(0,) * r + (0,)] = 1
    for j in range(n):
        col = [int(x) for x in K[:, j]]
        # +1 choice: syndrome += col
        sp = dp
        for ax in range(r):
            if col[ax] % P:
                sp = np.roll(sp, col[ax], axis=ax)
        sp = np.concatenate([np.zeros(shape + (1,), dtype=np.int64), sp[..., :-1]], axis=-1)
        # -1 choice: syndrome -= col
        sm = dp
        for ax in range(r):
            if col[ax] % P:
                sm = np.roll(sm, (-col[ax]) % P, axis=ax)
        sm = np.concatenate([np.zeros(shape + (1,), dtype=np.int64), sm[..., :-1]], axis=-1)
        dp = dp + sp + sm
    zero = (0,) * r
    hist = np.array(dp[zero + (slice(None),)], dtype=np.int64)
    if return_dp:
        return hist, dp
    return hist


# ---------------------------------------------------------------------------
# D via full 3^n scan (chunked)
# ---------------------------------------------------------------------------
def full_scan_D(K, chunk=400000, verbose=False):
    """Enumerate every d in {0,+-1}^n; keep those in ker K.  Intended for n<=15
    (n=18 is feasible but slow: optional background cross-check)."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    total = 3 ** n
    keep_codes = []
    keep_rows = []
    t0 = time.time()
    for start in range(0, total, chunk):
        stop = min(total, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        trits = np.empty((len(idx), n), dtype=np.int8)
        z = idx.copy()
        for j in range(n - 1, -1, -1):
            trits[:, j] = (z % 3).astype(np.int8)
            z //= 3
        d = trits.astype(np.int16) - 1  # 0->-1,1->0,2->1
        syn = (d.astype(np.int64) @ K.T) % P
        ok = ~np.any(syn, axis=1)
        if np.any(ok):
            keep_rows.append(d[ok].astype(np.int8))
            keep_codes.append(idx[ok])
        if verbose and ((start // chunk) % 10 == 0):
            print(f"  full scan {stop}/{total} kept {sum(len(x) for x in keep_codes)} "
                  f"t={time.time()-t0:.1f}s", flush=True)
    if keep_rows:
        D = np.vstack(keep_rows)
        code = np.concatenate(keep_codes)
        o = np.argsort(code)
        D = D[o]
    else:
        D = np.zeros((0, n), dtype=np.int8)
    return D


# ---------------------------------------------------------------------------
# phi(C): minimum Shannon entropy over 7-symbol distributions with collision C
# ---------------------------------------------------------------------------
def phi_scalar_float(C):
    """Two-valued extremiser; C float in [1/7,1]."""
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return LN7
    best = float("inf")
    for m in range(2, 8):
        val = m * C - 1.0
        if val < -1e-13:
            continue
        if val < 0.0:
            val = 0.0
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
        raise ValueError("phi failed C=%r" % C)
    return best


_PHI_FLOAT_CACHE = {}


def phi_vec(C):
    """Vectorised phi over float array."""
    C = np.asarray(C, dtype=np.float64)
    flat = C.reshape(-1)
    out = np.empty_like(flat)
    # memoise exact float values (many repeated conditional collisions)
    for i, c in enumerate(flat.tolist()):
        v = _PHI_FLOAT_CACHE.get(c)
        if v is None:
            v = phi_scalar_float(c)
            _PHI_FLOAT_CACHE[c] = v
        out[i] = v
    return out.reshape(C.shape)


def dec_u(prec=80):
    """u = 1/(2 cos(pi/7)) as the root in (0,1) of u^3 - 2u^2 - u + 1 = 0."""
    getcontext().prec = prec
    x = Decimal("0.5549581320873711914221948")
    for _ in range(80):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return +x


def phi_dec(C, ln7=None):
    """High precision phi(C), C Decimal in [1/7,1]."""
    if ln7 is None:
        ln7 = Decimal(7).ln()
    if C >= 1:
        return Decimal(0)
    if C <= Decimal(1) / 7:
        return ln7
    tol = Decimal(10) ** (-(getcontext().prec - 12))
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
# float sequential-trie metrics
# ---------------------------------------------------------------------------
def trie_float(D, order=None, want_levels=False):
    """Sequential trie metrics from D (float64).  order = coordinate order."""
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    wt = np.count_nonzero(D, axis=1).astype(np.float64)
    w = np.exp(wt * math.log(U1))
    Z = float(w.sum())
    p = w / Z
    Ea = float(p @ wt)
    target = Ea * LN1U
    C_full = float(p @ p)
    dig = (D[:, order] + 1).astype(np.int64)
    parent = np.zeros(m, dtype=np.int64)
    mass = np.array([1.0])
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    EH = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    level_Cs = []
    for lev in range(n):
        key = parent * 3 + dig[:, lev]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk)).astype(np.float64)
        par = (uk // 3).astype(np.int64)
        mp = mass[par]
        ratio = mc / mp
        C = np.bincount(par, weights=ratio * ratio, minlength=len(mass)).astype(np.float64)
        Cc = np.clip(C, 1.0 / 7.0, 1.0)
        EC[lev] = float(mass @ Cc)
        EL[lev] = float(mass @ (-np.log(Cc)))
        EP[lev] = float(mass @ phi_vec(Cc))
        with np.errstate(divide="ignore", invalid="ignore"):
            EH[lev] = float(np.sum(np.where(mc > 0, mc * (-np.log(ratio)), 0.0)))
        nodes[lev] = len(uk)
        if want_levels:
            level_Cs.append(Cc.copy())
        parent = inv.astype(np.int64)
        mass = mc
    res = {
        "D_size": int(m), "n": int(n), "order": [int(x) for x in order],
        "Z": Z, "Ea": Ea, "target": target, "C_full": C_full,
        "R2": float(EL.sum() - target),
        "R_phi": float(EP.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(C_full) - target),
        "HminusL": float(EH.sum() - target),
        "EC": EC.tolist(), "EL_levels": EL.tolist(), "Ephi_levels": EP.tolist(),
        "EH_levels": EH.tolist(), "nodes": nodes.tolist(),
    }
    if want_levels:
        res["C_values_by_level"] = [[float(x) for x in arr] for arr in level_Cs]
    return res


# ---------------------------------------------------------------------------
# high precision Decimal sequential-trie metrics
# ---------------------------------------------------------------------------
def trie_decimal(D, order=None, prec=80, u_dec=None):
    """Sequential trie metrics in Decimal arithmetic (incremental grouping).
    Returns Decimal and float mirrors."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    u = u_dec if u_dec is not None else dec_u(prec)
    ln1u = -u.ln()
    wt = np.count_nonzero(D, axis=1).astype(np.int64)
    upow = [Decimal(1)]
    for _ in range(n + 1):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [x / Z for x in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    dig = (D[:, order] + 1).astype(np.int64).tolist()

    ln_cache = {}
    phi_cache = {}
    ln7 = Decimal(7).ln()

    def dec_ln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dec_phi(x):
        v = phi_cache.get(x)
        if v is None:
            v = phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    # each group: (list of row indices, probability mass Decimal);
    # masses are probabilities (p sums to 1), so the root mass is 1.
    groups = [(list(range(m)), Decimal(1))]
    EC = []
    EL = []
    EP = []
    EH = []
    Cs_by_level = []
    for lev in range(n):
        newgroups = []
        ec = Decimal(0)
        el = Decimal(0)
        ep = Decimal(0)
        eh = Decimal(0)
        cvals = []
        for idxs, pm in groups:
            b0 = []
            b1 = []
            b2 = []
            for r in idxs:
                c = dig[r][lev]
                if c == 0:
                    b0.append(r)
                elif c == 1:
                    b1.append(r)
                else:
                    b2.append(r)
            m0 = sum((p[r] for r in b0), Decimal(0))
            m1 = sum((p[r] for r in b1), Decimal(0))
            m2 = sum((p[r] for r in b2), Decimal(0))
            C = Decimal(0)
            for mm in (m0, m1, m2):
                if mm > 0:
                    q = mm / pm
                    C += q * q
                    eh -= mm * dec_ln(q)
            cvals.append(C)
            ec += pm * C
            el += pm * (-dec_ln(C))
            ep += pm * dec_phi(C)
            if m0 > 0:
                newgroups.append((b0, m0))
            if m1 > 0:
                newgroups.append((b1, m1))
            if m2 > 0:
                newgroups.append((b2, m2))
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        Cs_by_level.append(cvals)
        groups = newgroups
    Cfull = sum((pi * pi for pi in p), Decimal(0))
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = -sum((dec_ln(x) for x in EC), Decimal(0)) - target
    Rfull = -dec_ln(Cfull) - target
    HL = sum(EH, Decimal(0)) - target
    return {
        "D_size": int(m), "n": int(n), "order": [int(x) for x in order],
        "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        "EC": EC, "EL_levels": EL, "Ephi_levels": EP, "EH_levels": EH,
        "C_values_by_level": Cs_by_level,
        "R2": R2, "R_phi": Rphi, "R_J": RJ, "R_full": Rfull, "HminusL": HL,
    }


def dec_str(x, digits=40):
    return format(x, "." + str(digits) + "g") if not isinstance(x, str) else x


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def block_diag_product(K1, K2):
    r1, n1 = K1.shape
    r2, n2 = K2.shape
    out = np.zeros((r1 + r2, n1 + n2), dtype=np.int64)
    out[:r1, :n1] = K1 % P
    out[r1:, n1:] = K2 % P
    return out


def cartesian_D(D1, D2):
    """Cartesian product rows (d1,d2), sorted lexicographically (base 3)."""
    D1 = np.asarray(D1, dtype=np.int64)
    D2 = np.asarray(D2, dtype=np.int64)
    m1, n1 = D1.shape
    m2, n2 = D2.shape
    A = np.repeat(D1, m2, axis=0)
    B = np.tile(D2, (m1, 1))
    D = np.hstack([A, B]).astype(np.int8)
    code = row_keys_int(D)
    return D[np.argsort(code, kind="stable")]


def permute_cols(K, perm):
    K = np.asarray(K, dtype=np.int64)
    return K[:, np.asarray(perm, dtype=np.int64)] % P


def relabel_D(D, perm):
    """D of K[:, perm] equals D[:, perm] (column-permuted rows)."""
    return np.asarray(D)[:, np.asarray(perm, dtype=np.int64)]


def set_equal_rows(A, B):
    a = np.sort(row_keys_int(A))
    b = np.sort(row_keys_int(B))
    return bool(np.array_equal(a, b))


def weight_hist(wt, n):
    return {int(i): int(c) for i, c in enumerate(np.bincount(np.asarray(wt, dtype=np.int64),
                                                              minlength=n + 1)) if c}


def histogram_counts(hist):
    """dict/list accepts -> length-n+1 list of ints."""
    return [int(x) for x in hist]
