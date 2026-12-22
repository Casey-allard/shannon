#!/usr/bin/env python3
r"""n21_lib.py -- fast exact evaluator + search library for rank-7 hitting
subspaces K <= F_7^21.

Definitions (identical to Phase66/70 w1 tensor_lib, natural logs):
  K: 7 x 21 generator matrix over F_7, rank 7.
  Rowspace code C(K) = {a K : a in F_7^7}.
  Hitting: every nonzero codeword in C(K) has some coordinate in {3,4} mod 7
           (equivalently C(K) cap {-1,0,1}^21 = {0}).
  D(K) = {d in {-1,0,1}^21 : K d^T = 0 mod 7}  (signed kernel; symbols 0,1,6).
  wt(d) = Hamming weight; weight measure w(d) = u1^wt(d), u1 = 1/(2 cos(pi/7)).
  R_phi = sum_i E[phi(C_i)] - E[wt] ln(1/u1) on the prefix trie of D,
  with phi(C) = min entropy of a law with collision probability C
  (two-valued extremizer, support m = 2..7; tensor_lib.phi_vec).

Vectorized pieces:
  * hitting_bad: staged column chunks, float32 GEMM, only survivors expanded.
  * buildD: 10+11 signed meet-in-the-middle, base-7 syndromes.
  * stats_from_D: sorted-key prefix trie with np.add.reduceat.
  * full_hitting_bad_brute: independent exact int16 brute over all 823542
    nonzero coefficient vectors (used by the baseline validator).
"""
from __future__ import annotations

import itertools
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import tensor_lib as TL  # noqa: E402

P = 7
N = 21
RANK = 7
N_NONZERO_COEFF = 7 ** RANK - 1  # 823542

U1 = TL.u1
LN1U = TL.ln1u
U_POW = np.array([U1 ** k for k in range(N + 1)], dtype=np.float64)

# ---------------- signed half tables (0,1,6 == 0,+1,-1 mod 7) ----------------
def _signed_tables(k):
    D = np.array(list(itertools.product((0, 1, 6), repeat=k)), dtype=np.int8)
    W = (D != 0).sum(axis=1).astype(np.int8)
    return D, W, D.astype(np.float32)


_D10, _W10, _D10F = _signed_tables(10)
_D11, _W11, _D11F = _signed_tables(11)

# all nonzero coefficient vectors in F_7^7 (823542 x 7)
_CO = np.array(list(itertools.product(range(7), repeat=7)), dtype=np.int8)
_CO = _CO[np.any(_CO != 0, axis=1)]
assert len(_CO) == N_NONZERO_COEFF
_COF = _CO.astype(np.float32)
_CO16 = _CO.astype(np.int16)

_POW7_7 = (7 ** np.arange(6, -1, -1)).astype(np.int32)
# column-stage boundaries used for the staged hitting check
HIT_CHUNKS = ((0, 5), (5, 10), (10, 15), (15, 21))


def rref_mod7(rows):
    """RREF over F_7 for a (d x n) matrix (numpy or nested list). Returns
    (R int64 ndarray, pivots tuple) or None if rank < number of rows."""
    M = np.array(rows, dtype=np.int64) % 7
    if M.ndim != 2:
        return None
    nr, nc = M.shape
    r = 0
    piv = []
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if M[i, c] != 0:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(nr):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % 7
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return M, tuple(piv)


def hitting_bad(K, chunks=HIT_CHUNKS):
    """Exact count of nonzero a in F_7^7 with aK having no coordinate in {3,4}.

    Staged column chunks: survivors after each chunk are exactly the coefficient
    vectors whose partial codeword lies in {0,1,6}^t; only those are expanded.
    Rank must be 7 (K rows independent) so distinct a give distinct codewords.
    Float32 GEMM is exact for these small integers; int32 rounding recovers mod7.
    """
    Kf = np.asarray(K, dtype=np.float32) % 7
    idx = None
    for a, b in chunks:
        cols = Kf[:, a:b]
        V = (_COF if idx is None else _COF[idx]) @ cols
        V = np.rint(V).astype(np.int32) % 7
        keep = ~np.any((V == 3) | (V == 4), axis=1)
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0:
            return 0
    return int(len(idx))


def full_hitting_bad_brute(K, chunk=131072):
    """Independent exact int16 brute over all 823542 nonzero coefficients.

    Returns dict(nonzero_total, bad, hit, all_hit).  bad = number of nonzero
    codewords with no coordinate in {3,4}; all_hit == (bad == 0).
    """
    K16 = np.asarray(K, dtype=np.int16) % 7
    bad = 0
    total = 0
    for st in range(0, N_NONZERO_COEFF, chunk):
        en = min(st + chunk, N_NONZERO_COEFF)
        co = (_CO16[st:en] @ K16) % 7
        nf = np.any((co == 3) | (co == 4), axis=1)
        bad += int(np.sum(~nf))
        total += en - st
    return {"nonzero_total": int(total), "bad": int(bad), "hit": int(total - bad),
            "all_hit": bad == 0}


def buildD(K):
    """Exact signed kernel D(K) by 10+11 MITM.

    Returns (D int8 (m,21) symbols 0,1,6, wt int8 (m,)).
    """
    R = np.asarray(K, dtype=np.float32) % 7
    synL = np.rint(_D10F @ R[:, :10].T).astype(np.int32) % 7
    keyL = (synL * _POW7_7).sum(axis=1)
    synR = np.rint(_D11F @ R[:, 10:].T).astype(np.int32) % 7
    negR = (7 - synR) % 7
    keyR = (negR * _POW7_7).sum(axis=1)
    orderL = np.argsort(keyL, kind="stable")
    orderR = np.argsort(keyR, kind="stable")
    ksL = keyL[orderL]
    ksR = keyR[orderR]
    common = np.intersect1d(ksL, ksR, assume_unique=False)
    if len(common) == 0:
        return np.zeros((0, N), dtype=np.int8), np.zeros(0, dtype=np.int8)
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
    D = np.hstack([_D10[Aidx], _D11[Bidx]])
    wt = (_W10[Aidx].astype(np.int16) + _W11[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt


def phi7_vec(C):
    """tensor_lib's exact vectorized phi (support m=2..7), natural logs."""
    return TL.phi_vec(C)


def phi_fast(C):
    """Exact phi on the reachable range.

    D has at most 3 symbols per coordinate (0,1,6), hence every conditional
    collision probability C_i is >= 1/3 (and <= 1).  On [1/3,1] the exact
    extremizer of phi uses support m <= 3 (mirrors phase71 fast_stats_m3 /
    n18_lib.phi7); any C < 1/3 (impossible here) falls back to full m<=7.
    Validated against tensor_lib.phi_vec on a dense grid: max diff 0.0.
    """
    C = np.asarray(C, dtype=np.float64)
    best = np.full(C.shape, np.inf)
    for m in (2, 3):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = V >= -1e-13
            db = np.sqrt(np.maximum(V, 0.0) * (m - k) / (k * m))
            da = np.sqrt(np.maximum(V, 0.0) * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-12
            aa = np.maximum(a, 0.0)
            ent = -k * b * np.log(b) - (m - k) * np.where(
                aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    out = np.where(C >= 1.0 - 1e-15, 0.0, best)
    out = np.where(C <= 1.0 / 3.0 + 1e-14, math.log(3.0), out)
    lo = C < 1.0 / 3.0 - 1e-12
    if lo.any():
        out = np.asarray(out, dtype=np.float64).copy()
        out[lo] = TL.phi_vec(C[lo])
    return out


def stats_from_D(D, wt, n=None, phi=phi_fast):
    """Exact prefix-trie statistics over D in its current column order."""
    D = np.asarray(D)
    if n is None:
        n = D.shape[1]
    m = len(D)
    wt = np.asarray(wt)
    if m == 0:
        return {"D": 0, "Z": 0.0, "E_a": 0.0, "target": 0.0, "C_full": 0.0,
                "R_phi": -float("inf"), "R2": -float("inf"), "R_J": -float("inf"),
                "R_full": -float("inf"), "EC": [], "Ephi": [], "Eneg": []}
    if n == N:
        w = U_POW[wt.astype(np.int64)]
    else:
        w = U1 ** wt.astype(np.float64)
    Z = float(w.sum())
    r = w / Z
    Ea = float(np.sum(r * wt))
    target = Ea * LN1U
    Cfull = float(np.sum(r * r))
    pows = (7 ** np.arange(n - 1, -1, -1)).astype(np.int64)
    keys_all = D[:, :n].astype(np.int64) @ pows
    order = np.argsort(keys_all, kind="stable")
    keys = keys_all[order]
    wk = r[order]
    Ephi = np.empty(n)
    Eneg = np.empty(n)
    EC = np.empty(n)
    for i in range(n):
        div_child = int(7 ** (n - 1 - i))
        cc = keys // div_child
        ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
        cw = np.add.reduceat(wk, ch_start)
        if i == 0:
            gm = np.array([1.0])
            parent_idx = np.zeros(len(cw), dtype=np.int64)
        else:
            div_parent = int(7 ** (n - i))
            pc = keys // div_parent
            pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
            gm = np.add.reduceat(wk, pstart)
            parent_idx = np.searchsorted(pstart, ch_start, side="right") - 1
        sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        EC[i] = float(np.sum(gm * C))
        Eneg[i] = float(np.sum(gm * (-np.log(C))))
        Ephi[i] = float(np.sum(gm * phi(C)))
    return {
        "D": int(m), "Z": Z, "E_a": Ea, "target": target, "C_full": Cfull,
        "R_phi": float(np.sum(Ephi) - target),
        "R2": float(np.sum(Eneg) - target),
        "R_J": float(-np.sum(np.log(EC)) - target),
        "R_full": float(-math.log(Cfull) - target),
        "EC": EC.tolist(), "Ephi": Ephi.tolist(), "Eneg": Eneg.tolist(),
    }


_cache = {}
_infeasible = {}


def compact(rec):
    """JSON-friendly compact record (drops per-level arrays)."""
    if rec is None:
        return None
    out = {
        "K": [[int(x) for x in row] for row in rec["K"]],
        "rank": int(rec.get("rank", RANK)),
        "pivots": [int(x) for x in rec.get("pivots", [])],
        "D": int(rec["D"]),
        "hit_bad": int(rec.get("hit_bad", 0)),
        "R_phi": float(rec["R_phi"]),
        "R2": float(rec["R2"]),
        "R_J": float(rec["R_J"]),
        "R_full": float(rec["R_full"]),
        "E_a": float(rec["E_a"]),
        "target": float(rec["target"]),
        "C_full": float(rec["C_full"]),
        "Z": float(rec["Z"]),
    }
    if "R2_order" in rec:
        out["R2_order"] = float(rec["R2_order"])
    return out


def evaluate(K, check_hitting=True, use_cache=True, need_stats=True):
    """Full evaluation of a 7 x 21 generator matrix K over F7.

    Returns rec dict or None if rank < 7 or (check_hitting and not hitting).
    rec['K'] is a nested list of ints.  Cache keyed by canonical RREF bytes.
    """
    rr = rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if use_cache:
        if key in _cache:
            return _cache[key]
        if check_hitting and key in _infeasible:
            return None
    bad = None
    if check_hitting:
        bad = hitting_bad(R)
        if bad != 0:
            if use_cache:
                _infeasible[key] = bad
            return None
    rec = {"K": R.tolist(), "rank": RANK, "pivots": list(piv), "hit_bad": 0 if bad is None else int(bad)}
    if need_stats:
        D, wt = buildD(R)
        st = stats_from_D(D, wt)
        rec.update(st)
    else:
        D, wt = buildD(R)
        rec["D"] = int(len(D))
    if use_cache:
        _cache[key] = rec
    return rec


def evaluate_with_D(K, use_cache=True, check_hitting=True):
    """Like evaluate but also returns (rec, D, wt) for order searches."""
    rr = rref_mod7(K)
    if rr is None:
        return None, None, None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if use_cache and key in _cache:
        rec = _cache[key]
        D, wt = buildD(np.array(rec["K"], dtype=np.int64))
        return rec, D, wt
    if check_hitting:
        bad = hitting_bad(R)
        if bad != 0:
            if use_cache:
                _infeasible[key] = bad
            return None, None, None
    D, wt = buildD(R)
    st = stats_from_D(D, wt)
    rec = {"K": R.tolist(), "rank": RANK, "pivots": list(piv), "hit_bad": 0}
    rec.update(st)
    if use_cache:
        _cache[key] = rec
    return rec, D, wt


def order_stats(D, wt, perm):
    """R_phi/R2 for a coordinate order permutation `perm` of D columns."""
    Dp = np.asarray(D)[:, perm]
    return stats_from_D(Dp, wt)


def near_bad_sets(K):
    """For a HITTING rank-7 code K, return per-column unique-forbidden sets.

    E[j] = list of nonzero coefficient vectors a (rows of A, values 0..6) such
    that aK has coordinate in {3,4} ONLY at column j (cj = (aK)_j in {3,4}).
    For any replacement of column j by K[:,j] + v, the number of bad codewords
    of the new code is exactly
        #{a in E[j] : (a.v mod 7) not in {0, 3-cj(a) mod 7}}.
    (If the new matrix has rank < 7 the formula is moot; rref_mod7 returns None.)
    """
    Rf = np.asarray(K, dtype=np.float32) % 7
    Vr = (np.rint(_COF @ Rf).astype(np.int16) % 7).astype(np.int8)
    forb = (Vr == 3) | (Vr == 4)
    tf = forb.sum(axis=1)
    idx1 = np.flatnonzero(tf == 1)
    out = []
    for j in range(N):
        sel = idx1[forb[idx1, j]]
        out.append({"A": _CO[sel].copy(), "cj": Vr[sel, j].copy(), "idx": sel.astype(np.int32)})
    return out


def column_replace_bad(Ej, v):
    """Exact bad-codeword count after replacing column j by col_j + v.

    Ej is E[j] from near_bad_sets(K) for the current hitting rank-7 K.
    """
    A = Ej["A"].astype(np.int16)
    cj = Ej["cj"].astype(np.int16)
    t = (A @ np.asarray(v, dtype=np.int16)) % 7
    allowed = np.where(cj == 3, (t == 0) | (t == 1), (t == 0) | (t == 6))
    return int(np.sum(~allowed))


def bool_ok_column(Ej, v):
    """Vectorized feasibility test for many v (v: (m,7)) on one column."""
    A = Ej["A"].astype(np.int16)
    cj = Ej["cj"].astype(np.int16)
    TV = (np.asarray(v, dtype=np.int16) @ A.T) % 7
    allowed = np.where(cj[None, :] == 3, (TV == 0) | (TV == 1), (TV == 0) | (TV == 6))
    return np.all(allowed, axis=1)


def save_json(path, obj):
    import json
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)
