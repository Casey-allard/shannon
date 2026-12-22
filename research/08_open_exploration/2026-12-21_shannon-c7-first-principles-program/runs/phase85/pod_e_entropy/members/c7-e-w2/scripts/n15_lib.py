"""n15_lib.py -- self-contained fast exact evaluator for rank-5 hitting subspaces K <= F_7^15.

Adapted for Phase85 w2 from Phase71 w2 n15_fast/n18_lib and Phase84 w2 n18_lib.

Metrics (natural logs):
  D(K) = {d in {-1,0,1}^15 : d K^T = 0 mod 7}, weight u^{wt(d)}, u = 1/(2cos(pi/7)).
  R_phi = sum_i E[phi(C_i)] - E_a ln(1/u), phi = min entropy of 7-letter law with
          collision probability C (two-valued extremizer, supports m<=7 exact).
  R2, R_J, R_full as in lib_eval.
Hitting: every nonzero rowspace codeword has a coordinate in {3,4} mod 7.
D built exactly by 7+8 signed MITM; other splits available for validation.
"""
import itertools, math
import numpy as np

P = 7
N = 15
RANK = 5
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)
U_POW = np.array([U1 ** k for k in range(N + 1)], dtype=np.float64)

# signed half tables (values 0,1,6 == 0,+1,-1 mod 7)
_D7 = np.array(list(itertools.product((0, 1, 6), repeat=7)), dtype=np.int8)
_W7 = (_D7 != 0).sum(axis=1).astype(np.int8)
_D7f = _D7.astype(np.float32)
_D8 = np.array(list(itertools.product((0, 1, 6), repeat=8)), dtype=np.int8)
_W8 = (_D8 != 0).sum(axis=1).astype(np.int8)
_D8f = _D8.astype(np.float32)
_POW5 = (7 ** np.arange(4, -1, -1)).astype(np.int32)

# all nonzero coefficient vectors a in F_7^5 (16806 x 5)
_CO = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
_CO = _CO[np.any(_CO != 0, axis=1)]
_COf = _CO.astype(np.float32)
# all vectors including zero (16807 x 5)
_CALL = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
_CALLf = _CALL.astype(np.float32)


def _phi_loop(C, ms):
    best = np.full(C.shape, np.inf)
    for m in ms:
        for k in range(1, m):
            l = m - k
            v = m * C - 1.0
            ok = v >= -1e-14
            d = np.sqrt(np.maximum(v, 0.0) / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            ok = ok & (a >= -1e-12) & (b <= 1.0 + 1e-12)
            aa = np.maximum(a, 0.0)
            bb = np.minimum(b, 1.0)
            H = np.where(bb > 0, -k * bb * np.log(np.where(bb > 0, bb, 1.0)), 0.0)
            H = H + np.where(aa > 0, -l * aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.minimum(best, np.where(ok, H, np.inf))
    return best


def phi7(C):
    """Vectorized exact two-valued phi on arrays of C in [1/7,1]."""
    C = np.asarray(C, dtype=np.float64)
    out = np.empty(C.shape, dtype=np.float64)
    hi = C >= 1.0 / 3.0 - 1e-12
    if hi.any():
        out[hi] = _phi_loop(C[hi], (2, 3))
    lo = ~hi
    if lo.any():
        out[lo] = _phi_loop(C[lo], (2, 3, 4, 5, 6, 7))
    out = np.where(C <= 1.0 / 7.0 + 1e-15, LN7, out)
    out = np.where(C >= 1.0 - 1e-15, 0.0, out)
    return out


def rref_mod7(rows):
    """RREF over F_7 for a (d x n) array; returns (R, pivots) or None if rank<d."""
    M = np.array(rows, dtype=np.int64) % 7
    nr, nc = M.shape
    piv = []
    r = 0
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


def hitting_bad(K):
    """Brute count nonzero a in F_7^5 with no coordinate of aK in {3,4}."""
    Kf = np.asarray(K, dtype=np.float32) % 7
    idx = None
    for a, b in ((0, 5), (5, 10), (10, 15)):
        if idx is None:
            V = (_COf @ Kf[:, a:b]).astype(np.int32) % 7
        else:
            V = (_COf[idx] @ Kf[:, a:b]).astype(np.int32) % 7
        keep = ~np.any((V == 3) | (V == 4), axis=1)
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0:
            return 0
    return int(len(idx))


def hitting_bad_scalar(K):
    """Independent scalar brute count over all 16806 nonzero a (Python loop)."""
    K = [[int(x) % 7 for x in row] for row in K]
    bad = 0
    for ac in itertools.product(range(7), repeat=5):
        if not any(ac):
            continue
        ok = False
        for j in range(15):
            v = 0
            for r in range(5):
                v += ac[r] * K[r][j]
            if v % 7 in (3, 4):
                ok = True
                break
        if not ok:
            bad += 1
    return bad


def buildD(K, split=7):
    """Exact signed kernel D(K) by split+(15-split) MITM.
    Returns (D int8 (m,15) values 0,1,6, wt int8)."""
    a = int(split)
    assert 1 <= a <= N - 1
    R = np.asarray(K, dtype=np.float32) % 7
    left = np.array(list(itertools.product((0, 1, 6), repeat=a)), dtype=np.int8)
    right = np.array(list(itertools.product((0, 1, 6), repeat=N - a)), dtype=np.int8)
    wl = (left != 0).sum(axis=1).astype(np.int16)
    wr = (right != 0).sum(axis=1).astype(np.int16)
    pw = (7 ** np.arange(RANK - 1, -1, -1)).astype(np.int32)
    synL = (left.astype(np.float32) @ R[:, :a].T).astype(np.int32) % 7
    synR = (right.astype(np.float32) @ R[:, a:].T).astype(np.int32) % 7
    keyL = (synL * pw).sum(axis=1)
    keyR = (((7 - synR) % 7) * pw).sum(axis=1)
    orderL = np.argsort(keyL, kind='stable')
    orderR = np.argsort(keyR, kind='stable')
    ksL = keyL[orderL]
    ksR = keyR[orderR]
    common = np.intersect1d(ksL, ksR, assume_unique=False)
    if len(common) == 0:
        return np.zeros((0, N), dtype=np.int8), np.zeros(0, dtype=np.int8)
    li0 = np.searchsorted(ksL, common, 'left')
    li1 = np.searchsorted(ksL, common, 'right')
    ri0 = np.searchsorted(ksR, common, 'left')
    ri1 = np.searchsorted(ksR, common, 'right')
    na = (li1 - li0).astype(np.int64)
    nb = (ri1 - ri0).astype(np.int64)
    counts = na * nb
    total = int(counts.sum())
    grp = np.repeat(np.arange(len(common)), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nb_g = nb[grp]
    Aidx = orderL[li0[grp] + (pos // nb_g)]
    Bidx = orderR[ri0[grp] + (pos % nb_g)]
    D = np.hstack([left[Aidx], right[Bidx]])
    wt = (wl[Aidx] + wr[Bidx]).astype(np.int8)
    return D, wt


def buildD15(K):
    return buildD(K, 7)


def dset_keys(D):
    pows = (7 ** np.arange(N - 1, -1, -1)).astype(np.int64)
    return np.sort(D.astype(np.int64) @ pows)


def stats_from_D(D, wt, n=None):
    """Vectorized exact prefix-trie statistics (sorted full-key runs)."""
    if n is None:
        n = D.shape[1]
    m = len(D)
    w = U_POW[wt.astype(np.int64)] if n == N else (U1 ** wt.astype(np.int64))
    Z = float(w.sum())
    r = w / Z
    Ea = float(np.sum(r * wt))
    target = Ea * LN1U
    Cfull = float(np.sum(r * r))
    pows = (7 ** np.arange(n - 1, -1, -1)).astype(np.int64)
    keys_all = D[:, :n].astype(np.int64) @ pows
    order = np.argsort(keys_all, kind='stable')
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
            parent_idx = np.searchsorted(pstart, ch_start, side='right') - 1
        sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        EC[i] = float(np.sum(gm * C))
        Eneg[i] = float(np.sum(gm * (-np.log(C))))
        Ephi[i] = float(np.sum(gm * phi7(C)))
    return {
        'D': int(m), 'Z': Z, 'E_a': Ea, 'target': target, 'C_full': Cfull,
        'R_phi': float(np.sum(Ephi) - target),
        'R2': float(np.sum(Eneg) - target),
        'R_J': float(-np.sum(np.log(EC)) - target),
        'R_full': float(-math.log(Cfull) - target),
        'EC': EC.tolist(), 'Ephi': Ephi.tolist(), 'Eneg': Eneg.tolist(),
    }


_cache = {}


def evaluate(K, use_cache=True, check_hitting=True):
    rr = rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if use_cache and key in _cache:
        return _cache[key]
    rec = {'K': R, 'pivots': list(piv), 'rank': RANK}
    bad = hitting_bad(R) if check_hitting else None
    rec['hit_bad'] = bad
    if check_hitting and bad != 0:
        return None
    D, wt = buildD15(R)
    st = stats_from_D(D, wt)
    rec.update(st)
    if use_cache:
        _cache[key] = rec
    return rec


def rec_to_json(rec):
    out = dict(rec)
    out['K'] = [[int(x) for x in row] for row in rec['K']]
    return out
