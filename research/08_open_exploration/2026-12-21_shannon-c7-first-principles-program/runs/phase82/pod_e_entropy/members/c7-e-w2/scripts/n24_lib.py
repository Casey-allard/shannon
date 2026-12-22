"""n24_lib.py -- fast exact evaluator for rank-8 hitting subspaces K <= F_7^24.

Definitions identical to Phase70 tensor_lib / Phase66 lib_eval:
  D(K) = {d in {-1,0,1}^24 : d K^T = 0 mod 7}, weight u^{wt(d)}, u=1/(2cos(pi/7)).
  R_phi = sum_i E[phi(C_i)] - E_a ln(1/u)  (natural logs; order-dependent).
  R2 = sum_i E[-log C_i] - target (permutation invariant).
  R_J = -sum_i log(E[C_i]) - target.
  R_full = -log C_full - target.
  HminusL = sum_i E[H(Y_i|prefix)] - target.

Hitting: every nonzero rowspace codeword has a coordinate in {3,4} mod 7.
Fast exact check: in RREF pivot coordinates equal the coefficients a_i, so any
bad word must have pivot coefficients in {0,1,2,5,6}; enumerate those 5^8-1
candidates and test only the non-pivot columns.

Vectorized D build: split 12+12 signed MITM (3^12 each side), syndrome keys
base-7 (rank 8 -> key < 7^8, int32). Vectorized exact prefix-trie statistics
use compact prefix-group ids (no 7^24 integer overflow) and vectorized phi7.
"""
import itertools
import math
import numpy as np

P = 7
N = 24
RANK = 8
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)

# ---- signed half tables (values 0,1,6 == 0,+1,-1 mod 7), 12 coordinates ----
_D12 = np.array(list(itertools.product((0, 1, 6), repeat=12)), dtype=np.int8)
_W12 = (_D12 != 0).sum(axis=1).astype(np.int8)
_D12f = _D12.astype(np.float32)
_POW8 = (7 ** np.arange(7, -1, -1)).astype(np.int32)

# ---- pivot-coefficient candidate table: entries in {0,1,2,5,6}^8 minus 0 ----
_ND = np.array(list(itertools.product((0, 1, 2, 5, 6), repeat=8)), dtype=np.int8)
_ND_NONZERO = np.any(_ND != 0, axis=1)
_ND = _ND[_ND_NONZERO]
_NDf = _ND.astype(np.float32)

U_POW = np.array([U1 ** k for k in range(N + 1)], dtype=np.float64)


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
    """Exact nonzero codeword count with no coordinate in {3,4}.

    Pivot-coefficient reduction: only coefficients in {0,1,2,5,6}^8 minus 0
    can be bad; check the non-pivot columns (RREF is required, or computed)."""
    rr = rref_mod7(K)
    if rr is None:
        return -1
    R, piv = rr
    npr = [c for c in range(R.shape[1]) if c not in piv]
    if not npr:
        return int(len(_ND))
    Kf = R.astype(np.float32)
    V = _NDf @ Kf[:, npr]
    Vi = np.rint(V).astype(np.int16) % 7
    hit = np.any((Vi == 3) | (Vi == 4), axis=1)
    return int(np.sum(~hit))


def hitting_bad_full(K, chunk=600000):
    """Independent full 7^8-1 coefficient enumeration (for validation/cross-check)."""
    Kf = np.asarray(K, dtype=np.float32) % 7
    bad = 0
    total = 7 ** RANK
    for st in range(1, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        cs = np.empty((en - st, RANK), dtype=np.float32)
        t = idx.copy()
        for j in range(RANK):
            cs[:, j] = t % 7
            t //= 7
        V = cs @ Kf
        V = np.rint(V).astype(np.int32) % 7
        hit = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.sum(~hit))
    return bad


def buildD(K):
    """Exact signed kernel D(K) by 12+12 MITM; returns (D int8 (m,24) values 0,1,6, wt int8)."""
    R = np.asarray(K, dtype=np.float32) % 7
    K1 = R[:, :12]
    K2 = R[:, 12:]
    synL = np.rint(_D12f @ K1.T).astype(np.int32) % 7
    keyL = (synL * _POW8).sum(axis=1)
    synR = np.rint(_D12f @ K2.T).astype(np.int32) % 7
    negR = (7 - synR) % 7
    keyR = (negR * _POW8).sum(axis=1)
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
    a_off = pos // nb_g
    b_off = pos % nb_g
    Aidx = orderL[li0[grp] + a_off]
    Bidx = orderR[ri0[grp] + b_off]
    D = np.hstack([_D12[Aidx], _D12[Bidx]])
    wt = (_W12[Aidx].astype(np.int16) + _W12[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt


def stats_from_D(D, wt, n=None, perm=None):
    """Vectorized exact prefix-trie statistics over coordinate order `perm`.

    D: (m,n) int8 with symbols 0,1,6; wt: (m,) Hamming weight; perm: optional
    column order list.  Uses compact group ids; no large base-7 key needed."""
    if n is None:
        n = D.shape[1]
    m = len(D)
    if m == 0:
        return None
    w = U_POW[wt.astype(np.int64)]
    Z = float(w.sum())
    r = w / Z
    Ea = float(np.sum(r * wt))
    target = Ea * LN1U
    Cfull = float(np.sum(r * r))
    cols = range(n) if perm is None else perm
    gid_prev = np.zeros(m, dtype=np.int64)
    gm = np.array([1.0], dtype=np.float64)
    EC = np.empty(n, dtype=np.float64)
    Ephi = np.empty(n, dtype=np.float64)
    Eneg = np.empty(n, dtype=np.float64)
    EH = np.empty(n, dtype=np.float64)
    for i, ci in enumerate(cols):
        key = gid_prev * 7 + D[:, ci].astype(np.int64)
        uniq, inv = np.unique(key, return_inverse=True)
        cw = np.bincount(inv, weights=r, minlength=len(uniq))
        par = uniq // 7
        sumsq = np.bincount(par, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        EC[i] = float(np.sum(gm * C))
        Eneg[i] = float(np.sum(gm * (-np.log(C))))
        Ephi[i] = float(np.sum(gm * phi7(C)))
        ratio = cw / gm[par]
        hh = np.where(ratio > 0, -ratio * np.log(np.where(ratio > 0, ratio, 1.0)), 0.0)
        hpar = np.bincount(par, weights=hh, minlength=len(gm))
        EH[i] = float(np.sum(gm * hpar))
        gid_prev = inv
        gm = cw
    return {
        'D': int(m),
        'Z': Z,
        'E_a': Ea,
        'target': target,
        'C_full': Cfull,
        'R_phi': float(np.sum(Ephi) - target),
        'R2': float(np.sum(Eneg) - target),
        'R_J': float(-np.sum(np.log(EC)) - target),
        'R_full': float(-math.log(Cfull) - target),
        'HminusL': float(np.sum(EH) - target),
        'EC': EC.tolist(),
        'Ephi': Ephi.tolist(),
        'Eneg': Eneg.tolist(),
        'EH': EH.tolist(),
    }


def rphi_order(D, w, Z, target, perm):
    """Fast exact R_phi only for the given coordinate order; w/Z/target fixed."""
    m = len(D)
    r = w / Z
    gid_prev = np.zeros(m, dtype=np.int64)
    gm = np.array([1.0], dtype=np.float64)
    Ephi_sum = 0.0
    for ci in perm:
        key = gid_prev * 7 + D[:, ci].astype(np.int64)
        uniq, inv = np.unique(key, return_inverse=True)
        cw = np.bincount(inv, weights=r, minlength=len(uniq))
        par = uniq // 7
        sumsq = np.bincount(par, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        Ephi_sum += float(np.sum(gm * phi7(C)))
        gid_prev = inv
        gm = cw
    return Ephi_sum - target


_cache = {}


def evaluate(K, use_cache=True, check_hitting=True, need_D=True):
    """Full exact evaluation of a (8 x 24) generator matrix K.

    Returns rec dict or None if rank<8 / (check_hitting and not hitting)."""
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
    if need_D:
        D, wt = buildD(R)
        st = stats_from_D(D, wt)
        if st is not None:
            rec.update(st)
    if use_cache:
        _cache[key] = rec
    return rec


def rec_to_json(rec):
    out = dict(rec)
    out['K'] = [[int(x) for x in row] for row in rec['K']]
    return out
