#!/usr/bin/env python3
"""Phase 93 w1: fast exact n18 evaluator + hitting-feasibility machinery.

n18 baseline K18 (6x18, rank6, D2069, R_phi .8201487036600246 float).
Any strict n18 R_phi lower by delta lowers n27 = n18_new (+) n9 KORDER by exactly
delta (additive block theorem), and n48=n21(+)n18,n57=n21^2(+)n18? (n57 uses
n21^2(+)n15 independent).
"""
from __future__ import annotations
import itertools, time, json
import numpy as np
import n27_lib91 as N

K18 = N.K18_NP.astype(np.int64)
P7 = 7
BASE_R18 = float(N.stats_D(N.build_D_rref(K18, 18, 6)[0],
                           N.build_D_rref(K18, 18, 6)[1], n=18)['R_phi'])

# cached ternary 9 tables
_T9 = np.array(list(itertools.product((-1, 0, 1), repeat=9)), dtype=np.int8)
_T9f = _T9.astype(np.float32)
_T9i = _T9.astype(np.int32)
_POW7_6 = np.array([7 ** i for i in range(6)], dtype=np.int64)


def enc6(S):
    return (S[:, 0].astype(np.int64) + 7 * S[:, 1].astype(np.int64) +
            49 * S[:, 2].astype(np.int64) + 343 * S[:, 3].astype(np.int64) +
            2401 * S[:, 4].astype(np.int64) + 16807 * S[:, 5].astype(np.int64))


# hitting masks over all nonzero c in F7^6 (117648 words)
_idx6 = np.arange(1, 7 ** 6, dtype=np.int64)
C6 = np.empty((len(_idx6), 6), dtype=np.int32)
for _i in range(6):
    C6[:, _i] = ((_idx6 // 7 ** _i) % 7).astype(np.int32)
ALL6 = (1 << len(C6)) - 1
C6f = C6.astype(np.float32)
# representatives of +- classes among nonzero F7^6 vectors
_REPS6 = []
for _x in range(1, 7 ** 6):
    _ds = [(_x // 7 ** _i) % 7 for _i in range(6)]
    if next(d for d in _ds if d) <= 3:
        _REPS6.append(_ds)
REPS6 = np.array(_REPS6, dtype=np.int32)
_len6 = len(C6)
_nb6 = (_len6 + 7) // 8
_mask_cache = {}


def mask_vec(v):
    v = np.asarray(v, dtype=np.int32)
    key = v.tobytes()
    m = _mask_cache.get(key)
    if m is None:
        vals = (C6f @ v.astype(np.float32))
        pi = np.rint(vals).astype(np.int16) % 7
        hit = ((pi == 3) | (pi == 4)).astype(np.uint8)
        m = int.from_bytes(np.packbits(hit, bitorder='little').tobytes(), 'little')
        if len(_mask_cache) < 200000:
            _mask_cache[key] = m
    return m


def Uvecs_from_mask(U):
    bits = np.unpackbits(np.frombuffer(int(U).to_bytes(_nb6, 'little'), dtype=np.uint8),
                         bitorder='little')[:_len6]
    return C6[bits.astype(bool)]


def feasible_list(ms, j):
    o = 0
    for k in range(len(ms)):
        if k != j:
            o |= ms[k]
    U = ALL6 & ~o
    if U == 0:
        return np.arange(len(REPS6), dtype=np.int32)
    Us = Uvecs_from_mask(U)
    vals = (REPS6 @ Us.T) % 7
    ok = ((vals == 3) | (vals == 4)).all(axis=1)
    return np.nonzero(ok)[0].astype(np.int32)


def hit_masks_of(K):
    return [mask_vec(np.asarray(K)[:, j]) for j in range(K.shape[1])]


def full_hitting_bad(K):
    """Exact scan of all 117648 nonzero c in F7^6 (float32 exact)."""
    Kf = np.asarray(K, dtype=np.float32)
    prod = C6f @ Kf
    pi = np.rint(prod).astype(np.int16) % 7
    hit = ((pi == 3) | (pi == 4)).any(axis=1)
    return int((~hit).sum())


def fast_D18(K):
    """Exact signed kernel D for rank6 6x18 K by MITM over 3^9 x 3^9."""
    K = np.asarray(K, dtype=np.float32)
    KL = np.ascontiguousarray(K[:, :9]); KR = np.ascontiguousarray(K[:, 9:])
    SL = np.rint(_T9f @ KL.T).astype(np.int16) % 7
    SR = np.rint(_T9f @ KR.T).astype(np.int16) % 7
    kL = enc6(SL)
    kRraw = enc6(SR)
    # need kL == -kR mod7 coordinatewise
    # negate mod7: (7 - s) % 7
    kR = enc6((7 - SR) % 7)
    order = np.argsort(kL, kind='stable')
    sk = kL[order]
    lo = np.searchsorted(sk, kR, 'left')
    hi = np.searchsorted(sk, kR, 'right')
    cnt = hi - lo
    sel = np.nonzero(cnt > 0)[0]
    counts = cnt[sel].astype(np.int64)
    total = int(counts.sum())
    rep_r = np.repeat(sel, counts)
    starts = np.repeat(lo[sel].astype(np.int64), counts)
    cum = np.cumsum(counts) - counts
    within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
    left_idx = order[starts + within]
    D = np.empty((total, 18), dtype=np.int8)
    D[:, :9] = _T9[left_idx]
    D[:, 9:] = _T9[rep_r]
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt


def eval18(K, check_rank=True, check_hit=False):
    K = np.asarray(K, dtype=np.int64) % 7
    rank = None
    if check_rank:
        import lib91 as L
        rank = int(L.rank_mod7(K))
        if rank < 6:
            return dict(rank=rank, valid=False)
    bad = full_hitting_bad(K) if check_hit else None
    D, wt = fast_D18(K)
    st = N.stats_D(D, wt, n=18)
    return dict(rank=6 if check_rank else None, bad=bad, D=int(len(D)),
                R_phi=float(st['R_phi']), R2=float(st['R2']),
                R_J=float(st['R_J']), R_full=float(st['R_full']),
                Ea=float(st['Ea']), Z=float(st['Z']), C_full=float(st['C_full']))


def setup_baseline():
    ms = hit_masks_of(K18)
    lists = [feasible_list(ms, j) for j in range(18)]
    return ms, lists
