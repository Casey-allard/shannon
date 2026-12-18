"""Shared float64 helpers for the 'marginals' seat (n = 3, any s).

Definitions follow research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_C1N3.md section 1.
State index x = 49*x1 + 7*x2 + x3 (np.kron order), coordinates k = 0, 1, 2.
Split k | rest: block A = {k}, block B = the other two coordinates (in increasing order).
"""
import gzip
import itertools
import json
from pathlib import Path

import numpy as np


def load_json(path):
    """Read a .json or .json.gz file."""
    path = Path(path)
    if path.suffix == '.gz':
        with gzip.open(path, 'rt') as f:
            return json.load(f)
    return json.loads(path.read_text())


def save_json(path, obj):
    path = Path(path)
    if path.suffix == '.gz':
        with gzip.open(path, 'wt') as f:
            json.dump(obj, f)
    else:
        path.write_text(json.dumps(obj) + '\n')

A7 = np.zeros((7, 7))
for _i in range(7):
    A7[_i, (_i + 1) % 7] = A7[_i, (_i - 1) % 7] = 1
ONES7 = np.ones((7, 7))
# per-coordinate adjacency indicators a_k(x, y) = 1[x_k ~ y_k] on 343 x 343
ADJK = [np.kron(np.kron(A7 if k == 0 else ONES7, A7 if k == 1 else ONES7), A7 if k == 2 else ONES7) for k in range(3)]
ADJ = ADJK[0] + ADJK[1] + ADJK[2]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S85B = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
        129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
        253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301, 302, 303, 306, 318, 320, 321,
        325, 327, 330, 335, 337, 338, 339, 342]


def W1_of(s):
    return np.eye(7) + s * A7


def W3_of(s):
    W1 = W1_of(s)
    return np.kron(np.kron(W1, W1), W1)


def m1_of(s):
    """Global n = 1 minimum by enumerating all supports (exact up to float)."""
    W1 = W1_of(s)
    best, bp = np.inf, None
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            try:
                zz = np.linalg.solve(W1[np.ix_(S_, S_)], np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if (zz <= 0).any():
                continue
            pp = np.zeros(7)
            pp[list(S_)] = zz / zz.sum()
            if (W1 @ pp >= 1 / zz.sum() - 1e-14).all() and 1 / zz.sum() < best:
                best, bp = 1 / zz.sum(), pp
    return best, bp


def kkt(W, S, maxit=400):
    """Active-set KKT solve started from support S. Returns (p, m, support tuple, slack) or None."""
    S = set(int(i) for i in S)
    N = len(W)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist()), sl
    return None


def m2_branch(s):
    """n = 2 branch value from the S20 active set (numerically global on [0.5575, 0.6575])."""
    W1 = W1_of(s)
    r = kkt(np.kron(W1, W1), S20)
    return r[1], r[0]


def lam_min(p, W):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def c1_only(p, W):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return 2 * Vh + E - (Q * R * R).sum()


def ent(v):
    v = np.asarray(v).ravel()
    v = v[v > 0]
    return float(-(v * np.log(v)).sum())


REST = {0: (1, 2), 1: (0, 2), 2: (0, 1)}


def marg(p, keep):
    """Marginal of p (length 343) on the coordinates in `keep` (sorted tuple), flattened in kron order."""
    P = p.reshape(7, 7, 7)
    drop = tuple(k for k in range(3) if k not in keep)
    return P.sum(axis=drop).ravel()


def stats(p, s, W=None, with_lam=True):
    """All C1 quantities plus split / marginal statistics for a KKT point p at parameter s."""
    if W is None:
        W = W3_of(s)
    W1 = W1_of(s)
    W2 = np.kron(W1, W1)
    S = np.flatnonzero(p > 0)
    ps, Ws = p[S], W[np.ix_(S, S)]
    m = float(ps @ Ws @ ps)
    Q = np.outer(ps, ps) * Ws / m
    Ak = [ADJK[k][np.ix_(S, S)] for k in range(3)]
    hk = [(Ws * Ak[k]) @ ps / m for k in range(3)]
    Ek = [float((Q * Ak[k]).sum()) for k in range(3)]
    rk = [Ak[k] - hk[k][:, None] - hk[k][None, :] + Ek[k] for k in range(3)]
    h, E = hk[0] + hk[1] + hk[2], sum(Ek)
    A = Ak[0] + Ak[1] + Ak[2]
    u = h - E
    Vh = float((ps * u ** 2).sum())
    Kuu = float(u @ Q @ u)
    VarA = float((Q * A * A).sum() - E * E)
    r = rk[0] + rk[1] + rk[2]
    Varr = float((Q * r * r).sum())
    C1 = 2 * Vh + E - Varr
    Theta = 2 * Vh - (VarA - E)
    D = float((Q * (h[:, None] - h[None, :]) ** 2).sum())
    out = dict(m=m, support=len(S), E=E, Vh=Vh, Kuu=Kuu, VarA=VarA, Varr=Varr, C1=C1, Theta=Theta, D=D,
               x=Kuu / Vh, y=(VarA - E) / (2 * Vh), H=ent(ps))
    if with_lam:
        out['lam_min'] = lam_min(p, W)
    # per-coordinate C1 pieces c_k and pair cross terms kappa_kl:  C1 = sum_k c_k + 2 sum_{k<l} kappa_kl
    ck, kap = [], {}
    for k in range(3):
        uk = hk[k] - Ek[k]
        ck.append(float(2 * (ps * uk ** 2).sum() + Ek[k] - (Q * rk[k] ** 2).sum()))
    for k, l in ((0, 1), (0, 2), (1, 2)):
        uk, ul = hk[k] - Ek[k], hk[l] - Ek[l]
        kap[(k, l)] = float(2 * (ps * uk * ul).sum() - (Q * rk[k] * rk[l]).sum())
    out['c_k'] = ck
    out['kappa'] = [kap[(0, 1)], kap[(0, 2)], kap[(1, 2)]]
    assert abs(sum(ck) + 2 * sum(kap.values()) - C1) < 1e-10, 'pairwise C1 decomposition failed'
    # one-site marginals, pair marginals, split gains, mutual information
    pk = [marg(p, (k,)) for k in range(3)]
    mk = [float(v @ W1 @ v) for v in pk]
    Hk = [ent(v) for v in pk]
    splits = []
    for k in range(3):
        pr = marg(p, REST[k])
        mr = float(pr @ W2 @ pr)
        Hr = ent(pr)
        # split pieces of C1: C1 = C1_k + C1_rest + 2 kappa_split
        uk = hk[k] - Ek[k]
        hr = h - hk[k]
        Er = E - Ek[k]
        ur = hr - Er
        rr = r - rk[k]
        C1r = float(2 * (ps * ur ** 2).sum() + Er - (Q * rr ** 2).sum())
        kap_s = float(2 * (ps * uk * ur).sum() - (Q * rk[k] * rr).sum())
        covq = float((Q * Ak[k] * (A - Ak[k])).sum() - Ek[k] * Er)
        # q-mutual information between (X_k, Y_k) and (X_rest, Y_rest)
        xs = np.array([np.unravel_index(i, (7, 7, 7)) for i in S])
        a_k = xs[:, k][:, None] * 7 + xs[:, k][None, :]
        rest = REST[k]
        a_r = (xs[:, rest[0]] * 7 + xs[:, rest[1]])[:, None] * 49 + (xs[:, rest[0]] * 7 + xs[:, rest[1]])[None, :]
        qk = np.bincount(a_k.ravel(), weights=Q.ravel(), minlength=49)
        qr = np.bincount(a_r.ravel(), weights=Q.ravel(), minlength=49 * 49)
        Iq = ent(qk) + ent(qr) - ent(Q)
        splits.append(dict(k=k, m_k=mk[k], m_rest=mr, prod=mk[k] * mr, gain=mk[k] * mr - m,
                           relgain=1 - m / (mk[k] * mr), MI_p=Hk[k] + Hr - out['H'], MI_q=Iq,
                           C1_k=ck[k], C1_rest=C1r, kappa_split=kap_s, covq_a=covq, E_k=Ek[k]))
        assert abs(ck[k] + C1r + 2 * kap_s - C1) < 1e-10
    out['splits'] = splits
    out['m_k'] = mk
    out['prod3'] = mk[0] * mk[1] * mk[2]
    out['TC_p'] = sum(Hk) - out['H']
    out['E_k'] = Ek
    # Bernoulli identity: Theta = 2 Vh + sum_k E_k^2 - CC,  CC = 2 sum_{k<l} Cov_q(a_k, a_l)
    cov = [float((Q * Ak[k] * Ak[l]).sum() - Ek[k] * Ek[l]) for k, l in ((0, 1), (0, 2), (1, 2))]
    out['cov_q_pairs'] = cov
    out['CC'] = 2 * sum(cov)
    out['sumE2'] = sum(e * e for e in Ek)
    assert abs(2 * Vh + out['sumE2'] - out['CC'] - Theta) < 1e-10, 'Bernoulli identity failed'
    # q-law of the adjacency pattern (a_1, a_2, a_3) in {0,1}^3, key 'abc'
    pat = {}
    for e in range(8):
        bits = [(e >> (2 - k)) & 1 for k in range(3)]
        mask = (Ak[0] == bits[0]) & (Ak[1] == bits[1]) & (Ak[2] == bits[2])
        pat['%d%d%d' % tuple(bits)] = float(Q[mask].sum())
    out['pattern_q'] = pat
    out['q_x'] = float((ps ** 2).sum() / m)
    # information carried by the adjacency indicators under q: total correlation of (a_1, a_2, a_3)
    # and the mutual information I_q(a_k ; (a_l)_{l != k}) for each split
    pv = np.array([pat['%d%d%d' % ((e >> 2) & 1, (e >> 1) & 1, e & 1)] for e in range(8)]).reshape(2, 2, 2)
    Hb = [ent(pv.sum(axis=tuple(j for j in range(3) if j != k))) for k in range(3)]
    out['TC_pattern'] = sum(Hb) - ent(pv)
    out['I_pattern_split'] = [Hb[k] + ent(pv.sum(axis=k)) - ent(pv) for k in range(3)]
    return out
