#!/usr/bin/env python3
"""Search for minimisers of m_3(s) = min_{p in simplex} p^T W p, W = (I + s A(C7))^{tensor 3}, below the
record p* at s = 3/5, by bifurcation-seeded upward continuation from just above u1 = 1/(2 cos(pi/7)).

Why: generic multistart (Waves 4-6, 3,600+ starts) never found the two lowest points B and p*; both came
from continuation that touches u1, where the uniform point is critical along 218 Fourier modes.
Families: F1/F2 seed at s=.560/.575 along random mixtures of negative-curvature modes, continue to .60;
F3 biases toward the most negative modes; F4 kicks p* itself. Then active-set KKT refinement, dedupe,
C1 at the lowest points, and p*'s own branch tracked from .60 down toward u1.
Float64 throughout; any point below the record must be confirmed with the exact checker.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'm3_search_out.json')
rng = np.random.default_rng(20261218)
SMOKE = os.environ.get('SMOKE') == '1'
NB, SC = (16, 0.02) if SMOKE else (2048, 1.0)
IT = lambda k: max(5, int(k * SC))
U1 = 1 / (2 * np.cos(np.pi / 7))
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
X = np.array([(a, b, c) for a in range(7) for b in range(7) for c in range(7)])
D = (X[:, None, :] - X[None, :, :]) % 7
ADJ = ((D == 1) | (D == 6)).sum(axis=2)            # a(x,y): coordinates at distance 1
OK = ((D == 0) | (D == 1) | (D == 6)).all(axis=2)  # W_xy != 0


def Wmat(s):
    W1 = np.eye(7) + s * A7
    return np.kron(np.kron(W1, W1), W1)


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    cond = U - css / k > 0
    rho = V.shape[1] - 1 - np.argmax(cond[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, W, iters):
    L = 2 * np.linalg.eigvalsh(W)[-1]
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ W) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / L) * (y @ W))
        fn = ((xn @ W) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx                                  # adaptive restart
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x, fx


def kkt_refine(p, W, maxit=400):
    S = set(np.flatnonzero(p > 1e-9).tolist())
    for _ in range(maxit):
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
        full = np.zeros(343)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, idx
    return None


def c1(p, W):
    m = p @ W @ p
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    Vr = (Q * R * R).sum()
    VarA = (Q * As * As).sum() - E * E
    return {'C1': 2 * Vh + E - Vr, 'Theta': 2 * Vh - (VarA - E), 'E': E}


def lam_min_KT(p, W):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
N87 = [17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200, 17329000, 433225, 433225, 13995880,
       433225, 433225, 17329000, 433225, 13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880, 17744896,
       17329000, 433225, 433225, 433225, 433225, 17329000, 17329000, 433225, 433225, 13995880, 13995880, 5555200, 433225,
       9840640, 9840640, 5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880, 5555200, 5555200, 17329000,
       5555200, 17329000, 433225, 433225, 13995880, 7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600,
       7694080, 10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000, 433225, 433225, 7694080, 3577600, 9840640,
       978250, 4332250, 9840640, 2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640]
PSTAR = np.zeros(343)
PSTAR[S87] = np.array(N87) / 623985576
M_STAR = 2218112 / 77998197
W60 = Wmat(0.6)
chk = c1(PSTAR, W60)
assert abs(PSTAR @ W60 @ PSTAR - M_STAR) < 1e-15 and abs(chk['C1'] - 0.3959177195645597) < 1e-10, chk
log = {'u1': U1, 'm_star': M_STAR, 'families': {}, 'started': time.strftime('%H:%M:%S')}


def seeds_modes(s0, B, bias):
    w, V = np.linalg.eigh(Wmat(s0))
    neg = np.flatnonzero(w < -1e-12)
    coef = rng.standard_normal((B, len(neg))) * (np.abs(w[neg]) ** bias)[None, :]
    v = coef @ V[:, neg].T
    eps = rng.uniform(0.2, 0.95, B) * (1 / 343) / np.abs(v).max(axis=1)
    return proj(1 / 343 + eps[:, None] * v), len(neg)


def continue_up(P, s0, step=0.0025, per=1000, final=3000):
    per, final = IT(per), IT(final)
    s = s0
    while s < 0.6 - 1e-12:
        s = min(0.6, s + step)
        P, f = fista(P, Wmat(s), per if s < 0.6 else final)
    return P, f


finals = []
plan = [('F1 seed s=.560 all negative modes', 0.560, 0.0), ('F2 seed s=.575 all negative modes', 0.575, 0.0),
        ('F3 seed s=.560 biased to most negative modes', 0.560, 2.0)]
for name, s0, bias in plan:
    for rep in range(2):
        t0 = time.time()
        P0, nneg = seeds_modes(s0, NB, bias)
        P0, _ = fista(P0, Wmat(s0), IT(1500))
        P, f = continue_up(P0, s0)
        finals.append(P)
        log['families'].setdefault(name, []).append({'negative_modes': nneg, 'min_m': float(f.min()), 'seconds': round(time.time() - t0)})
        print(name, rep, 'min m %.13f' % f.min(), 'below record:', int((f < M_STAR - 1e-12).sum()), flush=True)
for rep in range(2):
    t0 = time.time()
    sig = rng.uniform(0.3, 3.0, NB)[:, None]
    K = PSTAR[None, :] * np.exp(sig * rng.standard_normal((NB, 343))) + rng.uniform(0, 4e-3, (NB, 1)) * (rng.random((NB, 343)) < 0.05)
    P, f = fista(K / K.sum(axis=1, keepdims=True), W60, IT(5000))
    finals.append(P)
    log['families'].setdefault('F4 kicks of p*', []).append({'min_m': float(f.min()), 'seconds': round(time.time() - t0)})
    print('F4', rep, 'min m %.13f' % f.min(), flush=True)

P = np.vstack(finals)
fv = ((P @ W60) * P).sum(axis=1)
order = np.argsort(fv)
seen, pts = {}, []
for b in order[:3000]:
    r = kkt_refine(P[b], W60)
    if r is None:
        continue
    full, m, idx = r
    key = round(m, 11)
    if key in seen:
        seen[key]['hits'] += 1
        continue
    seen[key] = {'m': m, 'support': len(idx), 'hits': 1, 'idx': idx.tolist(), 'p': full}
    pts.append(seen[key])
pts.sort(key=lambda d: d['m'])
top = []
for d in pts[:15]:
    st = c1(d['p'], W60)
    top.append({'m': d['m'], 'm_minus_m_star': d['m'] - M_STAR, 'support': d['support'], 'hits': d['hits'],
                'C1': st['C1'], 'Theta': st['Theta'], 'lambda_min_K_T': lam_min_KT(d['p'], W60),
                'same_as_p_star': bool(abs(d['m'] - M_STAR) < 1e-11),
                'support_idx': d['idx'] if d['m'] < M_STAR + 1e-9 else None})
log.update({'seeds_total': int(len(P)), 'distinct_kkt_points_refined': len(pts), 'lowest': top,
            'n_below_record': sum(1 for d in pts if d['m'] < M_STAR - 1e-11),
            'hits_on_p_star_value': int(sum(d['hits'] for d in pts if abs(d['m'] - M_STAR) < 1e-11))})
print('distinct KKT points:', len(pts), '| below record:', log['n_below_record'], '| lowest m %.13f' % pts[0]['m'], flush=True)

track, p, s = [], PSTAR.copy(), 0.6
while s > U1 + 1e-4:
    W = Wmat(s)
    r = kkt_refine(p, W)
    if r is None:
        break
    p, m, idx = r
    st = c1(p, W)
    track.append({'s': round(s, 6), 'm': m, 'support': len(idx), 'C1': st['C1'], 'Theta': st['Theta']})
    if len(idx) >= 343:
        break
    s -= 0.0025
log['p_star_branch_down'] = track
log['finished'] = time.strftime('%H:%M:%S')
OUT.write_text(json.dumps(log, indent=1) + '\n')
print('branch points:', len(track), '| C1 range %.6f..%.6f' % (min(t['C1'] for t in track), max(t['C1'] for t in track)), flush=True)
