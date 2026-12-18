#!/usr/bin/env python3
"""Where do the recorded n = 3 supports stop being strict local KKT minimisers as s grows past 1/phi? (float64)

At n = 1 the minimiser switches at s = 1/phi = 0.6180339887 exactly: the P4 block's eigenvalue 1 - s*phi
crosses 0 (n1_symbolic.py). Here every recorded n = 3 support is held fixed and s is swept on a fine grid; at
each s we report the KKT validity on that fixed support: min weight, min off-support slack, and the smallest
eigenvalue of the reduced tangent form (Euclidean, basis of 1-perp). The first failing condition is reported,
together with the number of negative eigenvalues of W_SS itself.
"""
import numpy as np

A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1


def W3(s):
    W1 = np.eye(7) + s * A7
    return np.kron(np.kron(W1, W1), W1)


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
P4K1 = [0, 1, 2, 3, 5]
PROD = sorted(49 * a + b for a in P4K1 for b in S20)       # support of p1 x p2 (coordinate 1 from p1)


def state(W, S):
    S = sorted(S)
    k = len(S)
    Wss = W[np.ix_(S, S)]
    z = np.linalg.solve(Wss, np.ones(k))
    p = np.zeros(len(W))
    p[S] = z / z.sum()
    m = 1 / z.sum()
    sl = np.delete(W @ p - m, S)
    B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
    tmin = np.linalg.eigvalsh(B.T @ Wss @ B)[0]
    neg = int((np.linalg.eigvalsh(Wss) < 0).sum())
    return p[S].min(), sl.min(), tmin, neg, m


for name, S in (('p* S87', S87), ('witness S62', S62), ('S65', S65), ('p1 x p2', PROD)):
    print(name)
    prev = None
    for s in np.round(np.arange(0.600, 0.6301, 0.0005), 4):
        w, sl, tm, neg, m = state(W3(s), S)
        ok = w > 0 and sl > 0 and tm > 0
        tag = ('ok' if ok else 'FAILS:' + ('weight ' if w <= 0 else '') + ('slack ' if sl <= 0 else '')
               + ('tangent ' if tm <= 0 else ''))
        if prev is None or tag != prev or abs(s - 0.618) < 0.0011:
            print('  s=%.4f  min weight %+.3e  min slack %+.3e  tangent min %+.3e  neg eig(W_SS) %d  m=%.9f  %s'
                  % (s, w, sl, tm, neg, m, tag))
        prev = tag
print('1/phi = %.10f' % ((5 ** 0.5 - 1) / 2))


# Part 2: follow the W6 witness and S65 as branches (active-set support changes allowed), step 0.0005, until
# the active-set point stops being a strict local minimiser; print why.
def active_set(W, S, maxit=500):
    S = set(S)
    n = len(W)
    for _ in range(maxit):
        idx = sorted(S)
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        ps = z / z.sum()
        if ps.min() < -1e-13:
            S.discard(idx[int(np.argmin(ps))])
            continue
        p = np.zeros(n)
        p[idx] = ps
        sl = W @ p - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return idx
    return None


for name, S in (('witness S62 branch', S62), ('S65 branch', S65), ('p* S87 branch', S87)):
    cur = S
    print(name)
    for s in np.round(np.arange(0.6000, 0.6251, 0.0005), 4):
        W = W3(s)
        nxt = active_set(W, cur)
        if nxt is None:
            print('  s=%.4f active set did not converge' % s)
            break
        w, sl, tm, neg, m = state(W, nxt)
        if s in (0.6, 0.61, 0.615) or tm <= 1e-9 or abs(s - 0.618) < 0.0011:
            print('  s=%.4f |S|=%d min weight %.2e min slack %.2e tangent min %+.3e neg eig %d m=%.9f'
                  % (s, len(nxt), w, sl, tm, neg, m))
        if tm <= 1e-9:
            print('  -> not a strict local minimiser at s=%.4f' % s)
            break
        cur = nxt


# Part 3: the witness branch with warm-started projected gradient + active set (step 0.00025)
def proj1(v):
    u = np.sort(v)[::-1]
    css = np.cumsum(u) - 1
    k = np.arange(1, len(v) + 1)
    rho = np.nonzero(u - css / k > 0)[0][-1]
    return np.maximum(v - css[rho] / (rho + 1), 0)


def pg(W, p, iters=3000):
    L = 2 * np.linalg.eigvalsh(W)[-1]
    x = p.copy()
    for _ in range(iters):
        x = proj1(x - (2 / L) * (W @ x))
    return x


W = W3(0.6)
w0 = state(W, S62)
z = np.linalg.solve(W[np.ix_(S62, S62)], np.ones(62))
p = np.zeros(343)
p[S62] = z / z.sum()
cur = S62
print('witness S62 branch (warm-started projected gradient + active set)')
for s in np.round(np.arange(0.6000, 0.6226, 0.00025), 5):
    W = W3(s)
    q = pg(W, p, 400)
    nxt = None
    for thr in (1e-7, 1e-5, 1e-9):
        nxt = active_set(W, list(np.flatnonzero(q > thr)))
        if nxt is not None:
            break
    if nxt is None:
        nxt = active_set(W, cur)
    if nxt is None:
        print('  s=%.5f active set did not converge' % s)
        break
    w, sl, tm, neg, m = state(W, nxt)
    if abs(s * 100 - round(s * 100)) < 1e-9 or tm <= 1e-9 or s >= 0.6165:
        print('  s=%.5f |S|=%d min weight %.2e min slack %.2e tangent min %+.3e neg eig %d m=%.9f'
              % (s, len(nxt), w, sl, tm, neg, m))
    if tm <= 1e-9:
        print('  -> not a strict local minimiser at s=%.5f' % s)
        break
    z = np.linalg.solve(W[np.ix_(nxt, nxt)], np.ones(len(nxt)))
    p = np.zeros(343)
    p[nxt] = z / z.sum()
    cur = nxt


# Part 4: the exact s at which each branch ends, by root finding on the fixed end-of-branch support.
from scipy.optimize import brentq


def end_support(S0, s_end=0.618):
    cur = S0
    for s in np.round(np.arange(0.6000, s_end + 1e-9, 0.00025), 5):
        W = W3(s)
        z = np.linalg.solve(W[np.ix_(cur, cur)], np.ones(len(cur)))
        p = np.zeros(343)
        p[cur] = z / z.sum()
        q = pg(W, p, 400)
        nxt = None
        for thr in (1e-7, 1e-5, 1e-9):
            nxt = active_set(W, list(np.flatnonzero(q > thr)))
            if nxt is not None:
                break
        cur = nxt if nxt is not None else active_set(W, cur)
    return cur


phi_inv = (5 ** 0.5 - 1) / 2
ENDS = {}
for name, S0 in (('p* S87', S87), ('S65 branch', S65), ('witness S62 branch', S62), ('p1 x p2', PROD)):
    Se = end_support(S0) if name in ('S65 branch', 'witness S62 branch') else S0
    ENDS[name] = [int(i) for i in Se]
    f_w = lambda s: state(W3(s), Se)[0]
    f_sl = lambda s: state(W3(s), Se)[1]
    f_t = lambda s: state(W3(s), Se)[2]
    out = []
    for lab, f in (('min weight', f_w), ('min slack', f_sl), ('tangent min', f_t)):
        a, b = 0.6170, 0.6195
        if f(a) > 0 and f(b) < 0:
            r = brentq(f, a, b, xtol=1e-15)
            out.append('%s -> 0 at s = %.13f (s - 1/phi = %+.1e)' % (lab, r, r - phi_inv))
    print('%-20s |S|=%d: %s' % (name, len(Se), '; '.join(out) if out else 'no sign change in [0.617, 0.6195]'))

import json
from pathlib import Path
Path(__file__).with_name('golden_end_supports.json').write_text(json.dumps(ENDS))
