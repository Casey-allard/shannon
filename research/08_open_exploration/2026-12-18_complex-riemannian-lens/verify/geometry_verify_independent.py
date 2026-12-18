#!/usr/bin/env python3
"""Independent verifier for the GEOMETRY seat (shares no code with ../checks/geometry_*.py; numpy/scipy/fractions only).

V1  inertia identity inertia(W_SS) = (1,0,0) + inertia(K_T) at KKT points of random indefinite symmetric W
    (K_T built with the projector I - sqrt(p)sqrt(p)^T instead of a QR basis).
V2  Fisher-Rao Hessian = 2 m K_T (+) diag(slack): numerical Hessian of f(x) = (x o x)^T W (x o x) in exponential
    coordinates on the sphere (central differences), random instances and C7 points.
V3  path Gram null vectors at s_k = 1/(2cos(pi/(k+1))): computed as numerical eigenvectors; sum zero iff k even.
V4  exact arithmetic in Q(sqrt5) (hand-written class): the n = 2 support S20 has KKT weights exactly 0 on the square
    {2,3}x{2,3} at s = 1/phi, with W_SS invertible there; the n = 1 four-state point {0,1,3,5} has slack exactly 0 at 2.
V5  p*'s continuation on the 63-state support above 1/phi is a KKT point with exactly 6 negative face-Hessian directions.
V6  C9 at n = 1: the optimal support pattern changes across the even thresholds u1(C7), 1/phi and not across the odd
    thresholds s_7, 1/sqrt3, 1/sqrt2 (exhaustive search over supports at s -+ 1e-7).
"""
import itertools
import math
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sla

rng = np.random.default_rng(424242)
report = {}


def KT_proj(p, W):
    S = np.flatnonzero(p > 0)
    r = np.sqrt(p[S])
    m = p @ W @ p
    M = (r[:, None] * W[np.ix_(S, S)] * r[None, :]) / m
    P = np.eye(len(S)) - np.outer(r, r)
    ev = np.linalg.eigvalsh(P @ M @ P)
    # P M P has eigenvalue 0 on r (r is an eigenvector of M with eigenvalue 1, killed by P): drop one zero
    j = int(np.argmin(np.abs(ev)))
    return np.delete(ev, j)


def sig(ev, tol=1e-9):
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((np.abs(ev) <= tol).sum()))


# V1
ok = indef = 0
while ok < 300:
    n = int(rng.integers(3, 9))
    B = rng.standard_normal((n, n))
    B = (B + B.T) / 2 + rng.uniform(0.0, 2.5) * np.eye(n) + np.ones((n, n)) * rng.uniform(0, 1)
    try:
        z = sla.solve(B, np.ones(n), assume_a='sym')
    except np.linalg.LinAlgError:
        continue
    if z.min() <= 0 or z.sum() <= 0:
        continue
    p = z / z.sum()
    W = B
    a = sig(np.linalg.eigvalsh(W))
    b = sig(KT_proj(p, W))
    assert a == (b[0] + 1, b[1], b[2]), (a, b)
    ok += 1
    indef += a[1] > 0
assert indef >= 50
report['V1'] = 'inertia identity holds on %d random KKT points (%d of them with indefinite W_SS)' % (ok, indef)
print('V1', report['V1'])


# V2
def f_x(x, W):
    q = x * x
    return q @ W @ q


def num_hessian_sphere(x, W, h=1e-4):
    N = len(x)
    # orthonormal basis of the tangent space x^perp
    Q, _ = np.linalg.qr(np.column_stack([x, np.eye(N)]))
    T = Q[:, 1:N]
    H = np.zeros((N - 1, N - 1))

    def F(c):
        v = T @ c
        nv = np.linalg.norm(v)
        y = x if nv == 0 else np.cos(nv) * x + np.sin(nv) * v / nv   # exponential map
        return f_x(y, W)
    f0 = F(np.zeros(N - 1))
    for i in range(N - 1):
        for j in range(i, N - 1):
            ei, ej = np.zeros(N - 1), np.zeros(N - 1)
            ei[i], ej[j] = h, h
            H[i, j] = H[j, i] = (F(ei + ej) - F(ei - ej) - F(-ei + ej) + F(-ei - ej)) / (4 * h * h)
    return H, f0


def check_fr(p, W):
    m = p @ W @ p
    S = np.flatnonzero(p > 0)
    out = [k for k in range(len(p)) if p[k] == 0]
    sl = W @ p - m
    pred = np.sort(np.concatenate([2 * m * KT_proj(p, W), sl[out]]))     # Fisher-Rao = round / 4
    H, _ = num_hessian_sphere(np.sqrt(p), W)
    got = np.sort(np.linalg.eigvalsh(H)) / 4
    return np.abs(got - pred).max()


errs = []
while len(errs) < 20:
    n = int(rng.integers(3, 6))
    N = n + int(rng.integers(1, 3))
    B = rng.standard_normal((N, N))
    W = (B + B.T) / 2 + 2 * np.eye(N) + 0.5
    S = sorted(rng.choice(N, n, replace=False).tolist())
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(n))
    if z.min() <= 0:
        continue
    p = np.zeros(N)
    p[S] = z / z.sum()
    errs.append(check_fr(p, W))
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + 0.6 * A7
z = np.linalg.solve(W1[np.ix_([0, 1, 2, 3, 5], [0, 1, 2, 3, 5])], np.ones(5))
p1 = np.zeros(7)
p1[[0, 1, 2, 3, 5]] = z / z.sum()
errs.append(check_fr(p1, W1))
W2 = np.kron(W1, W1)
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
z = np.linalg.solve(W2[np.ix_(S20, S20)], np.ones(20))
p2 = np.zeros(49)
p2[S20] = z / z.sum()
errs.append(check_fr(p2, W2))
report['V2'] = 'Fisher-Rao Hessian = 2m K_T (+) slack: max |difference| %.2e over %d instances (incl. C7 n=1, n=2 S20)' % (max(errs), len(errs))
print('V2', report['V2'])
assert max(errs) < 1e-5

# V3
for k in range(2, 11):
    sk = 1 / (2 * math.cos(math.pi / (k + 1)))
    M = np.eye(k) + sk * (np.eye(k, k, 1) + np.eye(k, k, -1))
    w, V = np.linalg.eigh(M)
    g = V[:, 0]
    assert abs(w[0]) < 1e-12
    zero_sum = abs(g.sum()) < 1e-10
    assert zero_sum == (k % 2 == 0)
report['V3'] = 'path null vectors at s_k: sum zero exactly for even k = 2..10, nonzero for odd k'
print('V3', report['V3'])


# V4: Q(sqrt5) arithmetic
class Q5:
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        d = self.a * self.a - 5 * self.b * self.b
        return Q5(self.a / d, -self.b / d)

    def __truediv__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return self * o.inv()

    def iszero(self):
        return self.a == 0 and self.b == 0

    def __float__(self):
        return float(self.a) + float(self.b) * 5 ** 0.5


PHIINV = Q5(Fr(-1, 2), Fr(1, 2))        # (sqrt5 - 1)/2


def solve_q5(M, rhs):
    n = len(M)
    A = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        piv = next(r for r in range(c, n) if not A[r][c].iszero())
        A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c and not A[r][c].iszero():
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def wq(x, y, t):
    out = Q5(1)
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            out = out * t
        elif d:
            return Q5(0)
    return out


X2 = list(itertools.product(range(7), repeat=2))
St = [X2[i] for i in S20]
zq = solve_q5([[wq(x, y, PHIINV) for y in St] for x in St], [Q5(1)] * 20)
zero_states = sorted(x for x, v in zip(St, zq) if v.iszero())
others_positive = all(float(v) > 0 for x, v in zip(St, zq) if not v.iszero())
assert zero_states == [(2, 2), (2, 3), (3, 2), (3, 3)] and others_positive
S4 = [(0,), (1,), (3,), (5,)]
z4 = solve_q5([[wq(x, y, PHIINV) for y in S4] for x in S4], [Q5(1)] * 4)
tot = sum(z4, Q5(0))
p4 = {x: v / tot for x, v in zip(S4, z4)}
m4 = Q5(1) / tot
slack2 = sum((wq((2,), x, PHIINV) * v for x, v in p4.items()), Q5(0)) - m4
assert slack2.iszero()
report['V4'] = 'exact in Q(sqrt5): S20 weights vanish exactly on {2,3}x{2,3} at 1/phi (others positive); n=1 point {0,1,3,5} has slack 0 at vertex 2'
print('V4', report['V4'])

# V5: saddle index of the 63-state continuation
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
phi_inv = (5 ** 0.5 - 1) / 2
Wb = np.eye(7) + (phi_inv - 1e-8) * A7
W3 = np.kron(np.kron(Wb, Wb), Wb)
z = sla.solve(W3[np.ix_(S87, S87)], np.ones(87), assume_a='sym')
S63 = [S87[i] for i in range(87) if z[i] / z.sum() > 1e-6]
assert len(S63) == 63
for sv in (0.62, 0.625, 0.63):
    Wc = np.eye(7) + sv * A7
    W3 = np.kron(np.kron(Wc, Wc), Wc)
    z = sla.solve(W3[np.ix_(S63, S63)], np.ones(63), assume_a='sym')
    p = np.zeros(343)
    p[S63] = z / z.sum()
    m = p @ W3 @ p
    sl = W3 @ p - m
    assert p[S63].min() > 0 and min(sl[i] for i in range(343) if i not in S63) > 0
    Ws = W3[np.ix_(S63, S63)]
    P = np.eye(63) - np.ones((63, 63)) / 63
    face = np.linalg.eigvalsh(P @ Ws @ P)
    nneg = int((face < -1e-12).sum())
    assert nneg == 6
report['V5'] = 'p* continuation on 63 states at s = 0.62, 0.625, 0.63: KKT with positive slacks and exactly 6 negative face-Hessian directions'
print('V5', report['V5'])


# V6: C9 transitions
def best_pattern(s, q=9):
    A = np.zeros((q, q))
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
    W = np.eye(q) + s * A
    best, pat = np.inf, None
    for r in range(1, q + 1):
        for S in itertools.combinations(range(q), r):
            Ws = W[np.ix_(S, S)]
            z, *_ = np.linalg.lstsq(Ws, np.ones(r), rcond=None)
            if np.abs(Ws @ z - 1).max() > 1e-9 or z.min() <= 0:
                continue
            m = 1 / z.sum()
            p = np.zeros(q)
            p[list(S)] = z * m
            if (W @ p - m).min() < -1e-12:
                continue
            if m < best - 1e-12:
                runs = []
                Sset = set(S)
                for v in S:
                    if (v - 1) % q not in Sset:
                        L = 0
                        while (v + L) % q in Sset:
                            L += 1
                        runs.append(L)
                best, pat = m, tuple(sorted(runs))
    return pat


changes = {}
for name, sk in (('u1(C7)', 1 / (2 * math.cos(math.pi / 7))), ('1/phi', phi_inv), ('s_7 (odd)', 1 / (2 * math.cos(math.pi / 8))),
                 ('1/sqrt3 (odd)', 3 ** -0.5), ('1/sqrt2 (odd)', 2 ** -0.5)):
    a, b = best_pattern(sk - 1e-7), best_pattern(sk + 1e-7)
    changes[name] = (a, b, a != b)
    print('V6 C9 across %-14s %s -> %s  changes: %s' % (name, a, b, a != b))
assert changes['u1(C7)'][2] and changes['1/phi'][2] and not changes['s_7 (odd)'][2] and not changes['1/sqrt3 (odd)'][2] and not changes['1/sqrt2 (odd)'][2]
report['V6'] = 'C9 n=1: optimal pattern changes across u1(C7) and 1/phi, not across s_7, 1/sqrt3, 1/sqrt2'
print('ALL PASS')
