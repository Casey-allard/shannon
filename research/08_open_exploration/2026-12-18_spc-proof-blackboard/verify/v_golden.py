#!/usr/bin/env python3
"""basecases-11: exact computations in Q(sqrt5) at s = 1/phi = (sqrt5 - 1)/2, own field arithmetic.

* S20 (n = 2): KKT solve, zero weights, off-support slacks, m.
* end supports (checks/basecases/golden_end_supports.json): witness 57-state branch (zero slacks), S65 branch
  (rank of W_SS), p* S87 (rank of W_SS).
Also re-checks the hunter seat's 0.705 dual-chain point in exact rational arithmetic (hunter-4 entry).
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

from vlib import Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent


class Q5:
    """a + b sqrt5 with rational a, b."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a = Fr(a)
        self.b = Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return Q5(o) - self

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - 5 * self.b * self.b
        assert n != 0
        return Q5(self.a / n, -self.b / n)

    def __truediv__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return self * o.inv()

    def iszero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        # opposite signs: compare a^2 with 5 b^2
        if a > 0:
            return 1 if a * a > 5 * b * b else (-1 if a * a < 5 * b * b else 0)
        return -1 if a * a > 5 * b * b else (1 if a * a < 5 * b * b else 0)

    def __float__(self):
        return float(self.a) + float(self.b) * 5 ** 0.5

    def __repr__(self):
        return '%s + %s*sqrt5' % (self.a, self.b)


s = Q5(Fr(-1, 2), Fr(1, 2))           # 1/phi
assert (s * s + s - 1).iszero()
spw = [Q5(1), s, s * s, s * s * s]


def W(n, x, y):
    a = 0
    for k in range(n):
        u = (x // 7 ** (n - 1 - k)) % 7
        v = (y // 7 ** (n - 1 - k)) % 7
        d = (u - v) % 7
        if d == 0:
            continue
        if d in (1, 6):
            a += 1
        else:
            return None
    return spw[a]


def rank_and_solve(S, n, rhs=True):
    """Gaussian elimination over Q(sqrt5) on [W_SS | 1]; returns (rank of W_SS, solution or None)."""
    k = len(S)
    A = [[(W(n, x, y) or Q5(0)) for y in S] + [Q5(1)] for x in S]
    piv_cols = []
    r = 0
    for c in range(k):
        pr = next((i for i in range(r, k) if not A[i][c].iszero()), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = A[r][c].inv()
        A[r] = [v * inv for v in A[r]]
        for i in range(k):
            if i != r and not A[i][c].iszero():
                f = A[i][c]
                A[i] = [vi - f * vr for vi, vr in zip(A[i], A[r])]
        piv_cols.append(c)
        r += 1
    if r < k:
        return r, None
    return r, [A[i][k] for i in range(k)]


out = {}
# --- S20 at 1/phi
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
rk, z = rank_and_solve(S20, 2)
assert rk == 20
tot = sum(z, Q5(0))
m = tot.inv()
p = [v / tot for v in z]
zero = [S20[i] for i, v in enumerate(p) if v.iszero()]
neg = [S20[i] for i, v in enumerate(p) if v.sign() < 0]
sl = []
for x in range(49):
    if x in S20:
        continue
    acc = Q5(0)
    for y, pv in zip(S20, p):
        w = W(2, x, y)
        if w is not None:
            acc = acc + w * pv
    sl.append((acc - m).sign())
print('S20 at 1/phi: m = %r = %.15f; zero weights at %s = %s; negative weights %s; off-support slacks +%d 0:%d -%d' % (
    m, float(m), zero, [divmod(x, 7) for x in zero], neg, sl.count(1), sl.count(0), sl.count(-1)))
assert m.a == Fr(5, 71) and m.b == Fr(3, 284)
out['S20'] = {'m': repr(m), 'zero_weights': zero, 'neg': neg, 'slacks': [sl.count(1), sl.count(0), sl.count(-1)]}

ends = json.loads((HERE.parent / 'checks' / 'basecases' / 'golden_end_supports.json').read_text())
for name in ('witness S62 branch', 'S65 branch', 'p* S87'):
    S = ends[name]
    rk, z = rank_and_solve(S, 3)
    rec = {'size': len(S), 'rank_W_SS': rk}
    if z is not None:
        tot = sum(z, Q5(0))
        m = tot.inv()
        p = [v / tot for v in z]
        wsg = [v.sign() for v in p]
        zero_sl = []
        neg_sl = 0
        pos_sl = 0
        Sset = set(S)
        for x in range(343):
            if x in Sset:
                continue
            acc = Q5(0)
            for y, pv in zip(S, p):
                w = W(3, x, y)
                if w is not None:
                    acc = acc + w * pv
                sg = None
            sg = (acc - m).sign()
            if sg == 0:
                zero_sl.append((x, (x // 49, (x // 7) % 7, x % 7)))
            elif sg < 0:
                neg_sl += 1
            else:
                pos_sl += 1
        rec.update({'weights': [wsg.count(1), wsg.count(0), wsg.count(-1)], 'slacks_pos': pos_sl, 'slacks_zero': zero_sl,
                    'slacks_neg': neg_sl, 'm': float(m)})
    out[name] = rec
    print(name, rec, flush=True)

# --- hunter-4: the s = 0.705 dual-chain point
spec = json.loads((HERE.parent / 'checks' / 'hunter' / 'exact_spec_s0.705_dual.json').read_text())
ss = Fr(spec['s'])
P1 = n1_global(ss)
Q = Point(Space(2, ss), spec['n2_support'])
P = Point(Space(3, ss), spec['points'][0]['support'])
st = P.stats()
print('hunter 0.705 dual point: |S|=%d strict=%s C1=%+.6f m - m1 m2(q) = %+.4e (q KKT %s)' % (
    len(P.S), P.strict_local_min, float(st['C1']), float(P.m - P1.m * Q.m), Q.kkt))
out['hunter_0705_dual'] = {'support': len(P.S), 'strict': P.strict_local_min, 'C1': float(st['C1']),
                           'm_minus_T': float(P.m - P1.m * Q.m)}
(HERE / 'v_golden.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
