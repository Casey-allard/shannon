#!/usr/bin/env python3
"""Shared helpers for the adversarial verification of seat GEOMETRY (verify/geometry_adv_*.py).

Written from scratch for this verification; imports nothing from ../checks/ or from the seat's own verifier.
Exact arithmetic: Python Fractions, a hand-written Q(sqrt5) class, and a generic number field Q[x]/(f)
with signs decided at a 60-digit mpmath root.  Linear algebra over any of these fields is plain Gaussian
elimination / symmetric congruence (Sylvester inertia), fraction-free Bareiss for integer matrices.
"""
import itertools
import math
from fractions import Fraction as Fr

import mpmath as mp

mp.mp.dps = 60


# ----------------------------------------------------------------------------------------------- Q(sqrt5)
class QS5:
    """a + b*sqrt(5) with rational a, b."""
    __slots__ = ('a', 'b')

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fr) else Fr(a)
        self.b = b if isinstance(b, Fr) else Fr(b)

    @staticmethod
    def c(o):
        return o if isinstance(o, QS5) else QS5(o, 0)

    def __add__(self, o):
        o = QS5.c(o)
        return QS5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = QS5.c(o)
        return QS5(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return QS5.c(o) - self

    def __mul__(self, o):
        o = QS5.c(o)
        return QS5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __neg__(self):
        return QS5(-self.a, -self.b)

    def inv(self):
        n = self.a * self.a - 5 * self.b * self.b
        if n == 0:
            raise ZeroDivisionError('QS5 zero')
        return QS5(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * QS5.c(o).inv()

    def __rtruediv__(self, o):
        return QS5.c(o) * self.inv()

    def __eq__(self, o):
        o = QS5.c(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def iszero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (b > 0) - (b < 0)
        if a > 0 and b > 0:
            return 1
        if a < 0 and b < 0:
            return -1
        d = a * a - 5 * b * b          # never 0 since sqrt5 is irrational
        if a > 0:
            return 1 if d > 0 else -1
        return -1 if d > 0 else 1

    def __float__(self):
        return float(mp.mpf(self.a.numerator) / self.a.denominator
                     + mp.mpf(self.b.numerator) / self.b.denominator * mp.sqrt(5))

    def __repr__(self):
        return '(%s + %s*sqrt5)' % (self.a, self.b)


PHI = QS5(Fr(1, 2), Fr(1, 2))          # golden ratio
INVPHI = QS5(Fr(-1, 2), Fr(1, 2))      # 1/phi = (sqrt5 - 1)/2


# ------------------------------------------------------------------------------- generic number field
class NumberField:
    """Q[x]/(f), f monic irreducible given low-degree-first as Fractions, with a chosen real root."""

    def __init__(self, f_low_first, root):
        self.f = [Fr(c) for c in f_low_first]
        assert self.f[-1] == 1
        self.d = len(self.f) - 1
        self.root = mp.mpf(root)
        val = sum(mp.mpf(c.numerator) / c.denominator * self.root ** k for k, c in enumerate(self.f))
        assert abs(val) < mp.mpf(10) ** (-45), val

    def el(self, coeffs):
        c = [Fr(x) for x in coeffs] + [Fr(0)] * self.d
        return NFel(self, c[:self.d]) if len(coeffs) <= self.d else NFel(self, self._reduce([Fr(x) for x in coeffs]))

    def _reduce(self, c):
        c = list(c)
        d = self.d
        for k in range(len(c) - 1, d - 1, -1):
            t = c[k]
            if t:
                for j in range(d + 1):
                    c[k - d + j] -= t * self.f[j]
        c = c[:d] + [Fr(0)] * max(0, d - len(c))
        return c[:d]

    def gen(self):
        return self.el([0, 1])

    def one(self):
        return self.el([1])

    def zero(self):
        return self.el([0])


class NFel:
    __slots__ = ('K', 'c')

    def __init__(self, K, c):
        self.K = K
        self.c = c

    def _co(self, o):
        if isinstance(o, NFel):
            return o
        return self.K.el([o])

    def __add__(self, o):
        o = self._co(o)
        return NFel(self.K, [x + y for x, y in zip(self.c, o.c)])

    __radd__ = __add__

    def __sub__(self, o):
        o = self._co(o)
        return NFel(self.K, [x - y for x, y in zip(self.c, o.c)])

    def __rsub__(self, o):
        return self._co(o) - self

    def __neg__(self):
        return NFel(self.K, [-x for x in self.c])

    def __mul__(self, o):
        o = self._co(o)
        prod = [Fr(0)] * (2 * self.K.d - 1)
        for i, x in enumerate(self.c):
            if x:
                for j, y in enumerate(o.c):
                    if y:
                        prod[i + j] += x * y
        return NFel(self.K, self.K._reduce(prod))

    __rmul__ = __mul__

    def inv(self):
        d = self.K.d
        cols = []
        e = self.K.one()
        for j in range(d):
            cols.append((self * e).c)
            e = e * self.K.gen()
        M = [[cols[j][i] for j in range(d)] for i in range(d)]
        rhs = [Fr(1)] + [Fr(0)] * (d - 1)
        sol = solve(M, rhs)
        return NFel(self.K, sol)

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def __eq__(self, o):
        o = self._co(o)
        return all(x == y for x, y in zip(self.c, o.c))

    def __hash__(self):
        return hash(tuple(self.c))

    def iszero(self):
        return all(x == 0 for x in self.c)

    def value(self):
        r = self.K.root
        return sum(mp.mpf(x.numerator) / x.denominator * r ** k for k, x in enumerate(self.c))

    def sign(self):
        if self.iszero():
            return 0
        v = self.value()
        assert abs(v) > mp.mpf(10) ** (-35), 'sign undecided at 60 digits'
        return 1 if v > 0 else -1

    def __float__(self):
        return float(self.value())


# ----------------------------------------------------------------------------- field-generic algebra
def _iszero(x):
    if isinstance(x, (QS5, NFel)):
        return x.iszero()
    return x == 0


def _sign(x):
    if isinstance(x, (QS5, NFel)):
        return x.sign()
    return (x > 0) - (x < 0)


def _inv(x):
    if isinstance(x, (QS5, NFel)):
        return x.inv()
    if isinstance(x, int):
        return Fr(1, x)
    return 1 / x


def solve(M, b):
    """Exact Gaussian elimination (forward elimination + back substitution) for a nonsingular square system
    over Fractions / QS5 / NFel."""
    n = len(M)
    A = [list(row) + [b[i]] for i, row in enumerate(M)]
    for col in range(n):
        piv = next((r for r in range(col, n) if not _iszero(A[r][col])), None)
        if piv is None:
            raise ZeroDivisionError('singular system')
        A[col], A[piv] = A[piv], A[col]
        rowc = A[col]
        inv = _inv(rowc[col])
        tail = rowc[col + 1:]
        nzt = [(j, y) for j, y in enumerate(tail) if not _iszero(y)]
        for r in range(col + 1, n):
            arc = A[r][col]
            if _iszero(arc):
                continue
            f = arc * inv
            row = A[r]
            for j, y in nzt:
                row[col + 1 + j] = row[col + 1 + j] - f * y
            row[col] = arc * 0
    x = [None] * n
    for i in range(n - 1, -1, -1):
        acc = A[i][n]
        for j in range(i + 1, n):
            if not _iszero(A[i][j]):
                acc = acc - A[i][j] * x[j]
        x[i] = acc * _inv(A[i][i])
    return x


def rank(M):
    A = [list(r) for r in M]
    nr, nc = len(A), len(A[0])
    rk, row = 0, 0
    for col in range(nc):
        piv = next((r for r in range(row, nr) if not _iszero(A[r][col])), None)
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        inv = _inv(pv)
        for r in range(row + 1, nr):
            if not _iszero(A[r][col]):
                f = A[r][col] * inv
                A[r] = [x - f * y for x, y in zip(A[r], A[row])]
        row += 1
        rk += 1
        if row == nr:
            break
    return rk


def nullspace(M):
    """Exact basis of {v : M v = 0} (reduced row echelon form)."""
    A = [list(r) for r in M]
    nr, nc = len(A), len(A[0])
    pivcols, row = [], 0
    for col in range(nc):
        piv = next((r for r in range(row, nr) if not _iszero(A[r][col])), None)
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        inv = _inv(pv)
        A[row] = [x * inv for x in A[row]]
        for r in range(nr):
            if r != row and not _iszero(A[r][col]):
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[row])]
        pivcols.append(col)
        row += 1
        if row == nr:
            break
    free = [c for c in range(nc) if c not in pivcols]
    zero = A[0][0] * 0
    one = zero + 1
    basis = []
    for fc in free:
        v = [zero] * nc
        v[fc] = one
        for i, pc in enumerate(pivcols):
            v[pc] = -A[i][fc]
        basis.append(v)
    return basis


def inertia(M):
    """Exact Sylvester inertia (n+, n-, n0) of a symmetric matrix by symmetric congruence with 1x1/2x2 pivots."""
    A = [list(r) for r in M]
    n = len(A)
    idx = list(range(n))
    npos = nneg = 0
    while idx:
        k = next((i for i in idx if not _iszero(A[i][i])), None)
        if k is not None:
            d = A[k][k]
            sg = _sign(d)
            npos += sg > 0
            nneg += sg < 0
            idx.remove(k)
            inv = _inv(d)
            rowk = {j: A[k][j] for j in idx if not _iszero(A[k][j])}
            for i in list(rowk):
                fi = rowk[i] * inv
                for j, akj in rowk.items():
                    A[i][j] = A[i][j] - fi * akj
            continue
        pair = next(((i, j) for i in idx for j in idx if j > i and not _iszero(A[i][j])), None)
        if pair is None:
            break                                     # remaining block is zero
        i0, j0 = pair
        # all remaining diagonals are 0: block [[0,b],[b,0]] has inertia (1,1,0); eliminate via the 2x2 inverse
        b = A[i0][j0]
        npos += 1
        nneg += 1
        idx.remove(i0)
        idx.remove(j0)
        binv = _inv(b)
        ri = {j: A[i0][j] for j in idx}
        rj = {j: A[j0][j] for j in idx}
        # Schur complement: A_rest - [ri rj] [[0,b],[b,0]]^{-1} [ri; rj] = A_rest - (rj ri^T + ri rj^T)/b
        for i in idx:
            for j in idx:
                A[i][j] = A[i][j] - (rj[i] * ri[j] + ri[i] * rj[j]) * binv
    return (npos, nneg, len(idx))


def bareiss_leading_minors(Mint):
    """Fraction-free Bareiss elimination without pivoting on an integer matrix; returns the leading principal
    minors (all of them, if none vanishes before the end; stops at the first zero)."""
    A = [list(r) for r in Mint]
    n = len(A)
    prev = 1
    minors = []
    for k in range(n):
        piv = A[k][k]
        minors.append(piv)
        if piv == 0:
            break
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
        prev = piv
    return minors


# -------------------------------------------------------------------------------------- C7 machinery
def w1(a, b, s, q=7):
    d = (a - b) % q
    if d == 0:
        return 1
    if d == 1 or d == q - 1:
        return s
    return 0


def nadj(x, y, q=7):
    return sum(1 for u, v in zip(x, y) if (u - v) % q in (1, q - 1))


def Wentry(x, y, s, q=7):
    out = 1
    for u, v in zip(x, y):
        e = w1(u, v, s, q)
        if _iszero(e) if not isinstance(e, int) else e == 0:
            return 0 * s
        out = out * e
    return out


def states(n, q=7):
    return list(itertools.product(range(q), repeat=n))


def W_sub(S, s, q=7):
    return [[Wentry(x, y, s, q) for y in S] for x in S]


def kkt_exact(S, s, q=7):
    """Unnormalised z = W_SS^{-1} 1, normalised p, value m (exact)."""
    M = W_sub(S, s, q)
    z = solve(M, [s * 0 + 1 for _ in S])
    tot = sum(z[1:], z[0])
    p = [zi / tot for zi in z]
    m = 1 / tot
    return z, p, m


def slacks_exact(S, p, m, s, n, q=7):
    Sset = set(S)
    out = {}
    for y in states(n, q):
        if y in Sset:
            continue
        acc = s * 0
        for x, px in zip(S, p):
            e = Wentry(y, x, s, q)
            if not (_iszero(e) if not isinstance(e, int) else e == 0):
                acc = acc + e * px
        out[y] = acc - m
    return out


def c1_exact(S, p, m, s, q=7):
    """C1 from its definition (W4_C1N3 section 1): q(x,y) = p_x p_y W_xy / m, a = #adjacent coordinates,
    h(x) = E_q[a | X = x], E = E_q[a], C1 = 2 Var_p(h) + E - E_q[(a - h(X) - h(Y) + E)^2]."""
    k = len(S)
    Wm = W_sub(S, s, q)
    A = [[nadj(x, y, q) for y in S] for x in S]
    qq = [[p[i] * p[j] * Wm[i][j] / m for j in range(k)] for i in range(k)]
    marg = [sum(qq[i][1:], qq[i][0]) for i in range(k)]
    h = [sum((qq[i][j] * A[i][j] for j in range(k)), 0 * s) / marg[i] for i in range(k)]
    E = sum((qq[i][j] * A[i][j] for i in range(k) for j in range(k)), 0 * s)
    Eh = sum((p[i] * h[i] for i in range(k)), 0 * s)
    varh = sum((p[i] * (h[i] - Eh) * (h[i] - Eh) for i in range(k)), 0 * s)
    varr = sum((qq[i][j] * (A[i][j] - h[i] - h[j] + E) * (A[i][j] - h[i] - h[j] + E)
                for i in range(k) for j in range(k) if not _iszero(qq[i][j])), 0 * s)
    return 2 * varh + E - varr, {'E': E, 'Varp_h': varh, 'Var_r': varr, 'marg_minus_p': max(abs(marg[i] - p[i]) for i in range(k))}


def runs_along(S, n, q=7):
    """Maximal axis-parallel runs (consecutive states along one coordinate, other coordinates fixed)."""
    Sset = set(S)
    out = []
    for c in range(n):
        lines = {}
        for x in S:
            key = x[:c] + x[c + 1:]
            lines.setdefault(key, []).append(x[c])
        for key, vals in lines.items():
            vs = set(vals)
            if len(vs) == q:
                out.append((c, key, q, sorted(vs)))
                continue
            for v in vs:
                if (v - 1) % q not in vs:
                    run = [v]
                    while (run[-1] + 1) % q in vs:
                        run.append((run[-1] + 1) % q)
                    out.append((c, key, len(run), run))
    return out


def run_states(c, key, run):
    return [key[:c] + (v,) + key[c:] for v in run]
