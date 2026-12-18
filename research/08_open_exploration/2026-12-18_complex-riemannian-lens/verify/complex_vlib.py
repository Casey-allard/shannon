#!/usr/bin/env python3
"""Helper library for the ADVERSARIAL verification of the COMPLEX seat (verify/complex_*.py).

Written from the definitions only. It shares no code with ../checks/ or with the seat's own verify/verify_complex_*.py.

Conventions (from the brief): states of Z7^n are tuples, index x = sum_i x_i 7^(n-1-i) (so n=2: x = 7a + b; n=3: 49a+7b+c).
W_xy = s^a(x,y) if every coordinate is equal or adjacent mod 7, a = number of adjacent coordinates; 0 otherwise.

Contents
  expo / expo_matrix            exponent pattern a(x,y) (None = not adjacent)
  det_bareiss                   exact integer determinant (fraction-free, with row swaps)
  minors_bareiss                leading principal minors (no pivoting) for Jacobi inertia
  interp_from_integer_points    exact Newton interpolation over Q from values at s = 0..D
  batch_det_modp                determinants mod p of many matrices at once (numpy int64, p < 2^31)
  ZPhi                          the ring Z[phi], phi^2 = phi + 1, exact division
  QF                            the field Q(sqrt5) with Fraction coordinates
  bregman_log2                  log2 of the Bregman permanent bound of a 0/1 pattern
"""
import itertools
import math
from fractions import Fraction

import numpy as np


# ----------------------------------------------------------------------------------------------- states and patterns
def states(n):
    return list(itertools.product(range(7), repeat=n))


def idx(t):
    x = 0
    for c in t:
        x = 7 * x + c
    return x


def expo(u, v):
    """Number of adjacent coordinates if u, v are equal-or-adjacent in every coordinate, else None."""
    a = 0
    for x, y in zip(u, v):
        d = (x - y) % 7
        if d == 0:
            continue
        if d == 1 or d == 6:
            a += 1
        else:
            return None
    return a


def expo_matrix(S, n):
    st = states(n)
    T = [st[i] for i in S]
    return [[expo(T[i], T[j]) for j in range(len(S))] for i in range(len(S))]


def int_matrix_at(E, num, den):
    """den^amax * W(num/den) as an integer matrix (amax = max exponent used for scaling), plus the scale exponent."""
    amax = max(a for row in E for a in row if a is not None)
    M = [[(num ** a) * (den ** (amax - a)) if a is not None else 0 for a in row] for row in E]
    return M, amax


# ----------------------------------------------------------------------------------------------- exact integer algebra
def det_bareiss(M):
    """Exact determinant of an integer (or Z[phi]-free) square matrix, fraction-free with row swaps."""
    A = [list(r) for r in M]
    n = len(A)
    if n == 0:
        return 1
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        akk = A[k][k]
        rk = A[k]
        for i in range(k + 1, n):
            ri = A[i]
            aik = ri[k]
            if aik == 0:
                for j in range(k + 1, n):
                    ri[j] = (ri[j] * akk) // prev
            else:
                for j in range(k + 1, n):
                    ri[j] = (ri[j] * akk - aik * rk[j]) // prev
            ri[k] = 0
        prev = akk
    return sign * A[n - 1][n - 1]


def minors_bareiss(M):
    """Leading principal minors D_1..D_n of an integer matrix (Bareiss without pivoting); None if a zero minor occurs."""
    A = [list(r) for r in M]
    n = len(A)
    prev = 1
    out = []
    for k in range(n):
        akk = A[k][k]
        out.append(akk)
        if akk == 0:
            return None
        if k == n - 1:
            break
        rk = A[k]
        for i in range(k + 1, n):
            ri = A[i]
            aik = ri[k]
            for j in range(k + 1, n):
                ri[j] = (ri[j] * akk - aik * rk[j]) // prev
            ri[k] = 0
        prev = akk
    return out


def neg_count_from_minors(D):
    """Jacobi: number of negative eigenvalues = number of sign changes in 1, D_1, ..., D_n (all nonzero)."""
    seq = [1] + list(D)
    return sum(1 for a, b in zip(seq, seq[1:]) if (a > 0) != (b > 0))


def interp_from_integer_points(vals):
    """Exact coefficients (low to high, Fractions) of the polynomial taking value vals[i] at s = i (i = 0..D)."""
    D = len(vals) - 1
    # Newton forward differences on the integer grid 0..D
    diffs = [Fraction(v) for v in vals]
    coefs_newton = [diffs[0]]
    cur = diffs
    for k in range(1, D + 1):
        cur = [(cur[i + 1] - cur[i]) for i in range(len(cur) - 1)]
        coefs_newton.append(cur[0] / math.factorial(k))
    # convert sum_k c_k * s(s-1)...(s-k+1) to monomials
    poly = [Fraction(0)] * (D + 1)
    basis = [Fraction(1)]                       # falling factorial s^(k), low to high
    for k in range(D + 1):
        for i, b in enumerate(basis):
            poly[i] += coefs_newton[k] * b
        # basis *= (s - k)
        nb = [Fraction(0)] * (len(basis) + 1)
        for i, b in enumerate(basis):
            nb[i + 1] += b
            nb[i] -= k * b
        basis = nb
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


# ----------------------------------------------------------------------------------------------- modular determinants
def _inv_mod_vec(a, p):
    r = np.ones_like(a)
    b = a % p
    e = p - 2
    while e:
        if e & 1:
            r = (r * b) % p
        b = (b * b) % p
        e >>= 1
    return r


def batch_det_modp(Ms, p):
    """Ms: int64 array (B, k, k) with entries in [0, p). Returns det mod p for each (B,). Gaussian elimination with
    per-matrix row swaps; all products < 2^62 because p < 2^31."""
    assert p < 2 ** 31
    M = Ms.copy() % p
    B, k, _ = M.shape
    det = np.ones(B, dtype=np.int64)
    alive = np.ones(B, dtype=bool)
    ar = np.arange(B)
    for c in range(k):
        sub = M[:, c:, c] != 0
        has = sub.any(axis=1)
        alive &= has
        piv = c + np.argmax(sub, axis=1)
        swap = (piv != c) & alive
        if swap.any():
            rows_c = M[ar, c, :].copy()
            rows_p = M[ar, piv, :].copy()
            M[ar[swap], c, :] = rows_p[swap]
            M[ar[swap], piv[swap], :] = rows_c[swap]
            det[swap] = (p - det[swap]) % p
        pv = M[:, c, c].copy()
        pv[~alive] = 1
        det = (det * pv) % p
        inv = _inv_mod_vec(pv, p)
        if c + 1 < k:
            f = (M[:, c + 1:, c] * inv[:, None]) % p                    # (B, k-c-1)
            # row_r -= f_r * row_c, column by column to keep products < 2^62
            rowc = M[:, c, c:]                                          # (B, k-c)
            for j in range(rowc.shape[1]):
                M[:, c + 1:, c + j] = (M[:, c + 1:, c + j] - f * rowc[:, j][:, None]) % p
    det[~alive] = 0
    return det


def build_batch(E, svals, p, border=False):
    """W(s) mod p for each s in svals (B, k, k); with border=True the (k+1)x(k+1) matrix [[W, 1], [1^T, 0]]."""
    k = len(E)
    Ea = np.array([[a if a is not None else -1 for a in row] for row in E], dtype=np.int64)
    svals = np.array([s % p for s in svals], dtype=np.int64)
    B = len(svals)
    kk = k + 1 if border else k
    M = np.zeros((B, kk, kk), dtype=np.int64)
    amax = int(Ea.max())
    powers = [np.ones(B, dtype=np.int64)]
    for _ in range(amax):
        powers.append((powers[-1] * svals) % p)
    for a in range(amax + 1):
        mask = Ea == a
        if mask.any():
            M[:, :k, :k][:, mask] = powers[a][:, None]
    if border:
        M[:, :k, k] = 1
        M[:, k, :k] = 1
        M[:, k, k] = 0
    return M


def poly_eval_modp(coefs_low_to_high, s, p):
    r = 0
    for c in reversed(coefs_low_to_high):
        r = (r * s + c) % p
    return r


def primes_below(start, count):
    out = []
    x = start
    while len(out) < count:
        x -= 1
        if x % 2 == 0:
            continue
        r = int(math.isqrt(x))
        ok = True
        d = 3
        while d <= r:
            if x % d == 0:
                ok = False
                break
            d += 2
        if ok:
            out.append(x)
    return out


def bregman_log2(pattern_rows):
    """log2 of the Bregman bound prod_i (r_i!)^(1/r_i) on the permanent of a 0/1 matrix with row sums r_i."""
    tot = 0.0
    for r in pattern_rows:
        if r == 0:
            return float('-inf')
        tot += math.lgamma(r + 1) / r / math.log(2)
    return tot


# ----------------------------------------------------------------------------------------------- Z[phi] and Q(sqrt5)
class ZPhi:
    """a + b*phi with integers a, b; phi^2 = phi + 1."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, o):
        if isinstance(o, int):
            return ZPhi(self.a + o, self.b)
        return ZPhi(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, int):
            return ZPhi(self.a - o, self.b)
        return ZPhi(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return ZPhi(-self.a, -self.b)

    def __mul__(self, o):
        if isinstance(o, int):
            return ZPhi(self.a * o, self.b * o)
        a, b, c, d = self.a, self.b, o.a, o.b
        bd = b * d
        return ZPhi(a * c + bd, a * d + b * c + bd)

    __rmul__ = __mul__

    def conj(self):
        return ZPhi(self.a + self.b, -self.b)

    def norm(self):
        return self.a * self.a + self.a * self.b - self.b * self.b

    def exact_div(self, o):
        nrm = o.norm()
        t = self * o.conj()
        assert t.a % nrm == 0 and t.b % nrm == 0, 'inexact division in Z[phi]'
        return ZPhi(t.a // nrm, t.b // nrm)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def to_qf(self):
        # phi = (1 + sqrt5)/2
        return QF(Fraction(self.a) + Fraction(self.b, 2), Fraction(self.b, 2))

    def __repr__(self):
        return 'ZPhi(%d,%d)' % (self.a, self.b)


INV_PHI = ZPhi(-1, 1)          # 1/phi = phi - 1


def zphi_pow(x, e):
    r = ZPhi(1, 0)
    for _ in range(e):
        r = r * x
    return r


class QF:
    """a + b*sqrt5 with Fractions a, b."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return QF(o) - self

    def __neg__(self):
        return QF(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        d = self.a * self.a - 5 * self.b * self.b
        return QF(self.a / d, -self.b / d)

    def __truediv__(self, o):
        o = o if isinstance(o, QF) else QF(o)
        return self * o.inv()

    def sign(self):
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (b > 0) - (b < 0)
        if (a > 0) == (b > 0):
            return 1 if a > 0 else -1
        # opposite signs: compare a^2 with 5 b^2
        if a * a > 5 * b * b:
            return 1 if a > 0 else -1
        return 1 if b > 0 else -1

    def __eq__(self, o):
        o = o if isinstance(o, QF) else QF(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __float__(self):
        return float(self.a) + float(self.b) * math.sqrt(5.0)

    def __repr__(self):
        return '(%s + %s*sqrt5)' % (self.a, self.b)


def zphi_solve_upper(M):
    """Fraction-free (Bareiss) row echelon of an augmented Z[phi] matrix (list of rows, last column = RHS), with pivot
    search over rows. Returns (pivot_cols, reduced rows). Rank-deficient columns are skipped."""
    A = [list(r) for r in M]
    nr, nc = len(A), len(A[0])
    prev = ZPhi(1, 0)
    r = 0
    piv_cols = []
    for c in range(nc - 1):
        pr = None
        for i in range(r, nr):
            if not A[i][c].is_zero():
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        akk = A[r][c]
        rk = A[r]
        for i in range(nr):
            if i == r or i < r:
                continue
            ri = A[i]
            aik = ri[c]
            for j in range(c + 1, nc):
                ri[j] = (ri[j] * akk - aik * rk[j]).exact_div(prev)
            ri[c] = ZPhi(0, 0)
        # rows above are not touched (row echelon only)
        prev = akk
        piv_cols.append(c)
        r += 1
        if r == nr:
            break
    return piv_cols, A, r


def qf_back_substitute(piv_cols, A, rank, ncols):
    """Solve the echelon system (Z[phi] rows converted to Q(sqrt5)); free columns set to 0. Returns solution list and
    the maximum residual check flag for rows beyond the rank (must be all zero, including the RHS)."""
    consistent = all(all(A[i][j].is_zero() for j in range(ncols)) for i in range(rank, len(A)))
    x = [QF(0)] * (ncols - 1)
    for t in range(rank - 1, -1, -1):
        c = piv_cols[t]
        row = A[t]
        acc = row[ncols - 1].to_qf()
        for j in range(c + 1, ncols - 1):
            if not row[j].is_zero():
                acc = acc - row[j].to_qf() * x[j]
        x[c] = acc / row[c].to_qf()
    return x, consistent
