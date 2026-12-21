#!/usr/bin/env python3
"""Exact arithmetic in Q(zeta7) = Q[z]/(z^6+z^5+z^4+z^3+z^2+z+1).

Pure Python (fractions.Fraction only).  No sympy, no numpy required for the
exact layer.  Elements are represented as 6-tuples of Fraction coefficients in
the power basis (1, z, z^2, z^3, z^4, z^5), with z^7 = 1, z != 1.

Provided:
  * field operations add/sub/mul/div/inv/pow, Frobenius sigma_k: z -> z^k,
    complex conjugation sigma_6, trace, norm, realness test;
  * inverse via extended Euclid / polynomial modular inverse over Q, plus an
    independent norm-based inverse for cross-checking;
  * the real subfield K^+ = Q(t), t = z+z^{-1} = 2cos(2pi/7), basis (1,t,t^2),
    minimal polynomial t^3+t^2-2t-1, and an exact sign oracle using rational
    interval bisection around the embedding t0 = 2cos(2pi/7) in (1,2);
  * exact Hermitian PSD check by symmetric Gaussian elimination (LDL^H) over
    K^+, using only the exact sign oracle;
  * small dense matrix helpers over K.

All results are exact; there is no floating point tolerance anywhere in this
module.  Numerical embeddings are provided only for debugging/reporting.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable, Sequence

# ---------------------------------------------------------------------------
# Polynomials over Q (ascending coefficient order)
# ---------------------------------------------------------------------------

PHI7 = (Fraction(1),) * 7  # 1 + z + ... + z^6


def _trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return _trim(out)


def poly_sub(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] -= c
    return _trim(out)


def poly_mul(a, b):
    if not a or not b:
        return [Fraction(0)]
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb:
                out[i + j] += ca * cb
    return _trim(out)


def poly_divmod(a, b):
    """Exact polynomial division over Q; b must be nonzero."""
    a = _trim(a)
    b = _trim(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError("polynomial division by zero")
    if len(a) < len(b):
        return [Fraction(0)], a
    inv_lc = Fraction(1) / b[-1]
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    r = list(a)
    db = len(b) - 1
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        dr = len(r) - 1
        coef = r[-1] * inv_lc
        shift = dr - db
        q[shift] += coef
        for i in range(len(b)):
            r[shift + i] -= coef * b[i]
        r = _trim(r)
    return _trim(q), r


def poly_xgcd(a, b):
    """Extended Euclid: returns (g, s, t) with s*a + t*b = g monic."""
    a = _trim(a)
    b = _trim(b)
    r0, r1 = a, b
    s0, s1 = [Fraction(1)], [Fraction(0)]
    t0, t1 = [Fraction(0)], [Fraction(1)]
    while not (len(r1) == 1 and r1[0] == 0):
        q, r2 = poly_divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, poly_sub(s0, poly_mul(q, s1))
        t0, t1 = t1, poly_sub(t0, poly_mul(q, t1))
    # normalise
    lc = r0[-1]
    if lc != 1:
        inv = Fraction(1) / lc
        r0 = [c * inv for c in r0]
        s0 = [c * inv for c in s0]
        t0 = [c * inv for c in t0]
    return r0, s0, t0


def poly_mod(a, m):
    return poly_divmod(a, m)[1]


def poly_inv_mod(a, m):
    """Inverse of a mod m (m irreducible here), returns list over Q."""
    g, s, _t = poly_xgcd(a, m)
    if g != [Fraction(1)]:
        raise ZeroDivisionError("polynomial is not invertible modulo Phi7")
    return poly_mod(s, m)


# ---------------------------------------------------------------------------
# Q(zeta7)
# ---------------------------------------------------------------------------

def _F(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        # Deliberately exact-binary conversion; callers should not pass floats
        # into exact algebra by accident.  Kept explicit for diagnostics only.
        return Fraction(x)
    raise TypeError(f"cannot convert {type(x).__name__} to Fraction")


# z^m reduced modulo Phi7 for m = 0..10 (products of two basis elements).
def _mul_z(c):
    """Multiply a 6-vector by z modulo Phi7."""
    c5 = c[5]
    return (-c5, c[0] - c5, c[1] - c5, c[2] - c5, c[3] - c5, c[4] - c5)


def _build_pow7():
    pows = [(Fraction(1),) + (Fraction(0),) * 5]
    for _ in range(11):
        pows.append(_mul_z(pows[-1]))
    return pows


_POW7 = _build_pow7()


def _build_mul_table():
    # table[i][j] = 6-tuple of Fractions for z^(i+j) reduced
    return [[_POW7[i + j] for j in range(6)] for i in range(6)]


_MUL_TABLE = _build_mul_table()
_ZERO = (Fraction(0),) * 6
_ONE = (Fraction(1),) + (Fraction(0),) * 5


class K:
    """An element of Q(zeta7)."""

    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        if coeffs is None:
            c = _ZERO
        elif isinstance(coeffs, K):
            c = coeffs.c
        elif isinstance(coeffs, (int, Fraction, str)):
            c = (Fraction(coeffs),) + (Fraction(0),) * 5
        else:
            vals = [_F(x) for x in coeffs]
            if len(vals) < 6:
                vals += [Fraction(0)] * (6 - len(vals))
            if len(vals) != 6:
                raise ValueError("K expects 6 coefficients")
            c = tuple(vals)
        object.__setattr__(self, "c", c)

    # ---- constructors -----------------------------------------------------
    @staticmethod
    def zero():
        return K()

    @staticmethod
    def one():
        return K(_ONE)

    @staticmethod
    def z():
        return K((Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0)))

    @staticmethod
    def zpow(m: int):
        m %= 7
        return K(_POW7[m])

    @staticmethod
    def from_int(n: int):
        return K(n)

    @staticmethod
    def from_rational(q):
        return K(q)

    # ---- arithmetic -------------------------------------------------------
    def __add__(self, other):
        o = _as_K(other)
        return K([a + b for a, b in zip(self.c, o.c)])

    __radd__ = __add__

    def __sub__(self, other):
        o = _as_K(other)
        return K([a - b for a, b in zip(self.c, o.c)])

    def __rsub__(self, other):
        o = _as_K(other)
        return K([b - a for a, b in zip(self.c, o.c)])

    def __neg__(self):
        return K([-a for a in self.c])

    def __mul__(self, other):
        o = _as_K(other)
        a = self.c
        b = o.c
        out = [Fraction(0)] * 6
        # zero-skipping schoolbook multiplication with exact reduction
        nz_b = [(j, bj) for j, bj in enumerate(b) if bj]
        for i, ai in enumerate(a):
            if not ai:
                continue
            row = _MUL_TABLE[i]
            for j, bj in nz_b:
                v = ai * bj
                r = row[j]
                for k in range(6):
                    rk = r[k]
                    if rk:
                        out[k] += v * rk
        return K(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * _as_K(other).inv()

    def __rtruediv__(self, other):
        return _as_K(other) * self.inv()

    def __pow__(self, n: int):
        if not isinstance(n, int):
            raise TypeError("exponent must be int")
        if n < 0:
            return (self.inv()) ** (-n)
        result = K.one()
        base = self
        e = n
        while e:
            if e & 1:
                result = result * base
            base = base * base
            e >>= 1
        return result

    def __eq__(self, other):
        try:
            return self.c == _as_K(other).c
        except TypeError:
            return False

    def __hash__(self):
        return hash(self.c)

    def is_zero(self):
        return self.c == _ZERO

    def __bool__(self):
        return self.c != _ZERO

    def __repr__(self):
        return f"K({self.to_str()})"

    # ---- structure --------------------------------------------------------
    def as_poly(self):
        return list(self.c)

    def sigma(self, k: int):
        """Frobenius automorphism sigma_k: z -> z^k, k in {1,...,6}."""
        k %= 7
        if k == 0:
            raise ValueError("sigma_0 is not a field automorphism of Q(zeta7)")
        out = [Fraction(0)] * 6
        for j, cj in enumerate(self.c):
            if cj:
                r = _POW7[(j * k) % 7]
                for t in range(6):
                    if r[t]:
                        out[t] += cj * r[t]
        return K(out)

    def conj(self):
        """Complex conjugation sigma_6: z -> z^{-1}."""
        return self.sigma(6)

    def trace(self) -> Fraction:
        """Field trace Tr_{Q(zeta7)/Q}(x); returns a Fraction."""
        s = K.zero()
        for k in range(1, 7):
            s = s + self.sigma(k)
        # trace must be rational: only constant coefficient may survive
        if any(s.c[i] != 0 for i in range(1, 6)):
            raise AssertionError("trace was not rational (internal bug)")
        return s.c[0]

    def norm(self) -> Fraction:
        """Field norm N_{Q(zeta7)/Q}(x); returns a Fraction."""
        p = K.one()
        for k in range(1, 7):
            p = p * self.sigma(k)
        if any(p.c[i] != 0 for i in range(1, 6)):
            raise AssertionError("norm was not rational (internal bug)")
        return p.c[0]

    def is_rational(self):
        return all(x == 0 for x in self.c[1:])

    def is_real(self):
        return self == self.conj()

    def inv(self):
        """Inverse via extended Euclid modulo Phi7 (exact)."""
        if self.is_zero():
            raise ZeroDivisionError("zero has no inverse")
        s = poly_inv_mod(self.as_poly(), list(PHI7))
        return K(s)

    def inv_norm(self):
        """Independent inverse using x^{-1} = conj(x)/N(x) for this field?"""
        # More generally x^{-1} = sigma_2(x)*...*sigma_6(x) / Norm(x).
        if self.is_zero():
            raise ZeroDivisionError("zero has no inverse")
        p = K.one()
        for k in range(2, 7):
            p = p * self.sigma(k)
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError("zero norm")
        return K([c / n for c in p.c])

    # ---- real subfield Q(t), t = z + z^{-1} = 2cos(2pi/7) -------------------
    def real_basis(self):
        """Return (a,b,c) Fractions with self = a + b*t + c*t^2 (t=z+z^-1)."""
        if not self.is_real():
            raise ValueError("element is not real")
        c0, c1, c2, c3, c4, c5 = self.c
        # Consistency relations for real elements in the power basis:
        # c1 = 0, c3 = c4, c2 = c5.
        if c1 != 0 or c3 != c4 or c2 != c5:
            raise AssertionError("unexpected real-element coordinates")
        b = -c3
        c = c2 - c3
        a = c0 - 2 * c2 + c3
        return a, b, c

    def sign(self):
        """Exact sign (-1/0/+1) of a real element under t=2cos(2pi/7)."""
        if not self.is_real():
            raise ValueError("sign is only defined for real elements")
        if self.is_zero():
            return 0
        a, b, c = self.real_basis()
        if b == 0 and c == 0:
            return 1 if a > 0 else (-1 if a < 0 else 0)
        return _sign_poly_at_t0(a, b, c)

    def approx(self, precision: int = 50):
        """Return (real, imag) Decimal approximations (for reporting only)."""
        return complex_embedding_decimal(self, precision)

    def complex_approx(self):
        """Return a Python complex approximation (for reporting only)."""
        re, im = self.approx(40)
        return complex(float(re), float(im))

    def to_str(self):
        terms = []
        for j, c in enumerate(self.c):
            if c == 0:
                continue
            if j == 0:
                terms.append(f"{c}")
            elif j == 1:
                terms.append(f"({c})*z")
            else:
                terms.append(f"({c})*z^{j}")
        return " + ".join(terms) if terms else "0"

    def to_json(self):
        return [str(x) for x in self.c]


def _as_K(x):
    if isinstance(x, K):
        return x
    return K(x)


# ---------------------------------------------------------------------------
# Exact sign oracle for Q(t), t = 2cos(2pi/7) in (1,2)
# ---------------------------------------------------------------------------
# Minimal polynomial p(t) = t^3 + t^2 - 2t - 1; p(1) = -1 < 0, p(2) = 7 > 0,
# and the other two roots are negative, so (1,2) isolates t0 = 2cos(2pi/7).

_T_INTERVAL = [Fraction(1), Fraction(2)]


def _p_t(x: Fraction) -> Fraction:
    return x * x * x + x * x - 2 * x - 1


def _refine_t_interval():
    lo, hi = _T_INTERVAL
    mid = (lo + hi) / 2
    val = _p_t(mid)
    if val == 0:
        # cannot happen for the irreducible cubic, but keep it exact if it did
        _T_INTERVAL[0] = mid
        _T_INTERVAL[1] = mid
        return
    if val < 0:
        _T_INTERVAL[0] = mid
    else:
        _T_INTERVAL[1] = mid


def tighten_t_interval(bits: int = 128):
    """Ensure the cached rational interval around t0 has width <= 2^-bits."""
    target = Fraction(1, 1 << bits)
    while (_T_INTERVAL[1] - _T_INTERVAL[0]) > target:
        _refine_t_interval()
    return tuple(_T_INTERVAL)


def _sign_poly_at_t0(a: Fraction, b: Fraction, c: Fraction) -> int:
    """Exact sign of a + b*t + c*t^2 at t = 2cos(2pi/7)."""
    # make sure the cached interval is reasonably tight first
    tighten_t_interval(64)
    for _ in range(4096):
        lo, hi = _T_INTERVAL
        # t > 0, so t^2 is monotone: [lo^2, hi^2]
        lo2, hi2 = lo * lo, hi * hi
        # linear combination interval arithmetic
        if b >= 0:
            b_lo, b_hi = b * lo, b * hi
        else:
            b_lo, b_hi = b * hi, b * lo
        if c >= 0:
            c_lo, c_hi = c * lo2, c * hi2
        else:
            c_lo, c_hi = c * hi2, c * lo2
        v_lo = a + b_lo + c_lo
        v_hi = a + b_hi + c_hi
        if v_lo > 0:
            return 1
        if v_hi < 0:
            return -1
        # refine
        old = hi - lo
        _refine_t_interval()
        if _T_INTERVAL[1] - _T_INTERVAL[0] == 0:
            # rational root hit (should not occur); evaluate exactly
            tv = _T_INTERVAL[0]
            val = a + b * tv + c * tv * tv
            return 1 if val > 0 else (-1 if val < 0 else 0)
        if _T_INTERVAL[1] - _T_INTERVAL[0] == old:
            raise RuntimeError("interval refinement stalled")
    raise RuntimeError("sign oracle failed to decide (element is nonzero; bug?)")


except_ = None  # placeholder to avoid accidental name clash


# ---------------------------------------------------------------------------
# Decimal complex embedding (reporting / high-precision reconstruction)
# ---------------------------------------------------------------------------
PI_DEC = (
    "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899"
    "86280348253421170679821480865132823066470938446095505822317253594081284811174502"
    "84102701938521105559644622948954930381964428810975665933446128475648233786783165"
)


def _dec_pi(precision):
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = precision + 5
        return +Decimal(PI_DEC)


def _dec_cos_sin(x, precision):
    """Compute (cos x, sin x) to ~precision significant digits via Taylor."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = precision + 10
        # reduce x modulo 2pi (x already small here)
        one = Decimal(1)
        term_c = one
        term_s = x
        cosv = term_c
        sinv = term_s
        x2 = x * x
        n = 1
        while True:
            # cos term: (-1)^n x^(2n)/(2n)!
            term_c = -term_c * x2 / ((2 * n - 1) * (2 * n))
            term_s = -term_s * x2 / ((2 * n) * (2 * n + 1))
            cosv += term_c
            sinv += term_s
            if abs(term_c) < Decimal(10) ** (-(precision + 5)) and abs(term_s) < Decimal(10) ** (-(precision + 5)):
                break
            n += 1
            if n > 500:
                break
        return +cosv, +sinv


def complex_embedding_decimal(x: K, precision: int = 50):
    """Return (Re, Im) Decimals for x under z = exp(2*pi*i/7)."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = precision + 15
        pi = _dec_pi(precision + 20)
        theta = Decimal(2) * pi / Decimal(7)
        c1, s1 = _dec_cos_sin(theta, precision + 15)
        # powers z^j = (c1 + i s1)^j computed exactly-in-Decimal by rotation
        re = Decimal(0)
        im = Decimal(0)
        for j, cj in enumerate(x.c):
            if cj == 0:
                continue
            a = Decimal(cj.numerator) / Decimal(cj.denominator)
            # compute z^j by repeated multiplication (j <= 5)
            zr, zi = Decimal(1), Decimal(0)
            for _ in range(j):
                zr, zi = zr * c1 - zi * s1, zr * s1 + zi * c1
            re += a * zr
            im += a * zi
        return +re, +im


# ---------------------------------------------------------------------------
# Matrices over K
# ---------------------------------------------------------------------------

def mat_zero(n, m=None):
    if m is None:
        m = n
    return [[K.zero() for _ in range(m)] for _ in range(n)]


def mat_identity(n):
    M = mat_zero(n)
    for i in range(n):
        M[i][i] = K.one()
    return M


def mat_from_ints(A):
    return [[K(a) if not isinstance(a, K) else a for a in row] for row in A]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    c = _as_K(c)
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n = len(A)
    k = len(B)
    m = len(B[0])
    out = [[K.zero() for _ in range(m)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Oi = out[i]
        for l in range(k):
            a = Ai[l]
            if a.is_zero():
                continue
            Bl = B[l]
            for j in range(m):
                b = Bl[j]
                if b.is_zero():
                    continue
                Oi[j] = Oi[j] + a * b
    return out


def mat_adjoint(A):
    n = len(A)
    m = len(A[0])
    return [[A[j][i].conj() for j in range(n)] for i in range(m)]


def mat_conj(A):
    return [[x.conj() for x in row] for row in A]


def mat_transpose(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mat_trace(A):
    s = K.zero()
    for i in range(min(len(A), len(A[0]))):
        s = s + A[i][i]
    return s


def mat_equal(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_is_hermitian(A):
    n = len(A)
    if any(len(row) != n for row in A):
        return False
    for i in range(n):
        for j in range(i, n):
            if A[i][j] != A[j][i].conj():
                return False
    return True


def mat_is_zero(A):
    return all(x.is_zero() for row in A for x in row)


def mat_is_unitary(U):
    n = len(U)
    return mat_equal(mat_mul(mat_adjoint(U), U), mat_identity(n))


def mat_pow(A, e: int):
    n = len(A)
    result = mat_identity(n)
    base = A
    while e:
        if e & 1:
            result = mat_mul(result, base)
        base = mat_mul(base, base)
        e >>= 1
    return result


def mat_kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[K.zero() for _ in range(ca * cb)] for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            a = A[i][j]
            if a.is_zero():
                continue
            for k in range(rb):
                for l in range(cb):
                    out[i * rb + k][j * cb + l] = a * B[k][l]
    return out


def mat_complex(A):
    """Convert a K matrix to a numpy complex128 matrix (reporting only)."""
    import numpy as np
    out = np.zeros((len(A), len(A[0])), dtype=np.complex128)
    for i in range(len(A)):
        for j in range(len(A[0])):
            out[i, j] = A[i][j].complex_approx()
    return out


# ---------------------------------------------------------------------------
# Exact Hermitian PSD via LDL^H over Q(zeta7)
# ---------------------------------------------------------------------------

def psd_check(M):
    """Exact Hermitian PSD test for a square matrix over K.

    Returns a dict:
      hermitian: bool
      psd: bool or None (None if not Hermitian)
      positive_definite: bool or None
      rank: int or None
      pivots_positive: int
    The algorithm is symmetric Gaussian elimination with 1x1 pivots chosen
    among positive diagonal entries.  If all remaining diagonal entries are
    zero, the remaining matrix is PSD iff it is zero (since for PSD,
    |a_ij|^2 <= a_ii a_jj).  Every sign decision uses the exact oracle for
    the real embedding.  No floating point is used.
    """
    n = len(M)
    if any(len(row) != n for row in M):
        return {"hermitian": False, "psd": None, "positive_definite": None,
                "rank": None, "pivots_positive": 0}
    if not mat_is_hermitian(M):
        return {"hermitian": False, "psd": None, "positive_definite": None,
                "rank": None, "pivots_positive": 0}
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    rank = 0
    k = 0
    while k < n:
        pivot = None
        for i in range(k, n):
            di = A[i][i]
            if di.is_zero():
                continue
            if not di.is_real():
                raise AssertionError("Hermitian diagonal must be real")
            s = di.sign()
            if s > 0:
                pivot = i
                break
            elif s < 0:
                return {"hermitian": True, "psd": False,
                        "positive_definite": False, "rank": None,
                        "pivots_positive": rank}
        if pivot is None:
            # all remaining diagonal entries are zero
            for i in range(k, n):
                for j in range(k, n):
                    if not A[i][j].is_zero():
                        return {"hermitian": True, "psd": False,
                                "positive_definite": False, "rank": None,
                                "pivots_positive": rank}
            break
        if pivot != k:
            A[k], A[pivot] = A[pivot], A[k]
            for row in A:
                row[k], row[pivot] = row[pivot], row[k]
        piv = A[k][k]
        inv_piv = piv.inv()
        # save the column before zeroing it: later rows need original entries
        col = [A[j][k] for j in range(k + 1, n)]
        for i in range(k + 1, n):
            aik = col[i - (k + 1)]
            if aik.is_zero():
                continue
            fac = aik * inv_piv
            for j in range(k + 1, n):
                # Schur complement: A_ij <- A_ij - A_ik * A_kj / A_kk
                # with A_kj = conj(A_jk), A_ik/piv = fac
                akj = col[j - (k + 1)].conj()
                if not akj.is_zero():
                    A[i][j] = A[i][j] - fac * akj
        for i in range(k, n):
            A[i][k] = K.zero()
            A[k][i] = K.zero()
        rank += 1
        k += 1
    return {"hermitian": True, "psd": True,
            "positive_definite": rank == n, "rank": rank,
            "pivots_positive": rank}


# ---------------------------------------------------------------------------
# Convenience: exact trace / Hermitian helpers for vectors over K
# ---------------------------------------------------------------------------

def vec_adjoint_mul(u, v):
    """Inner product <u,v> = sum_i conj(u_i) v_i (linear in v)."""
    s = K.zero()
    for a, b in zip(u, v):
        s = s + a.conj() * b
    return s


def outer(u, v):
    """Outer product u v^H."""
    n = len(u)
    m = len(v)
    return [[u[i] * v[j].conj() for j in range(m)] for i in range(n)]


__all__ = [
    "K", "PHI7", "poly_xgcd", "poly_inv_mod", "psd_check",
    "mat_zero", "mat_identity", "mat_from_ints", "mat_add", "mat_sub",
    "mat_scale", "mat_mul", "mat_adjoint", "mat_conj", "mat_transpose",
    "mat_trace", "mat_equal", "mat_is_hermitian", "mat_is_zero",
    "mat_is_unitary", "mat_pow", "mat_kron", "mat_complex",
    "vec_adjoint_mul", "outer", "tighten_t_interval",
    "complex_embedding_decimal",
]
