"""Self-contained exact real number fields used by the w5 calibration suite.

Fields implemented:
  * Q(sqrt(5))                     : sqrt(5) is the positive root of x^2 - 5.
  * Q(cos(pi/7))                   : c = cos(pi/7) is the root in (0.9, 0.91) of
                                     8 x^3 - 4 x^2 - 4 x + 1 = 0, equivalently
                                     x^3 - (1/2)x^2 - (1/2)x + 1/8 = 0.

Elements are tuples of Fractions in the power basis (1, alpha, ..., alpha^(d-1)).
Signs and ordering are decided with *rigorous rational interval arithmetic*:
alpha is bracketed by rationals [lo, hi] that are refined by exact bisection of
its minimal polynomial; an interval evaluation of an element is a certified
enclosure of its real value.  No floating point is used for any asserted sign.

Only the Python standard library is used (fractions, decimal).
"""
from __future__ import annotations

from fractions import Fraction
from decimal import Decimal, getcontext
from math import isqrt


def poly_eval(coeffs, x):
    """Evaluate sum_j coeffs[j] * x^j (Horner), exact for Fraction x."""
    r = Fraction(0)
    for c in reversed(coeffs):
        r = r * x + c
    return r


def frac(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(x)
    raise TypeError(type(x))


def sqrt_interval(n: int, digits: int = 40):
    """Rigorous Rational bracket [lo, hi] with lo^2 <= n <= hi^2 and width < 10^-digits."""
    assert n >= 0
    scale = 10 ** digits
    r = isqrt(n * scale * scale)
    lo = Fraction(r, scale)
    hi = Fraction(r + 1, scale)
    assert lo * lo <= n <= hi * hi
    return lo, hi


class RealAlgField:
    """Q[x]/(minimal polynomial) with a distinguished real root alpha.

    The polynomial is monic, stored low-to-high.  The bracket [lo, hi] is
    guaranteed to contain exactly one root of the polynomial, and the polynomial
    is strictly increasing on [lo, hi] (verified by the factory functions).
    """

    def __init__(self, poly, lo, hi, name: str, degree: int):
        poly = [frac(c) for c in poly]
        assert len(poly) == degree + 1
        assert poly[-1] == 1
        self.poly = tuple(poly)
        self.degree = degree
        self.lo = frac(lo)
        self.hi = frac(hi)
        self.name = name
        self.zero = tuple(Fraction(0) for _ in range(degree))
        self.one = (Fraction(1),) + tuple(Fraction(0) for _ in range(degree - 1))
        # fundamental consistency checks
        p_lo = poly_eval(self.poly, self.lo)
        p_hi = poly_eval(self.poly, self.hi)
        assert p_lo < 0 < p_hi, (name, p_lo, p_hi)

    # ---------- canonical coercion ----------
    def elem(self, x):
        if isinstance(x, tuple) and len(x) == self.degree and all(isinstance(a, Fraction) for a in x):
            return x
        if isinstance(x, RealAlgElement):
            assert x.field is self
            return x.c
        return (frac(x),) + tuple(Fraction(0) for _ in range(self.degree - 1))

    # ---------- reduction ----------
    def _reduce(self, coeffs):
        d = self.degree
        c = [Fraction(v) for v in coeffs]
        while len(c) > d:
            k = len(c) - 1
            lead = c.pop()
            if lead:
                # x^d = -sum_{j<d} poly[j] x^j ; multiply by x^(k-d)
                for j in range(d):
                    c[j + k - d] -= lead * self.poly[j]
        while len(c) < d:
            c.append(Fraction(0))
        return tuple(c)

    def _add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def _sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def _neg(self, a):
        return tuple(-x for x in a)

    def _mul(self, a, b):
        d = self.degree
        out = [Fraction(0)] * (2 * d - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        out[i + j] += ai * bj
        return self._reduce(out)

    def _scalar(self, a, s):
        return tuple(x * s for x in a)

    # ---------- inversion (generic exact linear solve) ----------
    def _inv(self, a):
        d = self.degree
        cols = []
        for j in range(d):
            e = [Fraction(0)] * d
            e[j] = Fraction(1)
            cols.append(self._mul(a, tuple(e)))
        M = [[cols[j][i] for j in range(d)] for i in range(d)]
        rhs = [Fraction(1)] + [Fraction(0)] * (d - 1)
        sol = solve_linear_fraction(M, rhs)
        return tuple(sol)

    # ---------- rigorous interval evaluation / sign ----------
    def interval_value(self, a):
        """Certified rational interval [lo,hi] containing sum a_j alpha^j."""
        rlo = Fraction(0)
        rhi = Fraction(0)
        for aj in reversed(a):
            prods = (rlo * self.lo, rlo * self.hi, rhi * self.lo, rhi * self.hi)
            rlo = min(prods) + aj
            rhi = max(prods) + aj
        return rlo, rhi

    def _refine_once(self):
        if self.lo == self.hi:
            return
        m = (self.lo + self.hi) / 2
        v = poly_eval(self.poly, m)
        if v == 0:
            self.lo = self.hi = m
        elif v < 0:
            self.lo = m
        else:
            self.hi = m

    def refine_to_width(self, width: Fraction):
        while self.hi - self.lo > width:
            self._refine_once()

    def sign(self, a):
        """Exact sign in {-1,0,+1} of element a of this field."""
        if all(v == 0 for v in a):
            return 0
        for _ in range(10000):
            lo, hi = self.interval_value(a)
            if lo > 0:
                return 1
            if hi < 0:
                return -1
            self._refine_once()
        raise ArithmeticError("sign did not resolve (unexpected)")

    def decimal(self, a, digits: int = 40) -> str:
        """Decimal string of element a to `digits` digits, certified to that interval width."""
        oldctx = getcontext()
        getcontext().prec = digits + 25
        try:
            width = Fraction(1, 10 ** (digits + 6))
            while self.hi - self.lo > width:
                self._refine_once()
            # interval evaluation at current bracket
            lo, hi = self.interval_value(a)
            mid = (lo + hi) / 2
            dm = Decimal(mid.numerator) / Decimal(mid.denominator)
            # quantize/round toward zero at digits decimal places for a plain string
            q = Decimal(1).scaleb(-digits)
            return str(dm.quantize(q))
        finally:
            getcontext().prec = oldctx.prec

    def rational_bracket(self, a, digits: int = 40):
        """Rational interval [lo,hi] of width < 10^-digits enclosing element a."""
        target = Fraction(1, 10 ** digits)
        # refine root bracket until the element's evaluation interval is narrow
        for _ in range(10000):
            lo, hi = self.interval_value(a)
            if hi - lo <= target:
                return lo, hi
            self._refine_once()
        raise ArithmeticError("bracket refinement failed")


class RealAlgElement:
    """Thin element wrapper so arithmetic is readable (a + b etc.)."""

    __slots__ = ("field", "c")

    def __init__(self, field: RealAlgField, coeffs):
        self.field = field
        self.c = field.elem(coeffs)

    def _coerce(self, other):
        if isinstance(other, RealAlgElement):
            assert other.field is self.field
            return other.c
        return self.field.elem(other)

    def __add__(self, other):
        return RealAlgElement(self.field, self.field._add(self.c, self._coerce(other)))

    __radd__ = __add__

    def __sub__(self, other):
        return RealAlgElement(self.field, self.field._sub(self.c, self._coerce(other)))

    def __rsub__(self, other):
        return RealAlgElement(self.field, self.field._sub(self._coerce(other), self.c))

    def __neg__(self):
        return RealAlgElement(self.field, self.field._neg(self.c))

    def __mul__(self, other):
        return RealAlgElement(self.field, self.field._mul(self.c, self._coerce(other)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = self._coerce(other)
        return RealAlgElement(self.field, self.field._mul(self.c, self.field._inv(o)))

    def __rtruediv__(self, other):
        return RealAlgElement(self.field, self.field._mul(self._coerce(other), self.field._inv(self.c)))

    def __pow__(self, k: int):
        assert isinstance(k, int) and k >= 0
        r = RealAlgElement(self.field, self.field.one)
        b = self
        while k:
            if k & 1:
                r = r * b
            b = b * b
            k >>= 1
        return r

    def __eq__(self, other):
        return self.field is other.field and self.c == other.c if isinstance(other, RealAlgElement) else False

    def __hash__(self):
        return hash((id(self.field), self.c))

    def sign(self):
        return self.field.sign(self.c)

    def __float__(self):
        lo, hi = self.field.rational_bracket(self.c, digits=30)
        return float((lo + hi) / 2)

    def decimal(self, digits=40):
        return self.field.decimal(self.c, digits)

    def __repr__(self):
        return f"Alg({self.field.name}, {self.c})"


def solve_linear_fraction(A, b):
    """Exact Gaussian elimination over Q.  A is n x n (lists of Fraction), b length n."""
    n = len(A)
    M = [[frac(A[i][j]) for j in range(n)] + [frac(b[i])] for i in range(n)]
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        pv = M[row][col]
        M[row] = [x / pv for x in M[row]]
        for r in range(n):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[row][c] for c in range(n + 1)]
        row += 1
    assert row == n, "singular system"
    return [M[i][n] for i in range(n)]


def make_qsqrt5() -> RealAlgField:
    """Q(sqrt5): alpha = sqrt5, root of x^2 - 5 in (2.2, 2.3)."""
    p = [Fraction(-5), Fraction(0), Fraction(1)]
    lo, hi = Fraction(22, 10), Fraction(23, 10)
    assert poly_eval(p, lo) < 0 < poly_eval(p, hi)
    assert poly_eval([p[1], 2 * p[2]], lo) > 0 and poly_eval([p[1], 2 * p[2]], hi) > 0
    return RealAlgField(p, lo, hi, "Q(sqrt5)", 2)


def make_qcos7() -> RealAlgField:
    """Q(c), c = cos(pi/7), root in (0.9, 0.91) of 8x^3 - 4x^2 - 4x + 1 = 0.

    Monic polynomial: x^3 - (1/2)x^2 - (1/2)x + 1/8.
    On [0.9, 0.91], p'(x)=24x^2-8x-4 is increasing (p''=48x-8>0), p'(0.9)=8.24>0,
    so p is strictly increasing and the root is unique.
    """
    p = [Fraction(1, 8), Fraction(-1, 2), Fraction(-1, 2), Fraction(1)]
    lo, hi = Fraction(9, 10), Fraction(91, 100)
    assert poly_eval(p, lo) < 0 < poly_eval(p, hi)
    dp = [p[1], 2 * p[2], 3 * p[3]]
    ddp = [dp[1], 2 * dp[2]]
    assert poly_eval(ddp, lo) > 0  # p'' > 0 on [0.9,0.91]
    assert poly_eval(dp, lo) > 0 and poly_eval(dp, hi) > 0  # p' > 0
    return RealAlgField(p, lo, hi, "Q(cos(pi/7))", 3)


# ---- convenience constructors ----
QSQRT5 = make_qsqrt5()
QCOS7 = make_qcos7()


def q5(a=0, b=0):
    """a + b*sqrt5 in Q(sqrt5)."""
    return RealAlgElement(QSQRT5, (frac(a), frac(b)))


def qc(a=0, b=0, c=0):
    """a + b*c + c*c^2 where c = cos(pi/7)."""
    return RealAlgElement(QCOS7, (frac(a), frac(b), frac(c)))


def sgn(x):
    """Generic exact sign for int/Fraction/RealAlgElement."""
    if isinstance(x, RealAlgElement):
        return x.sign()
    if isinstance(x, (int, Fraction)):
        return 1 if x > 0 else (-1 if x < 0 else 0)
    raise TypeError(type(x))


def is_psd_exact(M, verbose=False):
    """Exact symmetric PSD test over an ordered field via symmetric LDL^T pivoting.

    M is a list-of-lists of int/Fraction/RealAlgElement.  Returns (is_psd, info).
    If a nonzero pivot is negative the matrix is not PSD.  When all remaining
    diagonal entries are zero, PSD holds iff the remaining off-diagonal block is
    entirely zero (a 2x2 [[0,b],[b,0]] block is indefinite for b != 0).
    """
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if sgn(A[i][j] - A[j][i]) != 0:
                return False, {"reason": "not symmetric", "at": (i, j)}
    active = list(range(n))
    pivots = []
    steps = 0
    while active:
        steps += 1
        piv = None
        for i in active:
            if sgn(A[i][i]) > 0:
                piv = i
                break
        if piv is None:
            for i in active:
                if sgn(A[i][i]) < 0:
                    return False, {"reason": "negative diagonal pivot", "at": i, "pivots": pivots}
            # all active diagonal entries are zero: need all active off-diagonal entries zero
            for ai in range(len(active)):
                for bi in range(ai + 1, len(active)):
                    i, j = active[ai], active[bi]
                    if sgn(A[i][j]) != 0:
                        return False, {"reason": "zero diagonal with nonzero off-diagonal", "at": (i, j),
                                       "pivots": pivots}
            break
        p = A[piv][piv]
        pivots.append(p)
        rest = [i for i in active if i != piv]
        for i in rest:
            factor = A[i][piv] / p
            for j in rest:
                A[i][j] = A[i][j] - factor * A[piv][j]
        active = rest
    return True, {"pivots": [str(v) for v in pivots], "steps": steps}


def format_matrix_entries(M, formatter=str):
    return [[formatter(x) for x in row] for row in M]
