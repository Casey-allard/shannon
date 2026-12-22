"""Exact real algebraic number fields for the SDP certificates.

* QRoot5: Q(sqrt(5)), elements a + b*sqrt(5).
* QSeven: Q(y), y = 2cos(pi/7), with y^3 = y^2 + 2y - 1
          (minimal polynomial y^3 - y^2 - 2y + 1, unique root in (1,2)).

Both classes support exact + - * /, exponentiation, exact sign/order, rational
interval enclosure (via Sturm-certified root brackets), and JSON encoding.
"""
from __future__ import annotations

import math
from fractions import Fraction

from .interval import Interval
from .polynomial import sqrt5_bracket, y_bracket

_F = Fraction


def _frac(x):
    if isinstance(x, Fraction):
        return x
    return Fraction(x)


class QRoot5:
    """Exact a + b*sqrt(5), a,b rational."""

    _field = "Q(sqrt(5))"
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        object.__setattr__(self, "a", _frac(a))
        object.__setattr__(self, "b", _frac(b))

    def __setattr__(self, *args):
        raise AttributeError("immutable")

    def __repr__(self):
        return f"QRoot5({self.a}, {self.b})"

    # coercion helpers
    @staticmethod
    def _coerce(x):
        if isinstance(x, QRoot5):
            return x
        if isinstance(x, (int, Fraction)):
            return QRoot5(x, 0)
        return None

    def _pair(self):
        return (self.a, self.b)

    def __eq__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return self._pair() == c._pair()

    def __hash__(self):
        return hash(self._pair())

    def __neg__(self):
        return QRoot5(-self.a, -self.b)

    def __add__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return QRoot5(self.a + c.a, self.b + c.b)

    __radd__ = __add__

    def __sub__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return QRoot5(self.a - c.a, self.b - c.b)

    def __rsub__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return c - self

    def __mul__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return QRoot5(self.a * c.a + 5 * self.b * c.b, self.a * c.b + self.b * c.a)

    __rmul__ = __mul__

    def inverse(self):
        n = self.a * self.a - 5 * self.b * self.b
        if n == 0:
            raise ZeroDivisionError("zero in Q(sqrt(5))")
        return QRoot5(self.a / n, -self.b / n)

    def __truediv__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return self * c.inverse()

    def __rtruediv__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return c * self.inverse()

    def __pow__(self, e: int):
        if not isinstance(e, int) or e < 0:
            raise ValueError("nonnegative integer power only")
        out = QRoot5(1, 0)
        base = self
        while e:
            if e & 1:
                out = out * base
            base = base * base
            e >>= 1
        return out

    def sign(self) -> int:
        a, b = self.a, self.b
        if a == 0 and b == 0:
            return 0
        if a >= 0 and b >= 0:
            return 1
        if a <= 0 and b <= 0:
            return -1
        if a > 0:  # b < 0: a - |b| sqrt5
            return 1 if a * a > 5 * b * b else -1
        # a < 0, b > 0: -|a| + b sqrt5
        return 1 if 5 * b * b > a * a else -1

    def __lt__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() < 0

    def __le__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() <= 0

    def __gt__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() > 0

    def __ge__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() >= 0

    def interval_enclosure(self, bits: int = 200) -> Interval:
        lo, hi, _ = sqrt5_bracket(bits)
        return Interval(self.a) + Interval(self.b) * Interval(lo, hi)

    def approx(self) -> float:
        return float(self.a) + float(self.b) * math.sqrt(5.0)

    def __float__(self) -> float:
        return self.approx()

    def to_pair(self):
        return [str(self.a), str(self.b)]

    def to_json(self):
        return {"field": "Q(sqrt5)", "coeffs": self.to_pair()}


class QSeven:
    """Exact a + b*y + c*y^2 in Q(y), y=2cos(pi/7), y^3=y^2+2y-1."""

    _field = "Q(2cos(pi/7))"
    __slots__ = ("a", "b", "c")

    def __init__(self, a, b=0, c=0):
        object.__setattr__(self, "a", _frac(a))
        object.__setattr__(self, "b", _frac(b))
        object.__setattr__(self, "c", _frac(c))

    def __setattr__(self, *args):
        raise AttributeError("immutable")

    def __repr__(self):
        return f"QSeven({self.a}, {self.b}, {self.c})"

    @staticmethod
    def _coerce(x):
        if isinstance(x, QSeven):
            return x
        if isinstance(x, (int, Fraction)):
            return QSeven(x, 0, 0)
        return None

    def _triple(self):
        return (self.a, self.b, self.c)

    def __eq__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return self._triple() == c._triple()

    def __hash__(self):
        return hash(self._triple())

    def __neg__(self):
        return QSeven(-self.a, -self.b, -self.c)

    def __add__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return QSeven(self.a + c.a, self.b + c.b, self.c + c.c)

    __radd__ = __add__

    def __sub__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return QSeven(self.a - c.a, self.b - c.b, self.c - c.c)

    def __rsub__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return c - self

    def __mul__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        a0, a1, a2 = self.a, self.b, self.c
        b0, b1, b2 = c.a, c.b, c.c
        d0 = a0 * b0
        d1 = a0 * b1 + a1 * b0
        d2 = a0 * b2 + a1 * b1 + a2 * b0
        d3 = a1 * b2 + a2 * b1
        d4 = a2 * b2
        # y^3 = y^2 + 2y - 1 ; y^4 = 3y^2 + y - 1
        return QSeven(d0 - d3 - d4, d1 + 2 * d3 + d4, d2 + d3 + 3 * d4)

    __rmul__ = __mul__

    def inverse(self):
        # solve (self * w) = 1 for w in basis (1,y,y^2)
        cols = [self, self * QSeven(0, 1, 0), self * QSeven(0, 0, 1)]
        M = [[cols[j]._triple()[i] for j in range(3)] + [Fraction(1 if i == 0 else 0)]
             for i in range(3)]
        # Gaussian elimination over Fraction
        for col in range(3):
            piv = next((r for r in range(col, 3) if M[r][col] != 0), None)
            if piv is None:
                raise ZeroDivisionError("zero in Q(y)")
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            M[col] = [x / pv for x in M[col]]
            for r in range(3):
                if r != col and M[r][col] != 0:
                    fac = M[r][col]
                    M[r] = [u - fac * v for u, v in zip(M[r], M[col])]
        return QSeven(M[0][3], M[1][3], M[2][3])

    def __truediv__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return self * c.inverse()

    def __rtruediv__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return c * self.inverse()

    def __pow__(self, e: int):
        if not isinstance(e, int) or e < 0:
            raise ValueError("nonnegative integer power only")
        out = QSeven(1, 0, 0)
        base = self
        while e:
            if e & 1:
                out = out * base
            base = base * base
            e >>= 1
        return out

    def interval_enclosure(self, bits: int = 200) -> Interval:
        lo, hi, _ = y_bracket(bits)
        Y = Interval(lo, hi)
        return Interval(self.a) + Interval(self.b) * Y + Interval(self.c) * (Y * Y)

    def sign(self) -> int:
        if self.a == 0 and self.b == 0 and self.c == 0:
            return 0
        bits = 128
        while bits <= 1 << 20:
            enc = self.interval_enclosure(bits)
            if enc.lo > 0:
                return 1
            if enc.hi < 0:
                return -1
            bits *= 2
        raise RuntimeError("sign refinement did not terminate")

    def __lt__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() < 0

    def __le__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() <= 0

    def __gt__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() > 0

    def __ge__(self, o):
        c = self._coerce(o)
        if c is None:
            return NotImplemented
        return (self - c).sign() >= 0

    def approx(self) -> float:
        y = 2.0 * math.cos(math.pi / 7.0)
        return float(self.a) + float(self.b) * y + float(self.c) * y * y

    def __float__(self) -> float:
        return self.approx()

    def to_triple(self):
        return [str(self.a), str(self.b), str(self.c)]

    def to_json(self):
        return {"field": self._field, "coeffs": self.to_triple()}


def is_psd_ordered(M, field_zero=None) -> dict:
    """Exact symmetric-elimination PSD test over any ordered field.

    M is a list of lists of field elements (Fraction or QRoot5/QSeven).
    Uses diagonal pivoting:
      - negative diagonal pivot  => not PSD
      - zero diagonal + nonzero off-diagonal in that row => not PSD
      - zero diagonal + zero row => null direction, drop it.
    Returns {'psd', 'pivots', 'rank', 'zero_diagonal_block'}.
    """
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    zero = A[0][0] - A[0][0] if n else field_zero
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return {"psd": False, "reason": "not symmetric", "pivots": [], "rank": None}
    pivots = []
    k = 0
    zero_block = 0
    while k < n:
        piv = None
        for i in range(k, n):
            if A[i][i] != zero:
                piv = i
                break
        if piv is None:
            # remaining diagonal all zero; PSD iff remaining block is zero
            for i in range(k, n):
                for j in range(i + 1, n):
                    if A[i][j] != zero:
                        return {"psd": False, "reason": "zero diagonal with nonzero off-diagonal",
                                "pivots": pivots, "rank": len(pivots)}
            zero_block = n - k
            break
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            for row in A:
                row[k], row[piv] = row[piv], row[k]
        d = A[k][k]
        if d < zero:
            return {"psd": False, "reason": "negative pivot", "pivots": pivots + [d],
                    "rank": len(pivots)}
        pivots.append(d)
        # keep a copy of the pivot row: A[k][*] must not be mutated before
        # all rows below have been updated (otherwise the rank-1 update is wrong)
        prow = [A[k][j] for j in range(k + 1, n)]
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik != zero:
                fac = aik / d
                for jj, j in enumerate(range(k + 1, n)):
                    A[i][j] = A[i][j] - fac * prow[jj]
                A[i][k] = zero
        for i in range(k + 1, n):
            A[k][i] = zero
        k += 1
    return {"psd": True, "pivots": pivots, "rank": len(pivots),
            "zero_diagonal_block": zero_block}


def solve_field_linear(M, rhs, zero=None):
    """Exact Gaussian elimination over a field (Fraction, QRoot5, QSeven).

    M: n x n list of lists, rhs: length n.  Returns solution list or None if
    singular.  Uses exact field division/zero tests only.
    """
    n = len(M)
    if zero is None:
        zero = M[0][0] - M[0][0] if n else 0
    A = [[M[i][j] for j in range(n)] + [rhs[i]] for i in range(n)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i][c] != zero:
                piv = i
                break
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [v / pv for v in A[c]]
        for i in range(n):
            if i != c and A[i][c] != zero:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]
