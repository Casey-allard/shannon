"""Exact rational intervals and transparent numeric coercions.

An Interval [lo, hi] has Fraction endpoints.  All arithmetic is exact and
outward-rounded (interval arithmetic over Q), so a claim certified with an
Interval is a rigorous rational proof.  Python floats are converted to a
one-ulp outward enclosure and are therefore *not* exact certificates: the
caller can see provenance via `provenance(x)`.
"""
from __future__ import annotations

import math
from fractions import Fraction


def to_fraction(x) -> Fraction:
    """Exact Fraction conversion for int/Fraction/str; floats use binary value."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        if not math.isfinite(x):
            raise ValueError("non-finite float")
        return Fraction.from_float(x)
    raise TypeError(f"cannot convert {type(x).__name__} to Fraction")


class Interval:
    """Closed rational interval with exact outward-rounded arithmetic."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = to_fraction(lo)
        if hi is None:
            hi = lo
        hi = to_fraction(hi)
        if lo > hi:
            raise ValueError(f"empty interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    # --- constructors -------------------------------------------------
    @staticmethod
    def point(x) -> "Interval":
        return Interval(x, x)

    @staticmethod
    def from_float(x: float) -> "Interval":
        """Outward one-ulp enclosure of the exact binary64 value of x."""
        if not math.isfinite(x):
            raise ValueError("non-finite float")
        lo = math.nextafter(x, -math.inf)
        hi = math.nextafter(x, math.inf)
        return Interval(Fraction.from_float(lo), Fraction.from_float(hi))

    @staticmethod
    def from_any(x) -> "Interval":
        """Coerce int/Fraction/Interval/float/str to an Interval."""
        if isinstance(x, Interval):
            return x
        if isinstance(x, float):
            return Interval.from_float(x)
        return Interval.point(to_fraction(x))

    # --- basic properties ---------------------------------------------
    @property
    def width(self) -> Fraction:
        return self.hi - self.lo

    @property
    def midpoint(self) -> Fraction:
        return (self.lo + self.hi) / 2

    @property
    def is_point(self) -> bool:
        return self.lo == self.hi

    def __repr__(self) -> str:
        if self.is_point:
            return f"Interval({self.lo})"
        return f"Interval({self.lo}, {self.hi})"

    def __eq__(self, other):
        if isinstance(other, Interval):
            return self.lo == other.lo and self.hi == other.hi
        return NotImplemented

    def __hash__(self):
        return hash((self.lo, self.hi))

    # --- arithmetic -----------------------------------------------------
    def __neg__(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def __add__(self, other) -> "Interval":
        o = Interval.from_any(other)
        return Interval(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __sub__(self, other) -> "Interval":
        o = Interval.from_any(other)
        return Interval(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, other) -> "Interval":
        return Interval.from_any(other) - self

    def __mul__(self, other) -> "Interval":
        o = Interval.from_any(other)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Interval(min(prods), max(prods))

    __rmul__ = __mul__

    def __truediv__(self, other) -> "Interval":
        o = Interval.from_any(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval denominator contains 0")
        return self * Interval(1 / o.hi, 1 / o.lo)

    def __rtruediv__(self, other) -> "Interval":
        return Interval.from_any(other) / self

    def __pow__(self, exponent: int) -> "Interval":
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError("only nonnegative integer powers")
        if exponent == 0:
            return Interval(1)
        if exponent % 2 == 0 and self.lo < 0 < self.hi:
            return Interval(0, max(self.lo ** exponent, self.hi ** exponent))
        a = self.lo ** exponent
        b = self.hi ** exponent
        return Interval(min(a, b), max(a, b))

    def sqrt(self, bits: int = 200) -> "Interval":
        """Outward rational enclosure of sqrt for nonnegative interval."""
        if self.lo < 0:
            raise ValueError("sqrt of interval with negative part")
        scale = 1 << bits

        def isqrt_frac(x: Fraction) -> int:
            # floor(sqrt(x) * 2^bits)
            return math.isqrt(int(x * scale * scale))

        lo_i = isqrt_frac(self.lo)
        hi_i = isqrt_frac(self.hi) + 1
        return Interval(Fraction(lo_i, scale), Fraction(hi_i, scale))

    # --- rigorous comparison predicates: True / False / None -----------
    def le(self, other):
        o = Interval.from_any(other)
        if self.hi <= o.lo:
            return True
        if self.lo > o.hi:
            return False
        return None

    def lt(self, other):
        o = Interval.from_any(other)
        if self.hi < o.lo:
            return True
        if self.lo >= o.hi:
            return False
        return None

    def ge(self, other):
        return Interval.from_any(other).le(self)

    def gt(self, other):
        return Interval.from_any(other).lt(self)

    def eq(self, other):
        o = Interval.from_any(other)
        if self.is_point and o.is_point:
            return self.lo == o.lo
        if self.hi < o.lo or o.hi < self.lo:
            return False
        return None  # overlapping but not certified identical

    def contains(self, x) -> bool:
        o = Interval.from_any(x)
        return self.lo <= o.lo and o.hi <= self.hi

    def disjoint(self, other) -> bool:
        o = Interval.from_any(other)
        return self.hi < o.lo or o.hi < self.lo

    def to_json(self) -> dict:
        return {"lo": str(self.lo), "hi": str(self.hi)}


def provenance(x) -> str:
    """Classify how a returned value may be used in a rigorous verdict."""
    if isinstance(x, Interval):
        return "exact_interval"
    if isinstance(x, (Fraction, int)):
        return "exact_rational"
    if isinstance(x, float):
        return "approximate_float"
    # number-field elements from fields.py expose a `_field` tag
    if getattr(x, "_field", None):
        return "exact_algebraic_" + str(x._field)
    return "unknown"


def as_interval(x, bits: int = 160) -> Interval:
    """Enclose any supported scalar in a rational Interval (for mixed arithmetic)."""
    if isinstance(x, Interval):
        return x
    if isinstance(x, (Fraction, int)):
        return Interval.point(x)
    if isinstance(x, float):
        return Interval.from_float(x)
    if hasattr(x, "interval_enclosure"):
        return x.interval_enclosure(bits)
    raise TypeError(f"cannot enclose {type(x).__name__}")


# --- mixed-type exact helpers ----------------------------------------------
def _is_exact(a) -> bool:
    return not isinstance(a, (Interval, float))


def num_add(a, b):
    if isinstance(a, (Interval, float)) or isinstance(b, (Interval, float)):
        return as_interval(a) + as_interval(b)
    return a + b


def num_sub(a, b):
    if isinstance(a, (Interval, float)) or isinstance(b, (Interval, float)):
        return as_interval(a) - as_interval(b)
    return a - b


def num_mul(a, b):
    if isinstance(a, (Interval, float)) or isinstance(b, (Interval, float)):
        return as_interval(a) * as_interval(b)
    return a * b


def num_div(a, b):
    if isinstance(a, (Interval, float)) or isinstance(b, (Interval, float)):
        return as_interval(a) / as_interval(b)
    return a / b


def _cmp(a, b, op: str):
    """Rigorous comparison: True/False or None (interval-inconclusive)."""
    if isinstance(a, (Interval, float)) or isinstance(b, (Interval, float)):
        ia, ib = as_interval(a), as_interval(b)
        return getattr(ia, op)(ib)
    # exact scalars: Fraction/int and/or number-field elements
    try:
        if op == "le":
            return bool(a <= b)
        if op == "lt":
            return bool(a < b)
        if op == "ge":
            return bool(a >= b)
        if op == "gt":
            return bool(a > b)
        if op == "eq":
            return bool(a == b)
    except TypeError:
        ia, ib = as_interval(a), as_interval(b)
        return getattr(ia, op)(ib)
    raise ValueError(op)


def num_le(a, b):
    return _cmp(a, b, "le")


def num_lt(a, b):
    return _cmp(a, b, "lt")


def num_ge(a, b):
    return _cmp(a, b, "ge")


def num_gt(a, b):
    return _cmp(a, b, "gt")


def num_eq(a, b):
    return _cmp(a, b, "eq")


# ---------------------------------------------------------------------------
# Rational roots / rational powers (for rates, G_p, floor(theta^d))
# ---------------------------------------------------------------------------

def _int_nth_root_floor(a: int, n: int) -> int:
    """floor(a^(1/n)) for integers a>=0, n>=1, exact integer arithmetic."""
    if a < 2 or n == 1:
        return a
    # Newton iteration with integer division
    x = 1 << ((a.bit_length() + n - 1) // n)
    while True:
        y = ((n - 1) * x + a // (x ** (n - 1))) // n
        if y >= x:
            break
        x = y
    while (x + 1) ** n <= a:
        x += 1
    while x ** n > a:
        x -= 1
    return x


def nth_root_fraction(x, n: int, bits: int = 80) -> Interval:
    """Rigorous rational bracket of x^(1/n) for Fraction x>=0, integer n>=1."""
    x = to_fraction(x)
    if x < 0:
        raise ValueError("negative radicand")
    if n < 1:
        raise ValueError("n>=1")
    if x == 0:
        return Interval(0)
    num, den = x.numerator, x.denominator
    scale = 1 << (n * bits)
    # lower: L^n * den <= num * 2^(n bits)
    A = (num * scale) // den
    # upper: U^n * den >= num * 2^(n bits)
    B = (num * scale + den - 1) // den
    L = _int_nth_root_floor(A, n)
    U = _int_nth_root_floor(B - 1, n) + 1 if B > 0 else 0
    lo = Fraction(L, 1 << bits)
    hi = Fraction(U, 1 << bits)
    # sanity check the definition
    assert lo ** n <= x <= hi ** n or (lo == 0 and x == 0), (x, n, lo, hi)
    return Interval(lo, hi)


def rational_power_fraction(x, p, bits: int = 80) -> Interval:
    """Rigorous bracket of x^p for Fraction x>=0 and rational p>=0."""
    x = to_fraction(x)
    p = to_fraction(p)
    if p < 0:
        raise ValueError("negative exponent not supported here")
    if isinstance(p, Fraction):
        a, b = p.numerator, p.denominator
    else:  # pragma: no cover
        a, b = p, 1
    if a == 0:
        return Interval(1)
    if x == 0:
        return Interval(0)
    xa = x ** a
    return nth_root_fraction(xa, b, bits)


def _interval_pow_rational(self, p, bits: int = 80) -> Interval:
    """x^p for a nonnegative Interval x and rational p>=0."""
    p = to_fraction(p)
    if p < 0:
        raise ValueError("negative exponent")
    if self.lo < 0:
        raise ValueError("interval has negative part")
    if p == 0:
        return Interval(1)
    return Interval(rational_power_fraction(self.lo, p, bits).lo,
                    rational_power_fraction(self.hi, p, bits).hi)


Interval.pow_rational = _interval_pow_rational
