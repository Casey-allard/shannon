"""Deterministic support extraction for C7 using exact real cyclotomic arithmetic.

extract({(letter,...): positive_integer_weight, ...}, shift=4) returns a code
and its guarantee. Each field element is represented in the basis 1,x,x^2
with x=2 cos(2 pi/7), x^3+x^2-2x-1=0. No rounding is used for decisions.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from typing import NamedTuple


class Real7(NamedTuple):
    a: int
    b: int = 0
    c: int = 0

    def __add__(self, y):
        if isinstance(y, int):
            y = Real7(y)
        return Real7(self.a+y.a, self.b+y.b, self.c+y.c)

    __radd__ = __add__

    def __neg__(self):
        return Real7(-self.a, -self.b, -self.c)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        a, b, c = self
        if isinstance(y, int):
            return Real7(a*y, b*y, c*y)
        d, e, f = y
        z3, z4 = b*f+c*e, c*f
        return Real7(a*d+z3-z4, a*e+b*d+2*z3-z4, a*f+b*e+c*d-z3+3*z4)

    __rmul__ = __mul__

    def sign(self):
        a, b, c = self
        if not (b or c):
            return (a > 0)-(a < 0)
        # Irreducible cubic (no rational root), strictly increasing on [1,2].
        # A nonzero quadratic cannot vanish there at x, so bisection terminates.
        lo, hi = Fraction(1), Fraction(2)
        while True:
            if a+min(b*lo,b*hi)+min(c*lo*lo,c*hi*hi) > 0:
                return 1
            if a+max(b*lo,b*hi)+max(c*lo*lo,c*hi*hi) < 0:
                return -1
            mid = (lo+hi)/2
            if mid**3+mid**2-2*mid-1 < 0:
                lo = mid
            else:
                hi = mid


@lru_cache(maxsize=7)
def mode(k):
    """Twice cosine at frequency 3."""
    x = Real7(0,1)
    return (Real7(2), x, x*x-2, x*x*x-3*x)[min(3*k % 7, -3*k % 7)]


def confusable(x,y):
    return all((a-b)%7 in (0,1,6) for a,b in zip(x,y))


def extract(weights, shift=4):
    if type(shift) is not int or shift < 3:
        raise ValueError("shift must be an integer at least three")
    if not weights:
        raise ValueError("empty support")
    n = len(next(iter(weights)))
    if not n or any(len(x)!=n or any(type(a) is not int or a not in range(7) for a in x)
                    or type(w) is not int or w<=0 for x,w in weights.items()):
        raise ValueError("expected equal-length C7 words with positive integer weights")
    points = sorted(weights)
    w = {x:Real7(weights[x]) for x in points}
    edges = [(x,y) for x,y in combinations(points,2) if confusable(x,y)]
    rotations = []

    def totals(prefix, values):
        # The mean product of two still-random factors is shift^2+mode(x-y).
        # Common normalization cancels in the mass squared to energy ratio.
        mass2 = energy = Real7(0)
        for i,x in enumerate(points):
            for y in points[i:]:
                pair = values[x]*values[y]*(1 if x==y else 2)
                for j in range(prefix,n):
                    pair *= shift**2+mode((x[j]-y[j])%7)
                mass2 += pair
                if confusable(x,y):
                    energy += pair
        return mass2, energy

    initial_mass, initial_energy = totals(0,w)
    # Choose a rotation preserving the original guarantee at every step.
    for j in range(n):
        best = None
        for r in range(7):
            trial = {x:w[x]*(shift+mode((x[j]+r)%7)) for x in points}
            m,e = totals(j+1,trial)
            if best is None or (m*best[1]-best[0]*e).sign() > 0:
                best = m,e,r,trial
        m,e,r,w = best
        if (m*initial_energy-initial_mass*e).sign() < 0:
            raise ArithmeticError("conditional ratio decreased below guarantee")
        rotations.append(r)

    # For adjacent words the energy is affine in the split at fixed total.
    for x,y in edges:
        if x not in w or y not in w:
            continue
        diff = sum((confusable(x,z)-confusable(y,z))*v for z,v in w.items())
        keep,drop = (x,y) if diff.sign() <= 0 else (y,x)
        w[keep] += w.pop(drop)
    if any(confusable(x,y) for x,y in combinations(w,2)):
        raise ArithmeticError("conflict in output")
    if (len(w)*initial_energy-initial_mass).sign() < 0:
        raise ArithmeticError("size guarantee violated")
    return {"code": sorted(w), "rotations": rotations,
            "numerator": initial_mass, "denominator": initial_energy}
