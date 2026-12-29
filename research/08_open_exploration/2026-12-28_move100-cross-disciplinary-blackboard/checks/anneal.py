"""Local bounds and upper tensors for the balanced board entropy inequality.

All arithmetic is rational except correctly rounded Decimal ln/exp, each
bracketed by adjacent decimals. --data emits five arrays with axes 1,2,k,j,i,
where k is the third port outside the pair i,j among ports 3,4,5.
"""

import sys
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, isqrt, prod
from typing import NamedTuple

if not __debug__:
    raise RuntimeError("The annealing certificate requires Python assertions.")


class I(NamedTuple):
    lo: F
    hi: F

    def __add__(self, other):
        other = interval(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = interval(other)
        if self.lo >= 0 and other.lo >= 0:
            return I(self.lo * other.lo, self.hi * other.hi)
        v = [a * b for a in self for b in other]
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * I(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return interval(other) / self


def interval(x):
    return x if isinstance(x, I) else I(F(x), F(x))


@cache
def elementary(name, x):
    # Both functions are increasing. Division and the elementary function
    # are separately correctly rounded before expanding by one unit.
    with localcontext() as ctx:
        ctx.prec = 50
        lo = (Decimal(x.lo.numerator) / Decimal(x.lo.denominator)).next_minus()
        hi = (Decimal(x.hi.numerator) / Decimal(x.hi.denominator)).next_plus()
        return I(F(getattr(lo, name)().next_minus()), F(getattr(hi, name)().next_plus()))


@cache
def power(x, y):
    return elementary("exp", elementary("ln", interval(x)) * y)


def check_cone_constants(a, p):
    """Enclose the binary64 constants used by the cone tests in anneal.cpp."""
    assert (1 / a).lo > F("4.97258019")
    assert (1 / a).lo > 4 + F.from_float(.97258019)
    tables = [
        (1, (.301416609168, .483434706180, .215148684652)),
        (F(-2, 3), (2.22444606496, 1.62345946546, 2.78510049070)),
        (a - 1, (2.60670485435, 1.78723480997, 3.41250393738)),
    ]
    for exponent, literals in tables:
        for mass, literal in zip(p, literals):
            value = mass if exponent == 1 else power(mass, exponent)
            assert max(abs(x - F.from_float(literal)) for x in value) < F("1e-9")


def board_law():
    # cos(pi/7) is the unique root here. The cubic is increasing on [0.9,1].
    def cubic(x):
        return 8*x**3 - 4*x*x - 4*x + 1

    lo = F("0.90096886790241912623610231950744505116591916213185")
    hi = lo + F(1, 10**50)
    assert cubic(lo) < 0 < cubic(hi)
    c = I(lo, hi)
    T = 7*c / (1+c)
    a = 3 * elementary("ln", interval(7)) / elementary("ln", T) - F(14, 3)
    assert F(".20110") < a.lo < a.hi < F(".20111")
    cos2 = 2*c*c - 1
    cos4 = 2*cos2*cos2 - 1
    w = [interval(1), (1+cos2/c)*T/7, (1+cos4/c)*T/7, interval(0)]
    p = (1/T, 2*w[1]/T, 2*w[2]/T)
    assert min(v.lo for v in p) > F(".215")

    def weight(i):
        return w[min(i % 7, -i % 7)]

    forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]
    # Each four forms separate D. This gives the exact one-port marginals p.
    for x, y in product(range(-2, 3), range(-3, 4)):
        if 0 < abs(x)+abs(y) <= 3:
            assert sum((u*x+v*y) % 7 in range(2, 6) for u, v in forms) >= 2
    lam = {(x, y): weight(y)*weight(x+y)*weight(x-y) for x, y in product(range(7), repeat=2)}
    board = {}
    for z in product(range(3), repeat=5):
        mass = interval(0)
        for signs in product((-1, 1), repeat=5):
            x, y = (sum(s*t*u for s,t,u in zip(signs,z,h)) % 7 for h in zip(*forms))
            mass += lam[x, y]
        board[z] = mass / 32 * (7/T)*(7/T)*(7/T)
        if sum(map(bool, z)) == 1:
            assert board[z].hi == 0
    return a, p, board


PORTS = frozenset(range(5))
SUBSETS = [frozenset(s) for d in range(6) for s in combinations(range(5), d)]
ETA = F(".18")
EPS = F(".0001")


def interaction_bounds(p, board):
    """Squared Frobenius norms via inclusion-exclusion of marginal squares."""
    mu = {z: b * prod(p[t] for t in z) for z, b in board.items()}
    marginal_square = {}
    norms = {}
    for S in SUBSETS:
        marginal = {}
        for z, mass in mu.items():
            key = tuple(z[i] for i in sorted(S))
            marginal[key] = marginal.get(key, 0) + mass
        marginal_square[S] = sum(m*m / prod(p[t] for t in key) for key, m in marginal.items())
        square = sum((-1)**len(S-T) * marginal_square[T] for T in SUBSETS if T <= S)
        assert square.hi >= 0
        norms[S] = F(1 + isqrt(int(square.hi * 10**24)), 10**12)
    return norms


def near_constants(c, pair, norms):
    charges = [F(0)]*5
    for S in SUBSETS:
        if len(S) < 2:
            continue
        choices = [ij for ij in combinations(S, 2) if S & pair <= set(ij)]
        for ij in choices:
            for i in ij:
                charges[i] += norms[S] * ETA**(len(S)-2) / (2*len(choices))
    assert ETA**2 * (1/F(".215") - 1) < F(".345")**2
    # r^2 <= 1/min p - 1, hence sqrt(1+r^2) >= 1 + .31 r^2.
    assert (F(100, 31)-1)**2 > 1/F(".215")
    for i in PORTS:
        q = 1/c[i]
        if q.lo >= 2:
            cost = F(".31")
        else:
            assert q.hi <= 2
            bound = 1/F(".215") if i in pair else F("1.345")
            cost = (q.lo-1)/(2*bound)
        assert charges[i] < cost, (i, float(charges[i]), float(cost))
    return charges


def near_delta(c, pair, A):
    charges = [F(0)]*5
    assert sum(v.hi for v in c) * EPS < F(".001")
    for S in SUBSETS:
        if len(S) < 2:
            continue
        s = sum(c[i] for i in S)
        assert s.lo >= 1
        coeff = sum(b.hi for z,b in A.items() if frozenset(i for i in PORTS if z[i]) == S)
        factor = coeff * power(EPS, s-1).hi
        for i in S & pair:
            charges[i] += factor
        if S - pair:
            fraction = (1-sum(c[i] for i in S & pair)) / sum(c[i] for i in S-pair)
            for i in S-pair:
                charges[i] += factor * fraction.hi
    assert max(charges) < F(".999")
    return charges


def main(data):
    a, p, board = board_law()
    check_cone_constants(a, p)
    norms = interaction_bounds(p, board)
    numbers = []
    for i, j, ci in [(2,3,".5"), (2,4,".5"), (3,4,".5"), (2,3,".4"), (2,4,".4")]:
        k = 9-i-j
        pair = {i,j}
        c = [interval(F(2,3))]*2 + [1-a]*3
        c[i], c[j] = interval(ci), 1-interval(ci)
        A = {z: b * prod(power(p[t], 1-u) for t,u in zip(z,c)) for z,b in board.items()}
        # Exact origin by 5-sum(c)=rho and T^rho=(7/T)^3.
        assert A[(0,)*5].lo <= 1 <= A[(0,)*5].hi
        A[(0,)*5] = interval(1)
        pc = near_constants(c, pair, norms)
        dc = near_delta(c, pair, A)
        if not data:
            print("pair", i+1, j+1, "c_i", ci)
            for name, costs in [("p", pc), ("delta", dc)]:
                print(name, *(ceil(x * 10**5) for x in costs), "in units of 1e-5 (upper)")
        for key in product(range(3), repeat=5):
            z = [0]*5
            for axis,t in zip((0,1,k,j,i), key):
                z[axis] = t
            numbers.append(ceil(A[tuple(z)].hi * 10**12))
    if data:
        print(*numbers)


if __name__ == "__main__":
    main(sys.argv[1:] == ["--data"])
