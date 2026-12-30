"""Exact endpoint arithmetic and rational log enclosures. No numerical solver."""
from fractions import Fraction as F
from itertools import product

# Elements of Z[u] in ascending order, u^3 = 2u^2+u-1.
one, u = (1, 0, 0), (0, 1, 0)


def add(xs):
    return tuple(map(sum, zip(*xs)))


def mul(a, b):
    z = [0]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    for i in (4, 3):
        z[i-3] -= z[i]
        z[i-2] += z[i]
        z[i-1] += 2*z[i]
    return tuple(z[:3])


def scale(c, a):
    return tuple(c*x for x in a)


lo = F('0.55495813208737')
hi = lo + F('0.00000000000001')


def cubic(x):
    return x**3-2*x*x-x+1


assert cubic(lo) > 0 > cubic(hi)


def bounds(a):
    pairs = [sorted([x*lo**i, x*hi**i]) for i, x in enumerate(a)]
    return tuple(map(sum, zip(*pairs)))


def log_bounds(x):
    # All log arguments are at least one. Bound the tail geometrically.
    assert x >= 1
    z = (x-1)/(x+1)
    k = 18
    low = 2*sum(z**i/i for i in range(1, 2*k, 2))
    return low, low+2*z**(2*k+1)/((2*k+1)*(1-z*z))


def distance(x, y):
    d = [min(abs(i-j), 7-abs(i-j)) for i, j in zip(x, y)]
    return sum(d) if max(d) <= 1 else 3


w, a = {}, {}
for i, j, q, b in [
    (0, 0, (25, -56, 20), 40730), (0, 3, (-23, 53, -19), 463934),
    (0, 5, (5, -9, 3), 924139), (1, 2, (8, -17, 6), 281762),
    (2, 2, (-9, 22, -8), 722146), (3, 3, (25, -56, 20), 28085)
]:
    for _ in range(4):
        w[i, j], a[i, j] = q, b
        i, j = j, 6-i

assert len(w) == 21 and all(bounds(v)[0] > 0 for v in w.values())
mass = add(w.values())
assert mul(mass, mul((1, 2, 0), (1, 2, 0))) == scale(49, one)
for x in product(range(7), repeat=2):
    assert add(mul(v, (one, u, mul(u, u))[distance(x, y)])
               for y, v in w.items() if distance(x, y) < 3) == one
slope = add(mul(mul(w[x], w[y]), (one, scale(2, u))[distance(x, y)-1])
            for x in w for y in w if distance(x, y) in (1, 2))
assert slope == (24740, -55572, 19832)
# -2 T M'(u), where M(t)=1+2(2-t)/(1+t-t^2).
prod = (-476, 1092, -392)
assert mul(mul(prod, (1, 2, 0)), mul((1, 1, -1), (1, 1, -1))) == (84, -112, 28)
assert bounds(slope)[1] < F('7.697') < F('9.286') < bounds(prod)[0]
upper = 0
for x in w:
    high = bounds(w[x])[1]
    row = sum(a[y] for y in w if distance(x, y) < 3)
    upper += high*log_bounds(high*row/a[x])[1]
upper /= bounds(mass)[0]
lower = lo*bounds(prod)[0]*log_bounds(1/hi)[0]/bounds(mass)[1]
assert upper < F('0.272') < F('0.275') < lower

# Four cliques and a pair of seven-cycles meeting at 33.
cliques = [{(0, 0), (1, 0)}, {(0, 6), (0, 5)}, {(6, 6), (5, 6)}, {(6, 0), (6, 1)}]
assert all(distance(*c) < 3 for c in cliques)
cycle = [(3, 3), (2, 2), (1, 2), (0, 3), (6, 3), (5, 4), (4, 4)]
other = [(j, 6-i) for i, j in cycle]
for c in (cycle, other):
    assert all(distance(c[i], c[(i+1) % 7]) < 3 for i in range(7))
assert set.union(*cliques, set(cycle), set(other)) == set(w)
print("All 49 rows exact. Two-site displacement <", float(upper),
      "versus lower bound", float(lower))
