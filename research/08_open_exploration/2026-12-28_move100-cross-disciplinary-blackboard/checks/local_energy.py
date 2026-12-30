"""Numerical checks of exact written identities and a finite path witness."""
from collections import Counter
from itertools import product
from math import cos, pi, sin, log, isclose, prod, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def close(a, b):
    assert isclose(a, b, rel_tol=1e-9, abs_tol=1e-10), (a, b)


def check(q, groups, tight=False):
    n = len(groups[0][0])
    u = 1/(2*cos(pi/q))
    t = q/(1+2*u)
    counts = Counter(x for g in groups for x in g)
    w = Counter()
    for x, y in product(counts, repeat=2):
        diff = [min((a-b) % q, (b-a) % q) for a, b in zip(x, y)]
        w[tuple(1. if d == 0 else u if d == 1 else 0. for d in diff)] += counts[x]*counts[y]
    for g in groups:
        assert all(any(1 < (a-b) % q < q-1 for a, b in zip(x, y))
                   for i, x in enumerate(g) for y in g[:i])
    e = sum(c*prod(v) for v, c in w.items())
    b = log(sum(sqrt(len(g)) for g in groups)**2/e)
    r = [sum(c*prod(v[:i]+v[i+1:]) for v, c in w.items())/(t*e) for i in range(n)]
    m = sum(c*prod(v)*v.count(u) for v, c in w.items())/e
    extra = sum(c*u**v.count(u) for v, c in w.items() if v.count(0) == 1)
    close(t*sum(r), n + (1/u-1)*m + extra/e)
    def ent(x):
        return -x*log(x) if x > 1e-12 else 0
    cost = b + sum(ent(x)+ent(1-x)+(1-x)*log(t-1) for x in r)
    gap = n*log(t)-log(max(map(len, groups)))
    assert cost >= gap-1e-9
    if tight:
        close(b, gap)
        close(cost, gap)
    print(q, n, len(groups), "gap, cost", round(gap, 8), round(cost, 8))


check(5, [[(a, 2*a % 5, (c+a*a) % 5, 2*c % 5)
           for a, c in product(range(5), repeat=2)]], True)
board = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
         (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
check(7, [board])
check(7, [[((x+i) % 7, (y+j) % 7) for x, y in board]
          for i, j in product(range(7), repeat=2)], True)
check(7, [board[:3], [(0, 0), (2, 1)], [(0, 1)]])

# Project the full ternary contact set and verify the embedded path.
lifts = Counter(((y+z) % 7, (x-y+z) % 7, sum(bool(a) for a in (x, y, z)))
                for x, y, z in product((-1, 0, 1), repeat=3))
assert {(i, j, h): c for (i, j, h), c in lifts.items() if i == j} == {
    (0, 0, 0): 1, (1, 1, 1): 1, (6, 6, 1): 1}
u = 1/(2*cos(pi/7))
for j in range(1, 7):
    close(sin(j*pi/7), u*(sin((j-1)*pi/7)+sin((j+1)*pi/7)))
# One copy of each path edge. Both sides have 30 words of length 5.
sides = []
for counts in ({1: 1, 3: 2, 5: 2}, {2: 2, 4: 2, 6: 1}):
    sides.append([x for x in product(counts, repeat=5) if Counter(x) == counts])
for a, side in enumerate(sides):
    assert len(side) == 30
    for x in side:
        assert sum(all(abs(i-j) == 1 for i, j in zip(x, y))
                   for y in sides[1-a]) == 4
print("Embedded path and both directions of the 30 by 30 trade passed")

# Gemini's two reflected alphabets in the quotient.
P = [(2, 1), (-2, -1), (1, -2), (-1, 2)]
Q = [(x, -y) for x, y in P]
closed = {(i, j) for i, j, h in lifts}
def edge(x, y):
    return tuple((a-b) % 7 for a, b in zip(x, y)) in closed


for a, b in ((P, Q), (Q, P)):
    assert not set(a).intersection(b)
    assert not any(edge(x, y) for x in a for y in a if x != y)
    assert sorted(sum(edge(x, y) for y in b) for x in a) == [2, 2, 3, 3]

# Rational margins used in EDGE_TAIL. T=7/(1+2u).
from fractions import Fraction as F
lo, hi = F(3317, 1000), F(3318, 1000)
assert F(1, 10)*(F(1, 3)-1/lo) > F(7, 1000)*(F(4, 5)/lo+F(1, 5))
assert F(2, 5)*(hi-1) < 1
assert 9/(9+(7-lo)/2) > F(82, 100)
assert F(993, 1000)**100 < F(82, 100)**3
print("Reflection degrees and tail margins passed")

# Elementary trigonometric bounds used by the cosine segment proof.
# u=(7/T-1)/2, z=2*cos(3*pi/7)=1/u^3-3/u (triple angle).
u_lo, u_hi = (7/hi-1)/2, (7/lo-1)/2
assert hi**2*(1+2*u_hi**2)/7-1 < F(8, 5)
assert 1-2*u_hi**2 > 0  # upper bound on 1/(2c^2)
# z is decreasing on this u interval.
z_hi, z_lo = (1/v**3-3/v for v in (u_lo, u_hi))
assert z_lo/(7/lo+F(6, 10000)) > F(1, 5)
assert z_hi/(7/hi) < F(22, 100)
assert 1-u_hi*z_hi > F(74, 100)
assert F(2, 7)*(F(9, 10)+lo*u_lo/10)*(1-u_hi) > F(137, 1000)
print("Cosine segment margins passed")
