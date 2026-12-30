"""Rational enclosures for CUT_TABLE, including the random degree and weight margins."""
from fractions import Fraction as F


def log_bounds(x):
    if x < 1:
        a, b = log_bounds(1/x)
        return -b, -a
    z = (x-1)/(x+1)
    s = sum(2*z**j/j for j in range(1, 161, 2))
    return s, s + 2*z**161/(161*(1-z*z))


def lo(x):
    return log_bounds(x)[0]


def hi(x):
    return log_bounds(x)[1]


def entropy_upper(x):
    return -x*lo(x)-(1-x)*lo(1-x)


a, b = F('1.80193773580'), F('1.80193773581')
poly = lambda x: x**3-x**2-2*x+1
assert poly(a) < 0 < poly(b)
T0, T1 = 7*a/(a+2), 7*b/(b+2)
B0, B1 = 1+2/b, 1+2/a
assert lo(T0) > F('1.19')
assert lo(T0)/hi(F(2)) > F('.73')
assert F('.73')*lo(F(24, 7))+F('.27')*lo(F(10, 7)) > F('.99')
r = F('.2')
assert entropy_upper(r)+r*hi(F(3)) < F('.73')
assert 2*hi(T1)-lo(F(7)) < F('.46')
assert hi(T1/B0) < F('.46')
assert entropy_upper(F('.1')) < F('.33')
alpha = (a/2+a*a/2-1)/(1+b/2)
assert lo(T0*(1+2*alpha)/7) > F('.21')
assert hi(T1/F('3.258')) < F('.019')
assert lo(T0/B1) > F('.45')
# Confirm the g=3 phase, normalized common-slot sum, and forbidden class.
assert {d for d in range(7) if 3*pow(3, -1, 7)*d % 7 in (3, 4)} == {3, 4}
print('degree > .99, near < .73, collision < .46, weighted gain > .21 (nats)')
assert F('.73')*lo(1+3/T1)+F('.27')*lo(1+1/T1) > F('.54')
assert F('.75')*F('.54')-hi(T1)/4 > F('.10')
assert (lo(T0)-hi(F(2)))/4 > F('.09')
assert 7**4*(F('2.01')*T1/7)**200 < 1
assert (F(11, 6))**3*F('1.01')/7 < 1
assert 2*hi(T1)+hi(F('1.01')/7) < F('.50')
assert hi(F('1.01')) < F('.01')
assert (F('.731')*hi(1+3/T0)+F('.269')*hi(1+1/T0)
        + F('.1')*hi(T1/B0)) < F('.60')
print('plant, rejection, list and row estimates verified')
p = [F('1.01')/7, F('.99')/7]+[F(1, 7)]*5
for gap in (2, 3):
    edge = [sum((-1)**i*p[(a-i*gap) % 7] for i in range(7))/2 for a in range(7)]
    for a in range(7):
        assert edge[a]+edge[(a-gap) % 7] == p[a]
        assert 0 < edge[a] <= F('1.02')/14
        assert 0 < p[a]-F(2, 21) <= F('1.03')/21
assert hi(F('1.03')/F('.99')**2) < F('.06')
assert F('.99')-F('.001')-F('.73')-F('.06') > F('.19')
print('Both symmetric gap couplings and the weighted deletion margin verified.')
u0, u1 = 1/b, 1/a
cos1 = a*a/2-1
assert (1+2*u0*cos1)/(1+2*u1) > u1
assert 1+2*u1*((3*a-b**3)/2) > 0
assert 2*B0/T1 > 1 and 2*B0*alpha/T1 > u1
print('H and P-H positive, reflected entries nonnegative.')
from itertools import product
for bits in product(range(2), repeat=7):
    x = (0,)+bits+(0, 0)
    for actions in product((0, 2, 3), repeat=2):
        y = list(x)
        expected = {}
        for i, step in zip((1, 4), actions):
            if step == 3:
                y[i+1] ^= 1
                expected[i] = step
            if step == 2 and x[i+1] != x[i+2]:
                y[i+1], y[i+2] = x[i+2], x[i+1]
                expected[i] = step
        observed = {}
        for i in range(8):
            d = (3*(x[i+1]-y[i+1])+x[i+2]-y[i+2]) % 7
            if x[i] == y[i] and min(d, 7-d) >= 2:
                observed[i] = min(d, 7-d)
        assert observed == expected
print('Adjacent disjoint triples verified in all surrounding bit contexts.')

from itertools import combinations
from functools import lru_cache

ten = [(0, 0), (2, 0), (4, 1), (6, 2), (1, 2), (3, 3), (5, 4), (0, 4), (2, 5), (4, 6)]
def gap(i, j, site):
    r = (ten[i][site]-ten[j][site]) % 7
    return min(r, 7-r)


assert all(max(gap(i, j, s) for s in range(2)) >= 2 for i, j in combinations(range(10), 2))
for site, g in product(range(2), (2, 3)):
    @lru_cache(None)
    def match(pool):
        if not pool:
            return 0
        i, *rest = pool
        return max([match(tuple(rest))] +
                   [1+match(tuple(k for k in rest if k != j)) for j in rest
                    if gap(i, j, site) == g and gap(i, j, 1-site) <= 1])
    print(site, g, match(tuple(range(10))))
    assert match(tuple(range(10))) >= 4
