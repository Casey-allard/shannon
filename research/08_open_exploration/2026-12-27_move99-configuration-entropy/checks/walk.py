"""Rational margins for class-conditioned visits and the random row mask."""
from fractions import Fraction as Q
from itertools import combinations
from terminal import h, ln

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(x):
    return x**3-2*x**2-x+1


lo, hi = Q("0.55495813208"), Q("0.55495813210")
assert cubic(lo) > 0 > cubic(hi)
v = 1-lo
T = 7/(1+2*hi)
s = T-1
tau = 2/s
assert s > T*v*v
assert v+2*hi**2*tau < Q(".976574")
# t=9/25 in the interpolation. Eliminate both rational powers.
w = Q(".14798785")
assert v**59 < w**25
assert ((2+w)/s)**25 < Q(".945630")**34
assert 3*w < 2+w

# c=(1/u+2)/7 decreases with u. Binary entropy increases below half.
cmin, cmax = (1/hi+2)/7, (1/lo+2)/7
a = Q(".01")
assert 0 < cmin < cmax < 1 and a*cmax < Q(1, 2)
fee = (h(a*cmax, True)/cmin-h(a, False))/a-ln(T/2, False)
assert fee < Q(".10659")
assert ln(s/2, False)-fee > Q(".04082")
assert Q(".1145")-fee > Q(".00791")
assert 2*Q(".05585")-fee > Q(".00511")

# A reversible PSD redraw built by first sampling one of three product
# laws. Direct enumeration checks the interrupted-visit expansion.
prior = (Q(1, 5), Q(3, 10), Q(1, 2))
laws = ((Q(1), Q(0), Q(0)), (Q(1, 2), Q(1, 2), Q(0)),
        (Q(0), Q(1, 4), Q(3, 4)))
states = range(3)
mu = [sum(p*row[j] for p, row in zip(prior, laws)) for j in states]
K = [[sum(p*row[j]*row[l] for p, row in zip(prior, laws))/mu[j]
      for l in states] for j in states]
assert all(sum(row) == 1 for row in K)
assert all(mu[i]*K[i][j] == mu[j]*K[j][i] for i in states for j in states)


def step(z):
    return [sum(z[j]*K[j][i] for j in states) for i in states]


def visits(times, n, multiplier):
    law = [mu[0], 0, 0]
    for j in range(1, n+1):
        law = step(law)
        if j in times:
            law[1:] = [0, 0]
        law[0] *= multiplier
    return sum(law)


for n in range(1, 9):
    factor = Q(7, 3)
    total = 0
    for size in range(n+1):
        for visits_at in combinations(range(1, n+1), size):
            mass = visits(visits_at, n, 1)
            assert mass <= mu[0]*K[0][0]**size
            total += (factor-1)**size*mass
    assert total == visits((), n, factor)
    assert total <= mu[0]*(1+(factor-1)*K[0][0])**n
print("PASS: active walk interpolation, interrupted visits, class mask margins")
