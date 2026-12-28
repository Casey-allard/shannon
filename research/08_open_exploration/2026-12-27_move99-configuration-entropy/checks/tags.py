"""Rational margins and small enumerations for tagged groups and rare reports."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import log

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(t):
    return t**3-2*t**2-t+1


lo, hi = Q(".55495813208"), Q(".55495813210")
assert cubic(lo) > 0 > cubic(hi)
pmin, p = (1+2*lo)/7, (1+2*hi)/7
s = 1/p-1
d = (3+2*hi)/7
assert ((3+2*lo)/7)**2 > p
assert Q(".12834") > Q(".56")*(Q(".783")-lo)
assert (1/pmin-1)*hi**2/((1/pmin-1)*hi**2+(1-hi)**2) < Q(".783")
assert (2-lo**2)*hi < 1 and 2*hi < 1+lo*(1-hi)
assert 3*hi < 2 and (2-lo**2)/(1-p) < 3 and 7/(3+2*lo) < 3
assert (d*Q(21, 20))**20*40 < Q(".8")**20
assert 14*p**18 < 1 and 14*p**16*Q(".8")**40 < 1
assert 100*s*Q(".4")**4 > 5
theta = 2*lo*(1-hi)/(1+2*hi)
assert Q(".4") < 1/(3-lo)
assert (1-theta*(1-1/(3-hi)))**99 < Q(".4")**2
assert Q(".8")**100 < Q(".4")**2


# Check positive splitting and output ratios without the heptagon cubic.
# Collapse the two endpoint signs and the low/high reflected pairs.
u = Q(5, 9)
v = 1-u
pi = [Q(1, 7)]+[Q(2, 7)]*3
delta = [pi[0], pi[1], -(1+u)*v*pi[2], u*v*pi[3]]
eta = [a-b for a, b in zip(pi, delta)]
rho = [pi[0], pi[1], Q(0), u*pi[3]]
p = sum(delta)
w = [1, u, 0, 0]


def prod(xs):
    z = Q(1)
    for x in xs:
        z *= x
    return z


m = 4
table = defaultdict(Q)
for x in product(range(4), repeat=m):
    mass = prod(pi[i] for i in x)-prod(delta[i] for i in x)
    parts = [eta[x[j]]*prod(rho[i] for k, i in enumerate(x) if k != j)
             for j in range(m)]
    rest = mass-sum(parts)
    assert rest >= 0 and (rest == 0) == (sum(i >= 2 for i in x) <= 1)
    for y in product((0, 1), repeat=m):
        prob = prod(w[i] if bit else 1-w[i] for i, bit in zip(x, y))
        for j in range(m):
            table[y, j] += prob*(parts[j]+rest/m)
for y in product((0, 1), repeat=m):
    h = m-sum(y)
    for j in range(m):
        if not h:
            assert table[y, j] == 0
            continue
        a = Q(1)/(3-u)
        ratio = Q(1, m)+((1-y[j])-Q(h, m))*a**(h-1)
        assert table[y, j] == ratio*p**(m-h)*(1-p)**h


# Independent finite check of the change of channel and redraw score.
prior = [Q(1, 3), Q(2, 3)]
channels = [[Q(1, 2), Q(1, 2)], [Q(1, 5), Q(4, 5)]]
tags = [[Q(3, 4), Q(1, 4)], [Q(1, 4), Q(3, 4)]]
t = Q(1, 8)
score = [[Q(3), Q(-2)], [Q(-1), Q(4)]]
gain = redraw = cost = 0
for x, px in enumerate(prior):
    c = channels[x]
    for y in range(2):
        ratio = 1+t*((y == 0)-c[0])
        cost += float(px*c[y]*ratio)*log(ratio)
        for j in range(2):
            gain += px*c[y]*tags[x][j]*(ratio-1)*score[j][y]
            redraw += t*px*c[0]*tags[x][j]*c[y]*(score[j][0]-score[j][y])
assert gain == redraw
assert 0 < cost < t*t*sum(px*c[0] for px, c in zip(prior, channels))
print("PASS tagged groups: positive split, posterior, exponential rates, redraw change")

# Enumerate the old singleton and every fresh output directly from the
# signed input law. Conditioning on the old singleton, the old position
# must be uniform among the new silences.
pairs = defaultdict(Q)
for x in product(range(4), repeat=m):
    mass = prod(pi[i] for i in x)-prod(delta[i] for i in x)
    if not mass:
        continue
    for j in range(m):
        weight = mass*prod(1-w[i] if k == j else w[i] for k, i in enumerate(x))
        if not weight:
            continue
        for y in product((0, 1), repeat=m):
            pairs[j, y] += weight*prod(w[i] if bit else 1-w[i] for i, bit in zip(x, y))
theta = 2*u*v/(1+2*u)
for y in product((0, 1), repeat=m):
    h = m-sum(y)
    for j in range(m):
        expected = (0 if y[j] else
                    (1-p)*p**(m-1)*theta**(h-1)*(1-theta)**(m-h))
        assert pairs[j, y] == expected
print("PASS singleton redraw: all old positions and new report patterns")
