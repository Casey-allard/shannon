"""Exact rational interval verification for LINE_CONES.md."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")


def cubic(x):
    return 8*x**3 - 4*x**2 - 4*x + 1


lo, hi = F(9009688679, 10**10), F(9009688680, 10**10)
assert cubic(lo) < 0 < cubic(hi)
# Largest root cos(pi/7), polynomial strictly increasing above .9.
T = 7*hi/(1+hi)
u = 1/(2*lo)
lam = F(725,1000)
a = F(99,1000)
# Given center and two neighbors in the triple, unnormalized weights
# are c,1/2,1/2 or cos(3pi/7),1/2,1/2.
limits = [(lo, hi), (4*lo**3-3*lo, 4*hi**3-3*hi)]


def triples(mode):
    inv = pow(mode, -1, 7)
    for center in range(7):
        for step, (l, h) in zip((3, 2), limits):
            row = [(F(0), F(0))]*7
            row[center] = (l/(1+l), h/(1+h))
            for sign in (-1, 1):
                row[(center+sign*step*inv) % 7] = (1/(2+2*h), 1/(2+2*l))
            yield row


def gap(v, w):
    return sum(v[i][0]*((1-lam)*w[i][0]+(1-lam*u)*
                         (w[i-1][0]+w[(i+1)%7][0])) for i in range(7))-a


V = list(triples(2))
assert len(V) == 14
assert min(gap(v,w) for v,w in product(V,repeat=2)) > F(8,10000)
# Consecutive triples, translates with just one cross edge.
assert 1/(2+2*limits[1][0])**2 < F(168,1000)
z = lam/T+a
assert 1/z < F(315,100)
assert T**65 < F(32588588840205,10**13)**100*z**35

# For size >= 3, no cross edge forces identical independent triples.
S = [set(c) for k in range(3,8) for c in combinations(range(7),k)]
empty = [(v,w) for v in S for w in S
         if not any((i+1)%7 in w or (i-1)%7 in w for i in v)]
assert len(empty) == 7 and all(v == w and len(v) == 3 for v,w in empty)
print("196 ordered line pairs, robust slack, 3.15 cap, 35% test and 7 exceptions passed")
