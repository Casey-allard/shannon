"""Rational margins and small exhaustive checks for flips and edge transfer."""
from fractions import Fraction as F
from itertools import product
from math import log
from terminal import ln, h

if not __debug__:
    raise RuntimeError("Run without -O")

lo, hi = F(".55495813208"), F(".55495813210")


def poly(x):
    return x**3-2*x**2-x+1


assert poly(lo) > 0 > poly(hi) and lo > F(1, 2)
rho = 2*lo/(1+2*lo)
assert 2*rho > F("1.052")
assert ln(2*rho, False) > F(".05")
assert ln(2*rho, False)-h(F(".007"), True)-F(".001")/lo > 0
assert ln(7/(1+2*lo)/F("3.2588407547461085"), True) < F(".018")
eps = F(".000224")
assert eps**2 > F(1, 2*10**7)
assert h(eps, True)+eps*ln(F(28), True)+F(".005") < (
    F(".084")-F(".018")-F(2, 10**7))/7

# Correlated outputs from three different input words. Only coordinates
# 0 and 1 can flip. Whether to flip depends on the unchanged third bit.
u, t = F(5, 9), F(1, 5)
v = 1-u
q = u+t*v
prior = [(F(1, 4), (u, 1, u)), (F(1, 4), (u, u, 0)),
         (F(1, 2), (0, u, u))]
rows = []
for a, (weight, probs) in enumerate(prior):
    for y in product((0, 1), repeat=3):
        prob = weight
        for r, bit in zip(probs, y):
            prob *= r if bit else 1-r
        if not prob:
            continue
        active = [i for i in range(2) if probs[i] == u and (y[2] == i or a == 1)]
        for flips in product((0, 1), repeat=2):
            p = prob
            for i, flag in enumerate(flips):
                chance = t if i in active and y[i] == 0 else 0
                p *= chance if flag else 1-chance
            if p:
                z = tuple(max(i, j) for i, j in zip(y, flips+(0,)))
                rows.append((p, a, y, z, flips, len(active)))
assert sum(row[0] for row in rows) == 1


def ent(*indices):
    mass = {}
    for row in rows:
        key = tuple(row[i] for i in indices)
        mass[key] = mass.get(key, 0)+row[0]
    return -sum(float(z)*log(z) for z in mass.values())


count = sum(row[0]*row[5] for row in rows)
assert abs(ent(2, 4)-ent(3, 4)) < 1e-12
assert abs(ent(1, 3, 4)-ent(1, 3)-float(count*q*h(t*v/q, True))) < 1e-12
assert sum(row[0]*sum(row[4]) for row in rows) == count*t*v
print("PASS flip entropy, orientation margin and unrestricted random pivot thresholds")
