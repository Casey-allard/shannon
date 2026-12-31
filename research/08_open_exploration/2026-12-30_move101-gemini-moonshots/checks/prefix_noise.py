"""Exact finite checks of constants and prefix normalization in PREFIX_NOISE."""
from fractions import Fraction as F
from itertools import product

# u = 1/(2*cos(pi/7)), the small positive root.
def poly(x):
    return x**3 - 2*x**2 - x + 1


lo, hi = F(55, 100), F(56, 100)
assert poly(lo) > 0 > poly(hi)
assert 49*(1+2*hi**3) < 9*(1+2*lo)**3
assert F(7, 3)**22 * (1+2*hi**2)**20 < (1+2*lo)**42

# Correlated law. One prefix has probability zero. Noise masses on
# other prefixes are not uniform, nor are the conditional second digits.
words = list(product(range(7), repeat=2))
mass = {(a,b): (a+1)*(b+1) if a < 5 and a != b else 0 for a,b in words}
q = {x: F(v, sum(mass.values())) for x,v in mass.items()}
prefix = {i: sum(q[i,b] for b in range(7)) for i in range(7)}
R = F(7, 3)
M = {x: max(1, R*prefix[x[0]], R**2*q[x]) for x in words}
w = {x: q[x]/M[x] for x in words}
assert sum(w.values()) <= 1
assert max(sum(w[a,b] for b in range(7)) for a in range(7)) <= 1/R
assert max(w.values()) <= 1/R**2

base = (0, 2, 4)
code = [(a, (b+a*a) % 7) for a,b in product(base, repeat=2)]
assert all(x == y or any((i-j) % 7 in (2, 3, 4, 5) for i,j in zip(x, y))
           for x,y in product(code, repeat=2))


def shifts(y):
    return [((y[0]-a) % 7, (y[1]-b) % 7) for a,b in code]


def density(y, measure):
    return R**2 * sum(measure[z] for z in shifts(y))


phi = {y: max(M[z] for z in shifts(y)) for y in words}
peak = max(density(y, w) for y in words)
for r in (2, 3, 5):
    Z = sum(q[x]*M[x]**(r-1) for x in words)
    assert sum(phi[y]**r for y in words) <= 49*3*Z
    assert sum(density(y, q)**r for y in words) <= 49*peak**(r-1)*Z
print("PASS: rational margins, correlated prefix caps, test function and output moments")
