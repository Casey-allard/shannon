"""Rational arithmetic and small controls for assigned cycles and exterior tests."""
from fractions import Fraction as F
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(x):
    return 8*x**3-4*x**2-4*x+1


ql, qh = F(".9009688679"), F(".9009688680")
assert cubic(ql) < 0 < cubic(qh)
ul, uh = 1/(2*qh), 1/(2*ql)
T = 7/(1+2*ul)
lam = 1-F("1.619")*uh
assert F("1.619")**2 > 1+F("1.619") and lam > 0
r, s = 2*ql-1, 1-(2*qh-1)**2
t, b = F(1, 125), F("1.0006")
for score, norm in ((F(3, 5)*r+s/2, F(61, 100)), (F(4, 5)*r, F(32, 100))):
    assert (1+t*score)**2 > (1+t+T*t*t*norm/lam)*b*b
assert (2*qh-1)**2+(1-r*r)**2 < F("0.78")
print("PASS: both weighted ball gains and the two-edge path PSD margin")

for q in (ql, qh):
    c = 2*q*q-1
    p = (1+q)/(2+q-c)
    rho = (q+c)/(2+q-c)
    assert 2*p-1 == rho == p*c+(1-p)*q
    assert 0 < p < 1
rho_lo = (ql+2*ql*ql-1)/(2+qh-(2*ql*ql-1))
assert rho_lo > F(".66") and r*rho_lo > F(".53") and s*rho_lo > F(".23")
print("PASS: signed Fourier test, true singular-value threshold margins")


def gap(i, j):
    return min((i-j) % 7, (j-i) % 7)


edges = [{a, (a+1) % 7} for a in range(7)]
for x in range(7):
    allowed = {y for y in range(7) if gap(x, y) <= 1 or {x, y} == {0, 2}}
    assert any(allowed <= e | f for e, f in combinations(edges, 2))
for cell in ((0, 1, 2), (3, 4), (5, 6)):
    assert all(gap(a, b) <= 1 or {a, b} == {0, 2} for a, b in combinations(cell, 2))
print("PASS: all two-clique covers and the three-class residual partition")

# Check odd projected length for every closed odd walk through length seven.
for length in (3, 5, 7):
    for walk in product((0, 2, 4), repeat=length):
        pairs = list(zip(walk, walk[1:]+walk[:1], strict=True))
        if all(a != b for a, b in pairs):
            assert sum({a, b} == {0, 2} for a, b in pairs) % 2
# Check the binary-label cancellation argument when the same step is repeated.
for length in (1, 3, 5, 7):
    for choices in product((1, -1, 2, -2), repeat=length):
        coeff = [choices.count(j)-choices.count(-j) for j in (1, 2)]
        assert any(x % 2 for x in coeff)
print("PASS: triangle walk projection and signed odd multiplicities")

# Swap Gram and deletion cost in LABELS.
letters = range(7)
offset = (1, 1, -1, 1, -1, 1, -1)
U = [[int(t in {a, (a-1) % 7})-F(2, 7)*(a == 1)*offset[t] for t in letters]
     for a in letters]
swap = (1, 0, 2, 3, 4, 5, 6)
for a, b in product(letters, repeat=2):
    gram = 2*(a == b)+(gap(a, b) == 1)-F(4, 7)*(a == b == 1)
    assert sum(U[a][t]*U[b][t] for t in letters) == gram
    mark = sum(U[a][t]*U[b][swap[t]] for t in letters)
    assert mark == gram-((a == 0)-(a == 2))*((b == 0)-(b == 2))
    assert mark >= int(gap(a, b) <= 1 or {a, b} == {0, 2})
assert sum(x*x for row in U for x in row)/7 == F(94, 49)
assert (1-F(".02")*(T-1))**2 > F(".78")
# e*4000100 < exp(17), using the rational lower bound e>2.7.
assert F("2.7")**16 > 4000100
print("PASS: swap Gram, mean cost, spectral perturbation and multiset bounds")

# lambda is the positive root of z^2-sz-2r^2.
lo, hi = F("1.3264"), F("1.3266")
assert lo**2-s*lo-2*r*r < 0
assert hi**2-(1-r*r)*hi-2*(2*qh-1)**2 > 0
assert (1+lo)**2 > 5
print("PASS: split alphabet threshold above pentagon")

# Every binary step sum on a simple graph of at most five vertices.
# The minimum odd zero-sum subset must equal the shortest odd cycle.
vertices = range(5)
pairs = list(combinations(vertices, 2))
for mask in range(1 << len(pairs)):
    steps = {(1 << a) ^ (1 << b) for idx, (a, b) in enumerate(pairs) if mask >> idx & 1}
    shortest = 11
    for size in (3, 5):
        if any(all(((1 << i) ^ (1 << j)) in steps
                   for i, j in zip(order, order[1:]+order[:1], strict=True))
               for order in permutations(vertices, size)):
            shortest = size
            break
    zero = 11
    for size in range(1, len(steps)+1, 2):
        for choice in combinations(steps, size):
            total = 0
            for step in choice:
                total ^= step
            if total == 0:
                zero = size
                break
        if zero == size:
            break
    assert shortest == zero
assert 30000 < 2**100
print("PASS: binary step replacement on 1024 labeled graphs")
