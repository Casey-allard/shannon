"""Rational bounds, cyclic recurrence and delayed-origin control."""
from fractions import Fraction as F
from itertools import combinations, product

lo, hi = F(55495, 100000), F(555, 1000)


def cubic(x):
    return x**3 - 2*x*x - x + 1


assert cubic(lo) > 0 > cubic(hi)  # decreasing on [1/2,1]
assert hi/(1-hi**2) < 1
assert lo**-3-1 < F('4.86') and hi/(1-hi) < F('1.25')
assert (1+2*hi)**3-1 < F('8.5')
assert (F('3.86')+F('1.25')*hi+F('8.5'))*hi/(4*(1-hi)) < F('4.08')
q = (7/(1+2*hi))**3
assert 2*q-F('6.11')-2*(1-lo**3) > 65
assert 2*q-4 > 69
for m in range(1, 51):
    for f in range(m+1):
        for s, shift in ((2, 66), (4, 70)):
            assert f > 2*m-shift or 9*f < 294+2*(m-f)-9*s


def times_r(v):
    a, b, c = v
    return -c, a+c, b+2*c


zero, one = (0, 0, 0), (1, 0, 0)
g = [one, zero, (0, 2, -1), (-1, 3, -1)]
g += g[1:][::-1]
for i, v in enumerate(g):
    assert tuple(map(sum, zip(v, times_r(g[i-1]), times_r(g[(i+1) % 7])))) == one
for pair in combinations(range(7), 2):
    assert any(all((i+t) % 7 not in pair for t in range(3)) for i in range(7))


def separated(a, b):
    return any((i-j) % 7 in (2, 3, 4, 5) for i, j in zip(a, b))


base = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6),
        (4, 2), (4, 4), (5, 0), (6, 5)]
assert all(separated(a, b) for a, b in combinations(base, 2))
tags = {((x+i) % 7, (y+i) % 7): 2*i for x, y in base for i in range(3)}
assert len(tags) == 30
for origin in (0, 2, 4):
    outputs = [(origin, (x+origin) % 7, (y+origin) % 7, tag)
               for (x, y), tag in tags.items()]
    assert all(separated(a, b) for a, b in combinations(outputs, 2))
assert 2**9 >= 343 and 25 > 2*(3+9)
print('Signed charges, layer recurrence, counts and 30 delayed choices passed')
