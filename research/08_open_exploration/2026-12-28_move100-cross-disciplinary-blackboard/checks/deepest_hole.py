"""Rational brackets for the physical covering radii and finite controls."""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb

if not __debug__:
    raise RuntimeError("Assertions required")


def log_unit(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    a = 2*sum(z**k/k for k in range(1, 40, 2))
    return a, a + 2*z**41/(41*(1-z*z))


def log_bounds(x):
    j = 0
    while x < 1:
        x *= 2
        j -= 1
    while x > 2:
        x /= 2
        j += 1
    lo, hi = log_unit(x)
    a, b = [j*v for v in log_unit(F(2))]
    return lo + min(a, b), hi + max(a, b)


def bracket(t, r):
    p = r/F(10**10)
    lo, hi = log_bounds(7/(2*t))
    a, b = log_bounds(1/(1-p))
    c, d = log_bounds(5/(2*p))
    return (1-p)*a+p*c-hi, (1-p)*b+p*d-lo


def cubic(t):
    x = t/(7-t)
    return 8*x**3-4*x**2-4*x+1


lo = F(3317667207394, 10**12)
hi = lo+F(1, 10**12)
assert cubic(lo) < 0 < cubic(hi)
for x, y, r in [(lo, hi, 79262059), (F("3.2588588840205"),)*2+(111403182,)]:
    assert bracket(y, r)[1] < 0 < bracket(x, r+1)[0]
    print("Radius bracket in units of 1e-10:", r, r+1)

board = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
         (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
cubes = [{tuple((x+y) % 7 for x, y in zip(word, bits))
          for bits in product(range(2), repeat=2)} for word in board]
assert all(a.isdisjoint(b) for a, b in combinations(cubes, 2))
occupied = set.union(*cubes)
assert len(occupied) == 40
assert max(min(sum(a != b for a, b in zip(x, y)) for y in occupied)
           for x in product(range(7), repeat=2)) == 1
# A prefix-dependent choice, independent of the branch translations.
for j in range(5):
    count = 0
    for word in product(range(7), repeat=4):
        count += sum((v-sum(word[:i])) % 7 >= 2 for i, v in enumerate(word)) <= j
    assert count == sum(comb(4, i)*2**(4-i)*5**i for i in range(j+1))
print("Ten disjoint squares, radius one, and adaptive volumes verified")
