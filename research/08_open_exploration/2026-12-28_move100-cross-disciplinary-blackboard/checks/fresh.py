"""Rational checks for the record-length and random displacement bounds."""

from fractions import Fraction as F


def cubic(x):
    return 1 - x - 2 * x**2 + x**3


lo, hi = F(5549581, 10**7), F(555, 1000)
assert cubic(lo) > 0 > cubic(hi)
T = F(3317668, 10**6)
assert 7 / (1 + 2 * lo) < T
assert 3 - 9 / F(32588, 10000) > F(238, 1000)
for a, b, rate in [(32, 237, 3256), (227, 1000, 2903)]:
    assert 2**a * 1000**1000 < 2**b * a**a * (1000 - a) ** (1000 - a)
    assert T**1000 * hi**a < F(rate, 1000) ** 1000
    print("PASS", a, b, rate)

# Four coefficients of (I+sA) times the proposed circulant inverse.
# Degree at most four, so five distinct evaluations give an identity.
for s in map(F, range(5)):
    d = (1 + 2 * s) * (2 * s**2 + s - 1 - s**3)
    b = [(1 + s) * (s**2 + s - 1) - s, s * (1 + s - s**2), -(s**2) * (1 + s), s**3]
    row = b + b[:0:-1]
    assert [x + s * (row[i - 1] + row[(i + 1) % 7]) for i, x in enumerate(row)] == [
        d
    ] + [0] * 6
print("PASS corrected inverse")
