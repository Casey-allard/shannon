"""Rational certificate for the one-letter cubic norm and the tensor tail."""

from fractions import Fraction as F
from itertools import product
from math import isqrt

if not __debug__:
    raise ValueError("Assertions required")


def polynomial(x):
    return 8 * x**3 + 4 * x**2 - 4 * x - 1


# The three roots are cos(2 pi j / 7), j=1,2,3 in decreasing order.
scale = 10**7
samples = [(scale, 0)]
for left in (6234898, -2225210, -9009689):
    assert polynomial(F(left, scale)) * polynomial(F(left + 1, scale)) < 0
    height = isqrt(scale**2 - left**2)
    # Bound endpoint sines and use monotonicity over the interval.
    for x in (left, left + 1):
        assert (height - 4) ** 2 <= scale**2 - x**2 <= (height + 4) ** 2
    samples.extend([(left, height), (left, -height)])

grid = 20


def verify_grid(samples, bound):
    count = 0
    for axis, i, j in product(range(3), range(-grid, grid + 1), range(-grid, grid + 1)):
        coeff = [i, j]
        coeff.insert(axis, grid)
        a, b, c = coeff
        cubes = sum(
            (abs(a * scale + b * x + c * y) + abs(b) + 4 * abs(c)) ** 3
            for x, y in samples
        )
        twice_norm = len(samples) * (2 * a * a + b * b + c * c)
        assert 8 * cubes**2 * 1000**2 < bound**2 * scale**6 * twice_norm**3
        count += 1
    return count


count = verify_grid(samples, 539)
# Random rounding of two free coefficients increases mean squared norm
# by at most (2+1)/4 in units of 7/2. The initial norm is at least grid^2.
assert 539**2 * (1 + F(3, 4 * grid**2)) ** 3 < 541**2
T_upper = F(7 * 9009689, scale + 9009689)
B = F(541, 1000)
assert T_upper < F("3.318")
assert B**2 < F(".6641") ** 3
# For at most n/1000 exceptional positions use z=1/1000.
assert 1000**3 * (T_upper * F(".6651") ** 3 * F("1.001") ** 3) ** 1000 < 1
print(f"PASS {count} grid points, cubic norm < .541 and tail < 1.001^(-n)")

# Pentagon control. cos(2 pi j/5) solves 4x^2 + 2x - 1 = 0.
five = [(scale, 0)]
for left in (3090169, -8090170):
    lo, hi = F(left, scale), F(left + 1, scale)
    assert (4 * lo**2 + 2 * lo - 1) * (4 * hi**2 + 2 * hi - 1) < 0
    height = isqrt(scale**2 - left**2)
    for x in (left, left + 1):
        assert (height - 4) ** 2 <= scale**2 - x**2 <= (height + 4) ** 2
    five.extend([(left, height), (left, -height)])
assert verify_grid(five, 641) == count
assert 641**2 * (1 + F(3, 4 * grid**2)) ** 3 < 643**2
assert F(".643") ** 2 < F(".746") ** 3
assert 1000**6 * (5 * F(".747") ** 6 * F("1.001") ** 6) ** 1000 < 1
print("PASS pentagon control at sqrt(5)")
