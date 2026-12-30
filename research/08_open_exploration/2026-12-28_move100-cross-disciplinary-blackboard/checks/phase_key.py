"""Rational bounds on the three gain factors in PHASE_KEY.md."""
from fractions import Fraction as F

lo, hi = F("1.8019377"), F("1.8019378")


def cubic(x):
    return x**3 - x**2 - 2 * x + 1


# b=2cos(pi/7) is the largest root, unique above sqrt(3).
assert lo**2 > 3 and cubic(lo) < 0 < cubic(hi)
u_min, u_max = 1 / hi, 1 / lo
cos_upper = (hi**2 / 2 - 1, (3 * hi - lo**3) / 2, -lo / 2)
gains = (F(257, 1000), F(467, 1000), F(546, 1000))
for cosine, gain in zip(cos_upper, gains, strict=True):
    square = (lo - 2 * u_max) ** 2 + 2 * u_min * (lo - u_max) * (1 - cosine)
    threshold = hi - 2 * u_min + (hi - 1) * 2 * u_max * gain / (1 - gain)
    assert 0 < threshold**2 < square
mean = 2 * sum(gains) / 7
assert mean > F(36, 100) > F(34, 100) > F(1, 3) > F(32, 100)
print("phase decrement strictly exceeds", mean)
