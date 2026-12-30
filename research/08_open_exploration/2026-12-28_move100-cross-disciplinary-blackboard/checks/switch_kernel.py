"""Rational certificate for the two drift inequalities in SWITCH_KERNEL.md."""
from fractions import Fraction as F


def polynomial(x):
    return 8*x**3 + 4*x**2 - 4*x - 1


intervals = [(-901, -900), (623, 624), (-223, -222)]
cube = 0
for left, right in intervals:
    lo, hi = F(left, 1000), F(right, 1000)
    assert polynomial(lo) * polynomial(hi) < 0
    cube += 2 * max(abs(lo), abs(hi))**3

a_min = F(4031, 1000)
assert 4 < a_min and a_min**2 < 5*F(13, 4)
for z in (2, 3):
    square_factor = (7 - 2*z + F(z*z, 2)) / 5
    cube_bound = ((7-z)**3 + z**3 * cube) / (35 * a_min)
    if z == 2:
        assert square_factor == 1 and cube_bound < 1
        assert 5/a_min < F(5, 4)
    else:
        assert max(7-z, z) < a_min
        assert square_factor == F(11, 10) and cube_bound < F(84, 100)
        assert square_factor - 1 < 1 - cube_bound
    print(f"z={z}, square factor {square_factor}, cubic factor below {cube_bound}")

# b < .2141 follows from exp(.4282) > 5 / 3.2588588840205.
term = total = F(1)
for k in range(1, 7):
    term *= F("0.4282") / k
    total += term
assert total * F("3.2588588840205") > 5
