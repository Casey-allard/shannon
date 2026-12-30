"""Rational check of the phase matching exponents. Run with polar.py."""
from fractions import Fraction as F


def log_bounds(x):
    z = (x - 1) / (x + 1)
    assert 0 <= z < 1
    lo = sum(2*z**j/j for j in range(1, 101, 2))
    return lo, lo + 2*z**103/(103*(1-z*z))


def cubic(x):
    return x**3 - x**2 - 2*x + 1


# The largest root is 2 cos(pi/7), with cubic increasing here.
assert cubic(F(18019, 10000)) < 0 < cubic(F(18020, 10000))
assert 1 + F(20000, 18019) < F(211, 100)
r = F(9, 100)
near = r*log_bounds(3/r)[1] + (1-r)*log_bounds(1/(1-r))[1]
price = log_bounds(F(211, 100))[1]
rate = log_bounds(F(3258, 1000))[0]
assert price + near + F(2, 100) < rate
assert (1-r)*price + F(47, 100) + F(2, 100) < rate
for gap in (2, 3):
    zeros = {d for d in range(7) if 3*pow(gap, -1, 7)*d % 7 in (3, 4)}
    assert zeros == {gap, 7-gap}
print("Both phase tests verified. Near and reused margins exceed .02 nats/site.")
