"""Rational checks of the new grid and curvature margins."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise ValueError("Assertions required")


def exp_lower(x, terms):
    return sum(x**j / factorial(j) for j in range(terms))


# Given .64 <= b <= beta < .653 from the interior theorem.
B = F(41, 61)
assert B - F(".653") > F(".019")
assert 1 - F(".64") / B < F(".05")
assert F("1.11")**20 > 7
assert F(".64") * F(".019") / (2 * B * F("1.11")) > F(".007")
assert F(".16")**25 < F(".06")**9
assert F(".06")**16 < F(".16521")**25
assert (F(".16") * F(".16521")/6 + 1 - F(".0064")
        - F(".64") * F(".36") * F(".01")**2 / 2) < F(".998")

assert exp_lower(F(".155"), 5) > F(7, 6)
assert 150 / (F(".013") * F(".155")) > 74000
assert 100**2 < 74000 * F(".4")**2
assert 20**2 < 74000 * F(".08")**2
assert F(".653") * 700 / (8 * F(".92") * F(".93") * 25) < F("2.68")
# pi < 22/7 and log(2) in (.693, .694) by positive series.
assert 275**2 > 24000 * F(22, 7)
assert exp_lower(F("7.31"), 30) > 1 + F("5.4") * 275
assert 2 * sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(4)) > F(".693")
assert exp_lower(F(".694"), 7) > 2
assert F("2.68") + F(151, 48) + 6 * F("7.31") < 50
assert 50 + F("3.2") < 77 * F(".693")
assert F(".37") * 150 > 78 * F(".694")
print("Smaller envelope margins verified")
