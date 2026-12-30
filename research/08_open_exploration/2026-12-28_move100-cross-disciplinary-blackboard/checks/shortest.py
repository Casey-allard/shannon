"""Exact numerical inequalities in SHORTEST.md."""
from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")

c, h = F(16, 25), F(".048")
assert 5**25 * (6*(1-h)/5)**16 < F("5.445")**25
assert 2**25 * (F(".36")*h)**8 < F(".546")**25
for s in (0, F(1, 2)):
    a, b = 1-c*(s-h)/(1-h), 1+c*(s-h)/(2*h)
    assert min(a, b) > 0
    assert F("5.445")*a + F(".546")*b < 6
assert F(7, 6)**9 < F("1.06")**25
assert c/(F(".06")+c/7) > 4
assert 4*F(".01")**2 == F(1, 2500)
print("shortest: rational tangents and marginal constants passed")
