"""Exact checks for INTERIOR_SLOPE. Natural log by atanh series."""
from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")

# u = 1/(2cos(pi/7)), same cubic and isolating interval as G271.
def cubic(x):
    return x**3-2*x*x-x+1


u0, u1 = F(".55495813"), F(".55495814")
assert cubic(u0) > 0 > cubic(u1)
T0, T1 = 7/(1+2*u1), 7/(1+2*u0)
a = F(".9479")
assert a < 2*T0/7 < 2*T1/7 < F(".948")
p = F(61, 20)
B = 1-1/p
x = F(".229")
assert x*x > 1-a
d = F(".895")
assert d < 2*a-1
assert -d+(2*p+1-3*d)*x*x+(2*p-1)*x**4 < 0
assert 1-2*p*x*(1+x*x)/a*5*F(22, 7)/28 > F(1, 8)
assert 7**20 * a**61 > F("5.945")**20
for t in (F(".16"), F(".5")):
    assert 6-F(".38")*t+t**3 < F("5.945")
assert F(".16")**3/F("5.945") < F(".0007")
assert 6/F("5.945")-1 < F(".01")


def logs(z):
    assert z >= 1
    r = (z-1)/(z+1)
    m = 20
    low = 2*sum(r**k/k for k in range(1, m, 2))
    return low, low+2*r**(m+1)/((m+1)*(1-r*r))


assert logs(F(100, 7))[0] > 2
L0, L1 = logs(F(7, 6))
assert logs(T0/3)[0] > F(".6529")*L1
for bs, rs in [(".64", "3.1821"), (".647", "3.2375"),
               (".65", "3.2724"), (".652", "3.3018"),
               (".6529", "3.31713")]:
    b, r = F(bs), F(rs)
    assert b < B
    assert logs(T0/r)[0]*(B-b) > (logs(T1/3)[1]-b*L0)*B
    print("positive surplus at", bs, "implies rate above", rs)
assert logs(T1/3)[1] < F(".653")*L0
