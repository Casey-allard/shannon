"""Rational bounds for OUTPUT_SLOPE, with no numerical optimizer."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise ValueError("Assertions required")

# u=1/(2 cos(pi/7)), a=2T/7, t=tan(pi/14), d=2a-1.
def cubic(u):
    return u**3 - 2*u*u - u + 1


lo = F(".55495813")
hi = F(".55495814")
assert cubic(lo) > 0 > cubic(hi)
a0 = 2 / (1+2*hi)
a1 = 2 / (1+2*lo)
assert F(".9479") < a0 < a1 < F(".948")
assert F(".228")**2 < 1-a1 < 1-a0 < F(".229")**2
assert F(".895") < 2*a0-1 < 2*a1-1 < F(".896")
assert a0**287 > F(6, 7)**100 > a1**289
assert F(1, 2)**187 < F(".28")**100

# Upper tangent at pi/14 to G with quadratic reserve .06.
d0 = F(".895")
q1 = F("2.89")
x = F(".229")
assert -d0 + (2*q1+1-3*d0)*x*x + (2*q1-1)*x**4 < F("-.65")
assert 2*q1*F(6, 7)*x*(1+x*x)/(d0+F(".228")**2) < F("1.265")
b = F(5, 28)*F(22, 7)
assert F(6, 7)-F("1.265")*b-F(".06")*b*b > F(".12")
assert (F(".948")**2/(1+d0))**287 < F(".12")**100
assert (F(".948")**2/d0)**3 < F("1.02")
assert 2*q1*F("1.02")/d0/3 < 3
assert 14*(2+25)*q1 < 1200
assert 1+1080+F(".66")*1200 < 1900
assert 1-1/q1 < F(".66")
print("Slope bracket, two angular regimes, stability and extraction constants OK")

# Physical controls. Each message owns disjoint binary outputs.
cuts = [(0, 2), (4,), (1, 6), (3,), (0, 5), (2,), (4,)]
square = {(i, j) for i, cut in enumerate(cuts) for j in cut}
for code in [set(product((0, 2, 4), repeat=2)), square]:
    out = {((i+a) % 7, (j+b) % 7) for i, j in code
           for a, b in product(range(2), repeat=2)}
    assert len(out) == 4*len(code)
    print(len(code), "messages,", len(out), "outputs")
assert len(square) == 10
