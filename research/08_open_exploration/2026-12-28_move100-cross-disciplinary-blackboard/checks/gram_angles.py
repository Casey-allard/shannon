"""Rational bounds used by the cycle inequalities in GRAM_TEST.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("assertions required")


def cosine(x, n):
    return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(n+1))


def atan_partial(x, n):
    return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n+1))


bl, bh = F(1099, 10000), F(11, 100)
pl, ph = F(314159, 100000), F(314160, 100000)
el, eh = F(2718, 1000), F(2719, 1000)
# Alternating Machin bounds and Taylor with geometric tail.
assert pl < 16*atan_partial(F(1, 5), 5)-4*atan_partial(F(1, 239), 2)
assert ph > 16*atan_partial(F(1, 5), 6)-4*atan_partial(F(1, 239), 1)
e0 = sum(F(1, factorial(k)) for k in range(8))
assert el < e0 and e0 + F(9, 8*factorial(8)) < eh
assert 1/cosine(pl/7, 4)-1 > bl and 1/cosine(ph/7, 3)-1 < bh
assert cosine(F(3, 2), 3)*(1+bl*el**5) > 1
assert bh/(1+bl)**2/(2+bl) < ((F(3, 2)-ph/7)/5)**2
q = 1-bh
assert cosine(F(131, 100), 3)**2*q*(q+bl*el**5) > 1
assert cosine(F(27, 100), 3)**2*(1+bl*q*(el+1/eh-2)) > 1
assert cosine(F(15, 100), 3)**2*(1+bl*q/eh) > 1
assert 2*F(131, 100)+2*F(27, 100) > ph
print("Cycle angle margins verified by rational arithmetic.")
