"""Rational checks for RIVAL_WAVES.md. No logarithmic rounding needed."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def cubic(c):
    return 8*c**3 - 4*c**2 - 4*c + 1


# cos(pi/7), the largest root (strictly increasing cubic above .9).
lo, hi = Q(90096886, 10**8), Q(90096888, 10**8)
assert cubic(lo) < 0 < cubic(hi)
T = 7*hi/(1+hi)
x = (2*lo-1)/3
y = 4*hi**3-3*hi
assert y < Q(1,4) and x**15 > 14*y**15
assert T/(Q(7,3)) < (Q(7,2)/T)**7
assert (Q(7,2)/T)**15 > 1+y**15
assert Q(7,3)/(1-Q(1,2)*(Q(1,3))**15) < 3
for h in (Q(0), Q(1,25)):
    z = (3-6*h*h-(2*hi-1)*(1+2*h)**2/(2*lo**2))/7
    assert z > Q(1,3)
    if not h:
        assert 1/z < Q(14,5)
    assert T**86 < Q(32588588840205,10**13)**100 * z**14

# Character identities in Z[t]/Phi_7 via cyclic coefficient counts.
for steps, sign in (((0,1),1), ((-1,0,1),-1)):
    coeff = [0]*7
    for a in product(steps, repeat=3):
        coeff[sum(j*v for j,v in zip((1,2,4),a)) % 7] += 1
    coeff[0] -= sign
    assert len(set(coeff)) == 1

# Every query selects its signed probe, checked on small powers.
for n in range(1,9):
    for v in product((-1,1), repeat=n):
        for i in range(n):
            for s in (-1,1):
                hits = all((a-s*(i == j)) % 7 in (0,1,6)
                           for j,a in enumerate(v))
                assert hits == (v[i] == s)
print("Rival slope comparison, line barriers, orbit and probe controls passed")
