"""Numerical cross-checks for Wave rounding. The asymptotic proof is analytic."""
from itertools import product
from math import cos, isclose, log, pi, prod

u = 1/(2*cos(pi/7))
T = 7/(1+2*u)
psi = [(1+2*u*cos(6*pi*a/7))/(1+2*u) for a in range(7)]
assert abs(psi[1])+abs(psi[6]) < 1e-14
assert min(psi) > -1e-14 and max(psi[1:]) < .81
for n in range(1, 7):
    H = (x for x in product(range(7), repeat=n) if sum(x)%7 == 0)
    S = sum(prod(psi[i] for i in x) for x in H)
    assert isclose(S, T**n*(1+2*u**n)/7, rel_tol=1e-11)
    D = sum(sum(x)%7 == 0 for x in product((-1,0,1), repeat=n))
    assert isclose(D,sum((1+2*cos(2*pi*a/7))**n for a in range(7))/7)
def volume(t):
    return -t*log(t/6)-(1-t)*log(1-t)
assert volume(1/2500)<.0043 and volume(1/20)<.289
errors = [.0086+.0492*log(.81), .289+log(3.1/7), .578+log(3.1**2/21)]
assert max(errors)<0 and 3.1>3
print("Sum filters n=1..6 OK. Log error exponents", errors)
