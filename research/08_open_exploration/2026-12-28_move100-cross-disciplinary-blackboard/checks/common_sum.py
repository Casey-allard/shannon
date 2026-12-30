"""Numerical controls for the analytic estimates in COMMON_SUM."""
from math import cos, log, pi, sqrt
from itertools import product

T = 7/(1+1/cos(pi/7))
row = [(1+2*cos(2*pi*i/7))/7 for i in range(7)]
L = sum(map(abs,row))
assert L < 1.459 and .66*L < 1
assert max(1/sqrt(T),sqrt(3/7)) < .66
assert sqrt(3*T/7) < 1.21 and 1.21*sqrt(3/7) < .81
assert 4*log(7/3)>1
assert abs(sum(x*x for x in row)-3/7)<1e-12
# Check independence of underlying sign pairs on representative suffixes.
for y in range(7):
    if y in (0,1,4):
        continue
    pairs = set()
    for a,b in product(range(7),repeat=2):
        for x in ((a,b,y),((-a)%7,(-b)%7,(1-y)%7)):
            pairs.add(min(x,tuple(-i%7 for i in x)))
    assert len(pairs)==98
print("Projection, derivative inputs and both scales OK",L,.66*L,1.21*sqrt(3/7))
