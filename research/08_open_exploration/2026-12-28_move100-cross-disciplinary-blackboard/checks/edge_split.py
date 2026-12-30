"""Local edge lemma, growth constants and two-phase Fourier identity."""
from fractions import Fraction as F
from math import cos, pi

types = [{j} for j in range(7)] + [{j, (j+1) % 7} for j in range(7)]
boxes = [{(i+j) % 7 for j in range(4)} for i in range(7)]
for mask in range(1 << 14):
    family = [a for j, a in enumerate(types) if mask >> j & 1]
    if all(any((x-y) % 7 in (0, 1, 6) for x in a for y in b)
           for a in family for b in family):
        assert any(set().union(*family) <= box for box in boxes)

s, rate = F(3, 5), F(31, 10)
assert rate*(1+2*s) < 7 and (3*rate/7)**10 > 3 and rate**10 > 7
u = 1/(2*cos(pi/7))
assert u < s
b = [1+2*u*cos(2*pi*j/7) for j in range(4)]
assert min(b[:3]) > 0 and abs(b[3]) < 1e-14
for k in range(7):
    overlap = (b[0]+2*sum(b[j]*cos(2*pi*j*k/7) for j in (1, 2)))/7
    assert abs(overlap - [1, u, 0, 0, 0, 0, u][k]) < 1e-14
print("16384 families, growth constants and seven polar overlaps OK")
