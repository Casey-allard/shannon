"""Finite-field support certificate and G65 singular triple checks."""
from collections import Counter
from itertools import product

from anneal import board_law, interval, elementary, power

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Expand y^2(x+y)^2(x-y)^2 with the five port forms, using all
# assignments of the six linear factors to incidences.
ports = ((2,2),(2,-2),(3,1),(3,-1),(1,3))
linear = ([b for a,b in ports], [a+b for a,b in ports], [a-b for a,b in ports])
terms = Counter()
for assignment in product(range(5), repeat=6):
    coeff = 1
    for i,slot in enumerate(assignment):
        coeff *= linear[i//2][slot]
    terms[tuple(assignment.count(i) for i in range(5))] += coeff
local = [terms[1,1,p,4-p,0]%7 for p in range(5)]
assert local == [1,3,5,3,1]
for length in range(1,7):
    residues = []
    for sign in (1,-1):
        value = sum(c**length*sign**p for p,c in enumerate(local))%7
        assert value == (2+5**length+2*sign*3**length)%7 != 0
        residues.append(value)
    print("Root length mod 6",length%6,"cycle factors",residues)

S = range(-2,3)
def live(x,y):
    return all(z%7 not in (3,4) for z in (y,x+y,x-y))


def line(x,y,sign):
    return {j for j in range(7) if live(x-sign*2*j,y-sign*2*j)}


sets = [line(6,6,1),line(7,6,1),line(-5,-6,-1)]
print("G65 literal triple",sets)
assert set.intersection(*sets) == {3}

# Bound the one-board minimum and weighted support rate.
from fractions import Fraction as F
a,P,_ = board_law()
w = [interval(1),P[1]/(2*P[0]),P[2]/(2*P[0]),interval(0)]
W = [w[min(j,7-j)] for j in range(7)]
values = [W[y]*W[(x+y)%7]*W[(x-y)%7] for x,y in product(range(7),repeat=2) if live(x,y)]
assert len(values) == 17
assert min(v.lo for v in values) > F(".045")
assert min(W[i].lo for i in S)>F(".356")
print("Positive board minimum",float(min(v.lo for v in values)))


T = 1/P[0]
small = sorted(v.lo for v in W if v.lo>0)
for d in (1,2,3):
    assert sum(small[:5-d])**4 >= T.hi**(4-d)*small[0]**d
rate = min(v.lo for v in values)*power(T,a+F(1,6))*power(w[2],F(3,2))
print("Weighted lower base",float(rate.lo))
assert rate.lo>F(".015")

# Terminal cutoff and an explicit uniform dichotomy.
assert a.lo*elementary("ln",T).lo > F(".24")

p = F(".08")
cos = [(7*v*P[0]-1)/(2*((7*P[0]-1)/2)) for v in W]
assert (F(4,7)*(-cos[3]+cos[1]-cos[2])).hi < 1
ln = lambda x: elementary("ln",interval(x))
assert (-p*ln(p)-(1-p)*ln(1-p)+(1-p)*ln(F(5,7))).hi < F("-.03")
