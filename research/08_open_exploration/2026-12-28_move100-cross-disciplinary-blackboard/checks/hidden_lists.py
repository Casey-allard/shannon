"""Rational checks for adaptive list probes, no stochastic simulations."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter

u_lo, u_hi = F(5549581, 10**7), F(5549582, 10**7)
def cubic(x):
    return x**3 - 2*x**2 - x + 1

assert cubic(u_lo) > 0 > cubic(u_hi)
T = 7/(1+2*u_lo)
assert T < F(3318,1000)
# a=11/50. The remaining short rows have entropy h(a)+a log(2u).
a = F(11,50)
assert T**50 * u_hi**11 < F(292,100)**50
assert T**50 * (2*u_hi/a)**11 / (1-a)**39 < F(576,100)**50
assert F(576,200) < F(292,100) < F(294,100) < 3
assert F(103,100)**2 * F(12,13) < 1
assert F(13,4)**5 < 367
assert F(7,3) > F(23119,10000)

# Same bounds for pentagon control using u < .619 and T < 2.237.
assert F(619,1000)**2 + F(619,1000) > 1
assert F(2237,1000)**2 > 5
assert F(2237,1000)**50 * F(619,1000)**11 < F(203,100)**50
assert F(2237,1000)**50 * (2*F(619,1000)/a)**11 / (1-a)**39 < F(405,100)**50

# A mixed confusable/distinguishable pair breaks the proposed dual tensor.
for q in (5,7):
    assert any((x-y)%q not in {0,1,q-1} for x,y in zip((0,0),(1,2)))
    # One adjacent factor and one distance-two factor.
    assert sum((x-y)%q in {1,q-1} for x,y in zip((0,0),(1,2))) == 1

# Check the missed-hit inequality in the planted two-use model exactly.
code = [(0,0),(0,3),(1,5),(2,0),(2,2),(3,4),(4,6),(4,1),(5,3),(6,5)]
space = list(product(range(7), repeat=2))
def shift(x,v):
    return tuple((a+b)%7 for a,b in zip(x,v))
boxes = [{shift(x,d) for d in product((0,-1), repeat=2)} for x in space]
copies = [{shift(x,v) for x in code} for v in space]
assert all(len(S & B)<=1 for S in copies for B in boxes)
p = F(2,5)
for previous in combinations(boxes,2):
    old = set.union(*previous)
    for x in set(space)-old:
        counts=Counter(len(S & old) for S in copies if x in S)
        hit=sum(counts.values())*p/49
        after=sum(k*p*(1-p)**r for r,k in counts.items())/49
        assert hit==10*p/49 and (1-2*p)*hit<=after<=hit
print("C7, C5 rational bounds and two-step missed-hit inequalities pass")
