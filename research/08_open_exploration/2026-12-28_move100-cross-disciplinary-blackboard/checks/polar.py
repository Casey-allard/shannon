"""Exact phase differences, spectral ordering and five-site replay. Standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter

def gap(x):
    return min(x % 7, -x % 7)

def shape(a, b):
    return tuple(sorted(map(gap, (a, b, -a-b))))

pairs = list(product(range(7), repeat=2))
steps = {p for p in pairs if shape(*p) == (2, 2, 3)}
assert steps == {(s*a % 7, s*b % 7) for s in (1, -1)
                 for a, b in [(2,2), (2,3), (3,2)]}
assert {( (2*a+2*b)%7, (2*a+3*b)%7 ) for a,b in pairs} == set(pairs)
# 2cos(pi/7) is the largest root. The cubic increases above 1.8.
def cubic(x):
    return x**3-x**2-2*x+1
lo, hi = F("1.80193773580"), F("1.80193773581")
assert cubic(lo) < 0 < cubic(hi)
# Bounds for cos(2*pi*j/7). At j=2 use cos(4*pi/7)=-cos(3*pi/7).
lower = [1, lo**2/2-1, (3*lo-hi**3)/2, -hi/2]
upper = [1, hi**2/2-1, (3*hi-lo**3)/2, -lo/2]
cmin = -(2*upper[2]+upper[3])/3
cmax = -(2*lower[2]+lower[3])/3
assert all(sum(lower[j] for j in shape(*p)) > -3*cmin for p in set(pairs)-steps)
assert F("3.22880837") < 1+1/cmax < 1+1/cmin < F("3.22880838") < 7*lo/(lo+2)

def phase(x):
    a,b,c = x[2:]
    return ((2*a+4*b+c)%7, (2*a+5*b+3*c)%7)

code = [((-a-b-3*c)%7, (-2*a-4*b-c)%7, a,b,c)
        for a,b,c in product(range(7), repeat=3)]
needed = Counter()
for x,y in combinations(code,2):
    diff = [(a-b)%7 for a,b in zip(x,y)]
    sep = [i for i,d in enumerate(diff) if gap(d)>=2]
    assert sep
    if sep == [1]:
        assert phase(diff) in steps
        needed[gap(diff[1])] += 1
assert needed == {2:1029, 3:343}
# Every nonzero difference in the linear code occurs. One rank-two map
# covers 42 of 342. A rank-one map sees at most two steps on its line.
assert all(sum(((a*t)%7,(b*t)%7) in steps for t in range(7)) <= 2
           for a,b in pairs)
assert 5*42 < 342 and (1+2/lo)*(1+1/cmin)**4 < 343
small = [(0,0),(0,4),(1,2),(2,5),(2,0),(3,3),(4,6),(4,1),(5,4),(6,2)]
assert all(any(gap(a-b)>=2 for a,b in zip(x,y)) for x,y in combinations(small,2))
assert all(len({x[i] for x in small})==7 for i in range(2))
print('49 phases, 6 minima, 3.22880837 < B < 3.22880838')
print('58653 pairs,',sum(needed.values()),'exclusive second-site pairs covered')
print('Full affine replacement excluded. Ten-word projection control verified.')
