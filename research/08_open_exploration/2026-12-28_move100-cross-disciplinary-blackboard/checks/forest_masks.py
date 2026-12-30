"""Exact checks for the polar margin, G167 control and forest second moments."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

# Enclosures also checked in polar.py. Verify the additional precision for T.
lo, hi = F("1.80193773580"), F("1.80193773581")
def cubic(x):
    return x**3-x**2-2*x+1

assert cubic(lo) < 0 < cubic(hi)
T = F("3.317667208")
B = F("3.22880838")
assert 7*hi/(hi+2) < T
cmin = (lo/2-3*hi+lo**3)/3
assert 1+1/cmin < B
R = F("3.2584")
assert R**3 > T * B**2 * F("1.00011")**2
# Bernoulli's inequality with the larger base, without decimal logarithms.
assert 3*(1+9999*(F("3.2588")/R-1)) > R

code = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]
assert all(any((a-b)%7 in (2,3,4,5) for a,b in zip(x,y))
           for x,y in combinations(code,2))
assert [sum(y==j for x,y in code) for j in range(7)] == [2,1,2,1,2,1,1]
# Basis (2,2), (2,3) on the marked torus.
D = [(s*a,s*b) for s in (1,-1) for a,b in [(1,0),(0,1),(1,1)]]
S = [(0,0)]+[(s*a,s*b) for s in (1,-1) for a,b in [(1,-1),(2,1),(1,2)]]
def diff(x,y):
    return tuple((a-b)%7 for a,b in zip(x,y))

zero = (0,0)
neighbors = {diff(p,zero) for p in D}
possible = set()
for u,v in combinations(neighbors,2):
    if diff(u,v) in neighbors:
        possible.update(diff(u,w) for w in neighbors if diff(v,diff(u,w)) in neighbors)
assert possible == {diff(s,zero) for s in S}
assert all(any(sum(z)%7 for z in zip(*path)) for path in product(S,S,S,D))

count = 0
for n in range(1,19):
    for b,M in ((1,3),(2,10),(3,33)):
        for length in range(n//b+1):
            for k in range(n-b*length+1):
                # Recursively evaluate extinction by independence of the children.
                survival = F(1)
                for j in reversed(range(length)):
                    p = F(comb(n-j*b-k,b),comb(n-j*b,b))
                    # Avoid huge exact powers by rounding probability down.
                    survival = p*(1-(1-survival)**M)
                    survival = F(int(survival*10**15),10**15)
                mu = F(M**length*comb(n-b*length,k),comb(n,k))
                assert survival >= min(1,mu)/(1+length*M)
                count += 1
print("Polar repair factor above 1.00011 per data replacement before tags")
print("G167 winding obstruction verified,",count,"finite survival bounds verified")
