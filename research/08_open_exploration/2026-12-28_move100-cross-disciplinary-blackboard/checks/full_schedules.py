"""Exact finite checks of constants, block transfer, and unordered recovery."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product

def cubic(x):
    return x**3-x**2-2*x+1

lo,hi = F("1.80193773580"), F("1.80193773581")
assert cubic(lo) < 0 < cubic(hi)
t,T = (7*x/(x+2) for x in (lo,hi))
# 2cos(4pi/7) = 3x-x^3 for x=2cos(pi/7).
lam = 1+(3*lo-hi**3)/lo
assert lam > F(1,2) and lam*t/7 > F(1,4)
assert 2-hi > F(2,5)**2
assert T*(1+2/lo**4)/F(9,10)**3 < F(11,2)
assert F(9,10)*T < 3 and F(11,6)**3 < 7
assert 7**4*(2*T/7)**160 < 1
z=F(1,1352)
assert z-676*z*z == F(1,2704)
assert 13*z < F(1,4) and 4*13**2==676

# A common slot must witness separation. Each tag has a first block and two bins.
C=[(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]
def sep(a,b):
    return (a-b)%7 in (2,3,4,5)

assert all(any(map(sep,x,y)) for x,y in combinations(C,2))
n=6
m=[(t**i).__floor__().bit_length()-1 for i in range(n+1)]
assert all(2**k<=t**i<=T**i<2**(k+1) for i,k in enumerate(m))
q=[2**(j-i) for i,j in zip(m,m[1:])]
groups=defaultdict(dict)
for x in product(*(range(r) for r in q)):
    a,b=[x[i]*q[i+1]+x[i+1] for i in (2,4)]
    groups[x[:2],a//10,b//10][x]=C[a%10]+C[b%10]+(0,0)

tested=0
for table in groups.values():
    for x,y in combinations(table,2):
        assert any(i==j and sep(a,b) for i,j,a,b in zip(x,y,table[x],table[y]))
        tested+=1
    originals=set(table.values())
    assert len(originals)==len(table)
    recovered={v:[0]*n for v in originals}
    for j in (0,1):
        shifted={tuple((a+((i>>j)&1))%7 for a,i in zip(v,x)) for x,v in table.items()}
        assert len(shifted)==len(table)
        for w in shifted:
            v,=[v for v in originals if all((b-a)%7 in (0,1) for a,b in zip(v,w))]
            for k in range(n):
                recovered[v][k] |= ((w[k]-v[k])%7)<<j
    assert {tuple(x):v for v,x in recovered.items()} == table
print(2**m[-1], "schedules,",len(groups),"tags,",tested,"same-tag pairs")
print("Exact constants and all three-code reconstructions passed")
