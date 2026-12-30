"""Finite algebraic controls. Does not numerically infer an asymptotic exponent."""
from itertools import product, combinations
from fractions import Fraction
from math import prod
from collections import Counter

def step(x, y, q):
    return tuple((i-j)%q for i,j in zip(x,y))

def sep(x,y,q,d):
    return any(min(i,q-i) >= d for i in step(x,y,q))

def fit(x,y):
    return prod((1-4*d*d) for d in step(x,y,7))%7

pts=list(product(range(7),repeat=3))
assert all((fit(x,(0,0,0))==0)==sep(x,(0,0,0),7,3) for x in pts)
line=[(x,2*x%7,3*x%7) for x in range(7)]
assert all(fit(x,y)==(x==y) for x,y in product(line,repeat=2))
assert all(fit((i,),(j,))==1 for i,j in [(0,0),(6,6)])
# For r=100 and n=261 the split is strictly below the mean.
counts=[1]
for _ in range(100):
    out=[0]*(len(counts)+6)
    for i,b in enumerate(counts):
        for j in range(7):
            out[i+j]+=b
    counts=out
assert sum(counts)==7**100 and 2*sum(counts[:262])<7**100
# Exact orthogonality by the seven-cyclotomic relation.
def energy(A,q):
    return sum(k*k for k in Counter(step(x,y,q) for x,y in product(A,repeat=2)).values())
def trace4(A,L,q):
    c=Counter()
    for d,v in Counter(step(x,y,q) for x,y in product(A,repeat=2)).items():
        for h,t in Counter(step(x,y,q) for x,y in product(L,repeat=2)).items():
            c[sum(i*j for i,j in zip(d,h))%q]+=v*t
    return [c[i] for i in range(q)]
for q in [5,7]:
    A=[(i,2*i%q) for i in range(q)]
    L=[(-2*i%q,i) for i in range(q)]
    assert all(sep(x,y,q,2) for x,y in combinations(A,2))
    assert all(sep(x,y,q,3 if q==7 else 2) for x,y in combinations(L,2))==(q==5)
    assert trace4(A,L,q)==[q**4]+[0]*(q-1)
    assert energy(A,q)==energy(L,q)==q**3
    print(q,'line waves, normalized product',Fraction(q**2*sum(not sep(x,y,q,3 if q==7 else 2) for x,y in product(L,repeat=2)),q**3))
# Finite positive example with both sets separated on seven letters.
A=[(0,0,0),(2,0,0),(4,0,0),(0,2,0),(0,0,2)]
c=trace4(A,line,7)
assert len(set(c[1:]))==1
assert (c[0]-c[1])**2<=len(A)**3*343*energy(line,7)
print('Fourier rectangle trace',Fraction(c[0]-c[1],343**2))
