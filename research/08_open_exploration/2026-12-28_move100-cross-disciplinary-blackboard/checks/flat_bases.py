"""Exact finite controls for coordinate growth, spectrum and ternary radicals."""
from itertools import product
from fractions import Fraction as F
from math import log, cos, pi, exp

for p in (5, 7):
    G = list(product(range(p), repeat=2))
    N = len(G)
    C = {(x, 2*x % p) for x in range(p)}
    def shift(A, v, k=1):
        return {((x+k*v[0]) % p, (y+k*v[1]) % p) for x,y in A}

    for U in (C, C | shift(C,(1,0)) | shift(C,(1,0),-1)):
        u = F(len(U),N)
        loss = 0
        for v in G:
            plus, minus = shift(U,v), shift(U,v,-1)
            d = 3*len(U) - len(U | plus | minus)
            assert d <= 2*len(plus & U)+len(shift(U,v,2) & U)
            loss += d
        assert loss <= 3*N*u*len(U)
        # Exact spectral energy via additive quadruples.
        E = sum(len(C & shift(C,v))*len(U & shift(U,v)) for v in G)
        assert E == sum(len(shift(C,v) & U)**2 for v in G)
    for a,b in G:
        if a or b:
            assert sum((a*x+b*y)%p == 0 for x,y in product((-1,0,1),repeat=2)) <= 3

T = 7/(1+1/cos(pi/7))
b = log(7/3)
s = b/(4*(1-log(T)/(2*log(3.2588588840205))))
for a,t,c,l in ((2*s,s,.00509,.122), ((log(T)+b)/2,b/4,.03393,.048)):
    assert (a-b)*t/log(3) > c
    assert a+t-log(T)-l*log(7/T) > 0
assert (1-2*s/log(7))*log(T) < 2*s
assert exp(log(7)-2*s*log(3)/log(T)) < 3.182897
print("Growth, difference energy, pivot controls and rate margins OK")
