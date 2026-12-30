"""Exhaustively check ordered pruning, including rejected blockers."""
from fractions import Fraction
from itertools import product
from math import cos, log, pi, sqrt

def check(q, C, L):
    n = len(C[0])
    G = list(product(range(q), repeat=n))
    def near(x,y):
        return all((a-b)%q in (0,1,q-1) for a,b in zip(x,y))
    copies = [{tuple((a+b)%q for a,b in zip(x,t)) for x in C} for t in G]
    V = [{x for x in G if any(near(x,y) for y in B)} for B in copies]
    freq = dict.fromkeys(G,0)
    for shifts in product(range(len(G)),repeat=L):
        D,blocked = set(),set()
        for i in shifts:
            D.update(copies[i]-blocked)
            blocked.update(V[i])
        assert all(x==y or not near(x,y) for x in D for y in D)
        for x in D:
            freq[x]+=1
    v = Fraction(len(V[0]),len(G))
    assert len(set(freq.values()))==1
    assert Fraction(sum(freq.values()),len(G)**L)==len(C)*(1-(1-v)**L)/v
    print(q,C,L,"density",v,"mean",float(len(C)*(1-(1-v)**L)/v))

check(7,[(0,),(2,)],4)
check(7,[(0,0),(2,1),(4,0)],3)
check(5,[(0,0),(1,2),(2,4),(3,1),(4,3)],2)
T=7/(1+1/cos(pi/7))
b=log(7/3)
p=2*log(3*T/7)/b
assert abs(log(T)-p*b/2-b)<1e-12
print("slope",p,"midpoint root",sqrt(7*T/3))
