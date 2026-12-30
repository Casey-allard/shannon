"""Finite controls for GRID_SUPPLY.md. No long tails are materialized."""
from itertools import product, combinations
from math import comb
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")


def close(z):
    return z%7 in (0,1,6)


T = (-1,0,1)
assert max(sum(close(a+b+c) for a,b in product(T,repeat=2)) for c in range(7))==7
assert 7*7**8 < 9**8
assert 9**12 * 14**26 > 25**26
J = comb(880,400)*comb(640,400)
assert J*14**1760 > 9*25**1760


def inspect(u,v,pad):
    if any(not close(a) for a in u+v):
        return False
    if any(not close(z[0]+sign*z[1]) for z in (u,v) for sign in (-1,1)):
        return False
    return all(close(a) for a in (3*sum(u+v),sum(u)-sum(v))) and (
        not pad or close(u[1]+v[1]))


for pad in (False,True):
    accepted = set()
    for z in product(range(-3,4),repeat=4):
        if inspect(z[:2],z[2:],pad):
            accepted.add(z)
    expected = {(0,)*4}
    for i,j,s in product(range(2),range(2),(-1,1)):
        if pad and i==j==1:
            continue
        z = tuple(s*int(a in (i,2+j)) for a in range(4))
        expected.add(z)
        for delta in (s,2*s,3*s):
            assert all(close(z[a]+z[b+2]-delta*int((a,b)==(i,j)))
                       for a,b in product(range(2),repeat=2))
        assert not close(z[i]+z[j+2])
    assert accepted == expected

assert all(not(close(a-b) and close(a+b)) for a,b in product((-1,1),repeat=2))
partitions = [(0,0,1,1),(0,1,0,1)]
for i,j in combinations(range(4),2):
    colors = next(p for p in partitions if p[i]!=p[j])
    for a,b in product((-3,-2,-1,1,2,3),repeat=2):
        signs = {colors[i]:1 if a>0 else -1,colors[j]:1 if b>0 else -1}
        for t,d in enumerate([a if l==i else b if l==j else 0 for l in range(4)]):
            assert close(signs[colors[t]]*(1+int(t in (i,j)))-d)

P = [[Q(1,2),Q(1,2),0],[0,Q(1,2),Q(1,2)],[Q(1,2),0,Q(1,2)]]
for a in product((Q(0),Q(1,3),Q(1)),repeat=3):
    deficit = [max(0,1-2*sum(x*(1-y) for x,y in zip(row,a))) for row in P]
    assert sum(x*x for x in deficit) <= sum(x*x for x in a)
print("Grid differences, padding, selector checks, tail margin and deletion control passed")
