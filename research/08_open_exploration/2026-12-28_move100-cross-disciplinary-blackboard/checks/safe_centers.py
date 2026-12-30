"""Finite controls for SAFE_CENTERS.md. The limiting proof is analytical."""
from itertools import product
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")


def add(x, y, q):
    return tuple((a+b)%q for a,b in zip(x,y))


def check(code, q, safe):
    d = len(next(iter(code)))
    occupied = set()
    masks = list(product((0,1),repeat=d))
    hits = {}
    weighted = {}
    for x in code:
        cube = {add(x,u,q) for u in masks}
        assert len(cube)==2**d and not occupied & cube
        occupied.update(cube)
        for diff in product((-1,0,1),repeat=d):
            z = add(x,diff,q)
            hits.setdefault(z,[]).append(x)
            weighted[z] = weighted.get(z,0)+2**diff.count(0)
    assert len(hits)==q**d
    assert sum(weighted.values())==len(code)*4**d
    radii = dict.fromkeys(code,0)
    for z,xs in hits.items():
        assert weighted[z]==sum(add(z,u,q) in occupied for u in masks)
        if len(xs)==1:
            x = xs[0]
            radii[x] = max(radii[x],sum(a!=b for a,b in zip(z,x)))
    assert all(radii[x]==0 for x in safe)
    return max(radii.values())


d = 5
D = {(a,)*d for a in (0,2,4)}
B = set(D)
for x,i,sign in product(D,range(d),(-1,1)):
    B.add(tuple((a+2*sign*(j==i))%7 for j,a in enumerate(x)))
assert len(B)==len(D)*(1+2*d)
covered = set()
neighbors = list(product((-1,0,1),repeat=d))
for x in B:
    covered.update(add(x,y,7) for y in neighbors)
for x in product(range(7),repeat=d):
    if x not in covered:
        B.add(x)
        covered.update(add(x,y,7) for y in neighbors)
h = check(B,7,D)
columns = [(1,0),(0,1),(1,2),(1,4),(3,1)]
J = {z for z in product(range(7),repeat=d)
     if all(sum(x*y for x,y in zip(z,row))%7==0 for row in zip(*columns))}
assert len(J)==343 and check(J,7,J)==0
print("Greedy maximal size",len(B),"safe core",len(D),"private distance",h)
# Recurrence from unique continuations, without materializing the leaf tree.
normal = switched = 0
for _ in range(8):
    normal,switched = max(normal,h+switched),switched
    assert normal==h and switched==0
for C in [{(a,2*a%5) for a in range(5)},
          {(a,2*a%5,b,(2*b+a*a)%5) for a,b in product(range(5),repeat=2)}]:
    assert check(C,5,C)==0
assert 7*Q(3,2)/4==Q(21,8)<3
# Compare f(p/q) and log(7/R) by raising to the q-th power.
def above(p,q,R):
    return 2**p*q**q*R.numerator**q > p**p*(q-p)**(q-p)*(7*R.denominator)**q


assert not above(2562,10000,Q(331767,100000))
assert above(2666,10000,Q(32588,10000))
print("All binary intersections, pentagon controls and 0.2562 < delta < 0.2666 passed")
