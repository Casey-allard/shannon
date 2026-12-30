"""Exact finite identities behind the tree and shared-noise calculations."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def tree(q, shifts):
    return [(2*i, (s+2*j) % q) for i,s in enumerate(shifts) for j in (0,1)]


def difference(q, x, y):
    return tuple((b-a) % q for a,b in zip(x,y))


def cross_trees(q):
    # All differences between two independent depth-two binary trees.
    # Normalize the left translations by level. Only three relative shifts matter.
    moments = [Counter() for _ in range(3)]
    for root, a, b in product(range(q), repeat=3):
        left = tree(q,(0,0))
        right = [((x+root)%q,y) for x,y in tree(q,(a,b))]
        counts = Counter(difference(q,x,y) for x in left for y in right)
        for v,z in counts.items():
            for p in range(1,4):
                moments[p-1][v] += z**p
    mu = F(16,q**2)
    for v in product(range(q),repeat=2):
        assert moments[0][v] == q**3 * mu
        for p in (2,3):
            # The unabridged two-depth factor in (3), without a rate assumption.
            factor = 1+p*p*(q+F(q*q,4))
            assert moments[p-1][v] <= q**3 * mu**p * factor**(p-1)


def masks(q, code):
    n = len(code[0])
    t, z = F(3,4), F(11,10)
    for x in code:
        for bits in product(range(2),repeat=n):
            reading = [(a+b)%q for a,b in zip(x,bits)]
            total = 0
            for flags in product(range(2),repeat=n):
                k = sum(flags)
                value = 0
                for y in code:
                    if all(not flag or (r-a)%q in (0,1)
                           for r,a,flag in zip(reading,y,flags)):
                        value += z**sum(a!=b and flag for a,b,flag in zip(x,y,flags))
                total += t**k*(1-t)**(n-k)*value
            score = 0
            for y in code:
                v = [(delta*(2*bit-1))%q for delta,bit in zip(difference(q,x,y),bits)]
                score += prod(1 if a==0 else 1-t+t*z if a==1 else 1-t for a in v)
            assert total == score


for q in (5,7):
    cross_trees(q)
    masks(q,tree(q,(1,3)))
    # A coordinate spike for each of three axes, separated by two guard sites.
    origins = [(0,0),(0,2),(2,0)]
    spike = [a+tuple(2*int(i==j and bit) for j in range(3))
             for i,a in enumerate(origins) for bit in (0,1)]
    assert all(any(b not in (0,1,q-1) for b in difference(q,x,y))
               for x,y in product(spike,repeat=2) if x!=y)
    for i in range(3):
        assert difference(q,*spike[2*i:2*i+2]).count(2)==1
    for weights in product(range(3),repeat=q):
        mass = sum(weights)
        if not mass:
            continue
        p = [F(x,mass) for x in weights]
        edges = [(a,p[i-1]) for i,a in enumerate(p) if a+p[i-1]]
        assert sum(a*b/(a+b) for a,b in edges) == F(1,2)-sum(
            (a-b)**2/(4*(a+b)) for a,b in edges)
print('Two-tree moments, shared-noise masks, guarded pairs and one-site bias passed')

# At a common level exposing at most one old branch costs no relative mass.
for q in (5,7):
    for old in range(4):
        triples = [(0,)*old+v for v in product(range(q),repeat=3-old)]
        counts = Counter(((y-x)%q,(z-x)%q) for x,y,z in triples)
        assert max(counts.values())*q**min(2,3-old) == len(triples)
    B = 3 if q==7 else 2
    for l in range(5):
        ratios = [F(q**(b+c),B**(a+b+c)) for a in range(l+1)
                  for b in range(a+1) for c in range(b+1)]
        assert max(ratios) == F(q*q,B**3)**l
    for pts in combinations(range(q),3):
        for step in range(1,q):
            assert {(x+step)%q for x in pts} - set(pts)
print('Three-branch exposure and translation orbits passed')
