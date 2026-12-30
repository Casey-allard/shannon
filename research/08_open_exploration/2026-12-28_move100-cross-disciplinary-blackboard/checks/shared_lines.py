"""Exact controls for SHARED_LINES.md. The uniform estimates are analytical."""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("enable assertions")


def adj(i,j,n):
    return (i-j)%n in (1,n-1)


def check(n):
    z=range(n)
    pairs=list(combinations(z,2))
    labels=[(i,) for i in z]+pairs
    top=(n-1)//2
    for a in pairs:
        neighbors={j for i in a for j in z if adj(i,j,n)}
        # Three distinct roots give a nonsingular Vandermonde on -top,0,top.
        assert len({(j*top)%n for j in neighbors})>=3
        for b in labels:
            if neighbors.intersection(b):
                assert any(adj(i,j,n) for i,j in product(a,b))
        for b in pairs:
            assert len({(i+j)%n for i,j in product(a,b)})>=3
            if n==5 or (not adj(*a,n) and not adj(*b,n)):
                assert any(i==j or adj(i,j,n) for i,j in product(a,b))
    # Label refinement by matching two halves of a circle of unit mass.
    for row in combinations_with_replacement(z,6):
        if any(row.count(i)>3 for i in z):
            continue
        assert all(row[i]!=row[i+3] for i in range(3))
    # Exact comparison of conditional identities on a non-product law.
    S=[x for x in product(z, repeat=3) if sum(x)%n in (0,1)]
    assert len(S)==2*n*n
    for i in range(3):
        assert all(sum(x[:i]+x[i+1:]==a for x in S)==2
                   for a in product(z,repeat=2))
    def energy(q):
        return sum(q(x[0],y[0])*all(a==b or adj(a,b,n)
                    for a,b in zip(x[1:],y[1:])) for x,y in product(S,repeat=2))/F(len(S)**2)
    def M(a,b):
        return int(a==b or adj(a,b,n))
    erased=energy(lambda a,b:1)
    hard=energy(M)
    t=F(1,5)
    assert energy(lambda a,b:(1-t)*M(a,b)+t)==(1-t)*hard+t*erased
    print(n,len(labels),"labels, modular support",len(S),"energy",hard)


check(5)
check(7)
assert all(not (i==j or adj(i,j,7)) for i,j in product((0,1),(3,4)))
