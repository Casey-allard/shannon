import itertools
from collections import defaultdict

def canon_triple(pts, n):
    # pts: tuple of 3 tuples (for n coords), canonical under signed permutation + translation: subtract pts[0] and sort by coords? 
    # here anchor: subtract pts[0], then B_n canonical via sorted multiset of abs coordinate triples? 
    # B_n acts as signed perms: on 3 points simultaneously. canonical: for each coordinate look at the triple of values
    # and canonicalize under sign flip + sort cycles? We'll brute over sign patterns 2^n and perms n! for n<=4.
    perms=list(itertools.permutations(range(n)))
    best=None
    # build arrays
    for p in perms:
        for sg in itertools.product([1,-1], repeat=n):
            arr=[tuple(sg[i]*pt[p[i]] for i in range(n)) for pt in pts]
            # then sort the 3 ordered vectors lexicographically to canonicalize S3 (points labels)
            arr=tuple(sorted(arr))
            if best is None or arr<best: best=arr
    return best

def canonical_pair(x,y,n):
    pts=[(0,)*n,x,y]
    # all S3 relabelings: for each permutation of pts, reanchor at its first point then B_n
    best=None
    for perm in itertools.permutations(range(3)):
        p0=pts[perm[0]]
        rel=[tuple(pts[perm[i]][j]-p0[j] for j in range(n)) for i in range(3)]
        c=canon_triple(rel,n)
        if best is None or c<best: best=c
    return best

for n in (3,4):
    V=list(itertools.product(range(-3,4), repeat=n))
    def isadj(x): return all(abs(c)<=1 for c in x) and any(c!=0 for c in x)
    A=[x for x in V if not isadj(x)]
    S=set()
    for x in A:
        for y in A:
            S.add(canonical_pair(x,y,n))
    print("n",n,"triple-shape orbits:",len(S))
