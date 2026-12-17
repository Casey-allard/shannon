import itertools
from collections import defaultdict
from arith_common import *
reps,Ds,rows,rhs=build_system(3)
from itertools import permutations, product
orb_of={c:i for i,c in enumerate(reps)}
def canon_orbit(v):
    c=canon_class(v)
    for k in range(3): c=min(c, canon_class(tuple((2**k*x)%7 for x in c)))
    return c
par=list(range(len(reps)))
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
def union(a,b):
    a=find(a); b=find(b)
    if a!=b: par[b]=a
for i,xi in enumerate(reps):
    for sg in product([1,-1],repeat=3):
        for pm in permutations(range(3)):
            w=tuple((sg[j]*xi[pm[j]])%7 for j in range(3))
            union(i, orb_of[canon_orbit(w)])
groups=defaultdict(list)
for i in range(len(reps)): groups[find(i)].append(i)
for gi,(k,vs) in enumerate(groups.items()):
    types=set()
    for i in vs:
        t=tuple(sorted(min(x,7-x) for x in reps[i] if x!=0))
        types.add(t)
    print("orbit",gi,"size",len(vs),"types",types)
    print("   reps",[reps[i] for i in vs][:12])
# also check: for each group, which of the three Galois components are in same W-orbit of classes