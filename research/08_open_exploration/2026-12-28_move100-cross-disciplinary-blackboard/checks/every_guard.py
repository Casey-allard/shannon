"""Exact checks of every singleton deletion on a small translated packing."""
from itertools import product, combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("enable assertions")

F = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]


def defects(x,y):
    return [j for j,(a,b) in enumerate(zip(x,y)) if (a-b)%7 not in (0,1,6)]


def shift(s):
    return [tuple((x+y)%7 for x,y in zip(v,s)) for v in F]


assert all(defects(x,y) for x,y in combinations(F,2))
cross = [sum(not defects(x,y) for x in F for y in shift(s))
         for s in product(range(7),repeat=2)]
assert sum(cross)==len(F)**2*9
B = shift(divmod(cross.index(max(cross)),7))
k = 5
n = k+3
free = set(product((0,3),repeat=k))
tasks = []
for i in range(k):
    x = min(t for t in free if t[i]==0 and t[:i]+(3,)+t[i+1:] in free)
    y = x[:i]+(3,)+x[i+1:]
    free.difference_update((x,y))
    tasks.append((x,y))
tasks.extend((x,x) for x in sorted(free)[:3])
for size in (1,2):
    C = {}
    for i,headers in enumerate(tasks):
        for bit,body in enumerate((F,B)):
            for v in body:
                for offset in range(size):
                    t = list(headers[bit]+v)
                    if i<k:
                        t.append(0)
                    else:
                        t.insert(i,3*bit)
                    t[i] += offset
                    C[tuple(t)] = i
    assert len(C)==2*n*len(F)*size
    jumps = Counter()
    adjacent = Counter()
    for x,y in combinations(C,2):
        bad = defects(x,y)
        if not bad:
            assert size==2 and C[x]==C[y]
            i = C[x]
            assert [j for j in range(n) if x[j]!=y[j]]==[i]
            adjacent[i]+=2
        if len(bad)==1:
            jumps[bad[0]]+=2
    assert all(jumps[i]>=2*max(cross)*size**2 for i in range(n))
    assert all(adjacent[i]*n==len(C)*(size-1) for i in range(n))
    print(n,"sites,",len(C),"words, every erasure checked, cross maximum",max(cross))
