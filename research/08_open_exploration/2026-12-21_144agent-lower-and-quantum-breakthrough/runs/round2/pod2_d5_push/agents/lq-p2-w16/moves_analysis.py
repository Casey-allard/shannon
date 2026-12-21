#!/usr/bin/env python3
"""Exact small-neighborhood improvement analysis around seed d5 M367."""
import numpy as np, itertools, json, time
from collections import Counter, defaultdict
pts=[]
for line in open("seed_d5_M367.txt"):
    s=line.split()
    if s: pts.append([int(x) for x in s])
pts=np.array(pts,dtype=np.int64); n=len(pts)
pow7=np.array([7**i for i in range(5)],dtype=np.int64)
idx=pts@pow7
N=16807
inS=np.zeros(N,dtype=bool); inS[idx]=True
dig=np.zeros((N,5),dtype=np.int64)
for j in range(5): dig[:,j]=(np.arange(N)//pow7[j])%7
offs=[]
for o in itertools.product([0,1,6],repeat=5):
    if any(o): offs.append(o)
offs=np.array(offs,dtype=np.int64)
# S-neighbor lists for all non-S vertices
Sneigh=[None]*N
tight=np.zeros(N,dtype=np.int32)
for p in range(n):
    nb=((dig[idx[p]]+offs)%7)@pow7
    tight[nb]+=1
# compute S-neighbor sets for non-S with tight<=4 by checking adj
nonS=np.nonzero(~inS)[0]
for u in nonS:
    if tight[u]<=4:
        nb=((dig[u]+offs)%7)@pow7
        Sneigh[u]=tuple(sorted(int(x) for x in nb if inS[x]))
        assert len(Sneigh[u])==tight[u]
print("tight dist", sorted(Counter(tight[~inS].tolist()).items()))
# r=1: check each non-S u with tight 1: removing its neighbor -> free vertices = those with N_S ⊆ {v}
by_set=defaultdict(list)
for u in nonS:
    if Sneigh[u] is not None:
        by_set[Sneigh[u]].append(int(u))
# For removal set R, free vertices = union over subsets T⊆R of by_set[T] (T nonempty non-S; note tight0 none)
# r=1:
best1=0
for T,lst in by_set.items():
    if len(T)==1:
        free=len(lst)  # those become free
        if free>best1: best1=free
print("r=1 max free count:", best1, "(need >=2 to augment by swapping 1)")
# r=2 exact over pairs of S vertices
pair_free=Counter()
for T,lst in by_set.items():
    if len(T)==1: continue
    if len(T)==2:
        pair_free[T]+=len(lst)
# also single-neighbor vertices contribute to any pair containing their unique neighbor
sing=defaultdict(int)
for T,lst in by_set.items():
    if len(T)==1:
        sing[T[0]]+=len(lst)
Slist=[int(x) for x in idx]
best2=0; arg2=None
for i in range(n):
    vi=Slist[i]
    for j in range(i+1,n):
        vj=Slist[j]
        key=(vi,vj) if vi<vj else (vj,vi)
        f=pair_free.get(key,0)+sing[vi]+sing[vj]
        if f>best2: best2=f; arg2=key
print("r=2 max free count:", best2, "at", arg2, "(need >=3)")
# count pairs with free>=3
cnt=0
for i in range(n):
    vi=Slist[i]
    for j in range(i+1,n):
        vj=Slist[j]
        key=(vi,vj) if vi<vj else (vj,vi)
        f=pair_free.get(key,0)+sing[vi]+sing[vj]
        if f>=3: cnt+=1
print("pairs with >=3 free:", cnt)
# distribution of free counts for pairs (top)
top=Counter()
for i in range(n):
    vi=Slist[i]
    for j in range(i+1,n):
        vj=Slist[j]
        key=(vi,vj) if vi<vj else (vj,vi)
        f=pair_free.get(key,0)+sing[vi]+sing[vj]
        top[min(f,5)]+=1
print("pair free dist (capped 5):", top)
# r=3 random sampling: compute free count = sum over subsets of R by_set
rng=np.random.default_rng(1)
best3=0
for trial in range(200000):
    R=rng.choice(n,size=3,replace=False)
    vs=[Slist[x] for x in R]
    # free = sum over nonempty T subset of vs by_set[T]
    f=0
    for r in range(1,4):
        for T in itertools.combinations(sorted(vs),r):
            f+=len(by_set.get(T,()))
    if f>best3: best3=f
print("r=3 random max free:", best3, "(need >=4)")
