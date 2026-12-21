#!/usr/bin/env python3
"""Search r-removal LNS augmentations of seed 367 using exact small-subproblem MIS."""
import numpy as np, itertools, json, sys, time
from collections import Counter, defaultdict
with open("seed_d5_M367.txt") as f:
    pts=[[int(x) for x in l.split()] for l in f if l.strip()]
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
offs_set=set(map(tuple,offs.tolist()))
def adjacent(a,b):
    d=(dig[a]-dig[b])%7
    return tuple(int(x) for x in d) in offs_set
tight=np.zeros(N,dtype=np.int32)
for p in range(n):
    nb=((dig[idx[p]]+offs)%7)@pow7
    tight[nb]+=1
nonS=np.nonzero(~inS)[0]
by_set=defaultdict(list)
for u in nonS:
    if tight[u]<=5:
        nb=((dig[u]+offs)%7)@pow7
        T=tuple(sorted(int(x) for x in nb if inS[x]))
        by_set[T].append(int(u))
sing={T[0]:set(lst) for T,lst in by_set.items() if len(T)==1}
pair={T:set(lst) for T,lst in by_set.items() if len(T)==2}
triple={T:set(lst) for T,lst in by_set.items() if len(T)==3}
print("sets: sing",len(sing),"pair",len(pair),"triple",len(triple),flush=True)
def max_indep_set(verts):
    """exact MIS on small induced subgraph via recursion with bitset."""
    verts=sorted(verts); k=len(verts)
    if k==0: return []
    # adjacency bitmasks
    adjm=[0]*k
    for a in range(k):
        for b in range(a+1,k):
            if adjacent(verts[a],verts[b]):
                adjm[a]|=1<<b; adjm[b]|=1<<a
    best=[0]
    bestset=[[]]
    def rec(cands, chosen, banned):
        # cands bitmask, chosen indices list
        if chosen+bin(cands).count('1') <= len(bestset[0]): return
        if cands==0:
            if len(chosen)>len(bestset[0]): bestset[0]=list(chosen)
            return
        # pick lowest bit
        v=(cands & -cands).bit_length()-1
        # include v
        rec(cands & ~(adjm[v] | (1<<v)), chosen+[v], 0)
        # exclude v
        rec(cands & ~(1<<v), chosen, 0)
    rec((1<<k)-1, [], 0)
    return [verts[i] for i in bestset[0]]

def free_set(R):
    """R: sorted tuple of S indices. Return set of non-S vertices whose S-neighbors subset R."""
    R=tuple(sorted(R)); out=set()
    for r in range(1,len(R)+1):
        for T in itertools.combinations(R,r):
            if r==1: out |= sing.get(T[0],set())
            elif r==2: out |= pair.get(T,set())
            elif r==3: out |= triple.get(T,set())
    return out

if __name__ == "__main__":
    # exhaustive r=3 candidates: only triples that could give free>=4
    # sample many random triples
    rng=np.random.default_rng(123)
    Sids=[int(x) for x in idx]
    trials=400000
    t0=time.time(); cand=0; bestgain=0
    for t in range(trials):
        R=tuple(int(x) for x in rng.choice(Sids,size=3,replace=False))
        F=free_set(R)
        if len(F)>=4:
            cand+=1
            mis=max_indep_set(F)
            if len(mis)>bestgain:
                bestgain=len(mis)
            if len(mis)>=4:
                print("FOUND r=3 augmentation", R, "free", len(F), "mis", len(mis), mis, flush=True)
                json.dump({"removed":[int(x) for x in R],"free":[int(x) for x in F],"mis":[int(x) for x in mis]}, open("aug_r3.json","w"))
                break
    print("trials",trials,"cand_free>=4",cand,"best MIS",bestgain,"time",round(time.time()-t0,1),flush=True)
