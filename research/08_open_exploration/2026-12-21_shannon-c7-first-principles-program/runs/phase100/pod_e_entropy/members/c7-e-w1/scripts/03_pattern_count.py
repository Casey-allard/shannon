#!/usr/bin/env python3
"""Count low-weight violation patterns T with pair-mass<c for each B, and nullspace dims."""
import sys, json, itertools, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
U=float(L.U); OUT=MEM/'outputs'
rep=json.load(open(OUT/'01_build_B.json'))
def pairs_of(D,wt,z):
    # group rows into pm pairs by sorted index using tuple
    nz=np.flatnonzero(wt>0)
    mp={}
    for i in nz:
        key=tuple((D[i]%7).tolist())
        mp[key]=int(i)
    pairs=[]; used=set()
    for i in nz:
        if int(i) in used: continue
        key=tuple((D[i]%7).tolist()); neg=tuple(((-D[i])%7).tolist())
        assert neg in mp, 'no neg partner'
        j=mp[neg]
        used.add(int(i)); used.add(int(j))
        assert i!=j
        pairs.append((int(i),int(j)))
    return pairs
for tag in ('n21','n24new','n30new'):
    D=np.load(OUT/f'D_{tag}.npy').astype(np.int64)%7
    wt=np.load(OUT/f'wt_{tag}.npy').astype(np.int64)
    p=U**wt.astype(np.float64); Z=p.sum(); p=p/Z
    d=rep[tag]['dimW']; piv=rep[tag]['pivW']; z=D[:,piv]%7
    print('===',tag,'d',d,'D',len(D),'Z',Z)
    # rank by weight cutoff
    for W in range(1, int(wt.max())+1):
        sel=(wt>0)&(wt<=W)
        if sel.sum()==0: continue
        r,_=L.rank_rows(z[sel])
        print(' W',W,'nrows',int(sel.sum()),'rank',r)
        if r==d: Wstar=W; break
    pairs=pairs_of(D,wt,z)
    selpairs=[(a,b,int(wt[a])) for a,b in pairs if wt[a]<=Wstar]
    print(' Wstar',Wstar,'pairs<=Wstar',len(selpairs))
    from collections import Counter
    print(' pair weight hist',Counter(w for _,_,w in selpairs))
    masses=[float(p[a]+p[b]) for a,b,_ in selpairs]
    for c in (0.06818,0.07):
        # DFS count patterns with sum<c, and nullspace dim distribution (rank of remaining reps)
        reps=z[[a for a,b,w in selpairs]]
        P=len(selpairs); count=[0]; kdist=Counter(); totalw=[0]
        # order pairs by mass ascending for pruning? subsets order irrelevant; use recursive
        idx=np.argsort(masses)
        masses_s=[masses[i] for i in idx]; reps_s=reps[idx]
        # precompute suffix? do recursive over index with remaining sum
        # to avoid huge, count all subsets via recursive pruning and rank check
        t0=time.time()
        def rec(start, cur, chosen):
            # check rank of nonchosen reps
            mask=[i for i in range(P) if i not in chosen]
            if mask:
                r,_=L.rank_rows(reps_s[mask])
            else: r=0
            k=d-r
            if k>=1:
                count[0]+=1; kdist[k]+=1; totalw[0]+=(7**k-1)//6
            for j in range(start,P):
                if cur+masses_s[j] < c:
                    chosen.add(j); rec(j+1,cur+masses_s[j],chosen); chosen.remove(j)
        rec(0,0.0,set())
        print(' c',c,'patterns with Z!=0',count[0],'kdist',dict(sorted(kdist.items())),'total projective w',totalw[0],'sec',round(time.time()-t0,2),flush=True)
