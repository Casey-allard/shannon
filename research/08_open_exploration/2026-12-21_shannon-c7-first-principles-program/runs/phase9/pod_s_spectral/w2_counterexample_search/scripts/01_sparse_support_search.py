#!/usr/bin/env python3
r"""Random sparse-support feasibility search in P2 and P3: solve A_S p_S=b by least squares."""
import itertools, json, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def build_A(n):
    N=7**n; coords=list(itertools.product(range(7), repeat=n)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B, repeat=n) if any(f)]
    seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=np.empty(N); sr=np.empty(N)
        for i,c in enumerate(coords):
            ang=2*math.pi*sum(k[j]*c[j] for j in range(n))/7
            cr[i]=math.cos(ang); sr[i]=math.sin(ang)
        rows.append(cr); rows.append(sr)
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1))
rng=np.random.default_rng(31337); out={}
for n,sizes,trials in [(2,[15,18,20,21,22,23,24,25],300),(3,[21,25,30,35,40,45,49,60,80,100,125],80)]:
    A,b=build_A(n); N=7**n; res={}
    for k in sizes:
        feas=0; bestres=1e9
        for t in range(trials):
            S=rng.choice(N,size=k,replace=False); AS=A[:,S]
            x,resid,rank,sv=np.linalg.lstsq(AS,b,rcond=None)
            r=float(np.linalg.norm(AS@x-b))
            if r<bestres: bestres=r
            if r<1e-7 and x.min()>-1e-7: feas+=1
        res[str(k)]={"trials":trials,"feasible_nonneg":feas,"best_residual":bestres}
        print("n",n,"k",k,"feas",feas,"bestres",bestres,flush=True)
    out[str(n)]=res
with open(OUT/"01_sparse_support_search.json","w") as f: json.dump(out,f,indent=2)
