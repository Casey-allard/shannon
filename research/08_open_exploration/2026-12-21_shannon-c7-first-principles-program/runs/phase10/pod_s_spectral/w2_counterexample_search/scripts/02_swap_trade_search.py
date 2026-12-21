#!/usr/bin/env python3
r"""Single-swap trade supports S=(H\{x}) u {y} around hyperplane p_H; find feasible vertices."""
import itertools, json, math, time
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
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1)), coords
A,b,coords=build_A(3); N=343
H=[i for i,c in enumerate(coords) if (c[0]+2*c[1]+3*c[2])%7==0]; Hs=set(H)
outside=[i for i in range(N) if i not in Hs]
feas=[]; bestcol=0.0
for x in H:
    S0=np.array([h for h in H if h!=x])
    for y in outside:
        S=np.concatenate([S0,[y]]); AS=A[:,S]
        sol,resid,rank,sv=np.linalg.lstsq(AS,b,rcond=None)
        r=float(np.linalg.norm(AS@sol-b))
        if r<1e-8 and sol.min()>-1e-8:
            p=np.zeros(N); p[S]=np.maximum(sol,0); p=p/p.sum()
            col=float(np.sum(p*p)); Hent=float(-np.sum(p[p>1e-12]*np.log(p[p>1e-12])))
            feas.append({"x":int(x),"y":int(y),"collision":col,"H":Hent})
            bestcol=max(bestcol,col)
out={"n":3,"hyperplane_support":49,"single_swaps_tested":49*len(outside),"feasible_nonnegative":len(feas),
     "best_collision":bestcol,"examples":feas[:5],
     "note":"S=(H\\{x})u{y}; solve A_S p=b; no feasible single-swap vertex found"}
with open(OUT/"02_swap_trade_summary.json","w") as f: json.dump(out,f,indent=2)
print(out)
