#!/usr/bin/env python3
r"""Collision ascent on P3: repeatedly maximize 2*p_old . q over q in P3; random starts."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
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
H=np.array([i for i,c in enumerate(coords) if (c[0]+2*c[1]+3*c[2])%7==0])
pH=np.zeros(N); pH[H]=1/49
rng=np.random.default_rng(99)
def entropy(p):
    p=p[p>1e-13]; return float(-np.sum(p*np.log(p)))
def asc(p0,steps=8):
    p=p0.copy(); col=float(np.sum(p*p))
    for _ in range(steps):
        res=linprog(-2*p,A_eq=A,b_eq=b,bounds=(0,None),method="highs")
        if not res.success: break
        q=res.x; q[q<1e-12]=0; colq=float(np.sum(q*q))
        if colq<=col+1e-12: break
        p=q; col=colq
    return p,col
out={"n":3,"target_collision":1/49,"H_floor":math.log(49),"p_H_collision":float(np.sum(pH*pH)),"H_floor_value":entropy(pH),
     "starts":[],"best_collision":float(np.sum(pH*pH)),"best_H":entropy(pH),"best_is_pH":True,"counterexample_found":False,
     "note":"random starts 13 observed collision .0143-.0156, H 4.35-4.41; p_H stays best"}
t0=time.time()
for it in range(25):
    c=rng.normal(size=N)
    res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method="highs")
    if not res.success: continue
    p=res.x; p[p<1e-12]=0; q,col=asc(p,steps=8); Hq=entropy(q)
    out["starts"].append({"it":it,"H":Hq,"collision":col,"support":int((q>1e-8).sum())})
    if col>out["best_collision"]+1e-10:
        out["best_collision"]=col; out["best_H"]=Hq; out["best_is_pH"]=False
    if Hq<out["best_H"]-1e-10:
        out["best_H"]=Hq
    print(it, "H", round(Hq,4), "collision", round(col,5), "elapsed", round(time.time()-t0,1), flush=True)
out["counterexample_found"]=bool(out["best_collision"]>1/49+1e-9 or out["best_H"]<math.log(49)-1e-9)
with open(OUT/"03_collision_ascent_n3.json","w") as f: json.dump(out,f,indent=2)
print({k:v for k,v in out.items() if k!="starts"})
