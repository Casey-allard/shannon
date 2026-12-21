#!/usr/bin/env python3
"""Maximize collision sum p^2 and minimize entropy over P_2 samples (n=2)."""
import itertools, json, math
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
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1))
A,b=build_A(2); N=49; rng=np.random.default_rng(5)
bestcol=0.0; bestH=99.0; bestpc=None; bestph=None; verts=[]
for t in range(400):
    c=rng.normal(size=N)
    res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-11]=0; verts.append(p)
    col=float(np.sum(p*p)); H=float(-np.sum(p[p>0]*np.log(p[p>0])))
    if col>bestcol: bestcol=col; bestpc=p.copy()
    if H<bestH: bestH=H; bestph=p.copy()
p=verts[0].copy()
for it in range(50):
    res=linprog(-2*p,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: break
    q=res.x; q[q<1e-11]=0; col=float(np.sum(q*q))
    if col>bestcol: bestcol=col; bestpc=q.copy()
    p=q
p=np.maximum(bestph,1e-12); p=p/p.sum()
for it in range(50):
    eps=1e-6; g=-(np.log(p+eps)+1)
    res=linprog(g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: break
    q=res.x; q[q<1e-11]=0; Hq=float(-np.sum(q[q>0]*np.log(q[q>0])))
    if Hq<bestH-1e-12: bestH=Hq; bestph=q.copy(); p=np.maximum(q,1e-12); p=p/p.sum()
    else: break
out={'n':2,'target_entropy':(2/3)*2*math.log(7),'target_collision':7**(-4/3),
     'max_collision_sample':bestcol,'min_entropy_sample':bestH,
     'best_collision_p':bestpc.tolist(),'best_entropy_p':bestph.tolist(),
     'collision_below_target':bestcol<7**(-4/3),'entropy_above_target':bestH>(2/3)*2*math.log(7)}
with open(OUT/"03_collision_n2.json","w") as f: json.dump(out,f,indent=2)
print({k:v for k,v in out.items() if not k.endswith('_p')})
