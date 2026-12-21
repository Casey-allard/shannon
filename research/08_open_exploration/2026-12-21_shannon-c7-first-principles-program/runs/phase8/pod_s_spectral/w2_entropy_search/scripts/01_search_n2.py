#!/usr/bin/env python3
r"""Search extreme points / low-entropy feasible points in P_2 = {p>=0, sum1, p_hat=0 on B^2\{0}}."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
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
        cr=[]; sr=[]
        for c in coords:
            ang=2*math.pi*sum(k[j]*c[j] for j in range(n))/7
            cr.append(math.cos(ang)); sr.append(math.sin(ang))
        rows.append(cr); rows.append(sr)
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1)), coords
def entropy(p):
    p=p[p>1e-15]
    return float(-np.sum(p*np.log(p)))
A,b,coords=build_A(2); N=49
target=(2/3)*2*math.log(7)
print('target H<',target,'uniform',2*math.log(7),flush=True)
rng=np.random.default_rng(12345)
best=None; bestp=None; rows=[]
# random LP objectives of several types
objs=[]
for t in range(300):
    if t%3==0:
        c=rng.normal(size=N)
    elif t%3==1:
        c=rng.choice([-1.0,0.0,1.0],size=N, p=[0.3,0.4,0.3])
    else:
        # sparse negative objective to favor concentrated solutions? maximize c
        c=rng.normal(size=N); c[rng.choice(N,size=20,replace=False)]+=3.0
    res=linprog(-c, A_eq=A, b_eq=b, bounds=(0,None), method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-12]=0
    H=entropy(p); supp=tuple(np.flatnonzero(p>1e-9).tolist())
    rows.append({'H':H,'supp_size':len(supp),'supp':list(supp)})
    if best is None or H<best:
        best=H; bestp=p.copy()
        print('new best random',best,'supp',supp,flush=True)
# local entropy descent via smoothed linearization
starts=[]
for _ in range(100):
    p=rng.dirichlet(np.ones(N))
    # project onto face by solving LP? just take random LP vertex as start
    c=rng.normal(size=N); res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if res.success: starts.append(res.x)
starts.append(bestp)
for it,p0 in enumerate(starts):
    p=np.maximum(p0,1e-12); p=p/p.sum()
    for k in range(20):
        eps=1e-6
        g=-(np.log(p+eps)+1.0)
        res=linprog(g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if not res.success: break
        q=res.x; q[q<1e-12]=0
        Hq=entropy(q); Hp=entropy(p)
        if Hq<Hp-1e-12:
            p=q
        else:
            break
    p=p[p>1e-12]
    H=entropy(p)
    if H<best:
        # reconstruct full vector
        print('local new best',H,flush=True)
    # compare via separate full recompute not stored; skip
# sort random best
rows.sort(key=lambda r:r['H'])
print('random best H',rows[0], 'count',len(rows));
out={'n':2,'target':target,'uniform_H':2*math.log(7),'best_random':rows[:10],
     'best_H':best,'best_support':np.flatnonzero(bestp>1e-9).tolist(),
     'best_p':bestp.tolist()}
json.dump(out,open(OUT/"01_search_n2.json","w"),indent=2)
print('saved',OUT/"01_search_n2.json")
