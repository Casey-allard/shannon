#!/usr/bin/env python3
r"""Search extreme points / low-entropy feasible points in P_3 = {p>=0, sum1, Fourier vanish on B^3\{0}}."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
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
        cr=np.empty(N); sr=np.empty(N)
        for i,c in enumerate(coords):
            ang=2*math.pi*sum(k[j]*c[j] for j in range(n))/7
            cr[i]=math.cos(ang); sr[i]=math.sin(ang)
        rows.append(cr); rows.append(sr)
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1))
def entropy(p):
    p=p[p>1e-14]
    return float(-np.sum(p*np.log(p)))
A,b=build_A(3); N=343
print('A',A.shape,'rank',np.linalg.matrix_rank(A),flush=True)
target=(2/3)*3*math.log(7)
print('target',target,'direct-sum H=ln49',math.log(49),flush=True)
rng=np.random.default_rng(20261224)
best=None; bestp=None; rows=[]
t0=time.time()
for t in range(120):
    if t%3==0: c=rng.normal(size=N)
    elif t%3==1: c=rng.choice([-1.0,0.0,1.0],size=N,p=[0.3,0.4,0.3])
    else:
        c=rng.normal(size=N); c[rng.choice(N,size=60,replace=False)]+=2.5
    res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-11]=0
    H=entropy(p); supp=np.flatnonzero(p>1e-8)
    rows.append({'H':H,'supp_size':int(len(supp))})
    if best is None or H<best:
        best=H; bestp=p.copy(); print('t',t,'new best',best,'supp',len(supp),'elapsed',round(time.time()-t0,1),flush=True)
print('random done',len(rows),'best',best,'time',round(time.time()-t0,1),flush=True)
# local smoothing descent from several starts including best
starts=[bestp]
for _ in range(30):
    c=rng.normal(size=N); res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if res.success: starts.append(res.x)
for si,p0 in enumerate(starts):
    p=np.maximum(p0,1e-12); p=p/p.sum()
    for k in range(25):
        eps=1e-6
        g=-(np.log(p+eps)+1.0)
        res=linprog(g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if not res.success: break
        q=res.x; q[q<1e-11]=0
        Hq=entropy(q); Hp=entropy(p)
        if Hq<Hp-1e-12: p=q
        else: break
    H=entropy(p)
    if best is None or H<best:
        best=H; bestp=p.copy(); print('local new best',best,'supp',int((p>1e-8).sum()),flush=True)
out={'n':3,'target':target,'direct_sum_H':math.log(49),'best_H':best,
     'best_support':np.flatnonzero(bestp>1e-8).tolist(),'best_p':bestp.tolist(),
     'below_target':bool(best<target),'random_rows':rows,'seconds':round(time.time()-t0,1)}
json.dump(out,open(OUT/"02_search_n3.json","w"),indent=2)
print('best H',best,'target',target,'below?',best<target,'support',len(out['best_support']),'saved')
