import math, random, json, time, sys, numpy as np
from vbp_core import *
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
V,A=conflict_matrix(2)
def build(blocks):
    blocks=[b for b in blocks if b]
    s=len(blocks); w=[len(b) for b in blocks]
    e=[]
    for i in range(s):
        for j in range(i+1,s):
            if any(A[x,y] for x in blocks[i] for y in blocks[j]): e.append((i,j))
    return w,e
def random_coloring(s, p=0.92, rng=None):
    rng=rng or random
    blocks=[[] for _ in range(s)]
    order=list(range(49)); rng.shuffle(order)
    for v in order:
        if rng.random()>p: continue
        cand=[c for c in range(s) if all(not A[v,u] for u in blocks[c])]
        if cand: blocks[rng.choice(cand)].append(v)
    return [b for b in blocks if b]
rng=random.Random(20261221)
rows=[]; t0=time.time()
import cvxpy as cp
for s in list(range(3,25)):
    for rep in range(3):
        blocks=random_coloring(s,p=rng.choice([0.85,0.95,1.0]),rng=rng)
        w,e=build(blocks)
        val,st,_=theta_w(w,e,tol=1e-7)
        # N=1 exact MWIS
        n1,res=mwis_milp(len(w),w,e)
        row={'s_requested':s,'actual_s':len(w),'w':w,'blocks':blocks,'edges':len(e),'theta_w':val,'theta_root':math.sqrt(val) if val else None,
             'alpha_w_N1':n1,'N1_root':(n1**(1/2) if n1 else None),'status':st}
        rows.append(row)
        print(f"s={s:2d} actual={len(w):2d} maxw={max(w):2d} th={val:.6f} throot={math.sqrt(val):.6f} N1={n1} root={n1**0.5:.6f}",flush=True)
with open('outputs/random_search.json','w') as f: json.dump(rows,f)
print("total time",time.time()-t0,"n",len(rows))
# summary stats
th=[r['theta_w'] for r in rows]
print("max theta_root:",max(r['theta_root'] for r in rows),"min:",min(r['theta_root'] for r in rows))
above=[r for r in rows if r['theta_root']>theta-1e-6]
print("systems with theta_root >= theta-1e-6:",len(above))
tight=[r for r in rows if abs(r['theta_w']-r['alpha_w_N1'])<1e-4]
print("theta_w == alpha_w(N=1) (tight SDP):",len(tight),"/",len(rows))
