#!/usr/bin/env python3
r"""Search P3 (ker R3 cap Delta at u1) for lower R_phi/R2 than H; random LP vertices + mixtures."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); import seq_lib
OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7
def build_A(n=3):
    N=7**n; coords=list(itertools.product(range(7),repeat=n)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B,repeat=n) if any(f)]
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
    return np.array(rows),np.array([1.0]+[0.0]*(len(rows)-1))
A,b=build_A(3); N=343
coords=list(itertools.product(range(7),repeat=3))
H=np.array([a*49+bv*7+c for a,bv,c in coords if (a+2*bv+3*c)%7==0])
pH=np.zeros(N); pH[H]=1/49
# p1^n3
u1=seq_lib.U1; den=5-u1-u1*u1; aa=1/den; bb=(1-u1)/den; cc=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]
known={'H':pH,'uniform':np.ones(N)/N,'p1^3':np.kron(np.kron(p1,p1),p1)}
rng=np.random.default_rng(20261226); recs=[]
t0=time.time()
for nm,p in known.items():
    r=seq_lib.summarize(p); recs.append({'name':nm,'Rphi':r['Rphi'],'R2':r['R2'],'c':r['c'],'c2':r['c2'],'H':r['EH'],'target':r['target']})
    print(nm,'Rphi',r['Rphi'],'R2',r['R2'],flush=True)
# random LP vertices
verts=[]
for it in range(80):
    if it%3==0: c=rng.normal(size=N)
    elif it%3==1: c=rng.choice([-1.0,0.0,1.0],size=N,p=[0.3,0.4,0.3])
    else:
        c=rng.normal(size=N); c[rng.choice(N,size=40,replace=False)]+=2.0
    res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-12]=0; p=p/p.sum(); verts.append(p)
    r=seq_lib.summarize(p)
    recs.append({'name':'randLP_%d'%it,'Rphi':r['Rphi'],'R2':r['R2'],'c':r['c'],'c2':r['c2'],'H':r['EH'],'target':r['target'],'support':int((p>1e-9).sum())})
    if it%10==0: print('it',it,'Rphi',r['Rphi'],'R2',r['R2'],'elapsed',round(time.time()-t0,1),flush=True)
# mixtures with H and random vertices, and pairs
mix=[]
for t in [0.1,0.25,0.5,0.75,0.9]:
    for j in range(min(10,len(verts))):
        p=(1-t)*pH+t*verts[j]; r=seq_lib.summarize(p)
        mix.append({'type':'H_vs_rand','t':t,'idx':j,'Rphi':r['Rphi'],'R2':r['R2'],'c':r['c'],'c2':r['c2']})
# pairwise convex combos among first10 verts
for j in range(min(8,len(verts))):
    for k in range(j+1,min(8,len(verts))):
        for t in [0.25,0.5,0.75]:
            p=(1-t)*verts[j]+t*verts[k]; r=seq_lib.summarize(p)
            mix.append({'type':'rand_pair','t':t,'idx':[j,k],'Rphi':r['Rphi'],'R2':r['R2'],'c':r['c'],'c2':r['c2']})
allr=recs+mix
bestphi=min(allr,key=lambda z:z['Rphi']); best2=min(allr,key=lambda z:z['R2'])
out={'known':[z for z in recs if z['name'] in known],'random_vertices':[z for z in recs if z['name'].startswith('rand')],
     'mixtures':mix,'best_Rphi':bestphi,'best_R2':best2,'seconds':round(time.time()-t0,1),
     'product_n6_from_best':{'Rphi':2*bestphi['Rphi'],'R2':2*best2['R2'],'note':'Rphi/R2 additive for product states'}}
with open(OUT/'02_p3_search.json','w') as f: json.dump(out,f,indent=2)
print('BEST Rphi',bestphi); print('BEST R2',best2); print('elapsed',round(time.time()-t0,1))
