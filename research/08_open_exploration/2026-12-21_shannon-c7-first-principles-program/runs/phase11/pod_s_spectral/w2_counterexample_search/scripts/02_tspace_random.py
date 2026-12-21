#!/usr/bin/env python3
r"""Random LP vertices in t-space Q_n={t>=0: W_n t=1}; records H(p), collision(p)."""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix, kron
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1)
M=np.zeros((7,7))
for i in range(7): M[i,i]=1; M[i,(i+1)%7]=u1; M[i,(i-1)%7]=u1
Msp=csr_matrix(M)
def Wk(n):
    W=csr_matrix([[1.0]])
    for _ in range(n): W=kron(W,Msp).tocsr()
    return W
rng=np.random.default_rng(7); out={}
for n,samples in [(3,80),(4,1)]:
    W=Wk(n); N=W.shape[0]; rows=[]; t0=time.time()
    for it in range(samples):
        c=rng.normal(size=N)
        res=linprog(-c,A_eq=W,b_eq=np.ones(N),bounds=(0,None),method="highs")
        if not res.success: continue
        t=res.x; t[t<1e-12]=0; tcol=float(np.sum(t*t))
        pcol=tcol*th**(-2*n)
        Hpass=float(th**(-n)*np.sum(-t[t>0]*np.log(t[t>0]))+n*math.log(th))
        rows.append({"H":Hpass,"collision":pcol,"support":int((t>1e-8).sum()),"tmax":float(t.max())})
    out[str(n)]={"vertices":rows,"min_H":min((r["H"] for r in rows),default=None),"max_collision":max((r["collision"] for r in rows),default=None),"seconds":round(time.time()-t0,1)}
    print(n,len(rows),out[str(n)]["min_H"],out[str(n)]["max_collision"],flush=True)
with open(OUT/"02_tspace_random.json","w") as f: json.dump(out,f,indent=2)
