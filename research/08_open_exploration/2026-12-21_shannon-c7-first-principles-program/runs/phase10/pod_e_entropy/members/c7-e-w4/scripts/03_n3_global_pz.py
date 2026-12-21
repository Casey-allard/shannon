#!/usr/bin/env python3
"""Phase-10 task 2: n=3 random multistart FISTA at s=.6 (12 starts), compute
H, E, E2, PZ/E2 deficits for best found (numeric/lab)."""
import json, math, itertools, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
states=list(itertools.product(range(7),repeat=3)); NV=343
Ac=np.zeros((NV,NV),dtype=np.int8)
for i,x in enumerate(states):
    for j,y in enumerate(states):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: Ac[i,j]=a
def Wdense(s):
    W1=np.eye(7)+s*A; return np.kron(np.kron(W1,W1),W1)
def applyW(p,s):
    x=np.asarray(p,float).reshape(7,7,7); W1=np.eye(7)+s*A
    for ax in range(3): x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def fista(s,p0,iters=3000):
    L=(1+2*s)**3; x=p0.copy(); y=x.copy(); t=1.0
    for _ in range(iters):
        xn=proj(y-(2/L)*applyW(y,s)); tn=.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
s=.6; W=Wdense(s); rng=np.random.default_rng(20261224); t0=time.time()
best=(1e9,None)
for k in range(12):
    p0=np.ones(NV)/NV if k==0 else rng.dirichlet(np.ones(NV)*.5)
    x=fista(s,p0); m=float(x@W@x)
    if m<best[0]: best=(m,x)
p=best[1]; p/=p.sum(); m=float(p@W@p); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
qx=float(p@p)/m; norm=float(p@p); E=float(p@(W*Ac)@p)/m; E2=float(p@(W*(Ac.astype(float)**2))@p)/m
target=m**(1/16); PZ=1-E*E/E2; E2max=E*E/(1-target)
out={"s":s,"best_m":m,"best_support":int((p>1e-8).sum()),"H":H,"L":-math.log(m),"c_Delta":(H+math.log(m))/3,
     "gap17":H-(17/16)*(-math.log(m)),"gap23":H-(2/3)*3*math.log(7),"norm_sq":norm,"qx":qx,
     "E":E,"E2":E2,"D":3*E-E2,"target_m1over16":target,"PZ_qx_bound":PZ,"PZ_margin":target-PZ,
     "E2max_PZ":E2max,"E2_deficit":E2max-E2,"trivial_margin":target-(1-E/3),
     "elapsed":time.time()-t0,"note":"numeric lab; random multistart at s=.6"}
print(out)
with open(OUT/"n3_global_pz.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
