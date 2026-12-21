#!/usr/bin/env python3
"""Phase-8 task 2/3: targeted multi-start n=3 global search at s near u1 and
.56-.60, with starts including p1⊗p2 (which beats pH for s>u1), pH, known
refined KKT supports, and random points. Numeric/lab only; not a global proof.
Reports H, L, gaps, qx bounds for best found energy."""
import json, math, itertools, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH6=RUNS/"phase6"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln7=math.log(7)
Hthr=(2/3)*ln7; delta0=Hthr-math.log(theta)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
states=list(itertools.product(range(7),repeat=3)); NV=343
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
def fista(s,p0,iters=3500):
    L=(1+2*s)**3; x=p0.copy(); y=x.copy(); t=1.0
    for it in range(iters):
        xn=proj(y-(2/L)*applyW(y,s)); tn=.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
# adjacency count matrix static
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
def stats(p,s,W):
    p=np.asarray(p,float); p/=p.sum(); m=float(p@W@p); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m; I=2*H-Hq; Delta=(H+math.log(m))/3; beta=Delta/(I/3) if I>0 else None
    L=-math.log(m); norm=float(np.sum(p*p))
    return {"m":m,"H":H,"L_n":L,"H_minus_17over16_L":H-(17/16)*L,"H_minus_2over3_nln7":H-Hthr*3,
            "norm_sq":norm,"norm_margin":m**(17/16)-norm,"qx":qx,"qx_margin":m**(1/16)-qx,
            "Delta":Delta,"beta":beta,"support_size":int((p>1e-8).sum())}
with open(PH6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"]); prod=np.kron(p1,p2)
pH=np.zeros(NV); Hidx=[]
for i,x in enumerate(states):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49; Hidx.append(i)
with open(PH1/"n3_refine.json") as f: d1=json.load(f)
refsupp={round(r["s"],2):r["refined_support"] for r in d1["rows"]}
def kkt_start(s,S):
    W=Wdense(s); k=len(S); WS=W[np.ix_(S,S)]
    M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(NV); p[S]=sol[:k]
    return np.clip(p,1e-14,None)/np.sum(np.clip(p,1e-14,None))
rng=np.random.default_rng(20261222); rows=[]
for s in [.5552,.556,.56,.565,.57,.58,.59,.6]:
    W=Wdense(s); starts=[("p1xp2",prod),("pH",pH),("mix_prod_uniform",.999*prod+.001*np.ones(NV)/NV)]
    if round(s,2) in refsupp and abs(s-round(s,2))<1e-12:
        starts.append(("kkt_refined",kkt_start(s,refsupp[round(s,2)])))
    for k in range(4):
        p0=prod+0.002*rng.normal(size=NV); p0=np.clip(p0,1e-12,None); p0/=p0.sum(); starts.append(("pert%d"%k,p0))
    best=(1e9,None,None)
    for nm,p0 in starts:
        x=fista(s,p0,iters=3000); m=float(x@W@x)
        if m<best[0]: best=(m,nm,x)
    st=stats(best[2],s,W); st.update({"s":s,"best_start":best[1],"m_pH":float(pH@W@pH),"m_p1xp2":float(prod@W@prod),
        "m_diff_vs_p1xp2":best[0]-float(prod@W@prod),"pH_is_global_tie":bool(abs(best[0]-float(pH@W@pH))<1e-8)})
    rows.append(st)
    print("s=%.4f m=%.10f start=%-12s H=%.6f gap17=%.6f gap23=%.6f qxmargin=%.6f beta=%.6f pHtie=%s"%(
        s,best[0],best[1],st["H"],st["H_minus_17over16_L"],st["H_minus_2over3_nln7"],st["qx_margin"],st["beta"],st["pH_is_global_tie"]),flush=True)
with open(OUT/"global_search_n3.json","w") as f: f.write(json.dumps({"u1":u1,"theta":theta,"H_threshold":Hthr,"delta0":delta0,"rows":rows,
    "note":"Numeric multi-start FISTA; not a global certificate. p1⊗p2 beats pH for s>u1."},indent=2)+"\n")
