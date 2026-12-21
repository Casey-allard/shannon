#!/usr/bin/env python3
"""Phase-7 task 1/2: multi-start FISTA global-minimizer search at n=3 for
s near u1 and s=.56-.60, plus comparison with hyperplane p_H energy.
Tests whether any found global minimizer has Delta<delta0 or H/n<(2/3)ln7
or TRMI beta < candidate thresholds.  Numeric/lab only; no global certificate.
"""
import json, math, itertools, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln7=math.log(7)
Hthr=(2/3)*ln7; delta0=Hthr-math.log(theta)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
states3=list(itertools.product(range(7),repeat=3)); NV=343
# adjacency-count matrix n3 once
Ac=np.zeros((NV,NV),dtype=np.int8)
for i,x in enumerate(states3):
    for j,y in enumerate(states3):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: Ac[i,j]=a
def Wdense(s):
    W1=np.eye(7)+s*A
    return np.kron(np.kron(W1,W1),W1)
def applyW(p,s):
    x=np.asarray(p,float).reshape(7,7,7); W1=np.eye(7)+s*A
    for ax in range(3):
        x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def fista(s,p0,iters=4000):
    L=(1+2*s)**3
    x=p0.copy(); y=x.copy(); t=1.0
    for it in range(iters):
        # gradient 2 W y; step 1/L
        xn=proj(y-(2/L)*applyW(y,s)); tn=.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
def stats(p,s,W=None):
    p=np.asarray(p,float); p=p/p.sum()
    if W is None: W=Wdense(s)
    m=float(p@W@p); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    E=float(np.sum((Ac*q).ravel())); qx=float(np.sum(p*p))/m
    I=2*H-Hq; Delta=(H+math.log(m))/3; beta=Delta/(I/3) if I>0 else None
    return {"m":m,"H":H,"H_per_n":H/3,"Hq":Hq,"E":E,"Lambda":E/3,"qx":qx,"I":I,"I_over_n":I/3,"Delta":Delta,"beta":beta,
            "support_size":int((p>1e-8).sum()),"H_ge_thr":bool(H/3>=Hthr-1e-9),"Delta_ge_delta0":bool(Delta>=delta0-1e-9),
            "beta_ge_1_16":bool(beta is not None and beta>=1/16),"beta_ge_1_32":bool(beta is not None and beta>=1/32),"beta_ge_005":bool(beta is not None and beta>=.05)}
# p_H vector and support
Hidx=[i for i,x in enumerate(states3) if (x[0]+2*x[1]+3*x[2])%7==0]
pH=np.zeros(NV); pH[Hidx]=1/len(Hidx)
rng=np.random.default_rng(20261221)
rows=[]
for sv in [0.5552,0.556,0.56,0.565,0.57,0.58,0.59,0.60]:
    s=float(sv); W=Wdense(s); t0=time.time()
    cands=[]; best=None
    # random starts + uniform + pH + perturbation of pH
    starts=[np.ones(NV)/NV,pH,0.999*pH+0.001*np.ones(NV)/NV]
    for _ in range(10): starts.append(rng.dirichlet(np.ones(NV)*0.5))
    for k,p0 in enumerate(starts):
        x=fista(s,p0,iters=3000); m=float(x@W@x)
        if best is None or m<best[0]: best=(m,x,k)
    st=stats(best[1],s,W); st.update({"s":s,"start_kind":"FISTA_best_of_%d"%len(starts),"elapsed":time.time()-t0})
    # pH energy/stats (uniform on H) at this s, and KKT solve on H for m_H
    # m_H = pH^T W pH (this is energy of pH, stationary point if KKT holds; should equal m KKT value)
    hst=stats(pH,s,W); hst["s"]=s
    # solve KKT on H for m and p to verify
    WH=W[np.ix_(Hidx,Hidx)]; k=len(Hidx)
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=WH; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    sol=np.linalg.solve(Aa,b); mH=float(sol[k]); pHk=np.zeros(NV); pHk[Hidx]=sol[:k]
    st["pH_energy"]=float(pH@W@pH); st["m_H_KKT"]=mH; st["pH_energy_minus_global"]=float(pH@W@pH)-best[0]
    st["H_global_candidate_if_energy_ties"]=bool(abs(float(pH@W@pH)-best[0])<1e-8)
    rows.append(st)
    print("s=%.4f global m=%.10f H/n=%.6f Delta=%.6f beta=%.6f supp=%d | pH m=%.10f diff=%+.3e tie=%s H/Hthr=%.5f D>=d0=%s t=%.1f"%(
        s,best[0],st["H_per_n"],st["Delta"],st["beta"],st["support_size"],pH@W@pH,pH@W@pH-best[0],st["H_global_candidate_if_energy_ties"],st["H_per_n"]/Hthr,st["Delta_ge_delta0"],time.time()-t0),flush=True)
    # save per-s best p maybe npy? store support and weights top for audit
    st["pH"]=None
with open(OUT/"global_search.json","w") as f: f.write(json.dumps({"u1":u1,"theta":theta,"H_threshold":Hthr,"delta0":delta0,"rows":rows},indent=2)+"\n")
