#!/usr/bin/env python3
"""Deeper n=4 FISTA search at s=0.56,0.60 (numerical lab data only).
Starts: p2⊗p2, p*⊗p1, p1⊗p*, and random Dirichlet starts; 8000 iterations.
We report the best candidate energies and Delta/sqrt(Lambda). No global certificate.
"""
import json, math, itertools, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; A=np.zeros((N,N))
for i in range(N): A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
def W1(s): return np.eye(N)+s*A
def applyW(p,s,n):
    x=np.asarray(p).reshape((N,)*n); W=W1(s)
    for ax in range(n): x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1.0)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1.0)/(rho+1),0)
def fista(p0,s,n,iters=8000):
    L=(1+2*s)**n; x=np.asarray(p0,float).copy(); x/=x.sum(); y=x.copy(); t=1.0
    for it in range(iters):
        xn=proj_simplex(y-2*applyW(y,s,n)/L)
        tn=0.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
def stats(p,s,n):
    p=np.asarray(p,float); m=float(p@applyW(p,s,n)); arr=p.reshape((N,)*n)
    E=0.0; E2=0.0
    for delta in itertools.product((-1,0,1),repeat=n):
        a=sum(1 for d in delta if d!=0); shp=arr
        for ax,d in enumerate(delta):
            if d: shp=np.roll(shp,d,axis=ax)
        sm=float((arr*shp).sum()); E+=s**a*a*sm; E2+=s**a*a*a*sm
    E/=m; E2/=m; H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; Lam=E/n
    return {"m":m,"H":H,"Delta":Delta,"Lambda":Lam,"ratio":Delta/math.sqrt(Lam) if Lam>0 else None}
def load():
    with open(PH0/"n1_exact.json") as f: d=json.load(f)
    for r in d["results"]:
        if abs(r["s_float"]-0.6)<1e-12:
            p1=np.zeros(7); p1[r["minimizers"][0]["support"]]=r["minimizers"][0]["weights_float"]
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    for o in d["results"]:
        if o["name"]=="n2_s_3over5":
            p2=np.zeros(49)
            for idx,w in zip(o["support"],o["weights_float"]): p2[idx]=w
    with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
    p3=np.zeros(343)
    for idx,w in zip(d["support"],d["weights"]): p3[idx]=float(__import__('fractions').Fraction(w))
    return p1,p2,p3
if __name__=="__main__":
    p1,p2,p3=load(); rng=np.random.default_rng(2026); rows=[]
    for s in [0.56,0.60]:
        starts=[("p2xp2",np.kron(p2,p2)),("pstarxp1",np.kron(p3,p1)),("p1xpstar",np.kron(p1,p3))]
        if s==0.60:
            for k in range(2): starts.append(("rand%d"%k,rng.dirichlet(np.ones(2401))))
        for name,p0 in starts:
            t0=time.time(); x=fista(p0,s,4,iters=8000 if s==0.60 else 4000); st=stats(x,s,4)
            row={"s":s,"start":name,"iter":8000 if s==0.60 else 4000,"time_s":time.time()-t0,
                 "support_size":int((x>1e-7).sum()),**st}
            rows.append(row)
            print("s=%.2f start=%-10s t=%.1fs supp=%d m=%.10f D=%.6f L=%.6f ratio=%s"%(
                s,name,row["time_s"],row["support_size"],st["m"],st["Delta"],st["Lambda"],
                "%.5f"%st["ratio"] if st["ratio"] else "nan"))
    best={}
    for s in [0.56,0.60]:
        br=[r for r in rows if r["s"]==s]; b=min(br,key=lambda r:r["m"])
        best[str(s)]=b; print("BEST s",s,b["start"],b["m"],b["ratio"])
    with open(OUT/"n4_deeper.json","w") as f: f.write(json.dumps({"rows":rows,"best":best},indent=2)+"\n")
