#!/usr/bin/env python3
"""Refined numerical n=3 minimizer candidates at s=0.56,0.57,0.58,0.59,0.60.
FISTA from the phase-0 p* and products, then an active-set float KKT solve on
the support; checks p>0, on-support residual, off-support slack, tangent PD.
Numerical / lab data only (global optimality not certified).
"""
import json, math, itertools, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7
A=np.zeros((N,N))
for i in range(N): A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
def W1(s): return np.eye(N)+s*A
def applyW(p,s,n):
    x=np.asarray(p).reshape((N,)*n); W=W1(s)
    for ax in range(n):
        x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1.0)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1.0)/(rho+1),0)
def fista(p0,s,n,iters=15000):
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
    E=0.0;E2=0.0
    for delta in itertools.product((-1,0,1),repeat=n):
        a=sum(1 for d in delta if d!=0); shp=arr
        for ax,d in enumerate(delta):
            if d: shp=np.roll(shp,d,axis=ax)
        sm=float((arr*shp).sum()); E+=s**a*a*sm; E2+=s**a*a*a*sm
    E/=m;E2/=m; H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; Lam=E/n
    return {"m":m,"H":H,"Delta":Delta,"Lambda":Lam,"VarA":E2-E*E,
            "ratio":Delta/math.sqrt(Lam) if Lam>0 else None}
def active_set(p,s,n,tol=1e-10):
    S=np.nonzero(p>tol)[0]; k=len(S); W=applyW(np.eye(N**n),s,n) if False else None
    # Build W_SS by applying W to basis vectors restricted
    def Wv(v):
        x=np.zeros(N**n); x[S]=v; return applyW(x,s,n)[S]
    M=np.column_stack([Wv(np.eye(k)[j]) for j in range(k)])
    # solve M p = m 1, sum p=1
    Aaug=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    Aaug[:k,:k]=M; Aaug[:k,k]=-1; Aaug[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(Aaug,b)
    except np.linalg.LinAlgError: return None
    pv=sol[:k]; m=sol[k]
    pf=np.zeros(N**n); pf[S]=pv
    Wp=applyW(pf,s,n)
    on=float(np.max(np.abs(Wp[S]-m))) if k else 0
    comp=[i for i in range(N**n) if i not in set(S.tolist())]
    off=float(np.min(Wp[comp]-m)) if comp else float('inf')
    Q=M-m
    r=k-1
    B=Q[:r,:r]-Q[:r,r][:,None]-Q[r,:r][None,:]+Q[r,r]
    try: ev=np.linalg.eigvalsh(B); minpiv=float(ev.min())
    except Exception: minpiv=None
    return pf,m,on,off,minpiv,len(S)
if __name__=="__main__":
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
    p1,p2,p3=load(); rng=np.random.default_rng(7)
    rows=[]
    for s in [0.56,0.57,0.58,0.59,0.60]:
        starts=[("p3_warm",p3),("p1xp2",np.kron(p1,p2)),("p2xp1",np.kron(p2,p1))]
        if s in (0.56,0.58):
            for k in range(3): starts.append(("rand%d"%k,rng.dirichlet(np.ones(343))))
        best=None
        for name,p0 in starts:
            x=fista(p0,s,3); m=float(x@applyW(x,s,3))
            if best is None or m<best[1]: best=(x,m,name)
        x,m,name=best
        ref=active_set(x,s,3)
        st0=stats(x,s,3)
        row={"s":s,"fista_best_start":name,"fista_m":m,"fista_support":int((x>1e-7).sum()),
             "fista_Delta":st0["Delta"],"fista_Lambda":st0["Lambda"],"fista_ratio":st0["ratio"]}
        if ref is not None:
            pf,mr,on,off,minpiv,k=ref
            str_=stats(pf,s,3)
            row.update({"refined_support_size":k,"refined_m":mr,"refined_on_residual":on,
                        "refined_off_min_slack":off,"refined_min_tangent_eig":minpiv,
                        "refined_H":str_["H"],"refined_Delta":str_["Delta"],"refined_Lambda":str_["Lambda"],
                        "refined_ratio":str_["ratio"],"refined_EOH_c045":bool(str_["Delta"]>=0.45*math.sqrt(str_["Lambda"])),
                        "refined_support":ref[0].nonzero()[0].tolist()})
        rows.append(row)
        print("s=%.2f start=%s supp=%d m=%.9f Delta=%.6f Lam=%.6f ratio=%s refined_supp=%s ref_m=%.9f on=%.2e off=%.2e minEig=%.2e ratio_ref=%.5f"%(
            s,name,row["fista_support"],m,st0["Delta"],st0["Lambda"],"%.5f"%st0["ratio"],
            row.get("refined_support_size"),row.get("refined_m",float('nan')),row.get("refined_on_residual",float('nan')),
            row.get("refined_off_min_slack",float('nan')),row.get("refined_min_tangent_eig",float('nan')),row.get("refined_ratio",float('nan'))))
    with open(OUT/"n3_refine.json","w") as f: f.write(json.dumps({"rows":rows,"note":"numeric FISTA + float active-set KKT; no global certificate"},indent=2)+"\n")
