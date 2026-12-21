#!/usr/bin/env python3
"""Continue the n=3 local minimizer branch from p* (s=3/5) upward in s,
to locate the TRMI(1/8) and RENYI(3/2) boundaries on that local branch.
FISTA + float active-set KKT refinement; all results are numeric/lab data
(global optimality is NOT claimed).
"""
import json, math, itertools, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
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
    E=0.0
    for delta in itertools.product((-1,0,1),repeat=n):
        a=sum(1 for d in delta if d!=0); shp=arr
        for ax,d in enumerate(delta):
            if d: shp=np.roll(shp,d,axis=ax)
        E+=s**a*a*float((arr*shp).sum())
    E/=m; H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; Lam=E/n
    I=Lam*math.log(s)*n+math.log(1.0/m)  # I_q
    beta=Delta/(I/n) if I>0 else None
    # D_{3/2} = 2 log(p^T W_{s^{3/2}}^{tensor n} p / m^{3/2})
    r=s**1.5; fr=float(p@applyW(p,r,n))
    D=2.0*math.log(fr/(m**1.5)) if fr>0 else None
    renyi_ratio=(8*n*Delta/D) if (D is not None and D>0) else None
    return {"m":m,"H":H,"Delta":Delta,"Lambda":Lam,"I_q":I,"I_over_n":I/n,"beta":beta,
            "f_r":fr,"D_32":D,"renyi32_ratio":renyi_ratio,
            "TRMI_pass":bool(beta is not None and beta>=0.125),
            "RENYI_pass":bool(renyi_ratio is not None and renyi_ratio>=1.0)}
def active_set(p,s,n,tol=1e-10):
    S=np.nonzero(p>tol)[0]; k=len(S)
    def Wv(v):
        x=np.zeros(N**n); x[S]=v; return applyW(x,s,n)[S]
    M=np.column_stack([Wv(np.eye(k)[j]) for j in range(k)])
    Aaug=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    Aaug[:k,:k]=M; Aaug[:k,k]=-1.0; Aaug[k,:k]=1.0; b[k]=1.0
    try: sol=np.linalg.solve(Aaug,b)
    except np.linalg.LinAlgError: return None
    pv=sol[:k]; m=sol[k]
    if np.any(pv<=1e-11): return None
    pf=np.zeros(N**n); pf[S]=pv; Wp=applyW(pf,s,n)
    comp=np.ones(N**n,bool); comp[S]=False
    off=float(np.min(Wp[comp]-m)) if comp.any() else float('inf')
    on=float(np.max(np.abs(Wp[S]-m)))
    if on>1e-8 or off<-1e-8: return None
    Q=M-m; r=k-1
    B=Q[:r,:r]-Q[:r,r][:,None]-Q[r,:r][None,:]+Q[r,r]
    try: mineig=float(np.linalg.eigvalsh(B).min())
    except Exception: mineig=None
    return pf,k,on,off,mineig
if __name__=="__main__":
    with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
    pstar=np.zeros(343)
    for idx,w in zip(d["support"],d["weights"]): pstar[idx]=float(F(w))
    p=np.load if False else pstar
    rows=[]; t0=time.time()
    for s in [0.600,0.605,0.610,0.615,0.620,0.625,0.630,0.640,0.650]:
        x=fista(p,s,3,iters=8000); ref=active_set(x,s,3)
        if ref is None:
            st=stats(x,s,3); row={"s":s,"mode":"fista_only",**{k:st[k] for k in ["m","Delta","Lambda","I_over_n","beta","D_32","renyi32_ratio"]}}
            p=x
        else:
            pf,k,on,off,mineig=ref; st=stats(pf,s,3)
            row={"s":s,"mode":"active_set","support_size":k,"on_res":on,"off_slack":off,"min_tangent_eig":mineig,
                 **{k:st[k] for k in ["m","H","Delta","Lambda","I_q","I_over_n","beta","D_32","renyi32_ratio","TRMI_pass","RENYI_pass"]}}
            p=pf
        rows.append(row)
        print("s=%.3f mode=%s supp=%s m=%.9f beta=%s RENYI32=%s D32=%s"%(s,row["mode"],row.get("support_size"),row["m"],
            "%.6f"%row["beta"] if row["beta"] else None,"%.6f"%row["renyi32_ratio"] if row["renyi32_ratio"] else None,"%.6f"%row["D_32"] if row["D_32"] else None),flush=True)
    with open(OUT/"n3_trmi_boundary.json","w") as f: f.write(json.dumps({"rows":rows,"elapsed_s":time.time()-t0,"note":"numeric local branch only; not global"},indent=2)+"\n")
