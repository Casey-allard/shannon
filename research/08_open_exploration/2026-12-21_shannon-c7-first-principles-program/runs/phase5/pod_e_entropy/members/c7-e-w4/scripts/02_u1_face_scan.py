#!/usr/bin/env python3
r"""Phase-5 task 1/2: stationary = global minimizer face at s=u1.
M_n = Δ ∩ ker(W_{u1}^{⊗n} - θ^{-n} J^{⊗n}) = {p∈Δ : p̂(ξ)=0 for all
ξ∈{0,±1,±2}^n \ {0}}.  We sample its vertices via random LP objectives and
random convex combinations, and test TRMI(1/8), RENYI(3/2), RENYI-LP.
All results numeric (u1 irrational); exact rational re-check would be needed
for any violation.
"""
import json, math, itertools, time
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+u1*A
def applyW(p,r,n):
    x=np.asarray(p,float).reshape((N,)*n); W=np.eye(N)+r*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
# real constraint matrix for active band
def active_constraints(n):
    states=list(itertools.product(range(7),repeat=n))
    act=[k for k in itertools.product([0,1,6,2,5],repeat=n) if any(x!=0 for x in k)]
    # use one from each conjugate pair? Just include Re/Im for all (redundant ok)
    rows=[]
    for xi in act:
        re=np.array([math.cos(-2*math.pi*sum(a*b for a,b in zip(xi,x))/7) for x in states])
        im=np.array([math.sin(-2*math.pi*sum(a*b for a,b in zip(xi,x))/7) for x in states])
        rows.append(re); rows.append(im)
    return np.array(rows),states
def stats(p,s,n):
    p=np.asarray(p,float); p=p/p.sum()
    m=float(p@applyW(p,s,n)); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    # compute q using W^{⊗n} dense via tensor apply on basis? For n<=3, build dense W_n
    # build once outside per n via cache
    Wn=Wcache[n] if s==u1 else None
    q=(p[:,None]*p[None,:]*Wn)/m
    qpos=q[q>1e-300]
    Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m
    I=2*H-Hq; Delta=(H+math.log(m))/n
    beta=Delta/(I/n) if I>0 else None
    Lam=float((p@(Wn*Acache[n])@p)/m)/n
    # RENYI3/2
    r=s**1.5; fr=float(p@applyW(p,r,n)); D=2*math.log(fr/(m**1.5)); ren=8*n*Delta/D
    # RENYI-LP
    Ln=-math.log(m); eta=1-qx
    if n==1: F=qx+eta*math.sqrt(s)
    else:
        th=(n*Lam/eta-1)/(n-1) if eta>1e-15 else 0.0
        F=qx+eta*((1-th)*math.sqrt(s)+th*s**(n/2))
    B=Ln+2*math.log(F) if F>0 else None
    lp_margin=(8*n*Delta-B) if B is not None else None
    return {"m":m,"H":H,"Hq":Hq,"qx":qx,"Lambda":Lam,"Delta":Delta,"I_over_n":I/n,"beta":beta,
            "TRMI_pass":bool(beta is not None and beta>=0.125),
            "D32":D,"RENYI32_ratio":ren,"RENYI32_pass":bool(ren>=1),
            "B_LP":B,"LP_margin":lp_margin,"RENYI_LP_pass":bool(lp_margin is not None and lp_margin>=0)}
# caches per n
Wcache={}; Acache={}
def build_caches(n):
    states=list(itertools.product(range(7),repeat=n))
    W1s=W1; A1=A
    Wn=np.array([[1.0]])
    An=np.array([[0.0]])
    # build via tensor products
    Wfull=np.ones((1,1)); Afull=np.zeros((1,1))
    for _ in range(n):
        Wfull=np.kron(Wfull,W1); Afull=np.kron(Afull,np.eye(7))+np.kron(np.eye(Afull.shape[0]),A) if False else None
    # adjacency-count matrix easier via loop
    Nn=7**n; Wn=Wfull
    Ac=np.zeros((Nn,Nn))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%7
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    Wcache[n]=Wn; Acache[n]=Ac
def sample_face(n,n_lp=80,n_mix=80,seed=0):
    build_caches(n); states=list(itertools.product(range(7),repeat=n))
    R,states=active_constraints(n)
    Aeq=np.vstack([np.ones((1,7**n)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
    rng=np.random.default_rng(seed)
    verts=[]; rows=[]
    # add uniform
    p0=np.ones(7**n)/7**n
    verts.append(p0); rows.append({"label":"uniform",**stats(p0,u1,n)})
    t0=time.time()
    for k in range(n_lp):
        c=rng.normal(size=7**n)
        res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
        if res.success:
            p=np.clip(res.x,0,None); p/=p.sum()
            verts.append(p); rows.append({"label":"LPvertex%d"%k,**stats(p,u1,n)})
    for k in range(n_mix):
        idx=rng.choice(len(verts),size=min(6,len(verts)),replace=False)
        w=rng.dirichlet(np.ones(len(idx))); p=sum(wi*verts[i] for wi,i in zip(w,idx)); p/=p.sum()
        rows.append({"label":"mix%d"%k,**stats(p,u1,n)})
    # summarize
    def minrow(key):
        cand=[r for r in rows if r.get(key) is not None]
        return min(cand,key=lambda r:r[key])
    out={"n":n,"n_rows":len(rows),"n_vertices":len(verts),"time_s":time.time()-t0,
         "min_beta":minrow("beta"),"min_RENYI32_ratio":minrow("RENYI32_ratio"),
         "min_LP_margin":minrow("LP_margin"),
         "violations_TRMI":[r for r in rows if not r.get("TRMI_pass",True)],
         "violations_RENYI32":[r for r in rows if not r.get("RENYI32_pass",True)],
         "violations_LP":[r for r in rows if not r.get("RENYI_LP_pass",True)]}
    return out,rows
if __name__=="__main__":
    res={"u1":u1,"theta":theta,"faces":{}}
    allrows={}
    for n in [1,2,3]:
        o,rows=sample_face(n,n_lp=80 if n<3 else 40,n_mix=80 if n<3 else 60,seed=100+n)
        res["faces"][str(n)]=o; allrows[str(n)]=rows
        print("n=%d rows=%d vertices=%d min_beta=%.6f min_RENYI=%.6f min_LP_margin=%.6f violations=%d/%d/%d"%(
            n,o["n_rows"],o["n_vertices"],o["min_beta"]["beta"],o["min_RENYI32_ratio"]["RENYI32_ratio"],
            o["min_LP_margin"]["LP_margin"],len(o["violations_TRMI"]),len(o["violations_RENYI32"]),len(o["violations_LP"])),flush=True)
    with open(OUT/"u1_face_scan.json","w") as f: f.write(json.dumps({"summary":res,"rows":allrows},indent=2)+"\n")
