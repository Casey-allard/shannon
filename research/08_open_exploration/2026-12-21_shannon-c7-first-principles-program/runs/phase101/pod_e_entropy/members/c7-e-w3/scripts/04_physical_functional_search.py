#!/usr/bin/env python3
"""p101-w3 :: search over physical-coordinate functionals a in F7^n on D_B:
   L_a(y) = a . y mod 7, P1 = mass{ L_a(y) in {1,6} }.
Exhaustive support<=2, random support 3/4/5, single-coordinate hill, pair hill.
Search only -- not a proof over all a."""
import sys, json, time, heapq
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
P100=HERE.parents[4]/"phase100/pod_e_entropy/members/c7-e-w3/scripts"
sys.path.insert(0,str(P100))
import importlib.util as iu
spec=iu.spec_from_file_location("d03",str(P100/"03_forced_dfs.py")); d03=iu.module_from_spec(spec); spec.loader.exec_module(d03)
getcontext().prec=100
C=d03.L.dec_consts(95); uD=C["u"]; u=float(uD)
PSTAR=float(Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994"))
def build(name):
    Drep,wtrep,nrows=d03.build_pairs(name)
    X=Drep.astype(np.int16)  # m x n pair reps, values in {0,+-1}
    wt=wtrep.astype(int); cw=np.bincount(wt,minlength=200)
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    Z=float(ZD); q=(2.0*u**wt)/Z
    return dict(X=X,q=q,wt=wt,ZD=ZD,Z=Z,n=X.shape[1],pairs=len(wt))
def ev(dat,a):
    vals=(dat["X"].astype(np.int64)@(np.asarray(a,dtype=np.int64)%7))%7
    q=dat["q"]
    return float(q[(vals==1)|(vals==6)].sum()),float(q[(vals==2)|(vals==5)].sum()),float(q[(vals==3)|(vals==4)].sum())
def hill(dat,a0,max_iter=80):
    X=dat["X"].astype(np.int16); q=dat["q"]; n=dat["n"]
    a=np.asarray(a0,dtype=np.int16)%7
    vals=((X.astype(np.int64)@a.astype(np.int64))%7).astype(np.int16)
    p1=float(q[(vals==1)|(vals==6)].sum()); it=0
    while it<max_iter:
        it+=1; best=None; bg=p1+1e-14
        for j in range(n):
            Xj=X[:,j]
            for delta in range(1,7):
                nv=((vals.astype(np.int16)+delta*Xj)%7).astype(np.int16)
                v=float(q[(nv==1)|(nv==6)].sum())
                if v>bg: bg=v; best=(j,delta,nv)
        if best is None: break
        j,delta,vals=best; a[j]=(int(a[j])+delta)%7; p1=bg
    return a,p1,it
def pair_hill(dat,a0,max_iter=10):
    X=dat["X"].astype(np.int16); q=dat["q"]; n=dat["n"]
    a=np.asarray(a0,dtype=np.int16)%7
    vals=((X.astype(np.int64)@a.astype(np.int64))%7).astype(np.int16)
    p1=float(q[(vals==1)|(vals==6)].sum())
    for _ in range(max_iter):
        best=None; bg=p1+1e-14
        for j in range(n):
            for l in range(j+1,n):
                for aa in range(1,7):
                    v1=((vals.astype(np.int16)+aa*X[:,j])%7).astype(np.int16)
                    for bb in range(1,7):
                        nv=((v1+bb*X[:,l])%7).astype(np.int16)
                        v=float(q[(nv==1)|(nv==6)].sum())
                        if v>bg: bg=v; best=(j,l,aa,bb,nv)
        if best is None: return a,p1,False
        j,l,aa,bb,vals=best; a[j]=(int(a[j])+aa)%7; a[l]=(int(a[l])+bb)%7; p1=bg
    return a,p1,True
def exact_for(dat,a):
    vals=(dat["X"].astype(np.int64)@(np.asarray(a,dtype=np.int64)%7))%7
    counts={}
    for w,val in zip(dat["wt"],vals):
        cl=int(val); c=1 if cl in (1,6) else (2 if cl in (2,5) else (3 if cl in (3,4) else 0))
        counts[(int(w),c)]=counts.get((int(w),c),0)+1
    def mass(c): return Decimal(2)*sum(Decimal(int(v))*uD**int(w) for (w,cc),v in counts.items() if cc==c)/dat["ZD"]
    m1,m2,m3=mass(1),mass(2),mass(3)
    return {"p1":str(m1),"p2":str(m2),"p3":str(m3),"p0":str(Decimal(1)-m1-m2-m3)}
ALL={}; t0=time.time()
cfg={"n21":(30000,8000,4000),"n24new":(15000,5000,1500),"n30new":(3500,1200,400)}
for name in ["n21","n24new","n30new"]:
    dat=build(name); n=dat["n"]; X=dat["X"].astype(np.int64); q=dat["q"]
    rng=np.random.default_rng(11010300+len(name))
    # exhaustive support 1,2
    top=[]  # heap of (p1, tuple)
    cands=[]
    for j in range(n):
        for aa in (1,2,3):
            a=np.zeros(n,dtype=np.int16); a[j]=aa; cands.append(a)
    for j in range(n):
        for aa in (1,2,3):
            for l in range(j+1,n):
                for bb in range(1,7):
                    a=np.zeros(n,dtype=np.int16); a[j]=aa; a[l]=bb; cands.append(a)
    for a in cands:
        v=float(q[((X@a.astype(np.int64))%7).__eq__(1)].sum()) if False else None
        vals=(X@a.astype(np.int64))%7
        p1=float(q[(vals==1)|(vals==6)].sum())
        if len(top)<12: heapq.heappush(top,(p1,tuple(int(x) for x in a)))
        elif p1>top[0][0]: heapq.heapreplace(top,(p1,tuple(int(x) for x in a)))
    # random supports
    ns={}
    for k,cnt in ((3,cfg[name][1]),(4,cfg[name][0]),(5,cfg[name][2])):
        for _ in range(cnt):
            idx=rng.choice(n,size=k,replace=False)
            a=np.zeros(n,dtype=np.int16); a[idx]=rng.integers(1,7,size=k)
            vals=(X@a.astype(np.int64))%7; p1=float(q[(vals==1)|(vals==6)].sum())
            if len(top)<12: heapq.heappush(top,(p1,tuple(int(x) for x in a)))
            elif p1>top[0][0]: heapq.heapreplace(top,(p1,tuple(int(x) for x in a)))
        ns[k]=cnt
    # coordinate starts + top starts + random starts
    starts=[np.array(t,dtype=np.int16) for _,t in sorted(top)[-8:]]
    for j in range(n):
        a=np.zeros(n,dtype=np.int16); a[j]=1; starts.append(a)
    hb=(0,None,0)
    for st in starts:
        a,p1,it=hill(dat,st)
        if p1>hb[0]: hb=(p1,a.copy(),it)
    ph=None
    if name in ("n21","n24new"):
        a,p1,flag=pair_hill(dat,hb[1]); ph={"p1":float(p1),"a":[int(x) for x in a],"converged":bool(flag)}
    cands2=[(hb[0],hb[1],'hill')]
    if ph: cands2.append((ph["p1"],np.array(ph["a"],dtype=np.int16),'pair_hill'))
    cands2.append((top[-1][0],np.array(top[-1][1],dtype=np.int16),'sample'))
    bp,bt,src=max(cands2,key=lambda z:z[0])
    p1,p2,p3=ev(dat,bt); ex=exact_for(dat,bt)
    ALL[name]={"n":n,"pairs":dat["pairs"],"Z":str(dat["ZD"])[:100],"sample_counts":ns,
      "support2_exhaustive_max":float(top[-1][0]) if False else None,
      "top_samples":[{"p1":float(v),"a":list(t)} for v,t in sorted(top)[-3:]],
      "coord_max":max(float(v) for v,t in top if sum(1 for x in t if x!=0)<=1) if any(sum(1 for x in t if x!=0)==1 for v,t in top) else None,
      "best_p1":p1,"best_a":[int(x) for x in bt],"source":src,"hill":{"p1":hb[0],"it":hb[2],"a":[int(x) for x in hb[1]]},
      "pair_hill":ph,"p1_exact":ex,"margin_pstar":PSTAR-p1,
      "above_pstar":bool(p1>PSTAR)}
    print(name,"best",p1,"src",src,"p2",p2,"p3",p3,"margin",PSTAR-p1,"elapsed",time.time()-t0,flush=True)
    print("  top samples",[(round(v,6),sum(1 for x in t if x!=0)) for v,t in sorted(top)[-4:]],"hill",hb[0],"pair",ph["p1"] if ph else None,flush=True)
(OUT/"04_physical_functional_search.json").write_text(json.dumps({"scope":"D_B signed-ternary search only (search not proof)","pstar":PSTAR,"results":ALL,"elapsed_s":time.time()-t0},indent=1))
