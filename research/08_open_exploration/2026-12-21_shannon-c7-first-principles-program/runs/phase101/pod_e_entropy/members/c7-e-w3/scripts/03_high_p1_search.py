#!/usr/bin/env python3
"""p101-w3 :: randomized low-support search + 1/2-coordinate hill for max P1 on D_B."""
import sys, json, time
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
def rref(M):
    M=np.array(M,dtype=np.int64)%7; rows,cols=M.shape; r=0; piv=[]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%7: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=(M[r]*pow(int(M[r,c]),5,7))%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return M[:r],piv
def build(name):
    Drep,wtrep,nrows=d03.build_pairs(name)
    target={"n21":13,"n24new":14,"n30new":19}[name]
    b=[]; cur=np.zeros((0,Drep.shape[1]),dtype=np.int64)
    for v in Drep:
        if not b: rk=1
        else:
            _R,_=rref(np.vstack([cur,v.astype(np.int64)[None,:]])); rk=_R.shape[0]
        if rk>len(b):
            b.append(v.astype(np.int64)); cur=np.array(b,dtype=np.int64)
            if len(b)==target: break
    basis=np.array(b,dtype=np.int64); d=len(b)
    _Rb,piv=rref(basis); P=piv[:d]; Bsub=basis[:,P]%7
    aug=np.hstack([Bsub,np.eye(d,dtype=np.int64)])%7
    for c in range(d):
        p=None
        for i in range(c,d):
            if aug[i,c]%7: p=i;break
        aug[[c,p]]=aug[[p,c]]; aug[c]=(aug[c]*pow(int(aug[c,c]),5,7))%7
        for i in range(d):
            if i!=c and aug[i,c]%7: aug[i]=(aug[i]-aug[i,c]*aug[c])%7
    T=((Drep[:,P]%7)@aug[:,d:]%7).astype(np.int16)
    wt=wtrep.astype(int); cw=np.bincount(wt,minlength=200)
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    Z=float(ZD); q=(2.0*u**wt)/Z
    return dict(T=T,basis=basis,q=q,wt=wt,ZD=ZD,Z=Z,d=d,pairs=len(wt))
def ev(T,q,t):
    vals=(T.astype(np.int64)@(np.asarray(t,dtype=np.int64)%7))%7
    return float(q[(vals==1)|(vals==6)].sum()), float(q[(vals==2)|(vals==5)].sum()), float(q[(vals==3)|(vals==4)].sum())
def hill(dat,t0,max_iter=60):
    T=dat["T"].astype(np.int16); q=dat["q"]; d=dat["d"]
    t=np.asarray(t0,dtype=np.int16)%7
    vals=((T.astype(np.int64)@t.astype(np.int64))%7).astype(np.int16)
    p1=float(q[(vals==1)|(vals==6)].sum())
    it=0
    while it<max_iter:
        it+=1; best=None; bg=p1+1e-14
        for j in range(d):
            Tj=T[:,j]
            for delta in range(1,7):
                nv=((vals.astype(np.int16)+delta*Tj)%7).astype(np.int16)
                v=float(q[(nv==1)|(nv==6)].sum())
                if v>bg: bg=v; best=(j,delta,nv)
        if best is None: break
        j,delta,vals=best; t[j]=(int(t[j])+delta)%7; p1=bg
    return t,p1,it
def pair_hill(dat,t0,max_iter=20):
    T=dat["T"].astype(np.int16); q=dat["q"]; d=dat["d"]
    t=np.asarray(t0,dtype=np.int16)%7
    vals=((T.astype(np.int64)@t.astype(np.int64))%7).astype(np.int16)
    p1=float(q[(vals==1)|(vals==6)].sum())
    for _ in range(max_iter):
        best=None; bg=p1+1e-14
        for j in range(d):
            for l in range(j+1,d):
                col=(T[:,j]*1)  # reuse
                for a in range(1,7):
                    v1=((vals.astype(np.int16)+a*T[:,j])%7).astype(np.int16)
                    for b in range(1,7):
                        nv=((v1+b*T[:,l])%7).astype(np.int16)
                        v=float(q[(nv==1)|(nv==6)].sum())
                        if v>bg: bg=v; best=(j,l,a,b,nv)
        if best is None: return t,p1,False
        j,l,a,b,vals=best; t[j]=(int(t[j])+a)%7; t[l]=(int(t[l])+b)%7; p1=bg
    return t,p1,True

ALL={}; t0=time.time()
cfg={"n21":(30000,10000,4000),"n24new":(12000,5000,1500),"n30new":(2500,800,300)}
for name in ["n21","n24new","n30new"]:
    dat=build(name); d=dat["d"]; T=dat["T"].astype(np.int64); q=dat["q"]
    rng=np.random.default_rng(1010300+len(name)); n4,n3,n5=cfg[name]
    best=(0,None)
    def sample(k,n):
        global best
        cnt=0
        for _ in range(n):
            idx=rng.choice(d,size=k,replace=False)
            t=np.zeros(d,dtype=np.int16)
            t[idx]=rng.integers(1,7,size=k)
            vals=(T@t.astype(np.int64))%7
            v=float(q[(vals==1)|(vals==6)].sum())
            cnt+=1
            if v>best[0]: best=(v,t.copy())
        return cnt
    ns={}
    for k,n in ((4,n4),(3,n3),(5,n5)): ns[k]=sample(k,n)
    # single-coordinate hill from top support4 hits: collect top20 during separate quick resample? just hill from best sample + coordinate best
    coord=[]
    for j in range(dat["T"].shape[0] if False else dat["T"].shape[1] if False else 21 if name=="n21" else (24 if name=="n24new" else 30)):
        pass
    # best coordinate functional
    bc=(0,None)
    for j in range(len(dat["T"][0]) if False else {"n21":21,"n24new":24,"n30new":30}[name]):
        tj=np.array([dat["basis"][k,j] for k in range(d)])%7
        vals=(T@tj)%7; v=float(q[(vals==1)|(vals==6)].sum())
        if v>bc[0]: bc=(v,tj.copy())
    starts=[best[1],bc[1]]
    for _ in range(4):
        idx=rng.choice(d,size=4,replace=False); t=np.zeros(d,dtype=np.int16); t[idx]=rng.integers(1,7,size=4); starts.append(t)
    hb=(0,None,0)
    for st in starts:
        t,p1,it=hill(dat,st)
        if p1>hb[0]: hb=(p1,t.copy(),it)
    # pair hill only n21/n24 (expensive) from hb
    ph=None
    if name in ("n21","n24new") and hb[1] is not None:
        t,p1,flag=pair_hill(dat,hb[1])
        ph={"p1":p1,"t":[int(x) for x in t],"converged":bool(flag)}
    bestall=max([best[0],hb[0],ph["p1"] if ph else 0])
    # pick corresponding t
    if hb[0]>=best[0] and (ph is None or hb[0]>=ph["p1"]): bt=hb[1]; bp1=hb[0]; source="hill"
    elif ph and ph["p1"]>=best[0]: bt=np.array(ph["t"],dtype=np.int16); bp1=ph["p1"]; source="pair_hill"
    else: bt=best[1]; bp1=best[0]; source="sample"
    p1,p2,p3=ev(T,q,bt)
    # exact decimal
    vals=(T@bt.astype(np.int64))%7
    counts={}
    for w,val in zip(dat["wt"],vals):
        cl=int(val)
        c=1 if cl in (1,6) else (2 if cl in (2,5) else (3 if cl in (3,4) else 0))
        counts[(int(w),c)]=counts.get((int(w),c),0)+1
    def mass(c):
        return Decimal(2)*sum(Decimal(int(v))*uD**int(w) for (w,cc),v in counts.items() if cc==c)/dat["ZD"]
    m1,m2,m3=mass(1),mass(2),mass(3)
    ALL[name]={"d":d,"pairs":dat["pairs"],"Z":str(dat["ZD"])[:100],"sample_counts":ns,
      "best_sample_p1":best[0],"best_coord_p1":bc[0],
      "hill":{"p1":hb[0],"t":[int(x) for x in hb[1]],"it":hb[2]},"pair_hill":ph,
      "best_p1":p1,"best_t":[int(x) for x in bt],"source":source,
      "p1_dec":str(m1),"p2_dec":str(m2),"p3_dec":str(m3),"p0_dec":str(Decimal(1)-m1-m2-m3),
      "margin_pstar":PSTAR-p1}
    print(name,"best",p1,"source",source,"p2",p2,"p3",p3,"margin",PSTAR-p1,"elapsed",time.time()-t0,flush=True)
(OUT/"03_high_p1_search.json").write_text(json.dumps({"scope":"D_B signed-ternary search only; not a proof","pstar":PSTAR,"results":ALL,"elapsed_s":time.time()-t0},indent=1))
