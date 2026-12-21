#!/usr/bin/env python3
"""Sharpen boundary roots:
 (A) n=2 exact phase-3 (S16) branch: TRMI beta=1/8 at s~0.6594985658 and
     RENYI(3/2) ratio=1 at s~? (between .65 and .66).  Float KKT bisection.
 (B) n=3 local continuation from p*: TRMI beta=1/8 and RENYI(3/2) ratio=1
     around s~0.6154; detect support transition (87 -> 57).
All numeric; exact rational bracket for (A) is produced separately.
"""
import json, math, itertools, time, runpy
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states2=[(i,j) for i in range(7) for j in range(7)]
A=np.zeros((N,N))
for i in range(N): A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
def a2_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
Wbase2=np.zeros((49,49)); Abase2=np.zeros((49,49))
for i,x in enumerate(states2):
    for j,y in enumerate(states2):
        a=a2_of(x,y)
        if a is not None: Abase2[i,j]=a
def stats_p(p,s,n):
    p=np.asarray(p,float)
    # use W construction via applyW-like tensor
    x=p.reshape((N,)*n); W=np.eye(N)+s*A
    y=x.copy()
    for ax in range(n): y=np.moveaxis(np.tensordot(W,y,axes=([1],[ax])),0,ax)
    m=float((x*y).sum())
    arr=x; E=0.0
    for delta in itertools.product((-1,0,1),repeat=n):
        a=sum(1 for d in delta if d!=0); shp=arr
        for ax,d in enumerate(delta):
            if d: shp=np.roll(shp,d,axis=ax)
        E+=s**a*a*float((arr*shp).sum())
    E/=m; H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; Lam=E/n; I=Lam*math.log(s)*n+math.log(1/m)
    beta=Delta/(I/n)
    r=s**1.5; xr=p.reshape((N,)*n); Wr=np.eye(N)+r*A; yr=xr.copy()
    for ax in range(n): yr=np.moveaxis(np.tensordot(Wr,yr,axes=([1],[ax])),0,ax)
    fr=float((xr*yr).sum()); D=2*math.log(fr/(m**1.5)); rr=8*n*Delta/D
    return m,Delta,Lam,beta,D,rr
# ---------- (A) n=2 S16 ----------
S16=[0,4,5,7,9,18,20,22,27,31,33,35,36,40,44,45]
def kkt_support(S,s):
    k=len(S); W=np.eye(N)+s*A; W2=np.kron(W,W)
    WS=W2[np.ix_(S,S)]; x=np.linalg.solve(WS,np.ones(k)); D=x.sum(); p=np.zeros(49); p[S]=x/D
    return p,1/D
def n2_quant(s):
    p,m=kkt_support(S16,s); m,D,L,beta,D32,rr=stats_p(p,s,2); return beta,rr
lo,hi=.65,.66
for _ in range(60):
    mid=(lo+hi)/2
    if n2_quant(mid)[1]>1.0: lo=mid
    else: hi=mid
renyi_root_2=(lo+hi)/2
lo,hi=.659,.66
for _ in range(60):
    mid=(lo+hi)/2
    if n2_quant(mid)[0]>0.125: lo=mid
    else: hi=mid
trmi_root_2=(lo+hi)/2
print("n=2 S16 roots: TRMI %.12f RENYI32 %.12f"%(trmi_root_2,renyi_root_2))
# ---------- (B) n=3 fine continuation ----------
mod=runpy.run_path(str(HERE/"01_n3_trmi_boundary.py"))
fista=mod["fista"]; active_set=mod["active_set"]; stats=mod["stats"]
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
pstar=np.zeros(343)
for idx,w in zip(d["support"],d["weights"]): pstar[idx]=float(F(w))
p=pstar
# go to .615 first
for s in [0.605,0.610,0.615]:
    x=fista(p,s,3,iters=8000); ref=active_set(x,s,3); p=ref[0] if ref else x
print("at .615 support", len(np.nonzero(p>1e-12)[0]))
fine=[]
for s in [0.615,0.6152,0.6154,0.6156,0.616,0.617,0.618,0.619,0.620]:
    x=fista(p,s,3,iters=6000); ref=active_set(x,s,3)
    if ref is not None:
        pf=ref[0]; st=stats(pf,s,3)
        fine.append({"s":s,"support":int(ref[1]),**{k:st[k] for k in ["m","Delta","Lambda","beta","D_32","renyi32_ratio"]}})
        p=pf
    else:
        st=stats(x,s,3); fine.append({"s":s,"support":int((x>1e-10).sum()),"mode":"fista",**{k:st[k] for k in ["m","Delta","Lambda","beta","D_32","renyi32_ratio"]}})
        p=x
    print("s=%.4f supp=%d beta=%.7f renyi=%.7f"%(s,fine[-1]["support"],fine[-1]["beta"],fine[-1]["renyi32_ratio"]))
out={"n2_S16_TRMI_root":trmi_root_2,"n2_S16_RENYI32_root":renyi_root_2,"n3_fine":fine,
     "note":"numeric bisection/KKT on local branches; global not claimed"}
with open(OUT/"roots_sharpened.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
