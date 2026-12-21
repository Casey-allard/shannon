#!/usr/bin/env python3
"""High-precision (Decimal, 60 digits) rational-endpoint brackets for:
  n=2 S16 branch: TRMI beta=1/8 root and RENYI(3/2) ratio=1 root (exact rational
    KKT solution at rational s, 60-digit Decimal logs/sqrt);
  n=3 local branch (support87 KKT, numeric float solve): TRMI and RENYI roots.
All endpoints are explicit rationals; n=2 values use exact rational p,m and
60-digit Decimal; n=3 endpoints are rational but evaluation is float KKT.
"""
import json, math, itertools, runpy
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
getcontext().prec=70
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
def solve_lin(M,b):
    n=len(M); AA=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if AA[r][c]!=0),None)
        if piv is None: return None
        AA[c],AA[piv]=AA[piv],AA[c]; pv=AA[c][c]
        for r in range(n):
            if r!=c and AA[r][c]!=0:
                fac=AA[r][c]/pv
                for k in range(c,n+1): AA[r][k]-=fac*AA[c][k]
    return [AA[i][n]/AA[i][i] for i in range(n)]
S16=[0,4,5,7,9,18,20,22,27,31,33,35,36,40,44,45]
def D(fr): return Decimal(fr.numerator)/Decimal(fr.denominator)
def n2_decimal(s):
    k=len(S16); pos={v:t for t,v in enumerate(S16)}
    M=[]; b=[]
    for i in S16:
        row=[F(0)]*k
        for t,j in enumerate(S16):
            a=a2_of(states2[i],states2[j])
            if a is not None: row[t]=s**a
        M.append(row+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b); p={S16[t]:sol[t] for t in range(k)}; m=sol[k]
    sd=D(s); md=D(m)
    H=Decimal(0)
    for v in p.values():
        dv=D(v); H-=dv*dv.ln()
    Delta=(H+md.ln())/2
    E=Decimal(0)
    for x in S16:
        for y in S16:
            a=a2_of(states2[x],states2[y])
            if a is not None and p.get(y,0)!=0:
                E+=D(p[x])*D(p[y])*(sd**a)*a/md if False else D(p[x]*p[y]*(s**a)*a/m)
    Lam=E/2; I=E*sd.ln()+(Decimal(1)/md).ln()
    beta=Delta/(I/2)
    r=sd**(Decimal(3)/Decimal(2))
    fr=Decimal(0)
    for x in S16:
        for y in S16:
            a=a2_of(states2[x],states2[y])
            if a is not None:
                fr+=D(p[x]*p[y])*(r**a)
    D32=2*(fr/(md**Decimal('1.5'))).ln()
    ren=8*2*Delta/D32
    return {"s":str(s),"beta":float(beta),"renyi_ratio":float(ren),"Delta":float(Delta),"D32":float(D32)}
pairs=[
 ("n2_TRMI",F(65949856,100000000),F(65949857,100000000)),
 ("n2_RENYI32",F(65865128,100000000),F(65865129,100000000)),
]
res={"n2_brackets":[]}
for name,lo,hi in pairs:
    rl=n2_decimal(lo); rh=n2_decimal(hi)
    valname="beta" if "TRMI" in name else "renyi_ratio"
    target=0.125 if "TRMI" in name else 1.0
    ok=(rl[valname]-target)*(rh[valname]-target)<0
    res["n2_brackets"].append({"name":name,"lo":[lo.numerator,lo.denominator],"hi":[hi.numerator,hi.denominator],
        "lo_val":rl[valname],"hi_val":rh[valname],"target":target,"bracket_contains_root":bool(ok),"lo_eval":rl,"hi_eval":rh})
    print(name,"lo",rl[valname],"hi",rh[valname],"bracketed",ok)
# n=3 support87 numeric
mod=runpy.run_path(str(HERE/"01_n3_trmi_boundary.py"))
fista=mod["fista"]; active_set=mod["active_set"]; stats=mod["stats"]
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
pstar=np.zeros(343)
for idx,w in zip(d["support"],d["weights"]): pstar[idx]=float(F(w))
p=pstar
for s in [0.605,0.610,0.615]:
    x=fista(p,s,3,iters=8000); ref=active_set(x,s,3); p=ref[0] if ref else x
S87=sorted(np.nonzero(p>1e-12)[0].tolist())
# verify active set; store
def Wapply_n3(p,s):
    x=np.asarray(p,float).reshape((7,)*3); W=np.eye(7)+s*A
    for ax in range(3): x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def n3_kkt_float(s,S):
    k=len(S); M=np.zeros((k,k))
    for ii,i in enumerate(S):
        for jj,j in enumerate(S):
            # a3
            xi=states3[i]; yj=states3[j]; a=0; ok=True
            for u,v in zip(xi,yj):
                dd=(u-v)%7
                if dd in (1,6): a+=1
                elif dd==0: pass
                else: ok=False; break
            M[ii,jj]=s**a if ok else 0.0
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=M; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    sol=np.linalg.solve(Aa,b); pf=np.zeros(343); pf[S]=sol[:k]
    m=sol[k]; H=-sum(v*math.log(v) for v in sol[:k] if v>0)
    # stats via shifts
    E=0.0
    for delta in itertools.product((-1,0,1),repeat=3):
        a=sum(1 for x in delta if x!=0); shp=pf.reshape((7,)*3)
        for ax,x in enumerate(delta):
            if x: shp=np.roll(shp,x,axis=ax)
        E+=s**a*a*float((pf.reshape((7,)*3)*shp).sum())
    E/=m; Delta=(H+math.log(m))/3; I=E*math.log(s)+math.log(1/m)
    beta=Delta/(I/3); r=s**1.5; fr=float(pf@Wapply_n3(pf,r)); D32=2*math.log(fr/(m**1.5)); ren=8*3*Delta/D32
    return {"m":m,"beta":beta,"renyi_ratio":ren,"Delta":Delta,"D32":D32}
states3=list(itertools.product(range(7),repeat=3))
# bisections
def bisect(f,lo,hi,it=60):
    for _ in range(it):
        mid=(lo+hi)/2
        if f(mid)>0: lo=mid
        else: hi=mid
    return (lo+hi)/2
tr3=bisect(lambda s: n3_kkt_float(s,S87)["beta"]-0.125,0.6154,0.6156)
rr3=bisect(lambda s: n3_kkt_float(s,S87)["renyi_ratio"]-1.0,0.6149,0.6151)
print("n=3 roots: TRMI %.10f RENYI32 %.10f support87 size %d"%(tr3,rr3,len(S87)))
res["n3_support87"]=S87
res["n3_roots_float"]={"TRMI":tr3,"RENYI32":rr3}
# rational brackets width 1e-8
for nm,val in [("n3_TRMI",tr3),("n3_RENYI32",rr3)]:
    lo=F(int(math.floor(val*1e8)),10**8); hi=lo+F(1,10**8)
    vl=n3_kkt_float(float(lo),S87); vh=n3_kkt_float(float(hi),S87)
    key="beta" if "TRMI" in nm else "renyi_ratio"; target=0.125 if "TRMI" in nm else 1.0
    ok=(vl[key]-target)*(vh[key]-target)<0
    res.setdefault("n3_brackets",[]).append({"name":nm,"lo":[lo.numerator,lo.denominator],"hi":[hi.numerator,hi.denominator],
        "lo_val":vl[key],"hi_val":vh[key],"target":target,"bracket_contains_root":bool(ok),"note":"float KKT evaluation at rational endpoints"})
    print(nm,"float bracket",float(lo),float(hi),vl[key],vh[key],"bracketed",ok)
with open(OUT/"exact_brackets.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
