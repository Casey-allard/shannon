#!/usr/bin/env python3
"""Exact rational KKT verification (n=3,s=3/5; n=2,s=3/5) of the best
support-swap KKT candidates from 03_kkt_search.py, plus exact rational
TRMI/RENYI(3/2)/RENYI-LP values (70-digit Decimal logs/sqrt).
"""
import json, math, itertools
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
getcontext().prec=70
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7
def D(fr): return Decimal(fr.numerator)/Decimal(fr.denominator)
def solve_lin(M,b):
    n=len(M); A=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return None
        A[c],A[piv]=A[piv],A[c]; pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for k in range(c,n+1): A[r][k]-=fac*A[c][k]
    return [A[i][n]/A[i][i] for i in range(n)]
def kkt_exact(states,S,s):
    k=len(S); pos={v:t for t,v in enumerate(S)}; Nn=len(states)
    # adjacency weight row
    def a_of(x,y):
        a=0
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: return None
        return a
    M=[]; b=[]
    for i in S:
        row=[F(0)]*(k+1)
        for j in S:
            a=a_of(states[i],states[j])
            if a is not None: row[S.index(j)]=s**a
        row[k]=F(-1); M.append(row); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b)
    if sol is None: return None
    p={S[t]:sol[t] for t in range(k)}; m=sol[k]
    if any(v<=0 for v in p.values()): return None
    Wp=[sum(p.get(j,F(0))*(s**a_of(states[i],states[j]) if a_of(states[i],states[j]) is not None else 0) for j in p) for i in range(Nn)]
    on=max(abs(Wp[i]-m) for i in S)
    off=min(Wp[i]-m for i in range(Nn) if i not in p)
    if on!=0 or off<0: return None
    # exact E and qx
    E=sum(p[x]*p[y]*(s**a)*a for x in S for y in S for a in [a_of(states[x],states[y])] if a is not None)/m
    qx=sum(v*v for v in p.values())/m
    return {"p":p,"m":m,"E":E,"qx":qx,"on":on,"off":off,"support":S}
def metrics_exact(res,n,s):
    p=res["p"]; m=res["m"]; E=res["E"]; qx=res["qx"]
    H=Decimal(0)
    for v in p.values():
        dv=D(v); H-=dv*dv.ln()
    md=D(m); sd=D(s)
    Delta=(H+md.ln())/n
    I=D(E)*sd.ln()+(Decimal(1)/md).ln()
    beta=Delta/(I/n)
    # RENYI 3/2
    r=sd**(Decimal(3)/Decimal(2)); states=res.get("states")
    fr=Decimal(0)
    # rebuild from support and states
    for x in res["support"]:
        for y in res["support"]:
            u=states[x]; v=states[y]; a=0; ok=True
            for uu,vv in zip(u,v):
                d=(uu-vv)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok:
                fr+=D(p[x])*D(p[y])*(r**a)
    D32=2*(fr/(md**Decimal('1.5'))).ln()
    ren=8*n*Delta/D32
    # RENYI-LP
    eta=1-qx; Lam=E/n; Ln=-(md.ln())
    if n==1: Fv=D(qx)+D(eta)*sd.sqrt()
    else:
        th=(D(n)*D(Lam)/D(eta)-1)/Decimal(n-1)
        Fv=D(qx)+D(eta)*((1-th)*sd.sqrt()+th*sd**(Decimal(n)/2))
    B=Ln+2*Fv.ln(); margin=8*n*Delta-B
    return {"H":float(H),"Delta":float(Delta),"beta":float(beta),"TRMI_pass":bool(beta>=Decimal(1)/8),
            "D32":float(D32),"RENYI32_ratio":float(ren),"RENYI32_pass":bool(ren>=1),
            "B_LP":float(B),"LP_margin":float(margin),"RENYI_LP_pass":bool(margin>=0)}
if __name__=="__main__":
    out={"n2":[],"n3":[]}
    # n=2 s=3/5 from R/S20 and S16 phase data: support from phase0 n2_exact
    states2=list(itertools.product(range(7),repeat=2))
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    for o in d["results"]:
        if o["name"]=="n2_s_3over5":
            res=kkt_exact(states2,o["support"],F(3,5)); res["states"]=states2
            met=metrics_exact(res,2,F(3,5))
            out["n2"].append({"label":"n2 S20 s=3/5","exact_KKT":True,"support":res["support"],"m":str(res["m"]),"E":str(res["E"]),"qx":str(res["qx"]),"off_slack":str(res["off"]),"on_residual":str(res["on"]),**met})
    # n=3 best supports from kkt_search + p*
    states3=list(itertools.product(range(7),repeat=3))
    with open(OUT/"kkt_search.json") as f: ks=json.load(f)
    cand=[]
    for r in ks["rows"]:
        if r["n"]==3 and abs(r["s"]-0.6)<1e-9:
            cand.append((r.get("start_label", "search"),r["best_support"]))
    with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
    cand.append(("p*",d["support"]))
    seen=set()
    for label,S in cand:
        key=tuple(S)
        if key in seen: continue
        seen.add(key)
        res=kkt_exact(states3,list(S),F(3,5))
        if res is None:
            out["n3"].append({"label":label,"support":S,"exact_KKT":False}); continue
        res["states"]=states3; met=metrics_exact(res,3,F(3,5))
        out["n3"].append({"label":label,"exact_KKT":True,"support":res["support"],"support_size":len(S),
                          "m":str(res["m"]),"E":str(res["E"]),"qx":str(res["qx"]),
                          "off_slack":str(res["off"]),"on_residual":str(res["on"]),**met})
        print(label,"exact KKT support",len(S),"beta=%.8f TRMIpass=%s RENYI=%.8f LPmargin=%.8f"%(
            met["beta"],met["TRMI_pass"],met["RENYI32_ratio"],met["LP_margin"]),flush=True)
    print("n2",out["n2"])
    with open(OUT/"exact_kkt_verify.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
