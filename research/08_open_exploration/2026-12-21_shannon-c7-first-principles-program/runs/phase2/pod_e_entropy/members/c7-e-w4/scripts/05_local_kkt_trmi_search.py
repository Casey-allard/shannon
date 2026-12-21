#!/usr/bin/env python3
"""Random support-swap search over exact float KKT points at n=3, s=3/5 for a
local-KKT TRMI(1/8) counterexample.  Starts from the exact strict-local KKT
witnesses S62 (beta=0.127298, closest to 1/8) and S65 (beta=0.137190).
A candidate is accepted only if it is a genuine KKT point (p>0 on support,
zero on-support residual, nonneg off-support slacks).  We report the minimum
beta found; all such points are local KKT, not global.
"""
import re,json,math,itertools,time,random
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def find_root(p):
    for par in [p]+list(p.parents):
        if (par/'PLAN.md').exists() and (par/'research/07_mechanism_campaigns').exists(): return par
ROOT=find_root(HERE)
N=7; STATES=list(itertools.product(range(7),repeat=3))
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
W=np.zeros((343,343)); Ac=np.zeros((343,343))
for i,x in enumerate(STATES):
    for j,y in enumerate(STATES):
        a=a_of(x,y)
        if a is not None:
            W[i,j]=0.6**a; Ac[i,j]=a
txt=(ROOT/'research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md').read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
s=0.6; lns=math.log(s)
def kkt_solve(S):
    S=list(S); k=len(S)
    M=W[np.ix_(S,S)]
    A=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    A[:k,:k]=M; A[:k,k]=-1.0; A[k,:k]=1.0; b[k]=1.0
    try: sol=np.linalg.solve(A,b)
    except np.linalg.LinAlgError: return None
    pv=sol[:k]; m=sol[k]
    if np.any(pv<=1e-10): return None
    p=np.zeros(343); p[S]=pv
    Wp=W@p
    on=float(np.max(np.abs(Wp[S]-m))) if k else 0
    comp=np.ones(343,bool); comp[S]=False
    off=float(np.min(Wp[comp]-m)) if comp.any() else float('inf')
    if on>1e-8 or off<-1e-8: return None
    H=-sum(float(v)*math.log(float(v)) for v in pv)
    E=float(p@(W*Ac)@p)/m
    Delta=(H+math.log(m))/3.0; Lam=E/3.0
    I=Lam*lns+math.log(1.0/m)/3.0
    beta=Delta/I if I>0 else None
    return {"S":S,"p":p,"m":float(m),"H":H,"Delta":Delta,"Lambda":Lam,"I_over_n":I,"beta":beta,"off":off}
def search(S0,ntrials=4000,seed=0):
    rng=random.Random(seed)
    cur=kkt_solve(S0)
    if cur is None: return {"error":"start infeasible"}
    best=cur; curS=set(S0); tried=0; accepted=0
    allv=set(range(343))
    t0=time.time()
    for it in range(ntrials):
        # propose swap: remove one support (or none) and add one outside (or none)
        if len(curS)==0: break
        rem=rng.choice(list(curS))
        outside=list(allv-curS)
        add=rng.choice(outside) if outside else None
        newS=sorted((curS-{rem})|({add} if add is not None else set()))
        cand=kkt_solve(newS); tried+=1
        if cand is None: continue
        # accept if beta improves or randomly with some temperature
        if cand["beta"] is not None and (cur["beta"] is None or cand["beta"]<cur["beta"] or rng.random()<0.02):
            cur=cand; curS=set(newS); accepted+=1
            if cand["beta"] is not None and (best["beta"] is None or cand["beta"]<best["beta"]):
                best=cand
                print("  new best beta=%.6f support=%d m=%.8f off=%.2e time=%.1fs"%(best["beta"],len(best["S"]),best["m"],best["off"],time.time()-t0),flush=True)
    return {"best":best,"tried":tried,"accepted":accepted,"time_s":time.time()-t0}
if __name__=="__main__":
    out={}
    for name,S0 in [("S62",S62),("S65",S65)]:
        print("start",name,flush=True)
        r=search(S0,ntrials=3000,seed=1)
        b=r.get("best")
        out[name]={"start_beta":kkt_solve(S0)["beta"],"tried":r.get("tried"),"accepted":r.get("accepted"),
                   "best_beta":b["beta"] if b else None,"best_support":b["S"] if b else None,
                   "best_m":b["m"] if b else None,"best_off":b["off"] if b else None,"time_s":r.get("time_s")}
        print(name,out[name]["start_beta"],"->",out[name]["best_beta"],"support",len(out[name]["best_support"]) if out[name]["best_support"] else None,flush=True)
    with open(OUT/"local_kkt_trmi_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
