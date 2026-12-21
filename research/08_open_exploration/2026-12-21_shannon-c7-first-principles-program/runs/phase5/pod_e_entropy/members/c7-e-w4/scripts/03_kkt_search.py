#!/usr/bin/env python3
"""Phase-5 task 2: targeted KKT support-swap search for TRMI(1/8) violations
at n=2,3, s in {14/25,57/100,29/50,59/100,3/5}.  A candidate is a valid KKT
point iff W_SS p = m1, p_S>0, (Wp)_x>=m off S.  We hill-climb beta=Delta/(I/n)
over support swaps and report the minimum; best candidates at s=3/5 are
re-verified in exact rational arithmetic (Fraction KKT solve) in
scripts/04_exact_kkt_verify.py.
"""
import json, math, itertools, time, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7
A1=np.zeros((N,N))
for i in range(N): A1[i,(i+1)%N]=1; A1[i,(i-1)%N]=1
def build(n,s):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    W=np.zeros((Nn,Nn)); Ac=np.zeros((Nn,Nn))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok:
                W[i,j]=s**a; Ac[i,j]=a
    return states,W,Ac
def solve_kkt(W,S):
    S=list(S); k=len(S)
    WS=W[np.ix_(S,S)]
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=WS; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(Aa,b)
    except np.linalg.LinAlgError: return None
    pv=sol[:k]; m=sol[k]
    if np.any(pv<=1e-10): return None
    p=np.zeros(W.shape[0]); p[S]=pv
    Wp=W@p
    on=float(np.max(np.abs(Wp[S]-m)))
    comp=np.ones(W.shape[0],bool); comp[S]=False
    off=float(np.min(Wp[comp]-m)) if comp.any() else float('inf')
    if on>1e-8 or off<-1e-8: return None
    return p,m,pv,S,on,off
def beta_of(p,m,Ac,n,s):
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    # E[a] = p^T (W_s ∘ a) p / m ; W_s not passed; use Ac and s powers
    # caller passes W separately
    return H
def stats(p,m,W,Ac,n,s):
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    E=float(p@(W*Ac)@p)/m
    Delta=(H+math.log(m))/n; Lam=E/n; I=E*math.log(s)+math.log(1/m)
    beta=Delta/(I/n)
    return {"H":H,"m":m,"E":E,"Lambda":Lam,"I_q":I,"I_over_n":I/n,"Delta":Delta,"beta":beta}
def search(n,s,S0,trials=1500,seed=0,temp=0.01):
    states,W,Ac=build(n,s)
    rng=np.random.default_rng(seed)
    cur=solve_kkt(W,S0)
    if cur is None: return {"error":"start not KKT","S":S0}
    curres=stats(cur[0],cur[1],W,Ac,n,s)
    best=(curres["beta"],cur[3],curres)
    curS=set(cur[3]); curp,curm=cur[0],cur[1]; curbeta=curres["beta"]
    allv=set(range(W.shape[0])); tries=0; acc=0
    t0=time.time()
    for it in range(trials):
        rem=rng.choice(list(curS)); outside=list(allv-curS)
        add=rng.choice(outside) if outside else None
        newS=sorted((curS-{rem})|({add} if add is not None else set()))
        cand=solve_kkt(W,newS); tries+=1
        if cand is None: continue
        p,m,pv,S,on,off=cand; st=stats(p,m,W,Ac,n,s); b=st["beta"]
        if b<curbeta or rng.random()<temp*math.exp(-(b-curbeta)*100):
            curS=set(S); curp,curm=p,m; curbeta=b; acc+=1
            if b<best[0]:
                best=(b,S,st)
                print("  n=%d s=%.2f new best beta=%.6f supp=%d m=%.8f off=%.2e t=%.1f"%(n,s,b,len(S),m,off,time.time()-t0),flush=True)
    return {"n":n,"s":s,"start_support":[int(x) for x in S0],"best_beta":float(best[0]),"best_support":[int(x) for x in best[1]],
            "best_stats":best[2],"tries":tries,"accepted":acc,"time_s":time.time()-t0}
if __name__=="__main__":
    res=[]
    # n=2 starts
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    S20=None
    for o in d["results"]:
        if o["name"]=="n2_s_3over5": S20=o["support"]
    for s in [0.60,0.59,0.58]:
        r=search(2,s,S20,trials=3000,seed=11+int(s*100)); res.append(r)
        print("N2 DONE s",s,"best",r.get("best_beta"),"tries",r.get("tries"),flush=True)
    # n=3 starts from phase1 refined supports + S62/S65 at .6
    with open(PH1/"n3_refine.json") as f: d=json.load(f)
    starts={}
    for o in d["rows"]:
        if "refined_support" in o: starts[round(o["s"],2)]=o["refined_support"]
    # S62/S65 at .6
    import re
    ROOT=RUNS.parents[3]
    txt=(ROOT/'research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md').read_text()
    S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
    S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
    for s,seed in [(0.60,1),(0.59,2),(0.58,3),(0.57,4),(0.56,5)]:
        S0=starts.get(s,starts.get(0.6))
        r=search(3,s,S0,trials=1200 if s==0.60 else 700,seed=100+seed); res.append(r)
        print("N3 DONE s",s,"start beta",r.get("best_beta"),"supp",len(r.get("best_support",[])),"tries",r.get("tries"),flush=True)
    for nm,S0 in [("S62",S62),("S65",S65)]:
        r=search(3,0.60,S0,trials=2500,seed=200+len(nm)); r["start_label"]=nm; res.append(r)
        print("N3 DONE",nm,"best",r.get("best_beta"),"supp",len(r.get("best_support",[])),flush=True)
    with open(OUT/"kkt_search.json","w") as f: f.write(json.dumps({"rows":res},indent=2)+"\n")
