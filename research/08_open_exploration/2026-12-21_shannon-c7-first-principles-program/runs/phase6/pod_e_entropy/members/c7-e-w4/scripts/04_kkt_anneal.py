#!/usr/bin/env python3
"""Phase-6 task 1: KKT simulated annealing (support swap/add/remove) at n=2,3
and random small-support KKT search at n=3,4, s=3/5.  We minimize TRMI beta
over valid KKT points (W_SS p=m1, p>0, off-slack>=0); a beta<1/8 candidate
would be refined exactly in 05.  No global claim.
"""
import json, math, itertools, time, random, re
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; S=.6
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
def build(n,s):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    W=np.zeros((Nn,Nn)); Ac=np.zeros((Nn,Nn))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=a_of(x,y)
            if a is not None: W[i,j]=s**a; Ac[i,j]=a
    return states,W,Ac
def solve_kkt(W,Sset):
    S=sorted(Sset); k=len(S)
    if k==0: return None
    WS=W[np.ix_(S,S)]
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=WS; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(Aa,b)
    except np.linalg.LinAlgError: return None
    pv=sol[:k]; m=sol[k]
    if np.any(pv<=1e-10): return None
    p=np.zeros(W.shape[0]); p[S]=pv
    Wp=W@p; on=float(np.max(np.abs(Wp[S]-m)))
    comp=np.ones(W.shape[0],bool); comp[S]=False
    off=float(np.min(Wp[comp]-m)) if comp.any() else float('inf')
    if on>1e-8 or off<-1e-8: return None
    return p,m,pv,S,on,off
def stats(p,m,W,Ac,n,s):
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    E=float(p@(W*Ac)@p)/m
    Delta=(H+math.log(m))/n; Lam=E/n; I=E*math.log(s)+math.log(1/m); beta=Delta/(I/n) if I>0 else None
    return {"H":H,"m":float(m),"E":E,"Lambda":Lam,"I_q":I,"I_over_n":I/n,"Delta":Delta,"beta":beta}
def get_good_beta(p,W,Ac,n,s):
    if p is None: return None
    return stats(p,m=float(p@W@p) if False else None,W=W,Ac=Ac,n=n,s=s) if False else None
def anneal(n,s,S0,trials,seed,temp=0.02):
    states,W,Ac=build(n,s); rng=random.Random(seed)
    cur=solve_kkt(W,S0)
    if cur is None: return {"error":"bad start"}
    st=stats(cur[0],cur[1],W,Ac,n,s); curbeta=st["beta"]; curS=set(cur[3]); curst=st
    best=(curbeta,cur[3],st); allv=set(range(W.shape[0])); t0=time.time()
    for it in range(trials):
        T=temp*(1-it/trials)+1e-4
        move=rng.random()
        base=set(curS); add=None; rem=None
        if move<0.15 and len(curS)<min(W.shape[0],200):
            add=rng.choice(list(allv-curS))
        elif move<0.25 and len(curS)>2:
            rem=rng.choice(list(curS))
        else:
            rem=rng.choice(list(curS))
            outside=list(allv-curS); add=rng.choice(outside) if outside else None
        if rem is not None: base.discard(rem)
        if add is not None: base.add(add)
        Snew=sorted(base)
        cand=solve_kkt(W,Snew)
        if cand is None: continue
        p,m,pv,S,on,off=cand; st=stats(p,m,W,Ac,n,s); b=st["beta"]
        if b is None: continue
        if b<curbeta or rng.random()<math.exp(-(b-curbeta)/max(T,1e-9)):
            curS=set(S); curbeta=b; curst=st
            if b<best[0]:
                best=(b,S,st)
                print("  n=%d new best beta=%.6f supp=%d m=%.8f off=%.2e t=%.1f"%(n,b,len(S),m,off,time.time()-t0),flush=True)
    return {"n":n,"s":s,"start_support":[int(x) for x in S0],"best_beta":float(best[0]),
            "best_support":[int(x) for x in best[1]],"best_stats":best[2],"trials":trials,"time_s":time.time()-t0}
def random_small(n,s,kmax,trials,seed):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    rng=random.Random(seed); t0=time.time(); feas=[]; best=None
    for it in range(trials):
        k=rng.randint(2,kmax)
        Sset=set(rng.sample(range(Nn),k))
        S=sorted(Sset)
        # build local W_SS and a
        Wss=np.zeros((k,k)); Axx=np.zeros((k,k))
        for ii,i in enumerate(S):
            xi=states[i]
            for jj,j in enumerate(S):
                a=a_of(xi,states[j])
                if a is not None: Wss[ii,jj]=s**a; Axx[ii,jj]=a
        Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=Wss; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
        try: sol=np.linalg.solve(Aa,b)
        except np.linalg.LinAlgError: continue
        pv=sol[:k]; m=sol[k]
        if np.any(pv<=1e-10): continue
        # off-support check over all vertices
        ok=True; minoff=1e9
        pSset=set(S)
        for y in range(Nn):
            if y in pSset: continue
            cov=0.0; yy=states[y]; aa=0.0
            for ii,x in enumerate(S):
                a=a_of(yy,states[x])
                if a is not None: cov+=pv[ii]*(s**a)
            diff=cov-m
            if diff<minoff: minoff=diff
            if diff<-1e-9: ok=False; break
        if not ok: continue
        H=-sum(float(v)*math.log(float(v)) for v in pv)
        # exact E over support
        E=0.0
        for ii in range(k):
            for jj in range(k):
                a=Axx[ii,jj]
                if a>=0: E+=pv[ii]*pv[jj]*(s**a)*a
        E/=m; Delta=(H+math.log(m))/n; Lam=E/n; I=E*math.log(s)+math.log(1/m); beta=Delta/(I/n) if I>0 else None
        rec={"n":n,"k":k,"support":S,"m":float(m),"beta":beta,"Delta":Delta,"Lambda":Lam,"off_min_slack":minoff}
        feas.append(rec)
        if beta is not None and (best is None or beta<best["beta"]): best=rec
        if len(feas)<=10: print("  random small n=%d k=%d beta=%.5f"%(n,k,beta if beta else -1),flush=True)
    return {"n":n,"kmax":kmax,"trials":trials,"n_feasible":len(feas),"best_beta":best["beta"] if best else None,
            "best":best,"feasible":feas[:50],"time_s":time.time()-t0}
if __name__=="__main__":
    res={"anneal":[],"random_small":[]}
    # n=2 anneal from S20
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    S20=None
    for o in d["results"]:
        if o["name"]=="n2_s_3over5": S20=o["support"]
    r=anneal(2,S,S20,trials=6000,seed=1); res["anneal"].append(r); print("N2 anneal best",r.get("best_beta"),flush=True)
    # n=3 supports
    with open(PH1/"n3_refine.json") as f: d=json.load(f)
    S60=None
    for o in d["rows"]:
        if abs(o["s"]-.6)<1e-9: S60=o["refined_support"]
    ROOT=RUNS.parents[3]
    txt=(ROOT/'research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md').read_text()
    S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
    S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
    for nm,S0,tr in [("p*",S60,4000),("S62",S62,5000),("S65",S65,4000)]:
        r=anneal(3,S,S0,trials=tr,seed=10+len(nm)); r["start_label"]=nm; res["anneal"].append(r)
        print("N3 anneal",nm,"best",r.get("best_beta"),"supp",len(r.get("best_support",[])),flush=True)
    # random small supports n=3,4
    r3=random_small(3,S,15,2500,seed=31); res["random_small"].append(r3); print("random small n3",r3["n_feasible"],r3["best_beta"],flush=True)
    r4=random_small(4,S,10,600,seed=41); res["random_small"].append(r4); print("random small n4",r4["n_feasible"],r4["best_beta"],flush=True)
    with open(OUT/"kkt_anneal.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
