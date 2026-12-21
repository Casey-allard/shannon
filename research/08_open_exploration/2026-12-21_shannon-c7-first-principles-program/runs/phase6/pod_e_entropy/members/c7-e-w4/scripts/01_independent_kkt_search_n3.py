#!/usr/bin/env python3
"""Search for INDEPENDENT-SET KKT points at n=3, s=3/5 that violate TRMI(1/8).
S independent in C7^3, p uniform on S => W_SS=I, m=1/k, Delta=0, I_q=ln k.
KKT iff cov(y):=sum_{x in S} s^{a(y,x)} >= 1 for all y outside S.
Necessity: average cov <= k*(3^3-1)/(343-k); cov<=s*c_y<=s*(neighbours) so
need k>=25.  Search: random maximal independent sets + simulated annealing
swaps, sizes 25..33; want deficit sum max(0,1-cov) = 0.
"""
import json, math, itertools, random, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; S=.6; NV=343
states=list(itertools.product(range(7),repeat=3))
W=np.zeros((NV,NV),dtype=np.float32)
for i,x in enumerate(states):
    for j,y in enumerate(states):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: W[i,j]=S**a
np.fill_diagonal(W,1.0); Adj=(W>0)
def greedy_maximal(rng,limit=400):
    order=list(range(NV)); rng.shuffle(order); chosen=[]
    for v in order:
        if all(not Adj[v,u] for u in chosen):
            chosen.append(v)
            if len(chosen)>=limit: break
    return set(chosen)
def score(cov,Sset):
    out=np.ones(NV,bool); out[list(Sset)]=False
    acov=cov[out]
    return float(np.maximum(0.0,1.0-acov).sum()),float(acov.min()),int((acov<1-1e-9).sum())
def improve(Sset,iters,rng):
    z=np.zeros(NV); z[list(Sset)]=1; cov=W.astype(np.float64)@z
    cur=score(cov,Sset); best=(cur,set(Sset))
    T0=0.2; T1=1e-5
    for it in range(iters):
        T=T0*(T1/T0)**(it/iters)
        rem=rng.choice(tuple(Sset)); base=Sset-{rem}
        v=None
        for _ in range(80):
            w=rng.randrange(NV)
            if w in Sset or w==rem: continue
            if all(not Adj[w,u] for u in base): v=w; break
        if v is None: continue
        newS=base|{v}
        newcov=cov+W[:,v].astype(np.float64)-W[:,rem].astype(np.float64)
        ns=score(newcov,newS); delta=ns[0]-cur[0]
        if delta<=0 or rng.random()<math.exp(-delta/max(T,1e-9)):
            Sset=newS; cov=newcov; cur=ns
            if cur[0]<best[0][0] or (cur[0]==best[0][0] and cur[1]>best[0][1]):
                best=(cur,set(Sset))
                if cur[0]<=1e-12: return best
    return best
if __name__=="__main__":
    rng=random.Random(12345); t0=time.time()
    # initial statistics of maximal IS sizes
    sizes={}
    for _ in range(200):
        ss=greedy_maximal(rng); sizes[len(ss)]=sizes.get(len(ss),0)+1
    print("maximal IS size dist sample:",sorted(sizes.items()),flush=True)
    results=[]; found=None
    for trial in range(600):
        ss=greedy_maximal(rng)
        k=len(ss)
        # allow any k in [25,33]; if larger, remove random vertices down to 33 then let swaps work?
        if k>33:
            continue
        if k<25:
            continue
        Sset=ss
        # score and improve
        z=np.zeros(NV); z[list(Sset)]=1; cov=W.astype(np.float64)@z; sc=score(cov,Sset)
        if sc[0]>0:
            sc2,S2=improve(Sset,3000 if trial%50==0 else 800,rng)
        else:
            sc2,S2=sc,Sset
        results.append({"k":len(S2),"deficit":sc2[0],"mincov":sc2[1],"nbad":sc2[2]})
        if sc2[0]<=1e-12:
            found={"found":True,"k":len(S2),"support":sorted(S2),"score":sc2}; break
        if trial%50==0:
            b=min(results,key=lambda x:x["deficit"])
            print("trial",trial,"best deficit",b["deficit"],"k",b["k"],"mincov",b["mincov"],"elapsed",round(time.time()-t0,1),flush=True)
    if found:
        print("FOUND independent KKT!",found["k"],found["score"],flush=True)
        with open(OUT/"indep_kkt_found.json","w") as f: f.write(json.dumps(found,indent=2)+"\n")
    else:
        best=min(results,key=lambda x:x["deficit"])
        print("NO independent KKT found; best",best,"elapsed",time.time()-t0,flush=True)
        with open(OUT/"indep_kkt_search.json","w") as f: f.write(json.dumps({"best":best,"results":results[:100]},indent=2)+"\n")
