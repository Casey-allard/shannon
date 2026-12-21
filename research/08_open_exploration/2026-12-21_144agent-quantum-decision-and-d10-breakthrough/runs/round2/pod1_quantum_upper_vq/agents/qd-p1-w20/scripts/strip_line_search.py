#!/usr/bin/env python3
"""Heuristic complex line search for orthogonal-decomposition projective
packings of the strip graph G_m: slots (message i, column b), edges when
same message (distinct columns) or i!=j with cyclic |b-b'|<=1.
A feasible family of N rank-1 projections in C^d with N>3d gives a uniform-H
strip-local projection counterexample T=N/d>3.
Writes outputs/strip_line_search.json. Deterministic seed; heuristic only.
"""
import json, time, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"/"strip_line_search.json"

def pairs_for(slots):
    N=len(slots); ps=[]; qs=[]
    for p in range(N):
        (i,b)=slots[p]
        for q in range(p+1,N):
            (j,bp)=slots[q]
            if i==j or min((b-bp)%7,(bp-b)%7)<=1:
                ps.append(p); qs.append(q)
    return np.array(ps,dtype=np.int64),np.array(qs,dtype=np.int64)

def optimize(d,slots,iters=700,restarts=3,seed=0):
    g=np.random.default_rng(seed); N=len(slots)
    pi,pj=pairs_for(slots)
    if len(pi)==0: return 0.0,None
    best=1e9; bestX=None
    for tr in range(restarts):
        X=(g.normal(size=(d,N))+1j*g.normal(size=(d,N)))
        X/=np.linalg.norm(X,axis=0)
        lr=0.3
        for it in range(iters):
            C=(X[:,pi].conj()*X[:,pj]).sum(axis=0)
            L=float((np.abs(C)**2).sum())
            if L<best: best=L; bestX=X.copy()
            if best<1e-26: return best,bestX
            G=np.zeros_like(X)
            np.add.at(G.T, pi, (np.conj(C)[:,None]*X[:,pj].T))
            np.add.at(G.T, pj, (C[:,None]*X[:,pi].T))
            # tangent: subtract component along X (Re <X,G>)
            G-=np.sum((X.conj()*G).real,axis=0)[None,:]*X
            Xn=X-lr*G; Xn/=np.linalg.norm(Xn,axis=0)
            Cn=(Xn[:,pi].conj()*Xn[:,pj]).sum(axis=0)
            Ln=float((np.abs(Cn)**2).sum())
            if Ln<L: X=Xn; lr=min(lr*1.08,1.0)
            else:
                lr*=0.5
                if lr<1e-12: break
        if best<1e-24: break
    return best,bestX

def random_pattern(rng,m,d,N):
    if N>min(7,d)*m: return None
    while True:
        counts=[0]*m
        ok=True
        for _ in range(N):
            choices=[i for i in range(m) if counts[i]<min(d,7)]
            if not choices: ok=False; break
            i=choices[int(rng.integers(len(choices)))]; counts[i]+=1
        if ok and all(c<=d for c in counts): break
    slots=[]
    for i,c in enumerate(counts):
        cols=rng.choice(7,size=c,replace=False)
        slots += [(i,int(b)) for b in cols]
    return slots

def main():
    rng=np.random.default_rng(20261221)
    budget=float(sys.argv[1]) if len(sys.argv)>1 else 45.0
    t0=time.time(); records=[]; best_by_d={}
    for d in [4,5,6,7]:
        target=3*d+1
        best=(1e9,None)
        for m in [6,7,8,9,11]:
            if target>min(7,d)*m: continue
            for trial in range(40):
                slots=random_pattern(rng,m,d,target)
                if slots is None: continue
                val,X=optimize(d,slots,iters=350,restarts=1,seed=int(rng.integers(1<<30)))
                if val<best[0]:
                    best=(val,slots)
                if val<1e-22:
                    records.append({"d":d,"m":m,"N":target,"feasible":True,"loss":val,"slots":slots,"maxT":target/d})
                    best_by_d[str(d)]={"loss":val,"slots":slots,"found":True,"N":target}
                    break
                if time.time()-t0>budget: break
            if best_by_d.get(str(d),{}).get("found") or time.time()-t0>budget: break
        if str(d) not in best_by_d:
            best_by_d[str(d)]={"loss":best[0],"slots":best[1],"found":False,"N":target}
        print("d",d,"best loss",best[0],"elapsed",round(time.time()-t0,1),flush=True)
        if time.time()-t0>budget: break
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps({"note":"heuristic complex line search for orthogonal-decomposition projection packings of strip graph G_m; positive loss is NOT a proof","budget_s":budget,"best_by_d":best_by_d,"feasible_records":records,"elapsed_s":round(time.time()-t0,2)},indent=2)+"\n")
    print("wrote",OUT)

if __name__=="__main__": main()
