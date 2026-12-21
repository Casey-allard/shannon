#!/usr/bin/env python3
"""Phase-6: n=2 s=3/5 KKT search by random-support sampling + coverage hill-climbing.
Uses support stationarity W_SS p=m1; coverage slacks min_z (Wp)_z-m >=0.
No second-order filter (KKT class includes saddles)."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT
s=.6; n=2; N=49; W=tensor_W(s,n)
def solve(S):
    Sl=sorted(S); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: return None
    pS=sol[:k]; m=float(sol[k])
    if pS.min()<=1e-10: return None
    p=np.zeros(N); p[Sl]=pS; Wp=W@p
    Sset=set(Sl); sl=min(Wp[i]-m for i in range(N) if i not in Sset)
    return Sl,p,pS,m,float(sl)
rng=np.random.default_rng(880); cands=[]; t0=time.time()
for t in range(15000):
    k=int(rng.integers(4,42)); S=np.sort(rng.choice(N,size=k,replace=False)); r=solve(S)
    if r is None: continue
    Sl,p,pS,m,sl=r
    if sl>-1e-8:
        f=features(p,s,n); ratio=f['Delta']/(f['Iq']/n)
        cands.append((ratio,dict(support=Sl,ratio=ratio,m=m,slack=sl)))
    # keep top by slack for hillclimb (max 50)
cands.sort(key=lambda x:-x[1]['slack'])
seeds=[c[1] for c in cands[:20]]
if not seeds:
    # collect best slack from random positive stationary
    best_slack=[]
    rng=np.random.default_rng(881)
    for t in range(5000):
        k=int(rng.integers(4,42)); S=np.sort(rng.choice(N,size=k,replace=False)); r=solve(S)
        if r is None: continue
        Sl,p,pS,m,sl=r
        best_slack.append((sl,Sl))
    best_slack.sort(reverse=True); seeds=[dict(support=Sl,ratio=None,m=None,slack=sl) for sl,Sl in best_slack[:20]]
print('KKT candidates found directly:',len(cands),'seeds',len(seeds),'best initial slack',seeds[0]['slack'] if seeds else None,flush=True)
best_kkt=[]; best_slack_seen=seeds[0]['slack'] if seeds else -1e9
for sd in seeds:
    cur=set(sd['support']); cur_slack=sd['slack']; cur_rec=sd
    for step in range(150):
        outside=[i for i in range(N) if i not in cur]; innlist=sorted(cur); improved=False
        # sample 40 swaps
        for _ in range(40):
            inn=int(rng.choice(innlist)); out=int(rng.choice(outside))
            S=(cur-{inn})|{out}; r=solve(S)
            if r is None: continue
            Sl,p,pS,m,sl=r
            if sl>cur_slack+1e-10:
                cur=set(Sl); cur_slack=sl; improved=True
                if sl>-1e-8:
                    f=features(p,s,n); ratio=f['Delta']/(f['Iq']/n); rec=dict(support=Sl,ratio=float(ratio),m=m,slack=sl,Delta=f['Delta'],Iq=f['Iq'])
                    best_kkt.append(rec)
                    print('KKT found ratio',ratio,'supp',len(Sl),'slack',sl,flush=True)
                break
        if not improved: break
out=dict(direct_KKT_count=len(cands),direct_best=min((c[1] for c in cands),key=lambda r:r['ratio']) if cands else None,
         hillclimb_KKT_count=len(best_kkt),hillclimb_best=min(best_kkt,key=lambda r:r['ratio']) if best_kkt else None,
         wall_seconds=round(time.time()-t0,1))
(OUT/'kkt_coverage_hillclimb.json').write_text(json.dumps(out,indent=1)+'\n')
print(json.dumps(out,indent=1)); print('wrote',OUT/'kkt_coverage_hillclimb.json')
