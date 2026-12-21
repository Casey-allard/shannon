#!/usr/bin/env python3
"""Simulated annealing over cyclic covering variables g_1=1,g_2..g_7 in F_M^*."""
import numpy as np, sys, time, json, math
from local_cover import build_cov, local_search, greedy_greedy

def sa(M, seconds=60.0, seed=0, start=None, T0=2.0, Tmin=0.15, verbose=True):
    rng=np.random.default_rng(seed)
    t=(2*M+6)//7
    cov=build_cov(M,t)
    if start is None:
        gs=greedy_greedy(M,cov,t)
    else:
        gs=list(start)
    cnt=sum(cov[:,g].astype(np.int16) for g in gs).astype(np.int16)
    best=(int((cnt[1:]==0).sum()), list(gs))
    curU=best[0]
    t0=time.time(); it=0; acc=0
    T=T0
    last_improve=time.time()
    while time.time()-t0 < seconds:
        # one move: pick coordinate 1..6 (g_0=1 fixed)
        i=int(rng.integers(1,7))
        newg=int(rng.integers(1,M))
        old=gs[i]
        if newg==old: continue
        diff=cov[:,newg].astype(np.int16)-cov[:,old].astype(np.int16)
        ncnt=cnt+diff
        nU=int((ncnt[1:]==0).sum())
        d=nU-curU
        if d<=0 or rng.random()<math.exp(-d/T):
            cnt=ncnt; gs[i]=newg; curU=nU; acc+=1
            if nU<best[0]:
                best=(nU,list(gs))
                if verbose: print(f't={time.time()-t0:.1f} it={it} uncovered={nU} gs={gs}',flush=True)
                if nU==0: break
                last_improve=time.time()
        it+=1
        # cooling/reheat schedule
        T=max(Tmin, T0*math.exp(-(time.time()-last_improve)/8.0))
    return best, gs, it, acc

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('M',type=int)
    ap.add_argument('--seconds',type=float,default=60.0)
    ap.add_argument('--seed',type=int,default=0)
    ap.add_argument('--T0',type=float,default=2.0)
    ap.add_argument('--start',type=str,default=None)
    a=ap.parse_args()
    M=a.M
    start=json.load(open(a.start))['g'] if a.start else None
    best,gs,it,acc=sa(M,a.seconds,seed=a.seed,start=start,T0=a.T0)
    t=(2*M+6)//7
    from cyc import eval_all, order_g
    arr=eval_all(gs,M)
    out={'M':M,'t':t,'g':[int(x) for x in gs],'uncovered':int((arr<t).sum()),'min_cyc':int(arr.min()),'order':int(order_g(gs,M)),'iterations':it,'accepted':acc,'seconds':a.seconds,'seed':a.seed}
    print('RESULT',json.dumps(out),flush=True)
    json.dump(out,open(f'sa_M{M}_s{a.seed}.json','w'),indent=1)
    if out['uncovered']==0:
        json.dump({'M':M,'t':t,'g':out['g'],'min_cyc':int(arr.min()),'order':out['order'],'kind':'cyclic_prime_sa'},open(f'candidate_M{M}.json','w'),indent=1)
