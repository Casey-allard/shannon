#!/usr/bin/env python3
"""Randomized greedy covering + local search for cyclic d=7 lattices, prime M."""
import numpy as np, sys, time, json
from local_cover import build_cov, local_search
from cyc import eval_all, order_g

def rand_greedy(M,cov,t,rng,slack=2,topk=None):
    gs=[1]
    cnt=cov[:,1].astype(np.int16).copy()
    for step in range(1,7):
        U=(cnt==0); U[0]=False
        Uidx=np.nonzero(U)[0]
        sc=cov[Uidx,:].sum(axis=0)
        sc[0]=-1
        mx=int(sc.max())
        if topk is not None:
            # top-k candidates
            k=min(topk, M-1)
            idx=np.argpartition(sc,-k)[-k:]
            cand=idx[sc[idx]>=mx-slack] if (sc[idx]>=mx-slack).any() else idx[np.argmax(sc[idx]):]
            g=int(rng.choice(cand))
        else:
            cand=np.nonzero(sc>=mx-slack)[0]
            g=int(rng.choice(cand))
        gs.append(g)
        cnt+=cov[:,g]
    return gs

def main():
    M=int(sys.argv[1]) if len(sys.argv)>1 else 3907
    ntrials=int(sys.argv[2]) if len(sys.argv)>2 else 300
    t=(2*M+6)//7
    rng=np.random.default_rng(12345)
    cov=build_cov(M,t)
    best=(10**9,None)
    t0=time.time()
    for tr in range(ntrials):
        slack=int(rng.choice([0,1,2,3,5,8,12]))
        gs=rand_greedy(M,cov,t,rng,slack=slack)
        # exact uncovered count
        arr=eval_all(gs,M)
        un=int((arr<t).sum())
        if un<best[0]:
            best=(un,gs)
            print(f'trial {tr} slack {slack}: uncovered {un} gs={gs} t={t} min={int(arr.min())}',flush=True)
        if un==0:
            print('FOUND',M,gs,flush=True)
            json.dump({'M':M,'t':t,'g':[int(x) for x in gs],'min_cyc':int(arr.min()),'kind':'cyclic_prime_randomgreedy'},open(f'candidate_M{M}.json','w'),indent=1)
            break
    print(f'done {ntrials} trials in {time.time()-t0:.1f}s best={best}',flush=True)

if __name__=='__main__': main()
