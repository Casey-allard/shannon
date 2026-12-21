#!/usr/bin/env python3
"""Exact coordinate-descent on the covering formulation for cyclic lattices.

Variables g_1..g_7 in (Z/M)^*; k is covered if some i has cyc(k*g_i,M) >= t.
Local search: for each coordinate i, given coverage from the other 6,
S_i = {k: no other coordinate covers k}; choose g_i minimizing #uncovered in S_i.
Column index g of cov equals the coordinate value g (g=0 unused).
"""
import numpy as np, sys, time, json

def is_prime(n):
    if n<2: return False
    if n%2==0: return n==2
    d=3
    while d*d<=n:
        if n%d==0: return False
        d+=2
    return True

def build_cov(M,t):
    gs=np.arange(1,M,dtype=np.int64)
    E=np.minimum(np.arange(M),M-np.arange(M))>=t
    cov=np.zeros((M,M),dtype=bool)  # cov[k, g] : k covered by coordinate g
    for k in range(1,M):
        cov[k,1:]=E[(k*gs)%M]
    return cov

def greedy_greedy(M,cov,t):
    gs=[1]
    cnt=cov[:,1].astype(np.int16).copy()
    for step in range(1,7):
        U=(cnt==0); U[0]=False
        Uidx=np.nonzero(U)[0]
        sc=cov[Uidx,:].sum(axis=0)
        g=int(sc.argmax())
        gs.append(g)
        cnt+=cov[:,g]
    return gs

def local_search(M,cov,gs,max_sweeps=60,verbose=True):
    gs=list(gs)
    cnt=sum(cov[:,g].astype(np.int16) for g in gs).astype(np.int16)
    if verbose: print(' start gs',gs,'uncovered',int((cnt[1:]==0).sum()),flush=True)
    for sweep in range(max_sweeps):
        improved=False
        for i in range(7):
            old=gs[i]
            base=cnt-cov[:,old]
            base[0]=1
            S=np.nonzero(base==0)[0]
            scores=(~cov[S,:]).sum(axis=0) if len(S) else np.zeros(M,dtype=int)
            scores[0]=10**9
            cur=int(scores[old]) if len(S) else 0
            if len(S)==0: continue
            gbest=int(scores.argmin())
            new=int(scores[gbest])
            if new<cur:
                cnt=base.astype(np.int16)+cov[:,gbest].astype(np.int16)
                gs[i]=gbest; improved=True
                if verbose: print(f'  sweep {sweep} coord {i}: {old}->{gbest} uncovered {int((cnt[1:]==0).sum())}',flush=True)
        un=int((cnt[1:]==0).sum())
        if un==0 or not improved: break
    return gs,int((cnt[1:]==0).sum())

if __name__=='__main__':
    primes=[m for m in range(3904,3930) if is_prime(m)]
    print('primes',primes,flush=True)
    from cyc import eval_all, order_g
    for M in primes[:5]:
        t=(2*M+6)//7
        t0=time.time()
        cov=build_cov(M,t)
        gs0=greedy_greedy(M,cov,t)
        gs,un=local_search(M,cov,gs0)
        arr=eval_all(gs,M)
        ok=bool(arr.min()>=t) and order_g(gs,M)==M
        print(f'M={M} t={t} gs={gs} uncovered={un} exact_min={int(arr.min())} order={order_g(gs,M)} OK={ok} time={time.time()-t0:.1f}',flush=True)
        if ok:
            json.dump({'M':M,'t':t,'g':[int(x) for x in gs],'min_cyc':int(arr.min()),'order':int(order_g(gs,M)),'kind':'cyclic_prime'},open(f'candidate_M{M}.json','w'),indent=1)
