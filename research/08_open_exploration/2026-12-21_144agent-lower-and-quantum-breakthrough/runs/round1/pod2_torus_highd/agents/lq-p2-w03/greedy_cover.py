#!/usr/bin/env python3
"""Greedy multiplicative covering for cyclic d=7 lattices over prime M.

Need g=(1,g2,...,g7) in (F_M)^7 such that for all k=1..M-1:
   max_i cyc(k*g_i, M) >= t := ceil(2M/7).
Equivalently the 7 dilates E/g_i of E={r: cyc(r)>=t} cover F_M^*.
Greedy: pick g_i maximizing newly covered k; track uncovered U.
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

def greedy(M, seed_choice=1, candidates=None, rng=None, verbose=True, max_steps=7):
    t=(2*M+6)//7
    cyc=np.minimum(np.arange(M), M-np.arange(M))
    E=cyc>=t
    E[0]=False
    U=np.ones(M,dtype=bool); U[0]=False
    gs=[]
    # first coordinate: g=seed_choice (E scaled)
    for step in range(max_steps):
        if not U.any(): break
        if candidates is None:
            cand=np.arange(1,M,dtype=np.int64)
        else:
            cand=candidates
        scores=np.zeros(len(cand),dtype=np.int32)
        Uidx=np.nonzero(U)[0].astype(np.int64)
        # score(g) = #{k in U : (k*g)%M in E}
        for k in Uidx:
            r=(k*cand)%M
            scores+=E[r]
        best=int(scores.argmax())
        gbest=int(cand[best])
        # if step 0 force g=seed_choice
        if step==0:
            gbest=seed_choice
        gs.append(gbest)
        r=(Uidx*gbest)%M
        U[Uidx[E[r]]]=False
        if verbose:
            print(f'  step {step+1}: g={gbest} uncovered={int(U.sum())}',flush=True)
    return gs, int(U.sum())

def main():
    rng=np.random.default_rng(7)
    # list primes >= 3904
    primes=[m for m in range(3904,3920) if is_prime(m)]
    print('primes candidates',primes,flush=True)
    for M in primes[:2]:
        t0=time.time()
        print('M',M,'t',(2*M+6)//7,flush=True)
        gs,left=greedy(M)
        print(' result g=',gs,'uncovered',left,'time',round(time.time()-t0,2),flush=True)

if __name__=='__main__':
    main()
