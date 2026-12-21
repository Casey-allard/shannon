#!/usr/bin/env python3
"""Vectorized quotient-graph tools for k=1 (N=2401), k=2 (N=343)."""
import numpy as np

def decode_all(k):
    N=7**k
    V=np.zeros((N,k),dtype=np.int64)
    for i in range(N):
        x=i
        for j in range(k-1,-1,-1):
            V[i,j]=x%7; x//=7
    return V

_DEC={}
def dec(k):
    if k not in _DEC: _DEC[k]=decode_all(k)
    return _DEC[k]

def shift_tables_fast(k,F):
    """F list of tuples length k. returns (m,N) int32 shift[v+f]."""
    V=dec(k)             # (N,k)
    Fa=np.asarray(F,dtype=np.int64)  # (m,k)
    W=(V[None,:,:]+Fa[:,None,:])%7   # (m,N,k)
    pw=np.array([7**(k-1-j) for j in range(k)],dtype=np.int64)
    idx=(W*pw[None,None,:]).sum(axis=2).astype(np.int32)
    return idx

def greedy_mis_fast(sh,N,rng,n_trials=1):
    best=[]
    m=sh.shape[0]
    for _ in range(n_trials):
        perm=rng.permutation(N)
        forbidden=np.zeros(N,dtype=bool)
        chosen=[]
        for v in perm:
            v=int(v)
            if forbidden[v]: continue
            chosen.append(v)
            forbidden[v]=True
            forbidden[sh[:,v]]=True
        if len(chosen)>len(best): best=chosen
    return best

def conflicts_of(sh,N,inI):
    """number of I-neighbors for all v (N,)."""
    return inI[sh].sum(axis=0)

def ils_mis(sh,N,rng,start=None,seconds=5.0,seed=0):
    """Iterated local search for MIS: random destroy + randomized greedy repair."""
    import time
    m=sh.shape[0]
    if start is None:
        cur=greedy_mis_fast(sh,N,rng,n_trials=1)
    else:
        cur=list(start)
    best=list(cur)
    t0=time.time()
    while time.time()-t0<seconds:
        inI=np.zeros(N,dtype=bool); inI[cur]=True
        d=int(rng.integers(1,min(8,len(cur))+1))
        rem=rng.choice(len(cur),size=d,replace=False)
        for r in rem: inI[cur[r]]=False
        # forbidden = inI plus all neighbors of inI
        forbidden=inI.copy()
        # mark neighbors of remaining members in I
        members=np.nonzero(inI)[0]
        if len(members):
            forbidden[sh[:,members].ravel()]=True
        cand=np.nonzero(~forbidden)[0]
        perm=rng.permutation(cand)
        chosen=list(members)
        for v in perm:
            v=int(v)
            if forbidden[v]: continue
            chosen.append(v); forbidden[v]=True; forbidden[sh[:,v]]=True
        if len(chosen)>=len(cur):
            cur=chosen
            if len(chosen)>len(best): best=list(chosen)
    return best

_DIGPERM={}
def digit_perms(k):
    if k in _DIGPERM: return _DIGPERM[k]
    N=7**k
    V=dec(k)
    perms=[]
    for j in range(k):
        pj=[]
        for c in range(7):
            W=V.copy(); W[:,j]=(W[:,j]+c)%7
            pw=np.array([7**(k-1-t) for t in range(k)],dtype=np.int64)
            pj.append((W*pw[None,:]).sum(axis=1).astype(np.int32))
        perms.append(pj)
    _DIGPERM[k]=perms
    return perms

def shift_tables_digit(k,F):
    N=7**k
    perms=digit_perms(k)
    out=np.empty((len(F),N),dtype=np.int32)
    base=np.arange(N,dtype=np.int32)
    for i,f in enumerate(F):
        idx=base
        for j in range(k):
            idx=perms[j][int(f[j])][idx]
        out[i]=idx
    return out
