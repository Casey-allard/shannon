#!/usr/bin/env python3
"""Lasserre order-2 moment SDP for m_n(s), with full Aut(C7^n) symmetry.

Fourier basis u_k = sum_v omega^(k.v) x_v (complex linear forms).  The moment matrix
M_ab = L(phi_a conjugate(phi_b)) block diagonalizes by translation character.  After
averaging L over the signed coordinate-permutation group H, blocks in the same H-orbit
are equal, so only representative blocks are imposed.  In this basis every matrix entry
is a single invariant moment orbit variable (no dense coefficient sums).
"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE=Path(__file__).resolve().parent

def tuple_idx(d):
    t=0
    for x in d: t=t*7+x
    return t

def build(n,s=0.6):
    N=7**n
    freq=list(itertools.product(range(7),repeat=n)); assert len(freq)==N
    idx={f:i for i,f in enumerate(freq)}
    def add(i,j):
        return tuple_idx(tuple((freq[i][t]+freq[j][t])%7 for t in range(n)))
    def neg(i):
        return tuple_idx(tuple((-freq[i][t])%7 for t in range(n)))
    neg=np.array([neg(i) for i in range(N)],dtype=np.int32)
    addtab=np.empty((N,N),dtype=np.int32)
    for i in range(N):
        for j in range(N): addtab[i,j]=add(i,j)
    # signed coordinate permutations on frequency indices
    HM=[]
    for p in itertools.permutations(range(n)):
        for sg in itertools.product((1,-1),repeat=n):
            h=np.empty(N,dtype=np.int32)
            for i,f in enumerate(freq):
                h[i]=idx[tuple((sg[j]*f[p[j]])%7 for j in range(n))]
            HM.append(h)
    HM=np.array(HM)
    cache={}
    def canon(fs):
        fs=tuple(fs)
        c=cache.get(fs)
        if c is not None: return c
        best=None
        for h in HM:
            t=tuple(sorted(int(h[x]) for x in fs))
            if best is None or t<best: best=t
        cache[fs]=best
        return best
    oid={}; orbits=[]
    def gid(fs):
        k=canon(fs)
        a=oid.get(k)
        if a is None:
            a=len(orbits); oid[k]=a; orbits.append(k)
        return a
    # by-character degree<=2 monomial basis
    by=[[] for _ in range(N)]
    by[0].append(())
    for k in range(N): by[k].append((k,))
    for i in range(N):
        for j in range(i,N):
            by[addtab[i,j]].append((i,j))
    # representative characters under H
    reps=[]; seen=set()
    for k in range(N):
        ck=canon((k,))[0]
        if ck not in seen: seen.add(ck); reps.append(int(ck))
    if n==3:
        assert len(reps)==20 and len(by[reps[0]])==174
        assert all(len(by[r])==173 for r in reps[1:])
    # degree <=3 zero-sum orbit reps for moment-identity constraints
    eq_orbits=set()
    eq_orbits.add(canon(())); eq_orbits.add(canon((0,)))
    for k in range(N): eq_orbits.add(canon((k,int(neg[k]))))
    for k in range(N):
        for l in range(N):
            m=int(neg[addtab[k,l]])
            eq_orbits.add(canon((k,l,m)))
    # build block id arrays (upper triangles) and allocate orbit ids
    blocks=[]
    for r in reps:
        B=by[r]; d=len(B)
        tri=np.triu_indices(d)
        ids=np.empty(len(tri[0]),dtype=np.int32)
        for t,(a,b) in enumerate(zip(tri[0],tri[1])):
            fs=tuple(B[a]) + tuple(int(neg[x]) for x in B[b])
            ids[t]=gid(fs)
        blocks.append((r,B,ids))
    # localizing matrix for x_0>=0 in basis (1,u_k)
    dloc=N+1; ltri=np.triu_indices(dloc); lids=np.empty(len(ltri[0]),dtype=np.int32)
    for t,(a,b) in enumerate(zip(ltri[0],ltri[1])):
        if a==0 and b==0: fs=()
        elif a==0: fs=(int(neg[b-1]),b-1)
        elif b==0: fs=(int(neg[a-1]),a-1)
        else:
            k=a-1; l=b-1
            # l-k mod7
            lmk=tuple_idx(tuple((freq[l][u]-freq[k][u])%7 for u in range(n)))
            fs=(lmk,k,int(neg[l]))
        lids[t]=gid(fs)
    # moment identity constraints: y[u0*q]=y[q] for all degree<=3 zero-sum orbits
    eq_pairs=[]
    for q in eq_orbits:
        eq_pairs.append((gid(q),gid(tuple(q)+(0,))))
    pair_ids=np.array([gid((k,int(neg[k]))) for k in range(N)],dtype=np.int32)
    print('eq orbit reps',len(eq_orbits),'pair ids',len(pair_ids),flush=True)
    M=len(orbits)
    assert orbits[0]==()
    print('n',n,'N',N,'blocks',len(blocks),'sizes', sorted([len(B) for _,B,_ in blocks],reverse=True)[:25], 'orbits allocated',M,flush=True)
    return dict(n=n,N=N,freq=freq,neg=neg,addtab=addtab,by=by,reps=reps,blocks=blocks,lids=lids,ltri=ltri,eq_pairs=eq_pairs,M=M,orbits=orbits,pair_ids=pair_ids)

def solve(n=1,s=0.6,solver='CLARABEL'):
    B=build(n,s); N=B['N']; M=B['M']
    y=cp.Variable(M)
    cons=[y[0]==1]
    for a,b in B['eq_pairs']: cons.append(y[a]==y[b])
    for r,Bs,ids in B['blocks']:
        d=len(Bs); tri=np.triu_indices(d)
        full=np.empty((d,d),dtype=np.int32)
        full[tri]=ids; full[(tri[1],tri[0])]=ids
        Mexp=cp.reshape(y[full.reshape(-1)],(d,d),order='C')
        cons.append(cp.psd_wrap(Mexp)>>0)
    dloc=N+1; ltri=B['ltri']
    lfull=np.empty((dloc,dloc),dtype=np.int32)
    lfull[ltri]=B['lids']; lfull[(ltri[1],ltri[0])]=B['lids']
    Lexpr=cp.reshape(y[lfull.reshape(-1)]/N,(dloc,dloc),order='C')
    cons.append(cp.psd_wrap(Lexpr)>>0)
    lam=np.empty(N)
    for k,f in enumerate(B['freq']):
        v=1.0
        for a in f: v*=1.0+2.0*s*np.cos(2*np.pi*a/7)
        lam[k]=v
    obj=cp.sum(cp.multiply(lam,y[B['pair_ids']]))/N
    prob=cp.Problem(cp.Minimize(obj),cons)
    t=time.time(); val=prob.solve(solver=solver); dt=time.time()-t
    print('SOLVE n',n,'value',val,'status',prob.status,'time',dt,flush=True)
    return val,prob.status

if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    solve(n,0.6)
