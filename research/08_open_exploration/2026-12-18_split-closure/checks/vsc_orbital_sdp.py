#!/usr/bin/env python3
"""Orbit-reduced variable-split closure SDP for C7^n (n=2 validation, then n=3).

The stabilizer H of vertex 0 in Aut(C7^n) (D7 coordinate reflections x S_n) acts on
the 344-dimensional index set (root + 343 vertices).  We average both perspective
PSD blocks over H, so U,W are constants on H-orbits of unordered index pairs.
For n=2 the reduced value agrees with the full 49-vertex SDP (10.936722...).
"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.sparse import lil_matrix

HERE=Path(__file__).resolve().parent

def build_group(n):
    N=7**n; digits=[]
    for i in range(N):
        x=i; ds=[0]*n
        for k in range(n-1,-1,-1): ds[k]=x%7; x//=7
        digits.append(tuple(ds))
    pos={v:i for i,v in enumerate(digits)}; H=[]
    for p in itertools.permutations(range(n)):
        for signs in itertools.product([1,-1],repeat=n):
            H.append([pos[tuple((signs[j]*digits[i-1][p[j]])%7 for j in range(n))]+1 for i in range(1,N+1)])
    return H,N

def orbit_data(n):
    H,N=build_group(n); nn=N+1; par=list(range(nn*nn))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    def union(a,b):
        a=find(a); b=find(b)
        if a!=b: par[b]=a
    for h in H:
        for i in range(nn):
            hi=0 if i==0 else h[i-1]
            for j in range(i,nn):
                hj=0 if j==0 else h[j-1]
                union(i*nn+j, min(hi,hj)*nn+max(hi,hj))
    ids={}; entries=[]
    for i in range(nn):
        for j in range(i,nn):
            r=find(i*nn+j)
            if r not in ids: ids[r]=len(ids)
            entries.append((i,j,ids[r]))
    m=len(ids); T=lil_matrix((nn*nn,m))
    for i,j,k in entries: T[i*nn+j,k]=1; T[j*nn+i,k]=1
    return H,N,T.tocsr(),m

def solve(n, solver='CLARABEL'):
    H,N,T,m=orbit_data(n); nn=N+1
    print('n',n,'N',N,'group',len(H),'orbit variables',m,flush=True)
    u=cp.Variable(m); w=cp.Variable(m); lam=cp.Variable(); c=cp.Variable()
    U=cp.reshape(T@u,(nn,nn),order='C'); W=cp.reshape(T@w,(nn,nn),order='C')
    cons=[cp.psd_wrap(U)>>0, cp.psd_wrap(W)>>0, lam>=0, lam<=1, U[0,0]==lam, W[0,0]==1-lam,
          cp.diag(U[1:,1:])==U[0,1:], cp.diag(W[1:,1:])==W[0,1:], U[0,1]==0, W[0,1]==1-lam,
          U[0,1:]+W[0,1:]==c*np.ones(nn-1)]
    for i in range(N):
        z=i; xi=[0]*n
        for k in range(n-1,-1,-1): xi[k]=z%7; z//=7
        for diff in itertools.product([0,1,6],repeat=n):
            if all(d==0 for d in diff): continue
            y=tuple((xi[k]+diff[k])%7 for k in range(n)); j=0
            for a in y: j=7*j+a
            if j>i: cons += [U[i+1,j+1]==0,W[i+1,j+1]==0]
    prob=cp.Problem(cp.Maximize(N*c),cons)
    print('problem stats: vars',prob.size_metrics.num_scalar_variables,'constraints',len(cons),flush=True)
    t=time.time(); val=prob.solve(solver=solver); dt=time.time()-t
    res=dict(n=n,N=N,group=len(H),orbit_variables=m,value=float(val),c=float(c.value),lam=float(lam.value),status=prob.status,seconds=dt)
    if solver=='SCS':
        info=dict(prob.solver_stats.extra_stats['info'])
        for k,v in list(info.items()):
            if isinstance(v,dict): info[k]=json.dumps(v)
            elif not isinstance(v,(int,float,str,bool,type(None))): info[k]=str(v)
        res['scs_info']=info
        res['num_iters']=prob.solver_stats.num_iters
    print(json.dumps(res),flush=True)
    return res

if __name__=='__main__':
    outs=[]
    for n in [2,3]:
        try:
            outs.append(solve(n))
        except Exception as e:
            print('ERROR n',n,repr(e),flush=True); raise
        (HERE/'vsc_orbital_results.json').write_text(json.dumps(outs,indent=2)+'\n')
