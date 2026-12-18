#!/usr/bin/env python3
"""Block-diagonal symmetry reduction of the variable-split theta closure SDP.

For H=Aut(C7^n)_0 (coordinate signed permutations), a generic symmetric group-algebra
element B has small eigenspaces.  Any H-invariant matrix commutes with B, hence is
block diagonal in B's eigenbasis.  Conversely every feasible block-diagonal pair can
be averaged over H, so the optimum is unchanged.  PSD constraints become small
blocks instead of one 344x344 cone (the latter OOMs CLARABEL at n=3).
"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE=Path(__file__).resolve().parent

def group_elements(n):
    N=7**n; D=[]
    for i in range(N):
        x=i; ds=[0]*n
        for k in range(n-1,-1,-1): ds[k]=x%7; x//=7
        D.append(tuple(ds))
    pos={v:i+1 for i,v in enumerate(D)}; H=[]
    for p in itertools.permutations(range(n)):
        for sg in itertools.product([1,-1],repeat=n):
            H.append([0]+[pos[tuple((sg[j]*D[i][p[j]])%7 for j in range(n))] for i in range(N)])
    return H,N

def block_transform(n, seed=123):
    H,N=group_elements(n); nn=N+1
    rng=np.random.default_rng(seed); B=np.zeros((nn,nn))
    for h in H:
        c=float(rng.normal())
        P=np.zeros((nn,nn)); P[list(h),np.arange(nn)]=1.0
        B += c*((P+P.T)/2.0)
    w,Q=np.linalg.eigh(B)
    groups=[]; i=0
    while i<nn:
        j=i+1
        while j<nn and abs(w[j]-w[i])<1e-7: j+=1
        groups.append(Q[:,i:j]); i=j
    return H,N,groups

def solve(n, solver='CLARABEL', seed=123):
    H,N,groups=block_transform(n,seed); nn=N+1
    print('n',n,'N',N,'group',len(H),'block sizes',sorted([g.shape[1] for g in groups],reverse=True),flush=True)
    Vs=[cp.Variable((g.shape[1],g.shape[1]),symmetric=True) for g in groups]
    Ws=[cp.Variable((g.shape[1],g.shape[1]),symmetric=True) for g in groups]
    lam=cp.Variable(); c=cp.Variable()
    U=sum(g@v@g.T for g,v in zip(groups,Vs))
    W=sum(g@v@g.T for g,v in zip(groups,Ws))
    cons=[v>>0 for v in Vs]+[v>>0 for v in Ws]
    cons += [lam>=0,lam<=1,U[0,0]==lam,W[0,0]==1-lam,
             cp.diag(U[1:,1:])==U[0,1:],cp.diag(W[1:,1:])==W[0,1:],
             U[0,1]==0,W[0,1]==1-lam,U[0,1:]+W[0,1:]==c*np.ones(nn-1)]
    for i in range(N):
        z=i; xi=[0]*n
        for k in range(n-1,-1,-1): xi[k]=z%7; z//=7
        for diff in itertools.product([0,1,6],repeat=n):
            if all(d==0 for d in diff): continue
            y=tuple((xi[k]+diff[k])%7 for k in range(n)); j=0
            for a in y: j=7*j+a
            if j>i: cons += [U[i+1,j+1]==0,W[i+1,j+1]==0]
    prob=cp.Problem(cp.Maximize(N*c),cons)
    print('vars',prob.size_metrics.num_scalar_variables,'constraints',len(cons),flush=True)
    t=time.time(); val=prob.solve(solver=solver); dt=time.time()-t
    res=dict(n=n,N=N,block_sizes=sorted([g.shape[1] for g in groups],reverse=True),
             value=float(val),c=float(c.value),lam=float(lam.value),status=prob.status,seconds=dt)
    print(json.dumps(res),flush=True)
    return res

if __name__=='__main__':
    solver=sys.argv[1] if len(sys.argv)>1 else 'CLARABEL'
    n=int(sys.argv[2]) if len(sys.argv)>2 else 2
    res=solve(n,solver)
    (HERE/f'vsc_block_n{n}_{solver.lower()}.json').write_text(json.dumps(res,indent=2)+'\n')
