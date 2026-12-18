#!/usr/bin/env python3
"""First (variable-split) closure of the theta body on C5, C7, C5^2, C7^2.

By vertex transitivity, an optimum over the intersection of all one-variable splits
can be taken uniform.  For such x=c*1 it suffices to impose the split at one vertex.
Conv(TH cap {x_v=0}, TH cap {x_v=1}) is represented by two perspective PSD blocks
U=lam*R(a), V=(1-lam)*R(b) (R(a)=[[1,a^T],[a,F]]).  Numeric SDP, CLARABEL + SCS.
"""
import json, time
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE=Path(__file__).resolve().parent

def cycle_power(q,n):
    V=[]
    def rec(pref,k):
        if not k: V.append(tuple(pref)); return
        for a in range(q): rec(pref+[a],k-1)
    rec([],n)
    N=len(V); E=[]
    for i in range(N):
        for j in range(i+1,N):
            if all(((a-b)%q) in (0,1,q-1) for a,b in zip(V[i],V[j])): E.append((i,j))
    return V,E

def theta_body(q,n):
    V,E=cycle_power(q,n); N=len(V)
    x=cp.Variable(N); F=cp.Variable((N,N),symmetric=True)
    cons=[F>>0, cp.diag(F)==x, cp.bmat([[np.ones((1,1)),cp.reshape(x,(1,N),order='C')],[cp.reshape(x,(N,1),order='C'),F]])>>0]
    cons += [F[i,j]==0 for i,j in E]
    p=cp.Problem(cp.Maximize(cp.sum(x)),cons); t=time.time(); val=p.solve(solver='CLARABEL'); dt=time.time()-t
    return dict(value=float(val), status=p.status, seconds=dt)

def var_split(q,n,solver='CLARABEL'):
    V,E=cycle_power(q,n); N=len(V)
    U=cp.Variable((N+1,N+1),symmetric=True); W=cp.Variable((N+1,N+1),symmetric=True)
    lam=cp.Variable(); c=cp.Variable()
    cons=[U>>0,W>>0,lam>=0,lam<=1,U[0,0]==lam,W[0,0]==1-lam,
          cp.diag(U[1:,1:])==U[0,1:],cp.diag(W[1:,1:])==W[0,1:],
          U[0,1]==0,W[0,1]==1-lam,U[0,1:]+W[0,1:]==c]
    cons += [U[i+1,j+1]==0 for i,j in E]+[W[i+1,j+1]==0 for i,j in E]
    p=cp.Problem(cp.Maximize(N*c),cons); t=time.time()
    val=p.solve(solver=solver); dt=time.time()-t
    out=dict(value=float(val), c=float(c.value), lam=float(lam.value), status=p.status, seconds=dt)
    if val is not None and c.value is not None: out['value_per_vertex']=float(c.value)
    return out

if __name__=='__main__':
    out={'cases':{}}
    for q,n in [(5,1),(7,1),(5,2),(7,2)]:
        a=theta_body(q,n); b=var_split(q,n); b2=var_split(q,n,'SCS')
        key=f'C{q}^{n}'; out['cases'][key]=dict(theta_body=a,variable_split=b,variable_split_SCS=b2)
        print(key,'theta_body',a['value'],'var_split',b['value'],'SCS',b2['value'],'c',b['c'],'lam',b['lam'],'status',b['status'],b2['status'])
    out['c7sq_theta_sq']=11.006915699018139; out['c7sq_alpha']=10
    (HERE/'split_closure_results.json').write_text(json.dumps(out,indent=2)+'\n')
