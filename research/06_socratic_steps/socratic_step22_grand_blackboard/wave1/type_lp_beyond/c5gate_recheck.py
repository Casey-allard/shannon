#!/usr/bin/env python3
"""C5 gate recheck with CORRECT orbit sizes N_t = Mult(d;t) 2^{#nonzero}."""
import numpy as np, math, sys
from scipy.optimize import linprog
from math import factorial
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask
def multi(d,t):
    r=factorial(d)
    for x in t: r//=factorial(x)
    return r
def solve(d,T,Nmode):
    kd=build_K(d,q=5,exact=False); ty=kd['types']; K=kd['K']; N=kd['N']
    if Nmode=='true': N=np.array([multi(d,t)*2**sum(t[1:]) for t in ty])
    phi=K/N[:,None]; n=len(ty); i0=ty.index((d,0,0)); em=edge_mask(ty,5)
    wt=np.array([sum(t[1:]) for t in ty])
    Drows=np.array([m for m in range(n) if m!=i0])
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T])
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    res=linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,
                bounds=[(0,0) if em[i] else (0,None) for i in range(n)],method='highs')
    return res.status, (float(-res.fun) if res.status==0 else None)
for d in [1,2,3,4,5]:
    for nm in ['wrong','true']:
        vals=[]
        for T in range(0,d+1):
            st,v=solve(d,T,nm); vals.append((T,st, None if v is None else round(v/math.sqrt(5)**d,12)))
        print('d',d,nm,vals)
