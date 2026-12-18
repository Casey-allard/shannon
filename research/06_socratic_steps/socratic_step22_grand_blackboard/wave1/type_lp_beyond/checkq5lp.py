#!/usr/bin/env python3
import numpy as np, math, sys
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask
from math import factorial
def multi(d,t):
    r=factorial(d)
    for x in t: r//=factorial(x)
    return r
def solve(d, Nmode):
    kd=build_K(d,q=5,exact=False); ty=kd['types']; K=kd['K']; N=kd['N']
    if Nmode=='true': N=np.array([multi(d,t)*2**sum(t[1:]) for t in ty])
    phi=K/N[:,None]; n=len(ty); i0=ty.index((d,0,0)); em=edge_mask(ty,5)
    Drows=np.array([m for m in range(n) if m!=i0]); 
    res=linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(n-1),A_eq=np.eye(n)[i0][None,:],b_eq=np.array([1.0]),
                bounds=[(0,0) if em[i] else (0,None) for i in range(n)],method='highs')
    return res.status, float(-res.fun) if res.status==0 else None, math.sqrt(5)**d
for d in [1,2,3,4]:
    for nm in ['wrong','true']:
        print('d',d,nm,solve(d,nm))
