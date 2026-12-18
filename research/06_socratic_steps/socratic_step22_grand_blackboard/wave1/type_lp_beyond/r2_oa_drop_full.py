#!/usr/bin/env python3
"""r2_oa_drop_full: d=4 all-subspace cuts + OA(T) equalities.

Check max integer M under OA(T) for T=1,2 (all 3651 subspace integrality cuts).
Expect OA(T) => 7^T | M, so T=2 max = 98 (not 119).
"""
import numpy as np, math, sys, itertools, json, os
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import b02_tseng_yu as B
import b06_d4_allcuts as C6

def kappa_all_d4(DD):
    subs=C6.rref_enum(4); n=DD['n']
    KR=np.zeros((len(subs),n))
    for i,s in enumerate(subs): KR[i]=C6.kappa_basis(s,DD)
    dims=np.array([s.shape[0] for s in subs]); qs=7.0**dims
    return KR,qs

def feasible(DD,KR,qs,T,M):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.vstack([np.eye(n)[i0][None,:], np.ones((1,n))]); b_eq=np.array([1.0,float(M)])
    if len(Orows): E=np.vstack([E,phi[Orows]]); b_eq=np.concatenate([b_eq,np.zeros(len(Orows))])
    r=M%qs; rhs=(M*M+r*(qs-r))/(M*qs)
    A_ub=np.vstack([-phi,-KR]); b_ub=np.concatenate([np.zeros(n),-rhs])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(np.zeros(n),A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

if __name__=='__main__':
    DD=B.data(4); KR,qs=kappa_all_d4(DD)
    out={}
    for T in [0,1,2]:
        for M in ([121,119,98,112] if T<=1 else [121,119,98,49]):
            r=feasible(DD,KR,qs,T,M)
            print('d4 T',T,'M',M,'status',r.status, flush=True)
            out[f'{T}_{M}']=int(r.status)
    json.dump(out,open(os.path.join(HERE,'results','r2_oa_drop_full.json'),'w'),indent=1)
