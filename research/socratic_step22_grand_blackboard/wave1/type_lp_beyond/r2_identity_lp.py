#!/usr/bin/env python3
"""r2_identity_lp: is geometry_fourier's identity (I) sum_xi hhat p_S = 1 also a Delsarte-LP consequence?

After h1[0] fix: hh_m = prod_i h1[m_i], h1 = 1 - 2cos(2pi k/7)/lambda_min, lambda_min=-1.8019377.
Test min/max of L(a)=sum_m hh_m N_m (phi a)_m / 7^d over the Q-psi LP feasible set.
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
LAM={k:2*math.cos(2*math.pi*k/7) for k in range(4)}; LMIN=min(LAM.values())
h1={k:1.0-LAM[k]/LMIN for k in range(4)}

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    hh=np.array([np.prod([h1[i]**t[i] for i in range(4)]) for t in ty])
    # coefficient vector of L(a)
    cL=(hh[:,None]*N[:,None]*phi).sum(axis=0)/7**d
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,n=len(ty),hh=hh,cL=cL)

if __name__=='__main__':
    out={}
    for d in range(1,9):
        DD=data(d); n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
        Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
        E=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
        bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
        rmin=linprog(DD['cL'],A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        rmax=linprog(-DD['cL'],A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        print('d',d,'L min',float(rmin.fun),'max',float(-rmax.fun),'status',rmin.status,rmax.status, flush=True)
        out[str(d)]={'min':float(rmin.fun),'max':float(-rmax.fun)}
        json.dump(out,open(os.path.join(HERE,'results','r2_identity_lp.json'),'w'),indent=1)