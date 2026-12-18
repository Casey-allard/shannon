#!/usr/bin/env python3
"""a03: inspect LP optimum X / a at d=2,3; test idempotence-CS inequality over weight ansatz."""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qpsi_lib import build_K, edge_mask
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def data(d):
    ex = build_K(d, exact=True); ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0*math.cos(2.0*math.pi/7.0)
    K = ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi = K / N[:, None]
    i0 = ty.index(tuple([d]+[0]*3)); em = edge_mask(ty); wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty), K=K)

def solve(DD, T=0):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E, phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=E, b_eq=b_eq, bounds=bounds, method='highs')
    return res

if __name__ == '__main__':
    for d in [2,3]:
        DD=data(d); res=solve(DD); a=res.x; X=DD['phi']@a
        print('=== d', d, 'M', a.sum())
        for i,(t,x,ai) in enumerate(zip(DD['ty'],X,a)):
            print('%-14s a=%.5f X=%.5f  wt=%d' % (str(t),ai,x,DD['wt'][i]))
