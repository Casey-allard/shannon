#!/usr/bin/env python3
"""r2_passband_face: range of P_pass over the Q-psi optimal face, and search for a low-P_pass optimum.

If min P_pass over the LP-optimal face is 0, geometry_fourier's claim 'theta-optimal inner
distribution has P_pass=0' is realised (the LP does not imply the pass-band inequality),
yet our HiGHS vertex has P_pass exactly (theta/7)^d -> adding the inequality leaves value theta^d.
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty])
    c=K[m3==0].sum(axis=0)
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K,c=c)

def build(DD,T=0):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    return -phi[Drows], np.zeros(len(Drows)), E, b_eq

if __name__=='__main__':
    out={}
    for d in range(2,9):
        DD=data(d); n=DD['n']; phip=DD['c']; th=THETA**d
        A_ub,b_ub,E,b_eq=build(DD,0)
        bounds=[(0.0,0.0) if DD['em'][i] else (0.0,None) for i in range(n)]
        r0=linprog(-np.ones(n),A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        val=float(-r0.fun)
        # add sum a = val
        E2=np.vstack([E,np.ones((1,n))]); b2=np.concatenate([b_eq,[val]])
        rmin=linprog(phip,A_ub=A_ub,b_ub=b_ub,A_eq=E2,b_eq=b2,bounds=bounds,method='highs')
        rmax=linprog(-phip,A_ub=A_ub,b_ub=b_ub,A_eq=E2,b_eq=b2,bounds=bounds,method='highs')
        print('d',d,'val',round(val,6),'P_pass min/th',round(float(rmin.fun)/th,6) if rmin.status==0 else rmin.status,
              'max/th',round(float(-rmax.fun)/th,6) if rmax.status==0 else rmax.status, flush=True)
        out[str(d)]={'val':val,'min_ratio': (float(rmin.fun)/th if rmin.status==0 else None),
                     'max_ratio': (float(-rmax.fun)/th if rmax.status==0 else None),
                     'min_status':int(rmin.status),'max_status':int(rmax.status)}
        json.dump(out,open(os.path.join(HERE,'results','r2_passband_face.json'),'w'),indent=1)
