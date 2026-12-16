#!/usr/bin/env python3
"""r2_passband_attack: attack/tests for H22-006 (geometry_fourier).

(1) Is the pass-band inequality implied by the Delsarte type-LP globally?  min/max of P_pass
    over the LP feasible set (anchor a_0=1, X>=0), d=2..8.
(2) At the LP optimum: P_pass - p(0)  (is it exactly 0, i.e. pass-band mass beyond zero freq?)
(3) Does the identity sum_xi hhat p_S = 1 hold at LP feasible points? (is it LP-implied?)
(4) passband ratio of the d=4 exact-size-cut feasible point (b06_d4_final_a.npy).
(5) check geometry_fourier's threshold/table values.
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
LAM={k:2*math.cos(2*math.pi*k/7) for k in range(4)}   # 1D C7 adjacency eigenvalues; lambda_0=2
LMIN=min(LAM.values())
h1={k:1.0-LAM[k]/LMIN for k in range(4)}
print('h1',h1,'7/theta',7/THETA)

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty])
    c=K[m3==0].sum(axis=0)
    hh=np.array([np.prod([h1[i]**t[i] for i in range(4)]) for t in ty])
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K,c=c,hh=hh)

if __name__=='__main__':
    out={}
    for d in range(2,9):
        DD=data(d); n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
        Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
        bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
        E=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
        # (1) min / max P_pass over all LP feasible
        rmin=linprog(DD['c'],A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        rmax=linprog(-DD['c'],A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        # optimal point
        ropt=linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
        a=ropt.x; val=float(a.sum()); th=THETA**d
        ppass=float(DD['c']@a)/7**d
        p0=val/7**d
        ident=float((DD['hh']*DD['N']*(phi@a)).sum()/7**d)  # sum hh N X /7^d
        print('d',d,'minPpass/th',round(float(rmin.fun)/th,6),'max/th',round(float(-rmax.fun)/th,6),
              'opt ratio',round(ppass/(THETA/7)**d,8),
              'non0 pass mass',round((ppass-p0)/(THETA/7)**d,8),'sumhhp',round(ident,8), flush=True)
        out[str(d)]=dict(minPpass_ratio=float(rmin.fun)/th,maxPpass_ratio=float(-rmax.fun)/th,
                         opt_ratio=ppass/(THETA/7)**d, non0pass_ratio=(ppass-p0)/(THETA/7)**d,
                         sumhhp=ident, status=[int(rmin.status),int(rmax.status)])
        json.dump(out,open(os.path.join(HERE,'results','r2_passband_attack.json'),'w'),indent=1)
    # (4) d=4 cut point
    try:
        DD=data(4); a=np.load(os.path.join(HERE,'results','b06_d4_final_a.npy'))
        val=float(a.sum()); ppass=float(DD['c']@a)/7**4; p0=val/7**4
        print('d4 b06 cut point M',val,'P_pass ratio to th',ppass/((THETA/7)**4), 'p0/th',p0/((THETA/7)**4), flush=True)
    except Exception as e: print('b06 check failed',e)