#!/usr/bin/env python3
"""r2_passband_dual: is P_pass >= (theta/7)^d implied by the Delsarte type-LP?

- d=1..8 min P_pass over LP feasible set (and dual multipliers).
- min P_pass at fixed M = alpha_d (known actual values d=2..5) and at M=floor(theta^d).
- per (d,T) OA cell: min P_pass over the cell's Delsarte+OA feasible set.
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
ALPHA={1:3,2:10,3:33,4:108,5:367}

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty])
    c=K[m3==0].sum(axis=0)
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K,c=c)

def solve_c(DD, sum_eq=None, T=None):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    E=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
    if T is not None:
        wt=DD['wt']; Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
        if len(Orows): E=np.vstack([E,phi[Orows]]); b_eq=np.concatenate([b_eq,np.zeros(len(Orows))])
    if sum_eq is not None:
        E=np.vstack([E,np.ones((1,n))]); b_eq=np.concatenate([b_eq,[sum_eq]])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(DD['c'],A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

if __name__=='__main__':
    out={}
    for d in range(1,9):
        DD=data(d); n=DD['n']; th=THETA**d; thr=(THETA/7)**d
        r=solve_c(DD)
        print('d',d,'min Ppass',float(r.fun),'ratio/th',float(r.fun)/th, 'status',r.status, flush=True)
        rec={'min_ratio_th':float(r.fun)/th}
        if d in ALPHA:
            ra=solve_c(DD,sum_eq=ALPHA[d])
            print('   at M=alpha:',ra.status, 'ratio', (float(ra.fun)/th if ra.status==0 else None), flush=True)
            rec['at_alpha_ratio']=float(ra.fun)/th if ra.status==0 else None
        rf=solve_c(DD,sum_eq=math.floor(th))
        print('   at M=floor(theta^d):',rf.status,'ratio',(float(rf.fun)/th if rf.status==0 else None), flush=True)
        rec['at_floor_ratio']=float(rf.fun)/th if rf.status==0 else None
        # OA cells T=1..
        if d<=6:
            tmax=int(json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))['tmax'][str(d)])
            row=[]
            for T in range(0,tmax+1):
                rt=solve_c(DD,T=T)
                row.append([T,int(rt.status), (float(rt.fun)/th if rt.status==0 else None)])
            rec['OA_cells_minP']=row
            print('   OA min ratios:',row, flush=True)
        out[str(d)]=rec
        json.dump(out,open(os.path.join(HERE,'results','r2_passband_dual.json'),'w'),indent=1)
