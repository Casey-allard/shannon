#!/usr/bin/env python3
"""Round-2 fusion: pass-band mass vs Q-psi type-LP (+OA strength T).
For each feasible Q-psi cell (d,T) compute min over the LP feasible set (and over the optimal face
Sum a = theta^d) of P_pass = (1/7^d) sum_{m: m3=0} N_m (phi_m . a).
If min P_pass > (theta/7)^d, OA strength would force a uniform gap delta_d>0.
"""
import sys, os, json, math
import numpy as np
from scipy.optimize import linprog
QDIR='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert'
sys.path.insert(0, QDIR)
from qpsi_lib import build_K, edge_mask
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
THETA=3.3176672073940954

def data(d):
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2*math.pi/7)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]
    i0=ty.index(tuple([d,0,0,0]))
    em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    passband=np.array([t[3]==0 for t in ty])
    return dict(ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,pb=passband,n=len(ty))

def min_ppass(D, T, optface):
    n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']; pb=D['pb']; N=D['N']
    Drows=np.array([m for m in range(n) if m!=i0], dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T], dtype=int)
    # P_pass coefficients: c_t = 7^-d sum_{m in pb} N_m phi_m(t)
    c=(N[pb][:,None]*phi[pb]).sum(0)/7.0**len([0]) if False else (N[pb][:,None]*phi[pb]).sum(0)/7.0**int(round(math.log(D['N'].sum())/math.log(7)))
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    rows=[np.eye(n)[i0][None,:]]
    if len(Orows): rows.append(phi[Orows])
    A_eq=np.vstack(rows); b_eq=np.zeros(A_eq.shape[0]); b_eq[0]=1.0
    if optface:
        A_eq=np.vstack([A_eq, np.ones((1,n))]); b_eq=np.append(b_eq, THETA**len(D['ty'][0]) if False else None)
    return c, A_ub, b_ub, A_eq, b_eq

def solve(d, T, optface):
    D=data(d); n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']; pb=D['pb']; N=D['N']
    dd=len(D['ty'][0])-1  # degree = d
    Drows=np.array([m for m in range(n) if m!=i0], dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T], dtype=int)
    c=(N[pb][:,None]*phi[pb]).sum(0)/7.0**d
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    rows=[np.eye(n)[i0][None,:]]
    if len(Orows): rows.append(phi[Orows])
    A_eq=np.vstack(rows); b_eq=np.zeros(A_eq.shape[0]); b_eq[0]=1.0
    if optface:
        A_eq=np.vstack([A_eq, np.ones((1,n))]); b_eq=np.concatenate([b_eq, np.array([THETA**d])])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    if res.status==0:
        return float(res.fun), float(res.fun/(THETA/7)**d)
    return None, None

if __name__=='__main__':
    grid=json.load(open(os.path.join(QDIR,'results','04_grid.json')))
    tmax=grid['tmax']
    out={}
    for d in range(1,9):
        Tmax=int(tmax[str(d)])
        out[d]={}
        for T in range(0,Tmax+1):
            mn_opt,r_opt=solve(d,T,True)
            mn_all,r_all=solve(d,T,False)
            out[d][T]={'min_optface':mn_opt,'ratio_optface':r_opt,'min_all':mn_all,'ratio_all':r_all}
            print(f'd={d} T={T}: min Ppass optface={mn_opt:.6e} ratio={r_opt:.6f} | all={mn_all:.6e} ratio={r_all:.6f}', flush=True)
        # also T=0 no OA
    json.dump(out, open(os.path.join(HERE,'r2_passband_oa.json'),'w'), indent=1)
    print('saved')