#!/usr/bin/env python3
"""Round-2 fusion test: does OA strength T raise the Delsarte pass-band floor P_pass > (theta/7)^d?"""
import sys, math, json, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
OUT='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/r2_oa_passband_result.json'

def data(d):
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; Ka=ex['K_alg']
    al=2*math.cos(2*math.pi/7); K=Ka[0].astype(float)+Ka[1].astype(float)*al+Ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); wt=np.array([sum(t[1:]) for t in ty])
    return ty,N,phi,i0,em,wt

tmax={2:1,3:1,4:2,5:3,6:4,7:5,8:5}
out={}
for d in [2,3,4,5]:
    ty,N,phi,i0,em,wt=data(d); n=len(ty)
    Drows=[m for m in range(n) if m!=i0]
    passmask=np.array([ty[m][3]==0 for m in range(n)])
    coef=(N[passmask][:,None]*phi[passmask]).sum(axis=0)/7**d
    recs=[]
    for T in range(0, tmax[d]+1):
        Orows=[m for m in range(n) if m!=i0 and wt[m]<=T]
        E=np.vstack([np.eye(n)[i0][None,:]] + ([phi[Orows]] if Orows else []))
        b_eq=np.zeros(E.shape[0]); b_eq[0]=1.0
        bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
        A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
        res=linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method='highs')
        if not res.success: recs.append(dict(T=T,status='infeasible')); continue
        Mstar=float(res.x.sum())
        # min P_pass over the optimal face: add sum a = Mstar
        E2=np.vstack([E, np.ones(n)[None,:]]); b2=np.concatenate([b_eq,[Mstar]])
        res2=linprog(coef, A_ub=A_ub, b_ub=b_ub, A_eq=E2, b_eq=b2, bounds=bounds, method='highs')
        pmin=float(res2.fun) if res2.success else None
        recs.append(dict(T=T, M=round(Mstar,6), min_Ppass=None if pmin is None else round(pmin,6),
                         thr=round((THETA/7)**d,6), ratio=None if pmin is None else round(pmin/((THETA/7)**d),4)))
        print(d,T,recs[-1], flush=True)
    out[str(d)]=recs
json.dump(out, open(OUT,'w'), indent=1)
