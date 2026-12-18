#!/usr/bin/env python3
"""r2_passband_lp: pass-band inequality as a type-level LP constraint.

H22-006: P_pass(S) = sum_{xi: all coords in {0,+-1,+-2}} p_S(xi) >= (theta/7)^d.
In type language m=(m0,m1,m2,m3), P_ass = sum_{m3=0} N_m X_m / 7^d.
   <=>  sum_t a_t c_t >= theta^d,  c_t = sum_{m: m3=0} K_m(t).
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask, pair_type_law_from_set

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty])
    c=K[m3==0].sum(axis=0)   # c_t
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K,c=c,m3=m3)

def solve(DD,T,passband=False,obj=None,opt_face_val=None):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    if opt_face_val is not None:
        # add sum a = val as an extra equality
        row=np.ones((1,n)); E=np.vstack([E,row]); b_eq=np.concatenate([np.zeros(len(E)-1),np.array([opt_face_val])])
    else:
        b_eq=np.zeros(len(E)); b_eq[0]=1.0
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    if passband:
        A_ub=np.vstack([A_ub,-DD['c'][None,:]]); b_ub=np.concatenate([b_ub,np.array([-THETA**DD['d']])])
    if obj is None: obj=np.ones(n)
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(-np.asarray(obj,float),A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

if __name__=='__main__':
    out={}
    # validate passband on witnesses
    for nm,d in [('witness_k2_10.json',2),('witness_k3_33.json',3),('witness_k4_108.json',4),('witness_k5_367.json',5)]:
        DD=data(d); words=json.load(open(os.path.join(CERT,nm)))['words']
        ty,a=pair_type_law_from_set(words); a=np.array(a)
        ppass=float(DD['c']@a/7**d)
        print('witness',nm,'P_pass',ppass,'theta/7^d',(THETA/7)**d,'ratio',ppass/(THETA/7)**d, flush=True)
    for d in range(2,9):
        DD=data(d); n=DD['n']
        tmax=int(json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))['tmax'][str(d)])
        recs=[]
        for T in range(0,tmax+1):
            r0=solve(DD,T)   # base
            a0=r0.x; val0=float(a0.sum()); X=DD['phi']@a0
            ppass=float(DD['c']@a0/7**d); ratio=ppass/(THETA/7)**d
            r1=solve(DD,T,passband=True)  # with passband
            rec=dict(T=T,val=val0,passratio=ratio,
                     with_passband_status=int(r1.status),
                     with_passband_val=(float(-r1.fun) if r1.status==0 else None))
            recs.append(rec)
            print('d',d,'T',T,'base',round(val0,5),'passratio',round(ratio,6),
                  'pb_status',r1.status,'pb_val', (round(-r1.fun,5) if r1.status==0 else None), flush=True)
        out[str(d)]=recs
        json.dump(out,open(os.path.join(HERE,'results','r2_passband_lp.json'),'w'),indent=1)
    print('done')