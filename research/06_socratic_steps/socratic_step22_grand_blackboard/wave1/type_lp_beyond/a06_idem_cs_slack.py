#!/usr/bin/env python3
"""a06: slack of idempotence-CS inequality on the nonzero-frequency types (m != i0)."""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qpsi_lib import build_K, edge_mask

THETA = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def data(d):
    ex = build_K(d, exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty), K=K)

def intersect(DD):
    n=DD['n']; K=DD['K']; Pm=K.astype(float); Pinv=np.linalg.inv(Pm)
    p=np.zeros((n,n,n)); maxdev=0.0
    for lam in range(n):
        V=Pm[lam,:][None,:]*Pm
        sol=V @ Pinv
        maxdev=max(maxdev,float(np.max(np.abs(sol-np.round(sol)))))
        p[:,:,lam]=np.round(sol).T
    return p, maxdev

def solve(DD,T):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

def ratios(DD, X, a, p):
    n=DD['n']; N=DD['N']; M=float(a.sum())
    AX=np.einsum('mnl,n->ml', p, X)
    terms=np.sqrt(np.maximum(N[None,:]*X[None,:]*AX,0.0))
    rhs=np.sqrt(M)*terms.sum(axis=1)
    lhs=7.0**DD['d']*np.sqrt(np.maximum(X,0.0))
    with np.errstate(divide='ignore', invalid='ignore'):
        r=np.where(lhs>1e-9, rhs/np.maximum(lhs,1e-300), np.inf)
    return r

if __name__=='__main__':
    out={}
    for d in range(2,9):
        DD=data(d); p,dev=intersect(DD)
        tmax=int(json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))['tmax'][str(d)])
        recs=[]
        for T in range(0,tmax+1):
            res=solve(DD,T); a=res.x; X=DD['phi']@a
            r=ratios(DD,X,a,p)
            mask=np.arange(DD['n'])!=DD['i0']
            rn=r.copy(); rn[~mask]=np.inf
            j=int(np.argmin(rn)); m=float(rn[j])
            recs.append(dict(T=T,min_ratio_nonzero=m,argmin=j,typ=list(DD['ty'][j])))
            print('d',d,'T',T,'min_nonzero_ratio',round(m,4),'argmin',DD['ty'][j], flush=True)
        out[str(d)]=recs
    json.dump(out, open(os.path.join(HERE,'results','a06_idem_cs_slack.json'),'w'), indent=1)
