#!/usr/bin/env python3
"""a05: Test type-averaged idempotence CS inequality over the whole Q-Psi grid d<=8
(T = 0..Tmax) and on the four exact witnesses (10/33/108/367)."""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qpsi_lib import build_K, edge_mask, pair_type_law_from_set

THETA = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
CERT = '/home/callard/shannon/external/c7_proof_bundle/certificates'

def data(d):
    ex = build_K(d, exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty), K=K)

def intersect(DD):
    n=DD['n']; K=DD['K']
    Pm=K.astype(float)
    Pinv=np.linalg.inv(Pm)
    p=np.zeros((n,n,n))
    maxdev=0.0
    # vectorised over (lam,nu)
    idx=np.arange(n)
    for lam in range(n):
        V=Pm[lam,:][None,:]*Pm  # (n,m)
        sol=V @ Pinv            # (n,m) -> p^mu_{lam,nu}
        dev=float(np.max(np.abs(sol-np.round(sol))))
        maxdev=max(maxdev,dev)
        p[:,:,lam]=np.round(sol).T  # p[mu,nu,lam]
    # now p[mu,nu,lam] = p^mu_{lam,nu}; by symmetry = p^mu_{nu,lam}, so p[m,nu,lam]=p^m_{nu,lam}
    return p, maxdev

def solve(DD,T):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
    return res

def ratios(DD, X, a, p):
    n=DD['n']; N=DD['N']; M=float(a.sum())
    AX=np.einsum('mnl,n->ml', p, X)
    terms=np.sqrt(np.maximum(N[None,:]*X[None,:]*AX,0.0))
    rhs=np.sqrt(M)*terms.sum(axis=1)
    lhs=7.0**DD['d']*np.sqrt(np.maximum(X,0.0))
    r=np.where(lhs>1e-9, rhs/np.maximum(lhs,1e-300), np.inf)
    return r

if __name__=='__main__':
    out={'grid':{}, 'witnesses':{}}
    # witnesses
    for nm,d in [('witness_k2_10.json',2),('witness_k3_33.json',3),('witness_k4_108.json',4),('witness_k5_367.json',5)]:
        DD=data(d); p,dev=intersect(DD)
        words=json.load(open(os.path.join(CERT,nm)))['words']
        ty,a=pair_type_law_from_set(words); a=np.array(a); X=DD['phi']@a
        r=ratios(DD,X,a,p)
        print('witness',nm,'min ratio (nonzero X)', float(r[r<1e30].min()), 'maxdev p',dev, flush=True)
        out['witnesses'][nm]={'min_ratio':float(r[r<1e30].min()),'ratio':r.tolist()}
    for d in range(2,9):
        DD=data(d); p,dev=intersect(DD)
        print('=== d',d,'n',DD['n'],'p maxdev',dev, flush=True)
        tmax=int(json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))['tmax'][str(d)])
        recs=[]
        for T in range(0,tmax+1):
            res=solve(DD,T); a=res.x; X=DD['phi']@a; M=float(a.sum())
            r=ratios(DD,X,a,p)
            m=float(r[r<1e30].min())
            rec=dict(T=T,M=M,min_ratio=m,argmin=int(np.argmin(r)), typ=list(DD['ty'][int(np.argmin(r))]),
                     nrat_lt1=int((r<1-1e-6).sum()))
            recs.append(rec)
            print(' d',d,'T',T,'M',round(M,4),'minratio',round(m,4),'argmin',rec['typ'],'#<1',rec['nrat_lt1'], flush=True)
        out['grid'][str(d)]=recs
        json.dump(out, open(os.path.join(HERE,'results','a05_grid_idem_cs.json'),'w'), indent=1)
    print('done')
