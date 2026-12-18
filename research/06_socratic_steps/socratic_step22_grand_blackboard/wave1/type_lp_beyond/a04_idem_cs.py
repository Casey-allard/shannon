#!/usr/bin/env python3
"""a04: Type-averaged idempotence Cauchy-Schwarz inequality.

Weighted CS from 7^d Shi(omega) = (Shi * Shi)(omega):
  7^{2d} |Shi(w)|^2 <= (sum_eta f(eta)|Shi(eta)|^2)(sum_eta f(eta)^-1 |Shi(w-eta)|^2)
Average over w in O_m; optimize f -> triangle inequality:
  7^d sqrt(X_m) <= sqrt(M) * sum_lam sqrt( N_lam X_lam * (A_lam X)_m )
where X_m = avg_{w in O_m}|Shi(w)|^2 / M (LP X), (A_lam X)_m = sum_nu p^m_{nu,lam} X_nu.

Compute intersection numbers p^m_{nu,lam} from eigenmatrix inversion, verify integers.
Test whether LP optimal X at d=2..6 violates the inequality.
"""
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
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty), K=K)

def solve(DD,T=0):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')
    return res

def intersection_numbers(DD):
    n=DD['n']; K=DD['K']
    Pm=K.astype(float)   # Pm[mu,m]=K_mu(m) eigenvalue of A_mu on chi_m
    Pninv=np.linalg.inv(Pm)
    p=np.zeros((n,n,n)); maxdev=0.0
    for lam in range(n):
        for nu in range(n):
            v=Pm[lam,:]*Pm[nu,:]
            sol=Pninv.T @ v
            maxdev=max(maxdev,float(np.max(np.abs(sol-np.round(sol)))))
            p[:,nu,lam]=np.round(sol)
    return p, maxdev

def check_ineq(DD, X, a):
    n=DD['n']; N=DD['N']; M=float(a.sum())
    p,dev=intersection_numbers(DD)
    AX=np.einsum('mnl,n->ml', p, X)
    terms=np.sqrt(np.maximum(N[None,:]*X[None,:]*AX,0.0))
    rhs=np.sqrt(M)*terms.sum(axis=1)
    lhs=7.0**DD['d']*np.sqrt(np.maximum(X,0.0))
    ratio=np.where(lhs>0, rhs/np.maximum(lhs,1e-300), np.inf)
    return ratio, p, AX, dev

if __name__=='__main__':
    out={}
    for d in [2,3,4,5,6]:
        DD=data(d); res=solve(DD); a=res.x; M=float(a.sum()); X=DD['phi']@a
        ratio,p,AX,dev=check_ineq(DD,X,a)
        print('d',d,'M',round(M,4),'min ratio',float(ratio.min()),'argmin m',int(ratio.argmin()),
              DD['ty'][int(ratio.argmin())], 'maxdev p', dev, flush=True)
        print('  ratios<5:', [(DD['ty'][m],round(float(ratio[m]),3)) for m in np.where(ratio<5)[0]][:10], flush=True)
        out[str(d)]={'min_ratio':float(ratio.min()),'ratio':ratio.tolist()}
        if d==2:
            ty=DD['ty']; from itertools import product
            allv=list(product(range(7),repeat=2))
            def tp(v):
                c=[0]*4
                for x in v: c[min(x,7-x)]+=1
                return tuple(c)
            orb={t:[v for v in allv if tp(v)==t] for t in ty}
            A=DD['n']; bad=0
            for m in range(A):
                w=orb[ty[m]][0]
                for nu in range(A):
                    for lam in range(A):
                        cnt=sum(1 for eta in orb[ty[nu]] if tp(tuple((w[i]-eta[i])%7 for i in range(2)))==ty[lam])
                        if cnt!=p[m,nu,lam]: bad+=1
            print('  brute check d=2 bad entries:',bad)
    json.dump(out, open(os.path.join(HERE,'results','a04_idem_cs.json'),'w'), indent=1)
