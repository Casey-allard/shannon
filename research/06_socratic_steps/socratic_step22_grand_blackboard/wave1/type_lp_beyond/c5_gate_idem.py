#!/usr/bin/env python3
"""C5 gate G1 for the type-averaged idempotence Cauchy-Schwarz inequality (q=5).

Uses the q=5 type-Delsarte LP with CORRECT orbit sizes N_t=Mult(d;t)2^{#nonzero}
(qpsi_lib's q=5 branch has N=(q-1)^... -- flagged; values unchanged for T=0).
Checks: LP value sqrt(5)^d; idempotence CS inequality ratio on LP optimum (must be >=1).
"""
import numpy as np, math, sys
from math import factorial
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

def multi(d,t):
    r=factorial(d)
    for x in t: r//=factorial(x)
    return r

def data5(d):
    kd=build_K(d,q=5,exact=False); ty=kd['types']; K=kd['K']
    N=np.array([multi(d,t)*2**sum(t[1:]) for t in ty])
    n=len(ty); i0=ty.index((d,0,0)); em=edge_mask(ty,5)
    wt=np.array([sum(t[1:]) for t in ty])
    phi=K/N[:,None]
    return dict(d=d,ty=ty,K=K,N=N,n=n,i0=i0,em=em,wt=wt,phi=phi)

def intersect5(DD):
    n=DD['n']; K=DD['K']
    for Pm,label in [(K,'K'),(K.T,'K.T')]:
        try:
            Pinv=np.linalg.inv(Pm)
            p=np.zeros((n,n,n)); dev=0.0
            for lam in range(n):
                V=Pm[lam,:][None,:]*Pm
                sol=V @ Pinv
                dev=max(dev,float(np.max(np.abs(sol-np.round(sol)))))
                p[:,:,lam]=np.round(sol).T
            print('  eigen orientation',label,'dev',dev)
            if dev<0.1: return p,dev
        except Exception as e: print(e)
    return None,None

def solve5(DD,T=0):
    n=DD['n']; phi=DD['phi']; i0=DD['i0']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0])
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T])
    E=np.eye(n)[i0][None,:]
    if len(Orows): E=np.vstack([E,phi[Orows]])
    b_eq=np.zeros(len(E)); b_eq[0]=1.0
    return linprog(-np.ones(n),A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,
                   bounds=[(0,0) if em[i] else (0,None) for i in range(n)],method='highs')

if __name__=='__main__':
    for d in [2,3,4]:
        DD=data5(d); print('=== C5 d',d, flush=True)
        p,dev=intersect5(DD)
        res=solve5(DD,0); a=res.x; X=DD['phi']@a; M=float(a.sum())
        print('  T=0 LP value',M,'sqrt5^d',math.sqrt(5)**d,'ratio',M/math.sqrt(5)**d, flush=True)
        N=DD['N']; n=DD['n']
        AX=np.einsum('mnl,n->ml',p,X)
        terms=np.sqrt(np.maximum(N[None,:]*X[None,:]*AX,0.0))
        rhs=np.sqrt(M)*terms.sum(axis=1)
        lhs=(5.0**d)*np.sqrt(np.maximum(X,0.0))
        with np.errstate(divide='ignore',invalid='ignore'):
            r=np.where(lhs>1e-9, rhs/np.maximum(lhs,1e-300), np.inf)
        mask=np.arange(n)!=DD['i0']
        print('  min ratio nonzero',float(r[mask].min()),'argmin',DD['ty'][int(np.where(mask)[0][np.argmin(r[mask])])], flush=True)
        # check on actual C5^d witness: alpha(C5^2)=5, and C5^4 keyed-flat 25 (construct cube? skip)
        print('  ratios:', np.round(r,3), flush=True)
