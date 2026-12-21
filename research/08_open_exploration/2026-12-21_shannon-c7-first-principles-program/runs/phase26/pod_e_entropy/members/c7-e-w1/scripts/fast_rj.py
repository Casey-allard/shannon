#!/usr/bin/env python3
"""Phase-18: fast vectorized exact evaluator for R_J and R_full from p,W."""
import math, numpy as np

def fast_metrics(p,s,n,m=None,W=None,A=None):
    p=np.asarray(p,float); p=p/p.sum()
    if W is None: raise ValueError('pass W')
    if m is None: m=float(p@W@p)
    N=7**n; K=(p[None,:]*W)/m  # N x N: K[x,y]
    Kt=K.reshape((N,)+(7,)*n)
    EC=[]
    for i in range(n):
        # sum over suffix y_{i+1}..y_{n-1}: axes i+2 .. n+1 in Kt
        axes=tuple(range(i+2,n+1))
        counts=Kt.sum(axis=axes)  # shape (N,)+(7,)*(i+1); last axis z
        den=counts.sum(axis=-1)
        num=(counts*counts).sum(axis=-1)
        mask=den>1e-300
        # general sum over x and all prefix axes
        contrib=np.where(mask,num/np.where(mask,den,1.0),0.0)  # shape (N,)+(7,)*i
        if i==0: ECi=float((p[:,None]*contrib).sum())
        else: ECi=float((p.reshape((N,)+(1,)*i)*contrib).sum())
        ECi=float((p.reshape((N,)+(1,)*i)*contrib).sum())
        EC.append(ECi)
    Cfull=float((p*(K*K).sum(axis=1)).sum())
    if A is None:
        from entropy_lib import adj_count_matrix
        A=adj_count_matrix(n).astype(float)
    E=float((p[:,None]*K*A).sum())
    target=E*math.log(1/s)
    RJ=sum(-math.log(c) for c in EC)-target
    Rfull=-math.log(Cfull)-target
    return dict(EC=EC,RJ=RJ,Rfull=Rfull,target=target,E=E,Cfull=Cfull,m=m)
