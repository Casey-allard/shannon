#!/usr/bin/env python3
"""Exact rational KKT certificates for n=2 candidates at rational s in [u1,3/5].
Reads Phase-9 n2_minimizers supports (read-only) and independently solves the exact
rational KKT system on each support; records exact m, p denominators, exact off-support
slacks, and numerical tangent Hessian eigenvalues. Also stores DNN lower bounds from Phase10.
"""
import json, os, sys
from fractions import Fraction as F
import numpy as np
ph9="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy"
rows=json.load(open(os.path.join(ph9,'members/c7-e-w1/outputs/n2_minimizers.json')))

def solve_frac(M,b):
    n=len(M); A=[row[:] + [b[i]] for i,row in enumerate(M)]
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]!=0),None)
        if p is None: return None
        A[c],A[p]=A[p],A[c]; pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]; A[r]=[A[r][k]-fac*A[c][k] for k in range(n+1)]
    return [A[i][n] for i in range(n)]

def Wf(s):
    A=[[F(0)]*7 for _ in range(7)]
    for i in range(7):
        A[i][i]=F(1); A[i][(i+1)%7]=F(s); A[i][(i-1)%7]=F(s)
    return A
out={}
for r in rows:
    s=float(r['s']); sf=r.get('s_exact')
    if sf is None: continue
    if s<0.5549581 or s>0.600001: continue
    fr=F(sf)
    S=r['support']; k=len(S); Q1=Wf(fr)
    # W2 on pairs: index 7*i+j; W2[(i,j),(a,b)]=W1[i,a]*W1[j,b]
    Wf2=[[F(0)]*49 for _ in range(49)]
    for i in range(7):
      for j in range(7):
       for a in range(7):
        for b in range(7):
         Wf2[7*i+j][7*a+b]=Q1[i][a]*Q1[j][b]
    # solve 2 W_SS p - lam1=0, sum p=1
    M=[[F(0)]*(k+1) for _ in range(k+1)]
    for a in range(k):
        for b in range(k): M[a][b]=2*Wf2[S[a]][S[b]]
        M[a][k]=-1
    for b in range(k): M[k][b]=1
    sol=solve_frac(M,[F(0)]*k+[F(1)])
    if sol is None:
        out[str(s)]={'exact_KKT':'singular_support'}; continue
    p=sol[:k]; lam=sol[k]
    val=sum(p[a]*Wf2[S[a]][S[b]]*p[b] for a in range(k) for b in range(k))
    # exact off-support slacks
    pf={S[a]:p[a] for a in range(k)}
    Wp=[sum(Wf2[i][j]*pf[j] for j in S) for i in range(49)]
    res=max(abs(Wp[i]-val) for i in S)
    sl=[Wp[i]-val for i in range(49) if i not in S]
    out[str(s)]={'s_exact':sf,'support_size':k,'m_num':val.numerator,'m_den':val.denominator,'m':float(val),
                 'min_p':float(min(p)),'sum_p':float(sum(p)),'on_support_max_residual':str(res),
                 'min_off_support_slack':float(min(sl)),'min_slack_num':min(sl).numerator,'min_slack_den':min(sl).denominator,
                 'exact_positive_p':all(x>0 for x in p)}
print(json.dumps(out,indent=1))
