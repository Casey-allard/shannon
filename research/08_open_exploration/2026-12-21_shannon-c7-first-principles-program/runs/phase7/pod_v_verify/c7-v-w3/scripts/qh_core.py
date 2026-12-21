#!/usr/bin/env python3
"""Independent Q_H core library (c7-v-w3 phase 3).
Builds Q_H on F7^3/H as Cayley graph on F7^2, computes invariants, theta/theta'/Delsarte/complement.
Pinned env. Exact arithmetic with Fraction; SDP floating diagnostics via CLARABEL.
"""
import itertools, json, math, os, sys, time
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
P=7
LINES=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
SHELL=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
VERTS=[(a,b) for a in range(7) for b in range(7)]
IDX={v:i for i,v in enumerate(VERTS)}

def qrep(v,h):
    v0=v[0]%7
    return ((v[1]-v0*h[1])%7,(v[2]-v0*h[2])%7)

def conn(h): return frozenset(qrep(v,h) for v in SHELL)

def adj_from_S(S):
    A=np.zeros((49,49),dtype=np.int8)
    for i,(a,b) in enumerate(VERTS):
        for s in S:
            A[i,IDX[((a+s[0])%7,(b+s[1])%7)]]=1
    return A

def build(h=(1,2,3)):
    S=conn(h); A=adj_from_S(S); return S,A

def spectrum_counts(A,tol=1e-7):
    ev=np.linalg.eigvalsh(A.astype(float)); vals=[]
    for x in ev:
        if vals and abs(x-vals[-1][0])<tol: vals[-1][1]+=1
        else: vals.append([float(x),1])
    return vals

def theta_sdp(A,nonneg=False,verbose=False):
    import cvxpy as cp, warnings
    n=A.shape[0]; X=cp.Variable((n,n),symmetric=True); cons=[X>>0,cp.trace(X)==1]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]: cons.append(X[i,j]==0)
    if nonneg: cons.append(X>=0)
    pr=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        pr.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=3000)
    return {'value':float(pr.value) if pr.value is not None else None,'status':pr.status}

def delsarte_lp(A,verbose=False):
    """Delsarte LP for abelian Cayley graph: max 1+sum mult*a_pair s.t. a>=0, 1+sum mult*a_pair*cos>=0 all chars."""
    from scipy.optimize import linprog
    n=A.shape[0]; d=int(round(math.log(n,7)))
    # group elements g in F7^d; allowed = non-zero non-neighbors (including? allowed differences can include g=0 fixed)
    # Build from adjacency: vertices indexed by itertools.product(range(7),repeat=d) lexicographic consistent with VERTS for d=2.
    verts=list(itertools.product(range(7),repeat=d))
    assert len(verts)==n
    # for d=2 verify ordering matches VERTS
    if d==2: assert verts==VERTS
    # allowed nonzero differences = A[0,g]==0
    allowed=[g for k,g in enumerate(verts) if k!=0 and A[0,k]==0]
    seen=set(); pairs=[]; mult=[]
    for g in allowed:
        ng=tuple((-x)%7 for x in g)
        if g in seen: continue
        if ng==g: pairs.append((g,None)); mult.append(1); seen.add(g)
        else: pairs.append((g,ng)); mult.append(2); seen.add(g); seen.add(ng)
    # characters all a in F7^d
    Aub=[]; bub=[]
    for a in verts:
        row=[]
        for (g,ng) in pairs:
            dot=sum(a[k]*g[k] for k in range(d))%7
            c=math.cos(2*math.pi*dot/7)
            row.append(c if ng is None else 2*c)
        Aub.append([-x for x in row]); bub.append(1.0)
    res=linprog([-m for m in mult],A_ub=np.array(Aub),b_ub=np.array(bub),bounds=[(0,None)]*len(pairs),method='highs')
    return {'value':float(1-res.fun) if res.fun is not None else None,'status':int(res.status),'num_pairs':len(pairs),'message':str(res.message)}
