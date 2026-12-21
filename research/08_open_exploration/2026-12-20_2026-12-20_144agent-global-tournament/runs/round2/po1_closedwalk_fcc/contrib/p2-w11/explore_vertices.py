#!/usr/bin/env python3
"""Explore the closed-walk-weighted corner C(G) for C5, C7, Cbar7.
Enumerate vertices by repeated LP over random/structured directions."""
import os
for ev in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(ev,"1")
import itertools, math, json
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=True; A[(i+1)%n,i]=True
    return A
def complement(A):
    n=A.shape[0]; C=~A.copy(); np.fill_diagonal(C,False); return C
def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R>>i&1)); return
        ux=P|X; best_u,best_cnt=-1,-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1; cnt=(P&nbr[v]).bit_count()
            if cnt>best_cnt: best_cnt,best_u=cnt,v
            u&=~b
        cand=P&~nbr[best_u] if best_u>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0)
    return out

def closed_walk_weight(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.round(np.diag(np.linalg.matrix_power(N,4)),9)
    c5=np.round(np.diag(np.linalg.matrix_power(N,5)),9)
    return (c4**3.0)*(c5**(-2.23)), c4, c5

def corner_feasible_system(A, w):
    """Return variables z=[b(n), lam(m)] for LP max d.b subject to
       b>=0, lam>=0, sum(lam)<=1, b_i <= w_i (M lam)_i, and STAB^o inequalities."""
    n=A.shape[0]
    cliques=[c for c in maximal_cliques(A) if c]
    mis=[c for c in maximal_cliques(complement(A)) if c]
    m=len(cliques)
    nv=n+m
    A_ub=[]; b_ub=[]
    # sum lam <= 1
    row=np.zeros(nv); row[n:]=1.0; A_ub.append(row); b_ub.append(1.0)
    # b_i - w_i sum_{C ni i} lam_C <= 0
    for i in range(n):
        row=np.zeros(nv); row[i]=1.0
        for j,C in enumerate(cliques):
            if i in C: row[n+j]-=w[i]
        A_ub.append(row); b_ub.append(0.0)
    # STAB^o: sum_I b <= 1
    for I in mis:
        row=np.zeros(nv)
        for i in I: row[i]=1.0
        A_ub.append(row); b_ub.append(1.0)
    bounds=[(0,None)]*nv
    return np.array(A_ub), np.array(b_ub), bounds, cliques, mis, m

def sample_vertices(A, w, ndir=800, seed=0):
    Aub,bub,bounds,cliques,mis,m=corner_feasible_system(A,w)
    n=A.shape[0]; nv=n+m
    rng=np.random.default_rng(seed)
    dirs=[]
    # structured: coordinate, all-ones, Fourier modes, pairs, sign patterns
    for i in range(n):
        e=np.zeros(n); e[i]=1; dirs.append(e)
    dirs.append(np.ones(n))
    for i in range(n):
        e=np.zeros(n); e[i]=1; e[(i+1)%n]=1; dirs.append(e)
    for k in range(1,n//2+1):
        for typ in ('cos','sin'):
            v=np.array([math.cos(2*math.pi*k*i/n) if typ=='cos' else math.sin(2*math.pi*k*i/n) for i in range(n)])
            dirs.append(v); dirs.append(-v)
    for i in range(n):
        for j in range(i+1,n):
            e=np.zeros(n); e[i]=1; e[j]=1; dirs.append(e)
    for _ in range(ndir):
        dirs.append(rng.normal(size=n))
    verts={}
    for d in dirs:
        c=np.zeros(nv); c[:n]=-d  # minimize -d.b
        res=linprog(c,A_ub=Aub,b_ub=bub,bounds=bounds,method='highs')
        if not res.success: continue
        bv=res.x[:n]
        key=tuple(np.round(bv,7))
        if key not in verts:
            verts[key]=bv
    return np.array(list(verts.values())), cliques, mis

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
    for name,A in [('C5',C5),('C7',C7),('Cbar7',Cb7)]:
        w,c4,c5=closed_walk_weight(A)
        print('===',name,'n',A.shape[0],'c4',c4,'c5',c5,'w',w)
        print('chi_bar_f reference', 2.5 if name=='C5' else (3.5 if name=='C7' else 7/3), 'phi', (2.5 if name=='C5' else (3.5 if name=='C7' else 7/3))/w[0])
        verts,cliques,mis=sample_vertices(A,w,ndir=600)
        print('sampled vertices',len(verts),'cliques',len(cliques),'mis',len(mis))
        # cluster by sorted values (symmetry)
        uniq={}
        for v in verts:
            key=tuple(np.round(np.sort(v),5))
            if key not in uniq: uniq[key]=v
        print('up to sorting',len(uniq))
        for key,v in sorted(uniq.items(), key=lambda kv: kv[0]):
            print('  sorted',tuple(round(x,5) for x in key),'example',np.round(v,5))
