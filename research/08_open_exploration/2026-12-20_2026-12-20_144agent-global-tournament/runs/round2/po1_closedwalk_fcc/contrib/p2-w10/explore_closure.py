#!/usr/bin/env python3
"""Explore tensor closure of C(G)=D_w QSTAB(G)^o cap STAB(G)^o on small graphs."""
import itertools, json, math, sys, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

np.set_printoptions(precision=8, suppress=True, linewidth=200)

def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C

def strong_product(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool), B|np.eye(m,dtype=bool))
    np.fill_diagonal(M,False); return M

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
        cand=P & ~nbr[best_u] if best_u>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0)
    return out

def closed_walk_weights(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.round(np.diag(np.linalg.matrix_power(N,4)),9)
    c5=np.round(np.diag(np.linalg.matrix_power(N,5)),9)
    return (c4**3)*(c5**(-2.23))

def canon(A):
    n=A.shape[0]
    best=None
    for perm in itertools.permutations(range(n)):
        B=A[np.ix_(perm,perm)]
        key=tuple(B[np.triu_indices(n,1)].astype(int).tolist())
        if best is None or key<best: best=key
    return best

def all_unlabeled_graphs(n):
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen={}
    for mask in range(1<<len(edges)):
        A=np.zeros((n,n),dtype=bool)
        for k,(i,j) in enumerate(edges):
            if mask>>k&1: A[i,j]=A[j,i]=True
        c=canon(A)
        if c not in seen: seen[c]=A
    return list(seen.values())

class CData:
    def __init__(self,A):
        self.A=A; self.n=A.shape[0]
        self.w=closed_walk_weights(A)
        self.cliques=[C for C in maximal_cliques(A) if C]
        self.mis=[I for I in maximal_cliques(complement(A)) if I]
        n=self.n; m=len(self.cliques)
        # vars [b_0..b_{n-1}, y_0..y_{m-1}]
        rows=[]; cols=[]; vals=[]; rhs=[]; r=0
        for j in range(m):
            rows.append(r); cols.append(n+j); vals.append(1.0)
        rhs.append(1.0); r+=1
        for v in range(n):
            for j,C in enumerate(self.cliques):
                if v in C:
                    rows.append(r); cols.append(n+j); vals.append(-1.0)
            rows.append(r); cols.append(v); vals.append(1.0/self.w[v])
            rhs.append(0.0); r+=1
        for I in self.mis:
            for v in I:
                rows.append(r); cols.append(v); vals.append(1.0)
            rhs.append(1.0); r+=1
        self.M=coo_matrix((vals,(rows,cols)),shape=(r,n+m)).tocsr()
        self.rhs=np.array(rhs); self.nvar=n+m; self.m=m
    def solve(self,obj_b):
        c=np.zeros(self.nvar); c[:self.n]=-np.asarray(obj_b,dtype=float)
        res=linprog(c,A_ub=self.M,b_ub=self.rhs,bounds=[(0,None)]*self.nvar,method='highs')
        if not res.success: raise RuntimeError(res.message)
        return res.x[:self.n], -res.fun
    def feasible(self,b,tol=1e-8):
        # test whether given b belongs to C(G): check b>=0, STAB, and QSTAB^o via LP over y
        b=np.asarray(b,dtype=float)
        if np.min(b)<-tol: return False, "negative"
        for I in self.mis:
            if sum(b[v] for v in I)>1+tol: return False, f"STAB I={I} sum={sum(b[v] for v in I)}"
        # y variables: min sum y s.t. sum_{K ni v} y_K >= b_v/w_v, y>=0
        m=self.m; n=self.n
        A_ub=[]; b_ub=[]
        for v in range(n):
            row=np.zeros(m)
            for j,C in enumerate(self.cliques):
                if v in C: row[j]=-1.0
            A_ub.append(row); b_ub.append(-b[v]/self.w[v])
        res=linprog(np.ones(m),A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=[(0,None)]*m,method='highs')
        if not res.success: return False,"qstab lp fail"
        if res.fun>1+tol: return False, f"QSTAB cover cost {res.fun}"
        return True, f"ok cover {res.fun}"

def weighted_indep(A, wmat, need_support=False):
    """max sum w_i x_i over independent sets of A (binary), via milp."""
    n=A.shape[0]
    edges=np.argwhere(np.triu(A,1)); m=len(edges)
    c=-np.asarray(wmat,dtype=float).reshape(-1)
    if m==0:
        x=np.ones(n)
        return (float(c@x), tuple(np.where(x>0.5)[0])) if need_support else float(-c@x)
    M=coo_matrix((np.ones(2*m),(np.repeat(np.arange(m),2),edges.ravel())),shape=(m,n)).tocsr()
    res=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),
             constraints=LinearConstraint(M,-np.inf*np.ones(m),np.ones(m)))
    if not res.success: raise RuntimeError("MILP: "+str(res.message))
    x=np.round(res.x).astype(int)
    val=float(-res.fun)
    return (val,tuple(np.where(x>0)[0])) if need_support else val

def extreme_points(data, ndirs=200, seed=0):
    rng=np.random.default_rng(seed)
    n=data.n
    dirs=[np.eye(n)[i] for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            dirs.append(np.eye(n)[i]+np.eye(n)[j])
    for _ in range(ndirs):
        dirs.append(rng.dirichlet(np.ones(n)))
    pts=[]
    for d in dirs:
        b,_=data.solve(d)
        b=np.round(b,10); b[b<1e-10]=0.0
        # unique
        if not any(np.allclose(b,p,atol=1e-8) for p in pts):
            pts.append(b)
    return pts

if __name__=="__main__":
    for n in (2,3,4):
        gs=all_unlabeled_graphs(n)
        print("n",n,"unlabeled",len(gs))
        for idx,A in enumerate(gs):
            w=closed_walk_weights(A)
            ncl=len([c for c in maximal_cliques(A) if c]); nmis=len([c for c in maximal_cliques(complement(A)) if c])
            print(f"  g{idx}: edges={int(A.sum()//2)} w={np.round(w,6)} wmax={w.max():.6f} cliques={ncl} mis={nmis}")
