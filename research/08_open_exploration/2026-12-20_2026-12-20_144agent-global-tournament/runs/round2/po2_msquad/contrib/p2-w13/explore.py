#!/usr/bin/env python3
from __future__ import annotations
from fractions import Fraction as F
from itertools import combinations
import numpy as np

T = F(4,7)

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def empty(m): return np.zeros((m,m),dtype=bool)
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A

def Mmat(A):
    n=A.shape[0]
    M=[[F(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            if A[i,j]: M[i][j]=T
    return M

def solve_lin(A,b):
    # exact Gaussian elimination, returns None if singular
    n=len(A); m=len(b)
    aug=[row[:]+[b[i]] for i,row in enumerate(A)]
    for col in range(n):
        piv=None
        for r in range(col,m):
            if aug[r][col]!=0: piv=r; break
        if piv is None: return None
        aug[col],aug[piv]=aug[piv],aug[col]
        pv=aug[col][col]
        aug[col]=[x/pv for x in aug[col]]
        for r in range(m):
            if r!=col and aug[r][col]!=0:
                fac=aug[r][col]
                aug[r]=[aug[r][c]-fac*aug[col][c] for c in range(n+1)]
    return [aug[i][n] for i in range(n)]

def support_minimizers(A):
    n=A.shape[0]
    M=Mmat(A)
    vals=[]
    for k in range(1,n+1):
        for S in combinations(range(n),k):
            # system: for i in S: sum_j M[i][j] x_j - lam = 0; sum x=1
            mat=[]; rhs=[]
            for i in S:
                mat.append([M[i][j] for j in S]+[F(-1)])
                rhs.append(F(0))
            mat.append([F(1)]*k+[F(0)])
            rhs.append(F(1))
            sol=solve_lin(mat,rhs)
            if sol is None: continue
            xs=sol[:k]; lam=sol[k]
            if any(x<=0 for x in xs): continue
            # KKT outside
            ok=True
            for j in range(n):
                if j in S: continue
                g=sum(M[j][S[idx]]*xs[idx] for idx in range(k))
                if g<lam: ok=False; break
            if not ok: continue
            # value
            val=lam
            vals.append((val,S,tuple(xs)))
    return vals

def q_exact(A):
    vals=support_minimizers(A)
    if not vals: return None,None
    best=min(vals,key=lambda z:z[0])
    return best[0],best

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb=complement(C7)
    G={'C5':C5,'C7':C7,'Cbar7':Cb,'P3':path(3),'C4':cycle(4),'P6':path(6),'C9':cycle(9),'Pet':petersen(),'C5_sq':strong(C5,C5),'C7_sq':strong(C7,C7),'C7_x_Cbar7':strong(C7,Cb)}
    for name in ['P3','C4','P6','C9','Pet','C5','C7','Cbar7']:
        A=G[name]
        val,best=q_exact(A)
        print(name,'n',A.shape[0],'q',val,'phi',1/val if val else None,'support_size',len(best[1]),'support',best[1])
        print('  x', [str(x) for x in best[2]])
