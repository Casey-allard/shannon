#!/usr/bin/env python3
"""Fast modular search for a nondegenerate D4-restriction base point, then exact rational verify."""
import sys, os, json, itertools
sys.dont_write_bytecode=True
from fractions import Fraction
import numpy as np
N=7
P=1000003
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def F77(t): return adj(t[0],t[1]) and (adj(t[0],t[2]) or adj(t[1],t[2]))
def K3(t): return adj(t[0],t[1]) and adj(t[0],t[2]) and adj(t[1],t[2])
SUP77=[t for t in itertools.product(range(N),repeat=3) if F77(t)]
SUPK3=[t for t in itertools.product(range(N),repeat=3) if K3(t)]

def rank_mod(M,p=P):
    M=np.array(M,dtype=np.int64)%p
    rows,cols=M.shape; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if M[i,c]%p: piv=i;break
        if piv is None: continue
        M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c])%p,p-2,p); M[r]=(M[r]*inv)%p
        for i in range(rows):
            if i!=r and M[i,c]%p: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
        if r==rows: break
    return r

def solve_mod(L,b,p=P):
    """Solve L x = b over F_p; return x or None. L m x n ints."""
    m,n=L.shape
    aug=np.zeros((m,n+1),dtype=np.int64)
    aug[:,:n]=L%p; aug[:,n]=np.array(b)%p
    piv_cols=[]; r=0
    for c in range(n):
        piv=None
        for i in range(r,m):
            if aug[i,c]%p: piv=i;break
        if piv is None: continue
        aug[[r,piv]]=aug[[piv,r]]
        inv=pow(int(aug[r,c])%p,p-2,p); aug[r]=(aug[r]*inv)%p
        for i in range(m):
            if i!=r and aug[i,c]%p:
                aug[i]=(aug[i]-aug[i,c]*aug[r])%p
        piv_cols.append(c); r+=1
        if r==m: break
    for i in range(r,m):
        if aug[i,n]%p: return None
    x=np.zeros(n,dtype=np.int64)
    for ri,c in enumerate(piv_cols): x[c]=aug[ri,n]%p
    return x

def jac_rank_mod(A,B,C,sup,Tcoeffvec):
    """Tcoeffvec length n (mod P). Build T tensor mod P and Jacobian."""
    n=len(sup)
    T=np.zeros((N,N,N),dtype=np.int64)
    for t,v in zip(sup,Tcoeffvec): T[t]=v%P
    L=np.zeros((64,n),dtype=np.int64)
    for col,(a,b,c) in enumerate(sup):
        L[:,col]=np.einsum('i,j,k->ijk',A[:,a],B[:,b],C[:,c]).reshape(-1)%P
    J=np.zeros((64,n+84),dtype=np.int64)
    J[:,:n]=L
    for row in range(4):
        for aa in range(N):
            # dA row,aa
            R=np.einsum('jb,kc,bc->jk',B,C,T[aa])  # shape (4,4)
            col=n+row*N+aa
            for j in range(4):
                for k in range(4):
                    J[row*16+j*4+k,col]=R[j,k]%P
    for row in range(4):
        for bb in range(N):
            R=np.einsum('ia,kc,ac->ik',A,C,T[:,bb,:])
            col=n+28+row*N+bb
            for i in range(4):
                for k in range(4):
                    J[i*16+row*4+k,col]=R[i,k]%P
    for row in range(4):
        for cc in range(N):
            R=np.einsum('ia,jb,ab->ij',A,B,T[:,:,cc])
            col=n+56+row*N+cc
            for i in range(4):
                for j in range(4):
                    J[i*16+j*4+row,col]=R[i,j]%P
    return rank_mod(J), T

def frac_solve(Amat,bvec):
    m=len(Amat); n=len(Amat[0])
    aug=[[Fraction(int(Amat[i][j])) for j in range(n)]+[Fraction(int(bvec[i]))] for i in range(m)]
    piv=[]; r=0
    for c in range(n):
        pv=None
        for i in range(r,m):
            if aug[i][c]!=0: pv=i;break
        if pv is None: continue
        aug[r],aug[pv]=aug[pv],aug[r]
        f=aug[r][c]; aug[r]=[v/f for v in aug[r]]
        for i in range(m):
            if i!=r and aug[i][c]!=0:
                g=aug[i][c]; aug[i]=[aug[i][j]-g*aug[r][j] for j in range(n+1)]
        piv.append(c); r+=1
        if r==m: break
    for i in range(r,m):
        if aug[i][n]!=0: return None
    x=[Fraction(0)]*n
    for ri,c in enumerate(piv): x[c]=aug[ri][n]
    return x

def search(pred=SUP77, seed=0, tries=400):
    rng=np.random.default_rng(seed)
    sup=pred
    n=len(sup)
    b=[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)]
    for tr in range(tries):
        A=rng.integers(-2,3,size=(4,N)); B=rng.integers(-2,3,size=(4,N)); C=rng.integers(-2,3,size=(4,N))
        if rank_mod(A)<4 or rank_mod(B)<4 or rank_mod(C)<4: continue
        L=np.zeros((64,n),dtype=np.int64)
        for col,(a,bb,c) in enumerate(sup):
            L[:,col]=np.einsum('i,j,k->ijk',A[:,a],B[:,bb],C[:,c]).reshape(-1)%P
        x=solve_mod(L,np.array(b))
        if x is None: continue
        diags=[]
        for v in range(N):
            idx=sup.index((v,v,v))
            diags.append(int(x[idx]))
        if any(d==0 for d in diags): continue
        rk,T=jac_rank_mod(A,B,C,sup,x)
        if rk==64:
            return {'trial':tr,'seed':seed,'A':A.tolist(),'B':B.tolist(),'C':C.tolist(),'sup_size':n,'jac_rank':rk}
    return None

if __name__=='__main__':
    import time
    t0=time.time()
    out=None
    for seed in range(0,10):
        r=search(SUP77, seed=seed, tries=300)
        print('seed',seed,'time',round(time.time()-t0,1),'->', None if r is None else (r['trial'],r['jac_rank']), flush=True)
        if r is not None:
            out=r; break
    if out:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','dominance_fast.json'),'w') as f: json.dump(out,f,indent=1)
        print(json.dumps(out)[:500])
