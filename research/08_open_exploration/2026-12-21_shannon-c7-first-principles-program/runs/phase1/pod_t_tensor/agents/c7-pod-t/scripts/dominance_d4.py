#!/usr/bin/env python3
"""Find a generic C7-fitting tensor T1 with an EXACT RATIONAL restriction D_4 <= T1
and full Jacobian rank 64 at (T1, maps A,B,C).  Implies by implicit-function
theorem that Q(T)>=4 on a nonempty Euclidean-open set of the fitting subspace."""
import sys, os, json, itertools
sys.dont_write_bytecode = True
from fractions import Fraction
import numpy as np
N=7

def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
def K3(t): return adj(t[0],t[1]) and adj(t[0],t[2]) and adj(t[1],t[2])
def F77(t): return (adj(t[0],t[1]) and (adj(t[0],t[2]) or adj(t[1],t[2])))  # family {3,5,7}

def support(pred):
    return [t for t in itertools.product(range(N),repeat=3) if pred(t)]

def rank_mod(M,p):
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

def solve_rational(Amat,bvec):
    m=len(Amat); n=len(Amat[0])
    aug=[[Fraction(Amat[i][j]) for j in range(n)]+[Fraction(bvec[i])] for i in range(m)]
    piv_cols=[]; r=0
    for c in range(n):
        piv=None
        for i in range(r,m):
            if aug[i][c]!=0: piv=i;break
        if piv is None: continue
        aug[r],aug[piv]=aug[piv],aug[r]
        pv=aug[r][c]
        aug[r]=[v/pv for v in aug[r]]
        for i in range(m):
            if i!=r and aug[i][c]!=0:
                f=aug[i][c]
                aug[i]=[aug[i][j]-f*aug[r][j] for j in range(n+1)]
        piv_cols.append(c); r+=1
        if r==m: break
    for i in range(r,m):
        if aug[i][n]!=0: return None
    x=[Fraction(0)]*n
    for ri,c in enumerate(piv_cols):
        x[c]=aug[ri][n]
    return x

def find(seed=0, support_pred=F77, max_tries=200):
    rng=np.random.default_rng(seed)
    sup=support(support_pred)
    nsup=len(sup)
    d=np.zeros((4,4,4),dtype=np.int64)
    for i in range(4): d[i,i,i]=1
    bvec=[int(v) for v in d.reshape(-1)]
    P=1000003
    for tr in range(max_tries):
        A=rng.integers(-2,3,size=(4,N)); B=rng.integers(-2,3,size=(4,N)); C=rng.integers(-2,3,size=(4,N))
        if rank_mod(A,P)<4 or rank_mod(B,P)<4 or rank_mod(C,P)<4: continue
        # L columns: outer(A[:,a],B[:,b],C[:,c]) flattened
        Lcols=[]
        for (a,b,c) in sup:
            v=(np.einsum('i,j,k->ijk',A[:,a].astype(np.int64),B[:,b].astype(np.int64),C[:,c].astype(np.int64))).reshape(-1)
            Lcols.append(v)
        L=np.array(Lcols).T  # 64 x nsup
        x=solve_rational([[int(v) for v in row] for row in L], bvec)
        if x is None: continue
        # T1 as dict
        Tvals={t:coef for t,coef in zip(sup,x)}
        diag=[Tvals[(v,v,v)] for v in range(N)]
        if any(v==0 for v in diag): continue
        # Build Jacobian mod P:
        J=np.zeros((64,nsup+84),dtype=np.int64)
        # dT columns
        for col in range(nsup):
            J[:,col]=L[:,col] % P
        # dA / dB / dC contributions, compute Fraction then mod P
        def frac_mod(f): return (f.numerator % P)*pow(f.denominator % P, P-2, P) % P
        # precompute contractions
        # dA[row,aa]: dPhi[i,j,k]= [i==row] * sum_{b,c} B[j,b]C[k,c]T[aa,b,c]
        def Tget(a,b,c):
            return Tvals.get((a,b,c), Fraction(0))
        SA={}
        for aa in range(N):
            S=[[Fraction(0)]*N for _ in range(4)]  # 4 x 4 for j,k
            for j in range(4):
                for k in range(4):
                    s=Fraction(0)
                    for b in range(N):
                        if B[j,b]==0: continue
                        for c in range(N):
                            if C[k,c]==0: continue
                            tv=Tget(aa,b,c)
                            if tv!=0: s+=B[j,b]*C[k,c]*tv
                    S[j][k]=s
            SA[aa]=S
        for row in range(4):
            for aa in range(N):
                col=nsup + 0*28 + row*N+aa
                S=SA[aa]
                for j in range(4):
                    for k in range(4):
                        idx=(row*16+j*4+k)
                        J[idx,col]=frac_mod(S[j][k])
        SB={}
        for bb in range(N):
            S=[[Fraction(0)]*4 for _ in range(4)]  # i,k
            for i in range(4):
                for k in range(4):
                    s=Fraction(0)
                    for a in range(N):
                        if A[i,a]==0: continue
                        for c in range(N):
                            if C[k,c]==0: continue
                            tv=Tget(a,bb,c)
                            if tv!=0: s+=A[i,a]*C[k,c]*tv
                    S[i][k]=s
            SB[bb]=S
        for row in range(4):
            for bb in range(N):
                col=nsup + 1*28 + row*N+bb
                S=SB[bb]
                for i in range(4):
                    for k in range(4):
                        idx=(i*16+row*4+k)
                        J[idx,col]=frac_mod(S[i][k])
        SC={}
        for cc in range(N):
            S=[[Fraction(0)]*4 for _ in range(4)]  # i,j
            for i in range(4):
                for j in range(4):
                    s=Fraction(0)
                    for a in range(N):
                        if A[i,a]==0: continue
                        for b in range(N):
                            if B[j,b]==0: continue
                            tv=Tget(a,b,cc)
                            if tv!=0: s+=A[i,a]*B[j,b]*tv
                    S[i][j]=s
            SC[cc]=S
        for row in range(4):
            for cc in range(N):
                col=nsup + 2*28 + row*N+cc
                S=SC[cc]
                for i in range(4):
                    for j in range(4):
                        idx=(i*16+j*4+row)
                        J[idx,col]=frac_mod(S[i][j])
        rk=rank_mod(J,P)
        if rk==64:
            return {'trial':tr,'rank':int(rk),'A':A.tolist(),'B':B.tolist(),'C':C.tolist(),
                    'nonzeros_T':sum(1 for v in x if v!=0),
                    'diag':[str(v) for v in diag], 'sup_size':nsup,'seed':seed}
    return None

if __name__=='__main__':
    out={}
    for seed in range(0,20):
        r=find(seed, F77, max_tries=40)
        print('seed',seed,'->', None if r is None else (r['trial'],r['rank'],r['nonzeros_T']), flush=True)
        if r is not None:
            out['F77']=r; break
    if out:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','dominance_d4.json'),'w') as f:
            json.dump(out,f,indent=1)
        print(json.dumps(out)[:400])
