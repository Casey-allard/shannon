import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
from fractions import Fraction
N=7; m=4
d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','..','..','phase0','pod_t_tensor','agents','c7-pod-t','outputs','minimal_hitting.json')))
O=[tuple(t) for t in d['O']]
T=np.zeros((N,N,N)); 
for v in range(N): T[v,v,v]=1.0
for t in O: T[t]=1.0
def res(p):
    A=p[:N*m].reshape(m,N); B=p[N*m:2*N*m].reshape(m,N); C=p[2*N*m:].reshape(m,N)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    for i in range(m): R[i,i,i]-=1.0
    return R.ravel()
rng=np.random.default_rng(1)
best=None
for seed in range(20):
    p0=rng.normal(size=3*m*N)
    sol=least_squares(res,p0,method='trf',max_nfev=8000,xtol=1e-15,ftol=1e-15,gtol=1e-15)
    val=np.max(np.abs(sol.fun))
    if best is None or val<best[0]: best=(val,sol.x,seed)
print('best residual',best[0],'seed',best[2])
x=best[1]
A=x[:N*m].reshape(m,N); B=x[N*m:2*N*m].reshape(m,N); C=x[2*N*m:].reshape(m,N)
print('A=',np.round(A,10).tolist())
# try rational reconstruction of each entry with denominators up to 10^4
from fractions import Fraction
ok=True; maxden=0
As=[]
for M in (A,B,C):
    R=[]
    for row in M:
        rr=[]
        for v in row:
            f=Fraction(float(v)).limit_denominator(10000)
            rr.append(f); maxden=max(maxden,f.denominator)
        R.append(rr)
    As.append(R)
Aq,Bq,Cq=As
# exact check over Fraction
def check(A,B,C,Tint):
    R=[[[Fraction(0) for _ in range(m)] for _ in range(m)] for _ in range(m)]
    for a in range(N):
        for b in range(N):
            for c in range(N):
                tv=Tint[a,b,c]
                if tv==0: continue
                for i in range(m):
                    if A[i][a]==0: continue
                    for j in range(m):
                        if B[j][b]==0: continue
                        for k in range(m):
                            if C[k][c]==0: continue
                            R[i][j][k]+=A[i][a]*B[j][b]*C[k][c]*tv
    err=Fraction(0)
    for i in range(m):
        for j in range(m):
            for k in range(m):
                tgt=Fraction(1) if i==j==k else Fraction(0)
                err=max(err,abs(R[i][j][k]-tgt))
    return err
err=check(Aq,Bq,Cq,T.astype(int))
print('rational-reconstructed max error (den<=1e4):',err,'maxden',maxden)
