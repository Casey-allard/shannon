#!/usr/bin/env python3
"""Lead exploratory search for PO-2 counterexamples to q(G⊠H) >= q(G)q(H)."""
import itertools, math, json, sys, time
import numpy as np
from scipy.optimize import minimize

T = 4.0/7.0

def Mmat(A,t=T):
    n=A.shape[0]
    return np.eye(n)+t*A.astype(float)

def q_support(A, max_support_bits=None, eps=1e-10):
    """Enumerate supports; KKT stationary points x = M_S^{-1}1 / (1^T M_S^{-1}1)."""
    n=A.shape[0]; M=Mmat(A)
    best=float('inf'); bestx=None
    for mask in range(1,1<<n):
        S=[i for i in range(n) if (mask>>i)&1]
        MS=M[np.ix_(S,S)]
        try:
            sol=np.linalg.solve(MS, np.ones(len(S)))
        except np.linalg.LinAlgError:
            continue
        s=sol.sum()
        if abs(s)<1e-14: continue
        x=sol/s
        if np.all(x>=-1e-11):
            x=np.maximum(x,0); x=x/x.sum()
            xx=np.zeros(n); xx[S]=x
            val=float(xx@M@xx)
            if val<best-1e-14:
                best=val; bestx=xx
    return best,bestx

def q_multistart(A, starts=60, seed=0):
    n=A.shape[0]; M=Mmat(A)
    rng=np.random.default_rng(seed)
    f=lambda x: float(x@M@x)
    cons={'type':'eq','fun':lambda x: x.sum()-1}
    bounds=[(0,1)]*n
    best=float('inf'); bestx=None
    # deterministic starts: uniform, vertices, edges pairs
    inits=[]
    inits.append(np.ones(n)/n)
    for i in range(n):
        e=np.zeros(n); e[i]=1; inits.append(e)
    for _ in range(starts):
        w=rng.random(n); w=w/w.sum(); inits.append(w)
    for x0 in inits:
        res=minimize(f,x0,method='SLSQP',bounds=bounds,constraints=cons,
                     options={'ftol':1e-13,'maxiter':500})
        if res.success:
            x=np.maximum(res.x,0); x=x/x.sum()
            v=f(x)
            if v<best-1e-13:
                best=v; bestx=x
    return best,bestx

def cycle(n):
    A=np.zeros((n,n),dtype=int)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return A

def comp(A):
    n=A.shape[0]; C=1-A.copy(); np.fill_diagonal(C,0); return C

def strong(A,B):
    n=A.shape[0]; m=B.shape[0]
    na=A+np.eye(n,dtype=int); nb=B+np.eye(m,dtype=int)
    C=np.kron(na,nb); np.fill_diagonal(C,0); return C

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=comp(C7)
    for name,A in [('C5',C5),('C7',C7),('Cbar7',Cb7),('C5sq',strong(C5,C5)),('C7sq',strong(C7,C7)),('C7xCb7',strong(C7,Cb7))]:
        t=time.time()
        if A.shape[0]<=25:
            # support enumeration only up to 20
            if A.shape[0]<=16:
                q,x=q_support(A)
                print(name,'n',A.shape[0],'q_support',q,'phi',1/q,'time',round(time.time()-t,2))
            else:
                q,x=q_multistart(A)
                print(name,'n',A.shape[0],'q_ms',q,'phi',1/q,'time',round(time.time()-t,2))
