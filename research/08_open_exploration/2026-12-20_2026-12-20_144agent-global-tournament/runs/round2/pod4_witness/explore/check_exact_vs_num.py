import itertools, json, sys, time
import numpy as np
from fractions import Fraction as F
sys.path.insert(0, '.')
from msquad_core import from_graph6, exact_q, graph6_string
from enum_small import unlabeled

C=4.0/7.0
def q_num(A, starts=64, iters=6000, seed=1):
    n=len(A); M=np.eye(n)+C*np.array(A,dtype=float)
    rng=np.random.default_rng(seed)
    cols=[np.ones(n)/n]
    for i in range(min(n,7)):
        v=np.zeros(n); v[i]=1; cols.append(v)
    while len(cols)<starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X=np.stack(cols[:starts],axis=1)
    L=float(np.linalg.eigvalsh(M)[-1])+1e-12
    for it in range(iters):
        Y=X-(M@X)/L
        # project columns to simplex
        U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0); r=np.arange(1,n+1)[:,None]
        cond=U>(css-1.0)/r; rho=np.maximum(cond.sum(axis=0)-1,0)
        theta=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
        X=np.maximum(Y-theta[None,:],0.0)
    vals=np.einsum('ij,ij->j',X,M@X)
    return float(vals.min())

bad=[]; res=[]
for n in range(1,6):
    for A in unlabeled(n):
        q,info,sing=exact_q(A)
        qn=q_num(A, starts=48, iters=3000)
        diff=qn-float(q)
        if diff < -1e-7:
            bad.append((n,graph6_string(A),float(q),qn,diff))
        res.append((n,graph6_string(A),float(q),qn,sing))
print('lower numeric violations:',len(bad))
for b in bad[:20]: print(b)
# show graphs with 11/36 etc
for n,g,q,qn,sing in res:
    if abs(q-11/36)<1e-9 or abs(q-11/28)<1e-9 or abs(q-5/12)<1e-9 or qn < q-1e-7:
        print('interesting',n,g,q,qn,sing)
