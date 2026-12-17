import numpy as np, cvxpy as cp, time, warnings
np.set_printoptions(precision=5, suppress=True)
def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
a,b=1,3; ph=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
for eps in [1e-5,1e-7]:
    c=0.0; v=np.real(np.exp(-1j*c)*ph)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-eps]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(v,cp.diag(X)))),cons)
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    print('eps',eps,'status',p.status,'val',p.value,'nwarn',len(ww))
    if p.value is not None: print('  achieved sumX', np.sum(X.value), 'actual bias', np.abs(ph@np.diag(X.value)))