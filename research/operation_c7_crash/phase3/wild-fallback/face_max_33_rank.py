import numpy as np, cvxpy as cp, warnings
def build_adj(n):
    N=7**n; digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
lab=(3,3)
def phi(lab):
    a,b=lab; return np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
v=np.real(phi(lab)); X=cp.Variable((N,N),symmetric=True)
cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-1e-7]
p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(v,cp.diag(X)))),cons)
with warnings.catch_warnings(record=True) as ww:
    p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
print('status',p.status,'value',p.value)
Xv=X.value; ev=np.linalg.eigvalsh((Xv+Xv.T)/2)
print('rank>1e-3',(ev>1e-3).sum(),'rank>1e-6',(ev>1e-6).sum())
print('top ev',np.round(ev[::-1][:30],6))
np.save('face_max_33_X.npy',Xv)
