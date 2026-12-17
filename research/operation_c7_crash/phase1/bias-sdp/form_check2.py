import numpy as np, cvxpy as cp, time

def adj_from_diffs(n, diffs):
    N=7**n
    A=np.zeros((N,N),dtype=bool)
    for i in range(N):
        for j in range(N):
            if i==j: continue
            if conf(i,j,n): A[i,j]=True
    return A

def conf(a,b,n):
    for k in range(n):
        d=(a//(7**k))%7-(b//(7**k))%7; d%=7
        if not (d==0 or d==1 or d==6): return False
    return True

def solve(A, form):
    N=A.shape[0]; edges=np.argwhere(np.triu(A,1))
    X=cp.Variable((N,N),symmetric=True); cons=[X>>0]
    for i,j in edges: cons.append(X[i,j]==0)
    if form=='diag1': cons.append(cp.diag(X)==1); obj=cp.sum(X)
    else: cons.append(cp.trace(X)==1); obj=cp.sum(X)
    p=cp.Problem(cp.Maximize(obj),cons)
    p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p.value

for n in [1,2]:
    A=adj_from_diffs(n,None)
    print('n',n,'diag1 %.6f'%solve(A,'diag1'),'tr1 %.6f'%solve(A,'tr1'))

# C5 and K3
for m in [3,5]:
    A=np.zeros((m,m),bool)
    for i in range(m): A[i,(i+1)%m]=True; A[(i+1)%m,i]=True
    print('C%d diag1 %.6f tr1 %.6f'%(m,solve(A,'diag1'),solve(A,'tr1')))
K=np.ones((3,3),bool); np.fill_diagonal(K,False)
print('K3 diag1 %.6f tr1 %.6f'%(solve(K,'diag1'),solve(K,'tr1')))