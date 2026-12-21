import numpy as np, cvxpy as cp
def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def max_TH(A, impose_diag=True):
    n=A.shape[0]
    X=cp.Variable((n+1,n+1),symmetric=True)
    cons=[X>>0, X[0,0]==1]
    for i in range(n):
        cons.append(X[0,i+1]==X[i+1,i+1] if impose_diag else X[0,i+1]>=0)
    for i in range(n):
        for j in range(i+1,n):
            if not A[i,j]:
                cons.append(X[i+1,j+1]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X[0,1:])),cons)
    prob.solve(solver=cp.CLARABEL,verbose=False)
    return float(prob.value), prob.status
for name,A in [('C5',cycle(5)),('C7',cycle(7)),('Cbar7',complement(cycle(7))),('P6',path(6)),('Pbar6',complement(path(6))),('K2',np.array([[False,True],[True,False]]))]:
    for imp in [True,False]:
        try:
            v,st=max_TH(A,imp); print(name,'impose_diag',imp,v,st)
        except Exception as e: print(name,imp,'ERR',e)
