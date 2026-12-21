import numpy as np, cvxpy as cp, math, time
def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool), B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def theta_sdp(A):
    n=A.shape[0]; X=cp.Variable((n,n),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    rows=[]; cols=[]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]: rows.append(i); cols.append(j)
    if rows:
        cons.append(X[rows,cols]==0); cons.append(X[cols,rows]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons); prob.solve(solver=cp.CLARABEL,verbose=False)
    return float(prob.value), prob.status
C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
th7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print('theta7',th7,'theta7^2',th7**2,'theta7*theta_b7',th7*(1+1/math.cos(math.pi/7)))
for name,M in [('C5sq',strong(C5,C5)),('C7sq',strong(C7,C7)),('C7xCb7',strong(C7,Cb7))]:
    t0=time.time(); v,st=theta_sdp(M); print(name,'theta_sdp',v,'status',st,'time',round(time.time()-t0,2),flush=True)
