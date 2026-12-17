import numpy as np, cvxpy as cp
n=7
adj=np.zeros((n,n),dtype=int)
for i in range(n):
    adj[i,(i+1)%n]=1; adj[i,(i-1)%n]=1
nonedge=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i,j]==0]
theta=n*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
print("theta",theta)
X=cp.Variable((n,n),symmetric=True)
p=cp.Problem(cp.Maximize(cp.sum(X)),[X>>0,cp.trace(X)==1]+[X[i,j]==0 for i in range(n) for j in range(i+1,n) if adj[i,j]])
p.solve(solver=cp.CLARABEL); print("theta_sdp",p.value)
F=cp.Variable((n,n),symmetric=True)
cons=[F>>0,cp.diag(F)==1]+[F[i,j]==0 for i,j in nonedge]
p=cp.Problem(cp.Minimize(cp.trace(F)),cons); p.solve(solver=cp.CLARABEL); print("minTrace_PSD",p.value,p.status)
t=cp.Variable(); F2=cp.Variable((n,n),symmetric=True)
cons2=[cp.diag(F2)==1]+[F2[i,j]==0 for i,j in nonedge]+[t*np.eye(n)-F2>>0]
p2=cp.Problem(cp.Minimize(t),cons2); p2.solve(solver=cp.CLARABEL); print("minLambdaMax",p2.value,p2.status)
Hh=cp.Variable((n,n),symmetric=True)
cons3=[cp.diag(Hh)==1]+[Hh[i,j]==0 for i,j in nonedge]
p3=cp.Problem(cp.Minimize(cp.normNuc(Hh)),cons3); p3.solve(solver=cp.CLARABEL); print("minNuc_real",p3.value,p3.status)
H=cp.Variable((n,n),complex=True)
cons4=[cp.diag(H)==1]+[H[i,j]==0 for i,j in nonedge]
p4=cp.Problem(cp.Minimize(cp.normNuc(H)),cons4); p4.solve(solver=cp.CLARABEL); print("minNuc_cplx",p4.value,p4.status)
