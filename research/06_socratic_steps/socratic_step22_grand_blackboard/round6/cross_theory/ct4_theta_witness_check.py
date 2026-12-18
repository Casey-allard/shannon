import numpy as np, cvxpy as cp
theta = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
u1 = 1/(2*np.cos(np.pi/7))
A7 = np.zeros((7,7))
for i in range(7):
    A7[i,(i+1)%7]=1.0; A7[i,(i-1)%7]=1.0
L7 = np.eye(7)+u1*A7; Q7 = np.eye(7)+A7
X = cp.Variable((7,7), symmetric=True)
cons = [X >> 0, cp.trace(X)==1, cp.sum(X)==theta]
for i in range(7):
    for j in range(7):
        if A7[i,j]: cons.append(X[i,j]==0)
prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
prob.solve(solver=cp.CLARABEL)
print('theta SDP status', prob.status, 'value', prob.value, ' theta', theta)
Xv = np.array(X.value)
print('X: tr', Xv.trace(), 'sum', Xv.sum(), 'min', Xv.min(), 'mineig', np.linalg.eigvalsh((Xv+Xv.T)/2).min())
print('<A,X>', float(np.sum(A7*Xv)), '<L,X>', float(np.sum(L7*Xv)), '<Q,X>', float(np.sum(Q7*Xv)))

for d in [1,2]:
    Xd = Xv.copy()
    for _ in range(d-1): Xd = np.kron(Xd, Xv)
    Z = Xd/ (theta**d)
    for k in range(d+1):
        M = np.kron(L7, np.eye(1)) if k==0 else None
        Md = np.array([[1.0]])
        for j in range(d):
            Md = np.kron(Md, Q7 if j<k else L7)
        val = float(np.sum(Md*Z))
        print('d,k',d,k,' <M,Z> =', val, ' theta^-d =', theta**(-d), ' ratio', val/theta**(-d))
print('Z in PSD&nonneg:', (Z.min() >= -1e-12), ' tr(Z)=', Z.trace(), ' sum(Z)=', Z.sum())