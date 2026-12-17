import numpy as np, cvxpy as cp
theta = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
u1 = 1/(2*np.cos(np.pi/7))
A7 = np.zeros((7,7))
for i in range(7):
    A7[i,(i+1)%7]=1.0; A7[i,(i-1)%7]=1.0
L7 = np.eye(7)+u1*A7; Q7 = np.eye(7)+A7
J49=np.ones((49,49))

def dnnmax(S, J, name):
    n=S.shape[0]
    P=cp.Variable((n,n), symmetric=True); N=cp.Variable((n,n), symmetric=True); lam=cp.Variable()
    prob=cp.Problem(cp.Maximize(lam), [P>>0, N>=0, P+N==S-lam*J])
    prob.solve(solver=cp.CLARABEL)
    v = None if lam.value is None else float(lam.value)
    print(name, prob.status, 'lam_DNN =', repr(v), ' 1/theta^2 =', repr(1/theta**2), ' 1/alpha2=0.1', ' ratio_to_theta= ', None if v is None else v/(1/theta**2))
    return v

for nm, M in [('(2,0) LxL', np.kron(L7,L7)), ('(2,2) QxQ', np.kron(Q7,Q7))]:
    dnnmax(M, J49, nm)