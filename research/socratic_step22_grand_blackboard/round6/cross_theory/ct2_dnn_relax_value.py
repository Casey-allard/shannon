import numpy as np, cvxpy as cp
theta = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
u1 = 1/(2*np.cos(np.pi/7))
A7 = np.zeros((7,7))
for i in range(7):
    A7[i,(i+1)%7]=1.0; A7[i,(i-1)%7]=1.0
L7 = np.eye(7)+u1*A7; Q7 = np.eye(7)+A7
M21 = np.kron(L7,Q7)
J7 = np.ones((7,7)); J49 = np.ones((49,49))

def dnnmax(S, J, name):
    n=S.shape[0]
    P=cp.Variable((n,n), symmetric=True); N=cp.Variable((n,n), symmetric=True); lam=cp.Variable()
    prob=cp.Problem(cp.Maximize(lam), [P>>0, N>=0, P+N==S-lam*J])
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception as e:
        print(name, 'error', e); return None
    print(name, 'status', prob.status, ' lam_DNN =', None if lam.value is None else float(lam.value))
    return lam.value

# (1,0): M=L7; copositive max = 1/theta
l10=dnnmax(L7, J7, '(1,0) L7:')
print(' compare 1/theta =', 1/theta)
# (1,1): M=Q7; copositive max = 1/3
l11=dnnmax(Q7, J7, '(1,1) Q7:')
print(' compare 1/3 =', 1/3)
# (2,1): M=kron(L,Q); copositive max = 1/(7+theta)
l21=dnnmax(M21, J49, '(2,1) kron(L,Q):')
print(' compare 1/(7+theta) =', 1/(7+theta), ' ratio =', None if not l21 else float(l21)/(1/(7+theta)))