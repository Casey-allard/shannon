import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(0)

def lam_quad(M, n, restarts=20):
    N = M.shape[0]
    # softmax parametrization z in R^N, p=softmax(z)
    def f(z):
        p = np.exp(z - z.max()); p /= p.sum()
        return p @ M @ p
    best = 1e9
    for t in range(restarts):
        z0 = rng.normal(size=N)*(1 if t else 0)
        res = minimize(f, z0, method='L-BFGS-B', options={'maxiter':500,'ftol':1e-15,'gtol':1e-12})
        best = min(best, res.fun)
        res2 = minimize(f, z0, method='Nelder-Mead', options={'maxiter':2000,'xatol':1e-10,'fatol':1e-14})
        best = min(best, res2.fun)
    return best

def kron_pow(A, B, d, k):
    M = np.array([[1.0]])
    for i in range(d):
        M = np.kron(M, A if i < d-k else B)
    return M

# C5 check for trace-norm fitting (need cvxpy separately); first random log-concavity
for n in [2,3]:
    nviol=0; ntot=0
    for trial in range(30):
        A = rng.random((n,n)); A = (A+A.T)/2; A = A*np.exp(rng.normal(size=1)*0.7)
        B = rng.random((n,n)); B = (B+B.T)/2; B = B*np.exp(rng.normal(size=1)*0.7)
        M0 = kron_pow(A,A,2,0); M1 = kron_pow(A,B,2,1); M2 = kron_pow(B,B,2,2)
        l0=lam_quad(M0,n*n); l1=lam_quad(M1,n*n); l2=lam_quad(M2,n*n)
        ntot+=1
        if l1*l1 < l0*l2*(1-1e-7):
            nviol+=1; print('VIOL d2', n, trial, l0,l1,l2, l1*l1/(l0*l2))
    print('n',n,'d2 violations', nviol, '/', ntot)