import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(2)

def lam_quad(M, restarts=15):
    N = M.shape[0]
    def f(z):
        p = np.exp(z - z.max()); p /= p.sum()
        return p @ M @ p
    best = 1e9
    for t in range(restarts):
        z0 = rng.normal(size=N)*0.7 if t else np.zeros(N)
        res = minimize(f, z0, method='L-BFGS-B', options={'maxiter':300,'ftol':1e-15})
        best = min(best, res.fun)
    return best

def circ(n):
    # random symmetric circulant with nonneg entries
    v = rng.exponential(size=n//2+1)
    A = np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            d = min((i-j)%n, (j-i)%n)
            A[i,j] = v[d] if d<=n//2 else 0
    return A

def kp(A,B,d,k):
    M=np.array([[1.0]])
    for i in range(d): M=np.kron(M, A if i<d-k else B)
    return M

for n in [5,7]:
  nv=[0,0,0]; ntot=0
  for trial in range(8):
    A=circ(n); B=circ(n)
    lam=[lam_quad(kp(A,B,3,k)) for k in range(4)]
    ntot+=1
    if lam[1]**2 < lam[0]*lam[2]*(1-1e-7): nv[0]+=1
    if lam[2]**2 < lam[1]*lam[3]*(1-1e-7): nv[1]+=1
  print('n',n,'d3 commuting viol k1,k2:',nv,'/',ntot)