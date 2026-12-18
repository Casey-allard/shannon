import numpy as np
from scipy.optimize import minimize

def solve(d, n=7, tries=100, seed=0):
    rng=np.random.default_rng(seed)
    nonadj=[(i,j) for i in range(n) for j in range(i+1,n) if (j-i)%n not in (1,n-1)]
    def cost(x):
        U=x.reshape(n,d); U=U/np.linalg.norm(U,axis=1,keepdims=True)
        return float(sum((U[i]@U[j])**2 for i,j in nonadj))
    def grad(x):
        U=x.reshape(n,d); nr=np.linalg.norm(U,axis=1,keepdims=True); V=U/nr
        G=np.zeros_like(V)
        for i,j in nonadj:
            p=V[i]@V[j]; G[i]+=p*V[j]; G[j]+=p*V[i]
        G = (G - (G*V).sum(1,keepdims=True)*V)/nr
        return G.ravel()
    best=1e9; bx=None
    for t in range(tries):
        x=rng.normal(size=n*d)
        r=minimize(cost,x,jac=grad,method='L-BFGS-B',options=dict(maxiter=1000,ftol=1e-16,gtol=1e-12))
        if r.fun<best: best=r.fun; bx=r.x.copy()
    return best

for d in (3,4,5):
    b=solve(d,tries=40,seed=1)
    print('d',d,'min residual',b, flush=True)
