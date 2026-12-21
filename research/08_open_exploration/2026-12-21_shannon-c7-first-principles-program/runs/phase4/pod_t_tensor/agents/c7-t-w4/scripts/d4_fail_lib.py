"""Fast analytic-Jacobian least-squares solver for D4-restriction diagnostic:
find A,B,C in R^{4x7} with (A x B x C)T = D4.  Numerical diagnostic only."""
import numpy as np
from scipy.optimize import least_squares
P=7
TARGET=np.zeros((4,4,4)); 
for _i in range(4): TARGET[_i,_i,_i]=1.0

def residual(x,T):
    A=x[:28].reshape(4,P); B=x[28:56].reshape(4,P); C=x[56:84].reshape(4,P)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T,optimize=True)
    return (R-TARGET).ravel()

def jacobian(x,T):
    A=x[:28].reshape(4,P); B=x[28:56].reshape(4,P); C=x[56:84].reshape(4,P)
    GA=np.einsum('jb,kc,abc->jka',B,C,T,optimize=True)   # j(4) k(4) a(7)
    GB=np.einsum('ia,kc,abc->ikb',A,C,T,optimize=True)   # i(4) k(4) b(7)
    GC=np.einsum('ia,jb,abc->ijc',A,B,T,optimize=True)   # i(4) j(4) c(7)
    J=np.zeros((64,84))
    # row index i*16+j*4+k
    for i in range(4):
        for j in range(4):
            for k in range(4):
                row=i*16+j*4+k
                J[row, i*7:(i+1)*7]=GA[j,k,:]
                J[row, 28+j*7:28+(j+1)*7]=GB[i,k,:]
                J[row, 56+k*7:56+(k+1)*7]=GC[i,j,:]
    return J

def solve(T,starts=2,seed=1,max_nfev=120):
    rng=np.random.default_rng(seed)
    best=1e9; bestx=None
    for s in range(starts):
        x0=rng.normal(size=84)*(0.3+0.2*s)
        res=least_squares(residual,x0,jac=jacobian,args=(T,),method='trf',max_nfev=max_nfev,ftol=1e-13,xtol=1e-13,gtol=1e-13)
        rms=float(np.sqrt(np.mean(res.fun**2)))
        if rms<best: best=rms; bestx=res.x.copy()
        if best<1e-12: break
    return best,bestx
