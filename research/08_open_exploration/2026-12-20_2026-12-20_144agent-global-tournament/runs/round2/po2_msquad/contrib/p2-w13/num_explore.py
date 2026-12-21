from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from explore import cycle,complement,strong,path,petersen,Mmat,q_exact

def q_num(A, restarts=100, seed=0):
    n=A.shape[0]; t=4/7
    M=np.eye(n)+t*A.astype(float)
    rng=np.random.default_rng(seed)
    best=(1e9,None)
    # start uniform and random dirichlet and projected replicator-style
    def f(x): return float(x@M@x)
    cons=({'type':'eq','fun':lambda x:x.sum()-1},)
    for it in range(restarts):
        if it==0: x0=np.ones(n)/n
        elif it==1:
            # one-hot-like boundary combos uniform on random small subset
            k=min(n,2+it%5); S=rng.choice(n,k,replace=False); x0=np.zeros(n); x0[S]=1/k
        else: x0=rng.dirichlet(np.ones(n)*0.5)
        res=minimize(f,x0,method='SLSQP',bounds=[(0,1)]*n,constraints=cons,options={'ftol':1e-14,'maxiter':2000})
        if res.fun<best[0]: best=(res.fun,res.x)
    return best

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb=complement(C7)
    for name,A in [('C5_sq',strong(C5,C5)),('C7_sq',strong(C7,C7)),('C7_x_Cbar7',strong(C7,Cb))]:
        val,x=q_num(A,restarts=60,seed=1)
        print(name,'n',A.shape[0],'numeric q',val,'support',[(i,round(float(x[i]),6)) for i in range(len(x)) if x[i]>1e-4])
        print('  1/q',1/val)
