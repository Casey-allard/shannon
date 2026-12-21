"""Direct nonconvex optimization of G_p over general real d=2 block representations of C7.
M is 14x14 with 2x2 diagonal blocks I_2, zero blocks at nonedges (distance 2,3 on cycle),
free 2x2 blocks on the 7 cyclic edges in both directions (56 real parameters)."""
import numpy as np, math, json, os, time
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH=3.3176672073940954

def unpack(x):
    M=np.zeros((14,14))
    for i in range(7):
        M[2*i:2*i+2,2*i:2*i+2]=np.eye(2)
    k=0
    for i in range(7):
        j=(i+1)%7
        A=x[k:k+4].reshape(2,2); k+=4
        B=x[k:k+4].reshape(2,2); k+=4
        M[2*i:2*i+2,2*j:2*j+2]=A
        M[2*j:2*j+2,2*i:2*i+2]=B
    return M

def val_grad(x,p,svd=False):
    M=unpack(x)
    U,s,Vt=np.linalg.svd(M,full_matrices=False)
    sp=np.where(s>1e-13,s**p,0.0)
    val=float(sp.sum()/2.0)
    # gradient wrt M: p U diag(s^{p-1}) Vt (for real SVD M=U diag(s) Vt)
    sm=np.where(s>1e-13, p*s**(p-1), 0.0)
    G=U@np.diag(sm)@Vt/2.0
    g=np.zeros(56); k=0
    for i in range(7):
        j=(i+1)%7
        g[k:k+4]=G[2*i:2*i+2,2*j:2*j+2].ravel(); k+=4
        g[k:k+4]=G[2*j:2*j+2,2*i:2*i+2].ravel(); k+=4
    return val,g

def witness_x():
    # N=sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}
    x=np.zeros(56); k=0
    for i in range(7):
        j=(i+1)%7
        A=np.zeros((2,2)); A[0,1]=1.0
        B=np.zeros((2,2)); B[1,0]=1.0
        x[k:k+4]=A.ravel(); k+=4
        x[k:k+4]=B.ravel(); k+=4
    return x

if __name__=='__main__':
    rng=np.random.default_rng(20261221)
    res={}
    for p in [0.005,0.01,0.02,0.05,0.1,0.2,0.3,0.5]:
        best=1e9; bx=None
        starts=[witness_x()]
        for t in range(60):
            if t<20:
                x0=witness_x()+rng.normal(0,0.5,56)
            else:
                x0=rng.normal(0,1.0,56)
            starts.append(x0)
        for x0 in starts:
            try:
                r=minimize(lambda x: val_grad(x,p), x0, jac=True, method='L-BFGS-B',
                           options={'maxiter':800,'ftol':1e-14,'gtol':1e-10})
                if r.fun<best: best=r.fun; bx=r.x.copy()
            except Exception: pass
        res[str(p)]={'best':float(best),'below_theta':bool(best<TH)}
        print('p',p,'best G_p d=2 real',best,'theta',TH,'below?',best<TH,flush=True)
    with open(os.path.join(OUT,'gp_d2_general_search.json'),'w') as f: json.dump(res,f,indent=2)
