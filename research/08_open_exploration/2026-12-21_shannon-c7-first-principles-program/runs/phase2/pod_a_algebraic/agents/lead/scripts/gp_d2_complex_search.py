"""General complex d=2 block representations of C7: analytic-gradient multistart search for G_p.
M is 14x14 complex, diagonal 2x2 blocks I2, nonedge blocks 0, cyclic edge blocks free
(7 forward + 7 backward 2x2 complex blocks = 112 real parameters)."""
import numpy as np, math, json, os, time
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH=3.3176672073940954

def unpack(x):
    # x real length 112: first 56 = Re of 14 blocks, next 56 = Im
    xr=x[:56].reshape(14,2,2); xi=x[56:].reshape(14,2,2)
    B=xr+1j*xi
    M=np.zeros((14,14),dtype=complex)
    for i in range(7):
        M[2*i:2*i+2,2*i:2*i+2]=np.eye(2,dtype=complex)
    k=0
    for i in range(7):
        j=(i+1)%7
        M[2*i:2*i+2,2*j:2*j+2]=B[k]; k+=1
        M[2*j:2*j+2,2*i:2*i+2]=B[k]; k+=1
    return M

def unpack_grad(gfull):
    blocks=[]
    for i in range(7):
        j=(i+1)%7
        blocks.append(gfull[2*i:2*i+2,2*j:2*j+2])
        blocks.append(gfull[2*j:2*j+2,2*i:2*i+2])
    arr=np.array(blocks)
    return np.concatenate([arr.real.ravel(), arr.imag.ravel()])

def val_grad(x,p,eps=1e-14):
    M=unpack(x)
    U,s,Vh=np.linalg.svd(M,full_matrices=False)
    sp=np.where(s>eps,s**p,0.0)
    val=float(sp.sum()/2.0)
    sm=np.where(s>eps,p*s**(p-1),0.0)
    G=U@np.diag(sm)@Vh/2.0
    g=unpack_grad(G)
    return val,g

def witness_x():
    # N7 = sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}; complex coords real
    B=np.zeros((14,2,2),dtype=complex); k=0
    for i in range(7):
        j=(i+1)%7
        A=np.zeros((2,2)); A[0,1]=1.0
        Bc=np.zeros((2,2)); Bc[1,0]=1.0
        B[k]=A; k+=1; B[k]=Bc; k+=1
    return np.concatenate([B.real.ravel(),B.imag.ravel()])

if __name__=='__main__':
    # gradient check
    rng=np.random.default_rng(7)
    x=witness_x()+0.01*rng.normal(size=112)
    v,g=val_grad(x,0.1)
    for idx in [0,5,13,61,90]:
        h=1e-6; xp=x.copy(); xm=x.copy(); xp[idx]+=h; xm[idx]-=h
        fd=(val_grad(xp,0.1)[0]-val_grad(xm,0.1)[0])/(2*h)
        print('gradcheck',idx,'analytic',g[idx],'fd',fd,'diff',abs(g[idx]-fd),flush=True)
    res={}
    for p in [0.005,0.01,0.02,0.05,0.1,0.2,0.3,0.5]:
        best=1e9; bx=None
        starts=[witness_x()]
        for t in range(47):
            if t<20:
                x0=witness_x()+rng.normal(0,0.4,112)
            elif t<32:
                x0=witness_x()+rng.normal(0,1.5,112)
            else:
                x0=rng.normal(0,1.0,112)
            starts.append(x0)
        for x0 in starts:
            try:
                r=minimize(lambda z: val_grad(z,p), x0, jac=True, method='L-BFGS-B',
                           options={'maxiter':1000,'ftol':1e-15,'gtol':1e-10,'maxls':30})
                if r.fun<best:
                    best=r.fun; bx=r.x.copy()
            except Exception:
                pass
        res[str(p)]={'best':float(best),'below_theta':bool(best<TH)}
        print('p',p,'best complex d=2 G_p',best,'below?',best<TH,flush=True)
    with open(os.path.join(OUT,'gp_d2_complex_search.json'),'w') as f: json.dump(res,f,indent=2)
