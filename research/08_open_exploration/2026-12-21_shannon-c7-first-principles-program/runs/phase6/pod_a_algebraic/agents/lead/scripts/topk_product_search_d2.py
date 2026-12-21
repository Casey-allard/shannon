"""Search minimum of prod of top k=7 singular values over d=2 representations of C7.
General real d=2 (56 params) and complex d=2 (112 params); analytic gradient of log top-k product."""
import numpy as np, json, os, math
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
n=7; d=2; k=7

def build_real(x):
    M=np.zeros((14,14))
    for i in range(7): M[2*i:2*i+2,2*i:2*i+2]=np.eye(2)
    idx=0
    for i in range(7):
        j=(i+1)%7
        M[2*i:2*i+2,2*j:2*j+2]=x[idx:idx+4].reshape(2,2); idx+=4
        M[2*j:2*j+2,2*i:2*i+2]=x[idx:idx+4].reshape(2,2); idx+=4
    return M

def valgrad_real(x):
    M=build_real(x); U,s,Vt=np.linalg.svd(M,full_matrices=False)
    s=np.maximum(s,1e-15)
    P=float(np.prod(s[:k])); val=math.log(max(P,1e-300))
    # d logP = sum_{i<k} (1/s_i) d s_i = tr((U_k diag(1/s) V_k^T)^T dM) -> G=U_k diag(1/s_k) Vt_k
    G=U[:,:k]@np.diag(1.0/s[:k])@Vt[:k,:]
    g=np.zeros(56); idx=0
    for i in range(7):
        j=(i+1)%7
        g[idx:idx+4]=G[2*i:2*i+2,2*j:2*j+2].ravel(); idx+=4
        g[idx:idx+4]=G[2*j:2*j+2,2*i:2*i+2].ravel(); idx+=4
    return val,g

def build_complex(x):
    xr=x[:56].reshape(14,2,2); xi=x[56:].reshape(14,2,2); B=xr+1j*xi
    M=np.zeros((14,14),dtype=complex)
    for i in range(7): M[2*i:2*i+2,2*i:2*i+2]=np.eye(2,dtype=complex)
    idx=0
    for i in range(7):
        j=(i+1)%7
        M[2*i:2*i+2,2*j:2*j+2]=B[idx]; idx+=1
        M[2*j:2*j+2,2*i:2*i+2]=B[idx]; idx+=1
    return M

def valgrad_complex(x):
    M=build_complex(x); U,s,Vh=np.linalg.svd(M,full_matrices=False)
    s=np.maximum(s,1e-15)
    P=float(np.prod(s[:k])); val=math.log(max(P,1e-300))
    # G=U_k diag(1/s_k) Vh_k ; d logP = Re tr(G^H dM)? check real: df=sum(1/s) Re(u^H dM v)=Re tr(V D U^H dM), so G=U D Vh? G^H=V D U^H yes.
    G=U[:,:k]@np.diag(1.0/s[:k])@Vh[:k,:]
    blocks=[]
    for i in range(7):
        j=(i+1)%7
        blocks.append(G[2*i:2*i+2,2*j:2*j+2]); blocks.append(G[2*j:2*j+2,2*i:2*i+2])
    arr=np.array(blocks)
    return val, np.concatenate([arr.real.ravel(),arr.imag.ravel()])

def witness_real():
    x=np.zeros(56); idx=0
    for i in range(7):
        j=(i+1)%7
        A=np.zeros((2,2)); A[0,1]=1
        Bc=np.zeros((2,2)); Bc[1,0]=1
        x[idx:idx+4]=A.ravel(); idx+=4; x[idx:idx+4]=Bc.ravel(); idx+=4
    return x

if __name__=='__main__':
    rng=np.random.default_rng(20261221)
    out={}
    for mode in ['real','complex']:
        out[mode]={}
        for ptag in ['topk']:
            best=9e9; bx=None
            starts=[]
            if mode=='real':
                starts.append(witness_real()); starts.append(np.zeros(56))
                for t in range(50): starts.append(rng.normal(0,rng.choice([0.1,0.5,1.0,3.0]),56))
                vg=valgrad_real; un=build_real
            else:
                wr=witness_real(); starts.append(np.concatenate([wr,np.zeros(56)])); starts.append(np.zeros(112))
                for t in range(50):
                    sc=rng.choice([0.1,0.5,1.0,3.0]); starts.append(rng.normal(0,sc,112))
                vg=valgrad_complex; un=build_complex
            for x0 in starts:
                try:
                    r=minimize(vg,x0,jac=True,method='L-BFGS-B',options={'maxiter':800,'ftol':1e-15,'gtol':1e-10})
                    if r.fun<best: best=r.fun; bx=r.x.copy()
                except Exception: pass
            if bx is not None:
                M=un(bx); s=np.linalg.svd(M,compute_uv=False); P=float(np.prod(np.sort(s)[::-1][:k]))
                out[mode][ptag]={'min_logP':float(best),'min_P_top7':P,'svals_top10':[float(x) for x in np.sort(s)[::-1][:10]],'below1':bool(P<1-1e-9)}
                print(mode,ptag,'min top7 product',P,'log',best,'below1',P<1-1e-9,'svals',np.round(np.sort(s)[::-1][:10],4),flush=True)
    with open(os.path.join(OUT,'topk_product_search_d2.json'),'w') as f: json.dump(out,f,indent=2)
