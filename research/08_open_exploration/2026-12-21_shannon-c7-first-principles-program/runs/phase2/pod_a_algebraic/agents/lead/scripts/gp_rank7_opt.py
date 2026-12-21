"""Projected-gradient optimization of sum sigma^p / 2 on the rank-7 d=2 fitting manifold
M=U V^T with U,V in R^{14x7}, constraints M_aa=I2 and M_ab=0 on nonedges."""
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gp_rank7_manifold import constraints, jac, pack, unpack, M_of, svals, N7, U0, V0
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH=3.3176672073940954

def project(z, max_nfev=100):
    sol=least_squares(constraints,z,jac=jac,method='trf',max_nfev=max_nfev,ftol=1e-13,xtol=1e-13,gtol=1e-13)
    return sol.x, np.max(np.abs(constraints(sol.x)))

def obj_grad_z(z,p):
    U=unpack(z)[0]; V=unpack(z)[1]; M=U@V.T
    Us,s,Vh=np.linalg.svd(M,full_matrices=False)
    s=np.maximum(s,1e-12)
    val=float(np.sum(s**p)/2.0)
    Gr=Us@np.diag((p/2.0)*s**(p-1))@Vh   # df = tr(Gr^T dM)
    gU=Gr@V
    gV=Gr.T@U
    return val,np.concatenate([gU.ravel(),gV.ravel()])

def optimize(z0,p,steps=150,lr=1e-2,verbose=False):
    z=z0.copy(); val,_=obj_grad_z(z,p); best=val; bz=z.copy()
    for it in range(steps):
        val,g=obj_grad_z(z,p)
        J=jac(z)
        # nullspace of J
        u,s,vt=np.linalg.svd(J,full_matrices=True)
        r=int(np.sum(s>1e-7))
        N=vt[r:].T   # 196 x (196-r)
        d=-(N@(N.T@g))
        gnorm=np.linalg.norm(d)
        if gnorm<1e-12: break
        d=d/gnorm
        # backtracking line search
        improved=False
        step=lr
        for _ in range(12):
            zt=z+step*d
            zt,cn=project(zt,max_nfev=60)
            if cn<1e-7:
                vt2,_=obj_grad_z(zt,p)
                if vt2<val-1e-12:
                    z=zt; improved=True
                    if vt2<best: best=vt2; bz=zt.copy()
                    lr=min(lr*1.05,0.5)
                    break
            step*=0.5
        if not improved:
            lr*=0.5
            if lr<1e-7: break
        if verbose and it%10==0: print(' it',it,'val',val,'best',best,'lr',lr,flush=True)
    return best,bz

if __name__=='__main__':
    rng=np.random.default_rng(123)
    out={}
    # collect some seed rank7 solutions
    seeds=[]
    for t in range(25):
        U=rng.normal(0,rng.choice([0.4,1.0,2.0]),size=(14,7)); V=rng.normal(0,1.0,size=(14,7))
        z,cn=project(pack(U,V),max_nfev=120)
        if cn<1e-7:
            sv=np.sort(svals(M_of(z)))[::-1]
            if np.sum(sv>1e-8)>=7:
                seeds.append(z)
    print('seeds',len(seeds))
    for p in [0.01,0.02,0.05,0.1,0.2]:
        best=1e9; bz=None; bsv=None
        for k,z0 in enumerate(seeds):
            v,z=optimize(z0,p,steps=40,lr=0.02)
            if v<best:
                best=v; bz=z.copy(); bsv=np.sort(svals(M_of(z)))[::-1]
                print('p',p,'seed',k,'best',best,'sv',np.round(bsv[:7],3),flush=True)
        out[str(p)]={'best':float(best),'below_theta':bool(best<TH),'svals':[float(x) for x in bsv[:8]] if bsv is not None else None}
    with open(os.path.join(OUT,'gp_rank7_opt.json'),'w') as f: json.dump(out,f,indent=2)
    print('done',out)
