#!/usr/bin/env python3
"""Numerical minrank search over R/C: AP tail residual + low-rank L-BFGS residual."""
import itertools,json,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
OUT=HERE/'minrank_search_results.json'

def graph(q,d):
    pts=np.array(list(itertools.product(range(q),repeat=d)))
    diff=np.abs(pts[:,None,:]-pts[None,:,:]); dist=np.minimum(diff,q-diff)
    A=(dist<=1).all(2); np.fill_diagonal(A,False); return A

def ap_tail(A,r,seed,iters=2000,complex_mode=False):
    N=len(A); F=(~A); np.fill_diagonal(F,False)
    rng=np.random.default_rng(seed); M=rng.normal(size=(N,N))+(1j*rng.normal(size=(N,N)) if complex_mode else 0)
    best=1e9; bestit=0
    for it in range(iters):
        M[F]=0; M[np.diag_indices(N)]=1.0
        try:
            u,s,vt=np.linalg.svd(M,full_matrices=False); tail=float(np.sqrt(np.sum(s[r:]**2)))
        except np.linalg.LinAlgError:
            break
        if tail<best: best,bestit=tail,it
        if tail<1e-11: break
        M=(u[:,:r]*s[:r])@vt[:r]
    return best,bestit

def lbfgs_loss(A,r,seed,complex_mode=False,maxiter=200):
    N=len(A); F=(~A).astype(float); np.fill_diagonal(F,0); D=np.eye(N)
    rng=np.random.default_rng(seed); U=rng.normal(size=(N,r))/np.sqrt(N); V=rng.normal(size=(N,r))/np.sqrt(N)
    if complex_mode:
        U=U+1j*rng.normal(size=(N,r))/np.sqrt(N); V=V+1j*rng.normal(size=(N,r))/np.sqrt(N)
    def fg(x):
        U=x[:N*r].reshape(N,r); V=x[N*r:].reshape(N,r); M=U@V.T; R=F*M+(M-D)
        if complex_mode: return float(np.sum(np.abs(R)**2)), np.concatenate([(2*np.conj(R)@V).ravel(),(2*np.conj(R).T@U).ravel()])
        return float(np.sum(R*R)), np.concatenate([(2*R@V).ravel(),(2*R.T@U).ravel()])
    if complex_mode:
        # scipy L-BFGS does not support complex variables; use split real/imag
        x0=np.r_[U.real.ravel(),U.imag.ravel(),V.real.ravel(),V.imag.ravel()]
        def fgc(x):
            U=x[:N*r].reshape(N,r)+1j*x[N*r:2*N*r].reshape(N,r); V=x[2*N*r:3*N*r].reshape(N,r)+1j*x[3*N*r:].reshape(N,r); M=U@V.T; R=F*M+(M-D)
            val=float(np.sum(np.abs(R)**2)); gu=2*R@np.conj(V); gv=2*R.T@np.conj(U)
            return val,np.r_[gu.real.ravel(),gu.imag.ravel(),gv.real.ravel(),gv.imag.ravel()]
        res=minimize(fgc,x0,jac=True,method='L-BFGS-B',options={'maxiter':maxiter,'ftol':1e-15,'gtol':1e-9})
    else:
        res=minimize(fg,np.r_[U.ravel(),V.ravel()],jac=True,method='L-BFGS-B',options={'maxiter':maxiter,'ftol':1e-15,'gtol':1e-9})
    return float(np.sqrt(max(res.fun,0))),int(res.nit)

def main():
    out={}
    specs=[('C5^2',5,2,[5,6,7]),('C7',7,1,[3,4]),('C7^2',7,2,[11,12,13])]
    for name,q,d,rs in specs:
        A=graph(q,d); out[name]={}
        for cm in [False,True]:
            tag='C' if cm else 'R'; out[name][tag]={}
            for r in rs:
                t=time.time(); vals=[ap_tail(A,r,s,2000,cm)[0] for s in range(40)]
                tail=min(vals); lbs=[]
                for s in range(5): lbs.append(lbfgs_loss(A,r,s,cm,maxiter=200)[0])
                out[name][tag][str(r)]={'ap_best_tail':tail,'ap_all':vals,'lbfgs_best_combined_res':min(lbs),'lbfgs_all':lbs}
                print(name,tag,'r',r,'tail',tail,'lbfgs',min(lbs),'time',time.time()-t,flush=True)
    OUT.write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__': main()
