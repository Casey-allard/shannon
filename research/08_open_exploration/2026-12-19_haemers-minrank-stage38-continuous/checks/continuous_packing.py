#!/usr/bin/env python3
"""Continuous non-lattice torus packing: soft L_inf overlap loss, Sobol starts, Adam + L-BFGS-B."""
import json,time,math
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
OUT=HERE/'continuous_packing_results.json'

def loss_grad(x,M,d):
    X=x.reshape(M,d)
    diff=X[:,None,:]-X[None,:,:]
    diff=(diff+3.5)%7.0-3.5  # wrap [-3.5,3.5]
    ad=np.abs(diff); dmax=ad.max(2)
    tri=np.triu(np.ones((M,M),dtype=bool),1); active=tri & (dmax<2.0)
    dv=2.0-dmax[active]; loss=float(np.sum(dv*dv))
    g=np.zeros_like(X); ii,jj=np.where(active)
    if len(ii):
        aa=np.argmax(ad,axis=2)[ii,jj]
        sgn=np.sign(diff[ii,jj,aa]); coef=-2.0*dv*sgn
        np.add.at(g,(ii,aa),coef)
        np.add.at(g,(jj,aa),-coef)
    return loss,g.ravel(),dmax[tri].min() if M>1 else 0.

def adam(x0,steps=1500,lr=0.02):
    M,d=x0.shape[0],x0.shape[1]; x=x0.copy(); m=np.zeros_like(x);v=np.zeros_like(x)
    for t in range(1,steps+1):
        l,g,dmin=loss_grad(x,M,d)
        g=g.reshape(x.shape)
        m=0.9*m+0.1*g; v=0.999*v+0.001*g*g
        x-=lr*(m/(1-0.9**t))/(np.sqrt(v/(1-0.999**t))+1e-8)
        x%=7.0
        if t%300==0: print('adam',t,l,dmin,flush=True)
    return x,loss_grad(x,M,d)
def main():
    import argparse
    ap=argparse.ArgumentParser(); ap.add_argument('--M',type=int,default=368); ap.add_argument('--d',type=int,default=5); ap.add_argument('--seeds',type=int,default=3); ap.add_argument('--steps',type=int,default=1200)
    a=ap.parse_args(); M,d=a.M,a.d; results=[]
    for seed in range(a.seeds):
        t0=time.time(); so=qmc.Sobol(d,scramble=True,seed=1000+seed); X=so.random(M)*7.0
        l0=loss_grad(X.ravel(),M,d)[0]; print('start',l0,flush=True)
        X,l=adam(X,a.steps); l,g,dmin=loss_grad(X.ravel(),M,d); print('after adam',l,dmin,flush=True)
        res=minimize(lambda x: loss_grad(x,M,d)[:2], X.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-15,'gtol':1e-12}); l,g,dmin=loss_grad(res.x,M,d)
        print('after lbfgs',l,dmin,res.nit,res.success,flush=True)
        rec={'seed':seed,'initial_loss':l0,'loss':l,'min_pair_Linf':float(dmin),'seconds':time.time()-t0,'lbfgs_nit':int(res.nit),'success':bool(res.success)}
        if l<1e-8: rec['witness_file']=f'witness_cont_{M}_{seed}.npy'; np.save(HERE/rec['witness_file'],res.x.reshape(M,d).astype(np.float32)); rec['witness']=True
        results.append(rec); print(rec,flush=True)
    out={'M':M,'d':d,'results':results}; (HERE/f'continuous_m{M}_d{d}_results.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__': main()
