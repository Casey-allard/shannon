#!/usr/bin/env python3
"""PSD sign-rank (Box) search: calibration, C7^2 r=9/10, C7^3 r=35..40.

A unit-vector factor V (N x r) gives X = V V^T PSD rank<=r.  Strict non-edge
condition is max_{nonedge} X_uv < 0.  Optimizes softmax(beta*largest nonedge dot).
"""
import argparse,itertools,json,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

CHECKS=Path(__file__).resolve().parent
ROOT=CHECKS.parents[3] if False else Path(__file__).resolve().parents[4]
# file is root/research/08_open_exploration/campaign/checks/file.py
# parents: 0 checks,1 campaign,2 08_open_exploration,3 research,4 root

def graph(q,n):
    pts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int16)
    diff=np.abs(pts[:,None,:]-pts[None,:,:]); dist=np.minimum(diff,q-diff)
    A=(dist<=1).all(2); np.fill_diagonal(A,False); return A

def nonedges(A):
    iu=np.triu_indices(len(A),1); m=(~A)[iu]; return iu[0][m],iu[1][m]

def optimize(A,r,U0,betas=(30,100),maxiter=500):
    N=len(A); ii,jj=nonedges(A); best=1e9; bestV=None
    U=np.asarray(U0,float).copy()
    for beta in betas:
        def fg(x):
            Uu=x.reshape(N,r); nrm=np.linalg.norm(Uu,axis=1); V=Uu/nrm[:,None]
            M=V@V.T; s=M[ii,jj]; mx=float(s.max())
            w=np.exp(beta*(s-mx)); Z=w.sum(); w=w/Z
            loss=mx+np.log(Z)/beta
            W=np.zeros((N,N)); W[ii,jj]=w; W[jj,ii]=w
            gV=W@V
            gU=(gV-np.sum(gV*V,axis=1)[:,None]*V)/nrm[:,None]
            return float(loss),gU.ravel()
        res=minimize(fg,U.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':maxiter,'maxls':30,'ftol':1e-15,'gtol':1e-10,'maxcor':40})
        U=res.x.reshape(N,r); V=U/np.linalg.norm(U,axis=1)[:,None]; mx=float((V@V.T)[ii,jj].max())
        if mx<best: best=mx; bestV=V.copy()
    return best,bestV

def verify(A,V):
    X=V@V.T; ii,jj=nonedges(A)
    return {'max_nonedge_dot':float(X[ii,jj].max()),'min_nonedge_dot':float(X[ii,jj].min()),
            'lambda_min':float(np.linalg.eigvalsh(X).min()),'rank_float':int(np.linalg.matrix_rank(X,tol=1e-8)),
            'max_diag_dev_from_1':float(np.max(np.abs(np.diag(X)-1.0))),'n_vertices':int(len(A))}

def save_json(name,obj):
    (CHECKS/name).write_text(json.dumps(obj,indent=1)+'\n')
    print('saved',name,flush=True)

def run_calibration(seedn=20):
    out={}
    for key,q,n,r,seeds in [('C5',5,1,2,10),('C7',7,1,2,10),('C5^2_r4',5,2,4,seedn),('C5^2_r5',5,2,5,seedn),('C5^2_r6',5,2,6,seedn)]:
        A=graph(q,n); best=1e9; vals=[]
        for s in range(seeds):
            rng=np.random.default_rng(s); U0=rng.normal(size=(q**n,r))
            mx,V=optimize(A,r,U0,betas=(30,100),maxiter=500); vals.append(mx); best=min(best,mx)
        out[key]={'q':q,'n':n,'r':r,'best_max_nonedge':best,'all':vals,'found_negative':bool(best<-1e-6)}
        print('calib',key,best,flush=True)
    save_json('signrank_calibration.json',out)

def run_n2(seeds=100):
    A=graph(7,2); N=49
    # Stage-18 r10 witness
    src=ROOT/'research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json'
    w=json.load(open(src)); U=np.array(w['vectors'],float); U=U/np.linalg.norm(U,axis=1)[:,None]
    rec={'source':str(src),'vectors':U.tolist(),'margin':verify(A,U)}
    save_json('witness_c7sq_signrank_r10_verified.json',rec)
    out={'r10_existing':{'max_nonedge_dot':rec['margin']['max_nonedge_dot'],'lambda_min':rec['margin']['lambda_min'],'rank':rec['margin']['rank_float']}}
    for r in [9,10]:
        best=1e9; bestV=None; vals=[]
        for s in range(seeds):
            rng=np.random.default_rng(s); U0=rng.normal(size=(N,r))
            mx,V=optimize(A,r,U0,betas=(30,100),maxiter=500); vals.append(mx)
            if mx<best: best=mx; bestV=V.copy()
        out[f'r{r}']={'r':r,'seeds':seeds,'best_max_nonedge':best,'best_found_negative':bool(best<-1e-6),'all':vals}
        print('n2 r',r,'best',best,flush=True)
        if best<-1e-6:
            np.save(CHECKS/f'signrank_c7sq_r{r}_V.npy',bestV)
            out[f'r{r}']['witness_npy']=f'signrank_c7sq_r{r}_V.npy'
            out[f'r{r}']['margin']=verify(A,bestV)
    # optional: r10 truncation of existing, as a structured r9 seed
    for r in [9,10]:
        V0=U[:,:r].copy(); V0=V0/np.linalg.norm(V0,axis=1)[:,None]
        mx,V=optimize(A,r,V0,betas=(30,100,300),maxiter=500)
        out[f'r{r}']['truncated_witness_seed_margin']=mx
        if mx<out[f'r{r}']['best_max_nonedge']:
            out[f'r{r}']['best_max_nonedge']=mx; out[f'r{r}']['best_found_negative']=bool(mx<-1e-6)
            if mx<-1e-6: np.save(CHECKS/f'signrank_c7sq_r{r}_truncV.npy',V)
    save_json('signrank_c7sq_results.json',out)

def run_n3(seeds=10,ranklist=None,structured=True):
    if ranklist is None: ranklist=[35,36,37,38,40]
    A=graph(7,3); N=343
    src=ROOT/'research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r41.json'
    w=json.load(open(src)); U41=np.array(w['vectors'],float); U41=U41/np.linalg.norm(U41,axis=1)[:,None]
    out={'reference_r41':verify(A,U41)}
    # product seed from n=2 and n=1
    U2=np.array(json.load(open(ROOT/'research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json'))['vectors'],float)
    U2=U2/np.linalg.norm(U2,axis=1)[:,None]
    U1=np.array([[np.cos(2*np.pi*i/7),np.sin(2*np.pi*i/7)] for i in range(7)])
    Uprod=np.kron(U2,U1)  # 343 x 20 in lex order
    for r in ranklist:
        vals=[]; best=1e9; bestV=None; srcs={}
        if structured:
            # Gram top-r of existing r41 witness
            X=U41@U41.T; ev,evec=np.linalg.eigh(X); idx=np.argsort(ev)[::-1][:r]
            Vg=evec[:,idx]*np.sqrt(np.maximum(ev[idx],0)); Vg=Vg/np.linalg.norm(Vg,axis=1)[:,None]
            mx,V=optimize(A,r,Vg,betas=(30,100,300),maxiter=500); srcs['gram_top_r']=mx; vals.append(mx)
            if mx<best: best=mx; bestV=V.copy()
            # product perturbed: first20 cols product, remaining random orthogonal scaled
            rng=np.random.default_rng(10000+r); pad=rng.normal(size=(N,r-20))*0.01
            Vp=np.hstack([Uprod,pad]); Vp=Vp/np.linalg.norm(Vp,axis=1)[:,None]
            mx,V=optimize(A,r,Vp,betas=(30,100,300),maxiter=500); srcs['product_perturbed']=mx; vals.append(mx)
            if mx<best: best=mx; bestV=V.copy()
        for s in range(seeds):
            rng=np.random.default_rng(20000+100*r+s); U0=rng.normal(size=(N,r))
            mx,V=optimize(A,r,U0,betas=(30,100,300),maxiter=500); vals.append(mx)
            if mx<best: best=mx; bestV=V.copy()
        out[f'r{r}']={'r':r,'best_max_nonedge':best,'best_found_negative':bool(best<-1e-6),'srcs':srcs,'all':vals}
        print('n3 r',r,'best',best,'srcs',srcs,flush=True)
        if best<-1e-6:
            np.save(CHECKS/f'signrank_c7cube_r{r}_V.npy',bestV)
            out[f'r{r}']['witness_npy']=f'signrank_c7cube_r{r}_V.npy'; out[f'r{r}']['margin']=verify(A,bestV)
    save_json('signrank_c7cube_results.json',out)

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--mode',default='all'); ap.add_argument('--n2-seeds',type=int,default=100); ap.add_argument('--n3-seeds',type=int,default=10)
    a=ap.parse_args()
    if a.mode in ('all','calib'): run_calibration()
    if a.mode in ('all','n2'): run_n2(a.n2_seeds)
    if a.mode in ('all','n3'): run_n3(a.n3_seeds)
